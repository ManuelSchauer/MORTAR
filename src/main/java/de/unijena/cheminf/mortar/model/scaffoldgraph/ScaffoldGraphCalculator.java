/*
 * MORTAR - MOlecule fRagmenTAtion fRamework
 * Copyright (C) 2026  Felix Baensch, Jonas Schaub (felix.j.baensch@gmail.com, jonas.schaub@uni-jena.de)
 *
 * Source code is available at <https://github.com/FelixBaensch/MORTAR>
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */

package de.unijena.cheminf.mortar.model.scaffoldgraph;

import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.util.ChemUtil;

import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.tools.scaffold.NetworkNode;
import org.openscience.cdk.tools.scaffold.ScaffoldGenerator;

import java.util.ArrayList;
import java.util.IdentityHashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import java.util.TreeSet;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.function.BooleanSupplier;
import java.util.function.IntConsumer;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.stream.IntStream;

/**
 * Determines and caches the scaffolds of molecules for the scaffold graph, independent of a fragmentation, with the
 * scaffold generator of the CDK (see {@link CorrectedScaffoldGenerator}): the scaffold tree chain of every molecule for
 * the merged scaffold tree (see {@link ScaffoldTreeBuilder}) and its scaffold network for the merged scaffold network
 * (see {@link ScaffoldNetworkBuilder}). The scaffolds are unique SMILES without stereochemistry (see
 * {@link ChemUtil#createUniqueSmiles(IAtomContainer, boolean)}), independent of the global setting whether
 * stereochemistry is regarded: stereoisomeric scaffolds are merged into one node, as scaffold trees and networks are
 * usually defined, while the fragments of a Scaffold Generator fragmentation with that setting switched on keep them
 * apart. They are not checked for validity (see {@link ScaffoldValidity}), which the builders do.
 * <p>
 * The molecules are never changed: the scaffold generator works on a clone of the atom container of every molecule, so
 * that the calculation can run while a fragmentation or another calculation reads the same molecules. The scaffold mode
 * of the generator can be chosen per call (see {@link ScaffoldGenerator.ScaffoldModeOption}), the default is
 * {@link ScaffoldGenerator.ScaffoldModeOption#SCAFFOLD}. The results are kept per scaffold mode, for the
 * {@link #NUMBER_OF_CACHED_MODES} most recently used modes, and per molecule, by identity of the data model, until
 * {@link #clear()}. A molecule with more rings than a given limit (see {@link #countRings(MoleculeDataModel)}) can be
 * left out: its scaffolds take very long to determine, so that it is never passed to the generator.
 * <p>
 * The calculating methods process the molecules not yet in the cache in one run, in parallel if requested; they report
 * the number of finished molecules and can be cancelled between two molecules, and every result is put into the cache
 * as soon as it is determined, so that a cancelled calculation keeps what it determined. They are synchronized, since
 * the calculations run in background threads; {@link #clear()} is not, so that it never waits for a running
 * calculation, e.g. on the JavaFX application thread when new molecules are imported.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ScaffoldGraphCalculator {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(ScaffoldGraphCalculator.class.getName());
    //</editor-fold>
    //
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Largest number of scaffold modes whose results are kept, the most recently used ones, since the scaffold networks
     * of a large data set take some megabytes per mode.
     */
    public static final int NUMBER_OF_CACHED_MODES = 3;
    /**
     * Limit of the number of rings of the molecules that leaves no molecule out.
     */
    public static final int NO_RING_LIMIT = Integer.MAX_VALUE;
    //</editor-fold>
    //
    //<editor-fold desc="private static final class Cache" defaultstate="collapsed">
    /**
     * Cached results of one scaffold mode; the caches of all modes are replaced as a whole by {@link #clear()}, so that a
     * running calculation that still writes into a replaced cache does not affect the new ones. Its maps and fields are
     * accessed only while holding the lock of the cache, since the threads of a parallel calculation add their results.
     */
    private static final class Cache {
        /**
         * Unique SMILES of the scaffold tree chain of every molecule, by identity of the data model; null if the scaffolds
         * of the molecule could not be determined.
         */
        private final Map<MoleculeDataModel, String[]> chainOfMoleculeMap = new IdentityHashMap<>();
        /**
         * Scaffold network of every molecule by identity of the data model, for {@link #networkRingLimit}; null if the
         * scaffolds of the molecule could not be determined.
         */
        private final Map<MoleculeDataModel, ScaffoldNetworkBuilder.MoleculeNetwork> networkOfMoleculeMap = new IdentityHashMap<>();
        /**
         * Ring limit of the cached scaffold networks, -1 while none are cached.
         */
        private int networkRingLimit = -1;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * Current caches by scaffold mode, the most recently used last, at most {@link #NUMBER_OF_CACHED_MODES}; the map is
     * read once at the start of every calculating method.
     */
    private volatile Map<ScaffoldGenerator.ScaffoldModeOption, Cache> cacheMap;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, creates a calculator with empty caches.
     */
    public ScaffoldGraphCalculator() {
        this.cacheMap = ScaffoldGraphCalculator.createCacheMap();
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the scaffold tree chain of every given molecule: the unique SMILES of the scaffold of the molecule first,
     * then its parent scaffolds under the rules of Schuffenhauer et al. (2007), each with one ring fewer than the one
     * before, down to the last, smallest ring system. The scaffolds are not checked for validity (see
     * {@link ScaffoldValidity}). No molecule is left out.
     *
     * @param aMoleculeList molecules (ARE NOT CHANGED)
     * @param anIsParallelCalculation true: the molecules not yet in the cache are processed in parallel
     * @return new array of the chain of every molecule in the order of the molecules: empty for a molecule without
     * scaffold (acyclic), null for a molecule whose scaffolds cannot be determined
     * @throws NullPointerException if the molecule list is null
     */
    public String[][] getScaffoldTreeChains(List<? extends MoleculeDataModel> aMoleculeList, boolean anIsParallelCalculation)
            throws NullPointerException {
        return this.getScaffoldTreeChains(aMoleculeList, ScaffoldGenerator.ScaffoldModeOption.SCAFFOLD, anIsParallelCalculation);
    }
    //
    /**
     * Returns the scaffold tree chain of every given molecule for the given scaffold mode, see
     * {@link #getScaffoldTreeChains(List, boolean)}. No molecule is left out.
     *
     * @param aMoleculeList molecules (ARE NOT CHANGED)
     * @param aScaffoldMode scaffold mode of the generator
     * @param anIsParallelCalculation true: the molecules not yet in the cache are processed in parallel
     * @return new array of the chain of every molecule in the order of the molecules: empty for a molecule without
     * scaffold (acyclic), null for a molecule whose scaffolds cannot be determined
     * @throws NullPointerException if the molecule list or the mode is null
     */
    public String[][] getScaffoldTreeChains(List<? extends MoleculeDataModel> aMoleculeList, ScaffoldGenerator.ScaffoldModeOption aScaffoldMode,
                                            boolean anIsParallelCalculation) throws NullPointerException {
        return this.getScaffoldTreeChains(aMoleculeList, aScaffoldMode, ScaffoldGraphCalculator.NO_RING_LIMIT, anIsParallelCalculation,
                () -> false, aNumber -> { });
    }
    //
    /**
     * Returns the scaffold tree chain of every given molecule for the given scaffold mode, see
     * {@link #getScaffoldTreeChains(List, boolean)}, except for the molecules with more rings than the given limit (see
     * {@link #countRings(MoleculeDataModel)}), which are never passed to the scaffold generator. The molecules not yet in
     * the cache are processed in one run, in parallel in the current fork-join pool if requested; the cancellation is
     * checked before every molecule, so that a cancelled calculation ends after the molecules in progress. Every
     * determined chain is put into the cache at once, so that a cancelled or failed calculation keeps what it determined
     * and the next call continues from there.
     *
     * @param aMoleculeList molecules (ARE NOT CHANGED)
     * @param aScaffoldMode scaffold mode of the generator
     * @param aMoleculeRingLimit largest number of rings of a molecule whose chain is determined, e.g.
     *                           {@link #NO_RING_LIMIT}
     * @param anIsParallelCalculation true: the molecules not yet in the cache are processed in parallel
     * @param anIsCancelled tells whether the calculation is cancelled; asked before every molecule, from several threads
     *                      if parallel
     * @param aProgressListener receives the number of finished molecules of the list, i.e. of those in the cache, left out
     *                          or determined now: once at the start and after every determined molecule, from several
     *                          threads if parallel, so that it should be fast and thread-safe
     * @return new array of the chain of every molecule in the order of the molecules: empty for a molecule without
     * scaffold (acyclic); null for a molecule whose scaffolds cannot be determined, a left out molecule, and a molecule
     * not determined because the calculation was cancelled
     * @throws NullPointerException if a parameter is null
     */
    public synchronized String[][] getScaffoldTreeChains(List<? extends MoleculeDataModel> aMoleculeList, ScaffoldGenerator.ScaffoldModeOption aScaffoldMode,
                                                         int aMoleculeRingLimit, boolean anIsParallelCalculation, BooleanSupplier anIsCancelled,
                                                         IntConsumer aProgressListener) throws NullPointerException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        Objects.requireNonNull(aScaffoldMode, "Given scaffold mode is null.");
        Objects.requireNonNull(anIsCancelled, "Given cancellation check is null.");
        Objects.requireNonNull(aProgressListener, "Given progress listener is null.");
        Cache tmpCache = this.getCache(aScaffoldMode);
        boolean[] tmpIsLeftOut = ScaffoldGraphCalculator.isLeftOut(aMoleculeList, aMoleculeRingLimit);
        List<MoleculeDataModel> tmpMissingList = new ArrayList<>();
        synchronized (tmpCache) {
            for (int i = 0; i < aMoleculeList.size(); i++) {
                if (!tmpIsLeftOut[i] && !tmpCache.chainOfMoleculeMap.containsKey(aMoleculeList.get(i))) {
                    tmpMissingList.add(aMoleculeList.get(i));
                }
            }
        }
        AtomicInteger tmpNumberOfFinished = new AtomicInteger(aMoleculeList.size() - tmpMissingList.size());
        aProgressListener.accept(tmpNumberOfFinished.get());
        ThreadLocal<ScaffoldGenerator> tmpGenerator = ThreadLocal.withInitial(() -> new CorrectedScaffoldGenerator(aScaffoldMode));
        IntStream tmpIndices = IntStream.range(0, tmpMissingList.size());
        (anIsParallelCalculation ? tmpIndices.parallel() : tmpIndices).forEach(k -> {
            if (anIsCancelled.getAsBoolean()) {
                return;
            }
            MoleculeDataModel tmpMolecule = tmpMissingList.get(k);
            String[] tmpChain = ScaffoldGraphCalculator.determineScaffoldTreeChain(tmpMolecule, tmpGenerator.get());
            synchronized (tmpCache) {
                tmpCache.chainOfMoleculeMap.put(tmpMolecule, tmpChain);
            }
            aProgressListener.accept(tmpNumberOfFinished.incrementAndGet());
        });
        String[][] tmpChains = new String[aMoleculeList.size()][];
        synchronized (tmpCache) {
            for (int i = 0; i < tmpChains.length; i++) {
                String[] tmpChain = tmpIsLeftOut[i] ? null : tmpCache.chainOfMoleculeMap.get(aMoleculeList.get(i));
                //copies, so that the cache cannot be changed
                tmpChains[i] = tmpChain == null ? null : tmpChain.clone();
            }
        }
        return tmpChains;
    }
    //
    /**
     * Returns the scaffold network of every given molecule (see {@link ScaffoldNetworkBuilder.MoleculeNetwork}): its
     * scaffold and all parent scaffolds that arise by removing one terminal ring at a time in every possible way, as
     * enumerated by {@link ScaffoldGenerator#generateScaffoldNetwork(IAtomContainer)} of the corrected generator, as
     * unique SMILES without stereochemistry like the scaffold tree chains. The enumeration grows exponentially with the
     * number of terminal rings, so that a molecule whose scaffold has more rings than the given limit (see
     * {@link ScaffoldNetworkBuilder#countRings(String)}) gets its scaffold tree chain instead, marked as reduced; so does a
     * molecule whose network cannot be enumerated, marked as failed. The networks are kept per molecule for the given limit, the chains are
     * taken from the cache of the scaffold tree. The scaffolds are not checked for validity. No molecule is left out.
     *
     * @param aMoleculeList molecules (ARE NOT CHANGED)
     * @param aNetworkRingLimit largest number of rings of a scaffold whose network is enumerated
     * @param anIsParallelCalculation true: the molecules not yet in the cache are processed in parallel
     * @return new array of the network of every molecule in the order of the molecules: without scaffolds for a molecule
     * without scaffold (acyclic), null for a molecule whose scaffolds cannot be determined
     * @throws NullPointerException if the molecule list is null
     */
    public ScaffoldNetworkBuilder.MoleculeNetwork[] getScaffoldNetworks(List<? extends MoleculeDataModel> aMoleculeList, int aNetworkRingLimit,
                                                                       boolean anIsParallelCalculation) throws NullPointerException {
        return this.getScaffoldNetworks(aMoleculeList, aNetworkRingLimit, ScaffoldGenerator.ScaffoldModeOption.SCAFFOLD, anIsParallelCalculation);
    }
    //
    /**
     * Returns the scaffold network of every given molecule for the given scaffold mode, see
     * {@link #getScaffoldNetworks(List, int, boolean)}; the chains are taken from the cache of the scaffold tree of the
     * same mode. No molecule is left out.
     *
     * @param aMoleculeList molecules (ARE NOT CHANGED)
     * @param aNetworkRingLimit largest number of rings of a scaffold whose network is enumerated
     * @param aScaffoldMode scaffold mode of the generator
     * @param anIsParallelCalculation true: the molecules not yet in the cache are processed in parallel
     * @return new array of the network of every molecule in the order of the molecules: without scaffolds for a molecule
     * without scaffold (acyclic), null for a molecule whose scaffolds cannot be determined
     * @throws NullPointerException if the molecule list or the mode is null
     */
    public ScaffoldNetworkBuilder.MoleculeNetwork[] getScaffoldNetworks(List<? extends MoleculeDataModel> aMoleculeList, int aNetworkRingLimit,
                                                                       ScaffoldGenerator.ScaffoldModeOption aScaffoldMode,
                                                                       boolean anIsParallelCalculation) throws NullPointerException {
        return this.getScaffoldNetworks(aMoleculeList, aNetworkRingLimit, aScaffoldMode, ScaffoldGraphCalculator.NO_RING_LIMIT, anIsParallelCalculation,
                () -> false, aNumber -> { });
    }
    //
    /**
     * Returns the scaffold network of every given molecule for the given scaffold mode, see
     * {@link #getScaffoldNetworks(List, int, boolean)}, except for the molecules with more rings than the given limit of
     * the molecules (see {@link #countRings(MoleculeDataModel)}), which are never passed to the scaffold generator. The
     * molecules without network in the cache are processed in one run like the chains (see
     * {@link #getScaffoldTreeChains(List, ScaffoldGenerator.ScaffoldModeOption, int, boolean, BooleanSupplier, IntConsumer)}):
     * the chain of a molecule is taken from the cache of the scaffold tree of the same mode or determined and added to
     * it, then its network is determined; the cancellation is checked before every molecule and before the enumeration of
     * its network, and every determined chain and network is put into the cache at once.
     *
     * @param aMoleculeList molecules (ARE NOT CHANGED)
     * @param aNetworkRingLimit largest number of rings of a scaffold whose network is enumerated
     * @param aScaffoldMode scaffold mode of the generator
     * @param aMoleculeRingLimit largest number of rings of a molecule whose network is determined, e.g.
     *                           {@link #NO_RING_LIMIT}
     * @param anIsParallelCalculation true: the molecules not yet in the cache are processed in parallel
     * @param anIsCancelled tells whether the calculation is cancelled; asked before every molecule, from several threads
     *                      if parallel
     * @param aProgressListener receives the number of finished molecules of the list, i.e. of those in the cache, left out
     *                          or determined now: once at the start and after every determined molecule, from several
     *                          threads if parallel, so that it should be fast and thread-safe
     * @return new array of the network of every molecule in the order of the molecules: without scaffolds for a molecule
     * without scaffold (acyclic); null for a molecule whose scaffolds cannot be determined, a left out molecule, and a
     * molecule not determined because the calculation was cancelled
     * @throws NullPointerException if a parameter is null
     */
    public synchronized ScaffoldNetworkBuilder.MoleculeNetwork[] getScaffoldNetworks(List<? extends MoleculeDataModel> aMoleculeList, int aNetworkRingLimit,
                                                                                    ScaffoldGenerator.ScaffoldModeOption aScaffoldMode, int aMoleculeRingLimit,
                                                                                    boolean anIsParallelCalculation, BooleanSupplier anIsCancelled,
                                                                                    IntConsumer aProgressListener) throws NullPointerException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        Objects.requireNonNull(aScaffoldMode, "Given scaffold mode is null.");
        Objects.requireNonNull(anIsCancelled, "Given cancellation check is null.");
        Objects.requireNonNull(aProgressListener, "Given progress listener is null.");
        Cache tmpCache = this.getCache(aScaffoldMode);
        boolean[] tmpIsLeftOut = ScaffoldGraphCalculator.isLeftOut(aMoleculeList, aMoleculeRingLimit);
        List<MoleculeDataModel> tmpMissingList = new ArrayList<>();
        synchronized (tmpCache) {
            if (aNetworkRingLimit != tmpCache.networkRingLimit) {
                tmpCache.networkOfMoleculeMap.clear();
                tmpCache.networkRingLimit = aNetworkRingLimit;
            }
            for (int i = 0; i < aMoleculeList.size(); i++) {
                if (!tmpIsLeftOut[i] && !tmpCache.networkOfMoleculeMap.containsKey(aMoleculeList.get(i))) {
                    tmpMissingList.add(aMoleculeList.get(i));
                }
            }
        }
        AtomicInteger tmpNumberOfFinished = new AtomicInteger(aMoleculeList.size() - tmpMissingList.size());
        aProgressListener.accept(tmpNumberOfFinished.get());
        ThreadLocal<ScaffoldGenerator> tmpGenerator = ThreadLocal.withInitial(() -> new CorrectedScaffoldGenerator(aScaffoldMode));
        IntStream tmpIndices = IntStream.range(0, tmpMissingList.size());
        (anIsParallelCalculation ? tmpIndices.parallel() : tmpIndices).forEach(k -> {
            if (anIsCancelled.getAsBoolean()) {
                return;
            }
            MoleculeDataModel tmpMolecule = tmpMissingList.get(k);
            boolean tmpIsChainCached;
            String[] tmpChain;
            synchronized (tmpCache) {
                tmpIsChainCached = tmpCache.chainOfMoleculeMap.containsKey(tmpMolecule);
                tmpChain = tmpCache.chainOfMoleculeMap.get(tmpMolecule);
            }
            if (!tmpIsChainCached) {
                tmpChain = ScaffoldGraphCalculator.determineScaffoldTreeChain(tmpMolecule, tmpGenerator.get());
                synchronized (tmpCache) {
                    tmpCache.chainOfMoleculeMap.put(tmpMolecule, tmpChain);
                }
                if (anIsCancelled.getAsBoolean()) {
                    return;
                }
            }
            ScaffoldNetworkBuilder.MoleculeNetwork tmpNetwork = ScaffoldGraphCalculator.determineScaffoldNetwork(tmpMolecule, tmpChain, aNetworkRingLimit,
                    tmpGenerator.get());
            synchronized (tmpCache) {
                tmpCache.networkOfMoleculeMap.put(tmpMolecule, tmpNetwork);
            }
            aProgressListener.accept(tmpNumberOfFinished.incrementAndGet());
        });
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = new ScaffoldNetworkBuilder.MoleculeNetwork[aMoleculeList.size()];
        synchronized (tmpCache) {
            for (int i = 0; i < tmpNetworks.length; i++) {
                tmpNetworks[i] = tmpIsLeftOut[i] ? null : tmpCache.networkOfMoleculeMap.get(aMoleculeList.get(i));
            }
        }
        return tmpNetworks;
    }
    //
    /**
     * Discards all cached scaffolds of all modes, e.g. when new molecules are imported. Does not wait for a running
     * calculation, whose results are not kept.
     */
    public void clear() {
        this.cacheMap = ScaffoldGraphCalculator.createCacheMap();
    }
    //
    /**
     * Returns the scaffold modes whose results are kept, the least recently used first.
     *
     * @return new list of the modes
     */
    public List<ScaffoldGenerator.ScaffoldModeOption> getCachedModes() {
        Map<ScaffoldGenerator.ScaffoldModeOption, Cache> tmpCacheMap = this.cacheMap;
        synchronized (tmpCacheMap) {
            return new ArrayList<>(tmpCacheMap.keySet());
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Returns the number of rings of the given molecule as the scaffold generator treats them: the circuit rank of its
     * structure, i.e. the number of its bonds minus the number of its atoms plus the number of its components, counted on
     * the ring closures of its unique SMILES (see {@link ScaffoldNetworkBuilder#countRings(String)}), so that the molecule
     * is neither parsed nor passed to the scaffold generator. Removing side chains and acyclic components does not change
     * the circuit rank, so that the scaffold of the molecule has the same number of rings, the number on which the
     * enumeration of its scaffold network depends (see {@link #getScaffoldNetworks(List, int, boolean)}), and every
     * scaffold of its scaffold tree chain has one ring fewer than the one before.
     *
     * @param aMolecule molecule
     * @return number of rings, 0 for an acyclic molecule
     * @throws NullPointerException if the molecule is null
     */
    public static int countRings(MoleculeDataModel aMolecule) throws NullPointerException {
        Objects.requireNonNull(aMolecule, "Given molecule is null.");
        return ScaffoldNetworkBuilder.countRings(aMolecule.getUniqueSmiles());
    }
    //
    /**
     * Returns the indices of the given molecules that have more rings than the given limit (see
     * {@link #countRings(MoleculeDataModel)}), whose scaffolds are not determined and which are left out of the scaffold
     * graph.
     *
     * @param aMoleculeList molecules
     * @param aMoleculeRingLimit largest number of rings of a molecule that is not left out
     * @return new array of the indices in ascending order
     * @throws NullPointerException if the list or a molecule is null
     */
    public static int[] getLeftOutIndices(List<? extends MoleculeDataModel> aMoleculeList, int aMoleculeRingLimit) throws NullPointerException {
        boolean[] tmpIsLeftOut = ScaffoldGraphCalculator.isLeftOut(aMoleculeList, aMoleculeRingLimit);
        return IntStream.range(0, tmpIsLeftOut.length).filter(i -> tmpIsLeftOut[i]).toArray();
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Returns the cache of the given mode in the current caches, a new one if there is none; the least recently used mode
     * is discarded if more than {@link #NUMBER_OF_CACHED_MODES} would be kept.
     *
     * @param aScaffoldMode scaffold mode
     * @return cache of the mode
     */
    private Cache getCache(ScaffoldGenerator.ScaffoldModeOption aScaffoldMode) {
        Map<ScaffoldGenerator.ScaffoldModeOption, Cache> tmpCacheMap = this.cacheMap;
        synchronized (tmpCacheMap) {
            return tmpCacheMap.computeIfAbsent(aScaffoldMode, aMode -> new Cache());
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private static methods" defaultstate="collapsed">
    /**
     * Determines the scaffold tree chain of the given molecule with the given generator: its scaffold and its parent
     * scaffolds as unique SMILES without stereochemistry; empty scaffolds (acyclic molecules) are left out.
     *
     * @param aMolecule molecule (IS NOT CHANGED, the generator works on a clone of its atom container)
     * @param aGenerator scaffold generator
     * @return unique SMILES of the scaffolds, empty without scaffold; null if they cannot be determined
     */
    static String[] determineScaffoldTreeChain(MoleculeDataModel aMolecule, ScaffoldGenerator aGenerator) {
        try {
            IAtomContainer tmpMolecule = aMolecule.getAtomContainer().clone();
            List<IAtomContainer> tmpScaffolds = aGenerator.applySchuffenhauerRules(tmpMolecule);
            List<String> tmpSmilesList = new ArrayList<>(tmpScaffolds.size());
            for (IAtomContainer tmpScaffold : tmpScaffolds) {
                if (tmpScaffold.isEmpty()) {
                    continue;
                }
                String tmpSmiles = ChemUtil.createUniqueSmiles(tmpScaffold, false);
                if (tmpSmiles == null) {
                    return null;
                }
                tmpSmilesList.add(tmpSmiles);
            }
            return tmpSmilesList.toArray(new String[0]);
        } catch (Exception anException) {
            ScaffoldGraphCalculator.LOGGER.log(Level.WARNING, String.format("The scaffolds of molecule %s could not be determined.",
                    aMolecule.getName()), anException);
            return null;
        }
    }
    //
    /**
     * Determines the scaffold network of the given molecule with the given generator, see {@link #getScaffoldNetworks}:
     * the scaffolds of the network of the generator as unique SMILES without stereochemistry, the scaffold of the
     * molecule first, nodes with the same unique SMILES merged; its scaffold tree chain instead if its scaffold has more
     * rings than the limit (reduction {@link ScaffoldNetworkBuilder.Reduction#RING_LIMIT}) or the network cannot be
     * enumerated (reduction {@link ScaffoldNetworkBuilder.Reduction#ENUMERATION_FAILED}).
     *
     * @param aMolecule molecule (IS NOT CHANGED, the generator works on a clone of its atom container)
     * @param aChain scaffold tree chain of the molecule, empty without scaffold, null if unknown
     * @param aRingLimit largest number of rings of a scaffold whose network is enumerated
     * @param aGenerator scaffold generator
     * @return network of the molecule, without scaffolds for an acyclic molecule; null if the chain is unknown
     */
    static ScaffoldNetworkBuilder.MoleculeNetwork determineScaffoldNetwork(MoleculeDataModel aMolecule, String[] aChain, int aRingLimit,
                                                                           ScaffoldGenerator aGenerator) {
        if (aChain == null) {
            return null;
        }
        if (aChain.length == 0) {
            return ScaffoldNetworkBuilder.MoleculeNetwork.ofChain(aChain, ScaffoldNetworkBuilder.Reduction.NONE);
        }
        if (ScaffoldNetworkBuilder.countRings(aChain[0]) > aRingLimit) {
            return ScaffoldNetworkBuilder.MoleculeNetwork.ofChain(aChain, ScaffoldNetworkBuilder.Reduction.RING_LIMIT);
        }
        try {
            List<NetworkNode<?>> tmpNodes = new ArrayList<>();
            for (Object tmpNode : aGenerator.generateScaffoldNetwork(aMolecule.getAtomContainer().clone()).getAllNodes()) {
                tmpNodes.add((NetworkNode<?>) tmpNode);
            }
            //unique SMILES of every node; the own scaffold, the only node without child, first
            Map<NetworkNode<?>, String> tmpSmilesOfNodeMap = new IdentityHashMap<>();
            Map<String, Integer> tmpIndexOfSmilesMap = new LinkedHashMap<>();
            tmpIndexOfSmilesMap.put(aChain[0], 0);
            boolean tmpIsOwnScaffoldFound = false;
            for (NetworkNode<?> tmpNode : tmpNodes) {
                String tmpSmiles = ChemUtil.createUniqueSmiles((IAtomContainer) tmpNode.getMolecule(), false);
                if (tmpSmiles == null || ((IAtomContainer) tmpNode.getMolecule()).isEmpty()) {
                    throw new IllegalStateException("A scaffold of the network has no unique SMILES.");
                }
                tmpSmilesOfNodeMap.put(tmpNode, tmpSmiles);
                tmpIndexOfSmilesMap.putIfAbsent(tmpSmiles, tmpIndexOfSmilesMap.size());
                tmpIsOwnScaffoldFound |= tmpSmiles.equals(aChain[0]);
            }
            if (!tmpIsOwnScaffoldFound) {
                throw new IllegalStateException("The scaffold of the network differs from the scaffold of the scaffold tree.");
            }
            List<Set<Integer>> tmpParentSets = new ArrayList<>(tmpIndexOfSmilesMap.size());
            for (int i = 0; i < tmpIndexOfSmilesMap.size(); i++) {
                tmpParentSets.add(new TreeSet<>());
            }
            for (NetworkNode<?> tmpNode : tmpNodes) {
                int tmpIndex = tmpIndexOfSmilesMap.get(tmpSmilesOfNodeMap.get(tmpNode));
                for (NetworkNode<?> tmpParent : tmpNode.getParents()) {
                    int tmpParentIndex = tmpIndexOfSmilesMap.get(tmpSmilesOfNodeMap.get(tmpParent));
                    if (tmpParentIndex != tmpIndex) {
                        tmpParentSets.get(tmpIndex).add(tmpParentIndex);
                    }
                }
            }
            int[][] tmpParentIndices = new int[tmpParentSets.size()][];
            for (int i = 0; i < tmpParentIndices.length; i++) {
                tmpParentIndices[i] = tmpParentSets.get(i).stream().mapToInt(Integer::intValue).toArray();
            }
            return new ScaffoldNetworkBuilder.MoleculeNetwork(tmpIndexOfSmilesMap.keySet().toArray(new String[0]), tmpParentIndices,
                    ScaffoldNetworkBuilder.Reduction.NONE);
        } catch (Exception anException) {
            ScaffoldGraphCalculator.LOGGER.log(Level.WARNING, String.format("The scaffold network of molecule %s could not be enumerated;"
                    + " its scaffold tree chain is used instead.", aMolecule.getName()), anException);
            return ScaffoldNetworkBuilder.MoleculeNetwork.ofChain(aChain, ScaffoldNetworkBuilder.Reduction.ENUMERATION_FAILED);
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Creates an empty map of the caches by scaffold mode that keeps the {@link #NUMBER_OF_CACHED_MODES} most recently
     * used modes.
     *
     * @return new map with access order
     */
    private static Map<ScaffoldGenerator.ScaffoldModeOption, Cache> createCacheMap() {
        return new LinkedHashMap<>(8, 0.75f, true) {
            @Override
            protected boolean removeEldestEntry(Map.Entry<ScaffoldGenerator.ScaffoldModeOption, Cache> anEldest) {
                return this.size() > ScaffoldGraphCalculator.NUMBER_OF_CACHED_MODES;
            }
        };
    }
    //
    /**
     * Returns for every given molecule whether it has more rings than the given limit (see
     * {@link #countRings(MoleculeDataModel)}).
     *
     * @param aMoleculeList molecules
     * @param aMoleculeRingLimit largest number of rings of a molecule that is not left out
     * @return new array, true for a left out molecule
     * @throws NullPointerException if the list or a molecule is null
     */
    private static boolean[] isLeftOut(List<? extends MoleculeDataModel> aMoleculeList, int aMoleculeRingLimit) throws NullPointerException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        boolean[] tmpIsLeftOut = new boolean[aMoleculeList.size()];
        for (int i = 0; i < tmpIsLeftOut.length; i++) {
            tmpIsLeftOut[i] = ScaffoldGraphCalculator.countRings(aMoleculeList.get(i)) > aMoleculeRingLimit;
        }
        return tmpIsLeftOut;
    }
    //</editor-fold>
}
