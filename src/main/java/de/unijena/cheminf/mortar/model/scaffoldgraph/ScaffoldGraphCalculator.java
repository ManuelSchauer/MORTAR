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
 * {@link #clear()}. The calculating methods are synchronized,
 * since the calculations run in background threads; {@link #clear()} is not, so that it never waits for a running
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
    //</editor-fold>
    //
    //<editor-fold desc="private static final class Cache" defaultstate="collapsed">
    /**
     * Cached results of one scaffold mode; the caches of all modes are replaced as a whole by {@link #clear()}, so that a
     * running calculation that still writes into a replaced cache does not affect the new ones.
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
     * {@link ScaffoldValidity}).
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
     * {@link #getScaffoldTreeChains(List, boolean)}.
     *
     * @param aMoleculeList molecules (ARE NOT CHANGED)
     * @param aScaffoldMode scaffold mode of the generator
     * @param anIsParallelCalculation true: the molecules not yet in the cache are processed in parallel
     * @return new array of the chain of every molecule in the order of the molecules: empty for a molecule without
     * scaffold (acyclic), null for a molecule whose scaffolds cannot be determined
     * @throws NullPointerException if the molecule list or the mode is null
     */
    public synchronized String[][] getScaffoldTreeChains(List<? extends MoleculeDataModel> aMoleculeList, ScaffoldGenerator.ScaffoldModeOption aScaffoldMode,
                                                         boolean anIsParallelCalculation) throws NullPointerException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        Objects.requireNonNull(aScaffoldMode, "Given scaffold mode is null.");
        String[][] tmpChains = ScaffoldGraphCalculator.getChains(this.getCache(aScaffoldMode), aScaffoldMode, aMoleculeList, anIsParallelCalculation);
        //copies, so that the cache cannot be changed
        for (int i = 0; i < tmpChains.length; i++) {
            tmpChains[i] = tmpChains[i] == null ? null : tmpChains[i].clone();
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
     * taken from the cache of the scaffold tree. The scaffolds are not checked for validity.
     *
     * @param aMoleculeList molecules (ARE NOT CHANGED)
     * @param aRingLimit largest number of rings of a scaffold whose network is enumerated
     * @param anIsParallelCalculation true: the molecules not yet in the cache are processed in parallel
     * @return new array of the network of every molecule in the order of the molecules: without scaffolds for a molecule
     * without scaffold (acyclic), null for a molecule whose scaffolds cannot be determined
     * @throws NullPointerException if the molecule list is null
     */
    public ScaffoldNetworkBuilder.MoleculeNetwork[] getScaffoldNetworks(List<? extends MoleculeDataModel> aMoleculeList, int aRingLimit,
                                                                       boolean anIsParallelCalculation) throws NullPointerException {
        return this.getScaffoldNetworks(aMoleculeList, aRingLimit, ScaffoldGenerator.ScaffoldModeOption.SCAFFOLD, anIsParallelCalculation);
    }
    //
    /**
     * Returns the scaffold network of every given molecule for the given scaffold mode, see
     * {@link #getScaffoldNetworks(List, int, boolean)}; the chains are taken from the cache of the scaffold tree of the
     * same mode.
     *
     * @param aMoleculeList molecules (ARE NOT CHANGED)
     * @param aRingLimit largest number of rings of a scaffold whose network is enumerated
     * @param aScaffoldMode scaffold mode of the generator
     * @param anIsParallelCalculation true: the molecules not yet in the cache are processed in parallel
     * @return new array of the network of every molecule in the order of the molecules: without scaffolds for a molecule
     * without scaffold (acyclic), null for a molecule whose scaffolds cannot be determined
     * @throws NullPointerException if the molecule list or the mode is null
     */
    public synchronized ScaffoldNetworkBuilder.MoleculeNetwork[] getScaffoldNetworks(List<? extends MoleculeDataModel> aMoleculeList, int aRingLimit,
                                                                                    ScaffoldGenerator.ScaffoldModeOption aScaffoldMode,
                                                                                    boolean anIsParallelCalculation) throws NullPointerException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        Objects.requireNonNull(aScaffoldMode, "Given scaffold mode is null.");
        Cache tmpCache = this.getCache(aScaffoldMode);
        if (aRingLimit != tmpCache.networkRingLimit) {
            tmpCache.networkOfMoleculeMap.clear();
            tmpCache.networkRingLimit = aRingLimit;
        }
        String[][] tmpChains = ScaffoldGraphCalculator.getChains(tmpCache, aScaffoldMode, aMoleculeList, anIsParallelCalculation);
        List<Integer> tmpMissingList = new ArrayList<>();
        for (int i = 0; i < aMoleculeList.size(); i++) {
            if (!tmpCache.networkOfMoleculeMap.containsKey(aMoleculeList.get(i))) {
                tmpMissingList.add(i);
            }
        }
        if (!tmpMissingList.isEmpty()) {
            ScaffoldNetworkBuilder.MoleculeNetwork[] tmpDetermined = new ScaffoldNetworkBuilder.MoleculeNetwork[tmpMissingList.size()];
            ThreadLocal<ScaffoldGenerator> tmpGenerator = ThreadLocal.withInitial(() -> new CorrectedScaffoldGenerator(aScaffoldMode));
            IntStream tmpIndices = IntStream.range(0, tmpDetermined.length);
            (anIsParallelCalculation ? tmpIndices.parallel() : tmpIndices).forEach(k -> {
                int i = tmpMissingList.get(k);
                tmpDetermined[k] = ScaffoldGraphCalculator.determineScaffoldNetwork(aMoleculeList.get(i), tmpChains[i], aRingLimit, tmpGenerator.get());
            });
            for (int k = 0; k < tmpDetermined.length; k++) {
                tmpCache.networkOfMoleculeMap.put(aMoleculeList.get(tmpMissingList.get(k)), tmpDetermined[k]);
            }
        }
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = new ScaffoldNetworkBuilder.MoleculeNetwork[aMoleculeList.size()];
        for (int i = 0; i < tmpNetworks.length; i++) {
            tmpNetworks[i] = tmpCache.networkOfMoleculeMap.get(aMoleculeList.get(i));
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
     * Returns the scaffold tree chains of the given molecules, from the cache or determined now and added to it.
     *
     * @param aCache cache to read from and write to
     * @param aScaffoldMode scaffold mode of the cache
     * @param aMoleculeList molecules
     * @param anIsParallelCalculation true: the missing molecules are processed in parallel, each thread with its own
     *                                generator
     * @return unique SMILES of the chain of every molecule in the order of the molecules, null for a molecule whose
     * scaffolds cannot be determined; the arrays of the cache, not copies
     */
    private static String[][] getChains(Cache aCache, ScaffoldGenerator.ScaffoldModeOption aScaffoldMode, List<? extends MoleculeDataModel> aMoleculeList,
                                        boolean anIsParallelCalculation) {
        List<MoleculeDataModel> tmpMissingList = new ArrayList<>();
        for (MoleculeDataModel tmpMolecule : aMoleculeList) {
            if (!aCache.chainOfMoleculeMap.containsKey(tmpMolecule)) {
                tmpMissingList.add(tmpMolecule);
            }
        }
        if (!tmpMissingList.isEmpty()) {
            String[][] tmpDetermined = new String[tmpMissingList.size()][];
            ThreadLocal<ScaffoldGenerator> tmpGenerator = ThreadLocal.withInitial(() -> new CorrectedScaffoldGenerator(aScaffoldMode));
            IntStream tmpIndices = IntStream.range(0, tmpDetermined.length);
            (anIsParallelCalculation ? tmpIndices.parallel() : tmpIndices).forEach(i ->
                    tmpDetermined[i] = ScaffoldGraphCalculator.determineScaffoldTreeChain(tmpMissingList.get(i), tmpGenerator.get()));
            for (int i = 0; i < tmpDetermined.length; i++) {
                aCache.chainOfMoleculeMap.put(tmpMissingList.get(i), tmpDetermined[i]);
            }
        }
        String[][] tmpChains = new String[aMoleculeList.size()][];
        for (int i = 0; i < tmpChains.length; i++) {
            tmpChains[i] = aCache.chainOfMoleculeMap.get(aMoleculeList.get(i));
        }
        return tmpChains;
    }
    //</editor-fold>
}
