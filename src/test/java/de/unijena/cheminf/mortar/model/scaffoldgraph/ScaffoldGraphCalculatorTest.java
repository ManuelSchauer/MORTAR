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
import de.unijena.cheminf.mortar.model.fragmentation.algorithm.ScaffoldGeneratorFragmenter;
import de.unijena.cheminf.mortar.model.util.ChemUtil;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Objects;
import java.util.Queue;
import java.util.Set;
import java.util.concurrent.ConcurrentLinkedQueue;
import java.util.concurrent.ForkJoinPool;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.stream.IntStream;

/**
 * Tests the scaffold graph calculator (see {@link ScaffoldGraphCalculator}): the scaffold tree chains equal the
 * fragments of the "Scaffold Generator" fragmenter of MORTAR in its default settings, the caches return copies and the
 * same results in parallel, the molecules are not changed, the scaffold networks follow the ring limit, a cancelled
 * calculation keeps what it determined, and the progress is reported once per molecule.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
class ScaffoldGraphCalculatorTest {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Test molecules without amide nitrogen that loses its acyl group: salicin, flavone, quercetin, coumarin, caffeine,
     * a morphinan skeleton, 4-(4-biphenylyl)piperidine and hexane (acyclic).
     */
    private static final String[] SMILES_ARRAY = {"OCC1OC(Oc2ccccc2CO)C(O)C(O)C1O", "O=c1cc(-c2ccccc2)oc2ccccc12",
            "O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12", "O=c1ccc2ccccc2o1", "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
            "CN1CCC23C4Oc5c(O)ccc(CC1C2C=CC4O)c35", "c1ccc(cc1)-c1ccc(cc1)C1CCNCC1", "CCCCCC"};
    //</editor-fold>
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    ScaffoldGraphCalculatorTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Tests that the scaffold tree chain of every test molecule equals the fragments of the "Scaffold Generator"
     * fragmenter in its default settings (Schuffenhauer scaffold tree, scaffolds only, unique SMILES without
     * stereochemistry), with the scaffold of the molecule first and one ring fewer from scaffold to scaffold; the acyclic
     * molecule has an empty chain.
     *
     * @throws Exception if a structure cannot be parsed or fragmented
     */
    @Test
    void testChainsEqualFragmenter() throws Exception {
        List<MoleculeDataModel> tmpMolecules = ScaffoldGraphCalculatorTest.createMolecules();
        String[][] tmpChains = new ScaffoldGraphCalculator().getScaffoldTreeChains(tmpMolecules, false);
        ScaffoldGeneratorFragmenter tmpFragmenter = new ScaffoldGeneratorFragmenter();
        for (int i = 0; i < tmpMolecules.size(); i++) {
            IAtomContainer tmpMolecule = tmpMolecules.get(i).getAtomContainer();
            if (tmpFragmenter.shouldBePreprocessed(tmpMolecule)) {
                tmpMolecule = tmpFragmenter.applyPreprocessing(tmpMolecule);
            }
            Set<String> tmpFragments = new HashSet<>();
            if (tmpFragmenter.canBeFragmented(tmpMolecule)) {
                for (IAtomContainer tmpFragment : tmpFragmenter.fragmentMolecule(tmpMolecule)) {
                    if (!tmpFragment.isEmpty()) {
                        tmpFragments.add(ChemUtil.createUniqueSmiles(tmpFragment, false));
                    }
                }
            }
            Assertions.assertNotNull(tmpChains[i], ScaffoldGraphCalculatorTest.SMILES_ARRAY[i]);
            Assertions.assertEquals(tmpFragments, new HashSet<>(Arrays.asList(tmpChains[i])), ScaffoldGraphCalculatorTest.SMILES_ARRAY[i]);
            for (int j = 1; j < tmpChains[i].length; j++) {
                Assertions.assertEquals(ScaffoldNetworkBuilder.countRings(tmpChains[i][j - 1]) - 1, ScaffoldNetworkBuilder.countRings(tmpChains[i][j]),
                        Arrays.toString(tmpChains[i]));
            }
        }
        Assertions.assertEquals(0, tmpChains[tmpChains.length - 1].length);
        Assertions.assertEquals(3, tmpChains[1].length);
    }
    //
    /**
     * Tests the caches: a repeated request, also in parallel, returns the same chains and networks; the returned chains
     * are copies, so that changing them does not change the cache; after clearing, the same results are determined
     * again.
     */
    @Test
    void testCachesAndCopies() {
        List<MoleculeDataModel> tmpMolecules = ScaffoldGraphCalculatorTest.createMolecules();
        ScaffoldGraphCalculator tmpCalculator = new ScaffoldGraphCalculator();
        String[][] tmpFirst = tmpCalculator.getScaffoldTreeChains(tmpMolecules, false);
        String tmpScaffold = tmpFirst[1][0];
        tmpFirst[1][0] = "changed";
        String[][] tmpSecond = tmpCalculator.getScaffoldTreeChains(tmpMolecules, true);
        Assertions.assertEquals(tmpScaffold, tmpSecond[1][0]);
        tmpFirst[1][0] = tmpScaffold;
        Assertions.assertArrayEquals(tmpFirst, tmpSecond);
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = tmpCalculator.getScaffoldNetworks(tmpMolecules, 10, false);
        Assertions.assertSame(tmpNetworks[1], tmpCalculator.getScaffoldNetworks(tmpMolecules, 10, true)[1]);
        tmpCalculator.clear();
        Assertions.assertArrayEquals(tmpFirst, tmpCalculator.getScaffoldTreeChains(tmpMolecules, true));
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpParallel = tmpCalculator.getScaffoldNetworks(tmpMolecules, 10, true);
        for (int i = 0; i < tmpNetworks.length; i++) {
            Assertions.assertArrayEquals(tmpNetworks[i].scaffolds(), tmpParallel[i].scaffolds());
            Assertions.assertArrayEquals(tmpNetworks[i].parentIndices(), tmpParallel[i].parentIndices());
        }
    }
    //
    /**
     * Tests that the molecules are not changed: molecules that keep their atom container keep its unique SMILES with
     * stereochemistry, its atoms with their atom types, hybridisations and aromaticity flags and its bonds.
     *
     * @throws Exception if a structure cannot be parsed
     */
    @Test
    void testMoleculesAreNotChanged() throws Exception {
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>();
        List<String> tmpStatesBefore = new ArrayList<>();
        //with an amide nitrogen, whose hybridisation the corrected generator resets
        for (String tmpSmiles : List.of("CN1CCC23C4Oc5c(O)ccc(CC1C2C=CC4O)c35", "O=C(N1CCCCC1)c1ccccc1", "O=c1cc(-c2ccccc2)oc2ccccc12")) {
            MoleculeDataModel tmpMolecule = new MoleculeDataModel(ChemUtil.parseSmilesToAtomContainer(tmpSmiles, true, true), true);
            tmpMolecules.add(tmpMolecule);
            tmpStatesBefore.add(ScaffoldGraphCalculatorTest.describe(tmpMolecule.getAtomContainer()));
        }
        ScaffoldGraphCalculator tmpCalculator = new ScaffoldGraphCalculator();
        tmpCalculator.getScaffoldTreeChains(tmpMolecules, false);
        tmpCalculator.getScaffoldNetworks(tmpMolecules, 10, true);
        for (int i = 0; i < tmpMolecules.size(); i++) {
            Assertions.assertEquals(tmpStatesBefore.get(i), ScaffoldGraphCalculatorTest.describe(tmpMolecules.get(i).getAtomContainer()));
        }
    }
    //
    /**
     * Tests the scaffold networks: with a ring limit below the number of rings of the scaffold, a molecule gets its
     * scaffold tree chain, marked as reduced; otherwise its whole network, its own scaffold first, which contains its
     * chain; the acyclic molecule has an empty network that is not reduced.
     */
    @Test
    void testNetworksAndRingLimit() {
        List<MoleculeDataModel> tmpMolecules = ScaffoldGraphCalculatorTest.createMolecules();
        ScaffoldGraphCalculator tmpCalculator = new ScaffoldGraphCalculator();
        String[][] tmpChains = tmpCalculator.getScaffoldTreeChains(tmpMolecules, false);
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpLimited = tmpCalculator.getScaffoldNetworks(tmpMolecules, 2, false);
        //flavone: three rings, more than the limit
        Assertions.assertTrue(tmpLimited[1].isReduced());
        Assertions.assertArrayEquals(tmpChains[1], tmpLimited[1].scaffolds());
        //coumarin: two rings
        Assertions.assertFalse(tmpLimited[3].isReduced());
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = tmpCalculator.getScaffoldNetworks(tmpMolecules, 10, false);
        for (int i = 0; i < tmpMolecules.size(); i++) {
            Assertions.assertFalse(tmpNetworks[i].isReduced(), ScaffoldGraphCalculatorTest.SMILES_ARRAY[i]);
            Assertions.assertTrue(new HashSet<>(Arrays.asList(tmpNetworks[i].scaffolds())).containsAll(Arrays.asList(tmpChains[i])));
            if (tmpChains[i].length > 0) {
                Assertions.assertEquals(tmpChains[i][0], tmpNetworks[i].scaffolds()[0]);
            }
        }
        //flavone: benzopyranone and phenylpyranone both arise from flavone; benzene, pyranone and the two of them
        Assertions.assertEquals(5, tmpNetworks[1].scaffolds().length);
        Assertions.assertEquals(2, tmpNetworks[1].parentIndices()[0].length);
        Assertions.assertEquals(0, tmpNetworks[tmpNetworks.length - 1].scaffolds().length);
        Assertions.assertThrows(NullPointerException.class, () -> tmpCalculator.getScaffoldNetworks(null, 10, false));
        Assertions.assertThrows(NullPointerException.class, () -> tmpCalculator.getScaffoldTreeChains(null, false));
    }
    //
    /**
     * Tests that a cancelled calculation keeps what it determined: cancelled after three molecules, the chains of these
     * three are returned and cached, the others are null; the next call starts with the three as finished and returns the
     * same chains as a calculation that was not cancelled. The same holds for the networks, whose chains are cached for
     * the tree as well; a calculation cancelled from the start determines nothing.
     */
    @Test
    void testCancelKeepsFinishedMolecules() {
        List<MoleculeDataModel> tmpMolecules = ScaffoldGraphCalculatorTest.createMolecules();
        String[][] tmpExpected = new ScaffoldGraphCalculator().getScaffoldTreeChains(tmpMolecules, false);
        ScaffoldGraphCalculator tmpCalculator = new ScaffoldGraphCalculator();
        AtomicBoolean tmpIsCancelled = new AtomicBoolean();
        String[][] tmpCancelled = tmpCalculator.getScaffoldTreeChains(tmpMolecules, ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE, ScaffoldGraphCalculator.NO_RING_LIMIT,
                false, tmpIsCancelled::get, aNumber -> tmpIsCancelled.set(aNumber >= 3));
        for (int i = 0; i < tmpMolecules.size(); i++) {
            Assertions.assertArrayEquals(i < 3 ? tmpExpected[i] : null, tmpCancelled[i], "m" + i);
        }
        List<Integer> tmpProgress = new ArrayList<>();
        String[][] tmpContinued = tmpCalculator.getScaffoldTreeChains(tmpMolecules, ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE, ScaffoldGraphCalculator.NO_RING_LIMIT,
                false, () -> false, tmpProgress::add);
        Assertions.assertEquals(IntStream.rangeClosed(3, tmpMolecules.size()).boxed().toList(), tmpProgress);
        Assertions.assertArrayEquals(tmpExpected, tmpContinued);
        //networks: cancelled after two molecules, whose chains and networks are kept
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpExpectedNetworks = new ScaffoldGraphCalculator().getScaffoldNetworks(tmpMolecules, 10, false);
        ScaffoldGraphCalculator tmpNetworkCalculator = new ScaffoldGraphCalculator();
        tmpIsCancelled.set(false);
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpCancelledNetworks = tmpNetworkCalculator.getScaffoldNetworks(tmpMolecules, 10,
                ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE, ScaffoldGraphCalculator.NO_RING_LIMIT, false, tmpIsCancelled::get, aNumber -> tmpIsCancelled.set(aNumber >= 2));
        for (int i = 0; i < tmpMolecules.size(); i++) {
            Assertions.assertEquals(i < 2 ? tmpExpectedNetworks[i] : null, tmpCancelledNetworks[i], "m" + i);
        }
        tmpProgress.clear();
        tmpNetworkCalculator.getScaffoldTreeChains(tmpMolecules, ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE, ScaffoldGraphCalculator.NO_RING_LIMIT, false,
                () -> true, tmpProgress::add);
        Assertions.assertEquals(List.of(2), tmpProgress);
        tmpProgress.clear();
        Assertions.assertArrayEquals(tmpExpectedNetworks, tmpNetworkCalculator.getScaffoldNetworks(tmpMolecules, 10, ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE,
                ScaffoldGraphCalculator.NO_RING_LIMIT, false, () -> false, tmpProgress::add));
        Assertions.assertEquals(IntStream.rangeClosed(2, tmpMolecules.size()).boxed().toList(), tmpProgress);
        //cancelled from the start: nothing is determined or cached
        ScaffoldGraphCalculator tmpUnusedCalculator = new ScaffoldGraphCalculator();
        Assertions.assertTrue(Arrays.stream(tmpUnusedCalculator.getScaffoldTreeChains(tmpMolecules, ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE,
                ScaffoldGraphCalculator.NO_RING_LIMIT, true, () -> true, aNumber -> { })).allMatch(Objects::isNull));
        tmpProgress.clear();
        tmpUnusedCalculator.getScaffoldTreeChains(tmpMolecules, ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE, ScaffoldGraphCalculator.NO_RING_LIMIT, false, () -> true,
                tmpProgress::add);
        Assertions.assertEquals(List.of(0), tmpProgress);
    }
    //
    /**
     * Tests the one parallel run in a fork-join pool of four threads, as the scaffold graph window runs it: the progress
     * listener receives every number of finished molecules from 0 to the number of molecules exactly once, and the
     * chains and networks equal those of a sequential calculation.
     *
     * @throws Exception if the pool fails
     */
    @Test
    void testParallelRunAndProgress() throws Exception {
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>();
        for (int k = 0; k < 20; k++) {
            tmpMolecules.addAll(ScaffoldGraphCalculatorTest.createMolecules());
        }
        String[][] tmpSequentialChains = new ScaffoldGraphCalculator().getScaffoldTreeChains(tmpMolecules, false);
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpSequentialNetworks = new ScaffoldGraphCalculator().getScaffoldNetworks(tmpMolecules, 10, false);
        ForkJoinPool tmpPool = new ForkJoinPool(4);
        try {
            ScaffoldGraphCalculator tmpCalculator = new ScaffoldGraphCalculator();
            Queue<Integer> tmpChainProgress = new ConcurrentLinkedQueue<>();
            String[][] tmpChains = tmpPool.submit(() -> tmpCalculator.getScaffoldTreeChains(tmpMolecules, ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE,
                    ScaffoldGraphState.MOLECULE_RING_LIMIT, true, () -> false, tmpChainProgress::add)).get();
            Assertions.assertArrayEquals(tmpSequentialChains, tmpChains);
            Assertions.assertEquals(IntStream.rangeClosed(0, tmpMolecules.size()).boxed().toList(), tmpChainProgress.stream().sorted().toList());
            Queue<Integer> tmpNetworkProgress = new ConcurrentLinkedQueue<>();
            ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = tmpPool.submit(() -> tmpCalculator.getScaffoldNetworks(tmpMolecules, 10,
                    ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE, ScaffoldGraphState.MOLECULE_RING_LIMIT, true, () -> false, tmpNetworkProgress::add)).get();
            Assertions.assertArrayEquals(tmpSequentialNetworks, tmpNetworks);
            Assertions.assertEquals(IntStream.rangeClosed(0, tmpMolecules.size()).boxed().toList(), tmpNetworkProgress.stream().sorted().toList());
        } finally {
            tmpPool.shutdown();
        }
        Assertions.assertThrows(NullPointerException.class, () -> new ScaffoldGraphCalculator().getScaffoldTreeChains(tmpMolecules,
                ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE, 1, false, null, aNumber -> { }));
        Assertions.assertThrows(NullPointerException.class, () -> new ScaffoldGraphCalculator().getScaffoldNetworks(tmpMolecules, 10,
                ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE, 1, false, () -> false, null));
    }
    //
    /**
     * Creates the test molecules from their SMILES, named "m0", "m1" and so on.
     *
     * @return new list of the molecules
     */
    private static List<MoleculeDataModel> createMolecules() {
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>();
        for (int i = 0; i < ScaffoldGraphCalculatorTest.SMILES_ARRAY.length; i++) {
            tmpMolecules.add(new MoleculeDataModel(ScaffoldGraphCalculatorTest.SMILES_ARRAY[i], "m" + i, new HashMap<>()));
        }
        return tmpMolecules;
    }
    //
    /**
     * Describes the state of a structure that the scaffold generator could change: its unique SMILES with
     * stereochemistry, the atom type, hybridisation, aromaticity flag and implicit hydrogen count of every atom, and its
     * number of bonds.
     *
     * @param aMolecule structure
     * @return description
     */
    private static String describe(IAtomContainer aMolecule) {
        StringBuilder tmpBuilder = new StringBuilder(ChemUtil.createUniqueSmiles(aMolecule, true));
        for (IAtom tmpAtom : aMolecule.atoms()) {
            tmpBuilder.append(';').append(tmpAtom.getAtomTypeName()).append(',').append(tmpAtom.getHybridization()).append(',')
                    .append(tmpAtom.isAromatic()).append(',').append(tmpAtom.getImplicitHydrogenCount());
        }
        return tmpBuilder.append(';').append(aMolecule.getBondCount()).toString();
    }
}
