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

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.openscience.cdk.graph.ConnectivityChecker;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.tools.scaffold.ScaffoldGenerator;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.stream.IntStream;

/**
 * Tests the limit of the number of rings of a molecule of the scaffold graph: the cheap ring count of a molecule (see
 * {@link ScaffoldGraphCalculator#countRings(MoleculeDataModel)}) agrees with the circuit rank of its structure and with
 * the ring count of its scaffold, on which the network rule depends, and bounds the length of its scaffold tree chain;
 * molecules with more rings are left out of the tree, the network and the network of one scaffold and counted like the
 * molecules without valid scaffold; without left out molecule, the results equal those without limit.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
class ScaffoldGraphRingLimitTest {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Test molecules of the limit with their number of rings: benzene (1), flavone (3), a gonane skeleton (4), hexane
     * (0, acyclic) and coumarin (2).
     */
    private static final String[] LIMIT_SMILES_ARRAY = {"c1ccccc1", "O=c1cc(-c2ccccc2)oc2ccccc12", "CC12CCC3C(CCC4CCCCC34C)C1CCC2", "CCCCCC",
            "O=c1ccc2ccccc2o1"};
    //</editor-fold>
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    ScaffoldGraphRingLimitTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Tests the cheap ring count of a molecule: it equals the expected number of rings and the circuit rank of the atom
     * container (bonds minus atoms plus components), also for brackets with digits, two components and a macrocycle; it
     * equals the ring count of the scaffold, the first scaffold of the chain, and is at least the length of the chain,
     * which is shorter for bridged ring systems that the generator does not dismantle.
     *
     * @throws Exception if a structure cannot be parsed
     */
    @Test
    void testCountRings() throws Exception {
        //SMILES, number of rings, length of the scaffold tree chain
        Object[][] tmpCases = {
                {"CCCCCC", 0, 0},
                {"c1ccccc1", 1, 1},
                {"[13CH3]c1cc[nH]c1", 1, 1},
                {"C1CCCCCCCCCCC1", 1, 1},
                {"O=c1ccc2ccccc2o1", 2, 2},
                {"c1ccccc1.C1CCCCC1", 2, 2},
                {"[Na+].[O-]C(=O)c1ccccc1", 1, 1},
                {"C1CC2CCC1CC2", 2, 1},
                {"C1C2CC3CC1CC(C2)C3", 3, 1},
                {"O=c1cc(-c2ccccc2)oc2ccccc12", 3, 3},
                {"CC12CCC3C(CCC4CCCCC34C)C1CCC2", 4, 4}};
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>();
        for (Object[] tmpCase : tmpCases) {
            tmpMolecules.add(new MoleculeDataModel(ChemUtil.parseSmilesToAtomContainer((String) tmpCase[0], true, true), false));
        }
        String[][] tmpChains = new ScaffoldGraphCalculator().getScaffoldTreeChains(tmpMolecules, false);
        for (int i = 0; i < tmpCases.length; i++) {
            String tmpName = (String) tmpCases[i][0];
            int tmpRings = ScaffoldGraphCalculator.countRings(tmpMolecules.get(i));
            Assertions.assertEquals(tmpCases[i][1], tmpRings, tmpName);
            IAtomContainer tmpStructure = tmpMolecules.get(i).getAtomContainer();
            int tmpCircuitRank = tmpStructure.getBondCount() - tmpStructure.getAtomCount()
                    + ConnectivityChecker.partitionIntoMolecules(tmpStructure).getAtomContainerCount();
            Assertions.assertEquals(tmpCircuitRank, tmpRings, tmpName);
            Assertions.assertNotNull(tmpChains[i], tmpName);
            Assertions.assertEquals(tmpCases[i][2], tmpChains[i].length, tmpName);
            Assertions.assertTrue(tmpChains[i].length <= tmpRings, tmpName);
            if (tmpChains[i].length > 0) {
                Assertions.assertEquals(tmpRings, ScaffoldNetworkBuilder.countRings(tmpChains[i][0]), tmpName);
            }
        }
        Assertions.assertThrows(NullPointerException.class, () -> ScaffoldGraphCalculator.countRings(null));
    }
    //
    /**
     * Tests the limit in the scaffold tree: the molecules with more rings are left out, get no chain and are never passed
     * to the generator, i.e. not cached, so that a later call without limit determines only them; the tree counts them
     * for the number of molecules, names them as left out and contains none of them.
     */
    @Test
    void testLimitInTree() {
        List<MoleculeDataModel> tmpMolecules = ScaffoldGraphRingLimitTest.createMolecules();
        Assertions.assertArrayEquals(new int[] {1, 2}, ScaffoldGraphCalculator.getLeftOutIndices(tmpMolecules, 2));
        Assertions.assertArrayEquals(new int[] {2}, ScaffoldGraphCalculator.getLeftOutIndices(tmpMolecules, 3));
        Assertions.assertArrayEquals(new int[0], ScaffoldGraphCalculator.getLeftOutIndices(tmpMolecules, ScaffoldGraphState.MOLECULE_RING_LIMIT));
        ScaffoldGraphCalculator tmpCalculator = new ScaffoldGraphCalculator();
        List<Integer> tmpProgress = new ArrayList<>();
        String[][] tmpChains = tmpCalculator.getScaffoldTreeChains(tmpMolecules, ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE, 2, false, () -> false, tmpProgress::add);
        Assertions.assertNull(tmpChains[1]);
        Assertions.assertNull(tmpChains[2]);
        Assertions.assertNotNull(tmpChains[0]);
        Assertions.assertEquals(0, tmpChains[3].length);
        //the two left out molecules count as finished from the start, then one per determined molecule
        Assertions.assertEquals(List.of(2, 3, 4, 5), tmpProgress);
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(tmpChains, ScaffoldGraphCalculator.getLeftOutIndices(tmpMolecules, 2), ScaffoldValidity::isValid);
        Assertions.assertArrayEquals(new int[] {1, 2}, tmpTree.getLeftOutMoleculeIndices());
        Assertions.assertArrayEquals(new int[] {3}, tmpTree.getAcyclicMoleculeIndices());
        Assertions.assertEquals(0, tmpTree.getMoleculeIndicesWithoutValidScaffold().length);
        Assertions.assertEquals(5, tmpTree.getNumberOfMolecules());
        for (ScaffoldTree.Node tmpNode : tmpTree.getNodes()) {
            Assertions.assertTrue(Arrays.stream(tmpNode.moleculeIndices()).noneMatch(anIndex -> anIndex == 1 || anIndex == 2), tmpNode.smiles());
        }
        Assertions.assertArrayEquals(new int[] {1, 2}, tmpTree.selectFrequent(1, 250).getLeftOutMoleculeIndices());
        //without limit, only the two left out molecules are determined
        tmpProgress.clear();
        String[][] tmpAll = tmpCalculator.getScaffoldTreeChains(tmpMolecules, ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE, ScaffoldGraphCalculator.NO_RING_LIMIT,
                false, () -> false, tmpProgress::add);
        Assertions.assertEquals(List.of(3, 4, 5), tmpProgress);
        Assertions.assertArrayEquals(new ScaffoldGraphCalculator().getScaffoldTreeChains(tmpMolecules, false), tmpAll);
        Assertions.assertEquals(0, ScaffoldTreeBuilder.build(tmpAll, ScaffoldValidity::isValid).getLeftOutMoleculeIndices().length);
        Assertions.assertThrows(IndexOutOfBoundsException.class, () -> ScaffoldTreeBuilder.build(tmpChains, new int[] {5}, ScaffoldValidity::isValid));
    }
    //
    /**
     * Tests the limit in the scaffold network and the network of one scaffold: a molecule with more rings than the limit
     * of the molecules is left out and counted, one with more rings than the limit of the enumeration but not more than
     * the limit of the molecules contributes its scaffold tree chain, marked as reduced.
     */
    @Test
    void testLimitInNetwork() {
        List<MoleculeDataModel> tmpMolecules = ScaffoldGraphRingLimitTest.createMolecules();
        ScaffoldGraphCalculator tmpCalculator = new ScaffoldGraphCalculator();
        List<Integer> tmpProgress = new ArrayList<>();
        //enumeration up to 2 rings, molecules up to 3 rings: flavone reduced, the gonane left out
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = tmpCalculator.getScaffoldNetworks(tmpMolecules, 2, ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE, 3,
                false, () -> false, tmpProgress::add);
        Assertions.assertEquals(List.of(1, 2, 3, 4, 5), tmpProgress);
        Assertions.assertNull(tmpNetworks[2]);
        Assertions.assertTrue(tmpNetworks[1].isReduced());
        Assertions.assertFalse(tmpNetworks[4].isReduced());
        int[] tmpLeftOut = ScaffoldGraphCalculator.getLeftOutIndices(tmpMolecules, 3);
        ScaffoldNetwork tmpNetwork = ScaffoldNetworkBuilder.build(tmpNetworks, tmpLeftOut, ScaffoldValidity::isValid);
        Assertions.assertArrayEquals(new int[] {2}, tmpNetwork.getLeftOutMoleculeIndices());
        Assertions.assertArrayEquals(new int[] {1}, tmpNetwork.getReducedMoleculeIndices());
        Assertions.assertArrayEquals(new int[] {3}, tmpNetwork.getAcyclicMoleculeIndices());
        Assertions.assertEquals(5, tmpNetwork.getNumberOfMolecules());
        for (ScaffoldNetwork.Node tmpNode : tmpNetwork.getNodes()) {
            Assertions.assertTrue(Arrays.stream(tmpNode.moleculeIndices()).noneMatch(anIndex -> anIndex == 2), tmpNode.smiles());
        }
        int tmpBenzene = tmpNetwork.indexOf("c1ccccc1");
        Assertions.assertTrue(Arrays.stream(tmpNetwork.getNodes().get(tmpBenzene).moleculeIndices()).boxed().toList().containsAll(List.of(0, 4)));
        ScaffoldNetwork tmpLineage = tmpNetwork.selectLineage(tmpBenzene);
        Assertions.assertArrayEquals(new int[] {2}, tmpLineage.getLeftOutMoleculeIndices());
        Assertions.assertArrayEquals(new int[] {2}, tmpLineage.selectFrequent(1, 250, tmpLineage.indexOf("c1ccccc1")).getLeftOutMoleculeIndices());
        Assertions.assertEquals(5, tmpLineage.getNumberOfMolecules());
        //the chains of the network are cached for the tree, the left out molecule is not
        tmpProgress.clear();
        tmpCalculator.getScaffoldTreeChains(tmpMolecules, ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE, ScaffoldGraphCalculator.NO_RING_LIMIT, false, () -> false,
                tmpProgress::add);
        Assertions.assertEquals(List.of(4, 5), tmpProgress);
    }
    //
    /**
     * Tests that a limit that leaves no molecule out gives the same chains, networks, trees and networks as the
     * calculation without limit, sequential and parallel.
     */
    @Test
    void testSameResultsWithoutLeftOutMolecules() {
        List<MoleculeDataModel> tmpMolecules = ScaffoldGraphRingLimitTest.createMolecules();
        for (ScaffoldGenerator.ScaffoldModeOption tmpMode : List.of(ScaffoldGenerator.ScaffoldModeOption.SCAFFOLD,
                ScaffoldGenerator.ScaffoldModeOption.BASIC_WIRE_FRAME)) {
            String[][] tmpChains = new ScaffoldGraphCalculator().getScaffoldTreeChains(tmpMolecules, tmpMode, false);
            ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = new ScaffoldGraphCalculator().getScaffoldNetworks(tmpMolecules,
                    ScaffoldGraphState.NETWORK_RING_LIMIT, tmpMode, false);
            ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(tmpChains, ScaffoldValidity::isValid);
            ScaffoldNetwork tmpNetwork = ScaffoldNetworkBuilder.build(tmpNetworks, ScaffoldValidity::isValid);
            for (boolean tmpIsParallel : new boolean[] {false, true}) {
                ScaffoldGraphCalculator tmpCalculator = new ScaffoldGraphCalculator();
                int[] tmpLeftOut = ScaffoldGraphCalculator.getLeftOutIndices(tmpMolecules, ScaffoldGraphState.MOLECULE_RING_LIMIT);
                Assertions.assertEquals(0, tmpLeftOut.length);
                String[][] tmpLimitedChains = tmpCalculator.getScaffoldTreeChains(tmpMolecules, tmpMode, ScaffoldGraphState.MOLECULE_RING_LIMIT, tmpIsParallel,
                        () -> false, aNumber -> { });
                ScaffoldNetworkBuilder.MoleculeNetwork[] tmpLimitedNetworks = tmpCalculator.getScaffoldNetworks(tmpMolecules, ScaffoldGraphState.NETWORK_RING_LIMIT,
                        tmpMode, ScaffoldGraphState.MOLECULE_RING_LIMIT, tmpIsParallel, () -> false, aNumber -> { });
                Assertions.assertArrayEquals(tmpChains, tmpLimitedChains);
                Assertions.assertArrayEquals(tmpNetworks, tmpLimitedNetworks);
                Assertions.assertEquals(ScaffoldGraphRingLimitTest.describe(tmpTree),
                        ScaffoldGraphRingLimitTest.describe(ScaffoldTreeBuilder.build(tmpLimitedChains, tmpLeftOut, ScaffoldValidity::isValid)));
                Assertions.assertEquals(ScaffoldGraphRingLimitTest.describe(tmpNetwork),
                        ScaffoldGraphRingLimitTest.describe(ScaffoldNetworkBuilder.build(tmpLimitedNetworks, tmpLeftOut, ScaffoldValidity::isValid)));
            }
        }
    }
    //
    /**
     * Creates the test molecules of the limit, named "m0", "m1" and so on.
     *
     * @return new list of the molecules
     */
    private static List<MoleculeDataModel> createMolecules() {
        return IntStream.range(0, ScaffoldGraphRingLimitTest.LIMIT_SMILES_ARRAY.length).mapToObj(i -> new MoleculeDataModel(
                ScaffoldGraphRingLimitTest.LIMIT_SMILES_ARRAY[i], "m" + i, new HashMap<>())).toList();
    }
    //
    /**
     * Describes a tree: its nodes and the counts of its molecules.
     *
     * @param aTree tree
     * @return description
     */
    private static String describe(ScaffoldTree aTree) {
        return aTree.getNodes() + " " + aTree.getNumberOfMolecules() + " " + Arrays.toString(aTree.getAcyclicMoleculeIndices()) + " "
                + Arrays.toString(aTree.getMoleculeIndicesWithoutValidScaffold()) + " " + Arrays.toString(aTree.getLeftOutMoleculeIndices()) + " "
                + aTree.getNumberOfTrees() + " " + aTree.getNumberOfInvalidScaffolds();
    }
    //
    /**
     * Describes a network: its nodes and the counts of its molecules.
     *
     * @param aNetwork network
     * @return description
     */
    private static String describe(ScaffoldNetwork aNetwork) {
        return aNetwork.getNodes() + " " + aNetwork.getNumberOfMolecules() + " " + Arrays.toString(aNetwork.getAcyclicMoleculeIndices()) + " "
                + Arrays.toString(aNetwork.getMoleculeIndicesWithoutValidScaffold()) + " " + Arrays.toString(aNetwork.getLeftOutMoleculeIndices()) + " "
                + Arrays.toString(aNetwork.getReducedMoleculeIndices()) + " " + Arrays.toString(aNetwork.getFailedMoleculeIndices()) + " "
                + aNetwork.getNumberOfEdges() + " " + aNetwork.getNumberOfInvalidScaffolds();
    }
}
