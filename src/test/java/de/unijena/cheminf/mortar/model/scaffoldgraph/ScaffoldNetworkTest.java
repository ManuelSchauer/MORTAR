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

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Random;

/**
 * Tests the merged scaffold network (see {@link ScaffoldNetworkBuilder} and {@link ScaffoldNetwork}): the network of
 * hand-made molecules with known networks determined by the scaffold graph calculator, shared scaffolds and their
 * counts, the ring limit, invalid scaffolds, the order of the nodes, the minimum filter, the node
 * limit keeping every drawn scaffold connected to a drawn parent, a required node kept by the node limit, and the number
 * of rings of a SMILES.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
class ScaffoldNetworkTest {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Piperidine.
     */
    private static final String PIPERIDINE = "N1CCCCC1";
    /**
     * Benzene.
     */
    private static final String BENZENE = "c1ccccc1";
    /**
     * Cyclohexane.
     */
    private static final String CYCLOHEXANE = "C1CCCCC1";
    /**
     * 1-Benzylpiperidine, a molecule and a parent of 1-benzyl-4-cyclohexylpiperidine.
     */
    private static final String BENZYLPIPERIDINE = "c1ccc(cc1)CN2CCCCC2";
    /**
     * 4-Cyclohexylpiperidine, a parent of 1-benzyl-4-cyclohexylpiperidine.
     */
    private static final String CYCLOHEXYLPIPERIDINE = "N1CCC(CC1)C2CCCCC2";
    /**
     * 1-Benzoylpiperidine, a parent of 1-benzoyl-4-phenylpiperidine.
     */
    private static final String BENZOYLPIPERIDINE = "O=C(c1ccccc1)N2CCCCC2";
    /**
     * 4-Phenylpiperidine, a parent of 1-benzoyl-4-phenylpiperidine.
     */
    private static final String PHENYLPIPERIDINE = "c1ccc(cc1)C2CCNCC2";
    /**
     * 1-Benzoyl-4-phenylpiperidine as scaffold.
     */
    private static final String BENZOYLPHENYLPIPERIDINE = "O=C(c1ccccc1)N2CCC(c3ccccc3)CC2";
    /**
     * 1-Benzyl-4-cyclohexylpiperidine as scaffold.
     */
    private static final String BENZYLCYCLOHEXYLPIPERIDINE = "c1ccc(cc1)CN2CCC(CC2)C3CCCCC3";
    /**
     * Ring limit high enough for all hand-made molecules.
     */
    private static final int RING_LIMIT = 10;
    //</editor-fold>
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    ScaffoldNetworkTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Tests the network of hand-made molecules with known networks, determined with the scaffold graph calculator and
     * checked with {@link ScaffoldValidity}: 1-benzyl-4-cyclohexylpiperidine (three rings in a row, so that both outer
     * rings are terminal: two parents with two rings, three roots), 1-benzylpiperidine, butane (acyclic) and
     * 1-benzoyl-4-phenylpiperidine share piperidine and benzene; nodes, order, parents, children, counts and layers.
     */
    @Test
    void testNetworkOfHandMadeMolecules() {
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = ScaffoldNetworkTest.determineNetworks(ScaffoldNetworkTest.RING_LIMIT);
        //the network of the first molecule as enumerated, its own scaffold first
        Assertions.assertEquals(List.of(ScaffoldNetworkTest.BENZYLCYCLOHEXYLPIPERIDINE, ScaffoldNetworkTest.CYCLOHEXYLPIPERIDINE,
                ScaffoldNetworkTest.BENZYLPIPERIDINE, ScaffoldNetworkTest.CYCLOHEXANE, ScaffoldNetworkTest.PIPERIDINE, ScaffoldNetworkTest.BENZENE),
                Arrays.asList(tmpNetworks[0].scaffolds()));
        Assertions.assertFalse(tmpNetworks[0].isReduced());
        Assertions.assertEquals(0, tmpNetworks[2].scaffolds().length);
        ScaffoldNetwork tmpNetwork = ScaffoldNetworkTest.build(tmpNetworks);
        Assertions.assertEquals(List.of(ScaffoldNetworkTest.PIPERIDINE, ScaffoldNetworkTest.BENZENE, ScaffoldNetworkTest.CYCLOHEXANE,
                ScaffoldNetworkTest.BENZYLPIPERIDINE, ScaffoldNetworkTest.CYCLOHEXYLPIPERIDINE, ScaffoldNetworkTest.BENZOYLPIPERIDINE,
                ScaffoldNetworkTest.PHENYLPIPERIDINE, ScaffoldNetworkTest.BENZOYLPHENYLPIPERIDINE, ScaffoldNetworkTest.BENZYLCYCLOHEXYLPIPERIDINE),
                ScaffoldNetworkTest.getSmiles(tmpNetwork));
        Assertions.assertArrayEquals(new int[] {3, 3, 1, 2, 1, 1, 1, 1, 1}, ScaffoldNetworkTest.getCounts(tmpNetwork));
        Assertions.assertArrayEquals(new int[][] {{}, {}, {}, {0, 1}, {0, 2}, {0, 1}, {0, 1}, {5, 6}, {3, 4}}, tmpNetwork.getParentIndices());
        Assertions.assertArrayEquals(new int[] {3, 4, 5, 6}, tmpNetwork.getNodes().get(0).childIndices());
        Assertions.assertArrayEquals(new int[] {0, 0, 0, 1, 1, 1, 1, 2, 2}, tmpNetwork.getLayers());
        Assertions.assertArrayEquals(new int[] {1, 1, 1, 2, 2, 2, 2, 3, 3}, tmpNetwork.getNodes().stream().mapToInt(ScaffoldNetwork.Node::numberOfRings).toArray());
        Assertions.assertArrayEquals(new int[] {0, 1, 3}, tmpNetwork.getNodes().get(0).moleculeIndices());
        Assertions.assertEquals(9, tmpNetwork.getNumberOfScaffolds());
        Assertions.assertEquals(12, tmpNetwork.getNumberOfEdges());
        Assertions.assertEquals(12, Arrays.stream(tmpNetwork.getParentIndices()).mapToInt(aParents -> aParents.length).sum());
        Assertions.assertEquals(3, Arrays.stream(tmpNetwork.getParentIndices()).filter(aParents -> aParents.length == 0).count());
        Assertions.assertEquals(2, Arrays.stream(tmpNetwork.getParentIndices()).mapToInt(aParents -> aParents.length).max().orElse(0));
        Assertions.assertEquals(4, tmpNetwork.getNumberOfMolecules());
        Assertions.assertArrayEquals(new int[] {2}, tmpNetwork.getAcyclicMoleculeIndices());
        Assertions.assertEquals(0, tmpNetwork.getMoleculeIndicesWithoutValidScaffold().length);
        Assertions.assertEquals(0, tmpNetwork.getReducedMoleculeIndices().length);
        Assertions.assertEquals(0, tmpNetwork.getNumberOfInvalidScaffolds());
        Assertions.assertTrue(tmpNetwork.getNodes().get(0).isRoot());
        //every scaffold of the scaffold tree chain of a molecule is part of its network
        String[][] tmpChains = new ScaffoldGraphCalculator().getScaffoldTreeChains(ScaffoldNetworkTest.createMolecules(), false);
        for (int i = 0; i < tmpChains.length; i++) {
            Assertions.assertTrue(Arrays.asList(tmpNetworks[i].scaffolds()).containsAll(Arrays.asList(tmpChains[i])));
        }
        ScaffoldNetworkTest.assertParentsAtLeastAsFrequent(tmpNetwork);
    }
    //
    /**
     * Tests the ring limit: the molecules with more rings than the limit contribute only their scaffold tree chain and are
     * counted, so that the scaffolds of their network that are not in the chain lose them.
     */
    @Test
    void testRingLimit() {
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = ScaffoldNetworkTest.determineNetworks(2);
        Assertions.assertTrue(tmpNetworks[0].isReduced());
        Assertions.assertFalse(tmpNetworks[1].isReduced());
        Assertions.assertTrue(tmpNetworks[3].isReduced());
        Assertions.assertEquals(List.of(ScaffoldNetworkTest.BENZYLCYCLOHEXYLPIPERIDINE, ScaffoldNetworkTest.CYCLOHEXYLPIPERIDINE,
                ScaffoldNetworkTest.PIPERIDINE), Arrays.asList(tmpNetworks[0].scaffolds()));
        Assertions.assertArrayEquals(new int[][] {{1}, {2}, {}}, tmpNetworks[0].parentIndices());
        ScaffoldNetwork tmpNetwork = ScaffoldNetworkTest.build(tmpNetworks);
        Assertions.assertArrayEquals(new int[] {0, 3}, tmpNetwork.getReducedMoleculeIndices());
        //ties by the unique SMILES
        Assertions.assertEquals(List.of(ScaffoldNetworkTest.PIPERIDINE, ScaffoldNetworkTest.BENZENE, ScaffoldNetworkTest.CYCLOHEXYLPIPERIDINE,
                ScaffoldNetworkTest.PHENYLPIPERIDINE, ScaffoldNetworkTest.BENZYLPIPERIDINE, ScaffoldNetworkTest.BENZOYLPHENYLPIPERIDINE,
                ScaffoldNetworkTest.BENZYLCYCLOHEXYLPIPERIDINE), ScaffoldNetworkTest.getSmiles(tmpNetwork));
        //benzene and benzylpiperidine only from benzylpiperidine; 4-phenylpiperidine only with its chain parent
        Assertions.assertArrayEquals(new int[] {3, 1, 1, 1, 1, 1, 1}, ScaffoldNetworkTest.getCounts(tmpNetwork));
        Assertions.assertArrayEquals(new int[] {0}, tmpNetwork.getNodes().get(3).parentIndices());
        Assertions.assertArrayEquals(new int[] {0, 1}, tmpNetwork.getNodes().get(4).parentIndices());
        //a chain of a molecule without scaffold is not reduced
        Assertions.assertFalse(ScaffoldNetworkBuilder.MoleculeNetwork.ofChain(new String[0], ScaffoldNetworkBuilder.Reduction.NONE).isReduced());
    }
    //
    /**
     * Tests that an invalid scaffold is left out: its children get its valid parents, a molecule with only invalid
     * scaffolds has no valid scaffold, a molecule with an unknown network neither, and the invalid scaffold is counted
     * once.
     */
    @Test
    void testInvalidScaffoldAndUnknownNetwork() {
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpHandMade = ScaffoldNetworkTest.determineNetworks(ScaffoldNetworkTest.RING_LIMIT);
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = {tmpHandMade[0], ScaffoldNetworkBuilder.MoleculeNetwork.ofChain(
                new String[] {ScaffoldNetworkTest.CYCLOHEXYLPIPERIDINE}, ScaffoldNetworkBuilder.Reduction.NONE), null};
        ScaffoldNetwork tmpNetwork = ScaffoldNetworkBuilder.build(tmpNetworks, aSmiles -> !aSmiles.equals(ScaffoldNetworkTest.CYCLOHEXYLPIPERIDINE));
        Assertions.assertEquals(List.of(ScaffoldNetworkTest.CYCLOHEXANE, ScaffoldNetworkTest.PIPERIDINE, ScaffoldNetworkTest.BENZENE,
                ScaffoldNetworkTest.BENZYLPIPERIDINE, ScaffoldNetworkTest.BENZYLCYCLOHEXYLPIPERIDINE), ScaffoldNetworkTest.getSmiles(tmpNetwork));
        //the three-ring scaffold gets benzylpiperidine and, instead of the invalid cyclohexylpiperidine, its parents
        Assertions.assertArrayEquals(new int[] {0, 1, 3}, tmpNetwork.getNodes().get(4).parentIndices());
        Assertions.assertArrayEquals(new int[] {1, 2}, tmpNetwork.getMoleculeIndicesWithoutValidScaffold());
        Assertions.assertEquals(1, tmpNetwork.getNumberOfInvalidScaffolds());
        //the edge over two layers is kept
        int[] tmpLayers = tmpNetwork.getLayers();
        Assertions.assertEquals(2, tmpLayers[4] - tmpLayers[0]);
    }
    //
    /**
     * Tests that the result does not depend on the order of the molecules.
     */
    @Test
    void testOrderOfMolecules() {
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = ScaffoldNetworkTest.createRandomNetworks(new Random(11L), 150);
        ScaffoldNetwork tmpNetwork = ScaffoldNetworkBuilder.build(tmpNetworks, aSmiles -> true);
        List<ScaffoldNetworkBuilder.MoleculeNetwork> tmpShuffled = new ArrayList<>(Arrays.asList(tmpNetworks));
        Collections.shuffle(tmpShuffled, new Random(5L));
        ScaffoldNetwork tmpShuffledNetwork = ScaffoldNetworkBuilder.build(tmpShuffled.toArray(new ScaffoldNetworkBuilder.MoleculeNetwork[0]),
                aSmiles -> true);
        Assertions.assertEquals(ScaffoldNetworkTest.getSmiles(tmpNetwork), ScaffoldNetworkTest.getSmiles(tmpShuffledNetwork));
        Assertions.assertArrayEquals(ScaffoldNetworkTest.getCounts(tmpNetwork), ScaffoldNetworkTest.getCounts(tmpShuffledNetwork));
        Assertions.assertArrayEquals(tmpNetwork.getParentIndices(), tmpShuffledNetwork.getParentIndices());
    }
    //
    /**
     * Tests the minimum filter and the node limit on the hand-made network: the scaffolds in at least the minimum number
     * of molecules with all edges between them; with the limit, the most frequent ones, each kept only with a kept parent.
     */
    @Test
    void testMinimumAndNodeLimit() {
        ScaffoldNetwork tmpNetwork = ScaffoldNetworkTest.build(ScaffoldNetworkTest.determineNetworks(ScaffoldNetworkTest.RING_LIMIT));
        ScaffoldNetwork tmpFrequent = tmpNetwork.selectFrequent(2, 250);
        Assertions.assertEquals(List.of(ScaffoldNetworkTest.PIPERIDINE, ScaffoldNetworkTest.BENZENE, ScaffoldNetworkTest.BENZYLPIPERIDINE),
                ScaffoldNetworkTest.getSmiles(tmpFrequent));
        Assertions.assertArrayEquals(new int[][] {{}, {}, {0, 1}}, tmpFrequent.getParentIndices());
        Assertions.assertArrayEquals(new int[] {2}, tmpFrequent.getNodes().get(0).childIndices());
        Assertions.assertEquals(2, tmpFrequent.getMinimum());
        Assertions.assertEquals(3, tmpFrequent.getNumberOfScaffoldsAtMinimum());
        Assertions.assertFalse(tmpFrequent.isNodeLimitApplied());
        Assertions.assertEquals(12, tmpFrequent.getNumberOfEdges());
        Assertions.assertEquals(2, Arrays.stream(tmpFrequent.getParentIndices()).mapToInt(aParents -> aParents.length).sum());
        //limit 4: the three most frequent, then cyclohexane (one ring) before the scaffolds with two rings
        ScaffoldNetwork tmpLimited = tmpNetwork.selectFrequent(1, 4);
        Assertions.assertEquals(List.of(ScaffoldNetworkTest.PIPERIDINE, ScaffoldNetworkTest.BENZENE, ScaffoldNetworkTest.CYCLOHEXANE,
                ScaffoldNetworkTest.BENZYLPIPERIDINE), ScaffoldNetworkTest.getSmiles(tmpLimited));
        Assertions.assertTrue(tmpLimited.isNodeLimitApplied());
        Assertions.assertEquals(9, tmpLimited.getNumberOfScaffoldsAtMinimum());
        //nothing reaches the minimum
        Assertions.assertTrue(tmpNetwork.selectFrequent(4, 250).getNodes().isEmpty());
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpNetwork.selectFrequent(0, 1));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpNetwork.selectFrequent(1, 0));
        //default minimum: at most two scaffolds are kept with 4 (empty is avoided: at most the largest count, 3)
        Assertions.assertEquals(1, tmpNetwork.getDefaultMinimum(9));
        Assertions.assertEquals(2, tmpNetwork.getDefaultMinimum(3));
        Assertions.assertEquals(3, tmpNetwork.getDefaultMinimum(2));
        Assertions.assertEquals(3, tmpNetwork.getDefaultMinimum(1));
    }
    //
    /**
     * Tests on random networks with reduced molecules (whose scaffolds may be more frequent than their parents) that the
     * reduced network keeps at most the limit, all scaffolds reaching the minimum below the limit, and every kept scaffold
     * that has a parent reaching the minimum connected to a kept parent; all edges between kept scaffolds are kept.
     */
    @Test
    void testNodeLimitKeepsDrawnScaffoldsConnected() {
        ScaffoldNetwork tmpNetwork = ScaffoldNetworkBuilder.build(ScaffoldNetworkTest.createRandomNetworks(new Random(23L), 400), aSmiles -> true);
        Assertions.assertTrue(tmpNetwork.getNumberOfScaffolds() > 100);
        for (int tmpMinimum : new int[] {1, 2, 3, 5, 8}) {
            for (int tmpLimit : new int[] {1, 5, 20, 60, 250}) {
                ScaffoldNetwork tmpShown = tmpNetwork.selectFrequent(tmpMinimum, tmpLimit);
                long tmpEligible = tmpNetwork.getNodes().stream().filter(aNode -> aNode.getNumberOfMolecules() >= tmpMinimum).count();
                Assertions.assertEquals(Math.min(tmpLimit, tmpEligible), tmpShown.getNodes().size());
                List<String> tmpWholeSmiles = ScaffoldNetworkTest.getSmiles(tmpNetwork);
                List<String> tmpShownSmiles = ScaffoldNetworkTest.getSmiles(tmpShown);
                for (int i = 0; i < tmpShown.getNodes().size(); i++) {
                    int tmpIndex = i;
                    ScaffoldNetwork.Node tmpNode = tmpShown.getNodes().get(i);
                    ScaffoldNetwork.Node tmpWholeNode = tmpNetwork.getNodes().get(tmpWholeSmiles.indexOf(tmpNode.smiles()));
                    Assertions.assertTrue(tmpNode.getNumberOfMolecules() >= tmpMinimum);
                    boolean tmpHasEligibleParent = Arrays.stream(tmpWholeNode.parentIndices())
                            .anyMatch(aParent -> tmpNetwork.getNodes().get(aParent).getNumberOfMolecules() >= tmpMinimum);
                    Assertions.assertEquals(tmpHasEligibleParent, tmpNode.parentIndices().length > 0, tmpNode.smiles());
                    //all edges between kept scaffolds, with the kept indices
                    long tmpKeptParents = Arrays.stream(tmpWholeNode.parentIndices())
                            .filter(aParent -> tmpShownSmiles.contains(tmpNetwork.getNodes().get(aParent).smiles())).count();
                    Assertions.assertEquals(tmpKeptParents, tmpNode.parentIndices().length);
                    for (int tmpParent : tmpNode.parentIndices()) {
                        Assertions.assertTrue(tmpParent < i);
                        Assertions.assertTrue(Arrays.stream(tmpShown.getNodes().get(tmpParent).childIndices()).anyMatch(aChild -> aChild == tmpIndex));
                    }
                }
            }
        }
    }
    //
    /**
     * Tests that a required node is kept by a node limit shorter than its path to a root: on a chain of eight scaffolds,
     * each in one molecule more than its child, the deepest scaffold is kept with its nearest ancestors, as many as the
     * limit allows; a path within the limit is kept up to the root as before, and a required node below the minimum
     * changes nothing.
     */
    @Test
    void testRequiredNodeKeptByShortNodeLimit() {
        int tmpLength = 8;
        //molecule k contains the chain from k + 1 rings down to one ring, so that the root is the most frequent scaffold
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = new ScaffoldNetworkBuilder.MoleculeNetwork[tmpLength];
        for (int k = 0; k < tmpLength; k++) {
            String[] tmpChain = new String[k + 1];
            for (int i = 0; i <= k; i++) {
                tmpChain[i] = ScaffoldNetworkTest.createName(k + 1 - i, 0);
            }
            tmpNetworks[k] = ScaffoldNetworkBuilder.MoleculeNetwork.ofChain(tmpChain, ScaffoldNetworkBuilder.Reduction.NONE);
        }
        ScaffoldNetwork tmpNetwork = ScaffoldNetworkBuilder.build(tmpNetworks, aSmiles -> true);
        Assertions.assertEquals(tmpLength, tmpNetwork.getNodes().size());
        List<String> tmpWholeSmiles = ScaffoldNetworkTest.getSmiles(tmpNetwork);
        //the nodes are ordered by their number of rings: the deepest scaffold, in one molecule, is the last node
        int tmpDeepest = tmpLength - 1;
        Assertions.assertEquals(ScaffoldNetworkTest.createName(tmpLength, 0), tmpWholeSmiles.get(tmpDeepest));
        Assertions.assertEquals(1, tmpNetwork.getNodes().get(tmpDeepest).getNumberOfMolecules());
        for (int tmpLimit = 1; tmpLimit < tmpLength; tmpLimit++) {
            ScaffoldNetwork tmpShown = tmpNetwork.selectFrequent(1, tmpLimit, tmpDeepest);
            //the required node and its nearest ancestors, i.e. the last nodes of the chain
            Assertions.assertEquals(tmpWholeSmiles.subList(tmpLength - tmpLimit, tmpLength), ScaffoldNetworkTest.getSmiles(tmpShown), "limit " + tmpLimit);
            Assertions.assertTrue(tmpShown.indexOf(tmpWholeSmiles.get(tmpDeepest)) >= 0);
            Assertions.assertTrue(tmpShown.isNodeLimitApplied());
            //the topmost kept scaffold has no kept parent, every other one its parent of the chain
            Assertions.assertEquals(0, tmpShown.getNodes().getFirst().parentIndices().length);
            for (int i = 1; i < tmpLimit; i++) {
                Assertions.assertArrayEquals(new int[] {i - 1}, tmpShown.getNodes().get(i).parentIndices());
                Assertions.assertEquals(0, tmpShown.getNumberOfHiddenChildren(i - 1));
            }
            Assertions.assertEquals(0, tmpShown.getNumberOfHiddenChildren(tmpLimit - 1));
            //without the required node, the limit keeps the most frequent scaffolds at the root end
            Assertions.assertEquals(tmpWholeSmiles.subList(0, tmpLimit), ScaffoldNetworkTest.getSmiles(tmpNetwork.selectFrequent(1, tmpLimit)));
        }
        //a path within the limit: the whole chain, as without required node
        for (int tmpLimit : new int[] {tmpLength, tmpLength + 5}) {
            ScaffoldNetwork tmpShown = tmpNetwork.selectFrequent(1, tmpLimit, tmpDeepest);
            Assertions.assertEquals(tmpWholeSmiles, ScaffoldNetworkTest.getSmiles(tmpShown));
            Assertions.assertFalse(tmpShown.isNodeLimitApplied());
            Assertions.assertEquals(tmpNetwork.selectFrequent(1, tmpLimit).getNodes(), tmpShown.getNodes());
        }
        //a required node below the minimum is not kept and changes nothing
        Assertions.assertEquals(tmpNetwork.selectFrequent(2, 3).getNodes(), tmpNetwork.selectFrequent(2, 3, tmpDeepest).getNodes());
        Assertions.assertEquals(-1, tmpNetwork.selectFrequent(2, 3, tmpDeepest).indexOf(tmpWholeSmiles.get(tmpDeepest)));
    }
    //
    /**
     * Tests the number of rings of a SMILES: ring closure digits and two-digit numbers outside brackets, nothing inside
     * brackets.
     */
    @Test
    void testCountRings() {
        Assertions.assertEquals(0, ScaffoldNetworkBuilder.countRings("CCCC"));
        Assertions.assertEquals(1, ScaffoldNetworkBuilder.countRings(ScaffoldNetworkTest.BENZENE));
        Assertions.assertEquals(2, ScaffoldNetworkBuilder.countRings("c1ccc2ccccc2c1"));
        Assertions.assertEquals(3, ScaffoldNetworkBuilder.countRings(ScaffoldNetworkTest.BENZYLCYCLOHEXYLPIPERIDINE));
        Assertions.assertEquals(2, ScaffoldNetworkBuilder.countRings("C1CC2CCC1C2"));
        Assertions.assertEquals(1, ScaffoldNetworkBuilder.countRings("[nH]1cccc1"));
        Assertions.assertEquals(0, ScaffoldNetworkBuilder.countRings("[13CH3][2H]"));
        Assertions.assertEquals(1, ScaffoldNetworkBuilder.countRings("C%10CCCCC%10"));
        Assertions.assertEquals(1, ScaffoldNetworkBuilder.countRings("C=1CCCCC=1"));
    }
    //
    /**
     * Returns the hand-made molecules: 1-benzyl-4-cyclohexylpiperidine, 1-benzylpiperidine, butane and
     * 1-benzoyl-4-phenylpiperidine.
     *
     * @return molecules
     */
    private static List<MoleculeDataModel> createMolecules() {
        String[] tmpSmilesArray = {"c1ccccc1CN1CCC(CC1)C1CCCCC1", "c1ccccc1CN1CCCCC1", "CCCC", "O=C(N1CCC(CC1)c1ccccc1)c1ccccc1"};
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>();
        for (int i = 0; i < tmpSmilesArray.length; i++) {
            tmpMolecules.add(new MoleculeDataModel(tmpSmilesArray[i], "m" + i, new HashMap<>()));
        }
        return tmpMolecules;
    }
    //
    /**
     * Returns the networks of the hand-made molecules determined by the scaffold graph calculator.
     *
     * @param aRingLimit ring limit
     * @return network of every molecule
     */
    private static ScaffoldNetworkBuilder.MoleculeNetwork[] determineNetworks(int aRingLimit) {
        return new ScaffoldGraphCalculator().getScaffoldNetworks(ScaffoldNetworkTest.createMolecules(), aRingLimit, false);
    }
    //
    /**
     * Builds the network of the given molecule networks with the validity check of the scaffold graph.
     *
     * @param aNetworks networks of the molecules
     * @return whole network
     */
    private static ScaffoldNetwork build(ScaffoldNetworkBuilder.MoleculeNetwork[] aNetworks) {
        return ScaffoldNetworkBuilder.build(aNetworks, ScaffoldValidity::isValid);
    }
    //
    /**
     * Creates random molecule networks over a pool of scaffold names with one to four rings: every molecule has a
     * scaffold with up to four rings and a random set of its possible parents down to one ring, connected so that every
     * scaffold with more than one ring has at least one parent; every fifth molecule is reduced to a chain.
     *
     * @param aRandom random number generator
     * @param aNumberOfMolecules number of molecules
     * @return networks
     */
    private static ScaffoldNetworkBuilder.MoleculeNetwork[] createRandomNetworks(Random aRandom, int aNumberOfMolecules) {
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = new ScaffoldNetworkBuilder.MoleculeNetwork[aNumberOfMolecules];
        for (int m = 0; m < aNumberOfMolecules; m++) {
            int tmpRings = 1 + aRandom.nextInt(4);
            //scaffolds per number of rings, the own scaffold with the most rings
            List<String> tmpScaffolds = new ArrayList<>();
            List<Integer> tmpRingsOfScaffold = new ArrayList<>();
            tmpScaffolds.add(ScaffoldNetworkTest.createName(tmpRings, aRandom.nextInt(40)));
            tmpRingsOfScaffold.add(tmpRings);
            for (int r = tmpRings - 1; r >= 1; r--) {
                int tmpCount = 1 + aRandom.nextInt(3);
                for (int k = 0; k < tmpCount; k++) {
                    String tmpName = ScaffoldNetworkTest.createName(r, aRandom.nextInt(6 * r));
                    if (!tmpScaffolds.contains(tmpName)) {
                        tmpScaffolds.add(tmpName);
                        tmpRingsOfScaffold.add(r);
                    }
                }
            }
            boolean tmpIsReduced = m % 5 == 4;
            int[][] tmpParents = new int[tmpScaffolds.size()][];
            for (int j = 0; j < tmpScaffolds.size(); j++) {
                List<Integer> tmpCandidates = new ArrayList<>();
                for (int k = 0; k < tmpScaffolds.size(); k++) {
                    if (tmpRingsOfScaffold.get(k) == tmpRingsOfScaffold.get(j) - 1) {
                        tmpCandidates.add(k);
                    }
                }
                List<Integer> tmpChosen = new ArrayList<>();
                for (int tmpCandidate : tmpCandidates) {
                    if (tmpChosen.isEmpty() || aRandom.nextBoolean() && !tmpIsReduced) {
                        tmpChosen.add(tmpCandidate);
                    }
                }
                tmpParents[j] = tmpChosen.stream().mapToInt(Integer::intValue).toArray();
            }
            tmpNetworks[m] = new ScaffoldNetworkBuilder.MoleculeNetwork(tmpScaffolds.toArray(new String[0]), tmpParents, tmpIsReduced ? ScaffoldNetworkBuilder.Reduction.RING_LIMIT : ScaffoldNetworkBuilder.Reduction.NONE);
        }
        return tmpNetworks;
    }
    //
    /**
     * Returns a SMILES-like name of a scaffold with the given number of rings, i.e. ring closures.
     *
     * @param aNumberOfRings number of rings
     * @param anIdentifier distinguishes scaffolds with the same number of rings
     * @return name
     */
    private static String createName(int aNumberOfRings, int anIdentifier) {
        StringBuilder tmpBuilder = new StringBuilder();
        for (int r = 0; r < aNumberOfRings; r++) {
            tmpBuilder.append("C1CC1.");
        }
        return tmpBuilder.append("C".repeat(anIdentifier + 1)).toString();
    }
    //
    /**
     * Returns the unique SMILES of the nodes in their order.
     *
     * @param aNetwork network
     * @return unique SMILES
     */
    private static List<String> getSmiles(ScaffoldNetwork aNetwork) {
        return aNetwork.getNodes().stream().map(ScaffoldNetwork.Node::smiles).toList();
    }
    //
    /**
     * Returns the number of molecules of every node in their order.
     *
     * @param aNetwork network
     * @return numbers of molecules
     */
    private static int[] getCounts(ScaffoldNetwork aNetwork) {
        return aNetwork.getNodes().stream().mapToInt(ScaffoldNetwork.Node::getNumberOfMolecules).toArray();
    }
    //
    /**
     * Asserts that every parent is contained in at least as many molecules as its child, which holds without reduced
     * molecules, and that every parent has fewer rings and comes before its child.
     *
     * @param aNetwork network
     */
    private static void assertParentsAtLeastAsFrequent(ScaffoldNetwork aNetwork) {
        List<ScaffoldNetwork.Node> tmpNodes = aNetwork.getNodes();
        for (int i = 0; i < tmpNodes.size(); i++) {
            for (int tmpParent : tmpNodes.get(i).parentIndices()) {
                Assertions.assertTrue(tmpNodes.get(tmpParent).getNumberOfMolecules() >= tmpNodes.get(i).getNumberOfMolecules());
                Assertions.assertTrue(tmpNodes.get(tmpParent).numberOfRings() < tmpNodes.get(i).numberOfRings());
                Assertions.assertTrue(tmpParent < i);
            }
        }
    }
}
