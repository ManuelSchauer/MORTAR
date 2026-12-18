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
import java.util.stream.IntStream;

/**
 * Tests the merged scaffold tree (see {@link ScaffoldTreeBuilder} and {@link ScaffoldTree}): the tree of hand-made
 * molecules with known scaffold chains, the merging of chains with shared parents, molecules without scaffold or valid
 * scaffold, invalid scaffolds, the counts and shares, scaffolds with disagreeing parents, the order of the nodes, the
 * minimum filter, the node limit with and without required node, the tree of one scaffold and the default minimum.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
class ScaffoldTreeTest {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Piperidine, the root of the hand-made molecules.
     */
    private static final String PIPERIDINE = "N1CCCCC1";
    /**
     * 4-Phenylpiperidine, the scaffold of 4-(2-tolyl)piperidine and the parent of 4-(4-biphenylyl)piperidine.
     */
    private static final String PHENYLPIPERIDINE = "c1ccc(cc1)C2CCNCC2";
    //</editor-fold>
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    ScaffoldTreeTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Tests the tree of hand-made molecules with known scaffold chains, determined with the scaffold graph
     * calculator and checked with {@link ScaffoldValidity}: N-benzoylpiperidine, N-benzylpiperidine, hexane (acyclic),
     * 4-(4-biphenylyl)piperidine and 4-(2-tolyl)piperidine share the root piperidine; the biphenyl compound has the chain
     * scaffold, 4-phenylpiperidine, piperidine; counts, shares, depths and the order of the nodes.
     */
    @Test
    void testTreeOfHandMadeMolecules() {
        String[] tmpSmilesArray = {"O=C(N1CCCCC1)c1ccccc1", "C(c1ccccc1)N1CCCCC1", "CCCCCC", "c1ccc(cc1)-c1ccc(cc1)C1CCNCC1",
                "Cc1ccccc1C1CCNCC1"};
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>();
        for (int i = 0; i < tmpSmilesArray.length; i++) {
            tmpMolecules.add(new MoleculeDataModel(tmpSmilesArray[i], "m" + i, new HashMap<>()));
        }
        String[][] tmpChains = new ScaffoldGraphCalculator().getScaffoldTreeChains(tmpMolecules, false);
        Assertions.assertArrayEquals(new String[] {"c1ccc(cc1)-c2ccc(cc2)C3CCNCC3", ScaffoldTreeTest.PHENYLPIPERIDINE, ScaffoldTreeTest.PIPERIDINE},
                tmpChains[3]);
        Assertions.assertEquals(0, tmpChains[2].length);
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(tmpChains, ScaffoldValidity::isValid);
        Assertions.assertEquals(5, tmpTree.getNumberOfMolecules());
        Assertions.assertArrayEquals(new int[] {2}, tmpTree.getAcyclicMoleculeIndices());
        Assertions.assertEquals(0, tmpTree.getMoleculeIndicesWithoutValidScaffold().length);
        Assertions.assertEquals(0, tmpTree.getNumberOfInvalidScaffolds());
        Assertions.assertEquals(5, tmpTree.getNumberOfScaffolds());
        Assertions.assertEquals(1, tmpTree.getNumberOfTrees());
        Assertions.assertEquals(2, tmpTree.getNodes().stream().mapToInt(ScaffoldTree.Node::depth).max().orElse(-1));
        //preorder: root, then its children by frequency (ties by SMILES), each followed by its subtree
        Assertions.assertEquals(List.of(ScaffoldTreeTest.PIPERIDINE, ScaffoldTreeTest.PHENYLPIPERIDINE, "c1ccc(cc1)-c2ccc(cc2)C3CCNCC3",
                "O=C(c1ccccc1)N2CCCCC2", "c1ccc(cc1)CN2CCCCC2"), ScaffoldTreeTest.getSmiles(tmpTree));
        List<ScaffoldTree.Node> tmpNodes = tmpTree.getNodes();
        Assertions.assertArrayEquals(new int[] {0, 1, 3, 4}, tmpNodes.get(0).moleculeIndices());
        Assertions.assertArrayEquals(new int[] {3, 4}, tmpNodes.get(1).moleculeIndices());
        Assertions.assertArrayEquals(new int[] {1, 3, 4}, tmpNodes.get(0).childIndices());
        Assertions.assertArrayEquals(new int[] {-1, 0, 1, 0, 0}, tmpTree.getParentIndices());
        Assertions.assertArrayEquals(new int[] {0, 1, 2, 1, 1}, tmpNodes.stream().mapToInt(ScaffoldTree.Node::depth).toArray());
        //share of the molecules of the tree, the acyclic one included
        Assertions.assertEquals(0.8, (double) tmpNodes.get(0).getNumberOfMolecules() / tmpTree.getNumberOfMolecules(), 1.0e-9);
        Assertions.assertTrue(tmpNodes.get(0).isRoot());
    }
    //
    /**
     * Tests the merging of chains that share their parents, the molecules without scaffold or whose scaffolds are
     * unknown, a second tree, and that a molecule contains every scaffold of its chain, so that a parent is contained in
     * at least as many molecules as its children.
     */
    @Test
    void testSharedParentsAndMoleculesWithoutScaffold() {
        String[][] tmpChains = {{"X1", "P", "R"}, {"X2", "P", "R"}, {"R"}, {}, null, {"Y", "R2"}};
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(tmpChains, aSmiles -> true);
        Assertions.assertEquals(List.of("R", "P", "X1", "X2", "R2", "Y"), ScaffoldTreeTest.getSmiles(tmpTree));
        Assertions.assertArrayEquals(new int[] {3, 2, 1, 1, 1, 1}, ScaffoldTreeTest.getCounts(tmpTree));
        Assertions.assertArrayEquals(new int[] {-1, 0, 1, 1, -1, 4}, tmpTree.getParentIndices());
        Assertions.assertArrayEquals(new int[] {3}, tmpTree.getAcyclicMoleculeIndices());
        Assertions.assertArrayEquals(new int[] {4}, tmpTree.getMoleculeIndicesWithoutValidScaffold());
        Assertions.assertEquals(6, tmpTree.getNumberOfMolecules());
        Assertions.assertEquals(2, tmpTree.getNumberOfTrees());
        ScaffoldTreeTest.assertParentsAtLeastAsFrequent(tmpTree);
    }
    //
    /**
     * Tests that an invalid scaffold is left out: its neighbours in the chain are joined, a molecule with only invalid
     * scaffolds has no valid scaffold, and the invalid scaffold is counted once.
     */
    @Test
    void testInvalidScaffold() {
        String[][] tmpChains = {{"A", "B", "C"}, {"B"}, {"D", "B", "C"}};
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(tmpChains, aSmiles -> !aSmiles.equals("B"));
        Assertions.assertEquals(List.of("C", "A", "D"), ScaffoldTreeTest.getSmiles(tmpTree));
        Assertions.assertArrayEquals(new int[] {-1, 0, 0}, tmpTree.getParentIndices());
        Assertions.assertArrayEquals(new int[] {1}, tmpTree.getMoleculeIndicesWithoutValidScaffold());
        Assertions.assertEquals(1, tmpTree.getNumberOfInvalidScaffolds());
        Assertions.assertArrayEquals(new int[] {2, 1, 1}, ScaffoldTreeTest.getCounts(tmpTree));
    }
    //
    /**
     * Tests a scaffold that gets different parents from different molecules: the parent with the most votes is taken,
     * a tie goes to the smaller SMILES and a parent wins over no parent; the molecules follow the chosen parent, the
     * result does not depend on the order of the molecules, and a cycle is cut.
     */
    @Test
    void testDisagreeingParents() {
        //majority: S gets P2; the molecule with P1 follows P2, so that P1 is not in the tree
        ScaffoldTree tmpMajority = ScaffoldTreeBuilder.build(new String[][] {{"S", "P1", "R"}, {"S", "P2", "R"}, {"T", "S", "P2", "R"}},
                aSmiles -> true);
        Assertions.assertEquals(List.of("R", "P2", "S", "T"), ScaffoldTreeTest.getSmiles(tmpMajority));
        Assertions.assertArrayEquals(new int[] {3, 3, 3, 1}, ScaffoldTreeTest.getCounts(tmpMajority));
        //tie: the smaller SMILES
        ScaffoldTree tmpTie = ScaffoldTreeBuilder.build(new String[][] {{"S", "P2", "R"}, {"S", "P1", "R"}}, aSmiles -> true);
        Assertions.assertEquals(List.of("R", "P1", "S"), ScaffoldTreeTest.getSmiles(tmpTie));
        //tie between a parent and no parent: the parent
        ScaffoldTree tmpParentOrNone = ScaffoldTreeBuilder.build(new String[][] {{"S"}, {"S", "R"}}, aSmiles -> true);
        Assertions.assertEquals(List.of("R", "S"), ScaffoldTreeTest.getSmiles(tmpParentOrNone));
        Assertions.assertArrayEquals(new int[] {2, 2}, ScaffoldTreeTest.getCounts(tmpParentOrNone));
        //cycle: A and B vote for each other; it is cut at A, the smaller SMILES
        ScaffoldTree tmpCycle = ScaffoldTreeBuilder.build(new String[][] {{"A", "B"}, {"B", "A"}}, aSmiles -> true);
        Assertions.assertEquals(List.of("A", "B"), ScaffoldTreeTest.getSmiles(tmpCycle));
        Assertions.assertArrayEquals(new int[] {-1, 0}, tmpCycle.getParentIndices());
        //the order of the molecules does not matter
        String[][] tmpChains = ScaffoldTreeTest.createRandomChains(new Random(7L), 200);
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(tmpChains, aSmiles -> true);
        List<String[]> tmpShuffled = new ArrayList<>(Arrays.asList(tmpChains));
        Collections.shuffle(tmpShuffled, new Random(3L));
        ScaffoldTree tmpShuffledTree = ScaffoldTreeBuilder.build(tmpShuffled.toArray(new String[0][]), aSmiles -> true);
        Assertions.assertEquals(ScaffoldTreeTest.getSmiles(tmpTree), ScaffoldTreeTest.getSmiles(tmpShuffledTree));
        Assertions.assertArrayEquals(ScaffoldTreeTest.getCounts(tmpTree), ScaffoldTreeTest.getCounts(tmpShuffledTree));
        Assertions.assertArrayEquals(tmpTree.getParentIndices(), tmpShuffledTree.getParentIndices());
        ScaffoldTreeTest.assertParentsAtLeastAsFrequent(tmpTree);
    }
    //
    /**
     * Tests the minimum filter: exactly the scaffolds in at least the minimum number of molecules are kept, the tree
     * stays connected, and the counts of the whole tree are kept.
     */
    @Test
    void testMinimumFilter() {
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(ScaffoldTreeTest.createRandomChains(new Random(11L), 300), aSmiles -> true);
        for (int tmpMinimum = 1; tmpMinimum <= 40; tmpMinimum++) {
            ScaffoldTree tmpReduced = tmpTree.selectFrequent(tmpMinimum, Integer.MAX_VALUE);
            int tmpMinimumOfLambda = tmpMinimum;
            long tmpExpected = tmpTree.getNodes().stream().filter(aNode -> aNode.getNumberOfMolecules() >= tmpMinimumOfLambda).count();
            Assertions.assertEquals(tmpExpected, tmpReduced.getNodes().size());
            Assertions.assertEquals(tmpExpected, tmpReduced.getNumberOfScaffoldsAtMinimum());
            Assertions.assertFalse(tmpReduced.isNodeLimitApplied());
            Assertions.assertEquals(tmpMinimum, tmpReduced.getMinimum());
            Assertions.assertEquals(tmpTree.getNumberOfScaffolds(), tmpReduced.getNumberOfScaffolds());
            ScaffoldTreeTest.assertConnected(tmpTree, tmpReduced);
        }
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpTree.selectFrequent(0, 10));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpTree.selectFrequent(1, 0));
    }
    //
    /**
     * Tests the node limit: the most frequent scaffolds are kept, as many as the limit allows, and the tree stays
     * connected, i.e. the parent of every kept scaffold is kept.
     */
    @Test
    void testNodeLimitKeepsTreeConnected() {
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(ScaffoldTreeTest.createRandomChains(new Random(5L), 400), aSmiles -> true);
        int tmpNumberOfNodes = tmpTree.getNodes().size();
        Assertions.assertTrue(tmpNumberOfNodes > 50, "the random tree should be large enough");
        for (int tmpLimit = 1; tmpLimit <= tmpNumberOfNodes + 1; tmpLimit++) {
            ScaffoldTree tmpReduced = tmpTree.selectFrequent(1, tmpLimit);
            Assertions.assertEquals(Math.min(tmpLimit, tmpNumberOfNodes), tmpReduced.getNodes().size());
            Assertions.assertEquals(tmpLimit < tmpNumberOfNodes, tmpReduced.isNodeLimitApplied());
            ScaffoldTreeTest.assertConnected(tmpTree, tmpReduced);
            //no left out scaffold is more frequent than a kept one
            List<String> tmpKept = ScaffoldTreeTest.getSmiles(tmpReduced);
            int tmpSmallestKept = Arrays.stream(ScaffoldTreeTest.getCounts(tmpReduced)).min().orElseThrow();
            for (ScaffoldTree.Node tmpNode : tmpTree.getNodes()) {
                if (!tmpKept.contains(tmpNode.smiles())) {
                    Assertions.assertTrue(tmpNode.getNumberOfMolecules() <= tmpSmallestKept);
                }
            }
        }
        //minimum and limit together
        ScaffoldTree tmpBoth = tmpTree.selectFrequent(3, 5);
        Assertions.assertEquals(5, tmpBoth.getNodes().size());
        Assertions.assertTrue(tmpBoth.getNumberOfScaffoldsAtMinimum() > 5);
        Assertions.assertTrue(tmpBoth.isNodeLimitApplied());
    }
    //
    /**
     * Tests the default minimum: 1 for a small tree, otherwise the smallest minimum that keeps at most the target number
     * of scaffolds, but never so large that the tree would be empty.
     */
    @Test
    void testDefaultMinimum() {
        ScaffoldTree tmpSmall = ScaffoldTreeBuilder.build(new String[][] {{"A", "R"}, {"B", "R"}}, aSmiles -> true);
        Assertions.assertEquals(1, tmpSmall.getDefaultMinimum(3));
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(ScaffoldTreeTest.createRandomChains(new Random(13L), 300), aSmiles -> true);
        for (int tmpTarget = 1; tmpTarget < 60; tmpTarget++) {
            int tmpMinimum = tmpTree.getDefaultMinimum(tmpTarget);
            int tmpKept = tmpTree.selectFrequent(tmpMinimum, Integer.MAX_VALUE).getNodes().size();
            Assertions.assertTrue(tmpKept <= tmpTarget || tmpMinimum == tmpTree.getNodes().getFirst().getNumberOfMolecules());
            Assertions.assertTrue(tmpKept > 0);
            if (tmpMinimum > 1) {
                Assertions.assertTrue(tmpTree.selectFrequent(tmpMinimum - 1, Integer.MAX_VALUE).getNodes().size() > tmpTarget);
            }
        }
        //all scaffolds equally frequent: the minimum keeps them all instead of none
        ScaffoldTree tmpEqual = ScaffoldTreeBuilder.build(new String[][] {{"A"}, {"B"}, {"C"}}, aSmiles -> true);
        Assertions.assertEquals(1, tmpEqual.getDefaultMinimum(2));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpEqual.getDefaultMinimum(0));
    }
    //
    /**
     * Tests the tree of one scaffold (see {@link ScaffoldTree#selectTreeOf(int)}): of a forest of the roots R and Q,
     * every scaffold of the tree of R gives the whole tree of R, complete from its root, also the other branch S2, and
     * Q gives its own tree; the nodes keep preorder, depths, molecules and the counts of the whole forest, hide
     * nothing, and can be reduced further. On a random forest, every scaffold gives exactly the scaffolds of its root,
     * connected.
     */
    @Test
    void testTreeOfOneScaffold() {
        String[][] tmpChains = {{"T1", "S1", "R"}, {"T1", "S1", "R"}, {"S1", "R"}, {"S2", "R"}, {"P1", "Q"}, {"P1", "Q"}, {"Q"}};
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(tmpChains, aSmiles -> true);
        Assertions.assertEquals(List.of("R", "S1", "T1", "S2", "Q", "P1"), ScaffoldTreeTest.getSmiles(tmpTree));
        Assertions.assertEquals(tmpTree.indexOf("R"), tmpTree.getRootIndex(tmpTree.indexOf("T1")));
        Assertions.assertEquals(tmpTree.indexOf("Q"), tmpTree.getRootIndex(tmpTree.indexOf("Q")));
        Assertions.assertEquals(-1, tmpTree.indexOf("X"));
        for (String tmpSmiles : List.of("R", "S1", "T1", "S2")) {
            ScaffoldTree tmpOfScaffold = tmpTree.selectTreeOf(tmpTree.indexOf(tmpSmiles));
            Assertions.assertEquals(List.of("R", "S1", "T1", "S2"), ScaffoldTreeTest.getSmiles(tmpOfScaffold), tmpSmiles);
            Assertions.assertArrayEquals(new int[] {-1, 0, 1, 0}, tmpOfScaffold.getParentIndices());
            Assertions.assertArrayEquals(new int[] {4, 3, 2, 1}, ScaffoldTreeTest.getCounts(tmpOfScaffold));
            Assertions.assertEquals(2, tmpOfScaffold.getNodes().get(2).depth());
            Assertions.assertArrayEquals(tmpTree.getNodes().get(tmpTree.indexOf("T1")).moleculeIndices(), tmpOfScaffold.getNodes().get(2).moleculeIndices());
            //the counts of the whole forest
            Assertions.assertEquals(7, tmpOfScaffold.getNumberOfMolecules());
            Assertions.assertEquals(6, tmpOfScaffold.getNumberOfScaffolds());
            Assertions.assertEquals(2, tmpOfScaffold.getNumberOfTrees());
            Assertions.assertEquals(1, tmpOfScaffold.getMinimum());
            Assertions.assertEquals(4, tmpOfScaffold.getNumberOfScaffoldsAtMinimum());
            Assertions.assertFalse(tmpOfScaffold.isNodeLimitApplied());
            for (int i = 0; i < tmpOfScaffold.getNodes().size(); i++) {
                Assertions.assertEquals(0, tmpOfScaffold.getNumberOfHiddenChildren(i));
            }
        }
        ScaffoldTree tmpTreeOfQ = tmpTree.selectTreeOf(tmpTree.indexOf("P1"));
        Assertions.assertEquals(List.of("Q", "P1"), ScaffoldTreeTest.getSmiles(tmpTreeOfQ));
        Assertions.assertArrayEquals(new int[] {-1, 0}, tmpTreeOfQ.getParentIndices());
        Assertions.assertArrayEquals(new int[] {3, 2}, ScaffoldTreeTest.getCounts(tmpTreeOfQ));
        //reduced with the minimum 3: R and S1 are kept and count their left out children
        ScaffoldTree tmpReduced = tmpTree.selectTreeOf(tmpTree.indexOf("T1")).selectFrequent(3, ScaffoldGraphState.NODE_LIMIT, 2);
        Assertions.assertEquals(List.of("R", "S1"), ScaffoldTreeTest.getSmiles(tmpReduced));
        Assertions.assertEquals(1, tmpReduced.getNumberOfHiddenChildren(0));
        Assertions.assertEquals(1, tmpReduced.getNumberOfHiddenChildren(1));
        Assertions.assertThrows(IndexOutOfBoundsException.class, () -> tmpTree.selectTreeOf(-1));
        Assertions.assertThrows(IndexOutOfBoundsException.class, () -> tmpTree.selectTreeOf(tmpTree.getNodes().size()));
        Assertions.assertThrows(IndexOutOfBoundsException.class, () -> tmpTree.getRootIndex(tmpTree.getNodes().size()));
        //random forest of three roots
        ScaffoldTree tmpRandom = ScaffoldTreeBuilder.build(ScaffoldTreeTest.createRandomChains(new Random(19L), 300), aSmiles -> true);
        Assertions.assertEquals(3, tmpRandom.getNumberOfTrees());
        for (int i = 0; i < tmpRandom.getNodes().size(); i++) {
            int tmpRoot = tmpRandom.getRootIndex(i);
            List<String> tmpExpected = IntStream.range(0, tmpRandom.getNodes().size()).filter(aNode -> tmpRandom.getRootIndex(aNode) == tmpRoot)
                    .mapToObj(aNode -> tmpRandom.getNodes().get(aNode).smiles()).toList();
            ScaffoldTree tmpOfScaffold = tmpRandom.selectTreeOf(i);
            Assertions.assertEquals(tmpExpected, ScaffoldTreeTest.getSmiles(tmpOfScaffold));
            ScaffoldTreeTest.assertConnected(tmpRandom, tmpOfScaffold);
        }
    }
    //
    /**
     * Tests the required node of the reduction (see {@link ScaffoldTree#selectFrequent(int, int, int)}): a rare
     * scaffold A3 three rings below the root R, whose ten other children are more frequent, is kept with its whole path
     * to R within a limit of five, and the tree stays connected; a limit shorter than the path keeps only A3 and its
     * nearest ancestor, which becomes a root of the reduced tree; a required node below the minimum and one below the
     * limit change nothing. On a random forest, every required node is kept for every limit, and the tree stays
     * connected whenever the path of the node fits the limit.
     */
    @Test
    void testRequiredNodeKeptWithinNodeLimit() {
        List<String[]> tmpChainList = new ArrayList<>();
        for (int i = 0; i < 10; i++) {
            tmpChainList.add(new String[] {"S" + i, "R"});
            tmpChainList.add(new String[] {"S" + i, "R"});
        }
        tmpChainList.add(new String[] {"A3", "A2", "A1", "R"});
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(tmpChainList.toArray(new String[0][]), aSmiles -> true);
        int tmpRequired = tmpTree.indexOf("A3");
        Assertions.assertEquals(3, tmpTree.getNodes().get(tmpRequired).depth());
        //without the required node, the limit leaves it out
        Assertions.assertEquals(-1, tmpTree.selectFrequent(1, 5).indexOf("A3"));
        Assertions.assertEquals(tmpTree.selectFrequent(1, 5).getNodes(), tmpTree.selectFrequent(1, 5, -1).getNodes());
        //the required node with its path and the most frequent other scaffold
        ScaffoldTree tmpReduced = tmpTree.selectFrequent(1, 5, tmpRequired);
        Assertions.assertEquals(List.of("R", "S0", "A1", "A2", "A3"), ScaffoldTreeTest.getSmiles(tmpReduced));
        ScaffoldTreeTest.assertConnected(tmpTree, tmpReduced);
        Assertions.assertTrue(tmpReduced.isNodeLimitApplied());
        Assertions.assertEquals(14, tmpReduced.getNumberOfScaffoldsAtMinimum());
        Assertions.assertEquals(9, tmpReduced.getNumberOfHiddenChildren(0));
        //a limit shorter than the path: the required node and its nearest ancestor, which becomes a root
        ScaffoldTree tmpCut = tmpTree.selectFrequent(1, 2, tmpRequired);
        Assertions.assertEquals(List.of("A2", "A3"), ScaffoldTreeTest.getSmiles(tmpCut));
        Assertions.assertArrayEquals(new int[] {-1, 0}, tmpCut.getParentIndices());
        Assertions.assertEquals(2, tmpCut.getNodes().get(0).depth());
        Assertions.assertEquals(0, tmpCut.getNumberOfHiddenChildren(0));
        Assertions.assertTrue(tmpCut.isNodeLimitApplied());
        //below the minimum or below the limit, the required node changes nothing
        Assertions.assertEquals(tmpTree.selectFrequent(2, 5).getNodes(), tmpTree.selectFrequent(2, 5, tmpRequired).getNodes());
        Assertions.assertEquals(tmpTree.selectFrequent(1, 100).getNodes(), tmpTree.selectFrequent(1, 100, tmpRequired).getNodes());
        Assertions.assertThrows(IndexOutOfBoundsException.class, () -> tmpTree.selectFrequent(1, 5, tmpTree.getNodes().size()));
        Assertions.assertThrows(IndexOutOfBoundsException.class, () -> tmpTree.selectFrequent(1, 5, -2));
        //random forest
        ScaffoldTree tmpRandom = ScaffoldTreeBuilder.build(ScaffoldTreeTest.createRandomChains(new Random(23L), 200), aSmiles -> true);
        int tmpSize = tmpRandom.getNodes().size();
        for (int r = 0; r < tmpSize; r++) {
            ScaffoldTree.Node tmpRequiredNode = tmpRandom.getNodes().get(r);
            for (int tmpLimit : new int[] {1, 2, 3, 5, 10, 25, tmpSize}) {
                ScaffoldTree tmpReducedRandom = tmpRandom.selectFrequent(1, tmpLimit, r);
                String tmpCase = "required " + tmpRequiredNode.smiles() + ", limit " + tmpLimit;
                Assertions.assertTrue(tmpReducedRandom.indexOf(tmpRequiredNode.smiles()) >= 0, tmpCase);
                Assertions.assertEquals(Math.min(tmpLimit, tmpSize), tmpReducedRandom.getNodes().size(), tmpCase);
                if (tmpRequiredNode.depth() < tmpLimit) {
                    ScaffoldTreeTest.assertConnected(tmpRandom, tmpReducedRandom);
                } else {
                    //only the required node and its nearest ancestors
                    for (ScaffoldTree.Node tmpNode : tmpReducedRandom.getNodes()) {
                        Assertions.assertTrue(tmpRequiredNode.smiles().startsWith(tmpNode.smiles()), tmpCase);
                    }
                }
            }
        }
    }
    //
    /**
     * Creates random scaffold chains: every chain ends in one of a few roots and runs through scaffolds named by their
     * path, so that the parent of every scaffold is unique and frequent scaffolds near the roots are shared by many
     * molecules.
     *
     * @param aRandom random number generator
     * @param aNumberOfMolecules number of chains
     * @return chains, the scaffold of the molecule first
     */
    private static String[][] createRandomChains(Random aRandom, int aNumberOfMolecules) {
        String[][] tmpChains = new String[aNumberOfMolecules][];
        for (int i = 0; i < aNumberOfMolecules; i++) {
            int tmpLength = 1 + aRandom.nextInt(5);
            String[] tmpChain = new String[tmpLength];
            String tmpName = "R" + aRandom.nextInt(3);
            tmpChain[tmpLength - 1] = tmpName;
            for (int j = tmpLength - 2; j >= 0; j--) {
                tmpName = tmpName + "." + aRandom.nextInt(3 + j);
                tmpChain[j] = tmpName;
            }
            tmpChains[i] = tmpChain;
        }
        return tmpChains;
    }
    //
    /**
     * Asserts that the parent of every node of the given tree is contained in at least as many molecules as the node and
     * has a depth one smaller.
     *
     * @param aTree scaffold tree
     */
    private static void assertParentsAtLeastAsFrequent(ScaffoldTree aTree) {
        for (ScaffoldTree.Node tmpNode : aTree.getNodes()) {
            if (!tmpNode.isRoot()) {
                ScaffoldTree.Node tmpParent = aTree.getNodes().get(tmpNode.parentIndex());
                Assertions.assertTrue(tmpParent.getNumberOfMolecules() >= tmpNode.getNumberOfMolecules(), tmpNode.smiles());
                Assertions.assertEquals(tmpParent.depth() + 1, tmpNode.depth(), tmpNode.smiles());
            }
        }
    }
    //
    /**
     * Asserts that the given reduced tree is connected: every kept node has the parent it has in the whole tree, which
     * is kept and comes before it, and its kept children.
     *
     * @param aWholeTree whole tree
     * @param aReducedTree reduced tree
     */
    private static void assertConnected(ScaffoldTree aWholeTree, ScaffoldTree aReducedTree) {
        List<String> tmpWholeSmiles = ScaffoldTreeTest.getSmiles(aWholeTree);
        List<ScaffoldTree.Node> tmpNodes = aReducedTree.getNodes();
        for (int i = 0; i < tmpNodes.size(); i++) {
            ScaffoldTree.Node tmpNode = tmpNodes.get(i);
            ScaffoldTree.Node tmpWholeNode = aWholeTree.getNodes().get(tmpWholeSmiles.indexOf(tmpNode.smiles()));
            if (tmpWholeNode.isRoot()) {
                Assertions.assertTrue(tmpNode.isRoot());
                continue;
            }
            Assertions.assertTrue(tmpNode.parentIndex() >= 0 && tmpNode.parentIndex() < i, tmpNode.smiles());
            Assertions.assertEquals(aWholeTree.getNodes().get(tmpWholeNode.parentIndex()).smiles(), tmpNodes.get(tmpNode.parentIndex()).smiles());
            Assertions.assertTrue(Arrays.stream(tmpNodes.get(tmpNode.parentIndex()).childIndices()).anyMatch(aChild -> aChild == tmpNodes.indexOf(tmpNode)));
        }
        ScaffoldTreeTest.assertParentsAtLeastAsFrequent(aReducedTree);
    }
    //
    /**
     * Returns the unique SMILES of the nodes of the given tree.
     *
     * @param aTree scaffold tree
     * @return SMILES in the order of the nodes
     */
    private static List<String> getSmiles(ScaffoldTree aTree) {
        return aTree.getNodes().stream().map(ScaffoldTree.Node::smiles).toList();
    }
    //
    /**
     * Returns the number of molecules of every node of the given tree.
     *
     * @param aTree scaffold tree
     * @return counts in the order of the nodes
     */
    private static int[] getCounts(ScaffoldTree aTree) {
        return aTree.getNodes().stream().mapToInt(ScaffoldTree.Node::getNumberOfMolecules).toArray();
    }
}
