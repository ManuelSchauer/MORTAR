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

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Random;
import java.util.Set;
import java.util.TreeSet;

/**
 * Tests the network of one scaffold (see {@link ScaffoldNetwork#selectLineage(int)}): its ancestors and descendants
 * for a node with several parents, a root, a leaf and an isolated node, the induced edges, the kept numbers of
 * molecules and counts, and, on random networks, that the lineage is exactly the node with everything reachable from it
 * upwards and downwards.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
class ScaffoldNetworkLineageTest {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Root R (one ring).
     */
    private static final String R = ScaffoldNetworkLineageTest.name("R", 1);
    /**
     * Root P (one ring).
     */
    private static final String P = ScaffoldNetworkLineageTest.name("P", 1);
    /**
     * Root Q (one ring).
     */
    private static final String Q = ScaffoldNetworkLineageTest.name("Q", 1);
    /**
     * Isolated root I (one ring) that no other scaffold contains.
     */
    private static final String I = ScaffoldNetworkLineageTest.name("I", 1);
    /**
     * RP (two rings) with the parents R and P.
     */
    private static final String RP = ScaffoldNetworkLineageTest.name("RP", 2);
    /**
     * RQ (two rings) with the parents R and Q.
     */
    private static final String RQ = ScaffoldNetworkLineageTest.name("RQ", 2);
    /**
     * RPQ (three rings) with the parents RP and RQ, a leaf with several parents.
     */
    private static final String RPQ = ScaffoldNetworkLineageTest.name("RPQ", 3);
    /**
     * RPR (three rings) with the parent RP, a leaf.
     */
    private static final String RPR = ScaffoldNetworkLineageTest.name("RPR", 3);
    //</editor-fold>
    //
    /**
     * Tests the lineage of RP, a node in the middle: its parents R and P as ancestors, its children RPQ and RPR as
     * descendants, and only the edges among them, so that the edge from RPQ to RQ is left out; the numbers of molecules
     * of the nodes and the counts of the network stay those of the whole network.
     */
    @Test
    void testMiddleNode() {
        ScaffoldNetwork tmpNetwork = ScaffoldNetworkLineageTest.createNetwork();
        int tmpIndex = tmpNetwork.indexOf(ScaffoldNetworkLineageTest.RP);
        Assertions.assertEquals(Set.of(ScaffoldNetworkLineageTest.R, ScaffoldNetworkLineageTest.P),
                ScaffoldNetworkLineageTest.getSmiles(tmpNetwork, tmpNetwork.getAncestorIndices(tmpIndex)));
        Assertions.assertEquals(Set.of(ScaffoldNetworkLineageTest.RPQ, ScaffoldNetworkLineageTest.RPR),
                ScaffoldNetworkLineageTest.getSmiles(tmpNetwork, tmpNetwork.getDescendantIndices(tmpIndex)));
        ScaffoldNetwork tmpLineage = tmpNetwork.selectLineage(tmpIndex);
        Assertions.assertEquals(Set.of(ScaffoldNetworkLineageTest.R, ScaffoldNetworkLineageTest.P, ScaffoldNetworkLineageTest.RP,
                ScaffoldNetworkLineageTest.RPQ, ScaffoldNetworkLineageTest.RPR), ScaffoldNetworkLineageTest.getSmiles(tmpLineage));
        Assertions.assertEquals(Set.of(ScaffoldNetworkLineageTest.RP + ">" + ScaffoldNetworkLineageTest.R,
                ScaffoldNetworkLineageTest.RP + ">" + ScaffoldNetworkLineageTest.P, ScaffoldNetworkLineageTest.RPQ + ">" + ScaffoldNetworkLineageTest.RP,
                ScaffoldNetworkLineageTest.RPR + ">" + ScaffoldNetworkLineageTest.RP), ScaffoldNetworkLineageTest.getEdges(tmpLineage));
        //not recounted: R is contained in molecules 0, 1 and 2, also where RQ is left out
        ScaffoldNetwork.Node tmpR = tmpLineage.getNodes().get(tmpLineage.indexOf(ScaffoldNetworkLineageTest.R));
        Assertions.assertArrayEquals(new int[] {0, 1, 2}, tmpR.moleculeIndices());
        Assertions.assertEquals(tmpNetwork.getNumberOfMolecules(), tmpLineage.getNumberOfMolecules());
        Assertions.assertEquals(tmpNetwork.getNumberOfScaffolds(), tmpLineage.getNumberOfScaffolds());
        Assertions.assertEquals(tmpNetwork.getNumberOfEdges(), tmpLineage.getNumberOfEdges());
        Assertions.assertArrayEquals(tmpNetwork.getAcyclicMoleculeIndices(), tmpLineage.getAcyclicMoleculeIndices());
        Assertions.assertEquals(1, tmpLineage.getMinimum());
        Assertions.assertEquals(5, tmpLineage.getNumberOfScaffoldsAtMinimum());
        Assertions.assertFalse(tmpLineage.isNodeLimitApplied());
        ScaffoldNetworkLineageTest.assertConsistent(tmpLineage);
        //the order of the nodes is kept
        List<String> tmpWholeOrder = tmpNetwork.getNodes().stream().map(ScaffoldNetwork.Node::smiles).toList();
        List<String> tmpLineageOrder = tmpLineage.getNodes().stream().map(ScaffoldNetwork.Node::smiles).toList();
        Assertions.assertEquals(tmpWholeOrder.stream().filter(tmpLineageOrder::contains).toList(), tmpLineageOrder);
    }
    //
    /**
     * Tests the lineage of RPQ, a leaf with several parents: all ancestors through both parents, no descendant.
     */
    @Test
    void testLeafWithSeveralParents() {
        ScaffoldNetwork tmpNetwork = ScaffoldNetworkLineageTest.createNetwork();
        int tmpIndex = tmpNetwork.indexOf(ScaffoldNetworkLineageTest.RPQ);
        Assertions.assertEquals(2, tmpNetwork.getNodes().get(tmpIndex).parentIndices().length);
        Assertions.assertEquals(Set.of(ScaffoldNetworkLineageTest.RP, ScaffoldNetworkLineageTest.RQ, ScaffoldNetworkLineageTest.R,
                ScaffoldNetworkLineageTest.P, ScaffoldNetworkLineageTest.Q), ScaffoldNetworkLineageTest.getSmiles(tmpNetwork, tmpNetwork.getAncestorIndices(tmpIndex)));
        Assertions.assertEquals(0, tmpNetwork.getDescendantIndices(tmpIndex).length);
        ScaffoldNetwork tmpLineage = tmpNetwork.selectLineage(tmpIndex);
        Assertions.assertEquals(6, tmpLineage.getNodes().size());
        //all edges of the whole network among these six scaffolds
        Assertions.assertEquals(6, ScaffoldNetworkLineageTest.getEdges(tmpLineage).size());
        ScaffoldNetworkLineageTest.assertConsistent(tmpLineage);
    }
    //
    /**
     * Tests the lineage of the root R: no ancestor, all scaffolds that contain it as descendants, with the edges among
     * them, so that the other roots P and Q are left out.
     */
    @Test
    void testRoot() {
        ScaffoldNetwork tmpNetwork = ScaffoldNetworkLineageTest.createNetwork();
        int tmpIndex = tmpNetwork.indexOf(ScaffoldNetworkLineageTest.R);
        Assertions.assertEquals(0, tmpNetwork.getAncestorIndices(tmpIndex).length);
        ScaffoldNetwork tmpLineage = tmpNetwork.selectLineage(tmpIndex);
        Assertions.assertEquals(Set.of(ScaffoldNetworkLineageTest.R, ScaffoldNetworkLineageTest.RP, ScaffoldNetworkLineageTest.RQ,
                ScaffoldNetworkLineageTest.RPQ, ScaffoldNetworkLineageTest.RPR), ScaffoldNetworkLineageTest.getSmiles(tmpLineage));
        Assertions.assertEquals(Set.of(ScaffoldNetworkLineageTest.RP + ">" + ScaffoldNetworkLineageTest.R,
                ScaffoldNetworkLineageTest.RQ + ">" + ScaffoldNetworkLineageTest.R, ScaffoldNetworkLineageTest.RPQ + ">" + ScaffoldNetworkLineageTest.RP,
                ScaffoldNetworkLineageTest.RPQ + ">" + ScaffoldNetworkLineageTest.RQ, ScaffoldNetworkLineageTest.RPR + ">" + ScaffoldNetworkLineageTest.RP),
                ScaffoldNetworkLineageTest.getEdges(tmpLineage));
        Assertions.assertEquals(1, tmpLineage.getNodes().stream().filter(ScaffoldNetwork.Node::isRoot).count());
        ScaffoldNetworkLineageTest.assertConsistent(tmpLineage);
    }
    //
    /**
     * Tests the lineage of a leaf with one parent (RPR) and of an isolated node (I): RPR with RP, R and P; I alone,
     * without edges.
     */
    @Test
    void testLeafAndIsolatedNode() {
        ScaffoldNetwork tmpNetwork = ScaffoldNetworkLineageTest.createNetwork();
        ScaffoldNetwork tmpLeaf = tmpNetwork.selectLineage(tmpNetwork.indexOf(ScaffoldNetworkLineageTest.RPR));
        Assertions.assertEquals(Set.of(ScaffoldNetworkLineageTest.RPR, ScaffoldNetworkLineageTest.RP, ScaffoldNetworkLineageTest.R,
                ScaffoldNetworkLineageTest.P), ScaffoldNetworkLineageTest.getSmiles(tmpLeaf));
        Assertions.assertEquals(3, ScaffoldNetworkLineageTest.getEdges(tmpLeaf).size());
        int tmpIsolated = tmpNetwork.indexOf(ScaffoldNetworkLineageTest.I);
        Assertions.assertEquals(0, tmpNetwork.getAncestorIndices(tmpIsolated).length);
        Assertions.assertEquals(0, tmpNetwork.getDescendantIndices(tmpIsolated).length);
        ScaffoldNetwork tmpLineage = tmpNetwork.selectLineage(tmpIsolated);
        Assertions.assertEquals(List.of(ScaffoldNetworkLineageTest.I), tmpLineage.getNodes().stream().map(ScaffoldNetwork.Node::smiles).toList());
        Assertions.assertEquals(0, ScaffoldNetworkLineageTest.getEdges(tmpLineage).size());
        Assertions.assertArrayEquals(new int[] {3}, tmpLineage.getNodes().getFirst().moleculeIndices());
    }
    //
    /**
     * Tests the reduction of a lineage for the display, the search of a node by its unique SMILES and invalid indices.
     */
    @Test
    void testSelectFrequentOfLineageAndInvalidIndices() {
        ScaffoldNetwork tmpNetwork = ScaffoldNetworkLineageTest.createNetwork();
        ScaffoldNetwork tmpLineage = tmpNetwork.selectLineage(tmpNetwork.indexOf(ScaffoldNetworkLineageTest.RP));
        //R in 3, P in 2, RP in 2, RPQ and RPR in 1 molecule
        ScaffoldNetwork tmpFrequent = tmpLineage.selectFrequent(2, 250);
        Assertions.assertEquals(Set.of(ScaffoldNetworkLineageTest.R, ScaffoldNetworkLineageTest.P, ScaffoldNetworkLineageTest.RP),
                ScaffoldNetworkLineageTest.getSmiles(tmpFrequent));
        Assertions.assertEquals(5, tmpLineage.selectFrequent(1, 250).getNodes().size());
        Assertions.assertTrue(tmpLineage.selectFrequent(1, 3).isNodeLimitApplied());
        Assertions.assertEquals(-1, tmpNetwork.indexOf("unknown"));
        Assertions.assertThrows(IndexOutOfBoundsException.class, () -> tmpNetwork.selectLineage(-1));
        Assertions.assertThrows(IndexOutOfBoundsException.class, () -> tmpNetwork.selectLineage(tmpNetwork.getNodes().size()));
        Assertions.assertThrows(IndexOutOfBoundsException.class, () -> tmpNetwork.getAncestorIndices(99));
        Assertions.assertThrows(IndexOutOfBoundsException.class, () -> tmpNetwork.getDescendantIndices(-2));
    }
    //
    /**
     * Tests the lineage of every node of random networks against a direct definition: a scaffold belongs to it if and
     * only if it is the node, or the node can be reached from it by following children (ancestor), or it can be reached
     * from the node (descendant); the edges are exactly the edges of the whole network between two kept scaffolds.
     */
    @Test
    void testRandomNetworks() {
        Random tmpRandom = new Random(17L);
        for (int tmpRun = 0; tmpRun < 5; tmpRun++) {
            ScaffoldNetwork tmpNetwork = ScaffoldNetworkLineageTest.createRandomNetwork(tmpRandom, 60);
            Set<String> tmpWholeEdges = ScaffoldNetworkLineageTest.getEdges(tmpNetwork);
            for (int i = 0; i < tmpNetwork.getNodes().size(); i++) {
                Set<Integer> tmpExpected = new TreeSet<>();
                for (int j = 0; j < tmpNetwork.getNodes().size(); j++) {
                    if (j == i || ScaffoldNetworkLineageTest.isReachable(tmpNetwork, j, i) || ScaffoldNetworkLineageTest.isReachable(tmpNetwork, i, j)) {
                        tmpExpected.add(j);
                    }
                }
                Set<String> tmpExpectedSmiles = new HashSet<>();
                tmpExpected.forEach(anIndex -> tmpExpectedSmiles.add(tmpNetwork.getNodes().get(anIndex).smiles()));
                ScaffoldNetwork tmpLineage = tmpNetwork.selectLineage(i);
                Assertions.assertEquals(tmpExpectedSmiles, ScaffoldNetworkLineageTest.getSmiles(tmpLineage));
                Set<String> tmpExpectedEdges = new HashSet<>();
                for (String tmpEdge : tmpWholeEdges) {
                    String[] tmpEnds = tmpEdge.split(">");
                    if (tmpExpectedSmiles.contains(tmpEnds[0]) && tmpExpectedSmiles.contains(tmpEnds[1])) {
                        tmpExpectedEdges.add(tmpEdge);
                    }
                }
                Assertions.assertEquals(tmpExpectedEdges, ScaffoldNetworkLineageTest.getEdges(tmpLineage));
                ScaffoldNetworkLineageTest.assertConsistent(tmpLineage);
            }
        }
    }
    //
    /**
     * Creates the hand-made network of the class constants from five molecules: RPQ (network RPQ, RP, RQ, R, P, Q), RPR
     * (RPR, RP, R, P), RQ (RQ, R, Q), I, and an acyclic molecule.
     *
     * @return whole network
     */
    private static ScaffoldNetwork createNetwork() {
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = {
                new ScaffoldNetworkBuilder.MoleculeNetwork(new String[] {ScaffoldNetworkLineageTest.RPQ, ScaffoldNetworkLineageTest.RP,
                        ScaffoldNetworkLineageTest.RQ, ScaffoldNetworkLineageTest.R, ScaffoldNetworkLineageTest.P, ScaffoldNetworkLineageTest.Q},
                        new int[][] {{1, 2}, {3, 4}, {3, 5}, {}, {}, {}}, ScaffoldNetworkBuilder.Reduction.NONE),
                new ScaffoldNetworkBuilder.MoleculeNetwork(new String[] {ScaffoldNetworkLineageTest.RPR, ScaffoldNetworkLineageTest.RP,
                        ScaffoldNetworkLineageTest.R, ScaffoldNetworkLineageTest.P}, new int[][] {{1}, {2, 3}, {}, {}}, ScaffoldNetworkBuilder.Reduction.NONE),
                new ScaffoldNetworkBuilder.MoleculeNetwork(new String[] {ScaffoldNetworkLineageTest.RQ, ScaffoldNetworkLineageTest.R,
                        ScaffoldNetworkLineageTest.Q}, new int[][] {{1, 2}, {}, {}}, ScaffoldNetworkBuilder.Reduction.NONE),
                ScaffoldNetworkBuilder.MoleculeNetwork.ofChain(new String[] {ScaffoldNetworkLineageTest.I}, ScaffoldNetworkBuilder.Reduction.NONE),
                ScaffoldNetworkBuilder.MoleculeNetwork.ofChain(new String[0], ScaffoldNetworkBuilder.Reduction.NONE)};
        return ScaffoldNetworkBuilder.build(tmpNetworks, aSmiles -> true);
    }
    //
    /**
     * Creates a random network: every molecule has a scaffold of one to four rings and, for every smaller number of
     * rings, one to three scaffolds of a small pool, each linked to one or more scaffolds with one ring fewer.
     *
     * @param aRandom random number generator
     * @param aNumberOfMolecules number of molecules
     * @return whole network
     */
    private static ScaffoldNetwork createRandomNetwork(Random aRandom, int aNumberOfMolecules) {
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = new ScaffoldNetworkBuilder.MoleculeNetwork[aNumberOfMolecules];
        for (int m = 0; m < aNumberOfMolecules; m++) {
            int tmpRings = 1 + aRandom.nextInt(4);
            List<String> tmpScaffolds = new ArrayList<>();
            List<Integer> tmpRingsOfScaffold = new ArrayList<>();
            tmpScaffolds.add(ScaffoldNetworkLineageTest.name(ScaffoldNetworkLineageTest.prefix(aRandom.nextInt(30)), tmpRings));
            tmpRingsOfScaffold.add(tmpRings);
            for (int r = tmpRings - 1; r >= 1; r--) {
                int tmpCount = 1 + aRandom.nextInt(3);
                for (int k = 0; k < tmpCount; k++) {
                    String tmpName = ScaffoldNetworkLineageTest.name(ScaffoldNetworkLineageTest.prefix(100 * r + aRandom.nextInt(5 * r)), r);
                    if (!tmpScaffolds.contains(tmpName)) {
                        tmpScaffolds.add(tmpName);
                        tmpRingsOfScaffold.add(r);
                    }
                }
            }
            int[][] tmpParents = new int[tmpScaffolds.size()][];
            for (int j = 0; j < tmpScaffolds.size(); j++) {
                List<Integer> tmpChosen = new ArrayList<>();
                for (int k = 0; k < tmpScaffolds.size(); k++) {
                    if (tmpRingsOfScaffold.get(k) == tmpRingsOfScaffold.get(j) - 1 && (tmpChosen.isEmpty() || aRandom.nextBoolean())) {
                        tmpChosen.add(k);
                    }
                }
                tmpParents[j] = tmpChosen.stream().mapToInt(Integer::intValue).toArray();
            }
            tmpNetworks[m] = new ScaffoldNetworkBuilder.MoleculeNetwork(tmpScaffolds.toArray(new String[0]), tmpParents, ScaffoldNetworkBuilder.Reduction.NONE);
        }
        return ScaffoldNetworkBuilder.build(tmpNetworks, aSmiles -> true);
    }
    //
    /**
     * Returns a scaffold name with the given number of rings for {@link ScaffoldNetworkBuilder#countRings(String)}: the
     * prefix followed by two ring closure digits per ring.
     *
     * @param aPrefix prefix without digits
     * @param aNumberOfRings number of rings
     * @return name
     */
    private static String name(String aPrefix, int aNumberOfRings) {
        return aPrefix + "11".repeat(aNumberOfRings);
    }
    //
    /**
     * Returns a prefix without digits for a random scaffold: "S" followed by the given number written in letters.
     *
     * @param aNumber non-negative number
     * @return prefix
     */
    private static String prefix(int aNumber) {
        return "S" + (char) ('a' + aNumber / 26) + (char) ('a' + aNumber % 26);
    }
    //
    /**
     * Returns whether the target node can be reached from the start node by following children.
     *
     * @param aNetwork network
     * @param aStart index of the start node
     * @param aTarget index of the target node
     * @return true if the target is a descendant of the start
     */
    private static boolean isReachable(ScaffoldNetwork aNetwork, int aStart, int aTarget) {
        List<Integer> tmpStack = new ArrayList<>(List.of(aStart));
        Set<Integer> tmpVisited = new HashSet<>();
        while (!tmpStack.isEmpty()) {
            int tmpNode = tmpStack.removeLast();
            for (int tmpChild : aNetwork.getNodes().get(tmpNode).childIndices()) {
                if (tmpChild == aTarget) {
                    return true;
                }
                if (tmpVisited.add(tmpChild)) {
                    tmpStack.add(tmpChild);
                }
            }
        }
        return false;
    }
    //
    /**
     * Asserts that the parent and child indices of a network agree.
     *
     * @param aNetwork network
     */
    private static void assertConsistent(ScaffoldNetwork aNetwork) {
        for (int i = 0; i < aNetwork.getNodes().size(); i++) {
            for (int tmpParent : aNetwork.getNodes().get(i).parentIndices()) {
                int tmpChild = i;
                Assertions.assertTrue(Arrays.stream(aNetwork.getNodes().get(tmpParent).childIndices()).anyMatch(aChild -> aChild == tmpChild));
            }
        }
    }
    //
    /**
     * Returns the unique SMILES of all nodes of a network.
     *
     * @param aNetwork network
     * @return set of the unique SMILES
     */
    private static Set<String> getSmiles(ScaffoldNetwork aNetwork) {
        Set<String> tmpSet = new HashSet<>();
        aNetwork.getNodes().forEach(aNode -> tmpSet.add(aNode.smiles()));
        return tmpSet;
    }
    //
    /**
     * Returns the unique SMILES of the given nodes of a network.
     *
     * @param aNetwork network
     * @param anIndices indices of nodes
     * @return set of the unique SMILES
     */
    private static Set<String> getSmiles(ScaffoldNetwork aNetwork, int[] anIndices) {
        Set<String> tmpSet = new HashSet<>();
        for (int tmpIndex : anIndices) {
            tmpSet.add(aNetwork.getNodes().get(tmpIndex).smiles());
        }
        return tmpSet;
    }
    //
    /**
     * Returns the edges of a network as "child>parent" of their unique SMILES.
     *
     * @param aNetwork network
     * @return set of the edges
     */
    private static Set<String> getEdges(ScaffoldNetwork aNetwork) {
        Set<String> tmpSet = new HashSet<>();
        for (ScaffoldNetwork.Node tmpNode : aNetwork.getNodes()) {
            for (int tmpParent : tmpNode.parentIndices()) {
                tmpSet.add(tmpNode.smiles() + ">" + aNetwork.getNodes().get(tmpParent).smiles());
            }
        }
        return tmpSet;
    }
}
