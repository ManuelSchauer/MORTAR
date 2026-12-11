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
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;

/**
 * Tests the number of hidden children of the nodes of a reduced scaffold network and scaffold tree (see
 * {@link ScaffoldNetwork#getNumberOfHiddenChildren(int)} and {@link ScaffoldTree#getNumberOfHiddenChildren(int)}): the
 * children of a kept scaffold left out by the minimum or the node limit, with ties of the limit, a required node, the
 * network of one scaffold before the reduction, and on random networks against a direct count.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
class HiddenChildrenTest {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Root A (one ring), contained in molecules 0 to 5.
     */
    private static final String A = HiddenChildrenTest.name("A", 1);
    /**
     * AB (two rings) with the parent A, contained in molecules 0, 1 and 2.
     */
    private static final String AB = HiddenChildrenTest.name("AB", 2);
    /**
     * AC (two rings) with the parent A, contained in molecules 2 and 3.
     */
    private static final String AC = HiddenChildrenTest.name("AC", 2);
    /**
     * AD (two rings) with the parent A, contained in molecule 4.
     */
    private static final String AD = HiddenChildrenTest.name("AD", 2);
    /**
     * ABC (three rings) with the parents AB and AC, contained in molecule 2.
     */
    private static final String ABC = HiddenChildrenTest.name("ABC", 3);
    /**
     * Root E (one ring) of the tree, contained in molecule 6.
     */
    private static final String E = HiddenChildrenTest.name("E", 1);
    //</editor-fold>
    //
    /**
     * Tests that the whole network and a reduction that keeps everything have no hidden children, and that the minimum
     * hides the children below it: AD below A, and ABC below both of its parents AB and AC.
     */
    @Test
    void testNetworkMinimum() {
        ScaffoldNetwork tmpNetwork = HiddenChildrenTest.createNetwork();
        Assertions.assertEquals(Map.of(HiddenChildrenTest.A, 0, HiddenChildrenTest.AB, 0, HiddenChildrenTest.AC, 0, HiddenChildrenTest.AD, 0,
                HiddenChildrenTest.ABC, 0), HiddenChildrenTest.getHidden(tmpNetwork));
        Assertions.assertEquals(HiddenChildrenTest.getHidden(tmpNetwork), HiddenChildrenTest.getHidden(tmpNetwork.selectFrequent(1, 250)));
        ScaffoldNetwork tmpFrequent = tmpNetwork.selectFrequent(2, 250);
        Assertions.assertEquals(Map.of(HiddenChildrenTest.A, 1, HiddenChildrenTest.AB, 1, HiddenChildrenTest.AC, 1),
                HiddenChildrenTest.getHidden(tmpFrequent));
        HiddenChildrenTest.assertDirectCount(tmpNetwork, tmpFrequent);
        Assertions.assertThrows(IndexOutOfBoundsException.class, () -> tmpFrequent.getNumberOfHiddenChildren(-1));
        Assertions.assertThrows(IndexOutOfBoundsException.class, () -> tmpFrequent.getNumberOfHiddenChildren(3));
    }
    //
    /**
     * Tests the node limit with a tie: with the limit 3, AD and ABC (one molecule each) are left out; with 4, the tie
     * between them is broken by the number of rings, so that AD is kept and only ABC stays hidden below AB and AC.
     */
    @Test
    void testNetworkNodeLimitWithTie() {
        ScaffoldNetwork tmpNetwork = HiddenChildrenTest.createNetwork();
        ScaffoldNetwork tmpThree = tmpNetwork.selectFrequent(1, 3);
        Assertions.assertEquals(Map.of(HiddenChildrenTest.A, 1, HiddenChildrenTest.AB, 1, HiddenChildrenTest.AC, 1),
                HiddenChildrenTest.getHidden(tmpThree));
        ScaffoldNetwork tmpFour = tmpNetwork.selectFrequent(1, 4);
        Assertions.assertEquals(Map.of(HiddenChildrenTest.A, 0, HiddenChildrenTest.AB, 1, HiddenChildrenTest.AC, 1, HiddenChildrenTest.AD, 0),
                HiddenChildrenTest.getHidden(tmpFour));
        HiddenChildrenTest.assertDirectCount(tmpNetwork, tmpThree);
        HiddenChildrenTest.assertDirectCount(tmpNetwork, tmpFour);
    }
    //
    /**
     * Tests a required node: with the limit 2 and AC required, A and AC are kept, so that AB and AD are hidden below A
     * and ABC below AC.
     */
    @Test
    void testNetworkRequiredNode() {
        ScaffoldNetwork tmpNetwork = HiddenChildrenTest.createNetwork();
        ScaffoldNetwork tmpRequired = tmpNetwork.selectFrequent(1, 2, tmpNetwork.indexOf(HiddenChildrenTest.AC));
        Assertions.assertEquals(Map.of(HiddenChildrenTest.A, 2, HiddenChildrenTest.AC, 1), HiddenChildrenTest.getHidden(tmpRequired));
        HiddenChildrenTest.assertDirectCount(tmpNetwork, tmpRequired);
    }
    //
    /**
     * Tests the network of one scaffold, AB: the lineage itself hides nothing, also not the children AC and AD of its
     * ancestor A, which are not part of it; reduced by the minimum 2 or the limit 2 with AB required, only ABC is hidden,
     * below AB.
     */
    @Test
    void testLineageThenReduction() {
        ScaffoldNetwork tmpNetwork = HiddenChildrenTest.createNetwork();
        ScaffoldNetwork tmpLineage = tmpNetwork.selectLineage(tmpNetwork.indexOf(HiddenChildrenTest.AB));
        Assertions.assertEquals(Map.of(HiddenChildrenTest.A, 0, HiddenChildrenTest.AB, 0, HiddenChildrenTest.ABC, 0),
                HiddenChildrenTest.getHidden(tmpLineage));
        ScaffoldNetwork tmpFrequent = tmpLineage.selectFrequent(2, 250, tmpLineage.indexOf(HiddenChildrenTest.AB));
        Assertions.assertEquals(Map.of(HiddenChildrenTest.A, 0, HiddenChildrenTest.AB, 1), HiddenChildrenTest.getHidden(tmpFrequent));
        ScaffoldNetwork tmpLimited = tmpLineage.selectFrequent(1, 2, tmpLineage.indexOf(HiddenChildrenTest.AB));
        Assertions.assertEquals(Map.of(HiddenChildrenTest.A, 0, HiddenChildrenTest.AB, 1), HiddenChildrenTest.getHidden(tmpLimited));
        HiddenChildrenTest.assertDirectCount(tmpLineage, tmpFrequent);
        HiddenChildrenTest.assertDirectCount(tmpLineage, tmpLimited);
    }
    //
    /**
     * Tests on random networks, for the whole network and the network of every tenth scaffold, with several minima and
     * limits, that every kept scaffold has as many hidden children as it has children in the reduced-from network that
     * are not kept, and that the reduction keeps the same nodes as before.
     */
    @Test
    void testRandomNetworks() {
        for (long tmpSeed : new long[] {3L, 17L}) {
            ScaffoldNetwork tmpNetwork = HiddenChildrenTest.createRandomNetwork(new Random(tmpSeed), 300);
            List<ScaffoldNetwork> tmpSources = new ArrayList<>(List.of(tmpNetwork));
            for (int i = 0; i < tmpNetwork.getNodes().size(); i += 10) {
                tmpSources.add(tmpNetwork.selectLineage(i));
            }
            for (ScaffoldNetwork tmpSource : tmpSources) {
                for (int tmpMinimum : new int[] {1, 2, 4}) {
                    for (int tmpLimit : new int[] {1, 7, 40, 250}) {
                        HiddenChildrenTest.assertDirectCount(tmpSource, tmpSource.selectFrequent(tmpMinimum, tmpLimit));
                        HiddenChildrenTest.assertDirectCount(tmpSource, tmpSource.selectFrequent(tmpMinimum, tmpLimit,
                                tmpSource.getNodes().size() - 1));
                    }
                }
            }
        }
    }
    //
    /**
     * Tests the tree: nothing hidden in the whole tree; the minimum 2 hides AC and AD below A and ABC below AB; with the
     * limit 3, the root E is kept before the scaffolds of the same frequency with a larger depth; with 4, the tie between
     * AC and AD is broken by the preorder, so that only AD stays hidden below A.
     */
    @Test
    void testTree() {
        String[][] tmpChains = {
                {HiddenChildrenTest.AB, HiddenChildrenTest.A},
                {HiddenChildrenTest.AB, HiddenChildrenTest.A},
                {HiddenChildrenTest.ABC, HiddenChildrenTest.AB, HiddenChildrenTest.A},
                {HiddenChildrenTest.AC, HiddenChildrenTest.A},
                {HiddenChildrenTest.AD, HiddenChildrenTest.A},
                {HiddenChildrenTest.A},
                {HiddenChildrenTest.E},
                {}};
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(tmpChains, aSmiles -> true);
        for (int i = 0; i < tmpTree.getNodes().size(); i++) {
            Assertions.assertEquals(0, tmpTree.getNumberOfHiddenChildren(i));
        }
        Assertions.assertEquals(Map.of(HiddenChildrenTest.A, 2, HiddenChildrenTest.AB, 1), HiddenChildrenTest.getHidden(tmpTree.selectFrequent(2, 250)));
        Assertions.assertEquals(Map.of(HiddenChildrenTest.A, 2, HiddenChildrenTest.AB, 1, HiddenChildrenTest.E, 0),
                HiddenChildrenTest.getHidden(tmpTree.selectFrequent(1, 3)));
        Assertions.assertEquals(Map.of(HiddenChildrenTest.A, 1, HiddenChildrenTest.AB, 1, HiddenChildrenTest.AC, 0, HiddenChildrenTest.E, 0),
                HiddenChildrenTest.getHidden(tmpTree.selectFrequent(1, 4)));
        Assertions.assertEquals(Map.of(HiddenChildrenTest.A, 0, HiddenChildrenTest.AB, 0, HiddenChildrenTest.AC, 0, HiddenChildrenTest.AD, 0,
                HiddenChildrenTest.ABC, 0, HiddenChildrenTest.E, 0), HiddenChildrenTest.getHidden(tmpTree.selectFrequent(1, 250)));
        //direct count: the children of the whole tree that are not kept
        ScaffoldTree tmpReduced = tmpTree.selectFrequent(1, 2);
        for (int i = 0; i < tmpReduced.getNodes().size(); i++) {
            ScaffoldTree.Node tmpWholeNode = tmpTree.getNodes().get(HiddenChildrenTest.indexOf(tmpTree, tmpReduced.getNodes().get(i).smiles()));
            int tmpExpected = 0;
            for (int tmpChild : tmpWholeNode.childIndices()) {
                if (HiddenChildrenTest.indexOf(tmpReduced, tmpTree.getNodes().get(tmpChild).smiles()) < 0) {
                    tmpExpected++;
                }
            }
            Assertions.assertEquals(tmpExpected, tmpReduced.getNumberOfHiddenChildren(i));
        }
        Assertions.assertThrows(IndexOutOfBoundsException.class, () -> tmpReduced.getNumberOfHiddenChildren(tmpReduced.getNodes().size()));
    }
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Asserts that every node of the reduced network has as many hidden children as it has children in the network it
     * was reduced from that are not part of the reduced network.
     *
     * @param aSource network the reduction was called on
     * @param aReduced reduced network
     */
    private static void assertDirectCount(ScaffoldNetwork aSource, ScaffoldNetwork aReduced) {
        for (int i = 0; i < aReduced.getNodes().size(); i++) {
            ScaffoldNetwork.Node tmpSourceNode = aSource.getNodes().get(aSource.indexOf(aReduced.getNodes().get(i).smiles()));
            int tmpExpected = 0;
            for (int tmpChild : tmpSourceNode.childIndices()) {
                if (aReduced.indexOf(aSource.getNodes().get(tmpChild).smiles()) < 0) {
                    tmpExpected++;
                }
            }
            Assertions.assertEquals(tmpExpected, aReduced.getNumberOfHiddenChildren(i), tmpSourceNode.smiles());
        }
    }
    //
    /**
     * Returns the number of hidden children of every node of the network by its SMILES.
     *
     * @param aNetwork network
     * @return map from the SMILES to the number of hidden children
     */
    private static Map<String, Integer> getHidden(ScaffoldNetwork aNetwork) {
        Map<String, Integer> tmpMap = new HashMap<>();
        for (int i = 0; i < aNetwork.getNodes().size(); i++) {
            tmpMap.put(aNetwork.getNodes().get(i).smiles(), aNetwork.getNumberOfHiddenChildren(i));
        }
        return tmpMap;
    }
    //
    /**
     * Returns the number of hidden children of every node of the tree by its SMILES.
     *
     * @param aTree tree
     * @return map from the SMILES to the number of hidden children
     */
    private static Map<String, Integer> getHidden(ScaffoldTree aTree) {
        Map<String, Integer> tmpMap = new HashMap<>();
        for (int i = 0; i < aTree.getNodes().size(); i++) {
            tmpMap.put(aTree.getNodes().get(i).smiles(), aTree.getNumberOfHiddenChildren(i));
        }
        return tmpMap;
    }
    //
    /**
     * Returns the index of the node of the tree with the given SMILES.
     *
     * @param aTree tree
     * @param aSmiles SMILES
     * @return index, -1 if the tree has no such node
     */
    private static int indexOf(ScaffoldTree aTree, String aSmiles) {
        for (int i = 0; i < aTree.getNodes().size(); i++) {
            if (aTree.getNodes().get(i).smiles().equals(aSmiles)) {
                return i;
            }
        }
        return -1;
    }
    //
    /**
     * Creates the hand-made network of the constants: molecules 0 and 1 contain AB, molecule 2 ABC with AB and AC,
     * molecule 3 AC, molecule 4 AD, molecule 5 only A, molecule 6 has no ring system.
     *
     * @return whole network
     */
    private static ScaffoldNetwork createNetwork() {
        ScaffoldNetworkBuilder.Reduction tmpNone = ScaffoldNetworkBuilder.Reduction.NONE;
        ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = {
                ScaffoldNetworkBuilder.MoleculeNetwork.ofChain(new String[] {HiddenChildrenTest.AB, HiddenChildrenTest.A}, tmpNone),
                ScaffoldNetworkBuilder.MoleculeNetwork.ofChain(new String[] {HiddenChildrenTest.AB, HiddenChildrenTest.A}, tmpNone),
                new ScaffoldNetworkBuilder.MoleculeNetwork(new String[] {HiddenChildrenTest.ABC, HiddenChildrenTest.AB, HiddenChildrenTest.AC,
                        HiddenChildrenTest.A}, new int[][] {{1, 2}, {3}, {3}, {}}, tmpNone),
                ScaffoldNetworkBuilder.MoleculeNetwork.ofChain(new String[] {HiddenChildrenTest.AC, HiddenChildrenTest.A}, tmpNone),
                ScaffoldNetworkBuilder.MoleculeNetwork.ofChain(new String[] {HiddenChildrenTest.AD, HiddenChildrenTest.A}, tmpNone),
                ScaffoldNetworkBuilder.MoleculeNetwork.ofChain(new String[] {HiddenChildrenTest.A}, tmpNone),
                ScaffoldNetworkBuilder.MoleculeNetwork.ofChain(new String[0], tmpNone)};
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
            tmpScaffolds.add(HiddenChildrenTest.name("S" + (char) ('a' + aRandom.nextInt(26)), tmpRings));
            tmpRingsOfScaffold.add(tmpRings);
            for (int r = tmpRings - 1; r >= 1; r--) {
                int tmpCount = 1 + aRandom.nextInt(3);
                for (int k = 0; k < tmpCount; k++) {
                    String tmpName = HiddenChildrenTest.name("T" + (char) ('a' + r) + (char) ('a' + aRandom.nextInt(5 * r)), r);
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
            tmpNetworks[m] = new ScaffoldNetworkBuilder.MoleculeNetwork(tmpScaffolds.toArray(new String[0]), tmpParents,
                    ScaffoldNetworkBuilder.Reduction.NONE);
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
    //</editor-fold>
}
