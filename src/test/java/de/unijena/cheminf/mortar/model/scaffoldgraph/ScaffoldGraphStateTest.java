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
import org.openscience.cdk.tools.scaffold.ScaffoldGenerator;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.stream.IntStream;

/**
 * Tests the display state of the scaffold graph window (see {@link ScaffoldGraphState}) without JavaFX: the conversion
 * and clamping of a typed minimum with "auto" for the default, the minimum per selection and graph type with its bound,
 * the tree and the network of one scaffold with their own minimum, that the focused scaffold is kept within the node
 * limit, and the
 * state of the build button: whether the choices differ from the shown graph, which minimum the field shows for them
 * and which minimum Build uses.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
class ScaffoldGraphStateTest {
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    ScaffoldGraphStateTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Tests the conversion of typed text into a minimum: "0" gives 1, a number above the maximum the maximum, also one
     * beyond the range of int, and an empty field or a text that is no number the previous minimum.
     */
    @Test
    void testParseMinimum() {
        Assertions.assertEquals(1, ScaffoldGraphState.parseMinimum("0", 7, 583));
        Assertions.assertEquals(7, ScaffoldGraphState.parseMinimum("abc", 7, 583));
        Assertions.assertEquals(7, ScaffoldGraphState.parseMinimum("", 7, 583));
        Assertions.assertEquals(7, ScaffoldGraphState.parseMinimum(null, 7, 583));
        Assertions.assertEquals(7, ScaffoldGraphState.parseMinimum("-3", 7, 583));
        Assertions.assertEquals(583, ScaffoldGraphState.parseMinimum("99999999999", 7, 583));
        Assertions.assertEquals(583, ScaffoldGraphState.parseMinimum("100000", 7, 583));
        Assertions.assertEquals(583, ScaffoldGraphState.parseMinimum("2147483648", 7, 583));
        Assertions.assertEquals(12, ScaffoldGraphState.parseMinimum(" 012 ", 7, 583));
        //a previous minimum beyond a smaller maximum is clamped as well
        Assertions.assertEquals(5, ScaffoldGraphState.parseMinimum("x", 7, 5));
        Assertions.assertEquals(1, ScaffoldGraphState.clampMinimum(-4, 0));
    }
    //
    /**
     * Tests that a chosen minimum is clamped, kept per selection and graph type, and that the network of one scaffold has
     * its own minimum, starting with 1, while the minimum of the whole network is restored when it is left.
     */
    @Test
    void testChosenMinimumAndFocus() {
        ScaffoldNetwork tmpNetwork = ScaffoldGraphStateTest.createChainNetwork(5);
        ScaffoldGraphState.GraphKey tmpKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.NETWORK, ScaffoldGraphStateTest.bits(0, 1, 2));
        ScaffoldGraphState tmpState = new ScaffoldGraphState();
        //default of the whole network
        Assertions.assertEquals(1, tmpState.getMinimum(tmpKey, null, tmpNetwork));
        Assertions.assertEquals(3, tmpState.chooseMinimum(tmpKey, 100000, 3));
        Assertions.assertEquals(1, tmpState.chooseMinimum(tmpKey, 0, 3));
        Assertions.assertEquals(2, tmpState.chooseMinimum(tmpKey, 2, 3));
        Assertions.assertEquals(2, tmpState.getMinimum(tmpKey, null, tmpNetwork));
        //an equal key of another bit set object finds the minimum
        Assertions.assertEquals(2, tmpState.getMinimum(new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.NETWORK,
                ScaffoldGraphStateTest.bits(0, 1, 2)), null, tmpNetwork));
        tmpState.focus("S2");
        Assertions.assertEquals(1, tmpState.getMinimum(tmpKey, null, tmpNetwork));
        tmpState.chooseMinimum(tmpKey, 3, 3);
        Assertions.assertEquals(3, tmpState.getMinimum(tmpKey, null, tmpNetwork));
        ScaffoldGraphState tmpCopy = tmpState.copy();
        Assertions.assertTrue(tmpState.clearFocus());
        Assertions.assertFalse(tmpState.clearFocus());
        Assertions.assertEquals(2, tmpState.getMinimum(tmpKey, null, tmpNetwork));
        //the copy is independent
        Assertions.assertEquals("S2", tmpCopy.getFocusedSmiles());
        Assertions.assertEquals(3, tmpCopy.getMinimum(tmpKey, null, tmpNetwork));
        //a focus missing from the network of a changed selection is dropped
        tmpCopy.focus("not in the network");
        tmpCopy.clearFocusIfMissing(null, tmpNetwork);
        Assertions.assertNull(tmpCopy.getFocusedSmiles());
    }
    //
    /**
     * Tests that only the most recently used chosen minima are kept (see {@link ScaffoldGraphState#NUMBER_OF_KEPT_MINIMA}).
     */
    @Test
    void testChosenMinimaAreBounded() {
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(new String[][] {{"A"}}, aSmiles -> true);
        ScaffoldGraphState tmpState = new ScaffoldGraphState();
        ScaffoldGraphState.GraphKey tmpFirst = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE, ScaffoldGraphStateTest.bits(0));
        tmpState.chooseMinimum(tmpFirst, 9, 100);
        for (int i = 1; i <= ScaffoldGraphState.NUMBER_OF_KEPT_MINIMA; i++) {
            tmpState.chooseMinimum(new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE, ScaffoldGraphStateTest.bits(i)), 9, 100);
        }
        //the first one was evicted and falls back to the default of its graph
        Assertions.assertEquals(1, tmpState.getMinimum(tmpFirst, tmpTree, null));
        Assertions.assertEquals(9, tmpState.getMinimum(new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE,
                ScaffoldGraphStateTest.bits(ScaffoldGraphState.NUMBER_OF_KEPT_MINIMA)), tmpTree, null));
    }
    //
    /**
     * Tests that the focused scaffold of a network of one scaffold is shown with a path to a root even if it has more
     * ancestors than the node limit (review finding N1): a star of 300 frequent single rings around a rare central
     * scaffold.
     */
    @Test
    void testFocusedScaffoldKeptWithinNodeLimit() {
        int tmpNumberOfAncestors = ScaffoldGraphState.NODE_LIMIT + 50;
        //every ancestor in one more molecule than the focused scaffold, so that it comes last in the order
        List<ScaffoldNetworkBuilder.MoleculeNetwork> tmpNetworks = new ArrayList<>();
        String[] tmpScaffolds = new String[tmpNumberOfAncestors + 1];
        int[][] tmpParents = new int[tmpNumberOfAncestors + 1][];
        //the focused scaffold has two rings more than the single rings (see ScaffoldNetworkBuilder.countRings)
        tmpScaffolds[0] = "C1CC2CC3CC(C1)C23";
        tmpParents[0] = new int[tmpNumberOfAncestors];
        for (int i = 1; i <= tmpNumberOfAncestors; i++) {
            tmpScaffolds[i] = "C1CC" + "C".repeat(i) + "1";
            tmpParents[i] = new int[0];
            tmpParents[0][i - 1] = i;
            tmpNetworks.add(ScaffoldNetworkBuilder.MoleculeNetwork.ofChain(new String[] {tmpScaffolds[i]}, ScaffoldNetworkBuilder.Reduction.NONE));
        }
        tmpNetworks.add(new ScaffoldNetworkBuilder.MoleculeNetwork(tmpScaffolds, tmpParents, ScaffoldNetworkBuilder.Reduction.NONE));
        ScaffoldNetwork tmpWhole = ScaffoldNetworkBuilder.build(tmpNetworks.toArray(new ScaffoldNetworkBuilder.MoleculeNetwork[0]), aSmiles -> true);
        ScaffoldGraphState tmpState = new ScaffoldGraphState();
        tmpState.focus(tmpScaffolds[0]);
        ScaffoldNetwork tmpShown = tmpState.selectShownNetwork(tmpWhole, 1);
        Assertions.assertEquals(ScaffoldGraphState.NODE_LIMIT, tmpShown.getNodes().size());
        Assertions.assertTrue(tmpShown.isNodeLimitApplied());
        int tmpFocusIndex = tmpShown.indexOf(tmpScaffolds[0]);
        Assertions.assertTrue(tmpFocusIndex >= 0);
        //connected to at least one shown parent
        Assertions.assertTrue(tmpShown.getNodes().get(tmpFocusIndex).parentIndices().length > 0);
        //without the required node, the limit leaves it out
        ScaffoldNetwork tmpLineage = tmpWhole.selectLineage(tmpWhole.indexOf(tmpScaffolds[0]));
        Assertions.assertEquals(-1, tmpLineage.selectFrequent(1, ScaffoldGraphState.NODE_LIMIT).indexOf(tmpScaffolds[0]));
        //below the limit, the required node changes nothing
        Assertions.assertEquals(tmpLineage.selectFrequent(1, 1000).getNodes(),
                tmpLineage.selectFrequent(1, 1000, tmpLineage.indexOf(tmpScaffolds[0])).getNodes());
    }
    //
    /**
     * Tests the default minimum and the shown scaffolds of the tree: the default keeps at most the target number of
     * scaffolds, and the shown SMILES follow the minimum.
     */
    @Test
    void testShownSmilesOfTree() {
        List<String[]> tmpChains = new ArrayList<>();
        for (int i = 0; i < 40; i++) {
            tmpChains.add(new String[] {"S" + i, "R"});
        }
        tmpChains.add(new String[] {"S0", "R"});
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(tmpChains.toArray(new String[0][]), aSmiles -> true);
        int tmpDefault = ScaffoldGraphState.getDefaultMinimum(tmpTree, null);
        Assertions.assertEquals(2, tmpDefault);
        ScaffoldGraphState tmpState = new ScaffoldGraphState();
        Assertions.assertEquals(List.of("R", "S0"), tmpState.getShownSmiles(tmpTree, null, tmpDefault));
        Assertions.assertEquals(41, tmpState.getShownSmiles(tmpTree, null, 1).size());
    }
    //
    /**
     * Tests the adjustable node limit: default {@link ScaffoldGraphState#NODE_LIMIT}, the bounds, kept by a copy and by
     * clearing, and used by the reduction of the tree, the network and the network of one scaffold.
     */
    @Test
    void testNodeLimit() {
        int tmpNumberOfScaffolds = ScaffoldGraphState.MAXIMUM_NODE_LIMIT + 20;
        List<String[]> tmpChains = new ArrayList<>();
        List<ScaffoldNetworkBuilder.MoleculeNetwork> tmpNetworks = new ArrayList<>();
        for (int i = 0; i < tmpNumberOfScaffolds; i++) {
            tmpChains.add(new String[] {"S" + i, "R"});
            tmpNetworks.add(ScaffoldNetworkBuilder.MoleculeNetwork.ofChain(new String[] {"C1CC" + "C".repeat(i) + "1"},
                    ScaffoldNetworkBuilder.Reduction.NONE));
        }
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(tmpChains.toArray(new String[0][]), aSmiles -> true);
        ScaffoldNetwork tmpNetwork = ScaffoldNetworkBuilder.build(tmpNetworks.toArray(new ScaffoldNetworkBuilder.MoleculeNetwork[0]), aSmiles -> true);
        ScaffoldGraphState tmpState = new ScaffoldGraphState();
        Assertions.assertEquals(ScaffoldGraphState.NODE_LIMIT, tmpState.getNodeLimit());
        Assertions.assertEquals(ScaffoldGraphState.NODE_LIMIT, tmpState.selectShownTree(tmpTree, 1).getNodes().size());
        Assertions.assertEquals(ScaffoldGraphState.NODE_LIMIT, tmpState.selectShownNetwork(tmpNetwork, 1).getNodes().size());
        Assertions.assertEquals(tmpState.selectShownNetwork(tmpNetwork, 1).getNodes(), tmpNetwork.selectFrequent(1, ScaffoldGraphState.NODE_LIMIT).getNodes());
        for (int tmpLimit : new int[] {ScaffoldGraphState.MINIMUM_NODE_LIMIT, 500, ScaffoldGraphState.MAXIMUM_NODE_LIMIT}) {
            tmpState.setNodeLimit(tmpLimit);
            Assertions.assertEquals(tmpLimit, tmpState.getNodeLimit());
            Assertions.assertEquals(tmpLimit, tmpState.selectShownTree(tmpTree, 1).getNodes().size());
            Assertions.assertTrue(tmpState.selectShownTree(tmpTree, 1).isNodeLimitApplied());
            Assertions.assertEquals(tmpLimit, tmpState.selectShownNetwork(tmpNetwork, 1).getNodes().size());
            Assertions.assertEquals(tmpLimit, tmpState.getShownSmiles(null, tmpNetwork, 1).size());
            Assertions.assertEquals(tmpLimit, tmpState.copy().getNodeLimit());
        }
        //the network of one scaffold: the lineage of the root of the chain network is reduced by the limit as well
        ScaffoldNetwork tmpChain = ScaffoldGraphStateTest.createChainNetwork(40);
        tmpState.setNodeLimit(ScaffoldGraphState.MINIMUM_NODE_LIMIT);
        tmpState.focus(tmpChain.getNodes().get(0).smiles());
        Assertions.assertEquals(ScaffoldGraphState.MINIMUM_NODE_LIMIT, tmpState.selectShownNetwork(tmpChain, 1).getNodes().size());
        tmpState.clear();
        Assertions.assertEquals(ScaffoldGraphState.MINIMUM_NODE_LIMIT, tmpState.getNodeLimit());
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpState.setNodeLimit(ScaffoldGraphState.MINIMUM_NODE_LIMIT - 1));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpState.setNodeLimit(ScaffoldGraphState.MAXIMUM_NODE_LIMIT + 1));
        Assertions.assertEquals(ScaffoldGraphState.MINIMUM_NODE_LIMIT, tmpState.getNodeLimit());
        Assertions.assertTrue(ScaffoldGraphState.MINIMUM_NODE_LIMIT >= ScaffoldGraphState.DEFAULT_NUMBER_OF_SCAFFOLDS);
        Assertions.assertTrue(ScaffoldGraphState.MINIMUM_NODE_LIMIT >= ScaffoldGraphState.DEFAULT_NUMBER_OF_NETWORK_SCAFFOLDS);
    }
    //
    /**
     * Tests the representation of the default minimum in the minimum field: "auto" and its beginning in any case give
     * {@link ScaffoldGraphState#AUTOMATIC_MINIMUM}, which is shown as "auto"; an empty field keeps "auto"; the field
     * accepts digits except a single "0" and the beginning of "auto", nothing else.
     */
    @Test
    void testAutomaticMinimumInField() {
        Assertions.assertEquals("auto", ScaffoldGraphState.getAutomaticMinimumText());
        Assertions.assertEquals("auto", ScaffoldGraphState.formatMinimum(ScaffoldGraphState.AUTOMATIC_MINIMUM));
        Assertions.assertEquals("auto", ScaffoldGraphState.formatMinimum(-1));
        Assertions.assertEquals("7", ScaffoldGraphState.formatMinimum(7));
        for (String tmpText : new String[] {"auto", "AUTO", " Au ", "a"}) {
            Assertions.assertEquals(ScaffoldGraphState.AUTOMATIC_MINIMUM, ScaffoldGraphState.parseMinimum(tmpText, 7, 583), tmpText);
        }
        //an empty field or another text keeps the previous minimum, also "auto"
        Assertions.assertEquals(ScaffoldGraphState.AUTOMATIC_MINIMUM, ScaffoldGraphState.parseMinimum("", ScaffoldGraphState.AUTOMATIC_MINIMUM, 583));
        Assertions.assertEquals(ScaffoldGraphState.AUTOMATIC_MINIMUM, ScaffoldGraphState.parseMinimum("autos", ScaffoldGraphState.AUTOMATIC_MINIMUM, 583));
        Assertions.assertEquals(7, ScaffoldGraphState.parseMinimum("autos", 7, 583));
        //a number is used as typed, clamped as before
        Assertions.assertEquals(5, ScaffoldGraphState.parseMinimum("5", ScaffoldGraphState.AUTOMATIC_MINIMUM, 583));
        Assertions.assertEquals(1, ScaffoldGraphState.parseMinimum("0", ScaffoldGraphState.AUTOMATIC_MINIMUM, 583));
        for (String tmpText : new String[] {"", "1", "12", "007", "a", "au", "AUT", "auto"}) {
            Assertions.assertTrue(ScaffoldGraphState.isMinimumFieldText(tmpText), tmpText);
        }
        for (String tmpText : new String[] {"0", "-1", "1a", "autos", "b", " auto", "1.5"}) {
            Assertions.assertFalse(ScaffoldGraphState.isMinimumFieldText(tmpText), tmpText);
        }
        Assertions.assertTrue(ScaffoldGraphState.isMinimumFieldText(null));
    }
    //
    /**
     * Tests whether Build is enabled and the choices are pending: without shown graph always (unless no molecule is
     * selected or a calculation runs), with the choices of the shown graph not, with another graph type, scaffold mode,
     * selection or minimum again; "auto" equals the default of the shown graph.
     */
    @Test
    void testBuildEnabled() {
        ScaffoldTree tmpTree = ScaffoldGraphStateTest.createTreeWithDefaultMinimum2();
        ScaffoldGraphState.GraphKey tmpKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE, ScaffoldGraphStateTest.bits(0, 1, 2, 3));
        ScaffoldGraphState tmpState = new ScaffoldGraphState();
        //nothing shown
        Assertions.assertNull(tmpState.getShownKey());
        Assertions.assertTrue(tmpState.isPending(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM));
        Assertions.assertTrue(tmpState.isBuildEnabled(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM, false));
        Assertions.assertTrue(tmpState.isBuildEnabled(tmpKey, 3, false));
        Assertions.assertFalse(tmpState.isBuildEnabled(tmpKey, 3, true));
        Assertions.assertFalse(tmpState.isBuildEnabled(null, 3, false));
        //built with "auto": shown with the default 2
        Assertions.assertEquals(ScaffoldGraphState.AUTOMATIC_MINIMUM, tmpState.requestMinimum(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM, 4));
        Assertions.assertEquals(2, tmpState.showGraph(tmpKey, tmpTree, null));
        Assertions.assertEquals(tmpKey, tmpState.getShownKey());
        Assertions.assertEquals(2, tmpState.getShownMinimum());
        Assertions.assertFalse(tmpState.isPending(tmpKey, 2));
        Assertions.assertFalse(tmpState.isPending(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM));
        Assertions.assertFalse(tmpState.isBuildEnabled(tmpKey, 2, false));
        //another minimum, also one that is clamped to another value
        Assertions.assertTrue(tmpState.isBuildEnabled(tmpKey, 3, false));
        Assertions.assertTrue(tmpState.isPending(tmpKey, 1));
        Assertions.assertTrue(tmpState.isPending(tmpKey, 100));
        //another graph type, scaffold mode or selection; no selection
        Assertions.assertTrue(tmpState.isBuildEnabled(new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.NETWORK, ScaffoldGraphStateTest.bits(0, 1, 2, 3)),
                2, false));
        Assertions.assertTrue(tmpState.isBuildEnabled(new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE,
                ScaffoldGenerator.ScaffoldModeOption.MURCKO_FRAMEWORK, ScaffoldGraphStateTest.bits(0, 1, 2, 3)), 2, false));
        Assertions.assertTrue(tmpState.isBuildEnabled(new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE, ScaffoldGraphStateTest.bits(0, 1, 2)),
                2, false));
        Assertions.assertTrue(tmpState.isPending(null, 2));
        Assertions.assertFalse(tmpState.isBuildEnabled(null, 2, false));
        //built with 3: "auto" now differs, since it gives the default 2; a number beyond the selection is clamped to 4
        tmpState.requestMinimum(tmpKey, 3, 4);
        Assertions.assertEquals(3, tmpState.showGraph(tmpKey, tmpTree, null));
        Assertions.assertFalse(tmpState.isBuildEnabled(tmpKey, 3, false));
        Assertions.assertTrue(tmpState.isBuildEnabled(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM, false));
        tmpState.requestMinimum(tmpKey, 100, 4);
        Assertions.assertEquals(4, tmpState.showGraph(tmpKey, tmpTree, null));
        Assertions.assertFalse(tmpState.isPending(tmpKey, 100));
        //nothing shown any more
        tmpState.clearShown();
        Assertions.assertNull(tmpState.getShownKey());
        Assertions.assertTrue(tmpState.isBuildEnabled(tmpKey, 4, false));
    }
    //
    /**
     * Tests which minimum the field shows for the choices and which minimum Build uses: the minimum of the shown graph
     * for its choices, otherwise the remembered one of the key, otherwise "auto"; "auto" forgets a remembered minimum and
     * gives the default of the graph, a number is clamped and remembered per key.
     */
    @Test
    void testFieldMinimumOfChoices() {
        ScaffoldTree tmpTree = ScaffoldGraphStateTest.createTreeWithDefaultMinimum2();
        ScaffoldGraphState.GraphKey tmpTreeKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE, ScaffoldGraphStateTest.bits(0, 1, 2, 3));
        ScaffoldGraphState.GraphKey tmpNetworkKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.NETWORK, ScaffoldGraphStateTest.bits(0, 1, 2, 3));
        ScaffoldGraphState tmpState = new ScaffoldGraphState();
        Assertions.assertEquals(ScaffoldGraphState.AUTOMATIC_MINIMUM, tmpState.getFieldMinimum(tmpTreeKey));
        Assertions.assertEquals(ScaffoldGraphState.AUTOMATIC_MINIMUM, tmpState.getFieldMinimum(null));
        //built with "auto": the field of the shown choices shows the minimum used, the other key stays "auto"
        tmpState.requestMinimum(tmpTreeKey, ScaffoldGraphState.AUTOMATIC_MINIMUM, 4);
        tmpState.showGraph(tmpTreeKey, tmpTree, null);
        Assertions.assertEquals(2, tmpState.getFieldMinimum(tmpTreeKey));
        Assertions.assertEquals(ScaffoldGraphState.AUTOMATIC_MINIMUM, tmpState.getFieldMinimum(tmpNetworkKey));
        //a number typed for the network is remembered for it, clamped to the number of selected molecules
        Assertions.assertEquals(4, tmpState.requestMinimum(tmpNetworkKey, 9, 4));
        Assertions.assertEquals(4, tmpState.getFieldMinimum(tmpNetworkKey));
        ScaffoldNetwork tmpNetwork = ScaffoldGraphStateTest.createChainNetwork(5);
        Assertions.assertEquals(4, tmpState.showGraph(tmpNetworkKey, null, tmpNetwork));
        //the tree was built with "auto": it remembers no number
        Assertions.assertEquals(ScaffoldGraphState.AUTOMATIC_MINIMUM, tmpState.getFieldMinimum(tmpTreeKey));
        Assertions.assertEquals(2, tmpState.getMinimum(tmpTreeKey, tmpTree, null));
        //"auto" for the network forgets the 4
        Assertions.assertEquals(ScaffoldGraphState.AUTOMATIC_MINIMUM, tmpState.requestMinimum(tmpNetworkKey, ScaffoldGraphState.AUTOMATIC_MINIMUM, 4));
        Assertions.assertEquals(1, tmpState.showGraph(tmpNetworkKey, null, tmpNetwork));
        Assertions.assertEquals(1, tmpState.getFieldMinimum(tmpNetworkKey));
        //a copy and clear keep or forget the shown graph
        Assertions.assertEquals(tmpNetworkKey, tmpState.copy().getShownKey());
        tmpState.clear();
        Assertions.assertNull(tmpState.getShownKey());
        Assertions.assertEquals(0, tmpState.getShownMinimum());
    }
    //
    /**
     * Tests that the network of one scaffold belongs to the shown graph: its minimum is changed by Build only for the
     * shown key, "auto" gives 1 there; the graph of other choices is calculated and shown without it, and a cancelled
     * calculation restores it.
     */
    @Test
    void testFocusBelongsToShownGraph() {
        ScaffoldNetwork tmpNetwork = ScaffoldGraphStateTest.createChainNetwork(5);
        ScaffoldGraphState.GraphKey tmpKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.NETWORK, ScaffoldGraphStateTest.bits(0, 1, 2));
        ScaffoldGraphState.GraphKey tmpOtherKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.NETWORK, ScaffoldGraphStateTest.bits(0, 1));
        ScaffoldGraphState tmpState = new ScaffoldGraphState();
        tmpState.requestMinimum(tmpKey, 2, 3);
        Assertions.assertEquals(2, tmpState.showGraph(tmpKey, null, tmpNetwork));
        String tmpSmiles = tmpNetwork.getNodes().get(2).smiles();
        tmpState.focus(tmpSmiles);
        Assertions.assertEquals(1, tmpState.showGraph(tmpKey, null, tmpNetwork));
        Assertions.assertEquals(tmpSmiles, tmpState.getFocusedSmiles());
        Assertions.assertFalse(tmpState.isPending(tmpKey, 1));
        Assertions.assertFalse(tmpState.isPending(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM));
        Assertions.assertTrue(tmpState.isPending(tmpKey, 2));
        //the calculation of another key has no focus, that of the shown key keeps it
        Assertions.assertNull(tmpState.copyFor(tmpOtherKey).getFocusedSmiles());
        Assertions.assertEquals(tmpSmiles, tmpState.copyFor(tmpKey).getFocusedSmiles());
        Assertions.assertEquals(tmpSmiles, tmpState.getFocusedSmiles());
        //a minimum for another key is remembered for it, not for the network of one scaffold
        Assertions.assertEquals(3, tmpState.requestMinimum(tmpOtherKey, 3, 3));
        Assertions.assertEquals(3, tmpState.getFieldMinimum(tmpOtherKey));
        Assertions.assertEquals(1, tmpState.getShownMinimum());
        //a minimum for the shown key applies to the network of one scaffold, the whole network keeps its 2
        Assertions.assertEquals(3, tmpState.requestMinimum(tmpKey, 3, 3));
        Assertions.assertEquals(3, tmpState.showGraph(tmpKey, null, tmpNetwork));
        Assertions.assertEquals(1, tmpState.requestMinimum(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM, 3));
        Assertions.assertEquals(1, tmpState.showGraph(tmpKey, null, tmpNetwork));
        //a cancelled calculation of another scaffold restores the shown one with the shown minimum, also if the shown
        // scaffold itself is not drawn because it has fewer molecules than the minimum
        tmpState.requestMinimum(tmpKey, 2, 3);
        tmpState.showGraph(tmpKey, null, tmpNetwork);
        Assertions.assertTrue(tmpState.selectShownNetwork(tmpNetwork, 2).getNodes().isEmpty());
        tmpState.focus(tmpNetwork.getNodes().get(0).smiles());
        tmpState.restoreFocus();
        Assertions.assertEquals(tmpSmiles, tmpState.getFocusedSmiles());
        Assertions.assertEquals(tmpSmiles, tmpState.copy().getFocusedSmiles());
        Assertions.assertEquals(2, tmpState.showGraph(tmpKey, null, tmpNetwork));
        //a cancelled way back to the whole network restores the network of the scaffold as well
        Assertions.assertTrue(tmpState.clearFocus());
        tmpState.restoreFocus();
        Assertions.assertEquals(tmpSmiles, tmpState.getFocusedSmiles());
        Assertions.assertEquals(2, tmpState.showGraph(tmpKey, null, tmpNetwork));
        //a cancelled calculation of the network of a scaffold restores the shown whole network
        Assertions.assertTrue(tmpState.clearFocus());
        tmpState.showGraph(tmpKey, null, tmpNetwork);
        tmpState.focus(tmpSmiles);
        tmpState.restoreFocus();
        Assertions.assertNull(tmpState.getFocusedSmiles());
        //back to the whole network: its own minimum
        Assertions.assertEquals(2, tmpState.showGraph(tmpKey, null, tmpNetwork));
        //showing the graph of another key leaves the network of one scaffold
        tmpState.focus(tmpSmiles);
        tmpState.showGraph(tmpKey, null, tmpNetwork);
        Assertions.assertEquals(3, tmpState.showGraph(tmpOtherKey, null, tmpNetwork));
        Assertions.assertNull(tmpState.getFocusedSmiles());
        Assertions.assertEquals(tmpOtherKey, tmpState.getShownKey());
    }
    //
    /**
     * Tests that a cancelled or failed calculation of a Build sets the requested minimum back: the previous number or
     * none for "auto", also under a key with another limit of the number of rings; the requested minimum is in effect
     * until then, also for copies; after the graph is shown, after clearing and for another key nothing is set back.
     */
    @Test
    void testCancelledRequestRestoresMinimum() {
        ScaffoldTree tmpTree = ScaffoldGraphStateTest.createTreeWithDefaultMinimum2();
        ScaffoldGraphState.GraphKey tmpKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE, ScaffoldGraphStateTest.bits(0, 1, 2, 3));
        ScaffoldGraphState.GraphKey tmpOtherKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.NETWORK, ScaffoldGraphStateTest.bits(0, 1, 2, 3));
        ScaffoldGraphState tmpState = new ScaffoldGraphState();
        //shown with "auto", i.e. the default 2
        tmpState.requestMinimum(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM, 4);
        Assertions.assertEquals(2, tmpState.showGraph(tmpKey, tmpTree, null));
        Assertions.assertFalse(tmpState.restoreRequestedMinimum(tmpKey));
        //a number requested over "auto" is in effect for the state and its copies until it is set back
        Assertions.assertEquals(1, tmpState.requestMinimum(tmpKey, 1, 4));
        Assertions.assertEquals(1, tmpState.getMinimum(tmpKey, tmpTree, null));
        Assertions.assertEquals(1, tmpState.copy().getMinimum(tmpKey, tmpTree, null));
        Assertions.assertEquals(1, tmpState.copyFor(tmpKey).getMinimum(tmpKey, tmpTree, null));
        Assertions.assertTrue(tmpState.restoreRequestedMinimum(tmpKey));
        Assertions.assertEquals(2, tmpState.getMinimum(tmpKey, tmpTree, null));
        //the field still differs from the shown graph, so that Build repeats the request
        Assertions.assertTrue(tmpState.isPending(tmpKey, 1));
        Assertions.assertTrue(tmpState.isBuildEnabled(tmpKey, 1, false));
        Assertions.assertFalse(tmpState.isPending(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM));
        //set back only once
        Assertions.assertFalse(tmpState.restoreRequestedMinimum(tmpKey));
        Assertions.assertEquals(2, tmpState.getMinimum(tmpKey, tmpTree, null));
        //"auto" requested over a chosen number: the number comes back
        tmpState.requestMinimum(tmpKey, 3, 4);
        Assertions.assertEquals(3, tmpState.showGraph(tmpKey, tmpTree, null));
        Assertions.assertEquals(ScaffoldGraphState.AUTOMATIC_MINIMUM, tmpState.requestMinimum(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM, 4));
        Assertions.assertEquals(2, tmpState.getMinimum(tmpKey, tmpTree, null));
        Assertions.assertTrue(tmpState.restoreRequestedMinimum(tmpKey));
        Assertions.assertEquals(3, tmpState.getMinimum(tmpKey, tmpTree, null));
        //a number requested over a number: the previous number comes back
        tmpState.requestMinimum(tmpKey, 4, 4);
        Assertions.assertTrue(tmpState.restoreRequestedMinimum(tmpKey));
        Assertions.assertEquals(3, tmpState.getMinimum(tmpKey, tmpTree, null));
        //a request for a key that is not shown: the field of its choices shows "auto" again
        Assertions.assertEquals(4, tmpState.requestMinimum(tmpOtherKey, 4, 4));
        Assertions.assertEquals(4, tmpState.getFieldMinimum(tmpOtherKey));
        //a cancelled calculation of another key, e.g. of the shown graph, sets nothing back
        Assertions.assertFalse(tmpState.restoreRequestedMinimum(tmpKey));
        Assertions.assertFalse(tmpState.restoreRequestedMinimum(null));
        Assertions.assertEquals(4, tmpState.getFieldMinimum(tmpOtherKey));
        Assertions.assertTrue(tmpState.restoreRequestedMinimum(tmpOtherKey));
        Assertions.assertEquals(ScaffoldGraphState.AUTOMATIC_MINIMUM, tmpState.getFieldMinimum(tmpOtherKey));
        //a key with another limit of the number of rings shares the chosen minimum and sets it back as well
        ScaffoldGraphState.GraphKey tmpRingLimitKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE,
                ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE, tmpKey.rowIndices(), 5);
        tmpState.requestMinimum(tmpRingLimitKey, 1, 4);
        Assertions.assertEquals(1, tmpState.getMinimum(tmpKey, tmpTree, null));
        Assertions.assertFalse(tmpState.restoreRequestedMinimum(tmpKey));
        Assertions.assertTrue(tmpState.restoreRequestedMinimum(tmpRingLimitKey));
        Assertions.assertEquals(3, tmpState.getMinimum(tmpKey, tmpTree, null));
        //after the graph of the request is shown, a later cancelled calculation, e.g. after a changed node limit, sets
        // nothing back
        tmpState.requestMinimum(tmpKey, 1, 4);
        Assertions.assertEquals(1, tmpState.showGraph(tmpKey, tmpTree, null));
        Assertions.assertFalse(tmpState.restoreRequestedMinimum(tmpKey));
        Assertions.assertEquals(1, tmpState.getMinimum(tmpKey, tmpTree, null));
        Assertions.assertEquals(1, tmpState.getShownMinimum());
        //clearing forgets the request
        tmpState.requestMinimum(tmpKey, 4, 4);
        tmpState.clear();
        Assertions.assertFalse(tmpState.restoreRequestedMinimum(tmpKey));
        Assertions.assertEquals(2, tmpState.getMinimum(tmpKey, tmpTree, null));
    }
    //
    /**
     * Tests that a cancelled or failed calculation of a Build for the shown network of one scaffold sets its minimum
     * back, a number and "auto", consistently with {@link ScaffoldGraphState#restoreFocus()}, while the minimum of the
     * whole network stays.
     */
    @Test
    void testCancelledRequestRestoresFocusMinimum() {
        ScaffoldNetwork tmpNetwork = ScaffoldGraphStateTest.createChainNetwork(5);
        ScaffoldGraphState.GraphKey tmpKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.NETWORK, ScaffoldGraphStateTest.bits(0, 1, 2));
        ScaffoldGraphState tmpState = new ScaffoldGraphState();
        tmpState.requestMinimum(tmpKey, 2, 3);
        Assertions.assertEquals(2, tmpState.showGraph(tmpKey, null, tmpNetwork));
        String tmpSmiles = tmpNetwork.getNodes().get(2).smiles();
        tmpState.focus(tmpSmiles);
        Assertions.assertEquals(1, tmpState.showGraph(tmpKey, null, tmpNetwork));
        //a number for the network of one scaffold, in effect for the copy of the calculation, then set back
        Assertions.assertEquals(3, tmpState.requestMinimum(tmpKey, 3, 3));
        Assertions.assertEquals(3, tmpState.getMinimum(tmpKey, null, tmpNetwork));
        Assertions.assertEquals(3, tmpState.copyFor(tmpKey).getMinimum(tmpKey, null, tmpNetwork));
        Assertions.assertTrue(tmpState.restoreRequestedMinimum(tmpKey));
        tmpState.restoreFocus();
        Assertions.assertEquals(tmpSmiles, tmpState.getFocusedSmiles());
        Assertions.assertEquals(1, tmpState.getMinimum(tmpKey, null, tmpNetwork));
        Assertions.assertTrue(tmpState.isPending(tmpKey, 3));
        Assertions.assertFalse(tmpState.isPending(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM));
        //"auto" over a number of the network of one scaffold: the number comes back
        tmpState.requestMinimum(tmpKey, 3, 3);
        Assertions.assertEquals(3, tmpState.showGraph(tmpKey, null, tmpNetwork));
        Assertions.assertEquals(1, tmpState.requestMinimum(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM, 3));
        Assertions.assertEquals(1, tmpState.getMinimum(tmpKey, null, tmpNetwork));
        Assertions.assertTrue(tmpState.restoreRequestedMinimum(tmpKey));
        Assertions.assertEquals(3, tmpState.getMinimum(tmpKey, null, tmpNetwork));
        tmpState.restoreFocus();
        Assertions.assertEquals(3, tmpState.getMinimum(tmpKey, null, tmpNetwork));
        //the whole network keeps its own minimum
        Assertions.assertTrue(tmpState.clearFocus());
        Assertions.assertEquals(2, tmpState.getMinimum(tmpKey, null, tmpNetwork));
    }
    //
    /**
     * Tests the limit of the number of rings of a molecule in the key of a graph: the default limit, its bounds; a key
     * with another limit is another graph, so that the shown graph is pending and Build is enabled; the minimum chosen
     * for a key is kept when only the limit changes.
     */
    @Test
    void testMoleculeRingLimitInKey() {
        BitSet tmpRows = ScaffoldGraphStateTest.bits(0, 1, 2, 3);
        ScaffoldGraphState.GraphKey tmpKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE, tmpRows);
        Assertions.assertEquals(ScaffoldGraphState.MOLECULE_RING_LIMIT, tmpKey.moleculeRingLimit());
        Assertions.assertEquals(20, ScaffoldGraphState.MOLECULE_RING_LIMIT);
        Assertions.assertEquals(tmpKey, new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE, ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE, tmpRows,
                ScaffoldGraphState.MOLECULE_RING_LIMIT));
        ScaffoldGraphState.GraphKey tmpHigherKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE, ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE,
                tmpRows, 30);
        Assertions.assertNotEquals(tmpKey, tmpHigherKey);
        Assertions.assertTrue(ScaffoldGraphState.isLegalMoleculeRingLimit(ScaffoldGraphState.MOLECULE_RING_LIMIT));
        Assertions.assertTrue(ScaffoldGraphState.isLegalMoleculeRingLimit(ScaffoldGraphState.MINIMUM_MOLECULE_RING_LIMIT));
        Assertions.assertTrue(ScaffoldGraphState.isLegalMoleculeRingLimit(ScaffoldGraphState.MAXIMUM_MOLECULE_RING_LIMIT));
        Assertions.assertFalse(ScaffoldGraphState.isLegalMoleculeRingLimit(ScaffoldGraphState.MINIMUM_MOLECULE_RING_LIMIT - 1));
        Assertions.assertFalse(ScaffoldGraphState.isLegalMoleculeRingLimit(ScaffoldGraphState.MAXIMUM_MOLECULE_RING_LIMIT + 1));
        Assertions.assertTrue(ScaffoldGraphState.NETWORK_RING_LIMIT < ScaffoldGraphState.MOLECULE_RING_LIMIT);
        //built with 3 and the default limit; another limit is pending, with the chosen 3 in the field
        ScaffoldTree tmpTree = ScaffoldGraphStateTest.createTreeWithDefaultMinimum2();
        ScaffoldGraphState tmpState = new ScaffoldGraphState();
        tmpState.requestMinimum(tmpKey, 3, 4);
        Assertions.assertEquals(3, tmpState.showGraph(tmpKey, tmpTree, null));
        Assertions.assertFalse(tmpState.isBuildEnabled(tmpKey, 3, false));
        Assertions.assertTrue(tmpState.isPending(tmpHigherKey, 3));
        Assertions.assertTrue(tmpState.isBuildEnabled(tmpHigherKey, 3, false));
        Assertions.assertEquals(3, tmpState.getFieldMinimum(tmpHigherKey));
        Assertions.assertEquals(3, tmpState.getMinimum(tmpHigherKey, tmpTree, null));
        //"auto" for the key of the other limit forgets the 3 for both
        Assertions.assertEquals(ScaffoldGraphState.AUTOMATIC_MINIMUM, tmpState.requestMinimum(tmpHigherKey, ScaffoldGraphState.AUTOMATIC_MINIMUM, 4));
        Assertions.assertEquals(2, tmpState.showGraph(tmpHigherKey, tmpTree, null));
        Assertions.assertEquals(tmpHigherKey, tmpState.getShownKey());
        Assertions.assertTrue(tmpState.isPending(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM));
        Assertions.assertEquals(ScaffoldGraphState.AUTOMATIC_MINIMUM, tmpState.getFieldMinimum(tmpKey));
    }
    //
    /**
     * Tests the effective minimum: if the node limit leaves out scaffolds that reach the requested minimum, the field
     * shows the smallest number of molecules of the drawn scaffolds, which is no change of the choices, while the graph is
     * reduced with the requested minimum, also again after a change of the node limit; another typed number is a new
     * request, "auto" works as before, and without limit nothing changes.
     */
    @Test
    void testEffectiveMinimumOfTree() {
        ScaffoldTree tmpTree = ScaffoldGraphStateTest.createTreeWithTiesAtLimit();
        int tmpNumberOfMolecules = tmpTree.getNumberOfMolecules();
        ScaffoldGraphState.GraphKey tmpKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE,
                ScaffoldGraphStateTest.bits(IntStream.range(0, tmpNumberOfMolecules).toArray()));
        ScaffoldGraphState tmpState = new ScaffoldGraphState();
        tmpState.setNodeLimit(ScaffoldGraphState.MINIMUM_NODE_LIMIT);
        //minimum 1: the root, the ten scaffolds of 5 and 14 of the twenty scaffolds of 3 molecules are drawn
        Assertions.assertEquals(1, tmpState.requestMinimum(tmpKey, 1, tmpNumberOfMolecules));
        Assertions.assertEquals(1, tmpState.showGraph(tmpKey, tmpTree, null));
        Assertions.assertEquals(1, tmpState.getShownMinimum());
        Assertions.assertEquals(3, tmpState.getShownEffectiveMinimum());
        Assertions.assertEquals(3, tmpState.getFieldMinimum(tmpKey));
        Assertions.assertTrue(tmpState.selectShownTree(tmpTree, 1).isNodeLimitApplied());
        Assertions.assertEquals(3, ScaffoldGraphState.getEffectiveMinimum(tmpState.selectShownTree(tmpTree, 1), null, 1));
        //neither the shown effective minimum nor the requested one is a change; any other number is
        Assertions.assertFalse(tmpState.isPending(tmpKey, 3));
        Assertions.assertFalse(tmpState.isBuildEnabled(tmpKey, 3, false));
        Assertions.assertFalse(tmpState.isPending(tmpKey, 1));
        Assertions.assertTrue(tmpState.isPending(tmpKey, 2));
        Assertions.assertTrue(tmpState.isPending(tmpKey, 4));
        //"auto" gives the default 4, which differs from the requested 1
        Assertions.assertTrue(tmpState.isPending(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM));
        //a higher node limit without Build: reduced with the requested 1 again, all scaffolds are drawn
        tmpState.setNodeLimit(ScaffoldGraphState.MAXIMUM_NODE_LIMIT);
        Assertions.assertEquals(1, tmpState.showGraph(tmpKey, tmpTree, null));
        Assertions.assertEquals(1, tmpState.getShownEffectiveMinimum());
        Assertions.assertEquals(1, tmpState.getFieldMinimum(tmpKey));
        Assertions.assertTrue(tmpState.isPending(tmpKey, 3));
        //a limit that cuts within the scaffolds of the requested minimum: no higher effective minimum
        tmpState.setNodeLimit(35);
        Assertions.assertEquals(1, tmpState.showGraph(tmpKey, tmpTree, null));
        Assertions.assertTrue(tmpState.selectShownTree(tmpTree, 1).isNodeLimitApplied());
        Assertions.assertEquals(1, tmpState.getShownEffectiveMinimum());
        //back to the smallest limit
        tmpState.setNodeLimit(ScaffoldGraphState.MINIMUM_NODE_LIMIT);
        Assertions.assertEquals(1, tmpState.showGraph(tmpKey, tmpTree, null));
        Assertions.assertEquals(3, tmpState.getFieldMinimum(tmpKey));
        Assertions.assertEquals(3, tmpState.copy().getShownEffectiveMinimum());
        //another typed number is a new request
        Assertions.assertEquals(2, tmpState.requestMinimum(tmpKey, 2, tmpNumberOfMolecules));
        Assertions.assertEquals(2, tmpState.showGraph(tmpKey, tmpTree, null));
        Assertions.assertEquals(3, tmpState.getShownEffectiveMinimum());
        Assertions.assertTrue(tmpState.isPending(tmpKey, 1));
        Assertions.assertFalse(tmpState.isPending(tmpKey, 2));
        Assertions.assertFalse(tmpState.isPending(tmpKey, 3));
        //"auto": the default 4 draws 11 scaffolds, below the limit
        Assertions.assertEquals(ScaffoldGraphState.AUTOMATIC_MINIMUM, tmpState.requestMinimum(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM, tmpNumberOfMolecules));
        Assertions.assertEquals(4, tmpState.showGraph(tmpKey, tmpTree, null));
        Assertions.assertEquals(4, tmpState.getShownEffectiveMinimum());
        Assertions.assertFalse(tmpState.isPending(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM));
        Assertions.assertFalse(tmpState.isPending(tmpKey, 4));
        Assertions.assertTrue(tmpState.isPending(tmpKey, 5));
        tmpState.clear();
        Assertions.assertEquals(0, tmpState.getShownEffectiveMinimum());
    }
    //
    /**
     * Tests the effective minimum of the network and of the network of one scaffold: it follows the node limit and the
     * focus, while the requested minimum of the whole network is kept for the way back.
     */
    @Test
    void testEffectiveMinimumOfNetwork() {
        ScaffoldNetwork tmpNetwork = ScaffoldGraphStateTest.createNetworkWithTiesAtLimit();
        int tmpNumberOfMolecules = tmpNetwork.getNumberOfMolecules();
        ScaffoldGraphState.GraphKey tmpKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.NETWORK,
                ScaffoldGraphStateTest.bits(IntStream.range(0, tmpNumberOfMolecules).toArray()));
        ScaffoldGraphState tmpState = new ScaffoldGraphState();
        tmpState.setNodeLimit(ScaffoldGraphState.MINIMUM_NODE_LIMIT);
        tmpState.requestMinimum(tmpKey, 1, tmpNumberOfMolecules);
        Assertions.assertEquals(1, tmpState.showGraph(tmpKey, null, tmpNetwork));
        Assertions.assertEquals(3, tmpState.getShownEffectiveMinimum());
        Assertions.assertFalse(tmpState.isBuildEnabled(tmpKey, 3, false));
        //the network of the root, which contains all scaffolds, starts with 1 and is cut by the limit as well
        tmpState.focus(tmpNetwork.getNodes().stream().filter(ScaffoldNetwork.Node::isRoot).findFirst().orElseThrow().smiles());
        Assertions.assertEquals(1, tmpState.showGraph(tmpKey, null, tmpNetwork));
        Assertions.assertEquals(3, tmpState.getShownEffectiveMinimum());
        Assertions.assertFalse(tmpState.isPending(tmpKey, 3));
        Assertions.assertFalse(tmpState.isPending(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM));
        //the network of a rare scaffold is below the limit
        tmpState.focus(tmpNetwork.getNodes().stream().filter(aNode -> aNode.getNumberOfMolecules() == 1).findFirst().orElseThrow().smiles());
        Assertions.assertEquals(1, tmpState.showGraph(tmpKey, null, tmpNetwork));
        Assertions.assertEquals(1, tmpState.getShownEffectiveMinimum());
        //back to the whole network: reduced with the requested 1 again
        Assertions.assertTrue(tmpState.clearFocus());
        Assertions.assertEquals(1, tmpState.showGraph(tmpKey, null, tmpNetwork));
        Assertions.assertEquals(3, tmpState.getFieldMinimum(tmpKey));
        tmpState.setNodeLimit(ScaffoldGraphState.MAXIMUM_NODE_LIMIT);
        Assertions.assertEquals(1, tmpState.showGraph(tmpKey, null, tmpNetwork));
        Assertions.assertEquals(1, tmpState.getFieldMinimum(tmpKey));
    }
    //
    /**
     * Tests the tree of one scaffold, the focus in a tree: it shows only the tree of the forest that contains the
     * scaffold, complete from its root, starting with the minimum 1; Build changes its minimum, "auto" gives 1; the
     * graph of other choices is shown without it, a cancelled way back restores it, the way back restores the minimum
     * of all trees, and a changed selection without the scaffold leaves it. Within the node limit, the focused scaffold
     * is kept although the whole tree would leave it out.
     */
    @Test
    void testTreeOfOneScaffold() {
        ScaffoldTree tmpTree = ScaffoldGraphStateTest.createForest();
        int tmpNumberOfMolecules = tmpTree.getNumberOfMolecules();
        ScaffoldGraphState.GraphKey tmpKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE,
                ScaffoldGraphStateTest.bits(IntStream.range(0, tmpNumberOfMolecules).toArray()));
        ScaffoldGraphState.GraphKey tmpNetworkKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.NETWORK, tmpKey.rowIndices());
        ScaffoldGraphState tmpState = new ScaffoldGraphState();
        tmpState.requestMinimum(tmpKey, 2, tmpNumberOfMolecules);
        Assertions.assertEquals(2, tmpState.showGraph(tmpKey, tmpTree, null));
        Assertions.assertFalse(tmpState.isFocusedIn(tmpTree, null));
        Assertions.assertNull(tmpState.selectFocusedTree(tmpTree));
        //the tree of P0: Q with all its children, although they have fewer molecules than the minimum of all trees
        tmpState.focus("P0");
        Assertions.assertTrue(tmpState.isFocusedIn(tmpTree, null));
        Assertions.assertEquals(1, tmpState.showGraph(tmpKey, tmpTree, null));
        Assertions.assertEquals("P0", tmpState.getFocusedSmiles());
        Assertions.assertEquals(List.of("Q", "P0", "P1", "P2", "P3", "P4"), tmpState.getShownSmiles(tmpTree, null, 1));
        Assertions.assertEquals(6, tmpState.selectFocusedTree(tmpTree).getNodes().size());
        Assertions.assertEquals(List.of("Q"), tmpState.getShownSmiles(tmpTree, null, 2));
        Assertions.assertFalse(tmpState.isPending(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM));
        Assertions.assertFalse(tmpState.isPending(tmpKey, 1));
        Assertions.assertTrue(tmpState.isPending(tmpKey, 2));
        //Build changes the minimum of the tree of one scaffold, "auto" gives 1; all trees keep their 2
        Assertions.assertEquals(3, tmpState.requestMinimum(tmpKey, 3, tmpNumberOfMolecules));
        Assertions.assertEquals(3, tmpState.showGraph(tmpKey, tmpTree, null));
        Assertions.assertEquals(1, tmpState.requestMinimum(tmpKey, ScaffoldGraphState.AUTOMATIC_MINIMUM, tmpNumberOfMolecules));
        Assertions.assertEquals(1, tmpState.showGraph(tmpKey, tmpTree, null));
        //the calculation of another key has no focus, that of the shown key keeps it
        Assertions.assertNull(tmpState.copyFor(tmpNetworkKey).getFocusedSmiles());
        Assertions.assertEquals("P0", tmpState.copyFor(tmpKey).getFocusedSmiles());
        //a cancelled way back restores the tree of the scaffold
        Assertions.assertTrue(tmpState.clearFocus());
        tmpState.restoreFocus();
        Assertions.assertEquals("P0", tmpState.getFocusedSmiles());
        //the way back: all trees with their minimum
        Assertions.assertTrue(tmpState.clearFocus());
        Assertions.assertEquals(2, tmpState.showGraph(tmpKey, tmpTree, null));
        Assertions.assertFalse(tmpState.getShownSmiles(tmpTree, null, 2).contains("P0"));
        //a selection whose tree lacks the scaffold leaves the tree of one scaffold
        tmpState.focus("P0");
        tmpState.showGraph(tmpKey, tmpTree, null);
        ScaffoldGraphState tmpCopy = tmpState.copyFor(tmpKey);
        tmpCopy.clearFocusIfMissing(ScaffoldGraphStateTest.createTreeWithTiesAtLimit(), null);
        Assertions.assertNull(tmpCopy.getFocusedSmiles());
        Assertions.assertEquals("P0", tmpState.getFocusedSmiles());
        //the rare scaffold S39 is kept within the smallest node limit, with its root
        tmpState.setNodeLimit(ScaffoldGraphState.MINIMUM_NODE_LIMIT);
        Assertions.assertEquals(-1, tmpTree.selectFrequent(1, ScaffoldGraphState.MINIMUM_NODE_LIMIT).indexOf("S39"));
        tmpState.focus("S39");
        Assertions.assertEquals(1, tmpState.showGraph(tmpKey, tmpTree, null));
        ScaffoldTree tmpShown = tmpState.selectShownTree(tmpTree, 1);
        Assertions.assertEquals(ScaffoldGraphState.MINIMUM_NODE_LIMIT, tmpShown.getNodes().size());
        Assertions.assertTrue(tmpShown.isNodeLimitApplied());
        Assertions.assertTrue(tmpShown.indexOf("S39") >= 0);
        Assertions.assertEquals(0, tmpShown.getNodes().get(tmpShown.indexOf("S39")).parentIndex());
        Assertions.assertEquals(-1, tmpShown.indexOf("Q"));
        Assertions.assertEquals(1, tmpState.getShownEffectiveMinimum());
    }
    //
    /**
     * Tests what closing the window leaves of the state (see {@link ScaffoldGraphState#clear()}): no shown graph, no
     * focus and no chosen minimum, so that the reopened window shows "auto" and Build is enabled for every choice; only
     * the node limit is kept.
     */
    @Test
    void testClearForReopenedWindow() {
        ScaffoldNetwork tmpNetwork = ScaffoldGraphStateTest.createNetworkWithTiesAtLimit();
        int tmpNumberOfMolecules = tmpNetwork.getNumberOfMolecules();
        ScaffoldGraphState.GraphKey tmpKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.NETWORK,
                ScaffoldGraphStateTest.bits(IntStream.range(0, tmpNumberOfMolecules).toArray()));
        ScaffoldGraphState.GraphKey tmpTreeKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE, tmpKey.rowIndices());
        ScaffoldGraphState tmpState = new ScaffoldGraphState();
        tmpState.setNodeLimit(ScaffoldGraphState.MINIMUM_NODE_LIMIT);
        tmpState.requestMinimum(tmpTreeKey, 2, tmpNumberOfMolecules);
        tmpState.requestMinimum(tmpKey, 1, tmpNumberOfMolecules);
        tmpState.showGraph(tmpKey, null, tmpNetwork);
        tmpState.focus(tmpNetwork.getNodes().get(0).smiles());
        tmpState.showGraph(tmpKey, null, tmpNetwork);
        tmpState.clear();
        Assertions.assertNull(tmpState.getShownKey());
        Assertions.assertNull(tmpState.getFocusedSmiles());
        Assertions.assertEquals(0, tmpState.getShownMinimum());
        Assertions.assertEquals(0, tmpState.getShownEffectiveMinimum());
        for (ScaffoldGraphState.GraphKey tmpChoice : List.of(tmpKey, tmpTreeKey)) {
            Assertions.assertEquals(ScaffoldGraphState.AUTOMATIC_MINIMUM, tmpState.getFieldMinimum(tmpChoice));
            Assertions.assertTrue(tmpState.isBuildEnabled(tmpChoice, ScaffoldGraphState.AUTOMATIC_MINIMUM, false));
        }
        Assertions.assertEquals(ScaffoldGraphState.MINIMUM_NODE_LIMIT, tmpState.getNodeLimit());
        //Build after reopening: the default of the whole network, without the former focus
        Assertions.assertEquals(ScaffoldGraphState.getDefaultMinimum(null, tmpNetwork), tmpState.showGraph(tmpKey, null, tmpNetwork));
        Assertions.assertNull(tmpState.selectLineage(tmpNetwork));
    }
    //
    /**
     * Tests the node limit with which the shown graph is drawn: remembered when a graph is shown, outdated when the limit
     * changes afterwards and no longer when it is set back, kept by a copy, forgotten with the shown graph; and whether
     * the shown graph is drawn again after a cancelled or failed calculation: only with an outdated limit, and not after
     * a calculation of the key of the shown graph with the current limit, so that cancelling it does not start it again.
     */
    @Test
    void testShownNodeLimit() {
        ScaffoldTree tmpTree = ScaffoldGraphStateTest.createTreeWithDefaultMinimum2();
        ScaffoldGraphState.GraphKey tmpKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE,
                ScaffoldGraphStateTest.bits(IntStream.range(0, tmpTree.getNumberOfMolecules()).toArray()));
        ScaffoldGraphState.GraphKey tmpOtherKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.NETWORK, tmpKey.rowIndices());
        int tmpOtherLimit = ScaffoldGraphState.MINIMUM_NODE_LIMIT;
        ScaffoldGraphState tmpState = new ScaffoldGraphState();
        //nothing shown: nothing to draw again
        tmpState.setNodeLimit(tmpOtherLimit);
        Assertions.assertFalse(tmpState.isShownNodeLimitOutdated());
        Assertions.assertFalse(tmpState.isRedrawAfterCancellationNeeded(tmpOtherKey, ScaffoldGraphState.NODE_LIMIT));
        tmpState.setNodeLimit(ScaffoldGraphState.NODE_LIMIT);
        tmpState.showGraph(tmpKey, tmpTree, null);
        Assertions.assertFalse(tmpState.isShownNodeLimitOutdated());
        Assertions.assertFalse(tmpState.isRedrawAfterCancellationNeeded(tmpOtherKey, ScaffoldGraphState.NODE_LIMIT));
        //changed while the graph of other choices is calculated
        tmpState.setNodeLimit(tmpOtherLimit);
        Assertions.assertTrue(tmpState.isShownNodeLimitOutdated());
        Assertions.assertTrue(tmpState.copy().isShownNodeLimitOutdated());
        Assertions.assertTrue(tmpState.copyFor(tmpOtherKey).isShownNodeLimitOutdated());
        Assertions.assertTrue(tmpState.isRedrawAfterCancellationNeeded(tmpOtherKey, ScaffoldGraphState.NODE_LIMIT));
        Assertions.assertTrue(tmpState.isRedrawAfterCancellationNeeded(tmpOtherKey, tmpOtherLimit));
        Assertions.assertTrue(tmpState.isRedrawAfterCancellationNeeded(null, tmpOtherLimit));
        //a calculation of the shown graph started with the former limit, e.g. of its network of one scaffold
        Assertions.assertTrue(tmpState.isRedrawAfterCancellationNeeded(tmpKey, ScaffoldGraphState.NODE_LIMIT));
        //a calculation of the shown graph with the current limit, e.g. the one that draws it again with this limit
        Assertions.assertFalse(tmpState.isRedrawAfterCancellationNeeded(tmpKey, tmpOtherLimit));
        //a key with another limit of the number of rings is another key
        Assertions.assertTrue(tmpState.isRedrawAfterCancellationNeeded(new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE,
                ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE, tmpKey.rowIndices(), 5), tmpOtherLimit));
        //set back before anything was drawn again
        tmpState.setNodeLimit(ScaffoldGraphState.NODE_LIMIT);
        Assertions.assertFalse(tmpState.isShownNodeLimitOutdated());
        Assertions.assertFalse(tmpState.isRedrawAfterCancellationNeeded(tmpOtherKey, tmpOtherLimit));
        //drawn again with the changed limit
        tmpState.setNodeLimit(tmpOtherLimit);
        tmpState.showGraph(tmpKey, tmpTree, null);
        Assertions.assertFalse(tmpState.isShownNodeLimitOutdated());
        Assertions.assertFalse(tmpState.isRedrawAfterCancellationNeeded(tmpOtherKey, ScaffoldGraphState.NODE_LIMIT));
        //forgotten with the shown graph
        tmpState.setNodeLimit(ScaffoldGraphState.NODE_LIMIT);
        Assertions.assertTrue(tmpState.isShownNodeLimitOutdated());
        tmpState.clearShown();
        Assertions.assertFalse(tmpState.isShownNodeLimitOutdated());
        Assertions.assertFalse(tmpState.copy().isShownNodeLimitOutdated());
        Assertions.assertFalse(tmpState.isRedrawAfterCancellationNeeded(tmpOtherKey, tmpOtherLimit));
        tmpState.showGraph(tmpKey, tmpTree, null);
        tmpState.setNodeLimit(tmpOtherLimit);
        tmpState.clear();
        Assertions.assertFalse(tmpState.isShownNodeLimitOutdated());
    }
    //
    /**
     * Tests the proposed name of an image file of the graph: the extension of the source name is left out, only the
     * last one and not a dot at the start of the name; whitespace is removed, within the scaffold type it becomes "-";
     * an empty scaffold type or source is left out with its "_".
     */
    @Test
    void testImageFileName() {
        Assertions.assertEquals("ScaffoldTree_biofacquim-06-2025", ScaffoldGraphState.getImageFileName("ScaffoldTree", null, "biofacquim-06-2025.sdf"));
        Assertions.assertEquals("ScaffoldNetwork_Murcko-framework_molecules", ScaffoldGraphState.getImageFileName("ScaffoldNetwork", " Murcko  framework ",
                "molecules.smi"));
        Assertions.assertEquals("ScaffoldTree_molecules", ScaffoldGraphState.getImageFileName("ScaffoldTree", "", "molecules"));
        Assertions.assertEquals("ScaffoldTree_a.b", ScaffoldGraphState.getImageFileName("ScaffoldTree", null, "a.b.sdf"));
        Assertions.assertEquals("ScaffoldTree_name", ScaffoldGraphState.getImageFileName("ScaffoldTree", null, "name."));
        Assertions.assertEquals("ScaffoldTree_.molecules", ScaffoldGraphState.getImageFileName("ScaffoldTree", null, ".molecules"));
        Assertions.assertEquals("ScaffoldTree_.molecules", ScaffoldGraphState.getImageFileName("ScaffoldTree", null, ".molecules.sdf"));
        Assertions.assertEquals("ScaffoldTree_..molecules", ScaffoldGraphState.getImageFileName("ScaffoldTree", null, "..molecules"));
        Assertions.assertEquals("ScaffoldTree_mymolecules", ScaffoldGraphState.getImageFileName("ScaffoldTree", null, "my molecules.mol"));
        //no source: no trailing "_"
        Assertions.assertEquals("ScaffoldTree", ScaffoldGraphState.getImageFileName("ScaffoldTree", null, ""));
        Assertions.assertEquals("ScaffoldTree", ScaffoldGraphState.getImageFileName("ScaffoldTree", null, null));
        Assertions.assertEquals("ScaffoldTree", ScaffoldGraphState.getImageFileName("ScaffoldTree", null, "  "));
        Assertions.assertEquals("ScaffoldTree_Murcko-framework", ScaffoldGraphState.getImageFileName("ScaffoldTree", "Murcko framework", ""));
        Assertions.assertThrows(NullPointerException.class, () -> ScaffoldGraphState.getImageFileName(null, null, "molecules.sdf"));
    }
    //
    /**
     * Tests that reducing a graph with its effective minimum draws the same scaffolds with the same edges and numbers of
     * hidden children as reducing it with the requested minimum, for every requested minimum and node limit: of the
     * synthetic tree and network with ties at the limit and of the tree and network of the tutorial molecules in every
     * scaffold mode, also with a required node, the scaffold of a shown tree or network of one scaffold.
     */
    @Test
    void testEffectiveMinimumDrawsSameScaffolds() {
        ScaffoldGraphStateTest.assertEffectiveMinimumConsistent(ScaffoldGraphStateTest.createTreeWithTiesAtLimit());
        ScaffoldGraphStateTest.assertEffectiveMinimumConsistent(ScaffoldGraphStateTest.createNetworkWithTiesAtLimit());
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>();
        for (int i = 0; i < ScaffoldGraphLibraryComparisonTest.TUTORIAL_SMILES.length; i++) {
            tmpMolecules.add(new MoleculeDataModel(ScaffoldGraphLibraryComparisonTest.TUTORIAL_SMILES[i], "m" + i, new HashMap<>()));
        }
        ScaffoldGraphCalculator tmpCalculator = new ScaffoldGraphCalculator();
        for (ScaffoldGenerator.ScaffoldModeOption tmpMode : ScaffoldGenerator.ScaffoldModeOption.values()) {
            ScaffoldGraphStateTest.assertEffectiveMinimumConsistent(ScaffoldTreeBuilder.build(tmpCalculator.getScaffoldTreeChains(tmpMolecules, tmpMode, false),
                    ScaffoldValidity::isValid));
            ScaffoldGraphStateTest.assertEffectiveMinimumConsistent(ScaffoldNetworkBuilder.build(tmpCalculator.getScaffoldNetworks(tmpMolecules,
                    ScaffoldGraphState.NETWORK_RING_LIMIT, tmpMode, false), ScaffoldValidity::isValid));
        }
    }
    //
    /**
     * Asserts for every requested minimum and node limit, without and with every node as required node, that the tree
     * reduced with its effective minimum equals the tree reduced with the requested minimum, and that a required node
     * reaching the minimum is kept, also by a limit shorter than its path to the root.
     *
     * @param aWholeTree whole tree
     */
    private static void assertEffectiveMinimumConsistent(ScaffoldTree aWholeTree) {
        int tmpLargestCount = aWholeTree.getNodes().stream().mapToInt(ScaffoldTree.Node::getNumberOfMolecules).max().orElse(1);
        for (int tmpRequired = -1; tmpRequired < aWholeTree.getNodes().size(); tmpRequired++) {
            String tmpRequiredSmiles = tmpRequired < 0 ? null : aWholeTree.getNodes().get(tmpRequired).smiles();
            for (int tmpLimit = 1; tmpLimit <= aWholeTree.getNodes().size() + 1; tmpLimit++) {
                for (int tmpMinimum = 1; tmpMinimum <= tmpLargestCount; tmpMinimum++) {
                    ScaffoldTree tmpReduced = aWholeTree.selectFrequent(tmpMinimum, tmpLimit, tmpRequired);
                    if (tmpRequiredSmiles != null && aWholeTree.getNodes().get(tmpRequired).getNumberOfMolecules() >= tmpMinimum) {
                        Assertions.assertTrue(tmpReduced.indexOf(tmpRequiredSmiles) >= 0, "required " + tmpRequired + ", limit " + tmpLimit);
                    }
                    int tmpEffective = ScaffoldGraphState.getEffectiveMinimum(tmpReduced, null, tmpMinimum);
                    Assertions.assertTrue(tmpEffective >= tmpMinimum);
                    ScaffoldTree tmpEffectiveReduced = aWholeTree.selectFrequent(tmpEffective, tmpLimit, tmpRequired);
                    String tmpCase = "minimum " + tmpMinimum + ", limit " + tmpLimit + ", required " + tmpRequired;
                    Assertions.assertEquals(tmpReduced.getNodes(), tmpEffectiveReduced.getNodes(), tmpCase);
                    for (int i = 0; i < tmpReduced.getNodes().size(); i++) {
                        Assertions.assertEquals(tmpReduced.getNumberOfHiddenChildren(i), tmpEffectiveReduced.getNumberOfHiddenChildren(i), tmpCase);
                    }
                }
            }
        }
    }
    //
    /**
     * Asserts for every requested minimum and node limit, without and with every node as required node, that the network
     * reduced with its effective minimum equals the network reduced with the requested minimum, and that a required node
     * reaching the minimum is kept, also by a limit shorter than its path to a root.
     *
     * @param aWholeNetwork whole network
     */
    private static void assertEffectiveMinimumConsistent(ScaffoldNetwork aWholeNetwork) {
        int tmpLargestCount = aWholeNetwork.getNodes().stream().mapToInt(ScaffoldNetwork.Node::getNumberOfMolecules).max().orElse(1);
        for (int tmpRequired = -1; tmpRequired < aWholeNetwork.getNodes().size(); tmpRequired++) {
            String tmpRequiredSmiles = tmpRequired < 0 ? null : aWholeNetwork.getNodes().get(tmpRequired).smiles();
            for (int tmpLimit = 1; tmpLimit <= aWholeNetwork.getNodes().size() + 1; tmpLimit++) {
                for (int tmpMinimum = 1; tmpMinimum <= tmpLargestCount; tmpMinimum++) {
                    ScaffoldNetwork tmpReduced = aWholeNetwork.selectFrequent(tmpMinimum, tmpLimit, tmpRequired);
                    if (tmpRequiredSmiles != null && aWholeNetwork.getNodes().get(tmpRequired).getNumberOfMolecules() >= tmpMinimum) {
                        Assertions.assertTrue(tmpReduced.indexOf(tmpRequiredSmiles) >= 0, "required " + tmpRequired + ", limit " + tmpLimit);
                    }
                    int tmpEffective = ScaffoldGraphState.getEffectiveMinimum(null, tmpReduced, tmpMinimum);
                    Assertions.assertTrue(tmpEffective >= tmpMinimum);
                    ScaffoldNetwork tmpEffectiveReduced = aWholeNetwork.selectFrequent(tmpEffective, tmpLimit, tmpRequired);
                    String tmpCase = "minimum " + tmpMinimum + ", limit " + tmpLimit + ", required " + tmpRequired;
                    Assertions.assertEquals(tmpReduced.getNodes(), tmpEffectiveReduced.getNodes(), tmpCase);
                    for (int i = 0; i < tmpReduced.getNodes().size(); i++) {
                        Assertions.assertEquals(tmpReduced.getNumberOfHiddenChildren(i), tmpEffectiveReduced.getNumberOfHiddenChildren(i), tmpCase);
                    }
                }
            }
        }
    }
    //
    /**
     * Returns a tree of 120 molecules under one root: ten scaffolds of 5 molecules, twenty of 3 and ten of 1, so that the
     * smallest node limit, 25, cuts within the scaffolds of 3 molecules.
     *
     * @return tree
     */
    private static ScaffoldTree createTreeWithTiesAtLimit() {
        List<String[]> tmpChains = new ArrayList<>();
        for (int i = 0; i < 40; i++) {
            for (int k = 0; k < ScaffoldGraphStateTest.getTieCount(i); k++) {
                tmpChains.add(new String[] {"S" + i, "R"});
            }
        }
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(tmpChains.toArray(new String[0][]), aSmiles -> true);
        Assertions.assertEquals(41, tmpTree.getNodes().size());
        Assertions.assertEquals(4, ScaffoldGraphState.getDefaultMinimum(tmpTree, null));
        return tmpTree;
    }
    //
    /**
     * Returns a forest of 125 molecules: the tree of {@link #createTreeWithTiesAtLimit()} under the root R and a second
     * tree under the root Q with the five scaffolds P0 to P4 of one molecule each.
     *
     * @return tree of two roots
     */
    private static ScaffoldTree createForest() {
        List<String[]> tmpChains = new ArrayList<>();
        for (int i = 0; i < 40; i++) {
            for (int k = 0; k < ScaffoldGraphStateTest.getTieCount(i); k++) {
                tmpChains.add(new String[] {"S" + i, "R"});
            }
        }
        for (int i = 0; i < 5; i++) {
            tmpChains.add(new String[] {"P" + i, "Q"});
        }
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(tmpChains.toArray(new String[0][]), aSmiles -> true);
        Assertions.assertEquals(47, tmpTree.getNodes().size());
        Assertions.assertEquals(2, tmpTree.getNumberOfTrees());
        return tmpTree;
    }
    //
    /**
     * Returns a network of 120 molecules with the scaffolds of {@link #createTreeWithTiesAtLimit()}: one ring as root and
     * forty scaffolds of two rings that contain it.
     *
     * @return network
     */
    private static ScaffoldNetwork createNetworkWithTiesAtLimit() {
        List<ScaffoldNetworkBuilder.MoleculeNetwork> tmpNetworks = new ArrayList<>();
        for (int i = 0; i < 40; i++) {
            for (int k = 0; k < ScaffoldGraphStateTest.getTieCount(i); k++) {
                tmpNetworks.add(ScaffoldNetworkBuilder.MoleculeNetwork.ofChain(new String[] {"C1CC1C1CC" + "C".repeat(i) + "1", "C1CC1"},
                        ScaffoldNetworkBuilder.Reduction.NONE));
            }
        }
        ScaffoldNetwork tmpNetwork = ScaffoldNetworkBuilder.build(tmpNetworks.toArray(new ScaffoldNetworkBuilder.MoleculeNetwork[0]), aSmiles -> true);
        Assertions.assertEquals(41, tmpNetwork.getNodes().size());
        return tmpNetwork;
    }
    //
    /**
     * Returns the number of molecules of the scaffold with the given number in the graphs with ties at the limit.
     *
     * @param aScaffoldNumber number of the scaffold, 0 to 39
     * @return 5 for the first ten, 3 for the next twenty, 1 for the last ten
     */
    private static int getTieCount(int aScaffoldNumber) {
        return aScaffoldNumber < 10 ? 5 : aScaffoldNumber < 30 ? 3 : 1;
    }
    //
    /**
     * Returns a tree of 41 molecules with 41 scaffolds whose default minimum is 2 (see {@link #testShownSmilesOfTree()}).
     *
     * @return tree
     */
    private static ScaffoldTree createTreeWithDefaultMinimum2() {
        List<String[]> tmpChains = new ArrayList<>();
        for (int i = 0; i < 40; i++) {
            tmpChains.add(new String[] {"S" + i, "R"});
        }
        tmpChains.add(new String[] {"S0", "R"});
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(tmpChains.toArray(new String[0][]), aSmiles -> true);
        Assertions.assertEquals(2, ScaffoldGraphState.getDefaultMinimum(tmpTree, null));
        return tmpTree;
    }
    //
    /**
     * Returns a bit set with the given indices.
     *
     * @param anIndices indices
     * @return bit set
     */
    private static BitSet bits(int... anIndices) {
        BitSet tmpBits = new BitSet();
        Arrays.stream(anIndices).forEach(tmpBits::set);
        return tmpBits;
    }
    //
    /**
     * Creates a network of one chain of scaffolds "S0" to "S[n-1]" from a single molecule, every scaffold with one ring
     * more than its parent.
     *
     * @param aLength number of scaffolds
     * @return network
     */
    private static ScaffoldNetwork createChainNetwork(int aLength) {
        String[] tmpChain = new String[aLength];
        for (int i = 0; i < aLength; i++) {
            //"S" followed by ring closures so that the ring count decreases along the chain
            tmpChain[i] = "S" + "1".repeat(2 * (aLength - i));
        }
        ScaffoldNetwork tmpNetwork = ScaffoldNetworkBuilder.build(new ScaffoldNetworkBuilder.MoleculeNetwork[] {
                ScaffoldNetworkBuilder.MoleculeNetwork.ofChain(tmpChain, ScaffoldNetworkBuilder.Reduction.NONE)}, aSmiles -> true);
        Assertions.assertEquals(aLength, tmpNetwork.getNodes().size());
        return tmpNetwork;
    }
}
