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
import java.util.List;
import java.util.Random;

/**
 * Tests the layered network layout (see {@link LayeredNetworkLayout}): no overlapping nodes, every edge from a higher to
 * a lower layer, the crossings removed by the barycentre sweeps where possible, a node centred under its parents, the
 * components distributed over rows, a deterministic result and the rejected input.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
class LayeredNetworkLayoutTest {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Width of the nodes.
     */
    private static final double WIDTH = 100.0;
    /**
     * Height of the nodes.
     */
    private static final double HEIGHT = 80.0;
    /**
     * Gap between the nodes of one layer.
     */
    private static final double GAP = 10.0;
    /**
     * Gap between the components of a row.
     */
    private static final double COMPONENT_GAP = 40.0;
    /**
     * Gap between the layers.
     */
    private static final double LAYER_GAP = 30.0;
    /**
     * Gap between the rows of components.
     */
    private static final double ROW_GAP = 60.0;
    //</editor-fold>
    //
    /**
     * Tests on random layered graphs with several parents per node and several components that no two nodes overlap,
     * that every parent lies above its child, that the layout starts at 0 and contains all nodes, and that the result is
     * the same for the same input.
     */
    @Test
    void testNoOverlapsEdgesDownwardsAndDeterminism() {
        Random tmpRandom = new Random(17L);
        for (int g = 0; g < 30; g++) {
            int[] tmpLayers = new int[10 + tmpRandom.nextInt(120)];
            int[][] tmpParents = LayeredNetworkLayoutTest.createRandomGraph(tmpRandom, tmpLayers);
            for (double tmpAspectRatio : new double[] {0.5, 1.6, 4.0}) {
                LayeredTreeLayout.Result tmpResult = LayeredNetworkLayoutTest.layout(tmpLayers, tmpParents, tmpAspectRatio);
                double tmpMinimumX = Double.POSITIVE_INFINITY;
                double tmpMinimumY = Double.POSITIVE_INFINITY;
                for (int i = 0; i < tmpLayers.length; i++) {
                    tmpMinimumX = Math.min(tmpMinimumX, tmpResult.x()[i]);
                    tmpMinimumY = Math.min(tmpMinimumY, tmpResult.y()[i]);
                    Assertions.assertTrue(tmpResult.x()[i] + LayeredNetworkLayoutTest.WIDTH <= tmpResult.width() + 1.0e-6);
                    Assertions.assertTrue(tmpResult.y()[i] + LayeredNetworkLayoutTest.HEIGHT <= tmpResult.height() + 1.0e-6);
                    for (int j = i + 1; j < tmpLayers.length; j++) {
                        boolean tmpIsApartHorizontally = Math.abs(tmpResult.x()[i] - tmpResult.x()[j]) >= LayeredNetworkLayoutTest.WIDTH
                                + LayeredNetworkLayoutTest.GAP - 1.0e-6;
                        boolean tmpIsApartVertically = Math.abs(tmpResult.y()[i] - tmpResult.y()[j]) >= LayeredNetworkLayoutTest.HEIGHT
                                + LayeredNetworkLayoutTest.LAYER_GAP - 1.0e-6;
                        Assertions.assertTrue(tmpIsApartHorizontally || tmpIsApartVertically, "nodes " + i + " and " + j + " overlap");
                    }
                    //every edge goes from a higher to a lower layer: the parent lies above its child
                    for (int tmpParent : tmpParents[i]) {
                        Assertions.assertTrue(tmpResult.y()[tmpParent] + LayeredNetworkLayoutTest.HEIGHT < tmpResult.y()[i]);
                    }
                }
                Assertions.assertEquals(0.0, tmpMinimumX, 1.0e-6);
                Assertions.assertEquals(0.0, tmpMinimumY, 1.0e-6);
                LayeredTreeLayout.Result tmpRepeated = LayeredNetworkLayoutTest.layout(tmpLayers, tmpParents, tmpAspectRatio);
                Assertions.assertArrayEquals(tmpResult.x(), tmpRepeated.x());
                Assertions.assertArrayEquals(tmpResult.y(), tmpRepeated.y());
            }
        }
    }
    //
    /**
     * Tests that the barycentre sweeps remove crossings that the order of the indices would cause, and that the layers of
     * a component are placed in their order from the top without empty layers.
     */
    @Test
    void testCrossingsRemoved() {
        //layer 0: a (0), b (1); layer 2 (no layer 1): c (2) under b, d (3) under a, e (4) under a and b
        int[] tmpLayers = {0, 0, 2, 2, 2};
        int[][] tmpParents = {{}, {}, {1}, {0}, {0, 1}};
        double[] tmpIndexOrder = {0.0, 1.0, 0.0, 1.0, 2.0};
        int[] tmpAdjacentLayers = {0, 0, 1, 1, 1};
        Assertions.assertTrue(LayeredNetworkLayout.countCrossings(tmpAdjacentLayers, tmpParents, tmpIndexOrder) > 0L);
        LayeredTreeLayout.Result tmpResult = LayeredNetworkLayoutTest.layout(tmpLayers, tmpParents, 1.6);
        Assertions.assertEquals(0L, LayeredNetworkLayout.countCrossings(tmpAdjacentLayers, tmpParents, tmpResult.x()));
        //d under a, e between, c under b
        Assertions.assertTrue(tmpResult.x()[3] < tmpResult.x()[4] && tmpResult.x()[4] < tmpResult.x()[2]);
        //the empty layer 1 takes no space
        Assertions.assertEquals(LayeredNetworkLayoutTest.HEIGHT + LayeredNetworkLayoutTest.LAYER_GAP, tmpResult.y()[2], 1.0e-9);
        Assertions.assertEquals(2 * LayeredNetworkLayoutTest.HEIGHT + LayeredNetworkLayoutTest.LAYER_GAP, tmpResult.height(), 1.0e-9);
        //a node with two parents lies centred under them
        Assertions.assertEquals((tmpResult.x()[0] + tmpResult.x()[1]) / 2.0, tmpResult.x()[4], 1.0e-6);
    }
    //
    /**
     * Tests that many small components are distributed over rows for a narrow area, and kept in one row for a wide one.
     */
    @Test
    void testComponentsInRows() {
        int[] tmpLayers = new int[12];
        int[][] tmpParents = new int[12][];
        for (int i = 0; i < 12; i++) {
            //six components of a root and a child
            tmpLayers[i] = i % 2;
            tmpParents[i] = i % 2 == 0 ? new int[0] : new int[] {i - 1};
        }
        LayeredTreeLayout.Result tmpWide = LayeredNetworkLayoutTest.layout(tmpLayers, tmpParents, 100.0);
        Assertions.assertEquals(2 * LayeredNetworkLayoutTest.HEIGHT + LayeredNetworkLayoutTest.LAYER_GAP, tmpWide.height(), 1.0e-9);
        Assertions.assertEquals(6 * LayeredNetworkLayoutTest.WIDTH + 5 * LayeredNetworkLayoutTest.COMPONENT_GAP, tmpWide.width(), 1.0e-9);
        LayeredTreeLayout.Result tmpSquare = LayeredNetworkLayoutTest.layout(tmpLayers, tmpParents, 1.0);
        Assertions.assertTrue(tmpSquare.height() > tmpWide.height());
        Assertions.assertTrue(tmpSquare.width() < tmpWide.width());
        //a child lies directly under its parent
        for (int i = 1; i < 12; i += 2) {
            Assertions.assertEquals(tmpSquare.x()[i - 1], tmpSquare.x()[i], 1.0e-6);
        }
    }
    //
    /**
     * Tests the empty graph and the rejected input: a parent in the same or a lower layer, a parent index out of range,
     * arrays of different length and an aspect ratio that is not positive.
     */
    @Test
    void testEmptyGraphAndRejectedInput() {
        LayeredTreeLayout.Result tmpEmpty = LayeredNetworkLayoutTest.layout(new int[0], new int[0][], 1.0);
        Assertions.assertEquals(0.0, tmpEmpty.width());
        Assertions.assertEquals(0.0, tmpEmpty.height());
        Assertions.assertThrows(IllegalArgumentException.class, () -> LayeredNetworkLayoutTest.layout(new int[] {0, 0}, new int[][] {{}, {0}}, 1.0));
        Assertions.assertThrows(IllegalArgumentException.class, () -> LayeredNetworkLayoutTest.layout(new int[] {1, 0}, new int[][] {{}, {0}}, 1.0));
        Assertions.assertThrows(IllegalArgumentException.class, () -> LayeredNetworkLayoutTest.layout(new int[] {0, 1}, new int[][] {{}, {2}}, 1.0));
        Assertions.assertThrows(IllegalArgumentException.class, () -> LayeredNetworkLayoutTest.layout(new int[] {0}, new int[][] {{}, {}}, 1.0));
        Assertions.assertThrows(IllegalArgumentException.class, () -> LayeredNetworkLayoutTest.layout(new int[] {0}, new int[][] {{}}, 0.0));
        Assertions.assertThrows(NullPointerException.class, () -> LayeredNetworkLayoutTest.layout(null, new int[0][], 1.0));
    }
    //
    /**
     * Lays out the given graph with the sizes of this test.
     *
     * @param aLayers layer of every node
     * @param aParents parents of every node
     * @param anAspectRatio aspect ratio of the area
     * @return layout
     */
    private static LayeredTreeLayout.Result layout(int[] aLayers, int[][] aParents, double anAspectRatio) {
        return LayeredNetworkLayout.layout(aLayers, aParents, new LayeredTreeLayout.Spacing(LayeredNetworkLayoutTest.WIDTH, LayeredNetworkLayoutTest.HEIGHT,
                LayeredNetworkLayoutTest.GAP, LayeredNetworkLayoutTest.COMPONENT_GAP, LayeredNetworkLayoutTest.LAYER_GAP, LayeredNetworkLayoutTest.ROW_GAP),
                anAspectRatio);
    }
    //
    /**
     * Creates a random layered graph: every node gets a layer of 0 to 4, every node in a layer above 0 one to three
     * parents in smaller layers, mostly the layer directly above; some nodes stay without parent, so that there are
     * several components.
     *
     * @param aRandom random number generator
     * @param aLayers layer of every node; set
     * @return parents of every node
     */
    private static int[][] createRandomGraph(Random aRandom, int[] aLayers) {
        for (int i = 0; i < aLayers.length; i++) {
            aLayers[i] = aRandom.nextInt(5);
        }
        int[][] tmpParents = new int[aLayers.length][];
        for (int i = 0; i < aLayers.length; i++) {
            List<Integer> tmpCandidates = new ArrayList<>();
            for (int j = 0; j < aLayers.length; j++) {
                if (aLayers[j] < aLayers[i] && (aLayers[j] == aLayers[i] - 1 || aRandom.nextInt(10) == 0)) {
                    tmpCandidates.add(j);
                }
            }
            List<Integer> tmpChosen = new ArrayList<>();
            if (!tmpCandidates.isEmpty() && aRandom.nextInt(8) != 0) {
                int tmpNumber = 1 + aRandom.nextInt(3);
                for (int k = 0; k < tmpNumber; k++) {
                    int tmpCandidate = tmpCandidates.get(aRandom.nextInt(tmpCandidates.size()));
                    if (!tmpChosen.contains(tmpCandidate)) {
                        tmpChosen.add(tmpCandidate);
                    }
                }
            }
            tmpParents[i] = tmpChosen.stream().mapToInt(Integer::intValue).toArray();
        }
        return tmpParents;
    }
}
