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
 * Tests the tidy layered tree layout (see {@link LayeredTreeLayout}): no overlapping nodes, parents one layer above
 * their children and centred above them, the children in their order, trees side by side, a compact placement of a
 * narrow subtree under a wide neighbour, the distribution of the trees over rows, the size of the layout, a
 * deterministic result and the rejected input.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
class LayeredTreeLayoutTest {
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
     * Gap between the nodes of one tree.
     */
    private static final double GAP = 10.0;
    /**
     * Gap between the trees.
     */
    private static final double TREE_GAP = 30.0;
    /**
     * Gap between the layers.
     */
    private static final double LAYER_GAP = 40.0;
    /**
     * Gap between the rows.
     */
    private static final double ROW_GAP = 100.0;
    /**
     * Tolerance of the comparisons of positions.
     */
    private static final double TOLERANCE = 1.0e-9;
    //</editor-fold>
    //
    /**
     * Tests a small hand-made forest: a root with three children, the first with two children of its own, and a second
     * root; positions, centring, gaps and size.
     */
    @Test
    void testSmallForest() {
        //0: root with children 1, 2, 3; 1 has children 4, 5; 6 is a second root
        int[] tmpParents = {-1, 0, 0, 0, 1, 1, -1};
        LayeredTreeLayout.Result tmpResult = LayeredTreeLayoutTest.layout(tmpParents);
        double[] tmpX = tmpResult.x();
        //layers
        Assertions.assertEquals(0.0, tmpResult.y()[0], LayeredTreeLayoutTest.TOLERANCE);
        Assertions.assertEquals(0.0, tmpResult.y()[6], LayeredTreeLayoutTest.TOLERANCE);
        Assertions.assertEquals(LayeredTreeLayoutTest.HEIGHT + LayeredTreeLayoutTest.LAYER_GAP, tmpResult.y()[1], LayeredTreeLayoutTest.TOLERANCE);
        Assertions.assertEquals(2 * (LayeredTreeLayoutTest.HEIGHT + LayeredTreeLayoutTest.LAYER_GAP), tmpResult.y()[4], LayeredTreeLayoutTest.TOLERANCE);
        //the leaves 4 and 5 are neighbours with the gap; 1 is centred above them
        Assertions.assertEquals(0.0, tmpX[4], LayeredTreeLayoutTest.TOLERANCE);
        Assertions.assertEquals(LayeredTreeLayoutTest.WIDTH + LayeredTreeLayoutTest.GAP, tmpX[5], LayeredTreeLayoutTest.TOLERANCE);
        Assertions.assertEquals((tmpX[4] + tmpX[5]) / 2.0, tmpX[1], LayeredTreeLayoutTest.TOLERANCE);
        //the siblings 1, 2, 3 keep the gap in their order, the root is centred above the first and the last
        Assertions.assertEquals(tmpX[1] + LayeredTreeLayoutTest.WIDTH + LayeredTreeLayoutTest.GAP, tmpX[2], LayeredTreeLayoutTest.TOLERANCE);
        Assertions.assertEquals(tmpX[2] + LayeredTreeLayoutTest.WIDTH + LayeredTreeLayoutTest.GAP, tmpX[3], LayeredTreeLayoutTest.TOLERANCE);
        Assertions.assertEquals((tmpX[1] + tmpX[3]) / 2.0, tmpX[0], LayeredTreeLayoutTest.TOLERANCE);
        //the second tree entirely right of the first with the tree gap; the rightmost node of the first tree is the leaf 3
        Assertions.assertEquals(tmpX[3] + LayeredTreeLayoutTest.WIDTH + LayeredTreeLayoutTest.TREE_GAP, tmpX[6], LayeredTreeLayoutTest.TOLERANCE);
        Assertions.assertEquals(tmpX[6] + LayeredTreeLayoutTest.WIDTH, tmpResult.width(), LayeredTreeLayoutTest.TOLERANCE);
        Assertions.assertEquals(3 * LayeredTreeLayoutTest.HEIGHT + 2 * LayeredTreeLayoutTest.LAYER_GAP, tmpResult.height(), LayeredTreeLayoutTest.TOLERANCE);
        LayeredTreeLayoutTest.assertTidy(tmpParents, tmpResult);
    }
    //
    /**
     * Tests the compact placement: a deep, narrow subtree is moved under its wide neighbour as far as the outlines
     * allow, so that the layout is narrower than with one column per leaf.
     */
    @Test
    void testNarrowSubtreeReachesUnderWideNeighbour() {
        //0 root with children 1 and 2; 1 has one child 3 with four leaves 4..7 in layer 3; 2 has four leaves 8..11 in layer 2
        int[] tmpParents = {-1, 0, 0, 1, 3, 3, 3, 3, 2, 2, 2, 2};
        LayeredTreeLayout.Result tmpResult = LayeredTreeLayoutTest.layout(tmpParents);
        LayeredTreeLayoutTest.assertTidy(tmpParents, tmpResult);
        double[] tmpX = tmpResult.x();
        //the leaves of 2 keep the gap to 3, the only node of the first subtree in their layer, and reach above the leaves of 3
        Assertions.assertEquals(tmpX[3] + LayeredTreeLayoutTest.WIDTH + LayeredTreeLayoutTest.GAP, tmpX[8], LayeredTreeLayoutTest.TOLERANCE);
        Assertions.assertTrue(tmpX[8] < tmpX[7]);
        //narrower than one column per leaf
        Assertions.assertTrue(tmpResult.width() < 8 * LayeredTreeLayoutTest.WIDTH + 7 * LayeredTreeLayoutTest.GAP);
    }
    //
    /**
     * Tests random forests of up to 400 nodes: no overlaps, parents above and centred over their children, children in
     * their order, the layout starts at 0 and has the reported size, and the same input gives the same layout.
     */
    @Test
    void testRandomForests() {
        Random tmpRandom = new Random(42L);
        for (int tmpRun = 0; tmpRun < 30; tmpRun++) {
            int tmpNumberOfNodes = 1 + tmpRandom.nextInt(400);
            int[] tmpParents = new int[tmpNumberOfNodes];
            for (int i = 0; i < tmpNumberOfNodes; i++) {
                //a parent before the node, sometimes a new root
                tmpParents[i] = i == 0 || tmpRandom.nextInt(12) == 0 ? -1 : tmpRandom.nextInt(i);
            }
            LayeredTreeLayout.Result tmpResult = LayeredTreeLayoutTest.layout(tmpParents);
            LayeredTreeLayoutTest.assertTidy(tmpParents, tmpResult);
            LayeredTreeLayout.Result tmpAgain = LayeredTreeLayoutTest.layout(tmpParents.clone());
            Assertions.assertArrayEquals(tmpResult.x(), tmpAgain.x());
            Assertions.assertArrayEquals(tmpResult.y(), tmpAgain.y());
        }
    }
    //
    /**
     * Tests the distribution of the trees over rows: a very wide area gives the layout in one row, an area of the shape
     * of a window several rows with a larger scale; no two nodes overlap, every tree keeps its shape, the trees keep their
     * order and the roots of a row share the top layer of the row; the same input gives the same layout.
     */
    @Test
    void testRows() {
        //twelve small trees: a root with two children, every third with a grandchild
        List<Integer> tmpParentList = new ArrayList<>();
        for (int t = 0; t < 12; t++) {
            int tmpRoot = tmpParentList.size();
            tmpParentList.add(-1);
            tmpParentList.add(tmpRoot);
            tmpParentList.add(tmpRoot);
            if (t % 3 == 0) {
                tmpParentList.add(tmpRoot + 1);
            }
        }
        int[] tmpParents = tmpParentList.stream().mapToInt(Integer::intValue).toArray();
        LayeredTreeLayout.Result tmpOneRow = LayeredTreeLayoutTest.layout(tmpParents);
        LayeredTreeLayout.Result tmpWide = LayeredTreeLayoutTest.layoutInRows(tmpParents, 1000.0);
        Assertions.assertArrayEquals(tmpOneRow.x(), tmpWide.x(), LayeredTreeLayoutTest.TOLERANCE);
        Assertions.assertArrayEquals(tmpOneRow.y(), tmpWide.y(), LayeredTreeLayoutTest.TOLERANCE);
        double tmpAspectRatio = 1.6;
        LayeredTreeLayout.Result tmpRows = LayeredTreeLayoutTest.layoutInRows(tmpParents, tmpAspectRatio);
        Assertions.assertTrue(tmpRows.height() > tmpOneRow.height(), "several rows");
        double tmpScaleOneRow = Math.min(tmpAspectRatio / tmpOneRow.width(), 1.0 / tmpOneRow.height());
        double tmpScaleRows = Math.min(tmpAspectRatio / tmpRows.width(), 1.0 / tmpRows.height());
        Assertions.assertTrue(tmpScaleRows > 2.0 * tmpScaleOneRow, "rows fit the area at a larger scale");
        double[] tmpX = tmpRows.x();
        double[] tmpY = tmpRows.y();
        double tmpPreviousRootY = 0.0;
        double tmpPreviousRootX = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < tmpParents.length; i++) {
            for (int j = i + 1; j < tmpParents.length; j++) {
                boolean tmpIsApartHorizontally = Math.abs(tmpX[i] - tmpX[j]) >= LayeredTreeLayoutTest.WIDTH + LayeredTreeLayoutTest.GAP - LayeredTreeLayoutTest.TOLERANCE;
                boolean tmpIsApartVertically = Math.abs(tmpY[i] - tmpY[j]) >= LayeredTreeLayoutTest.HEIGHT - LayeredTreeLayoutTest.TOLERANCE;
                Assertions.assertTrue(tmpIsApartHorizontally || tmpIsApartVertically, "nodes " + i + " and " + j + " overlap");
            }
            Assertions.assertTrue(tmpX[i] >= -LayeredTreeLayoutTest.TOLERANCE && tmpX[i] + LayeredTreeLayoutTest.WIDTH <= tmpRows.width() + LayeredTreeLayoutTest.TOLERANCE);
            Assertions.assertTrue(tmpY[i] >= -LayeredTreeLayoutTest.TOLERANCE && tmpY[i] + LayeredTreeLayoutTest.HEIGHT <= tmpRows.height() + LayeredTreeLayoutTest.TOLERANCE);
            if (tmpParents[i] >= 0) {
                //the tree keeps its shape
                int tmpParent = tmpParents[i];
                Assertions.assertEquals(tmpOneRow.x()[i] - tmpOneRow.x()[tmpParent], tmpX[i] - tmpX[tmpParent], LayeredTreeLayoutTest.TOLERANCE);
                Assertions.assertEquals(tmpOneRow.y()[i] - tmpOneRow.y()[tmpParent], tmpY[i] - tmpY[tmpParent], LayeredTreeLayoutTest.TOLERANCE);
            } else {
                //the trees in their order: right of the previous one in the same row or in a lower row
                Assertions.assertTrue(tmpY[i] > tmpPreviousRootY + LayeredTreeLayoutTest.TOLERANCE
                        || Math.abs(tmpY[i] - tmpPreviousRootY) < LayeredTreeLayoutTest.TOLERANCE && tmpX[i] > tmpPreviousRootX);
                if (tmpY[i] > tmpPreviousRootY + LayeredTreeLayoutTest.TOLERANCE) {
                    //a new row starts below the row above (at least two layers high) and the row gap
                    Assertions.assertTrue(tmpY[i] >= tmpPreviousRootY + 2 * LayeredTreeLayoutTest.HEIGHT + LayeredTreeLayoutTest.LAYER_GAP
                            + LayeredTreeLayoutTest.ROW_GAP - LayeredTreeLayoutTest.TOLERANCE);
                }
                tmpPreviousRootY = tmpY[i];
                tmpPreviousRootX = tmpX[i];
            }
        }
        LayeredTreeLayout.Result tmpAgain = LayeredTreeLayoutTest.layoutInRows(tmpParents.clone(), tmpAspectRatio);
        Assertions.assertArrayEquals(tmpX, tmpAgain.x());
        Assertions.assertArrayEquals(tmpY, tmpAgain.y());
        //a single tree is not changed
        Assertions.assertArrayEquals(LayeredTreeLayoutTest.layout(new int[] {-1, 0, 0}).x(), LayeredTreeLayoutTest.layoutInRows(new int[] {-1, 0, 0}, 0.1).x());
        Assertions.assertThrows(IllegalArgumentException.class, () -> LayeredTreeLayoutTest.layoutInRows(tmpParents, 0.0));
        Assertions.assertThrows(IllegalArgumentException.class, () -> LayeredTreeLayoutTest.layoutInRows(tmpParents, Double.NaN));
    }
    //
    /**
     * Tests the layout of a scaffold tree: its preorder gives the children ordered by frequency from left to right.
     */
    @Test
    void testLayoutOfScaffoldTree() {
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(new String[][] {{"X1", "P", "R"}, {"X2", "P", "R"}, {"X2", "P", "R"}, {"Q", "R"}},
                aSmiles -> true);
        int[] tmpParents = tmpTree.getParentIndices();
        LayeredTreeLayout.Result tmpResult = LayeredTreeLayoutTest.layout(tmpParents);
        LayeredTreeLayoutTest.assertTidy(tmpParents, tmpResult);
        int tmpX1 = tmpTree.getNodes().stream().map(ScaffoldTree.Node::smiles).toList().indexOf("X1");
        int tmpX2 = tmpTree.getNodes().stream().map(ScaffoldTree.Node::smiles).toList().indexOf("X2");
        //X2 is contained in more molecules and is placed first
        Assertions.assertTrue(tmpResult.x()[tmpX2] < tmpResult.x()[tmpX1]);
    }
    //
    /**
     * Tests the empty forest and the rejected input: a parent out of range, a node that is its own parent and a cycle.
     */
    @Test
    void testEmptyAndInvalidInput() {
        LayeredTreeLayout.Result tmpEmpty = LayeredTreeLayoutTest.layout(new int[0]);
        Assertions.assertEquals(0, tmpEmpty.x().length);
        Assertions.assertEquals(0.0, tmpEmpty.width(), LayeredTreeLayoutTest.TOLERANCE);
        Assertions.assertEquals(0.0, tmpEmpty.height(), LayeredTreeLayoutTest.TOLERANCE);
        Assertions.assertThrows(IllegalArgumentException.class, () -> LayeredTreeLayoutTest.layout(new int[] {-1, 5}));
        Assertions.assertThrows(IllegalArgumentException.class, () -> LayeredTreeLayoutTest.layout(new int[] {-1, 1}));
        Assertions.assertThrows(IllegalArgumentException.class, () -> LayeredTreeLayoutTest.layout(new int[] {-1, 2, 1}));
        Assertions.assertThrows(NullPointerException.class, () -> LayeredTreeLayoutTest.layout(null));
    }
    //
    /**
     * Lays out the given forest with the node size and gaps of this test.
     *
     * @param aParents parent of every node, -1 for a root
     * @return layout
     */
    private static LayeredTreeLayout.Result layout(int[] aParents) {
        return LayeredTreeLayout.layout(aParents, LayeredTreeLayoutTest.WIDTH, LayeredTreeLayoutTest.HEIGHT, LayeredTreeLayoutTest.GAP,
                LayeredTreeLayoutTest.TREE_GAP, LayeredTreeLayoutTest.LAYER_GAP);
    }
    //
    /**
     * Lays out the given forest in rows for an area of the given aspect ratio with the node size and gaps of this test.
     *
     * @param aParents parent of every node, -1 for a root
     * @param anAspectRatio width divided by height of the area
     * @return layout
     */
    private static LayeredTreeLayout.Result layoutInRows(int[] aParents, double anAspectRatio) {
        return LayeredTreeLayout.layoutInRows(aParents, new LayeredTreeLayout.Spacing(LayeredTreeLayoutTest.WIDTH, LayeredTreeLayoutTest.HEIGHT,
                LayeredTreeLayoutTest.GAP, LayeredTreeLayoutTest.TREE_GAP, LayeredTreeLayoutTest.LAYER_GAP, LayeredTreeLayoutTest.ROW_GAP), anAspectRatio);
    }
    //
    /**
     * Asserts that the given layout is tidy: nodes of one layer keep at least the gap, every child is one layer below
     * its parent, a parent is centred above its first and last child, the children of a node and the roots are placed in
     * the order of their indices, and the nodes lie within the reported size, the leftmost at 0.
     *
     * @param aParents parent of every node
     * @param aResult layout
     */
    private static void assertTidy(int[] aParents, LayeredTreeLayout.Result aResult) {
        double[] tmpX = aResult.x();
        double[] tmpY = aResult.y();
        int tmpNumberOfNodes = aParents.length;
        double tmpMinimumX = Double.POSITIVE_INFINITY;
        for (int i = 0; i < tmpNumberOfNodes; i++) {
            tmpMinimumX = Math.min(tmpMinimumX, tmpX[i]);
            Assertions.assertTrue(tmpX[i] + LayeredTreeLayoutTest.WIDTH <= aResult.width() + LayeredTreeLayoutTest.TOLERANCE);
            Assertions.assertTrue(tmpY[i] + LayeredTreeLayoutTest.HEIGHT <= aResult.height() + LayeredTreeLayoutTest.TOLERANCE);
            for (int j = i + 1; j < tmpNumberOfNodes; j++) {
                if (Math.abs(tmpY[i] - tmpY[j]) < LayeredTreeLayoutTest.TOLERANCE) {
                    Assertions.assertTrue(Math.abs(tmpX[i] - tmpX[j]) >= LayeredTreeLayoutTest.WIDTH + LayeredTreeLayoutTest.GAP - LayeredTreeLayoutTest.TOLERANCE,
                            "nodes " + i + " and " + j + " overlap");
                }
            }
            if (aParents[i] >= 0) {
                Assertions.assertEquals(tmpY[aParents[i]] + LayeredTreeLayoutTest.HEIGHT + LayeredTreeLayoutTest.LAYER_GAP, tmpY[i], LayeredTreeLayoutTest.TOLERANCE);
            } else {
                Assertions.assertEquals(0.0, tmpY[i], LayeredTreeLayoutTest.TOLERANCE);
            }
        }
        if (tmpNumberOfNodes > 0) {
            Assertions.assertEquals(0.0, tmpMinimumX, LayeredTreeLayoutTest.TOLERANCE);
        }
        for (int p = -1; p < tmpNumberOfNodes; p++) {
            int tmpFirst = -1;
            int tmpLast = -1;
            for (int i = 0; i < tmpNumberOfNodes; i++) {
                if (aParents[i] == p) {
                    if (tmpLast >= 0) {
                        Assertions.assertTrue(tmpX[i] > tmpX[tmpLast], "children of " + p + " out of order");
                    }
                    tmpFirst = tmpFirst < 0 ? i : tmpFirst;
                    tmpLast = i;
                }
            }
            if (p >= 0 && tmpFirst >= 0) {
                Assertions.assertEquals((tmpX[tmpFirst] + tmpX[tmpLast]) / 2.0, tmpX[p], LayeredTreeLayoutTest.TOLERANCE, "parent " + p + " not centred");
            }
        }
    }
}
