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

import java.util.Arrays;

/**
 * Tests the layout of the separate area of the molecules without ring system (see {@link TileGridLayout}): the area
 * starts below the graph, the tiles form a grid that uses the width of the graph without overlapping, the tile limit
 * reserves the last tile for the note on the others, and without molecules there is no area.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
class TileGridLayoutTest {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Node size and gaps like those of the scaffold tree of the window.
     */
    private static final LayeredTreeLayout.Spacing SPACING = new LayeredTreeLayout.Spacing(148.0, 126.0, 16.0, 48.0, 44.0, 72.0);
    /**
     * Height of the caption line.
     */
    private static final double CAPTION_HEIGHT = 22.0;
    //</editor-fold>
    //
    /**
     * Tests the area below a wide graph: it starts the row gap below the graph, the caption first, then one row of tiles
     * from the left, as many columns as the graph is wide; the size of graph and area together.
     */
    @Test
    void testBelowWideGraph() {
        TileGridLayout.Result tmpResult = TileGridLayout.layout(2000.0, 500.0, 10, 50, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        Assertions.assertEquals(10, tmpResult.numberOfMoleculeTiles());
        Assertions.assertFalse(tmpResult.hasNoteTile());
        Assertions.assertEquals(572.0, tmpResult.top());
        double tmpTilesTop = 572.0 + TileGridLayoutTest.CAPTION_HEIGHT + 16.0;
        //2000 px give 12 columns of 164 px, so that the 10 tiles form one row
        for (int k = 0; k < 10; k++) {
            Assertions.assertEquals(k * 164.0, tmpResult.x()[k]);
            Assertions.assertEquals(tmpTilesTop, tmpResult.y()[k]);
        }
        Assertions.assertEquals(2000.0, tmpResult.width());
        Assertions.assertEquals(tmpTilesTop + 126.0, tmpResult.height());
    }
    //
    /**
     * Tests the area below a narrow graph: the grid gets as many columns as a grid of the tiles alone that fits the aspect
     * ratio, wider than the graph, and its tiles do not overlap.
     */
    @Test
    void testBelowNarrowGraph() {
        TileGridLayout.Result tmpResult = TileGridLayout.layout(148.0, 126.0, 20, 50, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        double[] tmpX = tmpResult.x();
        double[] tmpY = tmpResult.y();
        int tmpColumns = (int) Math.round(TileGridLayoutTest.getMaximum(tmpX) / 164.0) + 1;
        //sqrt(20 * 1.6 * 142 / 164) = 5.3
        Assertions.assertEquals(6, tmpColumns);
        Assertions.assertTrue(tmpResult.width() > 148.0);
        TileGridLayoutTest.assertNoOverlap(tmpX, tmpY);
        for (int k = 0; k < tmpX.length; k++) {
            Assertions.assertTrue(tmpY[k] >= tmpResult.top() + TileGridLayoutTest.CAPTION_HEIGHT);
            Assertions.assertTrue(tmpX[k] + 148.0 <= tmpResult.width() + 1.0e-9);
            Assertions.assertTrue(tmpY[k] + 126.0 <= tmpResult.height() + 1.0e-9);
        }
    }
    //
    /**
     * Tests the tile limit: with more molecules than the limit, the last tile is the note on the others and one molecule
     * fewer than the limit gets a tile; with exactly the limit, every molecule gets one.
     */
    @Test
    void testTileLimit() {
        TileGridLayout.Result tmpMore = TileGridLayout.layout(0.0, 0.0, 120, 50, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        Assertions.assertEquals(50, tmpMore.x().length);
        Assertions.assertEquals(49, tmpMore.numberOfMoleculeTiles());
        Assertions.assertTrue(tmpMore.hasNoteTile());
        TileGridLayoutTest.assertNoOverlap(tmpMore.x(), tmpMore.y());
        TileGridLayout.Result tmpExact = TileGridLayout.layout(0.0, 0.0, 50, 50, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        Assertions.assertEquals(50, tmpExact.numberOfMoleculeTiles());
        Assertions.assertFalse(tmpExact.hasNoteTile());
        Assertions.assertEquals(49, TileGridLayout.getNumberOfMoleculeTiles(51, 50));
        Assertions.assertEquals(0, TileGridLayout.getNumberOfMoleculeTiles(3, 1));
    }
    //
    /**
     * Tests the area without graph: it starts at the top, and without molecules there is no area and the size of the
     * graph is returned; invalid arguments are rejected.
     */
    @Test
    void testWithoutGraphOrMolecules() {
        TileGridLayout.Result tmpOnlyArea = TileGridLayout.layout(0.0, 0.0, 1, 50, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        Assertions.assertEquals(0.0, tmpOnlyArea.top());
        Assertions.assertArrayEquals(new double[] {0.0}, tmpOnlyArea.x());
        Assertions.assertArrayEquals(new double[] {TileGridLayoutTest.CAPTION_HEIGHT + 16.0}, tmpOnlyArea.y());
        Assertions.assertEquals(148.0, tmpOnlyArea.width());
        TileGridLayout.Result tmpNone = TileGridLayout.layout(700.0, 300.0, 0, 50, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        Assertions.assertEquals(0, tmpNone.x().length);
        Assertions.assertEquals(700.0, tmpNone.width());
        Assertions.assertEquals(300.0, tmpNone.height());
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> TileGridLayout.layout(0.0, 0.0, 1, 0, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6));
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> TileGridLayout.layout(0.0, 0.0, -1, 5, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6));
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> TileGridLayout.layout(0.0, 0.0, 1, 5, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 0.0));
    }
    //
    /**
     * Tests that the result copies its arrays and compares by content.
     */
    @Test
    void testResultIsImmutable() {
        TileGridLayout.Result tmpFirst = TileGridLayout.layout(0.0, 0.0, 3, 50, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        TileGridLayout.Result tmpSecond = TileGridLayout.layout(0.0, 0.0, 3, 50, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        Assertions.assertEquals(tmpFirst, tmpSecond);
        Assertions.assertEquals(tmpFirst.hashCode(), tmpSecond.hashCode());
        tmpFirst.x()[0] = 99.0;
        Assertions.assertEquals(tmpFirst, tmpSecond);
    }
    //
    /**
     * Asserts that no two tiles overlap.
     *
     * @param anX left edges
     * @param aY upper edges
     */
    private static void assertNoOverlap(double[] anX, double[] aY) {
        for (int a = 0; a < anX.length; a++) {
            for (int b = a + 1; b < anX.length; b++) {
                boolean tmpIsApart = Math.abs(anX[a] - anX[b]) >= 148.0 - 1.0e-9 || Math.abs(aY[a] - aY[b]) >= 126.0 - 1.0e-9;
                Assertions.assertTrue(tmpIsApart, "tiles " + a + " and " + b + " overlap");
            }
        }
    }
    //
    /**
     * Returns the largest value.
     *
     * @param aValues values, not empty
     * @return largest value
     */
    private static double getMaximum(double[] aValues) {
        return Arrays.stream(aValues).max().orElseThrow();
    }
}
