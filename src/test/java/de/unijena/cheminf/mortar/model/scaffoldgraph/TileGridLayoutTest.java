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
import java.util.List;

/**
 * Tests the layout of the sections below the graph (see {@link TileGridLayout}): an expanded section starts below the
 * graph, its tiles form a grid that uses the width of the graph without overlapping, the tile limit reserves the last
 * tile for the note on the others, without section there is nothing below the graph, and several sections, collapsed
 * or expanded, are stacked without overlapping and without moving the graph.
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
        TileGridLayout.Result tmpResult = TileGridLayoutTest.layoutOne(2000.0, 500.0, 10, 50, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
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
        TileGridLayout.Result tmpResult = TileGridLayoutTest.layoutOne(148.0, 126.0, 20, 50, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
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
        TileGridLayout.Result tmpMore = TileGridLayoutTest.layoutOne(0.0, 0.0, 120, 50, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        Assertions.assertEquals(50, tmpMore.x().length);
        Assertions.assertEquals(49, tmpMore.numberOfMoleculeTiles());
        Assertions.assertTrue(tmpMore.hasNoteTile());
        TileGridLayoutTest.assertNoOverlap(tmpMore.x(), tmpMore.y());
        TileGridLayout.Result tmpExact = TileGridLayoutTest.layoutOne(0.0, 0.0, 50, 50, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        Assertions.assertEquals(50, tmpExact.numberOfMoleculeTiles());
        Assertions.assertFalse(tmpExact.hasNoteTile());
        Assertions.assertEquals(49, TileGridLayout.getNumberOfMoleculeTiles(51, 50));
        Assertions.assertEquals(0, TileGridLayout.getNumberOfMoleculeTiles(3, 1));
    }
    //
    /**
     * Tests the area without graph: it starts at the top, and without section there is nothing below the graph and the
     * size of the graph is returned; invalid arguments are rejected.
     */
    @Test
    void testWithoutGraphOrMolecules() {
        TileGridLayout.Result tmpOnlyArea = TileGridLayoutTest.layoutOne(0.0, 0.0, 1, 50, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        Assertions.assertEquals(0.0, tmpOnlyArea.top());
        Assertions.assertArrayEquals(new double[] {0.0}, tmpOnlyArea.x());
        Assertions.assertArrayEquals(new double[] {TileGridLayoutTest.CAPTION_HEIGHT + 16.0}, tmpOnlyArea.y());
        Assertions.assertEquals(148.0, tmpOnlyArea.width());
        TileGridLayout.SectionsResult tmpNone = TileGridLayout.layoutSections(700.0, 300.0, List.of(), TileGridLayoutTest.SPACING,
                TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        Assertions.assertTrue(tmpNone.sections().isEmpty());
        Assertions.assertEquals(700.0, tmpNone.width());
        Assertions.assertEquals(300.0, tmpNone.height());
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> TileGridLayoutTest.layoutOne(0.0, 0.0, 1, 0, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new TileGridLayout.Section(0, 50, true, 0.0));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new TileGridLayout.Section(1, 50, true, -1.0));
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> TileGridLayoutTest.layoutOne(0.0, 0.0, 1, 5, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 0.0));
    }
    //
    /**
     * Tests that the result copies its arrays and compares by content.
     */
    @Test
    void testResultIsImmutable() {
        TileGridLayout.Result tmpFirst = TileGridLayoutTest.layoutOne(0.0, 0.0, 3, 50, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        TileGridLayout.Result tmpSecond = TileGridLayoutTest.layoutOne(0.0, 0.0, 3, 50, TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        Assertions.assertEquals(tmpFirst, tmpSecond);
        Assertions.assertEquals(tmpFirst.hashCode(), tmpSecond.hashCode());
        tmpFirst.x()[0] = 99.0;
        Assertions.assertEquals(tmpFirst, tmpSecond);
    }
    //
    /**
     * Tests one collapsed section: only its caption line below the graph, no tile, as wide as the graph or, if wider, as
     * its caption; without graph, it starts at the top.
     */
    @Test
    void testCollapsedSection() {
        TileGridLayout.SectionsResult tmpResult = TileGridLayout.layoutSections(2000.0, 500.0, List.of(new TileGridLayout.Section(120, 50, false, 300.0)),
                TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        TileGridLayout.Result tmpSection = tmpResult.sections().get(0);
        Assertions.assertEquals(0, tmpSection.x().length);
        Assertions.assertEquals(0, tmpSection.numberOfMoleculeTiles());
        Assertions.assertFalse(tmpSection.hasNoteTile());
        Assertions.assertEquals(572.0, tmpResult.top());
        Assertions.assertEquals(572.0, tmpSection.top());
        Assertions.assertEquals(2000.0, tmpResult.width());
        Assertions.assertEquals(572.0 + TileGridLayoutTest.CAPTION_HEIGHT, tmpResult.height());
        TileGridLayout.SectionsResult tmpOnlyCaption = TileGridLayout.layoutSections(0.0, 0.0, List.of(new TileGridLayout.Section(3, 50, false, 300.0)),
                TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        Assertions.assertEquals(0.0, tmpOnlyCaption.top());
        Assertions.assertEquals(300.0, tmpOnlyCaption.width());
        Assertions.assertEquals(TileGridLayoutTest.CAPTION_HEIGHT, tmpOnlyCaption.height());
    }
    //
    /**
     * Tests two sections in all combinations of collapsed and expanded: the first starts below the graph, the second
     * below the first, at the gap after a collapsed one and at the layer gap after an expanded one; an expanded section
     * has the tiles of the same section alone and the tile limit applies to every section on its own; no tile overlaps
     * the graph, a caption or a tile of the other section; the graph is never moved.
     */
    @Test
    void testTwoSections() {
        double tmpGraphHeight = 500.0;
        double tmpFirstTop = tmpGraphHeight + 72.0;
        for (boolean tmpIsFirstExpanded : new boolean[] {false, true}) {
            for (boolean tmpIsSecondExpanded : new boolean[] {false, true}) {
                TileGridLayout.Section tmpFirst = new TileGridLayout.Section(120, 50, tmpIsFirstExpanded, 250.0);
                TileGridLayout.Section tmpSecond = new TileGridLayout.Section(6, 50, tmpIsSecondExpanded, 280.0);
                TileGridLayout.SectionsResult tmpResult = TileGridLayout.layoutSections(1000.0, tmpGraphHeight, List.of(tmpFirst, tmpSecond),
                        TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
                String tmpCase = tmpIsFirstExpanded + "/" + tmpIsSecondExpanded;
                Assertions.assertEquals(2, tmpResult.sections().size(), tmpCase);
                TileGridLayout.Result tmpFirstResult = tmpResult.sections().get(0);
                TileGridLayout.Result tmpSecondResult = tmpResult.sections().get(1);
                Assertions.assertEquals(tmpFirstTop, tmpResult.top(), tmpCase);
                Assertions.assertEquals(tmpFirstTop, tmpFirstResult.top(), tmpCase);
                //the first section is laid out as if it were alone
                TileGridLayout.Result tmpFirstAlone = TileGridLayout.layoutSections(1000.0, tmpGraphHeight, List.of(tmpFirst),
                        TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6).sections().get(0);
                Assertions.assertEquals(tmpFirstAlone, tmpFirstResult, tmpCase);
                Assertions.assertEquals(tmpIsFirstExpanded ? 50 : 0, tmpFirstResult.x().length, tmpCase);
                Assertions.assertEquals(tmpIsFirstExpanded ? 49 : 0, tmpFirstResult.numberOfMoleculeTiles(), tmpCase);
                Assertions.assertEquals(tmpIsFirstExpanded, tmpFirstResult.hasNoteTile(), tmpCase);
                double tmpFirstBottom = tmpIsFirstExpanded ? TileGridLayoutTest.getMaximum(tmpFirstResult.y()) + 126.0
                        : tmpFirstTop + TileGridLayoutTest.CAPTION_HEIGHT;
                Assertions.assertEquals(tmpFirstBottom, tmpFirstResult.height(), tmpCase);
                Assertions.assertEquals(tmpFirstBottom + (tmpIsFirstExpanded ? 44.0 : 16.0), tmpSecondResult.top(), tmpCase);
                Assertions.assertEquals(tmpIsSecondExpanded ? 6 : 0, tmpSecondResult.numberOfMoleculeTiles(), tmpCase);
                Assertions.assertFalse(tmpSecondResult.hasNoteTile(), tmpCase);
                double tmpSecondBottom = tmpIsSecondExpanded ? TileGridLayoutTest.getMaximum(tmpSecondResult.y()) + 126.0
                        : tmpSecondResult.top() + TileGridLayoutTest.CAPTION_HEIGHT;
                Assertions.assertEquals(tmpSecondBottom, tmpResult.height(), tmpCase);
                Assertions.assertEquals(tmpSecondBottom, tmpSecondResult.height(), tmpCase);
                //the tiles of a section are below its caption and above the next section
                for (double tmpY : tmpFirstResult.y()) {
                    Assertions.assertTrue(tmpY >= tmpFirstTop + TileGridLayoutTest.CAPTION_HEIGHT && tmpY + 126.0 < tmpSecondResult.top(), tmpCase);
                }
                for (double tmpY : tmpSecondResult.y()) {
                    Assertions.assertTrue(tmpY >= tmpSecondResult.top() + TileGridLayoutTest.CAPTION_HEIGHT, tmpCase);
                }
                double[] tmpAllX = TileGridLayoutTest.concat(tmpFirstResult.x(), tmpSecondResult.x());
                double[] tmpAllY = TileGridLayoutTest.concat(tmpFirstResult.y(), tmpSecondResult.y());
                TileGridLayoutTest.assertNoOverlap(tmpAllX, tmpAllY);
                for (int k = 0; k < tmpAllX.length; k++) {
                    Assertions.assertTrue(tmpAllY[k] > tmpGraphHeight, tmpCase);
                    Assertions.assertTrue(tmpAllX[k] + 148.0 <= tmpResult.width() + 1.0e-9, tmpCase);
                }
                Assertions.assertTrue(tmpResult.width() >= tmpFirstResult.width(), tmpCase);
            }
        }
    }
    //
    /**
     * Tests that expanding the lower of two sections leaves the upper one unchanged and that expanding the upper one
     * moves the lower one down by the height of its tiles; the caption widths widen the area.
     */
    @Test
    void testToggleMovesOnlyLowerSections() {
        TileGridLayout.SectionsResult tmpCollapsed = TileGridLayout.layoutSections(0.0, 0.0, List.of(new TileGridLayout.Section(10, 50, false, 400.0),
                new TileGridLayout.Section(6, 50, false, 500.0)), TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        Assertions.assertEquals(0.0, tmpCollapsed.sections().get(0).top());
        Assertions.assertEquals(TileGridLayoutTest.CAPTION_HEIGHT + 16.0, tmpCollapsed.sections().get(1).top());
        Assertions.assertEquals(500.0, tmpCollapsed.width());
        Assertions.assertEquals(2 * TileGridLayoutTest.CAPTION_HEIGHT + 16.0, tmpCollapsed.height());
        TileGridLayout.SectionsResult tmpLowerExpanded = TileGridLayout.layoutSections(0.0, 0.0, List.of(new TileGridLayout.Section(10, 50, false, 400.0),
                new TileGridLayout.Section(6, 50, true, 500.0)), TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        Assertions.assertEquals(tmpCollapsed.sections().get(0), tmpLowerExpanded.sections().get(0));
        Assertions.assertEquals(tmpCollapsed.sections().get(1).top(), tmpLowerExpanded.sections().get(1).top());
        TileGridLayout.SectionsResult tmpUpperExpanded = TileGridLayout.layoutSections(0.0, 0.0, List.of(new TileGridLayout.Section(10, 50, true, 400.0),
                new TileGridLayout.Section(6, 50, false, 500.0)), TileGridLayoutTest.SPACING, TileGridLayoutTest.CAPTION_HEIGHT, 1.6);
        TileGridLayout.Result tmpUpper = tmpUpperExpanded.sections().get(0);
        //sqrt(10 * 1.6 * 142 / 164) = 3.7 gives 4 columns and 3 rows
        Assertions.assertEquals(TileGridLayoutTest.CAPTION_HEIGHT + 16.0 + 3 * 142.0 - 16.0, tmpUpper.height());
        Assertions.assertEquals(tmpUpper.height() + 44.0, tmpUpperExpanded.sections().get(1).top());
        Assertions.assertEquals(Math.max(500.0, 4 * 164.0 - 16.0), tmpUpperExpanded.width());
    }
    //
    /**
     * Lays out one expanded section below a graph.
     *
     * @param aGraphWidth width of the graph
     * @param aGraphHeight height of the graph
     * @param aNumberOfMolecules number of molecules of the section
     * @param aTileLimit largest number of tiles
     * @param aSpacing node size and gaps
     * @param aCaptionHeight height of the caption line
     * @param anAspectRatio aspect ratio of the area to fit
     * @return positions of the section
     */
    private static TileGridLayout.Result layoutOne(double aGraphWidth, double aGraphHeight, int aNumberOfMolecules, int aTileLimit,
                                                   LayeredTreeLayout.Spacing aSpacing, double aCaptionHeight, double anAspectRatio) {
        return TileGridLayout.layoutSections(aGraphWidth, aGraphHeight, List.of(new TileGridLayout.Section(aNumberOfMolecules, aTileLimit, true, 0.0)),
                aSpacing, aCaptionHeight, anAspectRatio).sections().get(0);
    }
    //
    /**
     * Returns the values of both arrays in one array.
     *
     * @param aFirst first values
     * @param aSecond second values
     * @return new array
     */
    private static double[] concat(double[] aFirst, double[] aSecond) {
        double[] tmpResult = Arrays.copyOf(aFirst, aFirst.length + aSecond.length);
        System.arraycopy(aSecond, 0, tmpResult, aFirst.length, aSecond.length);
        return tmpResult;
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
