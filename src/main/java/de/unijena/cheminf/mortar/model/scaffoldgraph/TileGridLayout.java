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

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Objects;

/**
 * Layout of sections below a laid out graph with one tile per molecule, e.g. for the molecules of the scaffold graph
 * without ring system, which have no scaffold, and those with more rings than a limit, which are left out, so that
 * neither is part of the tree or network. Every section has a caption line at the left edge; it is collapsed to this
 * line or expanded, with the tiles below the caption in a simple grid, row by row from the left. The sections are
 * stacked below the graph in the given order. The tiles have the size of the nodes of the graph and take no part in its
 * layout, whose positions stay unchanged. The grid of a section is as wide as the graph allows, but has at least as
 * many columns as a grid of its tiles alone that fits the given aspect ratio, so that it is not a narrow column below a
 * small graph. At most the given limit of tiles is placed per section; if there are more molecules, the last tile is
 * reserved for a note on the others. Independent of JavaFX, so that it can be tested.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class TileGridLayout {
    //<editor-fold desc="public record Result" defaultstate="collapsed">
    /**
     * Positions of one section, see {@link SectionsResult#sections()}. The arrays are copied when the result is created
     * and when they are returned.
     *
     * @param x left edge of every tile, the molecule tiles first, then the note tile if there is one
     * @param y upper edge of every tile
     * @param numberOfMoleculeTiles number of tiles that show a molecule; one tile more is the note on the others
     * @param top upper edge of the section, where the caption starts
     * @param width width of the graph and the sections up to this one together
     * @param height height of the graph and the sections up to this one together
     */
    public record Result(double[] x, double[] y, int numberOfMoleculeTiles, double top, double width, double height) {
        /**
         * Constructor, copies the arrays.
         *
         * @param x left edge of every tile
         * @param y upper edge of every tile
         * @param numberOfMoleculeTiles number of tiles that show a molecule
         * @param top upper edge of the section
         * @param width width of the graph and the sections up to this one together
         * @param height height of the graph and the sections up to this one together
         * @throws NullPointerException if an array is null
         */
        public Result {
            x = Objects.requireNonNull(x, "x is null").clone();
            y = Objects.requireNonNull(y, "y is null").clone();
        }
        //
        /**
         * Returns the left edge of every tile.
         *
         * @return new array of the left edges
         */
        @Override
        public double[] x() {
            return this.x.clone();
        }
        //
        /**
         * Returns the upper edge of every tile.
         *
         * @return new array of the upper edges
         */
        @Override
        public double[] y() {
            return this.y.clone();
        }
        //
        /**
         * Returns whether the last tile is the note on the molecules without tile.
         *
         * @return true if there is a note tile
         */
        public boolean hasNoteTile() {
            return this.x.length > this.numberOfMoleculeTiles;
        }
        //
        @Override
        public boolean equals(Object anObject) {
            return anObject instanceof Result tmpResult && Arrays.equals(this.x, tmpResult.x) && Arrays.equals(this.y, tmpResult.y)
                    && this.numberOfMoleculeTiles == tmpResult.numberOfMoleculeTiles && Double.compare(this.top, tmpResult.top) == 0
                    && Double.compare(this.width, tmpResult.width) == 0 && Double.compare(this.height, tmpResult.height) == 0;
        }
        //
        @Override
        public int hashCode() {
            return Objects.hash(Arrays.hashCode(this.x), Arrays.hashCode(this.y), this.numberOfMoleculeTiles, this.top, this.width, this.height);
        }
        //
        @Override
        public String toString() {
            return "Result[x=" + Arrays.toString(this.x) + ", y=" + Arrays.toString(this.y) + ", numberOfMoleculeTiles=" + this.numberOfMoleculeTiles
                    + ", top=" + this.top + ", width=" + this.width + ", height=" + this.height + "]";
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public record Section" defaultstate="collapsed">
    /**
     * One section of {@link #layoutSections}: a caption line and, if expanded, the tiles of its molecules below it.
     *
     * @param numberOfMolecules number of molecules of the section, at least 1
     * @param tileLimit largest number of tiles of the expanded section, including the note tile, at least 1
     * @param isExpanded true if the tiles are shown, false if only the caption line is
     * @param captionWidth width of the caption line, not negative
     */
    public record Section(int numberOfMolecules, int tileLimit, boolean isExpanded, double captionWidth) {
        /**
         * Constructor, checks the values.
         *
         * @param numberOfMolecules number of molecules of the section
         * @param tileLimit largest number of tiles of the expanded section
         * @param isExpanded true if the tiles are shown
         * @param captionWidth width of the caption line
         * @throws IllegalArgumentException if the number of molecules or the tile limit is smaller than 1 or the caption
         *                                  width is negative or not finite
         */
        public Section {
            if (numberOfMolecules < 1 || tileLimit < 1 || !(captionWidth >= 0.0) || Double.isInfinite(captionWidth)) {
                throw new IllegalArgumentException("A section needs at least one molecule, a tile limit of at least 1 and a caption width that is not negative.");
            }
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public record SectionsResult" defaultstate="collapsed">
    /**
     * Positions of the sections below a graph, see {@link #layoutSections}.
     *
     * @param sections positions of every section in the given order: {@link Result#top()} is the upper edge of its
     *                 caption, the tiles are those of an expanded section (none for a collapsed one), and width and height
     *                 are those of the graph and the sections up to this one together
     * @param top upper edge of the first section, below the graph and a gap; 0 without graph, the height of the graph
     *            without section
     * @param width width of the graph and all sections together
     * @param height height of the graph and all sections together
     */
    public record SectionsResult(List<Result> sections, double top, double width, double height) {
        /**
         * Constructor, copies the list.
         *
         * @param sections positions of every section
         * @param top upper edge of the first section
         * @param width width of the graph and all sections together
         * @param height height of the graph and all sections together
         * @throws NullPointerException if the list is null
         */
        public SectionsResult {
            sections = List.copyOf(Objects.requireNonNull(sections, "sections is null"));
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="private constructor" defaultstate="collapsed">
    /**
     * Private parameter-less constructor.
     * Introduced because javadoc build complained about classes without declared default constructor.
     */
    private TileGridLayout() {
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Lays out the given sections below a graph of the given size, see the class description, one below the other in
     * the given order: the first starts the row gap of the spacing below the graph (at 0 without graph), every section
     * with its caption line. An expanded section has its tiles below the caption: they start the gap of the spacing below
     * it and keep this gap between each other horizontally and vertically; the columns of every section are determined
     * independently of the others, from the width of the graph and the aspect ratio. A collapsed section has only its
     * caption. A section follows a collapsed one at the gap of the spacing, an expanded one at its layer gap, so that the
     * tiles of an expanded section are told apart from the next caption. The positions of the graph are not changed;
     * collapsing or expanding a section moves only the sections below it.
     *
     * @param aGraphWidth width of the laid out graph, 0 without graph
     * @param aGraphHeight height of the laid out graph, 0 without graph
     * @param aSections sections in the order from top to bottom, may be empty
     * @param aSpacing node size (the size of a tile) and gaps of the graph
     * @param aCaptionHeight height of a caption line
     * @param anAspectRatio width divided by height of the area to fit, e.g. of the window; positive
     * @return positions of the sections; without section, none and the size of the graph
     * @throws NullPointerException if the sections, one of them or the spacing is null
     * @throws IllegalArgumentException if a size is negative or the aspect ratio is not positive
     */
    public static SectionsResult layoutSections(double aGraphWidth, double aGraphHeight, List<Section> aSections, LayeredTreeLayout.Spacing aSpacing,
                                                double aCaptionHeight, double anAspectRatio) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aSections, "aSections is null");
        Objects.requireNonNull(aSpacing, "aSpacing is null");
        if (aGraphWidth < 0.0 || aGraphHeight < 0.0 || aCaptionHeight < 0.0) {
            throw new IllegalArgumentException("Sizes must not be negative.");
        }
        if (!(anAspectRatio > 0.0) || Double.isInfinite(anAspectRatio)) {
            throw new IllegalArgumentException("The aspect ratio must be positive: " + anAspectRatio);
        }
        if (aSections.isEmpty()) {
            return new SectionsResult(List.of(), aGraphHeight, aGraphWidth, aGraphHeight);
        }
        double tmpFirstTop = aGraphHeight > 0.0 ? aGraphHeight + aSpacing.rowGap() : 0.0;
        double tmpTop = tmpFirstTop;
        double tmpWidth = aGraphWidth;
        double tmpHeight = aGraphHeight;
        List<Result> tmpResults = new ArrayList<>(aSections.size());
        for (Section tmpSection : aSections) {
            Objects.requireNonNull(tmpSection, "a section is null");
            Result tmpGrid;
            if (tmpSection.isExpanded()) {
                tmpGrid = TileGridLayout.layoutGrid(tmpTop, aGraphWidth, tmpSection.numberOfMolecules(), tmpSection.tileLimit(), aSpacing,
                        aCaptionHeight, anAspectRatio);
            } else {
                tmpGrid = new Result(new double[0], new double[0], 0, tmpTop, aGraphWidth, tmpTop + aCaptionHeight);
            }
            tmpWidth = Math.max(tmpWidth, Math.max(tmpGrid.width(), tmpSection.captionWidth()));
            tmpHeight = tmpGrid.height();
            tmpResults.add(new Result(tmpGrid.x(), tmpGrid.y(), tmpGrid.numberOfMoleculeTiles(), tmpTop, tmpWidth, tmpHeight));
            tmpTop = tmpHeight + (tmpSection.isExpanded() ? aSpacing.layerGap() : aSpacing.gap());
        }
        return new SectionsResult(tmpResults, tmpFirstTop, tmpWidth, tmpHeight);
    }
    //
    /**
     * Returns the number of tiles that show a molecule: all molecules if they are not more than the tile limit,
     * otherwise one fewer than the limit, since the last tile is the note on the others.
     *
     * @param aNumberOfMolecules number of molecules of the section, not negative
     * @param aTileLimit largest number of tiles, at least 1
     * @return number of molecule tiles
     */
    public static int getNumberOfMoleculeTiles(int aNumberOfMolecules, int aTileLimit) {
        return aNumberOfMolecules <= aTileLimit ? aNumberOfMolecules : aTileLimit - 1;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Lays out one area with its caption at the given upper edge: the tiles start the gap of the spacing below the
     * caption and keep this gap between each other horizontally and vertically; the grid is as wide as the graph, but has
     * at least as many columns as a grid of the tiles alone that fits the aspect ratio.
     *
     * @param aTop upper edge of the area, where the caption starts
     * @param aGraphWidth width of the laid out graph, 0 without graph
     * @param aNumberOfMolecules number of molecules of the area, at least 1
     * @param aTileLimit largest number of tiles, including the note tile, at least 1
     * @param aSpacing node size (the size of a tile) and gaps of the graph
     * @param aCaptionHeight height of the caption line
     * @param anAspectRatio width divided by height of the area to fit
     * @return positions of the tiles, the width of the graph and the area together and the lower edge of the area as height
     */
    private static Result layoutGrid(double aTop, double aGraphWidth, int aNumberOfMolecules, int aTileLimit, LayeredTreeLayout.Spacing aSpacing,
                                     double aCaptionHeight, double anAspectRatio) {
        int tmpNumberOfTiles = Math.min(aNumberOfMolecules, aTileLimit);
        int tmpNumberOfMoleculeTiles = TileGridLayout.getNumberOfMoleculeTiles(aNumberOfMolecules, aTileLimit);
        double tmpColumnStep = aSpacing.nodeWidth() + aSpacing.gap();
        double tmpRowStep = aSpacing.nodeHeight() + aSpacing.gap();
        int tmpColumnsOfGraph = (int) Math.floor((aGraphWidth + aSpacing.gap()) / tmpColumnStep);
        int tmpColumnsOfAspectRatio = (int) Math.ceil(Math.sqrt(tmpNumberOfTiles * anAspectRatio * tmpRowStep / tmpColumnStep));
        int tmpColumns = Math.clamp(Math.max(tmpColumnsOfGraph, tmpColumnsOfAspectRatio), 1, tmpNumberOfTiles);
        int tmpRows = (tmpNumberOfTiles + tmpColumns - 1) / tmpColumns;
        double tmpTilesTop = aTop + aCaptionHeight + aSpacing.gap();
        double[] tmpX = new double[tmpNumberOfTiles];
        double[] tmpY = new double[tmpNumberOfTiles];
        for (int k = 0; k < tmpNumberOfTiles; k++) {
            tmpX[k] = (k % tmpColumns) * tmpColumnStep;
            tmpY[k] = tmpTilesTop + (double) (k / tmpColumns) * tmpRowStep;
        }
        double tmpWidth = Math.max(aGraphWidth, tmpColumns * tmpColumnStep - aSpacing.gap());
        double tmpHeight = tmpTilesTop + tmpRows * tmpRowStep - aSpacing.gap();
        return new Result(tmpX, tmpY, tmpNumberOfMoleculeTiles, aTop, tmpWidth, tmpHeight);
    }
    //</editor-fold>
}
