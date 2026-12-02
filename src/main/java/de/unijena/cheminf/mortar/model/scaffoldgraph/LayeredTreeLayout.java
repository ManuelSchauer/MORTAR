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
 * Tidy layered layout of a forest with nodes of equal size, after Reingold and Tilford (1981): the roots in the top
 * layer, every node one layer below its parent, children in their given order from left to right. Every subtree is laid
 * out on its own; neighbouring subtrees are moved together until their outlines (the leftmost and rightmost node of
 * every layer) keep the given gap, so that a narrow subtree may reach under a wide neighbour; a parent is centred above
 * its first and last child. The trees of the forest are placed entirely side by side with a larger gap. Nodes of one
 * layer never overlap, and the result depends only on the parents and the order of the nodes. Independent of the
 * kind of graph and of JavaFX, so that it can be tested and reused.
 * <p>
 * A forest of many small trees is wide and flat; {@link #layoutInRows} therefore distributes the trees, in their order,
 * over rows so that the whole layout fits a given aspect ratio (e.g. of the window) at the largest scale.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class LayeredTreeLayout {
    //<editor-fold desc="public record Result" defaultstate="collapsed">
    /**
     * Positions of the laid out nodes. The arrays are copied when the result is created and when they are returned.
     *
     * @param x left edge of every node, the leftmost node at 0
     * @param y upper edge of every node, the roots at 0
     * @param width width of the whole layout
     * @param height height of the whole layout
     */
    public record Result(double[] x, double[] y, double width, double height) {
        /**
         * Constructor, copies the arrays.
         *
         * @param x left edge of every node
         * @param y upper edge of every node
         * @param width width of the whole layout
         * @param height height of the whole layout
         * @throws NullPointerException if an array is null
         */
        public Result {
            x = Objects.requireNonNull(x, "x is null").clone();
            y = Objects.requireNonNull(y, "y is null").clone();
        }
        //
        /**
         * Returns the left edge of every node.
         *
         * @return new array of the left edges
         */
        @Override
        public double[] x() {
            return this.x.clone();
        }
        //
        /**
         * Returns the upper edge of every node.
         *
         * @return new array of the upper edges
         */
        @Override
        public double[] y() {
            return this.y.clone();
        }
        //
        @Override
        public boolean equals(Object anObject) {
            return anObject instanceof Result tmpResult && Arrays.equals(this.x, tmpResult.x) && Arrays.equals(this.y, tmpResult.y)
                    && Double.compare(this.width, tmpResult.width) == 0 && Double.compare(this.height, tmpResult.height) == 0;
        }
        //
        @Override
        public int hashCode() {
            return Objects.hash(Arrays.hashCode(this.x), Arrays.hashCode(this.y), this.width, this.height);
        }
        //
        @Override
        public String toString() {
            return "Result[x=" + Arrays.toString(this.x) + ", y=" + Arrays.toString(this.y) + ", width=" + this.width + ", height=" + this.height + "]";
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public record Spacing" defaultstate="collapsed">
    /**
     * Size of the nodes and the gaps of a layout.
     *
     * @param nodeWidth width of every node
     * @param nodeHeight height of every node
     * @param gap horizontal gap between neighbouring nodes of one tree or of one layer of a network
     * @param groupGap horizontal gap between neighbouring trees or network components of a row
     * @param layerGap vertical gap between the layers
     * @param rowGap vertical gap between the rows of trees or network components
     */
    public record Spacing(double nodeWidth, double nodeHeight, double gap, double groupGap, double layerGap, double rowGap) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static final class Outline" defaultstate="collapsed">
    /**
     * Outline of a laid out subtree: the left edge of its leftmost and the right edge of its rightmost node in every
     * layer, relative to the centre of the root of the subtree; index 0 is the layer of the root. The arrays are used
     * directly, not copied.
     */
    private static final class Outline {
        /**
         * Left edge per layer.
         */
        private final double[] left;
        /**
         * Right edge per layer.
         */
        private final double[] right;
        //
        /**
         * Constructor.
         *
         * @param aLeft left edge per layer
         * @param aRight right edge per layer
         */
        private Outline(double[] aLeft, double[] aRight) {
            this.left = aLeft;
            this.right = aRight;
        }
        //
        /**
         * Returns the left edge per layer.
         *
         * @return left edges, not copied
         */
        private double[] left() {
            return this.left;
        }
        //
        /**
         * Returns the right edge per layer.
         *
         * @return right edges, not copied
         */
        private double[] right() {
            return this.right;
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="private constructor" defaultstate="collapsed">
    /**
     * Private parameter-less constructor.
     * Introduced because javadoc build complained about classes without declared default constructor.
     */
    private LayeredTreeLayout() {
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Lays out the forest given by the parent of every node; the children of a node and the roots are placed in the
     * order of their indices from left to right.
     *
     * @param aParentIndices parent index of every node, -1 for a root
     * @param aNodeWidth width of every node
     * @param aNodeHeight height of every node
     * @param aGap horizontal gap between neighbouring nodes of one tree
     * @param aTreeGap horizontal gap between neighbouring trees of the forest
     * @param aLayerGap vertical gap between the layers
     * @return positions of the nodes
     * @throws NullPointerException if the parent indices are null
     * @throws IllegalArgumentException if a parent index is out of range or the parents form a cycle
     */
    public static Result layout(int[] aParentIndices, double aNodeWidth, double aNodeHeight, double aGap, double aTreeGap, double aLayerGap)
            throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aParentIndices, "aParentIndices is null");
        int tmpNumberOfNodes = aParentIndices.length;
        List<List<Integer>> tmpChildrenList = new ArrayList<>(tmpNumberOfNodes);
        for (int i = 0; i < tmpNumberOfNodes; i++) {
            tmpChildrenList.add(new ArrayList<>());
        }
        List<Integer> tmpRootList = new ArrayList<>();
        for (int i = 0; i < tmpNumberOfNodes; i++) {
            int tmpParent = aParentIndices[i];
            if (tmpParent < -1 || tmpParent >= tmpNumberOfNodes || tmpParent == i) {
                throw new IllegalArgumentException("Parent index of node " + i + " is out of range: " + tmpParent);
            }
            if (tmpParent < 0) {
                tmpRootList.add(i);
            } else {
                tmpChildrenList.get(tmpParent).add(i);
            }
        }
        //breadth-first order from the roots, so that every parent comes before its children
        int[] tmpOrder = new int[tmpNumberOfNodes];
        int[] tmpDepths = new int[tmpNumberOfNodes];
        int tmpCount = 0;
        for (int tmpRoot : tmpRootList) {
            tmpOrder[tmpCount++] = tmpRoot;
        }
        for (int k = 0; k < tmpCount; k++) {
            for (int tmpChild : tmpChildrenList.get(tmpOrder[k])) {
                tmpDepths[tmpChild] = tmpDepths[tmpOrder[k]] + 1;
                tmpOrder[tmpCount++] = tmpChild;
            }
        }
        if (tmpCount != tmpNumberOfNodes) {
            throw new IllegalArgumentException("The parents form a cycle.");
        }
        //subtrees from the bottom up: offset of every node relative to the centre of its parent
        double[] tmpOffsets = new double[tmpNumberOfNodes];
        Outline[] tmpOutlines = new Outline[tmpNumberOfNodes];
        double tmpHalfWidth = aNodeWidth / 2.0;
        for (int k = tmpNumberOfNodes - 1; k >= 0; k--) {
            int tmpNode = tmpOrder[k];
            List<Integer> tmpChildren = tmpChildrenList.get(tmpNode);
            if (tmpChildren.isEmpty()) {
                tmpOutlines[tmpNode] = new Outline(new double[] {-tmpHalfWidth}, new double[] {tmpHalfWidth});
                continue;
            }
            Outline tmpMerged = LayeredTreeLayout.placeSideBySide(tmpChildren, tmpOutlines, tmpOffsets, aGap, false);
            double[] tmpLeft = new double[tmpMerged.left().length + 1];
            double[] tmpRight = new double[tmpLeft.length];
            tmpLeft[0] = -tmpHalfWidth;
            tmpRight[0] = tmpHalfWidth;
            System.arraycopy(tmpMerged.left(), 0, tmpLeft, 1, tmpMerged.left().length);
            System.arraycopy(tmpMerged.right(), 0, tmpRight, 1, tmpMerged.right().length);
            tmpOutlines[tmpNode] = new Outline(tmpLeft, tmpRight);
            for (int tmpChild : tmpChildren) {
                tmpOutlines[tmpChild] = null;
            }
        }
        Outline tmpForest = tmpRootList.isEmpty() ? new Outline(new double[0], new double[0])
                : LayeredTreeLayout.placeSideBySide(tmpRootList, tmpOutlines, tmpOffsets, aTreeGap, true);
        //absolute centres from the top down, then shifted so that the leftmost node starts at 0
        double[] tmpCentres = new double[tmpNumberOfNodes];
        for (int k = 0; k < tmpNumberOfNodes; k++) {
            int tmpNode = tmpOrder[k];
            tmpCentres[tmpNode] = (aParentIndices[tmpNode] < 0 ? 0.0 : tmpCentres[aParentIndices[tmpNode]]) + tmpOffsets[tmpNode];
        }
        double tmpMinimumLeft = 0.0;
        double tmpMaximumRight = 0.0;
        for (int d = 0; d < tmpForest.left().length; d++) {
            tmpMinimumLeft = d == 0 ? tmpForest.left()[d] : Math.min(tmpMinimumLeft, tmpForest.left()[d]);
            tmpMaximumRight = d == 0 ? tmpForest.right()[d] : Math.max(tmpMaximumRight, tmpForest.right()[d]);
        }
        double[] tmpX = new double[tmpNumberOfNodes];
        double[] tmpY = new double[tmpNumberOfNodes];
        int tmpMaximumDepth = -1;
        for (int i = 0; i < tmpNumberOfNodes; i++) {
            tmpX[i] = tmpCentres[i] - tmpHalfWidth - tmpMinimumLeft;
            tmpY[i] = tmpDepths[i] * (aNodeHeight + aLayerGap);
            tmpMaximumDepth = Math.max(tmpMaximumDepth, tmpDepths[i]);
        }
        double tmpHeight = tmpMaximumDepth < 0 ? 0.0 : (tmpMaximumDepth + 1) * aNodeHeight + tmpMaximumDepth * aLayerGap;
        return new Result(tmpX, tmpY, tmpMaximumRight - tmpMinimumLeft, tmpHeight);
    }
    //
    /**
     * Lays out the forest like {@link #layout}, but distributes its trees in their order over rows from the top down,
     * each row left-aligned with its roots in the top layer of the row, so that the whole layout fits into an area of the
     * given aspect ratio at the largest scale (with as few rows as possible for the same scale). A row is filled up to a
     * largest width; the widths tried are those of the first k trees and the k-th parts of the single row. Every tree
     * keeps its shape; the rows keep the given gap.
     *
     * @param aParentIndices parent index of every node, -1 for a root
     * @param aSpacing node size and gaps; the group gap is the gap between neighbouring trees of a row, the layer gap the
     *                 one between the layers of a row
     * @param anAspectRatio width divided by height of the area to fit, e.g. of the window; positive
     * @return positions of the nodes
     * @throws NullPointerException if the parent indices or the spacing are null
     * @throws IllegalArgumentException if a parent index is out of range, the parents form a cycle or the aspect ratio is
     *                                  not positive
     */
    public static Result layoutInRows(int[] aParentIndices, Spacing aSpacing, double anAspectRatio)
            throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aSpacing, "aSpacing is null");
        if (!(anAspectRatio > 0.0) || Double.isInfinite(anAspectRatio)) {
            throw new IllegalArgumentException("The aspect ratio must be positive: " + anAspectRatio);
        }
        double tmpNodeWidth = aSpacing.nodeWidth();
        double tmpNodeHeight = aSpacing.nodeHeight();
        double tmpTreeGap = aSpacing.groupGap();
        double tmpRowGap = aSpacing.rowGap();
        Result tmpSingleRow = LayeredTreeLayout.layout(aParentIndices, tmpNodeWidth, tmpNodeHeight, aSpacing.gap(), tmpTreeGap, aSpacing.layerGap());
        double[] tmpSingleRowX = tmpSingleRow.x;
        double[] tmpSingleRowY = tmpSingleRow.y;
        int tmpNumberOfNodes = aParentIndices.length;
        //tree of every node, numbered by the order of the roots, which is their order from left to right
        int[] tmpTreeOfNode = new int[tmpNumberOfNodes];
        List<Integer> tmpRootList = new ArrayList<>();
        for (int i = 0; i < tmpNumberOfNodes; i++) {
            if (aParentIndices[i] < 0) {
                tmpTreeOfNode[i] = tmpRootList.size();
                tmpRootList.add(i);
            } else {
                tmpTreeOfNode[i] = -1;
            }
        }
        for (int i = 0; i < tmpNumberOfNodes; i++) {
            int tmpNode = i;
            while (tmpTreeOfNode[tmpNode] < 0) {
                tmpNode = aParentIndices[tmpNode];
            }
            tmpTreeOfNode[i] = tmpTreeOfNode[tmpNode];
        }
        int tmpNumberOfTrees = tmpRootList.size();
        if (tmpNumberOfTrees < 2) {
            return tmpSingleRow;
        }
        double[] tmpLeft = new double[tmpNumberOfTrees];
        double[] tmpRight = new double[tmpNumberOfTrees];
        double[] tmpBottom = new double[tmpNumberOfTrees];
        Arrays.fill(tmpLeft, Double.POSITIVE_INFINITY);
        Arrays.fill(tmpRight, Double.NEGATIVE_INFINITY);
        for (int i = 0; i < tmpNumberOfNodes; i++) {
            int tmpTree = tmpTreeOfNode[i];
            tmpLeft[tmpTree] = Math.min(tmpLeft[tmpTree], tmpSingleRowX[i]);
            tmpRight[tmpTree] = Math.max(tmpRight[tmpTree], tmpSingleRowX[i] + tmpNodeWidth);
            tmpBottom[tmpTree] = Math.max(tmpBottom[tmpTree], tmpSingleRowY[i] + tmpNodeHeight);
        }
        int[] tmpBestRows = LayeredTreeLayout.chooseRows(tmpLeft, tmpRight, tmpBottom, tmpSingleRow.width(), tmpTreeGap, tmpRowGap, anAspectRatio);
        //positions: every tree moved to its place in its row
        int tmpNumberOfRows = tmpBestRows[tmpNumberOfTrees - 1] + 1;
        double[] tmpRowTop = new double[tmpNumberOfRows];
        double[] tmpRowHeight = new double[tmpNumberOfRows];
        for (int t = 0; t < tmpNumberOfTrees; t++) {
            tmpRowHeight[tmpBestRows[t]] = Math.max(tmpRowHeight[tmpBestRows[t]], tmpBottom[t]);
        }
        for (int r = 1; r < tmpNumberOfRows; r++) {
            tmpRowTop[r] = tmpRowTop[r - 1] + tmpRowHeight[r - 1] + tmpRowGap;
        }
        double[] tmpTreeShift = new double[tmpNumberOfTrees];
        double tmpRowEnd = 0.0;
        double tmpWidth = 0.0;
        for (int t = 0; t < tmpNumberOfTrees; t++) {
            boolean tmpIsFirstOfRow = t == 0 || tmpBestRows[t] != tmpBestRows[t - 1];
            double tmpStart = tmpIsFirstOfRow ? 0.0 : tmpRowEnd + tmpTreeGap;
            tmpTreeShift[t] = tmpStart - tmpLeft[t];
            tmpRowEnd = tmpStart + tmpRight[t] - tmpLeft[t];
            tmpWidth = Math.max(tmpWidth, tmpRowEnd);
        }
        double[] tmpX = new double[tmpNumberOfNodes];
        double[] tmpY = new double[tmpNumberOfNodes];
        for (int i = 0; i < tmpNumberOfNodes; i++) {
            int tmpTree = tmpTreeOfNode[i];
            tmpX[i] = tmpSingleRowX[i] + tmpTreeShift[tmpTree];
            tmpY[i] = tmpSingleRowY[i] + tmpRowTop[tmpBestRows[tmpTree]];
        }
        return new Result(tmpX, tmpY, tmpWidth, tmpRowTop[tmpNumberOfRows - 1] + tmpRowHeight[tmpNumberOfRows - 1]);
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private static methods" defaultstate="collapsed">
    /**
     * Distributes parts of a layout (trees, or the components of a network, see {@link LayeredNetworkLayout}) in their
     * order over rows, so that the whole layout fits into an area of the given aspect ratio at the largest scale (with as
     * few rows as possible for the same scale): the best of the largest row widths that the first k parts or a k-th of
     * the single row give, from all parts in one row down to one part per row.
     *
     * @param aLeft left edge of every part
     * @param aRight right edge of every part
     * @param aBottom lower edge of every part, its top at 0
     * @param aSingleRowWidth width of all parts in one row
     * @param aGap horizontal gap between neighbouring parts of a row
     * @param aRowGap vertical gap between the rows
     * @param anAspectRatio width divided by height of the area to fit; positive
     * @return row of every part, starting with 0
     */
    static int[] chooseRows(double[] aLeft, double[] aRight, double[] aBottom, double aSingleRowWidth, double aGap, double aRowGap,
                            double anAspectRatio) {
        int tmpNumberOfParts = aLeft.length;
        int[] tmpBestRows = null;
        double tmpBestScale = Double.NEGATIVE_INFINITY;
        double tmpWidestPart = 0.0;
        for (int t = 0; t < tmpNumberOfParts; t++) {
            tmpWidestPart = Math.max(tmpWidestPart, aRight[t] - aLeft[t]);
        }
        double[] tmpCandidates = new double[2 * tmpNumberOfParts];
        double tmpPrefixWidth = -aGap;
        for (int k = 1; k <= tmpNumberOfParts; k++) {
            tmpPrefixWidth += aGap + aRight[k - 1] - aLeft[k - 1];
            tmpCandidates[2 * k - 2] = tmpPrefixWidth;
            tmpCandidates[2 * k - 1] = aSingleRowWidth / k;
        }
        Arrays.sort(tmpCandidates);
        for (int c = tmpCandidates.length - 1; c >= 0; c--) {
            double tmpMaximumRowWidth = Math.max(tmpWidestPart, tmpCandidates[c]);
            int[] tmpRows = LayeredTreeLayout.wrapTrees(aLeft, aRight, aGap, tmpMaximumRowWidth);
            double[] tmpSize = LayeredTreeLayout.getSizeOfRows(tmpRows, aLeft, aRight, aBottom, aGap, aRowGap);
            //proportional to the scale at which a layout of this size fits into an area of the aspect ratio
            double tmpScale = Math.min(anAspectRatio / tmpSize[0], 1.0 / tmpSize[1]);
            if (tmpScale > tmpBestScale * (1.0 + 1.0e-9)) {
                tmpBestScale = tmpScale;
                tmpBestRows = tmpRows;
            }
        }
        return tmpBestRows;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Distributes trees in their order over rows: a tree starts a new row if the current row would otherwise get wider
     * than the given width; a row holds at least one tree.
     *
     * @param aLeft left edge of every tree
     * @param aRight right edge of every tree
     * @param aTreeGap gap between neighbouring trees of a row
     * @param aMaximumRowWidth largest width of a row
     * @return row of every tree, starting with 0
     */
    private static int[] wrapTrees(double[] aLeft, double[] aRight, double aTreeGap, double aMaximumRowWidth) {
        int[] tmpRows = new int[aLeft.length];
        int tmpRow = 0;
        double tmpRowWidth = 0.0;
        for (int t = 0; t < aLeft.length; t++) {
            double tmpTreeWidth = aRight[t] - aLeft[t];
            if (t > 0 && tmpRowWidth + aTreeGap + tmpTreeWidth > aMaximumRowWidth + 1.0e-9) {
                tmpRow++;
                tmpRowWidth = tmpTreeWidth;
            } else {
                tmpRowWidth = t == 0 ? tmpTreeWidth : tmpRowWidth + aTreeGap + tmpTreeWidth;
            }
            tmpRows[t] = tmpRow;
        }
        return tmpRows;
    }
    //
    /**
     * Returns the width and height of the layout of trees distributed over rows.
     *
     * @param aRows row of every tree
     * @param aLeft left edge of every tree
     * @param aRight right edge of every tree
     * @param aBottom lower edge of every tree, its top at 0
     * @param aTreeGap gap between neighbouring trees of a row
     * @param aRowGap gap between the rows
     * @return width and height
     */
    private static double[] getSizeOfRows(int[] aRows, double[] aLeft, double[] aRight, double[] aBottom, double aTreeGap, double aRowGap) {
        double tmpWidth = 0.0;
        double tmpHeight = 0.0;
        double tmpRowWidth = 0.0;
        double tmpRowHeight = 0.0;
        for (int t = 0; t < aRows.length; t++) {
            if (t > 0 && aRows[t] != aRows[t - 1]) {
                tmpWidth = Math.max(tmpWidth, tmpRowWidth);
                tmpHeight += tmpRowHeight + aRowGap;
                tmpRowWidth = 0.0;
                tmpRowHeight = 0.0;
            }
            tmpRowWidth += (tmpRowWidth > 0.0 ? aTreeGap : 0.0) + aRight[t] - aLeft[t];
            tmpRowHeight = Math.max(tmpRowHeight, aBottom[t]);
        }
        return new double[] {Math.max(tmpWidth, tmpRowWidth), tmpHeight + tmpRowHeight};
    }
    //
    /**
     * Places the given laid out subtrees side by side from left to right, each as close to the ones before as their
     * outlines allow with the given gap, or entirely right of them, and centres them: the middle between the first and
     * the last root is 0. The offsets of the roots of the subtrees are set accordingly.
     *
     * @param aSubtreeRoots roots of the subtrees in their order, not empty
     * @param anOutlines outline of every laid out subtree by its root
     * @param anOffsets offsets of the nodes; the entries of the given roots are set
     * @param aGap gap between the subtrees in every layer
     * @param anIsSeparated true: every subtree lies entirely right of the ones before (the trees of the forest); false: it
     *                      only keeps the gap in every layer both have
     * @return outline of the placed subtrees relative to their centre, index 0 is the layer of their roots
     */
    private static Outline placeSideBySide(List<Integer> aSubtreeRoots, Outline[] anOutlines, double[] anOffsets, double aGap,
                                           boolean anIsSeparated) {
        Outline tmpFirst = anOutlines[aSubtreeRoots.getFirst()];
        double[] tmpLeft = tmpFirst.left().clone();
        double[] tmpRight = tmpFirst.right().clone();
        double[] tmpPositions = new double[aSubtreeRoots.size()];
        for (int c = 1; c < aSubtreeRoots.size(); c++) {
            Outline tmpNext = anOutlines[aSubtreeRoots.get(c)];
            double tmpShift = Double.NEGATIVE_INFINITY;
            if (anIsSeparated) {
                double tmpRightmost = Arrays.stream(tmpRight).max().orElseThrow();
                double tmpLeftmost = Arrays.stream(tmpNext.left()).min().orElseThrow();
                tmpShift = tmpRightmost - tmpLeftmost + aGap;
            } else {
                int tmpCommon = Math.min(tmpRight.length, tmpNext.left().length);
                for (int d = 0; d < tmpCommon; d++) {
                    tmpShift = Math.max(tmpShift, tmpRight[d] - tmpNext.left()[d] + aGap);
                }
            }
            tmpPositions[c] = tmpShift;
            int tmpLength = Math.max(tmpRight.length, tmpNext.right().length);
            double[] tmpNewLeft = new double[tmpLength];
            double[] tmpNewRight = new double[tmpLength];
            for (int d = 0; d < tmpLength; d++) {
                tmpNewLeft[d] = d < tmpLeft.length ? tmpLeft[d] : tmpNext.left()[d] + tmpShift;
                //the new subtree lies right of the ones before in every common layer
                tmpNewRight[d] = d < tmpNext.right().length ? tmpNext.right()[d] + tmpShift : tmpRight[d];
            }
            tmpLeft = tmpNewLeft;
            tmpRight = tmpNewRight;
        }
        double tmpCentre = (tmpPositions[0] + tmpPositions[tmpPositions.length - 1]) / 2.0;
        for (int c = 0; c < aSubtreeRoots.size(); c++) {
            anOffsets[aSubtreeRoots.get(c)] = tmpPositions[c] - tmpCentre;
        }
        for (int d = 0; d < tmpLeft.length; d++) {
            tmpLeft[d] -= tmpCentre;
            tmpRight[d] -= tmpCentre;
        }
        return new Outline(tmpLeft, tmpRight);
    }
    //</editor-fold>
}
