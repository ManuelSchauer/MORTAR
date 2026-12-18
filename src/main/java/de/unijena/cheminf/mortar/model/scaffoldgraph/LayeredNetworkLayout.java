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
import java.util.Comparator;
import java.util.List;
import java.util.Objects;
import java.util.TreeSet;

/**
 * Layered layout of a directed acyclic graph with nodes of equal size and several parents per node, e.g. of a scaffold
 * network (see {@link ScaffoldNetwork}), in the manner of Sugiyama et al. (1981): every node lies in its given layer, the
 * layer 0 at the top, and every parent in a layer above its child.
 * <ol>
 *     <li>The connected components are laid out on their own, each with its layers that contain nodes, without empty
 *     layers between them.</li>
 *     <li>Within a component, the order of the nodes of every layer starts with the order of their indices and is
 *     improved by alternating sweeps: downwards, every layer is sorted by the barycentre (mean position) of the parents
 *     of its nodes, upwards by that of their children; a node without such neighbours keeps its position. The order with
 *     the fewest edge crossings between neighbouring layers is kept.</li>
 *     <li>The nodes of a layer are then placed in this order with at least the given gap, each as close to the mean
 *     position of its parents (downwards) or children (upwards) as the order allows (least squares under the order
 *     constraint, by pool-adjacent-violators), in a few alternating rounds; so nodes of one layer never overlap.</li>
 *     <li>The components are distributed in their order over rows, like the trees of {@link LayeredTreeLayout#layoutInRows},
 *     so that the whole layout fits a given aspect ratio at the largest scale.</li>
 * </ol>
 * The result depends only on the layers, the parents and the order of the nodes. Independent of JavaFX, so that it can be
 * tested.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class LayeredNetworkLayout {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Number of pairs of a downward and an upward barycentre sweep.
     */
    private static final int NUMBER_OF_SWEEPS = 12;
    /**
     * Number of pairs of a downward and an upward placement round.
     */
    private static final int NUMBER_OF_PLACEMENT_ROUNDS = 8;
    //</editor-fold>
    //
    //<editor-fold desc="private constructor" defaultstate="collapsed">
    /**
     * Private parameter-less constructor.
     * Introduced because javadoc build complained about classes without declared default constructor.
     */
    private LayeredNetworkLayout() {
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Lays out the graph given by the layer and the parents of every node, see the class description.
     *
     * @param aLayers layer of every node, 0 at the top
     * @param aParentIndices parent indices of every node; every parent must lie in a smaller layer
     * @param aSpacing node size and gaps; the gap is the one between neighbouring nodes of one layer, the group gap the
     *                 one between neighbouring components of a row
     * @param anAspectRatio width divided by height of the area to fit, e.g. of the window; positive
     * @return positions of the nodes: left and upper edge of every node, the whole layout starting at 0
     * @throws NullPointerException if an array or the spacing is null
     * @throws IllegalArgumentException if the arrays differ in length, a parent index is out of range, a parent does not
     *                                  lie in a smaller layer or the aspect ratio is not positive
     */
    public static LayeredTreeLayout.Result layout(int[] aLayers, int[][] aParentIndices, LayeredTreeLayout.Spacing aSpacing, double anAspectRatio)
            throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aLayers, "aLayers is null");
        Objects.requireNonNull(aParentIndices, "aParentIndices is null");
        Objects.requireNonNull(aSpacing, "aSpacing is null");
        double tmpComponentGap = aSpacing.groupGap();
        double tmpRowGap = aSpacing.rowGap();
        if (!(anAspectRatio > 0.0) || Double.isInfinite(anAspectRatio)) {
            throw new IllegalArgumentException("The aspect ratio must be positive: " + anAspectRatio);
        }
        int tmpNumberOfNodes = aLayers.length;
        if (aParentIndices.length != tmpNumberOfNodes) {
            throw new IllegalArgumentException("Every node needs its layer and its parents.");
        }
        List<List<Integer>> tmpChildrenList = new ArrayList<>(tmpNumberOfNodes);
        for (int i = 0; i < tmpNumberOfNodes; i++) {
            tmpChildrenList.add(new ArrayList<>());
        }
        int[] tmpComponentRoot = new int[tmpNumberOfNodes];
        for (int i = 0; i < tmpNumberOfNodes; i++) {
            tmpComponentRoot[i] = i;
        }
        for (int i = 0; i < tmpNumberOfNodes; i++) {
            for (int tmpParent : aParentIndices[i]) {
                if (tmpParent < 0 || tmpParent >= tmpNumberOfNodes || aLayers[tmpParent] >= aLayers[i]) {
                    throw new IllegalArgumentException("Parent " + tmpParent + " of node " + i + " is out of range or not in a smaller layer.");
                }
                tmpChildrenList.get(tmpParent).add(i);
                //union of the components, the smaller index as representative
                int tmpFirst = LayeredNetworkLayout.findRoot(tmpComponentRoot, i);
                int tmpSecond = LayeredNetworkLayout.findRoot(tmpComponentRoot, tmpParent);
                tmpComponentRoot[Math.max(tmpFirst, tmpSecond)] = Math.min(tmpFirst, tmpSecond);
            }
        }
        //components in the order of their smallest node index, their nodes in index order
        List<List<Integer>> tmpComponents = new ArrayList<>();
        int[] tmpComponentOfRoot = new int[tmpNumberOfNodes];
        for (int i = 0; i < tmpNumberOfNodes; i++) {
            int tmpRoot = LayeredNetworkLayout.findRoot(tmpComponentRoot, i);
            if (tmpRoot == i) {
                tmpComponentOfRoot[i] = tmpComponents.size();
                tmpComponents.add(new ArrayList<>());
            }
            tmpComponents.get(tmpComponentOfRoot[tmpRoot]).add(i);
        }
        double[] tmpX = new double[tmpNumberOfNodes];
        double[] tmpY = new double[tmpNumberOfNodes];
        int tmpNumberOfComponents = tmpComponents.size();
        if (tmpNumberOfComponents == 0) {
            return new LayeredTreeLayout.Result(tmpX, tmpY, 0.0, 0.0);
        }
        double[] tmpLeft = new double[tmpNumberOfComponents];
        double[] tmpRight = new double[tmpNumberOfComponents];
        double[] tmpBottom = new double[tmpNumberOfComponents];
        double tmpSingleRowWidth = -tmpComponentGap;
        for (int c = 0; c < tmpNumberOfComponents; c++) {
            double[] tmpSize = LayeredNetworkLayout.layoutComponent(tmpComponents.get(c), aLayers, aParentIndices, tmpChildrenList, aSpacing,
                    tmpX, tmpY);
            tmpRight[c] = tmpSize[0];
            tmpBottom[c] = tmpSize[1];
            tmpSingleRowWidth += tmpComponentGap + tmpSize[0];
        }
        int[] tmpRows = tmpNumberOfComponents == 1 ? new int[1]
                : LayeredTreeLayout.chooseRows(tmpLeft, tmpRight, tmpBottom, tmpSingleRowWidth, tmpComponentGap, tmpRowGap, anAspectRatio);
        int tmpNumberOfRows = tmpRows[tmpNumberOfComponents - 1] + 1;
        double[] tmpRowTop = new double[tmpNumberOfRows];
        double[] tmpRowHeight = new double[tmpNumberOfRows];
        for (int c = 0; c < tmpNumberOfComponents; c++) {
            tmpRowHeight[tmpRows[c]] = Math.max(tmpRowHeight[tmpRows[c]], tmpBottom[c]);
        }
        for (int r = 1; r < tmpNumberOfRows; r++) {
            tmpRowTop[r] = tmpRowTop[r - 1] + tmpRowHeight[r - 1] + tmpRowGap;
        }
        double tmpRowEnd = 0.0;
        double tmpWidth = 0.0;
        for (int c = 0; c < tmpNumberOfComponents; c++) {
            boolean tmpIsFirstOfRow = c == 0 || tmpRows[c] != tmpRows[c - 1];
            double tmpStart = tmpIsFirstOfRow ? 0.0 : tmpRowEnd + tmpComponentGap;
            for (int tmpNode : tmpComponents.get(c)) {
                tmpX[tmpNode] += tmpStart;
                tmpY[tmpNode] += tmpRowTop[tmpRows[c]];
            }
            tmpRowEnd = tmpStart + tmpRight[c];
            tmpWidth = Math.max(tmpWidth, tmpRowEnd);
        }
        return new LayeredTreeLayout.Result(tmpX, tmpY, tmpWidth, tmpRowTop[tmpNumberOfRows - 1] + tmpRowHeight[tmpNumberOfRows - 1]);
    }
    //
    /**
     * Returns the number of crossings of the edges between neighbouring layers in the given layout, i.e. of the pairs of
     * edges from one layer to the layer directly above whose ends are in opposite orders; edges over several layers are
     * not counted. For the comparison of orders, e.g. in tests.
     *
     * @param aLayers layer of every node
     * @param aParentIndices parent indices of every node
     * @param anX horizontal position of every node
     * @return number of crossings
     * @throws NullPointerException if an array is null
     */
    public static long countCrossings(int[] aLayers, int[][] aParentIndices, double[] anX) throws NullPointerException {
        Objects.requireNonNull(aLayers, "aLayers is null");
        Objects.requireNonNull(aParentIndices, "aParentIndices is null");
        Objects.requireNonNull(anX, "anX is null");
        List<double[]> tmpEdges = new ArrayList<>();
        for (int i = 0; i < aLayers.length; i++) {
            for (int tmpParent : aParentIndices[i]) {
                if (aLayers[tmpParent] == aLayers[i] - 1) {
                    tmpEdges.add(new double[] {aLayers[i], anX[i], anX[tmpParent]});
                }
            }
        }
        long tmpCrossings = 0L;
        for (int a = 0; a < tmpEdges.size(); a++) {
            for (int b = a + 1; b < tmpEdges.size(); b++) {
                double[] tmpFirst = tmpEdges.get(a);
                double[] tmpSecond = tmpEdges.get(b);
                if (tmpFirst[0] == tmpSecond[0] && (tmpFirst[1] - tmpSecond[1]) * (tmpFirst[2] - tmpSecond[2]) < 0.0) {
                    tmpCrossings++;
                }
            }
        }
        return tmpCrossings;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Lays out one connected component, see the class description, with its leftmost node at 0 and its top layer at 0.
     *
     * @param aComponent nodes of the component in index order
     * @param aLayers layer of every node
     * @param aParentIndices parent indices of every node
     * @param aChildrenList child indices of every node
     * @param aSpacing node size and gaps; the gap is the one between neighbouring nodes of one layer
     * @param anX left edge of every node; the entries of the component are set
     * @param aY upper edge of every node; the entries of the component are set
     * @return width and height of the component
     */
    private static double[] layoutComponent(List<Integer> aComponent, int[] aLayers, int[][] aParentIndices, List<List<Integer>> aChildrenList,
                                            LayeredTreeLayout.Spacing aSpacing, double[] anX, double[] aY) {
        double tmpNodeWidth = aSpacing.nodeWidth();
        double tmpNodeHeight = aSpacing.nodeHeight();
        double tmpLayerGap = aSpacing.layerGap();
        //local layers: the layers of the component that contain nodes, without empty ones between them
        TreeSet<Integer> tmpLayerSet = new TreeSet<>();
        for (int tmpNode : aComponent) {
            tmpLayerSet.add(aLayers[tmpNode]);
        }
        List<Integer> tmpLayerValues = new ArrayList<>(tmpLayerSet);
        int tmpNumberOfLayers = tmpLayerValues.size();
        List<List<Integer>> tmpOrder = new ArrayList<>(tmpNumberOfLayers);
        for (int l = 0; l < tmpNumberOfLayers; l++) {
            tmpOrder.add(new ArrayList<>());
        }
        for (int tmpNode : aComponent) {
            tmpOrder.get(tmpLayerValues.indexOf(aLayers[tmpNode])).add(tmpNode);
        }
        //position of every node in its layer, centred, for the barycentres
        double[] tmpPosition = new double[anX.length];
        LayeredNetworkLayout.updatePositions(tmpOrder, tmpPosition);
        List<List<Integer>> tmpBestOrder = LayeredNetworkLayout.copy(tmpOrder);
        long tmpFewestCrossings = LayeredNetworkLayout.countCrossings(tmpOrder, aParentIndices, tmpPosition, aLayers, tmpLayerValues);
        for (int s = 0; s < LayeredNetworkLayout.NUMBER_OF_SWEEPS && tmpFewestCrossings > 0L; s++) {
            for (int tmpDirection = 0; tmpDirection < 2; tmpDirection++) {
                boolean tmpIsDownwards = tmpDirection == 0;
                for (int k = 1; k < tmpNumberOfLayers; k++) {
                    int l = tmpIsDownwards ? k : tmpNumberOfLayers - 1 - k;
                    LayeredNetworkLayout.sortByBarycentre(tmpOrder.get(l), tmpIsDownwards, aParentIndices, aChildrenList, tmpPosition);
                    LayeredNetworkLayout.updatePositions(List.of(tmpOrder.get(l)), tmpPosition);
                }
                long tmpCrossings = LayeredNetworkLayout.countCrossings(tmpOrder, aParentIndices, tmpPosition, aLayers, tmpLayerValues);
                if (tmpCrossings < tmpFewestCrossings) {
                    tmpFewestCrossings = tmpCrossings;
                    tmpBestOrder = LayeredNetworkLayout.copy(tmpOrder);
                }
            }
        }
        //placement: evenly spaced and centred, then towards the neighbours in alternating rounds
        double tmpSpacing = tmpNodeWidth + aSpacing.gap();
        for (List<Integer> tmpLayer : tmpBestOrder) {
            for (int k = 0; k < tmpLayer.size(); k++) {
                anX[tmpLayer.get(k)] = (k - (tmpLayer.size() - 1) / 2.0) * tmpSpacing;
            }
        }
        for (int r = 0; r < LayeredNetworkLayout.NUMBER_OF_PLACEMENT_ROUNDS; r++) {
            for (int tmpDirection = 0; tmpDirection < 2; tmpDirection++) {
                boolean tmpIsDownwards = tmpDirection == 0;
                for (int k = 1; k < tmpNumberOfLayers; k++) {
                    int l = tmpIsDownwards ? k : tmpNumberOfLayers - 1 - k;
                    LayeredNetworkLayout.placeLayer(tmpBestOrder.get(l), tmpIsDownwards, aParentIndices, aChildrenList, anX, tmpSpacing);
                }
            }
        }
        double tmpMinimum = Double.POSITIVE_INFINITY;
        double tmpMaximum = Double.NEGATIVE_INFINITY;
        for (int tmpNode : aComponent) {
            tmpMinimum = Math.min(tmpMinimum, anX[tmpNode]);
            tmpMaximum = Math.max(tmpMaximum, anX[tmpNode]);
        }
        for (int l = 0; l < tmpNumberOfLayers; l++) {
            for (int tmpNode : tmpBestOrder.get(l)) {
                anX[tmpNode] -= tmpMinimum;
                aY[tmpNode] = l * (tmpNodeHeight + tmpLayerGap);
            }
        }
        return new double[] {tmpMaximum - tmpMinimum + tmpNodeWidth, tmpNumberOfLayers * tmpNodeHeight + (tmpNumberOfLayers - 1) * tmpLayerGap};
    }
    //
    /**
     * Sorts the nodes of a layer by the barycentre of their parents (downwards) or children (upwards); a node without
     * such neighbours keeps its position, ties keep the previous order.
     *
     * @param aLayer nodes of the layer in their current order; sorted
     * @param anIsDownwards true: by the parents, false: by the children
     * @param aParentIndices parent indices of every node
     * @param aChildrenList child indices of every node
     * @param aPosition current position of every node in its layer
     */
    private static void sortByBarycentre(List<Integer> aLayer, boolean anIsDownwards, int[][] aParentIndices, List<List<Integer>> aChildrenList,
                                         double[] aPosition) {
        double[] tmpBarycentre = new double[aLayer.size()];
        for (int k = 0; k < aLayer.size(); k++) {
            int tmpNode = aLayer.get(k);
            tmpBarycentre[k] = LayeredNetworkLayout.getMean(tmpNode, anIsDownwards, aParentIndices, aChildrenList, aPosition);
        }
        List<Integer> tmpIndices = new ArrayList<>(aLayer.size());
        for (int k = 0; k < aLayer.size(); k++) {
            tmpIndices.add(k);
        }
        //stable: ties keep the previous order
        tmpIndices.sort(Comparator.comparingDouble((Integer k) -> tmpBarycentre[k]));
        List<Integer> tmpSorted = new ArrayList<>(aLayer.size());
        for (int k : tmpIndices) {
            tmpSorted.add(aLayer.get(k));
        }
        aLayer.clear();
        aLayer.addAll(tmpSorted);
    }
    //
    /**
     * Places the nodes of a layer in their order with at least the given spacing between their left edges, as close to
     * the mean position of their parents (downwards) or children (upwards) as possible in the least-squares sense; a node
     * without such neighbours aims at its current position.
     *
     * @param aLayer nodes of the layer in their order
     * @param anIsDownwards true: towards the parents, false: towards the children
     * @param aParentIndices parent indices of every node
     * @param aChildrenList child indices of every node
     * @param anX left edge of every node; the entries of the layer are set
     * @param aSpacing smallest distance of the left edges of neighbouring nodes
     */
    private static void placeLayer(List<Integer> aLayer, boolean anIsDownwards, int[][] aParentIndices, List<List<Integer>> aChildrenList,
                                   double[] anX, double aSpacing) {
        int tmpSize = aLayer.size();
        //pool adjacent violators on the targets shifted by the spacing, which turns the spacing into a monotonicity
        double[] tmpSums = new double[tmpSize];
        int[] tmpCounts = new int[tmpSize];
        int tmpNumberOfBlocks = 0;
        for (int k = 0; k < tmpSize; k++) {
            double tmpTarget = LayeredNetworkLayout.getMean(aLayer.get(k), anIsDownwards, aParentIndices, aChildrenList, anX) - k * aSpacing;
            tmpSums[tmpNumberOfBlocks] = tmpTarget;
            tmpCounts[tmpNumberOfBlocks] = 1;
            tmpNumberOfBlocks++;
            while (tmpNumberOfBlocks > 1 && tmpSums[tmpNumberOfBlocks - 2] / tmpCounts[tmpNumberOfBlocks - 2]
                    > tmpSums[tmpNumberOfBlocks - 1] / tmpCounts[tmpNumberOfBlocks - 1]) {
                tmpSums[tmpNumberOfBlocks - 2] += tmpSums[tmpNumberOfBlocks - 1];
                tmpCounts[tmpNumberOfBlocks - 2] += tmpCounts[tmpNumberOfBlocks - 1];
                tmpNumberOfBlocks--;
            }
        }
        int k = 0;
        for (int b = 0; b < tmpNumberOfBlocks; b++) {
            double tmpMean = tmpSums[b] / tmpCounts[b];
            for (int j = 0; j < tmpCounts[b]; j++) {
                anX[aLayer.get(k)] = tmpMean + k * aSpacing;
                k++;
            }
        }
    }
    //
    /**
     * Returns the mean of the given values of the parents (downwards) or children (upwards) of a node, or its own value
     * without such neighbours.
     *
     * @param aNode node
     * @param anIsDownwards true: of the parents, false: of the children
     * @param aParentIndices parent indices of every node
     * @param aChildrenList child indices of every node
     * @param aValues value of every node, e.g. its position
     * @return mean value
     */
    private static double getMean(int aNode, boolean anIsDownwards, int[][] aParentIndices, List<List<Integer>> aChildrenList, double[] aValues) {
        double tmpSum = 0.0;
        int tmpCount = 0;
        if (anIsDownwards) {
            for (int tmpParent : aParentIndices[aNode]) {
                tmpSum += aValues[tmpParent];
                tmpCount++;
            }
        } else {
            for (int tmpChild : aChildrenList.get(aNode)) {
                tmpSum += aValues[tmpChild];
                tmpCount++;
            }
        }
        return tmpCount == 0 ? aValues[aNode] : tmpSum / tmpCount;
    }
    //
    /**
     * Sets the position of every node of the given layers: its index in the layer minus the middle index, so that the
     * layers are centred on each other.
     *
     * @param anOrder nodes of every layer in their order
     * @param aPosition position of every node; the entries of the given layers are set
     */
    private static void updatePositions(List<List<Integer>> anOrder, double[] aPosition) {
        for (List<Integer> tmpLayer : anOrder) {
            for (int k = 0; k < tmpLayer.size(); k++) {
                aPosition[tmpLayer.get(k)] = k - (tmpLayer.size() - 1) / 2.0;
            }
        }
    }
    //
    /**
     * Returns the number of crossings of the edges between neighbouring local layers of a component in the given order.
     *
     * @param anOrder nodes of every local layer in their order
     * @param aParentIndices parent indices of every node
     * @param aPosition position of every node in its layer
     * @param aLayers layer of every node
     * @param aLayerValues layer of every local layer
     * @return number of crossings
     */
    private static long countCrossings(List<List<Integer>> anOrder, int[][] aParentIndices, double[] aPosition, int[] aLayers,
                                       List<Integer> aLayerValues) {
        long tmpCrossings = 0L;
        for (int l = 1; l < anOrder.size(); l++) {
            int tmpUpperLayer = aLayerValues.get(l - 1);
            List<double[]> tmpEdges = new ArrayList<>();
            for (int tmpNode : anOrder.get(l)) {
                for (int tmpParent : aParentIndices[tmpNode]) {
                    if (aLayers[tmpParent] == tmpUpperLayer) {
                        tmpEdges.add(new double[] {aPosition[tmpNode], aPosition[tmpParent]});
                    }
                }
            }
            for (int a = 0; a < tmpEdges.size(); a++) {
                for (int b = a + 1; b < tmpEdges.size(); b++) {
                    if ((tmpEdges.get(a)[0] - tmpEdges.get(b)[0]) * (tmpEdges.get(a)[1] - tmpEdges.get(b)[1]) < 0.0) {
                        tmpCrossings++;
                    }
                }
            }
        }
        return tmpCrossings;
    }
    //
    /**
     * Returns a deep copy of the order of the layers.
     *
     * @param anOrder nodes of every layer in their order
     * @return copy
     */
    private static List<List<Integer>> copy(List<List<Integer>> anOrder) {
        List<List<Integer>> tmpCopy = new ArrayList<>(anOrder.size());
        for (List<Integer> tmpLayer : anOrder) {
            tmpCopy.add(new ArrayList<>(tmpLayer));
        }
        return tmpCopy;
    }
    //
    /**
     * Returns the representative of the component of a node (union-find), compressing the path.
     *
     * @param aRoots representative candidate of every node; changed
     * @param aNode node
     * @return representative, the smallest node index of the component found so far
     */
    private static int findRoot(int[] aRoots, int aNode) {
        int tmpRoot = aNode;
        while (aRoots[tmpRoot] != tmpRoot) {
            tmpRoot = aRoots[tmpRoot];
        }
        int tmpNode = aNode;
        while (aRoots[tmpNode] != tmpRoot) {
            int tmpNext = aRoots[tmpNode];
            aRoots[tmpNode] = tmpRoot;
            tmpNode = tmpNext;
        }
        return tmpRoot;
    }
    //</editor-fold>
}
