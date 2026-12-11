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

import java.util.Arrays;

/**
 * Helpers shared by {@link ScaffoldTree} and {@link ScaffoldNetwork}: the default minimum number of molecules of the
 * shown scaffolds and the re-indexing of the kept nodes of a selection.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
final class GraphSelectionUtil {
    //<editor-fold desc="private constructor" defaultstate="collapsed">
    /**
     * Private parameter-less constructor.
     * Introduced because javadoc build complained about classes without declared default constructor.
     */
    private GraphSelectionUtil() {
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private static methods" defaultstate="collapsed">
    /**
     * Returns the smallest minimum number of molecules with which at most the given number of scaffolds reach the
     * minimum, but not more than the number of molecules of the most frequent scaffold, so that the graph is not empty;
     * 1 if there are no more scaffolds than the given number.
     *
     * @param aCounts number of molecules of every scaffold
     * @param aTargetNumberOfScaffolds number of scaffolds that should at most reach the minimum, at least 1
     * @return minimum number of molecules, at least 1
     * @throws IllegalArgumentException if the target number is smaller than 1
     */
    static int getDefaultMinimum(int[] aCounts, int aTargetNumberOfScaffolds) throws IllegalArgumentException {
        if (aTargetNumberOfScaffolds < 1) {
            throw new IllegalArgumentException("The target number of scaffolds must be at least 1.");
        }
        if (aCounts.length <= aTargetNumberOfScaffolds) {
            return 1;
        }
        int[] tmpCounts = aCounts.clone();
        Arrays.sort(tmpCounts);
        int tmpLargest = tmpCounts[tmpCounts.length - 1];
        //the (target + 1)-th largest count is just too small
        int tmpFirstExcluded = tmpCounts[tmpCounts.length - 1 - aTargetNumberOfScaffolds];
        return Math.min(tmpFirstExcluded + 1, tmpLargest);
    }
    //
    /**
     * Returns the new index of every node when only the kept nodes are kept in their order.
     *
     * @param anIsKept whether every node is kept
     * @return new index of every node, -1 for a node that is not kept
     */
    static int[] getNewIndices(boolean[] anIsKept) {
        int[] tmpNewIndexOfOld = new int[anIsKept.length];
        Arrays.fill(tmpNewIndexOfOld, -1);
        int tmpCount = 0;
        for (int i = 0; i < anIsKept.length; i++) {
            if (anIsKept[i]) {
                tmpNewIndexOfOld[i] = tmpCount++;
            }
        }
        return tmpNewIndexOfOld;
    }
    //
    /**
     * Returns the new indices of the kept ones of the given node indices, in their order.
     *
     * @param anIndices old node indices, e.g. the children of a node
     * @param aNewIndexOfOld new index of every node, -1 for a node that is not kept (see {@link #getNewIndices(boolean[])})
     * @return new indices of the kept nodes
     */
    static int[] reindex(int[] anIndices, int[] aNewIndexOfOld) {
        return Arrays.stream(anIndices).filter(anIndex -> aNewIndexOfOld[anIndex] >= 0).map(anIndex -> aNewIndexOfOld[anIndex]).toArray();
    }
    //</editor-fold>
}
