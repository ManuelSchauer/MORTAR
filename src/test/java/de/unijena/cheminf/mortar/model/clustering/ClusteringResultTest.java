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

package de.unijena.cheminf.mortar.model.clustering;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.List;

/**
 * Tests for {@link ClusteringResult} and {@link ClusterSummary}: numbering by size (taken over from the tests of the
 * previous Clusterer), the guarantee of the representatives, the summaries and the checks.
 *
 * @author Manuel Schauer
 */
class ClusteringResultTest {
    /**
     * Tests the numbering by size on a hand-made result: the clusters of sizes 2, 3 and 3 become the clusters 0 (the
     * former 1), 1 (the former 2, equal size keeps the order) and 2 (the former 0); labels and representatives are
     * remapped consistently, the unclustered row keeps -1, and all other components are kept.
     */
    @Test
    void testNumberingBySize() {
        int[] tmpLabels = new int[] {0, 1, 2, 1, -1, 2, 0, 1, 2};
        ClusteringResult tmpResult = ClusteringResult.create(tmpLabels, 3, new int[] {6, 3, 8}, 0.3, "TEST", 4, true, false, false);
        Assertions.assertArrayEquals(new int[] {2, 0, 1, 0, -1, 1, 2, 0, 1}, tmpResult.getLabels());
        Assertions.assertArrayEquals(new int[] {3, 8, 6}, tmpResult.getRepresentativeRows());
        Assertions.assertArrayEquals(new int[] {3, 3, 2}, tmpResult.getClusterSizes());
        Assertions.assertEquals(8, tmpResult.getNumberOfClusteredRows());
        Assertions.assertEquals(1, tmpResult.getNumberOfUnclusteredRows());
        Assertions.assertEquals(0, tmpResult.getNumberOfSingletons());
        Assertions.assertEquals(0.3, tmpResult.getResolution());
        Assertions.assertEquals("TEST", tmpResult.getAlgorithmName());
        Assertions.assertEquals(4, tmpResult.getNumberOfEpochs());
        Assertions.assertTrue(tmpResult.isConverged());
        Assertions.assertFalse(tmpResult.isCancelled());
        Assertions.assertFalse(tmpResult.isClusterLimitReached());
        //the given labels are not changed
        Assertions.assertEquals(0, tmpLabels[0]);
        Assertions.assertEquals(1, ClusteringResult.toClusterNumber(0));
        Assertions.assertEquals(-1, ClusteringResult.toClusterNumber(-1));
    }
    //
    /**
     * Tests that a representative that is not a member of its cluster (e.g. row 0 returned by the library for a cluster
     * whose scalar products are all zero) is replaced by the member with the smallest row index, and that a valid
     * representative is kept.
     */
    @Test
    void testRepresentativeIsAlwaysAMember() {
        ClusteringResult tmpResult = ClusteringResult.create(new int[] {0, 1, 1, 0, 1}, 2, new int[] {3, 0}, 0.1, "TEST", 1,
                false, false, false);
        //cluster 1 of the algorithm (rows 1, 2, 4) is the largest and gets the index 0; its representative 0 is invalid
        Assertions.assertEquals(1, tmpResult.getRepresentativeRow(0));
        Assertions.assertEquals(3, tmpResult.getRepresentativeRow(1));
        ClusteringResult tmpOutOfRange = ClusteringResult.create(new int[] {0, 0}, 1, new int[] {7}, 0.1, "TEST", 1, false, false, false);
        Assertions.assertEquals(0, tmpOutOfRange.getRepresentativeRow(0));
    }
    //
    /**
     * Tests the cluster summaries.
     */
    @Test
    void testClusterSummaries() {
        ClusteringResult tmpResult = ClusteringResult.create(new int[] {1, 0, 1, -1, 1}, 2, new int[] {1, 4}, 0.5, "TEST", 2,
                true, false, false);
        List<ClusterSummary> tmpSummaries = tmpResult.getClusterSummaries();
        Assertions.assertEquals(2, tmpSummaries.size());
        ClusterSummary tmpFirst = tmpSummaries.getFirst();
        Assertions.assertEquals(1, tmpFirst.clusterNumber());
        Assertions.assertEquals(0, tmpFirst.clusterIndex());
        Assertions.assertEquals(3, tmpFirst.size());
        Assertions.assertEquals(0.75, tmpFirst.share());
        Assertions.assertEquals(4, tmpFirst.representativeRow());
        Assertions.assertArrayEquals(new int[] {0, 2, 4}, tmpFirst.memberRows());
        Assertions.assertArrayEquals(new int[] {1}, tmpSummaries.get(1).memberRows());
        Assertions.assertEquals(0.25, tmpResult.getClusterShare(1));
        Assertions.assertEquals(1, tmpResult.getNumberOfSingletons());
        Assertions.assertArrayEquals(tmpFirst.memberRows(), tmpResult.getClusterSummary(0).memberRows());
        Assertions.assertArrayEquals(new int[] {0, 2, 4}, tmpResult.getMemberRows(0));
        //the member rows of a summary cannot be changed from outside
        tmpFirst.memberRows()[0] = 99;
        Assertions.assertEquals(0, tmpFirst.memberRows()[0]);
        Assertions.assertThrows(IllegalArgumentException.class, () -> new ClusterSummary(1, 1, 1.0, 5, new int[] {2}));
    }
    //
    /**
     * Tests the checks of the factory: labels out of range, empty clusters, wrong number of representatives; and a
     * result without clusters.
     */
    @Test
    void testChecks() {
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> ClusteringResult.create(new int[] {0, 2}, 2, new int[] {0, 1}, 0.1, "TEST", 1, false, false, false));
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> ClusteringResult.create(new int[] {0, 0}, 2, new int[] {0, 1}, 0.1, "TEST", 1, false, false, false));
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> ClusteringResult.create(new int[] {0, 0}, 1, new int[] {0, 1}, 0.1, "TEST", 1, false, false, false));
        ClusteringResult tmpEmpty = ClusteringResult.create(new int[] {-1, -1}, 0, new int[0], 0.1, "TEST", 1, false, false, false);
        Assertions.assertEquals(0, tmpEmpty.getNumberOfClusters());
        Assertions.assertTrue(tmpEmpty.getClusterSummaries().isEmpty());
        Assertions.assertEquals(2, tmpEmpty.getNumberOfUnclusteredRows());
    }
}
