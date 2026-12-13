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

import de.unijena.cheminf.mortar.model.clustering.ClusterProfile.DescriptorDifference;
import de.unijena.cheminf.mortar.model.clustering.ClusterProfile.FragmentComparison;
import de.unijena.cheminf.mortar.model.clustering.ClusterProfile.FragmentDifference;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.List;
import java.util.Locale;

/**
 * Tests for {@link ClusterProfile} with hand-calculated numbers: means, sample standard deviation (n - 1), sign of the
 * difference, NaN and infinite values, left-out columns (constant, fewer than two values, cluster without value), a
 * cluster of one molecule, fragment shares with unfragmented molecules, a fragment that occurs several times in one
 * molecule, the default orders with their ties, invalid cluster rows and the CSV tables.
 *
 * @author Manuel Schauer
 */
class ClusterProfileTest {
    /**
     * Tolerance of the comparison of means, standard deviations and differences.
     */
    private static final double TOLERANCE = 1.0e-12;
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    ClusterProfileTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Returns the descriptor columns of five molecules used by the tests:
     * <ol start="0">
     *     <li>1, 2, 3, 4, 10: mean 4, standard deviation sqrt(50 / 4) = sqrt(12.5);</li>
     *     <li>2, NaN, 4, Infinity, 6: finite values 2, 4, 6, mean 4, standard deviation 2;</li>
     *     <li>5, 5, 5, 5, 5: constant, left out;</li>
     *     <li>NaN, NaN, 1, 2, 3: no value in the cluster of the rows 0 and 1;</li>
     *     <li>NaN, NaN, NaN, NaN, 7: fewer than two values, left out;</li>
     *     <li>3, 3, 0, 0, 0: mean 1.2, standard deviation sqrt(10.8 / 4) = sqrt(2.7);</li>
     *     <li>-3, -3, 0, 0, 0: column 5 with the opposite sign, so the same absolute difference.</li>
     * </ol>
     *
     * @return columns
     */
    private static List<float[]> createColumns() {
        return List.of(new float[] {1f, 2f, 3f, 4f, 10f},
                new float[] {2f, Float.NaN, 4f, Float.POSITIVE_INFINITY, 6f},
                new float[] {5f, 5f, 5f, 5f, 5f},
                new float[] {Float.NaN, Float.NaN, 1f, 2f, 3f},
                new float[] {Float.NaN, Float.NaN, Float.NaN, Float.NaN, 7f},
                new float[] {3f, 3f, 0f, 0f, 0f},
                new float[] {-3f, -3f, 0f, 0f, 0f});
    }
    //
    /**
     * Returns the fragment keys of six molecules used by the tests; the rows 2 and 5 did not undergo the fragmentation,
     * row 4 underwent it without fragments, and A occurs twice in row 0. With the cluster of the rows 0, 1 and 2, the
     * fragmented molecules are rows 0 and 1 in the cluster and rows 0, 1, 3 and 4 in all:
     * A 2/2 vs. 2/4 (+50), B 1/2 vs. 2/4 (0), C 0/2 vs. 1/4 (-25), E 1/2 vs. 2/4 (0), G 0/2 vs. 1/4 (-25),
     * H 2/2 vs. 4/4 (0).
     *
     * @return fragment keys per molecule, null for an unfragmented molecule
     */
    private static List<Collection<String>> createFragmentKeys() {
        List<Collection<String>> tmpKeys = new ArrayList<>(6);
        tmpKeys.add(List.of("A", "B", "A", "E", "H"));
        tmpKeys.add(List.of("A", "H"));
        tmpKeys.add(null);
        tmpKeys.add(List.of("B", "C", "E", "H"));
        tmpKeys.add(List.of("G", "H"));
        tmpKeys.add(null);
        return tmpKeys;
    }
    //
    /**
     * Tests the means, the standard deviations, the differences with their signs, the left-out columns and the default
     * order with a tie of the absolute difference.
     */
    @Test
    void testDescriptorDifferences() {
        List<DescriptorDifference> tmpDifferences = ClusterProfile.compareDescriptors(ClusterProfileTest.createColumns(), new int[] {0, 1});
        //columns 2 (constant), 3 (no value in the cluster) and 4 (one value) are left out; columns 5 and 6 have the same
        // absolute difference and stay in column order
        Assertions.assertEquals(List.of(5, 6, 1, 0), tmpDifferences.stream().map(DescriptorDifference::columnPosition).toList());
        DescriptorDifference tmpColumn0 = tmpDifferences.get(3);
        Assertions.assertEquals(1.5, tmpColumn0.clusterMean(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(4.0, tmpColumn0.allMean(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(Math.sqrt(12.5), tmpColumn0.allStandardDeviation(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(-2.5 / Math.sqrt(12.5), tmpColumn0.difference(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(2, tmpColumn0.clusterValueCount());
        Assertions.assertEquals(5, tmpColumn0.allValueCount());
        //NaN and infinite values are ignored
        DescriptorDifference tmpColumn1 = tmpDifferences.get(2);
        Assertions.assertEquals(2.0, tmpColumn1.clusterMean(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(4.0, tmpColumn1.allMean(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(2.0, tmpColumn1.allStandardDeviation(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(-1.0, tmpColumn1.difference(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(1, tmpColumn1.clusterValueCount());
        Assertions.assertEquals(3, tmpColumn1.allValueCount());
        //positive and negative difference of the same size
        Assertions.assertEquals(3.0, tmpDifferences.get(0).clusterMean(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(1.2, tmpDifferences.get(0).allMean(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(Math.sqrt(2.7), tmpDifferences.get(0).allStandardDeviation(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(1.8 / Math.sqrt(2.7), tmpDifferences.get(0).difference(), ClusterProfileTest.TOLERANCE);
        Assertions.assertTrue(tmpDifferences.get(0).difference() > 0.0);
        Assertions.assertEquals(-tmpDifferences.get(0).difference(), tmpDifferences.get(1).difference());
        Assertions.assertEquals(1.8 / Math.sqrt(2.7), ClusterProfile.getMaximumAbsoluteDescriptorDifference(tmpDifferences),
                ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(0.0, ClusterProfile.getMaximumAbsoluteDescriptorDifference(List.of()));
    }
    //
    /**
     * Tests a cluster of one molecule, a cluster equal to all molecules (difference 0) and the left-out column of a
     * cluster whose single molecule has no value.
     */
    @Test
    void testDescriptorDifferencesOfSmallAndFullClusters() {
        List<DescriptorDifference> tmpSingle = ClusterProfile.compareDescriptors(ClusterProfileTest.createColumns(), new int[] {4});
        //row 4 has values in the columns 0, 1, 3, 5 and 6; column 4 has only one value overall
        Assertions.assertEquals(List.of(0, 1, 3, 5, 6).size(), tmpSingle.size());
        DescriptorDifference tmpColumn0 = tmpSingle.stream().filter(aDifference -> aDifference.columnPosition() == 0).findFirst().orElseThrow();
        Assertions.assertEquals(10.0, tmpColumn0.clusterMean(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(6.0 / Math.sqrt(12.5), tmpColumn0.difference(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(1, tmpColumn0.clusterValueCount());
        DescriptorDifference tmpColumn3 = tmpSingle.stream().filter(aDifference -> aDifference.columnPosition() == 3).findFirst().orElseThrow();
        //values 1, 2, 3: mean 2, standard deviation 1, cluster value 3
        Assertions.assertEquals(1.0, tmpColumn3.difference(), ClusterProfileTest.TOLERANCE);
        //row 1 has no value in the columns 1 and 3, so they are left out for it
        Assertions.assertEquals(List.of(0, 5, 6), ClusterProfile.compareDescriptors(ClusterProfileTest.createColumns(), new int[] {1}).stream()
                .map(DescriptorDifference::columnPosition).sorted().toList());
        List<DescriptorDifference> tmpAll = ClusterProfile.compareDescriptors(ClusterProfileTest.createColumns(), new int[] {0, 1, 2, 3, 4});
        for (DescriptorDifference tmpDifference : tmpAll) {
            Assertions.assertEquals(0.0, tmpDifference.difference(), ClusterProfileTest.TOLERANCE);
        }
        //ties of 0 stay in column order
        Assertions.assertEquals(List.of(0, 1, 3, 5, 6), tmpAll.stream().map(DescriptorDifference::columnPosition).toList());
        Assertions.assertTrue(ClusterProfile.compareDescriptors(List.of(), new int[0]).isEmpty());
    }
    //
    /**
     * Tests the fragment shares with unfragmented molecules, a fragment that occurs twice in one molecule, the counts
     * of fragmented and unfragmented molecules and the default order with its ties.
     */
    @Test
    void testFragmentDifferences() {
        FragmentComparison tmpComparison = ClusterProfile.compareFragments(ClusterProfileTest.createFragmentKeys(), new int[] {0, 1, 2});
        Assertions.assertEquals(2, tmpComparison.clusterFragmentedCount());
        Assertions.assertEquals(4, tmpComparison.allFragmentedCount());
        Assertions.assertEquals(1, tmpComparison.clusterUnfragmentedCount());
        Assertions.assertEquals(2, tmpComparison.allUnfragmentedCount());
        List<FragmentDifference> tmpDifferences = tmpComparison.differences();
        //A +50; C and G -25 with the same share in all molecules, by key; H, B and E 0, H with the larger share first
        Assertions.assertEquals(List.of("A", "C", "G", "H", "B", "E"), tmpDifferences.stream().map(FragmentDifference::key).toList());
        FragmentDifference tmpA = tmpDifferences.getFirst();
        //A occurs twice in row 0, but the molecule is counted once
        Assertions.assertEquals(2, tmpA.clusterMoleculeCount());
        Assertions.assertEquals(1.0, tmpA.clusterShare(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(2, tmpA.allMoleculeCount());
        Assertions.assertEquals(0.5, tmpA.allShare(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(50.0, tmpA.difference(), ClusterProfileTest.TOLERANCE);
        FragmentDifference tmpC = tmpDifferences.get(1);
        Assertions.assertEquals(0, tmpC.clusterMoleculeCount());
        Assertions.assertEquals(0.0, tmpC.clusterShare(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(0.25, tmpC.allShare(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(-25.0, tmpC.difference(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(1.0, tmpDifferences.get(3).allShare(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(0.0, tmpDifferences.get(3).difference(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(50.0, ClusterProfile.getMaximumAbsoluteFragmentDifference(tmpDifferences), ClusterProfileTest.TOLERANCE);
    }
    //
    /**
     * Tests a cluster of one molecule, a cluster without fragmented molecule and data without any fragmented molecule.
     */
    @Test
    void testFragmentDifferencesOfSmallAndUnfragmentedClusters() {
        //row 4 alone: G and H in 1 of 1 molecules
        FragmentComparison tmpSingle = ClusterProfile.compareFragments(ClusterProfileTest.createFragmentKeys(), new int[] {4});
        Assertions.assertEquals(1, tmpSingle.clusterFragmentedCount());
        Assertions.assertEquals(0, tmpSingle.clusterUnfragmentedCount());
        Assertions.assertEquals(List.of("G", "A", "B", "E", "C", "H"), tmpSingle.differences().stream().map(FragmentDifference::key).toList());
        Assertions.assertEquals(75.0, tmpSingle.differences().getFirst().difference(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(-50.0, tmpSingle.differences().get(1).difference(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(0.0, tmpSingle.differences().getLast().difference(), ClusterProfileTest.TOLERANCE);
        //no molecule of the cluster underwent the fragmentation: no differences, but the counts
        FragmentComparison tmpUnfragmented = ClusterProfile.compareFragments(ClusterProfileTest.createFragmentKeys(), new int[] {2, 5});
        Assertions.assertTrue(tmpUnfragmented.differences().isEmpty());
        Assertions.assertEquals(0, tmpUnfragmented.clusterFragmentedCount());
        Assertions.assertEquals(2, tmpUnfragmented.clusterUnfragmentedCount());
        Assertions.assertEquals(4, tmpUnfragmented.allFragmentedCount());
        //no molecule at all underwent the fragmentation
        List<Collection<String>> tmpNone = Arrays.asList(null, null);
        FragmentComparison tmpNoFragmentation = ClusterProfile.compareFragments(tmpNone, new int[] {0});
        Assertions.assertTrue(tmpNoFragmentation.differences().isEmpty());
        Assertions.assertEquals(0, tmpNoFragmentation.allFragmentedCount());
        Assertions.assertEquals(2, tmpNoFragmentation.allUnfragmentedCount());
    }
    //
    /**
     * Tests the rejection of invalid parameters.
     */
    @Test
    void testInvalidParameters() {
        List<float[]> tmpColumns = ClusterProfileTest.createColumns();
        Assertions.assertThrows(IllegalArgumentException.class, () -> ClusterProfile.compareDescriptors(tmpColumns, new int[] {5}));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ClusterProfile.compareDescriptors(tmpColumns, new int[] {-1}));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ClusterProfile.compareDescriptors(tmpColumns, new int[] {1, 1}));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ClusterProfile.compareDescriptors(
                List.of(new float[] {1f, 2f}, new float[] {1f}), new int[] {0}));
        Assertions.assertThrows(NullPointerException.class, () -> ClusterProfile.compareDescriptors(null, new int[] {0}));
        List<Collection<String>> tmpKeys = ClusterProfileTest.createFragmentKeys();
        Assertions.assertThrows(IllegalArgumentException.class, () -> ClusterProfile.compareFragments(tmpKeys, new int[] {6}));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ClusterProfile.compareFragments(tmpKeys, new int[] {0, 0}));
        Assertions.assertThrows(NullPointerException.class, () -> ClusterProfile.compareFragments(tmpKeys, null));
    }
    //
    /**
     * Tests the CSV tables of both lists: the numbers of the descriptors with all digits, the shares and the
     * difference of the fragments in percent with two decimals.
     */
    @Test
    void testCsvTables() {
        List<DescriptorDifference> tmpDescriptors = ClusterProfile.compareDescriptors(ClusterProfileTest.createColumns(), new int[] {0, 1});
        List<String> tmpNames = List.of("c0", "c1", "c2", "c3", "c4", "c5", "c6");
        Assertions.assertEquals(List.of("Descriptor", "Cluster mean", "All molecules mean", "Standard deviation of all molecules",
                "Difference (standard deviations)"), ClusterProfile.getDescriptorTableHeader());
        List<List<Object>> tmpDescriptorRows = ClusterProfile.getDescriptorTableRows(tmpDescriptors, tmpNames);
        Assertions.assertEquals(4, tmpDescriptorRows.size());
        Assertions.assertEquals(List.of("c1", 2.0, 4.0, 2.0, -1.0), tmpDescriptorRows.get(2));
        Assertions.assertEquals("c0", tmpDescriptorRows.get(3).getFirst());
        Assertions.assertEquals(-2.5 / Math.sqrt(12.5), (Double) tmpDescriptorRows.get(3).getLast(), ClusterProfileTest.TOLERANCE);
        Assertions.assertEquals(List.of("SMILES", "Cluster molecules", "Cluster share (%)", "All molecules", "All molecules share (%)",
                "Difference (percentage points)"), ClusterProfile.getFragmentTableHeader());
        List<List<Object>> tmpFragmentRows = ClusterProfile.getFragmentTableRows(ClusterProfile.compareFragments(
                ClusterProfileTest.createFragmentKeys(), new int[] {0, 1, 2}).differences());
        Assertions.assertEquals(6, tmpFragmentRows.size());
        Assertions.assertEquals(List.of("A", 2, "100.00", 2, "50.00", "50.00"), tmpFragmentRows.getFirst());
        Assertions.assertEquals(List.of("C", 0, "0.00", 1, "25.00", "-25.00"), tmpFragmentRows.get(1));
        Assertions.assertEquals(List.of("E", 1, "50.00", 2, "50.00", "0.00"), tmpFragmentRows.getLast());
    }
    //
    /**
     * Tests the profile of a clustering without descriptor columns (e.g. fragment fingerprint only): an empty descriptor
     * list, also for cluster rows that could not be checked without a column, and the usual fragment list.
     */
    @Test
    void testProfileWithoutDescriptorColumns() {
        Assertions.assertTrue(ClusterProfile.compareDescriptors(List.of(), new int[] {0, 1, 2}).isEmpty());
        Assertions.assertTrue(ClusterProfile.compareDescriptors(List.of(), new int[0]).isEmpty());
        FragmentComparison tmpComparison = ClusterProfile.compareFragments(ClusterProfileTest.createFragmentKeys(), new int[] {0, 1, 2});
        Assertions.assertEquals(List.of("A", "C", "G", "H", "B", "E"), tmpComparison.differences().stream().map(FragmentDifference::key).toList());
        Assertions.assertEquals(50.0, tmpComparison.differences().getFirst().difference(), ClusterProfileTest.TOLERANCE);
    }
}
