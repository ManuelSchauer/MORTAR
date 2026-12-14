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

package de.unijena.cheminf.mortar.gui.util;

import de.unijena.cheminf.mortar.model.clustering.ClusterSimilarity;
import de.unijena.cheminf.mortar.model.clustering.ClusterSummary;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.clustering.ClusteringTestUtil;
import de.unijena.cheminf.mortar.model.clustering.StubClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aCosineClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aEuclidClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureType;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.List;
import java.util.Locale;

/**
 * Tests of {@link ClusteringTableUtil}: share texts, rows of the cluster table, molecules of a cluster, labels and bar
 * fractions of the overview of the cluster representatives.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringTableUtilTest {
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    public ClusteringTableUtilTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Creates a result of six rows: cluster 1 with the rows 0, 2 and 5 (representative 2), cluster 2 with the rows 1 and
     * 4 (representative 4), row 3 not clustered.
     *
     * @return result
     */
    static ClusteringResult createResult() {
        return ClusteringResult.create(new int[] {1, 0, 1, -1, 0, 1}, 2, new int[] {4, 2}, 0.1, "Test", 3, true, false, false);
    }
    //
    /**
     * Shares are shown in percent with two decimal places and a decimal point, independently of the locale.
     */
    @Test
    public void formatShareTest() {
        Assertions.assertEquals("25.00 %", ClusteringTableUtil.formatShare(0.25));
        Assertions.assertEquals("33.33 %", ClusteringTableUtil.formatShare(1.0 / 3.0));
        Assertions.assertEquals("66.67 %", ClusteringTableUtil.formatShare(2.0 / 3.0));
        Assertions.assertEquals("100.00 %", ClusteringTableUtil.formatShare(1.0));
        Assertions.assertEquals("0.04 %", ClusteringTableUtil.formatShare(1.0 / 2252.0));
        Assertions.assertEquals("", ClusteringTableUtil.formatShare(Double.NaN));
        Locale tmpLocale = Locale.getDefault();
        try {
            Locale.setDefault(Locale.GERMANY);
            Assertions.assertEquals("12.50 %", ClusteringTableUtil.formatShare(0.125));
        } finally {
            Locale.setDefault(tmpLocale);
        }
        Assertions.assertEquals(25.0, ClusteringTableUtil.toPercentage(0.25), 1.0e-12);
    }
    //
    /**
     * The rows of the cluster table are the representatives in the order of the clusters; the shares refer to the
     * clustered molecules and sum to 100 %.
     */
    @Test
    public void representativesAndClusterMoleculesTest() {
        List<MoleculeDataModel> tmpMolecules = ClusteringTestUtil.createMolecules(6);
        ClusteringResult tmpResult = ClusteringTableUtilTest.createResult();
        //the larger cluster (old index 1) becomes cluster 1
        List<MoleculeDataModel> tmpRepresentatives = ClusteringTableUtil.getRepresentatives(tmpMolecules, tmpResult);
        Assertions.assertEquals(List.of(tmpMolecules.get(2), tmpMolecules.get(4)), tmpRepresentatives);
        List<ClusterSummary> tmpSummaries = tmpResult.getClusterSummaries();
        Assertions.assertEquals(1, tmpSummaries.get(0).clusterNumber());
        Assertions.assertEquals(3, tmpSummaries.get(0).size());
        Assertions.assertEquals("60.00 %", ClusteringTableUtil.formatShare(tmpSummaries.get(0).share()));
        Assertions.assertEquals("40.00 %", ClusteringTableUtil.formatShare(tmpSummaries.get(1).share()));
        double tmpSum = 0.0;
        for (ClusterSummary tmpSummary : tmpSummaries) {
            tmpSum += ClusteringTableUtil.toPercentage(tmpSummary.share());
        }
        Assertions.assertEquals(100.0, tmpSum, 1.0e-9);
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> ClusteringTableUtil.getRepresentatives(ClusteringTestUtil.createMolecules(5), tmpResult));
    }
    //
    /**
     * The bars are relative to the largest cluster, which has the full length.
     */
    @Test
    public void barFractionsTest() {
        double[] tmpFractions = ClusteringTableUtil.computeBarFractions(new int[] {7, 3, 1});
        Assertions.assertArrayEquals(new double[] {1.0, 3.0 / 7.0, 1.0 / 7.0}, tmpFractions, 1.0e-12);
        Assertions.assertArrayEquals(new double[] {1.0, 1.0}, ClusteringTableUtil.computeBarFractions(new int[] {2, 2}), 1.0e-12);
        Assertions.assertEquals(0, ClusteringTableUtil.computeBarFractions(new int[0]).length);
        Assertions.assertThrows(IllegalArgumentException.class, () -> ClusteringTableUtil.computeBarFractions(new int[] {3, 0}));
        Assertions.assertEquals(List.of(1.0, 2.0 / 3.0), ClusteringTableUtil.computeBarFractions(ClusteringTableUtilTest.createResult()));
    }
    //
    /**
     * The labels of the overview go from the longest to the shortest and contain the cluster number, the size and the
     * share in percent.
     */
    @Test
    public void overviewLabelsTest() {
        Assertions.assertArrayEquals(new String[] {"Cluster 3: 12 (5.17 %)", "3: 12 (5.17 %)", "3: 12", "12"},
                ClusteringTableUtil.createOverviewLabels(3, 12, 0.0517));
        List<String[]> tmpLabels = ClusteringTableUtil.createOverviewLabels(ClusteringTableUtilTest.createResult());
        Assertions.assertEquals(2, tmpLabels.size());
        Assertions.assertEquals("Cluster 1: 3 (60.00 %)", tmpLabels.get(0)[0]);
        Assertions.assertEquals("Cluster 2: 2 (40.00 %)", tmpLabels.get(1)[0]);
    }
    //
    /**
     * Tests the texts of copied cells: the share in percent with two decimal places as shown ("53.34 %" and not
     * 53.344768439108056), a descriptor value with three decimal places, integers without decimal places, and a value
     * without formatter as it is.
     */
    @Test
    public void copyTextTest() {
        Assertions.assertEquals("53.34 %", ClusteringTableUtil.formatPercentage(53.344768439108056));
        Assertions.assertEquals("", ClusteringTableUtil.formatPercentage(null));
        Assertions.assertEquals("53.34 %", ClusteringTableUtil.getCopyText(53.344768439108056,
                ClusteringTableUtil.formatPercentage(53.344768439108056)));
        Assertions.assertEquals("12", ClusteringTableUtil.getCopyText(12, null));
        Assertions.assertEquals("Molecule 1", ClusteringTableUtil.getCopyText("Molecule 1", null));
        Assertions.assertEquals("", ClusteringTableUtil.getCopyText(null, null));
        Assertions.assertEquals("1.235", ClusteringTableUtil.getCopyText(1.23456, FeatureTableUtil.formatCellValue(1.23456)));
        Assertions.assertEquals("12", ClusteringTableUtil.getCopyText(12, FeatureTableUtil.formatCellValue(12)));
    }
    //
    /**
     * The cluster choice of the histogram window lists the selected clusters in ascending order, all clusters if none is
     * selected, and the shown cluster in addition; after a change of the selection, the shown cluster stays if it is
     * still selected, otherwise the first selected cluster is shown; a new window starts with the cluster of the
     * selected row only if it is selected.
     */
    @Test
    public void clusterChoiceTest() {
        Assertions.assertEquals(List.of(2, 5), ClusteringTableUtil.getClusterChoiceNumbers(6, List.of(5, 2), 2));
        Assertions.assertEquals(List.of(1, 2, 3, 4), ClusteringTableUtil.getClusterChoiceNumbers(4, List.of(), 3));
        //a cluster shown on request (e.g. from the overview) is listed in addition
        Assertions.assertEquals(List.of(2, 4, 5), ClusteringTableUtil.getClusterChoiceNumbers(6, List.of(2, 5), 4));
        //numbers outside the clusters are ignored
        Assertions.assertEquals(List.of(1, 2), ClusteringTableUtil.getClusterChoiceNumbers(2, List.of(7), 0));
        Assertions.assertEquals(List.of(), ClusteringTableUtil.getClusterChoiceNumbers(0, List.of(), 0));
        Assertions.assertEquals(5, ClusteringTableUtil.getShownClusterAfterSelectionChange(6, List.of(2, 5), 5));
        Assertions.assertEquals(2, ClusteringTableUtil.getShownClusterAfterSelectionChange(6, List.of(5, 2), 4));
        Assertions.assertEquals(4, ClusteringTableUtil.getShownClusterAfterSelectionChange(6, List.of(), 4));
        Assertions.assertEquals(0, ClusteringTableUtil.getShownClusterAfterSelectionChange(0, List.of(), 0));
        Assertions.assertEquals(3, ClusteringTableUtil.getInitialHistogramCluster(6, List.of(3, 4), null));
        Assertions.assertEquals(4, ClusteringTableUtil.getInitialHistogramCluster(6, List.of(3, 4), 4));
        Assertions.assertEquals(3, ClusteringTableUtil.getInitialHistogramCluster(6, List.of(3, 4), 1));
        Assertions.assertEquals(6, ClusteringTableUtil.getInitialHistogramCluster(6, List.of(), 6));
        Assertions.assertEquals(1, ClusteringTableUtil.getInitialHistogramCluster(6, List.of(), null));
        Assertions.assertEquals(1, ClusteringTableUtil.getInitialHistogramCluster(0, List.of(), null));
    }
    //
    /**
     * The tab of selected clusters holds the given molecule objects (no copies) of these clusters in the order of the
     * rows, without molecules that could not be clustered; its title names up to three clusters.
     */
    @Test
    public void moleculesOfClustersTest() {
        List<MoleculeDataModel> tmpMolecules = ClusteringTestUtil.createMolecules(6);
        ClusteringResult tmpResult = ClusteringTableUtilTest.createResult();
        List<MoleculeDataModel> tmpCluster2 = ClusteringTableUtil.getMoleculesOfClusters(tmpMolecules, tmpResult, List.of(2));
        Assertions.assertEquals(2, tmpCluster2.size());
        Assertions.assertSame(tmpMolecules.get(1), tmpCluster2.get(0));
        Assertions.assertSame(tmpMolecules.get(4), tmpCluster2.get(1));
        List<MoleculeDataModel> tmpBoth = ClusteringTableUtil.getMoleculesOfClusters(tmpMolecules, tmpResult, List.of(2, 1));
        //row 3 was not clustered
        Assertions.assertEquals(List.of(tmpMolecules.get(0), tmpMolecules.get(1), tmpMolecules.get(2), tmpMolecules.get(4),
                tmpMolecules.get(5)), tmpBoth);
        for (MoleculeDataModel tmpMolecule : tmpBoth) {
            Assertions.assertTrue(tmpMolecules.stream().anyMatch(aMolecule -> aMolecule == tmpMolecule));
        }
        Assertions.assertEquals(List.of(), ClusteringTableUtil.getMoleculesOfClusters(tmpMolecules, tmpResult, List.of()));
        Assertions.assertEquals(List.of(), ClusteringTableUtil.getMoleculesOfClusters(tmpMolecules, tmpResult, List.of(3)));
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> ClusteringTableUtil.getMoleculesOfClusters(ClusteringTestUtil.createMolecules(5), tmpResult, List.of(1)));
        Assertions.assertEquals("Molecules - Cluster 2", ClusteringTableUtil.createClusterMoleculesTabTitle(List.of(2)));
        Assertions.assertEquals("Molecules - Clusters 2, 5", ClusteringTableUtil.createClusterMoleculesTabTitle(List.of(2, 5)));
        Assertions.assertEquals("Molecules - Clusters 1, 2, 3", ClusteringTableUtil.createClusterMoleculesTabTitle(List.of(1, 2, 3)));
        Assertions.assertEquals("Molecules - 7 clusters", ClusteringTableUtil.createClusterMoleculesTabTitle(List.of(1, 2, 3, 4, 5, 6, 7)));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ClusteringTableUtil.createClusterMoleculesTabTitle(List.of()));
    }
    //
    /**
     * The molecules of a cluster for its overview: the representative first, then descending similarity to the
     * representative with the measure of the kernel of the run (see {@link ClusterSimilarity}), ties by row index; the
     * order of the rows does not matter. With a stub algorithm, the min-max scaled values are compared: in cluster 1
     * (rows 0, 2, 5, representative 2), row 5 is closer to the representative than row 0, although it comes later.
     */
    @Test
    public void clusterMoleculesOrderTest() {
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createMatrix(FeatureType.CONTINUOUS,
                new float[] {0.0f, 0.0f},
                new float[] {1.0f, 1.0f},
                new float[] {0.5f, 0.5f},
                new float[] {0.0f, 1.0f},
                new float[] {1.0f, 0.9f},
                new float[] {0.6f, 0.5f});
        ClusteringRun tmpRun = ClusteringTestUtil.createRun(new StubClusteringAlgorithm(new int[] {2}, -1), tmpMatrix,
                new int[] {1, 0, 1, -1, 0, 1}, 2, new int[] {4, 2});
        List<MoleculeDataModel> tmpMolecules = tmpRun.getMolecules();
        List<ClusterSummary> tmpSummaries = tmpRun.getResult().getClusterSummaries();
        Assertions.assertEquals(List.of(tmpMolecules.get(2), tmpMolecules.get(5), tmpMolecules.get(0)),
                ClusteringTableUtil.getClusterMolecules(tmpRun, tmpSummaries.get(0)));
        Assertions.assertEquals(List.of(tmpMolecules.get(4), tmpMolecules.get(1)),
                ClusteringTableUtil.getClusterMolecules(tmpRun, tmpSummaries.get(1)));
        //both kernels on a run with known vectors: rows 1, 2 and 5 have the same vector after the contrast enhancement
        for (IClusteringAlgorithm tmpAlgorithm : new IClusteringAlgorithm[] {new Art2aCosineClustering(), new Art2aEuclidClustering()}) {
            ClusteringRun tmpKnownRun = ClusteringTestUtil.createRun(tmpAlgorithm, ClusteringTestUtil.createMatrix(FeatureType.CONTINUOUS,
                    new float[] {1.0f, 1.0f, 0.0f},
                    new float[] {1.0f, 0.0f, 0.0f},
                    new float[] {1.0f, 0.2f, 0.0f},
                    new float[] {0.0f, 0.0f, 1.0f},
                    new float[] {0.0f, 0.0f, 0.0f},
                    new float[] {1.0f, 0.0f, 0.1f}), new int[] {0, 0, 0, 1, -1, 0}, 2, new int[] {5, 3});
            List<MoleculeDataModel> tmpKnownMolecules = tmpKnownRun.getMolecules();
            Assertions.assertEquals(List.of(tmpKnownMolecules.get(5), tmpKnownMolecules.get(1), tmpKnownMolecules.get(2), tmpKnownMolecules.get(0)),
                    ClusteringTableUtil.getClusterMolecules(tmpKnownRun, tmpKnownRun.getResult().getClusterSummary(0)), tmpAlgorithm.getName());
        }
    }
}
