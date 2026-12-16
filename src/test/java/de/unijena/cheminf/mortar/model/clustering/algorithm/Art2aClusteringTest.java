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

package de.unijena.cheminf.mortar.model.clustering.algorithm;

import de.unijena.cheminf.mortar.model.clustering.ClusteringInputException;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.clustering.ClusteringTestUtil;
import de.unijena.cheminf.mortar.model.clustering.art2a.Art2aEuclidKernel;
import de.unijena.cheminf.mortar.model.clustering.art2a.Art2aEuclidResult;
import de.unijena.cheminf.mortar.model.clustering.art2a.Art2aKernel;
import de.unijena.cheminf.mortar.model.clustering.art2a.Art2aResult;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureType;
import de.unijena.cheminf.mortar.preference.PreferenceUtil;

import javafx.beans.property.Property;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Set;
import java.util.concurrent.CancellationException;
import java.util.concurrent.atomic.AtomicInteger;

/**
 * Tests for {@link Art2aCosineClustering} and {@link Art2aEuclidClustering}: separation of two groups, identity with
 * the kernels called directly, rows that cannot be clustered, representatives, cancellation and settings. Partly taken
 * over from the tests of the previous Art2aClusterer.
 *
 * @author Manuel Schauer
 */
class Art2aClusteringTest {
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    Art2aClusteringTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Returns new instances of both algorithms.
     *
     * @return cosine and Euclid algorithm
     */
    private static List<AbstractArt2aClustering> createAlgorithms() {
        return List.of(new Art2aCosineClustering(), new Art2aEuclidClustering());
    }
    //
    /**
     * Returns the partition of the given labels as set of sets of row indices, independent of the numbering.
     *
     * @param aLabels labels, -1 for rows without cluster
     * @return partition
     */
    private static Set<Set<Integer>> getPartition(int[] aLabels) {
        int tmpMaximum = Arrays.stream(aLabels).max().orElse(-1);
        Set<Set<Integer>> tmpPartition = new HashSet<>();
        for (int k = 0; k <= tmpMaximum; k++) {
            Set<Integer> tmpCluster = new HashSet<>();
            for (int i = 0; i < aLabels.length; i++) {
                if (aLabels[i] == k) {
                    tmpCluster.add(i);
                }
            }
            tmpPartition.add(tmpCluster);
        }
        return tmpPartition;
    }
    //
    /**
     * Tests that both kernels separate two disjoint groups of 10 rows each.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void testTwoGroupsAreSeparated() throws Exception {
        for (AbstractArt2aClustering tmpAlgorithm : Art2aClusteringTest.createAlgorithms()) {
            ClusteringResult tmpResult = tmpAlgorithm.cluster(ClusteringTestUtil.createTwoGroupMatrix(), 0.5, () -> false);
            int[] tmpLabels = tmpResult.getLabels();
            Assertions.assertEquals(2, tmpResult.getNumberOfClusters(), tmpAlgorithm.getName());
            Assertions.assertFalse(tmpResult.isClusterLimitReached());
            Assertions.assertFalse(tmpResult.isCancelled());
            Assertions.assertEquals(0, tmpResult.getNumberOfUnclusteredRows());
            Assertions.assertEquals(1, Arrays.stream(tmpLabels, 0, 10).distinct().count());
            Assertions.assertEquals(1, Arrays.stream(tmpLabels, 10, 20).distinct().count());
            Assertions.assertNotEquals(tmpLabels[0], tmpLabels[10]);
            Assertions.assertEquals(tmpAlgorithm.getName(), tmpResult.getAlgorithmName());
            Assertions.assertEquals(0.5, tmpResult.getResolution());
        }
    }
    //
    /**
     * Tests that the result is the one of the kernel called directly as in the previous MORTAR clustering (same
     * partition, epochs, convergence), numbered by size, and that every representative is a member of its cluster.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void testIdenticalToKernelAndRepresentativesAreMembers() throws Exception {
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createRandomMatrix(150, 12, 7L);
        for (double tmpVigilance : new double[] {0.1, 0.3, 0.5, 0.7, 0.9}) {
            ClusteringResult tmpCosine = new Art2aCosineClustering().cluster(tmpMatrix, tmpVigilance, () -> false);
            Art2aResult tmpKernelCosine = new Art2aKernel(tmpMatrix.getDataCopy(), 1000, 10, 0.99f, 0.01f, 1.0f, 1L, true)
                    .getClusterResult((float) tmpVigilance, false);
            Assertions.assertEquals(tmpKernelCosine.getNumberOfDetectedClusters(), tmpCosine.getNumberOfClusters());
            Assertions.assertEquals(tmpKernelCosine.getNumberOfEpochs(), tmpCosine.getNumberOfEpochs());
            Assertions.assertEquals(tmpKernelCosine.isConverged(), tmpCosine.isConverged());
            int[] tmpKernelLabels = new int[tmpMatrix.getRowCount()];
            Arrays.fill(tmpKernelLabels, -1);
            for (int k = 0; k < tmpKernelCosine.getNumberOfDetectedClusters(); k++) {
                for (int tmpRow : tmpKernelCosine.getDataVectorIndicesOfCluster(k)) {
                    tmpKernelLabels[tmpRow] = k;
                }
            }
            Assertions.assertEquals(Art2aClusteringTest.getPartition(tmpKernelLabels), Art2aClusteringTest.getPartition(tmpCosine.getLabels()));
            ClusteringResult tmpEuclid = new Art2aEuclidClustering().cluster(tmpMatrix, tmpVigilance, () -> false);
            Art2aEuclidResult tmpKernelEuclid = new Art2aEuclidKernel(tmpMatrix.getDataCopy(), 1000, 10, 0.1f, 0.01f, 1.0f, 1L, true)
                    .getClusterResult((float) tmpVigilance, false);
            Assertions.assertEquals(tmpKernelEuclid.getNumberOfDetectedClusters(), tmpEuclid.getNumberOfClusters());
            Assertions.assertEquals(tmpKernelEuclid.getNumberOfEpochs(), tmpEuclid.getNumberOfEpochs());
            for (ClusteringResult tmpResult : List.of(tmpCosine, tmpEuclid)) {
                for (int k = 0; k < tmpResult.getNumberOfClusters(); k++) {
                    Assertions.assertEquals(k, tmpResult.getLabel(tmpResult.getRepresentativeRow(k)));
                    if (k > 0) {
                        Assertions.assertTrue(tmpResult.getClusterSize(k) <= tmpResult.getClusterSize(k - 1));
                    }
                }
            }
        }
    }
    //
    /**
     * Tests that a row whose values are all at the minimum of their columns (a vector of length zero after the scaling)
     * is not clustered.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void testZeroLengthRowIsNotClustered() throws Exception {
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createMatrix(FeatureType.CONTINUOUS,
                new float[] {0, 0, 0}, new float[] {1, 2, 0}, new float[] {2, 1, 3}, new float[] {1, 1, 1});
        for (AbstractArt2aClustering tmpAlgorithm : Art2aClusteringTest.createAlgorithms()) {
            ClusteringResult tmpResult = tmpAlgorithm.cluster(tmpMatrix, 0.5, () -> false);
            Assertions.assertEquals(ClusteringResult.UNCLUSTERED_LABEL, tmpResult.getLabel(0), tmpAlgorithm.getName());
            Assertions.assertEquals(1, tmpResult.getNumberOfUnclusteredRows());
            Assertions.assertEquals(3, tmpResult.getNumberOfClusteredRows());
        }
    }
    //
    /**
     * Tests the checks of the input: too few columns, invalid vigilance, cancellation before the start.
     */
    @Test
    void testInputChecksAndCancellationBeforeStart() {
        FeatureMatrix tmpOneColumn = ClusteringTestUtil.createMatrix(FeatureType.CONTINUOUS, new float[] {1}, new float[] {2});
        for (AbstractArt2aClustering tmpAlgorithm : Art2aClusteringTest.createAlgorithms()) {
            ClusteringInputException tmpException = Assertions.assertThrows(ClusteringInputException.class,
                    () -> tmpAlgorithm.cluster(tmpOneColumn, 0.5, () -> false));
            Assertions.assertTrue(tmpException.getMessage().contains("1"));
            Assertions.assertThrows(IllegalArgumentException.class, () -> tmpAlgorithm.cluster(ClusteringTestUtil.createTwoGroupMatrix(), 1.0, () -> false));
            Assertions.assertThrows(IllegalArgumentException.class, () -> tmpAlgorithm.cluster(ClusteringTestUtil.createTwoGroupMatrix(), 0.0, () -> false));
            Assertions.assertThrows(CancellationException.class, () -> tmpAlgorithm.cluster(ClusteringTestUtil.createTwoGroupMatrix(), 0.5, () -> true));
        }
    }
    //
    /**
     * Tests that a cancellation at the end of the first epoch returns the valid result of this epoch, marked as
     * cancelled and not converged, and that it equals the result of a run limited to one epoch.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void testCancellationAfterFirstEpochReturnsPartialResult() throws Exception {
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createRandomMatrix(200, 8, 3L);
        for (AbstractArt2aClustering tmpAlgorithm : Art2aClusteringTest.createAlgorithms()) {
            AtomicInteger tmpCalls = new AtomicInteger();
            //first and second call: checks before the start (algorithm and kernel); third call: end of the first epoch
            ClusteringResult tmpResult = tmpAlgorithm.cluster(tmpMatrix, 0.9, () -> tmpCalls.incrementAndGet() > 2);
            Assertions.assertTrue(tmpResult.isCancelled(), tmpAlgorithm.getName());
            Assertions.assertFalse(tmpResult.isConverged());
            Assertions.assertEquals(1, tmpResult.getNumberOfEpochs());
            Assertions.assertTrue(tmpResult.getNumberOfClusters() > 0);
            AbstractArt2aClustering tmpOneEpoch = (AbstractArt2aClustering) tmpAlgorithm.copy();
            tmpOneEpoch.maximumNumberOfEpochsProperty().set(1);
            ClusteringResult tmpOneEpochResult = tmpOneEpoch.cluster(tmpMatrix, 0.9, () -> false);
            Assertions.assertArrayEquals(tmpOneEpochResult.getLabels(), tmpResult.getLabels());
            Assertions.assertFalse(tmpOneEpochResult.isCancelled());
        }
    }
    //
    /**
     * Tests that the settings are used: a maximum of two clusters is reached on random data with a high vigilance, and
     * another seed gives a reproducible result.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void testSettingsAreUsed() throws Exception {
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createRandomMatrix(100, 6, 11L);
        for (AbstractArt2aClustering tmpAlgorithm : Art2aClusteringTest.createAlgorithms()) {
            tmpAlgorithm.maximumNumberOfClustersProperty().set(2);
            ClusteringResult tmpLimited = tmpAlgorithm.cluster(tmpMatrix, 0.9, () -> false);
            Assertions.assertTrue(tmpLimited.isClusterLimitReached(), tmpAlgorithm.getName());
            Assertions.assertTrue(tmpLimited.getNumberOfClusters() <= 2);
            tmpAlgorithm.restoreDefaultSettings();
            tmpAlgorithm.randomSeedProperty().set(5);
            Assertions.assertArrayEquals(tmpAlgorithm.cluster(tmpMatrix, 0.5, () -> false).getLabels(),
                    tmpAlgorithm.copy().cluster(tmpMatrix, 0.5, () -> false).getLabels());
        }
    }
    //
    /**
     * Tests the names, the default settings, their display names and tooltips, the preference restrictions, the copy
     * and the restoration of the defaults.
     */
    @Test
    void testSettings() {
        Art2aCosineClustering tmpCosine = new Art2aCosineClustering();
        Art2aEuclidClustering tmpEuclid = new Art2aEuclidClustering();
        Assertions.assertEquals("ART_2A_COSINE", tmpCosine.getName());
        Assertions.assertEquals("ART_2A_EUCLID", tmpEuclid.getName());
        Assertions.assertNotEquals(tmpCosine.getDisplayName(), tmpEuclid.getDisplayName());
        Assertions.assertEquals(0.99, tmpCosine.convergenceThresholdProperty().get());
        Assertions.assertEquals(0.1, tmpEuclid.convergenceThresholdProperty().get());
        for (AbstractArt2aClustering tmpAlgorithm : List.of(tmpCosine, tmpEuclid)) {
            Assertions.assertEquals(6, tmpAlgorithm.settingsProperties().size());
            PreferenceUtil.checkPropertiesForPreferenceRestrictions(tmpAlgorithm.settingsProperties());
            for (Property<?> tmpSetting : tmpAlgorithm.settingsProperties()) {
                Assertions.assertFalse(tmpAlgorithm.getSettingNameToDisplayNameMap().get(tmpSetting.getName()).isBlank());
                Assertions.assertFalse(tmpAlgorithm.getSettingNameToTooltipTextMap().get(tmpSetting.getName()).isBlank());
            }
            Assertions.assertEquals(1000, tmpAlgorithm.maximumNumberOfClustersProperty().get());
            Assertions.assertEquals(10, tmpAlgorithm.maximumNumberOfEpochsProperty().get());
            Assertions.assertEquals(0.01, tmpAlgorithm.learningParameterProperty().get());
            Assertions.assertEquals(1.0, tmpAlgorithm.offsetForContrastEnhancementProperty().get());
            Assertions.assertEquals(1, tmpAlgorithm.randomSeedProperty().get());
            tmpAlgorithm.maximumNumberOfClustersProperty().set(50);
            tmpAlgorithm.maximumNumberOfEpochsProperty().set(3);
            tmpAlgorithm.convergenceThresholdProperty().set(0.5);
            tmpAlgorithm.learningParameterProperty().set(0.2);
            tmpAlgorithm.offsetForContrastEnhancementProperty().set(2.0);
            tmpAlgorithm.randomSeedProperty().set(42);
            AbstractArt2aClustering tmpCopy = (AbstractArt2aClustering) tmpAlgorithm.copy();
            Assertions.assertNotSame(tmpAlgorithm, tmpCopy);
            Assertions.assertEquals(tmpAlgorithm.getClass(), tmpCopy.getClass());
            for (int i = 0; i < 6; i++) {
                Assertions.assertEquals(tmpAlgorithm.settingsProperties().get(i).getValue(), tmpCopy.settingsProperties().get(i).getValue());
            }
            tmpAlgorithm.restoreDefaultSettings();
            Assertions.assertEquals(50, tmpCopy.maximumNumberOfClustersProperty().get());
            Assertions.assertEquals(1000, tmpAlgorithm.maximumNumberOfClustersProperty().get());
            Assertions.assertEquals(1, tmpAlgorithm.randomSeedProperty().get());
        }
        Assertions.assertEquals(0.99, tmpCosine.convergenceThresholdProperty().get());
        Assertions.assertEquals(0.1, tmpEuclid.convergenceThresholdProperty().get());
        //the convergence threshold of the cosine kernel is a cosine in (0,1], the one of the Euclid kernel a distance
        Assertions.assertTrue(tmpCosine.isValidConvergenceThreshold(1.0));
        Assertions.assertFalse(tmpCosine.isValidConvergenceThreshold(1.5));
        Assertions.assertFalse(tmpCosine.isValidConvergenceThreshold(0.0));
        Assertions.assertTrue(tmpEuclid.isValidConvergenceThreshold(1.5));
        Assertions.assertFalse(tmpEuclid.isValidConvergenceThreshold(0.0));
    }
}
