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

import de.unijena.cheminf.mortar.model.clustering.algorithm.AbstractArt2aClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aCosineClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aEuclidClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.clustering.algorithm.StepDirection;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureFilter;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeaturePreprocessing;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureTransformation;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureType;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.List;
import java.util.Locale;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.IntStream;

/**
 * Tests the clustering of a run that is prepared once (see {@link RunClustering}, review findings S5 and N1): the
 * prepared clustering gives the same results as the algorithm called for every resolution, also concurrently; it is
 * prepared once per run, also for its steps and scans; rows without any calculated value are not clustered; and a run
 * of identical rows, which gives no cluster, can be stepped and scanned.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
class RunClusteringTest {
    //<editor-fold desc="private static final class CountingCosineClustering" defaultstate="collapsed">
    /**
     * ART-2A cosine clustering that counts its preparations, also those of its copies.
     */
    private static final class CountingCosineClustering extends Art2aCosineClustering {
        /**
         * Number of preparations of this instance and its copies.
         */
        private final AtomicInteger numberOfPreparations;
        //
        /**
         * Constructor.
         *
         * @param aCounter counter shared with the copies
         */
        private CountingCosineClustering(AtomicInteger aCounter) {
            super();
            this.numberOfPreparations = aCounter;
        }
        //
        @Override
        public PreparedClustering prepare(FeatureMatrix aPreparedMatrix) throws Exception {
            this.numberOfPreparations.incrementAndGet();
            return super.prepare(aPreparedMatrix);
        }
        //
        @Override
        protected AbstractArt2aClustering createNewInstance() {
            return new CountingCosineClustering(this.numberOfPreparations);
        }
    }
    //</editor-fold>
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    RunClusteringTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Tests that the prepared clustering of both kernels gives exactly the results of the algorithm for every step of
     * its scale, also when the steps are clustered concurrently.
     *
     * @throws Exception if a clustering fails
     */
    @Test
    void testPreparedEqualsDirectClustering() throws Exception {
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createRandomMatrix(150, 12, 7L);
        for (IClusteringAlgorithm tmpAlgorithm : List.of(new Art2aCosineClustering(), new Art2aEuclidClustering())) {
            IClusteringAlgorithm.PreparedClustering tmpPrepared = tmpAlgorithm.prepare(tmpMatrix);
            List<Double> tmpSteps = tmpAlgorithm.getResolutionScale().getSteps();
            List<ClusteringResult> tmpConcurrent = tmpSteps.parallelStream().map(aStep -> {
                try {
                    return tmpPrepared.cluster(aStep, () -> false);
                } catch (Exception anException) {
                    throw new IllegalStateException(anException);
                }
            }).toList();
            for (int i = 0; i < tmpSteps.size(); i++) {
                ClusteringResult tmpDirect = tmpAlgorithm.cluster(tmpMatrix, tmpSteps.get(i), () -> false);
                for (ClusteringResult tmpResult : List.of(tmpPrepared.cluster(tmpSteps.get(i), () -> false), tmpConcurrent.get(i))) {
                    Assertions.assertArrayEquals(tmpDirect.getLabels(), tmpResult.getLabels(), tmpAlgorithm.getName() + " " + tmpSteps.get(i));
                    Assertions.assertArrayEquals(tmpDirect.getRepresentativeRows(), tmpResult.getRepresentativeRows());
                    Assertions.assertEquals(tmpDirect.getNumberOfEpochs(), tmpResult.getNumberOfEpochs());
                    Assertions.assertEquals(tmpDirect.isConverged(), tmpResult.isConverged());
                }
            }
            Assertions.assertThrows(IllegalArgumentException.class, () -> tmpPrepared.cluster(1.0, () -> false));
        }
    }
    //
    /**
     * Tests that a run is prepared once for its first result, its steps and a range scan.
     *
     * @throws Exception if a clustering fails
     */
    @Test
    void testRunIsPreparedOnce() throws Exception {
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createRandomMatrix(80, 6, 3L);
        AtomicInteger tmpCounter = new AtomicInteger();
        CountingCosineClustering tmpAlgorithm = new CountingCosineClustering(tmpCounter);
        RunClustering tmpClustering = RunClustering.create(tmpAlgorithm, tmpMatrix, tmpMatrix);
        ClusteringRun tmpRun = new ClusteringRun(tmpMatrix, tmpMatrix, List.of(), RunClusteringTest.createPreprocessing(), tmpAlgorithm, null,
                tmpClustering.cluster(0.1, () -> false));
        tmpRun.adoptClustering(tmpClustering);
        Assertions.assertEquals(1, tmpCounter.get());
        ClusteringRun tmpStepRun = tmpRun;
        for (int k = 0; k < 10 && tmpStepRun.canStep(StepDirection.FINER); k++) {
            ResolutionStepResult tmpStep = tmpStepRun.step(StepDirection.FINER, () -> false);
            if (!tmpStep.isChanged()) {
                break;
            }
            tmpStepRun = tmpStepRun.withResult(tmpStep.result());
        }
        ParameterScan.scanRange(tmpRun, ParameterScan.getDefaultRangeValues(tmpRun.getResolutionScale()), () -> false, null, null);
        Assertions.assertEquals(1, tmpCounter.get());
        //a run without adopted clustering prepares it on first use, once
        ClusteringRun tmpOtherRun = new ClusteringRun(tmpMatrix, tmpMatrix, List.of(), RunClusteringTest.createPreprocessing(), tmpAlgorithm,
                null, tmpRun.getResult());
        ParameterScan.scanRange(tmpOtherRun, ParameterScan.getDefaultRangeValues(tmpOtherRun.getResolutionScale()), () -> false, null, null);
        Assertions.assertEquals(2, tmpCounter.get());
    }
    //
    /**
     * Tests that rows without any calculated value are not clustered and that the other rows get the result of their
     * clustering without these rows (review finding N1).
     *
     * @throws Exception if a clustering fails
     */
    @Test
    void testRowsWithoutValuesAreNotClustered() throws Exception {
        FeatureMatrix tmpValues = ClusteringTestUtil.createRandomMatrix(40, 4, 11L);
        float[][] tmpRawRows = new float[42][];
        int[] tmpValueRows = IntStream.range(0, 42).filter(i -> i != 5 && i != 30).toArray();
        for (int k = 0; k < tmpValueRows.length; k++) {
            tmpRawRows[tmpValueRows[k]] = new float[] {tmpValues.getValue(k, 0), tmpValues.getValue(k, 1), tmpValues.getValue(k, 2), tmpValues.getValue(k, 3)};
        }
        tmpRawRows[5] = new float[] {Float.NaN, Float.NaN, Float.NaN, Float.NaN};
        tmpRawRows[30] = new float[] {Float.NaN, Float.NaN, Float.NaN, Float.NaN};
        FeatureMatrix tmpRaw = ClusteringTestUtil.createMatrix(FeatureType.CONTINUOUS, tmpRawRows);
        FeatureMatrix tmpPrepared = RunClusteringTest.createPreprocessing().apply(tmpRaw).filteredMatrix();
        Assertions.assertArrayEquals(tmpValueRows, RunClustering.getRowsWithValues(tmpRaw));
        for (IClusteringAlgorithm tmpAlgorithm : List.of(new Art2aCosineClustering(), new Art2aEuclidClustering())) {
            RunClustering tmpClustering = RunClustering.create(tmpAlgorithm, tmpRaw, tmpPrepared);
            Assertions.assertEquals(2, tmpClustering.getNumberOfRowsWithoutValues());
            double tmpResolution = tmpAlgorithm.getResolutionScale().getSteps().getLast();
            ClusteringResult tmpResult = tmpClustering.cluster(tmpResolution, () -> false);
            ClusteringResult tmpWithoutThem = tmpAlgorithm.cluster(tmpPrepared.selectRows(tmpValueRows), tmpResolution, () -> false);
            Assertions.assertEquals(ClusteringResult.UNCLUSTERED_LABEL, tmpResult.getLabel(5));
            Assertions.assertEquals(ClusteringResult.UNCLUSTERED_LABEL, tmpResult.getLabel(30));
            Assertions.assertEquals(2 + tmpWithoutThem.getNumberOfUnclusteredRows(), tmpResult.getNumberOfUnclusteredRows());
            Assertions.assertEquals(tmpWithoutThem.getNumberOfClusters(), tmpResult.getNumberOfClusters());
            for (int k = 0; k < tmpValueRows.length; k++) {
                Assertions.assertEquals(tmpWithoutThem.getLabel(k), tmpResult.getLabel(tmpValueRows[k]));
            }
            for (int c = 0; c < tmpResult.getNumberOfClusters(); c++) {
                Assertions.assertEquals(tmpValueRows[tmpWithoutThem.getRepresentativeRow(c)], tmpResult.getRepresentativeRow(c));
            }
        }
    }
    //
    /**
     * Tests a run of identical rows (review suspicion U1): the kernels give no cluster and every row is unclustered; the
     * steps report no change and the range scan and the target search end without exception.
     *
     * @throws Exception if a clustering fails
     */
    @Test
    void testIdenticalRows() throws Exception {
        float[][] tmpRows = new float[10][];
        for (int i = 0; i < tmpRows.length; i++) {
            tmpRows[i] = new float[] {1.0f, 2.0f, 3.0f};
        }
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createMatrix(FeatureType.CONTINUOUS, tmpRows);
        for (IClusteringAlgorithm tmpAlgorithm : List.of(new Art2aCosineClustering(), new Art2aEuclidClustering())) {
            ClusteringResult tmpResult = tmpAlgorithm.cluster(tmpMatrix, tmpAlgorithm.getResolutionScale().getBaseValue(), () -> false);
            Assertions.assertEquals(0, tmpResult.getNumberOfClusters());
            Assertions.assertEquals(10, tmpResult.getNumberOfUnclusteredRows());
            ClusteringRun tmpRun = new ClusteringRun(tmpMatrix, tmpMatrix, List.of(), RunClusteringTest.createPreprocessing(), tmpAlgorithm, null,
                    tmpResult);
            for (StepDirection tmpDirection : StepDirection.values()) {
                if (tmpRun.canStep(tmpDirection)) {
                    Assertions.assertFalse(tmpRun.step(tmpDirection, () -> false).isChanged(), tmpAlgorithm.getName() + " " + tmpDirection);
                }
            }
            ParameterScan.RangeScanResult tmpScan = ParameterScan.scanRange(tmpRun, ParameterScan.getDefaultRangeValues(tmpRun.getResolutionScale()),
                    () -> false, null, null);
            Assertions.assertTrue(tmpScan.entries().stream().allMatch(anEntry -> anEntry.numberOfClusters() == 0));
            ParameterScan.TargetSearchResult tmpSearch = ParameterScan.searchForNumberOfClusters(tmpRun, 3, () -> false, null, null);
            Assertions.assertFalse(tmpSearch.isExact());
        }
    }
    //
    /**
     * Tests the lower bound of the offset of the contrast enhancement (review finding N10).
     */
    @Test
    void testOffsetBound() {
        Assertions.assertTrue(AbstractArt2aClustering.isValidOffsetForContrastEnhancement(AbstractArt2aClustering.MINIMUM_OFFSET_FOR_CONTRAST_ENHANCEMENT));
        Assertions.assertTrue(AbstractArt2aClustering.isValidOffsetForContrastEnhancement(1.0));
        Assertions.assertFalse(AbstractArt2aClustering.isValidOffsetForContrastEnhancement(1.0e-7));
        Assertions.assertFalse(AbstractArt2aClustering.isValidOffsetForContrastEnhancement(0.0));
        Assertions.assertFalse(AbstractArt2aClustering.isValidOffsetForContrastEnhancement(Double.POSITIVE_INFINITY));
        Assertions.assertFalse(AbstractArt2aClustering.isValidOffsetForContrastEnhancement(Double.NaN));
    }
    //
    /**
     * Returns a preprocessing without transformation and correlation filter that keeps columns with missing values.
     *
     * @return preprocessing
     */
    private static FeaturePreprocessing createPreprocessing() {
        return new FeaturePreprocessing(FeatureTransformation.NONE, FeatureTransformation.NONE, 1.0, false, 0.95,
                FeatureFilter.CorrelationMethod.SPEARMAN);
    }
}
