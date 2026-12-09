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

import de.unijena.cheminf.mortar.model.clustering.FunctionStubClusteringAlgorithm.Outcome;
import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aCosineClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aEuclidClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.clustering.algorithm.ResolutionScale;
import de.unijena.cheminf.mortar.model.clustering.algorithm.StepDirection;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureFilter;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeaturePreprocessing;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureTransformation;
import de.unijena.cheminf.mortar.model.io.CsvTableWriter;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.StringWriter;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;
import java.util.Set;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.function.DoubleConsumer;
import java.util.function.DoubleFunction;

/**
 * Tests for {@link ParameterScan}, {@link ParameterScanTask} and the scan tasks of the {@link ClusteringService}: the
 * values of a range scan without drift, invalid ranges, the grid and the strategy of the target search (with a
 * non-monotone number of clusters and ties), cancellation at different points, the deterministic order of the entries
 * despite the parallel evaluation, identity with clusterings of the run and the table for the CSV export.
 *
 * @author Manuel Schauer
 */
class ParameterScanTest {
    /**
     * Number of rows of the test matrix of the stub algorithm.
     */
    private static final int ROW_COUNT = 400;
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    ParameterScanTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Returns the vigilance-like scale of the ART-2A algorithms.
     *
     * @return scale
     */
    private static ResolutionScale getArt2aScale() {
        return new Art2aCosineClustering().getResolutionScale();
    }
    //
    /**
     * Creates a run of the given algorithm on a random matrix, clustered at the base value of its scale.
     *
     * @param anAlgorithm algorithm
     * @param aRowCount number of rows
     * @return run
     * @throws Exception if the clustering fails
     */
    private static ClusteringRun createRun(IClusteringAlgorithm anAlgorithm, int aRowCount) throws Exception {
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createRandomMatrix(aRowCount, 5, 17L);
        FeaturePreprocessing tmpPreprocessing = new FeaturePreprocessing(FeatureTransformation.NONE, FeatureTransformation.NONE, 0.1, false,
                0.95, FeatureFilter.CorrelationMethod.SPEARMAN);
        return new ClusteringRun(tmpMatrix, tmpMatrix, List.of(), tmpPreprocessing, anAlgorithm, null,
                anAlgorithm.cluster(tmpMatrix, anAlgorithm.getResolutionScale().getBaseValue(), () -> false));
    }
    //
    /**
     * Creates a run of a stub algorithm with the given outcomes and hook.
     *
     * @param anOutcomeFunction outcome per resolution
     * @param aHook hook at the start of every clustering
     * @return run
     * @throws Exception if the clustering fails
     */
    private static ClusteringRun createStubRun(DoubleFunction<Outcome> anOutcomeFunction, DoubleConsumer aHook) throws Exception {
        return ParameterScanTest.createRun(new FunctionStubClusteringAlgorithm(anOutcomeFunction, aHook), ParameterScanTest.ROW_COUNT);
    }
    //
    /**
     * Returns the grid point index (resolution times 100) of a resolution of the search grid.
     *
     * @param aResolution resolution
     * @return grid point index
     */
    private static int toPercent(double aResolution) {
        return (int) Math.round(aResolution * 100.0);
    }
    //
    /**
     * Returns the resolutions of the given entries.
     *
     * @param anEntryList entries
     * @return resolutions in the order of the entries
     */
    private static List<Double> getResolutions(List<ParameterScan.ScanEntry> anEntryList) {
        return anEntryList.stream().map(ParameterScan.ScanEntry::resolution).toList();
    }
    //
    /**
     * Tests that the values of a range scan are calculated without floating point drift: every value is the double
     * closest to its decimal value, the end is included if it is reached exactly, and otherwise the last value below it
     * is the last value.
     */
    @Test
    void testRangeValuesWithoutDrift() {
        ResolutionScale tmpScale = ParameterScanTest.getArt2aScale();
        Assertions.assertEquals(List.of(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9), ParameterScan.getDefaultRangeValues(tmpScale));
        //a naive loop drifts
        Assertions.assertNotEquals(0.3, 0.1 + 0.1 + 0.1);
        List<Double> tmpValues = ParameterScan.getRangeValues(tmpScale, 0.01, 0.99, 0.01);
        Assertions.assertEquals(99, tmpValues.size());
        for (int i = 0; i < tmpValues.size(); i++) {
            Assertions.assertEquals(new BigDecimal(i + 1).movePointLeft(2).doubleValue(), tmpValues.get(i));
        }
        tmpValues = ParameterScan.getRangeValues(tmpScale, 0.05, 0.95, 0.05);
        Assertions.assertEquals(19, tmpValues.size());
        Assertions.assertEquals(0.15, tmpValues.get(2));
        Assertions.assertEquals(0.95, tmpValues.getLast());
        //the end is not reached exactly
        Assertions.assertEquals(0.9, ParameterScan.getRangeValues(tmpScale, 0.1, 0.95, 0.1).getLast());
        Assertions.assertEquals(List.of(0.3, 0.7), ParameterScan.getRangeValues(tmpScale, 0.3, 0.99, 0.4));
        //start equals end
        Assertions.assertEquals(List.of(0.5), ParameterScan.getRangeValues(tmpScale, 0.5, 0.5, 0.1));
        //step larger than the range
        Assertions.assertEquals(List.of(0.2), ParameterScan.getRangeValues(tmpScale, 0.2, 0.3, 0.5));
        //exactly the maximum number of values
        Assertions.assertEquals(ParameterScan.MAXIMUM_NUMBER_OF_RANGE_VALUES, ParameterScan.getRangeValues(tmpScale, 0.0005, 0.5, 0.0005).size());
        Assertions.assertEquals(0.5, ParameterScan.getRangeValues(tmpScale, 0.0005, 0.5, 0.0005).getLast());
    }
    //
    /**
     * Tests that invalid ranges are rejected with a message for the user.
     */
    @Test
    void testInvalidRanges() {
        ResolutionScale tmpScale = ParameterScanTest.getArt2aScale();
        //bounds of the scale are excluded
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScan.getRangeValues(tmpScale, 0.0, 0.9, 0.1));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScan.getRangeValues(tmpScale, 0.1, 1.0, 0.1));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScan.getRangeValues(tmpScale, -0.1, 0.9, 0.1));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScan.getRangeValues(tmpScale, Double.NaN, 0.9, 0.1));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScan.getRangeValues(tmpScale, 0.1, Double.POSITIVE_INFINITY, 0.1));
        //end before start
        IllegalArgumentException tmpException = Assertions.assertThrows(IllegalArgumentException.class,
                () -> ParameterScan.getRangeValues(tmpScale, 0.6, 0.5, 0.1));
        Assertions.assertTrue(tmpException.getMessage().contains("(0, 1)"), tmpException.getMessage());
        //step size
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScan.getRangeValues(tmpScale, 0.1, 0.9, 0.0));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScan.getRangeValues(tmpScale, 0.1, 0.9, -0.1));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScan.getRangeValues(tmpScale, 0.1, 0.9, Double.NaN));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScan.getRangeValues(tmpScale, 0.1, 0.9, Double.POSITIVE_INFINITY));
        //too many values, also for a tiny step whose number of values does not fit into an int
        tmpException = Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScan.getRangeValues(tmpScale, 0.0005, 0.5005, 0.0005));
        Assertions.assertTrue(tmpException.getMessage().contains("1001"), tmpException.getMessage());
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScan.getRangeValues(tmpScale, 0.1, 0.9, 1.0e-300));
        //explicit values
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScan.checkValues(tmpScale, List.of()));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScan.checkValues(tmpScale, List.of(0.5, 1.0)));
        Assertions.assertThrows(NullPointerException.class, () -> ParameterScan.checkValues(tmpScale, Collections.singletonList(null)));
    }
    //
    /**
     * Tests that a value in (0,1) as double that becomes 1 or 0 as the float the ART-2A kernels use (e.g. 0.99999999 or
     * 1e-50) is rejected with the message for the user before a clustering starts, for both kernels, and that the closest
     * values that stay in (0,1) as float are accepted and clustered.
     *
     * @throws Exception if a clustering fails
     */
    @Test
    void testValuesInvalidAsFloat() throws Exception {
        for (IClusteringAlgorithm tmpAlgorithm : List.of(new Art2aCosineClustering(), new Art2aEuclidClustering())) {
            ResolutionScale tmpScale = tmpAlgorithm.getResolutionScale();
            Assertions.assertEquals(1.0f, (float) 0.99999999);
            Assertions.assertEquals(0.0f, (float) 1.0e-50);
            Assertions.assertFalse(tmpScale.isValidValue(0.99999999));
            Assertions.assertFalse(tmpScale.isValidValue(1.0e-50));
            Assertions.assertTrue(tmpScale.isValidValue(0.9999999));
            Assertions.assertTrue(tmpScale.isValidValue(1.0e-40));
            //range scan (scan window): the message for the user, as for a value outside the bounds
            IllegalArgumentException tmpException = Assertions.assertThrows(IllegalArgumentException.class,
                    () -> ParameterScan.getRangeValues(tmpScale, 0.99999999, 0.99999999, 0.1));
            Assertions.assertTrue(tmpException.getMessage().contains("(0, 1)"), tmpException.getMessage());
            Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScan.getRangeValues(tmpScale, 1.0e-50, 0.5, 0.1));
            Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScan.checkValues(tmpScale, List.of(0.5, 0.99999999)));
            //a clustering of the run is rejected before the kernel
            ClusteringRun tmpRun = ParameterScanTest.createRun(tmpAlgorithm, 120);
            Assertions.assertThrows(IllegalArgumentException.class, () -> tmpRun.cluster(0.99999999, () -> false));
            //the closest valid value is clustered
            ParameterScan.RangeScanResult tmpResult = ParameterScan.scanRange(tmpRun,
                    ParameterScan.getRangeValues(tmpScale, 0.9999999, 0.9999999, 0.1), () -> false, null, null);
            Assertions.assertEquals(List.of(0.9999999), ParameterScanTest.getResolutions(tmpResult.entries()));
        }
    }
    //
    /**
     * Tests the grid of the target search and the maximum number of clusterings for scales with excluded and included
     * bounds, an unbounded scale and a scale that is finer at lower values.
     */
    @Test
    void testSearchGrid() {
        ResolutionScale tmpScale = ParameterScanTest.getArt2aScale();
        List<Double> tmpGrid = ParameterScan.getSearchGrid(tmpScale);
        Assertions.assertEquals(99, tmpGrid.size());
        for (int i = 0; i < tmpGrid.size(); i++) {
            Assertions.assertEquals(new BigDecimal(i + 1).movePointLeft(2).doubleValue(), tmpGrid.get(i));
            //the vigilance of the old target search was the float grid point / 100
            Assertions.assertEquals((float) (i + 1) / 100, (float) tmpGrid.get(i).doubleValue());
        }
        Assertions.assertEquals(9, ParameterScan.getMaximumNumberOfSearchClusterings(tmpScale));
        //the Euclid kernel searches around the range in which its number of clusters changes: 0.85 to 0.995 with a
        // spacing of 0.0005
        List<Double> tmpEuclidGrid = ParameterScan.getSearchGrid(new Art2aEuclidClustering().getResolutionScale());
        Assertions.assertEquals(291, tmpEuclidGrid.size());
        for (int i = 0; i < tmpEuclidGrid.size(); i++) {
            Assertions.assertEquals(new BigDecimal("0.85").add(new BigDecimal("0.0005").multiply(BigDecimal.valueOf(i))).doubleValue(),
                    tmpEuclidGrid.get(i));
        }
        Assertions.assertEquals(0.995, tmpEuclidGrid.getLast());
        Assertions.assertEquals(11, ParameterScan.getMaximumNumberOfSearchClusterings(new Art2aEuclidClustering().getResolutionScale()));
        ResolutionScale tmpInclusiveScale = new ResolutionScale("P", "T", "2", "8", "2", "2", 0.0, true, 10.0, true, false);
        List<Double> tmpInclusiveGrid = ParameterScan.getSearchGrid(tmpInclusiveScale);
        Assertions.assertEquals(101, tmpInclusiveGrid.size());
        Assertions.assertEquals(0.0, tmpInclusiveGrid.getFirst());
        Assertions.assertEquals(0.1, tmpInclusiveGrid.get(1));
        Assertions.assertEquals(10.0, tmpInclusiveGrid.getLast());
        Assertions.assertEquals(9, ParameterScan.getMaximumNumberOfSearchClusterings(tmpInclusiveScale));
        ResolutionScale tmpUnboundedScale = new ResolutionScale("P", "T", "1", "3", "1", "1", 0.0, false, Double.POSITIVE_INFINITY, false, true);
        List<Double> tmpUnboundedGrid = ParameterScan.getSearchGrid(tmpUnboundedScale);
        Assertions.assertEquals(101, tmpUnboundedGrid.size());
        Assertions.assertEquals(1.0, tmpUnboundedGrid.getFirst());
        Assertions.assertEquals(1.02, tmpUnboundedGrid.get(1));
        Assertions.assertEquals(3.0, tmpUnboundedGrid.getLast());
        ResolutionScale tmpSingleStepScale = new ResolutionScale("P", "T", "1", "1", "1", "1", 0.0, false, Double.POSITIVE_INFINITY, false, true);
        Assertions.assertEquals(List.of(1.0), ParameterScan.getSearchGrid(tmpSingleStepScale));
        Assertions.assertEquals(1, ParameterScan.getMaximumNumberOfSearchClusterings(tmpSingleStepScale));
    }
    //
    /**
     * Tests the entries of a range scan with the stub algorithm: values, numbers of clusters and singletons, largest
     * cluster and its share, unclustered rows, flags, the reported entries (all of them, in the order of completion) and
     * the progress, and that an entry can be applied to the run.
     *
     * @throws Exception if a clustering fails
     */
    @Test
    void testScanRangeEntries() throws Exception {
        //row count 400: c clusters, s singletons; the first non-singleton cluster takes the remaining rows
        ClusteringRun tmpRun = ParameterScanTest.createStubRun(aValue -> Outcome.of(ParameterScanTest.toPercent(aValue) / 10,
                ParameterScanTest.toPercent(aValue) / 30), aValue -> { });
        List<Double> tmpValues = ParameterScan.getDefaultRangeValues(tmpRun.getResolutionScale());
        List<ParameterScan.ScanEntry> tmpReported = Collections.synchronizedList(new ArrayList<>());
        List<Double> tmpProgress = Collections.synchronizedList(new ArrayList<>());
        ParameterScan.RangeScanResult tmpResult = ParameterScan.scanRange(tmpRun, tmpValues, () -> false, tmpReported::add, tmpProgress::add);
        Assertions.assertFalse(tmpResult.isCancelled());
        Assertions.assertEquals(tmpValues, tmpResult.values());
        Assertions.assertEquals(tmpValues, ParameterScanTest.getResolutions(tmpResult.entries()));
        Assertions.assertEquals(tmpResult.entries(), tmpReported.stream().sorted(Comparator.comparingDouble(ParameterScan.ScanEntry::resolution)).toList());
        Assertions.assertEquals(tmpValues.size() + 1, tmpProgress.size());
        Assertions.assertEquals(0.0, tmpProgress.getFirst());
        Assertions.assertEquals(1.0, tmpProgress.getLast());
        for (int i = 1; i < tmpProgress.size(); i++) {
            Assertions.assertTrue(tmpProgress.get(i) > tmpProgress.get(i - 1));
        }
        ParameterScan.ScanEntry tmpEntry = tmpResult.entries().get(6);
        Assertions.assertEquals(0.7, tmpEntry.resolution());
        Assertions.assertEquals(7, tmpEntry.numberOfClusters());
        Assertions.assertEquals(2, tmpEntry.numberOfSingletons());
        //2 singletons, 5 clusters of 2 rows, the remaining 388 rows in the first non-singleton cluster
        Assertions.assertEquals(390, tmpEntry.largestClusterSize());
        Assertions.assertEquals(390.0 / 400.0, tmpEntry.largestClusterShare());
        Assertions.assertEquals(0, tmpEntry.numberOfUnclusteredRows());
        Assertions.assertEquals(3, tmpEntry.numberOfEpochs());
        Assertions.assertTrue(tmpEntry.isConverged());
        Assertions.assertFalse(tmpEntry.isClusterLimitReached());
        //the complete result can be applied to the run without clustering again
        ClusteringRun tmpApplied = tmpRun.withResult(tmpEntry.result());
        Assertions.assertSame(tmpEntry.result(), tmpApplied.getResult());
        Assertions.assertEquals(0.7, tmpApplied.getResult().getResolution());
        //no cluster: only unclustered rows
        ParameterScan.ScanEntry tmpEmptyEntry = ParameterScan.ScanEntry.of(ClusteringResult.create(new int[] {-1, -1}, 0, new int[0], 0.5,
                "X", 1, true, false, false));
        Assertions.assertEquals(0, tmpEmptyEntry.largestClusterSize());
        Assertions.assertEquals(0.0, tmpEmptyEntry.largestClusterShare());
        Assertions.assertEquals(2, tmpEmptyEntry.numberOfUnclusteredRows());
    }
    //
    /**
     * Tests that the entries of a range scan are in the order of the values although the clusterings run in parallel and
     * the first values finish last, while the listener receives every entry as soon as it is finished.
     *
     * @throws Exception if a clustering fails
     */
    @Test
    void testScanRangeOrderIsDeterministic() throws Exception {
        //the smaller the value, the longer the clustering takes
        ClusteringRun tmpRun = ParameterScanTest.createStubRun(aValue -> Outcome.of(ParameterScanTest.toPercent(aValue), 0), aValue -> {
            try {
                Thread.sleep(100 - ParameterScanTest.toPercent(aValue));
            } catch (InterruptedException anException) {
                Thread.currentThread().interrupt();
            }
        });
        List<Double> tmpValues = ParameterScan.getRangeValues(tmpRun.getResolutionScale(), 0.05, 0.95, 0.05);
        for (int tmpRepetition = 0; tmpRepetition < 3; tmpRepetition++) {
            List<Double> tmpReported = Collections.synchronizedList(new ArrayList<>());
            ParameterScan.RangeScanResult tmpResult = ParameterScan.scanRange(tmpRun, tmpValues, () -> false,
                    anEntry -> tmpReported.add(anEntry.resolution()), null);
            Assertions.assertEquals(tmpValues, tmpReported.stream().sorted().toList());
            Assertions.assertEquals(tmpValues, ParameterScanTest.getResolutions(tmpResult.entries()));
        }
    }
    //
    /**
     * Tests that a range scan with ART-2A gives the same results as clustering the run at every value one after the
     * other, for both kernels.
     *
     * @throws Exception if a clustering fails
     */
    @Test
    void testScanRangeEqualsSequentialClusterings() throws Exception {
        for (IClusteringAlgorithm tmpAlgorithm : List.of(new Art2aCosineClustering(), new Art2aEuclidClustering())) {
            ClusteringRun tmpRun = ParameterScanTest.createRun(tmpAlgorithm, 120);
            List<Double> tmpValues = ParameterScan.getRangeValues(tmpRun.getResolutionScale(), 0.05, 0.95, 0.05);
            ParameterScan.RangeScanResult tmpResult = ParameterScan.scanRange(tmpRun, tmpValues, () -> false, null, null);
            Assertions.assertEquals(tmpValues.size(), tmpResult.entries().size());
            for (int i = 0; i < tmpValues.size(); i++) {
                ClusteringResult tmpSequential = tmpRun.cluster(tmpValues.get(i), () -> false);
                ClusteringResult tmpScanned = tmpResult.entries().get(i).result();
                Assertions.assertArrayEquals(tmpSequential.getLabels(), tmpScanned.getLabels());
                Assertions.assertArrayEquals(tmpSequential.getRepresentativeRows(), tmpScanned.getRepresentativeRows());
                Assertions.assertEquals(tmpSequential.getNumberOfEpochs(), tmpScanned.getNumberOfEpochs());
            }
            //the result at the base value is the kept result of the run
            double tmpBaseValue = tmpRun.getResolutionScale().getBaseValue();
            Assertions.assertSame(tmpRun.getResult(), ParameterScan.scanRange(tmpRun, List.of(tmpBaseValue), () -> false, null, null)
                    .entries().getFirst().result());
        }
    }
    //
    /**
     * Tests the cancellation of a range scan: before the start, during the scan (the values evaluated so far are
     * returned, in the order of the values), a clustering that is itself cancelled after an epoch (not added) and a
     * real ART-2A clustering cancelled after its first epoch.
     *
     * @throws Exception if a clustering fails
     */
    @Test
    void testScanRangeCancellation() throws Exception {
        //before the start: no entry, no exception
        ClusteringRun tmpRun = ParameterScanTest.createStubRun(aValue -> Outcome.of(3, 0), aValue -> { });
        List<Double> tmpValues = ParameterScan.getDefaultRangeValues(tmpRun.getResolutionScale());
        ParameterScan.RangeScanResult tmpResult = ParameterScan.scanRange(tmpRun, tmpValues, () -> true, null, null);
        Assertions.assertTrue(tmpResult.isCancelled());
        Assertions.assertTrue(tmpResult.entries().isEmpty());
        Assertions.assertEquals(tmpValues, tmpResult.values());
        //during the scan: cancelled as soon as a fixed number of clusterings has started, independent of the order in
        // which the parallel stream starts the values; every started clustering finishes (the stub does not query the
        // cancellation after its start), so at least this number of entries is recorded, and at most this number plus
        // the number of threads, far fewer than the values
        int tmpNumberOfStartsBeforeCancellation = 10;
        AtomicInteger tmpNumberOfStarts = new AtomicInteger();
        FunctionStubClusteringAlgorithm tmpAlgorithm = new FunctionStubClusteringAlgorithm(aValue -> Outcome.of(3, 0),
                aValue -> tmpNumberOfStarts.incrementAndGet());
        tmpRun = ParameterScanTest.createRun(tmpAlgorithm, ParameterScanTest.ROW_COUNT);
        //the clustering of the run at its base value is not part of the scan
        tmpNumberOfStarts.set(0);
        List<Double> tmpLongValues = ParameterScan.getRangeValues(tmpRun.getResolutionScale(), 0.001, 0.999, 0.001);
        List<Double> tmpReported = Collections.synchronizedList(new ArrayList<>());
        tmpResult = ParameterScan.scanRange(tmpRun, tmpLongValues, () -> tmpNumberOfStarts.get() >= tmpNumberOfStartsBeforeCancellation,
                anEntry -> tmpReported.add(anEntry.resolution()), null);
        Assertions.assertTrue(tmpResult.isCancelled());
        Assertions.assertTrue(tmpResult.entries().size() >= tmpNumberOfStartsBeforeCancellation, tmpResult.entries().toString());
        Assertions.assertTrue(tmpResult.entries().size() < tmpLongValues.size());
        List<Double> tmpEvaluated = ParameterScanTest.getResolutions(tmpResult.entries());
        Assertions.assertEquals(tmpReported.stream().sorted().toList(), tmpEvaluated);
        Assertions.assertEquals(tmpEvaluated.stream().sorted().toList(), tmpEvaluated);
        Assertions.assertTrue(tmpLongValues.containsAll(tmpEvaluated));
        //every recorded entry is a finished, not cancelled clustering
        Assertions.assertTrue(tmpResult.entries().stream().noneMatch(anEntry -> anEntry.result().isCancelled()));
        //a clustering cancelled after an epoch is not added, the others are
        tmpRun = ParameterScanTest.createStubRun(aValue -> new Outcome(3, 0, ParameterScanTest.toPercent(aValue) == 40, false), aValue -> { });
        tmpResult = ParameterScan.scanRange(tmpRun, tmpValues, () -> false, null, null);
        Assertions.assertTrue(tmpResult.isCancelled());
        Assertions.assertEquals(List.of(0.1, 0.2, 0.3, 0.5, 0.6, 0.7, 0.8, 0.9), ParameterScanTest.getResolutions(tmpResult.entries()));
        //real ART-2A, cancelled after the first epoch: queried before the clustering, at the start of the kernel and at the
        // end of every epoch; 0.905 is no step of either scale, so its result is not kept
        for (IClusteringAlgorithm tmpArt2a : List.of(new Art2aCosineClustering(), new Art2aEuclidClustering())) {
            ClusteringRun tmpArt2aRun = ParameterScanTest.createRun(tmpArt2a, 120);
            Assertions.assertTrue(tmpArt2aRun.cluster(0.905, () -> false).getNumberOfEpochs() > 1);
            AtomicInteger tmpQueries = new AtomicInteger();
            tmpResult = ParameterScan.scanRange(tmpArt2aRun, List.of(0.905), () -> tmpQueries.incrementAndGet() > 3, null, null);
            Assertions.assertTrue(tmpResult.isCancelled());
            Assertions.assertTrue(tmpResult.entries().isEmpty());
        }
    }
    //
    /**
     * Tests that a failing clustering ends the range scan with its exception.
     *
     * @throws Exception if the test run cannot be created
     */
    @Test
    void testScanRangeFailure() throws Exception {
        ClusteringRun tmpRun = ParameterScanTest.createStubRun(aValue -> new Outcome(3, 0, false, ParameterScanTest.toPercent(aValue) == 60),
                aValue -> { });
        List<Double> tmpValues = ParameterScan.getDefaultRangeValues(tmpRun.getResolutionScale());
        Assertions.assertThrows(ClusteringInputException.class, () -> ParameterScan.scanRange(tmpRun, tmpValues, () -> false, null, null));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScan.scanRange(tmpRun, List.of(0.5, 1.5), () -> false, null, null));
    }
    //
    /**
     * Tests the target search with a strictly monotone number of clusters (resolution times 100): the order of
     * evaluation of the bisection as in the previous MORTAR clustering, the exact hit and the progress.
     *
     * @throws Exception if a clustering fails
     */
    @Test
    void testTargetSearchMonotone() throws Exception {
        FunctionStubClusteringAlgorithm tmpAlgorithm = new FunctionStubClusteringAlgorithm(aValue -> Outcome.of(ParameterScanTest.toPercent(aValue), 0),
                aValue -> { });
        ClusteringRun tmpRun = ParameterScanTest.createRun(tmpAlgorithm, ParameterScanTest.ROW_COUNT);
        List<Double> tmpProgress = Collections.synchronizedList(new ArrayList<>());
        List<ParameterScan.ScanEntry> tmpReported = Collections.synchronizedList(new ArrayList<>());
        ParameterScan.TargetSearchResult tmpResult = ParameterScan.searchForNumberOfClusters(tmpRun, 37, () -> false, tmpReported::add,
                tmpProgress::add);
        Assertions.assertFalse(tmpResult.isCancelled());
        Assertions.assertTrue(tmpResult.isExact());
        Assertions.assertEquals(0.37, tmpResult.bestEntry().resolution());
        //ends, then 0.50, 0.25, 0.37 (grid indices 1..99, middle (lower + upper) / 2)
        Assertions.assertEquals(List.of(0.01, 0.99, 0.5, 0.25, 0.37), ParameterScanTest.getResolutions(tmpResult.entries()));
        //the two ends are reported in the order of completion
        Assertions.assertEquals(Set.copyOf(tmpResult.entries().subList(0, 2)), Set.copyOf(tmpReported.subList(0, 2)));
        Assertions.assertEquals(tmpResult.entries().subList(2, 5), tmpReported.subList(2, 5));
        Assertions.assertEquals(List.of(0.01, 0.25, 0.37, 0.5, 0.99), ParameterScanTest.getResolutions(tmpResult.getEntriesByResolution()));
        Assertions.assertEquals(0.0, tmpProgress.getFirst());
        Assertions.assertEquals(1.0, tmpProgress.getLast());
        for (int i = 1; i < tmpProgress.size(); i++) {
            Assertions.assertTrue(tmpProgress.get(i) >= tmpProgress.get(i - 1));
        }
        //every target between the ends is hit exactly with at most 9 clusterings
        for (int tmpTarget = 2; tmpTarget <= 98; tmpTarget++) {
            tmpResult = ParameterScan.searchForNumberOfClusters(tmpRun, tmpTarget, () -> false, null, null);
            Assertions.assertTrue(tmpResult.isExact(), "target " + tmpTarget);
            Assertions.assertEquals(tmpTarget, ParameterScanTest.toPercent(tmpResult.bestEntry().resolution()));
            Assertions.assertTrue(tmpResult.entries().size() <= ParameterScan.getMaximumNumberOfSearchClusterings(tmpRun.getResolutionScale()));
        }
        //target at or below the coarse end, at or above the fine end: the search ends after the two ends
        for (int tmpTarget : new int[] {1, 99, 150}) {
            tmpResult = ParameterScan.searchForNumberOfClusters(tmpRun, tmpTarget, () -> false, null, null);
            Assertions.assertEquals(List.of(0.01, 0.99), ParameterScanTest.getResolutions(tmpResult.entries()));
            Assertions.assertEquals(tmpTarget == 150 ? 0.99 : tmpTarget / 100.0, tmpResult.bestEntry().resolution());
            Assertions.assertEquals(tmpTarget != 150, tmpResult.isExact());
        }
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScan.searchForNumberOfClusters(tmpRun, 0, () -> false, null, null));
    }
    //
    /**
     * Tests the target search with a non-monotone number of clusters: the bisection misses a resolution with the target,
     * the best entry is chosen among all clusterings, and ties are decided by the fewer singletons and then by the finer
     * resolution.
     *
     * @throws Exception if a clustering fails
     */
    @Test
    void testTargetSearchNonMonotone() throws Exception {
        //counts rise with the resolution, but 0.50 is a dip with 20 clusters, and 0.80 has the target 30, which the
        // bisection never visits
        DoubleFunction<Outcome> tmpFunction = aValue -> switch (ParameterScanTest.toPercent(aValue)) {
            case 50 -> Outcome.of(20, 0);
            case 80 -> Outcome.of(30, 0);
            default -> Outcome.of(ParameterScanTest.toPercent(aValue), 0);
        };
        ClusteringRun tmpRun = ParameterScanTest.createStubRun(tmpFunction, aValue -> { });
        ParameterScan.TargetSearchResult tmpResult = ParameterScan.searchForNumberOfClusters(tmpRun, 30, () -> false, null, null);
        //0.50 has fewer clusters than the target, so the bisection continues above it and ends at 0.51
        Assertions.assertEquals(List.of(0.01, 0.99, 0.5, 0.74, 0.62, 0.56, 0.53, 0.51), ParameterScanTest.getResolutions(tmpResult.entries()));
        Assertions.assertFalse(tmpResult.isExact());
        //deviations 29, 69, 10, 44, 32, 26, 23, 21: the best entry is not the last one
        Assertions.assertEquals(0.5, tmpResult.bestEntry().resolution());
        //tie of the deviation (0.50 with 8 and 0.74 with 12 clusters for the target 10): the fewer singletons win, here
        // the coarser entry
        tmpFunction = aValue -> switch (ParameterScanTest.toPercent(aValue)) {
            case 1 -> Outcome.of(1, 0);
            case 50 -> Outcome.of(8, 0);
            case 74 -> Outcome.of(12, 1);
            default -> Outcome.of(50, 0);
        };
        tmpResult = ParameterScan.searchForNumberOfClusters(ParameterScanTest.createStubRun(tmpFunction, aValue -> { }), 10, () -> false,
                null, null);
        Assertions.assertEquals(List.of(0.01, 0.99, 0.5, 0.74, 0.62, 0.56, 0.53, 0.51), ParameterScanTest.getResolutions(tmpResult.entries()));
        Assertions.assertEquals(0.5, tmpResult.bestEntry().resolution());
        Assertions.assertEquals(8, tmpResult.bestEntry().numberOfClusters());
        //tie of the deviation and the singletons: the finer resolution wins
        tmpFunction = aValue -> switch (ParameterScanTest.toPercent(aValue)) {
            case 1 -> Outcome.of(1, 0);
            case 50 -> Outcome.of(8, 1);
            case 74 -> Outcome.of(12, 1);
            default -> Outcome.of(50, 0);
        };
        tmpResult = ParameterScan.searchForNumberOfClusters(ParameterScanTest.createStubRun(tmpFunction, aValue -> { }), 10, () -> false,
                null, null);
        Assertions.assertEquals(0.74, tmpResult.bestEntry().resolution());
        Assertions.assertFalse(tmpResult.isExact());
        //a scale that is finer at lower values: the coarse end is the largest grid point
        ResolutionScale tmpReversedScale = new ResolutionScale("P", "T", "0.1", "0.9", "0.1", "0.1", 0.0, false, 1.0, false, false);
        FunctionStubClusteringAlgorithm tmpReversed = new FunctionStubClusteringAlgorithm(
                aValue -> Outcome.of(100 - ParameterScanTest.toPercent(aValue), 0), aValue -> { }, tmpReversedScale);
        tmpResult = ParameterScan.searchForNumberOfClusters(ParameterScanTest.createRun(tmpReversed, ParameterScanTest.ROW_COUNT), 63,
                () -> false, null, null);
        Assertions.assertEquals(List.of(0.99, 0.01), ParameterScanTest.getResolutions(tmpResult.entries()).subList(0, 2));
        Assertions.assertTrue(tmpResult.isExact());
        Assertions.assertEquals(0.37, tmpResult.bestEntry().resolution());
    }
    //
    /**
     * Tests the cancellation of a target search before the start, during the bisection and by a clustering that is
     * itself cancelled after an epoch.
     *
     * @throws Exception if a clustering fails
     */
    @Test
    void testTargetSearchCancellation() throws Exception {
        ClusteringRun tmpRun = ParameterScanTest.createStubRun(aValue -> Outcome.of(ParameterScanTest.toPercent(aValue), 0), aValue -> { });
        ParameterScan.TargetSearchResult tmpResult = ParameterScan.searchForNumberOfClusters(tmpRun, 37, () -> true, null, null);
        Assertions.assertTrue(tmpResult.isCancelled());
        Assertions.assertTrue(tmpResult.entries().isEmpty());
        Assertions.assertNull(tmpResult.bestEntry());
        Assertions.assertFalse(tmpResult.isExact());
        //cancelled while 0.25 is clustered: 0.25 is still finished, 0.37 is not started
        AtomicBoolean tmpIsCancelled = new AtomicBoolean(false);
        tmpRun = ParameterScanTest.createStubRun(aValue -> Outcome.of(ParameterScanTest.toPercent(aValue), 0), aValue -> {
            if (ParameterScanTest.toPercent(aValue) == 25) {
                tmpIsCancelled.set(true);
            }
        });
        tmpResult = ParameterScan.searchForNumberOfClusters(tmpRun, 37, tmpIsCancelled::get, null, null);
        Assertions.assertTrue(tmpResult.isCancelled());
        Assertions.assertEquals(List.of(0.01, 0.99, 0.5, 0.25), ParameterScanTest.getResolutions(tmpResult.entries()));
        Assertions.assertEquals(0.25, tmpResult.bestEntry().resolution());
        //the clustering at 0.25 is cancelled after an epoch: not added
        tmpRun = ParameterScanTest.createStubRun(aValue -> new Outcome(ParameterScanTest.toPercent(aValue), 0,
                ParameterScanTest.toPercent(aValue) == 25, false), aValue -> { });
        tmpResult = ParameterScan.searchForNumberOfClusters(tmpRun, 37, () -> false, null, null);
        Assertions.assertTrue(tmpResult.isCancelled());
        Assertions.assertEquals(List.of(0.01, 0.99, 0.5), ParameterScanTest.getResolutions(tmpResult.entries()));
        Assertions.assertEquals(0.5, tmpResult.bestEntry().resolution());
        //one end cancelled: the search ends after the ends
        tmpRun = ParameterScanTest.createStubRun(aValue -> new Outcome(ParameterScanTest.toPercent(aValue), 0,
                ParameterScanTest.toPercent(aValue) == 1, false), aValue -> { });
        tmpResult = ParameterScan.searchForNumberOfClusters(tmpRun, 37, () -> false, null, null);
        Assertions.assertTrue(tmpResult.isCancelled());
        Assertions.assertEquals(List.of(0.99), ParameterScanTest.getResolutions(tmpResult.entries()));
    }
    //
    /**
     * Tests the scan task: listeners, cancellation via the task before the start and during the scan, interruption of
     * the calling thread, the maximum number of clusterings and the factory methods of the service.
     *
     * @param aTempDir temporary settings directory of the service
     * @throws Exception if a clustering fails
     */
    @Test
    void testParameterScanTask(@TempDir Path aTempDir) throws Exception {
        ClusteringRun tmpRun = ParameterScanTest.createStubRun(aValue -> Outcome.of(ParameterScanTest.toPercent(aValue), 0), aValue -> { });
        ClusteringService tmpService = new ClusteringService(aTempDir.toString());
        ParameterScanTask<ParameterScan.RangeScanResult> tmpTask = tmpService.createRangeScanTask(tmpRun, 0.1, 0.9, 0.1);
        Assertions.assertEquals(9, tmpTask.getMaximumNumberOfClusterings());
        Assertions.assertSame(tmpRun, tmpTask.getRun());
        List<ParameterScan.ScanEntry> tmpReported = Collections.synchronizedList(new ArrayList<>());
        tmpTask.setEntryListener(tmpReported::add);
        List<Double> tmpProgress = Collections.synchronizedList(new ArrayList<>());
        tmpTask.setProgressListener(tmpProgress::add);
        ParameterScan.RangeScanResult tmpResult = tmpTask.call();
        Assertions.assertEquals(9, tmpResult.entries().size());
        Assertions.assertEquals(Set.copyOf(tmpResult.entries()), Set.copyOf(tmpReported));
        Assertions.assertEquals(1.0, tmpTask.getProgress());
        Assertions.assertEquals(1.0, tmpProgress.getLast());
        //cancelled before the start
        ParameterScanTask<ParameterScan.RangeScanResult> tmpCancelledTask = tmpService.createRangeScanTask(tmpRun, 0.1, 0.9, 0.1);
        tmpCancelledTask.cancel();
        Assertions.assertTrue(tmpCancelledTask.isCancelled());
        Assertions.assertTrue(tmpCancelledTask.call().isCancelled());
        //cancelled via the task during the scan (from the entry listener)
        ParameterScanTask<ParameterScan.TargetSearchResult> tmpSearchTask = tmpService.createTargetSearchTask(tmpRun, 37);
        Assertions.assertEquals(9, tmpSearchTask.getMaximumNumberOfClusterings());
        tmpSearchTask.setEntryListener(anEntry -> {
            if (ParameterScanTest.toPercent(anEntry.resolution()) == 50) {
                tmpSearchTask.cancel();
            }
        });
        ParameterScan.TargetSearchResult tmpSearchResult = tmpSearchTask.call();
        Assertions.assertTrue(tmpSearchResult.isCancelled());
        Assertions.assertEquals(List.of(0.01, 0.99, 0.5), ParameterScanTest.getResolutions(tmpSearchResult.entries()));
        //interruption of the calling thread
        ParameterScanTask<ParameterScan.RangeScanResult> tmpInterruptedTask = ParameterScanTask.createRangeScan(tmpRun, List.of(0.2, 0.4));
        Thread.currentThread().interrupt();
        try {
            Assertions.assertTrue(tmpInterruptedTask.call().isCancelled());
        } finally {
            //clears the interruption status
            Assertions.assertTrue(Thread.interrupted());
        }
        //invalid parameters are rejected when the task is created
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpService.createRangeScanTask(tmpRun, 0.9, 0.1, 0.1));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpService.createTargetSearchTask(tmpRun, 0));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScanTask.createRangeScan(tmpRun, List.of()));
        Assertions.assertThrows(NullPointerException.class, () -> ParameterScanTask.createTargetSearch(null, 3));
    }
    //
    /**
     * Tests the table of a scan and its CSV export: the header of the table with the display name of the parameter; the
     * CSV header with the share of the largest cluster marked "(%)"; the CSV rows with the resolution formatted with
     * the scale, whole numbers as integers, the share in percent and the flags as "yes" or "no", as the table shows
     * them.
     *
     * @throws Exception if a clustering or the writing fails
     */
    @Test
    void testTable() throws Exception {
        ClusteringRun tmpRun = ParameterScanTest.createStubRun(aValue -> Outcome.of(4, 1), aValue -> { });
        ResolutionScale tmpScale = tmpRun.getResolutionScale();
        ParameterScan.RangeScanResult tmpResult = ParameterScan.scanRange(tmpRun, List.of(0.3, 0.45), () -> false, null, null);
        List<String> tmpHeader = ParameterScan.getTableHeader(tmpScale);
        Assertions.assertEquals(List.of("Parameter", "Clusters", "Singletons", "Largest cluster", "Largest cluster share",
                "Unclustered molecules", "Epochs", "Converged", "Cluster limit reached"), tmpHeader);
        List<String> tmpCsvHeader = ParameterScan.getCsvHeader(tmpScale);
        Assertions.assertEquals(List.of("Parameter", "Clusters", "Singletons", "Largest cluster", "Largest cluster share (%)",
                "Unclustered molecules", "Epochs", "Converged", "Cluster limit reached"), tmpCsvHeader);
        List<List<Object>> tmpRows = ParameterScan.getCsvRows(tmpScale, tmpResult.entries());
        Assertions.assertEquals(2, tmpRows.size());
        Assertions.assertEquals(List.of("0.3", 4, 1, 395, "98.75", 0, 3, "yes", "no"), tmpRows.getFirst());
        Assertions.assertEquals("0.45", tmpRows.get(1).getFirst());
        StringWriter tmpWriter = new StringWriter();
        new CsvTableWriter(';').write(tmpWriter, tmpCsvHeader, tmpRows);
        String[] tmpLines = tmpWriter.toString().split(System.lineSeparator());
        Assertions.assertEquals("Parameter;Clusters;Singletons;Largest cluster;Largest cluster share (%);Unclustered molecules;Epochs;"
                + "Converged;Cluster limit reached", tmpLines[0]);
        Assertions.assertEquals("0.3;4;1;395;98.75;0;3;yes;no", tmpLines[1]);
        Assertions.assertEquals("yes", ParameterScan.formatFlag(true));
        Assertions.assertEquals("no", ParameterScan.formatFlag(false));
        //the ART-2A scale names the parameter
        Assertions.assertEquals("Vigilance", ParameterScan.getTableHeader(ParameterScanTest.getArt2aScale()).getFirst());
    }
    //
    /**
     * Tests that a scan shares the kept results of the run: after "Finer" to the end, the default range scan (the steps)
     * clusters nothing again; a scan over other values keeps only the results at the steps; a target search takes kept
     * results; the entries are the same as without kept results.
     *
     * @throws Exception if a clustering fails
     */
    @Test
    void testScanUsesKeptResults() throws Exception {
        FunctionStubClusteringAlgorithm tmpAlgorithm = new FunctionStubClusteringAlgorithm(aValue -> Outcome.of(ParameterScanTest.toPercent(aValue) / 5 + 1, 0),
                aValue -> { });
        ClusteringRun tmpRun = ParameterScanTest.createRun(tmpAlgorithm, ParameterScanTest.ROW_COUNT);
        ClusteringRun tmpStepped = tmpRun;
        while (tmpStepped.canStep(StepDirection.FINER)) {
            ResolutionStepResult tmpStep = tmpStepped.step(StepDirection.FINER, () -> false);
            if (!tmpStep.isChanged()) {
                break;
            }
            tmpStepped = tmpStepped.withResult(tmpStep.result());
        }
        int tmpClusterings = tmpAlgorithm.getClusteredResolutions().size();
        ParameterScan.RangeScanResult tmpDefaultScan = ParameterScan.scanRange(tmpRun, ParameterScan.getDefaultRangeValues(tmpRun.getResolutionScale()),
                () -> false, null, null);
        Assertions.assertEquals(9, tmpDefaultScan.entries().size());
        Assertions.assertEquals(tmpClusterings, tmpAlgorithm.getClusteredResolutions().size());
        //a scan with values between the steps clusters them and keeps none of them; 0.3 and 0.5 are kept already
        ParameterScan.RangeScanResult tmpOtherScan = ParameterScan.scanRange(tmpRun, List.of(0.25, 0.3, 0.35, 0.5), () -> false, null, null);
        Assertions.assertEquals(tmpClusterings + 2, tmpAlgorithm.getClusteredResolutions().size());
        Assertions.assertNull(tmpRun.getKeptResult(0.25));
        Assertions.assertSame(tmpRun.getKeptResult(0.3), tmpOtherScan.entries().get(1).result());
        //a new run (without kept results apart from its own) gives the same entries
        ClusteringRun tmpFreshRun = ParameterScanTest.createRun(new FunctionStubClusteringAlgorithm(aValue -> Outcome.of(ParameterScanTest.toPercent(aValue) / 5 + 1,
                0), aValue -> { }), ParameterScanTest.ROW_COUNT);
        Assertions.assertEquals(ParameterScan.scanRange(tmpFreshRun, ParameterScan.getDefaultRangeValues(tmpFreshRun.getResolutionScale()), () -> false,
                null, null).entries().stream().map(ParameterScan.ScanEntry::numberOfClusters).toList(),
                tmpDefaultScan.entries().stream().map(ParameterScan.ScanEntry::numberOfClusters).toList());
        //a scan of a fresh run fills the kept results at the steps, so "Finer" then clusters nothing
        FunctionStubClusteringAlgorithm tmpScanFirst = new FunctionStubClusteringAlgorithm(aValue -> Outcome.of(ParameterScanTest.toPercent(aValue) / 5 + 1, 0),
                aValue -> { });
        ClusteringRun tmpScanFirstRun = ParameterScanTest.createRun(tmpScanFirst, ParameterScanTest.ROW_COUNT);
        ParameterScan.scanRange(tmpScanFirstRun, ParameterScan.getDefaultRangeValues(tmpScanFirstRun.getResolutionScale()), () -> false, null, null);
        Assertions.assertEquals(0, tmpScanFirstRun.step(StepDirection.FINER, () -> false).numberOfClusterings());
    }
}
