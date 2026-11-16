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
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorPriorityTable;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureFilter;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeaturePreprocessing;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureTransformation;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.concurrent.CancellationException;
import java.util.concurrent.atomic.AtomicInteger;

/**
 * Tests for {@link ClusteringRun} and {@link ResolutionStepTask}: clustering again at another resolution, the steps
 * "Finer" and "Coarser" (skipping equal numbers of clusters, landing on the coarsest step of a plateau, both ends of the
 * scale, steps from a resolution between two steps, cancellation) and the kept results of a run.
 *
 * @author Manuel Schauer
 */
class ClusteringRunTest {
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    ClusteringRunTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Creates a run of the given algorithm on a random matrix, clustered at the given resolution.
     *
     * @param anAlgorithm algorithm
     * @param aResolution resolution of the result
     * @return run
     * @throws Exception if the clustering fails
     */
    private static ClusteringRun createRun(IClusteringAlgorithm anAlgorithm, double aResolution) throws Exception {
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createRandomMatrix(60, 5, 13L);
        FeaturePreprocessing tmpPreprocessing = new FeaturePreprocessing(FeatureTransformation.NONE, FeatureTransformation.NONE, 0.1, false,
                0.95, FeatureFilter.CorrelationMethod.SPEARMAN, DescriptorPriorityTable.empty());
        return new ClusteringRun(tmpMatrix, tmpMatrix, List.of(), tmpPreprocessing, anAlgorithm, null,
                anAlgorithm.cluster(tmpMatrix, aResolution, () -> false));
    }
    //
    /**
     * Tests that "Finer" skips the steps with the current number of clusters and returns the first different one, with
     * all evaluated results, and that the run is not changed.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void testFinerSkipsEqualNumbersOfClusters() throws Exception {
        StubClusteringAlgorithm tmpAlgorithm = new StubClusteringAlgorithm(new int[] {2, 2, 2, 5, 5, 7, 8, 9, 10}, -1);
        ClusteringRun tmpRun = ClusteringRunTest.createRun(tmpAlgorithm, 0.1);
        Assertions.assertTrue(tmpRun.canStep(StepDirection.FINER));
        Assertions.assertFalse(tmpRun.canStep(StepDirection.COARSER));
        ResolutionStepResult tmpStep = tmpRun.step(StepDirection.FINER, () -> false);
        Assertions.assertEquals(ResolutionStepResult.Status.CHANGED, tmpStep.status());
        Assertions.assertTrue(tmpStep.isChanged());
        Assertions.assertEquals(0.4, tmpStep.result().getResolution());
        Assertions.assertEquals(5, tmpStep.result().getNumberOfClusters());
        Assertions.assertEquals(List.of(0.2, 0.3, 0.4), tmpStep.evaluatedResults().stream().map(ClusteringResult::getResolution).toList());
        Assertions.assertEquals(0.1, tmpRun.getResult().getResolution());
        ClusteringRun tmpNewRun = tmpRun.withResult(tmpStep.result());
        Assertions.assertSame(tmpRun.getPreparedMatrix(), tmpNewRun.getPreparedMatrix());
        Assertions.assertSame(tmpStep.result(), tmpNewRun.getResult());
        //"Coarser" from 0.4 goes back over the plateau 0.1 to 0.3 (2 clusters) to its coarsest step 0.1, where "Cluster"
        // started, without clustering again
        ResolutionStepResult tmpBack = tmpNewRun.step(StepDirection.COARSER, () -> false);
        Assertions.assertEquals(0.1, tmpBack.result().getResolution());
        Assertions.assertSame(tmpRun.getResult(), tmpBack.result());
        Assertions.assertEquals(0, tmpBack.numberOfClusterings());
        Assertions.assertFalse(tmpNewRun.withResult(tmpBack.result()).canStep(StepDirection.COARSER));
    }
    //
    /**
     * Tests both ends of the scale: no step beyond them, and no change if all remaining steps have the current number
     * of clusters.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void testEndsOfTheScale() throws Exception {
        StubClusteringAlgorithm tmpAlgorithm = new StubClusteringAlgorithm(new int[] {2, 3, 4, 4, 4, 4, 4, 4, 4}, -1);
        ClusteringRun tmpAtBase = ClusteringRunTest.createRun(tmpAlgorithm, 0.1);
        ResolutionStepResult tmpCoarser = tmpAtBase.step(StepDirection.COARSER, () -> false);
        Assertions.assertEquals(ResolutionStepResult.Status.NO_CHANGE, tmpCoarser.status());
        Assertions.assertNull(tmpCoarser.result());
        Assertions.assertTrue(tmpCoarser.evaluatedResults().isEmpty());
        ClusteringRun tmpAtThird = ClusteringRunTest.createRun(tmpAlgorithm, 0.3);
        ResolutionStepResult tmpFiner = tmpAtThird.step(StepDirection.FINER, () -> false);
        Assertions.assertEquals(ResolutionStepResult.Status.NO_CHANGE, tmpFiner.status());
        Assertions.assertEquals(6, tmpFiner.evaluatedResults().size());
        Assertions.assertEquals(0.9, tmpFiner.evaluatedResults().getLast().getResolution());
        ClusteringRun tmpAtEnd = ClusteringRunTest.createRun(tmpAlgorithm, 0.9);
        Assertions.assertFalse(tmpAtEnd.canStep(StepDirection.FINER));
        Assertions.assertEquals(ResolutionStepResult.Status.NO_CHANGE, tmpAtEnd.step(StepDirection.FINER, () -> false).status());
        Assertions.assertEquals(0.2, tmpAtEnd.step(StepDirection.COARSER, () -> false).result().getResolution());
    }
    //
    /**
     * Tests the cancellation of a step: before the first clustering (exception), between two clusterings (no result)
     * and during a clustering (the partial result).
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void testCancellation() throws Exception {
        ClusteringRun tmpRun = ClusteringRunTest.createRun(new StubClusteringAlgorithm(new int[] {2, 2, 2, 5, 5, 7, 8, 9, 10}, -1), 0.1);
        Assertions.assertThrows(CancellationException.class, () -> tmpRun.step(StepDirection.FINER, () -> true));
        //queries: 1 start of the step, 2 before and 3 in the clustering of 0.2, 4 before 0.3
        AtomicInteger tmpCalls = new AtomicInteger();
        ResolutionStepResult tmpBetween = tmpRun.step(StepDirection.FINER, () -> tmpCalls.incrementAndGet() > 3);
        Assertions.assertEquals(ResolutionStepResult.Status.CANCELLED, tmpBetween.status());
        Assertions.assertNull(tmpBetween.result());
        Assertions.assertEquals(1, tmpBetween.evaluatedResults().size());
        Assertions.assertEquals(1, tmpBetween.numberOfClusterings());
        //the complete result at 0.2 is kept
        Assertions.assertNotNull(tmpRun.getKeptResult(0.2));
        ClusteringRun tmpPartialRun = ClusteringRunTest.createRun(new StubClusteringAlgorithm(new int[] {2, 2, 2, 5, 5, 7, 8, 9, 10}, 2), 0.1);
        ResolutionStepResult tmpDuring = tmpPartialRun.step(StepDirection.FINER, () -> false);
        Assertions.assertEquals(ResolutionStepResult.Status.CANCELLED, tmpDuring.status());
        Assertions.assertTrue(tmpDuring.result().isCancelled());
        Assertions.assertEquals(0.3, tmpDuring.result().getResolution());
        //a partial result is never kept, also not when it is shown
        Assertions.assertNull(tmpPartialRun.getKeptResult(0.3));
        Assertions.assertNull(tmpPartialRun.withResult(tmpDuring.result()).getKeptResult(0.3));
        ResolutionStepTask tmpTask = new ResolutionStepTask(tmpRun, StepDirection.FINER);
        tmpTask.cancel();
        Assertions.assertTrue(tmpTask.isCancelled());
        Assertions.assertThrows(CancellationException.class, tmpTask::call);
        Assertions.assertEquals(0.4, new ResolutionStepTask(tmpRun, StepDirection.FINER).call().result().getResolution());
    }
    //
    /**
     * Tests the steps with both ART-2A kernels: a changed result equals the clustering at its resolution, and the run
     * keeps a copy of the algorithm that is not affected by later changes of the settings.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void testStepsWithArt2a() throws Exception {
        for (AbstractArt2aClustering tmpAlgorithm : List.of(new Art2aCosineClustering(), new Art2aEuclidClustering())) {
            ClusteringRun tmpRun = ClusteringRunTest.createRun(tmpAlgorithm, tmpAlgorithm.getResolutionScale().getBaseValue());
            tmpAlgorithm.randomSeedProperty().set(99);
            ResolutionStepResult tmpStep = tmpRun.step(StepDirection.FINER, () -> false);
            if (tmpStep.isChanged()) {
                Assertions.assertNotEquals(tmpRun.getResult().getNumberOfClusters(), tmpStep.result().getNumberOfClusters());
                Assertions.assertArrayEquals(tmpRun.cluster(tmpStep.result().getResolution(), () -> false).getLabels(),
                        tmpStep.result().getLabels());
                Assertions.assertEquals(1, tmpRun.getAlgorithm().settingsProperties().get(5).getValue());
            } else {
                Assertions.assertEquals(ResolutionStepResult.Status.NO_CHANGE, tmpStep.status(), tmpAlgorithm.getName());
            }
            Assertions.assertThrows(IllegalArgumentException.class, () -> tmpRun.cluster(1.0, () -> false));
        }
    }
    //
    /**
     * Tests the checks of a run: the result must have the rows of the matrices and the algorithm of the run.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void testChecks() throws Exception {
        ClusteringRun tmpRun = ClusteringRunTest.createRun(new Art2aCosineClustering(), 0.1);
        ClusteringResult tmpOtherAlgorithm = new Art2aEuclidClustering().cluster(tmpRun.getPreparedMatrix(), 0.1, () -> false);
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpRun.withResult(tmpOtherAlgorithm));
        ClusteringResult tmpOtherRows = ClusteringResult.create(new int[] {0}, 1, new int[] {0}, 0.1, tmpRun.getAlgorithmName(), 1, true, false, false);
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpRun.withResult(tmpOtherRows));
        Assertions.assertEquals(60, tmpRun.getMolecules().size());
        Assertions.assertNull(tmpRun.getFragmentationName());
        Assertions.assertNotNull(tmpRun.getAlgorithmDisplayName());
    }
    //
    /**
     * Tests the plateau rule with non-monotonic numbers of clusters: "Finer" lands on the first step of the next plateau,
     * "Coarser" on the last (coarsest) step of the next plateau, so that the steps back land on the steps of the way
     * forward and end where "Cluster" started; on the way back, nothing is clustered again; the availability of the
     * steps follows from the kept results.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void testPlateauSteppingIsSymmetric() throws Exception {
        //steps 0.1 ... 0.9; plateaus {0.1, 0.2}: 5, {0.3}: 7, {0.4, 0.5}: 6, {0.6, 0.7}: 9, {0.8, 0.9}: 4
        StubClusteringAlgorithm tmpAlgorithm = new StubClusteringAlgorithm(new int[] {5, 5, 7, 6, 6, 9, 9, 4, 4}, -1);
        ClusteringRun tmpRun = ClusteringRunTest.createRun(tmpAlgorithm, 0.1);
        Assertions.assertTrue(tmpRun.canStep(StepDirection.FINER));
        Assertions.assertFalse(tmpRun.canStep(StepDirection.COARSER));
        List<Double> tmpFinerResolutions = new ArrayList<>();
        List<Integer> tmpFinerClusterings = new ArrayList<>();
        while (true) {
            ResolutionStepResult tmpStep = tmpRun.step(StepDirection.FINER, () -> false);
            tmpFinerClusterings.add(tmpStep.numberOfClusterings());
            if (!tmpStep.isChanged()) {
                Assertions.assertEquals(ResolutionStepResult.Status.NO_CHANGE, tmpStep.status());
                break;
            }
            tmpRun = tmpRun.withResult(tmpStep.result());
            tmpFinerResolutions.add(tmpRun.getResult().getResolution());
        }
        Assertions.assertEquals(List.of(0.3, 0.4, 0.6, 0.8), tmpFinerResolutions);
        Assertions.assertEquals(List.of(2, 1, 2, 2, 1), tmpFinerClusterings);
        //all further steps are kept with the current number of clusters
        Assertions.assertFalse(tmpRun.canStep(StepDirection.FINER));
        Assertions.assertTrue(tmpRun.canStep(StepDirection.COARSER));
        int tmpNumberOfClusterings = tmpAlgorithm.getClusteredResolutions().size();
        List<Double> tmpCoarserResolutions = new ArrayList<>();
        while (tmpRun.canStep(StepDirection.COARSER)) {
            ResolutionStepResult tmpStep = tmpRun.step(StepDirection.COARSER, () -> false);
            Assertions.assertTrue(tmpStep.isChanged());
            Assertions.assertEquals(0, tmpStep.numberOfClusterings());
            tmpRun = tmpRun.withResult(tmpStep.result());
            tmpCoarserResolutions.add(tmpRun.getResult().getResolution());
        }
        //back: the coarsest steps of the plateaus {0.6, 0.7}, {0.4, 0.5}, {0.3}, {0.1, 0.2}
        Assertions.assertEquals(List.of(0.6, 0.4, 0.3, 0.1), tmpCoarserResolutions);
        Assertions.assertEquals(tmpNumberOfClusterings, tmpAlgorithm.getClusteredResolutions().size());
        Assertions.assertFalse(tmpRun.canStep(StepDirection.COARSER));
        //and forward again without clustering
        ResolutionStepResult tmpAgain = tmpRun.step(StepDirection.FINER, () -> false);
        Assertions.assertEquals(0.3, tmpAgain.result().getResolution());
        Assertions.assertEquals(0, tmpAgain.numberOfClusterings());
        //the case of the review: equal numbers from 0.1 to 0.5, "Finer" to 0.6 and "Coarser" back to 0.1
        StubClusteringAlgorithm tmpReviewAlgorithm = new StubClusteringAlgorithm(new int[] {7, 7, 7, 7, 7, 13, 22, 25, 30}, -1);
        ClusteringRun tmpReviewRun = ClusteringRunTest.createRun(tmpReviewAlgorithm, 0.1);
        ClusteringRun tmpFiner = tmpReviewRun.withResult(tmpReviewRun.step(StepDirection.FINER, () -> false).result());
        Assertions.assertEquals(0.6, tmpFiner.getResult().getResolution());
        ResolutionStepResult tmpCoarser = tmpFiner.step(StepDirection.COARSER, () -> false);
        Assertions.assertSame(tmpReviewRun.getResult(), tmpCoarser.result());
        Assertions.assertEquals(List.of(0.5, 0.4, 0.3, 0.2, 0.1), tmpCoarser.evaluatedResults().stream().map(ClusteringResult::getResolution).toList());
        Assertions.assertEquals(0, tmpCoarser.numberOfClusterings());
        Assertions.assertFalse(tmpFiner.withResult(tmpCoarser.result()).canStep(StepDirection.COARSER));
    }
    //
    /**
     * Tests the steps from a resolution between two steps, e.g. taken over from a parameter scan: the first step in a
     * direction is the next step of the scale whose number of clusters differs from the current one, then the plateau
     * rule applies; a result between two steps is not kept.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void testStepsFromValueBetweenSteps() throws Exception {
        //5 clusters below 0.35, 8 from 0.35, 12 from 0.65; 0.55 itself has 8 (same as its neighbours) or 9 (different)
        for (int tmpCountAtOffStep : new int[] {8, 9}) {
            FunctionStubClusteringAlgorithm tmpAlgorithm = new FunctionStubClusteringAlgorithm(aValue -> {
                if (Math.abs(aValue - 0.55) < 1.0e-9) {
                    return FunctionStubClusteringAlgorithm.Outcome.of(tmpCountAtOffStep, 0);
                }
                return FunctionStubClusteringAlgorithm.Outcome.of(aValue < 0.35 ? 5 : aValue < 0.65 ? 8 : 12, 0);
            }, aValue -> { });
            ClusteringRun tmpRun = ClusteringRunTest.createRun(tmpAlgorithm, 0.55);
            Assertions.assertNull(tmpRun.getKeptResult(0.55));
            ResolutionStepResult tmpFiner = tmpRun.step(StepDirection.FINER, () -> false);
            ResolutionStepResult tmpCoarser = tmpRun.step(StepDirection.COARSER, () -> false);
            if (tmpCountAtOffStep == 8) {
                //0.6 has the current number and is skipped; coarser: 0.5 and 0.4 skipped, plateau 0.3 to 0.1
                Assertions.assertEquals(0.7, tmpFiner.result().getResolution());
                Assertions.assertEquals(0.1, tmpCoarser.result().getResolution());
            } else {
                //0.6 differs and is the coarsest step of its plateau upwards; coarser: plateau 0.5, 0.4, coarsest 0.4
                Assertions.assertEquals(0.6, tmpFiner.result().getResolution());
                Assertions.assertEquals(0.4, tmpCoarser.result().getResolution());
            }
        }
    }
    //
    /**
     * Tests the kept results: shared by the runs created with withResult(), filled by the steps and by
     * getOrCluster() at the steps of the scale only, taken without clustering again, never cancelled, and a step
     * cancelled while "Coarser" looks for the end of the plateau ends with the complete result found so far.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void testKeptResults() throws Exception {
        StubClusteringAlgorithm tmpAlgorithm = new StubClusteringAlgorithm(new int[] {3, 3, 3, 7, 7, 7, 9, 10, 11}, 3);
        ClusteringRun tmpRun = ClusteringRunTest.createRun(tmpAlgorithm, 0.7);
        Assertions.assertSame(tmpRun.getResult(), tmpRun.getKeptResult(0.7));
        //getOrCluster keeps a step, not a value between two steps, and takes kept results
        ClusteringResult tmpAtSix = tmpRun.getOrCluster(0.6, () -> false);
        Assertions.assertSame(tmpAtSix, tmpRun.getOrCluster(0.6, () -> true));
        ClusteringResult tmpBetween = tmpRun.getOrCluster(0.65, () -> false);
        Assertions.assertNull(tmpRun.getKeptResult(0.65));
        Assertions.assertNotSame(tmpBetween, tmpRun.getOrCluster(0.65, () -> false));
        int tmpClusterings = tmpAlgorithm.getClusteredResolutions().size();
        //"Coarser" from 0.7: 0.6 (kept) and 0.5 have 7 clusters, 0.4 is cancelled after an epoch: the step ends with the
        // complete result at 0.5 and the status CANCELLED
        ResolutionStepResult tmpCoarser = tmpRun.step(StepDirection.COARSER, () -> false);
        Assertions.assertEquals(ResolutionStepResult.Status.CANCELLED, tmpCoarser.status());
        Assertions.assertEquals(0.5, tmpCoarser.result().getResolution());
        Assertions.assertFalse(tmpCoarser.result().isCancelled());
        Assertions.assertEquals(2, tmpCoarser.numberOfClusterings());
        Assertions.assertEquals(tmpClusterings + 2, tmpAlgorithm.getClusteredResolutions().size());
        Assertions.assertNull(tmpRun.getKeptResult(0.4));
        //shared with a run with another result; 0.4 is not kept, so "Coarser" may still change the clustering
        ClusteringRun tmpAtFive = tmpRun.withResult(tmpCoarser.result());
        Assertions.assertSame(tmpAtSix, tmpAtFive.getKeptResult(0.6));
        Assertions.assertTrue(tmpAtFive.canStep(StepDirection.COARSER));
        Assertions.assertTrue(tmpAtFive.canStep(StepDirection.FINER));
        //kept results are read and added from several threads
        List<Double> tmpSteps = tmpRun.getResolutionScale().getSteps();
        tmpSteps.parallelStream().forEach(aValue -> {
            try {
                tmpRun.getOrCluster(aValue, () -> false);
            } catch (Exception anException) {
                throw new IllegalStateException(anException);
            }
        });
        for (double tmpStep : tmpSteps) {
            //0.4 is cancelled after an epoch by the stub and never kept
            Assertions.assertEquals(Math.abs(tmpStep - 0.4) > 1.0e-9, tmpAtFive.getKeptResult(tmpStep) != null, "step " + tmpStep);
        }
    }
}
