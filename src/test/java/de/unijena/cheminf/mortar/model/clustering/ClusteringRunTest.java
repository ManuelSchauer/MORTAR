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

import java.util.List;
import java.util.Locale;
import java.util.concurrent.CancellationException;
import java.util.concurrent.atomic.AtomicInteger;

/**
 * Tests for {@link ClusteringRun} and {@link ResolutionStepTask}: clustering again at another resolution and the
 * steps "Finer" and "Coarser" (skipping equal numbers of clusters, both ends of the scale, cancellation).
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
        //"Coarser" from 0.4 goes back to 0.3 (2 clusters) at once
        ResolutionStepResult tmpBack = tmpNewRun.step(StepDirection.COARSER, () -> false);
        Assertions.assertEquals(0.3, tmpBack.result().getResolution());
        Assertions.assertEquals(2, tmpBack.result().getNumberOfClusters());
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
        AtomicInteger tmpCalls = new AtomicInteger();
        ResolutionStepResult tmpBetween = tmpRun.step(StepDirection.FINER, () -> tmpCalls.incrementAndGet() > 1);
        Assertions.assertEquals(ResolutionStepResult.Status.CANCELLED, tmpBetween.status());
        Assertions.assertNull(tmpBetween.result());
        Assertions.assertEquals(1, tmpBetween.evaluatedResults().size());
        ClusteringRun tmpPartialRun = ClusteringRunTest.createRun(new StubClusteringAlgorithm(new int[] {2, 2, 2, 5, 5, 7, 8, 9, 10}, 2), 0.1);
        ResolutionStepResult tmpDuring = tmpPartialRun.step(StepDirection.FINER, () -> false);
        Assertions.assertEquals(ResolutionStepResult.Status.CANCELLED, tmpDuring.status());
        Assertions.assertTrue(tmpDuring.result().isCancelled());
        Assertions.assertEquals(0.3, tmpDuring.result().getResolution());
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
}
