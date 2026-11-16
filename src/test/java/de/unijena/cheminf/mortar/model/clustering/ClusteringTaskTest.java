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
import de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.clustering.algorithm.ResolutionScale;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorPriorityTable;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureColumn;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureFilter;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureKind;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeaturePreprocessing;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureTransformation;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureType;
import de.unijena.cheminf.mortar.model.clustering.feature.IFeatureSource;
import de.unijena.cheminf.mortar.model.clustering.feature.RemovedFeature;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import javafx.beans.property.Property;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Random;
import java.util.concurrent.CancellationException;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicReference;
import java.util.function.BooleanSupplier;
import java.util.function.DoubleConsumer;

/**
 * Tests for {@link ClusteringTask}: the complete run, phases and progress, the copy of the algorithm, cancellation
 * before and during the clustering, and too few features.
 *
 * @author Manuel Schauer
 */
class ClusteringTaskTest {
    /**
     * Test feature source: the given number of random CONTINUOUS columns and one constant column; it can cancel a task
     * during the calculation.
     *
     * @param numberOfRandomColumns number of random columns
     * @param taskToCancel task that is cancelled during the calculation, null for none
     */
    private record RandomSource(int numberOfRandomColumns, AtomicReference<ClusteringTask> taskToCancel) implements IFeatureSource {
        /**
         * {@inheritDoc}
         */
        @Override
        public String getId() {
            return "Random";
        }
        //
        /**
         * {@inheritDoc}
         */
        @Override
        public String getDisplayName() {
            return "Random";
        }
        //
        /**
         * {@inheritDoc}
         */
        @Override
        public FeatureMatrix calculate(List<MoleculeDataModel> aMoleculeList, BooleanSupplier anIsCancelledSupplier,
                                       DoubleConsumer aProgressConsumer) {
            if (this.taskToCancel != null && this.taskToCancel.get() != null) {
                this.taskToCancel.get().cancel();
            }
            if (anIsCancelledSupplier.getAsBoolean()) {
                throw new CancellationException("cancelled");
            }
            Random tmpRandom = new Random(17L);
            float[][] tmpData = new float[aMoleculeList.size()][this.numberOfRandomColumns + 1];
            List<FeatureColumn> tmpColumns = new ArrayList<>();
            for (int j = 0; j <= this.numberOfRandomColumns; j++) {
                tmpColumns.add(FeatureColumn.of("r" + j, FeatureType.CONTINUOUS, "Random", "R", FeatureKind.MOLECULAR_DESCRIPTOR));
            }
            for (float[] tmpRow : tmpData) {
                for (int j = 0; j < this.numberOfRandomColumns; j++) {
                    tmpRow[j] = tmpRandom.nextFloat();
                }
                tmpRow[this.numberOfRandomColumns] = 1.0f;
            }
            aProgressConsumer.accept(1.0);
            return new FeatureMatrix(aMoleculeList, tmpColumns, tmpData);
        }
    }
    //
    /**
     * Algorithm that delegates to the cosine kernel and cancels the given task at the end of the first epoch (the
     * third query of the supplier: two checks before the start, then the end of the first epoch).
     */
    private static final class CancellingAlgorithm implements IClusteringAlgorithm {
        /**
         * Delegate.
         */
        private final Art2aCosineClustering delegate = new Art2aCosineClustering();
        /**
         * Task to cancel.
         */
        private final AtomicReference<ClusteringTask> taskToCancel = new AtomicReference<>();
        //
        @Override
        public String getName() {
            return this.delegate.getName();
        }
        //
        @Override
        public String getDisplayName() {
            return this.delegate.getDisplayName();
        }
        //
        @Override
        public List<Property<?>> settingsProperties() {
            return this.delegate.settingsProperties();
        }
        //
        @Override
        public Map<String, String> getSettingNameToTooltipTextMap() {
            return this.delegate.getSettingNameToTooltipTextMap();
        }
        //
        @Override
        public Map<String, String> getSettingNameToDisplayNameMap() {
            return this.delegate.getSettingNameToDisplayNameMap();
        }
        //
        @Override
        public void restoreDefaultSettings() {
            this.delegate.restoreDefaultSettings();
        }
        //
        @Override
        public IClusteringAlgorithm copy() {
            return this;
        }
        //
        @Override
        public ResolutionScale getResolutionScale() {
            return this.delegate.getResolutionScale();
        }
        //
        @Override
        public ClusteringResult cluster(FeatureMatrix aPreparedMatrix, double aResolution, BooleanSupplier anIsCancelledSupplier) throws Exception {
            AtomicInteger tmpCalls = new AtomicInteger();
            return this.delegate.cluster(aPreparedMatrix, 0.9, () -> {
                if (tmpCalls.incrementAndGet() == 3) {
                    this.taskToCancel.get().cancel();
                }
                return anIsCancelledSupplier.getAsBoolean();
            });
        }
    }
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    ClusteringTaskTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Returns preprocessing settings with the defaults of the clustering.
     *
     * @return preprocessing settings
     */
    private static FeaturePreprocessing createPreprocessing() {
        return new FeaturePreprocessing(FeatureTransformation.LOG1P, FeatureTransformation.WINSORIZE, 0.1, false, 0.95,
                FeatureFilter.CorrelationMethod.SPEARMAN, DescriptorPriorityTable.empty());
    }
    //
    /**
     * Tests a complete run: phases, progress, removed constant column, result at the base resolution, the copy of the
     * algorithm and the identity with the clustering of the prepared matrix.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void testCompleteRun() throws Exception {
        List<MoleculeDataModel> tmpMolecules = ClusteringTestUtil.createMolecules(80);
        Art2aCosineClustering tmpAlgorithm = new Art2aCosineClustering();
        ClusteringTask tmpTask = new ClusteringTask(tmpMolecules, List.of(new RandomSource(6, null)), ClusteringTaskTest.createPreprocessing(),
                tmpAlgorithm, "Fragmentation");
        //changes after the creation of the task do not affect it
        tmpAlgorithm.randomSeedProperty().set(77);
        List<ClusteringTask.Phase> tmpPhases = new ArrayList<>();
        List<Double> tmpProgress = new ArrayList<>();
        tmpTask.setPhaseListener(tmpPhases::add);
        tmpTask.setProgressListener(tmpProgress::add);
        Assertions.assertEquals(ClusteringTask.Phase.WAITING, tmpTask.getPhase());
        ClusteringRun tmpRun = tmpTask.call();
        Assertions.assertEquals(List.of(ClusteringTask.Phase.CALCULATING_FEATURES, ClusteringTask.Phase.PREPROCESSING,
                ClusteringTask.Phase.CLUSTERING, ClusteringTask.Phase.FINISHED), tmpPhases);
        Assertions.assertEquals(1.0, tmpProgress.getLast());
        Assertions.assertEquals(1.0, tmpTask.getProgress());
        Assertions.assertFalse(tmpTask.getPhase().getMessage().isBlank());
        Assertions.assertEquals(7, tmpRun.getRawMatrix().getColumnCount());
        Assertions.assertEquals(6, tmpRun.getPreparedMatrix().getColumnCount());
        Assertions.assertEquals(RemovedFeature.RemovalReason.CONSTANT, tmpRun.getRemovedFeatures().getFirst().reason());
        Assertions.assertEquals(0.1, tmpRun.getResult().getResolution());
        Assertions.assertEquals("Fragmentation", tmpRun.getFragmentationName());
        Assertions.assertSame(tmpMolecules.getFirst(), tmpRun.getMolecules().getFirst());
        Assertions.assertEquals(1, ((AbstractArt2aClustering) tmpRun.getAlgorithm()).randomSeedProperty().get());
        Assertions.assertArrayEquals(new Art2aCosineClustering().cluster(tmpRun.getPreparedMatrix(), 0.1, () -> false).getLabels(),
                tmpRun.getResult().getLabels());
        Assertions.assertThrows(IllegalArgumentException.class, () -> new ClusteringTask(List.of(), List.of(),
                ClusteringTaskTest.createPreprocessing(), tmpAlgorithm, null));
    }
    //
    /**
     * Tests the cancellation before the start and during the feature calculation: no result.
     */
    @Test
    void testCancellationBeforeClustering() {
        ClusteringTask tmpCancelledTask = new ClusteringTask(ClusteringTestUtil.createMolecules(10), List.of(new RandomSource(3, null)),
                ClusteringTaskTest.createPreprocessing(), new Art2aCosineClustering(), null);
        tmpCancelledTask.cancel();
        Assertions.assertTrue(tmpCancelledTask.isCancelled());
        Assertions.assertThrows(CancellationException.class, tmpCancelledTask::call);
        AtomicReference<ClusteringTask> tmpReference = new AtomicReference<>();
        ClusteringTask tmpTask = new ClusteringTask(ClusteringTestUtil.createMolecules(10), List.of(new RandomSource(3, tmpReference)),
                ClusteringTaskTest.createPreprocessing(), new Art2aCosineClustering(), null);
        tmpReference.set(tmpTask);
        Assertions.assertThrows(CancellationException.class, tmpTask::call);
        Assertions.assertEquals(ClusteringTask.Phase.CALCULATING_FEATURES, tmpTask.getPhase());
    }
    //
    /**
     * Tests the cancellation during the clustering: the task returns a run with the result of the completed epoch.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void testCancellationDuringClusteringReturnsPartialResult() throws Exception {
        CancellingAlgorithm tmpAlgorithm = new CancellingAlgorithm();
        ClusteringTask tmpTask = new ClusteringTask(ClusteringTestUtil.createMolecules(150), List.of(new RandomSource(8, null)),
                ClusteringTaskTest.createPreprocessing(), tmpAlgorithm, null);
        tmpAlgorithm.taskToCancel.set(tmpTask);
        ClusteringRun tmpRun = tmpTask.call();
        Assertions.assertTrue(tmpTask.isCancelled());
        Assertions.assertTrue(tmpRun.getResult().isCancelled());
        Assertions.assertEquals(1, tmpRun.getResult().getNumberOfEpochs());
        Assertions.assertFalse(tmpRun.getResult().isConverged());
    }
    //
    /**
     * Tests that too few features after the filter end with a message for the user.
     */
    @Test
    void testTooFewFeatures() {
        ClusteringTask tmpTask = new ClusteringTask(ClusteringTestUtil.createMolecules(10), List.of(new RandomSource(1, null)),
                ClusteringTaskTest.createPreprocessing(), new Art2aCosineClustering(), null);
        ClusteringInputException tmpException = Assertions.assertThrows(ClusteringInputException.class, tmpTask::call);
        Assertions.assertFalse(tmpException.getMessage().isBlank());
    }
}
