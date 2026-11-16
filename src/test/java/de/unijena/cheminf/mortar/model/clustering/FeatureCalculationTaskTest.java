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

import de.unijena.cheminf.mortar.model.clustering.feature.FeatureColumn;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureKind;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureType;
import de.unijena.cheminf.mortar.model.clustering.feature.IFeatureSource;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.concurrent.CancellationException;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;
import java.util.function.BooleanSupplier;
import java.util.function.DoubleConsumer;

/**
 * Tests for {@link FeatureCalculationTask} with test feature sources.
 *
 * @author Manuel Schauer
 */
class FeatureCalculationTaskTest {
    /**
     * Test feature source with one constant column; it reports progress in steps and can block until cancelled.
     *
     * @param id id of the source and name of its column
     * @param value value of all cells
     * @param isWaitingForCancellation true if the source waits until the calculation is cancelled
     */
    private record ConstantSource(String id, float value, boolean isWaitingForCancellation) implements IFeatureSource {
        /**
         * {@inheritDoc}
         */
        @Override
        public String getId() {
            return this.id;
        }
        //
        /**
         * {@inheritDoc}
         */
        @Override
        public String getDisplayName() {
            return this.id;
        }
        //
        /**
         * {@inheritDoc}
         */
        @Override
        public FeatureMatrix calculate(List<MoleculeDataModel> aMoleculeList, BooleanSupplier anIsCancelledSupplier,
                                       DoubleConsumer aProgressConsumer) {
            aProgressConsumer.accept(0.5);
            while (this.isWaitingForCancellation) {
                if (anIsCancelledSupplier.getAsBoolean()) {
                    throw new CancellationException("cancelled");
                }
                Thread.onSpinWait();
            }
            float[][] tmpData = new float[aMoleculeList.size()][1];
            for (float[] tmpRow : tmpData) {
                tmpRow[0] = this.value;
            }
            aProgressConsumer.accept(1.0);
            return new FeatureMatrix(aMoleculeList, List.of(FeatureColumn.of(this.id, FeatureType.COUNT, this.id, this.id,
                    FeatureKind.FRAGMENT)), tmpData);
        }
    }
    //
    /**
     * Creates test molecules.
     *
     * @return molecules
     */
    private static List<MoleculeDataModel> createMolecules() {
        return List.of(new MoleculeDataModel("CCO", "ethanol", new HashMap<>()), new MoleculeDataModel("CC", "ethane", new HashMap<>()));
    }
    //
    /**
     * Tests the composition of the sources in their order and the progress reported over all sources.
     */
    @Test
    void testCompositionAndProgress() {
        List<MoleculeDataModel> tmpMolecules = FeatureCalculationTaskTest.createMolecules();
        FeatureCalculationTask tmpTask = new FeatureCalculationTask(tmpMolecules,
                List.of(new ConstantSource("a", 1.0f, false), new ConstantSource("b", 2.0f, false)));
        List<Double> tmpProgress = new ArrayList<>();
        tmpTask.setProgressListener(tmpProgress::add);
        Assertions.assertEquals(0.0, tmpTask.getProgress());
        FeatureMatrix tmpMatrix = tmpTask.call();
        Assertions.assertEquals(List.of("a", "b"), tmpMatrix.getColumns().stream().map(FeatureColumn::name).toList());
        Assertions.assertArrayEquals(new float[] {1.0f, 2.0f}, tmpMatrix.getRowValues(1));
        Assertions.assertSame(tmpMolecules.get(1), tmpMatrix.getMolecule(1));
        Assertions.assertEquals(List.of(0.25, 0.5, 0.75, 1.0, 1.0), tmpProgress);
        Assertions.assertEquals(1.0, tmpTask.getProgress());
        Assertions.assertFalse(tmpTask.isCancelled());
        //without sources, the result has no columns
        FeatureMatrix tmpEmpty = new FeatureCalculationTask(tmpMolecules, List.of()).call();
        Assertions.assertEquals(2, tmpEmpty.getRowCount());
        Assertions.assertEquals(0, tmpEmpty.getColumnCount());
        Assertions.assertThrows(NullPointerException.class, () -> new FeatureCalculationTask(null, List.of()));
    }
    //
    /**
     * Tests the cancellation before the start, by {@link FeatureCalculationTask#cancel()} during the calculation in
     * another thread and by interrupting the calculating thread.
     *
     * @throws Exception if the test thread fails unexpectedly
     */
    @Test
    void testCancellation() throws Exception {
        List<MoleculeDataModel> tmpMolecules = FeatureCalculationTaskTest.createMolecules();
        FeatureCalculationTask tmpCancelledBeforeStart = new FeatureCalculationTask(tmpMolecules, List.of(new ConstantSource("a", 1.0f, false)));
        tmpCancelledBeforeStart.cancel();
        Assertions.assertTrue(tmpCancelledBeforeStart.isCancelled());
        Assertions.assertThrows(CancellationException.class, tmpCancelledBeforeStart::call);
        ExecutorService tmpExecutor = Executors.newSingleThreadExecutor();
        try {
            FeatureCalculationTask tmpTask = new FeatureCalculationTask(tmpMolecules,
                    List.of(new ConstantSource("a", 1.0f, false), new ConstantSource("b", 2.0f, true)));
            Future<FeatureMatrix> tmpFuture = tmpExecutor.submit(tmpTask);
            //wait until the second source is running
            long tmpDeadline = System.nanoTime() + TimeUnit.SECONDS.toNanos(30);
            while (tmpTask.getProgress() < 0.75 && System.nanoTime() < tmpDeadline) {
                Thread.onSpinWait();
            }
            Assertions.assertEquals(0.75, tmpTask.getProgress());
            tmpTask.cancel();
            ExecutionException tmpException = Assertions.assertThrows(ExecutionException.class, () -> tmpFuture.get(30, TimeUnit.SECONDS));
            Assertions.assertInstanceOf(CancellationException.class, tmpException.getCause());
            //interruption of the calculating thread
            FeatureCalculationTask tmpInterruptedTask = new FeatureCalculationTask(tmpMolecules, List.of(new ConstantSource("c", 1.0f, true)));
            Future<FeatureMatrix> tmpInterruptedFuture = tmpExecutor.submit(tmpInterruptedTask);
            tmpDeadline = System.nanoTime() + TimeUnit.SECONDS.toNanos(30);
            while (tmpInterruptedTask.getProgress() < 0.5 && System.nanoTime() < tmpDeadline) {
                Thread.onSpinWait();
            }
            tmpInterruptedFuture.cancel(true);
            Assertions.assertTrue(tmpInterruptedFuture.isCancelled());
        } finally {
            tmpExecutor.shutdown();
            Assertions.assertTrue(tmpExecutor.awaitTermination(30, TimeUnit.SECONDS));
        }
    }
}
