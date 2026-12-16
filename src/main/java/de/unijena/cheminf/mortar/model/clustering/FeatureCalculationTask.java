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

import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.IFeatureSource;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import java.util.List;
import java.util.Objects;
import java.util.concurrent.Callable;
import java.util.concurrent.CancellationException;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.function.DoubleConsumer;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Cancellable calculation of the features of a list of molecules in a background thread, in the pattern of the
 * fragmentation task: the controller wraps it in a JavaFX task, runs it in its own thread and shows its progress in
 * the status bar. The matrices of the given feature sources are calculated one after the other and composed
 * column-wise in the order of the sources.
 * <p>
 * The calculation is cancelled by {@link #cancel()} or by interrupting the calculating thread; it then ends with a
 * {@link CancellationException} and no result. The progress is the fraction of the calculation done so far (each
 * source has the same share); it can be queried with {@link #getProgress()} and is reported to a listener set with
 * {@link #setProgressListener(DoubleConsumer)}, from the calculating thread.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class FeatureCalculationTask implements Callable<FeatureMatrix> {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(FeatureCalculationTask.class.getName());
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Molecules whose features are calculated.
     */
    private final List<MoleculeDataModel> moleculeList;
    /**
     * Feature sources in column order.
     */
    private final List<IFeatureSource> featureSourceList;
    /**
     * True after the task was cancelled.
     */
    private final AtomicBoolean isCancelled;
    //</editor-fold>
    //
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * Fraction of the calculation done so far.
     */
    private volatile double progress;
    /**
     * Receives the progress, may be null.
     */
    private volatile DoubleConsumer progressListener;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor.
     *
     * @param aMoleculeList molecules whose features are calculated; copied
     * @param aFeatureSourceList feature sources in column order; copied, may be empty
     * @throws NullPointerException if a parameter, a molecule or a source is null
     */
    public FeatureCalculationTask(List<MoleculeDataModel> aMoleculeList, List<IFeatureSource> aFeatureSourceList)
            throws NullPointerException {
        this.moleculeList = List.copyOf(Objects.requireNonNull(aMoleculeList, "Given molecule list is null."));
        this.featureSourceList = List.copyOf(Objects.requireNonNull(aFeatureSourceList, "Given feature source list is null."));
        this.isCancelled = new AtomicBoolean(false);
        this.progress = 0.0;
        this.progressListener = null;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Calculates the features of all sources and composes them column-wise.
     *
     * @return feature matrix with the molecules as rows
     * @throws CancellationException if the task was cancelled or the thread was interrupted
     */
    @Override
    public FeatureMatrix call() throws CancellationException {
        long tmpStartTime = System.nanoTime();
        FeatureCalculationTask.LOGGER.log(Level.INFO, "Feature calculation of {0} molecules started.", this.moleculeList.size());
        int tmpNumberOfSources = this.featureSourceList.size();
        FeatureMatrix[] tmpMatrices = new FeatureMatrix[tmpNumberOfSources];
        try {
            for (int s = 0; s < tmpNumberOfSources; s++) {
                //checked at the start of every iteration, before anything is calculated
                if (this.isCancelledOrInterrupted()) {
                    throw new CancellationException("Feature calculation cancelled.");
                }
                IFeatureSource tmpSource = this.featureSourceList.get(s);
                final int tmpSourceIndex = s;
                tmpMatrices[s] = tmpSource.calculate(this.moleculeList, this::isCancelledOrInterrupted,
                        aSourceProgress -> this.updateProgress((tmpSourceIndex + Math.min(1.0, Math.max(0.0, aSourceProgress)))
                                / tmpNumberOfSources));
            }
        } catch (CancellationException anException) {
            FeatureCalculationTask.LOGGER.log(Level.INFO, "Feature calculation cancelled.");
            throw anException;
        }
        FeatureMatrix tmpResult = tmpNumberOfSources == 0
                ? FeatureMatrix.empty(this.moleculeList)
                : FeatureMatrix.concatenate(tmpMatrices);
        this.updateProgress(1.0);
        FeatureCalculationTask.LOGGER.log(Level.INFO, "Feature calculation of {0} molecules with {1} columns finished after {2} ms.",
                new Object[] {tmpResult.getRowCount(), tmpResult.getColumnCount(), (System.nanoTime() - tmpStartTime) / 1000000L});
        return tmpResult;
    }
    //
    /**
     * Cancels the calculation; it ends at the next check with a {@link CancellationException}.
     */
    public void cancel() {
        this.isCancelled.set(true);
    }
    //
    /**
     * Returns whether the task was cancelled via {@link #cancel()}.
     *
     * @return true if cancelled
     */
    public boolean isCancelled() {
        return this.isCancelled.get();
    }
    //
    /**
     * Returns the fraction of the calculation done so far.
     *
     * @return progress between 0 and 1
     */
    public double getProgress() {
        return this.progress;
    }
    //
    /**
     * Sets the listener that receives the progress (fraction between 0 and 1) from the calculating thread, e.g. a
     * method reference that updates the progress of a JavaFX task.
     *
     * @param aProgressListener progress listener; null removes the listener
     */
    public void setProgressListener(DoubleConsumer aProgressListener) {
        this.progressListener = aProgressListener;
    }
    //
    /**
     * Returns the molecules whose features are calculated.
     *
     * @return unmodifiable list of molecules
     */
    public List<MoleculeDataModel> getMoleculeList() {
        return this.moleculeList;
    }
    //
    /**
     * Returns the feature sources in column order.
     *
     * @return unmodifiable list of feature sources
     */
    public List<IFeatureSource> getFeatureSources() {
        return this.featureSourceList;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Returns whether the task was cancelled or the current thread was interrupted.
     *
     * @return true if the calculation is to be aborted
     */
    private boolean isCancelledOrInterrupted() {
        return this.isCancelled.get() || Thread.currentThread().isInterrupted();
    }
    //
    /**
     * Sets the progress and reports it to the listener.
     *
     * @param aProgress fraction of the calculation done so far
     */
    private void updateProgress(double aProgress) {
        this.progress = aProgress;
        DoubleConsumer tmpListener = this.progressListener;
        if (tmpListener != null) {
            tmpListener.accept(aProgress);
        }
    }
    //</editor-fold>
}
