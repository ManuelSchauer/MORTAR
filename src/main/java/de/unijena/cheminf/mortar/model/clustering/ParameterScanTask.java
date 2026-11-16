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

import java.util.List;
import java.util.Objects;
import java.util.concurrent.Callable;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.function.BooleanSupplier;
import java.util.function.Consumer;
import java.util.function.DoubleConsumer;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Cancellable parameter scan of a {@link ClusteringRun} in a background thread, in the pattern of the
 * {@link ClusteringTask}: a range scan (see {@link #createRangeScan}) or a target search (see
 * {@link #createTargetSearch}), performed by {@link ParameterScan}. Every finished entry is reported to the entry
 * listener, e.g. to fill the table of a dialog while the scan runs, and the progress to the progress listener; both are
 * called from the threads of the calculation (not the JavaFX application thread), one call at a time.
 * <p>
 * Cancellation via {@link #cancel()} or by interrupting the thread that calls {@link #call()} ends the scan after the current
 * clustering; the task then returns the entries evaluated so far in a result marked as cancelled and does not throw a
 * {@link java.util.concurrent.CancellationException}, see {@link ParameterScan}.
 *
 * @param <T> type of the result, {@link ParameterScan.RangeScanResult} or {@link ParameterScan.TargetSearchResult}
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ParameterScanTask<T> implements Callable<T> {
    //<editor-fold desc="Interface ScanMethod" defaultstate="collapsed">
    /**
     * Method of the scan, a call of {@link ParameterScan#scanRange} or {@link ParameterScan#searchForNumberOfClusters}.
     *
     * @param <R> type of the result
     */
    @FunctionalInterface
    private interface ScanMethod<R> {
        /**
         * Performs the scan.
         *
         * @param anIsCancelledSupplier returns true if the scan is to be cancelled
         * @param anEntryListener receives every finished entry
         * @param aProgressListener receives the progress
         * @return result
         * @throws Exception if a clustering fails
         */
        R perform(BooleanSupplier anIsCancelledSupplier, Consumer<ParameterScan.ScanEntry> anEntryListener,
                  DoubleConsumer aProgressListener) throws Exception;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(ParameterScanTask.class.getName());
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Scanned run.
     */
    private final ClusteringRun run;
    /**
     * Method of the scan.
     */
    private final ScanMethod<T> method;
    /**
     * Maximum number of clusterings of the scan.
     */
    private final int maximumNumberOfClusterings;
    /**
     * True after the task was cancelled.
     */
    private final AtomicBoolean isCancelled;
    //</editor-fold>
    //
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * Fraction of the scan done so far.
     */
    private volatile double progress;
    /**
     * Receives the progress, may be null.
     */
    private volatile DoubleConsumer progressListener;
    /**
     * Receives every finished entry, may be null.
     */
    private volatile Consumer<ParameterScan.ScanEntry> entryListener;
    /**
     * Thread that performs the scan, null before the start.
     */
    private volatile Thread callingThread;
    //</editor-fold>
    //
    //<editor-fold desc="Private constructor" defaultstate="collapsed">
    /**
     * Private constructor, see the static factory methods.
     *
     * @param aRun scanned run
     * @param aMethod method of the scan
     * @param aMaximumNumberOfClusterings maximum number of clusterings of the scan
     */
    private ParameterScanTask(ClusteringRun aRun, ScanMethod<T> aMethod, int aMaximumNumberOfClusterings) {
        this.run = aRun;
        this.method = aMethod;
        this.maximumNumberOfClusterings = aMaximumNumberOfClusterings;
        this.isCancelled = new AtomicBoolean(false);
        this.progress = 0.0;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Creates a range scan of the given run with the given values, see {@link ParameterScan#scanRange}.
     *
     * @param aRun clustering run
     * @param aValueList values of the resolution parameter, at least one, each valid for the scale of the run (e.g. from
     *                   {@link ParameterScan#getRangeValues}); copied
     * @return new task, not started
     * @throws NullPointerException if the run, the list or a value is null
     * @throws IllegalArgumentException if no value is given or a value is not valid for the scale of the run
     */
    public static ParameterScanTask<ParameterScan.RangeScanResult> createRangeScan(ClusteringRun aRun, List<Double> aValueList)
            throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aRun, "Given run is null.");
        List<Double> tmpValues = ParameterScan.checkValues(aRun.getResolutionScale(), aValueList);
        return new ParameterScanTask<>(aRun, (aSupplier, anEntryListener, aProgressListener) ->
                ParameterScan.scanRange(aRun, tmpValues, aSupplier, anEntryListener, aProgressListener), tmpValues.size());
    }
    //
    /**
     * Creates a target search of the given run for the given number of clusters, see
     * {@link ParameterScan#searchForNumberOfClusters}.
     *
     * @param aRun clustering run
     * @param aTargetNumberOfClusters wanted number of clusters, at least 1
     * @return new task, not started
     * @throws NullPointerException if the run is null
     * @throws IllegalArgumentException if the target is smaller than 1
     */
    public static ParameterScanTask<ParameterScan.TargetSearchResult> createTargetSearch(ClusteringRun aRun, int aTargetNumberOfClusters)
            throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aRun, "Given run is null.");
        ParameterScan.checkTarget(aTargetNumberOfClusters);
        return new ParameterScanTask<>(aRun, (aSupplier, anEntryListener, aProgressListener) ->
                ParameterScan.searchForNumberOfClusters(aRun, aTargetNumberOfClusters, aSupplier, anEntryListener, aProgressListener),
                ParameterScan.getMaximumNumberOfSearchClusterings(aRun.getResolutionScale()));
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Performs the scan.
     *
     * @return result, marked as cancelled if the task was cancelled
     * @throws ClusteringInputException if the algorithm cannot cluster the prepared matrix
     * @throws Exception if a clustering fails for another reason
     */
    @Override
    public T call() throws ClusteringInputException, Exception {
        long tmpStartTime = System.nanoTime();
        this.callingThread = Thread.currentThread();
        T tmpResult = this.method.perform(this::isCancelledOrInterrupted, this::reportEntry, this::updateProgress);
        ParameterScanTask.LOGGER.log(Level.INFO, "Parameter scan of {0} molecules finished after {1} ms, cancelled: {2}.",
                new Object[] {this.run.getMolecules().size(), (System.nanoTime() - tmpStartTime) / 1000000L, this.isCancelledOrInterrupted()});
        return tmpResult;
    }
    //
    /**
     * Cancels the scan, see the class description.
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
     * Returns the scanned run.
     *
     * @return run
     */
    public ClusteringRun getRun() {
        return this.run;
    }
    //
    /**
     * Returns the maximum number of clusterings of the scan: the number of values of a range scan, the maximum number of
     * clusterings of a target search (see {@link ParameterScan#getMaximumNumberOfSearchClusterings}).
     *
     * @return maximum number of clusterings
     */
    public int getMaximumNumberOfClusterings() {
        return this.maximumNumberOfClusterings;
    }
    //
    /**
     * Returns the fraction of the scan done so far.
     *
     * @return progress between 0 and 1
     */
    public double getProgress() {
        return this.progress;
    }
    //
    /**
     * Sets the listener that receives the progress (fraction between 0 and 1) from a thread of the calculation.
     *
     * @param aProgressListener progress listener; null removes the listener
     */
    public void setProgressListener(DoubleConsumer aProgressListener) {
        this.progressListener = aProgressListener;
    }
    //
    /**
     * Sets the listener that receives every finished entry from a thread of the calculation as soon as it is finished,
     * i.e. in the order of completion (see {@link ParameterScan}); the entries of the result are in a deterministic
     * order.
     *
     * @param anEntryListener entry listener; null removes the listener
     */
    public void setEntryListener(Consumer<ParameterScan.ScanEntry> anEntryListener) {
        this.entryListener = anEntryListener;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Returns whether the task was cancelled or the thread that performs the scan was interrupted; the scan queries it
     * from several threads, so the interruption of the performing thread is checked, not that of the current thread.
     *
     * @return true if the scan is to be stopped
     */
    private boolean isCancelledOrInterrupted() {
        Thread tmpThread = this.callingThread;
        return this.isCancelled.get() || tmpThread != null && tmpThread.isInterrupted();
    }
    //
    /**
     * Reports a finished entry to the listener.
     *
     * @param anEntry entry
     */
    private void reportEntry(ParameterScan.ScanEntry anEntry) {
        Consumer<ParameterScan.ScanEntry> tmpListener = this.entryListener;
        if (tmpListener != null) {
            tmpListener.accept(anEntry);
        }
    }
    //
    /**
     * Sets the progress and reports it to the listener.
     *
     * @param aProgress fraction of the scan done so far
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
