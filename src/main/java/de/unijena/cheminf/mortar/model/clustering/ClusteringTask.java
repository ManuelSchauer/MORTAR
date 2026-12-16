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

import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeaturePreprocessing;
import de.unijena.cheminf.mortar.model.clustering.feature.FragmentFingerprintSource;
import de.unijena.cheminf.mortar.model.clustering.feature.IFeatureSource;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import java.util.List;
import java.util.Objects;
import java.util.concurrent.Callable;
import java.util.concurrent.CancellationException;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.function.Consumer;
import java.util.function.DoubleConsumer;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Cancellable clustering of a list of molecules in a background thread, in the pattern of the
 * {@link FeatureCalculationTask}: the controller wraps it in a JavaFX task, runs it in its own thread and shows its
 * phase and progress in the status bar. The task calculates the features of the given sources (descriptors are taken
 * from the cache of the descriptor source where available, see {@link FeatureCalculationTask}), preprocesses them (see
 * {@link FeaturePreprocessing}) and clusters the prepared matrix with the given algorithm at the base value of its
 * resolution scale. The result is a {@link ClusteringRun}.
 * <p>
 * Cancellation via {@link #cancel()} or by interrupting the calculating thread: before the clustering algorithm starts,
 * the task ends with a {@link CancellationException} and no result; during the clustering, an algorithm that can stop
 * with a valid partial result (ART-2A after an epoch) ends with it, and the task returns a run with that result
 * (see {@link ClusteringResult#isCancelled()}).
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringTask implements Callable<ClusteringRun> {
    //<editor-fold desc="Enum Phase" defaultstate="collapsed">
    /**
     * Phases of the task, in this order.
     */
    public enum Phase {
        /**
         * The task has not started yet.
         */
        WAITING("ClusteringTask.Phase.waiting"),
        /**
         * The features are calculated.
         */
        CALCULATING_FEATURES("ClusteringTask.Phase.calculatingFeatures"),
        /**
         * The features are transformed and filtered.
         */
        PREPROCESSING("ClusteringTask.Phase.preprocessing"),
        /**
         * The prepared features are clustered.
         */
        CLUSTERING("ClusteringTask.Phase.clustering"),
        /**
         * The task is finished.
         */
        FINISHED("ClusteringTask.Phase.finished");
        //
        /**
         * Message key of the status text.
         */
        private final String messageKey;
        //
        /**
         * Constructor.
         *
         * @param aMessageKey message key of the status text
         */
        Phase(String aMessageKey) {
            this.messageKey = aMessageKey;
        }
        //
        /**
         * Returns the language-specific status text of the phase, e.g. for the status bar.
         *
         * @return status text
         */
        public String getMessage() {
            return Message.get(this.messageKey);
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Share of the feature calculation in the progress; the preprocessing and the clustering share the rest.
     */
    public static final double FEATURE_CALCULATION_PROGRESS_SHARE = 0.8;
    /**
     * Progress at the start of the clustering.
     */
    public static final double CLUSTERING_START_PROGRESS = 0.85;
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(ClusteringTask.class.getName());
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Molecules to cluster.
     */
    private final List<MoleculeDataModel> moleculeList;
    /**
     * Feature calculation of the molecules.
     */
    private final FeatureCalculationTask featureCalculationTask;
    /**
     * Feature sources in column order.
     */
    private final List<IFeatureSource> featureSourceList;
    /**
     * Preprocessing settings.
     */
    private final FeaturePreprocessing preprocessing;
    /**
     * Copy of the algorithm with its settings at the creation of the task.
     */
    private final IClusteringAlgorithm algorithm;
    /**
     * Name of the fragmentation whose fragment fingerprint is part of the features, null if none.
     */
    private final String fragmentationName;
    /**
     * True after the task was cancelled.
     */
    private final AtomicBoolean isCancelled;
    //</editor-fold>
    //
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * Current phase.
     */
    private volatile Phase phase;
    /**
     * Fraction of the task done so far.
     */
    private volatile double progress;
    /**
     * Receives the progress, may be null.
     */
    private volatile DoubleConsumer progressListener;
    /**
     * Receives the phase, may be null.
     */
    private volatile Consumer<Phase> phaseListener;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor.
     *
     * @param aMoleculeList molecules to cluster, at least one; copied
     * @param aFeatureSourceList feature sources in column order; copied
     * @param aPreprocessing preprocessing settings
     * @param anAlgorithm clustering algorithm; copied, so later changes of its settings do not affect the task
     * @param aFragmentationName name of the fragmentation whose fragment fingerprint is part of the features, null if
     *                           none (only stored in the run)
     * @throws NullPointerException if a parameter other than the fragmentation name, a molecule or a source is null
     * @throws IllegalArgumentException if no molecule is given
     */
    public ClusteringTask(List<MoleculeDataModel> aMoleculeList, List<IFeatureSource> aFeatureSourceList, FeaturePreprocessing aPreprocessing,
                          IClusteringAlgorithm anAlgorithm, String aFragmentationName) throws NullPointerException, IllegalArgumentException {
        this.featureCalculationTask = new FeatureCalculationTask(aMoleculeList, aFeatureSourceList);
        this.featureSourceList = List.copyOf(aFeatureSourceList);
        this.moleculeList = this.featureCalculationTask.getMoleculeList();
        if (this.moleculeList.isEmpty()) {
            throw new IllegalArgumentException("No molecules to cluster.");
        }
        this.preprocessing = Objects.requireNonNull(aPreprocessing, "Given preprocessing is null.");
        this.algorithm = Objects.requireNonNull(anAlgorithm, "Given algorithm is null.").copy();
        this.fragmentationName = aFragmentationName;
        this.isCancelled = new AtomicBoolean(false);
        this.phase = Phase.WAITING;
        this.progress = 0.0;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Calculates the features, preprocesses them and clusters them at the base value of the resolution scale of the
     * algorithm.
     *
     * @return clustering run; its result is marked as cancelled if the clustering was cancelled after an epoch
     * @throws CancellationException if the task was cancelled before the clustering started
     * @throws ClusteringInputException if the algorithm cannot cluster the prepared features, e.g. too few columns
     * @throws IllegalArgumentException if a setting of the task is invalid for the data
     * @throws Exception if the clustering fails for another reason
     */
    @Override
    public ClusteringRun call() throws CancellationException, ClusteringInputException, IllegalArgumentException, Exception {
        long tmpStartTime = System.nanoTime();
        ClusteringTask.LOGGER.log(Level.INFO, "Clustering of {0} molecules with {1} started.",
                new Object[] {this.moleculeList.size(), this.algorithm.getName()});
        try {
            //features
            this.checkCancellation();
            this.setPhase(Phase.CALCULATING_FEATURES);
            this.featureCalculationTask.setProgressListener(aProgress -> this.updateProgress(
                    ClusteringTask.FEATURE_CALCULATION_PROGRESS_SHARE * aProgress));
            FeatureMatrix tmpRawMatrix = this.featureCalculationTask.call();
            //preprocessing
            this.checkCancellation();
            this.setPhase(Phase.PREPROCESSING);
            FeaturePreprocessing.Result tmpFilterResult = this.preprocessing.apply(tmpRawMatrix, this::isCancelledOrInterrupted);
            this.updateProgress(ClusteringTask.CLUSTERING_START_PROGRESS);
            //clustering; the algorithm checks the cancellation before it starts and returns a partial result if it is
            // cancelled later
            this.checkCancellation();
            this.setPhase(Phase.CLUSTERING);
            //prepared once for the first result and every later step and scan of the run
            RunClustering tmpClustering = RunClustering.create(this.algorithm, tmpRawMatrix, tmpFilterResult.filteredMatrix());
            ClusteringResult tmpResult = tmpClustering.cluster(this.algorithm.getResolutionScale().getBaseValue(), this::isCancelledOrInterrupted);
            ClusteringRun tmpRun = new ClusteringRun(tmpRawMatrix, tmpFilterResult.filteredMatrix(), tmpFilterResult.removedFeatures(),
                    tmpFilterResult.untransformedColumns(), this.preprocessing, this.algorithm, this.fragmentationName,
                    this.getFragmentDictionaryStatistics(), tmpResult);
            tmpRun.adoptClustering(tmpClustering);
            this.updateProgress(1.0);
            this.setPhase(Phase.FINISHED);
            ClusteringTask.LOGGER.log(Level.INFO, "Clustering of {0} molecules finished after {1} ms: {2} raw and {3} prepared columns, {4}.",
                    new Object[] {this.moleculeList.size(), (System.nanoTime() - tmpStartTime) / 1000000L, tmpRawMatrix.getColumnCount(),
                            tmpFilterResult.filteredMatrix().getColumnCount(), tmpResult});
            return tmpRun;
        } catch (CancellationException anException) {
            ClusteringTask.LOGGER.log(Level.INFO, "Clustering cancelled in phase {0}.", this.phase);
            throw anException;
        }
    }
    //
    /**
     * Cancels the task, see the class description.
     */
    public void cancel() {
        this.isCancelled.set(true);
        this.featureCalculationTask.cancel();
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
     * Returns the current phase.
     *
     * @return phase
     */
    public Phase getPhase() {
        return this.phase;
    }
    //
    /**
     * Returns the fraction of the task done so far; during the clustering, it stays at
     * {@link #CLUSTERING_START_PROGRESS}, because the algorithm does not report its progress.
     *
     * @return progress between 0 and 1
     */
    public double getProgress() {
        return this.progress;
    }
    //
    /**
     * Sets the listener that receives the progress (fraction between 0 and 1) from the calculating thread.
     *
     * @param aProgressListener progress listener; null removes the listener
     */
    public void setProgressListener(DoubleConsumer aProgressListener) {
        this.progressListener = aProgressListener;
    }
    //
    /**
     * Sets the listener that receives every new phase from the calculating thread, e.g. to show its status text.
     *
     * @param aPhaseListener phase listener; null removes the listener
     */
    public void setPhaseListener(Consumer<Phase> aPhaseListener) {
        this.phaseListener = aPhaseListener;
    }
    //
    /**
     * Returns the molecules to cluster.
     *
     * @return unmodifiable list of molecules
     */
    public List<MoleculeDataModel> getMoleculeList() {
        return this.moleculeList;
    }
    //
    /**
     * Returns the name of the fragmentation whose fragment fingerprint is part of the features.
     *
     * @return fragmentation name, null if none
     */
    public String getFragmentationName() {
        return this.fragmentationName;
    }
    //
    /**
     * Returns the stable name of the algorithm of the task.
     *
     * @return algorithm name
     */
    public String getAlgorithmName() {
        return this.algorithm.getName();
    }
    //
    /**
     * Returns the feature sources of the task in column order, e.g. to describe the features of the run in an export.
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
     * Returns the numbers of the dictionary of the fragment fingerprint among the feature sources, after the features
     * were calculated.
     *
     * @return dictionary statistics, null if there is no fragment fingerprint source
     */
    private FragmentFingerprintSource.DictionaryStatistics getFragmentDictionaryStatistics() {
        for (IFeatureSource tmpSource : this.featureSourceList) {
            if (tmpSource instanceof FragmentFingerprintSource tmpFragmentSource) {
                return tmpFragmentSource.getLastDictionaryStatistics();
            }
        }
        return null;
    }
    //
    /**
     * Returns whether the task was cancelled or the current thread was interrupted.
     *
     * @return true if the task is to be aborted
     */
    private boolean isCancelledOrInterrupted() {
        return this.isCancelled.get() || Thread.currentThread().isInterrupted();
    }
    //
    /**
     * Throws a cancellation exception if the task was cancelled or the thread was interrupted.
     *
     * @throws CancellationException if the task is to be aborted
     */
    private void checkCancellation() throws CancellationException {
        if (this.isCancelledOrInterrupted()) {
            throw new CancellationException("Clustering cancelled.");
        }
    }
    //
    /**
     * Sets the phase and reports it to the listener.
     *
     * @param aPhase new phase
     */
    private void setPhase(Phase aPhase) {
        this.phase = aPhase;
        Consumer<Phase> tmpListener = this.phaseListener;
        if (tmpListener != null) {
            tmpListener.accept(aPhase);
        }
    }
    //
    /**
     * Sets the progress and reports it to the listener.
     *
     * @param aProgress fraction of the task done so far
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
