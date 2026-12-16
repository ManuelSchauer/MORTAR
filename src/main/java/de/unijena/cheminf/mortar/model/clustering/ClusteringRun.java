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

import de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.clustering.algorithm.ResolutionScale;
import de.unijena.cheminf.mortar.model.clustering.algorithm.StepDirection;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureColumn;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeaturePreprocessing;
import de.unijena.cheminf.mortar.model.clustering.feature.FragmentFingerprintSource;
import de.unijena.cheminf.mortar.model.clustering.feature.RemovedFeature;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.OptionalDouble;
import java.util.TreeMap;
import java.util.concurrent.CancellationException;
import java.util.concurrent.ConcurrentHashMap;
import java.util.function.BooleanSupplier;

/**
 * A clustering run: the clustered molecules, their raw feature matrix, the prepared matrix (after transformation and
 * filtering), the columns removed by the filter with their reasons, the COUNT columns left untransformed because of
 * negative values, the preprocessing settings, the algorithm with its settings at the time of the run and the current
 * clustering result. Immutable apart from the kept results (see below); a run with another result (e.g. after "Finer")
 * is created with {@link #withResult(ClusteringResult)} and shares the matrices and the kept results.
 * <p>
 * The prepared matrix can be clustered again at another resolution without recalculating or preprocessing the features
 * (see {@link #cluster(double, BooleanSupplier)}), which is used by the steps "Finer" and "Coarser" (see
 * {@link #step(StepDirection, BooleanSupplier)}) and by a parameter scan.
 * <p>
 * <b>Kept results:</b> the prepared matrix and the copy of the algorithm of a run never change, so the clustering at a
 * resolution is deterministic. The run therefore keeps the complete (not cancelled) results at the steps of its
 * resolution scale, shared by all runs created with {@link #withResult(ClusteringResult)}: the result of the run itself,
 * every result applied with {@link #withResult(ClusteringResult)}, the results evaluated by the steps and by a parameter
 * scan (see {@link #getOrCluster(double, BooleanSupplier)}). Only the steps are kept, so their number is bounded by the
 * scale; a result cancelled after an epoch is never kept. The kept results make stepping back to an evaluated step free
 * and tell the availability of the steps (see {@link #canStep(StepDirection)}). They may be read and added from several
 * threads.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ClusteringRun {
    //<editor-fold desc="private static final class ClusteringHolder" defaultstate="collapsed">
    /**
     * Holder of the prepared clustering of a run and of the runs derived from it.
     */
    private static final class ClusteringHolder {
        /**
         * Prepared clustering, null until first use.
         */
        private RunClustering clustering;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Clustered molecules, the rows of the matrices.
     */
    private final List<MoleculeDataModel> moleculeList;
    /**
     * Raw feature matrix.
     */
    private final FeatureMatrix rawMatrix;
    /**
     * Prepared feature matrix that is clustered.
     */
    private final FeatureMatrix preparedMatrix;
    /**
     * Columns removed by the filter with their reasons.
     */
    private final List<RemovedFeature> removedFeatureList;
    /**
     * COUNT columns that were left untransformed because they contain negative values.
     */
    private final List<FeatureColumn> untransformedColumnList;
    /**
     * Preprocessing settings of the run.
     */
    private final FeaturePreprocessing preprocessing;
    /**
     * Copy of the algorithm with its settings at the time of the run, never handed out.
     */
    private final IClusteringAlgorithm algorithm;
    /**
     * Name of the fragmentation whose fragment fingerprint is part of the features, null if none.
     */
    private final String fragmentationName;
    /**
     * Numbers of the dictionary of the fragment fingerprint, null if none is known.
     */
    private final FragmentFingerprintSource.DictionaryStatistics fragmentDictionaryStatistics;
    /**
     * Current clustering result.
     */
    private final ClusteringResult result;
    /**
     * Complete results at the steps of the resolution scale by their resolution, shared with the runs created by
     * {@link #withResult(ClusteringResult)}; thread-safe.
     */
    private final Map<Double, ClusteringResult> stepResultMap;
    /**
     * Clustering of the prepared matrix for any resolution, prepared on first use and shared with the runs of
     * {@link #withResult(ClusteringResult)}.
     */
    private final ClusteringHolder clusteringHolder;
    //</editor-fold>
    //
    //<editor-fold desc="Constructors" defaultstate="collapsed">
    /**
     * Constructor of a run without untransformed columns, see
     * {@link #ClusteringRun(FeatureMatrix, FeatureMatrix, List, List, FeaturePreprocessing, IClusteringAlgorithm, String, ClusteringResult)}.
     *
     * @param aRawMatrix raw feature matrix; its molecules are the molecules of the run
     * @param aPreparedMatrix prepared feature matrix with the same molecules
     * @param aRemovedFeatureList columns removed by the filter; copied
     * @param aPreprocessing preprocessing settings
     * @param anAlgorithm algorithm with the settings of the run; copied
     * @param aFragmentationName name of the fragmentation whose fragment fingerprint is part of the features, null if
     *                           none
     * @param aResult clustering result of the prepared matrix
     * @throws NullPointerException if a parameter other than the fragmentation name is null
     * @throws IllegalArgumentException if the matrices or the result do not have the same rows, or the result was not
     *                                  calculated with the algorithm
     */
    public ClusteringRun(FeatureMatrix aRawMatrix, FeatureMatrix aPreparedMatrix, List<RemovedFeature> aRemovedFeatureList,
                         FeaturePreprocessing aPreprocessing, IClusteringAlgorithm anAlgorithm, String aFragmentationName,
                         ClusteringResult aResult) throws NullPointerException, IllegalArgumentException {
        this(aRawMatrix, aPreparedMatrix, aRemovedFeatureList, List.of(), aPreprocessing, anAlgorithm, aFragmentationName, aResult);
    }
    //
    /**
     * Constructor. The algorithm is copied, so later changes of its settings do not affect the run.
     *
     * @param aRawMatrix raw feature matrix; its molecules are the molecules of the run
     * @param aPreparedMatrix prepared feature matrix with the same molecules
     * @param aRemovedFeatureList columns removed by the filter; copied
     * @param anUntransformedColumnList COUNT columns left untransformed because of negative values (see
     *                                  {@link FeaturePreprocessing}); copied
     * @param aPreprocessing preprocessing settings
     * @param anAlgorithm algorithm with the settings of the run; copied
     * @param aFragmentationName name of the fragmentation whose fragment fingerprint is part of the features, null if
     *                           none
     * @param aResult clustering result of the prepared matrix
     * @throws NullPointerException if a parameter other than the fragmentation name is null
     * @throws IllegalArgumentException if the matrices or the result do not have the same rows, or the result was not
     *                                  calculated with the algorithm
     */
    public ClusteringRun(FeatureMatrix aRawMatrix, FeatureMatrix aPreparedMatrix, List<RemovedFeature> aRemovedFeatureList,
                         List<FeatureColumn> anUntransformedColumnList, FeaturePreprocessing aPreprocessing,
                         IClusteringAlgorithm anAlgorithm, String aFragmentationName, ClusteringResult aResult)
            throws NullPointerException, IllegalArgumentException {
        this(aRawMatrix, aPreparedMatrix, aRemovedFeatureList, anUntransformedColumnList, aPreprocessing, anAlgorithm, aFragmentationName,
                null, aResult);
    }
    //
    /**
     * Constructor with the numbers of the dictionary of the fragment fingerprint. The algorithm is copied, so later
     * changes of its settings do not affect the run.
     *
     * @param aRawMatrix raw feature matrix; its molecules are the molecules of the run
     * @param aPreparedMatrix prepared feature matrix with the same molecules
     * @param aRemovedFeatureList columns removed by the filter; copied
     * @param anUntransformedColumnList COUNT columns left untransformed because of negative values (see
     *                                  {@link FeaturePreprocessing}); copied
     * @param aPreprocessing preprocessing settings
     * @param anAlgorithm algorithm with the settings of the run; copied
     * @param aFragmentationName name of the fragmentation whose fragment fingerprint is part of the features, null if
     *                           none
     * @param aFragmentDictionaryStatistics numbers of the dictionary of the fragment fingerprint (how many fragments
     *                                      its limits dropped), null if none is known
     * @param aResult clustering result of the prepared matrix
     * @throws NullPointerException if a parameter other than the fragmentation name and the statistics is null
     * @throws IllegalArgumentException if the matrices or the result do not have the same rows, or the result was not
     *                                  calculated with the algorithm
     */
    public ClusteringRun(FeatureMatrix aRawMatrix, FeatureMatrix aPreparedMatrix, List<RemovedFeature> aRemovedFeatureList,
                         List<FeatureColumn> anUntransformedColumnList, FeaturePreprocessing aPreprocessing,
                         IClusteringAlgorithm anAlgorithm, String aFragmentationName,
                         FragmentFingerprintSource.DictionaryStatistics aFragmentDictionaryStatistics, ClusteringResult aResult)
            throws NullPointerException, IllegalArgumentException {
        this.fragmentDictionaryStatistics = aFragmentDictionaryStatistics;
        this.rawMatrix = Objects.requireNonNull(aRawMatrix, "Given raw matrix is null.");
        this.preparedMatrix = Objects.requireNonNull(aPreparedMatrix, "Given prepared matrix is null.");
        this.removedFeatureList = List.copyOf(Objects.requireNonNull(aRemovedFeatureList, "Given removed features are null."));
        this.untransformedColumnList = List.copyOf(Objects.requireNonNull(anUntransformedColumnList, "Given untransformed columns are null."));
        this.preprocessing = Objects.requireNonNull(aPreprocessing, "Given preprocessing is null.");
        this.algorithm = Objects.requireNonNull(anAlgorithm, "Given algorithm is null.").copy();
        this.fragmentationName = aFragmentationName;
        this.moleculeList = aRawMatrix.getMolecules();
        if (!this.moleculeList.equals(aPreparedMatrix.getMolecules())) {
            throw new IllegalArgumentException("The raw and the prepared matrix have different rows.");
        }
        this.result = this.checkResult(aResult);
        this.stepResultMap = new ConcurrentHashMap<>(16);
        this.clusteringHolder = new ClusteringHolder();
        this.keepIfStep(aResult);
    }
    //
    /**
     * Constructor of a run with the molecules, matrices, preprocessing, algorithm and kept results of the given run and
     * another result, see {@link #withResult(ClusteringResult)}.
     *
     * @param aTemplateRun run whose components are taken over
     * @param aResult clustering result
     * @throws NullPointerException if the result is null
     * @throws IllegalArgumentException if the result has other rows or another algorithm
     */
    private ClusteringRun(ClusteringRun aTemplateRun, ClusteringResult aResult) throws NullPointerException, IllegalArgumentException {
        this.rawMatrix = aTemplateRun.rawMatrix;
        this.preparedMatrix = aTemplateRun.preparedMatrix;
        this.removedFeatureList = aTemplateRun.removedFeatureList;
        this.untransformedColumnList = aTemplateRun.untransformedColumnList;
        this.preprocessing = aTemplateRun.preprocessing;
        this.algorithm = aTemplateRun.algorithm;
        this.fragmentationName = aTemplateRun.fragmentationName;
        this.fragmentDictionaryStatistics = aTemplateRun.fragmentDictionaryStatistics;
        this.moleculeList = aTemplateRun.moleculeList;
        this.result = this.checkResult(aResult);
        this.stepResultMap = aTemplateRun.stepResultMap;
        this.clusteringHolder = aTemplateRun.clusteringHolder;
        this.keepIfStep(aResult);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the clustered molecules, the rows of the matrices and the result.
     *
     * @return unmodifiable list of molecules
     */
    public List<MoleculeDataModel> getMolecules() {
        return this.moleculeList;
    }
    //
    /**
     * Returns the raw feature matrix.
     *
     * @return raw matrix
     */
    public FeatureMatrix getRawMatrix() {
        return this.rawMatrix;
    }
    //
    /**
     * Returns the prepared feature matrix that is clustered.
     *
     * @return prepared matrix
     */
    public FeatureMatrix getPreparedMatrix() {
        return this.preparedMatrix;
    }
    //
    /**
     * Returns the columns removed by the filter with their reasons, in the order of removal.
     *
     * @return unmodifiable list of removed columns
     */
    public List<RemovedFeature> getRemovedFeatures() {
        return this.removedFeatureList;
    }
    //
    /**
     * Returns the numbers of the dictionary of the fragment fingerprint, i.e. how many fragments its limits dropped.
     *
     * @return dictionary statistics, null if the run has no fragment fingerprint or they are not known
     */
    public FragmentFingerprintSource.DictionaryStatistics getFragmentDictionaryStatistics() {
        return this.fragmentDictionaryStatistics;
    }
    //
    /**
     * Returns the COUNT columns that were left untransformed because they contain negative values, see
     * {@link FeaturePreprocessing}.
     *
     * @return unmodifiable list of columns, usually empty
     */
    public List<FeatureColumn> getUntransformedColumns() {
        return this.untransformedColumnList;
    }
    //
    /**
     * Returns the preprocessing settings of the run.
     *
     * @return preprocessing settings
     */
    public FeaturePreprocessing getPreprocessing() {
        return this.preprocessing;
    }
    //
    /**
     * Returns a copy of the algorithm with the settings of the run.
     *
     * @return algorithm copy
     */
    public IClusteringAlgorithm getAlgorithm() {
        return this.algorithm.copy();
    }
    //
    /**
     * Returns the stable name of the algorithm of the run.
     *
     * @return algorithm name
     */
    public String getAlgorithmName() {
        return this.algorithm.getName();
    }
    //
    /**
     * Returns the display name of the algorithm of the run.
     *
     * @return algorithm display name
     */
    public String getAlgorithmDisplayName() {
        return this.algorithm.getDisplayName();
    }
    //
    /**
     * Returns the resolution scale of the algorithm of the run.
     *
     * @return resolution scale
     */
    public ResolutionScale getResolutionScale() {
        return this.algorithm.getResolutionScale();
    }
    //
    /**
     * Returns the name of the fragmentation whose fragment fingerprint is part of the features.
     *
     * @return fragmentation name, null if the features contain no fragment fingerprint
     */
    public String getFragmentationName() {
        return this.fragmentationName;
    }
    //
    /**
     * Returns the current clustering result.
     *
     * @return result
     */
    public ClusteringResult getResult() {
        return this.result;
    }
    //
    /**
     * Returns a run with the same molecules, matrices, algorithm and kept results and the given result; a complete
     * result at a step of the scale is kept.
     *
     * @param aResult clustering result of the prepared matrix with the algorithm of this run
     * @return new run
     * @throws NullPointerException if the result is null
     * @throws IllegalArgumentException if the result has other rows or another algorithm
     */
    public ClusteringRun withResult(ClusteringResult aResult) throws NullPointerException, IllegalArgumentException {
        return new ClusteringRun(this, aResult);
    }
    //
    /**
     * Clusters the prepared matrix again with the algorithm of the run and the given resolution; the run is not changed.
     *
     * @param aResolution value of the resolution parameter, valid for the resolution scale
     * @param anIsCancelledSupplier returns true if the clustering is to be cancelled
     * @return new result, marked as cancelled if the algorithm was cancelled during the clustering
     * @throws NullPointerException if the supplier is null
     * @throws IllegalArgumentException if the resolution is not valid
     * @throws CancellationException if the clustering was cancelled before it started
     * @throws Exception if the clustering fails
     */
    public ClusteringResult cluster(double aResolution, BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, IllegalArgumentException, CancellationException, Exception {
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        if (!this.getResolutionScale().isValidValue(aResolution)) {
            throw new IllegalArgumentException("Invalid resolution " + aResolution + ".");
        }
        return this.getClustering().cluster(aResolution, anIsCancelledSupplier);
    }
    //
    /**
     * Returns the result at the given resolution, from the kept results if there is one, otherwise clustered with
     * {@link #cluster(double, BooleanSupplier)}; a complete result at a step of the scale is kept, see the class
     * description. The run is not changed otherwise.
     *
     * @param aResolution value of the resolution parameter, valid for the resolution scale
     * @param anIsCancelledSupplier returns true if the clustering is to be cancelled; not queried for a kept result
     * @return kept or new result; a new result is marked as cancelled if the algorithm was cancelled during the
     *         clustering
     * @throws NullPointerException if the supplier is null
     * @throws IllegalArgumentException if the resolution is not valid
     * @throws CancellationException if the clustering was cancelled before it started
     * @throws Exception if the clustering fails
     */
    public ClusteringResult getOrCluster(double aResolution, BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, IllegalArgumentException, CancellationException, Exception {
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        ClusteringResult tmpKeptResult = this.getKeptResult(aResolution);
        if (tmpKeptResult != null) {
            return tmpKeptResult;
        }
        ClusteringResult tmpResult = this.cluster(aResolution, anIsCancelledSupplier);
        this.keepIfStep(tmpResult);
        return tmpResult;
    }
    //
    /**
     * Returns the kept result at the given resolution, see the class description.
     *
     * @param aResolution value of the resolution parameter
     * @return kept result or null if there is none (not evaluated yet, cancelled, or not a step of the scale)
     */
    public ClusteringResult getKeptResult(double aResolution) {
        return Double.isNaN(aResolution) ? null : this.stepResultMap.get(aResolution);
    }
    //
    /**
     * Returns all results the run has: the kept results (see the class description) and the current result, if it is
     * not kept (e.g. a result taken over from a parameter scan between two steps of the scale, or a cancelled one), in
     * ascending order of the resolution; of a kept resolution, the current result is returned if it has this resolution.
     *
     * @return new list of results, at least the current one
     */
    public List<ClusteringResult> getCalculatedResults() {
        Map<Double, ClusteringResult> tmpResultMap = new TreeMap<>(this.stepResultMap);
        tmpResultMap.put(this.result.getResolution(), this.result);
        return new ArrayList<>(tmpResultMap.values());
    }
    //
    /**
     * Returns whether a step in the given direction may change the clustering: false if the scale has no further step in
     * this direction from the resolution of the current result, or if all further steps in this direction are kept (see
     * the class description) and have the current number of clusters; true otherwise, also if this is not known yet
     * (a step may then still end without change, see {@link #step(StepDirection, BooleanSupplier)}).
     *
     * @param aDirection direction
     * @return true if a step in this direction may give another number of clusters
     * @throws NullPointerException if the direction is null
     */
    public boolean canStep(StepDirection aDirection) throws NullPointerException {
        Objects.requireNonNull(aDirection, "Given direction is null.");
        ResolutionScale tmpScale = this.getResolutionScale();
        int tmpCurrentNumberOfClusters = this.result.getNumberOfClusters();
        OptionalDouble tmpNextValue = tmpScale.getNextValue(this.result.getResolution(), aDirection);
        while (tmpNextValue.isPresent()) {
            ClusteringResult tmpKeptResult = this.getKeptResult(tmpNextValue.getAsDouble());
            if (tmpKeptResult == null || tmpKeptResult.getNumberOfClusters() != tmpCurrentNumberOfClusters) {
                return true;
            }
            tmpNextValue = tmpScale.getNextValue(tmpNextValue.getAsDouble(), aDirection);
        }
        return false;
    }
    //
    /**
     * Steps from the resolution of the current result in the given direction ("Finer" or "Coarser"). Consecutive steps
     * of the scale with the same number of clusters form a plateau; a step lands on the coarsest step of the next
     * plateau in its direction:
     * <ol>
     *     <li>The steps of the scale from the current resolution in the given direction are evaluated, and the steps with
     *     the current number of clusters are skipped. The first step with another number of clusters is the start of
     *     the next plateau; if there is none until the end of the scale, the step ends without change. From a
     *     resolution between two steps (e.g. taken over from a parameter scan), this is the next step in the direction
     *     whose number of clusters differs from the current one.</li>
     *     <li>"Finer" lands on this step, the coarsest one of the plateau. "Coarser" evaluates the following steps as
     *     long as they have the number of clusters of the plateau and lands on the last of them, the coarsest one.</li>
     * </ol>
     * So "Finer" from the base value over steps with equal numbers of clusters and "Coarser" back land on the same
     * steps, and "Coarser" ends at the base value of the scale (if it is the coarsest step). A step is evaluated with
     * {@link #getOrCluster(double, BooleanSupplier)}, so kept results cost no clustering and new complete results at the
     * steps are kept. The run is not changed otherwise; apply a changed result with {@link #withResult(ClusteringResult)}.
     * <p>
     * Cancellation: if the supplier returns true before the step starts, a {@link CancellationException} is thrown; it
     * is queried before every clustering that has to be calculated and passed to the algorithm. If the step is
     * cancelled before another number of clusters was found, it ends with the status
     * {@link ResolutionStepResult.Status#CANCELLED} and no result, or with the result of the completed epochs if the
     * algorithm was cancelled during a clustering; if it is cancelled while "Coarser" looks for the end of the plateau,
     * it ends with the same status and the coarsest complete result of the plateau found so far.
     *
     * @param aDirection direction of the step
     * @param anIsCancelledSupplier returns true if the step is to be cancelled
     * @return result of the step
     * @throws NullPointerException if a parameter is null
     * @throws CancellationException if the step was cancelled before it started
     * @throws Exception if a clustering fails
     */
    public ResolutionStepResult step(StepDirection aDirection, BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, CancellationException, Exception {
        Objects.requireNonNull(aDirection, "Given direction is null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        if (anIsCancelledSupplier.getAsBoolean()) {
            throw new CancellationException("Step cancelled before it started.");
        }
        ResolutionScale tmpScale = this.getResolutionScale();
        int tmpCurrentNumberOfClusters = this.result.getNumberOfClusters();
        List<ClusteringResult> tmpEvaluatedResults = new ArrayList<>();
        int[] tmpNumberOfClusterings = new int[1];
        //1. skip the steps with the current number of clusters
        ClusteringResult tmpLanding = null;
        OptionalDouble tmpNextValue = tmpScale.getNextValue(this.result.getResolution(), aDirection);
        while (tmpNextValue.isPresent()) {
            ClusteringResult tmpResult = this.evaluateStep(tmpNextValue.getAsDouble(), anIsCancelledSupplier, tmpEvaluatedResults,
                    tmpNumberOfClusterings);
            if (tmpResult == null || tmpResult.isCancelled()) {
                return new ResolutionStepResult(aDirection, ResolutionStepResult.Status.CANCELLED, tmpResult, tmpEvaluatedResults,
                        tmpNumberOfClusterings[0]);
            }
            if (tmpResult.getNumberOfClusters() != tmpCurrentNumberOfClusters) {
                tmpLanding = tmpResult;
                break;
            }
            tmpNextValue = tmpScale.getNextValue(tmpNextValue.getAsDouble(), aDirection);
        }
        if (tmpLanding == null) {
            return new ResolutionStepResult(aDirection, ResolutionStepResult.Status.NO_CHANGE, null, tmpEvaluatedResults,
                    tmpNumberOfClusterings[0]);
        }
        //2. "Coarser": to the coarsest step of the plateau
        if (aDirection == StepDirection.COARSER) {
            tmpNextValue = tmpScale.getNextValue(tmpLanding.getResolution(), aDirection);
            while (tmpNextValue.isPresent()) {
                ClusteringResult tmpResult = this.evaluateStep(tmpNextValue.getAsDouble(), anIsCancelledSupplier, tmpEvaluatedResults,
                        tmpNumberOfClusterings);
                if (tmpResult == null || tmpResult.isCancelled()) {
                    return new ResolutionStepResult(aDirection, ResolutionStepResult.Status.CANCELLED, tmpLanding, tmpEvaluatedResults,
                            tmpNumberOfClusterings[0]);
                }
                if (tmpResult.getNumberOfClusters() != tmpLanding.getNumberOfClusters()) {
                    break;
                }
                tmpLanding = tmpResult;
                tmpNextValue = tmpScale.getNextValue(tmpNextValue.getAsDouble(), aDirection);
            }
        }
        return new ResolutionStepResult(aDirection, ResolutionStepResult.Status.CHANGED, tmpLanding, tmpEvaluatedResults,
                tmpNumberOfClusterings[0]);
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private methods" defaultstate="collapsed">
    /**
     * Takes over the clustering with which the result of this run was calculated, so that it is not prepared again.
     *
     * @param aClustering prepared clustering of the matrices of this run with the settings of its algorithm
     * @throws NullPointerException if the clustering is null
     */
    void adoptClustering(RunClustering aClustering) throws NullPointerException {
        Objects.requireNonNull(aClustering, "Given clustering is null.");
        synchronized (this.clusteringHolder) {
            if (this.clusteringHolder.clustering == null) {
                this.clusteringHolder.clustering = aClustering;
            }
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Returns the clustering of the prepared matrix for any resolution, prepared once per run (see
     * {@link RunClustering}); concurrent first calls wait for one preparation.
     *
     * @return prepared clustering
     * @throws Exception if the preparation fails
     */
    private RunClustering getClustering() throws Exception {
        synchronized (this.clusteringHolder) {
            if (this.clusteringHolder.clustering == null) {
                this.clusteringHolder.clustering = RunClustering.create(this.algorithm, this.rawMatrix, this.preparedMatrix);
            }
            return this.clusteringHolder.clustering;
        }
    }
    //
    /**
     * Evaluates one step of a step "Finer" or "Coarser": the kept result, or a new clustering unless the step is
     * cancelled; the result is added to the given list and a calculated clustering is counted.
     *
     * @param aResolution step of the scale
     * @param anIsCancelledSupplier returns true if the step is to be cancelled
     * @param anEvaluatedResultList evaluated results (IS CHANGED)
     * @param aNumberOfClusterings number of calculated clusterings in its first element (IS CHANGED)
     * @return result, possibly cancelled after an epoch; null if the step was cancelled before the clustering started
     * @throws Exception if the clustering fails
     */
    private ClusteringResult evaluateStep(double aResolution, BooleanSupplier anIsCancelledSupplier,
                                          List<ClusteringResult> anEvaluatedResultList, int[] aNumberOfClusterings) throws Exception {
        ClusteringResult tmpResult = this.getKeptResult(aResolution);
        if (tmpResult == null) {
            if (anIsCancelledSupplier.getAsBoolean()) {
                return null;
            }
            try {
                tmpResult = this.cluster(aResolution, anIsCancelledSupplier);
            } catch (CancellationException anException) {
                return null;
            }
            aNumberOfClusterings[0]++;
            this.keepIfStep(tmpResult);
        }
        anEvaluatedResultList.add(tmpResult);
        return tmpResult;
    }
    //
    /**
     * Keeps the given result if it is complete (not cancelled) and its resolution is a step of the scale, see the class
     * description.
     *
     * @param aResult result of this run
     */
    private void keepIfStep(ClusteringResult aResult) {
        if (!aResult.isCancelled() && this.getResolutionScale().isStep(aResult.getResolution())) {
            this.stepResultMap.putIfAbsent(aResult.getResolution(), aResult);
        }
    }
    //
    /**
     * Checks that the given result belongs to the prepared matrix and the algorithm of this run.
     *
     * @param aResult result
     * @return the given result
     * @throws NullPointerException if the result is null
     * @throws IllegalArgumentException if the result has another number of rows or another algorithm
     */
    private ClusteringResult checkResult(ClusteringResult aResult) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aResult, "Given result is null.");
        if (aResult.getRowCount() != this.preparedMatrix.getRowCount()) {
            throw new IllegalArgumentException("The result has " + aResult.getRowCount() + " rows, the run " + this.preparedMatrix.getRowCount() + ".");
        }
        if (!aResult.getAlgorithmName().equals(this.algorithm.getName())) {
            throw new IllegalArgumentException("The result was calculated with another algorithm.");
        }
        return aResult;
    }
    //</editor-fold>
}
