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
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeaturePreprocessing;
import de.unijena.cheminf.mortar.model.clustering.feature.RemovedFeature;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import java.util.ArrayList;
import java.util.List;
import java.util.Objects;
import java.util.OptionalDouble;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;

/**
 * A clustering run: the clustered molecules, their raw feature matrix, the prepared matrix (after transformation and
 * filtering), the columns removed by the filter with their reasons, the preprocessing settings, the algorithm with its
 * settings at the time of the run and the current clustering result. Immutable; a run with another result (e.g. after
 * "Finer") is created with {@link #withResult(ClusteringResult)} and shares the matrices.
 * <p>
 * The prepared matrix can be clustered again at another resolution without recalculating or preprocessing the features
 * (see {@link #cluster(double, BooleanSupplier)}), which is used by the steps "Finer" and "Coarser" (see
 * {@link #step(StepDirection, BooleanSupplier)}) and by a parameter scan.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ClusteringRun {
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
     * Current clustering result.
     */
    private final ClusteringResult result;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor. The algorithm is copied, so later changes of its settings do not affect the run.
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
        this.rawMatrix = Objects.requireNonNull(aRawMatrix, "Given raw matrix is null.");
        this.preparedMatrix = Objects.requireNonNull(aPreparedMatrix, "Given prepared matrix is null.");
        this.removedFeatureList = List.copyOf(Objects.requireNonNull(aRemovedFeatureList, "Given removed features are null."));
        this.preprocessing = Objects.requireNonNull(aPreprocessing, "Given preprocessing is null.");
        this.algorithm = Objects.requireNonNull(anAlgorithm, "Given algorithm is null.").copy();
        this.fragmentationName = aFragmentationName;
        this.moleculeList = aRawMatrix.getMolecules();
        if (!this.moleculeList.equals(aPreparedMatrix.getMolecules())) {
            throw new IllegalArgumentException("The raw and the prepared matrix have different rows.");
        }
        this.result = this.checkResult(aResult);
    }
    //
    /**
     * Constructor of a run with the molecules, matrices, preprocessing and algorithm of the given run and another
     * result, see {@link #withResult(ClusteringResult)}.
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
        this.preprocessing = aTemplateRun.preprocessing;
        this.algorithm = aTemplateRun.algorithm;
        this.fragmentationName = aTemplateRun.fragmentationName;
        this.moleculeList = aTemplateRun.moleculeList;
        this.result = this.checkResult(aResult);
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
     * Returns a run with the same molecules, matrices and algorithm and the given result.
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
        return this.algorithm.cluster(this.preparedMatrix, aResolution, anIsCancelledSupplier);
    }
    //
    /**
     * Returns whether a step in the given direction is possible from the resolution of the current result.
     *
     * @param aDirection direction
     * @return true if the scale has a further step in this direction
     * @throws NullPointerException if the direction is null
     */
    public boolean canStep(StepDirection aDirection) throws NullPointerException {
        return this.getResolutionScale().hasNextValue(this.result.getResolution(), aDirection);
    }
    //
    /**
     * Steps from the resolution of the current result in the given direction ("Finer" or "Coarser"): the prepared
     * matrix is clustered at the next step of the resolution scale; if the number of clusters equals the current one,
     * the following step is taken, until the number differs or the end of the scale is reached. The run is not changed;
     * apply a changed result with {@link #withResult(ClusteringResult)}.
     * <p>
     * Cancellation: the supplier is queried before every clustering. If it returns true before the first clustering,
     * a {@link CancellationException} is thrown; if it returns true between two clusterings, the step ends with the
     * status {@link ResolutionStepResult.Status#CANCELLED} and no result; if the algorithm is cancelled during a
     * clustering, the step ends with that status and the result of the completed epochs.
     *
     * @param aDirection direction of the step
     * @param anIsCancelledSupplier returns true if the step is to be cancelled
     * @return result of the step
     * @throws NullPointerException if a parameter is null
     * @throws CancellationException if the step was cancelled before the first clustering started
     * @throws Exception if a clustering fails
     */
    public ResolutionStepResult step(StepDirection aDirection, BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, CancellationException, Exception {
        Objects.requireNonNull(aDirection, "Given direction is null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        ResolutionScale tmpScale = this.getResolutionScale();
        int tmpCurrentNumberOfClusters = this.result.getNumberOfClusters();
        List<ClusteringResult> tmpEvaluatedResults = new ArrayList<>();
        OptionalDouble tmpNextValue = tmpScale.getNextValue(this.result.getResolution(), aDirection);
        while (tmpNextValue.isPresent()) {
            ClusteringResult tmpResult;
            try {
                tmpResult = this.cluster(tmpNextValue.getAsDouble(), anIsCancelledSupplier);
            } catch (CancellationException anException) {
                if (tmpEvaluatedResults.isEmpty()) {
                    throw anException;
                }
                return new ResolutionStepResult(aDirection, ResolutionStepResult.Status.CANCELLED, null, tmpEvaluatedResults);
            }
            tmpEvaluatedResults.add(tmpResult);
            if (tmpResult.isCancelled()) {
                return new ResolutionStepResult(aDirection, ResolutionStepResult.Status.CANCELLED, tmpResult, tmpEvaluatedResults);
            }
            if (tmpResult.getNumberOfClusters() != tmpCurrentNumberOfClusters) {
                return new ResolutionStepResult(aDirection, ResolutionStepResult.Status.CHANGED, tmpResult, tmpEvaluatedResults);
            }
            tmpNextValue = tmpScale.getNextValue(tmpNextValue.getAsDouble(), aDirection);
        }
        return new ResolutionStepResult(aDirection, ResolutionStepResult.Status.NO_CHANGE, null, tmpEvaluatedResults);
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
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
