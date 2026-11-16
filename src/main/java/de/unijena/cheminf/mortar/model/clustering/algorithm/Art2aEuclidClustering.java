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

package de.unijena.cheminf.mortar.model.clustering.algorithm;

import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.art2a.Art2aEuclidKernel;
import de.unijena.cheminf.mortar.model.clustering.art2a.Art2aEuclidResult;

import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;

/**
 * ART-2A-Euclid with the squared Euclidean distance of contrast-enhanced vectors (kernel {@link Art2aEuclidKernel}). As
 * for the cosine kernel, a higher vigilance in (0,1) gives more and smaller clusters; according to the experience with
 * the previous MORTAR clustering, the Euclid kernel reacts to the vigilance only in a narrow range.
 * <p>
 * Settings and their defaults see {@link AbstractArt2aClustering}; the convergence threshold is the
 * maximum shift of a cluster vector during an epoch (default {@value #CONVERGENCE_THRESHOLD_DEFAULT}, greater than 0).
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class Art2aEuclidClustering extends AbstractArt2aClustering {
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Stable name of the algorithm, the key of its persisted settings.
     */
    public static final String ALGORITHM_NAME = "ART_2A_EUCLID";
    /**
     * Default convergence threshold (default of the kernel): the maximum shift of a cluster vector during an epoch.
     */
    public static final double CONVERGENCE_THRESHOLD_DEFAULT = 0.1;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, creates the settings with their default values.
     */
    public Art2aEuclidClustering() {
        super("Art2aEuclidClustering");
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * {@inheritDoc}
     */
    @Override
    public String getName() {
        return Art2aEuclidClustering.ALGORITHM_NAME;
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    public String getDisplayName() {
        return Message.get("Art2aEuclidClustering.displayName");
    }
    //</editor-fold>
    //
    //<editor-fold desc="protected methods" defaultstate="collapsed">
    /**
     * {@inheritDoc}
     */
    @Override
    protected double getConvergenceThresholdDefault() {
        return Art2aEuclidClustering.CONVERGENCE_THRESHOLD_DEFAULT;
    }
    //
    /**
     * Returns whether the given value is a valid convergence threshold, i.e. greater than 0 as float.
     *
     * @param aValue convergence threshold
     * @return true if valid
     */
    @Override
    protected boolean isValidConvergenceThreshold(double aValue) {
        return (float) aValue > 0.0f && Float.isFinite((float) aValue);
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    protected AbstractArt2aClustering createNewInstance() {
        return new Art2aEuclidClustering();
    }
    //
    /**
     * Runs the kernel {@link Art2aEuclidKernel} with its data preprocessing and the current settings.
     *
     * @param aData data matrix, one row per molecule, at least two finite columns; not changed by the kernel
     * @param aVigilance vigilance in (0,1)
     * @param anIsParallelWinnerCalculation true: the winner cluster is searched in parallel
     * @param anIsCancelledSupplier queried before the start and at the end of every epoch
     * @return kernel result
     * @throws CancellationException if the clustering was cancelled before it started
     * @throws Exception if the kernel fails
     */
    @Override
    protected KernelResult runKernel(float[][] aData, float aVigilance, boolean anIsParallelWinnerCalculation,
                                     BooleanSupplier anIsCancelledSupplier) throws CancellationException, Exception {
        Art2aEuclidKernel tmpKernel = new Art2aEuclidKernel(aData, this.getMaximumNumberOfClusters(), this.getMaximumNumberOfEpochs(),
                this.getConvergenceThreshold(), this.getLearningParameter(), this.getOffsetForContrastEnhancement(), this.getRandomSeed(), true);
        Art2aEuclidResult tmpResult = tmpKernel.getClusterResult(aVigilance, anIsParallelWinnerCalculation, anIsCancelledSupplier);
        int tmpNumberOfClusters = tmpResult.getNumberOfDetectedClusters();
        int[][] tmpMembers = new int[tmpNumberOfClusters][];
        for (int k = 0; k < tmpNumberOfClusters; k++) {
            tmpMembers[k] = tmpResult.getDataVectorIndicesOfCluster(k);
        }
        return new KernelResult(AbstractArt2aClustering.toLabels(aData.length, tmpMembers), tmpNumberOfClusters,
                tmpResult.getRepresentativeIndicesOfClusters(), tmpResult.getNumberOfEpochs(), tmpResult.isConverged(),
                tmpResult.isCancelled(), tmpResult.isClusterOverflow());
    }
    //</editor-fold>
}
