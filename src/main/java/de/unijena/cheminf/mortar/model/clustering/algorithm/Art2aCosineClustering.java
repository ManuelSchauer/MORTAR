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
import de.unijena.cheminf.mortar.model.clustering.art2a.Art2aKernel;
import de.unijena.cheminf.mortar.model.clustering.art2a.Art2aResult;

import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;

/**
 * Classic ART-2A with the cosine similarity of L2-normalised, contrast-enhanced vectors (kernel {@link Art2aKernel}); for
 * binary vectors the cosine equals the Ochiai coefficient. The vigilance in (0,1) is the minimum similarity between a
 * molecule vector and its cluster vector; a higher vigilance gives more and smaller clusters. Default algorithm of the
 * clustering.
 * <p>
 * Settings and their defaults see {@link AbstractArt2aClustering}; the convergence threshold is the
 * minimum cosine between a cluster vector before and after an epoch (default {@value #CONVERGENCE_THRESHOLD_DEFAULT}, in (0,1]).
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class Art2aCosineClustering extends AbstractArt2aClustering {
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Stable name of the algorithm, the key of its persisted settings.
     */
    public static final String ALGORITHM_NAME = "ART_2A_COSINE";
    /**
     * Default convergence threshold (default of the kernel): the minimum cosine between a cluster vector before and after an epoch.
     */
    public static final double CONVERGENCE_THRESHOLD_DEFAULT = 0.99;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, creates the settings with their default values.
     */
    public Art2aCosineClustering() {
        super("Art2aCosineClustering");
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * {@inheritDoc}
     */
    @Override
    public String getName() {
        return Art2aCosineClustering.ALGORITHM_NAME;
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    public String getDisplayName() {
        return Message.get("Art2aCosineClustering.displayName");
    }
    //</editor-fold>
    //
    //<editor-fold desc="protected methods" defaultstate="collapsed">
    /**
     * {@inheritDoc}
     */
    @Override
    protected double getConvergenceThresholdDefault() {
        return Art2aCosineClustering.CONVERGENCE_THRESHOLD_DEFAULT;
    }
    //
    /**
     * Returns whether the given value is a valid convergence threshold, i.e. in (0,1] as float.
     *
     * @param aValue convergence threshold
     * @return true if valid
     */
    @Override
    protected boolean isValidConvergenceThreshold(double aValue) {
        return (float) aValue > 0.0f && (float) aValue <= 1.0f;
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    protected AbstractArt2aClustering createNewInstance() {
        return new Art2aCosineClustering();
    }
    //
    /**
     * Runs the kernel {@link Art2aKernel} with its data preprocessing and the current settings.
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
        Art2aKernel tmpKernel = new Art2aKernel(aData, this.getMaximumNumberOfClusters(), this.getMaximumNumberOfEpochs(),
                this.getConvergenceThreshold(), this.getLearningParameter(), this.getOffsetForContrastEnhancement(), this.getRandomSeed(), true);
        Art2aResult tmpResult = tmpKernel.getClusterResult(aVigilance, anIsParallelWinnerCalculation, anIsCancelledSupplier);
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
