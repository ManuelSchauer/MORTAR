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
import de.unijena.cheminf.mortar.model.clustering.art2a.PreprocessedArt2aEuclidData;
import de.unijena.cheminf.mortar.model.clustering.art2a.Utils;


/**
 * ART-2A-Euclid with the squared Euclidean distance of contrast-enhanced vectors (kernel {@link Art2aEuclidKernel}). As
 * for the cosine kernel, a higher vigilance in (0,1) gives more and smaller clusters, but the Euclid kernel reacts to
 * the vigilance only in a narrow range near 1: measured on the tutorial data set and on 2252 natural products, the number
 * of clusters is constant up to a vigilance of 0.72 to 0.92 and changes in the top decade. The scale of this kernel (see
 * {@link #createResolutionScale()}) therefore has the steps 0.90 to 0.99 in steps of 0.01 with the base value 0.90, which
 * gave 7 to 10 different numbers of clusters on these data sets (1 to 3 on the cosine steps 0.1 to 0.9); above 0.99,
 * the maximum number of clusters is soon reached.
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
     * Number of intervals of the search grid between {@value #SEARCH_START} and {@value #SEARCH_END}, a grid spacing of
     * 0.0005.
     */
    public static final int NUMBER_OF_SEARCH_INTERVALS = 290;
    /**
     * Start of the interval of the search for a wanted number of clusters, below the first step, since the number of
     * clusters may already change there.
     */
    public static final String SEARCH_START = "0.85";
    /**
     * End of the interval of the search for a wanted number of clusters, above the last step; higher values soon reach
     * the maximum number of clusters.
     */
    public static final String SEARCH_END = "0.995";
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
     * Creates the scale of the vigilance of the Euclid kernel: the steps 0.90 to 0.99 in steps of 0.01 with the base value
     * 0.90, the allowed values in the open interval (0,1), in which higher values give more clusters, and the search grid
     * from {@value #SEARCH_START} to {@value #SEARCH_END} with a spacing of 0.0005, where the number of clusters of this
     * kernel changes (see the class description). The values of a range scan may still be any value in (0,1) that is
     * also in (0,1) as float, see {@link #isValidVigilance(double)}.
     *
     * @return resolution scale
     */
    @Override
    protected ResolutionScale createResolutionScale() {
        return new ResolutionScale(Message.get("Art2aClustering.resolutionScale.displayName"),
                Message.get("Art2aClustering.resolutionScale.tooltip"), "0.90", "0.99", "0.01", "0.90",
                0.0, false, 1.0, false, true, Art2aEuclidClustering.SEARCH_START, Art2aEuclidClustering.SEARCH_END,
                Art2aEuclidClustering.NUMBER_OF_SEARCH_INTERVALS, AbstractArt2aClustering::isValidVigilance);
    }
    //
    /**
     * Preprocesses the data once with the data preprocessing of the kernel {@link Art2aEuclidKernel} (min-max scaling and contrast
     * enhancement with the current offset) and returns a runner that clusters it with a new kernel of the preprocessed
     * data and the current settings, which gives the same result as a kernel of the raw data with its own preprocessing.
     *
     * @param aData data matrix, one row per molecule, at least two finite columns; only read
     * @return kernel runner, which allows concurrent calls
     * @throws IllegalArgumentException if the data are not valid for the kernel
     */
    @Override
    protected KernelRunner createKernelRunner(float[][] aData) throws IllegalArgumentException {
        if (!Utils.isDataMatrixValid(aData)) {
            throw new IllegalArgumentException("The data matrix is not valid for the kernel.");
        }
        PreprocessedArt2aEuclidData tmpPreprocessedData = Art2aEuclidKernel.getPreprocessedArt2aEuclidData(aData, this.getOffsetForContrastEnhancement());
        int tmpNumberOfRows = aData.length;
        int tmpMaximumNumberOfClusters = this.getMaximumNumberOfClusters();
        int tmpMaximumNumberOfEpochs = this.getMaximumNumberOfEpochs();
        float tmpConvergenceThreshold = this.getConvergenceThreshold();
        float tmpLearningParameter = this.getLearningParameter();
        long tmpRandomSeed = this.getRandomSeed();
        return (aVigilance, anIsParallelWinnerCalculation, anIsCancelledSupplier) -> {
            Art2aEuclidKernel tmpKernel = new Art2aEuclidKernel(tmpPreprocessedData, tmpMaximumNumberOfClusters, tmpMaximumNumberOfEpochs,
                    tmpConvergenceThreshold, tmpLearningParameter, tmpRandomSeed);
            Art2aEuclidResult tmpResult = tmpKernel.getClusterResult(aVigilance, anIsParallelWinnerCalculation, anIsCancelledSupplier);
            int tmpNumberOfClusters = tmpResult.getNumberOfDetectedClusters();
            int[][] tmpMembers = new int[tmpNumberOfClusters][];
            for (int k = 0; k < tmpNumberOfClusters; k++) {
                tmpMembers[k] = tmpResult.getDataVectorIndicesOfCluster(k);
            }
            return new KernelResult(AbstractArt2aClustering.toLabels(tmpNumberOfRows, tmpMembers), tmpNumberOfClusters,
                    tmpResult.getRepresentativeIndicesOfClusters(), tmpResult.getNumberOfEpochs(), tmpResult.isConverged(),
                    tmpResult.isCancelled(), tmpResult.isClusterOverflow());
        };
    }
    //</editor-fold>
}
