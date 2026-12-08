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
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;

import java.util.Arrays;
import java.util.Objects;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;

/**
 * Clustering of the prepared matrix of one run for any value of the resolution parameter, prepared once (see
 * {@link IClusteringAlgorithm#prepare(FeatureMatrix)}) and used for the first result, every step and every scan of the
 * run. Molecules for which no feature value could be calculated (all values of their row of the raw matrix are missing,
 * e.g. because the molecule could not be prepared for the descriptor calculation) are not given to the algorithm, since
 * their prepared row would consist of imputed medians only and they would be clustered as an average molecule; they get
 * the label {@link ClusteringResult#UNCLUSTERED_LABEL} in every result. Without such molecules, the results are those of
 * the algorithm itself. Instances allow concurrent calls.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
final class RunClustering {
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Prepared clustering of the rows with values.
     */
    private final IClusteringAlgorithm.PreparedClustering preparedClustering;
    /**
     * Number of rows of the run.
     */
    private final int rowCount;
    /**
     * Rows of the run given to the algorithm, in ascending order; null if all rows are given to it.
     */
    private final int[] clusteredRows;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor.
     *
     * @param aPreparedClustering prepared clustering of the rows with values
     * @param aRowCount number of rows of the run
     * @param aClusteredRows rows given to the algorithm, null for all
     */
    private RunClustering(IClusteringAlgorithm.PreparedClustering aPreparedClustering, int aRowCount, int[] aClusteredRows) {
        this.preparedClustering = aPreparedClustering;
        this.rowCount = aRowCount;
        this.clusteredRows = aClusteredRows;
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private static methods" defaultstate="collapsed">
    /**
     * Prepares the clustering of the given run matrices with the current settings of the given algorithm.
     *
     * @param anAlgorithm algorithm
     * @param aRawMatrix raw matrix of the run, which tells the rows without any calculated value
     * @param aPreparedMatrix prepared matrix of the run, with the same rows
     * @return prepared clustering
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the matrices have different numbers of rows or the algorithm rejects the matrix
     * @throws ClusteringInputException if the algorithm cannot cluster the matrix, e.g. because no row has a value
     * @throws Exception if the preparation fails for another reason
     */
    static RunClustering create(IClusteringAlgorithm anAlgorithm, FeatureMatrix aRawMatrix, FeatureMatrix aPreparedMatrix)
            throws NullPointerException, IllegalArgumentException, ClusteringInputException, Exception {
        Objects.requireNonNull(anAlgorithm, "Given algorithm is null.");
        Objects.requireNonNull(aRawMatrix, "Given raw matrix is null.");
        Objects.requireNonNull(aPreparedMatrix, "Given prepared matrix is null.");
        if (aRawMatrix.getRowCount() != aPreparedMatrix.getRowCount()) {
            throw new IllegalArgumentException("The raw and the prepared matrix have different numbers of rows.");
        }
        int[] tmpRowsWithValues = RunClustering.getRowsWithValues(aRawMatrix);
        if (tmpRowsWithValues.length == aPreparedMatrix.getRowCount()) {
            return new RunClustering(anAlgorithm.prepare(aPreparedMatrix), aPreparedMatrix.getRowCount(), null);
        }
        return new RunClustering(anAlgorithm.prepare(aPreparedMatrix.selectRows(tmpRowsWithValues)), aPreparedMatrix.getRowCount(),
                tmpRowsWithValues);
    }
    //
    /**
     * Returns the rows of the given raw matrix with at least one finite value; a matrix without columns has none.
     *
     * @param aRawMatrix raw matrix
     * @return row indices in ascending order
     */
    static int[] getRowsWithValues(FeatureMatrix aRawMatrix) {
        int[] tmpRows = new int[aRawMatrix.getRowCount()];
        int tmpCount = 0;
        for (int i = 0; i < aRawMatrix.getRowCount(); i++) {
            for (int j = 0; j < aRawMatrix.getColumnCount(); j++) {
                if (Float.isFinite(aRawMatrix.getValue(i, j))) {
                    tmpRows[tmpCount++] = i;
                    break;
                }
            }
        }
        return Arrays.copyOf(tmpRows, tmpCount);
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private methods" defaultstate="collapsed">
    /**
     * Clusters the rows with values with the given value of the resolution parameter, see
     * {@link IClusteringAlgorithm.PreparedClustering#cluster(double, BooleanSupplier)}; the rows without value get the
     * label {@link ClusteringResult#UNCLUSTERED_LABEL}.
     *
     * @param aResolution value of the resolution parameter
     * @param anIsCancelledSupplier returns true if the clustering is to be cancelled
     * @return result for all rows of the run
     * @throws CancellationException if the clustering was cancelled before it started
     * @throws Exception if the clustering fails
     */
    ClusteringResult cluster(double aResolution, BooleanSupplier anIsCancelledSupplier) throws CancellationException, Exception {
        ClusteringResult tmpResult = this.preparedClustering.cluster(aResolution, anIsCancelledSupplier);
        if (this.clusteredRows == null) {
            return tmpResult;
        }
        int[] tmpLabels = new int[this.rowCount];
        Arrays.fill(tmpLabels, ClusteringResult.UNCLUSTERED_LABEL);
        int[] tmpClusteredLabels = tmpResult.getLabels();
        for (int k = 0; k < this.clusteredRows.length; k++) {
            tmpLabels[this.clusteredRows[k]] = tmpClusteredLabels[k];
        }
        int[] tmpRepresentatives = tmpResult.getRepresentativeRows();
        for (int c = 0; c < tmpRepresentatives.length; c++) {
            tmpRepresentatives[c] = this.clusteredRows[tmpRepresentatives[c]];
        }
        //the rows keep their order, so that the numbering of the clusters by size does not change
        return ClusteringResult.create(tmpLabels, tmpResult.getNumberOfClusters(), tmpRepresentatives, tmpResult.getResolution(),
                tmpResult.getAlgorithmName(), tmpResult.getNumberOfEpochs(), tmpResult.isConverged(), tmpResult.isCancelled(),
                tmpResult.isClusterLimitReached());
    }
    //
    /**
     * Returns the number of rows without any calculated value, which are not clustered.
     *
     * @return number of rows without value
     */
    int getNumberOfRowsWithoutValues() {
        return this.clusteredRows == null ? 0 : this.rowCount - this.clusteredRows.length;
    }
    //</editor-fold>
}
