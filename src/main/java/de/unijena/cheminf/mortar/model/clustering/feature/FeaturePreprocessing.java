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

package de.unijena.cheminf.mortar.model.clustering.feature;

import java.util.List;
import java.util.Objects;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;

/**
 * Settings of the preprocessing of a raw feature matrix before clustering and its application, in this order:
 * <ol>
 *     <li>infinite values (e.g. a Kier shape index of a disconnected structure) are set to NaN, so that every step
 *     treats them as missing values;</li>
 *     <li>the {@link FeatureTransformer} (count and continuous transformation); a COUNT column with negative values is
 *     left untransformed if the count transformation is not defined for them (LOG1P, SQRT), see
 *     {@link Result#untransformedColumns()};</li>
 *     <li>the {@link FeatureFilter} (missing values, constant columns, optional correlation filter) on the transformed
 *     values.</li>
 * </ol>
 * Transforming first and filtering afterwards is deliberate: the filter judges the values that are actually clustered. Winsorizing can make a column constant (e.g. a descriptor that
 * differs from a common value for less than one percent of the molecules), and the filter then removes it, which it
 * could not do on the raw values; likewise, the correlation filter compares the transformed columns, whose rank order
 * the monotonic transformations keep (Spearman) but whose linear correlation they change (Pearson).
 *
 * @param countTransformation transformation of the COUNT columns
 * @param continuousTransformation transformation of the CONTINUOUS columns
 * @param maximumNaNFraction maximum allowed fraction of missing values per column in [0,1]
 * @param isCorrelationFilterEnabled true: the correlation filter is applied
 * @param correlationThreshold threshold of the correlation filter in [0,1]; only used if the filter is enabled
 * @param correlationMethod correlation coefficient of the correlation filter
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public record FeaturePreprocessing(FeatureTransformation countTransformation, FeatureTransformation continuousTransformation,
                                   double maximumNaNFraction, boolean isCorrelationFilterEnabled, double correlationThreshold,
                                   FeatureFilter.CorrelationMethod correlationMethod) {
    //<editor-fold desc="Record Result" defaultstate="collapsed">
    /**
     * Result of the preprocessing of a raw matrix.
     *
     * @param filteredMatrix prepared matrix: the transformed and filtered matrix
     * @param removedFeatures columns removed by the filter with their reasons, in the order of removal; unmodifiable
     * @param untransformedColumns COUNT columns left untransformed because of negative values, in column order (also
     *                             if the filter removed them afterwards); unmodifiable
     */
    public record Result(FeatureMatrix filteredMatrix, List<RemovedFeature> removedFeatures, List<FeatureColumn> untransformedColumns) {
        /**
         * Constructor, checks the parameters and copies the lists.
         *
         * @param filteredMatrix prepared matrix
         * @param removedFeatures removed columns
         * @param untransformedColumns untransformed columns
         * @throws NullPointerException if a parameter or an element is null
         */
        public Result {
            Objects.requireNonNull(filteredMatrix, "Given matrix is null.");
            removedFeatures = List.copyOf(removedFeatures);
            untransformedColumns = List.copyOf(untransformedColumns);
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, checks the parameters.
     *
     * @param countTransformation transformation of the COUNT columns
     * @param continuousTransformation transformation of the CONTINUOUS columns
     * @param maximumNaNFraction maximum allowed fraction of missing values per column in [0,1]
     * @param isCorrelationFilterEnabled true: the correlation filter is applied
     * @param correlationThreshold threshold of the correlation filter in [0,1]
     * @param correlationMethod correlation coefficient of the correlation filter
     * @throws NullPointerException if an object parameter is null
     * @throws IllegalArgumentException if the maximum NaN fraction or the threshold is not in [0,1]
     */
    public FeaturePreprocessing {
        Objects.requireNonNull(countTransformation, "Given count transformation is null.");
        Objects.requireNonNull(continuousTransformation, "Given continuous transformation is null.");
        Objects.requireNonNull(correlationMethod, "Given correlation method is null.");
        if (!(maximumNaNFraction >= 0.0 && maximumNaNFraction <= 1.0)) {
            throw new IllegalArgumentException("Maximum NaN fraction must be in [0,1].");
        }
        if (!(correlationThreshold >= 0.0 && correlationThreshold <= 1.0)) {
            throw new IllegalArgumentException("Correlation threshold must be in [0,1].");
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Transforms and then filters the given raw matrix, see the record description.
     *
     * @param aRawMatrix raw feature matrix (IS NOT CHANGED)
     * @return prepared matrix, removed columns with their reasons and untransformed columns
     * @throws NullPointerException if the matrix is null
     */
    public Result apply(FeatureMatrix aRawMatrix) throws NullPointerException {
        return this.apply(aRawMatrix, () -> false);
    }
    //
    /**
     * Transforms and then filters the given raw matrix, see the record description; can be cancelled.
     *
     * @param aRawMatrix raw feature matrix (IS NOT CHANGED)
     * @param anIsCancelledSupplier returns true if the preprocessing is to be cancelled; queried before every column of
     *                              the filter, see {@link FeatureFilter}
     * @return prepared matrix, removed columns with their reasons and untransformed columns
     * @throws NullPointerException if a parameter is null
     * @throws CancellationException if the preprocessing was cancelled
     */
    public Result apply(FeatureMatrix aRawMatrix, BooleanSupplier anIsCancelledSupplier) throws NullPointerException, CancellationException {
        Objects.requireNonNull(aRawMatrix, "Given raw matrix is null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        FeatureTransformer.TransformationResult tmpTransformation = FeatureTransformer.transformWithReport(
                FeaturePreprocessing.replaceInfiniteValues(aRawMatrix), this.countTransformation, this.continuousTransformation);
        //a threshold of 1 disables the correlation filter
        FeatureFilter.FilterResult tmpFilterResult = FeatureFilter.filter(tmpTransformation.transformedMatrix(), this.maximumNaNFraction,
                this.isCorrelationFilterEnabled ? this.correlationThreshold : 1.0, this.correlationMethod, anIsCancelledSupplier);
        return new Result(tmpFilterResult.filteredMatrix(), tmpFilterResult.removedFeatures(), tmpTransformation.untransformedColumns());
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Returns the given matrix with its infinite values set to NaN; the matrix itself if it has none.
     *
     * @param aMatrix matrix (IS NOT CHANGED)
     * @return matrix without infinite values
     */
    private static FeatureMatrix replaceInfiniteValues(FeatureMatrix aMatrix) {
        float[][] tmpData = null;
        for (int i = 0; i < aMatrix.getRowCount(); i++) {
            for (int j = 0; j < aMatrix.getColumnCount(); j++) {
                if (Float.isInfinite(aMatrix.getValue(i, j))) {
                    if (tmpData == null) {
                        tmpData = aMatrix.getDataCopy();
                    }
                    tmpData[i][j] = Float.NaN;
                }
            }
        }
        return tmpData == null ? aMatrix : FeatureMatrix.wrap(aMatrix.getMolecules(), aMatrix.getColumns(), tmpData);
    }
    //</editor-fold>
}
