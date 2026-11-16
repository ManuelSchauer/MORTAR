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

import java.util.Objects;

/**
 * Settings of the preprocessing of a raw feature matrix before clustering and its application: first the
 * {@link FeatureTransformer} (count and continuous transformation), then the {@link FeatureFilter} (missing values,
 * constant columns, optional correlation filter). The order is the one of the previous MORTAR clustering; the filter
 * works on the transformed values, see {@link FeatureFilter}.
 *
 * @param countTransformation transformation of the COUNT columns
 * @param continuousTransformation transformation of the CONTINUOUS columns
 * @param maximumNaNFraction maximum allowed fraction of missing values per column in [0,1]
 * @param isCorrelationFilterEnabled true: the correlation filter is applied
 * @param correlationThreshold threshold of the correlation filter in [0,1]; only used if the filter is enabled
 * @param correlationMethod correlation coefficient of the correlation filter
 * @param priorityTable priority table of the correlation filter
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public record FeaturePreprocessing(FeatureTransformation countTransformation, FeatureTransformation continuousTransformation,
                                   double maximumNaNFraction, boolean isCorrelationFilterEnabled, double correlationThreshold,
                                   FeatureFilter.CorrelationMethod correlationMethod, DescriptorPriorityTable priorityTable) {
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
     * @param priorityTable priority table of the correlation filter
     * @throws NullPointerException if an object parameter is null
     * @throws IllegalArgumentException if the maximum NaN fraction or the threshold is not in [0,1]
     */
    public FeaturePreprocessing {
        Objects.requireNonNull(countTransformation, "Given count transformation is null.");
        Objects.requireNonNull(continuousTransformation, "Given continuous transformation is null.");
        Objects.requireNonNull(correlationMethod, "Given correlation method is null.");
        Objects.requireNonNull(priorityTable, "Given priority table is null.");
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
     * Transforms and filters the given raw matrix.
     *
     * @param aRawMatrix raw feature matrix (IS NOT CHANGED)
     * @return filter result with the prepared matrix and the removed columns with their reasons
     * @throws NullPointerException if the matrix is null
     * @throws IllegalArgumentException if LOG1P or SQRT is applied to a column with negative values
     */
    public FeatureFilter.FilterResult apply(FeatureMatrix aRawMatrix) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aRawMatrix, "Given raw matrix is null.");
        FeatureMatrix tmpTransformedMatrix = FeatureTransformer.transform(aRawMatrix, this.countTransformation, this.continuousTransformation);
        //a threshold of 1 disables the correlation filter
        return FeatureFilter.filter(tmpTransformedMatrix, this.priorityTable, this.maximumNaNFraction,
                this.isCorrelationFilterEnabled ? this.correlationThreshold : 1.0, this.correlationMethod);
    }
    //</editor-fold>
}
