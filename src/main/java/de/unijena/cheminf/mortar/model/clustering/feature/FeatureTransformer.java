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

import java.util.Arrays;
import java.util.Objects;

/**
 * Applies {@link FeatureTransformation}s to the columns of a {@link FeatureMatrix} depending on their
 * {@link FeatureType}: COUNT columns get the count transformation, CONTINUOUS columns the continuous transformation,
 * BIT columns are never transformed. NaN values stay NaN.
 * <p>
 * The columns of the transformed matrix keep their type, so that the {@link FeatureFilter} still knows which columns
 * are bits; a COUNT column transformed with LOG1P or SQRT therefore keeps the type COUNT although its values are no
 * longer whole numbers.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class FeatureTransformer {
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Lower percentile used by {@link FeatureTransformation#WINSORIZE}.
     */
    public static final double WINSORIZE_LOWER_PERCENTILE = 0.01;
    /**
     * Upper percentile used by {@link FeatureTransformation#WINSORIZE}.
     */
    public static final double WINSORIZE_UPPER_PERCENTILE = 0.99;
    //</editor-fold>
    //
    //<editor-fold desc="Private constructor" defaultstate="collapsed">
    /**
     * Private parameter-less constructor.
     * Introduced because javadoc build complained about classes without declared default constructor.
     */
    private FeatureTransformer() {
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Returns a new feature matrix in which the COUNT columns are transformed with the given count transformation and
     * the CONTINUOUS columns with the given continuous transformation. BIT columns are copied unchanged. If no column
     * is transformed (both transformations are NONE or the matrix has no column of the transformed types), the given
     * matrix itself is returned.
     *
     * @param aFeatureMatrix matrix to transform (IS NOT CHANGED)
     * @param aCountTransformation transformation for COUNT columns
     * @param aContinuousTransformation transformation for CONTINUOUS columns
     * @return new transformed feature matrix or the given matrix if no column is transformed
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if LOG1P or SQRT is requested for a column that contains negative values
     */
    public static FeatureMatrix transform(FeatureMatrix aFeatureMatrix, FeatureTransformation aCountTransformation,
                                          FeatureTransformation aContinuousTransformation)
            throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aFeatureMatrix, "Given feature matrix is null.");
        Objects.requireNonNull(aCountTransformation, "Given count transformation is null.");
        Objects.requireNonNull(aContinuousTransformation, "Given continuous transformation is null.");
        if (!FeatureTransformer.isTransforming(aFeatureMatrix, aCountTransformation, aContinuousTransformation)) {
            //no copy of the data if nothing changes
            return aFeatureMatrix;
        }
        float[][] tmpData = aFeatureMatrix.getDataCopy();
        for (int j = 0; j < aFeatureMatrix.getColumnCount(); j++) {
            FeatureColumn tmpColumn = aFeatureMatrix.getColumn(j);
            FeatureTransformation tmpTransformation = FeatureTransformer.getTransformation(tmpColumn.type(), aCountTransformation,
                    aContinuousTransformation);
            if (tmpTransformation == FeatureTransformation.NONE) {
                continue;
            }
            float[] tmpValues = aFeatureMatrix.getColumnValues(j);
            FeatureTransformer.transformColumn(tmpValues, tmpTransformation, tmpColumn.name());
            for (int i = 0; i < tmpData.length; i++) {
                tmpData[i][j] = tmpValues[i];
            }
        }
        return FeatureMatrix.wrap(aFeatureMatrix.getMolecules(), aFeatureMatrix.getColumns(), tmpData);
    }
    //
    /**
     * Returns whether at least one column of the given matrix is changed by the given transformations.
     *
     * @param aFeatureMatrix matrix to transform
     * @param aCountTransformation transformation for COUNT columns
     * @param aContinuousTransformation transformation for CONTINUOUS columns
     * @return true if a COUNT column with a count transformation other than NONE or a CONTINUOUS column with a
     *         continuous transformation other than NONE exists
     * @throws NullPointerException if a parameter is null
     */
    public static boolean isTransforming(FeatureMatrix aFeatureMatrix, FeatureTransformation aCountTransformation,
                                         FeatureTransformation aContinuousTransformation) throws NullPointerException {
        Objects.requireNonNull(aFeatureMatrix, "Given feature matrix is null.");
        Objects.requireNonNull(aCountTransformation, "Given count transformation is null.");
        Objects.requireNonNull(aContinuousTransformation, "Given continuous transformation is null.");
        for (FeatureColumn tmpColumn : aFeatureMatrix.getColumns()) {
            if (FeatureTransformer.getTransformation(tmpColumn.type(), aCountTransformation, aContinuousTransformation)
                    != FeatureTransformation.NONE) {
                return true;
            }
        }
        return false;
    }
    //
    /**
     * Transforms the given column values in place.
     *
     * @param aColumn column values (IS CHANGED)
     * @param aTransformation transformation to apply
     * @param aFeatureName name of the feature, used in exception messages
     * @throws NullPointerException if the column or the transformation is null
     * @throws IllegalArgumentException if LOG1P or SQRT is requested and the column contains negative values
     */
    public static void transformColumn(float[] aColumn, FeatureTransformation aTransformation, String aFeatureName)
            throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aColumn, "Given column is null.");
        Objects.requireNonNull(aTransformation, "Given transformation is null.");
        switch (aTransformation) {
            case NONE -> {
                //nothing to do
            }
            case LOG1P, SQRT -> {
                for (int i = 0; i < aColumn.length; i++) {
                    if (aColumn[i] < 0.0f) {
                        throw new IllegalArgumentException(aTransformation + " is not applicable to negative values of feature "
                                + aFeatureName);
                    }
                    //NaN stays NaN in both functions
                    aColumn[i] = aTransformation == FeatureTransformation.LOG1P
                            ? (float) Math.log1p(aColumn[i])
                            : (float) Math.sqrt(aColumn[i]);
                }
            }
            case BINARIZE -> {
                for (int i = 0; i < aColumn.length; i++) {
                    if (!Float.isNaN(aColumn[i])) {
                        aColumn[i] = aColumn[i] > 0.0f ? 1.0f : 0.0f;
                    }
                }
            }
            case WINSORIZE -> {
                float[] tmpFiniteValues = FeatureTransformer.getSortedFiniteValues(aColumn);
                if (tmpFiniteValues.length == 0) {
                    return;
                }
                float tmpLowerBound = FeatureTransformer.getPercentile(tmpFiniteValues, FeatureTransformer.WINSORIZE_LOWER_PERCENTILE);
                float tmpUpperBound = FeatureTransformer.getPercentile(tmpFiniteValues, FeatureTransformer.WINSORIZE_UPPER_PERCENTILE);
                for (int i = 0; i < aColumn.length; i++) {
                    if (!Float.isNaN(aColumn[i])) {
                        aColumn[i] = Math.min(Math.max(aColumn[i], tmpLowerBound), tmpUpperBound);
                    }
                }
            }
        }
    }
    //
    /**
     * Returns the percentile of the given sorted values using linear interpolation between the closest ranks.
     *
     * @param aSortedValues values in ascending order, at least one
     * @param aPercentile percentile in [0,1]
     * @return percentile value
     * @throws NullPointerException if the values are null
     * @throws IllegalArgumentException if no value is given or the percentile is not in [0,1]
     */
    public static float getPercentile(float[] aSortedValues, double aPercentile) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aSortedValues, "Given values are null.");
        if (aSortedValues.length == 0) {
            throw new IllegalArgumentException("No values given.");
        }
        if (!(aPercentile >= 0.0 && aPercentile <= 1.0)) {
            throw new IllegalArgumentException("The percentile must be in [0,1].");
        }
        double tmpPosition = aPercentile * (aSortedValues.length - 1);
        int tmpLowerIndex = (int) Math.floor(tmpPosition);
        int tmpUpperIndex = (int) Math.ceil(tmpPosition);
        double tmpFraction = tmpPosition - tmpLowerIndex;
        return (float) (aSortedValues[tmpLowerIndex] + tmpFraction * (aSortedValues[tmpUpperIndex] - aSortedValues[tmpLowerIndex]));
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Returns the transformation of a column of the given type.
     *
     * @param aType type of the column
     * @param aCountTransformation transformation for COUNT columns
     * @param aContinuousTransformation transformation for CONTINUOUS columns
     * @return transformation, NONE for BIT columns
     */
    private static FeatureTransformation getTransformation(FeatureType aType, FeatureTransformation aCountTransformation,
                                                           FeatureTransformation aContinuousTransformation) {
        return switch (aType) {
            case BIT -> FeatureTransformation.NONE;
            case COUNT -> aCountTransformation;
            case CONTINUOUS -> aContinuousTransformation;
        };
    }
    //
    /**
     * Returns the finite values of the given column in ascending order.
     *
     * @param aColumn column values
     * @return sorted finite values
     */
    private static float[] getSortedFiniteValues(float[] aColumn) {
        float[] tmpValues = new float[aColumn.length];
        int tmpCount = 0;
        for (float tmpValue : aColumn) {
            if (Float.isFinite(tmpValue)) {
                tmpValues[tmpCount++] = tmpValue;
            }
        }
        float[] tmpFiniteValues = Arrays.copyOf(tmpValues, tmpCount);
        Arrays.sort(tmpFiniteValues);
        return tmpFiniteValues;
    }
    //</editor-fold>
}
