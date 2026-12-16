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
 * Describes a column that was removed by the {@link FeatureFilter} and why.
 *
 * @param column removed column
 * @param reason reason of the removal
 * @param partnerColumn kept column that the removed one is correlated with; null for the other reasons
 * @param correlation correlation coefficient with the partner column; NaN for the other reasons
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public record RemovedFeature(FeatureColumn column, RemovalReason reason, FeatureColumn partnerColumn, double correlation) {
    //<editor-fold desc="Enum RemovalReason" defaultstate="collapsed">
    /**
     * Enumeration of the reasons why a column can be removed.
     */
    public enum RemovalReason {
        /**
         * The fraction of missing (NaN) values of the column exceeds the allowed maximum, or all values are missing.
         */
        MISSING_VALUES,
        /**
         * The column has the same value for all molecules (after the replacement of its missing values).
         */
        CONSTANT,
        /**
         * The column is highly correlated with a kept column of higher (or equal) priority.
         */
        CORRELATION;
    }
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, checks the parameters.
     *
     * @param column removed column
     * @param reason reason of the removal
     * @param partnerColumn kept correlated column; must be given for {@link RemovalReason#CORRELATION} only
     * @param correlation correlation coefficient with the partner column; NaN for the other reasons
     * @throws NullPointerException if the column or the reason is null, or the partner column is null for the reason
     *                              CORRELATION
     * @throws IllegalArgumentException if a partner column is given for another reason
     */
    public RemovedFeature {
        Objects.requireNonNull(column, "Given column is null.");
        Objects.requireNonNull(reason, "Given reason is null.");
        if (reason == RemovalReason.CORRELATION) {
            Objects.requireNonNull(partnerColumn, "Given partner column is null.");
        } else if (partnerColumn != null) {
            throw new IllegalArgumentException("A partner column is only given for the reason " + RemovalReason.CORRELATION + ".");
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Creates the description of a column removed for the given reason, which is not {@link RemovalReason#CORRELATION}.
     *
     * @param aColumn removed column
     * @param aReason reason of the removal
     * @return new description without partner column
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the reason is CORRELATION
     */
    public static RemovedFeature of(FeatureColumn aColumn, RemovalReason aReason) throws NullPointerException, IllegalArgumentException {
        if (aReason == RemovalReason.CORRELATION) {
            throw new IllegalArgumentException("A column removed by the correlation filter needs its partner column.");
        }
        return new RemovedFeature(aColumn, aReason, null, Double.NaN);
    }
    //</editor-fold>
}
