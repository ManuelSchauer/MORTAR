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

import de.unijena.cheminf.mortar.model.clustering.algorithm.AbstractArt2aClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aCosineClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aEuclidClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;

import java.util.Arrays;
import java.util.Objects;

/**
 * Similarities between the molecules of a clustering run in the space in which the algorithm of the run compared them,
 * for the diverse subset (see {@link DiverseSubsetSelector}) and the training/test split (see
 * {@link TrainTestSplitter}).
 * <p>
 * A {@link ClusteringResult} keeps no cluster vectors (prototypes), only the labels and the representative of every
 * cluster, i.e. the member the ART-2A kernel named as the one closest to its cluster vector. The <b>centre</b> of a
 * cluster is therefore its representative row, and the typicality of a member is its similarity to the representative.
 * The similarities are calculated between rows of the prepared matrix of the run (see
 * {@link ClusteringRun#getPreparedMatrix()}), which the kernel clustered, after the preprocessing of the kernel, which is
 * reproduced here with the float arithmetic of the kernel:
 * <ul>
 *     <li>{@link Measure#ART_2A_COSINE} (algorithm {@link Art2aCosineClustering}): every column min-max scaled to [0,1]
 *     with the minimum and maximum of the prepared matrix (a constant column gives 0), the row scaled to unit length,
 *     contrast enhancement (components greater than 0 and at most 1/sqrt(n + offset) set to 0, n columns, offset of the
 *     contrast enhancement of the run) and, if a component was set to 0, the row scaled to unit length again; the
 *     similarity is the cosine, i.e. the scalar product of the two vectors, the value the kernel compares with the
 *     vigilance.</li>
 *     <li>{@link Measure#ART_2A_EUCLID} (algorithm {@link Art2aEuclidClustering}): the same min-max scaling and contrast
 *     enhancement without scaling to unit length; the similarity is 1 - squared Euclidean distance / n, the value the
 *     kernel compares with the vigilance.</li>
 *     <li>{@link Measure#SCALED_EUCLID} (any other algorithm): the min-max scaling only; the similarity is 1 - squared
 *     Euclidean distance / n.</li>
 * </ul>
 * All similarities are in [0,1], and the similarity of a row to itself is 1. A row whose scaled vector has the length
 * zero (all values at the minimum of their columns) cannot be clustered by ART-2A; its similarities are calculated
 * nevertheless (cosine 0, Euclid by the distance). The constructor only determines the minimum and maximum of every
 * column; the vector of a row is calculated when it is first needed and kept, so that comparing the members of one
 * cluster costs time and memory only for these rows. Not thread-safe; an instance is meant for one task.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ClusterSimilarity {
    //<editor-fold desc="Enum Measure" defaultstate="collapsed">
    /**
     * Similarity measure of the algorithm of a run, see the class description.
     */
    public enum Measure {
        /**
         * Cosine of the contrast-enhanced unit vectors of the ART-2A cosine kernel.
         */
        ART_2A_COSINE,
        /**
         * 1 - squared distance / n of the contrast-enhanced vectors of the ART-2A Euclid kernel.
         */
        ART_2A_EUCLID,
        /**
         * 1 - squared distance / n of the min-max scaled vectors, for an algorithm without kernel preprocessing.
         */
        SCALED_EUCLID;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Clustering run whose molecules are compared.
     */
    private final ClusteringRun run;
    /**
     * Similarity measure of the algorithm of the run.
     */
    private final Measure measure;
    /**
     * Prepared matrix of the run.
     */
    private final FeatureMatrix matrix;
    /**
     * Minimum of every column of the prepared matrix.
     */
    private final float[] minima;
    /**
     * Maximum of every column of the prepared matrix.
     */
    private final float[] maxima;
    /**
     * Threshold of the contrast enhancement, 1/sqrt(n + offset) as calculated by the kernels.
     */
    private final float contrastEnhancementThreshold;
    /**
     * Vector of every row after the preprocessing of the measure, null until it is first needed.
     */
    private final float[][] vectors;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, determines the minimum and maximum of every column of the prepared matrix of the given run.
     *
     * @param aRun clustering run
     * @throws NullPointerException if the run is null
     */
    public ClusterSimilarity(ClusteringRun aRun) throws NullPointerException {
        this.run = Objects.requireNonNull(aRun, "Given run is null.");
        IClusteringAlgorithm tmpAlgorithm = aRun.getAlgorithm();
        this.measure = ClusterSimilarity.getMeasure(tmpAlgorithm.getName());
        float tmpOffset = tmpAlgorithm instanceof AbstractArt2aClustering tmpArt2aAlgorithm
                ? (float) tmpArt2aAlgorithm.offsetForContrastEnhancementProperty().get()
                : (float) AbstractArt2aClustering.OFFSET_FOR_CONTRAST_ENHANCEMENT_DEFAULT;
        this.matrix = aRun.getPreparedMatrix();
        int tmpColumnCount = this.matrix.getColumnCount();
        this.minima = new float[tmpColumnCount];
        this.maxima = new float[tmpColumnCount];
        for (int j = 0; j < tmpColumnCount; j++) {
            float tmpMinimum = Float.POSITIVE_INFINITY;
            float tmpMaximum = Float.NEGATIVE_INFINITY;
            for (int i = 0; i < this.matrix.getRowCount(); i++) {
                float tmpValue = this.matrix.getValue(i, j);
                tmpMinimum = Math.min(tmpMinimum, tmpValue);
                tmpMaximum = Math.max(tmpMaximum, tmpValue);
            }
            this.minima[j] = tmpMinimum;
            this.maxima[j] = tmpMaximum;
        }
        //threshold of the kernels: int plus float offset, as in the kernels
        this.contrastEnhancementThreshold = (float) (1.0 / Math.sqrt(tmpColumnCount + tmpOffset));
        this.vectors = new float[this.matrix.getRowCount()][];
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Returns the similarity measure of the algorithm with the given stable name, see the class description.
     *
     * @param anAlgorithmName stable name of the algorithm, see {@link IClusteringAlgorithm#getName()}
     * @return measure; {@link Measure#SCALED_EUCLID} for an algorithm other than the two ART-2A algorithms
     * @throws NullPointerException if the name is null
     */
    public static Measure getMeasure(String anAlgorithmName) throws NullPointerException {
        Objects.requireNonNull(anAlgorithmName, "Given algorithm name is null.");
        return switch (anAlgorithmName) {
            case Art2aCosineClustering.ALGORITHM_NAME -> Measure.ART_2A_COSINE;
            case Art2aEuclidClustering.ALGORITHM_NAME -> Measure.ART_2A_EUCLID;
            default -> Measure.SCALED_EUCLID;
        };
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the run whose molecules are compared.
     *
     * @return clustering run
     */
    public ClusteringRun getRun() {
        return this.run;
    }
    //
    /**
     * Returns the similarity measure of the algorithm of the run.
     *
     * @return measure
     */
    public Measure getMeasure() {
        return this.measure;
    }
    //
    /**
     * Returns the similarity of the molecules of the two given rows, see the class description.
     *
     * @param aFirstRowIndex row index of the first molecule
     * @param aSecondRowIndex row index of the second molecule
     * @return similarity in [0,1], exactly 1 for the same row
     * @throws IndexOutOfBoundsException if a row index is out of range
     */
    public double getSimilarityBetweenRows(int aFirstRowIndex, int aSecondRowIndex) throws IndexOutOfBoundsException {
        float[] tmpFirstVector = this.getVector(aFirstRowIndex);
        float[] tmpSecondVector = this.getVector(aSecondRowIndex);
        if (aFirstRowIndex == aSecondRowIndex) {
            return 1.0;
        }
        double tmpSimilarity;
        if (this.measure == Measure.ART_2A_COSINE) {
            tmpSimilarity = 0.0;
            for (int j = 0; j < tmpFirstVector.length; j++) {
                tmpSimilarity += (double) tmpFirstVector[j] * tmpSecondVector[j];
            }
        } else {
            double tmpSquaredDistance = 0.0;
            for (int j = 0; j < tmpFirstVector.length; j++) {
                double tmpDifference = (double) tmpFirstVector[j] - tmpSecondVector[j];
                tmpSquaredDistance += tmpDifference * tmpDifference;
            }
            tmpSimilarity = 1.0 - tmpSquaredDistance / tmpFirstVector.length;
        }
        //rounding of the float vectors may leave [0,1] by a tiny amount
        return Math.min(1.0, Math.max(0.0, tmpSimilarity));
    }
    //
    /**
     * Returns the similarity of the molecule of the given row to the representative of its cluster in the current
     * result of the run, i.e. to the centre of its cluster.
     *
     * @param aRowIndex row index
     * @return similarity in [0,1], 1 for the representative itself; NaN for a molecule that could not be clustered
     * @throws IndexOutOfBoundsException if the row index is out of range
     */
    public double getSimilarityToRepresentative(int aRowIndex) throws IndexOutOfBoundsException {
        ClusteringResult tmpResult = this.run.getResult();
        int tmpLabel = tmpResult.getLabel(aRowIndex);
        if (tmpLabel < 0) {
            return Double.NaN;
        }
        return this.getSimilarityBetweenRows(aRowIndex, tmpResult.getRepresentativeRow(tmpLabel));
    }
    //
    /**
     * Returns the given rows of one cluster ordered by typicality: the given representative first (if it is one of the
     * rows), then the other rows in descending similarity to the representative (see
     * {@link #getSimilarityBetweenRows(int, int)}), ties by ascending row index. This is the one order of the members of
     * a cluster: "typical" in the diverse subset, "closest to the cluster centre" in the training/test split and the
     * overview of the molecules of a cluster use it.
     *
     * @param aRows rows of members of one cluster (IS NOT CHANGED)
     * @param aRepresentativeRow row of the representative of the cluster
     * @return new array of the rows in the order of typicality
     * @throws NullPointerException if the rows are null
     * @throws IndexOutOfBoundsException if a row is out of range
     */
    public int[] sortByTypicality(int[] aRows, int aRepresentativeRow) throws NullPointerException, IndexOutOfBoundsException {
        Objects.requireNonNull(aRows, "Given rows are null.");
        int tmpSize = aRows.length;
        double[] tmpSimilarities = new double[tmpSize];
        Integer[] tmpOrder = new Integer[tmpSize];
        for (int m = 0; m < tmpSize; m++) {
            tmpSimilarities[m] = this.getSimilarityBetweenRows(aRows[m], aRepresentativeRow);
            tmpOrder[m] = m;
        }
        Arrays.sort(tmpOrder, (Integer aFirst, Integer aSecond) -> {
            boolean tmpIsFirstRepresentative = aRows[aFirst] == aRepresentativeRow;
            boolean tmpIsSecondRepresentative = aRows[aSecond] == aRepresentativeRow;
            if (tmpIsFirstRepresentative != tmpIsSecondRepresentative) {
                return tmpIsFirstRepresentative ? -1 : 1;
            }
            int tmpComparison = Double.compare(tmpSimilarities[aSecond], tmpSimilarities[aFirst]);
            return tmpComparison != 0 ? tmpComparison : Integer.compare(aRows[aFirst], aRows[aSecond]);
        });
        int[] tmpSorted = new int[tmpSize];
        for (int m = 0; m < tmpSize; m++) {
            tmpSorted[m] = aRows[tmpOrder[m]];
        }
        return tmpSorted;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Returns the vector of the given row after the preprocessing of the measure, see the class description; calculated
     * on first use with the float arithmetic of the ART-2A kernels and kept.
     *
     * @param aRowIndex row index
     * @return vector (not to be changed)
     * @throws IndexOutOfBoundsException if the row index is out of range
     */
    private float[] getVector(int aRowIndex) throws IndexOutOfBoundsException {
        float[] tmpVector = this.vectors[aRowIndex];
        if (tmpVector != null) {
            return tmpVector;
        }
        tmpVector = this.matrix.getRowValues(aRowIndex);
        for (int j = 0; j < tmpVector.length; j++) {
            if (this.minima[j] < this.maxima[j]) {
                tmpVector[j] = (tmpVector[j] - this.minima[j]) / (this.maxima[j] - this.minima[j]);
            } else {
                tmpVector[j] -= this.minima[j];
            }
        }
        if (this.measure != Measure.SCALED_EUCLID && !ClusterSimilarity.isZeroVector(tmpVector)) {
            if (this.measure == Measure.ART_2A_COSINE) {
                ClusterSimilarity.normalize(tmpVector);
            }
            boolean tmpIsChanged = false;
            for (int j = 0; j < tmpVector.length; j++) {
                if (tmpVector[j] != 0.0f && tmpVector[j] <= this.contrastEnhancementThreshold) {
                    tmpVector[j] = 0.0f;
                    tmpIsChanged = true;
                }
            }
            if (this.measure == Measure.ART_2A_COSINE && tmpIsChanged) {
                ClusterSimilarity.normalize(tmpVector);
            }
        }
        this.vectors[aRowIndex] = tmpVector;
        return tmpVector;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Returns whether all components of the given vector are zero.
     *
     * @param aVector vector
     * @return true for a vector of length zero
     */
    private static boolean isZeroVector(float[] aVector) {
        for (float tmpValue : aVector) {
            if (tmpValue != 0.0f) {
                return false;
            }
        }
        return true;
    }
    //
    /**
     * Scales the given non-zero vector to unit length with the float arithmetic of the ART-2A kernel (sum of squares with
     * fused multiply-add, multiplication with the inverse length).
     *
     * @param aVector vector (IS CHANGED)
     */
    private static void normalize(float[] aVector) {
        float tmpSum = 0.0f;
        for (float tmpValue : aVector) {
            tmpSum = Math.fma(tmpValue, tmpValue, tmpSum);
        }
        float tmpInverseLength = 1.0f / (float) Math.sqrt(tmpSum);
        for (int j = 0; j < aVector.length; j++) {
            aVector[j] *= tmpInverseLength;
        }
    }
    //</editor-fold>
}
