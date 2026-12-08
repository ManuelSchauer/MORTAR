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

import de.unijena.cheminf.mortar.model.clustering.ClusteringTestUtil;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.List;
import java.util.concurrent.CancellationException;
import java.util.concurrent.atomic.AtomicInteger;

/**
 * Tests for {@link FeatureFilter} and {@link FeaturePreprocessing}.
 *
 * @author Manuel Schauer
 */
class FeatureFilterTest {
    /**
     * Creates a CONTINUOUS matrix with the given columns (column-wise input); the columns are named "c0", "c1", ...
     * and have the groups "g0", "g1", ...
     *
     * @param aColumns column values
     * @return feature matrix
     */
    private static FeatureMatrix createMatrix(float[]... aColumns) {
        int tmpRowCount = aColumns[0].length;
        float[][] tmpData = new float[tmpRowCount][aColumns.length];
        for (int i = 0; i < tmpRowCount; i++) {
            for (int j = 0; j < aColumns.length; j++) {
                tmpData[i][j] = aColumns[j][i];
            }
        }
        return ClusteringTestUtil.createMatrix(FeatureType.CONTINUOUS, tmpData);
    }
    //

    /**
     * Returns the names of the columns of the given matrix.
     *
     * @param aMatrix matrix
     * @return column names
     */
    private static List<String> getNames(FeatureMatrix aMatrix) {
        return aMatrix.getColumns().stream().map(FeatureColumn::name).toList();
    }
    //
    /**
     * Tests that of two perfectly correlated columns the first one is kept and that the removal is reported with partner
     * and correlation.
     */
    @Test
    void testCorrelatedColumnIsRemoved() {
        FeatureMatrix tmpMatrix = FeatureFilterTest.createMatrix(new float[] {1, 2, 3, 4, 5}, new float[] {2, 4, 6, 8, 10},
                new float[] {5, 1, 4, 2, 3});
        FeatureFilter.FilterResult tmpResult = FeatureFilter.filter(tmpMatrix, 0.0, 0.9, FeatureFilter.CorrelationMethod.PEARSON);
        Assertions.assertEquals(List.of("c0", "c2"), FeatureFilterTest.getNames(tmpResult.filteredMatrix()));
        Assertions.assertEquals(1, tmpResult.removedFeatures().size());
        RemovedFeature tmpRemoved = tmpResult.removedFeatures().getFirst();
        Assertions.assertEquals("c1", tmpRemoved.column().name());
        Assertions.assertEquals(RemovedFeature.RemovalReason.CORRELATION, tmpRemoved.reason());
        Assertions.assertEquals("c0", tmpRemoved.partnerColumn().name());
        Assertions.assertEquals(1.0, tmpRemoved.correlation(), 1.0e-9);
    }
    //
    /**
     * Tests that the first column is kept and that a negative correlation counts as well.
     */
    @Test
    void testEqualPriorityKeepsFirstColumn() {
        FeatureMatrix tmpMatrix = FeatureFilterTest.createMatrix(new float[] {1, 2, 3, 4, 5}, new float[] {5, 4, 3, 2, 1});
        FeatureFilter.FilterResult tmpResult = FeatureFilter.filter(tmpMatrix, 0.0, 0.9,
                FeatureFilter.CorrelationMethod.PEARSON);
        Assertions.assertEquals(List.of("c0"), FeatureFilterTest.getNames(tmpResult.filteredMatrix()));
        Assertions.assertEquals(-1.0, tmpResult.removedFeatures().getFirst().correlation(), 1.0e-9);
        //a threshold of 1 disables the correlation filter
        Assertions.assertEquals(2, FeatureFilter.filter(tmpMatrix, 0.0, 1.0,
                FeatureFilter.CorrelationMethod.PEARSON).filteredMatrix().getColumnCount());
    }
    //
    /**
     * Tests that Spearman detects a monotone but non-linear dependence for which Pearson stays below the threshold.
     */
    @Test
    void testSpearmanDetectsMonotoneDependence() {
        FeatureMatrix tmpMatrix = FeatureFilterTest.createMatrix(new float[] {1, 2, 3, 4, 5, 6}, new float[] {1, 2, 3, 4, 5, 1000});
        Assertions.assertEquals(2, FeatureFilter.filter(tmpMatrix, 0.0, 0.9, FeatureFilter.CorrelationMethod.PEARSON).filteredMatrix()
                .getColumnCount());
        FeatureFilter.FilterResult tmpSpearman = FeatureFilter.filter(tmpMatrix, 0.0, 0.9, FeatureFilter.CorrelationMethod.SPEARMAN);
        Assertions.assertEquals(List.of("c0"), FeatureFilterTest.getNames(tmpSpearman.filteredMatrix()));
        Assertions.assertEquals(1.0, tmpSpearman.removedFeatures().getFirst().correlation(), 1.0e-9);
    }
    //
    /**
     * Tests the removal of columns with too many missing values or without finite values, the replacement of the
     * remaining missing values by the column median (no row is removed) and the removal of constant columns.
     */
    @Test
    void testMissingValuesAndConstantColumns() {
        FeatureMatrix tmpMatrix = FeatureFilterTest.createMatrix(
                new float[] {Float.NaN, Float.NaN, 1, 2},
                new float[] {1, Float.NaN, 3, 10},
                new float[] {7, 7, 7, 7},
                new float[] {Float.NaN, Float.POSITIVE_INFINITY, Float.NaN, Float.NaN});
        FeatureFilter.FilterResult tmpResult = FeatureFilter.filter(tmpMatrix, 0.25, 1.0,
                FeatureFilter.CorrelationMethod.PEARSON);
        Assertions.assertEquals(List.of("c1"), FeatureFilterTest.getNames(tmpResult.filteredMatrix()));
        Assertions.assertEquals(4, tmpResult.filteredMatrix().getRowCount());
        //median of 1, 3, 10
        Assertions.assertEquals(3.0f, tmpResult.filteredMatrix().getValue(1, 0));
        Assertions.assertEquals(List.of(RemovedFeature.RemovalReason.MISSING_VALUES, RemovedFeature.RemovalReason.CONSTANT,
                RemovedFeature.RemovalReason.MISSING_VALUES), tmpResult.removedFeatures().stream().map(RemovedFeature::reason).toList());
        Assertions.assertNull(tmpResult.removedFeatures().getFirst().partnerColumn());
        Assertions.assertTrue(Double.isNaN(tmpResult.removedFeatures().getFirst().correlation()));
        //a maximum fraction of 1 keeps the column with half of its values missing, the median is interpolated
        FeatureFilter.FilterResult tmpAllowAll = FeatureFilter.filter(tmpMatrix, 1.0, 1.0,
                FeatureFilter.CorrelationMethod.PEARSON);
        Assertions.assertEquals(List.of("c0", "c1"), FeatureFilterTest.getNames(tmpAllowAll.filteredMatrix()));
        Assertions.assertEquals(1.5f, tmpAllowAll.filteredMatrix().getValue(0, 0));
        Assertions.assertThrows(IllegalArgumentException.class, () -> FeatureFilter.filter(tmpMatrix,
                1.5, 1.0, FeatureFilter.CorrelationMethod.PEARSON));
    }
    //
    /**
     * Tests that BIT columns do not take part in the correlation filter.
     */
    @Test
    void testBitColumnsAreNotCorrelationFiltered() {
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createMatrix(FeatureType.BIT, new float[] {1, 1}, new float[] {0, 0}, new float[] {1, 1});
        FeatureFilter.FilterResult tmpResult = FeatureFilter.filter(tmpMatrix, 0.0, 0.5,
                FeatureFilter.CorrelationMethod.PEARSON);
        Assertions.assertEquals(2, tmpResult.filteredMatrix().getColumnCount());
        Assertions.assertTrue(tmpResult.removedFeatures().isEmpty());
    }
    //

    /**
     * Tests the preprocessing: the transformation comes before the filter, so that a winsorized column that becomes
     * constant is removed, and the switch of the correlation filter.
     */
    @Test
    void testPreprocessingTransformsBeforeFiltering() {
        float[] tmpOutlierColumn = new float[200];
        tmpOutlierColumn[199] = 100.0f;
        float[] tmpLinear = new float[200];
        float[] tmpDoubled = new float[200];
        for (int i = 0; i < 200; i++) {
            tmpLinear[i] = i;
            tmpDoubled[i] = 2.0f * i;
        }
        FeatureMatrix tmpMatrix = FeatureFilterTest.createMatrix(tmpOutlierColumn, tmpLinear, tmpDoubled);
        FeaturePreprocessing tmpWithoutCorrelationFilter = new FeaturePreprocessing(FeatureTransformation.LOG1P, FeatureTransformation.WINSORIZE,
                0.1, false, 0.95, FeatureFilter.CorrelationMethod.SPEARMAN);
        FeaturePreprocessing.Result tmpResult = tmpWithoutCorrelationFilter.apply(tmpMatrix);
        //the single outlier is clipped to the 99th percentile (0), the column becomes constant
        Assertions.assertEquals(List.of("c1", "c2"), FeatureFilterTest.getNames(tmpResult.filteredMatrix()));
        Assertions.assertEquals(RemovedFeature.RemovalReason.CONSTANT, tmpResult.removedFeatures().getFirst().reason());
        FeaturePreprocessing tmpWithCorrelationFilter = new FeaturePreprocessing(FeatureTransformation.LOG1P, FeatureTransformation.WINSORIZE,
                0.1, true, 0.95, FeatureFilter.CorrelationMethod.SPEARMAN);
        Assertions.assertEquals(List.of("c1"), FeatureFilterTest.getNames(tmpWithCorrelationFilter.apply(tmpMatrix).filteredMatrix()));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new FeaturePreprocessing(FeatureTransformation.LOG1P,
                FeatureTransformation.WINSORIZE, 0.1, true, 1.5, FeatureFilter.CorrelationMethod.SPEARMAN));
    }
    //
    /**
     * Tests the boundary of the maximum fraction of missing values (review finding N5): 57 missing values of 100 with the
     * maximum 0.57 keep the column, 58 remove it.
     */
    @Test
    void testMaximumNaNFractionBoundary() {
        float[] tmpKept = new float[100];
        float[] tmpRemoved = new float[100];
        for (int i = 0; i < 100; i++) {
            tmpKept[i] = i < 57 ? Float.NaN : i;
            tmpRemoved[i] = i < 58 ? Float.NaN : i;
        }
        FeatureFilter.FilterResult tmpResult = FeatureFilter.filter(FeatureFilterTest.createMatrix(tmpKept, tmpRemoved), 0.57, 1.0,
                FeatureFilter.CorrelationMethod.PEARSON);
        Assertions.assertEquals(List.of("c0"), FeatureFilterTest.getNames(tmpResult.filteredMatrix()));
        Assertions.assertEquals(RemovedFeature.RemovalReason.MISSING_VALUES, tmpResult.removedFeatures().getFirst().reason());
    }
    //
    /**
     * Tests that the filter and the preprocessing can be cancelled (review finding S7): a supplier that is true from its
     * n-th query cancels before the corresponding column; the correlation filter queries it per column as well.
     */
    @Test
    void testCancellation() {
        float[][] tmpColumns = new float[6][50];
        for (int j = 0; j < tmpColumns.length; j++) {
            for (int i = 0; i < 50; i++) {
                tmpColumns[j][i] = (float) Math.sin(i * (j + 1.0));
            }
        }
        FeatureMatrix tmpMatrix = FeatureFilterTest.createMatrix(tmpColumns);
        Assertions.assertThrows(CancellationException.class, () -> FeatureFilter.filter(tmpMatrix, 0.0, 0.5,
                FeatureFilter.CorrelationMethod.SPEARMAN, () -> true));
        //six queries in the first two steps, then one per candidate of the correlation filter
        AtomicInteger tmpQueries = new AtomicInteger();
        Assertions.assertThrows(CancellationException.class, () -> FeatureFilter.filter(tmpMatrix, 0.0, 0.5,
                FeatureFilter.CorrelationMethod.SPEARMAN, () -> tmpQueries.incrementAndGet() > 8));
        Assertions.assertEquals(9, tmpQueries.get());
        FeaturePreprocessing tmpPreprocessing = new FeaturePreprocessing(FeatureTransformation.NONE, FeatureTransformation.NONE, 0.1, true, 0.5,
                FeatureFilter.CorrelationMethod.SPEARMAN);
        Assertions.assertThrows(CancellationException.class, () -> tmpPreprocessing.apply(tmpMatrix, () -> true));
        Assertions.assertEquals(tmpPreprocessing.apply(tmpMatrix).filteredMatrix().getColumnCount(),
                tmpPreprocessing.apply(tmpMatrix, () -> false).filteredMatrix().getColumnCount());
    }
    //
    /**
     * Tests that the preprocessing treats infinite values as missing (review finding N2): an infinite value is replaced by
     * the median like NaN, before a transformation could clip or binarize it, and counts for the maximum fraction of
     * missing values.
     */
    @Test
    void testInfiniteValuesAreMissing() {
        FeatureMatrix tmpMatrix = FeatureFilterTest.createMatrix(new float[] {1, 2, 3, Float.POSITIVE_INFINITY, 5},
                new float[] {Float.NEGATIVE_INFINITY, Float.POSITIVE_INFINITY, Float.NaN, 1, 2}, new float[] {5, 4, 2, 1, 3});
        FeaturePreprocessing tmpPreprocessing = new FeaturePreprocessing(FeatureTransformation.WINSORIZE, FeatureTransformation.WINSORIZE, 0.5,
                false, 1.0, FeatureFilter.CorrelationMethod.PEARSON);
        FeaturePreprocessing.Result tmpResult = tmpPreprocessing.apply(tmpMatrix);
        //c1 has three of five values missing
        Assertions.assertEquals(List.of("c0", "c2"), FeatureFilterTest.getNames(tmpResult.filteredMatrix()));
        //the infinite value of c0 is the median of the other, winsorized values, not clipped to the upper bound
        FeatureMatrix tmpFiltered = tmpResult.filteredMatrix();
        float tmpExpected = (tmpFiltered.getValue(1, 0) + tmpFiltered.getValue(2, 0)) / 2.0f;
        Assertions.assertEquals(tmpExpected, tmpFiltered.getValue(3, 0), 1.0e-6f);
        //the raw matrix is not changed
        Assertions.assertEquals(Float.POSITIVE_INFINITY, tmpMatrix.getValue(3, 0));
    }
}
