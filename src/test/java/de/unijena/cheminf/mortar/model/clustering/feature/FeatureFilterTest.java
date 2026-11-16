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
import java.util.Properties;

/**
 * Tests for {@link FeatureFilter}, {@link DescriptorPriorityTable} and {@link FeaturePreprocessing}, the filter tests
 * taken over from the previous MORTAR clustering.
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
     * Creates a priority table from the given key-value pairs.
     *
     * @param aKeyValuePairs alternating group names and priorities
     * @return priority table
     */
    private static DescriptorPriorityTable createTable(String... aKeyValuePairs) {
        Properties tmpProperties = new Properties();
        for (int i = 0; i < aKeyValuePairs.length; i += 2) {
            tmpProperties.setProperty(aKeyValuePairs[i], aKeyValuePairs[i + 1]);
        }
        return new DescriptorPriorityTable(tmpProperties);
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
     * Tests that of two perfectly correlated columns the one with the higher priority is kept, independent of the
     * column order, and that the removal is reported with partner and correlation.
     */
    @Test
    void testCorrelatedColumnWithLowerPriorityIsRemoved() {
        FeatureMatrix tmpMatrix = FeatureFilterTest.createMatrix(new float[] {1, 2, 3, 4, 5}, new float[] {2, 4, 6, 8, 10},
                new float[] {5, 1, 4, 2, 3});
        FeatureFilter.FilterResult tmpResult = FeatureFilter.filter(tmpMatrix, FeatureFilterTest.createTable("g1", "10"), 0.0, 0.9,
                FeatureFilter.CorrelationMethod.PEARSON);
        Assertions.assertEquals(List.of("c1", "c2"), FeatureFilterTest.getNames(tmpResult.filteredMatrix()));
        Assertions.assertEquals(1, tmpResult.removedFeatures().size());
        RemovedFeature tmpRemoved = tmpResult.removedFeatures().getFirst();
        Assertions.assertEquals("c0", tmpRemoved.column().name());
        Assertions.assertEquals(RemovedFeature.RemovalReason.CORRELATION, tmpRemoved.reason());
        Assertions.assertEquals("c1", tmpRemoved.partnerColumn().name());
        Assertions.assertEquals(1.0, tmpRemoved.correlation(), 1.0e-9);
    }
    //
    /**
     * Tests that for equal priority the first column is kept and that a negative correlation counts as well.
     */
    @Test
    void testEqualPriorityKeepsFirstColumn() {
        FeatureMatrix tmpMatrix = FeatureFilterTest.createMatrix(new float[] {1, 2, 3, 4, 5}, new float[] {5, 4, 3, 2, 1});
        FeatureFilter.FilterResult tmpResult = FeatureFilter.filter(tmpMatrix, DescriptorPriorityTable.empty(), 0.0, 0.9,
                FeatureFilter.CorrelationMethod.PEARSON);
        Assertions.assertEquals(List.of("c0"), FeatureFilterTest.getNames(tmpResult.filteredMatrix()));
        Assertions.assertEquals(-1.0, tmpResult.removedFeatures().getFirst().correlation(), 1.0e-9);
        //a threshold of 1 disables the correlation filter
        Assertions.assertEquals(2, FeatureFilter.filter(tmpMatrix, DescriptorPriorityTable.empty(), 0.0, 1.0,
                FeatureFilter.CorrelationMethod.PEARSON).filteredMatrix().getColumnCount());
    }
    //
    /**
     * Tests that Spearman detects a monotone but non-linear dependence for which Pearson stays below the threshold.
     */
    @Test
    void testSpearmanDetectsMonotoneDependence() {
        float[] tmpA = new float[] {1, 2, 3, 4, 5, 6};
        float[] tmpB = new float[] {1, 2, 3, 4, 5, 1000};
        Assertions.assertTrue(FeatureFilter.getCorrelation(tmpA, tmpB, FeatureFilter.CorrelationMethod.PEARSON) < 0.9);
        Assertions.assertEquals(1.0, FeatureFilter.getCorrelation(tmpA, tmpB, FeatureFilter.CorrelationMethod.SPEARMAN), 1.0e-9);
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
        FeatureFilter.FilterResult tmpResult = FeatureFilter.filter(tmpMatrix, DescriptorPriorityTable.empty(), 0.25, 1.0,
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
        FeatureFilter.FilterResult tmpAllowAll = FeatureFilter.filter(tmpMatrix, DescriptorPriorityTable.empty(), 1.0, 1.0,
                FeatureFilter.CorrelationMethod.PEARSON);
        Assertions.assertEquals(List.of("c0", "c1"), FeatureFilterTest.getNames(tmpAllowAll.filteredMatrix()));
        Assertions.assertEquals(1.5f, tmpAllowAll.filteredMatrix().getValue(0, 0));
        Assertions.assertThrows(IllegalArgumentException.class, () -> FeatureFilter.filter(tmpMatrix, DescriptorPriorityTable.empty(),
                1.5, 1.0, FeatureFilter.CorrelationMethod.PEARSON));
    }
    //
    /**
     * Tests that BIT columns do not take part in the correlation filter.
     */
    @Test
    void testBitColumnsAreNotCorrelationFiltered() {
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createMatrix(FeatureType.BIT, new float[] {1, 1}, new float[] {0, 0}, new float[] {1, 1});
        FeatureFilter.FilterResult tmpResult = FeatureFilter.filter(tmpMatrix, DescriptorPriorityTable.empty(), 0.0, 0.5,
                FeatureFilter.CorrelationMethod.PEARSON);
        Assertions.assertEquals(2, tmpResult.filteredMatrix().getColumnCount());
        Assertions.assertTrue(tmpResult.removedFeatures().isEmpty());
    }
    //
    /**
     * Tests that the default priority table can be loaded and returns the default priority for unknown groups, and
     * that a table with a non-integer value is rejected.
     *
     * @throws Exception if the table cannot be loaded
     */
    @Test
    void testPriorityTable() throws Exception {
        DescriptorPriorityTable tmpTable = DescriptorPriorityTable.loadDefaultTable();
        Assertions.assertEquals(DescriptorPriorityTable.DEFAULT_PRIORITY, tmpTable.getPriority("UNKNOWN_GROUP"));
        Assertions.assertEquals(0, tmpTable.getPriority("MOLECULAR_WEIGHT"));
        Assertions.assertEquals(5, FeatureFilterTest.createTable("A", " 5 ").getPriority("A"));
        Assertions.assertThrows(IllegalArgumentException.class, () -> FeatureFilterTest.createTable("A", "high"));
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
                0.1, false, 0.95, FeatureFilter.CorrelationMethod.SPEARMAN, DescriptorPriorityTable.empty());
        FeaturePreprocessing.Result tmpResult = tmpWithoutCorrelationFilter.apply(tmpMatrix);
        //the single outlier is clipped to the 99th percentile (0), the column becomes constant
        Assertions.assertEquals(List.of("c1", "c2"), FeatureFilterTest.getNames(tmpResult.filteredMatrix()));
        Assertions.assertEquals(RemovedFeature.RemovalReason.CONSTANT, tmpResult.removedFeatures().getFirst().reason());
        FeaturePreprocessing tmpWithCorrelationFilter = new FeaturePreprocessing(FeatureTransformation.LOG1P, FeatureTransformation.WINSORIZE,
                0.1, true, 0.95, FeatureFilter.CorrelationMethod.SPEARMAN, DescriptorPriorityTable.empty());
        Assertions.assertEquals(List.of("c1"), FeatureFilterTest.getNames(tmpWithCorrelationFilter.apply(tmpMatrix).filteredMatrix()));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new FeaturePreprocessing(FeatureTransformation.LOG1P,
                FeatureTransformation.WINSORIZE, 0.1, true, 1.5, FeatureFilter.CorrelationMethod.SPEARMAN, DescriptorPriorityTable.empty()));
    }
}
