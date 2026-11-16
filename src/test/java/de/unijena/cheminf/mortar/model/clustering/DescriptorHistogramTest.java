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

import de.unijena.cheminf.mortar.model.clustering.DescriptorHistogram.Bin;
import de.unijena.cheminf.mortar.model.clustering.DescriptorHistogram.BinningMode;
import de.unijena.cheminf.mortar.model.clustering.DescriptorHistogram.Scope;
import de.unijena.cheminf.mortar.model.clustering.DescriptorHistogram.ScopeFrequencies;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureColumn;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureKind;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureType;
import de.unijena.cheminf.mortar.model.io.CsvTableWriter;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.io.StringWriter;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;

/**
 * Tests for {@link DescriptorHistogram}: one bin per integer value, integer ranges, continuous bins with min-max
 * scaling, several scopes on the same bins, missing and infinite values, a constant column, a scope without finite
 * values, a single molecule, negative values, very large and very small ranges, the selectable columns, invalid
 * parameters and the table for the CSV export.
 *
 * @author Manuel Schauer
 */
class DescriptorHistogramTest {
    /**
     * Tolerance of the comparison of relative frequencies and borders.
     */
    private static final double TOLERANCE = 1.0e-12;
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    DescriptorHistogramTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Creates a matrix with one molecular descriptor column of the given type and values.
     *
     * @param aType column type
     * @param aValues values, one per row
     * @return matrix
     */
    private static FeatureMatrix createColumn(FeatureType aType, float... aValues) {
        float[][] tmpRows = new float[aValues.length][];
        for (int i = 0; i < aValues.length; i++) {
            tmpRows[i] = new float[] {aValues[i]};
        }
        return ClusteringTestUtil.createMatrix(aType, tmpRows);
    }
    //
    /**
     * Creates the histogram of column 0 with all rows as reference and one scope with all rows.
     *
     * @param aMatrix matrix
     * @param aNumberOfBins number of bins
     * @return histogram
     */
    private static DescriptorHistogram createForAll(FeatureMatrix aMatrix, int aNumberOfBins) {
        return DescriptorHistogram.create(aMatrix, 0, List.of(Scope.ofAllRows("All", aMatrix)), aNumberOfBins);
    }
    //
    /**
     * Returns the labels of the bins.
     *
     * @param aHistogram histogram
     * @return labels
     */
    private static List<String> getLabels(DescriptorHistogram aHistogram) {
        return aHistogram.getBins().stream().map(Bin::label).toList();
    }
    //
    /**
     * Returns the sum of the absolute frequencies of a scope.
     *
     * @param aFrequencies frequencies of a scope
     * @return sum
     */
    private static int sum(ScopeFrequencies aFrequencies) {
        int tmpSum = 0;
        for (int tmpCount : aFrequencies.absoluteFrequencies()) {
            tmpSum += tmpCount;
        }
        return tmpSum;
    }
    //
    /**
     * Tests an integer-valued column with a small range: one bin per value from the minimum to the maximum, empty bins
     * included, absolute and relative frequencies; the number of bins is not used.
     */
    @Test
    void testIntegerValues() {
        FeatureMatrix tmpMatrix = DescriptorHistogramTest.createColumn(FeatureType.COUNT, 0, 2, 2, 5);
        DescriptorHistogram tmpHistogram = DescriptorHistogramTest.createForAll(tmpMatrix, 3);
        Assertions.assertEquals(BinningMode.INTEGER_VALUES, tmpHistogram.getBinningMode());
        Assertions.assertFalse(tmpHistogram.isNumberOfBinsSelectable());
        Assertions.assertEquals(3, tmpHistogram.getRequestedNumberOfBins());
        Assertions.assertEquals(List.of("0", "1", "2", "3", "4", "5"), DescriptorHistogramTest.getLabels(tmpHistogram));
        ScopeFrequencies tmpAll = tmpHistogram.getScopeFrequencies().getFirst();
        Assertions.assertArrayEquals(new int[] {1, 0, 2, 0, 0, 1}, tmpAll.absoluteFrequencies());
        Assertions.assertArrayEquals(new double[] {0.25, 0.0, 0.5, 0.0, 0.0, 0.25}, tmpAll.relativeFrequencies(), DescriptorHistogramTest.TOLERANCE);
        Bin tmpBin = tmpHistogram.getBins().get(2);
        Assertions.assertEquals(2.0, tmpBin.lowerBorder());
        Assertions.assertEquals(2.0, tmpBin.upperBorder());
        Assertions.assertTrue(tmpBin.isUpperBorderIncluded());
        Assertions.assertTrue(Double.isNaN(tmpBin.scaledLowerBorder()));
        Assertions.assertEquals(0.0, tmpHistogram.getMinimum());
        Assertions.assertEquals(5.0, tmpHistogram.getMaximum());
        //negative values; a continuous column whose values are all whole numbers is integer-valued
        tmpMatrix = DescriptorHistogramTest.createColumn(FeatureType.CONTINUOUS, -3, -1, 2);
        Assertions.assertTrue(tmpMatrix.getColumn(0).isIntegerValued());
        tmpHistogram = DescriptorHistogramTest.createForAll(tmpMatrix, 10);
        Assertions.assertEquals(List.of("-3", "-2", "-1", "0", "1", "2"), DescriptorHistogramTest.getLabels(tmpHistogram));
        Assertions.assertArrayEquals(new int[] {1, 0, 1, 0, 0, 1}, tmpHistogram.getScopeFrequencies().getFirst().absoluteFrequencies());
        //exactly the maximum number of integer bins
        float[] tmpValues = new float[] {10, 10 + DescriptorHistogram.MAXIMUM_NUMBER_OF_INTEGER_BINS - 1};
        tmpHistogram = DescriptorHistogramTest.createForAll(DescriptorHistogramTest.createColumn(FeatureType.COUNT, tmpValues), 10);
        Assertions.assertEquals(BinningMode.INTEGER_VALUES, tmpHistogram.getBinningMode());
        Assertions.assertEquals(DescriptorHistogram.MAXIMUM_NUMBER_OF_INTEGER_BINS, tmpHistogram.getNumberOfBins());
    }
    //
    /**
     * Tests integer-valued columns with a range above the limit: integer-aligned bins of equal width from the series 2,
     * 5, 10, ..., with borders at multiples of the width, also for negative values and very large values.
     */
    @Test
    void testIntegerRanges() {
        //51 values: width 2, borders at even numbers
        FeatureMatrix tmpMatrix = DescriptorHistogramTest.createColumn(FeatureType.COUNT, 0, 1, 2, 49, 50);
        DescriptorHistogram tmpHistogram = DescriptorHistogramTest.createForAll(tmpMatrix, 10);
        Assertions.assertEquals(BinningMode.INTEGER_RANGES, tmpHistogram.getBinningMode());
        Assertions.assertFalse(tmpHistogram.isNumberOfBinsSelectable());
        Assertions.assertEquals(26, tmpHistogram.getNumberOfBins());
        Assertions.assertEquals("0 - 1", tmpHistogram.getBins().getFirst().label());
        Assertions.assertEquals("50 - 51", tmpHistogram.getBins().getLast().label());
        int[] tmpCounts = tmpHistogram.getScopeFrequencies().getFirst().absoluteFrequencies();
        Assertions.assertEquals(2, tmpCounts[0]);
        Assertions.assertEquals(1, tmpCounts[1]);
        Assertions.assertEquals(1, tmpCounts[24]);
        Assertions.assertEquals(1, tmpCounts[25]);
        //0 to 120: width 5
        tmpMatrix = DescriptorHistogramTest.createColumn(FeatureType.COUNT, 0, 4, 5, 120);
        tmpHistogram = DescriptorHistogramTest.createForAll(tmpMatrix, 10);
        Assertions.assertEquals(25, tmpHistogram.getNumberOfBins());
        Assertions.assertEquals("0 - 4", tmpHistogram.getBins().getFirst().label());
        Assertions.assertEquals("120 - 124", tmpHistogram.getBins().getLast().label());
        Assertions.assertEquals(120.0, tmpHistogram.getBins().getLast().lowerBorder());
        Assertions.assertEquals(124.0, tmpHistogram.getBins().getLast().upperBorder());
        Assertions.assertEquals("120", tmpHistogram.getBins().getLast().lowerBorderText());
        Assertions.assertArrayEquals(new int[] {2, 1}, Arrays.copyOf(tmpHistogram.getScopeFrequencies().getFirst().absoluteFrequencies(), 2));
        Assertions.assertEquals(1, tmpHistogram.getScopeFrequencies().getFirst().absoluteFrequencies()[24]);
        //negative values: borders at multiples of the width
        tmpMatrix = DescriptorHistogramTest.createColumn(FeatureType.COUNT, -101, -100, 48);
        tmpHistogram = DescriptorHistogramTest.createForAll(tmpMatrix, 10);
        Assertions.assertEquals(BinningMode.INTEGER_RANGES, tmpHistogram.getBinningMode());
        Assertions.assertEquals("-105 - -101", tmpHistogram.getBins().getFirst().label());
        Assertions.assertEquals("45 - 49", tmpHistogram.getBins().getLast().label());
        Assertions.assertEquals(31, tmpHistogram.getNumberOfBins());
        tmpCounts = tmpHistogram.getScopeFrequencies().getFirst().absoluteFrequencies();
        Assertions.assertEquals(1, tmpCounts[0]);
        Assertions.assertEquals(1, tmpCounts[1]);
        Assertions.assertEquals(1, tmpCounts[30]);
        //very large integer values up to 2^53: integer ranges with a large width, at most the maximum number of bins
        tmpMatrix = DescriptorHistogramTest.createColumn(FeatureType.CONTINUOUS, -1.0e15f, 0.0f, 3.0e15f);
        tmpHistogram = DescriptorHistogramTest.createForAll(tmpMatrix, 10);
        Assertions.assertEquals(BinningMode.INTEGER_RANGES, tmpHistogram.getBinningMode());
        Assertions.assertTrue(tmpHistogram.getNumberOfBins() <= DescriptorHistogram.MAXIMUM_NUMBER_OF_INTEGER_BINS);
        Assertions.assertEquals(3, DescriptorHistogramTest.sum(tmpHistogram.getScopeFrequencies().getFirst()));
        Assertions.assertTrue(tmpHistogram.getBins().getFirst().lowerBorder() <= -1.0e15);
        Assertions.assertTrue(tmpHistogram.getBins().getLast().upperBorder() >= 3.0e15);
        //above 2^53: binned as continuous values
        tmpMatrix = DescriptorHistogramTest.createColumn(FeatureType.COUNT, 0.0f, 1.0e16f, 1.0e20f);
        tmpHistogram = DescriptorHistogramTest.createForAll(tmpMatrix, 4);
        Assertions.assertEquals(BinningMode.CONTINUOUS, tmpHistogram.getBinningMode());
        Assertions.assertArrayEquals(new int[] {2, 0, 0, 1}, tmpHistogram.getScopeFrequencies().getFirst().absoluteFrequencies());
    }
    //
    /**
     * Tests a continuous column: min-max scaling, equal widths, the maximum in the last bin, a value on a border in the
     * upper bin, labels with a uniform number of decimals and the scaled borders.
     */
    @Test
    void testContinuous() {
        FeatureMatrix tmpMatrix = DescriptorHistogramTest.createColumn(FeatureType.CONTINUOUS, 0.5f, 0.75f, 1.0f, 1.25f, 1.5f);
        Assertions.assertFalse(tmpMatrix.getColumn(0).isIntegerValued());
        DescriptorHistogram tmpHistogram = DescriptorHistogramTest.createForAll(tmpMatrix, 4);
        Assertions.assertEquals(BinningMode.CONTINUOUS, tmpHistogram.getBinningMode());
        Assertions.assertTrue(tmpHistogram.isNumberOfBinsSelectable());
        Assertions.assertEquals(List.of("0.50 - 0.75", "0.75 - 1.00", "1.00 - 1.25", "1.25 - 1.50"), DescriptorHistogramTest.getLabels(tmpHistogram));
        Assertions.assertArrayEquals(new int[] {1, 1, 1, 2}, tmpHistogram.getScopeFrequencies().getFirst().absoluteFrequencies());
        Assertions.assertArrayEquals(new double[] {0.2, 0.2, 0.2, 0.4}, tmpHistogram.getScopeFrequencies().getFirst().relativeFrequencies(),
                DescriptorHistogramTest.TOLERANCE);
        for (int k = 0; k < 4; k++) {
            Bin tmpBin = tmpHistogram.getBins().get(k);
            Assertions.assertEquals(k / 4.0, tmpBin.scaledLowerBorder(), DescriptorHistogramTest.TOLERANCE);
            Assertions.assertEquals((k + 1) / 4.0, tmpBin.scaledUpperBorder(), DescriptorHistogramTest.TOLERANCE);
            Assertions.assertEquals(0.5 + k * 0.25, tmpBin.lowerBorder(), DescriptorHistogramTest.TOLERANCE);
            Assertions.assertEquals(k == 3, tmpBin.isUpperBorderIncluded());
        }
        Assertions.assertEquals(1.5, tmpHistogram.getBins().getLast().upperBorder());
        //default number of bins, negative values
        float[] tmpValues = new float[21];
        for (int i = 0; i < tmpValues.length; i++) {
            tmpValues[i] = -2.5f + 0.25f * i + 0.01f;
        }
        tmpMatrix = DescriptorHistogramTest.createColumn(FeatureType.CONTINUOUS, tmpValues);
        tmpHistogram = DescriptorHistogramTest.createForAll(tmpMatrix, DescriptorHistogram.DEFAULT_NUMBER_OF_BINS);
        Assertions.assertEquals(10, tmpHistogram.getNumberOfBins());
        Assertions.assertEquals("-2.49 - -1.99", tmpHistogram.getBins().getFirst().label());
        Assertions.assertEquals("2.01 - 2.51", tmpHistogram.getBins().getLast().label());
        Assertions.assertEquals(21, DescriptorHistogramTest.sum(tmpHistogram.getScopeFrequencies().getFirst()));
        //bin width 25: no decimals; bin width 0.0037: four decimals
        tmpHistogram = DescriptorHistogramTest.createForAll(DescriptorHistogramTest.createColumn(FeatureType.CONTINUOUS, 100.5f, 350.5f), 10);
        Assertions.assertEquals("101 - 126", tmpHistogram.getBins().getFirst().label());
        Assertions.assertEquals("326 - 351", tmpHistogram.getBins().getLast().label());
        tmpHistogram = DescriptorHistogramTest.createForAll(DescriptorHistogramTest.createColumn(FeatureType.CONTINUOUS, 0.1f, 0.137f), 10);
        Assertions.assertEquals("0.1000 - 0.1037", tmpHistogram.getBins().getFirst().label());
    }
    //
    /**
     * Tests several scopes on the same bins: the bins are defined by the reference rows, every scope is counted on them,
     * and the relative frequencies refer to the finite values of each scope.
     */
    @Test
    void testScopes() {
        FeatureMatrix tmpMatrix = DescriptorHistogramTest.createColumn(FeatureType.CONTINUOUS, 0.5f, 1.5f, 2.5f, 3.5f, Float.NaN, 9.5f);
        Scope tmpCluster = new Scope("Cluster 1", new int[] {0, 1, 4});
        Scope tmpAll = Scope.ofAllRows("All molecules", tmpMatrix);
        DescriptorHistogram tmpHistogram = DescriptorHistogram.create(tmpMatrix, 0, List.of(tmpCluster, tmpAll), 3);
        Assertions.assertEquals(List.of("0.5 - 3.5", "3.5 - 6.5", "6.5 - 9.5"), DescriptorHistogramTest.getLabels(tmpHistogram));
        ScopeFrequencies tmpClusterFrequencies = tmpHistogram.getScopeFrequencies().get(0);
        Assertions.assertEquals("Cluster 1", tmpClusterFrequencies.name());
        Assertions.assertEquals(3, tmpClusterFrequencies.numberOfRows());
        Assertions.assertEquals(1, tmpClusterFrequencies.numberOfMissingValues());
        Assertions.assertEquals(2, tmpClusterFrequencies.getNumberOfFiniteValues());
        Assertions.assertArrayEquals(new int[] {2, 0, 0}, tmpClusterFrequencies.absoluteFrequencies());
        Assertions.assertArrayEquals(new double[] {1.0, 0.0, 0.0}, tmpClusterFrequencies.relativeFrequencies(), DescriptorHistogramTest.TOLERANCE);
        ScopeFrequencies tmpAllFrequencies = tmpHistogram.getScopeFrequencies().get(1);
        Assertions.assertArrayEquals(new int[] {3, 1, 1}, tmpAllFrequencies.absoluteFrequencies());
        Assertions.assertArrayEquals(new double[] {0.6, 0.2, 0.2}, tmpAllFrequencies.relativeFrequencies(), DescriptorHistogramTest.TOLERANCE);
        //reference rows other than all rows define the axis: the bins span 0.5 to 2.5
        tmpHistogram = DescriptorHistogram.create(tmpMatrix, 0, new int[] {0, 1, 2}, List.of(new Scope("Part", new int[] {1, 2})), 2);
        Assertions.assertEquals(0.5, tmpHistogram.getMinimum());
        Assertions.assertEquals(2.5, tmpHistogram.getMaximum());
        Assertions.assertEquals(3, tmpHistogram.getNumberOfReferenceRows());
        Assertions.assertArrayEquals(new int[] {0, 2}, tmpHistogram.getScopeFrequencies().getFirst().absoluteFrequencies());
        //the scope is copied
        int[] tmpRows = new int[] {0, 1};
        Scope tmpScope = new Scope("Copy", tmpRows);
        tmpRows[0] = 5;
        Assertions.assertArrayEquals(new int[] {0, 1}, tmpScope.rows());
    }
    //
    /**
     * Tests missing and infinite values, a scope without finite values, an empty scope and a column without any finite
     * value.
     */
    @Test
    void testMissingValues() {
        FeatureMatrix tmpMatrix = DescriptorHistogramTest.createColumn(FeatureType.CONTINUOUS, 1.5f, Float.NaN, Float.POSITIVE_INFINITY, 3.5f,
                Float.NEGATIVE_INFINITY);
        DescriptorHistogram tmpHistogram = DescriptorHistogram.create(tmpMatrix, 0, List.of(Scope.ofAllRows("All", tmpMatrix),
                new Scope("No finite value", new int[] {1, 2}), new Scope("Empty", new int[0])), 2);
        Assertions.assertEquals(1.5, tmpHistogram.getMinimum());
        Assertions.assertEquals(3.5, tmpHistogram.getMaximum());
        ScopeFrequencies tmpAll = tmpHistogram.getScopeFrequencies().get(0);
        Assertions.assertEquals(3, tmpAll.numberOfMissingValues());
        Assertions.assertArrayEquals(new int[] {1, 1}, tmpAll.absoluteFrequencies());
        Assertions.assertArrayEquals(new double[] {0.5, 0.5}, tmpAll.relativeFrequencies(), DescriptorHistogramTest.TOLERANCE);
        ScopeFrequencies tmpNoFinite = tmpHistogram.getScopeFrequencies().get(1);
        Assertions.assertEquals(2, tmpNoFinite.numberOfMissingValues());
        Assertions.assertEquals(0, tmpNoFinite.getNumberOfFiniteValues());
        Assertions.assertArrayEquals(new int[] {0, 0}, tmpNoFinite.absoluteFrequencies());
        Assertions.assertArrayEquals(new double[] {0.0, 0.0}, tmpNoFinite.relativeFrequencies());
        ScopeFrequencies tmpEmpty = tmpHistogram.getScopeFrequencies().get(2);
        Assertions.assertEquals(0, tmpEmpty.numberOfRows());
        Assertions.assertArrayEquals(new double[] {0.0, 0.0}, tmpEmpty.relativeFrequencies());
        //no finite value at all: no bins
        tmpMatrix = DescriptorHistogramTest.createColumn(FeatureType.CONTINUOUS, Float.NaN, Float.NaN);
        tmpHistogram = DescriptorHistogramTest.createForAll(tmpMatrix, 10);
        Assertions.assertEquals(BinningMode.NO_VALUES, tmpHistogram.getBinningMode());
        Assertions.assertEquals(0, tmpHistogram.getNumberOfBins());
        Assertions.assertTrue(Double.isNaN(tmpHistogram.getMinimum()));
        Assertions.assertEquals(2, tmpHistogram.getScopeFrequencies().getFirst().numberOfMissingValues());
        Assertions.assertEquals(0, tmpHistogram.getScopeFrequencies().getFirst().absoluteFrequencies().length);
        Assertions.assertEquals(List.of(List.of("Missing values"), List.of(2)),
                List.of(List.of(tmpHistogram.getTableRows(true).getFirst().getFirst()), List.of(tmpHistogram.getTableRows(true).getFirst().get(3))));
    }
    //
    /**
     * Tests a constant column (continuous and integer) and a single molecule: one bin with all values.
     */
    @Test
    void testConstantColumnAndSingleMolecule() {
        DescriptorHistogram tmpHistogram = DescriptorHistogramTest.createForAll(
                DescriptorHistogramTest.createColumn(FeatureType.CONTINUOUS, 3.5f, 3.5f, Float.NaN, 3.5f), 10);
        Assertions.assertEquals(BinningMode.CONTINUOUS, tmpHistogram.getBinningMode());
        Assertions.assertEquals(List.of("3.5"), DescriptorHistogramTest.getLabels(tmpHistogram));
        Assertions.assertArrayEquals(new int[] {3}, tmpHistogram.getScopeFrequencies().getFirst().absoluteFrequencies());
        Assertions.assertArrayEquals(new double[] {1.0}, tmpHistogram.getScopeFrequencies().getFirst().relativeFrequencies());
        Bin tmpBin = tmpHistogram.getBins().getFirst();
        Assertions.assertEquals(0.0, tmpBin.scaledLowerBorder());
        Assertions.assertEquals(1.0, tmpBin.scaledUpperBorder());
        Assertions.assertTrue(tmpBin.isUpperBorderIncluded());
        tmpHistogram = DescriptorHistogramTest.createForAll(DescriptorHistogramTest.createColumn(FeatureType.COUNT, 7, 7), 10);
        Assertions.assertEquals(BinningMode.INTEGER_VALUES, tmpHistogram.getBinningMode());
        Assertions.assertEquals(List.of("7"), DescriptorHistogramTest.getLabels(tmpHistogram));
        Assertions.assertArrayEquals(new int[] {2}, tmpHistogram.getScopeFrequencies().getFirst().absoluteFrequencies());
        tmpHistogram = DescriptorHistogramTest.createForAll(DescriptorHistogramTest.createColumn(FeatureType.CONTINUOUS, -0.125f), 10);
        Assertions.assertEquals(List.of("-0.125"), DescriptorHistogramTest.getLabels(tmpHistogram));
        Assertions.assertArrayEquals(new double[] {1.0}, tmpHistogram.getScopeFrequencies().getFirst().relativeFrequencies());
    }
    //
    /**
     * Tests very large and very small ranges of continuous columns: finite borders in scientific notation, distinct
     * labels, all values counted and the maximum in the last bin.
     */
    @Test
    void testExtremeRanges() {
        DescriptorHistogram tmpHistogram = DescriptorHistogramTest.createForAll(DescriptorHistogramTest.createColumn(FeatureType.CONTINUOUS,
                -Float.MAX_VALUE, 0.5f, Float.MAX_VALUE), 10);
        Assertions.assertEquals(BinningMode.CONTINUOUS, tmpHistogram.getBinningMode());
        int[] tmpCounts = tmpHistogram.getScopeFrequencies().getFirst().absoluteFrequencies();
        Assertions.assertEquals(1, tmpCounts[0]);
        Assertions.assertEquals(1, tmpCounts[9]);
        Assertions.assertEquals(3, DescriptorHistogramTest.sum(tmpHistogram.getScopeFrequencies().getFirst()));
        Assertions.assertEquals("-3.40E+38", tmpHistogram.getBins().getFirst().lowerBorderText());
        Assertions.assertEquals("3.40E+38", tmpHistogram.getBins().getLast().upperBorderText());
        for (Bin tmpBin : tmpHistogram.getBins()) {
            Assertions.assertTrue(Double.isFinite(tmpBin.lowerBorder()) && Double.isFinite(tmpBin.upperBorder()));
            Assertions.assertTrue(tmpBin.lowerBorderText().contains("E"), tmpBin.label());
        }
        Assertions.assertEquals(10, tmpHistogram.getBins().stream().map(Bin::label).distinct().count());
        //tiny range relative to the values
        tmpHistogram = DescriptorHistogramTest.createForAll(DescriptorHistogramTest.createColumn(FeatureType.CONTINUOUS, 1.0f,
                Math.nextUp(1.0f), Math.nextUp(Math.nextUp(1.0f))), 4);
        Assertions.assertArrayEquals(new int[] {1, 0, 1, 1}, tmpHistogram.getScopeFrequencies().getFirst().absoluteFrequencies());
        List<String> tmpBorderTexts = tmpHistogram.getBins().stream().map(Bin::lowerBorderText).toList();
        Assertions.assertEquals(4, tmpBorderTexts.stream().distinct().count(), tmpBorderTexts.toString());
        Assertions.assertTrue(tmpBorderTexts.getFirst().contains("E"), tmpBorderTexts.toString());
        //large magnitude with a non-integer value: continuous, two significant digits of the bin width (2.5e12f is
        // 2499999956992, so the middle border is just below 1.25E+12)
        tmpHistogram = DescriptorHistogramTest.createForAll(DescriptorHistogramTest.createColumn(FeatureType.CONTINUOUS, 0.5f, 2.5e12f), 2);
        Assertions.assertEquals(BinningMode.CONTINUOUS, tmpHistogram.getBinningMode());
        Assertions.assertEquals(List.of("5.0E-01 - 1.2E+12", "1.2E+12 - 2.5E+12"), DescriptorHistogramTest.getLabels(tmpHistogram));
        //floats from 2^24 on are whole numbers, so a column with only such values is integer-valued and binned in integer
        // ranges
        tmpHistogram = DescriptorHistogramTest.createForAll(DescriptorHistogramTest.createColumn(FeatureType.CONTINUOUS, 1.5e12f, 2.5e12f), 2);
        Assertions.assertEquals(BinningMode.INTEGER_RANGES, tmpHistogram.getBinningMode());
        Assertions.assertEquals("1500000000000 - 1519999999999", tmpHistogram.getBins().getFirst().label());
        Assertions.assertArrayEquals(new int[] {1, 1}, new int[] {tmpHistogram.getScopeFrequencies().getFirst().absoluteFrequencies()[0],
                tmpHistogram.getScopeFrequencies().getFirst().absoluteFrequencies()[tmpHistogram.getNumberOfBins() - 1]});
    }
    //
    /**
     * Tests the selectable columns and the rejection of invalid parameters.
     */
    @Test
    void testSelectableColumnsAndInvalidParameters() {
        List<FeatureColumn> tmpColumns = List.of(
                FeatureColumn.of("MW", FeatureType.CONTINUOUS, "Test", "MW", FeatureKind.MOLECULAR_DESCRIPTOR),
                FeatureColumn.of("MACCS_1", FeatureType.BIT, "Test", "MACCS", FeatureKind.FINGERPRINT),
                FeatureColumn.of("nC", FeatureType.COUNT, "Test", "nC", FeatureKind.MOLECULAR_DESCRIPTOR),
                FeatureColumn.of("CCO", FeatureType.COUNT, "Test", "Fragments", FeatureKind.FRAGMENT));
        FeatureMatrix tmpMatrix = new FeatureMatrix(ClusteringTestUtil.createMolecules(2), tmpColumns,
                new float[][] {{1.5f, 1, 2, 0}, {2.5f, 0, 3, 1}});
        Assertions.assertArrayEquals(new int[] {0, 2}, DescriptorHistogram.getSelectableColumnIndices(tmpMatrix));
        List<Scope> tmpAll = List.of(Scope.ofAllRows("All", tmpMatrix));
        Assertions.assertEquals("nC", DescriptorHistogram.create(tmpMatrix, 2, tmpAll, 10).getColumn().name());
        Assertions.assertEquals(2, DescriptorHistogram.create(tmpMatrix, 2, tmpAll, 10).getColumnIndex());
        //fingerprint and fragment columns
        Assertions.assertThrows(IllegalArgumentException.class, () -> DescriptorHistogram.create(tmpMatrix, 1, tmpAll, 10));
        Assertions.assertThrows(IllegalArgumentException.class, () -> DescriptorHistogram.create(tmpMatrix, 3, tmpAll, 10));
        Assertions.assertThrows(IndexOutOfBoundsException.class, () -> DescriptorHistogram.create(tmpMatrix, 4, tmpAll, 10));
        //number of bins
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> DescriptorHistogram.create(tmpMatrix, 0, tmpAll, DescriptorHistogram.MINIMUM_NUMBER_OF_BINS - 1));
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> DescriptorHistogram.create(tmpMatrix, 0, tmpAll, DescriptorHistogram.MAXIMUM_NUMBER_OF_BINS + 1));
        Assertions.assertEquals(DescriptorHistogram.MAXIMUM_NUMBER_OF_BINS,
                DescriptorHistogram.create(tmpMatrix, 0, tmpAll, DescriptorHistogram.MAXIMUM_NUMBER_OF_BINS).getNumberOfBins());
        Assertions.assertEquals(DescriptorHistogram.MINIMUM_NUMBER_OF_BINS,
                DescriptorHistogram.create(tmpMatrix, 0, tmpAll, DescriptorHistogram.MINIMUM_NUMBER_OF_BINS).getNumberOfBins());
        //scopes
        Assertions.assertThrows(IllegalArgumentException.class, () -> DescriptorHistogram.create(tmpMatrix, 0, List.of(), 10));
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> DescriptorHistogram.create(tmpMatrix, 0, List.of(new Scope("Twice", new int[] {1, 1})), 10));
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> DescriptorHistogram.create(tmpMatrix, 0, new int[] {0}, List.of(new Scope("Outside", new int[] {1})), 10));
        Assertions.assertThrows(IndexOutOfBoundsException.class,
                () -> DescriptorHistogram.create(tmpMatrix, 0, List.of(new Scope("Out of range", new int[] {2})), 10));
        Assertions.assertThrows(IndexOutOfBoundsException.class,
                () -> DescriptorHistogram.create(tmpMatrix, 0, new int[] {-1}, tmpAll, 10));
        Assertions.assertThrows(NullPointerException.class, () -> new Scope(null, new int[0]));
    }
    //
    /**
     * Tests the table of a histogram for the CSV export, with and without the row of missing values: the relative
     * frequencies in percent, marked "(%)" in the header, as in the other CSV exports of the clustering.
     *
     * @throws Exception if the writing fails
     */
    @Test
    void testTable() throws Exception {
        FeatureMatrix tmpMatrix = DescriptorHistogramTest.createColumn(FeatureType.CONTINUOUS, 0.5f, 1.0f, 1.5f, Float.NaN);
        DescriptorHistogram tmpHistogram = DescriptorHistogram.create(tmpMatrix, 0, List.of(new Scope("Cluster 2", new int[] {0, 3}),
                Scope.ofAllRows("All molecules", tmpMatrix)), 2);
        Assertions.assertEquals(List.of("Bin", "Lower border", "Upper border", "Cluster 2 absolute frequency", "Cluster 2 relative frequency (%)",
                "All molecules absolute frequency", "All molecules relative frequency (%)"), tmpHistogram.getTableHeader());
        List<List<Object>> tmpRows = tmpHistogram.getTableRows(false);
        Assertions.assertEquals(2, tmpRows.size());
        Assertions.assertEquals(List.of("0.50 - 1.00", "0.50", "1.00", 1, 100.0, 1, 100.0 * (1.0 / 3.0)), tmpRows.get(0));
        Assertions.assertEquals(List.of("1.00 - 1.50", "1.00", "1.50", 0, 0.0, 2, 100.0 * (2.0 / 3.0)), tmpRows.get(1));
        List<List<Object>> tmpRowsWithMissing = tmpHistogram.getTableRows(true);
        Assertions.assertEquals(3, tmpRowsWithMissing.size());
        Assertions.assertEquals(Arrays.asList("Missing values", null, null, 1, null, 1, null), tmpRowsWithMissing.get(2));
        StringWriter tmpWriter = new StringWriter();
        new CsvTableWriter(',').write(tmpWriter, tmpHistogram.getTableHeader(), tmpRowsWithMissing);
        String[] tmpLines = tmpWriter.toString().split(System.lineSeparator());
        Assertions.assertEquals(4, tmpLines.length);
        Assertions.assertEquals("1.00 - 1.50,1.00,1.50,0,0,2,66.66666666666666", tmpLines[2]);
        Assertions.assertEquals("Missing values,,,1,,1,", tmpLines[3]);
        Assertions.assertTrue(tmpHistogram.toString().contains("c0"));
    }
}
