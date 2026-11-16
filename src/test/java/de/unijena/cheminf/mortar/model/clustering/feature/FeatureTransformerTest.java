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

/**
 * Tests for {@link FeatureTransformer}, taken over from the previous MORTAR clustering.
 *
 * @author Manuel Schauer
 */
class FeatureTransformerTest {
    /**
     * Creates a feature matrix with one BIT, one COUNT and one CONTINUOUS column.
     *
     * @return test matrix
     */
    private static FeatureMatrix createTestMatrix() {
        return ClusteringTestUtil.createMatrix(new FeatureType[] {FeatureType.BIT, FeatureType.COUNT, FeatureType.CONTINUOUS},
                new float[] {1.0f, 0.0f, -2.0f},
                new float[] {0.0f, 3.0f, 1.0f},
                new float[] {1.0f, Float.NaN, 100.0f});
    }
    //
    /**
     * Tests that LOG1P is applied to COUNT columns only, that BIT columns stay unchanged, NaN stays NaN, the columns
     * keep their types and the input is not changed.
     */
    @Test
    void testLog1pAppliedToCountColumnsOnly() {
        FeatureMatrix tmpMatrix = FeatureTransformerTest.createTestMatrix();
        FeatureMatrix tmpResult = FeatureTransformer.transform(tmpMatrix, FeatureTransformation.LOG1P, FeatureTransformation.NONE);
        Assertions.assertEquals(1.0f, tmpResult.getValue(0, 0));
        Assertions.assertEquals((float) Math.log1p(3.0), tmpResult.getValue(1, 1), 1.0e-6f);
        Assertions.assertTrue(Float.isNaN(tmpResult.getValue(2, 1)));
        Assertions.assertEquals(-2.0f, tmpResult.getValue(0, 2));
        Assertions.assertEquals(tmpMatrix.getColumns(), tmpResult.getColumns());
        Assertions.assertSame(tmpMatrix.getMolecules(), tmpResult.getMolecules());
        Assertions.assertEquals(3.0f, tmpMatrix.getValue(1, 1));
    }
    //
    /**
     * Tests that no copy is created if no column is transformed and that a copy is created otherwise.
     */
    @Test
    void testNoCopyWithoutTransformation() {
        FeatureMatrix tmpMatrix = FeatureTransformerTest.createTestMatrix();
        Assertions.assertFalse(FeatureTransformer.isTransforming(tmpMatrix, FeatureTransformation.NONE, FeatureTransformation.NONE));
        Assertions.assertSame(tmpMatrix, FeatureTransformer.transform(tmpMatrix, FeatureTransformation.NONE, FeatureTransformation.NONE));
        Assertions.assertTrue(FeatureTransformer.isTransforming(tmpMatrix, FeatureTransformation.NONE, FeatureTransformation.WINSORIZE));
        Assertions.assertNotSame(tmpMatrix, FeatureTransformer.transform(tmpMatrix, FeatureTransformation.NONE, FeatureTransformation.WINSORIZE));
        //only BIT columns: a count transformation changes nothing
        FeatureMatrix tmpBitMatrix = tmpMatrix.selectColumns(new int[] {0});
        Assertions.assertSame(tmpBitMatrix, FeatureTransformer.transform(tmpBitMatrix, FeatureTransformation.LOG1P, FeatureTransformation.NONE));
    }
    //
    /**
     * Tests that BINARIZE turns counts into presence bits and SQRT takes the square root.
     */
    @Test
    void testBinarizeAndSqrt() {
        FeatureMatrix tmpBinarized = FeatureTransformer.transform(FeatureTransformerTest.createTestMatrix(),
                FeatureTransformation.BINARIZE, FeatureTransformation.NONE);
        Assertions.assertEquals(0.0f, tmpBinarized.getValue(0, 1));
        Assertions.assertEquals(1.0f, tmpBinarized.getValue(1, 1));
        Assertions.assertTrue(Float.isNaN(tmpBinarized.getValue(2, 1)));
        FeatureMatrix tmpSqrt = FeatureTransformer.transform(FeatureTransformerTest.createTestMatrix(),
                FeatureTransformation.SQRT, FeatureTransformation.NONE);
        Assertions.assertEquals((float) Math.sqrt(3.0), tmpSqrt.getValue(1, 1));
    }
    //
    /**
     * Tests that a column with negative values is left untransformed by LOG1P and SQRT instead of aborting, that it is
     * reported, that the other columns are transformed, that BINARIZE and WINSORIZE still transform such a column, and
     * that the preprocessing records the untransformed columns (also if the filter removes them afterwards).
     */
    @Test
    void testNegativeValuesAreLeftUntransformed() {
        //COUNT columns: c0 with a negative value (e.g. a formal charge typed COUNT), c1 non-negative; CONTINUOUS c2
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createMatrix(new FeatureType[] {FeatureType.COUNT, FeatureType.COUNT, FeatureType.CONTINUOUS},
                new float[] {-1.0f, 0.0f, 1.0f},
                new float[] {2.0f, 3.0f, 2.0f},
                new float[] {0.0f, 8.0f, 3.0f},
                new float[] {Float.NaN, 1.0f, 4.0f});
        for (FeatureTransformation tmpTransformation : new FeatureTransformation[] {FeatureTransformation.LOG1P, FeatureTransformation.SQRT}) {
            FeatureTransformer.TransformationResult tmpResult = FeatureTransformer.transformWithReport(tmpMatrix, tmpTransformation,
                    FeatureTransformation.NONE);
            Assertions.assertEquals(1, tmpResult.untransformedColumns().size(), tmpTransformation.name());
            Assertions.assertEquals(tmpMatrix.getColumn(0), tmpResult.untransformedColumns().getFirst());
            Assertions.assertArrayEquals(tmpMatrix.getColumnValues(0), tmpResult.transformedMatrix().getColumnValues(0));
            float tmpExpected = tmpTransformation == FeatureTransformation.LOG1P ? (float) Math.log1p(8.0) : (float) Math.sqrt(8.0);
            Assertions.assertEquals(tmpExpected, tmpResult.transformedMatrix().getValue(2, 1));
            //transform() gives the same matrix without the report
            Assertions.assertArrayEquals(tmpResult.transformedMatrix().getColumnValues(1),
                    FeatureTransformer.transform(tmpMatrix, tmpTransformation, FeatureTransformation.NONE).getColumnValues(1));
        }
        //the same for a continuous column with LOG1P (not offered in the settings, but defined)
        FeatureTransformer.TransformationResult tmpContinuous = FeatureTransformer.transformWithReport(FeatureTransformerTest.createTestMatrix(),
                FeatureTransformation.NONE, FeatureTransformation.LOG1P);
        Assertions.assertEquals(1, tmpContinuous.untransformedColumns().size());
        Assertions.assertEquals(-2.0f, tmpContinuous.transformedMatrix().getValue(0, 2));
        //BINARIZE is defined for negative values
        FeatureTransformer.TransformationResult tmpBinarized = FeatureTransformer.transformWithReport(tmpMatrix, FeatureTransformation.BINARIZE,
                FeatureTransformation.NONE);
        Assertions.assertTrue(tmpBinarized.untransformedColumns().isEmpty());
        Assertions.assertEquals(0.0f, tmpBinarized.transformedMatrix().getValue(0, 0));
        //nothing transformed: no copy, no report
        FeatureTransformer.TransformationResult tmpNone = FeatureTransformer.transformWithReport(tmpMatrix, FeatureTransformation.NONE,
                FeatureTransformation.NONE);
        Assertions.assertSame(tmpMatrix, tmpNone.transformedMatrix());
        Assertions.assertTrue(tmpNone.untransformedColumns().isEmpty());
        //the preprocessing records the untransformed column
        FeaturePreprocessing tmpPreprocessing = new FeaturePreprocessing(FeatureTransformation.LOG1P, FeatureTransformation.WINSORIZE, 0.5,
                false, 0.95, FeatureFilter.CorrelationMethod.SPEARMAN, DescriptorPriorityTable.empty());
        FeaturePreprocessing.Result tmpPrepared = tmpPreprocessing.apply(tmpMatrix);
        Assertions.assertEquals(List.of(tmpMatrix.getColumn(0)), tmpPrepared.untransformedColumns());
        Assertions.assertEquals(3, tmpPrepared.filteredMatrix().getColumnCount());
        //the column transformation of a single column still rejects negative values
        Assertions.assertThrows(IllegalArgumentException.class, () -> FeatureTransformer.transformColumn(new float[] {-1.0f},
                FeatureTransformation.LOG1P, "c0"));
    }
    //
    /**
     * Tests that WINSORIZE clips an outlier to the upper percentile and leaves NaN and a column without finite values
     * unchanged.
     */
    @Test
    void testWinsorizeClipsOutlier() {
        float[] tmpColumn = new float[102];
        for (int i = 0; i < 100; i++) {
            tmpColumn[i] = i;
        }
        tmpColumn[100] = 10000.0f;
        tmpColumn[101] = Float.NaN;
        FeatureTransformer.transformColumn(tmpColumn, FeatureTransformation.WINSORIZE, "test");
        Assertions.assertEquals(99.0f, tmpColumn[100], 1.0e-4f);
        Assertions.assertEquals(1.0f, tmpColumn[0], 1.0e-4f);
        Assertions.assertEquals(50.0f, tmpColumn[50], 1.0e-4f);
        Assertions.assertTrue(Float.isNaN(tmpColumn[101]));
        float[] tmpNaNColumn = new float[] {Float.NaN, Float.NaN};
        FeatureTransformer.transformColumn(tmpNaNColumn, FeatureTransformation.WINSORIZE, "test");
        Assertions.assertTrue(Float.isNaN(tmpNaNColumn[0]));
    }
    //
    /**
     * Tests the percentile calculation with linear interpolation and its checks.
     */
    @Test
    void testGetPercentile() {
        float[] tmpSorted = new float[] {1.0f, 2.0f, 3.0f, 4.0f};
        Assertions.assertEquals(2.5f, FeatureTransformer.getPercentile(tmpSorted, 0.5), 1.0e-6f);
        Assertions.assertEquals(1.0f, FeatureTransformer.getPercentile(tmpSorted, 0.0), 1.0e-6f);
        Assertions.assertEquals(4.0f, FeatureTransformer.getPercentile(tmpSorted, 1.0), 1.0e-6f);
        Assertions.assertThrows(IllegalArgumentException.class, () -> FeatureTransformer.getPercentile(new float[0], 0.5));
        Assertions.assertThrows(IllegalArgumentException.class, () -> FeatureTransformer.getPercentile(tmpSorted, 1.5));
    }
}
