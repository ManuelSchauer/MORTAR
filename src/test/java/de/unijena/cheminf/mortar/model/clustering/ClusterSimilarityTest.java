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

import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aCosineClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aEuclidClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureType;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.Locale;

/**
 * Tests of {@link ClusterSimilarity} on a small run with known vectors: the measures of both ART-2A kernels (with the
 * contrast enhancement of the kernels) and of another algorithm, and the order of typicality with the representative
 * first and the tie rule.
 * <p>
 * The matrix of {@link #createKnownMatrix()} has three columns, each with the minimum 0 and the maximum 1, so that the
 * min-max scaling changes nothing; the threshold of the contrast enhancement is 1/sqrt(3 + 1) = 0.5. Rows 1, 2 and 5
 * have the same vector after the contrast enhancement of both kernels, (1, 0, 0), since their small components are
 * removed; row 0 is (1, 1, 0), row 3 (0, 0, 1) and row 4 the zero vector.
 *
 * @author Manuel Schauer
 */
class ClusterSimilarityTest {
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    ClusterSimilarityTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Creates the matrix of the class description.
     *
     * @return matrix with six rows and three columns
     */
    static FeatureMatrix createKnownMatrix() {
        return ClusteringTestUtil.createMatrix(FeatureType.CONTINUOUS,
                new float[] {1.0f, 1.0f, 0.0f},
                new float[] {1.0f, 0.0f, 0.0f},
                new float[] {1.0f, 0.2f, 0.0f},
                new float[] {0.0f, 0.0f, 1.0f},
                new float[] {0.0f, 0.0f, 0.0f},
                new float[] {1.0f, 0.0f, 0.1f});
    }
    //
    /**
     * Creates a run of the matrix of the class description with the given algorithm: cluster 1 (index 0) with the rows
     * 0, 1, 2 and 5 and the representative row 1, cluster 2 (index 1) with row 3, and row 4 not clusterable.
     *
     * @param anAlgorithm algorithm of the run
     * @return run
     */
    static ClusteringRun createKnownRun(IClusteringAlgorithm anAlgorithm) {
        return ClusteringTestUtil.createRun(anAlgorithm, ClusterSimilarityTest.createKnownMatrix(), new int[] {0, 0, 0, 1, -1, 0}, 2,
                new int[] {1, 3});
    }
    //
    /**
     * The cosine kernel: unit vectors after the contrast enhancement, the small component of row 2 is removed.
     */
    @Test
    void cosineMeasureTest() {
        ClusterSimilarity tmpSimilarity = new ClusterSimilarity(ClusterSimilarityTest.createKnownRun(new Art2aCosineClustering()));
        Assertions.assertEquals(ClusterSimilarity.Measure.ART_2A_COSINE, tmpSimilarity.getMeasure());
        Assertions.assertEquals(Math.sqrt(0.5), tmpSimilarity.getSimilarityBetweenRows(0, 1), 1.0e-6);
        Assertions.assertEquals(1.0, tmpSimilarity.getSimilarityBetweenRows(1, 2), 1.0e-6);
        Assertions.assertEquals(Math.sqrt(0.5), tmpSimilarity.getSimilarityBetweenRows(0, 2), 1.0e-6);
        Assertions.assertEquals(0.0, tmpSimilarity.getSimilarityBetweenRows(0, 3), 1.0e-9);
        Assertions.assertEquals(0.0, tmpSimilarity.getSimilarityBetweenRows(4, 1), 1.0e-9);
        Assertions.assertEquals(1.0, tmpSimilarity.getSimilarityBetweenRows(4, 4));
        Assertions.assertEquals(tmpSimilarity.getSimilarityBetweenRows(0, 1), tmpSimilarity.getSimilarityBetweenRows(1, 0));
        Assertions.assertEquals(1.0, tmpSimilarity.getSimilarityToRepresentative(1));
        Assertions.assertEquals(Math.sqrt(0.5), tmpSimilarity.getSimilarityToRepresentative(0), 1.0e-6);
        Assertions.assertTrue(Double.isNaN(tmpSimilarity.getSimilarityToRepresentative(4)));
        Assertions.assertThrows(IndexOutOfBoundsException.class, () -> tmpSimilarity.getSimilarityBetweenRows(0, 6));
    }
    //
    /**
     * The Euclid kernel: 1 - squared distance / number of columns of the contrast-enhanced vectors without scaling to
     * unit length.
     */
    @Test
    void euclidMeasureTest() {
        ClusterSimilarity tmpSimilarity = new ClusterSimilarity(ClusterSimilarityTest.createKnownRun(new Art2aEuclidClustering()));
        Assertions.assertEquals(ClusterSimilarity.Measure.ART_2A_EUCLID, tmpSimilarity.getMeasure());
        Assertions.assertEquals(1.0 - 1.0 / 3.0, tmpSimilarity.getSimilarityBetweenRows(0, 1), 1.0e-6);
        Assertions.assertEquals(1.0, tmpSimilarity.getSimilarityBetweenRows(1, 2), 1.0e-6);
        Assertions.assertEquals(1.0, tmpSimilarity.getSimilarityBetweenRows(1, 5), 1.0e-6);
        Assertions.assertEquals(0.0, tmpSimilarity.getSimilarityBetweenRows(0, 3), 1.0e-6);
        Assertions.assertEquals(1.0 - 2.0 / 3.0, tmpSimilarity.getSimilarityBetweenRows(4, 0), 1.0e-6);
    }
    //
    /**
     * An algorithm other than ART-2A: min-max scaling only, so the small components count.
     */
    @Test
    void scaledEuclidMeasureTest() {
        ClusterSimilarity tmpSimilarity = new ClusterSimilarity(ClusterSimilarityTest.createKnownRun(new StubClusteringAlgorithm(new int[] {2}, -1)));
        Assertions.assertEquals(ClusterSimilarity.Measure.SCALED_EUCLID, tmpSimilarity.getMeasure());
        Assertions.assertEquals(1.0 - 0.04 / 3.0, tmpSimilarity.getSimilarityBetweenRows(1, 2), 1.0e-6);
        Assertions.assertEquals(1.0 - 0.01 / 3.0, tmpSimilarity.getSimilarityBetweenRows(1, 5), 1.0e-6);
        Assertions.assertEquals(ClusterSimilarity.Measure.ART_2A_COSINE, ClusterSimilarity.getMeasure(Art2aCosineClustering.ALGORITHM_NAME));
        Assertions.assertEquals(ClusterSimilarity.Measure.ART_2A_EUCLID, ClusterSimilarity.getMeasure(Art2aEuclidClustering.ALGORITHM_NAME));
        Assertions.assertEquals(ClusterSimilarity.Measure.SCALED_EUCLID, ClusterSimilarity.getMeasure("OTHER"));
    }
    //
    /**
     * The order of typicality: the representative first, also if other rows have the same vector, then descending
     * similarity to it, ties by ascending row index; for both kernels.
     */
    @Test
    void sortByTypicalityTest() {
        for (IClusteringAlgorithm tmpAlgorithm : new IClusteringAlgorithm[] {new Art2aCosineClustering(), new Art2aEuclidClustering()}) {
            ClusterSimilarity tmpSimilarity = new ClusterSimilarity(ClusterSimilarityTest.createKnownRun(tmpAlgorithm));
            int[] tmpMembers = {0, 1, 2, 5};
            //rows 2 and 5 have the similarity 1 to the representative 1: by row index; row 0 last
            Assertions.assertArrayEquals(new int[] {1, 2, 5, 0}, tmpSimilarity.sortByTypicality(tmpMembers, 1), tmpAlgorithm.getName());
            //with row 5 as representative, it comes first although rows 1 and 2 have the same vector
            Assertions.assertArrayEquals(new int[] {5, 1, 2, 0}, tmpSimilarity.sortByTypicality(tmpMembers, 5), tmpAlgorithm.getName());
            Assertions.assertArrayEquals(new int[] {0, 1, 2, 5}, tmpSimilarity.sortByTypicality(new int[] {5, 2, 1, 0}, 0), tmpAlgorithm.getName());
            //the given array is not changed
            Assertions.assertArrayEquals(new int[] {0, 1, 2, 5}, tmpMembers);
        }
        //without contrast enhancement, the small components decide: row 5 is closer to row 1 than row 2
        ClusterSimilarity tmpScaled = new ClusterSimilarity(ClusterSimilarityTest.createKnownRun(new StubClusteringAlgorithm(new int[] {2}, -1)));
        Assertions.assertArrayEquals(new int[] {1, 5, 2, 0}, tmpScaled.sortByTypicality(new int[] {0, 1, 2, 5}, 1));
    }
}
