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

import de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureColumn;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureFilter;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureKind;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeaturePreprocessing;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureTransformation;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureType;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Random;

/**
 * Helpers of the clustering tests: molecules and feature matrices without chemistry.
 *
 * @author Manuel Schauer
 */
public final class ClusteringTestUtil {
    /**
     * Private constructor, this class only provides static methods.
     */
    private ClusteringTestUtil() {
    }
    //
    /**
     * Creates the given number of molecules (methane with the names "m0", "m1", ...).
     *
     * @param aNumberOfMolecules number of molecules
     * @return new molecules
     */
    public static List<MoleculeDataModel> createMolecules(int aNumberOfMolecules) {
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>(aNumberOfMolecules);
        for (int i = 0; i < aNumberOfMolecules; i++) {
            tmpMolecules.add(new MoleculeDataModel("C", "m" + i, new HashMap<>()));
        }
        return tmpMolecules;
    }
    //
    /**
     * Creates a matrix of the given rows with columns of the given type, named "c0", "c1", ... with the group names
     * "g0", "g1", ..., of kind molecular descriptor.
     *
     * @param aType type of all columns
     * @param aRows values, one array per row
     * @return feature matrix with new molecules
     */
    public static FeatureMatrix createMatrix(FeatureType aType, float[]... aRows) {
        int tmpColumnCount = aRows[0].length;
        FeatureType[] tmpTypes = new FeatureType[tmpColumnCount];
        Arrays.fill(tmpTypes, aType);
        return ClusteringTestUtil.createMatrix(tmpTypes, aRows);
    }
    //
    /**
     * Creates a matrix of the given rows with columns of the given types, named "c0", "c1", ... with the group names
     * "g0", "g1", ..., of kind molecular descriptor.
     *
     * @param aTypes types of the columns
     * @param aRows values, one array per row
     * @return feature matrix with new molecules
     */
    public static FeatureMatrix createMatrix(FeatureType[] aTypes, float[]... aRows) {
        List<FeatureColumn> tmpColumns = new ArrayList<>(aTypes.length);
        for (int j = 0; j < aTypes.length; j++) {
            tmpColumns.add(FeatureColumn.of("c" + j, aTypes[j], "Test", "g" + j, FeatureKind.MOLECULAR_DESCRIPTOR));
        }
        return new FeatureMatrix(ClusteringTestUtil.createMolecules(aRows.length), tmpColumns, aRows);
    }
    //
    /**
     * Creates a bit matrix with two groups of molecules that have disjoint sets of fragments: rows 0 to 9 use the
     * columns 0 to 4, rows 10 to 19 the columns 5 to 9; the fifth column of a group alternates between the rows.
     *
     * @return test matrix with 20 rows and 10 columns
     */
    public static FeatureMatrix createTwoGroupMatrix() {
        int tmpRowCount = 20;
        float[][] tmpData = new float[tmpRowCount][10];
        for (int i = 0; i < tmpRowCount; i++) {
            int tmpOffset = i < tmpRowCount / 2 ? 0 : 5;
            for (int j = 0; j < 4; j++) {
                tmpData[i][tmpOffset + j] = 1.0f;
            }
            tmpData[i][tmpOffset + 4] = i % 2;
        }
        return ClusteringTestUtil.createMatrix(FeatureType.BIT, tmpData);
    }
    //
    /**
     * Creates a continuous matrix with reproducible pseudo-random values in [0,1).
     *
     * @param aRowCount number of rows
     * @param aColumnCount number of columns
     * @param aSeed seed of the random numbers
     * @return test matrix
     */
    public static FeatureMatrix createRandomMatrix(int aRowCount, int aColumnCount, long aSeed) {
        Random tmpRandom = new Random(aSeed);
        float[][] tmpData = new float[aRowCount][aColumnCount];
        for (int i = 0; i < aRowCount; i++) {
            for (int j = 0; j < aColumnCount; j++) {
                tmpData[i][j] = tmpRandom.nextFloat();
            }
        }
        return ClusteringTestUtil.createMatrix(FeatureType.CONTINUOUS, tmpData);
    }
    //
    /**
     * Creates a run of the given matrix (used as raw and prepared matrix, no preprocessing) with the given algorithm and
     * a result with the given clusters, as if the algorithm had calculated it; the result is numbered by size by
     * {@link ClusteringResult#create}.
     *
     * @param anAlgorithm algorithm of the run, its name is the algorithm name of the result
     * @param aMatrix prepared matrix
     * @param aLabels cluster index of every row, -1 for not clusterable
     * @param aNumberOfClusters number of clusters
     * @param aRepresentativeRows representative of every cluster in the numbering of the given labels
     * @return run
     */
    public static ClusteringRun createRun(IClusteringAlgorithm anAlgorithm, FeatureMatrix aMatrix, int[] aLabels, int aNumberOfClusters,
                                          int[] aRepresentativeRows) {
        ClusteringResult tmpResult = ClusteringResult.create(aLabels, aNumberOfClusters, aRepresentativeRows, 0.5, anAlgorithm.getName(), 1,
                true, false, false);
        FeaturePreprocessing tmpPreprocessing = new FeaturePreprocessing(FeatureTransformation.NONE, FeatureTransformation.NONE, 0.2, false,
                0.95, FeatureFilter.CorrelationMethod.PEARSON);
        return new ClusteringRun(aMatrix, aMatrix, List.of(), tmpPreprocessing, anAlgorithm, null, tmpResult);
    }
}
