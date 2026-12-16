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

import de.unijena.cheminf.mortar.model.clustering.feature.CountTransformationOption;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureType;
import de.unijena.cheminf.mortar.model.clustering.feature.MatrixFeatureSource;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.fragmentation.algorithm.IMoleculeFragmenter;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Objects;
import java.util.concurrent.CancellationException;

/**
 * Tests for {@link MatrixFeatureSource}, the source with which "Cluster" in the tab "Descriptors" clusters exactly the
 * values of the table, and for a COUNT column with negative values in a clustering, which is left untransformed
 * instead of aborting the clustering.
 *
 * @author Manuel Schauer
 */
class MatrixFeatureSourceTest {
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    MatrixFeatureSourceTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Tests that the source returns the given matrix for its rows in order, the selected rows otherwise (same values),
     * rejects a molecule that is not a row and can be cancelled.
     */
    @Test
    void testRowsOfTheMatrix() {
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createRandomMatrix(10, 3, 5L);
        MatrixFeatureSource tmpSource = new MatrixFeatureSource(tmpMatrix);
        Assertions.assertSame(tmpMatrix, tmpSource.calculate(tmpMatrix.getMolecules(), () -> false));
        Assertions.assertSame(tmpMatrix, tmpSource.getFeatureMatrix());
        List<MoleculeDataModel> tmpSubset = List.of(tmpMatrix.getMolecule(7), tmpMatrix.getMolecule(2));
        FeatureMatrix tmpSelected = tmpSource.calculate(tmpSubset, () -> false);
        Assertions.assertEquals(tmpSubset, tmpSelected.getMolecules());
        Assertions.assertArrayEquals(tmpMatrix.getRowValues(7), tmpSelected.getRowValues(0));
        Assertions.assertArrayEquals(tmpMatrix.getRowValues(2), tmpSelected.getRowValues(1));
        Assertions.assertEquals(tmpMatrix.getColumns().stream().map(aColumn -> aColumn.name()).toList(),
                tmpSelected.getColumns().stream().map(aColumn -> aColumn.name()).toList());
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpSource.calculate(ClusteringTestUtil.createMolecules(1), () -> false));
        Assertions.assertThrows(CancellationException.class, () -> tmpSource.calculate(tmpMatrix.getMolecules(), () -> true));
        Assertions.assertEquals(MatrixFeatureSource.ID, tmpSource.getId());
        Assertions.assertFalse(tmpSource.getDisplayName().isBlank());
    }
    //
    /**
     * The scenario of the review: the descriptors are calculated with the Daylight electron donation model, then the
     * model is switched to CDK; a clustering with the matrix source of the calculated values has exactly these values as
     * raw matrix (0 differing cells), while a new calculation with the switched model gives other values.
     *
     * @param aTempDirectory temporary settings directory, provided by JUnit
     * @throws Exception if a calculation fails
     */
    @Test
    void testClusteringUsesExactlyTheGivenValues(@TempDir Path aTempDirectory) throws Exception {
        List<MoleculeDataModel> tmpMolecules = MatrixFeatureSourceTest.loadMolecules();
        ClusteringService tmpService = new ClusteringService(aTempDirectory.toString());
        tmpService.electronDonationModelProperty().set(IMoleculeFragmenter.ElectronDonationModelOption.DAYLIGHT);
        FeatureMatrix tmpTabMatrix = tmpService.createFeatureCalculationTask(tmpMolecules, false).call();
        tmpService.electronDonationModelProperty().set(IMoleculeFragmenter.ElectronDonationModelOption.CDK);
        ClusteringRun tmpRun = tmpService.createClusteringTask(tmpTabMatrix.getMolecules(), List.of(new MatrixFeatureSource(tmpTabMatrix)),
                null).call();
        Assertions.assertSame(tmpTabMatrix, tmpRun.getRawMatrix());
        Assertions.assertEquals(0, MatrixFeatureSourceTest.countDifferingCells(tmpTabMatrix, tmpRun.getRawMatrix()));
        //the switched model gives other values, so the test would notice a recalculation
        FeatureMatrix tmpRecalculated = tmpService.createFeatureCalculationTask(tmpMolecules, false).call();
        Assertions.assertTrue(MatrixFeatureSourceTest.countDifferingCells(tmpTabMatrix, tmpRecalculated) > 0);
    }
    //
    /**
     * Tests that a COUNT column with a negative value does not abort a clustering with LOG1P (set explicitly, it is no
     * longer the default): the column is
     * left untransformed, the run records it, and the clustering has a result.
     *
     * @param aTempDirectory temporary settings directory, provided by JUnit
     * @throws Exception if the clustering fails
     */
    @Test
    void testNegativeCountColumnDoesNotAbortTheClustering(@TempDir Path aTempDirectory) throws Exception {
        FeatureMatrix tmpRandom = ClusteringTestUtil.createRandomMatrix(30, 2, 3L);
        float[][] tmpRows = new float[30][];
        for (int i = 0; i < 30; i++) {
            //a charge-like COUNT column with values -1, 0 and 1, a non-negative COUNT column and a continuous column
            tmpRows[i] = new float[] {(i % 3) - 1.0f, i % 5, tmpRandom.getValue(i, 0)};
        }
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createMatrix(new FeatureType[] {FeatureType.COUNT, FeatureType.COUNT, FeatureType.CONTINUOUS},
                tmpRows);
        ClusteringService tmpService = new ClusteringService(aTempDirectory.toString());
        tmpService.countTransformationProperty().set(CountTransformationOption.LOG1P);
        ClusteringRun tmpRun = tmpService.createClusteringTask(tmpMatrix.getMolecules(), List.of(new MatrixFeatureSource(tmpMatrix)), null).call();
        Assertions.assertEquals(List.of(tmpMatrix.getColumn(0)), tmpRun.getUntransformedColumns());
        Assertions.assertTrue(tmpRun.getResult().getNumberOfClusters() > 0);
        Assertions.assertSame(tmpRun.getUntransformedColumns(), tmpRun.withResult(tmpRun.getResult()).getUntransformedColumns());
    }
    //
    /**
     * Counts the cells of the first matrix whose value differs from the cell of the column with the same name and the
     * row of the same molecule in the second matrix; NaN equals NaN.
     *
     * @param aFirst first matrix
     * @param aSecond second matrix
     * @return number of differing cells
     */
    private static int countDifferingCells(FeatureMatrix aFirst, FeatureMatrix aSecond) {
        int tmpCount = 0;
        for (int j = 0; j < aFirst.getColumnCount(); j++) {
            int tmpSecondColumn = -1;
            for (int k = 0; k < aSecond.getColumnCount(); k++) {
                if (aSecond.getColumn(k).name().equals(aFirst.getColumn(j).name())) {
                    tmpSecondColumn = k;
                }
            }
            Assertions.assertTrue(tmpSecondColumn >= 0, aFirst.getColumn(j).name());
            for (int i = 0; i < aFirst.getRowCount(); i++) {
                float tmpFirstValue = aFirst.getValue(i, j);
                float tmpSecondValue = aSecond.getValue(aSecond.getRowIndex(aFirst.getMolecule(i)), tmpSecondColumn);
                if (!(tmpFirstValue == tmpSecondValue || Float.isNaN(tmpFirstValue) && Float.isNaN(tmpSecondValue))) {
                    tmpCount++;
                }
            }
        }
        return tmpCount;
    }
    //
    /**
     * Loads the molecules of the resource of the golden test (the first 60 molecules of the tutorial data set).
     *
     * @return molecules
     * @throws IOException if the resource cannot be read
     */
    private static List<MoleculeDataModel> loadMolecules() throws IOException {
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>();
        try (InputStream tmpStream = Objects.requireNonNull(MatrixFeatureSourceTest.class.getResourceAsStream("ClusteringGoldenTestMolecules.smi"));
             BufferedReader tmpReader = new BufferedReader(new InputStreamReader(tmpStream, StandardCharsets.UTF_8))) {
            for (String tmpLine : tmpReader.lines().toList()) {
                if (tmpLine.isBlank() || tmpLine.startsWith("#")) {
                    continue;
                }
                String[] tmpParts = tmpLine.split("\t");
                tmpMolecules.add(new MoleculeDataModel(tmpParts[0], tmpParts[1], new HashMap<>()));
            }
        }
        return tmpMolecules;
    }
}
