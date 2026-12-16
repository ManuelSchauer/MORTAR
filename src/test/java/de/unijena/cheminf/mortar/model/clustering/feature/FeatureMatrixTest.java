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
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.descriptor.DescriptorComponentType;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;

/**
 * Tests for {@link FeatureMatrix}, {@link FeatureColumn} and {@link FeatureType}.
 *
 * @author Manuel Schauer
 */
class FeatureMatrixTest {
    /**
     * Creates the given number of molecules.
     *
     * @param aNumber number of molecules
     * @return molecules named m0, m1, ...
     */
    private static List<MoleculeDataModel> createMolecules(int aNumber) {
        MoleculeDataModel[] tmpMolecules = new MoleculeDataModel[aNumber];
        for (int i = 0; i < aNumber; i++) {
            tmpMolecules[i] = new MoleculeDataModel("C".repeat(i + 1), "m" + i, new HashMap<>());
        }
        return List.of(tmpMolecules);
    }
    //
    /**
     * Creates a continuous molecular descriptor column.
     *
     * @param aName column name
     * @return column
     */
    private static FeatureColumn continuous(String aName) {
        return FeatureColumn.of(aName, FeatureType.CONTINUOUS, "Test", "GROUP", FeatureKind.MOLECULAR_DESCRIPTOR);
    }
    //
    /**
     * Tests the mapping of the component types of the engine and the integer types.
     */
    @Test
    void testFeatureType() {
        Assertions.assertEquals(FeatureType.BIT, FeatureType.of(DescriptorComponentType.BINARY));
        Assertions.assertEquals(FeatureType.COUNT, FeatureType.of(DescriptorComponentType.COUNT));
        Assertions.assertEquals(FeatureType.CONTINUOUS, FeatureType.of(DescriptorComponentType.CONTINUOUS));
        Assertions.assertTrue(FeatureType.BIT.isIntegerType());
        Assertions.assertTrue(FeatureType.COUNT.isIntegerType());
        Assertions.assertFalse(FeatureType.CONTINUOUS.isIntegerType());
        Assertions.assertThrows(NullPointerException.class, () -> FeatureType.of(null));
    }
    //
    /**
     * Tests the creation of columns and the checks of their parameters.
     */
    @Test
    void testFeatureColumn() {
        FeatureColumn tmpCount = FeatureColumn.of("nC", FeatureType.COUNT, "Test", "ATOM_COUNT_C", FeatureKind.MOLECULAR_DESCRIPTOR);
        Assertions.assertTrue(tmpCount.isIntegerValued());
        Assertions.assertTrue(tmpCount.isMolecularDescriptor());
        //a COUNT column stays integer-valued
        Assertions.assertSame(tmpCount, tmpCount.withIntegerValued(false));
        FeatureColumn tmpContinuous = FeatureMatrixTest.continuous("MW");
        Assertions.assertFalse(tmpContinuous.isIntegerValued());
        Assertions.assertTrue(tmpContinuous.withIntegerValued(true).isIntegerValued());
        Assertions.assertFalse(FeatureColumn.of("MACCS_1", FeatureType.BIT, "Test", "MACCS", FeatureKind.FINGERPRINT).isMolecularDescriptor());
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> new FeatureColumn("b", FeatureType.BIT, "Test", "G", FeatureKind.FINGERPRINT, false));
        Assertions.assertThrows(NullPointerException.class,
                () -> FeatureColumn.of(null, FeatureType.BIT, "Test", "G", FeatureKind.FINGERPRINT));
        Assertions.assertThrows(NullPointerException.class,
                () -> FeatureColumn.of("b", FeatureType.BIT, null, "G", FeatureKind.FINGERPRINT));
    }
    //
    /**
     * Tests the detection of integer-valued columns: COUNT and BIT columns always, CONTINUOUS columns if they have at
     * least one finite value and all finite values are whole numbers (NaN and infinite values are ignored).
     */
    @Test
    void testIntegerValuedDetection() {
        List<MoleculeDataModel> tmpMolecules = FeatureMatrixTest.createMolecules(3);
        List<FeatureColumn> tmpColumns = List.of(
                FeatureMatrixTest.continuous("whole"),
                FeatureMatrixTest.continuous("decimal"),
                FeatureMatrixTest.continuous("wholeWithNaN"),
                FeatureMatrixTest.continuous("allNaN"),
                FeatureMatrixTest.continuous("wholeWithInfinity"),
                FeatureColumn.of("count", FeatureType.COUNT, "Test", "G", FeatureKind.MOLECULAR_DESCRIPTOR),
                FeatureMatrixTest.continuous("large"),
                FeatureMatrixTest.continuous("negative"));
        float[][] tmpData = {
                {1.0f, 1.0f, Float.NaN, Float.NaN, Float.POSITIVE_INFINITY, Float.NaN, 3.0e9f, -2.0f},
                {2.0f, 1.5f, 3.0f, Float.NaN, 4.0f, 2.0f, 1.0e20f, -0.0f},
                {0.0f, 2.0f, -7.0f, Float.NaN, 5.0f, 0.0f, 16777216.0f, -1.0e-3f}};
        FeatureMatrix tmpMatrix = new FeatureMatrix(tmpMolecules, tmpColumns, tmpData);
        Assertions.assertTrue(tmpMatrix.getColumn(0).isIntegerValued());
        Assertions.assertFalse(tmpMatrix.getColumn(1).isIntegerValued());
        Assertions.assertTrue(tmpMatrix.getColumn(2).isIntegerValued());
        Assertions.assertFalse(tmpMatrix.getColumn(3).isIntegerValued());
        Assertions.assertTrue(tmpMatrix.getColumn(4).isIntegerValued());
        //a COUNT column is integer-valued even if it contains NaN
        Assertions.assertTrue(tmpMatrix.getColumn(5).isIntegerValued());
        Assertions.assertTrue(tmpMatrix.getColumn(6).isIntegerValued());
        Assertions.assertFalse(tmpMatrix.getColumn(7).isIntegerValued());
        //a flag given for a column is replaced by the one of the values
        FeatureMatrix tmpWrongFlag = new FeatureMatrix(tmpMolecules,
                List.of(FeatureMatrixTest.continuous("decimal").withIntegerValued(true)), new float[][] {{0.5f}, {1.0f}, {2.0f}});
        Assertions.assertFalse(tmpWrongFlag.getColumn(0).isIntegerValued());
        //selecting the rows with whole numbers makes the column integer-valued, new values are checked again
        Assertions.assertTrue(tmpWrongFlag.selectRows(new int[] {1, 2}).getColumn(0).isIntegerValued());
        Assertions.assertTrue(tmpWrongFlag.withData(new float[][] {{1.0f}, {1.0f}, {2.0f}}).getColumn(0).isIntegerValued());
    }
    //
    /**
     * Tests the access to rows, columns, values and molecules, the row lookup and the immutability.
     */
    @Test
    void testAccessAndImmutability() {
        List<MoleculeDataModel> tmpMolecules = FeatureMatrixTest.createMolecules(3);
        float[][] tmpData = {{1.0f, 0.5f}, {2.0f, 1.5f}, {3.0f, Float.NaN}};
        FeatureMatrix tmpMatrix = new FeatureMatrix(tmpMolecules, List.of(FeatureMatrixTest.continuous("a"),
                FeatureColumn.of("b", FeatureType.BIT, "Other", "FP", FeatureKind.FINGERPRINT)), tmpData);
        Assertions.assertEquals(3, tmpMatrix.getRowCount());
        Assertions.assertEquals(2, tmpMatrix.getColumnCount());
        Assertions.assertSame(tmpMolecules.get(1), tmpMatrix.getMolecule(1));
        Assertions.assertEquals(1, tmpMatrix.getRowIndex(tmpMolecules.get(1)));
        Assertions.assertEquals(-1, tmpMatrix.getRowIndex(new MoleculeDataModel("C", "m0", new HashMap<>())));
        Assertions.assertTrue(Float.isNaN(tmpMatrix.getValue(2, 1)));
        Assertions.assertArrayEquals(new float[] {1.0f, 2.0f, 3.0f}, tmpMatrix.getColumnValues(0));
        Assertions.assertArrayEquals(new float[] {2.0f, 1.5f}, tmpMatrix.getRowValues(1));
        Assertions.assertArrayEquals(new int[] {1}, tmpMatrix.getColumnIndices(FeatureKind.FINGERPRINT));
        Assertions.assertArrayEquals(new int[] {0}, tmpMatrix.getColumnIndices(FeatureKind.MOLECULAR_DESCRIPTOR));
        Assertions.assertEquals(0, tmpMatrix.getColumnIndices(FeatureKind.FRAGMENT).length);
        //the given data and returned arrays are copies
        tmpData[0][0] = 99.0f;
        tmpMatrix.getRowValues(0)[0] = 99.0f;
        tmpMatrix.getDataCopy()[0][0] = 99.0f;
        Assertions.assertEquals(1.0f, tmpMatrix.getValue(0, 0));
        Assertions.assertThrows(UnsupportedOperationException.class, () -> tmpMatrix.getMolecules().clear());
        Assertions.assertThrows(UnsupportedOperationException.class, () -> tmpMatrix.getColumns().clear());
        Assertions.assertThrows(IndexOutOfBoundsException.class, () -> tmpMatrix.getValue(0, 2));
        //a molecule that occurs twice is found in its first row
        FeatureMatrix tmpTwice = tmpMatrix.selectRows(new int[] {2, 0, 2});
        Assertions.assertEquals(0, tmpTwice.getRowIndex(tmpMolecules.get(2)));
        Assertions.assertEquals(1, tmpTwice.getRowIndex(tmpMolecules.get(0)));
        Assertions.assertEquals(-1, tmpTwice.getRowIndex(tmpMolecules.get(1)));
    }
    //
    /**
     * Tests the checks of the constructor.
     */
    @Test
    void testConstructorChecks() {
        List<MoleculeDataModel> tmpMolecules = FeatureMatrixTest.createMolecules(2);
        List<FeatureColumn> tmpColumns = List.of(FeatureMatrixTest.continuous("a"));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new FeatureMatrix(tmpMolecules, tmpColumns, new float[][] {{1.0f}}));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new FeatureMatrix(tmpMolecules, tmpColumns, new float[][] {{1.0f}, {1.0f, 2.0f}}));
        Assertions.assertThrows(NullPointerException.class, () -> new FeatureMatrix(tmpMolecules, tmpColumns, new float[][] {{1.0f}, null}));
        Assertions.assertThrows(NullPointerException.class, () -> new FeatureMatrix(null, tmpColumns, new float[][] {{1.0f}, {1.0f}}));
        FeatureMatrix tmpEmpty = FeatureMatrix.empty(tmpMolecules);
        Assertions.assertEquals(2, tmpEmpty.getRowCount());
        Assertions.assertEquals(0, tmpEmpty.getColumnCount());
    }
    //
    /**
     * Tests the column-wise composition and the selection of columns and rows.
     */
    @Test
    void testConcatenateAndSelect() {
        List<MoleculeDataModel> tmpMolecules = FeatureMatrixTest.createMolecules(2);
        FeatureMatrix tmpFirst = new FeatureMatrix(tmpMolecules, List.of(FeatureMatrixTest.continuous("a")), new float[][] {{1.0f}, {2.0f}});
        FeatureMatrix tmpSecond = new FeatureMatrix(tmpMolecules,
                List.of(FeatureColumn.of("f1", FeatureType.COUNT, "Fragments", "Frag", FeatureKind.FRAGMENT), FeatureMatrixTest.continuous("c")),
                new float[][] {{3.0f, 0.25f}, {4.0f, 0.5f}});
        FeatureMatrix tmpCombined = FeatureMatrix.concatenate(tmpFirst, FeatureMatrix.empty(tmpMolecules), tmpSecond);
        Assertions.assertEquals(3, tmpCombined.getColumnCount());
        Assertions.assertEquals(List.of("a", "f1", "c"), tmpCombined.getColumns().stream().map(FeatureColumn::name).toList());
        Assertions.assertEquals("Fragments", tmpCombined.getColumn(1).sourceId());
        Assertions.assertArrayEquals(new float[] {2.0f, 4.0f, 0.5f}, tmpCombined.getRowValues(1));
        Assertions.assertTrue(tmpCombined.getColumn(0).isIntegerValued());
        Assertions.assertSame(tmpFirst, FeatureMatrix.concatenate(tmpFirst));
        //other molecules, even with the same names and SMILES, are other rows
        Assertions.assertThrows(IllegalArgumentException.class, () -> FeatureMatrix.concatenate(tmpFirst,
                FeatureMatrix.empty(FeatureMatrixTest.createMolecules(2))));
        Assertions.assertThrows(IllegalArgumentException.class, FeatureMatrix::concatenate);
        FeatureMatrix tmpSelected = tmpCombined.selectColumns(new int[] {2, 0});
        Assertions.assertEquals(List.of("c", "a"), tmpSelected.getColumns().stream().map(FeatureColumn::name).toList());
        Assertions.assertArrayEquals(new float[] {0.25f, 1.0f}, tmpSelected.getRowValues(0));
        FeatureMatrix tmpRows = tmpCombined.selectRows(new int[] {1});
        Assertions.assertSame(tmpMolecules.get(1), tmpRows.getMolecule(0));
        Assertions.assertArrayEquals(new float[] {2.0f, 4.0f, 0.5f}, tmpRows.getRowValues(0));
    }
    //
    /**
     * Tests that the row lookup by molecule is safe for concurrent use: many threads that look up rows of a new matrix
     * at the same time (the lookup map is created on first use and published safely) all get the right rows.
     *
     * @throws Exception if a thread fails
     */
    @Test
    void testRowIndexIsThreadSafe() throws Exception {
        for (int tmpRepetition = 0; tmpRepetition < 20; tmpRepetition++) {
            FeatureMatrix tmpMatrix = ClusteringTestUtil.createRandomMatrix(2000, 1, tmpRepetition);
            ExecutorService tmpExecutor = Executors.newFixedThreadPool(8);
            try {
                CountDownLatch tmpStart = new CountDownLatch(1);
                List<Future<Boolean>> tmpFutures = new ArrayList<>();
                for (int t = 0; t < 8; t++) {
                    final int tmpOffset = t;
                    tmpFutures.add(tmpExecutor.submit(() -> {
                        tmpStart.await();
                        for (int i = tmpOffset; i < tmpMatrix.getRowCount(); i += 7) {
                            if (tmpMatrix.getRowIndex(tmpMatrix.getMolecule(i)) != i) {
                                return false;
                            }
                        }
                        return true;
                    }));
                }
                tmpStart.countDown();
                for (Future<Boolean> tmpFuture : tmpFutures) {
                    Assertions.assertTrue(tmpFuture.get(30, TimeUnit.SECONDS));
                }
            } finally {
                tmpExecutor.shutdownNow();
            }
        }
    }
}
