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

package de.unijena.cheminf.mortar.gui.util;

import de.unijena.cheminf.mortar.model.clustering.feature.FeatureColumn;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureKind;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureType;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;

/**
 * Tests of {@link FeatureTableUtil}: cell values, cell texts, column width rule and global sorting.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class FeatureTableUtilTest {
    /**
     * Values of integer-valued columns become Integer cells, other values Double cells with the decimal value of the
     * float, NaN becomes null.
     */
    @Test
    public void toCellValueTest() {
        Assertions.assertEquals(Integer.valueOf(12), FeatureTableUtil.toCellValue(12.0f, true));
        Assertions.assertEquals(Integer.valueOf(-3), FeatureTableUtil.toCellValue(-3.0f, true));
        Assertions.assertEquals(Integer.valueOf(0), FeatureTableUtil.toCellValue(-0.0f, true));
        Assertions.assertEquals(Double.valueOf(12.0), FeatureTableUtil.toCellValue(12.0f, false));
        Assertions.assertEquals(Double.valueOf(0.1), FeatureTableUtil.toCellValue(0.1f, false));
        Assertions.assertEquals(Double.valueOf(300.123), FeatureTableUtil.toCellValue(300.123f, false));
        Assertions.assertNull(FeatureTableUtil.toCellValue(Float.NaN, true));
        Assertions.assertNull(FeatureTableUtil.toCellValue(Float.NaN, false));
        //out of the int range or not whole: a Double cell, also in an integer-valued column
        Assertions.assertInstanceOf(Double.class, FeatureTableUtil.toCellValue(1.0e12f, true));
        Assertions.assertInstanceOf(Double.class, FeatureTableUtil.toCellValue(Float.POSITIVE_INFINITY, true));
    }
    //
    /**
     * Integers without decimal places, other numbers with three decimal places and a decimal point, null as empty text.
     */
    @Test
    public void formatCellValueTest() {
        Assertions.assertEquals("12", FeatureTableUtil.formatCellValue(12));
        Assertions.assertEquals("-7", FeatureTableUtil.formatCellValue(-7));
        Assertions.assertEquals("", FeatureTableUtil.formatCellValue(null));
        Assertions.assertEquals("12.000", FeatureTableUtil.formatCellValue(12.0));
        Assertions.assertEquals("0.100", FeatureTableUtil.formatCellValue(0.1));
        Assertions.assertEquals("300.123", FeatureTableUtil.formatCellValue(300.123));
        Assertions.assertEquals("1.235", FeatureTableUtil.formatCellValue(1.23456));
        Assertions.assertEquals("-2.500", FeatureTableUtil.formatCellValue(-2.5));
        Assertions.assertEquals("0.000", FeatureTableUtil.formatCellValue(-0.0001));
        Assertions.assertEquals("", FeatureTableUtil.formatCellValue(Double.NaN));
        //integer cells of the table never contain a decimal point
        for (int tmpValue : new int[] {0, 1, -1, 42, 123456}) {
            Assertions.assertFalse(FeatureTableUtil.formatCellValue(FeatureTableUtil.toCellValue(tmpValue, true)).contains("."));
        }
    }
    //
    /**
     * The column width is the available width divided by the number of columns, but at least the minimum width.
     */
    @Test
    public void computeColumnWidthTest() {
        Assertions.assertEquals(140.0, FeatureTableUtil.computeColumnWidth(700.0, 5, 100.0), 1.0e-9);
        //rounded down to whole pixels, so that the snapped cells never exceed the available width
        Assertions.assertEquals(145.0, FeatureTableUtil.computeColumnWidth(1019.5, 7, 100.0), 1.0e-9);
        Assertions.assertTrue(7 * FeatureTableUtil.computeColumnWidth(1019.5, 7, 100.0) <= 1019.5);
        Assertions.assertEquals(100.0, FeatureTableUtil.computeColumnWidth(700.0, 10, 100.0), 1.0e-9);
        Assertions.assertEquals(100.0, FeatureTableUtil.computeColumnWidth(1000.0, 10, 100.0), 1.0e-9);
        Assertions.assertEquals(100.0, FeatureTableUtil.computeColumnWidth(0.0, 3, 100.0), 1.0e-9);
        Assertions.assertEquals(100.0, FeatureTableUtil.computeColumnWidth(500.0, 0, 100.0), 1.0e-9);
    }
    //
    /**
     * Sorting by a column orders numerically, missing values first in ascending and last in descending order, and is
     * stable.
     */
    @Test
    public void sortByFeatureColumnTest() {
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>();
        for (int i = 0; i < 6; i++) {
            tmpMolecules.add(new MoleculeDataModel("C".repeat(i + 1), "m" + i, new HashMap<>()));
        }
        //column 0 continuous with NaN and ties, column 1 count
        float[][] tmpData = {
                {2.5f, 3f}, {Float.NaN, 10f}, {-1.0f, 2f}, {2.5f, 1f}, {10.0f, 2f}, {Float.NaN, 0f}};
        FeatureMatrix tmpMatrix = new FeatureMatrix(tmpMolecules, List.of(
                FeatureColumn.of("x", FeatureType.CONTINUOUS, "test", "X", FeatureKind.MOLECULAR_DESCRIPTOR),
                FeatureColumn.of("n", FeatureType.COUNT, "test", "N", FeatureKind.MOLECULAR_DESCRIPTOR)), tmpData);
        List<MoleculeDataModel> tmpList = new ArrayList<>(tmpMolecules);
        FeatureTableUtil.sortByFeatureColumn(tmpList, tmpMatrix, 0, true);
        Assertions.assertEquals(List.of("m1", "m5", "m2", "m0", "m3", "m4"), tmpList.stream().map(MoleculeDataModel::getName).toList());
        FeatureTableUtil.sortByFeatureColumn(tmpList, tmpMatrix, 0, false);
        //descending: ties keep their current order (m0 before m3), missing values last
        Assertions.assertEquals(List.of("m4", "m0", "m3", "m2", "m1", "m5"), tmpList.stream().map(MoleculeDataModel::getName).toList());
        FeatureTableUtil.sortByFeatureColumn(tmpList, tmpMatrix, 1, true);
        Assertions.assertEquals(List.of("m5", "m3", "m4", "m2", "m0", "m1"), tmpList.stream().map(MoleculeDataModel::getName).toList());
        //the comparator of the page agrees with the global order
        List<Number> tmpCellValues = new ArrayList<>();
        for (MoleculeDataModel tmpMolecule : tmpList) {
            tmpCellValues.add(FeatureTableUtil.toCellValue(tmpMatrix.getValue(tmpMatrix.getRowIndex(tmpMolecule), 1), true));
        }
        List<Number> tmpSortedCellValues = new ArrayList<>(tmpCellValues);
        tmpSortedCellValues.sort(FeatureTableUtil.CELL_VALUE_COMPARATOR);
        Assertions.assertEquals(tmpSortedCellValues, tmpCellValues);
        MoleculeDataModel tmpForeignMolecule = new MoleculeDataModel("O", "foreign", new HashMap<>());
        List<MoleculeDataModel> tmpListWithForeignMolecule = new ArrayList<>(List.of(tmpForeignMolecule));
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> FeatureTableUtil.sortByFeatureColumn(tmpListWithForeignMolecule, tmpMatrix, 0, true));
    }
}
