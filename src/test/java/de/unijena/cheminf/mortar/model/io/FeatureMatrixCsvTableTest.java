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

package de.unijena.cheminf.mortar.model.io;

import de.unijena.cheminf.mortar.model.clustering.feature.FeatureColumn;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureKind;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureType;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.io.IOException;
import java.io.StringWriter;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;

/**
 * Tests of {@link FeatureMatrixCsvTable}: header, row order, integer and decimal values, missing values and the
 * fingerprint bits, written with the {@link CsvTableWriter}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
class FeatureMatrixCsvTableTest {
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    FeatureMatrixCsvTableTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Writes a small matrix with a continuous, an integer-valued continuous, a count and two fingerprint bit columns in
     * a given row order and compares the CSV text line by line.
     *
     * @throws IOException if writing fails (not expected)
     */
    @Test
    void csvContentTest() throws IOException {
        MoleculeDataModel tmpEthane = new MoleculeDataModel("CC", "ethane", new HashMap<>());
        MoleculeDataModel tmpMethanol = new MoleculeDataModel("CO", "methanol;alcohol", new HashMap<>());
        MoleculeDataModel tmpBenzene = new MoleculeDataModel("c1ccccc1", "benzene", new HashMap<>());
        List<FeatureColumn> tmpColumns = List.of(
                FeatureColumn.of("MW", FeatureType.CONTINUOUS, "Descriptors", "MOLECULAR_WEIGHT", FeatureKind.MOLECULAR_DESCRIPTOR),
                FeatureColumn.of("nRing", FeatureType.CONTINUOUS, "Descriptors", "RING_COUNT", FeatureKind.MOLECULAR_DESCRIPTOR),
                FeatureColumn.of("nC", FeatureType.COUNT, "Descriptors", "ATOM_COUNT_C", FeatureKind.MOLECULAR_DESCRIPTOR),
                FeatureColumn.of("MACCS_1", FeatureType.BIT, "Descriptors", "MACCS_FINGERPRINTER", FeatureKind.FINGERPRINT),
                FeatureColumn.of("MACCS_2", FeatureType.BIT, "Descriptors", "MACCS_FINGERPRINTER", FeatureKind.FINGERPRINT));
        float[][] tmpData = {
                {30.07f, 0f, 2f, 0f, 1f},
                {32.042f, 0f, 1f, 1f, 0f},
                {78.114f, 1f, Float.NaN, 0f, 0f}};
        FeatureMatrix tmpMatrix = new FeatureMatrix(List.of(tmpEthane, tmpMethanol, tmpBenzene), tmpColumns, tmpData);
        //the continuous ring count column has only whole values, so it is integer-valued
        Assertions.assertTrue(tmpMatrix.getColumn(1).isIntegerValued());
        //table order differs from the matrix order, e.g. after sorting the table
        FeatureMatrixCsvTable tmpTable = new FeatureMatrixCsvTable(tmpMatrix, new ArrayList<>(List.of(tmpBenzene, tmpEthane, tmpMethanol)));
        Assertions.assertEquals(3, tmpTable.getRowCount());
        Assertions.assertEquals(List.of("Name", "SMILES", "MW", "nRing", "nC", "MACCS_1", "MACCS_2"), tmpTable.getHeader());
        StringWriter tmpWriter = new StringWriter();
        new CsvTableWriter(';').write(tmpWriter, tmpTable.getHeader(), tmpTable.getRows());
        String[] tmpLines = tmpWriter.toString().split(System.lineSeparator());
        Assertions.assertArrayEquals(new String[] {
                "Name;SMILES;MW;nRing;nC;MACCS_1;MACCS_2",
                "benzene;c1ccccc1;78.114;1;;0;0",
                "ethane;CC;30.07;0;2;0;1",
                "methanol_alcohol;CO;32.042;0;1;1;0"}, tmpLines);
        //the rows can be iterated again
        int tmpCount = 0;
        for (List<Object> tmpRow : tmpTable.getRows()) {
            Assertions.assertEquals(7, tmpRow.size());
            tmpCount++;
        }
        Assertions.assertEquals(3, tmpCount);
        //integer-valued columns give Integer cells, missing values null
        List<Object> tmpBenzeneRow = tmpTable.getRows().iterator().next();
        Assertions.assertEquals(Integer.valueOf(1), tmpBenzeneRow.get(3));
        Assertions.assertNull(tmpBenzeneRow.get(4));
        Assertions.assertEquals(Float.valueOf(78.114f), tmpBenzeneRow.get(2));
    }
    //
    /**
     * A molecule that is not a row of the matrix is rejected.
     */
    @Test
    void foreignMoleculeTest() {
        MoleculeDataModel tmpEthane = new MoleculeDataModel("CC", "ethane", new HashMap<>());
        FeatureMatrix tmpMatrix = new FeatureMatrix(List.of(tmpEthane), List.of(
                FeatureColumn.of("MW", FeatureType.CONTINUOUS, "Descriptors", "MOLECULAR_WEIGHT", FeatureKind.MOLECULAR_DESCRIPTOR)),
                new float[][] {{30.07f}});
        MoleculeDataModel tmpForeign = new MoleculeDataModel("O", "water", new HashMap<>());
        Assertions.assertThrows(IllegalArgumentException.class, () -> new FeatureMatrixCsvTable(tmpMatrix, List.of(tmpForeign)));
    }
}
