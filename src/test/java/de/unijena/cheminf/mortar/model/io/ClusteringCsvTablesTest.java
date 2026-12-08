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

import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.clustering.ClusteringTestUtil;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.io.StringWriter;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;

/**
 * Tests of {@link ClusteringCsvTables}: the cluster table and the molecule table of a clustering result, also written by
 * the {@link CsvTableWriter} and read back.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringCsvTablesTest {
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    public ClusteringCsvTablesTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Creates a result of six rows: cluster 1 with the rows 0, 2 and 5 (representative 2), cluster 2 with the rows 1 and
     * 4 (representative 4), row 3 not clustered.
     *
     * @return result
     */
    private static ClusteringResult createResult() {
        return ClusteringResult.create(new int[] {1, 0, 1, -1, 0, 1}, 2, new int[] {4, 2}, 0.1, "Test", 3, true, false, false);
    }
    //
    /**
     * The cluster table has one row per cluster with number, size, share in percent and the representative; the molecule
     * table one row per molecule with its cluster, an empty cell for a molecule that could not be clustered.
     */
    @Test
    public void tablesTest() {
        List<MoleculeDataModel> tmpMolecules = ClusteringTestUtil.createMolecules(6);
        ClusteringCsvTables tmpTables = new ClusteringCsvTables(tmpMolecules, ClusteringCsvTablesTest.createResult());
        Assertions.assertEquals(List.of("Cluster", "Molecules", "Share (%)", "Representative name", "Representative SMILES"),
                tmpTables.getClusterHeader());
        Assertions.assertEquals(List.of(List.of(1, 3, "60.00", "m2", "C"), List.of(2, 2, "40.00", "m4", "C")), tmpTables.getClusterRows());
        Assertions.assertEquals(List.of("Name", "SMILES", "Cluster", "Representative"), tmpTables.getMoleculeHeader());
        List<List<Object>> tmpRows = tmpTables.getMoleculeRows();
        Assertions.assertEquals(6, tmpRows.size());
        Assertions.assertEquals(Arrays.asList("m0", "C", 1, "no"), tmpRows.get(0));
        Assertions.assertEquals(Arrays.asList("m1", "C", 2, "no"), tmpRows.get(1));
        Assertions.assertEquals(Arrays.asList("m2", "C", 1, "yes"), tmpRows.get(2));
        Assertions.assertEquals(Arrays.asList("m3", "C", null, "no"), tmpRows.get(3));
        Assertions.assertEquals(Arrays.asList("m4", "C", 2, "yes"), tmpRows.get(4));
        Assertions.assertEquals(Arrays.asList("m5", "C", 1, "no"), tmpRows.get(5));
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> new ClusteringCsvTables(ClusteringTestUtil.createMolecules(5), ClusteringCsvTablesTest.createResult()));
    }
    //
    /**
     * Both tables written with the CSV table writer and read back give the values of the result; the shares sum to 100.
     *
     * @throws Exception if writing fails
     */
    @Test
    public void writeAndReadBackTest() throws Exception {
        List<MoleculeDataModel> tmpMolecules = ClusteringTestUtil.createMolecules(6);
        ClusteringResult tmpResult = ClusteringCsvTablesTest.createResult();
        ClusteringCsvTables tmpTables = new ClusteringCsvTables(tmpMolecules, tmpResult);
        CsvTableWriter tmpWriter = new CsvTableWriter(';');
        StringWriter tmpClusterWriter = new StringWriter();
        tmpWriter.write(tmpClusterWriter, tmpTables.getClusterHeader(), tmpTables.getClusterRows());
        List<String> tmpClusterLines = tmpClusterWriter.toString().lines().toList();
        Assertions.assertEquals(3, tmpClusterLines.size());
        Assertions.assertEquals("Cluster;Molecules;Share (%);Representative name;Representative SMILES", tmpClusterLines.get(0));
        Assertions.assertEquals("1;3;60.00;m2;C", tmpClusterLines.get(1));
        Assertions.assertEquals("2;2;40.00;m4;C", tmpClusterLines.get(2));
        double tmpSum = 0.0;
        for (int k = 1; k < tmpClusterLines.size(); k++) {
            String[] tmpCells = tmpClusterLines.get(k).split(";", -1);
            Assertions.assertEquals(k, Integer.parseInt(tmpCells[0]));
            Assertions.assertEquals(tmpResult.getClusterSize(k - 1), Integer.parseInt(tmpCells[1]));
            tmpSum += Double.parseDouble(tmpCells[2]);
        }
        Assertions.assertEquals(100.0, tmpSum, 1.0e-9);
        StringWriter tmpMoleculeWriter = new StringWriter();
        tmpWriter.write(tmpMoleculeWriter, tmpTables.getMoleculeHeader(), tmpTables.getMoleculeRows());
        List<String> tmpMoleculeLines = tmpMoleculeWriter.toString().lines().toList();
        Assertions.assertEquals(7, tmpMoleculeLines.size());
        Assertions.assertEquals("m3;C;;no", tmpMoleculeLines.get(4));
        for (int i = 0; i < tmpMolecules.size(); i++) {
            String[] tmpCells = tmpMoleculeLines.get(i + 1).split(";", -1);
            int tmpLabel = tmpResult.getLabel(i);
            Assertions.assertEquals(tmpLabel < 0 ? "" : Integer.toString(tmpLabel + 1), tmpCells[2]);
            Assertions.assertEquals(tmpLabel >= 0 && tmpResult.getRepresentativeRow(tmpLabel) == i ? "yes" : "no", tmpCells[3]);
        }
    }
}
