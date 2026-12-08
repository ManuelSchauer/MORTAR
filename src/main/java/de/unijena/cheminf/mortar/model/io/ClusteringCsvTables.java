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

import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Objects;

/**
 * The two tables of the CSV export of a clustering result for the {@link CsvTableWriter}:
 * <ul>
 *     <li>the cluster table, one row per cluster in the order of the clusters (the largest first): cluster number,
 *     number of molecules, share of the clustered molecules in percent, name and SMILES of the representative;</li>
 *     <li>the molecule table, one row per clustered molecule in the order of the rows of the clustering: name,
 *     SMILES, cluster number and whether the molecule is the representative of its cluster; a molecule that could not
 *     be clustered has an empty cluster cell.</li>
 * </ul>
 * The SMILES is the unique SMILES of the molecule, as in the other CSV exports. The share is written with all digits
 * (see {@link CsvTableWriter#formatNumber(Number)}); the cluster table shows it rounded. The cells are created when the
 * tables are created, so they can be written in a background thread.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ClusteringCsvTables {
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Rows of the cluster table.
     */
    private final List<List<Object>> clusterRows;
    /**
     * Rows of the molecule table.
     */
    private final List<List<Object>> moleculeRows;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, creates the cells of both tables.
     *
     * @param aMoleculeList molecules of the result, the rows of the clustering
     * @param aResult clustering result
     * @throws NullPointerException if a parameter or a molecule is null
     * @throws IllegalArgumentException if the result has another number of rows than molecules are given
     */
    public ClusteringCsvTables(List<MoleculeDataModel> aMoleculeList, ClusteringResult aResult)
            throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        Objects.requireNonNull(aResult, "Given result is null.");
        if (aMoleculeList.size() != aResult.getRowCount()) {
            throw new IllegalArgumentException("The result has " + aResult.getRowCount() + " rows, but " + aMoleculeList.size()
                    + " molecules are given.");
        }
        this.clusterRows = new ArrayList<>(aResult.getNumberOfClusters());
        for (int k = 0; k < aResult.getNumberOfClusters(); k++) {
            MoleculeDataModel tmpRepresentative = Objects.requireNonNull(aMoleculeList.get(aResult.getRepresentativeRow(k)),
                    "A molecule is null.");
            List<Object> tmpRow = new ArrayList<>(5);
            tmpRow.add(ClusteringResult.toClusterNumber(k));
            tmpRow.add(aResult.getClusterSize(k));
            tmpRow.add(CsvTableWriter.formatPercentage(100.0 * aResult.getClusterShare(k)));
            tmpRow.add(tmpRepresentative.getName());
            tmpRow.add(tmpRepresentative.getUniqueSmiles());
            this.clusterRows.add(tmpRow);
        }
        String tmpYes = Message.get("ClusteringCsvTables.representative.yes");
        String tmpNo = Message.get("ClusteringCsvTables.representative.no");
        this.moleculeRows = new ArrayList<>(aMoleculeList.size());
        for (int i = 0; i < aMoleculeList.size(); i++) {
            MoleculeDataModel tmpMolecule = Objects.requireNonNull(aMoleculeList.get(i), "A molecule is null.");
            int tmpLabel = aResult.getLabel(i);
            List<Object> tmpRow = new ArrayList<>(4);
            tmpRow.add(tmpMolecule.getName());
            tmpRow.add(tmpMolecule.getUniqueSmiles());
            //an empty cell for a molecule that could not be clustered
            tmpRow.add(tmpLabel < 0 ? null : ClusteringResult.toClusterNumber(tmpLabel));
            tmpRow.add(tmpLabel >= 0 && aResult.getRepresentativeRow(tmpLabel) == i ? tmpYes : tmpNo);
            this.moleculeRows.add(tmpRow);
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the header of the cluster table.
     *
     * @return header cells
     */
    public List<String> getClusterHeader() {
        return List.of(Message.get("ClusteringCsvTables.header.cluster"), Message.get("ClusteringCsvTables.header.molecules"),
                Message.get("ClusteringCsvTables.header.share"), Message.get("ClusteringCsvTables.header.representativeName"),
                Message.get("ClusteringCsvTables.header.representativeSmiles"));
    }
    //
    /**
     * Returns the rows of the cluster table, one per cluster.
     *
     * @return unmodifiable list of rows (the cells are not copied)
     */
    public List<List<Object>> getClusterRows() {
        return Collections.unmodifiableList(this.clusterRows);
    }
    //
    /**
     * Returns the header of the molecule table.
     *
     * @return header cells
     */
    public List<String> getMoleculeHeader() {
        return List.of(Message.get("ClusteringCsvTables.header.name"), Message.get("ClusteringCsvTables.header.smiles"),
                Message.get("ClusteringCsvTables.header.cluster"), Message.get("ClusteringCsvTables.header.representative"));
    }
    //
    /**
     * Returns the rows of the molecule table, one per molecule of the clustering.
     *
     * @return unmodifiable list of rows (the cells are not copied; a cell of an unclustered molecule is null)
     */
    public List<List<Object>> getMoleculeRows() {
        return Collections.unmodifiableList(this.moleculeRows);
    }
    //</editor-fold>
}
