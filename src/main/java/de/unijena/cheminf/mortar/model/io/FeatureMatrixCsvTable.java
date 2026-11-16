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
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureColumn;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import java.util.ArrayList;
import java.util.Iterator;
import java.util.List;
import java.util.NoSuchElementException;
import java.util.Objects;

/**
 * Table of the values of a {@link FeatureMatrix} for the CSV export with the {@link CsvTableWriter}, e.g. of the
 * descriptor table: one row per molecule with its name, its SMILES (the unique SMILES of the molecule, as in the other
 * CSV exports) and all columns of the matrix (molecular descriptors and fingerprint bits), in the order of the matrix.
 * Values of integer-valued columns are written as integers, other values with the shortest decimal representation of
 * the float, missing values (NaN) as empty cells, see {@link CsvTableWriter#formatNumber(Number)}.
 * <p>
 * The rows are created lazily while the table is written, so that a large matrix is not held twice in memory; the
 * matrix is immutable and the order of the molecules is copied, so the table can be written in a background thread.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class FeatureMatrixCsvTable {
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Matrix with the values.
     */
    private final FeatureMatrix featureMatrix;
    /**
     * Molecules in the order of the rows of the table.
     */
    private final List<MoleculeDataModel> moleculeList;
    /**
     * Row index in the matrix of every molecule of the molecule list.
     */
    private final int[] rowIndices;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor.
     *
     * @param aFeatureMatrix matrix with the values
     * @param aMoleculeList molecules in the order of the rows of the table, e.g. the current order of a sorted table;
     *                      copied; every molecule must be a row of the matrix
     * @throws NullPointerException if a parameter or a molecule is null
     * @throws IllegalArgumentException if a molecule is not a row of the matrix
     */
    public FeatureMatrixCsvTable(FeatureMatrix aFeatureMatrix, List<MoleculeDataModel> aMoleculeList)
            throws NullPointerException, IllegalArgumentException {
        this.featureMatrix = Objects.requireNonNull(aFeatureMatrix, "Given feature matrix is null.");
        this.moleculeList = List.copyOf(Objects.requireNonNull(aMoleculeList, "Given molecule list is null."));
        this.rowIndices = new int[this.moleculeList.size()];
        for (int i = 0; i < this.rowIndices.length; i++) {
            this.rowIndices[i] = aFeatureMatrix.getRowIndex(this.moleculeList.get(i));
            if (this.rowIndices[i] < 0) {
                throw new IllegalArgumentException("Molecule " + this.moleculeList.get(i).getName() + " is not a row of the given matrix.");
            }
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the header row: the name and SMILES headers followed by the names of all columns of the matrix.
     *
     * @return header cells
     */
    public List<String> getHeader() {
        List<String> tmpHeader = new ArrayList<>(this.featureMatrix.getColumnCount() + 2);
        tmpHeader.add(Message.get("FeatureMatrixCsvTable.nameHeader"));
        tmpHeader.add(Message.get("FeatureMatrixCsvTable.smilesHeader"));
        for (FeatureColumn tmpColumn : this.featureMatrix.getColumns()) {
            tmpHeader.add(tmpColumn.name());
        }
        return tmpHeader;
    }
    //
    /**
     * Returns the rows of the table; every iteration creates the rows anew.
     *
     * @return rows, one per molecule
     */
    public Iterable<List<Object>> getRows() {
        return () -> new Iterator<>() {
            /**
             * Index of the next row.
             */
            private int nextIndex = 0;
            //
            @Override
            public boolean hasNext() {
                return this.nextIndex < FeatureMatrixCsvTable.this.rowIndices.length;
            }
            //
            @Override
            public List<Object> next() {
                if (!this.hasNext()) {
                    throw new NoSuchElementException("No further row.");
                }
                int tmpIndex = this.nextIndex++;
                return FeatureMatrixCsvTable.this.createRow(tmpIndex);
            }
        };
    }
    //
    /**
     * Returns the number of rows (molecules) of the table.
     *
     * @return number of rows
     */
    public int getRowCount() {
        return this.rowIndices.length;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Creates the row of the molecule at the given position of the molecule list.
     *
     * @param anIndex position in the molecule list
     * @return cells of the row
     */
    private List<Object> createRow(int anIndex) {
        MoleculeDataModel tmpMolecule = this.moleculeList.get(anIndex);
        int tmpRowIndex = this.rowIndices[anIndex];
        int tmpColumnCount = this.featureMatrix.getColumnCount();
        List<Object> tmpRow = new ArrayList<>(tmpColumnCount + 2);
        tmpRow.add(tmpMolecule.getName());
        tmpRow.add(tmpMolecule.getUniqueSmiles());
        for (int j = 0; j < tmpColumnCount; j++) {
            float tmpValue = this.featureMatrix.getValue(tmpRowIndex, j);
            if (Float.isNaN(tmpValue)) {
                tmpRow.add(null);
            } else if (this.featureMatrix.getColumn(j).isIntegerValued()
                    && tmpValue >= Integer.MIN_VALUE && tmpValue <= Integer.MAX_VALUE && tmpValue == Math.rint(tmpValue)) {
                tmpRow.add((int) tmpValue);
            } else {
                tmpRow.add(tmpValue);
            }
        }
        return tmpRow;
    }
    //</editor-fold>
}
