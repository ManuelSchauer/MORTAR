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

import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;

/**
 * Immutable matrix of feature values: one row per molecule, one column per feature. The rows correspond to a list of
 * {@link MoleculeDataModel} instances, which is kept together with a lookup from a molecule to its row (by identity,
 * the data models do not override equals). The columns are described by {@link FeatureColumn} instances (name, type,
 * source, group, kind and whether the column is integer-valued). The values are floats; a value that could not be
 * calculated is NaN.
 * <p>
 * Matrices of several feature sources for the same molecules are composed column-wise with
 * {@link #concatenate(FeatureMatrix...)}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class FeatureMatrix {
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Molecules of the rows, unmodifiable.
     */
    private final List<MoleculeDataModel> moleculeList;
    /**
     * Columns, unmodifiable; their integer flags correspond to the values.
     */
    private final List<FeatureColumn> columnList;
    /**
     * Values, one array per row; owned by this matrix and never handed out.
     */
    private final float[][] data;
    /**
     * Map of a molecule to its (first) row index, by identity; created on first use.
     */
    private volatile Map<MoleculeDataModel, Integer> rowIndexOfMoleculeMap;
    //</editor-fold>
    //
    //<editor-fold desc="Constructors" defaultstate="collapsed">
    /**
     * Constructor. The molecule list, the column list and the values are copied. The integer flag of every column is
     * determined from the values: a column of type BIT or COUNT is always integer-valued, a CONTINUOUS column is
     * integer-valued if it has at least one finite value and all its finite values are whole numbers.
     *
     * @param aMoleculeList molecules of the rows; a molecule may occur more than once, the row lookup then gives its
     *                      first row
     * @param aColumnList columns
     * @param aData values, one array of the length of the column list per molecule
     * @throws NullPointerException if a parameter, a molecule, a column or a row is null
     * @throws IllegalArgumentException if the number of rows does not match the number of molecules or a row does not
     *                                  have one value per column
     */
    public FeatureMatrix(List<MoleculeDataModel> aMoleculeList, List<FeatureColumn> aColumnList, float[][] aData)
            throws NullPointerException, IllegalArgumentException {
        this(aMoleculeList, aColumnList, FeatureMatrix.copy(aData), true);
    }
    //
    /**
     * Constructor that takes over the given data array without copying it; used internally for matrices that are
     * derived from other matrices.
     *
     * @param aMoleculeList molecules of the rows
     * @param aColumnList columns
     * @param aData values, taken over without copying
     * @param anIsIntegerCheckNeeded true if the integer flags of the columns have to be determined from the values
     * @throws NullPointerException if a parameter, a molecule, a column or a row is null
     * @throws IllegalArgumentException if the dimensions do not match
     */
    private FeatureMatrix(List<MoleculeDataModel> aMoleculeList, List<FeatureColumn> aColumnList, float[][] aData,
                          boolean anIsIntegerCheckNeeded) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        Objects.requireNonNull(aColumnList, "Given column list is null.");
        Objects.requireNonNull(aData, "Given data matrix is null.");
        if (aData.length != aMoleculeList.size()) {
            throw new IllegalArgumentException("The number of rows (" + aData.length
                    + ") does not match the number of molecules (" + aMoleculeList.size() + ").");
        }
        int tmpColumnCount = aColumnList.size();
        for (float[] tmpRow : aData) {
            Objects.requireNonNull(tmpRow, "A row of the given data matrix is null.");
            if (tmpRow.length != tmpColumnCount) {
                throw new IllegalArgumentException("A row has " + tmpRow.length + " values, but there are "
                        + tmpColumnCount + " columns.");
            }
        }
        //List.copyOf() rejects null elements
        this.moleculeList = List.copyOf(aMoleculeList);
        this.data = aData;
        if (anIsIntegerCheckNeeded) {
            List<FeatureColumn> tmpColumns = new ArrayList<>(tmpColumnCount);
            for (int j = 0; j < tmpColumnCount; j++) {
                FeatureColumn tmpColumn = Objects.requireNonNull(aColumnList.get(j), "A given column is null.");
                tmpColumns.add(tmpColumn.withIntegerValued(tmpColumn.type().isIntegerType() || this.hasOnlyWholeFiniteValues(j)));
            }
            this.columnList = Collections.unmodifiableList(tmpColumns);
        } else {
            this.columnList = List.copyOf(aColumnList);
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the number of rows, i.e. of molecules.
     *
     * @return number of rows
     */
    public int getRowCount() {
        return this.data.length;
    }
    //
    /**
     * Returns the number of columns, i.e. of features.
     *
     * @return number of columns
     */
    public int getColumnCount() {
        return this.columnList.size();
    }
    //
    /**
     * Returns the molecules of the rows in row order.
     *
     * @return unmodifiable list of molecules
     */
    public List<MoleculeDataModel> getMolecules() {
        return this.moleculeList;
    }
    //
    /**
     * Returns the molecule of the given row.
     *
     * @param aRowIndex row index
     * @return molecule
     * @throws IndexOutOfBoundsException if the index is out of range
     */
    public MoleculeDataModel getMolecule(int aRowIndex) throws IndexOutOfBoundsException {
        return this.moleculeList.get(aRowIndex);
    }
    //
    /**
     * Returns the row of the given molecule, looked up by identity; if the molecule occurs more than once, its first
     * row is returned. Safe for concurrent use, e.g. by a background calculation and the table on the JavaFX
     * application thread: the lookup map is completely built in a local variable before it is published through a
     * volatile field and never changed afterwards; if two threads build it at the same time, both maps are equal.
     *
     * @param aMolecule molecule
     * @return row index or -1 if the molecule is not a row of this matrix
     */
    public int getRowIndex(MoleculeDataModel aMolecule) {
        Map<MoleculeDataModel, Integer> tmpMap = this.rowIndexOfMoleculeMap;
        if (tmpMap == null) {
            tmpMap = new IdentityHashMap<>(this.moleculeList.size());
            for (int i = this.moleculeList.size() - 1; i >= 0; i--) {
                //descending, so that the first row of a molecule wins
                tmpMap.put(this.moleculeList.get(i), i);
            }
            this.rowIndexOfMoleculeMap = tmpMap;
        }
        Integer tmpIndex = tmpMap.get(aMolecule);
        return tmpIndex == null ? -1 : tmpIndex;
    }
    //
    /**
     * Returns the columns in column order.
     *
     * @return unmodifiable list of columns
     */
    public List<FeatureColumn> getColumns() {
        return this.columnList;
    }
    //
    /**
     * Returns the column with the given index.
     *
     * @param aColumnIndex column index
     * @return column
     * @throws IndexOutOfBoundsException if the index is out of range
     */
    public FeatureColumn getColumn(int aColumnIndex) throws IndexOutOfBoundsException {
        return this.columnList.get(aColumnIndex);
    }
    //
    /**
     * Returns the value in the given row and column; NaN if it could not be calculated.
     *
     * @param aRowIndex row index
     * @param aColumnIndex column index
     * @return value
     * @throws IndexOutOfBoundsException if an index is out of range
     */
    public float getValue(int aRowIndex, int aColumnIndex) throws IndexOutOfBoundsException {
        if (aColumnIndex < 0 || aColumnIndex >= this.columnList.size()) {
            throw new IndexOutOfBoundsException("Column index " + aColumnIndex + " is out of range.");
        }
        return this.data[aRowIndex][aColumnIndex];
    }
    //
    /**
     * Returns a copy of the values of the given row.
     *
     * @param aRowIndex row index
     * @return values of the row
     * @throws IndexOutOfBoundsException if the index is out of range
     */
    public float[] getRowValues(int aRowIndex) throws IndexOutOfBoundsException {
        return this.data[aRowIndex].clone();
    }
    //
    /**
     * Returns a copy of the values of the given column.
     *
     * @param aColumnIndex column index
     * @return values of the column, one per row
     * @throws IndexOutOfBoundsException if the index is out of range
     */
    public float[] getColumnValues(int aColumnIndex) throws IndexOutOfBoundsException {
        Objects.checkIndex(aColumnIndex, this.columnList.size());
        float[] tmpValues = new float[this.data.length];
        for (int i = 0; i < this.data.length; i++) {
            tmpValues[i] = this.data[i][aColumnIndex];
        }
        return tmpValues;
    }
    //
    /**
     * Returns a deep copy of all values, one array per row.
     *
     * @return copy of the values
     */
    public float[][] getDataCopy() {
        return FeatureMatrix.copy(this.data);
    }
    //
    /**
     * Returns the indices of the columns of the given kind in column order, e.g. the molecular descriptor columns to
     * show in a table.
     *
     * @param aKind kind of the columns
     * @return column indices, may be empty
     * @throws NullPointerException if the kind is null
     */
    public int[] getColumnIndices(FeatureKind aKind) throws NullPointerException {
        Objects.requireNonNull(aKind, "Given kind is null.");
        int[] tmpIndices = new int[this.columnList.size()];
        int tmpCount = 0;
        for (int j = 0; j < this.columnList.size(); j++) {
            if (this.columnList.get(j).kind() == aKind) {
                tmpIndices[tmpCount++] = j;
            }
        }
        return Arrays.copyOf(tmpIndices, tmpCount);
    }
    //
    /**
     * Returns a new matrix with the given columns of this matrix in the given order and all rows.
     *
     * @param aColumnIndexArray indices of the columns to keep
     * @return new matrix
     * @throws NullPointerException if the array is null
     * @throws IndexOutOfBoundsException if an index is out of range
     */
    public FeatureMatrix selectColumns(int[] aColumnIndexArray) throws NullPointerException, IndexOutOfBoundsException {
        Objects.requireNonNull(aColumnIndexArray, "Given column index array is null.");
        List<FeatureColumn> tmpColumns = new ArrayList<>(aColumnIndexArray.length);
        for (int tmpIndex : aColumnIndexArray) {
            tmpColumns.add(this.columnList.get(tmpIndex));
        }
        float[][] tmpData = new float[this.data.length][aColumnIndexArray.length];
        for (int i = 0; i < this.data.length; i++) {
            for (int j = 0; j < aColumnIndexArray.length; j++) {
                tmpData[i][j] = this.data[i][aColumnIndexArray[j]];
            }
        }
        //the integer flag of a column does not change if rows are kept
        return new FeatureMatrix(this.moleculeList, tmpColumns, tmpData, false);
    }
    //
    /**
     * Returns a new matrix with the given rows of this matrix in the given order and all columns. The integer flags of
     * the columns are determined again from the remaining values.
     *
     * @param aRowIndexArray indices of the rows to keep
     * @return new matrix
     * @throws NullPointerException if the array is null
     * @throws IndexOutOfBoundsException if an index is out of range
     */
    public FeatureMatrix selectRows(int[] aRowIndexArray) throws NullPointerException, IndexOutOfBoundsException {
        Objects.requireNonNull(aRowIndexArray, "Given row index array is null.");
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>(aRowIndexArray.length);
        float[][] tmpData = new float[aRowIndexArray.length][];
        for (int i = 0; i < aRowIndexArray.length; i++) {
            tmpMolecules.add(this.moleculeList.get(aRowIndexArray[i]));
            tmpData[i] = this.data[aRowIndexArray[i]].clone();
        }
        return new FeatureMatrix(tmpMolecules, this.columnList, tmpData, true);
    }
    //
    /**
     * Returns a new matrix with the rows and columns of this matrix and the given values, e.g. transformed values. The
     * integer flags of the columns are determined from the new values.
     *
     * @param aData new values, one array of the length of the column list per row; copied
     * @return new matrix
     * @throws NullPointerException if the data or a row is null
     * @throws IllegalArgumentException if the dimensions do not match
     */
    public FeatureMatrix withData(float[][] aData) throws NullPointerException, IllegalArgumentException {
        return new FeatureMatrix(this.moleculeList, this.columnList, aData);
    }
    //
    /**
     * Returns a short description of the dimensions of this matrix.
     *
     * @return description
     */
    @Override
    public String toString() {
        return "FeatureMatrix[" + this.getRowCount() + " rows x " + this.getColumnCount() + " columns]";
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Returns a matrix without columns for the given molecules, e.g. for a feature source without selected features.
     *
     * @param aMoleculeList molecules of the rows
     * @return matrix with zero columns
     * @throws NullPointerException if the list or a molecule is null
     */
    public static FeatureMatrix empty(List<MoleculeDataModel> aMoleculeList) throws NullPointerException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        return new FeatureMatrix(aMoleculeList, List.of(), new float[aMoleculeList.size()][0], false);
    }
    //
    /**
     * Composes the given matrices column-wise: the columns of the first matrix, then those of the second and so on. All
     * matrices must have the same molecules in the same order (compared by identity).
     *
     * @param aFeatureMatrices matrices to compose, at least one
     * @return new matrix
     * @throws NullPointerException if the array or a matrix is null
     * @throws IllegalArgumentException if no matrix is given or the matrices have different rows
     */
    public static FeatureMatrix concatenate(FeatureMatrix... aFeatureMatrices) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aFeatureMatrices, "Given feature matrix array is null.");
        if (aFeatureMatrices.length == 0) {
            throw new IllegalArgumentException("No feature matrix given.");
        }
        FeatureMatrix tmpFirst = Objects.requireNonNull(aFeatureMatrices[0], "A given feature matrix is null.");
        if (aFeatureMatrices.length == 1) {
            return tmpFirst;
        }
        List<FeatureColumn> tmpColumns = new ArrayList<>();
        for (FeatureMatrix tmpMatrix : aFeatureMatrices) {
            Objects.requireNonNull(tmpMatrix, "A given feature matrix is null.");
            if (!FeatureMatrix.haveSameRows(tmpFirst, tmpMatrix)) {
                throw new IllegalArgumentException("The feature matrices have different rows.");
            }
            tmpColumns.addAll(tmpMatrix.columnList);
        }
        float[][] tmpData = new float[tmpFirst.getRowCount()][tmpColumns.size()];
        int tmpOffset = 0;
        for (FeatureMatrix tmpMatrix : aFeatureMatrices) {
            int tmpColumnCount = tmpMatrix.getColumnCount();
            for (int i = 0; i < tmpData.length; i++) {
                System.arraycopy(tmpMatrix.data[i], 0, tmpData[i], tmpOffset, tmpColumnCount);
            }
            tmpOffset += tmpColumnCount;
        }
        return new FeatureMatrix(tmpFirst.moleculeList, tmpColumns, tmpData, false);
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private static methods" defaultstate="collapsed">
    /**
     * Creates a matrix that takes over the given data array without copying it; the caller must not change the array
     * afterwards. The integer flags of the columns are determined from the values.
     *
     * @param aMoleculeList molecules of the rows
     * @param aColumnList columns
     * @param aData values, one array of the length of the column list per molecule; taken over
     * @return new matrix
     * @throws NullPointerException if a parameter, a molecule, a column or a row is null
     * @throws IllegalArgumentException if the dimensions do not match
     */
    static FeatureMatrix wrap(List<MoleculeDataModel> aMoleculeList, List<FeatureColumn> aColumnList, float[][] aData)
            throws NullPointerException, IllegalArgumentException {
        return new FeatureMatrix(aMoleculeList, aColumnList, aData, true);
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Returns whether the given column has at least one finite value and all its finite values are whole numbers.
     *
     * @param aColumnIndex column index
     * @return true if the column is integer-valued by its values
     */
    private boolean hasOnlyWholeFiniteValues(int aColumnIndex) {
        boolean tmpHasFiniteValue = false;
        for (float[] tmpRow : this.data) {
            float tmpValue = tmpRow[aColumnIndex];
            if (!Float.isFinite(tmpValue)) {
                continue;
            }
            if (tmpValue != (float) Math.rint(tmpValue)) {
                return false;
            }
            tmpHasFiniteValue = true;
        }
        return tmpHasFiniteValue;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Returns a deep copy of the given values.
     *
     * @param aData values, one array per row
     * @return copy
     * @throws NullPointerException if the data or a row is null
     */
    private static float[][] copy(float[][] aData) throws NullPointerException {
        Objects.requireNonNull(aData, "Given data matrix is null.");
        float[][] tmpCopy = new float[aData.length][];
        for (int i = 0; i < aData.length; i++) {
            tmpCopy[i] = Objects.requireNonNull(aData[i], "A row of the given data matrix is null.").clone();
        }
        return tmpCopy;
    }
    //
    /**
     * Returns whether the given matrices have the same molecules in the same order, compared by identity.
     *
     * @param aFirst first matrix
     * @param aSecond second matrix
     * @return true if the rows are the same
     */
    private static boolean haveSameRows(FeatureMatrix aFirst, FeatureMatrix aSecond) {
        if (aFirst.moleculeList.size() != aSecond.moleculeList.size()) {
            return false;
        }
        for (int i = 0; i < aFirst.moleculeList.size(); i++) {
            if (aFirst.moleculeList.get(i) != aSecond.moleculeList.get(i)) {
                return false;
            }
        }
        return true;
    }
    //</editor-fold>
}
