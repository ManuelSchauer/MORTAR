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
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.descriptor.Descriptor;

import java.util.Comparator;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Objects;

/**
 * Toolkit-independent rules of the tables that show the values of a {@link FeatureMatrix}, e.g. the descriptor table:
 * the conversion of a matrix value into the value of a table cell, its text, the order of the cells when a column is
 * sorted, and the width of the columns.
 * <ul>
 *     <li>A value of an integer-valued column (see
 *     {@link de.unijena.cheminf.mortar.model.clustering.feature.FeatureColumn#isIntegerValued()}) becomes an
 *     {@link Integer} cell, shown and copied without decimal places ("12", never "12.0"); any other value becomes a
 *     {@link Double} cell with the shortest decimal representation of the float (e.g. 0.1 for 0.1f, not
 *     0.10000000149011612), shown with {@link #NUMBER_OF_DECIMAL_PLACES} decimal places.</li>
 *     <li>A missing value (NaN) becomes an empty cell (null).</li>
 *     <li>Cells are sorted numerically, missing values count as smaller than every number: they come first in ascending
 *     and last in descending order, on the current page (the comparator of the column) as over all pages (see
 *     {@link #sortByFeatureColumn(List, FeatureMatrix, int, boolean)}).</li>
 *     <li>All columns of such a table have the same width: the available width divided by the number of columns, rounded
 *     down to whole pixels (the cells are snapped to whole pixels, so that the columns would otherwise be wider than the
 *     table), but at least a minimum width; with many columns, the table then scrolls horizontally.</li>
 * </ul>
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class FeatureTableUtil {
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Number of decimal places of the shown values of columns that are not integer-valued.
     */
    public static final int NUMBER_OF_DECIMAL_PLACES = 3;
    /**
     * Comparator of cell values: null (missing value) first, then the numbers in ascending order of their double
     * values; used both for the cells of a page and for the global sorting over all pages.
     */
    public static final Comparator<Number> CELL_VALUE_COMPARATOR = Comparator.nullsFirst(
            Comparator.comparingDouble(Number::doubleValue));
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Format of the shown values of columns that are not integer-valued.
     */
    private static final String DECIMAL_FORMAT = "%." + FeatureTableUtil.NUMBER_OF_DECIMAL_PLACES + "f";
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Private constructor, this class only has static methods.
     */
    private FeatureTableUtil() {
        //not instantiated
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Converts a value of a feature matrix into the value of a table cell.
     *
     * @param aValue value of the matrix
     * @param anIsIntegerValued true if the column of the value is integer-valued
     * @return null for NaN; an Integer for a value of an integer-valued column that lies in the range of an int; a
     *         Double with the shortest decimal representation of the float otherwise
     */
    public static Number toCellValue(float aValue, boolean anIsIntegerValued) {
        if (Float.isNaN(aValue)) {
            return null;
        }
        if (anIsIntegerValued && aValue >= Integer.MIN_VALUE && aValue <= Integer.MAX_VALUE && aValue == Math.rint(aValue)) {
            return (int) aValue;
        }
        //via the shortest decimal representation of the float, so that 0.1f becomes 0.1 and not 0.10000000149011612
        return Double.valueOf(Float.toString(aValue));
    }
    //
    /**
     * Returns the text of a cell value: an empty text for null, the integer without decimal places for an Integer
     * (and every other integral number), otherwise the number with {@link #NUMBER_OF_DECIMAL_PLACES} decimal places and
     * a decimal point, independently of the locale ("-0.000" is shown as "0.000").
     *
     * @param aValue cell value, may be null
     * @return cell text
     */
    public static String formatCellValue(Number aValue) {
        if (aValue == null) {
            return "";
        }
        if (aValue instanceof Integer || aValue instanceof Long || aValue instanceof Short || aValue instanceof Byte) {
            return aValue.toString();
        }
        double tmpValue = aValue.doubleValue();
        if (Double.isNaN(tmpValue)) {
            return "";
        }
        if (Double.isInfinite(tmpValue)) {
            return Double.toString(tmpValue);
        }
        String tmpText = String.format(Locale.ROOT, FeatureTableUtil.DECIMAL_FORMAT, tmpValue);
        //negative values that are rounded to zero
        if (tmpText.startsWith("-") && tmpText.chars().noneMatch(aChar -> aChar >= '1' && aChar <= '9')) {
            return tmpText.substring(1);
        }
        return tmpText;
    }
    //
    /**
     * Returns the display name of the descriptor the given column belongs to, e.g. for the tooltip of a column header;
     * the column name if the column does not belong to a known descriptor.
     *
     * @param aFeatureColumn column of a feature matrix
     * @return display name
     * @throws NullPointerException if the column is null
     */
    public static String getDescriptorDisplayName(FeatureColumn aFeatureColumn) throws NullPointerException {
        Objects.requireNonNull(aFeatureColumn, "Given column is null.");
        try {
            return Descriptor.valueOf(aFeatureColumn.groupName()).getName();
        } catch (IllegalArgumentException anException) {
            //not a descriptor, e.g. a feature of another source
            return aFeatureColumn.name();
        }
    }
    //
    /**
     * Returns the width of every column of a table whose columns all have the same width: the available width divided
     * by the number of columns and rounded down to whole pixels, but at least the given minimum width.
     *
     * @param anAvailableWidth width available for the columns, e.g. the inner width of the table
     * @param aNumberOfColumns number of columns
     * @param aMinimumWidth minimum width of a column
     * @return column width; the minimum width if there is no column or no available width
     */
    public static double computeColumnWidth(double anAvailableWidth, int aNumberOfColumns, double aMinimumWidth) {
        if (aNumberOfColumns <= 0 || !(anAvailableWidth > 0.0)) {
            return aMinimumWidth;
        }
        return Math.max(Math.floor(anAvailableWidth / aNumberOfColumns), aMinimumWidth);
    }
    //
    /**
     * Sorts the given molecules by their values in the given column of the given matrix, in the order of
     * {@link #CELL_VALUE_COMPARATOR} (missing values first) or the reverse order (missing values last). The sorting is
     * stable, molecules with equal values keep their order.
     *
     * @param aMoleculeList molecules to sort in place, all rows of the matrix
     * @param aMatrix matrix with the values
     * @param aColumnIndex index of the column in the matrix
     * @param anIsAscending true for the ascending order
     * @throws NullPointerException if the list or the matrix is null
     * @throws IllegalArgumentException if a molecule is not a row of the matrix
     * @throws IndexOutOfBoundsException if the column index is out of range
     */
    public static void sortByFeatureColumn(List<MoleculeDataModel> aMoleculeList, FeatureMatrix aMatrix, int aColumnIndex,
                                           boolean anIsAscending)
            throws NullPointerException, IllegalArgumentException, IndexOutOfBoundsException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        Objects.requireNonNull(aMatrix, "Given matrix is null.");
        boolean tmpIsIntegerValued = aMatrix.getColumn(aColumnIndex).isIntegerValued();
        //the cell values are determined once per molecule, by identity like the rows of the matrix
        Map<MoleculeDataModel, Number> tmpCellValueMap = new IdentityHashMap<>(aMoleculeList.size());
        for (MoleculeDataModel tmpMolecule : aMoleculeList) {
            int tmpRowIndex = aMatrix.getRowIndex(tmpMolecule);
            if (tmpRowIndex < 0) {
                throw new IllegalArgumentException("A molecule is not a row of the given matrix.");
            }
            tmpCellValueMap.put(tmpMolecule, FeatureTableUtil.toCellValue(aMatrix.getValue(tmpRowIndex, aColumnIndex), tmpIsIntegerValued));
        }
        Comparator<MoleculeDataModel> tmpComparator = (aMolecule1, aMolecule2) -> FeatureTableUtil.CELL_VALUE_COMPARATOR.compare(
                tmpCellValueMap.get(aMolecule1), tmpCellValueMap.get(aMolecule2));
        aMoleculeList.sort(anIsAscending ? tmpComparator : tmpComparator.reversed());
    }
    //</editor-fold>
}
