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

import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureColumn;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureKind;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.io.CsvTableWriter;

import java.math.BigDecimal;
import java.math.RoundingMode;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Locale;
import java.util.Objects;

/**
 * Histogram of one molecular descriptor column of a feature matrix (usually the raw matrix of a
 * {@link ClusteringRun}), without GUI. Immutable.
 * <p>
 * The bins are defined by the finite values of the <b>reference rows</b> (usually all molecules of the run); one or
 * more <b>scopes</b> (e.g. the members of the selected cluster and all molecules), whose rows must be reference rows,
 * are counted on the same bins, so that their relative frequencies can be compared. Per bin and scope, the absolute
 * frequency and the relative frequency are given; the relative frequency is the share of the molecules of the scope
 * with a finite value. Missing values (NaN) and infinite values are not binned; their number per scope is reported.
 * <p>
 * Binning, see {@link BinningMode}:
 * <ul>
 *     <li>Integer-valued columns (see {@link FeatureColumn#isIntegerValued()}): one bin per integer value from the
 *     minimum to the maximum of the reference rows, values without molecules included as empty bins, as long as there
 *     are at most {@link #MAXIMUM_NUMBER_OF_INTEGER_BINS} values; otherwise integer-aligned bins of equal width, the
 *     smallest width of the series 2, 5, 10, 20, 50, ... that gives at most {@link #MAXIMUM_NUMBER_OF_INTEGER_BINS}
 *     bins, with borders at multiples of the width (e.g. 0 - 4, 5 - 9, ...). Integer values with a magnitude above
 *     {@link #MAXIMUM_INTEGER_MAGNITUDE} are binned as continuous values.</li>
 *     <li>Continuous columns: min-max scaling over the reference rows and the selected number of bins of equal width;
 *     every bin includes its lower border, the last bin also its upper border, the maximum, so the maximum falls into
 *     the last bin. A constant column gives one bin.</li>
 * </ul>
 * The borders and labels are in original units, formatted with the same number of decimals for all borders of a
 * histogram (two significant digits of the bin width), or in scientific notation for very large magnitudes or very small
 * bin widths; the scaled borders (0 to 1) of continuous bins are available too.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class DescriptorHistogram {
    //<editor-fold desc="Enum BinningMode" defaultstate="collapsed">
    /**
     * Binning of a histogram, see the class description.
     */
    public enum BinningMode {
        /**
         * One bin per integer value.
         */
        INTEGER_VALUES,
        /**
         * Integer-aligned bins of equal width.
         */
        INTEGER_RANGES,
        /**
         * Min-max scaled bins of equal width; the number of bins is selectable.
         */
        CONTINUOUS,
        /**
         * No bins, because the reference rows have no finite value.
         */
        NO_VALUES;
    }
    //</editor-fold>
    //
    //<editor-fold desc="Record Scope" defaultstate="collapsed">
    /**
     * Rows whose values are counted, e.g. the members of a cluster.
     *
     * @param name name of the scope, e.g. "Cluster 3" or "All molecules", used in the table header
     * @param rows row indices of the matrix, without duplicates, each one a reference row of the histogram
     */
    public record Scope(String name, int[] rows) {
        /**
         * Constructor, copies the rows.
         *
         * @param name name of the scope
         * @param rows row indices
         * @throws NullPointerException if a parameter is null
         */
        public Scope {
            Objects.requireNonNull(name, "Given name is null.");
            rows = Objects.requireNonNull(rows, "Given rows are null.").clone();
        }
        //
        /**
         * Returns a copy of the row indices.
         *
         * @return row indices
         */
        @Override
        public int[] rows() {
            return this.rows.clone();
        }
        //
        /**
         * Creates a scope with all rows of the given matrix.
         *
         * @param aName name of the scope
         * @param aMatrix feature matrix
         * @return scope with the rows 0 to row count - 1
         * @throws NullPointerException if a parameter is null
         */
        public static Scope ofAllRows(String aName, FeatureMatrix aMatrix) throws NullPointerException {
            Objects.requireNonNull(aMatrix, "Given matrix is null.");
            int[] tmpRows = new int[aMatrix.getRowCount()];
            Arrays.setAll(tmpRows, i -> i);
            return new Scope(aName, tmpRows);
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="Record Bin" defaultstate="collapsed">
    /**
     * Bin of a histogram.
     *
     * @param label label of the bin, e.g. "12" (one integer value), "10 - 14" (integer range) or "0.25 - 0.50"
     *              (continuous)
     * @param lowerBorder smallest value of the bin, included
     * @param upperBorder largest value of the bin (integer bins, last continuous bin) or upper border, see
     *                    isUpperBorderIncluded
     * @param isUpperBorderIncluded true if the upper border belongs to the bin (integer bins, the last continuous bin)
     * @param lowerBorderText lower border formatted as in the label
     * @param upperBorderText upper border formatted as in the label
     * @param scaledLowerBorder lower border after the min-max scaling (0 to 1) for continuous bins, NaN for integer bins
     * @param scaledUpperBorder upper border after the min-max scaling (0 to 1) for continuous bins, NaN for integer bins
     */
    public record Bin(String label, double lowerBorder, double upperBorder, boolean isUpperBorderIncluded, String lowerBorderText,
                      String upperBorderText, double scaledLowerBorder, double scaledUpperBorder) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="Record ScopeFrequencies" defaultstate="collapsed">
    /**
     * Frequencies of a scope on the bins of a histogram.
     *
     * @param name name of the scope
     * @param numberOfRows number of rows of the scope
     * @param numberOfMissingValues number of rows of the scope without a finite value (NaN or infinite), not binned
     * @param absoluteFrequencies number of rows per bin
     * @param relativeFrequencies share of the rows with a finite value per bin; all 0 if the scope has no finite value
     */
    public record ScopeFrequencies(String name, int numberOfRows, int numberOfMissingValues, int[] absoluteFrequencies,
                                   double[] relativeFrequencies) {
        /**
         * Constructor, copies the arrays.
         *
         * @param name name of the scope
         * @param numberOfRows number of rows
         * @param numberOfMissingValues number of rows without a finite value
         * @param absoluteFrequencies number of rows per bin
         * @param relativeFrequencies share of the rows with a finite value per bin
         * @throws NullPointerException if a parameter is null
         */
        public ScopeFrequencies {
            Objects.requireNonNull(name, "Given name is null.");
            absoluteFrequencies = Objects.requireNonNull(absoluteFrequencies, "Given absolute frequencies are null.").clone();
            relativeFrequencies = Objects.requireNonNull(relativeFrequencies, "Given relative frequencies are null.").clone();
        }
        //
        /**
         * Returns a copy of the number of rows per bin.
         *
         * @return absolute frequencies
         */
        @Override
        public int[] absoluteFrequencies() {
            return this.absoluteFrequencies.clone();
        }
        //
        /**
         * Returns a copy of the relative frequencies per bin.
         *
         * @return relative frequencies
         */
        @Override
        public double[] relativeFrequencies() {
            return this.relativeFrequencies.clone();
        }
        //
        /**
         * Returns the number of rows of the scope with a finite value, i.e. the binned rows.
         *
         * @return number of finite values
         */
        public int getNumberOfFiniteValues() {
            return this.numberOfRows - this.numberOfMissingValues;
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Default number of bins of continuous columns.
     */
    public static final int DEFAULT_NUMBER_OF_BINS = 10;
    /**
     * Smallest selectable number of bins of continuous columns.
     */
    public static final int MINIMUM_NUMBER_OF_BINS = 2;
    /**
     * Largest selectable number of bins of continuous columns.
     */
    public static final int MAXIMUM_NUMBER_OF_BINS = 100;
    /**
     * Maximum number of bins of an integer-valued column: up to this number of integer values, every value gets a bin;
     * above it, the values are grouped into integer ranges.
     */
    public static final int MAXIMUM_NUMBER_OF_INTEGER_BINS = 50;
    /**
     * Largest magnitude of values that are binned as integers (2^53, up to which every integer is exactly representable
     * as double); integer-valued columns with larger values are binned as continuous values.
     */
    public static final double MAXIMUM_INTEGER_MAGNITUDE = 9007199254740992.0;
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Maximum number of decimals of a formatted border in plain notation.
     */
    private static final int MAXIMUM_NUMBER_OF_DECIMALS = 7;
    /**
     * Magnitude from which the borders are formatted in scientific notation.
     */
    private static final double SCIENTIFIC_NOTATION_MAGNITUDE = 1.0e9;
    /**
     * Bin width below which the borders are formatted in scientific notation.
     */
    private static final double SCIENTIFIC_NOTATION_BIN_WIDTH = 1.0e-6;
    /**
     * Separator between the borders in a label.
     */
    private static final String LABEL_SEPARATOR = " - ";
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Described column.
     */
    private final FeatureColumn column;
    /**
     * Index of the column in the matrix.
     */
    private final int columnIndex;
    /**
     * Binning mode.
     */
    private final BinningMode binningMode;
    /**
     * Requested number of bins of continuous columns.
     */
    private final int requestedNumberOfBins;
    /**
     * Smallest finite value of the reference rows, NaN if none.
     */
    private final double minimum;
    /**
     * Largest finite value of the reference rows, NaN if none.
     */
    private final double maximum;
    /**
     * Number of reference rows.
     */
    private final int numberOfReferenceRows;
    /**
     * Bins in ascending order.
     */
    private final List<Bin> binList;
    /**
     * Frequencies of the scopes in the given order.
     */
    private final List<ScopeFrequencies> scopeFrequenciesList;
    //</editor-fold>
    //
    //<editor-fold desc="Private constructor" defaultstate="collapsed">
    /**
     * Private constructor, see {@link #create}.
     *
     * @param aColumn described column
     * @param aColumnIndex index of the column
     * @param aBinningMode binning mode
     * @param aRequestedNumberOfBins requested number of bins
     * @param aMinimum smallest finite reference value
     * @param aMaximum largest finite reference value
     * @param aNumberOfReferenceRows number of reference rows
     * @param aBinList bins
     * @param aScopeFrequenciesList frequencies of the scopes
     */
    private DescriptorHistogram(FeatureColumn aColumn, int aColumnIndex, BinningMode aBinningMode, int aRequestedNumberOfBins,
                                double aMinimum, double aMaximum, int aNumberOfReferenceRows, List<Bin> aBinList,
                                List<ScopeFrequencies> aScopeFrequenciesList) {
        this.column = aColumn;
        this.columnIndex = aColumnIndex;
        this.binningMode = aBinningMode;
        this.requestedNumberOfBins = aRequestedNumberOfBins;
        this.minimum = aMinimum;
        this.maximum = aMaximum;
        this.numberOfReferenceRows = aNumberOfReferenceRows;
        this.binList = List.copyOf(aBinList);
        this.scopeFrequenciesList = List.copyOf(aScopeFrequenciesList);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Returns the indices of the columns of the given matrix for which a histogram can be created: the molecular
     * descriptor columns (see {@link FeatureKind#MOLECULAR_DESCRIPTOR}), without fingerprint and fragment columns.
     *
     * @param aMatrix feature matrix
     * @return column indices in ascending order
     * @throws NullPointerException if the matrix is null
     */
    public static int[] getSelectableColumnIndices(FeatureMatrix aMatrix) throws NullPointerException {
        Objects.requireNonNull(aMatrix, "Given matrix is null.");
        return aMatrix.getColumnIndices(FeatureKind.MOLECULAR_DESCRIPTOR);
    }
    //
    /**
     * Creates the histogram of the given column with all rows of the matrix as reference rows, see
     * {@link #create(FeatureMatrix, int, int[], List, int)}.
     *
     * @param aMatrix feature matrix, usually the raw matrix of a clustering run
     * @param aColumnIndex index of a molecular descriptor column
     * @param aScopeList scopes, at least one
     * @param aNumberOfBins number of bins of a continuous column, between {@link #MINIMUM_NUMBER_OF_BINS} and
     *                      {@link #MAXIMUM_NUMBER_OF_BINS}
     * @return histogram
     * @throws NullPointerException if a parameter or a scope is null
     * @throws IndexOutOfBoundsException if the column index or a row index is out of range
     * @throws IllegalArgumentException see {@link #create(FeatureMatrix, int, int[], List, int)}
     */
    public static DescriptorHistogram create(FeatureMatrix aMatrix, int aColumnIndex, List<Scope> aScopeList, int aNumberOfBins)
            throws NullPointerException, IndexOutOfBoundsException, IllegalArgumentException {
        Objects.requireNonNull(aMatrix, "Given matrix is null.");
        int[] tmpAllRows = new int[aMatrix.getRowCount()];
        Arrays.setAll(tmpAllRows, i -> i);
        return DescriptorHistogram.create(aMatrix, aColumnIndex, tmpAllRows, aScopeList, aNumberOfBins);
    }
    //
    /**
     * Creates the histogram of the given column: the bins are defined by the finite values of the reference rows, and
     * every scope is counted on these bins, see the class description.
     *
     * @param aMatrix feature matrix, usually the raw matrix of a clustering run
     * @param aColumnIndex index of a molecular descriptor column
     * @param aReferenceRows row indices that define the bins, usually all rows
     * @param aScopeList scopes, at least one; the rows of every scope must be reference rows
     * @param aNumberOfBins number of bins of a continuous column, between {@link #MINIMUM_NUMBER_OF_BINS} and
     *                      {@link #MAXIMUM_NUMBER_OF_BINS}; not used for integer-valued columns
     * @return histogram
     * @throws NullPointerException if a parameter or a scope is null
     * @throws IndexOutOfBoundsException if the column index or a row index is out of range
     * @throws IllegalArgumentException if the column is not a molecular descriptor column, no scope is given, a scope
     *                                  contains a row twice or a row that is not a reference row, or the number of
     *                                  bins is out of range
     */
    public static DescriptorHistogram create(FeatureMatrix aMatrix, int aColumnIndex, int[] aReferenceRows, List<Scope> aScopeList,
                                             int aNumberOfBins) throws NullPointerException, IndexOutOfBoundsException, IllegalArgumentException {
        Objects.requireNonNull(aMatrix, "Given matrix is null.");
        Objects.requireNonNull(aReferenceRows, "Given reference rows are null.");
        Objects.requireNonNull(aScopeList, "Given scope list is null.");
        FeatureColumn tmpColumn = aMatrix.getColumn(aColumnIndex);
        if (!tmpColumn.isMolecularDescriptor()) {
            throw new IllegalArgumentException("Column " + tmpColumn.name() + " is not a molecular descriptor column.");
        }
        if (aScopeList.isEmpty()) {
            throw new IllegalArgumentException("No scope given.");
        }
        if (aNumberOfBins < DescriptorHistogram.MINIMUM_NUMBER_OF_BINS || aNumberOfBins > DescriptorHistogram.MAXIMUM_NUMBER_OF_BINS) {
            throw new IllegalArgumentException("The number of bins must be between " + DescriptorHistogram.MINIMUM_NUMBER_OF_BINS + " and "
                    + DescriptorHistogram.MAXIMUM_NUMBER_OF_BINS + ".");
        }
        float[] tmpValues = aMatrix.getColumnValues(aColumnIndex);
        //reference rows and range
        boolean[] tmpIsReferenceRow = new boolean[tmpValues.length];
        double tmpMinimum = Double.POSITIVE_INFINITY;
        double tmpMaximum = Double.NEGATIVE_INFINITY;
        for (int tmpRow : aReferenceRows) {
            Objects.checkIndex(tmpRow, tmpValues.length);
            tmpIsReferenceRow[tmpRow] = true;
            float tmpValue = tmpValues[tmpRow];
            if (Float.isFinite(tmpValue)) {
                tmpMinimum = Math.min(tmpMinimum, tmpValue);
                tmpMaximum = Math.max(tmpMaximum, tmpValue);
            }
        }
        //scopes
        for (Scope tmpScope : aScopeList) {
            Objects.requireNonNull(tmpScope, "Given scope is null.");
            boolean[] tmpIsInScope = new boolean[tmpValues.length];
            for (int tmpRow : tmpScope.rows) {
                Objects.checkIndex(tmpRow, tmpValues.length);
                if (!tmpIsReferenceRow[tmpRow]) {
                    throw new IllegalArgumentException("Row " + tmpRow + " of scope " + tmpScope.name() + " is not a reference row.");
                }
                if (tmpIsInScope[tmpRow]) {
                    throw new IllegalArgumentException("Row " + tmpRow + " is twice in scope " + tmpScope.name() + ".");
                }
                tmpIsInScope[tmpRow] = true;
            }
        }
        //bins
        Binning tmpBinning;
        if (tmpMinimum > tmpMaximum) {
            tmpBinning = new Binning(BinningMode.NO_VALUES, List.of(), aValue -> -1);
            tmpMinimum = Double.NaN;
            tmpMaximum = Double.NaN;
        } else if (tmpColumn.isIntegerValued() && Math.abs(tmpMinimum) <= DescriptorHistogram.MAXIMUM_INTEGER_MAGNITUDE
                && Math.abs(tmpMaximum) <= DescriptorHistogram.MAXIMUM_INTEGER_MAGNITUDE) {
            tmpBinning = DescriptorHistogram.createIntegerBinning((long) tmpMinimum, (long) tmpMaximum);
        } else {
            tmpBinning = DescriptorHistogram.createContinuousBinning(tmpMinimum, tmpMaximum, aNumberOfBins);
        }
        //frequencies
        List<ScopeFrequencies> tmpFrequenciesList = new ArrayList<>(aScopeList.size());
        for (Scope tmpScope : aScopeList) {
            int[] tmpCounts = new int[tmpBinning.bins().size()];
            int tmpMissing = 0;
            for (int tmpRow : tmpScope.rows) {
                float tmpValue = tmpValues[tmpRow];
                if (Float.isFinite(tmpValue)) {
                    tmpCounts[tmpBinning.binIndexFunction().getBinIndex(tmpValue)]++;
                } else {
                    tmpMissing++;
                }
            }
            int tmpFinite = tmpScope.rows.length - tmpMissing;
            double[] tmpRelative = new double[tmpCounts.length];
            for (int k = 0; k < tmpCounts.length; k++) {
                tmpRelative[k] = tmpFinite == 0 ? 0.0 : (double) tmpCounts[k] / tmpFinite;
            }
            tmpFrequenciesList.add(new ScopeFrequencies(tmpScope.name(), tmpScope.rows.length, tmpMissing, tmpCounts, tmpRelative));
        }
        return new DescriptorHistogram(tmpColumn, aColumnIndex, tmpBinning.mode(), aNumberOfBins, tmpMinimum, tmpMaximum,
                aReferenceRows.length, tmpBinning.bins(), tmpFrequenciesList);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the described column.
     *
     * @return column
     */
    public FeatureColumn getColumn() {
        return this.column;
    }
    //
    /**
     * Returns the index of the described column in the matrix.
     *
     * @return column index
     */
    public int getColumnIndex() {
        return this.columnIndex;
    }
    //
    /**
     * Returns the binning mode.
     *
     * @return binning mode
     */
    public BinningMode getBinningMode() {
        return this.binningMode;
    }
    //
    /**
     * Returns whether the selectable number of bins is used, i.e. whether the column is binned as continuous column;
     * e.g. to enable the selection of the number of bins in a dialog.
     *
     * @return true for continuous binning
     */
    public boolean isNumberOfBinsSelectable() {
        return this.binningMode == BinningMode.CONTINUOUS;
    }
    //
    /**
     * Returns the requested number of bins of continuous columns; the actual number is {@link #getNumberOfBins()}.
     *
     * @return requested number of bins
     */
    public int getRequestedNumberOfBins() {
        return this.requestedNumberOfBins;
    }
    //
    /**
     * Returns the number of bins.
     *
     * @return number of bins, 0 if the reference rows have no finite value
     */
    public int getNumberOfBins() {
        return this.binList.size();
    }
    //
    /**
     * Returns the bins in ascending order.
     *
     * @return unmodifiable list of bins
     */
    public List<Bin> getBins() {
        return this.binList;
    }
    //
    /**
     * Returns the smallest finite value of the reference rows.
     *
     * @return minimum, NaN if the reference rows have no finite value
     */
    public double getMinimum() {
        return this.minimum;
    }
    //
    /**
     * Returns the largest finite value of the reference rows.
     *
     * @return maximum, NaN if the reference rows have no finite value
     */
    public double getMaximum() {
        return this.maximum;
    }
    //
    /**
     * Returns the number of reference rows.
     *
     * @return number of reference rows
     */
    public int getNumberOfReferenceRows() {
        return this.numberOfReferenceRows;
    }
    //
    /**
     * Returns the frequencies of the scopes in the given order.
     *
     * @return unmodifiable list of scope frequencies
     */
    public List<ScopeFrequencies> getScopeFrequencies() {
        return this.scopeFrequenciesList;
    }
    //
    /**
     * Returns the header of the table of the histogram, e.g. for the CSV export with {@link CsvTableWriter}: bin
     * label, lower border, upper border and per scope the absolute and the relative frequency (in percent, "(%)").
     *
     * @return unmodifiable list of column names
     */
    public List<String> getTableHeader() {
        List<String> tmpHeader = new ArrayList<>(3 + 2 * this.scopeFrequenciesList.size());
        tmpHeader.add(Message.get("DescriptorHistogram.column.bin"));
        tmpHeader.add(Message.get("DescriptorHistogram.column.lowerBorder"));
        tmpHeader.add(Message.get("DescriptorHistogram.column.upperBorder"));
        for (ScopeFrequencies tmpScope : this.scopeFrequenciesList) {
            tmpHeader.add(String.format(Message.get("DescriptorHistogram.column.absoluteFrequency"), tmpScope.name()));
            tmpHeader.add(String.format(Message.get("DescriptorHistogram.column.relativeFrequency"), tmpScope.name()));
        }
        return List.copyOf(tmpHeader);
    }
    //
    /**
     * Returns the rows of the table of {@link #getTableHeader()}: one row per bin with its label, its borders formatted
     * as in the label, and per scope the absolute frequency (integer) and the relative frequency in percent (between 0
     * and 100, with all digits; the header says "(%)", like the share columns of the other CSV exports). Optionally, a last row gives the number of missing values per scope, with empty borders and relative
     * frequencies.
     *
     * @param anIsMissingValuesRowIncluded true: a last row with the number of missing values per scope is added
     * @return unmodifiable list of rows; cells may be null (empty cells)
     */
    public List<List<Object>> getTableRows(boolean anIsMissingValuesRowIncluded) {
        List<List<Object>> tmpRows = new ArrayList<>(this.binList.size() + 1);
        for (int k = 0; k < this.binList.size(); k++) {
            Bin tmpBin = this.binList.get(k);
            List<Object> tmpRow = new ArrayList<>(3 + 2 * this.scopeFrequenciesList.size());
            tmpRow.add(tmpBin.label());
            tmpRow.add(tmpBin.lowerBorderText());
            tmpRow.add(tmpBin.upperBorderText());
            for (ScopeFrequencies tmpScope : this.scopeFrequenciesList) {
                tmpRow.add(tmpScope.absoluteFrequencies[k]);
                tmpRow.add(CsvTableWriter.formatPercentage(100.0 * tmpScope.relativeFrequencies[k]));
            }
            tmpRows.add(Collections.unmodifiableList(tmpRow));
        }
        if (anIsMissingValuesRowIncluded) {
            List<Object> tmpRow = new ArrayList<>(3 + 2 * this.scopeFrequenciesList.size());
            tmpRow.add(Message.get("DescriptorHistogram.missingValues"));
            tmpRow.add(null);
            tmpRow.add(null);
            for (ScopeFrequencies tmpScope : this.scopeFrequenciesList) {
                tmpRow.add(tmpScope.numberOfMissingValues());
                tmpRow.add(null);
            }
            tmpRows.add(Collections.unmodifiableList(tmpRow));
        }
        return Collections.unmodifiableList(tmpRows);
    }
    //
    /**
     * Returns a short description of this histogram.
     *
     * @return description
     */
    @Override
    public String toString() {
        return "DescriptorHistogram[" + this.column.name() + ", " + this.binningMode + ", " + this.binList.size() + " bins, "
                + this.scopeFrequenciesList.size() + " scopes]";
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods and types" defaultstate="collapsed">
    /**
     * Assignment of a finite value to its bin.
     */
    @FunctionalInterface
    private interface BinIndexFunction {
        /**
         * Returns the bin of the given finite value of a reference row.
         *
         * @param aValue finite value
         * @return bin index
         */
        int getBinIndex(double aValue);
    }
    //
    /**
     * Bins with the assignment of values.
     *
     * @param mode binning mode
     * @param bins bins in ascending order
     * @param binIndexFunction assignment of a finite value of a reference row to its bin
     */
    private record Binning(BinningMode mode, List<Bin> bins, BinIndexFunction binIndexFunction) {
    }
    //
    /**
     * Creates the bins of an integer-valued column, see the class description.
     *
     * @param aMinimum smallest value
     * @param aMaximum largest value
     * @return binning
     */
    private static Binning createIntegerBinning(long aMinimum, long aMaximum) {
        long tmpNumberOfValues = aMaximum - aMinimum + 1;
        if (tmpNumberOfValues <= DescriptorHistogram.MAXIMUM_NUMBER_OF_INTEGER_BINS) {
            List<Bin> tmpBins = new ArrayList<>((int) tmpNumberOfValues);
            for (long tmpValue = aMinimum; tmpValue <= aMaximum; tmpValue++) {
                String tmpText = Long.toString(tmpValue);
                tmpBins.add(new Bin(tmpText, tmpValue, tmpValue, true, tmpText, tmpText, Double.NaN, Double.NaN));
            }
            return new Binning(BinningMode.INTEGER_VALUES, tmpBins, aValue -> (int) ((long) aValue - aMinimum));
        }
        //smallest width of the series 2, 5, 10, 20, 50, ... that gives at most the maximum number of bins
        long tmpWidth = 1;
        long tmpDecade = 1;
        int tmpSeriesIndex = 0;
        while (Math.floorDiv(aMaximum, tmpWidth) - Math.floorDiv(aMinimum, tmpWidth) + 1 > DescriptorHistogram.MAXIMUM_NUMBER_OF_INTEGER_BINS) {
            tmpSeriesIndex = (tmpSeriesIndex + 1) % 3;
            if (tmpSeriesIndex == 0) {
                tmpDecade *= 10;
            }
            tmpWidth = tmpDecade * (tmpSeriesIndex == 0 ? 1 : tmpSeriesIndex == 1 ? 2 : 5);
        }
        long tmpBinWidth = tmpWidth;
        long tmpFirstQuotient = Math.floorDiv(aMinimum, tmpBinWidth);
        int tmpNumberOfBins = (int) (Math.floorDiv(aMaximum, tmpBinWidth) - tmpFirstQuotient + 1);
        List<Bin> tmpBins = new ArrayList<>(tmpNumberOfBins);
        for (int k = 0; k < tmpNumberOfBins; k++) {
            long tmpLower = (tmpFirstQuotient + k) * tmpBinWidth;
            long tmpUpper = tmpLower + tmpBinWidth - 1;
            String tmpLowerText = Long.toString(tmpLower);
            String tmpUpperText = Long.toString(tmpUpper);
            tmpBins.add(new Bin(tmpLowerText + DescriptorHistogram.LABEL_SEPARATOR + tmpUpperText, tmpLower, tmpUpper, true,
                    tmpLowerText, tmpUpperText, Double.NaN, Double.NaN));
        }
        return new Binning(BinningMode.INTEGER_RANGES, tmpBins, aValue -> (int) (Math.floorDiv((long) aValue, tmpBinWidth) - tmpFirstQuotient));
    }
    //
    /**
     * Creates the bins of a continuous column, see the class description.
     *
     * @param aMinimum smallest finite value
     * @param aMaximum largest finite value
     * @param aNumberOfBins number of bins
     * @return binning
     */
    private static Binning createContinuousBinning(double aMinimum, double aMaximum, int aNumberOfBins) {
        if (aMinimum == aMaximum) {
            //constant column: one bin, all values are at 0 after the scaling
            String tmpText = CsvTableWriter.formatNumber((float) aMinimum);
            return new Binning(BinningMode.CONTINUOUS, List.of(new Bin(tmpText, aMinimum, aMaximum, true, tmpText, tmpText, 0.0, 1.0)),
                    aValue -> 0);
        }
        double tmpRange = aMaximum - aMinimum;
        double[] tmpBorders = new double[aNumberOfBins + 1];
        for (int k = 0; k < aNumberOfBins; k++) {
            tmpBorders[k] = aMinimum + k * tmpRange / aNumberOfBins;
        }
        tmpBorders[aNumberOfBins] = aMaximum;
        String[] tmpTexts = DescriptorHistogram.formatBorders(tmpBorders, tmpRange / aNumberOfBins);
        List<Bin> tmpBins = new ArrayList<>(aNumberOfBins);
        for (int k = 0; k < aNumberOfBins; k++) {
            tmpBins.add(new Bin(tmpTexts[k] + DescriptorHistogram.LABEL_SEPARATOR + tmpTexts[k + 1], tmpBorders[k], tmpBorders[k + 1],
                    k == aNumberOfBins - 1, tmpTexts[k], tmpTexts[k + 1], (double) k / aNumberOfBins,
                    k == aNumberOfBins - 1 ? 1.0 : (double) (k + 1) / aNumberOfBins));
        }
        return new Binning(BinningMode.CONTINUOUS, tmpBins, aValue -> {
            //the last bin whose lower border is not above the value; the maximum falls into the last bin
            int tmpIndex = Arrays.binarySearch(tmpBorders, 0, aNumberOfBins, aValue);
            if (tmpIndex < 0) {
                tmpIndex = -tmpIndex - 2;
            }
            return Math.max(0, Math.min(aNumberOfBins - 1, tmpIndex));
        });
    }
    //
    /**
     * Formats the given borders with a uniform number of digits: in plain notation with as many decimals as needed for
     * two significant digits of the bin width (at most {@link #MAXIMUM_NUMBER_OF_DECIMALS}), or in scientific notation
     * if a border has a magnitude of at least 1e9 or the bin width is below 1e-6.
     *
     * @param aBorders borders in ascending order
     * @param aBinWidth bin width, greater than 0
     * @return formatted borders
     */
    private static String[] formatBorders(double[] aBorders, double aBinWidth) {
        double tmpMaximumMagnitude = Math.max(Math.abs(aBorders[0]), Math.abs(aBorders[aBorders.length - 1]));
        int tmpWidthExponent = (int) Math.floor(Math.log10(aBinWidth));
        String[] tmpTexts = new String[aBorders.length];
        if (tmpMaximumMagnitude >= DescriptorHistogram.SCIENTIFIC_NOTATION_MAGNITUDE || aBinWidth < DescriptorHistogram.SCIENTIFIC_NOTATION_BIN_WIDTH) {
            int tmpMagnitudeExponent = (int) Math.floor(Math.log10(tmpMaximumMagnitude));
            int tmpSignificantDigits = Math.max(2, Math.min(17, tmpMagnitudeExponent - tmpWidthExponent + 2));
            String tmpFormat = "%." + (tmpSignificantDigits - 1) + "E";
            for (int i = 0; i < aBorders.length; i++) {
                tmpTexts[i] = String.format(Locale.ROOT, tmpFormat, aBorders[i]);
            }
        } else {
            int tmpDecimals = Math.max(0, Math.min(DescriptorHistogram.MAXIMUM_NUMBER_OF_DECIMALS, 1 - tmpWidthExponent));
            for (int i = 0; i < aBorders.length; i++) {
                tmpTexts[i] = new BigDecimal(aBorders[i]).setScale(tmpDecimals, RoundingMode.HALF_UP).toPlainString();
            }
        }
        return tmpTexts;
    }
    //</editor-fold>
}
