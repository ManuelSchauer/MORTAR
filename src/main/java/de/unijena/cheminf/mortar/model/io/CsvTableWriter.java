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

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.OutputStreamWriter;
import java.io.Writer;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Objects;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;

/**
 * Writes a table with a header row and rows of cells to a CSV file, with the conventions of the CSV exports of the
 * {@link Exporter}:
 * <ul>
 *     <li>the cells are separated by the separator character of the CSV separator setting, see
 *     {@link Exporter.CSVSeparator};</li>
 *     <li>occurrences of the separator character and line breaks in a cell are replaced by
 *     {@link #REPLACEMENT_CHAR}, so that a cell never spans several cells or lines (no quoting);</li>
 *     <li>the lines are separated by the line separator of the platform, the header row is the first line and there
 *     is no line separator after the last line;</li>
 *     <li>the file is written in UTF-8; characters that cannot be encoded are replaced; I/O errors (e.g. a full disk)
 *     are reported as {@link IOException} by the writer and not swallowed.</li>
 * </ul>
 * Cells are formatted independently of the locale, see {@link #formatCell(Object)}: numbers with a decimal point,
 * whole numbers without ".0", NaN and null as empty cell. A write can be cancelled between two rows, see
 * {@link #write(Path, List, Iterable, BooleanSupplier)}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class CsvTableWriter {
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Character that replaces the separator character and line breaks in a cell, as in the CSV exports of the
     * {@link Exporter}.
     */
    public static final char REPLACEMENT_CHAR = '_';
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Separator character of the cells.
     */
    private final char separator;
    //</editor-fold>
    //
    //<editor-fold desc="Constructors" defaultstate="collapsed">
    /**
     * Constructor.
     *
     * @param aSeparator separator of the cells, usually the value of the CSV separator setting
     * @throws NullPointerException if the separator is null
     */
    public CsvTableWriter(Exporter.CSVSeparator aSeparator) throws NullPointerException {
        this(Objects.requireNonNull(aSeparator, "Given separator is null.").getSeparatorChar());
    }
    //
    /**
     * Constructor.
     *
     * @param aSeparatorChar separator character of the cells, e.g. the character of the CSV separator setting
     * @throws IllegalArgumentException if the character is a line break or the replacement character
     */
    public CsvTableWriter(char aSeparatorChar) throws IllegalArgumentException {
        if (aSeparatorChar == '\n' || aSeparatorChar == '\r' || aSeparatorChar == CsvTableWriter.REPLACEMENT_CHAR) {
            throw new IllegalArgumentException("Illegal separator character: " + (int) aSeparatorChar);
        }
        this.separator = aSeparatorChar;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the separator character of the cells.
     *
     * @return separator character
     */
    public char getSeparator() {
        return this.separator;
    }
    //
    /**
     * Writes the given table to the given file in UTF-8; the file is created or truncated.
     *
     * @param aPath file to write
     * @param aHeader cells of the header row
     * @param aRows rows of cells; a row may have another number of cells than the header
     * @throws NullPointerException if a parameter or a row is null
     * @throws IOException if the file cannot be opened or written
     */
    public void write(Path aPath, List<String> aHeader, Iterable<? extends List<?>> aRows) throws NullPointerException, IOException {
        this.write(aPath, aHeader, aRows, () -> false);
    }
    //
    /**
     * Writes the given table to the given file in UTF-8; the file is created or truncated. The supplier is queried
     * before the file is opened and before every row; if it returns true before the file is opened, the file is not
     * touched, otherwise the writing stops, the file is closed and deleted; in both cases a
     * {@link CancellationException} is thrown, so that no partial file remains.
     *
     * @param aPath file to write
     * @param aHeader cells of the header row
     * @param aRows rows of cells; a row may have another number of cells than the header
     * @param anIsCancelledSupplier returns true if the writing is to be cancelled
     * @throws NullPointerException if a parameter or a row is null
     * @throws IOException if the file cannot be opened or written
     * @throws CancellationException if the writing was cancelled; the file is deleted
     */
    public void write(Path aPath, List<String> aHeader, Iterable<? extends List<?>> aRows, BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, IOException, CancellationException {
        Objects.requireNonNull(aPath, "Given path is null.");
        Objects.requireNonNull(aHeader, "Given header is null.");
        Objects.requireNonNull(aRows, "Given rows are null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        if (anIsCancelledSupplier.getAsBoolean()) {
            //cancelled before the file was touched
            throw new CancellationException("Writing of the CSV table cancelled before it started.");
        }
        //note: no PrintWriter, because it would swallow IOExceptions (e.g. disk full); an OutputStreamWriter replaces
        // characters that cannot be encoded instead of throwing, as in the Exporter
        try {
            try (BufferedWriter tmpWriter = new BufferedWriter(new OutputStreamWriter(Files.newOutputStream(aPath), StandardCharsets.UTF_8))) {
                this.write(tmpWriter, aHeader, aRows, anIsCancelledSupplier);
            }
        } catch (CancellationException anException) {
            Files.deleteIfExists(aPath);
            throw anException;
        }
    }
    //
    /**
     * Writes the given table to the given writer, which is neither flushed nor closed.
     *
     * @param aWriter writer
     * @param aHeader cells of the header row
     * @param aRows rows of cells; a row may have another number of cells than the header
     * @throws NullPointerException if a parameter or a row is null
     * @throws IOException if the writer fails
     */
    public void write(Writer aWriter, List<String> aHeader, Iterable<? extends List<?>> aRows) throws NullPointerException, IOException {
        this.write(aWriter, aHeader, aRows, () -> false);
    }
    //
    /**
     * Writes the given table to the given writer, which is neither flushed nor closed; the supplier is queried before
     * every row.
     *
     * @param aWriter writer
     * @param aHeader cells of the header row
     * @param aRows rows of cells; a row may have another number of cells than the header
     * @param anIsCancelledSupplier returns true if the writing is to be cancelled
     * @throws NullPointerException if a parameter or a row is null
     * @throws IOException if the writer fails
     * @throws CancellationException if the writing was cancelled; the rows written so far stay in the writer
     */
    public void write(Writer aWriter, List<String> aHeader, Iterable<? extends List<?>> aRows, BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, IOException, CancellationException {
        Objects.requireNonNull(aWriter, "Given writer is null.");
        Objects.requireNonNull(aHeader, "Given header is null.");
        Objects.requireNonNull(aRows, "Given rows are null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        aWriter.write(this.formatRow(aHeader));
        for (List<?> tmpRow : aRows) {
            if (anIsCancelledSupplier.getAsBoolean()) {
                throw new CancellationException("Writing of the CSV table cancelled.");
            }
            Objects.requireNonNull(tmpRow, "A given row is null.");
            aWriter.write(System.lineSeparator());
            aWriter.write(this.formatRow(tmpRow));
        }
    }
    //
    /**
     * Returns the given cells as one line without line separator.
     *
     * @param aCells cells
     * @return line
     * @throws NullPointerException if the list is null
     */
    public String formatRow(List<?> aCells) throws NullPointerException {
        Objects.requireNonNull(aCells, "Given cell list is null.");
        StringBuilder tmpBuilder = new StringBuilder(16 * aCells.size());
        for (int i = 0; i < aCells.size(); i++) {
            if (i > 0) {
                tmpBuilder.append(this.separator);
            }
            tmpBuilder.append(this.formatCell(aCells.get(i)));
        }
        return tmpBuilder.toString();
    }
    //
    /**
     * Returns the text of the given cell: null gives an empty cell, a number is formatted with
     * {@link #formatNumber(Number)}, any other object with its toString() method; occurrences of the separator
     * character and line breaks are replaced by {@link #REPLACEMENT_CHAR}.
     *
     * @param aValue cell value, may be null
     * @return cell text
     */
    public String formatCell(Object aValue) {
        String tmpText = switch (aValue) {
            case null -> "";
            case Number tmpNumber -> CsvTableWriter.formatNumber(tmpNumber);
            default -> aValue.toString();
        };
        if (tmpText == null) {
            return "";
        }
        return tmpText.replace(this.separator, CsvTableWriter.REPLACEMENT_CHAR)
                .replace('\r', CsvTableWriter.REPLACEMENT_CHAR)
                .replace('\n', CsvTableWriter.REPLACEMENT_CHAR);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Formats a number independently of the locale: NaN gives an empty text, infinite values give "Infinity" and
     * "-Infinity", whole numbers are written without decimal places (e.g. "12" for 12.0f), other floating point numbers
     * in plain notation with a decimal point and the shortest number of digits that identifies the value (e.g. "0.1"
     * for 0.1f, "0.0001" for 1.0E-4); a float is formatted with the digits of the float, not of its double value.
     * Integer types and other numbers are written with their toString() method.
     *
     * @param aNumber number
     * @return formatted number
     * @throws NullPointerException if the number is null
     */
    public static String formatNumber(Number aNumber) throws NullPointerException {
        Objects.requireNonNull(aNumber, "Given number is null.");
        String tmpShortestRepresentation;
        if (aNumber instanceof Float tmpFloat) {
            if (tmpFloat.isNaN()) {
                return "";
            }
            if (tmpFloat.isInfinite()) {
                return tmpFloat.toString();
            }
            tmpShortestRepresentation = Float.toString(tmpFloat);
        } else if (aNumber instanceof Double tmpDouble) {
            if (tmpDouble.isNaN()) {
                return "";
            }
            if (tmpDouble.isInfinite()) {
                return tmpDouble.toString();
            }
            tmpShortestRepresentation = Double.toString(tmpDouble);
        } else if (aNumber instanceof BigDecimal tmpBigDecimal) {
            return tmpBigDecimal.stripTrailingZeros().toPlainString();
        } else {
            return aNumber.toString();
        }
        String tmpText = new BigDecimal(tmpShortestRepresentation).stripTrailingZeros().toPlainString();
        //negative zero
        return "-0".equals(tmpText) ? "0" : tmpText;
    }
    //</editor-fold>
}
