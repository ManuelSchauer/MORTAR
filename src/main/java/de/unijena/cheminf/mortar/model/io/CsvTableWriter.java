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
import java.nio.file.AtomicMoveNotSupportedException;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.util.List;
import java.util.Locale;
import java.util.Objects;
import java.util.concurrent.CancellationException;
import java.util.concurrent.ThreadLocalRandom;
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
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Maximum number of further random names tried if a temporary file or folder of the chosen name exists, see
     * {@link #createTemporaryFile(Path, String, String)}.
     */
    private static final int MAX_TEMPORARY_NAME_ATTEMPTS = 100;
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
    char getSeparator() {
        return this.separator;
    }
    //
    /**
     * Writes the given table to the given file in UTF-8, replacing it only when the table is complete, see
     * {@link #write(Path, List, Iterable, BooleanSupplier)}.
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
     * Writes the given table to the given file in UTF-8, see {@link #writeTemporaryFile}: the file is replaced only when
     * the table is complete, so that a cancelled or failed writing leaves an existing file unchanged and no partial file.
     *
     * @param aPath file to write
     * @param aHeader cells of the header row
     * @param aRows rows of cells; a row may have another number of cells than the header
     * @param anIsCancelledSupplier returns true if the writing is to be cancelled; queried before the start and before
     *                              every row
     * @throws NullPointerException if a parameter or a row is null
     * @throws IOException if the file cannot be written
     * @throws CancellationException if the writing was cancelled; the file is not changed
     */
    public void write(Path aPath, List<String> aHeader, Iterable<? extends List<?>> aRows, BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, IOException, CancellationException {
        CsvTableWriter.moveIntoPlace(this.writeTemporaryFile(aPath, aHeader, aRows, anIsCancelledSupplier), aPath);
    }
    //
    /**
     * Writes the given table in UTF-8 to a new temporary file in the folder of the given file, which is not touched; see
     * {@link #moveIntoPlace(Path, Path)}. The supplier is queried before the start and before every row; if it returns
     * true, or if the writing fails, the temporary file is deleted and the exception is thrown.
     *
     * @param aPath file that the table is meant for
     * @param aHeader cells of the header row
     * @param aRows rows of cells; a row may have another number of cells than the header
     * @param anIsCancelledSupplier returns true if the writing is to be cancelled
     * @return complete temporary file
     * @throws NullPointerException if a parameter or a row is null
     * @throws IOException if the temporary file cannot be created or written
     * @throws CancellationException if the writing was cancelled
     */
    public Path writeTemporaryFile(Path aPath, List<String> aHeader, Iterable<? extends List<?>> aRows, BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, IOException, CancellationException {
        Objects.requireNonNull(aPath, "Given path is null.");
        Objects.requireNonNull(aHeader, "Given header is null.");
        Objects.requireNonNull(aRows, "Given rows are null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        if (anIsCancelledSupplier.getAsBoolean()) {
            //cancelled before a file was created
            throw new CancellationException("Writing of the CSV table cancelled before it started.");
        }
        Path tmpAbsolutePath = aPath.toAbsolutePath();
        Path tmpTemporaryFile = CsvTableWriter.createTemporaryFile(tmpAbsolutePath.getParent(), "." + tmpAbsolutePath.getFileName(), ".tmp");
        boolean tmpIsComplete = false;
        try {
            //note: no PrintWriter, because it would swallow IOExceptions (e.g. disk full); an OutputStreamWriter replaces
            // characters that cannot be encoded instead of throwing, as in the Exporter
            try (BufferedWriter tmpWriter = new BufferedWriter(new OutputStreamWriter(Files.newOutputStream(tmpTemporaryFile), StandardCharsets.UTF_8))) {
                this.write(tmpWriter, aHeader, aRows, anIsCancelledSupplier);
            }
            tmpIsComplete = true;
            return tmpTemporaryFile;
        } finally {
            if (!tmpIsComplete) {
                Files.deleteIfExists(tmpTemporaryFile);
            }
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
     * Replaces the given file by the given complete temporary file, atomically where the file system allows it.
     *
     * @param aTemporaryFile complete temporary file, e.g. of {@link #writeTemporaryFile}
     * @param aPath file to replace or create
     * @throws NullPointerException if a parameter is null
     * @throws IOException if the file cannot be replaced; the temporary file is deleted then
     */
    public static void moveIntoPlace(Path aTemporaryFile, Path aPath) throws NullPointerException, IOException {
        Objects.requireNonNull(aTemporaryFile, "Given temporary file is null.");
        Objects.requireNonNull(aPath, "Given path is null.");
        try {
            try {
                Files.move(aTemporaryFile, aPath, StandardCopyOption.REPLACE_EXISTING, StandardCopyOption.ATOMIC_MOVE);
            } catch (AtomicMoveNotSupportedException anException) {
                Files.move(aTemporaryFile, aPath, StandardCopyOption.REPLACE_EXISTING);
            }
        } catch (IOException anException) {
            Files.deleteIfExists(aTemporaryFile);
            throw anException;
        }
    }
    //
    /**
     * Creates a new empty file in the given folder whose name is the given prefix, a random number and the given suffix,
     * e.g. a hidden temporary file for {@link #moveIntoPlace(Path, Path)}; if a file of the name exists, another random
     * number is tried. Unlike {@link Files#createTempFile(Path, String, String, java.nio.file.attribute.FileAttribute[])},
     * which gives only the owner access on a POSIX file system, the file gets the permissions of a normally created file
     * (as the files of the other exports of MORTAR), which it keeps when it replaces the destination file.
     *
     * @param aFolder existing folder of the file
     * @param aPrefix start of the file name, e.g. a dot and the name of the destination file
     * @param aSuffix end of the file name, e.g. ".tmp"
     * @return created file
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the prefix or the suffix contains a name separator
     * @throws IOException if the file cannot be created
     */
    public static Path createTemporaryFile(Path aFolder, String aPrefix, String aSuffix)
            throws NullPointerException, IllegalArgumentException, IOException {
        return CsvTableWriter.createTemporaryPath(aFolder, aPrefix, aSuffix, false);
    }
    //
    /**
     * Creates a new empty folder in the given folder whose name is the given prefix and a random number, e.g. a hidden
     * temporary folder; as {@link #createTemporaryFile(Path, String, String)}, the folder gets the permissions of a
     * normally created folder, not only the owner access of
     * {@link Files#createTempDirectory(Path, String, java.nio.file.attribute.FileAttribute[])}.
     *
     * @param aParentFolder existing folder in which the folder is created
     * @param aPrefix start of the folder name, e.g. a dot and a name
     * @return created folder
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the prefix contains a name separator
     * @throws IOException if the folder cannot be created
     */
    public static Path createTemporaryFolder(Path aParentFolder, String aPrefix) throws NullPointerException, IllegalArgumentException, IOException {
        return CsvTableWriter.createTemporaryPath(aParentFolder, aPrefix, "", true);
    }
    //
    /**
     * Returns a share in percent with two decimals, as the tables of the clustering show it, e.g. "33.33" for
     * 33.333333; an empty text for NaN.
     *
     * @param aPercentage share in percent
     * @return text with a dot as decimal separator
     */
    public static String formatPercentage(double aPercentage) {
        return Double.isNaN(aPercentage) ? "" : String.format(Locale.ROOT, "%.2f", aPercentage);
    }
    //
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
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Creates a new empty file or folder in the given folder whose name is the given prefix, a random number and the
     * given suffix, see {@link #createTemporaryFile(Path, String, String)}. The creation fails if the name exists, so an
     * existing file or folder is never used; another random number is tried then.
     *
     * @param aFolder existing folder in which the file or folder is created
     * @param aPrefix start of the name
     * @param aSuffix end of the name
     * @param anIsFolder true for a folder, false for a file
     * @return created file or folder
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the prefix or the suffix contains a name separator
     * @throws IOException if the file or folder cannot be created
     */
    private static Path createTemporaryPath(Path aFolder, String aPrefix, String aSuffix, boolean anIsFolder)
            throws NullPointerException, IllegalArgumentException, IOException {
        Objects.requireNonNull(aFolder, "Given folder is null.");
        Objects.requireNonNull(aPrefix, "Given prefix is null.");
        Objects.requireNonNull(aSuffix, "Given suffix is null.");
        for (int tmpAttempt = 0; ; tmpAttempt++) {
            Path tmpPath = aFolder.resolve(aPrefix + Long.toUnsignedString(ThreadLocalRandom.current().nextLong()) + aSuffix);
            if (!aFolder.equals(tmpPath.getParent())) {
                throw new IllegalArgumentException("Given prefix or suffix contains a name separator: " + aPrefix + ", " + aSuffix);
            }
            try {
                //no file attributes, so that the file or folder gets the permissions of the process (umask)
                return anIsFolder ? Files.createDirectory(tmpPath) : Files.createFile(tmpPath);
            } catch (FileAlreadyExistsException anException) {
                if (tmpAttempt >= CsvTableWriter.MAX_TEMPORARY_NAME_ATTEMPTS) {
                    throw anException;
                }
            }
        }
    }
    //</editor-fold>
}
