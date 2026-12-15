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

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Assumptions;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.IOException;
import java.io.StringWriter;
import java.io.Writer;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.attribute.PosixFilePermission;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.Set;
import java.util.concurrent.CancellationException;
import java.util.concurrent.atomic.AtomicInteger;

/**
 * Tests for {@link CsvTableWriter}.
 *
 * @author Manuel Schauer
 */
class CsvTableWriterTest {
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle
     * used by the separator enum.
     */
    CsvTableWriterTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Tests the formatting of numbers: whole numbers without ".0", NaN as empty text, shortest float digits, plain
     * notation, negative zero, infinite values and integer types, independent of the default locale.
     */
    @Test
    void testFormatNumber() {
        Locale tmpDefault = Locale.getDefault();
        try {
            //a locale with decimal comma must not change anything
            Locale.setDefault(Locale.GERMANY);
            Assertions.assertEquals("12", CsvTableWriter.formatNumber(12.0f));
            Assertions.assertEquals("12", CsvTableWriter.formatNumber(12.0));
            Assertions.assertEquals("-3", CsvTableWriter.formatNumber(-3.0f));
            Assertions.assertEquals("0", CsvTableWriter.formatNumber(0.0f));
            Assertions.assertEquals("0", CsvTableWriter.formatNumber(-0.0f));
            Assertions.assertEquals("0", CsvTableWriter.formatNumber(-0.0));
            Assertions.assertEquals("0.1", CsvTableWriter.formatNumber(0.1f));
            Assertions.assertEquals("0.1", CsvTableWriter.formatNumber(0.1));
            Assertions.assertEquals("2.5", CsvTableWriter.formatNumber(2.5f));
            Assertions.assertEquals("-1.25", CsvTableWriter.formatNumber(-1.25));
            Assertions.assertEquals("0.0001", CsvTableWriter.formatNumber(1.0e-4f));
            Assertions.assertEquals("10000000", CsvTableWriter.formatNumber(1.0e7f));
            Assertions.assertEquals("123456.79", CsvTableWriter.formatNumber(123456.789f));
            Assertions.assertEquals("0.30000000000000004", CsvTableWriter.formatNumber(0.1 + 0.2));
            Assertions.assertEquals("", CsvTableWriter.formatNumber(Float.NaN));
            Assertions.assertEquals("", CsvTableWriter.formatNumber(Double.NaN));
            Assertions.assertEquals("Infinity", CsvTableWriter.formatNumber(Float.POSITIVE_INFINITY));
            Assertions.assertEquals("-Infinity", CsvTableWriter.formatNumber(Double.NEGATIVE_INFINITY));
            Assertions.assertEquals("42", CsvTableWriter.formatNumber(42));
            Assertions.assertEquals("-7", CsvTableWriter.formatNumber(-7L));
            Assertions.assertEquals("1.5", CsvTableWriter.formatNumber(new BigDecimal("1.500")));
            //every float is read back to the same value
            for (float tmpValue : new float[] {0.1f, 1.0f / 3.0f, 3.4028235e38f, 1.4e-45f, 271.07f, -0.006f}) {
                Assertions.assertEquals(tmpValue, Float.parseFloat(CsvTableWriter.formatNumber(tmpValue)));
            }
        } finally {
            Locale.setDefault(tmpDefault);
        }
    }
    //
    /**
     * Tests the formatting of cells: null and NaN as empty cells, the separator and line breaks in a value replaced.
     */
    @Test
    void testFormatCell() {
        CsvTableWriter tmpWriter = new CsvTableWriter(',');
        Assertions.assertEquals("", tmpWriter.formatCell(null));
        Assertions.assertEquals("", tmpWriter.formatCell(Float.NaN));
        Assertions.assertEquals("a_b", tmpWriter.formatCell("a,b"));
        Assertions.assertEquals("a;b", tmpWriter.formatCell("a;b"));
        Assertions.assertEquals("line1__line2_", tmpWriter.formatCell("line1\r\nline2\n"));
        Assertions.assertEquals("true", tmpWriter.formatCell(Boolean.TRUE));
        Assertions.assertEquals("a,,b,3,", tmpWriter.formatRow(Arrays.asList("a", null, "b", 3.0f, Double.NaN)));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new CsvTableWriter('\n'));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new CsvTableWriter(CsvTableWriter.REPLACEMENT_CHAR));
    }
    //
    /**
     * Tests writing a table with every separator option: header first, platform line separators between the lines and
     * none after the last line, separators inside values replaced, numbers formatted, UTF-8 encoding.
     *
     * @param aTempDirectory temporary directory provided by JUnit
     * @throws Exception if the file cannot be written or read
     */
    @Test
    void testWriteWithEverySeparator(@TempDir Path aTempDirectory) throws Exception {
        String tmpLineSeparator = System.lineSeparator();
        for (Exporter.CSVSeparator tmpSeparatorOption : Exporter.CSVSeparator.values()) {
            char tmpSeparator = tmpSeparatorOption.getSeparatorChar();
            CsvTableWriter tmpWriter = new CsvTableWriter(tmpSeparatorOption);
            Assertions.assertEquals(tmpSeparator, tmpWriter.getSeparator());
            Path tmpFile = aTempDirectory.resolve(tmpSeparatorOption.name() + ".csv");
            List<List<?>> tmpRows = List.of(
                    Arrays.asList("Caffeine, natural; from tea\tleaves", "CN1C=NC2=C1C(=O)N(C(=O)N2C)C", 194.19f, 3, Float.NaN),
                    Arrays.asList("Äthanol α", "CCO", 46.0f, 0, null));
            tmpWriter.write(tmpFile, List.of("Name", "SMILES", "MW", "nC count", "XLogP"), tmpRows);
            String tmpContent = Files.readString(tmpFile, StandardCharsets.UTF_8);
            String[] tmpLines = tmpContent.split(tmpLineSeparator, -1);
            Assertions.assertEquals(3, tmpLines.length, tmpSeparatorOption.name());
            Assertions.assertFalse(tmpContent.endsWith(tmpLineSeparator));
            String tmpName = "Caffeine, natural; from tea\tleaves".replace(tmpSeparator, CsvTableWriter.REPLACEMENT_CHAR);
            //the header cell "nC count" contains a space, which is replaced if space is the separator
            Assertions.assertEquals(String.join(String.valueOf(tmpSeparator), "Name", "SMILES", "MW",
                    "nC count".replace(tmpSeparator, CsvTableWriter.REPLACEMENT_CHAR), "XLogP"), tmpLines[0]);
            Assertions.assertEquals(String.join(String.valueOf(tmpSeparator), tmpName, "CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "194.19", "3", ""),
                    tmpLines[1]);
            Assertions.assertEquals(String.join(String.valueOf(tmpSeparator), "Äthanol α".replace(tmpSeparator,
                    CsvTableWriter.REPLACEMENT_CHAR), "CCO", "46", "0", ""), tmpLines[2]);
            //every line has the same number of cells
            for (String tmpLine : tmpLines) {
                Assertions.assertEquals(5, tmpLine.split(String.valueOf(tmpSeparator).replace("|", "\\|"), -1).length, tmpLine);
            }
        }
    }
    //
    /**
     * Tests that errors of the writer are reported as IO exceptions and that an empty table consists of the header.
     *
     * @param aTempDirectory temporary directory provided by JUnit
     * @throws Exception if the table cannot be written
     */
    @Test
    void testErrorsAndEmptyTable(@TempDir Path aTempDirectory) throws Exception {
        CsvTableWriter tmpCsvWriter = new CsvTableWriter(';');
        StringWriter tmpStringWriter = new StringWriter();
        tmpCsvWriter.write(tmpStringWriter, List.of("A", "B"), List.of());
        Assertions.assertEquals("A;B", tmpStringWriter.toString());
        Writer tmpFailingWriter = new Writer() {
            @Override
            public void write(char[] aBuffer, int anOffset, int aLength) throws IOException {
                throw new IOException("disk full");
            }
            @Override
            public void flush() {
                //nothing to flush
            }
            @Override
            public void close() {
                //nothing to close
            }
        };
        Assertions.assertThrows(IOException.class, () -> tmpCsvWriter.write(tmpFailingWriter, List.of("A"), List.of(List.of(1))));
        //a directory cannot be written as file
        Assertions.assertThrows(IOException.class, () -> tmpCsvWriter.write(aTempDirectory, List.of("A"), List.of(List.of(1))));
        Assertions.assertThrows(NullPointerException.class, () -> tmpCsvWriter.write(tmpStringWriter, List.of("A"),
                Arrays.asList(List.of(1), null)));
    }
    //
    /**
     * Tests the cancellation of the writing: cancelled before the start, an existing file is not touched; cancelled
     * between two rows, no partial file remains; the writer variant stops after the rows written so far.
     *
     * @param aTempDirectory temporary directory, provided by JUnit
     * @throws IOException if a file cannot be written or read
     */
    @Test
    void testCancellation(@TempDir Path aTempDirectory) throws IOException {
        CsvTableWriter tmpWriter = new CsvTableWriter(',');
        Path tmpExisting = aTempDirectory.resolve("existing.csv");
        Files.writeString(tmpExisting, "old content", StandardCharsets.UTF_8);
        Assertions.assertThrows(CancellationException.class, () -> tmpWriter.write(tmpExisting, List.of("a"), List.of(List.of(1)), () -> true));
        Assertions.assertEquals("old content", Files.readString(tmpExisting, StandardCharsets.UTF_8));
        //cancelled after the second row
        Path tmpFile = aTempDirectory.resolve("partial.csv");
        List<List<Object>> tmpRows = new ArrayList<>();
        for (int i = 0; i < 100; i++) {
            tmpRows.add(List.of(i, i * 2));
        }
        AtomicInteger tmpQueries = new AtomicInteger();
        Assertions.assertThrows(CancellationException.class, () -> tmpWriter.write(tmpFile, List.of("a", "b"), tmpRows,
                () -> tmpQueries.incrementAndGet() > 3));
        Assertions.assertFalse(Files.exists(tmpFile));
        //not cancelled: complete file
        tmpWriter.write(tmpFile, List.of("a", "b"), tmpRows, () -> false);
        Assertions.assertEquals(101, Files.readAllLines(tmpFile, StandardCharsets.UTF_8).size());
        StringWriter tmpStringWriter = new StringWriter();
        AtomicInteger tmpWriterQueries = new AtomicInteger();
        Assertions.assertThrows(CancellationException.class, () -> tmpWriter.write(tmpStringWriter, List.of("a", "b"), tmpRows,
                () -> tmpWriterQueries.incrementAndGet() > 2));
        Assertions.assertEquals("a,b" + System.lineSeparator() + "0,0" + System.lineSeparator() + "1,2", tmpStringWriter.toString());
    }
    //
    /**
     * Tests that an existing file is replaced only by a complete table (review finding N7): cancelling or a failure while
     * overwriting it leaves it unchanged and no temporary file behind; a complete table replaces it.
     *
     * @param aTempDirectory temporary directory, provided by JUnit
     * @throws IOException if a file cannot be written or read
     */
    @Test
    void testOverwriteOnlyWhenComplete(@TempDir Path aTempDirectory) throws IOException {
        CsvTableWriter tmpWriter = new CsvTableWriter(';');
        Path tmpExisting = aTempDirectory.resolve("existing.csv");
        Files.writeString(tmpExisting, "old content", StandardCharsets.UTF_8);
        List<List<Object>> tmpRows = new ArrayList<>();
        for (int i = 0; i < 50; i++) {
            tmpRows.add(List.of(i));
        }
        //cancelled while overwriting
        AtomicInteger tmpQueries = new AtomicInteger();
        Assertions.assertThrows(CancellationException.class, () -> tmpWriter.write(tmpExisting, List.of("a"), tmpRows,
                () -> tmpQueries.incrementAndGet() > 10));
        Assertions.assertEquals("old content", Files.readString(tmpExisting, StandardCharsets.UTF_8));
        //failed while overwriting: a row that cannot be written
        List<List<Object>> tmpFailingRows = new ArrayList<>(tmpRows);
        tmpFailingRows.add(null);
        Assertions.assertThrows(NullPointerException.class, () -> tmpWriter.write(tmpExisting, List.of("a"), tmpFailingRows, () -> false));
        Assertions.assertEquals("old content", Files.readString(tmpExisting, StandardCharsets.UTF_8));
        try (var tmpFiles = Files.list(aTempDirectory)) {
            Assertions.assertEquals(List.of(tmpExisting), tmpFiles.toList(), "a temporary file was left behind");
        }
        //complete
        tmpWriter.write(tmpExisting, List.of("a"), tmpRows, () -> false);
        List<String> tmpLines = Files.readAllLines(tmpExisting, StandardCharsets.UTF_8);
        Assertions.assertEquals(51, tmpLines.size());
        Assertions.assertEquals("49", tmpLines.getLast());
        Assertions.assertEquals("33.33", CsvTableWriter.formatPercentage(100.0 / 3.0));
        Assertions.assertEquals("", CsvTableWriter.formatPercentage(Double.NaN));
    }
    //
    /**
     * Tests that a written file gets the permissions of a normally created file, not only the owner access of a file of
     * {@link Files#createTempFile(Path, String, String, java.nio.file.attribute.FileAttribute[])}; skipped on a file
     * system without POSIX permissions (e.g. on Windows). The temporary files have unique hidden names in the folder of
     * the destination file and are never put on an existing file.
     *
     * @param aTempDirectory temporary directory, provided by JUnit
     * @throws IOException if a file cannot be written or read
     */
    @Test
    void testPermissionsOfWrittenFile(@TempDir Path aTempDirectory) throws IOException {
        Path tmpTemporaryFile = CsvTableWriter.createTemporaryFile(aTempDirectory, ".table.csv", ".tmp");
        Path tmpOtherTemporaryFile = CsvTableWriter.createTemporaryFile(aTempDirectory, ".table.csv", ".tmp");
        Assertions.assertNotEquals(tmpTemporaryFile, tmpOtherTemporaryFile);
        for (Path tmpFile : List.of(tmpTemporaryFile, tmpOtherTemporaryFile)) {
            Assertions.assertEquals(aTempDirectory, tmpFile.getParent());
            Assertions.assertTrue(tmpFile.getFileName().toString().startsWith(".table.csv"), tmpFile.toString());
            Assertions.assertTrue(tmpFile.getFileName().toString().endsWith(".tmp"), tmpFile.toString());
            Assertions.assertEquals(0L, Files.size(tmpFile));
        }
        Assertions.assertThrows(IllegalArgumentException.class, () -> CsvTableWriter.createTemporaryFile(aTempDirectory, "sub/.x", ".tmp"));
        Assumptions.assumeTrue(aTempDirectory.getFileSystem().supportedFileAttributeViews().contains("posix"),
                "The file system has no POSIX permissions.");
        Set<PosixFilePermission> tmpExpected = Files.getPosixFilePermissions(Files.createFile(aTempDirectory.resolve("reference.csv")));
        Assertions.assertEquals(tmpExpected, Files.getPosixFilePermissions(tmpTemporaryFile));
        Path tmpFile = aTempDirectory.resolve("table.csv");
        new CsvTableWriter(',').write(tmpFile, List.of("a"), List.of(List.of(1)));
        Assertions.assertEquals(tmpExpected, Files.getPosixFilePermissions(tmpFile));
    }
}
