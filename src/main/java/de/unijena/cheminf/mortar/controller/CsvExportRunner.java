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

package de.unijena.cheminf.mortar.controller;

import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.io.CsvTableWriter;
import de.unijena.cheminf.mortar.model.io.Exporter;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;
import de.unijena.cheminf.mortar.model.util.LogUtil;

import javafx.beans.property.ReadOnlyBooleanProperty;
import javafx.beans.property.ReadOnlyBooleanWrapper;
import javafx.concurrent.Task;
import javafx.scene.control.ButtonType;
import javafx.stage.Stage;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Objects;
import java.util.concurrent.CancellationException;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.function.BiConsumer;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Runs the CSV export of a table in a background thread, with the conventions of the other exports of MORTAR: the
 * destination is chosen in a file chooser that starts in the recent directory and proposes a file name that does not
 * exist yet (see {@link Exporter#openFileChooserForCsvFile(Stage, String)}), the cells are separated by the character of
 * the CSV separator setting and written by the {@link CsvTableWriter}, and the status bar shows "Exporting" while the
 * export runs and the outcome afterwards. A failure is reported in an alert. A running export can be cancelled (see
 * {@link #cancel()}): the writing stops before the next row; the tables are written to temporary files that replace the
 * files of the export only when all tables are complete, so a cancelled or failed export leaves no partial file and
 * changes no existing file; the status bar says "Canceled" only if the export was really stopped, not if it had finished
 * in the meantime.
 * <p>
 * Every table or evaluation with a "CSV" button (descriptor table, cluster table, parameter scan and descriptor
 * histogram) uses an instance of this class; only the header and the rows differ. One instance runs one export at a
 * time, see {@link #isRunningProperty()}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class CsvExportRunner {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(CsvExportRunner.class.getName());
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Stage that owns the file chooser.
     */
    private final Stage ownerStage;
    /**
     * Global settings with the CSV separator and the recent directory.
     */
    private final SettingsContainer settingsContainer;
    /**
     * Updates the status bar of the main view when the export thread starts and ends.
     */
    private final BiConsumer<Thread, String> statusBarUpdater;
    /**
     * True while an export runs.
     */
    private final ReadOnlyBooleanWrapper isRunning;
    //</editor-fold>
    //
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * Cancellation flag of the running or last export, may be null.
     */
    private AtomicBoolean exportCancelledFlag;
    /**
     * Thread of the running or last export, null before the first export.
     */
    private Thread exportThread;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor.
     *
     * @param anOwnerStage stage that owns the file chooser
     * @param aSettingsContainer global settings with the CSV separator and the recent directory
     * @param aStatusBarUpdater updates the status bar of the main view with a thread that starts or ends and the message
     *                          to show
     * @throws NullPointerException if a parameter is null
     */
    public CsvExportRunner(Stage anOwnerStage, SettingsContainer aSettingsContainer, BiConsumer<Thread, String> aStatusBarUpdater)
            throws NullPointerException {
        this.ownerStage = Objects.requireNonNull(anOwnerStage, "Given owner stage is null.");
        this.settingsContainer = Objects.requireNonNull(aSettingsContainer, "Given settings container is null.");
        this.statusBarUpdater = Objects.requireNonNull(aStatusBarUpdater, "Given status bar updater is null.");
        this.isRunning = new ReadOnlyBooleanWrapper(this, "isRunning", false);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Asks for the destination file and writes the given table to it in a background thread. Nothing happens if an
     * export of this instance is still running or the file chooser is cancelled. The rows are iterated in the background
     * thread, so they must not depend on data that is changed in the meantime (e.g. a copy of a list or an immutable
     * matrix).
     *
     * @param aFileNameProposal proposed file name without extension
     * @param aHeader header row
     * @param aRows rows of cells
     * @return true if the export was started
     * @throws NullPointerException if a parameter is null
     */
    public boolean export(String aFileNameProposal, List<String> aHeader, Iterable<? extends List<?>> aRows) throws NullPointerException {
        Objects.requireNonNull(aFileNameProposal, "Given file name proposal is null.");
        Objects.requireNonNull(aHeader, "Given header is null.");
        Objects.requireNonNull(aRows, "Given rows are null.");
        if (this.isRunning.get()) {
            return false;
        }
        File tmpFile = new Exporter(this.settingsContainer).openFileChooserForCsvFile(this.ownerStage, aFileNameProposal);
        if (tmpFile == null) {
            return false;
        }
        return this.export(tmpFile, aHeader, aRows);
    }
    //
    /**
     * Writes the given table to the given file in a background thread, without file chooser. Nothing happens if an
     * export of this instance is still running.
     *
     * @param aFile destination file; created or truncated
     * @param aHeader header row
     * @param aRows rows of cells, see {@link #export(String, List, Iterable)}
     * @return true if the export was started
     * @throws NullPointerException if a parameter is null
     */
    public boolean export(File aFile, List<String> aHeader, Iterable<? extends List<?>> aRows) throws NullPointerException {
        return this.exportTables(aFile, List.of(new Table("", aHeader, aRows)));
    }
    //
    /**
     * Asks for the destination file of the first of the given tables and writes all tables in one background thread,
     * e.g. the cluster table and the molecule table of a clustering: the first table is written to the chosen file, every
     * further table to a file whose name is the chosen name with the suffix of the table inserted before the extension
     * (e.g. "Clustering_molecules.csv" for "Clustering.csv" and the suffix "_molecules"). The file chooser asks before
     * the chosen file is replaced; if a file of a further table exists, one confirmation names it (or them) before
     * anything is written, see {@link #confirmAndExportTables(File, List)}. The status bar names all written files at the
     * end. Nothing happens if an export of this instance is still running, the file chooser is cancelled or the
     * replacement is not confirmed.
     *
     * @param aFileNameProposal proposed file name of the first table without extension
     * @param aTableList tables; the suffix of the first one is ignored
     * @return true if the export was started
     * @throws NullPointerException if a parameter or a table is null
     * @throws IllegalArgumentException if no table is given
     */
    public boolean exportTables(String aFileNameProposal, List<Table> aTableList) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aFileNameProposal, "Given file name proposal is null.");
        CsvExportRunner.checkTables(aTableList);
        if (this.isRunning.get()) {
            return false;
        }
        File tmpFile = new Exporter(this.settingsContainer).openFileChooserForCsvFile(this.ownerStage, aFileNameProposal);
        if (tmpFile == null) {
            return false;
        }
        return this.confirmAndExportTables(tmpFile, aTableList);
    }
    //
    /**
     * Asks once before existing files of the further tables (see {@link #getExistingFurtherFiles(File, List)}) are
     * replaced, naming them, and writes the tables if there are none or the replacement is confirmed; the chosen first
     * file was already confirmed by the file chooser.
     *
     * @param aFirstFile chosen destination file of the first table
     * @param aTableList tables
     * @return true if the export was started
     * @throws NullPointerException if a parameter or a table is null
     * @throws IllegalArgumentException if no table is given
     */
    boolean confirmAndExportTables(File aFirstFile, List<Table> aTableList) throws NullPointerException, IllegalArgumentException {
        List<File> tmpExistingFiles = CsvExportRunner.getExistingFurtherFiles(aFirstFile, aTableList);
        if (!tmpExistingFiles.isEmpty()) {
            ButtonType tmpAnswer = GuiUtil.guiConfirmationAlert(Message.get("CsvExportRunner.replaceFurtherFiles.title"),
                    String.format(Message.get(tmpExistingFiles.size() == 1 ? "CsvExportRunner.replaceFurtherFile.header"
                            : "CsvExportRunner.replaceFurtherFiles.header"),
                            String.join(", ", tmpExistingFiles.stream().map(File::getName).toList())),
                    String.format(Message.get("CsvExportRunner.replaceFurtherFiles.content"), aFirstFile.getName()));
            if (tmpAnswer != ButtonType.OK) {
                CsvExportRunner.LOGGER.log(Level.INFO, "CSV export not started, replacing {0} was not confirmed.", tmpExistingFiles);
                return false;
            }
        }
        return this.exportTables(aFirstFile, aTableList);
    }
    //
    /**
     * Writes the given tables in one background thread without file chooser, see {@link #exportTables(String, List)}.
     *
     * @param aFirstFile destination file of the first table; created or truncated
     * @param aTableList tables; the suffix of the first one is ignored
     * @return true if the export was started
     * @throws NullPointerException if a parameter or a table is null
     * @throws IllegalArgumentException if no table is given
     */
    public boolean exportTables(File aFirstFile, List<Table> aTableList) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aFirstFile, "Given file is null.");
        CsvExportRunner.checkTables(aTableList);
        if (this.isRunning.get()) {
            return false;
        }
        List<Table> tmpTables = List.copyOf(aTableList);
        List<File> tmpFiles = new ArrayList<>(tmpTables.size());
        tmpFiles.add(aFirstFile);
        for (int i = 1; i < tmpTables.size(); i++) {
            tmpFiles.add(CsvExportRunner.getFileWithSuffix(aFirstFile, tmpTables.get(i).fileNameSuffix()));
        }
        CsvTableWriter tmpWriter = new CsvTableWriter(this.settingsContainer.getCsvExportSeparatorSettingCharacter());
        AtomicBoolean tmpIsCancelled = new AtomicBoolean(false);
        Task<Void> tmpTask = new Task<>() {
            @Override
            protected Void call() throws Exception {
                //all tables are written to temporary files first and replace the files only when all are complete, so that a
                // cancelled or failed export changes no existing file
                List<Path> tmpTemporaryFiles = new ArrayList<>(tmpTables.size());
                try {
                    for (int i = 0; i < tmpTables.size(); i++) {
                        tmpTemporaryFiles.add(tmpWriter.writeTemporaryFile(tmpFiles.get(i).toPath(), tmpTables.get(i).header(),
                                tmpTables.get(i).rows(), tmpIsCancelled::get));
                    }
                } catch (IOException | RuntimeException anException) {
                    for (Path tmpTemporaryFile : tmpTemporaryFiles) {
                        Files.deleteIfExists(tmpTemporaryFile);
                    }
                    throw anException;
                }
                for (int i = 0; i < tmpTables.size(); i++) {
                    CsvTableWriter.moveIntoPlace(tmpTemporaryFiles.get(i), tmpFiles.get(i).toPath());
                }
                return null;
            }
        };
        Thread tmpThread = new Thread(tmpTask);
        tmpTask.setOnSucceeded(anEvent -> {
            this.isRunning.set(false);
            this.statusBarUpdater.accept(tmpThread, tmpFiles.size() == 1 ? Message.get("Status.finished")
                    : String.format(Message.get("CsvExportRunner.finishedFiles"),
                            String.join(", ", tmpFiles.stream().map(File::getName).toList())));
            CsvExportRunner.LOGGER.log(Level.INFO, "CSV export to {0} finished.", tmpFiles);
        });
        tmpTask.setOnFailed(anEvent -> {
            this.isRunning.set(false);
            Throwable tmpCause = tmpTask.getException();
            if (tmpCause instanceof CancellationException) {
                //stopped by cancel(), the existing files are unchanged
                this.statusBarUpdater.accept(tmpThread, Message.get("Status.canceled"));
                CsvExportRunner.LOGGER.log(Level.INFO, "CSV export to {0} cancelled, no file was changed.", tmpFiles);
                return;
            }
            this.statusBarUpdater.accept(tmpThread, Message.get("Status.failed"));
            CsvExportRunner.LOGGER.log(Level.WARNING, String.valueOf(tmpCause), tmpCause);
            GuiUtil.guiExceptionAlert(Message.get("Error.ExceptionAlert.Title"),
                    Message.get("CsvExportRunner.Error.header"),
                    String.format(Message.get("CsvExportRunner.Error.content"),
                            String.join(", ", tmpFiles.stream().map(File::getAbsolutePath).toList())),
                    tmpCause instanceof Exception tmpException ? tmpException : new Exception(tmpCause));
        });
        this.exportCancelledFlag = tmpIsCancelled;
        this.exportThread = tmpThread;
        //the name of the export thread, so that the status bar shows "Exporting" while it runs
        tmpThread.setName(MainViewController.ThreadType.EXPORT_THREAD.getThreadName());
        tmpThread.setUncaughtExceptionHandler(LogUtil.getUncaughtExceptionHandler());
        tmpThread.setDaemon(false);
        tmpThread.setPriority(Thread.currentThread().getPriority() - 2); //magic number, as for the other exports
        this.isRunning.set(true);
        this.statusBarUpdater.accept(tmpThread, Message.get("Status.exporting"));
        tmpThread.start();
        return true;
    }
    //
    /**
     * Cancels a running export: the writing stops before the next row, its temporary files are deleted and no file of the
     * export is changed, see the class description. The thread is not interrupted, since an interrupt would close the file channel during a write
     * and end the export with an I/O error instead.
     */
    public void cancel() {
        if (this.isRunning.get() && this.exportCancelledFlag != null) {
            this.exportCancelledFlag.set(true);
        }
    }
    //
    /**
     * Cancels a running export, see {@link #cancel()}, and returns its thread, so that the caller can wait until the
     * thread has deleted its temporary files, e.g. before the application exits.
     *
     * @return thread of the export if it is still alive, otherwise null
     */
    public Thread cancelAndGetThread() {
        this.cancel();
        Thread tmpThread = this.exportThread;
        return tmpThread != null && tmpThread.isAlive() ? tmpThread : null;
    }
    //
    /**
     * Returns the property that is true while an export of this instance runs, e.g. to disable its button.
     *
     * @return read-only property
     */
    public ReadOnlyBooleanProperty isRunningProperty() {
        return this.isRunning.getReadOnlyProperty();
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Returns the file in the directory of the given file whose name is the name of the given file with the given suffix
     * inserted before the extension, e.g. "Clustering_molecules.csv" for "Clustering.csv" and "_molecules"; a name
     * without extension gets the suffix at its end.
     *
     * @param aFile file
     * @param aSuffix suffix
     * @return file with the suffix
     * @throws NullPointerException if a parameter is null
     */
    public static File getFileWithSuffix(File aFile, String aSuffix) throws NullPointerException {
        Objects.requireNonNull(aFile, "Given file is null.");
        Objects.requireNonNull(aSuffix, "Given suffix is null.");
        String tmpName = aFile.getName();
        int tmpDotIndex = tmpName.lastIndexOf('.');
        String tmpNewName = tmpDotIndex > 0
                ? tmpName.substring(0, tmpDotIndex) + aSuffix + tmpName.substring(tmpDotIndex)
                : tmpName + aSuffix;
        return new File(aFile.getAbsoluteFile().getParentFile(), tmpNewName);
    }
    //
    /**
     * Returns the files of the further tables (all but the first) of an export to the given first file that exist
     * already, see {@link #getFileWithSuffix(File, String)}.
     *
     * @param aFirstFile destination file of the first table
     * @param aTableList tables
     * @return existing files in the order of the tables, empty if there is none
     * @throws NullPointerException if a parameter or a table is null
     * @throws IllegalArgumentException if no table is given
     */
    public static List<File> getExistingFurtherFiles(File aFirstFile, List<Table> aTableList) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aFirstFile, "Given file is null.");
        CsvExportRunner.checkTables(aTableList);
        List<File> tmpExistingFiles = new ArrayList<>(aTableList.size());
        for (int i = 1; i < aTableList.size(); i++) {
            File tmpFile = CsvExportRunner.getFileWithSuffix(aFirstFile, aTableList.get(i).fileNameSuffix());
            if (tmpFile.exists()) {
                tmpExistingFiles.add(tmpFile);
            }
        }
        return tmpExistingFiles;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Checks that the given list contains at least one table and no null.
     *
     * @param aTableList tables
     * @throws NullPointerException if the list or a table is null
     * @throws IllegalArgumentException if the list is empty
     */
    private static void checkTables(List<Table> aTableList) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aTableList, "Given table list is null.");
        if (aTableList.isEmpty()) {
            throw new IllegalArgumentException("No table given.");
        }
        for (Table tmpTable : aTableList) {
            Objects.requireNonNull(tmpTable, "A given table is null.");
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="Record Table" defaultstate="collapsed">
    /**
     * A table of a CSV export with several files, see {@link #exportTables(String, List)}.
     *
     * @param fileNameSuffix suffix of the file name of the table, inserted before the extension; ignored for the first
     *                       table
     * @param header header row
     * @param rows rows of cells, iterated in the background thread, see {@link #export(String, List, Iterable)}
     */
    public record Table(String fileNameSuffix, List<String> header, Iterable<? extends List<?>> rows) {
        /**
         * Constructor, checks the parameters.
         *
         * @param fileNameSuffix suffix of the file name
         * @param header header row
         * @param rows rows of cells
         * @throws NullPointerException if a parameter is null
         */
        public Table {
            Objects.requireNonNull(fileNameSuffix, "Given file name suffix is null.");
            Objects.requireNonNull(header, "Given header is null.");
            Objects.requireNonNull(rows, "Given rows are null.");
        }
    }
    //</editor-fold>
}
