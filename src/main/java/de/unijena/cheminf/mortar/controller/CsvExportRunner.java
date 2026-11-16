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
import javafx.stage.Stage;

import java.io.File;
import java.util.List;
import java.util.Objects;
import java.util.function.BiConsumer;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Runs the CSV export of a table in a background thread, with the conventions of the other exports of MORTAR: the
 * destination is chosen in a file chooser that starts in the recent directory and proposes a file name that does not
 * exist yet (see {@link Exporter#openFileChooserForCsvFile(Stage, String)}), the cells are separated by the character of
 * the CSV separator setting and written by the {@link CsvTableWriter}, and the status bar shows "Exporting" while the
 * export runs and the outcome afterwards. A failure is reported in an alert.
 * <p>
 * Every table or evaluation with a "CSV" button (descriptor table, later the cluster table, the scan and the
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
     * Running or last export task, may be null.
     */
    private Task<Void> exportTask;
    /**
     * Thread of the running or last export, may be null.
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
        Objects.requireNonNull(aFile, "Given file is null.");
        Objects.requireNonNull(aHeader, "Given header is null.");
        Objects.requireNonNull(aRows, "Given rows are null.");
        if (this.isRunning.get()) {
            return false;
        }
        CsvTableWriter tmpWriter = new CsvTableWriter(this.settingsContainer.getCsvExportSeparatorSettingCharacter());
        Task<Void> tmpTask = new Task<>() {
            @Override
            protected Void call() throws Exception {
                tmpWriter.write(aFile.toPath(), aHeader, aRows);
                return null;
            }
        };
        Thread tmpThread = new Thread(tmpTask);
        tmpTask.setOnSucceeded(anEvent -> {
            this.isRunning.set(false);
            this.statusBarUpdater.accept(tmpThread, Message.get("Status.finished"));
            CsvExportRunner.LOGGER.log(Level.INFO, "CSV export to {0} finished.", aFile.getAbsolutePath());
        });
        tmpTask.setOnCancelled(anEvent -> {
            this.isRunning.set(false);
            this.statusBarUpdater.accept(tmpThread, Message.get("Status.canceled"));
            CsvExportRunner.LOGGER.log(Level.INFO, "CSV export cancelled.");
        });
        tmpTask.setOnFailed(anEvent -> {
            this.isRunning.set(false);
            this.statusBarUpdater.accept(tmpThread, Message.get("Status.failed"));
            Throwable tmpCause = tmpTask.getException();
            CsvExportRunner.LOGGER.log(Level.WARNING, String.valueOf(tmpCause), tmpCause);
            GuiUtil.guiExceptionAlert(Message.get("Error.ExceptionAlert.Title"),
                    Message.get("CsvExportRunner.Error.header"),
                    String.format(Message.get("CsvExportRunner.Error.content"), aFile.getAbsolutePath()),
                    tmpCause instanceof Exception tmpException ? tmpException : new Exception(tmpCause));
        });
        this.exportTask = tmpTask;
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
     * Cancels a running export; the file may then be incomplete.
     */
    public void cancel() {
        if (this.isRunning.get() && this.exportTask != null) {
            this.exportTask.cancel(true);
            this.exportThread.interrupt();
        }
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
}
