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

import de.unijena.cheminf.mortar.configuration.IConfiguration;
import de.unijena.cheminf.mortar.gui.util.ClusteringTableUtil;
import de.unijena.cheminf.mortar.gui.util.GuiDefinitions;
import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.gui.views.ParameterScanView;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusteringInputException;
import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.clustering.ParameterScan;
import de.unijena.cheminf.mortar.model.clustering.ParameterScanTask;
import de.unijena.cheminf.mortar.model.clustering.algorithm.ResolutionScale;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;

import javafx.application.Platform;
import javafx.beans.binding.Bindings;
import javafx.beans.property.SimpleBooleanProperty;
import javafx.beans.value.ObservableBooleanValue;
import javafx.collections.FXCollections;
import javafx.collections.ObservableList;
import javafx.concurrent.Task;
import javafx.scene.Scene;
import javafx.scene.control.Alert;
import javafx.scene.control.TextFormatter;
import javafx.scene.image.Image;
import javafx.stage.Modality;
import javafx.stage.Stage;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;
import java.util.Objects;
import java.util.function.BiConsumer;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Controls the window "Parameter Scan" of a clustering tab (see {@link ClusteringTabController} and
 * {@link ParameterScanView}): the two methods of {@link ParameterScan}, the range scan (from, to, step; defaults from the
 * {@link ResolutionScale} of the run) and the search for a wanted number of clusters, fill one table, row by row while
 * the scan runs. The scan clusters the prepared matrix of the current run of the tab again, with its algorithm and
 * settings; it runs as the one background job of the {@link ClusteringViewController} (status bar, other clustering
 * buttons disabled, "Cancel" here or in the tab). A cancelled scan keeps the finished rows. At the end of a target
 * search, the best row is selected and a line states whether the target was hit exactly. Finished rows appear as
 * soon as their clustering is finished (also during a parallel range scan), at their place in the order of the
 * resolution (or of the sort column chosen by the user). A scan takes results the run keeps (e.g. from "Finer") without
 * clustering again and adds new ones at the steps of the scale, so afterwards the availability of "Finer" and "Coarser"
 * of the tab is updated.
 * <p>
 * "Use" takes the clustering of the selected row into the clustering tab ({@link ClusteringRun#withResult}) without
 * clustering again; the window stays open, so that further rows can be tried. "CSV" exports the rows in the order of
 * the resolution with the header and rows of {@link ParameterScan#getCsvHeader(ResolutionScale)}. Ctrl+C or the context
 * menu of the table copies the text of the selected cell as shown.
 * <p>
 * The window is not modal: "Use" changes the tab, and the user should be able to look at the changed tab, its overview
 * and histogram, and come back to try another row without reopening the window and scanning again. It belongs to its
 * tab: at most one per tab, closed when the tab is removed (import, "Clear") and with the application. If the tab is
 * clustered again (another prepared matrix), the rows of the previous clustering are removed, since they could not be
 * used for the new one; "Finer", "Coarser" and "Use" keep the matrix and the rows.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ParameterScanViewController {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(ParameterScanViewController.class.getName());
    /**
     * Initial width of the window.
     */
    private static final double WIDTH = 940.0;
    /**
     * Initial height of the window.
     */
    private static final double HEIGHT = 600.0;
    /**
     * Minimum width of the window.
     */
    private static final double MINIMUM_WIDTH = 720.0;
    /**
     * Minimum height of the window.
     */
    private static final double MINIMUM_HEIGHT = 420.0;
    /**
     * Proposed file name (without extension) of the CSV export, followed by the source.
     */
    private static final String CSV_FILE_NAME = "ParameterScan";
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Controller of the clustering part of the main view, which runs the job.
     */
    private final ClusteringViewController clusteringViewController;
    /**
     * Controller of the clustering tab the window belongs to.
     */
    private final ClusteringTabController tabController;
    /**
     * Main stage, owner of the window.
     */
    private final Stage mainStage;
    /**
     * Name of the source of the clustering tab, in the window title.
     */
    private final String sourceDisplayName;
    /**
     * Rows of the table.
     */
    private final ObservableList<ParameterScan.ScanEntry> entryList;
    /**
     * True while a scan of this window runs.
     */
    private final SimpleBooleanProperty isScanRunning;
    //</editor-fold>
    //
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * Window, null if not shown.
     */
    private Stage stage;
    /**
     * View of the window.
     */
    private ParameterScanView view;
    /**
     * CSV export of the table, owned by the window.
     */
    private CsvExportRunner csvExportRunner;
    /**
     * Run whose prepared matrix the rows of the table belong to, null if the table is empty.
     */
    private ClusteringRun scannedRun;
    /**
     * Running scan job of this window, null if none.
     */
    private Task<Object> scanJob;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor; the window is shown by {@link #show()}.
     *
     * @param aClusteringViewController controller of the clustering part of the main view
     * @param aTabController controller of the clustering tab
     * @param aMainStage main stage, owner of the window
     * @param aSourceDisplayName name of the source of the tab
     * @throws NullPointerException if a parameter is null
     */
    public ParameterScanViewController(ClusteringViewController aClusteringViewController, ClusteringTabController aTabController,
                                       Stage aMainStage, String aSourceDisplayName) throws NullPointerException {
        this.clusteringViewController = Objects.requireNonNull(aClusteringViewController, "Given clustering view controller is null.");
        this.tabController = Objects.requireNonNull(aTabController, "Given tab controller is null.");
        this.mainStage = Objects.requireNonNull(aMainStage, "Given main stage is null.");
        this.sourceDisplayName = Objects.requireNonNull(aSourceDisplayName, "Given source display name is null.");
        this.entryList = FXCollections.observableArrayList();
        this.isScanRunning = new SimpleBooleanProperty(this, "isScanRunning", false);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Creates and shows the window with the defaults of the resolution scale of the current run of the tab and its
     * number of clusters as target. Nothing happens if the window is shown or the tab has no run.
     */
    public void show() {
        ClusteringRun tmpRun = this.tabController.getRun();
        if (this.stage != null || tmpRun == null) {
            return;
        }
        ResolutionScale tmpScale = tmpRun.getResolutionScale();
        this.stage = new Stage();
        this.stage.initOwner(this.mainStage);
        //not modal, see the class description
        this.stage.initModality(Modality.NONE);
        this.stage.setTitle(String.format(Message.get("ParameterScanView.title"), this.sourceDisplayName));
        this.stage.setMinWidth(ParameterScanViewController.MINIMUM_WIDTH);
        this.stage.setMinHeight(ParameterScanViewController.MINIMUM_HEIGHT);
        IConfiguration tmpConfiguration = this.clusteringViewController.getConfiguration();
        String tmpIconURL = this.getClass().getClassLoader().getResource(tmpConfiguration.getProperty("mortar.imagesFolder")
                + tmpConfiguration.getProperty("mortar.logo.icon.name")).toExternalForm();
        this.stage.getIcons().add(new Image(tmpIconURL));
        this.view = new ParameterScanView(tmpScale);
        SettingsContainer tmpSettingsContainer = this.clusteringViewController.getSettingsContainer();
        BiConsumer<Thread, String> tmpStatusBarUpdater = this.clusteringViewController.getStatusBarUpdater();
        this.csvExportRunner = new CsvExportRunner(this.stage, tmpSettingsContainer, tmpStatusBarUpdater);
        //defaults
        this.view.getFromTextField().setText(tmpScale.formatValue(tmpScale.getScanStart()));
        this.view.getToTextField().setText(tmpScale.formatValue(tmpScale.getScanEnd()));
        this.view.getStepTextField().setText(tmpScale.formatValue(tmpScale.getStepSize()));
        this.view.getTargetTextField().setTextFormatter(new TextFormatter<>(GuiUtil.getStringToIntegerConverter(),
                Math.max(1, tmpRun.getResult().getNumberOfClusters()), GuiUtil.getPositiveIntegerFilter(false)));
        this.view.getMessageLabel().setText(Message.get("ParameterScanView.message.initial"));
        this.view.getTableView().setItems(this.entryList);
        //actions
        ObservableBooleanValue tmpActionsBlocked = this.clusteringViewController.createActionsBlockedBinding();
        this.view.getRangeScanButton().disableProperty().bind(Bindings.createBooleanBinding(tmpActionsBlocked::get, tmpActionsBlocked));
        this.view.getTargetSearchButton().disableProperty().bind(Bindings.createBooleanBinding(tmpActionsBlocked::get, tmpActionsBlocked));
        this.view.getRangeScanButton().setOnAction(anEvent -> this.startRangeScan());
        this.view.getTargetSearchButton().setOnAction(anEvent -> this.startTargetSearch());
        this.view.getUseButton().disableProperty().bind(Bindings.createBooleanBinding(tmpActionsBlocked::get, tmpActionsBlocked)
                .or(this.view.getTableView().getSelectionModel().selectedItemProperty().isNull()));
        this.view.getUseButton().setOnAction(anEvent -> this.useSelectedEntry());
        this.view.getCsvButton().disableProperty().bind(Bindings.isEmpty(this.entryList).or(this.isScanRunning)
                .or(this.csvExportRunner.isRunningProperty()));
        this.view.getCsvButton().setOnAction(anEvent -> this.exportCsv());
        this.view.getCancelButton().visibleProperty().bind(this.isScanRunning);
        this.view.getCancelButton().setOnAction(anEvent -> this.cancelScan());
        this.view.getCloseButton().setOnAction(anEvent -> this.close());
        this.view.getTableView().setOnMouseClicked(anEvent -> {
            if (anEvent.getClickCount() == 2 && !this.view.getUseButton().isDisabled()) {
                this.useSelectedEntry();
            }
        });
        this.view.getCopyMenuItem().setOnAction(anEvent -> ClusteringTableUtil.copySelectedCellText(this.view.getTableView(),
                this.view::getCellText));
        this.view.getTableView().setOnKeyPressed(anEvent -> {
            if (GuiDefinitions.KEY_CODE_COPY.match(anEvent)) {
                ClusteringTableUtil.copySelectedCellText(this.view.getTableView(), this.view::getCellText);
            }
        });
        this.stage.setOnHidden(anEvent -> this.dispose());
        this.stage.setScene(new Scene(this.view, ParameterScanViewController.WIDTH, ParameterScanViewController.HEIGHT));
        this.stage.show();
    }
    //
    /**
     * Returns whether the window is showing.
     *
     * @return true if shown
     */
    public boolean isShowing() {
        return this.stage != null && this.stage.isShowing();
    }
    //
    /**
     * Brings the window to the front.
     */
    public void toFront() {
        if (this.stage != null) {
            this.stage.setIconified(false);
            this.stage.toFront();
            this.stage.requestFocus();
        }
    }
    //
    /**
     * Closes the window; a running scan of the window is cancelled.
     */
    public void close() {
        if (this.stage != null) {
            //the stage calls dispose() when hidden
            this.stage.close();
        }
        this.dispose();
    }
    //
    /**
     * Starts the range scan with the values of the fields. Invalid input is reported in a message; nothing is started
     * if a job runs.
     *
     * @return true if the scan was started
     */
    public boolean startRangeScan() {
        ClusteringRun tmpRun = this.tabController.getRun();
        if (this.view == null || tmpRun == null || this.clusteringViewController.isJobRunning()) {
            return false;
        }
        ParameterScanTask<ParameterScan.RangeScanResult> tmpTask;
        try {
            tmpTask = this.clusteringViewController.getClusteringService().createRangeScanTask(tmpRun,
                    ParameterScanViewController.parseValue(this.view.getFromTextField().getText()),
                    ParameterScanViewController.parseValue(this.view.getToTextField().getText()),
                    ParameterScanViewController.parseValue(this.view.getStepTextField().getText()));
        } catch (IllegalArgumentException anException) {
            this.showInvalidInput(anException.getMessage());
            return false;
        }
        this.startScan(tmpRun, tmpTask, String.format(Message.get("ParameterScanView.message.rangeRunning"),
                tmpTask.getMaximumNumberOfClusterings()));
        return true;
    }
    //
    /**
     * Starts the search for the wanted number of clusters of the field. Invalid input is reported in a message; nothing
     * is started if a job runs.
     *
     * @return true if the search was started
     */
    public boolean startTargetSearch() {
        ClusteringRun tmpRun = this.tabController.getRun();
        if (this.view == null || tmpRun == null || this.clusteringViewController.isJobRunning()) {
            return false;
        }
        ParameterScanTask<ParameterScan.TargetSearchResult> tmpTask;
        try {
            int tmpTarget = ParameterScanViewController.parseTarget(this.view.getTargetTextField().getText());
            tmpTask = this.clusteringViewController.getClusteringService().createTargetSearchTask(tmpRun, tmpTarget);
        } catch (IllegalArgumentException anException) {
            this.showInvalidInput(anException.getMessage());
            return false;
        }
        this.startScan(tmpRun, tmpTask, String.format(Message.get("ParameterScanView.message.targetRunning"),
                tmpTask.getMaximumNumberOfClusterings()));
        return true;
    }
    //
    /**
     * Cancels the running scan of this window; the finished rows stay.
     */
    public void cancelScan() {
        if (this.scanJob != null && this.clusteringViewController.isCurrentJob(this.scanJob)) {
            this.clusteringViewController.cancelJob();
        }
    }
    //
    /**
     * Takes the clustering of the selected row into the clustering tab without clustering again, see
     * {@link ClusteringRun#withResult}, and selects the tab; the window stays open.
     *
     * @return true if a clustering was taken over
     */
    public boolean useSelectedEntry() {
        if (this.view == null || this.scannedRun == null || this.clusteringViewController.isJobRunning()) {
            return false;
        }
        ParameterScan.ScanEntry tmpEntry = this.view.getTableView().getSelectionModel().getSelectedItem();
        if (tmpEntry == null) {
            return false;
        }
        this.tabController.showRun(this.scannedRun.withResult(tmpEntry.result()));
        if (this.tabController.getTab().getTabPane() != null) {
            this.tabController.getTab().getTabPane().getSelectionModel().select(this.tabController.getTab());
        }
        this.view.getMessageLabel().setText(String.format(Message.get("ParameterScanView.message.used"),
                this.scannedRun.getResolutionScale().getParameterDisplayName(),
                this.scannedRun.getResolutionScale().formatValue(tmpEntry.resolution()), tmpEntry.numberOfClusters()));
        return true;
    }
    //
    /**
     * Removes the rows if the given new run of the tab has another prepared matrix than the scanned run (the tab was
     * clustered again), since they cannot be used for it; called by the tab when it shows a new run.
     *
     * @param aRun new run of the tab
     */
    public void onRunChanged(ClusteringRun aRun) {
        if (this.view == null || this.scannedRun == null || aRun == null || aRun.getPreparedMatrix() == this.scannedRun.getPreparedMatrix()) {
            return;
        }
        this.entryList.clear();
        this.scannedRun = null;
        this.view.getMessageLabel().setText(Message.get("ParameterScanView.message.runReplaced"));
    }
    //
    /**
     * Returns the window.
     *
     * @return stage, null if not shown
     */
    public Stage getStage() {
        return this.stage;
    }
    //
    /**
     * Returns the view.
     *
     * @return view, null if not shown
     */
    public ParameterScanView getView() {
        return this.view;
    }
    //
    /**
     * Returns the rows of the table.
     *
     * @return observable list of entries
     */
    public ObservableList<ParameterScan.ScanEntry> getEntryList() {
        return this.entryList;
    }
    //
    /**
     * Returns the CSV export runner of the window.
     *
     * @return CSV export runner, null before the window was shown
     */
    public CsvExportRunner getCsvExportRunner() {
        return this.csvExportRunner;
    }
    //
    /**
     * Returns whether a scan of this window runs.
     *
     * @return true while a scan runs
     */
    public boolean isScanRunning() {
        return this.isScanRunning.get();
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Returns the index at which the given entry is inserted into the given list of entries in ascending order of the
     * resolution, after the entries with the same resolution.
     *
     * @param anEntryList entries in ascending order of the resolution
     * @param anEntry entry to insert
     * @return insertion index
     */
    public static int getInsertionIndex(List<ParameterScan.ScanEntry> anEntryList, ParameterScan.ScanEntry anEntry) {
        int tmpLow = 0;
        int tmpHigh = anEntryList.size();
        while (tmpLow < tmpHigh) {
            int tmpMiddle = (tmpLow + tmpHigh) >>> 1;
            if (anEntryList.get(tmpMiddle).resolution() <= anEntry.resolution()) {
                tmpLow = tmpMiddle + 1;
            } else {
                tmpHigh = tmpMiddle;
            }
        }
        return tmpLow;
    }
    //
    /**
     * Parses a value of the range typed by the user; a comma is read as decimal point.
     *
     * @param aText text
     * @return value
     * @throws IllegalArgumentException with a message for the user if the text is not a number
     */
    public static double parseValue(String aText) throws IllegalArgumentException {
        String tmpText = aText == null ? "" : aText.trim().replace(',', '.');
        try {
            double tmpValue = Double.parseDouble(tmpText);
            if (!Double.isFinite(tmpValue)) {
                throw new NumberFormatException();
            }
            return tmpValue;
        } catch (NumberFormatException anException) {
            throw new IllegalArgumentException(String.format(Message.get("ParameterScanView.invalidNumber"), tmpText));
        }
    }
    //
    /**
     * Parses the wanted number of clusters typed by the user.
     *
     * @param aText text
     * @return number, at least 1
     * @throws IllegalArgumentException with a message for the user if the text is not a whole number of at least 1
     */
    public static int parseTarget(String aText) throws IllegalArgumentException {
        String tmpText = aText == null ? "" : aText.trim();
        try {
            int tmpValue = Integer.parseInt(tmpText);
            if (tmpValue < 1) {
                throw new NumberFormatException();
            }
            return tmpValue;
        } catch (NumberFormatException anException) {
            throw new IllegalArgumentException(Message.get("ParameterScan.invalidTarget.text"));
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Starts the given scan of the given run as job of the {@link ClusteringViewController}: the table is cleared and
     * filled with every finished entry; at the end, the table is set to the entries of the result (range scan in the
     * order of the values, target search in the order of the resolution) and the outcome is stated.
     *
     * @param aRun scanned run
     * @param aScanTask scan task
     * @param aRunningMessage message shown while the scan runs
     */
    private void startScan(ClusteringRun aRun, ParameterScanTask<?> aScanTask, String aRunningMessage) {
        this.entryList.clear();
        this.scannedRun = aRun;
        this.view.getMessageLabel().setText(aRunningMessage);
        Task<Object> tmpJob = new Task<>() {
            @Override
            protected Object call() throws Exception {
                aScanTask.setProgressListener(aProgress -> this.updateProgress(aProgress, 1.0));
                return aScanTask.call();
            }
            //
            @Override
            public boolean cancel(boolean anInterruptThread) {
                //the scan ends with the entries evaluated so far, so the job itself is not cancelled
                aScanTask.cancel();
                return true;
            }
        };
        //the listener is called from the threads of the calculation while a lock is held, so it only hands over; the
        // entries come in the order of completion and are inserted in the order of the resolution
        aScanTask.setEntryListener(anEntry -> Platform.runLater(() -> {
            if (this.clusteringViewController.isCurrentJob(tmpJob) && this.view != null) {
                this.entryList.add(ParameterScanViewController.getInsertionIndex(this.entryList, anEntry), anEntry);
                this.view.getTableView().sort();
            }
        }));
        tmpJob.setOnSucceeded(anEvent -> {
            if (!this.clusteringViewController.isCurrentJob(tmpJob)) {
                return;
            }
            this.scanJob = null;
            this.isScanRunning.set(false);
            //the scan may have added kept results of the run
            this.tabController.updateStepAvailability();
            String tmpStatus;
            try {
                tmpStatus = this.showScanResult(aRun.getResolutionScale(), tmpJob.getValue());
            } catch (RuntimeException anException) {
                ParameterScanViewController.LOGGER.log(Level.SEVERE, anException.toString(), anException);
                tmpStatus = Message.get("Status.failed");
            }
            this.clusteringViewController.finishJob(tmpStatus);
        });
        tmpJob.setOnFailed(anEvent -> {
            if (!this.clusteringViewController.isCurrentJob(tmpJob)) {
                return;
            }
            this.scanJob = null;
            this.isScanRunning.set(false);
            this.tabController.updateStepAvailability();
            this.clusteringViewController.finishJob(Message.get("Status.failed"));
            Throwable tmpCause = tmpJob.getException();
            if (this.view != null) {
                this.view.getMessageLabel().setText(Message.get("ParameterScanView.message.failed"));
            }
            if (tmpCause instanceof ClusteringInputException) {
                ParameterScanViewController.LOGGER.log(Level.INFO, tmpCause.getMessage());
                GuiUtil.guiMessageAlert(Alert.AlertType.INFORMATION, Message.get("ClusteringViewController.ClusteringInput.title"),
                        Message.get("ClusteringViewController.ClusteringInput.header"), tmpCause.getMessage());
                return;
            }
            ParameterScanViewController.LOGGER.log(Level.SEVERE, String.valueOf(tmpCause), tmpCause);
            GuiUtil.guiExceptionAlert(Message.get("Error.ExceptionAlert.Title"), Message.get("ParameterScanView.error.header"),
                    Message.get("ClusteringViewController.ClusteringError.content"),
                    tmpCause instanceof Exception tmpException ? tmpException : new Exception(tmpCause));
        });
        this.scanJob = tmpJob;
        this.isScanRunning.set(true);
        this.clusteringViewController.startJob(tmpJob, MainViewController.ThreadType.CLUSTERING_THREAD,
                Message.get("ParameterScanView.status.running"));
    }
    //
    /**
     * Shows the result of a finished or cancelled scan in the table and the message line.
     *
     * @param aScale resolution scale of the scanned run
     * @param aResult {@link ParameterScan.RangeScanResult} or {@link ParameterScan.TargetSearchResult}
     * @return text for the status bar
     */
    private String showScanResult(ResolutionScale aScale, Object aResult) {
        String tmpParameterName = aScale.getParameterDisplayName();
        if (aResult instanceof ParameterScan.RangeScanResult tmpRangeResult) {
            if (this.view != null) {
                this.entryList.setAll(tmpRangeResult.entries());
                this.view.getTableView().sort();
                this.view.getMessageLabel().setText(tmpRangeResult.isCancelled()
                        ? String.format(Message.get("ParameterScanView.message.rangeCancelled"), tmpRangeResult.entries().size(),
                                tmpRangeResult.values().size())
                        : String.format(Message.get("ParameterScanView.message.rangeFinished"), tmpRangeResult.entries().size()));
            }
            return Message.get(tmpRangeResult.isCancelled() ? "ParameterScanView.status.cancelled" : "ParameterScanView.status.finished");
        }
        ParameterScan.TargetSearchResult tmpSearchResult = (ParameterScan.TargetSearchResult) aResult;
        if (this.view != null) {
            this.entryList.setAll(tmpSearchResult.getEntriesByResolution());
            this.view.getTableView().sort();
            ParameterScan.ScanEntry tmpBest = tmpSearchResult.bestEntry();
            List<String> tmpLines = new ArrayList<>(2);
            if (tmpSearchResult.isCancelled()) {
                tmpLines.add(String.format(Message.get("ParameterScanView.message.targetCancelled"), tmpSearchResult.entries().size()));
            }
            if (tmpBest != null) {
                tmpLines.add(String.format(Locale.ROOT, Message.get(tmpSearchResult.isExact() ? "ParameterScanView.message.targetExact"
                                : "ParameterScanView.message.targetClosest"), tmpSearchResult.targetNumberOfClusters(), tmpParameterName,
                        aScale.formatValue(tmpBest.resolution()), tmpBest.numberOfClusters(), tmpSearchResult.entries().size()));
                //all cells of the row, the table selects cells
                this.view.getTableView().getSelectionModel().clearSelection();
                this.view.getTableView().getSelectionModel().select(this.view.getTableView().getItems().indexOf(tmpBest), null);
                this.view.getTableView().scrollTo(tmpBest);
                this.view.getTableView().requestFocus();
            }
            this.view.getMessageLabel().setText(String.join(" ", tmpLines));
        }
        return Message.get(tmpSearchResult.isCancelled() ? "ParameterScanView.status.cancelled" : "ParameterScanView.status.finished");
    }
    //
    /**
     * Exports the rows in the order of the resolution, independent of the sort order of the table, see
     * {@link ParameterScan#getCsvRows(ResolutionScale, List)}.
     *
     * @return true if the export was started
     */
    private boolean exportCsv() {
        if (this.scannedRun == null || this.entryList.isEmpty()) {
            return false;
        }
        ResolutionScale tmpScale = this.scannedRun.getResolutionScale();
        List<ParameterScan.ScanEntry> tmpEntries = this.entryList.stream()
                .sorted(Comparator.comparingDouble(ParameterScan.ScanEntry::resolution)).toList();
        return this.csvExportRunner.export(ParameterScanViewController.CSV_FILE_NAME + "_" + this.sourceDisplayName,
                ParameterScan.getCsvHeader(tmpScale), ParameterScan.getCsvRows(tmpScale, tmpEntries));
    }
    //
    /**
     * Shows the message of invalid input.
     *
     * @param aMessage message of the model
     */
    private void showInvalidInput(String aMessage) {
        GuiUtil.guiMessageAlert(Alert.AlertType.WARNING, Message.get("ParameterScanView.invalidInput.title"),
                Message.get("ParameterScanView.invalidInput.header"), aMessage);
    }
    //
    /**
     * Forgets the window after it was closed; a running scan of the window is cancelled.
     */
    private void dispose() {
        this.cancelScan();
        this.stage = null;
        this.view = null;
    }
    //</editor-fold>
}
