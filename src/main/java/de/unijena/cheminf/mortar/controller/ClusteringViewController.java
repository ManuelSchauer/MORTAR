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
import de.unijena.cheminf.mortar.gui.controls.CustomPaginationSkin;
import de.unijena.cheminf.mortar.gui.controls.GridTabForTableView;
import de.unijena.cheminf.mortar.gui.util.GuiDefinitions;
import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.gui.views.DescriptorsDataTableView;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusteringService;
import de.unijena.cheminf.mortar.model.clustering.FeatureCalculationTask;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.io.FeatureMatrixCsvTable;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;
import de.unijena.cheminf.mortar.model.util.LogUtil;

import javafx.beans.property.ReadOnlyBooleanProperty;
import javafx.beans.property.ReadOnlyBooleanWrapper;
import javafx.concurrent.Task;
import javafx.scene.control.Alert;
import javafx.scene.control.Button;
import javafx.scene.control.Pagination;
import javafx.scene.control.TabPane;
import javafx.scene.layout.HBox;
import javafx.scene.layout.Priority;
import javafx.scene.layout.VBox;
import javafx.stage.Stage;

import java.util.ArrayList;
import java.util.List;
import java.util.Objects;
import java.util.concurrent.CancellationException;
import java.util.function.BiConsumer;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Controls the clustering part of the main view, so that the {@link MainViewController} only delegates to it: the
 * buttons of the clustering actions in the second action row of the table tabs, the background job of the clustering
 * (in this version the calculation of the descriptors), the tab "Descriptors" with its CSV export, and the clustering
 * settings window.
 * <p>
 * Only one job of this controller runs at a time; while it runs, the "Cancel" button next to its button is visible and
 * the fragmentation button is disabled, and while the fragmentation runs, the buttons of this controller are disabled
 * (the disabled state of the fragmentation button tells that the fragmentation runs). The status bar shows the job
 * like the other background jobs. The results are shown in tabs that are removed, together with all other tabs, when
 * new molecules are imported, see {@link #reset()}.
 * <p>
 * Extension points of the later steps: further clustering buttons are added in
 * {@link #addMoleculesTabButtons(GridTabForTableView, List, Button)} and {@link #createDescriptorsTab(FeatureMatrix, List)}
 * (second action row, before the cancel button) and run via {@link #startJob(Task, MainViewController.ThreadType, String)};
 * further CSV buttons use a {@link CsvExportRunner}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringViewController {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(ClusteringViewController.class.getName());
    /**
     * Proposed file name (without extension) of the CSV export of the descriptor table.
     */
    private static final String DESCRIPTORS_CSV_FILE_NAME = "Descriptors";
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Main stage of the application.
     */
    private final Stage mainStage;
    /**
     * Tab pane of the main view.
     */
    private final TabPane mainTabPane;
    /**
     * Global settings.
     */
    private final SettingsContainer settingsContainer;
    /**
     * Clustering service with the settings of the features and the clustering.
     */
    private final ClusteringService clusteringService;
    /**
     * Configuration class to read resource file paths from.
     */
    private final IConfiguration configuration;
    /**
     * Updates the status bar of the main view when a thread starts and ends.
     */
    private final BiConsumer<Thread, String> statusBarUpdater;
    /**
     * True while a job of this controller runs.
     */
    private final ReadOnlyBooleanWrapper isJobRunning;
    /**
     * CSV export of the descriptor table.
     */
    private final CsvExportRunner descriptorsCsvExportRunner;
    //</editor-fold>
    //
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * Running job, null if no job runs.
     */
    private Task<?> currentJob;
    /**
     * Thread of the running job, null if no job runs.
     */
    private Thread currentJobThread;
    /**
     * Button that starts the descriptor calculation, in the molecules tab.
     */
    private Button descriptorsButton;
    /**
     * Button that cancels the running job, in the molecules tab.
     */
    private Button cancelJobButton;
    /**
     * Button that starts the fragmentation, disabled while a job of this controller runs.
     */
    private Button fragmentationButton;
    /**
     * Tab "Descriptors", null if there is none.
     */
    private GridTabForTableView descriptorsTab;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor.
     *
     * @param aMainStage main stage of the application
     * @param aMainTabPane tab pane of the main view
     * @param aSettingsContainer global settings
     * @param aClusteringService clustering service
     * @param aConfiguration configuration instance to read resource file paths from
     * @param aStatusBarUpdater updates the status bar of the main view with a thread that starts or ends and the message
     *                          to show
     * @throws NullPointerException if a parameter is null
     */
    public ClusteringViewController(Stage aMainStage, TabPane aMainTabPane, SettingsContainer aSettingsContainer,
                                    ClusteringService aClusteringService, IConfiguration aConfiguration,
                                    BiConsumer<Thread, String> aStatusBarUpdater) throws NullPointerException {
        this.mainStage = Objects.requireNonNull(aMainStage, "Given main stage is null.");
        this.mainTabPane = Objects.requireNonNull(aMainTabPane, "Given main tab pane is null.");
        this.settingsContainer = Objects.requireNonNull(aSettingsContainer, "Given settings container is null.");
        this.clusteringService = Objects.requireNonNull(aClusteringService, "Given clustering service is null.");
        this.configuration = Objects.requireNonNull(aConfiguration, "Given configuration is null.");
        this.statusBarUpdater = Objects.requireNonNull(aStatusBarUpdater, "Given status bar updater is null.");
        this.isJobRunning = new ReadOnlyBooleanWrapper(this, "isJobRunning", false);
        this.descriptorsCsvExportRunner = new CsvExportRunner(aMainStage, aSettingsContainer, aStatusBarUpdater);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Adds the clustering buttons to the second action row of the given molecules tab: "Descriptors" and the "Cancel"
     * button of the running job (only visible while a job runs). The given fragmentation button is disabled while a job
     * of this controller runs, and its disabled state (the fragmentation runs) disables the buttons of this controller.
     *
     * @param aMoleculesTab molecules tab
     * @param aMoleculeList all molecules; the selected ones are used, like for the fragmentation
     * @param aFragmentationButton button that starts the fragmentation
     * @throws NullPointerException if a parameter is null
     */
    public void addMoleculesTabButtons(GridTabForTableView aMoleculesTab, List<MoleculeDataModel> aMoleculeList, Button aFragmentationButton)
            throws NullPointerException {
        Objects.requireNonNull(aMoleculesTab, "Given molecules tab is null.");
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        this.fragmentationButton = Objects.requireNonNull(aFragmentationButton, "Given fragmentation button is null.");
        this.descriptorsButton = GuiUtil.getButtonOfStandardSize(Message.get("MainTabPane.moleculesTab.descriptorsButton.text"));
        this.descriptorsButton.setTooltip(GuiUtil.createTooltip(Message.get("MainTabPane.moleculesTab.descriptorsButton.tooltip")));
        this.descriptorsButton.disableProperty().bind(this.isJobRunning.or(aFragmentationButton.disableProperty()));
        this.descriptorsButton.setOnAction(anEvent -> this.startDescriptorCalculation(aMoleculeList));
        aMoleculesTab.addNodeToSecondActionRow(this.descriptorsButton);
        this.cancelJobButton = GuiUtil.getButtonOfStandardSize(Message.get("MainTabPane.moleculesTab.cancelClusteringJobButton.text"));
        this.cancelJobButton.setTooltip(GuiUtil.createTooltip(Message.get("MainTabPane.moleculesTab.cancelClusteringJobButton.tooltip")));
        this.cancelJobButton.visibleProperty().bind(this.isJobRunning);
        this.cancelJobButton.setOnAction(anEvent -> this.cancelJob());
        aMoleculesTab.addNodeToSecondActionRow(this.cancelJobButton);
    }
    //
    /**
     * Calculates the descriptors and fingerprints of the current selection (see the clustering settings) for the
     * selected molecules of the given list in the background and shows them in the tab "Descriptors", which replaces an
     * existing one. Nothing is started if a job is running; a message is shown if no molecule or no descriptor is
     * selected.
     *
     * @param aMoleculeList all molecules; the selected ones are used
     * @return true if the calculation was started
     * @throws NullPointerException if the list is null
     */
    public boolean startDescriptorCalculation(List<MoleculeDataModel> aMoleculeList) throws NullPointerException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        if (this.isJobRunning.get()) {
            return false;
        }
        List<MoleculeDataModel> tmpSelectedMolecules = aMoleculeList.stream().filter(MoleculeDataModel::isSelected).toList();
        if (tmpSelectedMolecules.isEmpty()) {
            GuiUtil.guiMessageAlert(Alert.AlertType.INFORMATION, Message.get("ClusteringViewController.NoMoleculeSelected.title"),
                    Message.get("ClusteringViewController.NoMoleculeSelected.header"),
                    Message.get("ClusteringViewController.NoMoleculeSelected.content"));
            return false;
        }
        if (this.clusteringService.getDescriptorSelection().getSelectedDescriptors().length == 0) {
            GuiUtil.guiMessageAlert(Alert.AlertType.INFORMATION, Message.get("ClusteringViewController.NoDescriptorSelected.title"),
                    Message.get("ClusteringViewController.NoDescriptorSelected.header"),
                    Message.get("ClusteringViewController.NoDescriptorSelected.content"));
            return false;
        }
        //the task is a snapshot of the current settings
        FeatureCalculationTask tmpFeatureCalculationTask = this.clusteringService.createFeatureCalculationTask(tmpSelectedMolecules, true);
        Task<FeatureMatrix> tmpJob = new Task<>() {
            @Override
            protected FeatureMatrix call() throws Exception {
                tmpFeatureCalculationTask.setProgressListener(aProgress -> this.updateProgress(aProgress, 1.0));
                return tmpFeatureCalculationTask.call();
            }
            //
            @Override
            public boolean cancel(boolean anInterruptThread) {
                tmpFeatureCalculationTask.cancel();
                return super.cancel(anInterruptThread);
            }
        };
        tmpJob.setOnSucceeded(anEvent -> {
            if (this.currentJob != tmpJob) {
                //outdated, e.g. new molecules were imported in the meantime
                return;
            }
            this.finishJob(Message.get("Status.finished"));
            try {
                this.showDescriptorsTab(tmpJob.getValue(), tmpSelectedMolecules);
            } catch (RuntimeException anException) {
                ClusteringViewController.LOGGER.log(Level.SEVERE, anException.toString(), anException);
                GuiUtil.guiExceptionAlert(Message.get("Error.ExceptionAlert.Title"),
                        Message.get("ClusteringViewController.DescriptorCalculationError.header"),
                        Message.get("ClusteringViewController.DescriptorCalculationError.content"), anException);
            }
        });
        tmpJob.setOnCancelled(anEvent -> {
            if (this.currentJob == tmpJob) {
                this.finishJob(Message.get("Status.canceled"));
            }
            ClusteringViewController.LOGGER.info("Descriptor calculation cancelled by user.");
        });
        tmpJob.setOnFailed(anEvent -> {
            if (this.currentJob != tmpJob) {
                return;
            }
            Throwable tmpCause = tmpJob.getException();
            if (tmpCause instanceof CancellationException) {
                //cancelled from within, e.g. by an interrupt
                this.finishJob(Message.get("Status.canceled"));
                return;
            }
            this.finishJob(Message.get("Status.failed"));
            ClusteringViewController.LOGGER.log(Level.SEVERE, String.valueOf(tmpCause), tmpCause);
            GuiUtil.guiExceptionAlert(Message.get("Error.ExceptionAlert.Title"),
                    Message.get("ClusteringViewController.DescriptorCalculationError.header"),
                    Message.get("ClusteringViewController.DescriptorCalculationError.content"),
                    tmpCause instanceof Exception tmpException ? tmpException : new Exception(tmpCause));
        });
        this.startJob(tmpJob, MainViewController.ThreadType.FEATURE_CALCULATION_THREAD,
                Message.get("Status.calculatingDescriptors"));
        return true;
    }
    //
    /**
     * Cancels the running job of this controller, if any.
     */
    public void cancelJob() {
        if (this.currentJob != null && this.isJobRunning.get()) {
            this.currentJob.cancel(true);
        }
    }
    //
    /**
     * Cancels the running job and the CSV export and forgets the result tabs and the cached features, e.g. when new
     * molecules are imported. The tabs themselves are removed from the tab pane by the caller.
     */
    public void reset() {
        Task<?> tmpJob = this.currentJob;
        this.cancelJob();
        if (tmpJob != null && this.isJobRunning.get()) {
            //the handlers of the cancelled job ignore it from now on
            this.finishJob(Message.get("Status.canceled"));
        }
        this.descriptorsCsvExportRunner.cancel();
        this.mainTabPane.getTabs().remove(this.descriptorsTab);
        this.descriptorsTab = null;
        this.descriptorsButton = null;
        this.cancelJobButton = null;
        this.fragmentationButton = null;
        //the cache is locked while a cancelled calculation finishes, so it is cleared in the background
        Thread tmpClearCacheThread = new Thread(this.clusteringService::clearFeatureCache, "Clear_Feature_Cache_Thread");
        tmpClearCacheThread.setDaemon(true);
        tmpClearCacheThread.setUncaughtExceptionHandler(LogUtil.getUncaughtExceptionHandler());
        tmpClearCacheThread.start();
    }
    //
    /**
     * Opens the clustering settings window.
     */
    public void openClusteringSettingsView() {
        new ClusteringSettingsViewController(this.mainStage, this.clusteringService, this.configuration);
    }
    //
    /**
     * Returns whether a job of this controller runs.
     *
     * @return true while a job runs
     */
    public boolean isJobRunning() {
        return this.isJobRunning.get();
    }
    //
    /**
     * Returns the property that is true while a job of this controller runs.
     *
     * @return read-only property
     */
    public ReadOnlyBooleanProperty isJobRunningProperty() {
        return this.isJobRunning.getReadOnlyProperty();
    }
    //
    /**
     * Returns the tab "Descriptors".
     *
     * @return descriptors tab or null if there is none
     */
    public GridTabForTableView getDescriptorsTab() {
        return this.descriptorsTab;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Starts the given job in a thread of its own, shows it in the status bar, shows the cancel button and disables the
     * fragmentation button. The handlers of the job have to call {@link #finishJob(String)} when it ends.
     *
     * @param aJob job
     * @param aThreadType type of the thread, also used for the status bar
     * @param aStatusMessage message shown in the status bar while the job runs
     */
    private void startJob(Task<?> aJob, MainViewController.ThreadType aThreadType, String aStatusMessage) {
        this.currentJob = aJob;
        this.currentJobThread = new Thread(aJob);
        this.currentJobThread.setName(aThreadType.getThreadName());
        this.currentJobThread.setUncaughtExceptionHandler(LogUtil.getUncaughtExceptionHandler());
        this.currentJobThread.setPriority(Thread.currentThread().getPriority() - 2); //magic number, as for the fragmentation
        this.isJobRunning.set(true);
        if (this.fragmentationButton != null) {
            this.fragmentationButton.setDisable(true);
        }
        this.statusBarUpdater.accept(this.currentJobThread, aStatusMessage);
        this.currentJobThread.start();
    }
    //
    /**
     * Ends the running job: updates the status bar, hides the cancel button and enables the fragmentation button again.
     *
     * @param aStatusMessage message shown in the status bar
     */
    private void finishJob(String aStatusMessage) {
        this.statusBarUpdater.accept(this.currentJobThread, aStatusMessage);
        this.currentJob = null;
        this.currentJobThread = null;
        this.isJobRunning.set(false);
        if (this.fragmentationButton != null) {
            this.fragmentationButton.setDisable(false);
        }
    }
    //
    /**
     * Shows the given matrix in the tab "Descriptors": an existing descriptors tab is replaced at its position, otherwise
     * the tab is added at the end; the tab is selected.
     *
     * @param aFeatureMatrix calculated features of the molecules
     * @param aMoleculeList molecules in the order of the rows of the matrix
     */
    private void showDescriptorsTab(FeatureMatrix aFeatureMatrix, List<MoleculeDataModel> aMoleculeList) {
        GridTabForTableView tmpNewTab = this.createDescriptorsTab(aFeatureMatrix, aMoleculeList);
        int tmpIndex = this.descriptorsTab == null ? -1 : this.mainTabPane.getTabs().indexOf(this.descriptorsTab);
        if (tmpIndex >= 0) {
            this.mainTabPane.getTabs().set(tmpIndex, tmpNewTab);
        } else {
            this.mainTabPane.getTabs().add(tmpNewTab);
        }
        this.descriptorsTab = tmpNewTab;
        this.mainTabPane.getSelectionModel().select(tmpNewTab);
    }
    //
    /**
     * Creates the tab "Descriptors" with the table of the given matrix in a pagination, like the other table tabs, and
     * the bar below: "CSV" in the first action row; the second action row and the view buttons are left for the
     * clustering actions. The tooltip of the tab tells the numbers of molecules, shown descriptor columns and fingerprint
     * bits (calculated, part of the CSV export, but not shown).
     *
     * @param aFeatureMatrix calculated features of the molecules
     * @param aMoleculeList molecules in the order of the rows of the matrix
     * @return new tab, not added to the tab pane
     */
    private GridTabForTableView createDescriptorsTab(FeatureMatrix aFeatureMatrix, List<MoleculeDataModel> aMoleculeList) {
        DescriptorsDataTableView tmpTableView = new DescriptorsDataTableView(aFeatureMatrix, this.configuration);
        //a modifiable list, it is sorted in place
        tmpTableView.setItemsList(new ArrayList<>(aMoleculeList));
        GridTabForTableView tmpTab = new GridTabForTableView(Message.get("MainTabPane.descriptorsTab.title"),
                TabNames.DESCRIPTORS.name(), tmpTableView);
        tmpTab.setTooltip(GuiUtil.createTooltip(tmpTableView.getNumberOfHiddenColumns() == 0
                ? String.format(Message.get("MainTabPane.descriptorsTab.tooltip.withoutFingerprints"), aMoleculeList.size(),
                        tmpTableView.getNumberOfShownValueColumns())
                : String.format(Message.get("MainTabPane.descriptorsTab.tooltip"), aMoleculeList.size(),
                        tmpTableView.getNumberOfShownValueColumns(), tmpTableView.getNumberOfHiddenColumns())));
        Pagination tmpPagination = this.createPagination(aMoleculeList.size());
        tmpPagination.setPageFactory(aPageIndex -> tmpTableView.createDescriptorsTableViewPage(aPageIndex, this.settingsContainer));
        tmpTab.addPaginationToGridPane(tmpPagination);
        //first action row: export
        Button tmpCsvButton = GuiUtil.getButtonOfStandardSize(Message.get("MainTabPane.descriptorsTab.csvButton.text"));
        tmpCsvButton.setTooltip(GuiUtil.createTooltip(tmpTableView.getNumberOfHiddenColumns() == 0
                ? Message.get("MainTabPane.descriptorsTab.csvButton.tooltip.withoutFingerprints")
                : String.format(Message.get("MainTabPane.descriptorsTab.csvButton.tooltip"), tmpTableView.getNumberOfHiddenColumns())));
        tmpCsvButton.disableProperty().bind(this.descriptorsCsvExportRunner.isRunningProperty());
        tmpCsvButton.setOnAction(anEvent -> this.exportDescriptorsCsv(tmpTableView));
        tmpTab.addNodeToFirstActionRow(tmpCsvButton);
        //table behaviour like in the other tabs
        tmpTableView.setOnSort(anEvent -> tmpTableView.sortGlobally(anEvent, tmpPagination, this.settingsContainer.getRowsPerPageSetting()));
        tmpTableView.addTableViewHeightListener(this.settingsContainer);
        tmpTableView.getCopyMenuItem().setOnAction(anEvent -> GuiUtil.copySelectedTableViewCellsToClipboard(tmpTableView));
        tmpTableView.setOnKeyPressed(anEvent -> {
            if (GuiDefinitions.KEY_CODE_COPY.match(anEvent)) {
                GuiUtil.copySelectedTableViewCellsToClipboard(tmpTableView);
            }
        });
        return tmpTab;
    }
    //
    /**
     * Exports the descriptor table to a CSV file: name, SMILES and all calculated columns (also the fingerprint bits),
     * in the current order of the table.
     *
     * @param aTableView descriptor table
     * @return true if the export was started
     */
    private boolean exportDescriptorsCsv(DescriptorsDataTableView aTableView) {
        FeatureMatrixCsvTable tmpTable = new FeatureMatrixCsvTable(aTableView.getFeatureMatrix(), aTableView.getItemsList());
        return this.descriptorsCsvExportRunner.export(ClusteringViewController.DESCRIPTORS_CSV_FILE_NAME, tmpTable.getHeader(),
                tmpTable.getRows());
    }
    //
    /**
     * Creates a pagination with the MORTAR pagination skin and the page count for the given number of rows and the
     * rows per page setting, like the pagination of the other table tabs; the page factory is not set.
     *
     * @param aListSize number of rows
     * @return new pagination
     */
    private Pagination createPagination(int aListSize) {
        int tmpRowsPerPage = this.settingsContainer.getRowsPerPageSetting();
        int tmpPageCount = Math.max(1, (aListSize + tmpRowsPerPage - 1) / tmpRowsPerPage);
        Pagination tmpPagination = new Pagination(tmpPageCount, 0);
        tmpPagination.setSkin(new CustomPaginationSkin(tmpPagination));
        VBox.setVgrow(tmpPagination, Priority.ALWAYS);
        HBox.setHgrow(tmpPagination, Priority.ALWAYS);
        return tmpPagination;
    }
    //</editor-fold>
}
