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
import de.unijena.cheminf.mortar.gui.controls.GridTabForTableView;
import de.unijena.cheminf.mortar.gui.util.ClusteringTableUtil;
import de.unijena.cheminf.mortar.gui.util.GuiDefinitions;
import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.gui.views.ClusteringDataTableView;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusterSummary;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResultSummary;
import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.clustering.ResolutionStepResult;
import de.unijena.cheminf.mortar.model.clustering.ResolutionStepTask;
import de.unijena.cheminf.mortar.model.clustering.algorithm.StepDirection;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureColumn;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureSetup;
import de.unijena.cheminf.mortar.model.clustering.feature.FragmentFingerprintSource;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.io.ClusteringCsvTables;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;

import javafx.application.Platform;
import javafx.beans.binding.Bindings;
import javafx.beans.property.SimpleBooleanProperty;
import javafx.beans.value.ObservableBooleanValue;
import javafx.concurrent.Task;
import javafx.geometry.Insets;
import javafx.scene.Node;
import javafx.scene.control.Button;
import javafx.scene.control.Label;
import javafx.scene.control.Pagination;
import javafx.scene.control.Tab;
import javafx.scene.control.TabPane;
import javafx.scene.input.MouseButton;
import javafx.scene.layout.Priority;
import javafx.scene.layout.VBox;
import javafx.scene.text.Text;
import javafx.stage.Modality;
import javafx.stage.Stage;
import javafx.stage.Window;

import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Objects;
import java.util.concurrent.CancellationException;
import java.util.function.BiConsumer;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Controls one tab "Clustering": the clustering of one source (the molecules, the descriptor table or a fragmentation),
 * see {@link ClusteringViewController}. The tab shows the clusters of the current {@link ClusteringRun} in a paginated
 * {@link ClusteringDataTableView}, one row per cluster, and is titled with the source and the number of clusters, e.g.
 * "Clustering - Molecules (12)". Clustering the same source again and the steps "Finer" and "Coarser" update this tab
 * in place via {@link #showRun(ClusteringRun)}; the tooltip of the tab tells the algorithm, the numbers of molecules,
 * unclustered molecules and feature columns, and the hints of the result (not converged, maximum number of clusters
 * reached, cancelled). A line above the table shows the result at a glance (molecules, clusters, singletons, molecules
 * not clustered, features used, algorithm and resolution, see {@link ClusteringResultSummary}); it has a tooltip only if
 * it is cut or molecules could not be clustered.
 * <p>
 * The first column of the table selects clusters (check boxes, see {@link ClusteringDataTableView}); all clusters are
 * selected whenever the tab shows a new run. The histogram window lists only the selected clusters (see
 * {@link DescriptorHistogramViewController}), the export of the clustering data can be restricted to them, and
 * "Molecules" opens their molecules in a tab of their own (see {@link #openClusterMoleculesTab()}). "CSV", the overview
 * of the representatives and the result line always cover all clusters.
 * <p>
 * The bar of the tab: "CSV" and "Molecules" in the first action row; "Finer", "Coarser", "Scan..." and the "Cancel" button of the
 * running job in the second action row; "Overview" and "Hist" in the view buttons. If switched on in the clustering
 * settings, the overview of the cluster representatives opens by itself whenever the tab shows a new run with at least
 * one cluster (see {@link #showRun(ClusteringRun)}); its context menu also opens the profile of a cluster in the
 * histogram window (see {@link #openClusterProfile(int)}). "Scan..." opens the parameter scan
 * window of the tab ({@link ParameterScanViewController}), which works on {@link #getRun()} and takes a result back via
 * {@link #showRun(ClusteringRun)} with {@link ClusteringRun#withResult(ClusteringResult)}; "Hist" opens the histogram
 * window of the tab ({@link DescriptorHistogramViewController}). Both windows exist at most once per tab, follow a new
 * run of the tab (see {@link #showRun(ClusteringRun)}) and are closed when the tab is removed from the tab pane.
 * <p>
 * The steps run as job of the {@link ClusteringViewController}, so only one clustering job runs at a time. A run keeps
 * the algorithm and preprocessing it was created with, so changes of the settings affect the next "Cluster", not the
 * steps of an existing tab.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringTabController {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(ClusteringTabController.class.getName());
    /**
     * Suffix of the file name of the molecule table of the CSV export.
     */
    private static final String MOLECULES_CSV_FILE_NAME_SUFFIX = "_molecules";
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Controller of the clustering part of the main view, which runs the jobs.
     */
    private final ClusteringViewController clusteringViewController;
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
     * Name of the source shown in the title, e.g. "Molecules" or the name of a fragmentation.
     */
    private final String sourceDisplayName;
    /**
     * Name of the fragmentation whose fragments or items tab is the source, null for another source.
     */
    private final String sourceFragmentationName;
    /**
     * Table of the clusters.
     */
    private final ClusteringDataTableView tableView;
    /**
     * The tab.
     */
    private final GridTabForTableView tab;
    /**
     * Pagination of the table.
     */
    private final Pagination pagination;
    /**
     * Line above the table with the result at a glance, see {@link ClusteringResultSummary}.
     */
    private final Label summaryLabel;
    /**
     * CSV export of the clustering.
     */
    private final CsvExportRunner csvExportRunner;
    /**
     * True if there is no finer step of the current result, see {@link #updateStepAvailability()}.
     */
    private final SimpleBooleanProperty isFinerUnavailable;
    /**
     * True if there is no coarser step of the current result.
     */
    private final SimpleBooleanProperty isCoarserUnavailable;
    //</editor-fold>
    //
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * Current clustering run.
     */
    private ClusteringRun run;
    /**
     * Button of the step "Finer".
     */
    private Button finerButton;
    /**
     * Button of the step "Coarser".
     */
    private Button coarserButton;
    /**
     * Parameter scan window of the tab, null if none was opened.
     */
    private ParameterScanViewController parameterScanViewController;
    /**
     * Histogram window of the tab, null if none was opened.
     */
    private DescriptorHistogramViewController histogramViewController;
    /**
     * Description of the features of the current run, null if unknown.
     */
    private FeatureSetup featureSetup;
    /**
     * Controller of the tab with the molecules of the selected clusters, null if none was opened.
     */
    private ClusterMoleculesTabController clusterMoleculesTabController;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, creates the tab without adding it to the tab pane; the clusters are set via
     * {@link #showRun(ClusteringRun)}.
     *
     * @param aClusteringViewController controller of the clustering part of the main view, which runs the jobs
     * @param aMainStage main stage of the application
     * @param aMainTabPane tab pane of the main view
     * @param aSettingsContainer global settings
     * @param aConfiguration configuration instance to read resource file paths from
     * @param aStatusBarUpdater updates the status bar of the main view with a thread that starts or ends and the message
     *                          to show (for the CSV export)
     * @param aSourceDisplayName name of the source shown in the title
     * @param aSourceFragmentationName name of the fragmentation whose fragments or items tab is the source; null for
     *                                 another source (molecules or descriptors tab)
     * @throws NullPointerException if a parameter other than the source fragmentation name is null
     */
    public ClusteringTabController(ClusteringViewController aClusteringViewController, Stage aMainStage, TabPane aMainTabPane,
                                   SettingsContainer aSettingsContainer, IConfiguration aConfiguration,
                                   BiConsumer<Thread, String> aStatusBarUpdater, String aSourceDisplayName,
                                   String aSourceFragmentationName) throws NullPointerException {
        this.clusteringViewController = Objects.requireNonNull(aClusteringViewController, "Given clustering view controller is null.");
        this.mainStage = Objects.requireNonNull(aMainStage, "Given main stage is null.");
        this.mainTabPane = Objects.requireNonNull(aMainTabPane, "Given main tab pane is null.");
        this.settingsContainer = Objects.requireNonNull(aSettingsContainer, "Given settings container is null.");
        Objects.requireNonNull(aConfiguration, "Given configuration is null.");
        this.sourceDisplayName = Objects.requireNonNull(aSourceDisplayName, "Given source display name is null.");
        this.sourceFragmentationName = aSourceFragmentationName;
        this.csvExportRunner = new CsvExportRunner(aMainStage, aSettingsContainer, aStatusBarUpdater);
        this.isFinerUnavailable = new SimpleBooleanProperty(this, "isFinerUnavailable", true);
        this.isCoarserUnavailable = new SimpleBooleanProperty(this, "isCoarserUnavailable", true);
        this.tableView = new ClusteringDataTableView(aConfiguration);
        this.tab = new GridTabForTableView(this.createTitle(0), TabNames.CLUSTERING.name(), this.tableView);
        this.pagination = ClusteringViewController.createPagination(0, aSettingsContainer);
        this.pagination.setPageFactory(aPageIndex -> this.tableView.createClusteringTableViewPage(aPageIndex, this.settingsContainer));
        this.tab.addPaginationToGridPane(this.pagination);
        //the line with the result at a glance above the table; the content of the tab is wrapped, the tab itself unchanged
        this.summaryLabel = new Label();
        this.summaryLabel.setPadding(new Insets(GuiDefinitions.GUI_SPACING_VALUE, GuiDefinitions.GUI_INSETS_VALUE, 0.0,
                GuiDefinitions.GUI_INSETS_VALUE));
        this.summaryLabel.setMinWidth(0.0);
        this.summaryLabel.setMaxWidth(Double.MAX_VALUE);
        this.summaryLabel.widthProperty().addListener((anObservable, anOldValue, aNewValue) -> this.updateSummaryTooltip());
        Node tmpGridContent = this.tab.getContent();
        VBox.setVgrow(tmpGridContent, Priority.ALWAYS);
        this.tab.setContent(new VBox(this.summaryLabel, tmpGridContent));
        this.createBar();
        //the windows of the tab are closed when the tab is removed (import, "Clear")
        this.tab.tabPaneProperty().addListener((anObservable, anOldTabPane, aNewTabPane) -> {
            if (aNewTabPane == null) {
                this.closeWindows();
            }
        });
        //table behaviour like in the other tabs
        this.tableView.setOnSort(anEvent -> this.tableView.sortGlobally(anEvent, this.pagination, this.settingsContainer.getRowsPerPageSetting()));
        this.tableView.addTableViewHeightListener(this.settingsContainer);
        //copying gives the shown text, e.g. "53.34 %", not the raw value
        this.tableView.getCopyMenuItem().setOnAction(anEvent -> ClusteringTableUtil.copySelectedCellText(this.tableView, this.tableView::getCellText));
        this.tableView.setOnKeyPressed(anEvent -> {
            if (GuiDefinitions.KEY_CODE_COPY.match(anEvent)) {
                ClusteringTableUtil.copySelectedCellText(this.tableView, this.tableView::getCellText);
            }
        });
        //the molecules of a cluster: double click on a row or context menu
        this.tableView.getClusterOverviewMenuItem().setOnAction(anEvent -> this.openSelectedClusterOverview());
        this.tableView.setOnMouseClicked(anEvent -> {
            //a double click on a check box only selects or deselects the cluster
            if (anEvent.getButton() == MouseButton.PRIMARY && anEvent.getClickCount() == 2
                    && !this.tableView.isInSelectionColumn(anEvent.getTarget())) {
                this.openSelectedClusterOverview();
            }
        });
        //the histogram window lists the selected clusters
        this.tableView.setOnClusterSelectionChanged(() -> {
            if (this.histogramViewController != null && this.histogramViewController.isShowing()) {
                this.histogramViewController.onClusterSelectionChanged();
            }
        });
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Shows the given run in this tab: title with the number of clusters, tooltip, the clusters in the table on the first
     * page, and the availability of the steps (also from a resolution between two steps of the scale, e.g. taken over
     * from the parameter scan), see {@link #updateStepAvailability()}. The tab keeps its position. An open histogram
     * window follows the new run and shows cluster 1, since the cluster numbers changed; an open parameter scan window
     * removes its rows if the run has another prepared matrix (the source was clustered again). If switched on in the
     * clustering settings and the run has a cluster, the overview of the cluster representatives is opened after the
     * current event, see {@link #openRepresentativesOverviewOfShownRun(ClusteringRun)}.
     *
     * @param aRun clustering run
     * @throws NullPointerException if the run is null
     */
    public void showRun(ClusteringRun aRun) throws NullPointerException {
        this.run = Objects.requireNonNull(aRun, "Given run is null.");
        this.updateStepAvailability();
        ClusteringResult tmpResult = aRun.getResult();
        this.tab.setTitle(this.createTitle(tmpResult.getNumberOfClusters()));
        this.tab.setTooltip(GuiUtil.createTooltip(ClusteringTabController.createTooltipText(aRun)));
        this.summaryLabel.setText(ClusteringResultSummary.createText(aRun));
        this.updateSummaryTooltip();
        this.tableView.setClusters(aRun.getMolecules(), tmpResult);
        int tmpRowsPerPage = this.settingsContainer.getRowsPerPageSetting();
        this.pagination.setPageCount(Math.max(1, (tmpResult.getNumberOfClusters() + tmpRowsPerPage - 1) / tmpRowsPerPage));
        this.pagination.setCurrentPageIndex(0);
        //the page factory is not called again if the first page was shown before
        this.tableView.showPage(0, tmpRowsPerPage);
        if (this.parameterScanViewController != null) {
            this.parameterScanViewController.onRunChanged(aRun);
        }
        if (this.histogramViewController != null && this.histogramViewController.isShowing()) {
            this.histogramViewController.followRun(aRun, this.tab.getTitle());
        }
        if (this.clusteringViewController.getClusteringService().isOverviewOpenedAfterClustering() && tmpResult.getNumberOfClusters() > 0) {
            //after the current event, e.g. when the tab is selected and the job is finished
            Platform.runLater(() -> this.openRepresentativesOverviewOfShownRun(aRun));
        }
    }
    //
    /**
     * Starts the step "Finer" or "Coarser" from the current result as job of the {@link ClusteringViewController}, see
     * {@link ClusteringRun#step} for the rule where a step lands; steps whose results the run keeps cost no clustering.
     * Nothing is started if a job runs or the step is not available.
     *
     * @param aDirection direction of the step
     * @return true if the step was started
     * @throws NullPointerException if the direction is null
     */
    public boolean startStep(StepDirection aDirection) throws NullPointerException {
        Objects.requireNonNull(aDirection, "Given direction is null.");
        if (this.run == null || this.clusteringViewController.isJobRunning() || this.isStepUnavailable(aDirection)) {
            return false;
        }
        ClusteringRun tmpRun = this.run;
        ResolutionStepTask tmpStepTask = this.clusteringViewController.getClusteringService().createResolutionStepTask(tmpRun, aDirection);
        Task<ResolutionStepResult> tmpJob = new Task<>() {
            @Override
            protected ResolutionStepResult call() throws Exception {
                return tmpStepTask.call();
            }
            //
            @Override
            public boolean cancel(boolean anInterruptThread) {
                //the step ends with the result of the completed epochs, so the job itself is not cancelled
                tmpStepTask.cancel();
                return true;
            }
        };
        tmpJob.setOnSucceeded(anEvent -> {
            if (!this.clusteringViewController.isCurrentJob(tmpJob)) {
                return;
            }
            this.finishStep(tmpRun, tmpJob.getValue());
        });
        tmpJob.setOnFailed(anEvent -> {
            if (!this.clusteringViewController.isCurrentJob(tmpJob)) {
                return;
            }
            Throwable tmpCause = tmpJob.getException();
            if (tmpCause instanceof CancellationException) {
                //cancelled before the first clustering of the step, the tab stays as it was
                this.updateStepAvailability();
                this.clusteringViewController.finishJob(Message.get("ClusteringTabController.stepCancelled.status"));
                return;
            }
            this.clusteringViewController.finishJob(Message.get("Status.failed"));
            ClusteringTabController.LOGGER.log(Level.SEVERE, String.valueOf(tmpCause), tmpCause);
            GuiUtil.guiExceptionAlert(Message.get("Error.ExceptionAlert.Title"),
                    Message.get("ClusteringViewController.ClusteringError.header"),
                    Message.get("ClusteringViewController.ClusteringError.content"),
                    tmpCause instanceof Exception tmpException ? tmpException : new Exception(tmpCause));
        });
        tmpJob.setOnCancelled(anEvent -> {
            if (this.clusteringViewController.isCurrentJob(tmpJob)) {
                this.clusteringViewController.finishJob(Message.get("ClusteringTabController.stepCancelled.status"));
            }
        });
        this.clusteringViewController.startJob(tmpJob, MainViewController.ThreadType.CLUSTERING_THREAD,
                Message.get(aDirection == StepDirection.FINER ? "ClusteringTabController.finer.status" : "ClusteringTabController.coarser.status"));
        return true;
    }
    //
    /**
     * Opens the overview of the representatives of all clusters, in the order of the clusters, with the cluster number,
     * the number of molecules and the share below every structure and a bar whose length is the size of the cluster
     * relative to the largest cluster; a double click or the context menu opens the molecules of a cluster, and a
     * second entry of the context menu closes the overview and shows the profile of the cluster in the histogram window
     * (see {@link #openClusterProfile(int)}).
     */
    public void openRepresentativesOverview() {
        if (this.run == null || this.run.getResult().getNumberOfClusters() == 0) {
            return;
        }
        ClusteringRun tmpRun = this.run;
        ClusteringResult tmpResult = tmpRun.getResult();
        List<ClusterSummary> tmpSummaries = tmpResult.getClusterSummaries();
        String tmpTitle = this.tab.getTitle();
        OverviewViewController tmpController = this.clusteringViewController.getOverviewViewController();
        tmpController.initializeAndShowOverviewView(this.mainStage, OverviewViewController.DataSources.CLUSTER_REPRESENTATIVES,
                tmpTitle, ClusteringTableUtil.getRepresentatives(tmpRun.getMolecules(), tmpResult),
                ClusteringTableUtil.createOverviewLabels(tmpResult), ClusteringTableUtil.computeBarFractions(tmpResult),
                anIndex -> {
                    //owned by the overview of the representatives, which blocks the main window
                    Stage tmpOwner = tmpController.getOverviewViewStage();
                    this.openClusterOverview(tmpRun, tmpSummaries.get(anIndex), tmpTitle,
                            tmpOwner != null && tmpOwner.isShowing() ? tmpOwner : this.mainStage);
                },
                Message.get("OverviewView.contextMenu.clusterMoleculesMenuItem"),
                anIndex -> this.openClusterProfile(tmpSummaries.get(anIndex).clusterNumber()),
                Message.get("OverviewView.contextMenu.clusterProfileMenuItem"));
    }
    //
    /**
     * Opens the histogram window of this tab in the profile of the given cluster, or brings the open window to the
     * front and switches it to the profile of that cluster; without a molecular descriptor in the features, the profile
     * shows only the fragments.
     *
     * @param aClusterNumber cluster number (1 to n); another value gives cluster 1
     * @return true if the window shows the profile
     */
    public boolean openClusterProfile(int aClusterNumber) {
        if (this.run == null) {
            return false;
        }
        if (this.histogramViewController != null && this.histogramViewController.isShowing()) {
            this.histogramViewController.showProfile(aClusterNumber);
            this.histogramViewController.toFront();
            return true;
        }
        return this.openHistogramWindow(aClusterNumber);
    }
    //
    /**
     * Exports the clustering to two CSV files with one file chooser, see {@link ClusteringCsvTables}: the cluster table
     * under the chosen name and the molecules with their cluster under the chosen name with the suffix
     * {@value #MOLECULES_CSV_FILE_NAME_SUFFIX}; the status bar names both files at the end.
     *
     * @return true if the export was started
     */
    public boolean exportCsv() {
        if (this.run == null) {
            return false;
        }
        ClusteringCsvTables tmpTables = new ClusteringCsvTables(this.run.getMolecules(), this.run.getResult());
        List<CsvExportRunner.Table> tmpTableList = new ArrayList<>(2);
        tmpTableList.add(new CsvExportRunner.Table("", tmpTables.getClusterHeader(), tmpTables.getClusterRows()));
        tmpTableList.add(new CsvExportRunner.Table(ClusteringTabController.MOLECULES_CSV_FILE_NAME_SUFFIX,
                tmpTables.getMoleculeHeader(), tmpTables.getMoleculeRows()));
        return this.csvExportRunner.exportTables(Message.get("ClusteringTabController.csvFileName") + "_" + this.sourceDisplayName,
                tmpTableList);
    }
    //
    /**
     * Opens the parameter scan window of this tab, or brings the open one to the front.
     *
     * @return true if the window is shown
     */
    public boolean openParameterScan() {
        if (this.run == null) {
            return false;
        }
        if (this.parameterScanViewController == null || !this.parameterScanViewController.isShowing()) {
            this.parameterScanViewController = new ParameterScanViewController(this.clusteringViewController, this, this.mainStage,
                    this.sourceDisplayName);
            this.parameterScanViewController.show();
        } else {
            this.parameterScanViewController.toFront();
        }
        return true;
    }
    //
    /**
     * Opens the histogram window of this tab for the current run, or brings the open one to the front. The profile
     * shows the cluster of the selected table row if it is selected (check box) or no cluster is selected, otherwise the
     * first selected cluster (see {@link ClusteringTableUtil#getInitialHistogramCluster(int, java.util.Collection, Integer)}).
     * Without a molecular descriptor in the features, the window shows only the profile with the fragments.
     *
     * @return true if the window is shown
     */
    public boolean openHistogram() {
        if (this.run == null) {
            return false;
        }
        if (this.histogramViewController != null && this.histogramViewController.isShowing()) {
            this.histogramViewController.toFront();
            return true;
        }
        ClusterSummary tmpSelectedCluster = this.tableView.getSelectedCluster();
        return this.openHistogramWindow(ClusteringTableUtil.getInitialHistogramCluster(this.run.getResult().getNumberOfClusters(),
                this.getSelectedClusterNumbers(), tmpSelectedCluster == null ? null : tmpSelectedCluster.clusterNumber()));
    }
    //
    /**
     * Returns the numbers of the clusters selected in the first column of the table.
     *
     * @return new list of cluster numbers in ascending order, empty if none is selected
     */
    public List<Integer> getSelectedClusterNumbers() {
        return this.tableView.getSelectedClusterNumbers();
    }
    //
    /**
     * Opens the molecules of the selected clusters in a tab of their own, see {@link ClusterMoleculesTabController}: the
     * tab is added after this tab, or replaces the tab opened before by this tab at its position, and is selected.
     * Nothing happens if no cluster is selected.
     *
     * @return true if the tab was opened
     */
    public boolean openClusterMoleculesTab() {
        List<Integer> tmpClusterNumbers = this.getSelectedClusterNumbers();
        if (this.run == null || tmpClusterNumbers.isEmpty()) {
            return false;
        }
        ClusterMoleculesTabController tmpController = new ClusterMoleculesTabController(this.clusteringViewController, this.mainStage,
                this.run, tmpClusterNumbers, this.tab.getTitle());
        List<Tab> tmpTabs = this.mainTabPane.getTabs();
        int tmpIndex = this.clusterMoleculesTabController == null ? -1 : tmpTabs.indexOf(this.clusterMoleculesTabController.getTab());
        if (tmpIndex >= 0) {
            tmpTabs.set(tmpIndex, tmpController.getTab());
        } else {
            int tmpOwnIndex = tmpTabs.indexOf(this.tab);
            tmpTabs.add(tmpOwnIndex < 0 ? tmpTabs.size() : tmpOwnIndex + 1, tmpController.getTab());
        }
        this.clusterMoleculesTabController = tmpController;
        this.mainTabPane.getSelectionModel().select(tmpController.getTab());
        return true;
    }
    //
    /**
     * Removes the tab with the molecules of the selected clusters from the tab pane, e.g. when new molecules are
     * imported.
     */
    public void removeClusterMoleculesTab() {
        if (this.clusterMoleculesTabController != null) {
            this.mainTabPane.getTabs().remove(this.clusterMoleculesTabController.getTab());
            this.clusterMoleculesTabController = null;
        }
    }
    //
    /**
     * Returns the controller of the tab with the molecules of the selected clusters.
     *
     * @return controller, null if none was opened or it was removed
     */
    public ClusterMoleculesTabController getClusterMoleculesTabController() {
        return this.clusterMoleculesTabController;
    }
    //
    /**
     * Closes the parameter scan and histogram windows of this tab, e.g. when the tab is removed.
     */
    public void closeWindows() {
        if (this.parameterScanViewController != null) {
            this.parameterScanViewController.close();
            this.parameterScanViewController = null;
        }
        if (this.histogramViewController != null) {
            this.histogramViewController.close();
            this.histogramViewController = null;
        }
    }
    //
    /**
     * Returns the controller of the parameter scan window of this tab.
     *
     * @return controller, null if the window was never opened or was closed with the tab
     */
    public ParameterScanViewController getParameterScanViewController() {
        return this.parameterScanViewController;
    }
    //
    /**
     * Returns the controller of the histogram window of this tab.
     *
     * @return controller, null if the window was never opened or was closed with the tab
     */
    public DescriptorHistogramViewController getHistogramViewController() {
        return this.histogramViewController;
    }
    //
    /**
     * Returns the name of the fragmentation whose fragments or items tab is the source of this tab.
     *
     * @return fragmentation name, null for another source
     */
    public String getSourceFragmentationName() {
        return this.sourceFragmentationName;
    }
    //
    /**
     * Returns the names of the fragmentations in the order in which they were done, i.e. in the order of their
     * fragments tabs in the main tab pane (fragmentation tabs cannot be closed).
     *
     * @return new list of fragmentation names, the most recent one last
     */
    public List<String> getFragmentationNamesInCreationOrder() {
        List<String> tmpNames = new ArrayList<>();
        for (Tab tmpTab : this.mainTabPane.getTabs()) {
            if (tmpTab instanceof GridTabForTableView tmpGridTab && TabNames.FRAGMENTS.name().equals(tmpGridTab.getId())) {
                String tmpName = tmpGridTab.getFragmentationNameOutOfTitle();
                if (tmpName != null && !tmpNames.contains(tmpName)) {
                    tmpNames.add(tmpName);
                }
            }
        }
        return tmpNames;
    }
    //
    /**
     * Opens the given molecules of a cluster in a new overview, e.g. the members of a cluster that contain a fragment,
     * without highlighting the first structure.
     *
     * @param anOwnerStage owner of the overview window, e.g. the histogram window
     * @param aTitle title of the overview, naming the cluster
     * @param aMoleculeList molecules
     * @throws NullPointerException if a parameter is null
     */
    public void openMoleculesOverview(Stage anOwnerStage, String aTitle, List<MoleculeDataModel> aMoleculeList) throws NullPointerException {
        Objects.requireNonNull(anOwnerStage, "Given owner stage is null.");
        Objects.requireNonNull(aTitle, "Given title is null.");
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        this.clusteringViewController.createOverviewViewController().initializeAndShowOverviewView(anOwnerStage,
                OverviewViewController.DataSources.CLUSTER_SELECTION, aTitle, aMoleculeList);
    }
    //
    /**
     * Cancels a running CSV export of this tab.
     */
    public void cancelExport() {
        this.csvExportRunner.cancel();
    }
    //
    /**
     * Returns the tab.
     *
     * @return tab
     */
    public GridTabForTableView getTab() {
        return this.tab;
    }
    //
    /**
     * Returns the name of the source of the tab, e.g. "Molecules" or the name of a fragmentation.
     *
     * @return source display name
     */
    public String getSourceDisplayName() {
        return this.sourceDisplayName;
    }
    //
    /**
     * Returns the description of the features of the current run, e.g. for the export of the clustering data.
     *
     * @return feature setup, null if unknown
     */
    public FeatureSetup getFeatureSetup() {
        return this.featureSetup;
    }
    //
    /**
     * Sets the description of the features of the run that is shown next, see {@link #showRun(ClusteringRun)}; the
     * steps "Finer" and "Coarser" and "Use" of the parameter scan keep the features and so the description.
     *
     * @param aFeatureSetup feature setup, null if unknown
     */
    public void setFeatureSetup(FeatureSetup aFeatureSetup) {
        this.featureSetup = aFeatureSetup;
    }
    //
    /**
     * Returns the current clustering run.
     *
     * @return run, null before {@link #showRun(ClusteringRun)}
     */
    public ClusteringRun getRun() {
        return this.run;
    }
    //
    /**
     * Returns the line above the table with the result at a glance.
     *
     * @return label
     */
    public Label getSummaryLabel() {
        return this.summaryLabel;
    }
    //
    /**
     * Returns the table of the clusters.
     *
     * @return table view
     */
    public ClusteringDataTableView getTableView() {
        return this.tableView;
    }
    //
    /**
     * Returns the CSV export runner of this tab.
     *
     * @return CSV export runner
     */
    public CsvExportRunner getCsvExportRunner() {
        return this.csvExportRunner;
    }
    //
    /**
     * Returns whether the step in the given direction is not available: the scale has no further step, or all further
     * steps are evaluated and have the current number of clusters, see {@link ClusteringRun#canStep(StepDirection)}.
     *
     * @param aDirection direction
     * @return true if the step is not available
     */
    public boolean isStepUnavailable(StepDirection aDirection) {
        return aDirection == StepDirection.FINER ? this.isFinerUnavailable.get() : this.isCoarserUnavailable.get();
    }
    //
    /**
     * Updates the availability of the steps "Finer" and "Coarser" from the current run and the results it keeps, see
     * {@link ClusteringRun#canStep(StepDirection)}; e.g. called after a parameter scan, which may add kept results.
     */
    public void updateStepAvailability() {
        this.isFinerUnavailable.set(this.run == null || !this.run.canStep(StepDirection.FINER));
        this.isCoarserUnavailable.set(this.run == null || !this.run.canStep(StepDirection.COARSER));
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Creates the buttons of the bar of the tab, see the class description.
     */
    private void createBar() {
        //first action row: export
        Button tmpCsvButton = GuiUtil.getButtonOfStandardSize(Message.get("MainTabPane.clusteringTab.csvButton.text"));
        tmpCsvButton.setTooltip(GuiUtil.createTooltip(Message.get("MainTabPane.clusteringTab.csvButton.tooltip")));
        tmpCsvButton.disableProperty().bind(this.csvExportRunner.isRunningProperty());
        tmpCsvButton.setOnAction(anEvent -> this.exportCsv());
        this.tab.addNodeToFirstActionRow(tmpCsvButton);
        //the molecules of the selected clusters in a tab of their own
        ObservableBooleanValue tmpBlocked = this.clusteringViewController.createActionsBlockedBinding();
        Button tmpMoleculesButton = GuiUtil.getButtonOfStandardSize(Message.get("MainTabPane.clusteringTab.moleculesButton.text"));
        tmpMoleculesButton.setTooltip(GuiUtil.createTooltip(Message.get("MainTabPane.clusteringTab.moleculesButton.tooltip")));
        tmpMoleculesButton.disableProperty().bind(Bindings.or(tmpBlocked, this.tableView.numberOfSelectedClustersProperty().isEqualTo(0)));
        tmpMoleculesButton.setOnAction(anEvent -> this.openClusterMoleculesTab());
        this.tab.addNodeToFirstActionRow(tmpMoleculesButton);
        //second action row: the steps, the parameter scan and the cancel button
        ObservableBooleanValue tmpActionsBlocked = this.clusteringViewController.createActionsBlockedBinding();
        this.finerButton = GuiUtil.getButtonOfStandardSize(Message.get("MainTabPane.clusteringTab.finerButton.text"));
        this.finerButton.setTooltip(GuiUtil.createTooltip(Message.get("MainTabPane.clusteringTab.finerButton.tooltip")));
        this.finerButton.disableProperty().bind(Bindings.or(tmpActionsBlocked, this.isFinerUnavailable));
        this.finerButton.setOnAction(anEvent -> this.startStep(StepDirection.FINER));
        this.tab.addNodeToSecondActionRow(this.finerButton);
        this.coarserButton = GuiUtil.getButtonOfStandardSize(Message.get("MainTabPane.clusteringTab.coarserButton.text"));
        this.coarserButton.setTooltip(GuiUtil.createTooltip(Message.get("MainTabPane.clusteringTab.coarserButton.tooltip")));
        this.coarserButton.disableProperty().bind(Bindings.or(tmpActionsBlocked, this.isCoarserUnavailable));
        this.coarserButton.setOnAction(anEvent -> this.startStep(StepDirection.COARSER));
        this.tab.addNodeToSecondActionRow(this.coarserButton);
        Button tmpScanButton = GuiUtil.getButtonOfStandardSize(Message.get("MainTabPane.clusteringTab.scanButton.text"));
        tmpScanButton.setTooltip(GuiUtil.createTooltip(Message.get("MainTabPane.clusteringTab.scanButton.tooltip")));
        tmpScanButton.disableProperty().bind(Bindings.createBooleanBinding(tmpActionsBlocked::get, tmpActionsBlocked));
        tmpScanButton.setOnAction(anEvent -> this.openParameterScan());
        this.tab.addNodeToSecondActionRow(tmpScanButton);
        this.tab.addNodeToSecondActionRow(this.clusteringViewController.createCancelJobButton());
        //view buttons
        Button tmpOverviewButton = GuiUtil.getButtonOfStandardSize(Message.get("MainView.showOverviewViewButton.text"));
        tmpOverviewButton.setTooltip(GuiUtil.createTooltip(Message.get("MainTabPane.clusteringTab.overviewButton.tooltip")));
        tmpOverviewButton.setOnAction(anEvent -> this.openRepresentativesOverview());
        this.tab.addNodeToViewButtonRow(tmpOverviewButton);
        Button tmpHistogramButton = GuiUtil.getButtonOfStandardSize(Message.get("MainView.showHistogramViewButton.text"));
        tmpHistogramButton.setTooltip(GuiUtil.createTooltip(Message.get("MainTabPane.clusteringTab.histogramButton.tooltip")));
        tmpHistogramButton.setOnAction(anEvent -> this.openHistogram());
        this.tab.addNodeToViewButtonRow(tmpHistogramButton);
    }
    //
    /**
     * Applies the result of a finished step: a changed result is shown; without change, the direction is disabled (all
     * further steps are now kept with the current number of clusters); a cancelled step shows the result it ended with,
     * if there is one (the result of the completed epochs of the interrupted clustering, or a complete result of the
     * next plateau), otherwise the tab stays as it was. The status bar tells the outcome.
     *
     * @param aRun run the step started from
     * @param aStepResult result of the step
     */
    private void finishStep(ClusteringRun aRun, ResolutionStepResult aStepResult) {
        boolean tmpIsFiner = aStepResult.direction() == StepDirection.FINER;
        ClusteringTabController.LOGGER.log(Level.INFO, "Step {0}: {1}, {2} results evaluated, {3} clusterings calculated.",
                new Object[] {aStepResult.direction(), aStepResult.status(), aStepResult.evaluatedResults().size(),
                        aStepResult.numberOfClusterings()});
        switch (aStepResult.status()) {
            case CHANGED -> {
                ClusteringRun tmpNewRun = aRun.withResult(aStepResult.result());
                this.showRun(tmpNewRun);
                this.clusteringViewController.finishJob(ClusteringViewController.createResultStatusText(tmpNewRun));
            }
            case NO_CHANGE -> {
                this.updateStepAvailability();
                this.clusteringViewController.finishJob(Message.get(tmpIsFiner ? "ClusteringTabController.noFinerClustering.status"
                        : "ClusteringTabController.noCoarserClustering.status"));
            }
            case CANCELLED -> {
                if (aStepResult.result() == null) {
                    this.updateStepAvailability();
                    this.clusteringViewController.finishJob(Message.get("ClusteringTabController.stepCancelled.status"));
                } else {
                    ClusteringRun tmpNewRun = aRun.withResult(aStepResult.result());
                    this.showRun(tmpNewRun);
                    String tmpStatus = ClusteringViewController.createResultStatusText(tmpNewRun.getResult());
                    if (!tmpNewRun.getResult().isCancelled()) {
                        //a complete result, but the step did not reach the coarsest step of the plateau
                        tmpStatus = tmpStatus + " - " + Message.get("ClusteringTabController.stepCancelledOnPlateau.status");
                    }
                    this.clusteringViewController.finishJob(tmpStatus);
                }
            }
            default -> throw new IllegalStateException("Unknown step status " + aStepResult.status());
        }
    }
    //
    /**
     * Opens a new histogram window of this tab for the current run in the profile of the given cluster; without a
     * molecular descriptor in the features, the profile shows only the fragments.
     *
     * @param aClusterNumber cluster number (1 to n); another value gives cluster 1
     * @return true if the window is shown
     */
    private boolean openHistogramWindow(int aClusterNumber) {
        DescriptorHistogramViewController tmpController = new DescriptorHistogramViewController(this.mainStage, this.settingsContainer,
                this.clusteringViewController.getConfiguration(), this.clusteringViewController.getStatusBarUpdater(), this.run,
                this.tab.getTitle(), aClusterNumber, this);
        this.histogramViewController = tmpController;
        tmpController.show();
        return true;
    }
    //
    /**
     * Opens the overview of the cluster representatives of the given run after it was shown by
     * {@link #showRun(ClusteringRun)}, if the tab still shows this run, the tab is in the main tab pane, the run has a
     * cluster and no modal window of the main window is showing (e.g. an overview or the settings).
     *
     * @param aRun run shown by the tab
     * @return true if the overview was opened
     */
    private boolean openRepresentativesOverviewOfShownRun(ClusteringRun aRun) {
        if (this.run != aRun || this.tab.getTabPane() == null || aRun.getResult().getNumberOfClusters() == 0
                || ClusteringTabController.isModalWindowShowing(this.mainStage)) {
            return false;
        }
        this.openRepresentativesOverview();
        return true;
    }
    //
    /**
     * Sets the tooltip of the result line only if it adds something: the whole line if it is cut, and why molecules could
     * not be clustered if there are such molecules; otherwise the line has no tooltip.
     */
    private void updateSummaryTooltip() {
        if (this.run == null) {
            return;
        }
        List<String> tmpLines = new ArrayList<>(2);
        String tmpText = this.summaryLabel.getText();
        Text tmpMeasure = new Text(tmpText);
        tmpMeasure.setFont(this.summaryLabel.getFont());
        double tmpAvailableWidth = this.summaryLabel.getWidth() - this.summaryLabel.getPadding().getLeft() - this.summaryLabel.getPadding().getRight();
        if (this.summaryLabel.getWidth() > 0.0 && tmpMeasure.getLayoutBounds().getWidth() > tmpAvailableWidth) {
            tmpLines.add(tmpText);
        }
        int tmpUnclustered = this.run.getResult().getNumberOfUnclusteredRows();
        if (tmpUnclustered > 0) {
            tmpLines.add(String.format(Message.get("ClusteringTabController.tooltip.unclustered"), tmpUnclustered));
        }
        this.summaryLabel.setTooltip(tmpLines.isEmpty() ? null : GuiUtil.createTooltip(String.join("\n", tmpLines)));
    }
    //
    /**
     * Opens the molecules of the cluster of the selected cell of the table in the overview.
     */
    private void openSelectedClusterOverview() {
        ClusterSummary tmpSummary = this.tableView.getSelectedCluster();
        if (this.run == null || tmpSummary == null) {
            return;
        }
        this.openClusterOverview(this.run, tmpSummary, this.tab.getTitle(), this.mainStage);
    }
    //
    /**
     * Opens the molecules of the given cluster in a new overview, the representative first (highlighted), then the other
     * members in descending similarity to the representative (see
     * {@link ClusteringTableUtil#getClusterMolecules(ClusteringRun, ClusterSummary)}).
     *
     * @param aRun run of the cluster
     * @param aSummary summary of the cluster
     * @param aTitle title of the clustering tab
     * @param anOwnerStage owner of the overview window
     */
    private void openClusterOverview(ClusteringRun aRun, ClusterSummary aSummary, String aTitle, Stage anOwnerStage) {
        List<MoleculeDataModel> tmpMolecules = ClusteringTableUtil.getClusterMolecules(aRun, aSummary);
        //a new controller, so that it can be opened from the overview of the representatives
        this.clusteringViewController.createOverviewViewController().initializeAndShowOverviewView(anOwnerStage,
                OverviewViewController.DataSources.CLUSTER,
                String.format(Message.get("ClusteringTabController.clusterOverview.title"), aTitle, aSummary.clusterNumber()),
                tmpMolecules);
    }
    //
    /**
     * Returns the title of the tab for the given number of clusters, e.g. "Clustering - Molecules (12)".
     *
     * @param aNumberOfClusters number of clusters
     * @return title
     */
    private String createTitle(int aNumberOfClusters) {
        return Message.get("MainTabPane.clusteringTab.title") + " - " + this.sourceDisplayName + " (" + aNumberOfClusters + ")";
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private static methods" defaultstate="collapsed">
    /**
     * Returns whether a modal window that blocks the given main window is showing: an application-modal window, or a
     * window-modal window whose owner is the main window or a window owned by it.
     *
     * @param aMainWindow main window
     * @return true if such a window is showing
     */
    static boolean isModalWindowShowing(Window aMainWindow) {
        for (Window tmpWindow : Window.getWindows()) {
            if (tmpWindow == aMainWindow || !tmpWindow.isShowing() || !(tmpWindow instanceof Stage tmpStage)
                    || tmpStage.getModality() == Modality.NONE) {
                continue;
            }
            if (tmpStage.getModality() == Modality.APPLICATION_MODAL) {
                return true;
            }
            for (Window tmpOwner = tmpStage.getOwner(); tmpOwner != null;
                    tmpOwner = tmpOwner instanceof Stage tmpOwnerStage ? tmpOwnerStage.getOwner() : null) {
                if (tmpOwner == aMainWindow) {
                    return true;
                }
            }
        }
        return false;
    }
    //
    /**
     * Formats a share as percentage with up to two decimal places, e.g. "90 %" or "0.5 %".
     *
     * @param aShare share in [0,1]
     * @return formatted percentage
     */
    static String formatShare(double aShare) {
        return new DecimalFormat("0.##", DecimalFormatSymbols.getInstance(Locale.ENGLISH)).format(100.0 * aShare) + " %";
    }
    //
    /**
     * Returns the tooltip of a clustering tab: algorithm, numbers of molecules and clusters, molecules that could not be
     * clustered, feature columns used and removed by the filter, COUNT columns left untransformed because of negative
     * values, the fragment fingerprint with the numbers of fragments its limits dropped, and the hints of the result;
     * not the resolution value.
     *
     * @param aRun clustering run
     * @return tooltip text, one line per piece of information
     */
    static String createTooltipText(ClusteringRun aRun) {
        ClusteringResult tmpResult = aRun.getResult();
        List<String> tmpLines = new ArrayList<>(6);
        tmpLines.add(String.format(Message.get("ClusteringTabController.tooltip.summary"), aRun.getAlgorithmDisplayName(),
                tmpResult.getRowCount(), tmpResult.getNumberOfClusters()));
        if (tmpResult.getNumberOfUnclusteredRows() > 0) {
            tmpLines.add(String.format(Message.get("ClusteringTabController.tooltip.unclustered"), tmpResult.getNumberOfUnclusteredRows()));
        }
        tmpLines.add(String.format(Message.get("ClusteringTabController.tooltip.features"), aRun.getPreparedMatrix().getColumnCount(),
                aRun.getRemovedFeatures().size()));
        if (!aRun.getUntransformedColumns().isEmpty()) {
            tmpLines.add(String.format(Message.get("ClusteringTabController.tooltip.untransformed"), aRun.getUntransformedColumns().size(),
                    String.join(", ", aRun.getUntransformedColumns().stream().map(FeatureColumn::name).toList())));
        }
        if (aRun.getFragmentationName() != null) {
            tmpLines.add(String.format(Message.get("ClusteringTabController.tooltip.fragmentFingerprint"), aRun.getFragmentationName()));
            FragmentFingerprintSource.DictionaryStatistics tmpStatistics = aRun.getFragmentDictionaryStatistics();
            if (tmpStatistics != null) {
                FragmentFingerprintSource.Limits tmpLimits = tmpStatistics.limits();
                tmpLines.add(String.format(Message.get("ClusteringTabController.tooltip.fragmentDictionary"), tmpStatistics.numberOfColumns(),
                        tmpStatistics.numberOfFragments(), tmpStatistics.droppedByHeavyAtoms(), tmpLimits.minimumNumberOfHeavyAtoms(),
                        tmpStatistics.droppedByMinimumFrequency(), tmpStatistics.droppedByMinimumShare(),
                        ClusteringTabController.formatShare(tmpLimits.minimumMoleculeShare()), tmpStatistics.droppedByMaximumShare(),
                        ClusteringTabController.formatShare(tmpLimits.maximumMoleculeShare()), tmpStatistics.numberOfFragmentedMolecules(),
                        tmpStatistics.droppedByMaximumNumber(), tmpLimits.maximumNumberOfFragments()));
            }
        }
        tmpLines.addAll(ClusteringViewController.createResultHints(tmpResult));
        return String.join("\n", tmpLines);
    }
    //</editor-fold>
}
