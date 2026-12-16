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
import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.gui.views.AbstractClusteringExportView;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.io.ClusteringDataExport;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;
import de.unijena.cheminf.mortar.model.util.LogUtil;

import javafx.beans.property.ReadOnlyBooleanProperty;
import javafx.beans.property.ReadOnlyBooleanWrapper;
import javafx.collections.FXCollections;
import javafx.concurrent.Task;
import javafx.scene.Scene;
import javafx.scene.control.Tab;
import javafx.scene.image.Image;
import javafx.stage.DirectoryChooser;
import javafx.stage.Modality;
import javafx.stage.Stage;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.InvalidPathException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Objects;
import java.util.Set;
import java.util.concurrent.CancellationException;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.function.BooleanSupplier;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Common part of the controllers of the export dialogs of the clustering (File &gt; Export): the export of the
 * clustering data ({@link ClusteringDataExportViewController}), the diverse subset
 * ({@link DiverseSubsetExportViewController}) and the training/test split ({@link TrainTestSplitExportViewController}),
 * whose views share the layout of {@link AbstractClusteringExportView}.
 * <p>
 * The dialog is modal and owned by the main window. "Data" offers every clustering tab (by its title) and, if the
 * concrete dialog offers it, the descriptors tab ("Descriptors"); preselected is the selected tab if it is one of them,
 * otherwise the clustering tab selected last, otherwise "Descriptors". "Clusters" offers "All (n)" and "Selected only
 * (k)", the clusters selected in the first column of the clustering tab; "Selected only" is disabled for "Descriptors"
 * and while all or no clusters are selected, and "All" is chosen whenever the dialog opens or the data changes.
 * "Folder" starts with the recent directory of MORTAR; "Export" is disabled while the input of the concrete dialog is
 * invalid, the folder does not exist or an export runs.
 * <p>
 * "Export" closes the dialog, makes the folder the recent directory and runs the export in a background thread with the
 * conventions of the {@link CsvExportRunner}: the status bar shows "Exporting" while it runs and the text of the concrete
 * dialog at the end, an error is shown in the exception dialog, and a cancelled or failed export leaves nothing behind.
 * A running export is cancelled by {@link #cancelExport()}, e.g. when new molecules are imported, or by
 * {@link #cancelExportAndGetThread()} when MORTAR is closed.
 *
 * @param <V> type of the view
 * @param <R> type of the result of the export
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public abstract class AbstractClusteringExportViewController<V extends AbstractClusteringExportView, R> {
    //<editor-fold desc="Record DataEntry" defaultstate="collapsed">
    /**
     * Entry of the data combo box.
     *
     * @param name name shown in the combo box, the title of the clustering tab or "Descriptors"
     * @param tabController controller of the clustering tab, null for the descriptors tab
     */
    record DataEntry(String name, ClusteringTabController tabController) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="Interface ExportJob" defaultstate="collapsed">
    /**
     * Export that runs in the background thread, created with a snapshot of the data and the options of the dialog.
     *
     * @param <T> type of the result
     */
    @FunctionalInterface
    protected interface ExportJob<T> {
        /**
         * Runs the export.
         *
         * @param anIsCancelledSupplier returns true if the export is to be cancelled
         * @return result
         * @throws Exception if the export fails or is cancelled
         */
        T run(BooleanSupplier anIsCancelledSupplier) throws Exception;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(AbstractClusteringExportViewController.class.getName());
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Controller of the clustering part of the main view with the tabs.
     */
    private final ClusteringViewController clusteringViewController;
    /**
     * Main stage, owner of the dialog.
     */
    private final Stage mainStage;
    /**
     * True while an export runs.
     */
    private final ReadOnlyBooleanWrapper isRunning;
    //</editor-fold>
    //
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * Dialog window, null if not shown.
     */
    private Stage stage;
    /**
     * View of the dialog, null if not shown.
     */
    private V view;
    /**
     * Entries of the data combo box of the shown dialog.
     */
    private List<DataEntry> dataEntryList;
    /**
     * Cancellation flag of the running or last export, null before the first export.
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
     * Constructor; the dialog is shown by {@link #show()}.
     *
     * @param aClusteringViewController controller of the clustering part of the main view
     * @param aMainStage main stage, owner of the dialog
     * @throws NullPointerException if a parameter is null
     */
    protected AbstractClusteringExportViewController(ClusteringViewController aClusteringViewController, Stage aMainStage)
            throws NullPointerException {
        this.clusteringViewController = Objects.requireNonNull(aClusteringViewController, "Given clustering view controller is null.");
        this.mainStage = Objects.requireNonNull(aMainStage, "Given main stage is null.");
        this.isRunning = new ReadOnlyBooleanWrapper(this, "isRunning", false);
        this.isRunning.addListener((anObservable, anOldValue, aNewValue) -> this.updateExportButton());
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Creates and shows the dialog, see the class description, or brings the shown one to the front.
     *
     * @return true if the dialog is shown; false if there is no data to export
     */
    public boolean show() {
        if (this.stage != null && this.stage.isShowing()) {
            this.stage.toFront();
            return true;
        }
        List<DataEntry> tmpEntries = this.createDataEntries();
        if (tmpEntries.isEmpty()) {
            return false;
        }
        this.dataEntryList = tmpEntries;
        this.view = this.createView();
        this.stage = new Stage();
        this.stage.initOwner(this.mainStage);
        this.stage.initModality(Modality.WINDOW_MODAL);
        this.stage.setTitle(this.getTitle());
        IConfiguration tmpConfiguration = this.clusteringViewController.getConfiguration();
        String tmpIconURL = this.getClass().getClassLoader().getResource(tmpConfiguration.getProperty("mortar.imagesFolder")
                + tmpConfiguration.getProperty("mortar.logo.icon.name")).toExternalForm();
        this.stage.getIcons().add(new Image(tmpIconURL));
        //data
        this.view.getDataComboBox().setItems(FXCollections.observableArrayList(tmpEntries.stream().map(DataEntry::name).toList()));
        this.view.getDataComboBox().getSelectionModel().select(tmpEntries.indexOf(this.getPreselectedDataEntry(tmpEntries)));
        this.view.getDataComboBox().getSelectionModel().selectedIndexProperty().addListener((anObservable, anOldIndex, aNewIndex) ->
                this.updateForData());
        //clusters: "All" whenever the dialog opens
        this.view.getAllClustersRadioButton().setSelected(true);
        this.view.getSelectedClustersRadioButton().selectedProperty().addListener((anObservable, anOldValue, aNewValue) ->
                this.updateForClusters());
        this.initializeOptions();
        //folder
        this.view.getFolderTextField().setText(this.getSettingsContainer().getRecentDirectoryPathSetting());
        this.view.getFolderTextField().textProperty().addListener((anObservable, anOldValue, aNewValue) -> this.updateExportButton());
        this.view.getBrowseButton().setOnAction(anEvent -> this.chooseFolder());
        //buttons
        this.view.getCancelButton().setOnAction(anEvent -> this.close());
        this.view.getExportButton().setOnAction(anEvent -> this.startExport());
        this.updateForData();
        this.stage.setOnHidden(anEvent -> {
            this.stage = null;
            this.view = null;
            this.dataEntryList = null;
        });
        this.stage.setScene(new Scene(this.view));
        this.stage.sizeToScene();
        this.stage.setResizable(false);
        this.stage.show();
        return true;
    }
    //
    /**
     * Starts the export with the state of the shown dialog; the dialog is closed. Nothing happens if the dialog is not
     * shown, "Export" is disabled or the text of the folder field is no valid path, see {@link #toFolderPath(String)}.
     *
     * @return true if the export was started
     */
    public boolean startExport() {
        if (this.view == null || this.view.getExportButton().isDisabled()) {
            return false;
        }
        Path tmpParentFolder = AbstractClusteringExportViewController.toFolderPath(this.view.getFolderTextField().getText());
        if (tmpParentFolder == null) {
            return false;
        }
        //a snapshot of the data and the options, so that the export can run in the background
        ExportJob<R> tmpJob = this.createExportJob(this.getSelectedDataEntry(), tmpParentFolder);
        try {
            this.getSettingsContainer().setRecentDirectoryPathSetting(tmpParentFolder.toString());
        } catch (IllegalArgumentException anException) {
            AbstractClusteringExportViewController.LOGGER.log(Level.WARNING, "Recent directory not set: " + tmpParentFolder, anException);
        }
        this.close();
        this.runExport(tmpParentFolder, tmpJob);
        return true;
    }
    //
    /**
     * Closes the dialog without export.
     */
    public void close() {
        if (this.stage != null) {
            this.stage.close();
        }
    }
    //
    /**
     * Cancels a running export: it stops at its next check, and its temporary folder is deleted.
     */
    public void cancelExport() {
        if (this.isRunning.get() && this.exportCancelledFlag != null) {
            this.exportCancelledFlag.set(true);
        }
    }
    //
    /**
     * Cancels a running export, see {@link #cancelExport()}, and returns its thread, so that the caller can wait until
     * the thread has deleted its temporary folder, e.g. before the application exits.
     *
     * @return thread of the export if it is still alive, otherwise null
     */
    public Thread cancelExportAndGetThread() {
        this.cancelExport();
        Thread tmpThread = this.exportThread;
        return tmpThread != null && tmpThread.isAlive() ? tmpThread : null;
    }
    //
    /**
     * Returns the property that is true while an export runs.
     *
     * @return read-only property
     */
    public ReadOnlyBooleanProperty isRunningProperty() {
        return this.isRunning.getReadOnlyProperty();
    }
    //
    /**
     * Returns the dialog window.
     *
     * @return stage, null if the dialog is not shown
     */
    public Stage getStage() {
        return this.stage;
    }
    //
    /**
     * Returns the view of the dialog.
     *
     * @return view, null if the dialog is not shown
     */
    public V getView() {
        return this.view;
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private static methods" defaultstate="collapsed">
    /**
     * Returns whether "Selected only" can be chosen: for a clustering whose tab has some, but not all clusters selected.
     *
     * @param aHasRun true if the data is a clustering
     * @param aNumberOfClusters number of clusters of the clustering
     * @param aNumberOfSelectedClusters number of selected clusters
     * @return true if "Selected only" is enabled
     */
    static boolean isSelectedClustersExportPossible(boolean aHasRun, int aNumberOfClusters, int aNumberOfSelectedClusters) {
        return aHasRun && aNumberOfSelectedClusters > 0 && aNumberOfSelectedClusters < aNumberOfClusters;
    }
    //
    /**
     * Returns the cluster indices of the given cluster numbers as shown in the GUI.
     *
     * @param aClusterNumberList cluster numbers (1 to n)
     * @return new set of cluster indices (0 to n-1)
     */
    static Set<Integer> toClusterIndices(List<Integer> aClusterNumberList) {
        Set<Integer> tmpIndices = new HashSet<>(aClusterNumberList.size() * 2);
        for (int tmpNumber : aClusterNumberList) {
            tmpIndices.add(tmpNumber - 1);
        }
        return tmpIndices;
    }
    //
    /**
     * Returns the path of the given text of the folder field, without leading and trailing white space.
     *
     * @param aFolderText text of the folder field, may be null
     * @return path, null if the text is null, blank or no valid path on this platform (e.g. with a character that the
     *         file system does not allow, such as a NUL character or, on Windows, one of ? * " &lt; &gt; |)
     */
    static Path toFolderPath(String aFolderText) {
        if (aFolderText == null || aFolderText.isBlank()) {
            return null;
        }
        try {
            return Path.of(aFolderText.strip());
        } catch (InvalidPathException anException) {
            return null;
        }
    }
    //
    /**
     * Returns whether the given text of the folder field names an existing folder, see {@link #toFolderPath(String)}.
     *
     * @param aFolderText text of the folder field, may be null
     * @return true if the text is a valid path of an existing folder
     */
    static boolean isExistingFolder(String aFolderText) {
        Path tmpFolder = AbstractClusteringExportViewController.toFolderPath(aFolderText);
        return tmpFolder != null && Files.isDirectory(tmpFolder);
    }
    //</editor-fold>
    //
    //<editor-fold desc="protected methods" defaultstate="collapsed">
    /**
     * Creates the view of the dialog.
     *
     * @return new view
     */
    protected abstract V createView();
    //
    /**
     * Returns the title of the dialog window.
     *
     * @return title
     */
    protected abstract String getTitle();
    //
    /**
     * Returns the start of the name of the export folder, see
     * {@link ClusteringDataExport#createFolderName(String, String, java.time.LocalDateTime)}.
     *
     * @return folder name prefix
     */
    protected abstract String getFolderNamePrefix();
    //
    /**
     * Sets up the controls of the options of the concrete dialog; called once by {@link #show()} after the view was
     * created.
     */
    protected abstract void initializeOptions();
    //
    /**
     * Updates the controls of the options of the concrete dialog for the chosen data; called whenever the data changes,
     * before {@link #updateOptionsForClusters(DataEntry, ClusteringRun)}.
     *
     * @param anEntry chosen data
     * @param aRun clustering run of the data, null for the descriptors tab
     */
    protected abstract void updateOptionsForData(DataEntry anEntry, ClusteringRun aRun);
    //
    /**
     * Updates the controls of the options of the concrete dialog for the chosen clusters ("All" or "Selected only");
     * called whenever the data or the choice of the clusters changes. Does nothing by default.
     *
     * @param anEntry chosen data
     * @param aRun clustering run of the data, null for the descriptors tab
     */
    protected void updateOptionsForClusters(DataEntry anEntry, ClusteringRun aRun) {
        //nothing by default
    }
    //
    /**
     * Returns whether the input of the options of the concrete dialog allows an export.
     *
     * @return true if valid
     */
    protected abstract boolean isInputValid();
    //
    /**
     * Creates the export with a snapshot of the data and the options of the shown dialog, called on the application
     * thread when "Export" is clicked.
     *
     * @param anEntry chosen data
     * @param aParentFolder folder in which the export folder is created
     * @return export job
     */
    protected abstract ExportJob<R> createExportJob(DataEntry anEntry, Path aParentFolder);
    //
    /**
     * Returns the text of the status bar after a successful export.
     *
     * @param aResult result of the export
     * @return status text
     */
    protected abstract String getFinishedStatus(R aResult);
    //
    /**
     * Returns the header of the dialog of a failed export.
     *
     * @return header text
     */
    protected abstract String getErrorHeader();
    //
    /**
     * Returns the entries of the data combo box: the clustering tabs in the order of the tabs; the export of the
     * clustering data adds the descriptors tab.
     *
     * @return new list of entries, empty if there is no data
     */
    protected List<DataEntry> createDataEntries() {
        List<DataEntry> tmpEntries = new ArrayList<>();
        for (ClusteringTabController tmpController : this.clusteringViewController.getShownClusteringTabControllers()) {
            tmpEntries.add(new DataEntry(tmpController.getTab().getTitle(), tmpController));
        }
        return tmpEntries;
    }
    //
    /**
     * Returns the entry chosen in the data combo box.
     *
     * @return entry
     */
    protected DataEntry getSelectedDataEntry() {
        int tmpIndex = Math.max(0, this.view.getDataComboBox().getSelectionModel().getSelectedIndex());
        return this.dataEntryList.get(tmpIndex);
    }
    //
    /**
     * Returns whether only the selected clusters are used: "Selected only" is chosen and enabled.
     *
     * @return true for the selected clusters
     */
    protected boolean isSelectedClustersExport() {
        return this.view.getSelectedClustersRadioButton().isSelected() && !this.view.getSelectedClustersRadioButton().isDisabled();
    }
    //
    /**
     * Returns the data of the given clustering tab for the export, restricted to its selected clusters if "Selected
     * only" is chosen.
     *
     * @param anEntry entry of a clustering tab
     * @param aProfileFragmentationName fragmentation of the fragment profiles, null for none
     * @return data snapshot
     */
    protected ClusteringDataExport.Data createRunData(DataEntry anEntry, String aProfileFragmentationName) {
        ClusteringTabController tmpTabController = anEntry.tabController();
        ClusteringDataExport.Data tmpData = ClusteringDataExport.Data.ofRun(anEntry.name(), tmpTabController.getSourceDisplayName(),
                tmpTabController.getRun(), tmpTabController.getFeatureSetup(), aProfileFragmentationName);
        if (this.isSelectedClustersExport()) {
            tmpData = tmpData.withExportedClusters(tmpTabController.getSelectedClusterNumbers());
        }
        return tmpData;
    }
    //
    /**
     * Disables "Export" while the input is invalid, the folder does not exist or an export runs.
     */
    protected final void updateExportButton() {
        if (this.view == null) {
            return;
        }
        boolean tmpIsFolder = AbstractClusteringExportViewController.isExistingFolder(this.view.getFolderTextField().getText());
        this.view.getExportButton().setDisable(!this.isInputValid() || !tmpIsFolder || this.isRunning.get());
    }
    //
    /**
     * Returns the controller of the clustering part of the main view.
     *
     * @return clustering view controller
     */
    protected ClusteringViewController getClusteringViewController() {
        return this.clusteringViewController;
    }
    //
    /**
     * Returns the global settings.
     *
     * @return settings container
     */
    protected SettingsContainer getSettingsContainer() {
        return this.clusteringViewController.getSettingsContainer();
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Returns the preselected entry: the selected tab if it is one of the entries, otherwise the clustering tab selected
     * last, otherwise the descriptors tab, otherwise the first entry.
     *
     * @param anEntryList entries, at least one
     * @return entry
     */
    private DataEntry getPreselectedDataEntry(List<DataEntry> anEntryList) {
        Tab tmpSelectedTab = this.clusteringViewController.getMainTabPane().getSelectionModel().getSelectedItem();
        DataEntry tmpDescriptorsEntry = null;
        for (DataEntry tmpEntry : anEntryList) {
            if (tmpEntry.tabController() == null) {
                tmpDescriptorsEntry = tmpEntry;
                if (tmpSelectedTab != null && tmpSelectedTab == this.clusteringViewController.getDescriptorsTab()) {
                    return tmpEntry;
                }
            } else if (tmpEntry.tabController().getTab() == tmpSelectedTab) {
                return tmpEntry;
            }
        }
        ClusteringTabController tmpLastShown = this.clusteringViewController.getLastShownClusteringTabController();
        for (DataEntry tmpEntry : anEntryList) {
            if (tmpLastShown != null && tmpEntry.tabController() == tmpLastShown) {
                return tmpEntry;
            }
        }
        return tmpDescriptorsEntry != null ? tmpDescriptorsEntry : anEntryList.getFirst();
    }
    //
    /**
     * Updates the dialog for the chosen data: the options of the concrete dialog, the radio buttons of the clusters
     * ("All" chosen), the line of the new folder and "Export".
     */
    private void updateForData() {
        DataEntry tmpEntry = this.getSelectedDataEntry();
        ClusteringRun tmpRun = tmpEntry.tabController() == null ? null : tmpEntry.tabController().getRun();
        this.updateOptionsForData(tmpEntry, tmpRun);
        //clusters: "Selected only" for a clustering with some, not all clusters selected
        int tmpNumberOfClusters = tmpRun == null ? 0 : tmpRun.getResult().getNumberOfClusters();
        int tmpNumberOfSelected = tmpRun == null ? 0 : tmpEntry.tabController().getSelectedClusterNumbers().size();
        String tmpAllText = Message.get("ClusteringDataExportView.allClusters.text");
        String tmpSelectedText = Message.get("ClusteringDataExportView.selectedClusters.text");
        this.view.getAllClustersRadioButton().setText(tmpRun == null ? tmpAllText
                : String.format(Message.get("ClusteringDataExportView.clusterCount.text"), tmpAllText, tmpNumberOfClusters));
        this.view.getSelectedClustersRadioButton().setText(tmpRun == null ? tmpSelectedText
                : String.format(Message.get("ClusteringDataExportView.clusterCount.text"), tmpSelectedText, tmpNumberOfSelected));
        this.view.getSelectedClustersRadioButton().setDisable(!AbstractClusteringExportViewController.isSelectedClustersExportPossible(
                tmpRun != null, tmpNumberOfClusters, tmpNumberOfSelected));
        this.view.getAllClustersRadioButton().setDisable(tmpRun == null);
        this.view.getAllClustersRadioButton().setSelected(true);
        this.view.getNewFolderLabel().setText(String.format(Message.get("ClusteringDataExportView.newFolder.text"),
                this.getFolderNamePrefix() + ClusteringDataExport.toFolderNamePart(tmpEntry.name()) + "_"
                        + Message.get("ClusteringDataExportView.newFolder.dateTime")));
        this.updateForClusters();
    }
    //
    /**
     * Updates the options of the concrete dialog and "Export" for the chosen data and clusters.
     */
    private void updateForClusters() {
        if (this.view == null) {
            return;
        }
        DataEntry tmpEntry = this.getSelectedDataEntry();
        this.updateOptionsForClusters(tmpEntry, tmpEntry.tabController() == null ? null : tmpEntry.tabController().getRun());
        this.updateExportButton();
    }
    //
    /**
     * Opens the directory chooser in the folder of the text field (or the recent directory) and puts the chosen folder
     * into the text field.
     */
    private void chooseFolder() {
        DirectoryChooser tmpDirectoryChooser = new DirectoryChooser();
        tmpDirectoryChooser.setTitle(Message.get("Exporter.directoryChooser.title"));
        String tmpText = this.view.getFolderTextField().getText();
        File tmpInitialFolder = tmpText == null || tmpText.isBlank() ? null : new File(tmpText.strip());
        if (tmpInitialFolder == null || !tmpInitialFolder.isDirectory()) {
            tmpInitialFolder = new File(this.getSettingsContainer().getRecentDirectoryPathSetting());
        }
        if (!tmpInitialFolder.isDirectory()) {
            tmpInitialFolder = new File(SettingsContainer.RECENT_DIRECTORY_PATH_SETTING_DEFAULT);
        }
        tmpDirectoryChooser.setInitialDirectory(tmpInitialFolder);
        File tmpFolder = tmpDirectoryChooser.showDialog(this.stage);
        if (tmpFolder != null) {
            this.view.getFolderTextField().setText(tmpFolder.getAbsolutePath());
        }
    }
    //
    /**
     * Runs the given export in a background thread, see the class description.
     *
     * @param aParentFolder folder in which the export folder is created
     * @param aJob export job
     */
    private void runExport(Path aParentFolder, ExportJob<R> aJob) {
        AtomicBoolean tmpIsCancelled = new AtomicBoolean(false);
        Task<R> tmpTask = new Task<>() {
            @Override
            protected R call() throws Exception {
                return aJob.run(tmpIsCancelled::get);
            }
        };
        Thread tmpThread = new Thread(tmpTask);
        tmpTask.setOnSucceeded(anEvent -> {
            this.isRunning.set(false);
            R tmpResult = tmpTask.getValue();
            String tmpStatus = this.getFinishedStatus(tmpResult);
            this.clusteringViewController.getStatusBarUpdater().accept(tmpThread, tmpStatus);
            AbstractClusteringExportViewController.LOGGER.log(Level.INFO, "{0} ({1})", new Object[] {tmpStatus, tmpResult});
        });
        tmpTask.setOnFailed(anEvent -> {
            this.isRunning.set(false);
            Throwable tmpCause = tmpTask.getException();
            if (tmpCause instanceof CancellationException) {
                this.clusteringViewController.getStatusBarUpdater().accept(tmpThread, Message.get("Status.canceled"));
                AbstractClusteringExportViewController.LOGGER.log(Level.INFO, "Export to {0} cancelled, nothing was written.", aParentFolder);
                return;
            }
            this.clusteringViewController.getStatusBarUpdater().accept(tmpThread, Message.get("Status.failed"));
            AbstractClusteringExportViewController.LOGGER.log(Level.WARNING, String.valueOf(tmpCause), tmpCause);
            GuiUtil.guiExceptionAlert(Message.get("Error.ExceptionAlert.Title"), this.getErrorHeader(),
                    String.format(Message.get("ClusteringDataExportViewController.Error.content"), aParentFolder),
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
        this.clusteringViewController.getStatusBarUpdater().accept(tmpThread, Message.get("Status.exporting"));
        tmpThread.start();
    }
    //</editor-fold>
}
