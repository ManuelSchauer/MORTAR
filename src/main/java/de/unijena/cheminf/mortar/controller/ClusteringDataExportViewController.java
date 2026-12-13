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
import de.unijena.cheminf.mortar.gui.views.ClusteringDataExportView;
import de.unijena.cheminf.mortar.gui.views.DescriptorsDataTableView;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureKind;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.io.ClusteringDataExport;
import de.unijena.cheminf.mortar.model.io.ClusteringExportContent;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;
import de.unijena.cheminf.mortar.model.util.LogUtil;

import javafx.beans.property.ReadOnlyBooleanProperty;
import javafx.beans.property.ReadOnlyBooleanWrapper;
import javafx.collections.FXCollections;
import javafx.concurrent.Task;
import javafx.scene.Scene;
import javafx.scene.control.CheckBox;
import javafx.scene.control.Tab;
import javafx.scene.image.Image;
import javafx.stage.DirectoryChooser;
import javafx.stage.Modality;
import javafx.stage.Stage;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.LocalDateTime;
import java.util.ArrayList;
import java.util.EnumSet;
import java.util.List;
import java.util.Objects;
import java.util.Set;
import java.util.concurrent.CancellationException;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Controls the dialog of the export of clustering data (File &gt; Export &gt; Clustering Data, see
 * {@link ClusteringDataExportView}) and runs the export, see {@link ClusteringDataExport}.
 * <p>
 * The dialog is modal and owned by the main window. "Data" offers every clustering tab (by its title) and, if there is
 * one, the descriptors tab ("Descriptors"); preselected is the selected tab if it is one of them, otherwise the
 * clustering tab selected last, otherwise "Descriptors". A content that cannot be delivered for the chosen data is
 * disabled, and the tooltip of its check box tells why (see
 * {@link ClusteringDataExport#getUnavailabilityReason}). The ticks are remembered for the session (this controller
 * lives as long as the main window); a disabled content keeps its tick for another data. "Clusters" offers "All (n)" and
 * "Selected only (k)", the clusters selected in the first column of the clustering tab; "Selected only" is disabled
 * for "Descriptors" and while all or no clusters are selected, and "All" is chosen whenever the dialog opens or the data
 * changes. With "Selected only", every content is restricted to these clusters, see {@link ClusteringDataExport}. The fragmentation of the
 * fragment profiles is chosen with the rule of the histogram window. "Folder" starts with the recent directory of
 * MORTAR; "Export" is disabled while no available content is ticked, the folder does not exist or an export runs.
 * <p>
 * "Export" closes the dialog, makes the folder the recent directory and runs the export in a background thread with the
 * conventions of the {@link CsvExportRunner}: the status bar shows "Exporting" while it runs and names the new folder at
 * the end (and the number of molecules that could not be written to the SD file), an error is shown in the exception
 * dialog, and a cancelled or failed export leaves nothing behind. A running export is cancelled by {@link #cancelExport()},
 * e.g. when new molecules are imported.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringDataExportViewController {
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
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(ClusteringDataExportViewController.class.getName());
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
     * Ticked contents, remembered for the session.
     */
    private final Set<ClusteringExportContent> tickedContentSet;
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
    private ClusteringDataExportView view;
    /**
     * Entries of the data combo box of the shown dialog.
     */
    private List<DataEntry> dataEntryList;
    /**
     * True while the check boxes are set by the controller, so that their listeners do not change the ticks.
     */
    private boolean isUpdatingCheckBoxes;
    /**
     * Cancellation flag of the running or last export, null before the first export.
     */
    private AtomicBoolean exportCancelledFlag;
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
    public ClusteringDataExportViewController(ClusteringViewController aClusteringViewController, Stage aMainStage)
            throws NullPointerException {
        this.clusteringViewController = Objects.requireNonNull(aClusteringViewController, "Given clustering view controller is null.");
        this.mainStage = Objects.requireNonNull(aMainStage, "Given main stage is null.");
        this.tickedContentSet = EnumSet.copyOf(ClusteringExportContent.DEFAULT_CONTENTS);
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
        this.view = new ClusteringDataExportView();
        this.stage = new Stage();
        this.stage.initOwner(this.mainStage);
        this.stage.initModality(Modality.WINDOW_MODAL);
        this.stage.setTitle(Message.get("ClusteringDataExportView.title"));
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
        //contents
        for (ClusteringExportContent tmpContent : ClusteringExportContent.values()) {
            CheckBox tmpCheckBox = this.view.getContentCheckBox(tmpContent);
            tmpCheckBox.selectedProperty().addListener((anObservable, anOldValue, aNewValue) -> {
                if (!this.isUpdatingCheckBoxes && !tmpCheckBox.isDisabled()) {
                    if (aNewValue) {
                        this.tickedContentSet.add(tmpContent);
                    } else {
                        this.tickedContentSet.remove(tmpContent);
                    }
                }
                this.updateExportButton();
            });
        }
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
     * Starts the export with the state of the shown dialog: the chosen data, the ticked available contents, the
     * fragmentation and the folder; the dialog is closed. Nothing happens if the dialog is not shown or "Export" is
     * disabled.
     *
     * @return true if the export was started
     */
    public boolean startExport() {
        if (this.view == null || this.view.getExportButton().isDisabled()) {
            return false;
        }
        DataEntry tmpEntry = this.getSelectedDataEntry();
        Set<ClusteringExportContent> tmpContents = this.getExportedContents();
        Path tmpParentFolder = Path.of(this.view.getFolderTextField().getText().strip());
        String tmpFragmentationName = tmpContents.contains(ClusteringExportContent.CLUSTER_PROFILES_FRAGMENTS)
                ? this.view.getFragmentationComboBox().getValue() : null;
        //a snapshot of the data, so that the export can run in the background
        ClusteringDataExport.Data tmpData;
        if (tmpEntry.tabController() != null) {
            ClusteringTabController tmpTabController = tmpEntry.tabController();
            tmpData = ClusteringDataExport.Data.ofRun(tmpEntry.name(), tmpTabController.getSourceDisplayName(), tmpTabController.getRun(),
                    tmpTabController.getFeatureSetup(), tmpFragmentationName);
            if (this.isSelectedClustersExport()) {
                tmpData = tmpData.withExportedClusters(tmpTabController.getSelectedClusterNumbers());
            }
        } else {
            DescriptorsDataTableView tmpTableView = this.clusteringViewController.getDescriptorsTableView();
            tmpData = ClusteringDataExport.Data.ofDescriptors(tmpEntry.name(), tmpTableView.getFeatureMatrix(),
                    new ArrayList<>(tmpTableView.getItemsList()), this.clusteringViewController.getClusteringService().createFeaturePreprocessing(),
                    this.clusteringViewController.getDescriptorsFeatureSetup());
        }
        try {
            this.getSettingsContainer().setRecentDirectoryPathSetting(tmpParentFolder.toString());
        } catch (IllegalArgumentException anException) {
            ClusteringDataExportViewController.LOGGER.log(Level.WARNING, "Recent directory not set: " + tmpParentFolder, anException);
        }
        this.close();
        this.runExport(tmpParentFolder, tmpContents, tmpData);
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
    public ClusteringDataExportView getView() {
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
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Returns the entries of the data combo box: the clustering tabs in the order of the tabs, then the descriptors tab.
     *
     * @return new list of entries, empty if there is no data
     */
    private List<DataEntry> createDataEntries() {
        List<DataEntry> tmpEntries = new ArrayList<>();
        for (ClusteringTabController tmpController : this.clusteringViewController.getShownClusteringTabControllers()) {
            tmpEntries.add(new DataEntry(tmpController.getTab().getTitle(), tmpController));
        }
        if (this.clusteringViewController.getDescriptorsTableView() != null) {
            tmpEntries.add(new DataEntry(Message.get("ClusteringDataExportView.descriptorsData.text"), null));
        }
        return tmpEntries;
    }
    //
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
     * Returns the entry chosen in the data combo box.
     *
     * @return entry
     */
    private DataEntry getSelectedDataEntry() {
        int tmpIndex = Math.max(0, this.view.getDataComboBox().getSelectionModel().getSelectedIndex());
        return this.dataEntryList.get(tmpIndex);
    }
    //
    /**
     * Updates the dialog for the chosen data: the availability, ticks and tooltips of the check boxes, the fragmentations
     * of the fragment profiles with the preselection of the histogram window, the line of the new folder and "Export".
     */
    private void updateForData() {
        DataEntry tmpEntry = this.getSelectedDataEntry();
        ClusteringRun tmpRun = tmpEntry.tabController() == null ? null : tmpEntry.tabController().getRun();
        FeatureMatrix tmpMatrix = tmpRun != null ? tmpRun.getRawMatrix() : this.clusteringViewController.getDescriptorsTableView().getFeatureMatrix();
        boolean tmpHasDescriptorColumns = tmpMatrix.getColumnIndices(FeatureKind.MOLECULAR_DESCRIPTOR).length > 0;
        List<String> tmpFragmentationNames = tmpRun == null ? List.of() : ClusteringDataExport.getFragmentationNames(
                tmpEntry.tabController().getFragmentationNamesInCreationOrder(), tmpRun.getMolecules());
        this.isUpdatingCheckBoxes = true;
        try {
            for (ClusteringExportContent tmpContent : ClusteringExportContent.values()) {
                String tmpReason = ClusteringDataExport.getUnavailabilityReason(tmpContent, tmpRun != null, tmpHasDescriptorColumns,
                        !tmpFragmentationNames.isEmpty());
                CheckBox tmpCheckBox = this.view.getContentCheckBox(tmpContent);
                tmpCheckBox.setDisable(tmpReason != null);
                tmpCheckBox.setSelected(tmpReason == null && this.tickedContentSet.contains(tmpContent));
                this.view.setContentTooltipText(tmpContent, tmpReason != null ? tmpReason : tmpContent.getTooltipText());
            }
        } finally {
            this.isUpdatingCheckBoxes = false;
        }
        this.view.getFragmentationComboBox().setItems(FXCollections.observableArrayList(tmpFragmentationNames));
        this.view.getFragmentationComboBox().setValue(tmpRun == null ? null : ClusteringDataExport.getPreselectedFragmentationName(
                tmpFragmentationNames, tmpEntry.tabController().getSourceFragmentationName(), tmpRun.getFragmentationName()));
        this.view.getFragmentationComboBox().setDisable(tmpFragmentationNames.isEmpty());
        //clusters: "Selected only" for a clustering with some, not all clusters selected
        int tmpNumberOfClusters = tmpRun == null ? 0 : tmpRun.getResult().getNumberOfClusters();
        int tmpNumberOfSelected = tmpRun == null ? 0 : tmpEntry.tabController().getSelectedClusterNumbers().size();
        String tmpAllText = Message.get("ClusteringDataExportView.allClusters.text");
        String tmpSelectedText = Message.get("ClusteringDataExportView.selectedClusters.text");
        this.view.getAllClustersRadioButton().setText(tmpRun == null ? tmpAllText
                : String.format(Message.get("ClusteringDataExportView.clusterCount.text"), tmpAllText, tmpNumberOfClusters));
        this.view.getSelectedClustersRadioButton().setText(tmpRun == null ? tmpSelectedText
                : String.format(Message.get("ClusteringDataExportView.clusterCount.text"), tmpSelectedText, tmpNumberOfSelected));
        this.view.getSelectedClustersRadioButton().setDisable(!ClusteringDataExportViewController.isSelectedClustersExportPossible(
                tmpRun != null, tmpNumberOfClusters, tmpNumberOfSelected));
        this.view.getAllClustersRadioButton().setDisable(tmpRun == null);
        this.view.getAllClustersRadioButton().setSelected(true);
        this.view.getNewFolderLabel().setText(String.format(Message.get("ClusteringDataExportView.newFolder.text"),
                ClusteringDataExport.FOLDER_NAME_PREFIX + ClusteringDataExport.toFolderNamePart(tmpEntry.name()) + "_"
                        + Message.get("ClusteringDataExportView.newFolder.dateTime")));
        this.updateExportButton();
    }
    //
    /**
     * Returns whether only the selected clusters are exported: "Selected only" is chosen and enabled.
     *
     * @return true for the export of the selected clusters
     */
    private boolean isSelectedClustersExport() {
        return this.view.getSelectedClustersRadioButton().isSelected() && !this.view.getSelectedClustersRadioButton().isDisabled();
    }
    //
    /**
     * Returns the contents that are ticked and available for the chosen data.
     *
     * @return new set of contents
     */
    private Set<ClusteringExportContent> getExportedContents() {
        Set<ClusteringExportContent> tmpContents = EnumSet.noneOf(ClusteringExportContent.class);
        for (ClusteringExportContent tmpContent : ClusteringExportContent.values()) {
            CheckBox tmpCheckBox = this.view.getContentCheckBox(tmpContent);
            if (tmpCheckBox.isSelected() && !tmpCheckBox.isDisabled()) {
                tmpContents.add(tmpContent);
            }
        }
        return tmpContents;
    }
    //
    /**
     * Disables "Export" while no available content is ticked, the folder does not exist or an export runs.
     */
    private void updateExportButton() {
        if (this.view == null) {
            return;
        }
        String tmpFolder = this.view.getFolderTextField().getText();
        boolean tmpIsFolder = tmpFolder != null && !tmpFolder.isBlank() && Files.isDirectory(Path.of(tmpFolder.strip()));
        this.view.getExportButton().setDisable(this.getExportedContents().isEmpty() || !tmpIsFolder || this.isRunning.get());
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
     * Runs the export in a background thread, see the class description.
     *
     * @param aParentFolder folder in which the export folder is created
     * @param aContentSet contents
     * @param aData data snapshot
     */
    private void runExport(Path aParentFolder, Set<ClusteringExportContent> aContentSet, ClusteringDataExport.Data aData) {
        SettingsContainer tmpSettings = this.getSettingsContainer();
        char tmpSeparator = tmpSettings.getCsvExportSeparatorSettingCharacter();
        boolean tmpIsAlwaysV3000 = tmpSettings.getAlwaysMDLV3000FormatAtExportSetting();
        LocalDateTime tmpDateTime = LocalDateTime.now();
        String tmpFolderName = ClusteringDataExport.createFolderName(aData.dataName(), tmpDateTime);
        AtomicBoolean tmpIsCancelled = new AtomicBoolean(false);
        Task<ClusteringDataExport.Result> tmpTask = new Task<>() {
            @Override
            protected ClusteringDataExport.Result call() throws Exception {
                return ClusteringDataExport.export(aParentFolder, tmpFolderName, aContentSet, aData, tmpSeparator, tmpIsAlwaysV3000,
                        tmpDateTime, tmpIsCancelled::get);
            }
        };
        Thread tmpThread = new Thread(tmpTask);
        tmpTask.setOnSucceeded(anEvent -> {
            this.isRunning.set(false);
            ClusteringDataExport.Result tmpResult = tmpTask.getValue();
            String tmpStatus = String.format(Message.get("ClusteringDataExportViewController.finished.status"), tmpResult.folder().getFileName());
            if (tmpResult.numberOfSkippedMolecules() > 0) {
                tmpStatus = tmpStatus + " - " + String.format(Message.get("ClusteringDataExportViewController.skippedMolecules.status"),
                        tmpResult.numberOfSkippedMolecules());
            }
            this.clusteringViewController.getStatusBarUpdater().accept(tmpThread, tmpStatus);
            ClusteringDataExportViewController.LOGGER.log(Level.INFO, "Clustering data exported to {0}: {1}, {2} molecules skipped.",
                    new Object[] {tmpResult.folder(), tmpResult.fileNames(), tmpResult.numberOfSkippedMolecules()});
        });
        tmpTask.setOnFailed(anEvent -> {
            this.isRunning.set(false);
            Throwable tmpCause = tmpTask.getException();
            if (tmpCause instanceof CancellationException) {
                this.clusteringViewController.getStatusBarUpdater().accept(tmpThread, Message.get("Status.canceled"));
                ClusteringDataExportViewController.LOGGER.log(Level.INFO, "Export of the clustering data to {0} cancelled, nothing was written.",
                        aParentFolder);
                return;
            }
            this.clusteringViewController.getStatusBarUpdater().accept(tmpThread, Message.get("Status.failed"));
            ClusteringDataExportViewController.LOGGER.log(Level.WARNING, String.valueOf(tmpCause), tmpCause);
            GuiUtil.guiExceptionAlert(Message.get("Error.ExceptionAlert.Title"),
                    Message.get("ClusteringDataExportViewController.Error.header"),
                    String.format(Message.get("ClusteringDataExportViewController.Error.content"), aParentFolder),
                    tmpCause instanceof Exception tmpException ? tmpException : new Exception(tmpCause));
        });
        this.exportCancelledFlag = tmpIsCancelled;
        //the name of the export thread, so that the status bar shows "Exporting" while it runs
        tmpThread.setName(MainViewController.ThreadType.EXPORT_THREAD.getThreadName());
        tmpThread.setUncaughtExceptionHandler(LogUtil.getUncaughtExceptionHandler());
        tmpThread.setDaemon(false);
        tmpThread.setPriority(Thread.currentThread().getPriority() - 2); //magic number, as for the other exports
        this.isRunning.set(true);
        this.clusteringViewController.getStatusBarUpdater().accept(tmpThread, Message.get("Status.exporting"));
        tmpThread.start();
    }
    //
    /**
     * Returns the global settings.
     *
     * @return settings container
     */
    private SettingsContainer getSettingsContainer() {
        return this.clusteringViewController.getSettingsContainer();
    }
    //</editor-fold>
}
