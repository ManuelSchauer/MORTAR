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

import de.unijena.cheminf.mortar.gui.views.ClusteringDataExportView;
import de.unijena.cheminf.mortar.gui.views.DescriptorsDataTableView;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureKind;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.io.ClusteringDataExport;
import de.unijena.cheminf.mortar.model.io.ClusteringExportContent;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;

import javafx.collections.FXCollections;
import javafx.scene.control.CheckBox;
import javafx.stage.Stage;

import java.nio.file.Path;
import java.time.LocalDateTime;
import java.util.ArrayList;
import java.util.EnumSet;
import java.util.List;
import java.util.Set;

/**
 * Controls the dialog of the export of clustering data (File &gt; Export &gt; Clustering Data, see
 * {@link ClusteringDataExportView}) and runs the export, see {@link ClusteringDataExport}; the data, the clusters, the
 * folder and the background job follow the rules of {@link AbstractClusteringExportViewController}.
 * <p>
 * "Data" also offers the descriptors tab ("Descriptors"), if there is one. A content that cannot be delivered for the
 * chosen data is disabled, and the tooltip of its check box tells why (see
 * {@link ClusteringDataExport#getUnavailabilityReason}). The ticks are remembered for the session (this controller
 * lives as long as the main window); a disabled content keeps its tick for another data. With "Selected only", every
 * content is restricted to the selected clusters, see {@link ClusteringDataExport}. The fragmentation of the fragment
 * profiles is chosen with the rule of the histogram window. "Export" is also disabled while no available content is
 * ticked; at the end, the status bar names the new folder (and the number of molecules that could not be written to the
 * SD file).
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringDataExportViewController extends AbstractClusteringExportViewController<ClusteringDataExportView, ClusteringDataExport.Result> {
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Ticked contents, remembered for the session.
     */
    private final Set<ClusteringExportContent> tickedContentSet;
    //</editor-fold>
    //
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * True while the check boxes are set by the controller, so that their listeners do not change the ticks.
     */
    private boolean isUpdatingCheckBoxes;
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
        super(aClusteringViewController, aMainStage);
        this.tickedContentSet = EnumSet.copyOf(ClusteringExportContent.DEFAULT_CONTENTS);
    }
    //</editor-fold>
    //
    //<editor-fold desc="protected methods" defaultstate="collapsed">
    /**
     * {@inheritDoc}
     */
    @Override
    protected ClusteringDataExportView createView() {
        return new ClusteringDataExportView();
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    protected String getTitle() {
        return Message.get("ClusteringDataExportView.title");
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    protected String getFolderNamePrefix() {
        return ClusteringDataExport.FOLDER_NAME_PREFIX;
    }
    //
    /**
     * Returns the entries of the data combo box: the clustering tabs in the order of the tabs, then the descriptors tab.
     *
     * @return new list of entries, empty if there is no data
     */
    @Override
    protected List<DataEntry> createDataEntries() {
        List<DataEntry> tmpEntries = super.createDataEntries();
        if (this.getClusteringViewController().getDescriptorsTableView() != null) {
            tmpEntries.add(new DataEntry(Message.get("ClusteringDataExportView.descriptorsData.text"), null));
        }
        return tmpEntries;
    }
    //
    /**
     * Adds the listeners of the check boxes of the contents, which remember the ticks.
     */
    @Override
    protected void initializeOptions() {
        for (ClusteringExportContent tmpContent : ClusteringExportContent.values()) {
            CheckBox tmpCheckBox = this.getView().getContentCheckBox(tmpContent);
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
    }
    //
    /**
     * Updates the availability, ticks and tooltips of the check boxes and the fragmentations of the fragment profiles
     * with the preselection of the histogram window for the chosen data.
     *
     * @param anEntry chosen data
     * @param aRun clustering run of the data, null for the descriptors tab
     */
    @Override
    protected void updateOptionsForData(DataEntry anEntry, ClusteringRun aRun) {
        ClusteringDataExportView tmpView = this.getView();
        FeatureMatrix tmpMatrix = aRun != null ? aRun.getRawMatrix() : this.getClusteringViewController().getDescriptorsTableView().getFeatureMatrix();
        boolean tmpHasDescriptorColumns = tmpMatrix.getColumnIndices(FeatureKind.MOLECULAR_DESCRIPTOR).length > 0;
        List<String> tmpFragmentationNames = aRun == null ? List.of() : ClusteringDataExport.getFragmentationNames(
                anEntry.tabController().getFragmentationNamesInCreationOrder(), aRun.getMolecules());
        this.isUpdatingCheckBoxes = true;
        try {
            for (ClusteringExportContent tmpContent : ClusteringExportContent.values()) {
                String tmpReason = ClusteringDataExport.getUnavailabilityReason(tmpContent, aRun != null, tmpHasDescriptorColumns,
                        !tmpFragmentationNames.isEmpty());
                CheckBox tmpCheckBox = tmpView.getContentCheckBox(tmpContent);
                tmpCheckBox.setDisable(tmpReason != null);
                tmpCheckBox.setSelected(tmpReason == null && this.tickedContentSet.contains(tmpContent));
                tmpView.setContentTooltipText(tmpContent, tmpReason != null ? tmpReason : tmpContent.getTooltipText());
            }
        } finally {
            this.isUpdatingCheckBoxes = false;
        }
        tmpView.getFragmentationComboBox().setItems(FXCollections.observableArrayList(tmpFragmentationNames));
        tmpView.getFragmentationComboBox().setValue(aRun == null ? null : ClusteringDataExport.getPreselectedFragmentationName(
                tmpFragmentationNames, anEntry.tabController().getSourceFragmentationName(), aRun.getFragmentationName()));
        tmpView.getFragmentationComboBox().setDisable(tmpFragmentationNames.isEmpty());
    }
    //
    /**
     * Returns whether an available content is ticked.
     *
     * @return true if there is something to export
     */
    @Override
    protected boolean isInputValid() {
        return !this.getExportedContents().isEmpty();
    }
    //
    /**
     * Creates the export of the ticked available contents of the chosen data with the fragmentation of the fragment
     * profiles.
     *
     * @param anEntry chosen data
     * @param aParentFolder folder in which the export folder is created
     * @return export job
     */
    @Override
    protected ExportJob<ClusteringDataExport.Result> createExportJob(DataEntry anEntry, Path aParentFolder) {
        Set<ClusteringExportContent> tmpContents = this.getExportedContents();
        String tmpFragmentationName = tmpContents.contains(ClusteringExportContent.CLUSTER_PROFILES_FRAGMENTS)
                ? this.getView().getFragmentationComboBox().getValue() : null;
        ClusteringDataExport.Data tmpData;
        if (anEntry.tabController() != null) {
            tmpData = this.createRunData(anEntry, tmpFragmentationName);
        } else {
            DescriptorsDataTableView tmpTableView = this.getClusteringViewController().getDescriptorsTableView();
            tmpData = ClusteringDataExport.Data.ofDescriptors(anEntry.name(), tmpTableView.getFeatureMatrix(),
                    new ArrayList<>(tmpTableView.getItemsList()), this.getClusteringViewController().getClusteringService().createFeaturePreprocessing(),
                    this.getClusteringViewController().getDescriptorsFeatureSetup());
        }
        SettingsContainer tmpSettings = this.getSettingsContainer();
        char tmpSeparator = tmpSettings.getCsvExportSeparatorSettingCharacter();
        boolean tmpIsAlwaysV3000 = tmpSettings.getAlwaysMDLV3000FormatAtExportSetting();
        LocalDateTime tmpDateTime = LocalDateTime.now();
        String tmpFolderName = ClusteringDataExport.createFolderName(tmpData.dataName(), tmpDateTime);
        ClusteringDataExport.Data tmpFinalData = tmpData;
        return anIsCancelledSupplier -> ClusteringDataExport.export(aParentFolder, tmpFolderName, tmpContents, tmpFinalData, tmpSeparator,
                tmpIsAlwaysV3000, tmpDateTime, anIsCancelledSupplier);
    }
    //
    /**
     * Returns the status text with the new folder and the number of molecules that could not be written to the SD file.
     *
     * @param aResult result of the export
     * @return status text
     */
    @Override
    protected String getFinishedStatus(ClusteringDataExport.Result aResult) {
        String tmpStatus = String.format(Message.get("ClusteringDataExportViewController.finished.status"), aResult.folder().getFileName());
        if (aResult.numberOfSkippedMolecules() > 0) {
            tmpStatus = tmpStatus + " - " + String.format(Message.get("ClusteringDataExportViewController.skippedMolecules.status"),
                    aResult.numberOfSkippedMolecules());
        }
        return tmpStatus;
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    protected String getErrorHeader() {
        return Message.get("ClusteringDataExportViewController.Error.header");
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Returns the contents that are ticked and available for the chosen data.
     *
     * @return new set of contents
     */
    private Set<ClusteringExportContent> getExportedContents() {
        Set<ClusteringExportContent> tmpContents = EnumSet.noneOf(ClusteringExportContent.class);
        for (ClusteringExportContent tmpContent : ClusteringExportContent.values()) {
            CheckBox tmpCheckBox = this.getView().getContentCheckBox(tmpContent);
            if (tmpCheckBox.isSelected() && !tmpCheckBox.isDisabled()) {
                tmpContents.add(tmpContent);
            }
        }
        return tmpContents;
    }
    //</editor-fold>
}
