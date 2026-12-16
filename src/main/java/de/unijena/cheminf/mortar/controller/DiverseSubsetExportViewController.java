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

import de.unijena.cheminf.mortar.gui.views.DiverseSubsetExportView;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.clustering.DiverseSubsetSelector;
import de.unijena.cheminf.mortar.model.io.ClusteringDataExport;
import de.unijena.cheminf.mortar.model.io.ClusteringSubsetExport;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;

import javafx.stage.Stage;

import java.nio.file.Path;
import java.time.LocalDateTime;
import java.util.Set;

/**
 * Controls the dialog of the export of a diverse subset (File &gt; Export &gt; Diverse Subset, see
 * {@link DiverseSubsetExportView}) and runs the export, see {@link ClusteringSubsetExport}; the data (only clustering
 * tabs), the clusters, the folder and the background job follow the rules of
 * {@link AbstractClusteringExportViewController}.
 * <p>
 * "Molecules per cluster" takes a whole number of at least 1 (default {@value DiverseSubsetSelector#NUMBER_PER_CLUSTER_DEFAULT});
 * "Selection within a cluster" offers the {@link DiverseSubsetSelector.SelectionMode} (default diverse); "Include the not
 * clusterable molecules" is off by default and disabled with "Selected only", whose subset has no not clusterable
 * molecules. The grey line below the options shows the number of molecules of the subset (computed from the cluster
 * sizes) or, if the number is invalid, the problem, and "Export" is disabled then. The options are kept while the dialog
 * is open; it opens with the defaults. At the end, the status bar names the number of molecules and the new folder.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class DiverseSubsetExportViewController extends AbstractClusteringExportViewController<DiverseSubsetExportView,
        ClusteringSubsetExport.DiverseSubsetResult> {
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor; the dialog is shown by {@link #show()}.
     *
     * @param aClusteringViewController controller of the clustering part of the main view
     * @param aMainStage main stage, owner of the dialog
     * @throws NullPointerException if a parameter is null
     */
    public DiverseSubsetExportViewController(ClusteringViewController aClusteringViewController, Stage aMainStage) throws NullPointerException {
        super(aClusteringViewController, aMainStage);
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private static methods" defaultstate="collapsed">
    /**
     * Parses the number of molecules per cluster.
     *
     * @param aText text of the text field, may be null
     * @return number of at least 1, or null if the text is no such whole number
     */
    static Integer parseNumberPerCluster(String aText) {
        if (aText == null || aText.isBlank()) {
            return null;
        }
        try {
            int tmpNumber = Integer.parseInt(aText.strip());
            return tmpNumber >= 1 ? tmpNumber : null;
        } catch (NumberFormatException anException) {
            return null;
        }
    }
    //
    /**
     * Returns the number of molecules of the diverse subset of the given result: the given number or all molecules of
     * every used cluster, plus the not clusterable molecules if they are included and all clusters are used.
     *
     * @param aResult clustering result
     * @param aNumberPerCluster number of molecules per cluster, at least 1
     * @param aClusterIndices indices of the used clusters; null or empty for all clusters
     * @param anIsIncludingUnclusteredMolecules true to add the not clusterable molecules
     * @return number of molecules
     */
    static int countSubset(ClusteringResult aResult, int aNumberPerCluster, Set<Integer> aClusterIndices,
                           boolean anIsIncludingUnclusteredMolecules) {
        boolean tmpIsRestricted = aClusterIndices != null && !aClusterIndices.isEmpty();
        int tmpCount = anIsIncludingUnclusteredMolecules && !tmpIsRestricted ? aResult.getNumberOfUnclusteredRows() : 0;
        for (int k = 0; k < aResult.getNumberOfClusters(); k++) {
            if (!tmpIsRestricted || aClusterIndices.contains(k)) {
                tmpCount += Math.min(aNumberPerCluster, aResult.getClusterSize(k));
            }
        }
        return tmpCount;
    }
    //</editor-fold>
    //
    //<editor-fold desc="protected methods" defaultstate="collapsed">
    /**
     * {@inheritDoc}
     */
    @Override
    protected DiverseSubsetExportView createView() {
        return new DiverseSubsetExportView();
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    protected String getTitle() {
        return Message.get("DiverseSubsetExportView.title");
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    protected String getFolderNamePrefix() {
        return ClusteringSubsetExport.DIVERSE_SUBSET_FOLDER_NAME_PREFIX;
    }
    //
    /**
     * Updates the line of the number of molecules and "Export" whenever an option changes.
     */
    @Override
    protected void initializeOptions() {
        DiverseSubsetExportView tmpView = this.getView();
        tmpView.getNumberPerClusterTextField().textProperty().addListener((anObservable, anOldValue, aNewValue) -> this.updateOptionsAndButton());
        tmpView.getUnclusteredCheckBox().selectedProperty().addListener((anObservable, anOldValue, aNewValue) -> this.updateOptionsAndButton());
    }
    //
    /**
     * Nothing to do: the options do not depend on the data apart from the clusters.
     *
     * @param anEntry chosen data
     * @param aRun clustering run of the data
     */
    @Override
    protected void updateOptionsForData(DataEntry anEntry, ClusteringRun aRun) {
        //the options are kept for another clustering
    }
    //
    /**
     * Disables "Include the not clusterable molecules" with "Selected only" and updates the line of the number of
     * molecules.
     *
     * @param anEntry chosen data
     * @param aRun clustering run of the data
     */
    @Override
    protected void updateOptionsForClusters(DataEntry anEntry, ClusteringRun aRun) {
        DiverseSubsetExportView tmpView = this.getView();
        tmpView.getUnclusteredCheckBox().setDisable(this.isSelectedClustersExport());
        Integer tmpNumber = DiverseSubsetExportViewController.parseNumberPerCluster(tmpView.getNumberPerClusterTextField().getText());
        if (tmpNumber == null || aRun == null) {
            tmpView.getHintLabel().setText(Message.get("DiverseSubsetExportView.invalidNumber.text"));
            return;
        }
        tmpView.getHintLabel().setText(String.format(Message.get("DiverseSubsetExportView.count.text"),
                DiverseSubsetExportViewController.countSubset(aRun.getResult(), tmpNumber, this.getUsedClusterIndices(anEntry),
                        this.isUnclusteredIncluded())));
    }
    //
    /**
     * Returns whether the number of molecules per cluster is valid.
     *
     * @return true if valid
     */
    @Override
    protected boolean isInputValid() {
        return DiverseSubsetExportViewController.parseNumberPerCluster(this.getView().getNumberPerClusterTextField().getText()) != null;
    }
    //
    /**
     * Creates the export of the diverse subset of the chosen clustering with the options of the dialog.
     *
     * @param anEntry chosen data
     * @param aParentFolder folder in which the export folder is created
     * @return export job
     */
    @Override
    protected ExportJob<ClusteringSubsetExport.DiverseSubsetResult> createExportJob(DataEntry anEntry, Path aParentFolder) {
        DiverseSubsetExportView tmpView = this.getView();
        ClusteringDataExport.Data tmpData = this.createRunData(anEntry, null);
        int tmpNumber = DiverseSubsetExportViewController.parseNumberPerCluster(tmpView.getNumberPerClusterTextField().getText());
        DiverseSubsetSelector.SelectionMode tmpMode = tmpView.getSelectionModeComboBox().getValue();
        boolean tmpIsUnclusteredIncluded = this.isUnclusteredIncluded();
        SettingsContainer tmpSettings = this.getSettingsContainer();
        char tmpSeparator = tmpSettings.getCsvExportSeparatorSettingCharacter();
        boolean tmpIsAlwaysV3000 = tmpSettings.getAlwaysMDLV3000FormatAtExportSetting();
        LocalDateTime tmpDateTime = LocalDateTime.now();
        String tmpFolderName = ClusteringDataExport.createFolderName(ClusteringSubsetExport.DIVERSE_SUBSET_FOLDER_NAME_PREFIX, tmpData.dataName(),
                tmpDateTime);
        return anIsCancelledSupplier -> ClusteringSubsetExport.exportDiverseSubset(aParentFolder, tmpFolderName, tmpData, tmpNumber, tmpMode,
                tmpIsUnclusteredIncluded, tmpSeparator, tmpIsAlwaysV3000, tmpDateTime, anIsCancelledSupplier);
    }
    //
    /**
     * Returns the status text with the number of molecules, the new folder and the number of molecules that could not be
     * written to the SD file.
     *
     * @param aResult result of the export
     * @return status text
     */
    @Override
    protected String getFinishedStatus(ClusteringSubsetExport.DiverseSubsetResult aResult) {
        String tmpStatus = String.format(Message.get("DiverseSubsetExportViewController.finished.status"), aResult.selection().size(),
                aResult.result().folder().getFileName());
        if (aResult.result().numberOfSkippedMolecules() > 0) {
            tmpStatus = tmpStatus + " - " + String.format(Message.get("ClusteringDataExportViewController.skippedMolecules.status"),
                    aResult.result().numberOfSkippedMolecules());
        }
        return tmpStatus;
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    protected String getErrorHeader() {
        return Message.get("DiverseSubsetExportViewController.Error.header");
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Updates the options for the chosen clusters and "Export".
     */
    private void updateOptionsAndButton() {
        if (this.getView() == null) {
            return;
        }
        DataEntry tmpEntry = this.getSelectedDataEntry();
        this.updateOptionsForClusters(tmpEntry, tmpEntry.tabController() == null ? null : tmpEntry.tabController().getRun());
        this.updateExportButton();
    }
    //
    /**
     * Returns whether the not clusterable molecules are included: ticked and enabled.
     *
     * @return true if included
     */
    private boolean isUnclusteredIncluded() {
        return this.getView().getUnclusteredCheckBox().isSelected() && !this.getView().getUnclusteredCheckBox().isDisabled();
    }
    //
    /**
     * Returns the indices of the clusters used with the current choice.
     *
     * @param anEntry chosen data, a clustering tab
     * @return indices of the selected clusters with "Selected only", otherwise null for all clusters
     */
    private Set<Integer> getUsedClusterIndices(DataEntry anEntry) {
        return this.isSelectedClustersExport() ? AbstractClusteringExportViewController.toClusterIndices(
                anEntry.tabController().getSelectedClusterNumbers()) : null;
    }
    //</editor-fold>
}
