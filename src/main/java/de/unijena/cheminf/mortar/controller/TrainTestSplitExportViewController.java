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

import de.unijena.cheminf.mortar.gui.views.TrainTestSplitExportView;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.clustering.TrainTestSplitter;
import de.unijena.cheminf.mortar.model.io.ClusteringDataExport;
import de.unijena.cheminf.mortar.model.io.ClusteringSubsetExport;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;

import javafx.stage.Stage;

import java.nio.file.Path;
import java.time.LocalDateTime;
import java.util.Locale;

/**
 * Controls the dialog of the export of a training/test split (File &gt; Export &gt; Train/Test Split, see
 * {@link TrainTestSplitExportView}) and runs the export, see {@link ClusteringSubsetExport}; the data (only clustering
 * tabs), the clusters, the folder and the background job follow the rules of
 * {@link AbstractClusteringExportViewController}.
 * <p>
 * "Training:test ratio" takes "80:20", "80" or "0.8" (default {@value TrainTestSplitter#RATIO_DEFAULT}, see
 * {@link TrainTestSplitter#parseTrainingFraction(String)}); "Training molecules of a cluster" offers the
 * {@link TrainTestSplitter.SelectionMode} (default closest to the cluster centre). The grey line below the options shows
 * the numbers of training and test molecules and the actual training fraction, which depend only on the cluster sizes
 * (see {@link TrainTestSplitter#countSets}), or, if the ratio cannot be read, the problem, and "Export" is disabled then.
 * At the end, the status bar names the new folder, the numbers of the sets and the actual training fraction; the
 * settings file of the export has them too.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class TrainTestSplitExportViewController extends AbstractClusteringExportViewController<TrainTestSplitExportView,
        ClusteringSubsetExport.TrainTestSplitResult> {
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor; the dialog is shown by {@link #show()}.
     *
     * @param aClusteringViewController controller of the clustering part of the main view
     * @param aMainStage main stage, owner of the dialog
     * @throws NullPointerException if a parameter is null
     */
    public TrainTestSplitExportViewController(ClusteringViewController aClusteringViewController, Stage aMainStage) throws NullPointerException {
        super(aClusteringViewController, aMainStage);
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private static methods" defaultstate="collapsed">
    /**
     * Parses the training:test ratio, see {@link TrainTestSplitter#parseTrainingFraction(String)}.
     *
     * @param aText text of the text field, may be null
     * @return training fraction in (0,1), or null if the text cannot be read
     */
    static Double parseTrainingFraction(String aText) {
        try {
            return TrainTestSplitter.parseTrainingFraction(aText);
        } catch (IllegalArgumentException anException) {
            return null;
        }
    }
    //
    /**
     * Formats a training fraction for the dialog and the status bar with three decimals, independent of the locale.
     *
     * @param aFraction fraction
     * @return text, e.g. "0.796"
     */
    static String formatFraction(double aFraction) {
        return String.format(Locale.ROOT, "%.3f", aFraction);
    }
    //</editor-fold>
    //
    //<editor-fold desc="protected methods" defaultstate="collapsed">
    /**
     * {@inheritDoc}
     */
    @Override
    protected TrainTestSplitExportView createView() {
        return new TrainTestSplitExportView();
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    protected String getTitle() {
        return Message.get("TrainTestSplitExportView.title");
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    protected String getFolderNamePrefix() {
        return ClusteringSubsetExport.TRAIN_TEST_SPLIT_FOLDER_NAME_PREFIX;
    }
    //
    /**
     * Updates the line of the numbers of the sets and "Export" whenever the ratio changes.
     */
    @Override
    protected void initializeOptions() {
        this.getView().getRatioTextField().textProperty().addListener((anObservable, anOldValue, aNewValue) -> {
            DataEntry tmpEntry = this.getSelectedDataEntry();
            this.updateOptionsForClusters(tmpEntry, tmpEntry.tabController() == null ? null : tmpEntry.tabController().getRun());
            this.updateExportButton();
        });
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
     * Updates the line of the numbers of training and test molecules and the actual training fraction, or shows the
     * problem of the ratio.
     *
     * @param anEntry chosen data
     * @param aRun clustering run of the data
     */
    @Override
    protected void updateOptionsForClusters(DataEntry anEntry, ClusteringRun aRun) {
        TrainTestSplitExportView tmpView = this.getView();
        Double tmpFraction = TrainTestSplitExportViewController.parseTrainingFraction(tmpView.getRatioTextField().getText());
        if (tmpFraction == null || aRun == null) {
            tmpView.getHintLabel().setText(Message.get("TrainTestSplit.invalidRatio.text"));
            return;
        }
        int[] tmpCounts = TrainTestSplitter.countSets(aRun.getResult(), tmpFraction, this.isSelectedClustersExport()
                ? AbstractClusteringExportViewController.toClusterIndices(anEntry.tabController().getSelectedClusterNumbers()) : null);
        int tmpTotal = tmpCounts[0] + tmpCounts[1];
        tmpView.getHintLabel().setText(String.format(Message.get("TrainTestSplitExportView.count.text"), tmpCounts[0], tmpCounts[1],
                TrainTestSplitExportViewController.formatFraction(tmpTotal == 0 ? 0.0 : (double) tmpCounts[0] / tmpTotal)));
    }
    //
    /**
     * Returns whether the ratio can be read.
     *
     * @return true if valid
     */
    @Override
    protected boolean isInputValid() {
        return TrainTestSplitExportViewController.parseTrainingFraction(this.getView().getRatioTextField().getText()) != null;
    }
    //
    /**
     * Creates the export of the training/test split of the chosen clustering with the options of the dialog.
     *
     * @param anEntry chosen data
     * @param aParentFolder folder in which the export folder is created
     * @return export job
     */
    @Override
    protected ExportJob<ClusteringSubsetExport.TrainTestSplitResult> createExportJob(DataEntry anEntry, Path aParentFolder) {
        TrainTestSplitExportView tmpView = this.getView();
        ClusteringDataExport.Data tmpData = this.createRunData(anEntry, null);
        String tmpRatioText = tmpView.getRatioTextField().getText();
        double tmpFraction = TrainTestSplitExportViewController.parseTrainingFraction(tmpRatioText);
        TrainTestSplitter.SelectionMode tmpMode = tmpView.getSelectionModeComboBox().getValue();
        SettingsContainer tmpSettings = this.getSettingsContainer();
        char tmpSeparator = tmpSettings.getCsvExportSeparatorSettingCharacter();
        boolean tmpIsAlwaysV3000 = tmpSettings.getAlwaysMDLV3000FormatAtExportSetting();
        LocalDateTime tmpDateTime = LocalDateTime.now();
        String tmpFolderName = ClusteringDataExport.createFolderName(ClusteringSubsetExport.TRAIN_TEST_SPLIT_FOLDER_NAME_PREFIX, tmpData.dataName(),
                tmpDateTime);
        return anIsCancelledSupplier -> ClusteringSubsetExport.exportTrainTestSplit(aParentFolder, tmpFolderName, tmpData, tmpRatioText, tmpFraction,
                tmpMode, tmpSeparator, tmpIsAlwaysV3000, tmpDateTime, anIsCancelledSupplier);
    }
    //
    /**
     * Returns the status text with the new folder, the numbers of the sets, the actual training fraction and the number
     * of molecules that could not be written to the SD files.
     *
     * @param aResult result of the export
     * @return status text
     */
    @Override
    protected String getFinishedStatus(ClusteringSubsetExport.TrainTestSplitResult aResult) {
        TrainTestSplitter.TrainTestSplit tmpSplit = aResult.split();
        String tmpStatus = String.format(Message.get("TrainTestSplitExportViewController.finished.status"), aResult.result().folder().getFileName(),
                tmpSplit.trainingIndices().length, tmpSplit.testIndices().length,
                TrainTestSplitExportViewController.formatFraction(tmpSplit.getActualTrainingFraction()));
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
        return Message.get("TrainTestSplitExportViewController.Error.header");
    }
    //</editor-fold>
}
