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

package de.unijena.cheminf.mortar.model.io;

import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusterSimilarity;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.clustering.DiverseSubsetSelector;
import de.unijena.cheminf.mortar.model.clustering.ParameterScan;
import de.unijena.cheminf.mortar.model.clustering.TrainTestSplitter;
import de.unijena.cheminf.mortar.model.clustering.feature.FeaturePreprocessing;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import java.io.IOException;
import java.nio.file.Path;
import java.time.LocalDateTime;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;

/**
 * Export of a diverse subset (see {@link DiverseSubsetSelector}) and of a cluster-stratified training/test split (see
 * {@link TrainTestSplitter}) of the molecules of a clustering run into a new folder each, without GUI (File &gt; Export
 * &gt; Diverse Subset and Train/Test Split). Both are separate from the export of the clustering data
 * ({@link ClusteringDataExport}), but follow its rules: the folder is named like its folder with an own start
 * ({@value #DIVERSE_SUBSET_FOLDER_NAME_PREFIX} or {@value #TRAIN_TEST_SPLIT_FOLDER_NAME_PREFIX}, see
 * {@link ClusteringDataExport#createFolderName(String, String, LocalDateTime)}), the files are written into a hidden
 * temporary folder that is renamed only when all files are complete, the CSV files follow the rules of the
 * {@link CsvTableWriter}, the SD files are written as the SD file of the clustering data, the cluster numbers are the
 * ones shown in the GUI (see {@link ClusteringResult#toClusterNumber(int)}) and the settings file has the lines of the
 * settings of the clustering data, followed by the options and numbers of this export.
 * <p>
 * <b>Selected clusters:</b> if the data is restricted to some clusters (see
 * {@link ClusteringDataExport.Data#withExportedClusters(java.util.Collection)}), only the molecules of these clusters are
 * selected or partitioned; the molecules that could not be clustered are then left out.
 * <p>
 * <b>Files of the diverse subset:</b> {@value #DIVERSE_SUBSET_CSV_FILE_NAME} (name, SMILES, cluster, rank in the cluster,
 * similarity to the representative of the cluster; empty cells for a molecule that could not be clustered), in the order
 * of the selection (cluster by cluster, the not clusterable molecules last); {@value #DIVERSE_SUBSET_SDF_FILE_NAME} with
 * the same molecules in the same order and the properties of the SD file of the clustering data plus the rank (the CDK
 * writer replaces the spaces of the key, so the field is named "Rank_in_cluster"); and
 * {@value #SETTINGS_FILE_NAME}.
 * <p>
 * <b>Files of the training/test split:</b> {@value #TRAIN_TEST_SPLIT_CSV_FILE_NAME} (name, SMILES, cluster, set) with
 * the molecules of the split in the order of the rows; {@value #TRAINING_SDF_FILE_NAME} and {@value #TEST_SDF_FILE_NAME}
 * with the molecules of each set in the order of the rows; and {@value #SETTINGS_FILE_NAME} with the requested and the
 * actual training fraction.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ClusteringSubsetExport {
    //<editor-fold desc="Records" defaultstate="collapsed">
    /**
     * Result of the export of a diverse subset.
     *
     * @param result created folder, written files and number of molecules skipped in the SD file
     * @param selection selected molecules
     */
    public record DiverseSubsetResult(ClusteringDataExport.Result result, List<DiverseSubsetSelector.SelectedMolecule> selection) {
        /**
         * Constructor, copies the list.
         *
         * @param result export result
         * @param selection selected molecules
         * @throws NullPointerException if a parameter is null
         */
        public DiverseSubsetResult {
            Objects.requireNonNull(result, "Given result is null.");
            selection = List.copyOf(selection);
        }
    }
    //
    /**
     * Result of the export of a training/test split.
     *
     * @param result created folder, written files and number of molecules skipped in the SD files
     * @param split training/test split
     */
    public record TrainTestSplitResult(ClusteringDataExport.Result result, TrainTestSplitter.TrainTestSplit split) {
        /**
         * Constructor, checks the parameters.
         *
         * @param result export result
         * @param split split
         * @throws NullPointerException if a parameter is null
         */
        public TrainTestSplitResult {
            Objects.requireNonNull(result, "Given result is null.");
            Objects.requireNonNull(split, "Given split is null.");
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Start of the name of the folder of the diverse subset.
     */
    public static final String DIVERSE_SUBSET_FOLDER_NAME_PREFIX = "MORTAR_Diverse_Subset_";
    /**
     * Start of the name of the folder of the training/test split.
     */
    public static final String TRAIN_TEST_SPLIT_FOLDER_NAME_PREFIX = "MORTAR_Train_Test_Split_";
    /**
     * CSV file of the diverse subset.
     */
    public static final String DIVERSE_SUBSET_CSV_FILE_NAME = "diverse_subset.csv";
    /**
     * SD file of the diverse subset.
     */
    public static final String DIVERSE_SUBSET_SDF_FILE_NAME = "diverse_subset.sdf";
    /**
     * CSV file of the training/test split.
     */
    public static final String TRAIN_TEST_SPLIT_CSV_FILE_NAME = "train_test_split.csv";
    /**
     * SD file of the training set.
     */
    public static final String TRAINING_SDF_FILE_NAME = "training.sdf";
    /**
     * SD file of the test set.
     */
    public static final String TEST_SDF_FILE_NAME = "test.sdf";
    /**
     * Settings file of both exports.
     */
    public static final String SETTINGS_FILE_NAME = "settings.txt";
    //</editor-fold>
    //
    //<editor-fold desc="Private constructor" defaultstate="collapsed">
    /**
     * Private constructor, this class only has static methods.
     */
    private ClusteringSubsetExport() {
        //not instantiated
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Returns the indices of the clusters the given data is restricted to.
     *
     * @param aData data of a clustering run
     * @return new set of cluster indices (0 to n-1); null if the data is not restricted to clusters
     * @throws NullPointerException if the data is null
     */
    public static Set<Integer> getClusterIndices(ClusteringDataExport.Data aData) throws NullPointerException {
        Objects.requireNonNull(aData, "Given data is null.");
        if (!aData.isRestrictedToClusters()) {
            return null;
        }
        Set<Integer> tmpIndices = new HashSet<>();
        for (int tmpNumber : aData.exportedClusterNumbers()) {
            tmpIndices.add(tmpNumber - 1);
        }
        return tmpIndices;
    }
    //
    /**
     * Returns the table of the diverse subset: one row per selected molecule in the order of the selection with name,
     * SMILES, cluster number, rank in the cluster and similarity to the representative; the last three cells are empty
     * for a molecule that could not be clustered.
     *
     * @param aRun clustering run
     * @param aSelection selected molecules of the run
     * @return table
     * @throws NullPointerException if a parameter is null
     */
    public static ClusteringDataExport.Table createDiverseSubsetTable(ClusteringRun aRun, List<DiverseSubsetSelector.SelectedMolecule> aSelection)
            throws NullPointerException {
        Objects.requireNonNull(aRun, "Given run is null.");
        Objects.requireNonNull(aSelection, "Given selection is null.");
        List<List<Object>> tmpRows = new ArrayList<>(aSelection.size());
        for (DiverseSubsetSelector.SelectedMolecule tmpSelected : aSelection) {
            MoleculeDataModel tmpMolecule = aRun.getMolecules().get(tmpSelected.rowIndex());
            boolean tmpIsClustered = tmpSelected.clusterIndex() >= 0;
            List<Object> tmpRow = new ArrayList<>(5);
            tmpRow.add(tmpMolecule.getName());
            tmpRow.add(tmpMolecule.getUniqueSmiles());
            tmpRow.add(tmpIsClustered ? ClusteringResult.toClusterNumber(tmpSelected.clusterIndex()) : null);
            tmpRow.add(tmpIsClustered ? tmpSelected.rankInCluster() : null);
            tmpRow.add(tmpIsClustered ? tmpSelected.similarityToRepresentative() : null);
            tmpRows.add(tmpRow);
        }
        return new ClusteringDataExport.Table(List.of(Message.get("ClusteringCsvTables.header.name"), Message.get("ClusteringCsvTables.header.smiles"),
                Message.get("ClusteringCsvTables.header.cluster"), Message.get("ClusteringSubsetExport.header.rank"),
                Message.get("ClusteringSubsetExport.header.similarity")), tmpRows);
    }
    //
    /**
     * Returns the table of the training/test split: one row per molecule of the split in the order of the rows with
     * name, SMILES, cluster number (empty for a molecule that could not be clustered) and set ("training" or "test").
     *
     * @param aRun clustering run
     * @param aSplit split of the run
     * @return table
     * @throws NullPointerException if a parameter is null
     */
    public static ClusteringDataExport.Table createTrainTestSplitTable(ClusteringRun aRun, TrainTestSplitter.TrainTestSplit aSplit)
            throws NullPointerException {
        Objects.requireNonNull(aRun, "Given run is null.");
        Objects.requireNonNull(aSplit, "Given split is null.");
        String tmpTraining = Message.get("ClusteringSubsetExport.set.training");
        String tmpTest = Message.get("ClusteringSubsetExport.set.test");
        ClusteringResult tmpResult = aRun.getResult();
        List<List<Object>> tmpRows = new ArrayList<>(aSplit.trainingIndices().length + aSplit.testIndices().length);
        for (int i = 0; i < tmpResult.getRowCount(); i++) {
            boolean tmpIsTraining = aSplit.isTraining(i);
            if (!tmpIsTraining && !aSplit.isTest(i)) {
                continue;
            }
            MoleculeDataModel tmpMolecule = aRun.getMolecules().get(i);
            int tmpLabel = tmpResult.getLabel(i);
            List<Object> tmpRow = new ArrayList<>(4);
            tmpRow.add(tmpMolecule.getName());
            tmpRow.add(tmpMolecule.getUniqueSmiles());
            tmpRow.add(tmpLabel < 0 ? null : ClusteringResult.toClusterNumber(tmpLabel));
            tmpRow.add(tmpIsTraining ? tmpTraining : tmpTest);
            tmpRows.add(tmpRow);
        }
        return new ClusteringDataExport.Table(List.of(Message.get("ClusteringCsvTables.header.name"), Message.get("ClusteringCsvTables.header.smiles"),
                Message.get("ClusteringCsvTables.header.cluster"), Message.get("ClusteringSubsetExport.header.set")), tmpRows);
    }
    //
    /**
     * Returns the lines of the settings file of the diverse subset: the lines of the settings of the clustering data (see
     * {@link ClusteringDataExport#createSettingsLines}), then the number of molecules per cluster, the selection mode, the
     * centre and similarity measure, whether the not clusterable molecules are included and the numbers of the
     * selection.
     *
     * @param aData data of the export, a clustering run
     * @param aNumberPerCluster number of molecules per cluster
     * @param aSelectionMode selection mode
     * @param anIsIncludingUnclusteredMolecules true if the not clusterable molecules were to be added
     * @param aSelection selected molecules
     * @param aDateTime date and time of the export
     * @return new list of lines
     * @throws NullPointerException if a parameter is null or the data has no run
     */
    public static List<String> createDiverseSubsetSettingsLines(ClusteringDataExport.Data aData, int aNumberPerCluster,
                                                                DiverseSubsetSelector.SelectionMode aSelectionMode,
                                                                boolean anIsIncludingUnclusteredMolecules,
                                                                List<DiverseSubsetSelector.SelectedMolecule> aSelection, LocalDateTime aDateTime)
            throws NullPointerException {
        Objects.requireNonNull(aSelectionMode, "Given selection mode is null.");
        Objects.requireNonNull(aSelection, "Given selection is null.");
        List<String> tmpLines = ClusteringSubsetExport.createBaseSettingsLines(aData, aDateTime);
        int tmpNumberOfUnclustered = 0;
        Set<Integer> tmpClusters = new HashSet<>();
        for (DiverseSubsetSelector.SelectedMolecule tmpSelected : aSelection) {
            if (tmpSelected.clusterIndex() < 0) {
                tmpNumberOfUnclustered++;
            } else {
                tmpClusters.add(tmpSelected.clusterIndex());
            }
        }
        ClusteringSubsetExport.addLine(tmpLines, "numberPerCluster", aNumberPerCluster);
        ClusteringSubsetExport.addLine(tmpLines, "subsetSelectionMode", aSelectionMode.getDisplayName());
        ClusteringSubsetExport.addLine(tmpLines, "centre", Message.get("ClusteringSubsetExport.settings.centre.value"));
        ClusteringSubsetExport.addLine(tmpLines, "similarityMeasure", ClusteringSubsetExport.getMeasureText(aData.run()));
        ClusteringSubsetExport.addLine(tmpLines, "unclusteredIncluded", ParameterScan.formatFlag(anIsIncludingUnclusteredMolecules
                && !aData.isRestrictedToClusters()));
        ClusteringSubsetExport.addLine(tmpLines, "selectedMolecules", String.format(Message.get("ClusteringSubsetExport.settings.selectedMolecules.value"),
                aSelection.size(), tmpClusters.size(), tmpNumberOfUnclustered));
        return tmpLines;
    }
    //
    /**
     * Returns the lines of the settings file of the training/test split: the lines of the settings of the clustering
     * data (see {@link ClusteringDataExport#createSettingsLines}), then the requested ratio and training fraction, the
     * actual training fraction, the numbers of training and test molecules, the selection mode with the centre and the
     * similarity measure or the random seed, and the rules.
     *
     * @param aData data of the export, a clustering run
     * @param aRatioText ratio as entered, e.g. "80:20"
     * @param aSplit split
     * @param aDateTime date and time of the export
     * @return new list of lines
     * @throws NullPointerException if a parameter is null or the data has no run
     */
    public static List<String> createTrainTestSplitSettingsLines(ClusteringDataExport.Data aData, String aRatioText,
                                                                 TrainTestSplitter.TrainTestSplit aSplit, LocalDateTime aDateTime)
            throws NullPointerException {
        Objects.requireNonNull(aRatioText, "Given ratio is null.");
        Objects.requireNonNull(aSplit, "Given split is null.");
        List<String> tmpLines = ClusteringSubsetExport.createBaseSettingsLines(aData, aDateTime);
        ClusteringSubsetExport.addLine(tmpLines, "requestedRatio", aRatioText.strip());
        ClusteringSubsetExport.addLine(tmpLines, "requestedTrainingFraction", CsvTableWriter.formatNumber(aSplit.requestedTrainingFraction()));
        ClusteringSubsetExport.addLine(tmpLines, "actualTrainingFraction", CsvTableWriter.formatNumber(aSplit.getActualTrainingFraction()));
        ClusteringSubsetExport.addLine(tmpLines, "trainingMolecules", aSplit.trainingIndices().length);
        ClusteringSubsetExport.addLine(tmpLines, "testMolecules", aSplit.testIndices().length);
        ClusteringSubsetExport.addLine(tmpLines, "splitSelectionMode", aSplit.selectionMode().getDisplayName());
        if (aSplit.selectionMode() == TrainTestSplitter.SelectionMode.CLOSEST_TO_CLUSTER_CENTER) {
            ClusteringSubsetExport.addLine(tmpLines, "centre", Message.get("ClusteringSubsetExport.settings.centre.value"));
            ClusteringSubsetExport.addLine(tmpLines, "similarityMeasure", ClusteringSubsetExport.getMeasureText(aData.run()));
        } else {
            ClusteringSubsetExport.addLine(tmpLines, "randomSeed", aSplit.randomSeed());
        }
        ClusteringSubsetExport.addLine(tmpLines, "splitRules", Message.get("TrainTestSplit.rules.text"));
        return tmpLines;
    }
    //
    /**
     * Selects the diverse subset of the given data and exports it into a new folder in the given folder, see the class
     * description.
     *
     * @param aParentFolder existing folder in which the export folder is created
     * @param aFolderName name of the export folder; a counter is appended if it exists
     * @param aData data of the export, a clustering run, possibly restricted to clusters
     * @param aNumberPerCluster number of molecules per cluster, at least 1
     * @param aSelectionMode selection mode within a cluster
     * @param anIsIncludingUnclusteredMolecules true to add the molecules that could not be clustered (ignored if the
     *                                          data is restricted to clusters)
     * @param aSeparatorChar separator character of the CSV file
     * @param anIsAlwaysV3000 true: the SD file always in the MDL V3000 format
     * @param aDateTime date and time of the export, for the settings file
     * @param anIsCancelledSupplier returns true if the export is to be cancelled
     * @return export result and selected molecules
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the data has no run or the number is smaller than 1
     * @throws IOException if the folder does not exist or a file cannot be written; nothing is left behind
     * @throws CancellationException if the export was cancelled; nothing is left behind
     */
    public static DiverseSubsetResult exportDiverseSubset(Path aParentFolder, String aFolderName, ClusteringDataExport.Data aData,
                                                          int aNumberPerCluster, DiverseSubsetSelector.SelectionMode aSelectionMode,
                                                          boolean anIsIncludingUnclusteredMolecules, char aSeparatorChar, boolean anIsAlwaysV3000,
                                                          LocalDateTime aDateTime, BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, IllegalArgumentException, IOException, CancellationException {
        ClusteringRun tmpRun = ClusteringSubsetExport.checkParameters(aData, aDateTime, anIsCancelledSupplier);
        Objects.requireNonNull(aSelectionMode, "Given selection mode is null.");
        if (aNumberPerCluster < 1) {
            throw new IllegalArgumentException("The number of molecules per cluster must be at least 1.");
        }
        List<DiverseSubsetSelector.SelectedMolecule> tmpSelection = DiverseSubsetSelector.select(new ClusterSimilarity(tmpRun),
                aNumberPerCluster, anIsIncludingUnclusteredMolecules, aSelectionMode, ClusteringSubsetExport.getClusterIndices(aData));
        int[] tmpRows = tmpSelection.stream().mapToInt(DiverseSubsetSelector.SelectedMolecule::rowIndex).toArray();
        Map<Integer, Integer> tmpRankMap = new HashMap<>(tmpSelection.size() * 2);
        for (DiverseSubsetSelector.SelectedMolecule tmpSelected : tmpSelection) {
            if (tmpSelected.clusterIndex() >= 0) {
                tmpRankMap.put(tmpSelected.rowIndex(), tmpSelected.rankInCluster());
            }
        }
        String tmpRankKey = Message.get("ClusteringSubsetExport.header.rank");
        ClusteringDataExport.WrittenFolder<ClusteringDataExport.Result> tmpWritten = ClusteringDataExport.writeIntoNewFolder(aParentFolder,
                aFolderName, ClusteringSubsetExport.DIVERSE_SUBSET_FOLDER_NAME_PREFIX, aFolder -> {
                    ClusteringDataExport.writeTable(new CsvTableWriter(aSeparatorChar), aFolder.resolve(ClusteringSubsetExport.DIVERSE_SUBSET_CSV_FILE_NAME),
                            ClusteringSubsetExport.createDiverseSubsetTable(tmpRun, tmpSelection), anIsCancelledSupplier);
                    int tmpSkipped = ClusteringDataExport.writeSdFile(aFolder.resolve(ClusteringSubsetExport.DIVERSE_SUBSET_SDF_FILE_NAME),
                            tmpRun.getMolecules(), tmpRun.getResult(), tmpRows, aRow -> {
                                Map<String, String> tmpProperties = new LinkedHashMap<>(2);
                                Integer tmpRank = tmpRankMap.get(aRow);
                                if (tmpRank != null) {
                                    tmpProperties.put(tmpRankKey, String.valueOf(tmpRank));
                                }
                                return tmpProperties;
                            }, anIsAlwaysV3000, anIsCancelledSupplier);
                    ClusteringDataExport.checkCancellation(anIsCancelledSupplier);
                    ClusteringDataExport.writeLines(aFolder.resolve(ClusteringSubsetExport.SETTINGS_FILE_NAME),
                            ClusteringSubsetExport.createDiverseSubsetSettingsLines(aData, aNumberPerCluster, aSelectionMode,
                                    anIsIncludingUnclusteredMolecules, tmpSelection, aDateTime));
                    return new ClusteringDataExport.Result(aFolder, List.of(ClusteringSubsetExport.DIVERSE_SUBSET_CSV_FILE_NAME,
                            ClusteringSubsetExport.DIVERSE_SUBSET_SDF_FILE_NAME, ClusteringSubsetExport.SETTINGS_FILE_NAME), tmpSkipped);
                }, anIsCancelledSupplier);
        return new DiverseSubsetResult(new ClusteringDataExport.Result(tmpWritten.folder(), tmpWritten.value().fileNames(),
                tmpWritten.value().numberOfSkippedMolecules()), tmpSelection);
    }
    //
    /**
     * Creates the training/test split of the given data and exports it into a new folder in the given folder, see the
     * class description.
     *
     * @param aParentFolder existing folder in which the export folder is created
     * @param aFolderName name of the export folder; a counter is appended if it exists
     * @param aData data of the export, a clustering run, possibly restricted to clusters
     * @param aRatioText ratio as entered, for the settings file
     * @param aTrainingFraction requested training fraction in (0,1), e.g. parsed from the ratio with
     *                          {@link TrainTestSplitter#parseTrainingFraction(String)}
     * @param aSelectionMode way to select the training molecules of a cluster
     * @param aSeparatorChar separator character of the CSV file
     * @param anIsAlwaysV3000 true: the SD files always in the MDL V3000 format
     * @param aDateTime date and time of the export, for the settings file
     * @param anIsCancelledSupplier returns true if the export is to be cancelled
     * @return export result and split
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the data has no run or the fraction is not in (0,1)
     * @throws IOException if the folder does not exist or a file cannot be written; nothing is left behind
     * @throws CancellationException if the export was cancelled; nothing is left behind
     */
    public static TrainTestSplitResult exportTrainTestSplit(Path aParentFolder, String aFolderName, ClusteringDataExport.Data aData,
                                                            String aRatioText, double aTrainingFraction, TrainTestSplitter.SelectionMode aSelectionMode,
                                                            char aSeparatorChar, boolean anIsAlwaysV3000, LocalDateTime aDateTime,
                                                            BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, IllegalArgumentException, IOException, CancellationException {
        ClusteringRun tmpRun = ClusteringSubsetExport.checkParameters(aData, aDateTime, anIsCancelledSupplier);
        Objects.requireNonNull(aRatioText, "Given ratio is null.");
        Objects.requireNonNull(aSelectionMode, "Given selection mode is null.");
        TrainTestSplitter.TrainTestSplit tmpSplit = TrainTestSplitter.split(new ClusterSimilarity(tmpRun), aTrainingFraction, aSelectionMode,
                TrainTestSplitter.getRandomSeed(tmpRun), ClusteringSubsetExport.getClusterIndices(aData));
        ClusteringDataExport.WrittenFolder<ClusteringDataExport.Result> tmpWritten = ClusteringDataExport.writeIntoNewFolder(aParentFolder,
                aFolderName, ClusteringSubsetExport.TRAIN_TEST_SPLIT_FOLDER_NAME_PREFIX, aFolder -> {
                    ClusteringDataExport.writeTable(new CsvTableWriter(aSeparatorChar), aFolder.resolve(ClusteringSubsetExport.TRAIN_TEST_SPLIT_CSV_FILE_NAME),
                            ClusteringSubsetExport.createTrainTestSplitTable(tmpRun, tmpSplit), anIsCancelledSupplier);
                    int tmpSkipped = ClusteringDataExport.writeSdFile(aFolder.resolve(ClusteringSubsetExport.TRAINING_SDF_FILE_NAME),
                            tmpRun.getMolecules(), tmpRun.getResult(), tmpSplit.trainingIndices(), null, anIsAlwaysV3000, anIsCancelledSupplier);
                    tmpSkipped += ClusteringDataExport.writeSdFile(aFolder.resolve(ClusteringSubsetExport.TEST_SDF_FILE_NAME),
                            tmpRun.getMolecules(), tmpRun.getResult(), tmpSplit.testIndices(), null, anIsAlwaysV3000, anIsCancelledSupplier);
                    ClusteringDataExport.checkCancellation(anIsCancelledSupplier);
                    ClusteringDataExport.writeLines(aFolder.resolve(ClusteringSubsetExport.SETTINGS_FILE_NAME),
                            ClusteringSubsetExport.createTrainTestSplitSettingsLines(aData, aRatioText, tmpSplit, aDateTime));
                    return new ClusteringDataExport.Result(aFolder, List.of(ClusteringSubsetExport.TRAIN_TEST_SPLIT_CSV_FILE_NAME,
                            ClusteringSubsetExport.TRAINING_SDF_FILE_NAME, ClusteringSubsetExport.TEST_SDF_FILE_NAME,
                            ClusteringSubsetExport.SETTINGS_FILE_NAME), tmpSkipped);
                }, anIsCancelledSupplier);
        return new TrainTestSplitResult(new ClusteringDataExport.Result(tmpWritten.folder(), tmpWritten.value().fileNames(),
                tmpWritten.value().numberOfSkippedMolecules()), tmpSplit);
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Checks the common parameters of the exports.
     *
     * @param aData data of the export
     * @param aDateTime date and time
     * @param anIsCancelledSupplier cancellation supplier
     * @return run of the data
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the data has no run
     */
    private static ClusteringRun checkParameters(ClusteringDataExport.Data aData, LocalDateTime aDateTime, BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aData, "Given data is null.");
        Objects.requireNonNull(aDateTime, "Given date and time are null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        if (aData.run() == null) {
            throw new IllegalArgumentException("The export needs a clustering.");
        }
        return aData.run();
    }
    //
    /**
     * Returns the lines of the settings of the clustering data for the given data of a run.
     *
     * @param aData data of a run
     * @param aDateTime date and time
     * @return new list of lines
     * @throws NullPointerException if a parameter is null or the data has no run
     */
    private static List<String> createBaseSettingsLines(ClusteringDataExport.Data aData, LocalDateTime aDateTime) throws NullPointerException {
        ClusteringRun tmpRun = Objects.requireNonNull(Objects.requireNonNull(aData, "Given data is null.").run(), "Given data has no run.");
        return ClusteringDataExport.createSettingsLines(aData, new FeaturePreprocessing.Result(tmpRun.getPreparedMatrix(),
                tmpRun.getRemovedFeatures(), tmpRun.getUntransformedColumns()), aDateTime);
    }
    //
    /**
     * Returns the description of the similarity measure of the given run.
     *
     * @param aRun clustering run
     * @return text
     */
    private static String getMeasureText(ClusteringRun aRun) {
        return Message.get("ClusterSimilarity.measure." + ClusterSimilarity.getMeasure(aRun.getAlgorithmName()).name());
    }
    //
    /**
     * Adds the line "key: value" with the key of the given message key suffix to the settings lines.
     *
     * @param aLineList lines (IS CHANGED)
     * @param aKeySuffix suffix of the message key "ClusteringSubsetExport.settings.&lt;suffix&gt;"
     * @param aValue value
     */
    private static void addLine(List<String> aLineList, String aKeySuffix, Object aValue) {
        aLineList.add(Message.get("ClusteringSubsetExport.settings." + aKeySuffix) + ": " + aValue);
    }
    //</editor-fold>
}
