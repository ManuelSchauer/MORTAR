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

import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.clustering.ClusteringTestUtil;
import de.unijena.cheminf.mortar.model.clustering.DiverseSubsetSelector;
import de.unijena.cheminf.mortar.model.clustering.TrainTestSplitter;
import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aCosineClustering;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureType;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.io.iterator.IteratingSDFReader;
import org.openscience.cdk.silent.SilentChemObjectBuilder;

import java.io.IOException;
import java.io.Reader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.LocalDateTime;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.concurrent.CancellationException;
import java.util.stream.Stream;

/**
 * Tests of {@link ClusteringSubsetExport}: the written files of the diverse subset and of the training/test split
 * (header, rows, cluster numbers, ranks, sets, SD records and settings lines), the restriction to selected clusters, the
 * folder name and that a cancelled export leaves nothing behind.
 * <p>
 * The run (cosine kernel) has six molecules "m0" to "m5" with known vectors: cluster 1 with the rows 0, 1, 2 and 5 and
 * the representative row 1 (order of typicality 1, 2, 5, 0), cluster 2 with row 3, and row 4 not clusterable.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringSubsetExportTest {
    /**
     * Date and time of the exports of the tests.
     */
    private static final LocalDateTime DATE_TIME = LocalDateTime.of(2026, 12, 14, 9, 15, 0);
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    public ClusteringSubsetExportTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Creates the run of the class description.
     *
     * @return run
     */
    private static ClusteringRun createRun() {
        return ClusteringTestUtil.createRun(new Art2aCosineClustering(), ClusteringTestUtil.createMatrix(FeatureType.CONTINUOUS,
                new float[] {1.0f, 1.0f, 0.0f},
                new float[] {1.0f, 0.0f, 0.0f},
                new float[] {1.0f, 0.2f, 0.0f},
                new float[] {0.0f, 0.0f, 1.0f},
                new float[] {0.0f, 0.0f, 0.0f},
                new float[] {1.0f, 0.0f, 0.1f}), new int[] {0, 0, 0, 1, -1, 0}, 2, new int[] {1, 3});
    }
    //
    /**
     * The diverse subset with two molecules per cluster and the not clusterable molecule: the CSV file, the SD file with
     * the ranks and the settings file.
     *
     * @param aTempDirectory temporary folder
     * @throws Exception if the export fails
     */
    @Test
    public void diverseSubsetTest(@TempDir Path aTempDirectory) throws Exception {
        ClusteringDataExport.Data tmpData = ClusteringDataExport.Data.ofRun("Test data", "Molecules", ClusteringSubsetExportTest.createRun(), null, null);
        String tmpFolderName = ClusteringDataExport.createFolderName(ClusteringSubsetExport.DIVERSE_SUBSET_FOLDER_NAME_PREFIX, tmpData.dataName(),
                ClusteringSubsetExportTest.DATE_TIME);
        Assertions.assertTrue(tmpFolderName.startsWith("MORTAR_Diverse_Subset_Test_data_2026"));
        ClusteringSubsetExport.DiverseSubsetResult tmpResult = ClusteringSubsetExport.exportDiverseSubset(aTempDirectory, tmpFolderName, tmpData, 2,
                DiverseSubsetSelector.SelectionMode.DIVERSE, true, ';', false, ClusteringSubsetExportTest.DATE_TIME, () -> false);
        Path tmpFolder = tmpResult.result().folder();
        Assertions.assertEquals(tmpFolderName, tmpFolder.getFileName().toString());
        Assertions.assertEquals(List.of("diverse_subset.csv", "diverse_subset.sdf", "settings.txt"), tmpResult.result().fileNames());
        Assertions.assertEquals(0, tmpResult.result().numberOfSkippedMolecules());
        //nothing else in the parent folder, e.g. no temporary folder
        try (Stream<Path> tmpPaths = Files.list(aTempDirectory)) {
            Assertions.assertEquals(List.of(tmpFolder), tmpPaths.toList());
        }
        List<String> tmpLines = Files.readAllLines(tmpFolder.resolve("diverse_subset.csv"), StandardCharsets.UTF_8);
        Assertions.assertEquals("Name;SMILES;Cluster;Rank in cluster;Similarity to representative", tmpLines.getFirst());
        Assertions.assertEquals(5, tmpLines.size());
        Assertions.assertTrue(tmpLines.get(1).startsWith("m1;C;1;1;"), tmpLines.get(1));
        Assertions.assertEquals(1.0, Double.parseDouble(tmpLines.get(1).split(";")[4]), 1.0e-9);
        Assertions.assertTrue(tmpLines.get(2).startsWith("m0;C;1;2;"), tmpLines.get(2));
        Assertions.assertEquals(Math.sqrt(0.5), Double.parseDouble(tmpLines.get(2).split(";")[4]), 1.0e-6);
        Assertions.assertTrue(tmpLines.get(3).startsWith("m3;C;2;1;"), tmpLines.get(3));
        Assertions.assertEquals("m4;C;;;", tmpLines.get(4));
        List<IAtomContainer> tmpRecords = ClusteringSubsetExportTest.readSdFile(tmpFolder.resolve("diverse_subset.sdf"));
        Assertions.assertEquals(List.of("m1", "m0", "m3", "m4"), tmpRecords.stream().map(aRecord -> (String) aRecord.getProperty("Name")).toList());
        Assertions.assertEquals("1", tmpRecords.get(0).getProperty("Rank_in_cluster"));
        Assertions.assertEquals("2", tmpRecords.get(1).getProperty("Rank_in_cluster"));
        Assertions.assertEquals("1", tmpRecords.get(0).getProperty("Cluster"));
        Assertions.assertEquals("yes", tmpRecords.get(0).getProperty("Representative"));
        Assertions.assertNull(tmpRecords.get(3).getProperty("Rank_in_cluster"));
        Assertions.assertNull(tmpRecords.get(3).getProperty("Cluster"));
        List<String> tmpSettings = Files.readAllLines(tmpFolder.resolve("settings.txt"), StandardCharsets.UTF_8);
        Assertions.assertTrue(tmpSettings.contains("Exported clusters: all 2 clusters"), tmpSettings.toString());
        Assertions.assertTrue(tmpSettings.contains("Diverse subset: molecules per cluster: 2"), tmpSettings.toString());
        Assertions.assertTrue(tmpSettings.contains("Selection within a cluster: Diverse (centre + MaxMin)"), tmpSettings.toString());
        Assertions.assertTrue(tmpSettings.contains("Not clusterable molecules included: yes"), tmpSettings.toString());
        Assertions.assertTrue(tmpSettings.contains("Selected molecules: 4 (from 2 clusters, 1 not clusterable)"), tmpSettings.toString());
        Assertions.assertTrue(tmpSettings.stream().anyMatch(aLine -> aLine.startsWith("Similarity measure: cosine")), tmpSettings.toString());
    }
    //
    /**
     * The diverse subset of the selected cluster 1 only: the not clusterable molecule is left out although it is to be
     * included, and the settings name the cluster.
     *
     * @param aTempDirectory temporary folder
     * @throws Exception if the export fails
     */
    @Test
    public void diverseSubsetOfSelectedClustersTest(@TempDir Path aTempDirectory) throws Exception {
        ClusteringDataExport.Data tmpData = ClusteringDataExport.Data.ofRun("Test data", "Molecules", ClusteringSubsetExportTest.createRun(), null, null)
                .withExportedClusters(List.of(1));
        ClusteringSubsetExport.DiverseSubsetResult tmpResult = ClusteringSubsetExport.exportDiverseSubset(aTempDirectory, "subset", tmpData, 3,
                DiverseSubsetSelector.SelectionMode.TYPICAL, true, ',', false, ClusteringSubsetExportTest.DATE_TIME, () -> false);
        List<String> tmpLines = Files.readAllLines(tmpResult.result().folder().resolve("diverse_subset.csv"), StandardCharsets.UTF_8);
        Assertions.assertEquals(4, tmpLines.size());
        Assertions.assertEquals(List.of("m1", "m2", "m5"), tmpLines.subList(1, 4).stream().map(aLine -> aLine.split(",")[0]).toList());
        List<String> tmpSettings = Files.readAllLines(tmpResult.result().folder().resolve("settings.txt"), StandardCharsets.UTF_8);
        Assertions.assertTrue(tmpSettings.contains("Exported clusters: 1 (1 of 2 clusters, 4 molecules)"), tmpSettings.toString());
        Assertions.assertTrue(tmpSettings.contains("Not clusterable molecules included: no"), tmpSettings.toString());
    }
    //
    /**
     * The training/test split 50:50 closest to the cluster centre: the CSV file with the sets, the SD files of both sets
     * and the settings with the requested and the actual training fraction.
     *
     * @param aTempDirectory temporary folder
     * @throws Exception if the export fails
     */
    @Test
    public void trainTestSplitTest(@TempDir Path aTempDirectory) throws Exception {
        ClusteringDataExport.Data tmpData = ClusteringDataExport.Data.ofRun("Test data", "Molecules", ClusteringSubsetExportTest.createRun(), null, null);
        String tmpFolderName = ClusteringDataExport.createFolderName(ClusteringSubsetExport.TRAIN_TEST_SPLIT_FOLDER_NAME_PREFIX, tmpData.dataName(),
                ClusteringSubsetExportTest.DATE_TIME);
        ClusteringSubsetExport.TrainTestSplitResult tmpResult = ClusteringSubsetExport.exportTrainTestSplit(aTempDirectory, tmpFolderName, tmpData,
                "50:50", TrainTestSplitter.parseTrainingFraction("50:50"), TrainTestSplitter.SelectionMode.CLOSEST_TO_CLUSTER_CENTER, ';', false,
                ClusteringSubsetExportTest.DATE_TIME, () -> false);
        Path tmpFolder = tmpResult.result().folder();
        Assertions.assertTrue(tmpFolder.getFileName().toString().startsWith("MORTAR_Train_Test_Split_Test_data_2026"));
        Assertions.assertEquals(List.of("train_test_split.csv", "training.sdf", "test.sdf", "settings.txt"), tmpResult.result().fileNames());
        Assertions.assertArrayEquals(new int[] {1, 2, 3, 4}, tmpResult.split().trainingIndices());
        List<String> tmpLines = Files.readAllLines(tmpFolder.resolve("train_test_split.csv"), StandardCharsets.UTF_8);
        Assertions.assertEquals(List.of("Name;SMILES;Cluster;Set", "m0;C;1;test", "m1;C;1;training", "m2;C;1;training", "m3;C;2;training",
                "m4;C;;training", "m5;C;1;test"), tmpLines);
        Assertions.assertEquals(List.of("m1", "m2", "m3", "m4"), ClusteringSubsetExportTest.readSdFile(tmpFolder.resolve("training.sdf")).stream()
                .map(aRecord -> (String) aRecord.getProperty("Name")).toList());
        Assertions.assertEquals(List.of("m0", "m5"), ClusteringSubsetExportTest.readSdFile(tmpFolder.resolve("test.sdf")).stream()
                .map(aRecord -> (String) aRecord.getProperty("Name")).toList());
        List<String> tmpSettings = Files.readAllLines(tmpFolder.resolve("settings.txt"), StandardCharsets.UTF_8);
        Assertions.assertTrue(tmpSettings.contains("Train/test split: requested training:test ratio: 50:50"), tmpSettings.toString());
        Assertions.assertTrue(tmpSettings.contains("Requested training fraction: 0.5"), tmpSettings.toString());
        Assertions.assertTrue(tmpSettings.contains("Actual training fraction: " + CsvTableWriter.formatNumber(4.0 / 6.0)), tmpSettings.toString());
        Assertions.assertTrue(tmpSettings.contains("Training molecules: 4"), tmpSettings.toString());
        Assertions.assertTrue(tmpSettings.contains("Test molecules: 2"), tmpSettings.toString());
        Assertions.assertTrue(tmpSettings.contains("Training molecules of a cluster: Closest to the cluster centre"), tmpSettings.toString());
        //the random selection names its seed, the default seed of the algorithm
        ClusteringSubsetExport.TrainTestSplitResult tmpRandomResult = ClusteringSubsetExport.exportTrainTestSplit(aTempDirectory, tmpFolderName,
                tmpData, "0.5", 0.5, TrainTestSplitter.SelectionMode.RANDOM, ';', false, ClusteringSubsetExportTest.DATE_TIME, () -> false);
        Assertions.assertTrue(tmpRandomResult.result().folder().getFileName().toString().endsWith("(1)"));
        Assertions.assertTrue(Files.readAllLines(tmpRandomResult.result().folder().resolve("settings.txt"), StandardCharsets.UTF_8)
                .contains("Random seed: 1"));
    }
    //
    /**
     * A cancelled export throws and leaves nothing behind; an export without run is rejected.
     *
     * @param aTempDirectory temporary folder
     * @throws IOException if the folder cannot be listed
     */
    @Test
    public void cancelledAndInvalidExportTest(@TempDir Path aTempDirectory) throws IOException {
        ClusteringDataExport.Data tmpData = ClusteringDataExport.Data.ofRun("Test data", "Molecules", ClusteringSubsetExportTest.createRun(), null, null);
        Assertions.assertThrows(CancellationException.class, () -> ClusteringSubsetExport.exportTrainTestSplit(aTempDirectory, "split", tmpData,
                "80:20", 0.8, TrainTestSplitter.SelectionMode.RANDOM, ';', false, ClusteringSubsetExportTest.DATE_TIME, () -> true));
        Assertions.assertThrows(CancellationException.class, () -> ClusteringSubsetExport.exportDiverseSubset(aTempDirectory, "subset", tmpData, 1,
                DiverseSubsetSelector.SelectionMode.DIVERSE, false, ';', false, ClusteringSubsetExportTest.DATE_TIME, () -> true));
        try (Stream<Path> tmpPaths = Files.list(aTempDirectory)) {
            Assertions.assertEquals(0L, tmpPaths.count());
        }
        Assertions.assertThrows(IllegalArgumentException.class, () -> ClusteringSubsetExport.exportDiverseSubset(aTempDirectory, "subset", tmpData, 0,
                DiverseSubsetSelector.SelectionMode.DIVERSE, false, ';', false, ClusteringSubsetExportTest.DATE_TIME, () -> false));
        ClusteringDataExport.Data tmpDescriptorData = ClusteringDataExport.Data.ofDescriptors("Descriptors", tmpData.rawMatrix(), tmpData.moleculeList(),
                tmpData.preprocessing(), null);
        Assertions.assertThrows(IllegalArgumentException.class, () -> ClusteringSubsetExport.exportTrainTestSplit(aTempDirectory, "split",
                tmpDescriptorData, "80:20", 0.8, TrainTestSplitter.SelectionMode.RANDOM, ';', false, ClusteringSubsetExportTest.DATE_TIME, () -> false));
    }
    //
    /**
     * Reads all records of the given SD file.
     *
     * @param aPath SD file
     * @return records
     * @throws IOException if the file cannot be read
     */
    private static List<IAtomContainer> readSdFile(Path aPath) throws IOException {
        List<IAtomContainer> tmpRecords = new ArrayList<>();
        try (Reader tmpReader = Files.newBufferedReader(aPath, StandardCharsets.UTF_8);
             IteratingSDFReader tmpSdfReader = new IteratingSDFReader(tmpReader, SilentChemObjectBuilder.getInstance())) {
            while (tmpSdfReader.hasNext()) {
                tmpRecords.add(tmpSdfReader.next());
            }
        }
        return tmpRecords;
    }
}
