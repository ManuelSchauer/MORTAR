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

import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.clustering.ClusteringTestUtil;
import de.unijena.cheminf.mortar.model.clustering.StubClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureFilter;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeaturePreprocessing;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureSetup;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureTransformation;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureType;
import de.unijena.cheminf.mortar.model.clustering.feature.FragmentFingerprintSource;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Assumptions;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.io.iterator.IteratingSDFReader;
import org.openscience.cdk.silent.SilentChemObjectBuilder;

import java.io.IOException;
import java.io.Reader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.time.LocalDateTime;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.EnumSet;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Set;
import java.util.concurrent.CancellationException;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.Stream;

/**
 * Tests of {@link ClusteringDataExport} and {@link ClusteringExportContent} on a small synthetic run without GUI: the
 * headers, row counts and cells of every content, the reasons of the removed features, the table of all resolutions,
 * the settings text, the folder naming with its counter, and that a cancelled or failed export leaves nothing behind.
 * <p>
 * The run has six molecules and seven raw columns: c0 (continuous, used), c1 (continuous, twice c0, removed by the
 * correlation filter with c0), c2 (count, constant), c3 (count, four of six values missing), c4 (count, one missing
 * value, used), c5 (count with a negative value, left untransformed by LOG1P) and c6 (bit, used). The stub algorithm
 * gives two clusters at 0.1 (the current result, row i in cluster i modulo 2) and three at 0.3 (kept by the run).
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringDataExportTest {
    /**
     * Date and time of the exports of the tests.
     */
    private static final LocalDateTime DATE_TIME = LocalDateTime.of(2026, 12, 12, 14, 30, 5);
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    public ClusteringDataExportTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Creates the raw matrix of the class description.
     *
     * @return raw matrix
     */
    private static FeatureMatrix createRawMatrix() {
        float tmpNaN = Float.NaN;
        FeatureType[] tmpTypes = {FeatureType.CONTINUOUS, FeatureType.CONTINUOUS, FeatureType.COUNT, FeatureType.COUNT, FeatureType.COUNT,
                FeatureType.COUNT, FeatureType.BIT};
        return ClusteringTestUtil.createMatrix(tmpTypes,
                new float[] {1, 2, 5, tmpNaN, 0, -1, 0},
                new float[] {2, 4, 5, tmpNaN, 3, 0, 1},
                new float[] {3, 6, 5, tmpNaN, 1, 4, 0},
                new float[] {4, 8, 5, tmpNaN, tmpNaN, 2, 1},
                new float[] {5, 10, 5, 1, 2, 0, 0},
                new float[] {6, 12, 5, 2, 1, 3, 1});
    }
    //
    /**
     * Returns the preprocessing of the run: LOG1P for counts, no continuous transformation, at most 20 % missing values,
     * Pearson correlation filter at 0.95.
     *
     * @return preprocessing
     */
    private static FeaturePreprocessing createPreprocessing() {
        return new FeaturePreprocessing(FeatureTransformation.LOG1P, FeatureTransformation.NONE, 0.2, true, 0.95,
                FeatureFilter.CorrelationMethod.PEARSON);
    }
    //
    /**
     * Creates the run of the class description, with the kept result at 0.3.
     *
     * @return run
     * @throws Exception if the clustering fails
     */
    private static ClusteringRun createRun() throws Exception {
        FeatureMatrix tmpRawMatrix = ClusteringDataExportTest.createRawMatrix();
        FeaturePreprocessing tmpPreprocessing = ClusteringDataExportTest.createPreprocessing();
        FeaturePreprocessing.Result tmpPrepared = tmpPreprocessing.apply(tmpRawMatrix);
        StubClusteringAlgorithm tmpAlgorithm = new StubClusteringAlgorithm(new int[] {2, 2, 3, 3, 3, 4, 4, 5, 5}, -1);
        ClusteringRun tmpRun = new ClusteringRun(tmpRawMatrix, tmpPrepared.filteredMatrix(), tmpPrepared.removedFeatures(),
                tmpPrepared.untransformedColumns(), tmpPreprocessing, tmpAlgorithm, null,
                tmpAlgorithm.cluster(tmpPrepared.filteredMatrix(), 0.1, () -> false));
        tmpRun.getOrCluster(0.3, () -> false);
        return tmpRun;
    }
    //
    /**
     * Creates the data of the run with fragment keys: rows 0 to 4 underwent the fragmentation "F" (row 3 without
     * fragments), row 5 did not.
     *
     * @param aRun run
     * @return data
     */
    private static ClusteringDataExport.Data createRunData(ClusteringRun aRun) {
        List<List<String>> tmpKeys = Arrays.asList(List.of("A", "B"), List.of("A"), List.of("B"), List.of(), List.of("A", "A"), null);
        FeatureSetup tmpSetup = new FeatureSetup("Fragment fingerprint", List.of(new FragmentFingerprintSource("F", FeatureType.BIT)));
        return new ClusteringDataExport.Data("Clustering - F (2)", "F", aRun.getMolecules(), aRun.getRawMatrix(), aRun.getPreprocessing(),
                aRun, tmpSetup, "F", tmpKeys, List.of());
    }
    //
    /**
     * Reads the lines of the given file.
     *
     * @param aPath file
     * @return lines
     * @throws IOException if the file cannot be read
     */
    private static List<String> readLines(Path aPath) throws IOException {
        return Files.readAllLines(aPath, StandardCharsets.UTF_8);
    }
    //
    /**
     * Returns the names of the entries of the given folder, sorted.
     *
     * @param aFolder folder
     * @return names
     * @throws IOException if the folder cannot be read
     */
    private static List<String> list(Path aFolder) throws IOException {
        try (Stream<Path> tmpPaths = Files.list(aFolder)) {
            return tmpPaths.map(aPath -> aPath.getFileName().toString()).sorted().toList();
        }
    }
    //
    /**
     * The contents have their file names, the clustering contents are marked, and the defaults are the raw values, the
     * cluster assignment and summary and the settings.
     */
    @Test
    public void contentsTest() {
        Assertions.assertEquals(10, ClusteringExportContent.values().length);
        Assertions.assertEquals(List.of("features_raw.csv"), ClusteringExportContent.FEATURES_RAW.getFileNames());
        Assertions.assertEquals(List.of("resolutions.csv", "cluster_assignment_all_resolutions.csv"),
                ClusteringExportContent.RESOLUTIONS.getFileNames());
        Assertions.assertEquals(List.of("molecules.sdf"), ClusteringExportContent.MOLECULES_SDF.getFileNames());
        Assertions.assertEquals(List.of("settings.txt"), ClusteringExportContent.SETTINGS.getFileNames());
        Assertions.assertEquals(EnumSet.of(ClusteringExportContent.FEATURES_RAW, ClusteringExportContent.CLUSTER_ASSIGNMENT,
                ClusteringExportContent.CLUSTER_SUMMARY, ClusteringExportContent.SETTINGS), ClusteringExportContent.DEFAULT_CONTENTS);
        for (ClusteringExportContent tmpContent : ClusteringExportContent.values()) {
            boolean tmpIsFeatureOrSettings = tmpContent == ClusteringExportContent.FEATURES_RAW || tmpContent == ClusteringExportContent.FEATURES_TRANSFORMED
                    || tmpContent == ClusteringExportContent.FEATURE_LIST || tmpContent == ClusteringExportContent.SETTINGS;
            Assertions.assertEquals(!tmpIsFeatureOrSettings, tmpContent.isClusteringContent(), tmpContent.name());
            Assertions.assertFalse(tmpContent.getDisplayName().isBlank());
            Assertions.assertFalse(tmpContent.getTooltipText().isBlank());
        }
        Assertions.assertEquals("Feature values, raw", ClusteringExportContent.FEATURES_RAW.getDisplayName());
    }
    //
    /**
     * The availability: clustering contents need a run, the descriptor profiles a descriptor column, the fragment
     * profiles a fragmentation; the reasons are given.
     */
    @Test
    public void unavailabilityTest() {
        for (ClusteringExportContent tmpContent : ClusteringExportContent.values()) {
            Assertions.assertNull(ClusteringDataExport.getUnavailabilityReason(tmpContent, true, true, true));
            Assertions.assertEquals(tmpContent.isClusteringContent(),
                    ClusteringDataExport.getUnavailabilityReason(tmpContent, false, true, true) != null);
        }
        Assertions.assertEquals("Only for a clustering: choose a clustering tab under Data",
                ClusteringDataExport.getUnavailabilityReason(ClusteringExportContent.MOLECULES_SDF, false, true, true));
        Assertions.assertNotNull(ClusteringDataExport.getUnavailabilityReason(ClusteringExportContent.CLUSTER_PROFILES_DESCRIPTORS, true, false, true));
        Assertions.assertNull(ClusteringDataExport.getUnavailabilityReason(ClusteringExportContent.CLUSTER_PROFILES_FRAGMENTS, true, false, true));
        Assertions.assertNotNull(ClusteringDataExport.getUnavailabilityReason(ClusteringExportContent.CLUSTER_PROFILES_FRAGMENTS, true, true, false));
        Assertions.assertNull(ClusteringDataExport.getUnavailabilityReason(ClusteringExportContent.SETTINGS, false, false, false));
    }
    //
    /**
     * The folder name has the prefix, the data name with "_" for white space and illegal characters, and the date in
     * MORTAR's file name format; an existing folder gets a counter.
     *
     * @param aTempDir temporary folder
     * @throws IOException if a folder cannot be created
     */
    @Test
    public void folderNameTest(@TempDir Path aTempDir) throws IOException {
        Assertions.assertEquals("MORTAR_Clustering_Export_Clustering_-_Molecules_(12)_2026_12_12_14_30",
                ClusteringDataExport.createFolderName("Clustering - Molecules (12)", ClusteringDataExportTest.DATE_TIME));
        Assertions.assertEquals("MORTAR_Clustering_Export_Descriptors_2026_12_12_14_30",
                ClusteringDataExport.createFolderName("Descriptors", ClusteringDataExportTest.DATE_TIME));
        Assertions.assertEquals("a_b", ClusteringDataExport.toFolderNamePart("a/b"));
        Assertions.assertEquals("_", ClusteringDataExport.toFolderNamePart("  "));
        String tmpName = "MORTAR_Clustering_Export_X_2026_12_12_14_30";
        Assertions.assertEquals(aTempDir.resolve(tmpName), ClusteringDataExport.getNonExistingFolder(aTempDir, tmpName));
        Files.createDirectory(aTempDir.resolve(tmpName));
        Assertions.assertEquals(aTempDir.resolve(tmpName + "(1)"), ClusteringDataExport.getNonExistingFolder(aTempDir, tmpName));
        Files.createDirectory(aTempDir.resolve(tmpName + "(1)"));
        Assertions.assertEquals(aTempDir.resolve(tmpName + "(2)"), ClusteringDataExport.getNonExistingFolder(aTempDir, tmpName));
    }
    //
    /**
     * The preselection of the fragmentation of the fragment profiles follows the rule of the histogram window.
     */
    @Test
    public void fragmentationPreselectionTest() {
        List<String> tmpNames = List.of("A", "B", "C");
        Assertions.assertEquals("B", ClusteringDataExport.getPreselectedFragmentationName(tmpNames, "B", "A"));
        Assertions.assertEquals("A", ClusteringDataExport.getPreselectedFragmentationName(tmpNames, "X", "A"));
        Assertions.assertEquals("C", ClusteringDataExport.getPreselectedFragmentationName(tmpNames, null, "X"));
        Assertions.assertNull(ClusteringDataExport.getPreselectedFragmentationName(List.of(), "A", "A"));
        Assertions.assertEquals(List.of(), ClusteringDataExport.getFragmentationNames(tmpNames, ClusteringTestUtil.createMolecules(3)));
        List<List<String>> tmpKeys = ClusteringDataExport.collectFragmentKeys(ClusteringTestUtil.createMolecules(2), "A");
        Assertions.assertEquals(2, tmpKeys.size());
        Assertions.assertNull(tmpKeys.get(0));
    }
    //
    /**
     * The raw and the transformed values: name, SMILES and the columns, one row per molecule; the transformed values have
     * the columns that remained, with the LOG1P values and the imputed median.
     *
     * @throws Exception if the run cannot be created
     */
    @Test
    public void featureValuesTest() throws Exception {
        ClusteringRun tmpRun = ClusteringDataExportTest.createRun();
        ClusteringDataExport.Table tmpRaw = ClusteringDataExport.createFeatureValuesTable(tmpRun.getRawMatrix(), tmpRun.getMolecules());
        Assertions.assertEquals(List.of("Name", "SMILES", "c0", "c1", "c2", "c3", "c4", "c5", "c6"), tmpRaw.header());
        List<List<?>> tmpRawRows = new ArrayList<>();
        tmpRaw.rows().forEach(tmpRawRows::add);
        Assertions.assertEquals(6, tmpRawRows.size());
        Assertions.assertEquals(Arrays.asList("m0", "C", 1, 2, 5, null, 0, -1, 0), tmpRawRows.get(0));
        ClusteringDataExport.Table tmpTransformed = ClusteringDataExport.createFeatureValuesTable(tmpRun.getPreparedMatrix(), tmpRun.getMolecules());
        Assertions.assertEquals(List.of("Name", "SMILES", "c0", "c4", "c5", "c6"), tmpTransformed.header());
        List<List<?>> tmpRows = new ArrayList<>();
        tmpTransformed.rows().forEach(tmpRows::add);
        Assertions.assertEquals(6, tmpRows.size());
        //c4 = 3 gives log(4); row 3 of c4 is missing and gets the median of the transformed values log(1), log(4), log(2),
        // log(3), log(2), which is log(2); c5 has a negative value and stays untransformed
        Assertions.assertEquals((float) Math.log1p(3.0), ((Number) tmpRows.get(1).get(3)).floatValue(), 1.0e-6f);
        Assertions.assertEquals((float) Math.log1p(1.0), ((Number) tmpRows.get(3).get(3)).floatValue(), 1.0e-6f);
        Assertions.assertEquals(-1, ((Number) tmpRows.get(0).get(4)).intValue());
    }
    //
    /**
     * The feature list: one row per raw column with its statistics, transformation, status and the reason of a removal.
     *
     * @throws Exception if the run cannot be created
     */
    @Test
    public void featureListTest() throws Exception {
        ClusteringRun tmpRun = ClusteringDataExportTest.createRun();
        FeaturePreprocessing.Result tmpPrepared = new FeaturePreprocessing.Result(tmpRun.getPreparedMatrix(), tmpRun.getRemovedFeatures(),
                tmpRun.getUntransformedColumns());
        ClusteringDataExport.Table tmpTable = ClusteringDataExport.createFeatureListTable(tmpRun.getRawMatrix(), tmpRun.getPreprocessing(), tmpPrepared);
        Assertions.assertEquals(List.of("Feature", "Group", "Kind", "Type", "Missing values", "Minimum", "Maximum", "Mean", "Standard deviation",
                "Transformation", "Status", "Reason", "Correlated with", "Correlation"), tmpTable.header());
        List<List<?>> tmpRows = new ArrayList<>();
        tmpTable.rows().forEach(tmpRows::add);
        Assertions.assertEquals(7, tmpRows.size());
        //c0: 1 to 6, mean 3.5, sample standard deviation sqrt(3.5)
        List<?> tmpC0 = tmpRows.get(0);
        Assertions.assertEquals(List.of("c0", "g0", "MOLECULAR_DESCRIPTOR", "CONTINUOUS", 0), tmpC0.subList(0, 5));
        Assertions.assertEquals(1.0f, tmpC0.get(5));
        Assertions.assertEquals(6.0f, tmpC0.get(6));
        Assertions.assertEquals(3.5, (Double) tmpC0.get(7), 1.0e-12);
        Assertions.assertEquals(Math.sqrt(3.5), (Double) tmpC0.get(8), 1.0e-12);
        Assertions.assertEquals(Arrays.asList("NONE", "used", null, null, null), tmpC0.subList(9, 14));
        //c1: removed by the correlation filter with c0
        Assertions.assertEquals(Arrays.asList("NONE", "removed", "correlation", "c0"), tmpRows.get(1).subList(9, 13));
        Assertions.assertEquals(1.0, (Double) tmpRows.get(1).get(13), 1.0e-6);
        //c2: constant
        Assertions.assertEquals(Arrays.asList("LOG1P", "removed", "constant", null, Double.NaN), tmpRows.get(2).subList(9, 14));
        //c3: four missing values
        Assertions.assertEquals(4, tmpRows.get(3).get(4));
        Assertions.assertEquals(Arrays.asList("LOG1P", "removed", "missing values", null, Double.NaN), tmpRows.get(3).subList(9, 14));
        //c4: one missing value, used
        Assertions.assertEquals(1, tmpRows.get(4).get(4));
        Assertions.assertEquals(Arrays.asList("LOG1P", "used"), tmpRows.get(4).subList(9, 11));
        //c5: negative value, untransformed
        Assertions.assertEquals(Arrays.asList("NONE (negative values)", "used"), tmpRows.get(5).subList(9, 11));
        Assertions.assertEquals(-1.0f, tmpRows.get(5).get(5));
        //c6: bit
        Assertions.assertEquals(Arrays.asList("c6", "g6", "MOLECULAR_DESCRIPTOR", "BIT", 0), tmpRows.get(6).subList(0, 5));
        Assertions.assertEquals(Arrays.asList("NONE", "used"), tmpRows.get(6).subList(9, 11));
    }
    //
    /**
     * The cluster assignment and summary are the tables of the clustering tab; the profiles have one block per cluster
     * with the cluster number in front.
     *
     * @throws Exception if the run cannot be created
     */
    @Test
    public void clusteringTablesTest() throws Exception {
        ClusteringRun tmpRun = ClusteringDataExportTest.createRun();
        ClusteringDataExport.Table tmpAssignment = ClusteringDataExport.createClusterAssignmentTable(tmpRun);
        Assertions.assertEquals(List.of("Name", "SMILES", "Cluster", "Representative"), tmpAssignment.header());
        List<List<?>> tmpAssignmentRows = new ArrayList<>();
        tmpAssignment.rows().forEach(tmpAssignmentRows::add);
        Assertions.assertEquals(6, tmpAssignmentRows.size());
        Assertions.assertEquals(List.of("m1", "C", 2, "yes"), tmpAssignmentRows.get(1));
        ClusteringDataExport.Table tmpSummary = ClusteringDataExport.createClusterSummaryTable(tmpRun);
        List<List<?>> tmpSummaryRows = new ArrayList<>();
        tmpSummary.rows().forEach(tmpSummaryRows::add);
        Assertions.assertEquals(List.of(List.of(1, 3, "50.00", "m0", "C"), List.of(2, 3, "50.00", "m1", "C")), tmpSummaryRows);
        //descriptor profiles: per cluster the columns with a standard deviation > 0 of all molecules (c2 is constant, c3
        // has two values, so c3 is kept only if the cluster has a value)
        ClusteringDataExport.Table tmpDescriptorProfiles = ClusteringDataExport.createDescriptorProfileTable(tmpRun, () -> false);
        Assertions.assertEquals(List.of("Cluster", "Descriptor", "Cluster mean", "All molecules mean", "Standard deviation of all molecules",
                "Difference (standard deviations)"), tmpDescriptorProfiles.header());
        List<List<?>> tmpProfileRows = new ArrayList<>();
        tmpDescriptorProfiles.rows().forEach(tmpProfileRows::add);
        Assertions.assertEquals(12, tmpProfileRows.size());
        Assertions.assertEquals(6, tmpProfileRows.stream().filter(aRow -> Integer.valueOf(1).equals(aRow.get(0))).count());
        //cluster 1 (rows 0, 2, 4): c6 has the mean 0, all molecules 0.5, difference -0.5 / sqrt(0.3)
        List<?> tmpC6 = tmpProfileRows.stream().filter(aRow -> Integer.valueOf(1).equals(aRow.get(0)) && "c6".equals(aRow.get(1)))
                .findFirst().orElseThrow();
        Assertions.assertEquals(0.0, (Double) tmpC6.get(2), 1.0e-12);
        Assertions.assertEquals(-0.5 / Math.sqrt(0.3), (Double) tmpC6.get(5), 1.0e-9);
        //fragment profiles: cluster 1 = rows 0, 2, 4 (fragmented), cluster 2 = rows 1, 3 (fragmented) and 5 (not)
        ClusteringDataExport.Data tmpData = ClusteringDataExportTest.createRunData(tmpRun);
        ClusteringDataExport.Table tmpFragmentProfiles = ClusteringDataExport.createFragmentProfileTable(tmpRun, tmpData.fragmentKeyList(), () -> false);
        Assertions.assertEquals(List.of("Cluster", "SMILES", "Cluster molecules", "Cluster share (%)", "All molecules", "All molecules share (%)",
                "Difference (percentage points)"), tmpFragmentProfiles.header());
        List<List<?>> tmpFragmentRows = new ArrayList<>();
        tmpFragmentProfiles.rows().forEach(tmpFragmentRows::add);
        Assertions.assertEquals(4, tmpFragmentRows.size());
        //A: in rows 0, 1, 4 of 5 fragmented molecules (60 %); cluster 1 has it in rows 0 and 4 of 3 (66.67 %)
        Assertions.assertTrue(tmpFragmentRows.contains(List.of(1, "A", 2, "66.67", 3, "60.00", "6.67")));
        Assertions.assertTrue(tmpFragmentRows.contains(List.of(2, "A", 1, "50.00", 3, "60.00", "-10.00")));
    }
    //
    /**
     * The table of the resolutions has one row per calculated resolution in ascending order, and the assignment at all
     * resolutions one column per resolution.
     *
     * @throws Exception if the run cannot be created
     */
    @Test
    public void resolutionsTest() throws Exception {
        ClusteringRun tmpRun = ClusteringDataExportTest.createRun();
        ClusteringDataExport.Table tmpTable = ClusteringDataExport.createResolutionsTable(tmpRun);
        Assertions.assertEquals(List.of("Parameter", "Clusters", "Singletons", "Largest cluster", "Largest cluster share (%)",
                "Unclustered molecules", "Epochs", "Converged", "Cluster limit reached", "Cancelled", "Shown in tab"), tmpTable.header());
        List<List<?>> tmpRows = new ArrayList<>();
        tmpTable.rows().forEach(tmpRows::add);
        Assertions.assertEquals(List.of(List.of("0.1", 2, 0, 3, "50.00", 0, 3, "yes", "no", "no", "yes"),
                List.of("0.3", 3, 0, 2, "33.33", 0, 3, "yes", "no", "no", "no")), tmpRows);
        ClusteringDataExport.Table tmpAssignment = ClusteringDataExport.createAllResolutionsAssignmentTable(tmpRun);
        Assertions.assertEquals(List.of("Name", "SMILES", "Parameter 0.1", "Parameter 0.3"), tmpAssignment.header());
        List<List<?>> tmpAssignmentRows = new ArrayList<>();
        tmpAssignment.rows().forEach(tmpAssignmentRows::add);
        Assertions.assertEquals(6, tmpAssignmentRows.size());
        //row 4: 4 mod 2 = 0 at 0.1 (cluster 1), 4 mod 3 = 1 at 0.3 (cluster 2)
        Assertions.assertEquals(List.of("m4", "C", 1, 2), tmpAssignmentRows.get(4));
        //a cancelled result that is shown is listed as well
        ClusteringResult tmpCancelled = ClusteringResult.create(new int[] {0, 0, 0, 1, 1, 1}, 2, new int[] {0, 3}, 0.25, "STUB", 1, false, true, false);
        List<List<?>> tmpWithCancelled = new ArrayList<>();
        ClusteringDataExport.createResolutionsTable(tmpRun.withResult(tmpCancelled)).rows().forEach(tmpWithCancelled::add);
        Assertions.assertEquals(3, tmpWithCancelled.size());
        Assertions.assertEquals(List.of("0.25", "yes", "yes"), List.of(tmpWithCancelled.get(1).get(0), tmpWithCancelled.get(1).get(9),
                tmpWithCancelled.get(1).get(10)));
    }
    //
    /**
     * The settings text names the version, the data, the features, the preprocessing and, for a run, the algorithm and
     * the result; for the descriptors tab without the clustering part.
     *
     * @throws Exception if the run cannot be created
     */
    @Test
    public void settingsTest() throws Exception {
        ClusteringRun tmpRun = ClusteringDataExportTest.createRun();
        ClusteringDataExport.Data tmpData = ClusteringDataExportTest.createRunData(tmpRun);
        List<String> tmpLines = ClusteringDataExport.createSettingsLines(tmpData, new FeaturePreprocessing.Result(tmpRun.getPreparedMatrix(),
                tmpRun.getRemovedFeatures(), tmpRun.getUntransformedColumns()), ClusteringDataExportTest.DATE_TIME);
        for (String tmpExpected : List.of("MORTAR version: 1.7.0.0", "Date: 2026-12-12 14:30:05", "Data: Clustering - F (2)", "Source: F",
                "Molecules: 6", "Feature choice: Fragment fingerprint", "Fragment fingerprint of the fragmentation: F", "Fragment fingerprint type: BIT",
                "Fragment minimum number of molecules: 2", "Fragment maximum number: 2147483647", "Feature columns calculated: 7",
                "Feature columns used: 4", "Feature columns removed: 3", "COUNT columns left untransformed (negative values): c5",
                "Count transformation: LOG1P", "Continuous transformation: NONE", "Maximum share of missing values per column: 0.2",
                "Correlation filter: yes", "Correlation threshold: 0.95", "Correlation method: PEARSON", "Algorithm: Stub",
                "Resolution parameter: Parameter", "Resolution: 0.1", "Number of clusters: 2", "Molecules not clustered: 0", "Epochs: 3",
                "Converged: yes", "Cancelled: no", "Fragmentation of the fragment profiles: F")) {
            Assertions.assertTrue(tmpLines.contains(tmpExpected), tmpExpected + " not in " + tmpLines);
        }
        for (String tmpLine : tmpLines) {
            Assertions.assertTrue(tmpLine.contains(": "), tmpLine);
        }
        ClusteringDataExport.Data tmpDescriptorsData = ClusteringDataExport.Data.ofDescriptors("Descriptors", tmpRun.getRawMatrix(), tmpRun.getMolecules(),
                ClusteringDataExportTest.createPreprocessing(), null);
        List<String> tmpDescriptorsLines = ClusteringDataExport.createSettingsLines(tmpDescriptorsData, null, ClusteringDataExportTest.DATE_TIME);
        Assertions.assertTrue(tmpDescriptorsLines.contains("Feature choice: unknown"));
        Assertions.assertTrue(tmpDescriptorsLines.contains("Data: Descriptors"));
        Assertions.assertTrue(tmpDescriptorsLines.stream().noneMatch(aLine -> aLine.startsWith("Algorithm") || aLine.startsWith("Resolution")
                || aLine.startsWith("Feature columns used")));
    }
    //
    /**
     * An export with all contents creates the folder with all files and nothing else; the tables have the expected
     * numbers of lines, the SD file has one record per molecule with name, cluster and representative, and the folder
     * of a second export of the same name gets a counter.
     *
     * @param aTempDir temporary folder
     * @throws Exception if the export fails
     */
    @Test
    public void exportAllTest(@TempDir Path aTempDir) throws Exception {
        ClusteringRun tmpRun = ClusteringDataExportTest.createRun();
        ClusteringDataExport.Data tmpData = ClusteringDataExportTest.createRunData(tmpRun);
        String tmpFolderName = ClusteringDataExport.createFolderName(tmpData.dataName(), ClusteringDataExportTest.DATE_TIME);
        ClusteringDataExport.Result tmpResult = ClusteringDataExport.export(aTempDir, tmpFolderName, EnumSet.allOf(ClusteringExportContent.class),
                tmpData, ';', false, ClusteringDataExportTest.DATE_TIME, () -> false);
        Assertions.assertEquals(aTempDir.resolve(tmpFolderName), tmpResult.folder());
        Assertions.assertEquals(List.of(tmpFolderName), ClusteringDataExportTest.list(aTempDir));
        List<String> tmpExpectedFiles = new ArrayList<>();
        for (ClusteringExportContent tmpContent : ClusteringExportContent.values()) {
            tmpExpectedFiles.addAll(tmpContent.getFileNames());
        }
        Assertions.assertEquals(tmpExpectedFiles, tmpResult.fileNames());
        Assertions.assertEquals(tmpExpectedFiles.stream().sorted().toList(), ClusteringDataExportTest.list(tmpResult.folder()));
        Assertions.assertEquals(0, tmpResult.numberOfSkippedMolecules());
        Path tmpFolder = tmpResult.folder();
        Assertions.assertEquals(7, ClusteringDataExportTest.readLines(tmpFolder.resolve("features_raw.csv")).size());
        Assertions.assertEquals("Name;SMILES;c0;c4;c5;c6", ClusteringDataExportTest.readLines(tmpFolder.resolve("features_transformed.csv")).getFirst());
        Assertions.assertEquals(8, ClusteringDataExportTest.readLines(tmpFolder.resolve("feature_list.csv")).size());
        Assertions.assertTrue(ClusteringDataExportTest.readLines(tmpFolder.resolve("feature_list.csv")).get(2)
                .startsWith("c1;g1;MOLECULAR_DESCRIPTOR;CONTINUOUS;0;2;12;7;3.7416573867739413;NONE;removed;correlation;c0;"));
        Assertions.assertEquals(List.of("Name;SMILES;Cluster;Representative", "m0;C;1;yes"),
                ClusteringDataExportTest.readLines(tmpFolder.resolve("cluster_assignment.csv")).subList(0, 2));
        Assertions.assertEquals(3, ClusteringDataExportTest.readLines(tmpFolder.resolve("cluster_summary.csv")).size());
        Assertions.assertEquals(13, ClusteringDataExportTest.readLines(tmpFolder.resolve("cluster_profiles_descriptors.csv")).size());
        Assertions.assertEquals(5, ClusteringDataExportTest.readLines(tmpFolder.resolve("cluster_profiles_fragments.csv")).size());
        Assertions.assertEquals(3, ClusteringDataExportTest.readLines(tmpFolder.resolve("resolutions.csv")).size());
        Assertions.assertEquals("m5;C;2;3", ClusteringDataExportTest.readLines(tmpFolder.resolve("cluster_assignment_all_resolutions.csv")).get(6));
        Assertions.assertTrue(ClusteringDataExportTest.readLines(tmpFolder.resolve("settings.txt")).contains("Number of clusters: 2"));
        //SD file read back
        List<IAtomContainer> tmpRecords = new ArrayList<>();
        try (Reader tmpReader = Files.newBufferedReader(tmpFolder.resolve("molecules.sdf"));
             IteratingSDFReader tmpSdfReader = new IteratingSDFReader(tmpReader, SilentChemObjectBuilder.getInstance())) {
            while (tmpSdfReader.hasNext()) {
                tmpRecords.add(tmpSdfReader.next());
            }
        }
        Assertions.assertEquals(6, tmpRecords.size());
        for (int i = 0; i < tmpRecords.size(); i++) {
            IAtomContainer tmpRecord = tmpRecords.get(i);
            Assertions.assertEquals("m" + i, tmpRecord.getProperty("Name"));
            Assertions.assertEquals(String.valueOf(i % 2 + 1), tmpRecord.getProperty("Cluster"));
            Assertions.assertEquals(i < 2 ? "yes" : "no", tmpRecord.getProperty("Representative"));
            Assertions.assertEquals(1, tmpRecord.getAtomCount());
        }
        //a second export of the same name gets a counter
        ClusteringDataExport.Result tmpSecondResult = ClusteringDataExport.export(aTempDir, tmpFolderName, Set.of(ClusteringExportContent.SETTINGS),
                tmpData, ';', false, ClusteringDataExportTest.DATE_TIME, () -> false);
        Assertions.assertEquals(aTempDir.resolve(tmpFolderName + "(1)"), tmpSecondResult.folder());
        Assertions.assertEquals(List.of("settings.txt"), ClusteringDataExportTest.list(tmpSecondResult.folder()));
        Assertions.assertEquals(List.of(tmpFolderName, tmpFolderName + "(1)"), ClusteringDataExportTest.list(aTempDir));
    }
    //
    /**
     * The export of the descriptors tab delivers the feature contents and the settings, with the transformed values of
     * the given preprocessing; a clustering content is rejected.
     *
     * @param aTempDir temporary folder
     * @throws Exception if the export fails
     */
    @Test
    public void exportDescriptorsTest(@TempDir Path aTempDir) throws Exception {
        FeatureMatrix tmpMatrix = ClusteringDataExportTest.createRawMatrix();
        List<MoleculeDataModel> tmpTableOrder = new ArrayList<>(tmpMatrix.getMolecules()).reversed();
        ClusteringDataExport.Data tmpData = ClusteringDataExport.Data.ofDescriptors("Descriptors", tmpMatrix, tmpTableOrder,
                ClusteringDataExportTest.createPreprocessing(), null);
        Assertions.assertThrows(IllegalArgumentException.class, () -> ClusteringDataExport.export(aTempDir, "x",
                Set.of(ClusteringExportContent.CLUSTER_ASSIGNMENT), tmpData, ';', false, ClusteringDataExportTest.DATE_TIME, () -> false));
        Assertions.assertEquals(List.of(), ClusteringDataExportTest.list(aTempDir));
        ClusteringDataExport.Result tmpResult = ClusteringDataExport.export(aTempDir, "x", EnumSet.of(ClusteringExportContent.FEATURES_RAW,
                ClusteringExportContent.FEATURES_TRANSFORMED, ClusteringExportContent.FEATURE_LIST, ClusteringExportContent.SETTINGS), tmpData, ',',
                false, ClusteringDataExportTest.DATE_TIME, () -> false);
        List<String> tmpRaw = ClusteringDataExportTest.readLines(tmpResult.folder().resolve("features_raw.csv"));
        //the order of the table
        Assertions.assertEquals("m5,C,6,12,5,2,1,3,1", tmpRaw.get(1));
        Assertions.assertEquals("Name,SMILES,c0,c4,c5,c6", ClusteringDataExportTest.readLines(tmpResult.folder().resolve("features_transformed.csv")).getFirst());
        Assertions.assertTrue(ClusteringDataExportTest.readLines(tmpResult.folder().resolve("settings.txt")).contains("Feature columns used: 4"));
    }
    //
    /**
     * A cancelled export (at every point of its checks) and a failed export leave nothing behind; a missing folder is
     * reported.
     *
     * @param aTempDir temporary folder
     * @throws Exception if the run cannot be created
     */
    @Test
    public void cancelledAndFailedExportTest(@TempDir Path aTempDir) throws Exception {
        ClusteringRun tmpRun = ClusteringDataExportTest.createRun();
        ClusteringDataExport.Data tmpData = ClusteringDataExportTest.createRunData(tmpRun);
        Set<ClusteringExportContent> tmpAll = EnumSet.allOf(ClusteringExportContent.class);
        //number of checks of a complete export
        AtomicInteger tmpCheckCount = new AtomicInteger();
        Path tmpCountFolder = Files.createDirectory(aTempDir.resolve("count"));
        ClusteringDataExport.export(tmpCountFolder, "x", tmpAll, tmpData, ';', false, ClusteringDataExportTest.DATE_TIME, () -> {
            tmpCheckCount.incrementAndGet();
            return false;
        });
        Assertions.assertTrue(tmpCheckCount.get() > 20, String.valueOf(tmpCheckCount.get()));
        Path tmpFolder = Files.createDirectory(aTempDir.resolve("export"));
        for (int tmpCancelAt = 0; tmpCancelAt < tmpCheckCount.get(); tmpCancelAt++) {
            AtomicInteger tmpCalls = new AtomicInteger();
            int tmpLimit = tmpCancelAt;
            Assertions.assertThrows(CancellationException.class, () -> ClusteringDataExport.export(tmpFolder, "x", tmpAll, tmpData, ';', false,
                    ClusteringDataExportTest.DATE_TIME, () -> tmpCalls.getAndIncrement() >= tmpLimit));
            Assertions.assertEquals(List.of(), ClusteringDataExportTest.list(tmpFolder), "cancelled at check " + tmpCancelAt);
            //a failure in the middle, e.g. of a table
            AtomicInteger tmpFailCalls = new AtomicInteger();
            Assertions.assertThrows(IllegalStateException.class, () -> ClusteringDataExport.export(tmpFolder, "x", tmpAll, tmpData, ';', false,
                    ClusteringDataExportTest.DATE_TIME, () -> {
                        if (tmpFailCalls.getAndIncrement() >= tmpLimit) {
                            throw new IllegalStateException("Simulated failure");
                        }
                        return false;
                    }));
            Assertions.assertEquals(List.of(), ClusteringDataExportTest.list(tmpFolder), "failed at check " + tmpCancelAt);
        }
        Assertions.assertThrows(NoSuchFileException.class, () -> ClusteringDataExport.export(aTempDir.resolve("missing"), "x", tmpAll, tmpData, ';',
                false, ClusteringDataExportTest.DATE_TIME, () -> false));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ClusteringDataExport.export(tmpFolder, "x", Set.of(), tmpData, ';',
                false, ClusteringDataExportTest.DATE_TIME, () -> false));
        Assertions.assertEquals(List.of(), ClusteringDataExportTest.list(tmpFolder));
    }
    //
    /**
     * The export folder and its files get the permissions of a normally created folder and file, not only the owner
     * access of a folder of {@link Files#createTempDirectory(Path, String, java.nio.file.attribute.FileAttribute[])};
     * skipped on a file system without POSIX permissions (e.g. on Windows).
     *
     * @param aTempDir temporary folder
     * @throws Exception if the export fails
     */
    @Test
    public void exportPermissionsTest(@TempDir Path aTempDir) throws Exception {
        Assumptions.assumeTrue(aTempDir.getFileSystem().supportedFileAttributeViews().contains("posix"),
                "The file system has no POSIX permissions.");
        Path tmpReferenceFolder = Files.createDirectory(aTempDir.resolve("reference"));
        Path tmpReferenceFile = Files.createFile(aTempDir.resolve("reference.txt"));
        Path tmpParentFolder = Files.createDirectory(aTempDir.resolve("export"));
        ClusteringDataExport.Result tmpResult = ClusteringDataExport.export(tmpParentFolder, "x", Set.of(ClusteringExportContent.SETTINGS),
                ClusteringDataExportTest.createRunData(ClusteringDataExportTest.createRun()), ';', false, ClusteringDataExportTest.DATE_TIME,
                () -> false);
        Assertions.assertEquals(Files.getPosixFilePermissions(tmpReferenceFolder), Files.getPosixFilePermissions(tmpResult.folder()));
        Assertions.assertEquals(Files.getPosixFilePermissions(tmpReferenceFile),
                Files.getPosixFilePermissions(tmpResult.folder().resolve("settings.txt")));
        Path tmpTemporaryFolder = CsvTableWriter.createTemporaryFolder(aTempDir, ".x");
        Assertions.assertEquals(aTempDir, tmpTemporaryFolder.getParent());
        Assertions.assertTrue(tmpTemporaryFolder.getFileName().toString().startsWith(".x"), tmpTemporaryFolder.toString());
        Assertions.assertEquals(Files.getPosixFilePermissions(tmpReferenceFolder), Files.getPosixFilePermissions(tmpTemporaryFolder));
    }
    //
    /**
     * The SD file of a result with an unclustered molecule has no cluster property for it and the name as title; a
     * result with other rows is rejected and the writing can be cancelled.
     *
     * @param aTempDir temporary folder
     * @throws Exception if writing fails
     */
    @Test
    public void sdFileTest(@TempDir Path aTempDir) throws Exception {
        List<MoleculeDataModel> tmpMolecules = List.of(new MoleculeDataModel("c1ccccc1O", "phenol", new HashMap<>()),
                new MoleculeDataModel("CCO", "ethanol", new HashMap<>()));
        ClusteringResult tmpResult = ClusteringResult.create(new int[] {0, -1}, 1, new int[] {0}, 0.1, "STUB", 1, true, false, false);
        Path tmpFile = aTempDir.resolve("m.sdf");
        Assertions.assertEquals(0, ClusteringDataExport.writeSdFile(tmpFile, tmpMolecules, tmpResult, false, () -> false));
        List<IAtomContainer> tmpRecords = new ArrayList<>();
        try (Reader tmpReader = Files.newBufferedReader(tmpFile);
             IteratingSDFReader tmpSdfReader = new IteratingSDFReader(tmpReader, SilentChemObjectBuilder.getInstance())) {
            while (tmpSdfReader.hasNext()) {
                tmpRecords.add(tmpSdfReader.next());
            }
        }
        Assertions.assertEquals(2, tmpRecords.size());
        Assertions.assertEquals(7, tmpRecords.get(0).getAtomCount());
        Assertions.assertEquals("1", tmpRecords.get(0).getProperty("Cluster"));
        Assertions.assertNull(tmpRecords.get(1).getProperty("Cluster"));
        Assertions.assertEquals("no", tmpRecords.get(1).getProperty("Representative"));
        Assertions.assertEquals("ethanol", tmpRecords.get(1).getTitle());
        Assertions.assertThrows(IllegalArgumentException.class, () -> ClusteringDataExport.writeSdFile(tmpFile, tmpMolecules.subList(0, 1),
                tmpResult, false, () -> false));
        Assertions.assertThrows(CancellationException.class, () -> ClusteringDataExport.writeSdFile(tmpFile, tmpMolecules, tmpResult, false,
                () -> true));
    }
    //
    /**
     * An export restricted to cluster 2 (rows 1, 3 and 5) gives only its rows in the cluster summary and the profiles,
     * whose values are those of the export of all clusters (each cluster compared with all molecules), and only its
     * molecules in the feature values, the assignments and the SD file; the feature list and the table of the resolutions
     * stay complete, and the settings name the exported clusters. Clusters cannot be given for data without run or
     * outside the clusters of the run.
     *
     * @param aTempDir temporary folder
     * @throws Exception if the export fails
     */
    @Test
    public void exportSelectedClustersTest(@TempDir Path aTempDir) throws Exception {
        ClusteringRun tmpRun = ClusteringDataExportTest.createRun();
        ClusteringDataExport.Data tmpAllData = ClusteringDataExportTest.createRunData(tmpRun);
        ClusteringDataExport.Data tmpData = tmpAllData.withExportedClusters(List.of(2));
        Assertions.assertTrue(tmpData.isRestrictedToClusters());
        Assertions.assertFalse(tmpAllData.isRestrictedToClusters());
        Assertions.assertArrayEquals(new int[] {1, 3, 5}, ClusteringDataExport.getExportedRows(tmpRun.getResult(), List.of(2)));
        Assertions.assertArrayEquals(new int[] {0, 1, 2, 3, 4, 5}, ClusteringDataExport.getExportedRows(tmpRun.getResult(), List.of()));
        Assertions.assertArrayEquals(new int[] {1}, ClusteringDataExport.getExportedClusterIndices(tmpRun.getResult(), List.of(2)));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpAllData.withExportedClusters(List.of(3)));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ClusteringDataExport.Data.ofDescriptors("Descriptors",
                tmpRun.getRawMatrix(), tmpRun.getMolecules(), tmpRun.getPreprocessing(), null).withExportedClusters(List.of(1)));
        ClusteringDataExport.Result tmpAll = ClusteringDataExport.export(aTempDir, "all", EnumSet.allOf(ClusteringExportContent.class),
                tmpAllData, ';', false, ClusteringDataExportTest.DATE_TIME, () -> false);
        ClusteringDataExport.Result tmpSelected = ClusteringDataExport.export(aTempDir, "selected", EnumSet.allOf(ClusteringExportContent.class),
                tmpData, ';', false, ClusteringDataExportTest.DATE_TIME, () -> false);
        Path tmpFolder = tmpSelected.folder();
        List<String> tmpRaw = ClusteringDataExportTest.readLines(tmpFolder.resolve("features_raw.csv"));
        Assertions.assertEquals(4, tmpRaw.size());
        Assertions.assertTrue(tmpRaw.get(1).startsWith("m1;") && tmpRaw.get(2).startsWith("m3;") && tmpRaw.get(3).startsWith("m5;"));
        Assertions.assertEquals(4, ClusteringDataExportTest.readLines(tmpFolder.resolve("features_transformed.csv")).size());
        //the feature list and the resolutions describe all molecules
        for (String tmpFile : List.of("feature_list.csv", "resolutions.csv")) {
            Assertions.assertEquals(ClusteringDataExportTest.readLines(tmpAll.folder().resolve(tmpFile)),
                    ClusteringDataExportTest.readLines(tmpFolder.resolve(tmpFile)));
        }
        Assertions.assertEquals(List.of("Name;SMILES;Cluster;Representative", "m1;C;2;yes", "m3;C;2;no", "m5;C;2;no"),
                ClusteringDataExportTest.readLines(tmpFolder.resolve("cluster_assignment.csv")));
        List<String> tmpAllResolutions = ClusteringDataExportTest.readLines(tmpFolder.resolve("cluster_assignment_all_resolutions.csv"));
        Assertions.assertEquals(4, tmpAllResolutions.size());
        Assertions.assertEquals("m5;C;2;3", tmpAllResolutions.get(3));
        //the rows of cluster 2 as in the export of all clusters
        for (String tmpFile : List.of("cluster_summary.csv", "cluster_profiles_descriptors.csv", "cluster_profiles_fragments.csv")) {
            List<String> tmpAllLines = ClusteringDataExportTest.readLines(tmpAll.folder().resolve(tmpFile));
            List<String> tmpExpected = new ArrayList<>();
            tmpExpected.add(tmpAllLines.getFirst());
            tmpExpected.addAll(tmpAllLines.stream().skip(1).filter(aLine -> aLine.startsWith("2;")).toList());
            Assertions.assertEquals(tmpExpected, ClusteringDataExportTest.readLines(tmpFolder.resolve(tmpFile)), tmpFile);
            Assertions.assertTrue(tmpExpected.size() > 1, tmpFile);
        }
        Assertions.assertEquals(2, ClusteringDataExportTest.readLines(tmpFolder.resolve("cluster_summary.csv")).size());
        List<String> tmpSettings = ClusteringDataExportTest.readLines(tmpFolder.resolve("settings.txt"));
        Assertions.assertTrue(tmpSettings.contains("Exported clusters: 2 (1 of 2 clusters, 3 molecules)"), tmpSettings.toString());
        Assertions.assertTrue(ClusteringDataExportTest.readLines(tmpAll.folder().resolve("settings.txt")).contains("Exported clusters: all 2 clusters"));
        List<IAtomContainer> tmpRecords = new ArrayList<>();
        try (Reader tmpReader = Files.newBufferedReader(tmpFolder.resolve("molecules.sdf"));
             IteratingSDFReader tmpSdfReader = new IteratingSDFReader(tmpReader, SilentChemObjectBuilder.getInstance())) {
            while (tmpSdfReader.hasNext()) {
                tmpRecords.add(tmpSdfReader.next());
            }
        }
        Assertions.assertEquals(List.of("m1", "m3", "m5"), tmpRecords.stream().map(aRecord -> (String) aRecord.getProperty("Name")).toList());
    }
}
