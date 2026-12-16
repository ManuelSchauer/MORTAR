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

import de.unijena.cheminf.mortar.model.clustering.ClusterProfile;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.clustering.ClusteringService;
import de.unijena.cheminf.mortar.model.clustering.ClusteringTestUtil;
import de.unijena.cheminf.mortar.model.clustering.DescriptorHistogram;
import de.unijena.cheminf.mortar.model.clustering.FeatureCalculationTask;
import de.unijena.cheminf.mortar.model.clustering.ParameterScan;
import de.unijena.cheminf.mortar.model.clustering.StubClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aCosineClustering;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureChoice;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureFilter;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeaturePreprocessing;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureTransformation;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureType;
import de.unijena.cheminf.mortar.model.clustering.feature.FragmentFingerprintSource;
import de.unijena.cheminf.mortar.model.clustering.feature.IFeatureSource;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.descriptor.Descriptor;
import de.unijena.cheminf.mortar.model.io.CsvTableWriter;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Iterator;
import java.util.List;
import java.util.Locale;
import java.util.concurrent.CancellationException;
import java.util.concurrent.CopyOnWriteArrayList;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.concurrent.atomic.AtomicReference;
import java.util.function.BooleanSupplier;
import java.util.function.DoubleConsumer;
import java.util.stream.Stream;

/**
 * Tests of the parts of the clustering controllers that do not need the JavaFX toolkit: the file names of a CSV export
 * with several files and the existing files to confirm, the hints and status text of a result, the tooltip of a
 * clustering tab, the entries of the feature choice combo box of the bar, the input of the parameter scan, and the bars,
 * tooltips and missing values of the descriptor histogram, and the waiting for the export threads when MORTAR is closed.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringControllerLogicTest {
    /**
     * Test feature source whose calculation (one "chunk of molecules") ends only when the test allows it, independent of
     * the cancellation, and that then checks the cancellation like the descriptor source.
     */
    private static class BlockingSource implements IFeatureSource {
        /**
         * Counted down when the calculation has started.
         */
        private final CountDownLatch startedLatch = new CountDownLatch(1);
        /**
         * Counted down by the test to end the current chunk.
         */
        private final CountDownLatch chunkEndLatch = new CountDownLatch(1);
        /**
         * True if the calculating thread was interrupted.
         */
        private final AtomicBoolean isInterrupted = new AtomicBoolean(false);
        //
        /**
         * {@inheritDoc}
         */
        @Override
        public String getId() {
            return "blocking";
        }
        //
        /**
         * {@inheritDoc}
         */
        @Override
        public String getDisplayName() {
            return "blocking";
        }
        //
        /**
         * {@inheritDoc}
         */
        @Override
        public FeatureMatrix calculate(List<MoleculeDataModel> aMoleculeList, BooleanSupplier anIsCancelledSupplier,
                                       DoubleConsumer aProgressConsumer) {
            this.startedLatch.countDown();
            try {
                this.chunkEndLatch.await();
            } catch (InterruptedException anException) {
                Thread.currentThread().interrupt();
            }
            this.isInterrupted.set(Thread.currentThread().isInterrupted());
            if (anIsCancelledSupplier.getAsBoolean()) {
                throw new CancellationException("cancelled");
            }
            return FeatureMatrix.empty(aMoleculeList);
        }
    }
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    public ClusteringControllerLogicTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * The suffix of a further table is inserted before the extension of the chosen file.
     */
    @Test
    public void fileWithSuffixTest() {
        File tmpDirectory = new File("dir");
        Assertions.assertEquals(new File(tmpDirectory.getAbsoluteFile(), "Clustering_molecules.csv"),
                CsvExportRunner.getFileWithSuffix(new File(tmpDirectory, "Clustering.csv"), "_molecules"));
        Assertions.assertEquals(new File(tmpDirectory.getAbsoluteFile(), "my.file_molecules.csv"),
                CsvExportRunner.getFileWithSuffix(new File(tmpDirectory, "my.file.csv"), "_molecules"));
        Assertions.assertEquals(new File(tmpDirectory.getAbsoluteFile(), "Clustering_molecules"),
                CsvExportRunner.getFileWithSuffix(new File(tmpDirectory, "Clustering"), "_molecules"));
    }
    //
    /**
     * Cancelling the descriptor job cancels its calculation, but neither the JavaFX task nor its thread: the job is
     * neither cancelled nor done while the calculation still runs, so it keeps the single-job lock, and the thread is not
     * interrupted. When the current chunk ends, the calculation ends with the CancellationException that the failure
     * handler of the job treats as cancellation. The job is run without the JavaFX toolkit by calling its calculation
     * directly.
     *
     * @throws Exception if the test thread fails unexpectedly
     */
    @Test
    public void descriptorJobCancellationTest() throws Exception {
        BlockingSource tmpSource = new BlockingSource();
        FeatureCalculationTask tmpCalculation = new FeatureCalculationTask(ClusteringTestUtil.createMolecules(3), List.of(tmpSource));
        List<ClusteringViewController.DescriptorJob> tmpCancelledJobs = new CopyOnWriteArrayList<>();
        ClusteringViewController.DescriptorJob tmpJob = new ClusteringViewController.DescriptorJob(tmpCalculation, tmpCancelledJobs::add);
        ExecutorService tmpExecutor = Executors.newSingleThreadExecutor();
        try {
            Future<FeatureMatrix> tmpFuture = tmpExecutor.submit(tmpJob::call);
            Assertions.assertTrue(tmpSource.startedLatch.await(30, TimeUnit.SECONDS));
            Assertions.assertTrue(tmpJob.cancel(true));
            Assertions.assertTrue(tmpCalculation.isCancelled());
            Assertions.assertEquals(List.of(tmpJob), tmpCancelledJobs);
            //the calculation cannot end before the chunk ends, and the job is still running
            Assertions.assertFalse(tmpFuture.isDone());
            Assertions.assertFalse(tmpJob.isCancelled());
            Assertions.assertFalse(tmpJob.isDone());
            tmpSource.chunkEndLatch.countDown();
            ExecutionException tmpException = Assertions.assertThrows(ExecutionException.class, () -> tmpFuture.get(30, TimeUnit.SECONDS));
            Assertions.assertInstanceOf(CancellationException.class, tmpException.getCause());
            Assertions.assertFalse(tmpSource.isInterrupted.get());
            Assertions.assertFalse(tmpJob.isCancelled());
        } finally {
            tmpSource.chunkEndLatch.countDown();
            tmpExecutor.shutdownNow();
        }
    }
    //
    /**
     * The hints of a result: cancelled (instead of not converged), not converged, cluster limit; the status text names the
     * numbers of clusters and molecules, not the resolution.
     */
    @Test
    public void resultHintsTest() {
        int[] tmpLabels = {0, 0, 1};
        ClusteringResult tmpConverged = ClusteringResult.create(tmpLabels, 2, new int[] {0, 2}, 0.1, "Test", 2, true, false, false);
        Assertions.assertEquals(List.of(), ClusteringViewController.createResultHints(tmpConverged));
        Assertions.assertEquals("2 clusters of 3 molecules", ClusteringViewController.createResultStatusText(tmpConverged));
        ClusteringResult tmpNotConverged = ClusteringResult.create(tmpLabels, 2, new int[] {0, 2}, 0.1, "Test", 10, false, false, true);
        Assertions.assertEquals(List.of("Not converged within the maximum number of epochs", "Maximum number of clusters reached"),
                ClusteringViewController.createResultHints(tmpNotConverged));
        ClusteringResult tmpCancelled = ClusteringResult.create(tmpLabels, 2, new int[] {0, 2}, 0.1, "Test", 3, false, true, false);
        Assertions.assertEquals(List.of("Canceled after 3 epoch(s), result of the completed epochs"),
                ClusteringViewController.createResultHints(tmpCancelled));
        Assertions.assertEquals("2 clusters of 3 molecules - Canceled after 3 epoch(s), result of the completed epochs",
                ClusteringViewController.createResultStatusText(tmpCancelled));
        Assertions.assertFalse(ClusteringViewController.createResultStatusText(tmpCancelled).contains("0.1"));
    }
    //
    /**
     * The tooltip of a clustering tab names the algorithm of the run, the numbers of molecules, clusters and feature
     * columns, and not the resolution.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    public void tabTooltipTest() throws Exception {
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createRandomMatrix(40, 4, 7L);
        FeaturePreprocessing tmpPreprocessing = new FeaturePreprocessing(FeatureTransformation.NONE, FeatureTransformation.NONE, 0.1, false,
                0.95, FeatureFilter.CorrelationMethod.SPEARMAN);
        Art2aCosineClustering tmpAlgorithm = new Art2aCosineClustering();
        ClusteringResult tmpResult = tmpAlgorithm.cluster(tmpMatrix, 0.1, () -> false);
        ClusteringRun tmpRun = new ClusteringRun(tmpMatrix, tmpMatrix, List.of(), tmpPreprocessing, tmpAlgorithm, null, tmpResult);
        String tmpTooltip = ClusteringTabController.createTooltipText(tmpRun);
        Assertions.assertTrue(tmpTooltip.startsWith("ART-2A (cosine): 40 molecules in " + tmpResult.getNumberOfClusters() + " clusters"), tmpTooltip);
        Assertions.assertTrue(tmpTooltip.contains("Features: 4 columns used, 0 removed by the feature filter"), tmpTooltip);
        Assertions.assertFalse(tmpTooltip.contains("0.1"), tmpTooltip);
        Assertions.assertFalse(tmpTooltip.contains("fragment fingerprint"), tmpTooltip);
        //with a fragment fingerprint, the tooltip tells how many fragments each limit of its dictionary dropped
        FragmentFingerprintSource.DictionaryStatistics tmpStatistics = new FragmentFingerprintSource.DictionaryStatistics(
                new FragmentFingerprintSource.Limits(0.9, 0.005, 512, 2), 200, 700, 3, 150, 20, 2, 13, 512);
        ClusteringRun tmpFragmentRun = new ClusteringRun(tmpMatrix, tmpMatrix, List.of(), List.of(), tmpPreprocessing, tmpAlgorithm, "Ertl",
                tmpStatistics, tmpResult);
        String tmpFragmentTooltip = ClusteringTabController.createTooltipText(tmpFragmentRun);
        Assertions.assertTrue(tmpFragmentTooltip.contains("Including the fragment fingerprint of Ertl"), tmpFragmentTooltip);
        Assertions.assertTrue(tmpFragmentTooltip.contains("Fragment fingerprint: 512 of 700 fragments used; not used: 3 with fewer than 2 heavy atoms, "
                + "150 in fewer than 2 molecules, 20 in less than 0.5 % and 2 in more than 90 % of the 200 fragmented molecules, "
                + "13 beyond the maximum of 512 fragments"), tmpFragmentTooltip);
        Assertions.assertEquals("1 %", ClusteringTabController.formatShare(0.01));
        Assertions.assertEquals("100 %", ClusteringTabController.formatShare(1.0));
    }
    //
    /**
     * The entries of the feature choice combo box of the bar: the presets without "None", a separator, the fingerprints
     * (the fragment fingerprint first and only for a fragmentation), a separator, "As in settings"; the display names
     * and tooltips with the current parameters, and the description of the settings for "As in settings".
     *
     * @param aTempDirectory temporary settings directory, provided by JUnit
     */
    @Test
    public void featureChoiceEntriesTest(@TempDir Path aTempDirectory) {
        ClusteringService tmpService = new ClusteringService(aTempDirectory.toString());
        ClusteringFeatureControls tmpControls = new ClusteringFeatureControls(tmpService);
        Assertions.assertEquals(List.of("CORE", "DRUG_LIKE", "COMPOSITION", "SHAPE", "EXTENDED", "FAST", "ALL_2D", "SEPARATOR:1",
                "FINGERPRINT:CIRCULAR", "FINGERPRINT:MACCS", "FINGERPRINT:PUBCHEM", "SEPARATOR:2", "AS_IN_SETTINGS"), tmpControls.createItemKeys(false));
        Assertions.assertEquals(List.of("CORE", "DRUG_LIKE", "COMPOSITION", "SHAPE", "EXTENDED", "FAST", "ALL_2D", "SEPARATOR:1",
                "FINGERPRINT:FRAGMENT", "FINGERPRINT:CIRCULAR", "FINGERPRINT:MACCS", "FINGERPRINT:PUBCHEM", "SEPARATOR:2", "AS_IN_SETTINGS"),
                tmpControls.createItemKeys(true));
        Assertions.assertEquals("+ Composition (10)", tmpControls.getDisplayName(FeatureChoice.ofPreset("COMPOSITION")));
        Assertions.assertEquals("Fragment fingerprint", tmpControls.getDisplayName(FeatureChoice.FRAGMENT_FINGERPRINT));
        Assertions.assertEquals("As in settings", tmpControls.getDisplayName(FeatureChoice.AS_IN_SETTINGS));
        Assertions.assertTrue(tmpControls.getTooltipText(FeatureChoice.CIRCULAR_FINGERPRINT, false).contains("ECFP4 (radius 2) with 1024 bits"));
        Assertions.assertTrue(tmpControls.getTooltipText(FeatureChoice.FRAGMENT_FINGERPRINT, true).contains("in 0 % to 100 % of them, at most 512"));
        Assertions.assertTrue(tmpControls.getTooltipText(FeatureChoice.ofPreset("CORE"), false).startsWith("4 descriptors"));
        //the settings: default preset, fragment fingerprint on
        Assertions.assertEquals("+ Composition (10)", tmpControls.describeSettings(false));
        Assertions.assertEquals("+ Composition (10) + Fragment fingerprint", tmpControls.describeSettings(true));
        tmpService.getDescriptorSelection().selectDescriptorPreset("CORE");
        tmpService.getDescriptorSelection().maccsFingerprintProperty().set(true);
        Assertions.assertTrue(tmpControls.getTooltipText(FeatureChoice.AS_IN_SETTINGS, false).endsWith("currently: Core (4) + MACCS keys"));
        tmpService.getDescriptorSelection().setDescriptorSelected(Descriptor.CHI_PATH, true);
        Assertions.assertEquals("5 descriptors + MACCS keys", tmpControls.describeSettings(false));
        tmpService.getDescriptorSelection().selectDescriptorPreset("NONE");
        tmpService.getDescriptorSelection().maccsFingerprintProperty().set(false);
        Assertions.assertEquals("nothing switched on", tmpControls.describeSettings(false));
    }
    //
    /**
     * The presets saved by the user are separated from the built-in presets in the feature choice combo box of the bar,
     * like the fingerprints from the presets; without an own preset, there is no such separator.
     *
     * @param aTempDirectory temporary settings directory, provided by JUnit
     * @throws IOException if the own presets cannot be persisted
     */
    @Test
    public void featureChoiceOwnPresetSeparatorTest(@TempDir Path aTempDirectory) throws IOException {
        ClusteringService tmpService = new ClusteringService(aTempDirectory.toString());
        ClusteringFeatureControls tmpControls = new ClusteringFeatureControls(tmpService);
        tmpService.getDescriptorSelection().setDescriptorSelected(Descriptor.CHI_PATH, true);
        String tmpFirstKey = tmpService.getDescriptorSelection().saveCurrentDescriptorSelectionAsPreset("My set");
        tmpService.getDescriptorSelection().setDescriptorSelected(Descriptor.CHI_PATH, false);
        tmpService.getDescriptorSelection().setDescriptorSelected(Descriptor.CHI_CHAIN, true);
        String tmpSecondKey = tmpService.getDescriptorSelection().saveCurrentDescriptorSelectionAsPreset("My other set");
        Assertions.assertFalse(tmpControls.isUserPreset(FeatureChoice.ofPreset("ALL_2D")));
        Assertions.assertFalse(tmpControls.isUserPreset(FeatureChoice.MACCS_FINGERPRINT));
        Assertions.assertTrue(tmpControls.isUserPreset(FeatureChoice.ofPreset(tmpFirstKey)));
        //one separator before the own presets (which are listed by name), none between them
        Assertions.assertEquals(List.of("CORE", "DRUG_LIKE", "COMPOSITION", "SHAPE", "EXTENDED", "FAST", "ALL_2D", "SEPARATOR:1",
                tmpSecondKey, tmpFirstKey, "SEPARATOR:2", "FINGERPRINT:CIRCULAR", "FINGERPRINT:MACCS", "FINGERPRINT:PUBCHEM", "SEPARATOR:3",
                "AS_IN_SETTINGS"), tmpControls.createItemKeys(false));
        tmpService.getDescriptorSelection().deleteUserDescriptorPreset(tmpFirstKey);
        tmpService.getDescriptorSelection().deleteUserDescriptorPreset(tmpSecondKey);
        Assertions.assertEquals(List.of("CORE", "DRUG_LIKE", "COMPOSITION", "SHAPE", "EXTENDED", "FAST", "ALL_2D", "SEPARATOR:1",
                "FINGERPRINT:CIRCULAR", "FINGERPRINT:MACCS", "FINGERPRINT:PUBCHEM", "SEPARATOR:2", "AS_IN_SETTINGS"), tmpControls.createItemKeys(false));
    }
    //
    /**
     * The existing files of the further tables of an export are found, the first file is ignored (the file chooser
     * confirms it).
     *
     * @throws IOException if the temporary files cannot be created
     */
    @Test
    public void existingFurtherFilesTest() throws IOException {
        Path tmpDirectory = Files.createTempDirectory("mortar_csv_test");
        File tmpFirst = tmpDirectory.resolve("Clustering.csv").toFile();
        List<CsvExportRunner.Table> tmpTables = List.of(new CsvExportRunner.Table("", List.of("a"), List.of()),
                new CsvExportRunner.Table("_molecules", List.of("b"), List.of()));
        try {
            Assertions.assertTrue(CsvExportRunner.getExistingFurtherFiles(tmpFirst, tmpTables).isEmpty());
            Files.writeString(tmpFirst.toPath(), "x");
            Assertions.assertTrue(CsvExportRunner.getExistingFurtherFiles(tmpFirst, tmpTables).isEmpty());
            File tmpSecond = tmpDirectory.resolve("Clustering_molecules.csv").toFile();
            Files.writeString(tmpSecond.toPath(), "y");
            Assertions.assertEquals(List.of(tmpSecond.getAbsoluteFile()), CsvExportRunner.getExistingFurtherFiles(tmpFirst, tmpTables));
            Assertions.assertTrue(CsvExportRunner.getExistingFurtherFiles(tmpFirst, tmpTables.subList(0, 1)).isEmpty());
        } finally {
            for (File tmpFile : tmpDirectory.toFile().listFiles()) {
                Files.delete(tmpFile.toPath());
            }
            Files.delete(tmpDirectory);
        }
    }
    //
    /**
     * The values of the range and the target of the parameter scan are parsed with a decimal point or comma; invalid
     * input gives a message for the user.
     */
    @Test
    public void parameterScanInputTest() {
        Assertions.assertEquals(0.1, ParameterScanViewController.parseValue("0.1"));
        Assertions.assertEquals(0.55, ParameterScanViewController.parseValue(" 0,55 "));
        Assertions.assertEquals(1.0e-3, ParameterScanViewController.parseValue("1e-3"));
        IllegalArgumentException tmpException = Assertions.assertThrows(IllegalArgumentException.class,
                () -> ParameterScanViewController.parseValue("abc"));
        Assertions.assertEquals("\"abc\" is not a number.", tmpException.getMessage());
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScanViewController.parseValue(""));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScanViewController.parseValue("NaN"));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScanViewController.parseValue(null));
        Assertions.assertEquals(12, ParameterScanViewController.parseTarget(" 12"));
        Assertions.assertEquals("The wanted number of clusters must be at least 1.", Assertions.assertThrows(IllegalArgumentException.class,
                () -> ParameterScanViewController.parseTarget("0")).getMessage());
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScanViewController.parseTarget(""));
        Assertions.assertThrows(IllegalArgumentException.class, () -> ParameterScanViewController.parseTarget("2.5"));
    }
    //
    /**
     * The number of bins is accepted within the bounds of the model only.
     */
    @Test
    public void numberOfBinsInputTest() {
        Assertions.assertEquals(10, DescriptorHistogramViewController.parseNumberOfBins("10"));
        Assertions.assertEquals(DescriptorHistogram.MINIMUM_NUMBER_OF_BINS,
                DescriptorHistogramViewController.parseNumberOfBins(Integer.toString(DescriptorHistogram.MINIMUM_NUMBER_OF_BINS)));
        Assertions.assertEquals(DescriptorHistogram.MAXIMUM_NUMBER_OF_BINS,
                DescriptorHistogramViewController.parseNumberOfBins(" " + DescriptorHistogram.MAXIMUM_NUMBER_OF_BINS + " "));
        Assertions.assertNull(DescriptorHistogramViewController.parseNumberOfBins("1"));
        Assertions.assertNull(DescriptorHistogramViewController.parseNumberOfBins("101"));
        Assertions.assertNull(DescriptorHistogramViewController.parseNumberOfBins(""));
        Assertions.assertNull(DescriptorHistogramViewController.parseNumberOfBins("x"));
        Assertions.assertNull(DescriptorHistogramViewController.parseNumberOfBins(null));
    }
    //
    /**
     * The bars of a series are the relative frequencies in percent and sum to 100 for the molecules with a value; the
     * tooltip names the bin, the absolute number and the percentage; the molecules without a value are stated.
     */
    @Test
    public void histogramBarsTest() {
        float[][] tmpRows = new float[10][];
        for (int i = 0; i < tmpRows.length; i++) {
            tmpRows[i] = new float[] {i < 2 ? Float.NaN : i * 0.1f};
        }
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createMatrix(FeatureType.CONTINUOUS, tmpRows);
        DescriptorHistogram tmpHistogram = DescriptorHistogram.create(tmpMatrix, 0, List.of(new DescriptorHistogram.Scope("Cluster 1",
                new int[] {0, 5, 6, 7}), DescriptorHistogram.Scope.ofAllRows("All molecules", tmpMatrix)), 4);
        for (DescriptorHistogram.ScopeFrequencies tmpScope : tmpHistogram.getScopeFrequencies()) {
            double[] tmpHeights = DescriptorHistogramViewController.getBarHeights(tmpScope);
            Assertions.assertEquals(4, tmpHeights.length);
            double tmpSum = 0.0;
            for (int k = 0; k < tmpHeights.length; k++) {
                Assertions.assertEquals(100.0 * tmpScope.relativeFrequencies()[k], tmpHeights[k], 1.0e-9);
                tmpSum += tmpHeights[k];
            }
            Assertions.assertEquals(100.0, tmpSum, 1.0e-9);
        }
        DescriptorHistogram.ScopeFrequencies tmpCluster = tmpHistogram.getScopeFrequencies().getFirst();
        int tmpBinIndex = 0;
        while (tmpCluster.absoluteFrequencies()[tmpBinIndex] == 0) {
            tmpBinIndex++;
        }
        String tmpTooltip = DescriptorHistogramViewController.getBarTooltipText(tmpHistogram.getBins().get(tmpBinIndex), tmpCluster, tmpBinIndex);
        Assertions.assertEquals(tmpHistogram.getBins().get(tmpBinIndex).label() + "\nCluster 1: " + tmpCluster.absoluteFrequencies()[tmpBinIndex]
                + " of 3 molecules (" + String.format(Locale.ROOT, "%.2f", 100.0 * tmpCluster.absoluteFrequencies()[tmpBinIndex] / 3.0) + " %)",
                tmpTooltip);
        Assertions.assertEquals("Without a value (not counted): Cluster 1: 1 of 4 molecules; All molecules: 2 of 10 molecules",
                DescriptorHistogramViewController.getMissingValuesText(tmpHistogram));
        DescriptorHistogram tmpComplete = DescriptorHistogram.create(tmpMatrix, 0, List.of(new DescriptorHistogram.Scope("Cluster 2",
                new int[] {5, 6})), 4);
        Assertions.assertEquals("", DescriptorHistogramViewController.getMissingValuesText(tmpComplete));
        FeatureMatrix tmpEmptyMatrix = ClusteringTestUtil.createMatrix(FeatureType.CONTINUOUS, new float[] {Float.NaN}, new float[] {Float.NaN});
        Assertions.assertEquals("No molecule has a value for this descriptor.", DescriptorHistogramViewController.getMissingValuesText(
                DescriptorHistogram.create(tmpEmptyMatrix, 0, List.of(DescriptorHistogram.Scope.ofAllRows("All molecules", tmpEmptyMatrix)), 4)));
    }
    //
    /**
     * The line above the chart names the descriptor and the molecules of the series (all molecules, a cluster, or a
     * cluster compared with all molecules) and says how the bars are read: a range of values per bar for continuous
     * descriptors, one value per bar for integer descriptors; without values, only the first sentence is given.
     */
    @Test
    public void histogramExplanationTextTest() {
        float[][] tmpRows = new float[10][];
        for (int i = 0; i < tmpRows.length; i++) {
            tmpRows[i] = new float[] {i * 0.1f, i % 4};
        }
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createMatrix(new FeatureType[] {FeatureType.CONTINUOUS, FeatureType.COUNT}, tmpRows);
        DescriptorHistogram.Scope tmpCluster = new DescriptorHistogram.Scope("Cluster 2", new int[] {1, 2, 3});
        DescriptorHistogram.Scope tmpAll = DescriptorHistogram.Scope.ofAllRows("All molecules", tmpMatrix);
        Assertions.assertEquals("Distribution of c0 over all 10 molecules. Bar height: share of these molecules with a value in the range"
                + " below the bar.", DescriptorHistogramViewController.getHistogramExplanationText(
                DescriptorHistogram.create(tmpMatrix, 0, List.of(tmpAll), 4), 0));
        Assertions.assertEquals("Distribution of c0 in cluster 2 (3 molecules) compared with all 10 molecules of the clustering (the cluster"
                + " included). Bar height: share of the molecules of each group with a value in the range below the bar, so that groups of"
                + " different size can be compared.", DescriptorHistogramViewController.getHistogramExplanationText(
                DescriptorHistogram.create(tmpMatrix, 0, List.of(tmpCluster, tmpAll), 4), 2));
        Assertions.assertEquals("Distribution of c1 in cluster 2 (3 molecules); the axis covers the values of all 10 molecules of the"
                + " clustering. Bar height: share of these molecules with the value below the bar.",
                DescriptorHistogramViewController.getHistogramExplanationText(DescriptorHistogram.create(tmpMatrix, 1, List.of(tmpCluster), 4), 2));
        Assertions.assertTrue(DescriptorHistogramViewController.getHistogramExplanationText(DescriptorHistogram.create(tmpMatrix, 1,
                List.of(tmpCluster, tmpAll), 4), 2).endsWith("share of the molecules of each group with the value below the bar, so that"
                + " groups of different size can be compared."));
        FeatureMatrix tmpEmptyMatrix = ClusteringTestUtil.createMatrix(FeatureType.CONTINUOUS, new float[] {Float.NaN}, new float[] {Float.NaN});
        Assertions.assertEquals("Distribution of c0 over all 2 molecules.", DescriptorHistogramViewController.getHistogramExplanationText(
                DescriptorHistogram.create(tmpEmptyMatrix, 0, List.of(DescriptorHistogram.Scope.ofAllRows("All molecules", tmpEmptyMatrix)), 4), 0));
    }
    //
    /**
     * The window title names what is shown: the profile or a histogram, the source and the cluster, if one is shown.
     */
    @Test
    public void histogramWindowTitleTest() {
        Assertions.assertEquals("Cluster Profile - Clustering - Molecules (5) - Cluster 1",
                DescriptorHistogramViewController.createTitle("Clustering - Molecules (5)", true, 1));
        Assertions.assertEquals("Histogram - Clustering - Molecules (5) - Cluster 3",
                DescriptorHistogramViewController.createTitle("Clustering - Molecules (5)", false, 3));
        Assertions.assertEquals("Cluster Profile - Clustering - Molecules (0)",
                DescriptorHistogramViewController.createTitle("Clustering - Molecules (0)", true, 0));
        Assertions.assertEquals("Histogram - Descriptors", DescriptorHistogramViewController.createTitle("Descriptors", false, 0));
    }
    //
    /**
     * The status text of a clustering with a single cluster adds the hint to use "Finer" if a finer step exists; the
     * tooltip of a clustering tab names the COUNT columns left untransformed because of negative values; rows of the
     * parameter scan are inserted in the order of the resolution.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    public void singleClusterHintAndUntransformedColumnsTest() throws Exception {
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createRandomMatrix(20, 3, 11L);
        FeaturePreprocessing tmpPreprocessing = new FeaturePreprocessing(FeatureTransformation.NONE, FeatureTransformation.NONE, 0.1, false,
                0.95, FeatureFilter.CorrelationMethod.SPEARMAN);
        StubClusteringAlgorithm tmpAlgorithm = new StubClusteringAlgorithm(new int[] {1, 1, 3, 4, 5, 6, 7, 8, 1}, -1);
        ClusteringRun tmpAtBase = new ClusteringRun(tmpMatrix, tmpMatrix, List.of(), List.of(tmpMatrix.getColumn(1)), tmpPreprocessing,
                tmpAlgorithm, null, tmpAlgorithm.cluster(tmpMatrix, 0.1, () -> false));
        Assertions.assertEquals("1 clusters of 20 molecules - All molecules are in one cluster, use \"Finer\" for more clusters",
                ClusteringViewController.createResultStatusText(tmpAtBase));
        //at the fine end, there is no finer step: no hint
        ClusteringRun tmpAtEnd = tmpAtBase.withResult(tmpAtBase.cluster(0.9, () -> false));
        Assertions.assertEquals("1 clusters of 20 molecules", ClusteringViewController.createResultStatusText(tmpAtEnd));
        ClusteringRun tmpThree = tmpAtBase.withResult(tmpAtBase.cluster(0.3, () -> false));
        Assertions.assertEquals("3 clusters of 20 molecules", ClusteringViewController.createResultStatusText(tmpThree));
        String tmpTooltip = ClusteringTabController.createTooltipText(tmpAtBase);
        Assertions.assertTrue(tmpTooltip.contains("1 count features contain negative values and were not transformed: c1"), tmpTooltip);
        //insertion of scan rows in the order of the resolution
        List<ParameterScan.ScanEntry> tmpEntries = new ArrayList<>();
        for (double tmpValue : new double[] {0.5, 0.2, 0.9, 0.3, 0.2}) {
            ParameterScan.ScanEntry tmpEntry = ParameterScan.ScanEntry.of(tmpAtBase.cluster(tmpValue, () -> false));
            tmpEntries.add(ParameterScanViewController.getInsertionIndex(tmpEntries, tmpEntry), tmpEntry);
        }
        Assertions.assertEquals(List.of(0.2, 0.2, 0.3, 0.5, 0.9), tmpEntries.stream().map(ParameterScan.ScanEntry::resolution).toList());
    }
    //
    /**
     * Tests the logic of the profile in the histogram window without GUI: the entries of the choice with and without
     * descriptor columns (a clustering without descriptors offers only the profile, the descriptors tab no profile) and
     * the CSV tables, of which only those with rows are exported (the fragment table alone keeps its suffix).
     */
    @Test
    public void profileChoiceAndCsvTablesTest() {
        Assertions.assertEquals(List.of(-1), DescriptorHistogramViewController.createChoiceItems(new int[0], true));
        Assertions.assertEquals(List.of(-1, 2, 5), DescriptorHistogramViewController.createChoiceItems(new int[] {2, 5}, true));
        Assertions.assertEquals(List.of(2, 5), DescriptorHistogramViewController.createChoiceItems(new int[] {2, 5}, false));
        Assertions.assertTrue(DescriptorHistogramViewController.createChoiceItems(new int[0], false).isEmpty());
        //fragments only: rows 0 and 1 form the cluster
        List<List<String>> tmpKeys = List.of(List.of("A"), List.of("A", "B"), List.of("B"), List.of("C"));
        ClusterProfile.FragmentComparison tmpFragments = ClusterProfile.compareFragments(tmpKeys, new int[] {0, 1});
        List<ClusterProfile.DescriptorDifference> tmpNoDescriptors = ClusterProfile.compareDescriptors(List.of(), new int[] {0, 1});
        Assertions.assertTrue(tmpNoDescriptors.isEmpty());
        List<CsvExportRunner.Table> tmpFragmentTables = DescriptorHistogramViewController.createProfileCsvTables(tmpNoDescriptors, List.of(),
                tmpFragments);
        Assertions.assertEquals(1, tmpFragmentTables.size());
        Assertions.assertEquals("_fragments", tmpFragmentTables.getFirst().fileNameSuffix());
        Assertions.assertEquals(ClusterProfile.getFragmentTableHeader(), tmpFragmentTables.getFirst().header());
        //neither descriptors nor a fragmentation: no table
        Assertions.assertTrue(DescriptorHistogramViewController.createProfileCsvTables(tmpNoDescriptors, List.of(), null).isEmpty());
        //descriptors and fragments: both, the descriptor table first without suffix
        List<ClusterProfile.DescriptorDifference> tmpDescriptors = ClusterProfile.compareDescriptors(
                List.of(new float[] {1f, 2f, 3f, 4f}), new int[] {0, 1});
        List<CsvExportRunner.Table> tmpBoth = DescriptorHistogramViewController.createProfileCsvTables(tmpDescriptors, List.of("d"), tmpFragments);
        Assertions.assertEquals(List.of("", "_fragments"), tmpBoth.stream().map(CsvExportRunner.Table::fileNameSuffix).toList());
        Assertions.assertEquals(List.of(""), DescriptorHistogramViewController.createProfileCsvTables(tmpDescriptors, List.of("d"), null)
                .stream().map(CsvExportRunner.Table::fileNameSuffix).toList());
    }
    //
    /**
     * Logic of the selection of clusters without GUI: "Selected only" of the export dialog is possible only for a
     * clustering with some, but not all clusters selected; the tab of selected clusters holds references to the molecules
     * of the run (the same objects, no copies) of these clusters in the order of the rows.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    public void clusterSelectionTest() throws Exception {
        Assertions.assertTrue(ClusteringDataExportViewController.isSelectedClustersExportPossible(true, 5, 2));
        Assertions.assertFalse(ClusteringDataExportViewController.isSelectedClustersExportPossible(true, 5, 5));
        Assertions.assertFalse(ClusteringDataExportViewController.isSelectedClustersExportPossible(true, 5, 0));
        Assertions.assertFalse(ClusteringDataExportViewController.isSelectedClustersExportPossible(false, 0, 0));
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createRandomMatrix(9, 3, 5L);
        FeaturePreprocessing tmpPreprocessing = new FeaturePreprocessing(FeatureTransformation.NONE, FeatureTransformation.NONE, 0.1, false,
                0.95, FeatureFilter.CorrelationMethod.SPEARMAN);
        StubClusteringAlgorithm tmpAlgorithm = new StubClusteringAlgorithm(new int[] {3, 3, 3, 3, 3, 3, 3, 3, 3}, -1);
        ClusteringRun tmpRun = new ClusteringRun(tmpMatrix, tmpMatrix, List.of(), List.of(), tmpPreprocessing, tmpAlgorithm, null,
                tmpAlgorithm.cluster(tmpMatrix, 0.1, () -> false));
        ClusteringResult tmpResult = tmpRun.getResult();
        List<MoleculeDataModel> tmpTabMolecules = ClusterMoleculesTabController.createMoleculeList(tmpRun, List.of(1, 3));
        int tmpExpectedCount = 0;
        for (int i = 0; i < tmpRun.getMolecules().size(); i++) {
            int tmpNumber = ClusteringResult.toClusterNumber(tmpResult.getLabel(i));
            if (tmpNumber == 1 || tmpNumber == 3) {
                Assertions.assertSame(tmpRun.getMolecules().get(i), tmpTabMolecules.get(tmpExpectedCount));
                tmpExpectedCount++;
            }
        }
        Assertions.assertEquals(tmpExpectedCount, tmpTabMolecules.size());
        Assertions.assertTrue(tmpExpectedCount > 0 && tmpExpectedCount < tmpRun.getMolecules().size());
    }
    //
    /**
     * The waiting for the export threads when MORTAR is closed: it returns at once without (alive) threads, waits until a
     * cancelled export has deleted its temporary file, and never waits longer than the given time for a thread that
     * does not end.
     *
     * @param aTempDir temporary folder
     * @throws Exception if the test thread fails
     */
    @Test
    public void joinExportThreadsTest(@TempDir Path aTempDir) throws Exception {
        Thread tmpEndedThread = new Thread(() -> { });
        tmpEndedThread.start();
        tmpEndedThread.join();
        long tmpStart = System.nanoTime();
        Assertions.assertTrue(ClusteringViewController.joinThreads(List.of(), 10_000L));
        Assertions.assertTrue(ClusteringViewController.joinThreads(Arrays.asList(null, tmpEndedThread, null), 10_000L));
        Assertions.assertTrue(TimeUnit.NANOSECONDS.toMillis(System.nanoTime() - tmpStart) < 1_000L);
        //an export that is cancelled while it writes rows deletes its temporary file before its thread ends
        AtomicBoolean tmpIsCancelled = new AtomicBoolean(false);
        CountDownLatch tmpWritingLatch = new CountDownLatch(1);
        Iterable<List<Object>> tmpEndlessRows = () -> new Iterator<>() {
            @Override
            public boolean hasNext() {
                return true;
            }
            //
            @Override
            public List<Object> next() {
                tmpWritingLatch.countDown();
                return List.of(1, 2);
            }
        };
        AtomicReference<Throwable> tmpExportException = new AtomicReference<>();
        Thread tmpExportThread = new Thread(() -> {
            try {
                new CsvTableWriter(',').writeTemporaryFile(aTempDir.resolve("table.csv"), List.of("a", "b"), tmpEndlessRows, tmpIsCancelled::get);
            } catch (Throwable aThrowable) {
                tmpExportException.set(aThrowable);
            }
        });
        tmpExportThread.start();
        Assertions.assertTrue(tmpWritingLatch.await(10L, TimeUnit.SECONDS));
        tmpIsCancelled.set(true);
        Assertions.assertTrue(ClusteringViewController.joinThreads(List.of(tmpExportThread), 10_000L));
        Assertions.assertInstanceOf(CancellationException.class, tmpExportException.get());
        try (Stream<Path> tmpFiles = Files.list(aTempDir)) {
            Assertions.assertEquals(List.of(), tmpFiles.toList(), "a temporary file was left behind");
        }
        //a thread that does not end: the waiting ends after the given time
        CountDownLatch tmpEndLatch = new CountDownLatch(1);
        Thread tmpBlockedThread = new Thread(() -> {
            try {
                tmpEndLatch.await();
            } catch (InterruptedException anException) {
                Thread.currentThread().interrupt();
            }
        });
        tmpBlockedThread.start();
        try {
            tmpStart = System.nanoTime();
            Assertions.assertFalse(ClusteringViewController.joinThreads(List.of(tmpBlockedThread, tmpEndedThread), 200L));
            long tmpWaitedMillis = TimeUnit.NANOSECONDS.toMillis(System.nanoTime() - tmpStart);
            Assertions.assertTrue(tmpWaitedMillis >= 150L && tmpWaitedMillis < 5_000L, String.valueOf(tmpWaitedMillis));
            Assertions.assertFalse(ClusteringViewController.joinThreads(List.of(tmpBlockedThread), 0L));
        } finally {
            tmpEndLatch.countDown();
            tmpBlockedThread.join(10_000L);
        }
        Assertions.assertFalse(tmpBlockedThread.isAlive());
    }
}
