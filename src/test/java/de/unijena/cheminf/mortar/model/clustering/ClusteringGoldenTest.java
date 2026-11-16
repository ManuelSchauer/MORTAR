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

package de.unijena.cheminf.mortar.model.clustering;

import de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.clustering.algorithm.StepDirection;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureKind;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FragmentFingerprintTypeOption;
import de.unijena.cheminf.mortar.model.clustering.feature.RemovedFeature;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.fragmentation.FragmentationService;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HexFormat;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.TreeMap;
import java.util.stream.Collectors;

/**
 * Golden test of the clustering model: fails if a result of the clustering of a small data set changes.
 * <p>
 * The {@value #NUMBER_OF_MOLECULES} molecules of the resource {@value #MOLECULES_RESOURCE_NAME} (the first molecules of
 * the tutorial data set as SMILES) are fragmented with the default fragmenter of MORTAR (Ertl) and clustered through
 * {@link ClusteringService#createClusteringTask(List, String, boolean)} with the default settings and both ART-2A
 * kernels, for three feature sets (see {@link FeatureSet}). For every case, the expected values store the number of
 * raw and prepared columns, a hash of the prepared matrix (column names and raw float bits), the number of removed
 * columns per reason, the results at the resolutions {@link #RESOLUTIONS} (number of clusters, epochs, flags, labels,
 * representatives) and the sequence of "Finer" steps from the base resolution. All calculations are sequential.
 * <p>
 * To regenerate the expected values after an intended change, run
 * {@code MORTAR_REGENERATE_CLUSTERING_GOLDEN_VALUES=true bash gradlew test --tests '*ClusteringGoldenTest' --rerun-tasks}
 * from the project root: the test then writes {@value #EXPECTED_VALUES_SOURCE_PATH} and fails on purpose. Review the
 * changes with git and run the test again without the variable.
 *
 * @author Manuel Schauer
 */
class ClusteringGoldenTest {
    /**
     * Feature sets of the golden runs.
     */
    enum FeatureSet {
        /**
         * Default descriptor preset only, no fragmentation.
         */
        DESCRIPTORS,
        /**
         * Fragment count fingerprint (default) and the default descriptor preset.
         */
        FRAGMENT_COUNTS_AND_DESCRIPTORS,
        /**
         * Fragment bit fingerprint and the default descriptor preset, with the correlation filter.
         */
        FRAGMENT_BITS_AND_DESCRIPTORS_WITH_CORRELATION_FILTER;
    }
    //
    /**
     * Name of the resource with the molecules, relative to this class.
     */
    private static final String MOLECULES_RESOURCE_NAME = "ClusteringGoldenTestMolecules.smi";
    /**
     * Number of molecules of the resource.
     */
    private static final int NUMBER_OF_MOLECULES = 60;
    /**
     * Name of the resource with the expected values, relative to this class.
     */
    private static final String EXPECTED_VALUES_RESOURCE_NAME = "ClusteringGoldenTest.txt";
    /**
     * Path of the source of the resource with the expected values, relative to the project root.
     */
    private static final String EXPECTED_VALUES_SOURCE_PATH = "src/test/resources/de/unijena/cheminf/mortar/model/clustering/ClusteringGoldenTest.txt";
    /**
     * Environment variable that makes the test regenerate the expected values if it is "true".
     */
    private static final String REGENERATION_VARIABLE = "MORTAR_REGENERATE_CLUSTERING_GOLDEN_VALUES";
    /**
     * Resolutions at which every case is clustered.
     */
    private static final double[] RESOLUTIONS = new double[] {0.1, 0.3, 0.5, 0.7, 0.9};
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    ClusteringGoldenTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Clusters the molecules for every feature set and algorithm and compares the results with the expected values.
     *
     * @param aTempDirectory temporary settings directory, provided by JUnit
     * @throws Exception if a step fails
     */
    @Test
    void testClusteringResultsAreUnchanged(@TempDir Path aTempDirectory) throws Exception {
        List<MoleculeDataModel> tmpMolecules = ClusteringGoldenTest.loadMolecules();
        Assertions.assertEquals(ClusteringGoldenTest.NUMBER_OF_MOLECULES, tmpMolecules.size());
        FragmentationService tmpFragmentationService = new FragmentationService();
        tmpFragmentationService.startSingleFragmentation(tmpMolecules, 1, false);
        String tmpFragmentationName = tmpFragmentationService.getCurrentFragmentationName();
        ClusteringService tmpService = new ClusteringService(aTempDirectory.toString());
        List<String> tmpLines = new ArrayList<>();
        tmpLines.add("# Expected values of ClusteringGoldenTest, see its class description. Generated, do not edit by hand.");
        for (FeatureSet tmpFeatureSet : FeatureSet.values()) {
            tmpService.restoreDefaultSettings();
            String tmpName = tmpFeatureSet == FeatureSet.DESCRIPTORS ? null : tmpFragmentationName;
            if (tmpFeatureSet == FeatureSet.FRAGMENT_BITS_AND_DESCRIPTORS_WITH_CORRELATION_FILTER) {
                tmpService.fragmentFingerprintTypeProperty().set(FragmentFingerprintTypeOption.BIT);
                tmpService.correlationFilterProperty().set(true);
            }
            for (IClusteringAlgorithm tmpAlgorithm : tmpService.getAvailableAlgorithms()) {
                tmpService.setSelectedAlgorithm(tmpAlgorithm.getName());
                ClusteringRun tmpRun = tmpService.createClusteringTask(tmpMolecules, tmpName, false).call();
                tmpLines.add("case=" + tmpFeatureSet + ";" + tmpAlgorithm.getName());
                tmpLines.addAll(ClusteringGoldenTest.getRunLines(tmpRun));
            }
        }
        List<String> tmpExpected = ClusteringGoldenTest.readExpectedValues();
        if ("true".equals(System.getenv(ClusteringGoldenTest.REGENERATION_VARIABLE))) {
            Files.write(Paths.get(ClusteringGoldenTest.EXPECTED_VALUES_SOURCE_PATH), tmpLines, StandardCharsets.UTF_8);
            Assertions.fail("Expected values regenerated in " + ClusteringGoldenTest.EXPECTED_VALUES_SOURCE_PATH + "; review them and run the test again.");
        }
        Assertions.assertNotNull(tmpExpected, "Expected values not found; regenerate them, see the class description.");
        Assertions.assertEquals(tmpExpected.size(), tmpLines.size(), "Number of lines");
        for (int i = 0; i < tmpLines.size(); i++) {
            Assertions.assertEquals(tmpExpected.get(i), tmpLines.get(i), "Line " + (i + 1));
        }
    }
    //
    /**
     * Returns the lines of a run: columns, hash of the prepared matrix, removed columns, the results at the
     * resolutions and the "Finer" steps from the base resolution.
     *
     * @param aRun clustering run at the base resolution
     * @return lines
     * @throws Exception if a clustering fails
     */
    private static List<String> getRunLines(ClusteringRun aRun) throws Exception {
        List<String> tmpLines = new ArrayList<>();
        FeatureMatrix tmpPrepared = aRun.getPreparedMatrix();
        tmpLines.add("columns=raw " + aRun.getRawMatrix().getColumnCount() + ", raw fragments "
                + aRun.getRawMatrix().getColumnIndices(FeatureKind.FRAGMENT).length + ", prepared " + tmpPrepared.getColumnCount());
        tmpLines.add("preparedMatrix=" + ClusteringGoldenTest.getHash(tmpPrepared));
        Map<RemovedFeature.RemovalReason, Long> tmpRemoved = new TreeMap<>(aRun.getRemovedFeatures().stream()
                .collect(Collectors.groupingBy(RemovedFeature::reason, Collectors.counting())));
        tmpLines.add("removed=" + tmpRemoved);
        for (double tmpResolution : ClusteringGoldenTest.RESOLUTIONS) {
            ClusteringResult tmpResult = tmpResolution == aRun.getResult().getResolution() ? aRun.getResult()
                    : aRun.cluster(tmpResolution, () -> false);
            tmpLines.add("result=" + ClusteringGoldenTest.format(tmpResult));
        }
        StringBuilder tmpSteps = new StringBuilder("finerSteps=" + aRun.getResult().getResolution() + ":" + aRun.getResult().getNumberOfClusters());
        ClusteringRun tmpRun = aRun;
        while (true) {
            ResolutionStepResult tmpStep = tmpRun.step(StepDirection.FINER, () -> false);
            tmpSteps.append(" -> ").append(tmpStep.status());
            if (!tmpStep.isChanged()) {
                break;
            }
            tmpSteps.append(' ').append(tmpStep.result().getResolution()).append(':').append(tmpStep.result().getNumberOfClusters())
                    .append(" (").append(tmpStep.evaluatedResults().size()).append(')');
            tmpRun = tmpRun.withResult(tmpStep.result());
        }
        tmpLines.add(tmpSteps.toString());
        return tmpLines;
    }
    //
    /**
     * Formats a result.
     *
     * @param aResult result
     * @return formatted result
     */
    private static String format(ClusteringResult aResult) {
        return "resolution " + aResult.getResolution() + ", clusters " + aResult.getNumberOfClusters() + ", epochs " + aResult.getNumberOfEpochs()
                + ", converged " + aResult.isConverged() + ", cancelled " + aResult.isCancelled() + ", limit " + aResult.isClusterLimitReached()
                + ", unclustered " + aResult.getNumberOfUnclusteredRows() + ", labels " + Arrays.toString(aResult.getLabels())
                + ", representatives " + Arrays.toString(aResult.getRepresentativeRows());
    }
    //
    /**
     * Returns the SHA-256 hash of the column names and the raw float bits of the values of the given matrix.
     *
     * @param aMatrix matrix
     * @return hexadecimal hash
     * @throws Exception if the hash algorithm is not available
     */
    private static String getHash(FeatureMatrix aMatrix) throws Exception {
        MessageDigest tmpDigest = MessageDigest.getInstance("SHA-256");
        for (int j = 0; j < aMatrix.getColumnCount(); j++) {
            tmpDigest.update((aMatrix.getColumn(j).name() + "\t").getBytes(StandardCharsets.UTF_8));
        }
        for (int i = 0; i < aMatrix.getRowCount(); i++) {
            for (int j = 0; j < aMatrix.getColumnCount(); j++) {
                int tmpBits = Float.floatToRawIntBits(aMatrix.getValue(i, j));
                tmpDigest.update(new byte[] {(byte) (tmpBits >>> 24), (byte) (tmpBits >>> 16), (byte) (tmpBits >>> 8), (byte) tmpBits});
            }
        }
        return HexFormat.of().formatHex(tmpDigest.digest());
    }
    //
    /**
     * Loads the molecules of the resource.
     *
     * @return molecules
     * @throws IOException if the resource cannot be read
     */
    private static List<MoleculeDataModel> loadMolecules() throws IOException {
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>();
        for (String tmpLine : ClusteringGoldenTest.readResource(ClusteringGoldenTest.MOLECULES_RESOURCE_NAME)) {
            if (tmpLine.isBlank() || tmpLine.startsWith("#")) {
                continue;
            }
            String[] tmpParts = tmpLine.split("\t");
            tmpMolecules.add(new MoleculeDataModel(tmpParts[0], tmpParts[1], new HashMap<>()));
        }
        return tmpMolecules;
    }
    //
    /**
     * Reads the expected values, including the comment line at the start.
     *
     * @return expected lines, null if the resource does not exist
     * @throws IOException if the resource cannot be read
     */
    private static List<String> readExpectedValues() throws IOException {
        return ClusteringGoldenTest.readResource(ClusteringGoldenTest.EXPECTED_VALUES_RESOURCE_NAME);
    }
    //
    /**
     * Reads the lines of a resource next to this class.
     *
     * @param aName resource name
     * @return lines, null if the resource does not exist
     * @throws IOException if the resource cannot be read
     */
    private static List<String> readResource(String aName) throws IOException {
        try (InputStream tmpStream = ClusteringGoldenTest.class.getResourceAsStream(aName)) {
            if (tmpStream == null) {
                return null;
            }
            try (BufferedReader tmpReader = new BufferedReader(new InputStreamReader(tmpStream, StandardCharsets.UTF_8))) {
                return tmpReader.lines().toList();
            }
        }
    }
}
