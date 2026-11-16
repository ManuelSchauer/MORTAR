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

import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.clustering.ClusteringTestUtil;
import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aCosineClustering;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorPriorityTable;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureFilter;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeaturePreprocessing;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureTransformation;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.io.File;
import java.util.List;
import java.util.Locale;

/**
 * Tests of the parts of the clustering controllers that do not need the JavaFX toolkit: the file names of a CSV export
 * with several files, the hints and status text of a result, and the tooltip of a clustering tab.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringControllerLogicTest {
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
                0.95, FeatureFilter.CorrelationMethod.SPEARMAN, DescriptorPriorityTable.empty());
        Art2aCosineClustering tmpAlgorithm = new Art2aCosineClustering();
        ClusteringResult tmpResult = tmpAlgorithm.cluster(tmpMatrix, 0.1, () -> false);
        ClusteringRun tmpRun = new ClusteringRun(tmpMatrix, tmpMatrix, List.of(), tmpPreprocessing, tmpAlgorithm, null, tmpResult);
        String tmpTooltip = ClusteringTabController.createTooltipText(tmpRun);
        Assertions.assertTrue(tmpTooltip.startsWith("ART-2A (cosine): 40 molecules in " + tmpResult.getNumberOfClusters() + " clusters"), tmpTooltip);
        Assertions.assertTrue(tmpTooltip.contains("Features: 4 columns used, 0 removed by the feature filter"), tmpTooltip);
        Assertions.assertFalse(tmpTooltip.contains("0.1"), tmpTooltip);
        Assertions.assertFalse(tmpTooltip.contains("fragment fingerprint"), tmpTooltip);
    }
}
