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

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Locale;
import java.util.Set;

/**
 * Tests of the parts of the controllers of the diverse subset and the training/test split that do not need the JavaFX
 * toolkit: the input of the number of molecules per cluster and of the ratio, the number of molecules shown in the
 * dialog of the subset, the format of the training fraction, the cluster indices of the selected clusters and the text
 * of the folder field of the export dialogs.
 *
 * @author Manuel Schauer
 */
public class ClusteringSubsetExportControllerLogicTest {
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    public ClusteringSubsetExportControllerLogicTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * The number of molecules per cluster must be a whole number of at least 1.
     */
    @Test
    public void numberPerClusterInputTest() {
        Assertions.assertEquals(1, DiverseSubsetExportViewController.parseNumberPerCluster("1"));
        Assertions.assertEquals(12, DiverseSubsetExportViewController.parseNumberPerCluster(" 12 "));
        for (String tmpInvalid : new String[] {null, "", " ", "0", "-3", "2.5", "abc", "99999999999"}) {
            Assertions.assertNull(DiverseSubsetExportViewController.parseNumberPerCluster(tmpInvalid), tmpInvalid);
        }
    }
    //
    /**
     * The number of molecules of the subset shown in the dialog: at most the number per cluster from every used
     * cluster, plus the not clusterable molecules only for all clusters.
     */
    @Test
    public void subsetCountTest() {
        //cluster sizes 3 (rows 0, 2, 5) and 2 (rows 1, 4); row 3 not clusterable
        ClusteringResult tmpResult = ClusteringResult.create(new int[] {1, 0, 1, -1, 0, 1}, 2, new int[] {4, 2}, 0.1, "Test", 3, true, false, false);
        Assertions.assertEquals(2, DiverseSubsetExportViewController.countSubset(tmpResult, 1, null, false));
        Assertions.assertEquals(3, DiverseSubsetExportViewController.countSubset(tmpResult, 1, null, true));
        Assertions.assertEquals(4, DiverseSubsetExportViewController.countSubset(tmpResult, 2, Set.of(), false));
        Assertions.assertEquals(6, DiverseSubsetExportViewController.countSubset(tmpResult, 100, null, true));
        Assertions.assertEquals(3, DiverseSubsetExportViewController.countSubset(tmpResult, 100, Set.of(0), true));
        Assertions.assertEquals(Set.of(0, 2), AbstractClusteringExportViewController.toClusterIndices(List.of(1, 3)));
    }
    //
    /**
     * The ratio of the split: readable forms give the fraction, others null; the fraction is shown with three decimals.
     */
    @Test
    public void ratioInputTest() {
        Assertions.assertEquals(0.8, TrainTestSplitExportViewController.parseTrainingFraction("80:20"), 1.0e-9);
        Assertions.assertEquals(0.8, TrainTestSplitExportViewController.parseTrainingFraction("80"), 1.0e-9);
        Assertions.assertEquals(0.8, TrainTestSplitExportViewController.parseTrainingFraction("0.8"), 1.0e-9);
        Assertions.assertNull(TrainTestSplitExportViewController.parseTrainingFraction("80:20:0"));
        Assertions.assertNull(TrainTestSplitExportViewController.parseTrainingFraction("100:0"));
        Assertions.assertNull(TrainTestSplitExportViewController.parseTrainingFraction(null));
        Assertions.assertEquals("0.796", TrainTestSplitExportViewController.formatFraction(0.7962962));
        Locale tmpLocale = Locale.getDefault();
        try {
            Locale.setDefault(Locale.GERMANY);
            Assertions.assertEquals("0.500", TrainTestSplitExportViewController.formatFraction(0.5));
        } finally {
            Locale.setDefault(tmpLocale);
        }
    }
    //
    /**
     * The text of the folder field of the export dialogs: an existing folder (with white space around it) is a folder;
     * null, a blank text, a missing folder, a file and a text that is no valid path (here with a NUL character, which
     * every platform rejects, like ? * " &lt; &gt; | on Windows) are none, without an exception.
     *
     * @param aTemporaryFolder temporary folder of the test
     * @throws IOException if the test file cannot be created
     */
    @Test
    public void folderTextTest(@TempDir Path aTemporaryFolder) throws IOException {
        Path tmpFile = Files.createFile(aTemporaryFolder.resolve("file.csv"));
        Assertions.assertEquals(aTemporaryFolder, AbstractClusteringExportViewController.toFolderPath(" " + aTemporaryFolder + " "));
        Assertions.assertTrue(AbstractClusteringExportViewController.isExistingFolder(" " + aTemporaryFolder + " "));
        Assertions.assertFalse(AbstractClusteringExportViewController.isExistingFolder(aTemporaryFolder.resolve("missing").toString()));
        Assertions.assertFalse(AbstractClusteringExportViewController.isExistingFolder(tmpFile.toString()));
        for (String tmpInvalid : new String[] {null, "", "  ", aTemporaryFolder + "\u0000x", "a\u0000"}) {
            Assertions.assertNull(AbstractClusteringExportViewController.toFolderPath(tmpInvalid), String.valueOf(tmpInvalid));
            Assertions.assertFalse(AbstractClusteringExportViewController.isExistingFolder(tmpInvalid), String.valueOf(tmpInvalid));
        }
    }
}
