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

import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aCosineClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aEuclidClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.Arrays;
import java.util.Locale;
import java.util.Set;

/**
 * Tests of {@link TrainTestSplitter}: the parsing of the ratio, the rules of the split, the counts without split, the
 * selection closest to the centre for both kernels, the determinism of the random selection, the restriction to selected
 * clusters and the seed of a run.
 *
 * @author Manuel Schauer
 */
class TrainTestSplitterTest {
    /**
     * Labels of the run of the rules: cluster 0 with row 0; cluster 1 with rows 1 to 5; cluster 2 with rows 6 and 7; row
     * 8 not clusterable.
     */
    private static final int[] RULE_LABELS = {0, 1, 1, 1, 1, 1, 2, 2, -1};
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    TrainTestSplitterTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Creates the run of {@link #RULE_LABELS} with random features and the given algorithm; numbered by size, cluster 1
     * (rows 1 to 5) becomes index 0, cluster 2 (rows 6, 7) index 1 and cluster 0 (row 0) index 2.
     *
     * @param anAlgorithm algorithm
     * @return run
     */
    private static ClusterSimilarity createRuleSimilarity(IClusteringAlgorithm anAlgorithm) {
        return new ClusterSimilarity(ClusteringTestUtil.createRun(anAlgorithm, ClusteringTestUtil.createRandomMatrix(9, 4, 3L),
                TrainTestSplitterTest.RULE_LABELS, 3, new int[] {0, 1, 6}));
    }
    //
    /**
     * Parsing of the ratio: "training:test", percent and fraction, with decimal comma and percent sign; invalid texts.
     */
    @Test
    void parseTrainingFractionTest() {
        Assertions.assertEquals(0.8, TrainTestSplitter.parseTrainingFraction(TrainTestSplitter.RATIO_DEFAULT), 1.0e-9);
        Assertions.assertEquals(0.4, TrainTestSplitter.parseTrainingFraction("40:60"), 1.0e-9);
        Assertions.assertEquals(0.5, TrainTestSplitter.parseTrainingFraction(" 1 : 1 "), 1.0e-9);
        Assertions.assertEquals(0.75, TrainTestSplitter.parseTrainingFraction("3/1"), 1.0e-9);
        Assertions.assertEquals(0.8, TrainTestSplitter.parseTrainingFraction("80"), 1.0e-9);
        Assertions.assertEquals(0.8, TrainTestSplitter.parseTrainingFraction("80%"), 1.0e-9);
        Assertions.assertEquals(0.7, TrainTestSplitter.parseTrainingFraction("0.7"), 1.0e-9);
        Assertions.assertEquals(0.7, TrainTestSplitter.parseTrainingFraction("0,7"), 1.0e-9);
        for (String tmpInvalid : new String[] {"", " ", "abc", "0:0", "100", "0", "100:0", "1:2:3", "-10:20", "80:", null}) {
            Assertions.assertThrows(IllegalArgumentException.class, () -> TrainTestSplitter.parseTrainingFraction(tmpInvalid), tmpInvalid);
        }
    }
    //
    /**
     * The rules: a single-molecule cluster and the not clusterable molecule go into the training set, every larger
     * cluster gets round(n * fraction) training molecules but at least one in each set; the counts without split agree.
     */
    @Test
    void splitRulesTest() {
        ClusterSimilarity tmpSimilarity = TrainTestSplitterTest.createRuleSimilarity(new Art2aCosineClustering());
        TrainTestSplitter.TrainTestSplit tmpSplit = TrainTestSplitter.split(tmpSimilarity, 0.4, TrainTestSplitter.SelectionMode.RANDOM, 1L, null);
        Assertions.assertTrue(tmpSplit.isTraining(0));
        Assertions.assertTrue(tmpSplit.isTraining(8));
        Assertions.assertEquals(2, TrainTestSplitterTest.countTraining(tmpSplit, 1));
        Assertions.assertEquals(1, TrainTestSplitterTest.countTraining(tmpSplit, 2));
        Assertions.assertEquals(5, tmpSplit.trainingIndices().length);
        Assertions.assertEquals(4, tmpSplit.testIndices().length);
        Assertions.assertEquals(5.0 / 9.0, tmpSplit.getActualTrainingFraction(), 1.0e-9);
        Assertions.assertArrayEquals(new int[] {5, 4}, TrainTestSplitter.countSets(tmpSimilarity.getRun().getResult(), 0.4, null));
        //a high fraction still leaves one test molecule per cluster, a low one still one training molecule
        TrainTestSplitter.TrainTestSplit tmpHighSplit = TrainTestSplitter.split(tmpSimilarity, 0.95, TrainTestSplitter.SelectionMode.RANDOM, 1L, null);
        Assertions.assertEquals(4, TrainTestSplitterTest.countTraining(tmpHighSplit, 1));
        Assertions.assertEquals(1, TrainTestSplitterTest.countTraining(tmpHighSplit, 2));
        TrainTestSplitter.TrainTestSplit tmpLowSplit = TrainTestSplitter.split(tmpSimilarity, 0.05, TrainTestSplitter.SelectionMode.RANDOM, 1L, null);
        Assertions.assertEquals(1, TrainTestSplitterTest.countTraining(tmpLowSplit, 1));
        Assertions.assertEquals(TrainTestSplitterTest.RULE_LABELS.length, tmpLowSplit.trainingIndices().length + tmpLowSplit.testIndices().length);
        Assertions.assertEquals(1, TrainTestSplitter.getNumberOfTrainingMolecules(1, 0.1));
        Assertions.assertEquals(1, TrainTestSplitter.getNumberOfTrainingMolecules(2, 0.9));
        Assertions.assertEquals(8, TrainTestSplitter.getNumberOfTrainingMolecules(10, 0.8));
        Assertions.assertEquals(9, TrainTestSplitter.getNumberOfTrainingMolecules(10, 0.99));
        Assertions.assertThrows(IllegalArgumentException.class, () -> TrainTestSplitter.split(tmpSimilarity, 1.0,
                TrainTestSplitter.SelectionMode.RANDOM, 1L, null));
        Assertions.assertThrows(IllegalArgumentException.class, () -> TrainTestSplitter.getNumberOfTrainingMolecules(0, 0.5));
    }
    //
    /**
     * Restriction to selected clusters: only their molecules are in a set, the not clusterable one in neither.
     */
    @Test
    void restrictionTest() {
        ClusterSimilarity tmpSimilarity = TrainTestSplitterTest.createRuleSimilarity(new Art2aCosineClustering());
        //index 1 is the cluster of rows 6 and 7
        TrainTestSplitter.TrainTestSplit tmpSplit = TrainTestSplitter.split(tmpSimilarity, 0.8,
                TrainTestSplitter.SelectionMode.CLOSEST_TO_CLUSTER_CENTER, 1L, Set.of(1));
        Assertions.assertArrayEquals(new int[] {6}, tmpSplit.trainingIndices());
        Assertions.assertArrayEquals(new int[] {7}, tmpSplit.testIndices());
        Assertions.assertFalse(tmpSplit.isTraining(8) || tmpSplit.isTest(8));
        Assertions.assertArrayEquals(new int[] {1, 1}, TrainTestSplitter.countSets(tmpSimilarity.getRun().getResult(), 0.8, Set.of(1)));
    }
    //
    /**
     * Closest to the cluster centre, for both kernels on the known run of {@link ClusterSimilarityTest}: the
     * representative and the most typical members go into the training set, in every cluster no test molecule is more
     * similar to the representative than a training molecule.
     */
    @Test
    void closestToClusterCenterTest() {
        for (IClusteringAlgorithm tmpAlgorithm : new IClusteringAlgorithm[] {new Art2aCosineClustering(), new Art2aEuclidClustering()}) {
            ClusterSimilarity tmpSimilarity = new ClusterSimilarity(ClusterSimilarityTest.createKnownRun(tmpAlgorithm));
            //cluster 0: rows 0, 1, 2, 5 in the order of typicality 1, 2, 5, 0; 0.5 gives two training molecules
            TrainTestSplitter.TrainTestSplit tmpSplit = TrainTestSplitter.split(tmpSimilarity, 0.5,
                    TrainTestSplitter.SelectionMode.CLOSEST_TO_CLUSTER_CENTER, 1L, null);
            Assertions.assertArrayEquals(new int[] {1, 2, 3, 4}, tmpSplit.trainingIndices(), tmpAlgorithm.getName());
            Assertions.assertArrayEquals(new int[] {0, 5}, tmpSplit.testIndices(), tmpAlgorithm.getName());
            ClusteringResult tmpResult = tmpSimilarity.getRun().getResult();
            for (int tmpTraining : tmpSplit.trainingIndices()) {
                for (int tmpTest : tmpSplit.testIndices()) {
                    if (tmpResult.getLabel(tmpTraining) == tmpResult.getLabel(tmpTest)) {
                        Assertions.assertTrue(tmpSimilarity.getSimilarityToRepresentative(tmpTraining)
                                >= tmpSimilarity.getSimilarityToRepresentative(tmpTest));
                    }
                }
            }
        }
    }
    //
    /**
     * The random selection is reproducible with the same seed, differs with another seed, and the seed of a run is the
     * seed setting of its ART-2A algorithm or the default for another algorithm.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void randomDeterminismAndSeedTest() throws Exception {
        Art2aCosineClustering tmpAlgorithm = new Art2aCosineClustering();
        tmpAlgorithm.randomSeedProperty().set(7);
        ClusteringRun tmpRun = DiverseSubsetSelectorTest.createClusteredRun(tmpAlgorithm, 0.1);
        Assertions.assertEquals(7L, TrainTestSplitter.getRandomSeed(tmpRun));
        Assertions.assertEquals(TrainTestSplitter.RANDOM_SEED_DEFAULT, TrainTestSplitter.getRandomSeed(
                ClusterSimilarityTest.createKnownRun(new StubClusteringAlgorithm(new int[] {2}, -1))));
        ClusterSimilarity tmpSimilarity = new ClusterSimilarity(tmpRun);
        TrainTestSplitter.TrainTestSplit tmpFirst = TrainTestSplitter.split(tmpSimilarity, 0.8, TrainTestSplitter.SelectionMode.RANDOM, 7L, null);
        TrainTestSplitter.TrainTestSplit tmpSecond = TrainTestSplitter.split(new ClusterSimilarity(tmpRun), 0.8,
                TrainTestSplitter.SelectionMode.RANDOM, 7L, null);
        Assertions.assertArrayEquals(tmpFirst.trainingIndices(), tmpSecond.trainingIndices());
        Assertions.assertArrayEquals(tmpFirst.testIndices(), tmpSecond.testIndices());
        TrainTestSplitter.TrainTestSplit tmpOther = TrainTestSplitter.split(tmpSimilarity, 0.8, TrainTestSplitter.SelectionMode.RANDOM, 8L, null);
        Assertions.assertFalse(Arrays.equals(tmpFirst.testIndices(), tmpOther.testIndices()));
        //the sizes do not depend on the mode or the seed
        Assertions.assertEquals(tmpFirst.testIndices().length, tmpOther.testIndices().length);
        Assertions.assertEquals(tmpFirst.testIndices().length, TrainTestSplitter.split(tmpSimilarity, 0.8,
                TrainTestSplitter.SelectionMode.CLOSEST_TO_CLUSTER_CENTER, 7L, null).testIndices().length);
    }
    //
    /**
     * Returns the number of training molecules with the given label in {@link #RULE_LABELS}.
     *
     * @param aSplit split
     * @param aLabel label of {@link #RULE_LABELS}
     * @return number of training molecules
     */
    private static int countTraining(TrainTestSplitter.TrainTestSplit aSplit, int aLabel) {
        int tmpCount = 0;
        for (int tmpIndex : aSplit.trainingIndices()) {
            if (TrainTestSplitterTest.RULE_LABELS[tmpIndex] == aLabel) {
                tmpCount++;
            }
        }
        return tmpCount;
    }
}
