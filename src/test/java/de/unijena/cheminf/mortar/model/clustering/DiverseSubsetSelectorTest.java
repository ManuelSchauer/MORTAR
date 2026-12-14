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
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Set;

/**
 * Tests of {@link DiverseSubsetSelector}: the selection rules on the run with known vectors of
 * {@link ClusterSimilarityTest} and on real clusterings of both ART-2A kernels, and the restriction to selected
 * clusters.
 *
 * @author Manuel Schauer
 */
class DiverseSubsetSelectorTest {
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    DiverseSubsetSelectorTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Creates a run of a random matrix clustered by the given ART-2A algorithm.
     *
     * @param anAlgorithm algorithm
     * @param aVigilance vigilance
     * @return run
     * @throws Exception if the clustering fails
     */
    static ClusteringRun createClusteredRun(IClusteringAlgorithm anAlgorithm, double aVigilance) throws Exception {
        FeatureMatrix tmpMatrix = ClusteringTestUtil.createRandomMatrix(60, 6, 7L);
        ClusteringResult tmpResult = anAlgorithm.cluster(tmpMatrix, aVigilance, () -> false);
        return ClusteringTestUtil.createRun(anAlgorithm, tmpMatrix, tmpResult.getLabels(), tmpResult.getNumberOfClusters(),
                tmpResult.getRepresentativeRows());
    }
    //
    /**
     * Selection within one cluster of the known run: typical takes the members in the order of typicality, diverse the
     * representative and then MaxMin (row 0 is the least similar member; then rows 2 and 5 tie and the more typical one
     * comes first); for both kernels.
     */
    @Test
    void selectFromClusterTest() {
        for (IClusteringAlgorithm tmpAlgorithm : new IClusteringAlgorithm[] {new Art2aCosineClustering(), new Art2aEuclidClustering()}) {
            ClusterSimilarity tmpSimilarity = new ClusterSimilarity(ClusterSimilarityTest.createKnownRun(tmpAlgorithm));
            Assertions.assertEquals(List.of(1, 2, 5), DiverseSubsetSelectorTest.getRows(DiverseSubsetSelector.selectFromCluster(tmpSimilarity, 0, 3,
                    DiverseSubsetSelector.SelectionMode.TYPICAL)));
            List<DiverseSubsetSelector.SelectedMolecule> tmpDiverse = DiverseSubsetSelector.selectFromCluster(tmpSimilarity, 0, 3,
                    DiverseSubsetSelector.SelectionMode.DIVERSE);
            Assertions.assertEquals(List.of(1, 0, 2), DiverseSubsetSelectorTest.getRows(tmpDiverse));
            Assertions.assertEquals(List.of(1, 2, 3), tmpDiverse.stream().map(DiverseSubsetSelector.SelectedMolecule::rankInCluster).toList());
            Assertions.assertEquals(1.0, tmpDiverse.getFirst().similarityToRepresentative());
            Assertions.assertEquals(tmpSimilarity.getSimilarityBetweenRows(0, 1), tmpDiverse.get(1).similarityToRepresentative());
            //a smaller cluster contributes all its members
            Assertions.assertEquals(4, DiverseSubsetSelector.selectFromCluster(tmpSimilarity, 0, 1000,
                    DiverseSubsetSelector.SelectionMode.DIVERSE).size());
            Assertions.assertThrows(IllegalArgumentException.class, () -> DiverseSubsetSelector.selectFromCluster(tmpSimilarity, 2, 1,
                    DiverseSubsetSelector.SelectionMode.TYPICAL));
            Assertions.assertThrows(IllegalArgumentException.class, () -> DiverseSubsetSelector.selectFromCluster(tmpSimilarity, 0, 0,
                    DiverseSubsetSelector.SelectionMode.TYPICAL));
        }
    }
    //
    /**
     * Selection from all clusters of the known run: cluster by cluster, the not clusterable molecule last if included,
     * and the restriction to selected clusters, which leaves out the not clusterable molecule.
     */
    @Test
    void selectAndRestrictionTest() {
        ClusterSimilarity tmpSimilarity = new ClusterSimilarity(ClusterSimilarityTest.createKnownRun(new Art2aCosineClustering()));
        List<DiverseSubsetSelector.SelectedMolecule> tmpAll = DiverseSubsetSelector.select(tmpSimilarity, 2, true,
                DiverseSubsetSelector.SelectionMode.DIVERSE, null);
        Assertions.assertEquals(List.of(1, 0, 3, 4), DiverseSubsetSelectorTest.getRows(tmpAll));
        Assertions.assertEquals(List.of(0, 0, 1, -1), tmpAll.stream().map(DiverseSubsetSelector.SelectedMolecule::clusterIndex).toList());
        Assertions.assertEquals(0, tmpAll.getLast().rankInCluster());
        Assertions.assertTrue(Double.isNaN(tmpAll.getLast().similarityToRepresentative()));
        Assertions.assertEquals(List.of(1, 0, 3), DiverseSubsetSelectorTest.getRows(DiverseSubsetSelector.select(tmpSimilarity, 2, false,
                DiverseSubsetSelector.SelectionMode.DIVERSE, Set.of())));
        Assertions.assertEquals(List.of(3), DiverseSubsetSelectorTest.getRows(DiverseSubsetSelector.select(tmpSimilarity, 2, true,
                DiverseSubsetSelector.SelectionMode.DIVERSE, Set.of(1))));
        Assertions.assertThrows(IllegalArgumentException.class, () -> DiverseSubsetSelector.select(tmpSimilarity, 0, false,
                DiverseSubsetSelector.SelectionMode.DIVERSE, null));
    }
    //
    /**
     * Real clusterings of both kernels: one molecule per cluster is the representative in both modes, in the order of the
     * clusters; with many per cluster and the not clusterable molecules, every molecule is selected once.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void clusteredRunTest() throws Exception {
        for (IClusteringAlgorithm tmpAlgorithm : new IClusteringAlgorithm[] {new Art2aCosineClustering(), new Art2aEuclidClustering()}) {
            ClusteringRun tmpRun = DiverseSubsetSelectorTest.createClusteredRun(tmpAlgorithm,
                    tmpAlgorithm instanceof Art2aEuclidClustering ? 0.95 : 0.9);
            ClusteringResult tmpResult = tmpRun.getResult();
            Assertions.assertTrue(tmpResult.getNumberOfClusters() > 1, tmpAlgorithm.getName());
            ClusterSimilarity tmpSimilarity = new ClusterSimilarity(tmpRun);
            for (DiverseSubsetSelector.SelectionMode tmpMode : DiverseSubsetSelector.SelectionMode.values()) {
                List<DiverseSubsetSelector.SelectedMolecule> tmpOnePerCluster = DiverseSubsetSelector.select(tmpSimilarity, 1, false, tmpMode, null);
                Assertions.assertEquals(tmpResult.getNumberOfClusters(), tmpOnePerCluster.size());
                for (int k = 0; k < tmpOnePerCluster.size(); k++) {
                    Assertions.assertEquals(k, tmpOnePerCluster.get(k).clusterIndex());
                    Assertions.assertEquals(tmpResult.getRepresentativeRow(k), tmpOnePerCluster.get(k).rowIndex());
                    Assertions.assertEquals(1, tmpOnePerCluster.get(k).rankInCluster());
                }
                List<DiverseSubsetSelector.SelectedMolecule> tmpAll = DiverseSubsetSelector.select(tmpSimilarity, 1000, true, tmpMode, null);
                Set<Integer> tmpRows = new HashSet<>(DiverseSubsetSelectorTest.getRows(tmpAll));
                Assertions.assertEquals(tmpResult.getRowCount(), tmpAll.size());
                Assertions.assertEquals(tmpResult.getRowCount(), tmpRows.size());
                //typical: descending similarity within every cluster
                List<DiverseSubsetSelector.SelectedMolecule> tmpTypical = DiverseSubsetSelector.selectFromCluster(tmpSimilarity, 0, 1000,
                        DiverseSubsetSelector.SelectionMode.TYPICAL);
                for (int m = 2; m < tmpTypical.size(); m++) {
                    Assertions.assertTrue(tmpTypical.get(m - 1).similarityToRepresentative() >= tmpTypical.get(m).similarityToRepresentative());
                }
            }
        }
    }
    //
    /**
     * Returns the rows of the given selection.
     *
     * @param aSelection selection
     * @return rows in the order of the selection
     */
    private static List<Integer> getRows(List<DiverseSubsetSelector.SelectedMolecule> aSelection) {
        return aSelection.stream().map(DiverseSubsetSelector.SelectedMolecule::rowIndex).toList();
    }
}
