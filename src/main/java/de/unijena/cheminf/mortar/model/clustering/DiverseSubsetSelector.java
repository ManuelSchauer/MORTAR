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

import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.util.IDisplayEnum;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Objects;
import java.util.Set;

/**
 * Selects a subset of the molecules of a clustering run with the given number of molecules from every cluster, so that
 * the subset covers the chemical space of the data with few molecules (e.g. for screening or a reduced data set). Two
 * selection modes are available within a cluster:
 * <ul>
 *     <li>{@link SelectionMode#TYPICAL}: the molecules most similar to the centre of the cluster; they represent the
 *     cluster best but are similar to each other.</li>
 *     <li>{@link SelectionMode#DIVERSE}: the centre first, then MaxMin selection: every further molecule is the one whose
 *     highest similarity to the already selected molecules is lowest, i.e. the molecules spread to the edges of the
 *     cluster in different directions. Note that outliers at the edge of a cluster are preferred.</li>
 * </ul>
 * The centre of a cluster is its representative (the member the ART-2A kernel named as the one closest to its cluster
 * vector), since a {@link ClusteringResult} keeps no cluster vectors; all similarities are calculated between rows of
 * the prepared matrix with the measure of the kernel of the run, see {@link ClusterSimilarity}. The members of a cluster
 * are ordered by typicality with {@link ClusterSimilarity#sortByTypicality(int[], int)}. With one molecule per cluster,
 * both modes select the representative. Clusters smaller than the requested number contribute all their molecules.
 * Molecules that could not be clustered can be added.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class DiverseSubsetSelector {
    //<editor-fold desc="Enum SelectionMode" defaultstate="collapsed">
    /**
     * Enumeration of the ways to select molecules within a cluster.
     */
    public enum SelectionMode implements IDisplayEnum {
        /**
         * The molecules closest to the centre of the cluster (most typical).
         */
        TYPICAL,
        /**
         * The centre of the cluster, then MaxMin selection towards the edges of the cluster (most diverse).
         */
        DIVERSE;
        //
        /**
         * {@inheritDoc}
         */
        @Override
        public String getDisplayName() {
            return Message.get("DiverseSubset.selectionMode." + this.name());
        }
        //
        /**
         * {@inheritDoc}
         */
        @Override
        public String getTooltipText() {
            return Message.get("DiverseSubset.selectionMode.tooltip");
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="Record SelectedMolecule" defaultstate="collapsed">
    /**
     * A selected molecule.
     *
     * @param rowIndex row index of the molecule in the run
     * @param clusterIndex cluster of the molecule, -1 if it could not be clustered
     * @param rankInCluster position of the molecule in the selection of its cluster, 1 = first selected (the
     *                      representative); 0 for a molecule that could not be clustered
     * @param similarityToRepresentative similarity to the representative of the cluster; NaN for a molecule that could not
     *                                   be clustered
     */
    public record SelectedMolecule(int rowIndex, int clusterIndex, int rankInCluster, double similarityToRepresentative) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Default selection mode.
     */
    public static final SelectionMode SELECTION_MODE_DEFAULT = SelectionMode.DIVERSE;
    /**
     * Default number of molecules per cluster.
     */
    public static final int NUMBER_PER_CLUSTER_DEFAULT = 1;
    //</editor-fold>
    //
    //<editor-fold desc="Private constructor" defaultstate="collapsed">
    /**
     * Private constructor, this class only has static methods.
     */
    private DiverseSubsetSelector() {
        //not instantiated
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Selects the given number of molecules from every given cluster of the current result of the run. The molecules are
     * returned cluster by cluster in the order of the cluster indices (0, 1, 2, ...), within a cluster in the order of
     * selection; the not clusterable molecules come last, in the order of the rows. If clusters are given (e.g. the ones
     * selected in the clustering tab), the molecules that could not be clustered are not added.
     *
     * @param aSimilarity similarities of the run
     * @param aNumberPerCluster number of molecules per cluster, at least 1
     * @param anIsIncludingUnclusteredMolecules true to add the molecules that could not be clustered (only without given
     *                                          clusters)
     * @param aSelectionMode way to select the molecules within a cluster
     * @param aClusterIndices indices of the clusters to select from; null or empty for all clusters
     * @return new list of selected molecules
     * @throws NullPointerException if the similarity or the mode is null
     * @throws IllegalArgumentException if the number per cluster is smaller than 1
     */
    public static List<SelectedMolecule> select(ClusterSimilarity aSimilarity, int aNumberPerCluster, boolean anIsIncludingUnclusteredMolecules,
                                                SelectionMode aSelectionMode, Set<Integer> aClusterIndices)
            throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aSimilarity, "Given similarity is null.");
        Objects.requireNonNull(aSelectionMode, "Given selection mode is null.");
        if (aNumberPerCluster < 1) {
            throw new IllegalArgumentException("The number of molecules per cluster must be at least 1.");
        }
        ClusteringResult tmpResult = aSimilarity.getRun().getResult();
        boolean tmpIsRestricted = aClusterIndices != null && !aClusterIndices.isEmpty();
        List<SelectedMolecule> tmpSelection = new ArrayList<>();
        for (int k = 0; k < tmpResult.getNumberOfClusters(); k++) {
            if (!tmpIsRestricted || aClusterIndices.contains(k)) {
                tmpSelection.addAll(DiverseSubsetSelector.selectFromCluster(aSimilarity, k, aNumberPerCluster, aSelectionMode));
            }
        }
        if (anIsIncludingUnclusteredMolecules && !tmpIsRestricted) {
            for (int i = 0; i < tmpResult.getRowCount(); i++) {
                if (tmpResult.getLabel(i) < 0) {
                    tmpSelection.add(new SelectedMolecule(i, ClusteringResult.UNCLUSTERED_LABEL, 0, Double.NaN));
                }
            }
        }
        return tmpSelection;
    }
    //
    /**
     * Selects the given number of molecules from one cluster of the current result of the run, in the order of
     * selection.
     *
     * @param aSimilarity similarities of the run
     * @param aClusterIndex index of the cluster
     * @param aNumber number of molecules, at least 1; all members are returned if the cluster is smaller
     * @param aSelectionMode way to select the molecules
     * @return new list of selected molecules
     * @throws NullPointerException if the similarity or the mode is null
     * @throws IllegalArgumentException if the cluster index is out of range or the number is smaller than 1
     */
    public static List<SelectedMolecule> selectFromCluster(ClusterSimilarity aSimilarity, int aClusterIndex, int aNumber,
                                                           SelectionMode aSelectionMode) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aSimilarity, "Given similarity is null.");
        Objects.requireNonNull(aSelectionMode, "Given selection mode is null.");
        ClusteringResult tmpResult = aSimilarity.getRun().getResult();
        if (aClusterIndex < 0 || aClusterIndex >= tmpResult.getNumberOfClusters()) {
            throw new IllegalArgumentException("Cluster index out of range: " + aClusterIndex);
        }
        if (aNumber < 1) {
            throw new IllegalArgumentException("The number of molecules must be at least 1.");
        }
        int[] tmpMembers = aSimilarity.sortByTypicality(tmpResult.getMemberRows(aClusterIndex),
                tmpResult.getRepresentativeRow(aClusterIndex));
        int tmpNumber = Math.min(aNumber, tmpMembers.length);
        int[] tmpSelectedRows = aSelectionMode == SelectionMode.TYPICAL || tmpNumber <= 1
                ? Arrays.copyOf(tmpMembers, tmpNumber)
                : DiverseSubsetSelector.selectMaxMin(aSimilarity, tmpMembers, tmpNumber);
        List<SelectedMolecule> tmpSelection = new ArrayList<>(tmpNumber);
        for (int r = 0; r < tmpSelectedRows.length; r++) {
            tmpSelection.add(new SelectedMolecule(tmpSelectedRows[r], aClusterIndex, r + 1,
                    aSimilarity.getSimilarityToRepresentative(tmpSelectedRows[r])));
        }
        return tmpSelection;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * MaxMin selection: starts with the first member (the representative) and adds the member whose highest similarity to
     * the already selected members is lowest, until the given number is reached. Ties are broken by the order of the
     * members, i.e. by typicality.
     *
     * @param aSimilarity similarities of the run
     * @param aMembersByTypicality rows of the members of the cluster, most typical first
     * @param aNumber number of members to select, at least 1 and at most the number of members
     * @return selected rows in the order of selection
     */
    private static int[] selectMaxMin(ClusterSimilarity aSimilarity, int[] aMembersByTypicality, int aNumber) {
        int tmpSize = aMembersByTypicality.length;
        boolean[] tmpIsSelected = new boolean[tmpSize];
        //highest similarity of every member to the selected members
        double[] tmpMaximumSimilarity = new double[tmpSize];
        Arrays.fill(tmpMaximumSimilarity, Double.NEGATIVE_INFINITY);
        int[] tmpSelected = new int[aNumber];
        int tmpNext = 0;
        for (int s = 0; s < aNumber; s++) {
            tmpIsSelected[tmpNext] = true;
            int tmpNextRow = aMembersByTypicality[tmpNext];
            tmpSelected[s] = tmpNextRow;
            int tmpBest = -1;
            for (int m = 0; m < tmpSize; m++) {
                if (tmpIsSelected[m]) {
                    continue;
                }
                tmpMaximumSimilarity[m] = Math.max(tmpMaximumSimilarity[m],
                        aSimilarity.getSimilarityBetweenRows(aMembersByTypicality[m], tmpNextRow));
                if (tmpBest < 0 || tmpMaximumSimilarity[m] < tmpMaximumSimilarity[tmpBest]) {
                    tmpBest = m;
                }
            }
            tmpNext = tmpBest;
        }
        return tmpSelected;
    }
    //</editor-fold>
}
