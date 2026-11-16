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

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.List;
import java.util.Objects;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Result of a clustering of the rows of a prepared feature matrix, independent of the algorithm (see
 * {@link de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm}). Immutable.
 * <p>
 * Every row has a label: the index of its cluster, starting at 0, or {@link #UNCLUSTERED_LABEL} (-1) for a row that
 * cannot be clustered (for ART-2A a row whose vector has the length zero after the scaling of the kernel, i.e. all its
 * values are at the minimum of their columns). The clusters are numbered by size: index 0 is the largest cluster, index
 * 1 the second largest and so on; clusters of equal size keep the order in which the algorithm returned them. The user
 * sees the cluster number, which is the index plus 1 (see {@link #toClusterNumber(int)}). Every cluster has at least
 * one row, and the representative of every cluster is one of its members.
 * <p>
 * Results are created with {@link #create}, which performs the numbering by size and guarantees the representatives.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ClusteringResult {
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Label of a row that cannot be clustered.
     */
    public static final int UNCLUSTERED_LABEL = -1;
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(ClusteringResult.class.getName());
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Cluster index of every row, -1 for rows that cannot be clustered.
     */
    private final int[] labels;
    /**
     * Number of clusters.
     */
    private final int numberOfClusters;
    /**
     * Row index of the representative of every cluster.
     */
    private final int[] representativeRows;
    /**
     * Size of every cluster.
     */
    private final int[] clusterSizes;
    /**
     * Value of the resolution parameter of the clustering (e.g. the vigilance of ART-2A).
     */
    private final double resolution;
    /**
     * Stable name of the algorithm, see
     * {@link de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm#getName()}.
     */
    private final String algorithmName;
    /**
     * Number of performed epochs or iterations.
     */
    private final int numberOfEpochs;
    /**
     * True if the clustering converged.
     */
    private final boolean isConverged;
    /**
     * True if the clustering was cancelled and this is the result of the completed epochs.
     */
    private final boolean isCancelled;
    /**
     * True if the maximum number of clusters was reached.
     */
    private final boolean isClusterLimitReached;
    //</editor-fold>
    //
    //<editor-fold desc="Private constructor" defaultstate="collapsed">
    /**
     * Private constructor, takes over the arrays; see {@link #create}.
     *
     * @param aLabels labels, numbered by size
     * @param aNumberOfClusters number of clusters
     * @param aRepresentativeRows representatives, numbered by size
     * @param aClusterSizes cluster sizes, numbered by size
     * @param aResolution value of the resolution parameter
     * @param anAlgorithmName stable name of the algorithm
     * @param aNumberOfEpochs number of epochs or iterations
     * @param anIsConverged true if converged
     * @param anIsCancelled true if cancelled
     * @param anIsClusterLimitReached true if the maximum number of clusters was reached
     */
    private ClusteringResult(int[] aLabels, int aNumberOfClusters, int[] aRepresentativeRows, int[] aClusterSizes, double aResolution,
                             String anAlgorithmName, int aNumberOfEpochs, boolean anIsConverged, boolean anIsCancelled,
                             boolean anIsClusterLimitReached) {
        this.labels = aLabels;
        this.numberOfClusters = aNumberOfClusters;
        this.representativeRows = aRepresentativeRows;
        this.clusterSizes = aClusterSizes;
        this.resolution = aResolution;
        this.algorithmName = anAlgorithmName;
        this.numberOfEpochs = aNumberOfEpochs;
        this.isConverged = anIsConverged;
        this.isCancelled = anIsCancelled;
        this.isClusterLimitReached = anIsClusterLimitReached;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Creates a result from the clusters as returned by an algorithm: the clusters are numbered by size (largest first,
     * clusters of equal size keep their order, as in the previous MORTAR clustering), and a representative that is not
     * a member of its cluster (e.g. because of a quirk of the algorithm) is replaced by the member with the smallest row
     * index. The given arrays are not changed.
     *
     * @param aLabels cluster index of every row in [0, number of clusters) or -1 for rows that cannot be clustered
     * @param aNumberOfClusters number of clusters, at least 0
     * @param aRepresentativeRows row index of the representative of every cluster, in the numbering of the given
     *                            labels
     * @param aResolution value of the resolution parameter of the clustering
     * @param anAlgorithmName stable name of the algorithm
     * @param aNumberOfEpochs number of performed epochs or iterations, at least 0
     * @param anIsConverged true if the clustering converged
     * @param anIsCancelled true if the clustering was cancelled and this is the result of the completed epochs
     * @param anIsClusterLimitReached true if the maximum number of clusters was reached
     * @return new result
     * @throws NullPointerException if an array or the name is null
     * @throws IllegalArgumentException if a label is out of range, a cluster is empty or the number of representatives
     *                                  does not match the number of clusters
     */
    public static ClusteringResult create(int[] aLabels, int aNumberOfClusters, int[] aRepresentativeRows, double aResolution,
                                          String anAlgorithmName, int aNumberOfEpochs, boolean anIsConverged, boolean anIsCancelled,
                                          boolean anIsClusterLimitReached) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aLabels, "Given labels are null.");
        Objects.requireNonNull(aRepresentativeRows, "Given representatives are null.");
        Objects.requireNonNull(anAlgorithmName, "Given algorithm name is null.");
        if (aNumberOfClusters < 0 || aRepresentativeRows.length != aNumberOfClusters || aNumberOfEpochs < 0) {
            throw new IllegalArgumentException("Invalid number of clusters, representatives or epochs.");
        }
        int[] tmpSizes = new int[aNumberOfClusters];
        for (int tmpLabel : aLabels) {
            if (tmpLabel < ClusteringResult.UNCLUSTERED_LABEL || tmpLabel >= aNumberOfClusters) {
                throw new IllegalArgumentException("Label " + tmpLabel + " is out of range.");
            }
            if (tmpLabel >= 0) {
                tmpSizes[tmpLabel]++;
            }
        }
        for (int k = 0; k < aNumberOfClusters; k++) {
            if (tmpSizes[k] == 0) {
                throw new IllegalArgumentException("Cluster " + k + " is empty.");
            }
        }
        //the sort of objects is stable, so clusters of equal size keep their order
        Integer[] tmpOldIndexOfNewIndex = new Integer[aNumberOfClusters];
        for (int k = 0; k < aNumberOfClusters; k++) {
            tmpOldIndexOfNewIndex[k] = k;
        }
        Arrays.sort(tmpOldIndexOfNewIndex, Comparator.comparingInt((Integer anOldIndex) -> tmpSizes[anOldIndex]).reversed());
        int[] tmpNewIndexOfOldIndex = new int[aNumberOfClusters];
        for (int k = 0; k < aNumberOfClusters; k++) {
            tmpNewIndexOfOldIndex[tmpOldIndexOfNewIndex[k]] = k;
        }
        int[] tmpLabels = new int[aLabels.length];
        int[] tmpFirstMemberRows = new int[aNumberOfClusters];
        Arrays.fill(tmpFirstMemberRows, -1);
        for (int i = 0; i < aLabels.length; i++) {
            tmpLabels[i] = aLabels[i] < 0 ? ClusteringResult.UNCLUSTERED_LABEL : tmpNewIndexOfOldIndex[aLabels[i]];
            if (tmpLabels[i] >= 0 && tmpFirstMemberRows[tmpLabels[i]] < 0) {
                tmpFirstMemberRows[tmpLabels[i]] = i;
            }
        }
        int[] tmpRepresentativeRows = new int[aNumberOfClusters];
        int[] tmpClusterSizes = new int[aNumberOfClusters];
        for (int k = 0; k < aNumberOfClusters; k++) {
            int tmpRepresentative = aRepresentativeRows[tmpOldIndexOfNewIndex[k]];
            if (tmpRepresentative < 0 || tmpRepresentative >= tmpLabels.length || tmpLabels[tmpRepresentative] != k) {
                ClusteringResult.LOGGER.log(Level.INFO, "Representative {0} of cluster {1} is not a member, replaced by row {2}.",
                        new Object[] {tmpRepresentative, k, tmpFirstMemberRows[k]});
                tmpRepresentative = tmpFirstMemberRows[k];
            }
            tmpRepresentativeRows[k] = tmpRepresentative;
            tmpClusterSizes[k] = tmpSizes[tmpOldIndexOfNewIndex[k]];
        }
        return new ClusteringResult(tmpLabels, aNumberOfClusters, tmpRepresentativeRows, tmpClusterSizes, aResolution, anAlgorithmName,
                aNumberOfEpochs, anIsConverged, anIsCancelled, anIsClusterLimitReached);
    }
    //
    /**
     * Returns the number under which a cluster is shown to the user: the cluster index plus 1, so that cluster 1 is
     * the largest cluster. A negative index, i.e. the label -1 of the rows that cannot be clustered, is returned
     * unchanged.
     *
     * @param aClusterIndex cluster index, starting at 0, or a negative value
     * @return cluster number, starting at 1, or the given negative value
     */
    public static int toClusterNumber(int aClusterIndex) {
        return aClusterIndex < 0 ? aClusterIndex : aClusterIndex + 1;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the number of rows, i.e. of clustered and unclustered molecules.
     *
     * @return number of rows
     */
    public int getRowCount() {
        return this.labels.length;
    }
    //
    /**
     * Returns the number of clusters.
     *
     * @return number of clusters
     */
    public int getNumberOfClusters() {
        return this.numberOfClusters;
    }
    //
    /**
     * Returns the cluster index of the given row.
     *
     * @param aRowIndex row index
     * @return cluster index, starting at 0 for the largest cluster, or -1 if the row cannot be clustered
     * @throws IndexOutOfBoundsException if the index is out of range
     */
    public int getLabel(int aRowIndex) throws IndexOutOfBoundsException {
        return this.labels[aRowIndex];
    }
    //
    /**
     * Returns a copy of the cluster indices of all rows.
     *
     * @return labels, -1 for rows that cannot be clustered
     */
    public int[] getLabels() {
        return this.labels.clone();
    }
    //
    /**
     * Returns the row index of the representative of the given cluster: the member most similar to the cluster centre
     * according to the algorithm; always a member of the cluster.
     *
     * @param aClusterIndex cluster index
     * @return row index of the representative
     * @throws IndexOutOfBoundsException if the index is out of range
     */
    public int getRepresentativeRow(int aClusterIndex) throws IndexOutOfBoundsException {
        return this.representativeRows[aClusterIndex];
    }
    //
    /**
     * Returns a copy of the row indices of the representatives of all clusters.
     *
     * @return representatives in the order of the clusters
     */
    public int[] getRepresentativeRows() {
        return this.representativeRows.clone();
    }
    //
    /**
     * Returns the number of rows of the given cluster.
     *
     * @param aClusterIndex cluster index
     * @return cluster size
     * @throws IndexOutOfBoundsException if the index is out of range
     */
    public int getClusterSize(int aClusterIndex) throws IndexOutOfBoundsException {
        return this.clusterSizes[aClusterIndex];
    }
    //
    /**
     * Returns a copy of the sizes of all clusters, in descending order.
     *
     * @return cluster sizes
     */
    public int[] getClusterSizes() {
        return this.clusterSizes.clone();
    }
    //
    /**
     * Returns the row indices of the members of the given cluster in ascending order.
     *
     * @param aClusterIndex cluster index
     * @return member rows
     * @throws IndexOutOfBoundsException if the index is out of range
     */
    public int[] getMemberRows(int aClusterIndex) throws IndexOutOfBoundsException {
        int[] tmpMembers = new int[this.clusterSizes[aClusterIndex]];
        int tmpCount = 0;
        for (int i = 0; i < this.labels.length; i++) {
            if (this.labels[i] == aClusterIndex) {
                tmpMembers[tmpCount++] = i;
            }
        }
        return tmpMembers;
    }
    //
    /**
     * Returns the number of rows that belong to a cluster.
     *
     * @return number of clustered rows
     */
    public int getNumberOfClusteredRows() {
        int tmpSum = 0;
        for (int tmpSize : this.clusterSizes) {
            tmpSum += tmpSize;
        }
        return tmpSum;
    }
    //
    /**
     * Returns the number of rows that cannot be clustered (label -1).
     *
     * @return number of unclustered rows
     */
    public int getNumberOfUnclusteredRows() {
        return this.labels.length - this.getNumberOfClusteredRows();
    }
    //
    /**
     * Returns the number of clusters with exactly one member.
     *
     * @return number of singletons
     */
    public int getNumberOfSingletons() {
        int tmpCount = 0;
        for (int tmpSize : this.clusterSizes) {
            if (tmpSize == 1) {
                tmpCount++;
            }
        }
        return tmpCount;
    }
    //
    /**
     * Returns the share of the clustered rows in the given cluster.
     *
     * @param aClusterIndex cluster index
     * @return size of the cluster divided by the number of clustered rows
     * @throws IndexOutOfBoundsException if the index is out of range
     */
    public double getClusterShare(int aClusterIndex) throws IndexOutOfBoundsException {
        return (double) this.clusterSizes[aClusterIndex] / this.getNumberOfClusteredRows();
    }
    //
    /**
     * Returns the summary of the given cluster.
     *
     * @param aClusterIndex cluster index
     * @return cluster summary
     * @throws IndexOutOfBoundsException if the index is out of range
     */
    public ClusterSummary getClusterSummary(int aClusterIndex) throws IndexOutOfBoundsException {
        return new ClusterSummary(ClusteringResult.toClusterNumber(aClusterIndex), this.clusterSizes[aClusterIndex],
                this.getClusterShare(aClusterIndex), this.representativeRows[aClusterIndex], this.getMemberRows(aClusterIndex));
    }
    //
    /**
     * Returns the summaries of all clusters in the order of the clusters (largest first).
     *
     * @return unmodifiable list of cluster summaries
     */
    public List<ClusterSummary> getClusterSummaries() {
        int[][] tmpMembers = new int[this.numberOfClusters][];
        int[] tmpCounts = new int[this.numberOfClusters];
        for (int k = 0; k < this.numberOfClusters; k++) {
            tmpMembers[k] = new int[this.clusterSizes[k]];
        }
        for (int i = 0; i < this.labels.length; i++) {
            int tmpLabel = this.labels[i];
            if (tmpLabel >= 0) {
                tmpMembers[tmpLabel][tmpCounts[tmpLabel]++] = i;
            }
        }
        double tmpNumberOfClusteredRows = this.getNumberOfClusteredRows();
        List<ClusterSummary> tmpSummaries = new ArrayList<>(this.numberOfClusters);
        for (int k = 0; k < this.numberOfClusters; k++) {
            tmpSummaries.add(new ClusterSummary(ClusteringResult.toClusterNumber(k), this.clusterSizes[k],
                    this.clusterSizes[k] / tmpNumberOfClusteredRows, this.representativeRows[k], tmpMembers[k]));
        }
        return Collections.unmodifiableList(tmpSummaries);
    }
    //
    /**
     * Returns the value of the resolution parameter of the clustering (e.g. the vigilance of ART-2A).
     *
     * @return resolution value
     */
    public double getResolution() {
        return this.resolution;
    }
    //
    /**
     * Returns the stable name of the algorithm.
     *
     * @return algorithm name
     */
    public String getAlgorithmName() {
        return this.algorithmName;
    }
    //
    /**
     * Returns the number of performed epochs (ART-2A) or iterations.
     *
     * @return number of epochs
     */
    public int getNumberOfEpochs() {
        return this.numberOfEpochs;
    }
    //
    /**
     * Returns whether the clustering converged before the maximum number of epochs was reached.
     *
     * @return true if converged
     */
    public boolean isConverged() {
        return this.isConverged;
    }
    //
    /**
     * Returns whether the clustering was cancelled; the result is then the valid result of the completed epochs.
     *
     * @return true if cancelled
     */
    public boolean isCancelled() {
        return this.isCancelled;
    }
    //
    /**
     * Returns whether the maximum number of clusters of the algorithm was reached; the remaining rows were then
     * assigned to the most similar cluster regardless of the resolution, and the user should be warned.
     *
     * @return true if the cluster limit was reached
     */
    public boolean isClusterLimitReached() {
        return this.isClusterLimitReached;
    }
    //
    /**
     * Returns a short description of this result.
     *
     * @return description
     */
    @Override
    public String toString() {
        return "ClusteringResult[" + this.algorithmName + ", resolution " + this.resolution + ", " + this.numberOfClusters + " clusters, "
                + this.numberOfEpochs + " epochs, converged " + this.isConverged + ", cancelled " + this.isCancelled + "]";
    }
    //</editor-fold>
}
