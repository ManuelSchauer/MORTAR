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
import de.unijena.cheminf.mortar.model.io.CsvTableWriter;

import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;

/**
 * Profile of a cluster, without GUI: which molecular descriptors and which fragments differ most between the members
 * of the cluster and all molecules of the clustering. The input is plain (the value columns of the descriptors, the
 * fragment keys per molecule and the rows of the cluster), so that the class can be used and tested without a
 * clustering run. "All molecules" are all rows of the input and include the cluster.
 * <p>
 * <b>Descriptors</b> ({@link #compareDescriptors(List, int[])}): per column, the mean of the finite values of the
 * cluster and of all molecules, the sample standard deviation (n - 1) of the finite values of all molecules, and the
 * difference of the means in standard deviations of all molecules, (mean of the cluster - mean of all molecules) /
 * standard deviation of all molecules. NaN and infinite values are ignored. A column is left out if all molecules have
 * fewer than two finite values, if their standard deviation is 0 (constant column), or if the cluster has no finite
 * value.
 * <p>
 * <b>Fragments</b> ({@link #compareFragments(List, int[])}): per fragment that occurs in at least one molecule, the
 * share of the molecules that contain it at least once, in the cluster and in all molecules, each among the molecules
 * that underwent the fragmentation; molecules that did not undergo it are left out of both shares and counted. The
 * difference is the share of the cluster minus the share of all molecules, in percentage points.
 * <p>
 * Both lists are given in their default order, the largest absolute difference first; ties of descriptors are kept in
 * the order of the columns, ties of fragments are ordered by the share in all molecules (the larger first) and then by
 * the key. The header and rows of the CSV export of both lists are also given here.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ClusterProfile {
    //<editor-fold desc="Record DescriptorDifference" defaultstate="collapsed">
    /**
     * Comparison of one descriptor column between the cluster and all molecules.
     *
     * @param columnPosition position of the column in the given list of columns
     * @param clusterValueCount number of finite values of the cluster, at least 1
     * @param clusterMean mean of the finite values of the cluster
     * @param allValueCount number of finite values of all molecules, at least 2
     * @param allMean mean of the finite values of all molecules
     * @param allStandardDeviation sample standard deviation (n - 1) of the finite values of all molecules, greater than 0
     * @param difference (cluster mean - mean of all molecules) / standard deviation of all molecules
     */
    public record DescriptorDifference(int columnPosition, int clusterValueCount, double clusterMean, int allValueCount, double allMean,
                                       double allStandardDeviation, double difference) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="Record FragmentDifference" defaultstate="collapsed">
    /**
     * Comparison of one fragment between the cluster and all molecules.
     *
     * @param key key of the fragment, e.g. its unique SMILES
     * @param clusterMoleculeCount number of fragmented molecules of the cluster that contain the fragment
     * @param clusterShare share of the fragmented molecules of the cluster that contain the fragment, in [0,1]
     * @param allMoleculeCount number of fragmented molecules that contain the fragment, at least 1
     * @param allShare share of all fragmented molecules that contain the fragment, in (0,1]
     * @param difference cluster share minus share of all molecules, in percentage points (-100 to 100)
     */
    public record FragmentDifference(String key, int clusterMoleculeCount, double clusterShare, int allMoleculeCount, double allShare,
                                     double difference) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="Record FragmentComparison" defaultstate="collapsed">
    /**
     * Result of the comparison of the fragments.
     *
     * @param differences one entry per fragment in the default order; empty if no molecule of the cluster (or no
     *                    molecule at all) underwent the fragmentation
     * @param clusterFragmentedCount number of molecules of the cluster that underwent the fragmentation
     * @param allFragmentedCount number of molecules that underwent the fragmentation
     * @param clusterUnfragmentedCount number of molecules of the cluster that did not undergo the fragmentation
     * @param allUnfragmentedCount number of molecules that did not undergo the fragmentation
     */
    public record FragmentComparison(List<FragmentDifference> differences, int clusterFragmentedCount, int allFragmentedCount,
                                     int clusterUnfragmentedCount, int allUnfragmentedCount) {
        /**
         * Constructor, makes the list unmodifiable.
         *
         * @param differences fragment differences
         * @param clusterFragmentedCount number of fragmented molecules of the cluster
         * @param allFragmentedCount number of fragmented molecules
         * @param clusterUnfragmentedCount number of molecules of the cluster without the fragmentation
         * @param allUnfragmentedCount number of molecules without the fragmentation
         * @throws NullPointerException if the list is null
         */
        public FragmentComparison {
            differences = List.copyOf(Objects.requireNonNull(differences, "Given differences are null."));
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Default order of the descriptor differences: the largest absolute difference first, ties in the order of the
     * columns.
     */
    public static final Comparator<DescriptorDifference> DESCRIPTOR_DEFAULT_ORDER = Comparator
            .comparingDouble((DescriptorDifference aDifference) -> Math.abs(aDifference.difference())).reversed()
            .thenComparingInt(DescriptorDifference::columnPosition);
    /**
     * Default order of the fragment differences: the largest absolute difference first, ties by the share in all
     * molecules (the larger first) and then by the key.
     */
    public static final Comparator<FragmentDifference> FRAGMENT_DEFAULT_ORDER = Comparator
            .comparingDouble((FragmentDifference aDifference) -> Math.abs(aDifference.difference())).reversed()
            .thenComparing(Comparator.comparingDouble(FragmentDifference::allShare).reversed())
            .thenComparing(FragmentDifference::key);
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Private constructor, this class only has static methods.
     */
    private ClusterProfile() {
        //not instantiated
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Compares the given descriptor columns between the cluster and all molecules, see the class description.
     *
     * @param aColumnValueList values of the columns, each with one value per molecule (row) and all of the same length;
     *                         may be empty, e.g. for a clustering without descriptor columns
     * @param aClusterRows rows of the members of the cluster, without duplicates; not checked if there is no column
     * @return differences of the columns that are not left out, in the default order; empty without columns
     * @throws NullPointerException if a parameter or a column is null
     * @throws IllegalArgumentException if the columns differ in length or the cluster rows are out of range or contain a
     *                                  row twice
     */
    public static List<DescriptorDifference> compareDescriptors(List<float[]> aColumnValueList, int[] aClusterRows)
            throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aColumnValueList, "Given column value list is null.");
        Objects.requireNonNull(aClusterRows, "Given cluster rows are null.");
        if (aColumnValueList.isEmpty()) {
            //e.g. a clustering without descriptor columns; the cluster rows cannot be checked without a column
            return List.of();
        }
        int tmpRowCount = Objects.requireNonNull(aColumnValueList.getFirst(), "Given column is null.").length;
        ClusterProfile.checkClusterRows(aClusterRows, tmpRowCount);
        List<DescriptorDifference> tmpDifferences = new ArrayList<>(aColumnValueList.size());
        for (int c = 0; c < aColumnValueList.size(); c++) {
            float[] tmpValues = Objects.requireNonNull(aColumnValueList.get(c), "Given column is null.");
            if (tmpValues.length != tmpRowCount) {
                throw new IllegalArgumentException("The columns differ in length.");
            }
            //mean and sample standard deviation of all molecules, two passes
            int tmpAllCount = 0;
            double tmpAllSum = 0.0;
            for (float tmpValue : tmpValues) {
                if (Float.isFinite(tmpValue)) {
                    tmpAllCount++;
                    tmpAllSum += tmpValue;
                }
            }
            if (tmpAllCount < 2) {
                continue;
            }
            double tmpAllMean = tmpAllSum / tmpAllCount;
            double tmpSquareSum = 0.0;
            for (float tmpValue : tmpValues) {
                if (Float.isFinite(tmpValue)) {
                    double tmpDeviation = tmpValue - tmpAllMean;
                    tmpSquareSum += tmpDeviation * tmpDeviation;
                }
            }
            double tmpStandardDeviation = Math.sqrt(tmpSquareSum / (tmpAllCount - 1));
            if (!(tmpStandardDeviation > 0.0) || !Double.isFinite(tmpStandardDeviation)) {
                continue;
            }
            //mean of the cluster
            int tmpClusterCount = 0;
            double tmpClusterSum = 0.0;
            for (int tmpRow : aClusterRows) {
                float tmpValue = tmpValues[tmpRow];
                if (Float.isFinite(tmpValue)) {
                    tmpClusterCount++;
                    tmpClusterSum += tmpValue;
                }
            }
            if (tmpClusterCount == 0) {
                continue;
            }
            double tmpClusterMean = tmpClusterSum / tmpClusterCount;
            tmpDifferences.add(new DescriptorDifference(c, tmpClusterCount, tmpClusterMean, tmpAllCount, tmpAllMean, tmpStandardDeviation,
                    (tmpClusterMean - tmpAllMean) / tmpStandardDeviation));
        }
        tmpDifferences.sort(ClusterProfile.DESCRIPTOR_DEFAULT_ORDER);
        return Collections.unmodifiableList(tmpDifferences);
    }
    //
    /**
     * Compares the fragments between the cluster and all molecules, see the class description. A fragment that occurs
     * several times in the keys of one molecule is counted once for it.
     *
     * @param aFragmentKeyList fragment keys per molecule (row), e.g. the unique SMILES of its fragments; null for a
     *                         molecule that did not undergo the fragmentation, an empty collection for a fragmented
     *                         molecule without fragments
     * @param aClusterRows rows of the members of the cluster, without duplicates
     * @return comparison with the differences in the default order
     * @throws NullPointerException if a parameter or a fragment key is null
     * @throws IllegalArgumentException if the cluster rows are out of range or contain a row twice
     */
    public static FragmentComparison compareFragments(List<? extends Collection<String>> aFragmentKeyList, int[] aClusterRows)
            throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aFragmentKeyList, "Given fragment key list is null.");
        Objects.requireNonNull(aClusterRows, "Given cluster rows are null.");
        int tmpRowCount = aFragmentKeyList.size();
        ClusterProfile.checkClusterRows(aClusterRows, tmpRowCount);
        boolean[] tmpIsClusterRow = new boolean[tmpRowCount];
        for (int tmpRow : aClusterRows) {
            tmpIsClusterRow[tmpRow] = true;
        }
        //per fragment in the order of its first occurrence: molecules of all and of the cluster that contain it
        Map<String, int[]> tmpCounts = new LinkedHashMap<>();
        int tmpAllFragmentedCount = 0;
        int tmpClusterFragmentedCount = 0;
        for (int r = 0; r < tmpRowCount; r++) {
            Collection<String> tmpKeys = aFragmentKeyList.get(r);
            if (tmpKeys == null) {
                continue;
            }
            tmpAllFragmentedCount++;
            if (tmpIsClusterRow[r]) {
                tmpClusterFragmentedCount++;
            }
            //every fragment once per molecule
            Set<String> tmpUniqueKeys = new HashSet<>(tmpKeys);
            for (String tmpKey : tmpUniqueKeys) {
                int[] tmpCount = tmpCounts.computeIfAbsent(Objects.requireNonNull(tmpKey, "Given fragment key is null."), aKey -> new int[2]);
                tmpCount[0]++;
                if (tmpIsClusterRow[r]) {
                    tmpCount[1]++;
                }
            }
        }
        int tmpClusterUnfragmentedCount = aClusterRows.length - tmpClusterFragmentedCount;
        int tmpAllUnfragmentedCount = tmpRowCount - tmpAllFragmentedCount;
        List<FragmentDifference> tmpDifferences = new ArrayList<>(tmpCounts.size());
        if (tmpClusterFragmentedCount > 0) {
            for (Map.Entry<String, int[]> tmpEntry : tmpCounts.entrySet()) {
                int tmpAllCount = tmpEntry.getValue()[0];
                int tmpClusterCount = tmpEntry.getValue()[1];
                double tmpAllShare = (double) tmpAllCount / tmpAllFragmentedCount;
                double tmpClusterShare = (double) tmpClusterCount / tmpClusterFragmentedCount;
                tmpDifferences.add(new FragmentDifference(tmpEntry.getKey(), tmpClusterCount, tmpClusterShare, tmpAllCount, tmpAllShare,
                        100.0 * (tmpClusterShare - tmpAllShare)));
            }
            tmpDifferences.sort(ClusterProfile.FRAGMENT_DEFAULT_ORDER);
        }
        return new FragmentComparison(tmpDifferences, tmpClusterFragmentedCount, tmpAllFragmentedCount, tmpClusterUnfragmentedCount,
                tmpAllUnfragmentedCount);
    }
    //
    /**
     * Returns the largest absolute difference of the given descriptor differences, e.g. as full length of the bars.
     *
     * @param aDifferenceList descriptor differences
     * @return largest absolute difference, 0 for an empty list
     * @throws NullPointerException if the list or an entry is null
     */
    public static double getMaximumAbsoluteDescriptorDifference(List<DescriptorDifference> aDifferenceList) throws NullPointerException {
        double tmpMaximum = 0.0;
        for (DescriptorDifference tmpDifference : Objects.requireNonNull(aDifferenceList, "Given list is null.")) {
            tmpMaximum = Math.max(tmpMaximum, Math.abs(tmpDifference.difference()));
        }
        return tmpMaximum;
    }
    //
    /**
     * Returns the largest absolute difference of the given fragment differences, e.g. as full length of the bars.
     *
     * @param aDifferenceList fragment differences
     * @return largest absolute difference in percentage points, 0 for an empty list
     * @throws NullPointerException if the list or an entry is null
     */
    public static double getMaximumAbsoluteFragmentDifference(List<FragmentDifference> aDifferenceList) throws NullPointerException {
        double tmpMaximum = 0.0;
        for (FragmentDifference tmpDifference : Objects.requireNonNull(aDifferenceList, "Given list is null.")) {
            tmpMaximum = Math.max(tmpMaximum, Math.abs(tmpDifference.difference()));
        }
        return tmpMaximum;
    }
    //
    /**
     * Returns the header of the CSV table of the descriptor differences: descriptor, mean of the cluster, mean of all
     * molecules, standard deviation of all molecules and difference in standard deviations.
     *
     * @return unmodifiable list of column names
     */
    public static List<String> getDescriptorTableHeader() {
        return List.of(Message.get("ClusterProfile.column.descriptor"), Message.get("ClusterProfile.column.clusterMean"),
                Message.get("ClusterProfile.column.allMean"), Message.get("ClusterProfile.column.allStandardDeviation"),
                Message.get("ClusterProfile.column.descriptorDifference"));
    }
    //
    /**
     * Returns the rows of the CSV table of the given descriptor differences in their order, see
     * {@link #getDescriptorTableHeader()}: the numbers with all digits (see {@link CsvTableWriter#formatNumber(Number)}).
     *
     * @param aDifferenceList descriptor differences
     * @param aColumnNameList names of the columns, by the column positions of the differences
     * @return unmodifiable list of rows
     * @throws NullPointerException if a parameter or an entry is null
     * @throws IndexOutOfBoundsException if a column position has no name
     */
    public static List<List<Object>> getDescriptorTableRows(List<DescriptorDifference> aDifferenceList, List<String> aColumnNameList)
            throws NullPointerException, IndexOutOfBoundsException {
        Objects.requireNonNull(aDifferenceList, "Given list is null.");
        Objects.requireNonNull(aColumnNameList, "Given column name list is null.");
        List<List<Object>> tmpRows = new ArrayList<>(aDifferenceList.size());
        for (DescriptorDifference tmpDifference : aDifferenceList) {
            tmpRows.add(List.of(aColumnNameList.get(tmpDifference.columnPosition()), tmpDifference.clusterMean(), tmpDifference.allMean(),
                    tmpDifference.allStandardDeviation(), tmpDifference.difference()));
        }
        return Collections.unmodifiableList(tmpRows);
    }
    //
    /**
     * Returns the header of the CSV table of the fragment differences: SMILES, number and share (%) of the molecules
     * of the cluster that contain the fragment, the same for all molecules, and the difference in percentage points.
     *
     * @return unmodifiable list of column names
     */
    public static List<String> getFragmentTableHeader() {
        return List.of(Message.get("ClusterProfile.column.smiles"), Message.get("ClusterProfile.column.clusterMolecules"),
                Message.get("ClusterProfile.column.clusterShare"), Message.get("ClusterProfile.column.allMolecules"),
                Message.get("ClusterProfile.column.allShare"), Message.get("ClusterProfile.column.fragmentDifference"));
    }
    //
    /**
     * Returns the rows of the CSV table of the given fragment differences in their order, see
     * {@link #getFragmentTableHeader()}: the shares in percent and the difference in percentage points with two
     * decimals (see {@link CsvTableWriter#formatPercentage(double)}).
     *
     * @param aDifferenceList fragment differences
     * @return unmodifiable list of rows
     * @throws NullPointerException if the list or an entry is null
     */
    public static List<List<Object>> getFragmentTableRows(List<FragmentDifference> aDifferenceList) throws NullPointerException {
        Objects.requireNonNull(aDifferenceList, "Given list is null.");
        List<List<Object>> tmpRows = new ArrayList<>(aDifferenceList.size());
        for (FragmentDifference tmpDifference : aDifferenceList) {
            tmpRows.add(List.of(tmpDifference.key(), tmpDifference.clusterMoleculeCount(),
                    CsvTableWriter.formatPercentage(100.0 * tmpDifference.clusterShare()), tmpDifference.allMoleculeCount(),
                    CsvTableWriter.formatPercentage(100.0 * tmpDifference.allShare()), CsvTableWriter.formatPercentage(tmpDifference.difference())));
        }
        return Collections.unmodifiableList(tmpRows);
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Checks that the given cluster rows are valid row indices without duplicates.
     *
     * @param aClusterRows cluster rows
     * @param aRowCount number of rows
     * @throws IllegalArgumentException if a row is out of range or occurs twice
     */
    private static void checkClusterRows(int[] aClusterRows, int aRowCount) throws IllegalArgumentException {
        boolean[] tmpIsSeen = new boolean[aRowCount];
        for (int tmpRow : aClusterRows) {
            if (tmpRow < 0 || tmpRow >= aRowCount) {
                throw new IllegalArgumentException("Cluster row " + tmpRow + " is out of range.");
            }
            if (tmpIsSeen[tmpRow]) {
                throw new IllegalArgumentException("Cluster row " + tmpRow + " occurs twice.");
            }
            tmpIsSeen[tmpRow] = true;
        }
    }
    //</editor-fold>
}
