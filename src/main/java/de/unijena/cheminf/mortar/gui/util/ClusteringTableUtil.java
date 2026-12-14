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

package de.unijena.cheminf.mortar.gui.util;

import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusterSimilarity;
import de.unijena.cheminf.mortar.model.clustering.ClusterSummary;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import javafx.scene.control.TableColumn;
import javafx.scene.control.TablePosition;
import javafx.scene.control.TableView;
import javafx.scene.image.ImageView;
import javafx.scene.input.Clipboard;
import javafx.scene.input.ClipboardContent;

import java.util.ArrayList;
import java.util.Collection;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Objects;
import java.util.Set;
import java.util.TreeSet;
import java.util.function.BiFunction;

/**
 * Helper methods for the display of a clustering result that do not need the JavaFX toolkit: the share of a cluster as
 * text, the representatives of the clusters as rows of the cluster table, the molecules of a cluster, and the labels
 * and bar lengths of the overview of the cluster representatives, the clusters listed by the histogram window for the
 * selected clusters, and the molecules and the title of the tab of the selected clusters. Only the copying of the shown text of a table cell to
 * the clipboard ({@link #copySelectedCellText(TableView, BiFunction)}) needs the toolkit; it is used by the tables of
 * the clustering (descriptors, clusters, parameter scan), whose cells show formatted values (e.g. "53.34 %" for the
 * share 0.5334), so that a copied cell gives the shown text and not the raw value.
 * <p>
 * The share of a cluster is its size divided by the number of clustered molecules (molecules that could not be
 * clustered are not counted, see {@link ClusteringResult#getClusterShare(int)}); it is shown in percent with
 * {@link #SHARE_DECIMAL_PLACES} decimal places and a decimal point, independently of the locale. The bar of a cluster in
 * the overview is relative to the largest cluster, which has the full length, so that differences between small
 * clusters stay visible.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ClusteringTableUtil {
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Number of decimal places of a share in percent.
     */
    public static final int SHARE_DECIMAL_PLACES = 2;
    /**
     * Largest number of clusters whose numbers the title of the tab with the molecules of the selected clusters lists.
     */
    public static final int MAXIMUM_NUMBER_OF_CLUSTERS_IN_TITLE = 3;
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Format of a share in percent without the percent sign.
     */
    private static final String PERCENTAGE_FORMAT = "%." + ClusteringTableUtil.SHARE_DECIMAL_PLACES + "f";
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Private constructor, this class only has static methods.
     */
    private ClusteringTableUtil() {
        //not instantiated
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Returns the given share in percent.
     *
     * @param aShare share as fraction, e.g. 0.25
     * @return share in percent, e.g. 25.0
     */
    public static double toPercentage(double aShare) {
        return 100.0 * aShare;
    }
    //
    /**
     * Returns the given share as text in percent with {@link #SHARE_DECIMAL_PLACES} decimal places, a decimal point and
     * a percent sign, e.g. "25.00 %"; an empty text for NaN.
     *
     * @param aShare share as fraction, e.g. 0.25
     * @return share text
     */
    public static String formatShare(double aShare) {
        if (Double.isNaN(aShare)) {
            return "";
        }
        return String.format(Locale.ROOT, ClusteringTableUtil.PERCENTAGE_FORMAT, ClusteringTableUtil.toPercentage(aShare)) + " %";
    }
    //
    /**
     * Returns the text of a share in percent as the cluster table shows it, e.g. "53.34 %" for 53.344768.
     *
     * @param aPercentage share in percent, may be null
     * @return text, empty for null or NaN
     */
    public static String formatPercentage(Double aPercentage) {
        return aPercentage == null ? "" : ClusteringTableUtil.formatShare(aPercentage / 100.0);
    }
    //
    /**
     * Returns the text of a table cell as it is shown, for the copying of a cell: the text of the given formatter, or the
     * text of the value itself if there is no formatter or it gives null.
     *
     * @param aCellData value of the cell, may be null
     * @param aFormattedText text of the formatter of the column, may be null
     * @return shown text, empty for a cell without value
     */
    public static String getCopyText(Object aCellData, String aFormattedText) {
        if (aFormattedText != null) {
            return aFormattedText;
        }
        return aCellData == null ? "" : aCellData.toString();
    }
    //
    /**
     * Copies the shown text of the selected cell of the given table to the clipboard, e.g. "53.34 %" for a share or the
     * value with the shown number of decimal places; a structure cell is copied as image like in the other tables (see
     * {@link GuiUtil#copySelectedTableViewCellsToClipboard(TableView)}). If several cells are selected, the last one is
     * copied, like in the other tables. Needs the JavaFX application thread.
     *
     * @param aTableView table with cell selection
     * @param aCellTextFunction returns the shown text of a cell from its column and its value, or null if the value is
     *                          shown as is
     * @throws NullPointerException if a parameter is null
     */
    public static void copySelectedCellText(TableView<?> aTableView, BiFunction<TableColumn<?, ?>, Object, String> aCellTextFunction)
            throws NullPointerException {
        Objects.requireNonNull(aTableView, "Given table view is null.");
        Objects.requireNonNull(aCellTextFunction, "Given cell text function is null.");
        if (aTableView.getSelectionModel().getSelectedCells().isEmpty()) {
            return;
        }
        TablePosition<?, ?> tmpPosition = aTableView.getSelectionModel().getSelectedCells().getLast();
        TableColumn<?, ?> tmpColumn = tmpPosition.getTableColumn();
        if (tmpColumn == null || tmpPosition.getRow() < 0 || tmpPosition.getRow() >= aTableView.getItems().size()) {
            return;
        }
        Object tmpCellData = tmpColumn.getCellData(tmpPosition.getRow());
        if (tmpCellData instanceof ImageView) {
            //structures are copied as image, as in the other tables
            GuiUtil.copySelectedTableViewCellsToClipboard(aTableView);
            return;
        }
        ClipboardContent tmpContent = new ClipboardContent();
        tmpContent.putString(ClusteringTableUtil.getCopyText(tmpCellData, tmpCellData == null ? null
                : aCellTextFunction.apply(tmpColumn, tmpCellData)));
        Clipboard.getSystemClipboard().setContent(tmpContent);
    }
    //
    /**
     * Returns the representatives of all clusters of the given result in the order of the clusters (the largest cluster
     * first), i.e. the rows of the cluster table.
     *
     * @param aMoleculeList molecules of the result, the rows of the clustering
     * @param aResult clustering result
     * @return new modifiable list with one molecule per cluster
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the result has another number of rows than molecules are given
     */
    public static List<MoleculeDataModel> getRepresentatives(List<MoleculeDataModel> aMoleculeList, ClusteringResult aResult)
            throws NullPointerException, IllegalArgumentException {
        ClusteringTableUtil.checkRows(aMoleculeList, aResult);
        List<MoleculeDataModel> tmpRepresentatives = new ArrayList<>(aResult.getNumberOfClusters());
        for (int k = 0; k < aResult.getNumberOfClusters(); k++) {
            tmpRepresentatives.add(aMoleculeList.get(aResult.getRepresentativeRow(k)));
        }
        return tmpRepresentatives;
    }
    //
    /**
     * Returns the molecules of the given cluster of the current result of the given run in the order of typicality, the
     * order of every overview of the molecules of one cluster: the representative first, then the other members in
     * descending similarity to the representative, ties by ascending row index (see
     * {@link ClusterSimilarity#sortByTypicality(int[], int)}; the similarity is the one of "typical" in the diverse subset
     * and of "closest to the cluster centre" in the training/test split: rows of the prepared matrix compared with the
     * measure of the kernel of the run). The order does not depend on the order of any table. Only the vectors of the
     * members are calculated, so it is cheap enough to be calculated when the overview is opened.
     *
     * @param aRun clustering run
     * @param aSummary summary of a cluster of the current result of the run
     * @return new list of the members of the cluster
     * @throws NullPointerException if a parameter is null
     * @throws IndexOutOfBoundsException if a member row is not a row of the run
     */
    public static List<MoleculeDataModel> getClusterMolecules(ClusteringRun aRun, ClusterSummary aSummary)
            throws NullPointerException, IndexOutOfBoundsException {
        Objects.requireNonNull(aRun, "Given run is null.");
        Objects.requireNonNull(aSummary, "Given cluster summary is null.");
        List<MoleculeDataModel> tmpMoleculeList = aRun.getMolecules();
        int[] tmpRows = new ClusterSimilarity(aRun).sortByTypicality(aSummary.memberRows(), aSummary.representativeRow());
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>(tmpRows.length);
        for (int tmpRow : tmpRows) {
            tmpMolecules.add(tmpMoleculeList.get(tmpRow));
        }
        return tmpMolecules;
    }
    //
    /**
     * Returns the length of the bar of every cluster relative to the largest cluster: the size of the cluster divided
     * by the size of the largest cluster, so that the largest cluster has the full length 1.
     *
     * @param aClusterSizes sizes of the clusters, all at least 1
     * @return bar fractions in (0,1] in the order of the given sizes; empty for no cluster
     * @throws NullPointerException if the array is null
     * @throws IllegalArgumentException if a size is smaller than 1
     */
    public static double[] computeBarFractions(int[] aClusterSizes) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aClusterSizes, "Given cluster sizes are null.");
        int tmpLargestSize = 0;
        for (int tmpSize : aClusterSizes) {
            if (tmpSize < 1) {
                throw new IllegalArgumentException("A cluster size is smaller than 1: " + tmpSize);
            }
            tmpLargestSize = Math.max(tmpLargestSize, tmpSize);
        }
        double[] tmpFractions = new double[aClusterSizes.length];
        for (int k = 0; k < aClusterSizes.length; k++) {
            tmpFractions[k] = (double) aClusterSizes[k] / tmpLargestSize;
        }
        return tmpFractions;
    }
    //
    /**
     * Returns the labels of a cluster representative in the overview, from the longest to the shortest; the overview
     * shows the first one that fits below the structure: "Cluster 3: 12 (5.17 %)", "3: 12 (5.17 %)", "3: 12" and "12".
     *
     * @param aClusterNumber cluster number, starting at 1
     * @param aSize number of molecules of the cluster
     * @param aShare share of the cluster in the clustered molecules as fraction
     * @return labels from the longest to the shortest
     */
    public static String[] createOverviewLabels(int aClusterNumber, int aSize, double aShare) {
        String tmpShare = ClusteringTableUtil.formatShare(aShare);
        return new String[] {
                String.format(Locale.ROOT, Message.get("ClusteringTableUtil.overviewLabel.long"), aClusterNumber, aSize, tmpShare),
                String.format(Locale.ROOT, Message.get("ClusteringTableUtil.overviewLabel.medium"), aClusterNumber, aSize, tmpShare),
                String.format(Locale.ROOT, Message.get("ClusteringTableUtil.overviewLabel.short"), aClusterNumber, aSize),
                Integer.toString(aSize)
        };
    }
    //
    /**
     * Returns the labels of the representatives of all clusters of the given result in the order of the clusters, see
     * {@link #createOverviewLabels(int, int, double)}.
     *
     * @param aResult clustering result
     * @return one array of labels per cluster
     * @throws NullPointerException if the result is null
     */
    public static List<String[]> createOverviewLabels(ClusteringResult aResult) throws NullPointerException {
        Objects.requireNonNull(aResult, "Given result is null.");
        List<String[]> tmpLabels = new ArrayList<>(aResult.getNumberOfClusters());
        for (int k = 0; k < aResult.getNumberOfClusters(); k++) {
            tmpLabels.add(ClusteringTableUtil.createOverviewLabels(ClusteringResult.toClusterNumber(k), aResult.getClusterSize(k),
                    aResult.getClusterShare(k)));
        }
        return tmpLabels;
    }
    //
    /**
     * Returns the bar fractions of all clusters of the given result in the order of the clusters, see
     * {@link #computeBarFractions(int[])}.
     *
     * @param aResult clustering result
     * @return one fraction per cluster
     * @throws NullPointerException if the result is null
     */
    public static List<Double> computeBarFractions(ClusteringResult aResult) throws NullPointerException {
        Objects.requireNonNull(aResult, "Given result is null.");
        double[] tmpFractions = ClusteringTableUtil.computeBarFractions(aResult.getClusterSizes());
        List<Double> tmpList = new ArrayList<>(tmpFractions.length);
        for (double tmpFraction : tmpFractions) {
            tmpList.add(tmpFraction);
        }
        return tmpList;
    }
    //
    /**
     * Returns the cluster numbers that the cluster choice of the histogram window lists: the selected clusters (check
     * boxes of the clustering tab) in ascending order, or all clusters if none is selected; the shown cluster is listed
     * in addition if it is not selected (e.g. a cluster whose profile was opened from the overview of the
     * representatives). Numbers outside 1 to the number of clusters are ignored.
     *
     * @param aNumberOfClusters number of clusters of the result
     * @param aSelectedClusterNumberCollection numbers of the selected clusters; empty for no selection
     * @param aShownClusterNumber number of the shown cluster; 0 for none
     * @return new list of cluster numbers in ascending order
     * @throws NullPointerException if the collection is null
     */
    public static List<Integer> getClusterChoiceNumbers(int aNumberOfClusters, Collection<Integer> aSelectedClusterNumberCollection,
                                                        int aShownClusterNumber) throws NullPointerException {
        Objects.requireNonNull(aSelectedClusterNumberCollection, "Given cluster numbers are null.");
        TreeSet<Integer> tmpNumbers = new TreeSet<>();
        for (Integer tmpNumber : aSelectedClusterNumberCollection) {
            if (tmpNumber != null && tmpNumber >= 1 && tmpNumber <= aNumberOfClusters) {
                tmpNumbers.add(tmpNumber);
            }
        }
        if (tmpNumbers.isEmpty()) {
            for (int i = 1; i <= aNumberOfClusters; i++) {
                tmpNumbers.add(i);
            }
        }
        if (aShownClusterNumber >= 1 && aShownClusterNumber <= aNumberOfClusters) {
            tmpNumbers.add(aShownClusterNumber);
        }
        return new ArrayList<>(tmpNumbers);
    }
    //
    /**
     * Returns the cluster that the histogram window shows after the selection of the clusters changed: the shown
     * cluster if it is still selected or no cluster is selected, otherwise the first selected cluster.
     *
     * @param aNumberOfClusters number of clusters of the result
     * @param aSelectedClusterNumberCollection numbers of the selected clusters; empty for no selection
     * @param aShownClusterNumber number of the shown cluster; 0 for none
     * @return cluster number to show; 0 if the result has no cluster
     * @throws NullPointerException if the collection is null
     */
    public static int getShownClusterAfterSelectionChange(int aNumberOfClusters, Collection<Integer> aSelectedClusterNumberCollection,
                                                          int aShownClusterNumber) throws NullPointerException {
        List<Integer> tmpSelected = ClusteringTableUtil.getClusterChoiceNumbers(aNumberOfClusters, aSelectedClusterNumberCollection, 0);
        if (tmpSelected.isEmpty()) {
            return 0;
        }
        return tmpSelected.contains(aShownClusterNumber) ? aShownClusterNumber : tmpSelected.getFirst();
    }
    //
    /**
     * Returns the cluster that a new histogram window of a clustering tab shows first: the cluster of the selected table
     * row if it is selected (check box) or no cluster is selected, otherwise the first selected cluster.
     *
     * @param aNumberOfClusters number of clusters of the result
     * @param aSelectedClusterNumberCollection numbers of the selected clusters; empty for no selection
     * @param aRowClusterNumber cluster of the selected table row; null if no row is selected
     * @return cluster number; 1 if the result has no cluster
     * @throws NullPointerException if the collection is null
     */
    public static int getInitialHistogramCluster(int aNumberOfClusters, Collection<Integer> aSelectedClusterNumberCollection,
                                                 Integer aRowClusterNumber) throws NullPointerException {
        int tmpShown = ClusteringTableUtil.getShownClusterAfterSelectionChange(aNumberOfClusters, aSelectedClusterNumberCollection,
                aRowClusterNumber == null ? 1 : aRowClusterNumber);
        return tmpShown == 0 ? 1 : tmpShown;
    }
    //
    /**
     * Returns the molecules of the given clusters in the order of the rows of the clustering, e.g. the rows of the tab
     * with the molecules of the selected clusters; molecules that could not be clustered are not included. The list
     * holds the given molecule objects, no copies.
     *
     * @param aMoleculeList molecules of the result, the rows of the clustering
     * @param aResult clustering result
     * @param aClusterNumberCollection numbers of the clusters (1 to n); other numbers are ignored
     * @return new list of the molecules of the clusters
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the result has another number of rows than molecules are given
     */
    public static List<MoleculeDataModel> getMoleculesOfClusters(List<MoleculeDataModel> aMoleculeList, ClusteringResult aResult,
                                                                 Collection<Integer> aClusterNumberCollection)
            throws NullPointerException, IllegalArgumentException {
        ClusteringTableUtil.checkRows(aMoleculeList, aResult);
        Objects.requireNonNull(aClusterNumberCollection, "Given cluster numbers are null.");
        Set<Integer> tmpNumbers = new HashSet<>(aClusterNumberCollection);
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>();
        for (int i = 0; i < aMoleculeList.size(); i++) {
            int tmpLabel = aResult.getLabel(i);
            if (tmpLabel >= 0 && tmpNumbers.contains(ClusteringResult.toClusterNumber(tmpLabel))) {
                tmpMolecules.add(aMoleculeList.get(i));
            }
        }
        return tmpMolecules;
    }
    //
    /**
     * Returns the title of the tab with the molecules of the given clusters: "Molecules - Cluster 2" for one cluster,
     * "Molecules - Clusters 2, 5" for up to {@value #MAXIMUM_NUMBER_OF_CLUSTERS_IN_TITLE} clusters, otherwise
     * "Molecules - 7 clusters".
     *
     * @param aClusterNumberList numbers of the clusters in ascending order, at least one
     * @return title
     * @throws NullPointerException if the list is null
     * @throws IllegalArgumentException if the list is empty
     */
    public static String createClusterMoleculesTabTitle(List<Integer> aClusterNumberList) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aClusterNumberList, "Given cluster numbers are null.");
        if (aClusterNumberList.isEmpty()) {
            throw new IllegalArgumentException("No cluster given.");
        }
        if (aClusterNumberList.size() == 1) {
            return String.format(Message.get("MainTabPane.clusterMoleculesTab.title.oneCluster"), aClusterNumberList.getFirst());
        }
        if (aClusterNumberList.size() <= ClusteringTableUtil.MAXIMUM_NUMBER_OF_CLUSTERS_IN_TITLE) {
            return String.format(Message.get("MainTabPane.clusterMoleculesTab.title.someClusters"),
                    ClusteringTableUtil.joinClusterNumbers(aClusterNumberList));
        }
        return String.format(Message.get("MainTabPane.clusterMoleculesTab.title.manyClusters"), aClusterNumberList.size());
    }
    //
    /**
     * Returns the given cluster numbers separated by ", ", e.g. "2, 5, 7".
     *
     * @param aClusterNumberCollection cluster numbers in the order to show
     * @return text
     * @throws NullPointerException if the collection is null
     */
    public static String joinClusterNumbers(Collection<Integer> aClusterNumberCollection) throws NullPointerException {
        Objects.requireNonNull(aClusterNumberCollection, "Given cluster numbers are null.");
        List<String> tmpParts = new ArrayList<>(aClusterNumberCollection.size());
        for (Integer tmpNumber : aClusterNumberCollection) {
            tmpParts.add(String.valueOf(tmpNumber));
        }
        return String.join(", ", tmpParts);
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Checks that the given result has one row per given molecule.
     *
     * @param aMoleculeList molecules
     * @param aResult result
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the numbers differ
     */
    private static void checkRows(List<MoleculeDataModel> aMoleculeList, ClusteringResult aResult)
            throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        Objects.requireNonNull(aResult, "Given result is null.");
        if (aMoleculeList.size() != aResult.getRowCount()) {
            throw new IllegalArgumentException("The result has " + aResult.getRowCount() + " rows, but " + aMoleculeList.size()
                    + " molecules are given.");
        }
    }
    //</editor-fold>
}
