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
import de.unijena.cheminf.mortar.model.clustering.ClusterSummary;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import javafx.scene.control.TableColumn;
import javafx.scene.control.TablePosition;
import javafx.scene.control.TableView;
import javafx.scene.image.ImageView;
import javafx.scene.input.Clipboard;
import javafx.scene.input.ClipboardContent;

import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Objects;
import java.util.function.BiFunction;

/**
 * Helper methods for the display of a clustering result that do not need the JavaFX toolkit: the share of a cluster as
 * text, the representatives of the clusters as rows of the cluster table, the molecules of a cluster, and the labels
 * and bar lengths of the overview of the cluster representatives. Only the copying of the shown text of a table cell to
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
     * Returns the molecules of the given cluster: the representative first, then the other members in the order of the
     * rows.
     *
     * @param aMoleculeList molecules of the result, the rows of the clustering
     * @param aSummary summary of the cluster
     * @return new list of the members of the cluster
     * @throws NullPointerException if a parameter is null
     * @throws IndexOutOfBoundsException if a member row is not a row of the given list
     */
    public static List<MoleculeDataModel> getClusterMolecules(List<MoleculeDataModel> aMoleculeList, ClusterSummary aSummary)
            throws NullPointerException, IndexOutOfBoundsException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        Objects.requireNonNull(aSummary, "Given cluster summary is null.");
        int[] tmpMemberRows = aSummary.memberRows();
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>(tmpMemberRows.length);
        tmpMolecules.add(aMoleculeList.get(aSummary.representativeRow()));
        for (int tmpRow : tmpMemberRows) {
            if (tmpRow != aSummary.representativeRow()) {
                tmpMolecules.add(aMoleculeList.get(tmpRow));
            }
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
