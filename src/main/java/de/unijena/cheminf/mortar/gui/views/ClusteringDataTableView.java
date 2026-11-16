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

package de.unijena.cheminf.mortar.gui.views;

import de.unijena.cheminf.mortar.configuration.IConfiguration;
import de.unijena.cheminf.mortar.gui.util.ClusteringTableUtil;
import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusterSummary;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.data.DataModelPropertiesForTableView;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;

import javafx.beans.property.ReadOnlyObjectWrapper;
import javafx.collections.FXCollections;
import javafx.collections.ObservableList;
import javafx.geometry.Pos;
import javafx.scene.Node;
import javafx.scene.control.ContextMenu;
import javafx.scene.control.Label;
import javafx.scene.control.MenuItem;
import javafx.scene.control.Pagination;
import javafx.scene.control.SeparatorMenuItem;
import javafx.scene.control.SortEvent;
import javafx.scene.control.TableCell;
import javafx.scene.control.TableColumn;
import javafx.scene.control.TableView;
import javafx.scene.control.cell.PropertyValueFactory;
import javafx.scene.image.Image;
import javafx.scene.image.ImageView;
import javafx.scene.layout.BorderPane;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.function.Function;

/**
 * Table view of the clustering tab: one row per cluster of a {@link ClusteringResult}, in the order of the clusters (the
 * largest first), with the cluster number, the structure and name of the representative of the cluster, the number of
 * molecules of the cluster and its share of the clustered molecules in percent (see
 * {@link ClusteringTableUtil#formatShare(double)}).
 * <p>
 * Like the other table views, the items are {@link MoleculeDataModel} instances, here the representatives of the
 * clusters; the cluster columns read their values from the {@link ClusterSummary} of the representative. The table is
 * shown page by page in a pagination; all columns are sorted over all pages, the numbers numerically.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringDataTableView extends TableView<MoleculeDataModel> implements IDataTableView {
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * TableColumn for the cluster number.
     */
    private final TableColumn<MoleculeDataModel, Integer> clusterColumn;
    /**
     * TableColumn for the 2D structure of the representative.
     */
    private final TableColumn<MoleculeDataModel, ImageView> structureColumn;
    /**
     * TableColumn for the name of the representative.
     */
    private final TableColumn<MoleculeDataModel, String> nameColumn;
    /**
     * TableColumn for the number of molecules of the cluster.
     */
    private final TableColumn<MoleculeDataModel, Integer> sizeColumn;
    /**
     * TableColumn for the share of the cluster in percent.
     */
    private final TableColumn<MoleculeDataModel, Double> shareColumn;
    /**
     * Map of a numeric column to the function that returns its value from a cluster summary.
     */
    private final Map<TableColumn<MoleculeDataModel, ?>, Function<ClusterSummary, Number>> numericColumnToValueFunctionMap;
    /**
     * Map of a representative (item) to the summary of its cluster, by identity.
     */
    private final Map<MoleculeDataModel, ClusterSummary> representativeToClusterMap;
    /**
     * MenuItem of the context menu to copy the selected cell to the clipboard.
     */
    private final MenuItem copyMenuItem;
    /**
     * MenuItem of the context menu to open the molecules of the cluster of the selected cell in the overview.
     */
    private final MenuItem clusterOverviewMenuItem;
    //</editor-fold>
    //
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * Observable list which contains all items of this table view, not only the ones of the shown page.
     */
    private ObservableList<MoleculeDataModel> itemsObservableList;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, creates the columns; the clusters are set via {@link #setClusters(List, ClusteringResult)}.
     *
     * @param aConfiguration configuration instance to read resource file paths from
     * @throws NullPointerException if the configuration is null
     */
    public ClusteringDataTableView(IConfiguration aConfiguration) throws NullPointerException {
        super();
        Objects.requireNonNull(aConfiguration, "Given configuration is null.");
        this.itemsObservableList = FXCollections.observableArrayList();
        this.representativeToClusterMap = new IdentityHashMap<>();
        this.numericColumnToValueFunctionMap = new IdentityHashMap<>(4);
        this.setEditable(false);
        this.getSelectionModel().setCellSelectionEnabled(true);
        //-clusterColumn
        this.clusterColumn = this.createNumericColumn("MainTabPane.clusteringTab.tableView.clusterColumn", ClusterSummary::clusterNumber,
                0.1);
        //-structureColumn
        this.structureColumn = new TableColumn<>();
        this.structureColumn.setGraphic(ClusteringDataTableView.createHeaderLabel("MainTabPane.clusteringTab.tableView.structureColumn"));
        this.structureColumn.setEditable(false);
        this.structureColumn.setSortable(false);
        this.structureColumn.setCellValueFactory(new PropertyValueFactory<>(DataModelPropertiesForTableView.STRUCTURE.getText()));
        this.structureColumn.setCellFactory(aColumn -> new TableCell<>() {
            @Override
            protected void updateItem(ImageView anItem, boolean anIsEmpty) {
                super.updateItem(anItem, anIsEmpty);
                this.setText(null);
                this.setGraphic(anIsEmpty ? null : anItem);
                this.setAlignment(Pos.CENTER);
            }
        });
        this.structureColumn.setMinWidth(150); //magic number, as in the fragments tab
        this.structureColumn.prefWidthProperty().bind(this.widthProperty().multiply(0.4)); //magic number
        this.getColumns().add(this.structureColumn);
        //-nameColumn
        this.nameColumn = new TableColumn<>();
        this.nameColumn.setGraphic(ClusteringDataTableView.createHeaderLabel("MainTabPane.clusteringTab.tableView.nameColumn"));
        this.nameColumn.setEditable(false);
        this.nameColumn.setSortable(true);
        this.nameColumn.setCellValueFactory(new PropertyValueFactory<>(DataModelPropertiesForTableView.NAME.getText()));
        this.nameColumn.setStyle("-fx-alignment: CENTER");
        this.nameColumn.prefWidthProperty().bind(this.widthProperty().multiply(0.25)); //magic number
        this.getColumns().add(this.nameColumn);
        //-sizeColumn
        this.sizeColumn = this.createNumericColumn("MainTabPane.clusteringTab.tableView.sizeColumn", ClusterSummary::size, 0.12);
        //-shareColumn, in percent with a fixed number of decimal places
        this.shareColumn = new TableColumn<>();
        this.shareColumn.setGraphic(ClusteringDataTableView.createHeaderLabel("MainTabPane.clusteringTab.tableView.shareColumn"));
        this.shareColumn.setEditable(false);
        this.shareColumn.setSortable(true);
        this.shareColumn.setCellValueFactory(aCellData -> {
            ClusterSummary tmpSummary = this.representativeToClusterMap.get(aCellData.getValue());
            return new ReadOnlyObjectWrapper<>(tmpSummary == null ? null : ClusteringTableUtil.toPercentage(tmpSummary.share()));
        });
        this.shareColumn.setCellFactory(aColumn -> new TableCell<>() {
            @Override
            protected void updateItem(Double anItem, boolean anIsEmpty) {
                super.updateItem(anItem, anIsEmpty);
                this.setText(anIsEmpty || anItem == null ? null : ClusteringTableUtil.formatPercentage(anItem));
            }
        });
        this.shareColumn.setStyle("-fx-alignment: CENTER-RIGHT");
        this.shareColumn.prefWidthProperty().bind(this.widthProperty().multiply(0.12)); //magic number
        this.numericColumnToValueFunctionMap.put(this.shareColumn, ClusterSummary::share);
        this.getColumns().add(this.shareColumn);
        //context menu
        ContextMenu tmpContextMenu = new ContextMenu();
        this.setContextMenu(tmpContextMenu);
        //-copyMenuItem
        this.copyMenuItem = new MenuItem(Message.get("TableView.contextMenu.copyMenuItem"));
        String tmpCopyIconURL = this.getClass().getClassLoader().getResource(
                aConfiguration.getProperty("mortar.imagesFolder")
                        + aConfiguration.getProperty("mortar.icon.copy.name")).toExternalForm();
        this.copyMenuItem.setGraphic(new ImageView(new Image(tmpCopyIconURL)));
        tmpContextMenu.getItems().add(this.copyMenuItem);
        //-clusterOverviewMenuItem
        this.clusterOverviewMenuItem = new MenuItem(Message.get("MainTabPane.clusteringTab.contextMenu.clusterOverviewMenuItem"));
        tmpContextMenu.getItems().addAll(new SeparatorMenuItem(), this.clusterOverviewMenuItem);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Sets the clusters of the given result as rows of this table: the representatives of the clusters in the order of
     * the clusters. The page shown has to be updated by the caller, e.g. via the pagination.
     *
     * @param aMoleculeList molecules of the result, the rows of the clustering
     * @param aResult clustering result
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the result has another number of rows than molecules are given
     */
    public void setClusters(List<MoleculeDataModel> aMoleculeList, ClusteringResult aResult) throws NullPointerException, IllegalArgumentException {
        List<MoleculeDataModel> tmpRepresentatives = ClusteringTableUtil.getRepresentatives(aMoleculeList, aResult);
        this.representativeToClusterMap.clear();
        List<ClusterSummary> tmpSummaries = aResult.getClusterSummaries();
        for (int k = 0; k < tmpSummaries.size(); k++) {
            this.representativeToClusterMap.put(tmpRepresentatives.get(k), tmpSummaries.get(k));
        }
        this.getSortOrder().clear();
        this.setItemsList(tmpRepresentatives);
    }
    //
    /**
     * Creates a page for the pagination based on the page index and the rows per page setting.
     *
     * @param aPageIndex index of the page
     * @param aSettingsContainer SettingsContainer with the rows per page setting
     * @return page of the pagination
     */
    public Node createClusteringTableViewPage(int aPageIndex, SettingsContainer aSettingsContainer) {
        this.showPage(aPageIndex, aSettingsContainer.getRowsPerPageSetting());
        return new BorderPane(this);
    }
    //
    /**
     * Shows the items of the given page in this table view, without creating a new page node (e.g. after new clusters
     * were set while the first page is shown).
     *
     * @param aPageIndex index of the page
     * @param aRowsPerPage number of rows per page
     */
    public void showPage(int aPageIndex, int aRowsPerPage) {
        int tmpFromIndex = Math.min(aPageIndex * aRowsPerPage, this.itemsObservableList.size());
        int tmpToIndex = Math.min(tmpFromIndex + aRowsPerPage, this.itemsObservableList.size());
        List<MoleculeDataModel> tmpItems = this.itemsObservableList.subList(tmpFromIndex, tmpToIndex);
        for (MoleculeDataModel tmpMoleculeDataModel : tmpItems) {
            tmpMoleculeDataModel.setStructureImageWidth(this.structureColumn.getWidth());
        }
        GuiUtil.setImageStructureHeight(this, this.getHeight(), aRowsPerPage);
        this.setItems(FXCollections.observableArrayList(tmpItems));
        this.scrollTo(0);
    }
    //
    /**
     * Adds change listeners to the height of the table view and the width of the structure column which set the size
     * of the structure images of the items and refresh the table view.
     *
     * @param aSettingsContainer SettingsContainer with the rows per page setting
     */
    @Override
    public void addTableViewHeightListener(SettingsContainer aSettingsContainer) {
        this.heightProperty().addListener((anObservable, anOldValue, aNewValue) -> {
            GuiUtil.setImageStructureHeight(this, aNewValue.doubleValue(), aSettingsContainer.getRowsPerPageSetting());
            this.refresh();
        });
        this.structureColumn.widthProperty().addListener((anObservable, anOldValue, aNewValue) -> {
            for (MoleculeDataModel tmpMoleculeDataModel : this.getItems()) {
                tmpMoleculeDataModel.setStructureImageWidth(aNewValue.doubleValue());
            }
            this.refresh();
        });
    }
    //
    /**
     * Sorts all items (not only the ones of the shown page) according to the first column of the sort order of the
     * given sort event and shows the items of the current page in the new order: the numeric columns by their values,
     * the name column via {@link GuiUtil#sortTableViewGlobally(SortEvent, Pagination, int)}. The sorting is stable.
     *
     * @param anEvent sort event of this table view
     * @param aPagination pagination that shows this table view
     * @param aRowsPerPage number of rows per page
     */
    @SuppressWarnings({"unchecked", "rawtypes"})
    public void sortGlobally(SortEvent<TableView<MoleculeDataModel>> anEvent, Pagination aPagination, int aRowsPerPage) {
        if (anEvent == null || this.getSortOrder().isEmpty()) {
            return;
        }
        TableColumn<MoleculeDataModel, ?> tmpSortColumn = this.getSortOrder().getFirst();
        Function<ClusterSummary, Number> tmpValueFunction = this.numericColumnToValueFunctionMap.get(tmpSortColumn);
        if (tmpValueFunction == null) {
            //name column, sorted via its property like in the other tabs
            GuiUtil.sortTableViewGlobally((SortEvent) anEvent, aPagination, aRowsPerPage);
            return;
        }
        Comparator<MoleculeDataModel> tmpComparator = Comparator.comparingDouble(
                aMolecule -> tmpValueFunction.apply(this.representativeToClusterMap.get(aMolecule)).doubleValue());
        this.itemsObservableList.sort(tmpSortColumn.getSortType() == TableColumn.SortType.ASCENDING ? tmpComparator : tmpComparator.reversed());
        this.showPage(aPagination.getCurrentPageIndex(), aRowsPerPage);
    }
    //
    /**
     * Returns the text of a cell as it is shown, for copying: the share in percent with two decimal places (e.g.
     * "53.34 %"), the other values as they are (the numbers as integers).
     *
     * @param aColumn column of the cell
     * @param aCellData value of the cell
     * @return shown text, null if the value is shown as is
     */
    public String getCellText(TableColumn<?, ?> aColumn, Object aCellData) {
        if (aColumn == this.shareColumn && aCellData instanceof Double tmpPercentage) {
            return ClusteringTableUtil.formatPercentage(tmpPercentage);
        }
        return null;
    }
    //
    /**
     * Returns the summary of the cluster of the given row item.
     *
     * @param aRepresentative item of this table view, the representative of a cluster
     * @return cluster summary or null if the item is no row of this table view
     */
    public ClusterSummary getCluster(MoleculeDataModel aRepresentative) {
        return this.representativeToClusterMap.get(aRepresentative);
    }
    //
    /**
     * Returns the summary of the cluster of the row of the first selected cell.
     *
     * @return cluster summary or null if no cell is selected
     */
    public ClusterSummary getSelectedCluster() {
        if (this.getSelectionModel().getSelectedCells().isEmpty()) {
            return null;
        }
        int tmpRow = this.getSelectionModel().getSelectedCells().getFirst().getRow();
        if (tmpRow < 0 || tmpRow >= this.getItems().size()) {
            return null;
        }
        return this.representativeToClusterMap.get(this.getItems().get(tmpRow));
    }
    //</editor-fold>
    //
    //<editor-fold desc="properties" defaultstate="collapsed">
    /**
     * Returns the column of the cluster number.
     *
     * @return cluster column
     */
    public TableColumn<MoleculeDataModel, Integer> getClusterColumn() {
        return this.clusterColumn;
    }
    //
    /**
     * Returns the column which shows the 2D structure of the representative.
     *
     * @return structure column
     */
    public TableColumn<MoleculeDataModel, ImageView> getStructureColumn() {
        return this.structureColumn;
    }
    //
    /**
     * Returns the column of the name of the representative.
     *
     * @return name column
     */
    public TableColumn<MoleculeDataModel, String> getNameColumn() {
        return this.nameColumn;
    }
    //
    /**
     * Returns the column of the number of molecules of the cluster.
     *
     * @return size column
     */
    public TableColumn<MoleculeDataModel, Integer> getSizeColumn() {
        return this.sizeColumn;
    }
    //
    /**
     * Returns the column of the share of the cluster in percent.
     *
     * @return share column
     */
    public TableColumn<MoleculeDataModel, Double> getShareColumn() {
        return this.shareColumn;
    }
    //
    /**
     * Returns the menu item to copy the selected cell.
     *
     * @return copy menu item
     */
    public MenuItem getCopyMenuItem() {
        return this.copyMenuItem;
    }
    //
    /**
     * Returns the menu item to open the molecules of the cluster of the selected cell in the overview.
     *
     * @return cluster overview menu item
     */
    public MenuItem getClusterOverviewMenuItem() {
        return this.clusterOverviewMenuItem;
    }
    //
    /**
     * Returns the items of this table view (all pages), the representatives of the clusters.
     *
     * @return list of all items
     */
    @Override
    public List<MoleculeDataModel> getItemsList() {
        return this.itemsObservableList;
    }
    //
    /**
     * Sets the given list of representatives as items of this table view; every one must be a key of the cluster map
     * set via {@link #setClusters(List, ClusteringResult)}. The list is copied into a modifiable list, which is sorted in
     * place when a column is sorted.
     *
     * @param aListOfMolecules list of representatives
     */
    @Override
    public void setItemsList(List<MoleculeDataModel> aListOfMolecules) {
        this.itemsObservableList = FXCollections.observableList(new ArrayList<>(aListOfMolecules));
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Creates a numeric column whose values are taken from the cluster summary of the row, adds it to this table (after
     * the columns added before) and registers it for the global sorting.
     *
     * @param aMessageKeyPrefix prefix of the message keys of the header text and tooltip
     * @param aValueFunction function returning the value from a cluster summary
     * @param aWidthFraction fraction of the table width of the preferred column width
     * @return new column
     */
    private TableColumn<MoleculeDataModel, Integer> createNumericColumn(String aMessageKeyPrefix, Function<ClusterSummary, Integer> aValueFunction,
                                                                     double aWidthFraction) {
        TableColumn<MoleculeDataModel, Integer> tmpColumn = new TableColumn<>();
        tmpColumn.setGraphic(ClusteringDataTableView.createHeaderLabel(aMessageKeyPrefix));
        tmpColumn.setEditable(false);
        tmpColumn.setSortable(true);
        tmpColumn.setCellValueFactory(aCellData -> {
            ClusterSummary tmpSummary = this.representativeToClusterMap.get(aCellData.getValue());
            return new ReadOnlyObjectWrapper<>(tmpSummary == null ? null : aValueFunction.apply(tmpSummary));
        });
        tmpColumn.setStyle("-fx-alignment: CENTER-RIGHT");
        tmpColumn.prefWidthProperty().bind(this.widthProperty().multiply(aWidthFraction));
        this.numericColumnToValueFunctionMap.put(tmpColumn, aValueFunction::apply);
        this.getColumns().add(tmpColumn);
        return tmpColumn;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Creates the header label of a column with its tooltip, from the message keys "[prefix].header" and
     * "[prefix].tooltip".
     *
     * @param aMessageKeyPrefix prefix of the message keys
     * @return header label
     */
    private static Label createHeaderLabel(String aMessageKeyPrefix) {
        Label tmpLabel = new Label(Message.get(aMessageKeyPrefix + ".header"));
        tmpLabel.setTooltip(GuiUtil.createTooltip(Message.get(aMessageKeyPrefix + ".tooltip")));
        return tmpLabel;
    }
    //</editor-fold>
}
