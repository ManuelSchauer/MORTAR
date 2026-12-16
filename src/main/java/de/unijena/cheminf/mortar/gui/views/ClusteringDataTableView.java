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
import de.unijena.cheminf.mortar.gui.util.GuiDefinitions;
import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusterSummary;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.data.DataModelPropertiesForTableView;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;

import javafx.beans.property.BooleanProperty;
import javafx.beans.property.ReadOnlyIntegerProperty;
import javafx.beans.property.ReadOnlyIntegerWrapper;
import javafx.beans.property.ReadOnlyObjectWrapper;
import javafx.beans.property.SimpleBooleanProperty;
import javafx.beans.value.ChangeListener;
import javafx.collections.FXCollections;
import javafx.collections.ObservableList;
import javafx.geometry.Pos;
import javafx.scene.Node;
import javafx.scene.control.CheckBox;
import javafx.scene.control.ContextMenu;
import javafx.scene.control.Label;
import javafx.scene.control.MenuItem;
import javafx.scene.control.Pagination;
import javafx.scene.control.SeparatorMenuItem;
import javafx.scene.control.SortEvent;
import javafx.scene.control.TableCell;
import javafx.scene.control.TableColumn;
import javafx.scene.control.TableView;
import javafx.scene.control.cell.CheckBoxTableCell;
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
 * <p>
 * The first column selects clusters with a check box per cluster and a check box in its header that selects or
 * deselects all clusters, built like the selection column of the molecules tab ({@link MoleculesDataTableView}: same
 * cell type, header control, width and action of the header check box). The selection is a state of this table, not of
 * the molecules (the representatives keep their own selection of the molecules tab); all clusters are selected when
 * new clusters are set (see {@link #setClusters(List, ClusteringResult)}), since the cluster numbers change. It is kept
 * across pages and when the table is sorted; a change of a check box is reported to the listener set via
 * {@link #setOnClusterSelectionChanged(Runnable)}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringDataTableView extends TableView<MoleculeDataModel> implements IDataTableView {
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * TableColumn with the check box that selects the cluster.
     */
    private final TableColumn<MoleculeDataModel, Boolean> selectionColumn;
    /**
     * CheckBox in the header of the selection column to select or deselect all clusters.
     */
    private final CheckBox selectAllCheckBox;
    /**
     * Map of a representative (item) to the selection state of its cluster, by identity.
     */
    private final Map<MoleculeDataModel, BooleanProperty> representativeToSelectionMap;
    /**
     * Number of selected clusters.
     */
    private final ReadOnlyIntegerWrapper selectedClusterCount;
    /**
     * Listener of the selection states of the clusters.
     */
    private final ChangeListener<Boolean> selectionListener;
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
    /**
     * True while the check box in the header sets the selection of all clusters, so that the single changes are not
     * evaluated.
     */
    private boolean isSelectAllCheckBoxAction;
    /**
     * Called after the selection of the clusters was changed by the user; null for none.
     */
    private Runnable clusterSelectionChangedListener;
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
        this.representativeToSelectionMap = new IdentityHashMap<>();
        this.selectedClusterCount = new ReadOnlyIntegerWrapper(this, "numberOfSelectedClusters", 0);
        this.isSelectAllCheckBoxAction = false;
        //only the selection column is editable
        this.setEditable(true);
        this.getSelectionModel().setCellSelectionEnabled(true);
        //-selectionColumn, as in the molecules tab
        this.selectionColumn = new TableColumn<>();
        this.selectAllCheckBox = new CheckBox();
        this.selectAllCheckBox.setAllowIndeterminate(true);
        this.selectAllCheckBox.setSelected(true);
        this.selectionColumn.setGraphic(this.selectAllCheckBox);
        this.selectionColumn.setMinWidth(GuiDefinitions.GUI_MOLECULES_TAB_TABLEVIEW_SELECTION_COLUMN_WIDTH);
        this.selectionColumn.prefWidthProperty().bind(this.widthProperty().multiply(0.05)); //magic number, as in the molecules tab
        this.selectionColumn.setResizable(false);
        this.selectionColumn.setEditable(true);
        this.selectionColumn.setSortable(false);
        this.selectionColumn.setCellValueFactory(aCellData -> this.representativeToSelectionMap.get(aCellData.getValue()));
        this.selectionColumn.setCellFactory(aColumn -> new CheckBoxTableCell<>());
        this.getColumns().add(this.selectionColumn);
        this.selectAllCheckBox.setOnAction(anEvent -> {
            //a click selects all clusters unless all are selected, then it deselects all; the indeterminate state only
            //shows that some clusters are selected and is never the result of a click (a check box that allows this
            //state goes from "not selected" to it first)
            if (this.selectAllCheckBox.isIndeterminate()) {
                this.selectAllCheckBox.setIndeterminate(false);
                this.selectAllCheckBox.setSelected(true);
            }
            //the state of the header check box decides, the single changes are not evaluated
            this.isSelectAllCheckBoxAction = true;
            try {
                for (BooleanProperty tmpSelection : this.representativeToSelectionMap.values()) {
                    tmpSelection.set(this.selectAllCheckBox.isSelected());
                }
            } finally {
                this.isSelectAllCheckBoxAction = false;
            }
            this.updateNumberOfSelectedClusters();
            this.notifyClusterSelectionChanged();
        });
        this.selectionListener = (anObservable, anOldValue, aNewValue) -> {
            if (this.isSelectAllCheckBoxAction) {
                return;
            }
            this.updateNumberOfSelectedClusters();
            this.updateSelectAllCheckBox();
            this.notifyClusterSelectionChanged();
        };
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
        this.structureColumn.prefWidthProperty().bind(this.widthProperty().multiply(0.35)); //magic number, 0.05 less for the selection column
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
        for (BooleanProperty tmpSelection : this.representativeToSelectionMap.values()) {
            tmpSelection.removeListener(this.selectionListener);
        }
        this.representativeToSelectionMap.clear();
        List<ClusterSummary> tmpSummaries = aResult.getClusterSummaries();
        for (int k = 0; k < tmpSummaries.size(); k++) {
            this.representativeToClusterMap.put(tmpRepresentatives.get(k), tmpSummaries.get(k));
            //all clusters are selected, as the molecules after an import
            BooleanProperty tmpSelection = new SimpleBooleanProperty(true);
            tmpSelection.addListener(this.selectionListener);
            this.representativeToSelectionMap.put(tmpRepresentatives.get(k), tmpSelection);
        }
        this.selectAllCheckBox.setSelected(true);
        this.selectAllCheckBox.setIndeterminate(false);
        this.updateNumberOfSelectedClusters();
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
    //
    /**
     * Returns the numbers of the selected clusters (check box in the selection column).
     *
     * @return new list of cluster numbers in ascending order, empty if no cluster is selected
     */
    public List<Integer> getSelectedClusterNumbers() {
        List<Integer> tmpNumbers = new ArrayList<>(this.representativeToSelectionMap.size());
        for (Map.Entry<MoleculeDataModel, BooleanProperty> tmpEntry : this.representativeToSelectionMap.entrySet()) {
            if (tmpEntry.getValue().get()) {
                tmpNumbers.add(this.representativeToClusterMap.get(tmpEntry.getKey()).clusterNumber());
            }
        }
        tmpNumbers.sort(Comparator.naturalOrder());
        return tmpNumbers;
    }
    //
    /**
     * Returns the selection state of the cluster with the given number, which the check box of its row shows.
     *
     * @param aClusterNumber cluster number (1 to n)
     * @return selection property, null if there is no such cluster
     */
    public BooleanProperty getClusterSelectionProperty(int aClusterNumber) {
        for (Map.Entry<MoleculeDataModel, ClusterSummary> tmpEntry : this.representativeToClusterMap.entrySet()) {
            if (tmpEntry.getValue().clusterNumber() == aClusterNumber) {
                return this.representativeToSelectionMap.get(tmpEntry.getKey());
            }
        }
        return null;
    }
    //
    /**
     * Returns whether the given event target lies in a cell of the selection column, e.g. to ignore a double click on a
     * check box.
     *
     * @param aTarget target of a mouse event
     * @return true if the target is in a cell of the selection column
     */
    public boolean isInSelectionColumn(Object aTarget) {
        for (Node tmpNode = aTarget instanceof Node tmpTargetNode ? tmpTargetNode : null; tmpNode != null && tmpNode != this;
                tmpNode = tmpNode.getParent()) {
            if (tmpNode instanceof TableCell<?, ?> tmpCell) {
                return tmpCell.getTableColumn() == this.selectionColumn;
            }
        }
        return false;
    }
    //
    /**
     * Sets the listener that is called after the user changed the selection of the clusters (a check box of a row or
     * the check box in the header); not called when new clusters are set.
     *
     * @param aListener listener, null for none
     */
    public void setOnClusterSelectionChanged(Runnable aListener) {
        this.clusterSelectionChangedListener = aListener;
    }
    //
    /**
     * Returns the number of selected clusters.
     *
     * @return read-only property
     */
    public ReadOnlyIntegerProperty numberOfSelectedClustersProperty() {
        return this.selectedClusterCount.getReadOnlyProperty();
    }
    //</editor-fold>
    //
    //<editor-fold desc="properties" defaultstate="collapsed">
    /**
     * Returns the column with the check box that selects the cluster.
     *
     * @return selection column
     */
    public TableColumn<MoleculeDataModel, Boolean> getSelectionColumn() {
        return this.selectionColumn;
    }
    //
    /**
     * Returns the check box in the header of the selection column that selects or deselects all clusters.
     *
     * @return check box
     */
    public CheckBox getSelectAllCheckBox() {
        return this.selectAllCheckBox;
    }
    //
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
     * Updates the number of selected clusters.
     */
    private void updateNumberOfSelectedClusters() {
        int tmpCount = 0;
        for (BooleanProperty tmpSelection : this.representativeToSelectionMap.values()) {
            if (tmpSelection.get()) {
                tmpCount++;
            }
        }
        this.selectedClusterCount.set(tmpCount);
    }
    //
    /**
     * Sets the state of the check box in the header after a check box of a row was changed, as the molecules tab does
     * it: selected if all clusters are selected, not selected if none is, otherwise indeterminate.
     */
    private void updateSelectAllCheckBox() {
        int tmpCount = this.selectedClusterCount.get();
        if (tmpCount == this.representativeToSelectionMap.size()) {
            this.selectAllCheckBox.setSelected(true);
            this.selectAllCheckBox.setIndeterminate(false);
        } else if (tmpCount == 0) {
            this.selectAllCheckBox.setSelected(false);
            this.selectAllCheckBox.setIndeterminate(false);
        } else {
            this.selectAllCheckBox.setSelected(false);
            this.selectAllCheckBox.setIndeterminate(true);
        }
    }
    //
    /**
     * Calls the listener of the selection of the clusters, if one is set.
     */
    private void notifyClusterSelectionChanged() {
        if (this.clusterSelectionChangedListener != null) {
            this.clusterSelectionChangedListener.run();
        }
    }
    //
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
