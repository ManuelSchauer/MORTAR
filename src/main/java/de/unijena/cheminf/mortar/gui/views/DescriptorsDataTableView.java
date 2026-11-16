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
import de.unijena.cheminf.mortar.gui.util.FeatureTableUtil;
import de.unijena.cheminf.mortar.gui.util.GuiDefinitions;
import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureColumn;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureKind;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.data.DataModelPropertiesForTableView;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.descriptor.Descriptor;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;

import javafx.beans.binding.Bindings;
import javafx.beans.binding.DoubleBinding;
import javafx.beans.property.ReadOnlyObjectWrapper;
import javafx.collections.FXCollections;
import javafx.collections.ObservableList;
import javafx.geometry.Pos;
import javafx.scene.Node;
import javafx.scene.control.ContextMenu;
import javafx.scene.control.Label;
import javafx.scene.control.MenuItem;
import javafx.scene.control.Pagination;
import javafx.scene.control.SortEvent;
import javafx.scene.control.TableCell;
import javafx.scene.control.TableColumn;
import javafx.scene.control.TableView;
import javafx.scene.control.cell.PropertyValueFactory;
import javafx.scene.control.cell.TextFieldTableCell;
import javafx.scene.image.Image;
import javafx.scene.image.ImageView;
import javafx.scene.layout.BorderPane;
import javafx.util.converter.DefaultStringConverter;

import java.util.ArrayList;
import java.util.Collections;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;

/**
 * Table view of the descriptor tab: one row per molecule with its name, its structure and one column per component of
 * a molecular descriptor of a {@link FeatureMatrix} (see {@link FeatureKind#MOLECULAR_DESCRIPTOR}). The fingerprint bit
 * columns of the matrix are not shown (there are hundreds of them), see {@link #getNumberOfHiddenColumns()}; they are
 * part of the CSV export.
 * <p>
 * The items are {@link MoleculeDataModel} instances, the rows of the matrix; the value columns read their values from
 * the matrix via the row index of the molecule. Values of integer-valued columns are shown as integers, other values
 * with a fixed number of decimal places, missing values as empty cells; all value columns are sorted numerically over
 * all pages, see {@link FeatureTableUtil}. All columns have the same width, the width of the table divided by the
 * number of columns (whole pixels) but at least {@link GuiDefinitions#GUI_DESCRIPTORS_TABLE_VIEW_MINIMUM_COLUMN_WIDTH};
 * with many descriptors the table scrolls horizontally. Like the other table views, it is shown page by page in a pagination.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class DescriptorsDataTableView extends TableView<MoleculeDataModel> implements IDataTableView {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Width that is subtracted from the inner width of the table before it is divided among the columns, so that
     * rounding never makes the columns wider than the table (which would show a horizontal scroll bar).
     */
    private static final double COLUMN_WIDTH_RESERVE = 2.0;
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Matrix with the values of the molecules.
     */
    private final FeatureMatrix featureMatrix;
    /**
     * TableColumn for the name of the molecule.
     */
    private final TableColumn<MoleculeDataModel, String> nameColumn;
    /**
     * TableColumn for the 2D structure of the molecule.
     */
    private final TableColumn<MoleculeDataModel, ImageView> structureColumn;
    /**
     * Value columns in the order of the matrix.
     */
    private final List<TableColumn<MoleculeDataModel, Number>> valueColumnList;
    /**
     * Map of a value column to the index of its column in the matrix.
     */
    private final Map<TableColumn<MoleculeDataModel, ?>, Integer> valueColumnToMatrixColumnIndexMap;
    /**
     * Width of every column, see the class description.
     */
    private final DoubleBinding columnWidthBinding;
    /**
     * ContextMenu of the TableView.
     */
    private final ContextMenu contextMenu;
    /**
     * MenuItem of the ContextMenu to copy the selected cell to the clipboard.
     */
    private final MenuItem copyMenuItem;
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
     * Constructor, creates the columns of the given matrix; the items are set via {@link #setItemsList(List)}.
     *
     * @param aFeatureMatrix matrix with the values of the molecules
     * @param aConfiguration configuration instance to read resource file paths from
     * @throws NullPointerException if a parameter is null
     */
    public DescriptorsDataTableView(FeatureMatrix aFeatureMatrix, IConfiguration aConfiguration) throws NullPointerException {
        super();
        this.featureMatrix = Objects.requireNonNull(aFeatureMatrix, "Given feature matrix is null.");
        Objects.requireNonNull(aConfiguration, "Given configuration is null.");
        this.itemsObservableList = FXCollections.observableArrayList();
        this.setEditable(false);
        this.getSelectionModel().setCellSelectionEnabled(true);
        //fixed column widths, with many descriptors the table scrolls horizontally
        this.setColumnResizePolicy(TableView.UNCONSTRAINED_RESIZE_POLICY);
        this.valueColumnList = new ArrayList<>();
        this.valueColumnToMatrixColumnIndexMap = new IdentityHashMap<>();
        //-nameColumn
        this.nameColumn = new TableColumn<>(Message.get("MainTabPane.descriptorsTab.tableView.nameColumn.header"));
        this.nameColumn.setEditable(false);
        this.nameColumn.setSortable(true);
        this.nameColumn.setCellValueFactory(new PropertyValueFactory<>(DataModelPropertiesForTableView.NAME.getText()));
        this.nameColumn.setCellFactory(aColumn -> {
            TextFieldTableCell<MoleculeDataModel, String> tmpCell = new TextFieldTableCell<>(new DefaultStringConverter());
            tmpCell.setAlignment(Pos.CENTER);
            return tmpCell;
        });
        //-structureColumn
        this.structureColumn = new TableColumn<>(Message.get("MainTabPane.descriptorsTab.tableView.structureColumn.header"));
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
        this.getColumns().add(this.nameColumn);
        this.getColumns().add(this.structureColumn);
        //-value columns, only the molecular descriptors
        for (int tmpColumnIndex : aFeatureMatrix.getColumnIndices(FeatureKind.MOLECULAR_DESCRIPTOR)) {
            TableColumn<MoleculeDataModel, Number> tmpValueColumn = this.createValueColumn(tmpColumnIndex);
            this.valueColumnList.add(tmpValueColumn);
            this.valueColumnToMatrixColumnIndexMap.put(tmpValueColumn, tmpColumnIndex);
            this.getColumns().add(tmpValueColumn);
        }
        //-all columns equally wide
        this.columnWidthBinding = Bindings.createDoubleBinding(() -> FeatureTableUtil.computeColumnWidth(
                this.getAvailableColumnWidth(), this.getColumns().size(), GuiDefinitions.GUI_DESCRIPTORS_TABLE_VIEW_MINIMUM_COLUMN_WIDTH),
                this.widthProperty(), this.insetsProperty());
        for (TableColumn<MoleculeDataModel, ?> tmpColumn : this.getColumns()) {
            tmpColumn.setResizable(false);
            tmpColumn.setReorderable(false);
            tmpColumn.prefWidthProperty().bind(this.columnWidthBinding);
        }
        //context menu
        this.contextMenu = new ContextMenu();
        this.setContextMenu(this.contextMenu);
        //-copyMenuItem
        this.copyMenuItem = new MenuItem(Message.get("TableView.contextMenu.copyMenuItem"));
        String tmpCopyIconURL = this.getClass().getClassLoader().getResource(
                aConfiguration.getProperty("mortar.imagesFolder")
                        + aConfiguration.getProperty("mortar.icon.copy.name")).toExternalForm();
        this.copyMenuItem.setGraphic(new ImageView(new Image(tmpCopyIconURL)));
        this.contextMenu.getItems().add(this.copyMenuItem);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Creates a page for the pagination based on the page index and the rows per page setting.
     *
     * @param aPageIndex index of the page
     * @param aSettingsContainer SettingsContainer with the rows per page setting
     * @return page of the pagination
     */
    public Node createDescriptorsTableViewPage(int aPageIndex, SettingsContainer aSettingsContainer) {
        int tmpRowsPerPage = aSettingsContainer.getRowsPerPageSetting();
        int tmpFromIndex = Math.min(aPageIndex * tmpRowsPerPage, this.itemsObservableList.size());
        int tmpToIndex = Math.min(tmpFromIndex + tmpRowsPerPage, this.itemsObservableList.size());
        List<MoleculeDataModel> tmpItems = this.itemsObservableList.subList(tmpFromIndex, tmpToIndex);
        for (MoleculeDataModel tmpMoleculeDataModel : tmpItems) {
            tmpMoleculeDataModel.setStructureImageWidth(this.structureColumn.getWidth());
        }
        this.setImageStructureHeight(this.getHeight(), tmpRowsPerPage);
        this.setItems(FXCollections.observableArrayList(tmpItems));
        this.scrollTo(0);
        return new BorderPane(this);
    }
    //
    /**
     * Adds change listeners to the height of the table view and the width of the structure column which set the size
     * of the structure images of the items and refresh the table view. The height of a horizontal scroll bar is always
     * left free, see {@link #setImageStructureHeight(double, int)}. If the image height is too small, it is set to
     * GuiDefinitions.GUI_STRUCTURE_IMAGE_MIN_HEIGHT.
     *
     * @param aSettingsContainer SettingsContainer with the rows per page setting
     */
    @Override
    public void addTableViewHeightListener(SettingsContainer aSettingsContainer) {
        this.heightProperty().addListener((anObservable, anOldValue, aNewValue) -> {
            this.setImageStructureHeight(aNewValue.doubleValue(), aSettingsContainer.getRowsPerPageSetting());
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
     * given sort event and shows the items of the current page in the new order: value columns numerically, see
     * {@link FeatureTableUtil#sortByFeatureColumn(List, FeatureMatrix, int, boolean)}, the name column via
     * {@link GuiUtil#sortTableViewGlobally(SortEvent, Pagination, int)}.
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
        Integer tmpMatrixColumnIndex = this.valueColumnToMatrixColumnIndexMap.get(tmpSortColumn);
        if (tmpMatrixColumnIndex == null) {
            //name column, sorted via its property like in the other tabs
            GuiUtil.sortTableViewGlobally((SortEvent) anEvent, aPagination, aRowsPerPage);
            return;
        }
        FeatureTableUtil.sortByFeatureColumn(this.itemsObservableList, this.featureMatrix, tmpMatrixColumnIndex,
                tmpSortColumn.getSortType() == TableColumn.SortType.ASCENDING);
        int tmpFromIndex = Math.min(aPagination.getCurrentPageIndex() * aRowsPerPage, this.itemsObservableList.size());
        int tmpToIndex = Math.min(tmpFromIndex + aRowsPerPage, this.itemsObservableList.size());
        this.getItems().setAll(this.itemsObservableList.subList(tmpFromIndex, tmpToIndex));
    }
    //
    /**
     * Returns the number of value columns, i.e. the shown molecular descriptor components.
     *
     * @return number of shown value columns
     */
    public int getNumberOfShownValueColumns() {
        return this.valueColumnList.size();
    }
    //
    /**
     * Returns the number of columns of the matrix that are not shown, i.e. the fingerprint bits.
     *
     * @return number of columns of the matrix that are not shown
     */
    public int getNumberOfHiddenColumns() {
        return this.featureMatrix.getColumnCount() - this.valueColumnList.size();
    }
    //</editor-fold>
    //
    //<editor-fold desc="properties" defaultstate="collapsed">
    /**
     * Returns the matrix with the values of the molecules.
     *
     * @return feature matrix
     */
    public FeatureMatrix getFeatureMatrix() {
        return this.featureMatrix;
    }
    //
    /**
     * Returns the column that holds the name of the molecule.
     *
     * @return name column
     */
    public TableColumn<MoleculeDataModel, String> getNameColumn() {
        return this.nameColumn;
    }
    //
    /**
     * Returns the column which shows the 2D structure of the molecule.
     *
     * @return structure column
     */
    public TableColumn<MoleculeDataModel, ImageView> getStructureColumn() {
        return this.structureColumn;
    }
    //
    /**
     * Returns the value columns in the order of the matrix.
     *
     * @return unmodifiable list of value columns
     */
    public List<TableColumn<MoleculeDataModel, Number>> getValueColumns() {
        return Collections.unmodifiableList(this.valueColumnList);
    }
    //
    /**
     * Returns the index of the column of the matrix that is shown in the given value column.
     *
     * @param aColumn column of this table view
     * @return column index in the matrix or -1 if the column is no value column of this table view
     */
    public int getMatrixColumnIndex(TableColumn<MoleculeDataModel, ?> aColumn) {
        Integer tmpIndex = this.valueColumnToMatrixColumnIndexMap.get(aColumn);
        return tmpIndex == null ? -1 : tmpIndex;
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
     * Returns the items of this table view (all pages) as a list of {@link MoleculeDataModel} objects.
     *
     * @return list of all items
     */
    @Override
    public List<MoleculeDataModel> getItemsList() {
        return this.itemsObservableList;
    }
    //
    /**
     * Sets the given list of {@link MoleculeDataModel} objects as items of this table view; every molecule must be a
     * row of the matrix. The list is sorted in place when a column is sorted, so it must be modifiable.
     *
     * @param aListOfMolecules list of molecules
     */
    @Override
    public void setItemsList(List<MoleculeDataModel> aListOfMolecules) {
        this.itemsObservableList = FXCollections.observableList(aListOfMolecules);
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Creates the column of the given matrix column: header with the component name and the display name of the
     * descriptor as tooltip, numeric cells, see the class description.
     *
     * @param aColumnIndex index of the column in the matrix
     * @return new value column
     */
    private TableColumn<MoleculeDataModel, Number> createValueColumn(int aColumnIndex) {
        FeatureColumn tmpFeatureColumn = this.featureMatrix.getColumn(aColumnIndex);
        boolean tmpIsIntegerValued = tmpFeatureColumn.isIntegerValued();
        TableColumn<MoleculeDataModel, Number> tmpColumn = new TableColumn<>();
        Label tmpHeaderLabel = new Label(tmpFeatureColumn.name());
        tmpHeaderLabel.setTooltip(GuiUtil.createTooltip(DescriptorsDataTableView.getHeaderTooltipText(tmpFeatureColumn)));
        tmpColumn.setGraphic(tmpHeaderLabel);
        tmpColumn.setEditable(false);
        tmpColumn.setSortable(true);
        tmpColumn.setComparator(FeatureTableUtil.CELL_VALUE_COMPARATOR);
        tmpColumn.setCellValueFactory(aCellData -> {
            int tmpRowIndex = this.featureMatrix.getRowIndex(aCellData.getValue());
            return new ReadOnlyObjectWrapper<>(tmpRowIndex < 0 ? null
                    : FeatureTableUtil.toCellValue(this.featureMatrix.getValue(tmpRowIndex, aColumnIndex), tmpIsIntegerValued));
        });
        tmpColumn.setCellFactory(aColumn -> new TableCell<>() {
            @Override
            protected void updateItem(Number anItem, boolean anIsEmpty) {
                super.updateItem(anItem, anIsEmpty);
                this.setText(anIsEmpty ? null : FeatureTableUtil.formatCellValue(anItem));
                this.setAlignment(Pos.CENTER);
            }
        });
        return tmpColumn;
    }
    //
    /**
     * Returns the inner width of the table available for the columns.
     *
     * @return available width
     */
    private double getAvailableColumnWidth() {
        return this.getWidth() - this.snappedLeftInset() - this.snappedRightInset() - DescriptorsDataTableView.COLUMN_WIDTH_RESERVE;
    }
    //
    /**
     * Sets the height of the structure images of all items so that the given number of rows fills the given table
     * height minus the height of a horizontal scroll bar, see
     * {@link GuiUtil#setImageStructureHeight(TableView, double, int)}. The room for the scroll bar is always left free,
     * also if the table does not scroll horizontally: otherwise the rows would need a vertical scroll bar whenever the
     * horizontal one appears, which narrows the table so that the horizontal scroll bar would stay.
     *
     * @param aTableHeight height of the table
     * @param aRowsPerPage number of rows per page
     */
    private void setImageStructureHeight(double aTableHeight, int aRowsPerPage) {
        GuiUtil.setImageStructureHeight(this, aTableHeight, aRowsPerPage);
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Returns the tooltip of the header of a value column: the display name of the descriptor the column belongs to,
     * or the column name if the column does not belong to a known descriptor.
     *
     * @param aFeatureColumn column of the matrix
     * @return tooltip text
     */
    private static String getHeaderTooltipText(FeatureColumn aFeatureColumn) {
        try {
            return Descriptor.valueOf(aFeatureColumn.groupName()).getName();
        } catch (IllegalArgumentException anException) {
            //not a descriptor, e.g. a feature of another source
            return aFeatureColumn.name();
        }
    }
    //</editor-fold>
}
