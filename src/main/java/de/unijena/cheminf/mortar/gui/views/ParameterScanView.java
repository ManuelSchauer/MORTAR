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

import de.unijena.cheminf.mortar.gui.util.ClusteringTableUtil;
import de.unijena.cheminf.mortar.gui.util.GuiDefinitions;
import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ParameterScan;
import de.unijena.cheminf.mortar.model.clustering.algorithm.ResolutionScale;

import javafx.beans.property.ReadOnlyObjectWrapper;
import javafx.geometry.Insets;
import javafx.geometry.Pos;
import javafx.scene.control.Button;
import javafx.scene.control.ContextMenu;
import javafx.scene.control.Label;
import javafx.scene.control.MenuItem;
import javafx.scene.control.SelectionMode;
import javafx.scene.control.TableCell;
import javafx.scene.control.TableColumn;
import javafx.scene.control.TableView;
import javafx.scene.control.TextField;
import javafx.scene.control.TitledPane;
import javafx.scene.layout.BorderPane;
import javafx.scene.layout.GridPane;
import javafx.scene.layout.HBox;
import javafx.scene.layout.Priority;
import javafx.scene.layout.Region;
import javafx.scene.layout.VBox;
import javafx.scene.text.Text;

import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.function.Function;

/**
 * View of the parameter scan of a clustering tab: at the top the two methods side by side, each in its own section
 * with its start button ("Range": from, to, step and "Scan"; "Target number of clusters": the wanted number and
 * "Search"), in the centre one table for both methods with one row per clustering and a line for messages below it, and
 * at the bottom "Use" and "CSV" on the left and "Cancel" and "Close" on the right. All buttons have the standard size.
 * The columns of the table are those of {@link ParameterScan#getTableHeader(ResolutionScale)}: the value of the
 * resolution parameter formatted by its scale, the numbers of clusters and singletons, the size and share of the
 * largest cluster (share formatted as in the clustering tab), the unclustered molecules, the epochs, and whether the
 * clustering converged and reached the cluster limit; the numeric columns sort numerically.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ParameterScanView extends BorderPane {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Space for the sort arrow and the padding of a column header beyond its text.
     */
    private static final double COLUMN_HEADER_RESERVE = 30.0;
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Start of the range.
     */
    private final TextField fromTextField;
    /**
     * End of the range.
     */
    private final TextField toTextField;
    /**
     * Step size of the range.
     */
    private final TextField stepTextField;
    /**
     * Starts the range scan.
     */
    private final Button rangeScanButton;
    /**
     * Wanted number of clusters.
     */
    private final TextField targetTextField;
    /**
     * Starts the target search.
     */
    private final Button targetSearchButton;
    /**
     * Table of the scan entries.
     */
    private final TableView<ParameterScan.ScanEntry> tableView;
    /**
     * Line for messages below the table.
     */
    private final Label messageLabel;
    /**
     * Takes the selected clustering into the clustering tab.
     */
    private final Button useButton;
    /**
     * Exports the table as CSV.
     */
    private final Button csvButton;
    /**
     * Cancels the running scan.
     */
    private final Button cancelButton;
    /**
     * Closes the window.
     */
    private final Button closeButton;
    /**
     * Menu item of the context menu of the table that copies the selected cell.
     */
    private final MenuItem copyMenuItem;
    /**
     * Formatters of the shown texts of the cells by their columns.
     */
    private final Map<TableColumn<ParameterScan.ScanEntry, ?>, Function<Object, String>> columnToFormatterMap;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, lays out the view.
     *
     * @param aScale resolution scale of the scanned run, for the parameter name and the formatting of its values
     * @throws NullPointerException if the scale is null
     */
    public ParameterScanView(ResolutionScale aScale) throws NullPointerException {
        super();
        Objects.requireNonNull(aScale, "Given scale is null.");
        //top: the two methods
        this.fromTextField = ParameterScanView.createTextField(Message.get("ParameterScanView.from.tooltip"));
        this.toTextField = ParameterScanView.createTextField(Message.get("ParameterScanView.to.tooltip"));
        this.stepTextField = ParameterScanView.createTextField(Message.get("ParameterScanView.step.tooltip"));
        this.rangeScanButton = GuiUtil.getButtonOfStandardSize(Message.get("ParameterScanView.rangeScanButton.text"));
        this.rangeScanButton.setTooltip(GuiUtil.createTooltip(Message.get("ParameterScanView.rangeScanButton.tooltip")));
        GridPane tmpRangeGrid = ParameterScanView.createGrid();
        tmpRangeGrid.addRow(0, ParameterScanView.createLabel(Message.get("ParameterScanView.from.text"), this.fromTextField),
                this.fromTextField, ParameterScanView.createLabel(Message.get("ParameterScanView.to.text"), this.toTextField), this.toTextField,
                ParameterScanView.createLabel(Message.get("ParameterScanView.step.text"), this.stepTextField), this.stepTextField,
                this.rangeScanButton);
        TitledPane tmpRangePane = new TitledPane(String.format(Message.get("ParameterScanView.range.title"),
                aScale.getParameterDisplayName()), tmpRangeGrid);
        tmpRangePane.setCollapsible(false);
        tmpRangePane.setTooltip(GuiUtil.createTooltip(Message.get("ParameterScanView.range.tooltip") + "\n" + aScale.getParameterTooltipText()));
        this.targetTextField = ParameterScanView.createTextField(Message.get("ParameterScanView.target.tooltip"));
        this.targetSearchButton = GuiUtil.getButtonOfStandardSize(Message.get("ParameterScanView.targetSearchButton.text"));
        this.targetSearchButton.setTooltip(GuiUtil.createTooltip(Message.get("ParameterScanView.targetSearchButton.tooltip")));
        GridPane tmpTargetGrid = ParameterScanView.createGrid();
        tmpTargetGrid.addRow(0, ParameterScanView.createLabel(Message.get("ParameterScanView.target.text"), this.targetTextField),
                this.targetTextField, this.targetSearchButton);
        TitledPane tmpTargetPane = new TitledPane(Message.get("ParameterScanView.targetSearch.title"), tmpTargetGrid);
        tmpTargetPane.setCollapsible(false);
        tmpTargetPane.setTooltip(GuiUtil.createTooltip(Message.get("ParameterScanView.targetSearch.tooltip")));
        HBox tmpMethodsBox = new HBox(GuiDefinitions.GUI_INSETS_VALUE, tmpRangePane, tmpTargetPane);
        tmpMethodsBox.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE, GuiDefinitions.GUI_INSETS_VALUE, 0.0, GuiDefinitions.GUI_INSETS_VALUE));
        this.setTop(tmpMethodsBox);
        //centre: table and message line
        this.tableView = new TableView<>();
        this.tableView.setColumnResizePolicy(TableView.CONSTRAINED_RESIZE_POLICY_ALL_COLUMNS);
        //cells are selected, so that a cell can be copied; several cells, so that a whole row can be marked (the best row
        // of a target search)
        this.tableView.getSelectionModel().setCellSelectionEnabled(true);
        this.tableView.getSelectionModel().setSelectionMode(SelectionMode.MULTIPLE);
        this.columnToFormatterMap = new IdentityHashMap<>(12);
        this.tableView.setPlaceholder(new Label(Message.get("ParameterScanView.table.placeholder")));
        List<String> tmpHeader = ParameterScan.getTableHeader(aScale);
        this.addColumn(tmpHeader.get(0), ParameterScan.ScanEntry::resolution, aScale::formatValue);
        this.addColumn(tmpHeader.get(1), ParameterScan.ScanEntry::numberOfClusters, Object::toString);
        this.addColumn(tmpHeader.get(2), ParameterScan.ScanEntry::numberOfSingletons, Object::toString);
        this.addColumn(tmpHeader.get(3), ParameterScan.ScanEntry::largestClusterSize, Object::toString);
        this.addColumn(tmpHeader.get(4), ParameterScan.ScanEntry::largestClusterShare, ClusteringTableUtil::formatShare);
        this.addColumn(tmpHeader.get(5), ParameterScan.ScanEntry::numberOfUnclusteredRows, Object::toString);
        this.addColumn(tmpHeader.get(6), ParameterScan.ScanEntry::numberOfEpochs, Object::toString);
        this.addColumn(tmpHeader.get(7), ParameterScan.ScanEntry::isConverged, ParameterScan::formatFlag);
        this.addColumn(tmpHeader.get(8), ParameterScan.ScanEntry::isClusterLimitReached, ParameterScan::formatFlag);
        this.copyMenuItem = new MenuItem(Message.get("TableView.contextMenu.copyMenuItem"));
        this.tableView.setContextMenu(new ContextMenu(this.copyMenuItem));
        VBox.setVgrow(this.tableView, Priority.ALWAYS);
        this.messageLabel = new Label();
        this.messageLabel.setWrapText(true);
        this.messageLabel.setMinHeight(Region.USE_PREF_SIZE);
        VBox tmpCenterBox = new VBox(GuiDefinitions.GUI_SPACING_VALUE, this.tableView, this.messageLabel);
        tmpCenterBox.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE, GuiDefinitions.GUI_INSETS_VALUE, 0.0, GuiDefinitions.GUI_INSETS_VALUE));
        this.setCenter(tmpCenterBox);
        //bottom: buttons
        this.useButton = GuiUtil.getButtonOfStandardSize(Message.get("ParameterScanView.useButton.text"));
        this.useButton.setTooltip(GuiUtil.createTooltip(Message.get("ParameterScanView.useButton.tooltip")));
        this.csvButton = GuiUtil.getButtonOfStandardSize(Message.get("ParameterScanView.csvButton.text"));
        this.csvButton.setTooltip(GuiUtil.createTooltip(Message.get("ParameterScanView.csvButton.tooltip")));
        this.cancelButton = GuiUtil.getButtonOfStandardSize(Message.get("ParameterScanView.cancelButton.text"));
        this.cancelButton.setTooltip(GuiUtil.createTooltip(Message.get("ParameterScanView.cancelButton.tooltip")));
        this.closeButton = GuiUtil.getButtonOfStandardSize(Message.get("HistogramView.cancelButton.text"));
        this.closeButton.setTooltip(GuiUtil.createTooltip(Message.get("ParameterScanView.closeButton.tooltip")));
        Region tmpSpacer = new Region();
        HBox.setHgrow(tmpSpacer, Priority.ALWAYS);
        HBox tmpButtonBox = new HBox(GuiDefinitions.GUI_SPACING_VALUE, this.useButton, this.csvButton, tmpSpacer, this.cancelButton,
                this.closeButton);
        tmpButtonBox.setAlignment(Pos.CENTER_LEFT);
        tmpButtonBox.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE));
        this.setBottom(tmpButtonBox);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the text field of the start of the range.
     *
     * @return text field
     */
    public TextField getFromTextField() {
        return this.fromTextField;
    }
    //
    /**
     * Returns the text field of the end of the range.
     *
     * @return text field
     */
    public TextField getToTextField() {
        return this.toTextField;
    }
    //
    /**
     * Returns the text field of the step size of the range.
     *
     * @return text field
     */
    public TextField getStepTextField() {
        return this.stepTextField;
    }
    //
    /**
     * Returns the button that starts the range scan.
     *
     * @return button
     */
    public Button getRangeScanButton() {
        return this.rangeScanButton;
    }
    //
    /**
     * Returns the text field of the wanted number of clusters.
     *
     * @return text field
     */
    public TextField getTargetTextField() {
        return this.targetTextField;
    }
    //
    /**
     * Returns the button that starts the target search.
     *
     * @return button
     */
    public Button getTargetSearchButton() {
        return this.targetSearchButton;
    }
    //
    /**
     * Returns the table of the scan entries.
     *
     * @return table view
     */
    public TableView<ParameterScan.ScanEntry> getTableView() {
        return this.tableView;
    }
    //
    /**
     * Returns the line for messages below the table.
     *
     * @return label
     */
    public Label getMessageLabel() {
        return this.messageLabel;
    }
    //
    /**
     * Returns the button "Use".
     *
     * @return button
     */
    public Button getUseButton() {
        return this.useButton;
    }
    //
    /**
     * Returns the button "CSV".
     *
     * @return button
     */
    public Button getCsvButton() {
        return this.csvButton;
    }
    //
    /**
     * Returns the button "Cancel".
     *
     * @return button
     */
    public Button getCancelButton() {
        return this.cancelButton;
    }
    //
    /**
     * Returns the button "Close".
     *
     * @return button
     */
    public Button getCloseButton() {
        return this.closeButton;
    }
    //
    /**
     * Returns the menu item "Copy" of the context menu of the table.
     *
     * @return menu item
     */
    public MenuItem getCopyMenuItem() {
        return this.copyMenuItem;
    }
    //
    /**
     * Returns the text of a cell of the table as it is shown, for copying, e.g. "0.3" for the resolution, "53.34 %" for
     * the share of the largest cluster and "yes" or "no" for a flag.
     *
     * @param aColumn column of the cell
     * @param aCellData value of the cell
     * @return shown text, null if the column is unknown or the value is null
     */
    public String getCellText(TableColumn<?, ?> aColumn, Object aCellData) {
        Function<Object, String> tmpFormatter = this.columnToFormatterMap.get(aColumn);
        return tmpFormatter == null || aCellData == null ? null : tmpFormatter.apply(aCellData);
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Adds a column to the table, see {@link #createColumn(String, Function, Function)}, and records its formatter for
     * {@link #getCellText(TableColumn, Object)}.
     *
     * @param aHeader header text
     * @param aGetter value of an entry
     * @param aFormatter text of a value
     * @param <T> type of the value
     */
    @SuppressWarnings("unchecked")
    private <T> void addColumn(String aHeader, Function<ParameterScan.ScanEntry, T> aGetter, Function<T, String> aFormatter) {
        TableColumn<ParameterScan.ScanEntry, T> tmpColumn = ParameterScanView.createColumn(aHeader, aGetter, aFormatter);
        this.tableView.getColumns().add(tmpColumn);
        this.columnToFormatterMap.put(tmpColumn, aValue -> aFormatter.apply((T) aValue));
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Creates a text field of the width of a standard button with right-aligned text.
     *
     * @param aTooltipText tooltip
     * @return new text field
     */
    private static TextField createTextField(String aTooltipText) {
        TextField tmpTextField = new TextField();
        tmpTextField.setTooltip(GuiUtil.createTooltip(aTooltipText));
        tmpTextField.setMinWidth(GuiDefinitions.GUI_BUTTON_WIDTH_VALUE);
        tmpTextField.setPrefWidth(GuiDefinitions.GUI_BUTTON_WIDTH_VALUE);
        tmpTextField.setMaxWidth(GuiDefinitions.GUI_BUTTON_WIDTH_VALUE);
        tmpTextField.setPrefHeight(GuiDefinitions.GUI_BUTTON_HEIGHT_VALUE);
        tmpTextField.setAlignment(Pos.CENTER_RIGHT);
        return tmpTextField;
    }
    //
    /**
     * Creates the label of the given field, with the tooltip of the field.
     *
     * @param aText text
     * @param aField field the label belongs to
     * @return new label
     */
    private static Label createLabel(String aText, TextField aField) {
        Label tmpLabel = new Label(aText);
        tmpLabel.setTooltip(aField.getTooltip());
        tmpLabel.setLabelFor(aField);
        tmpLabel.setMinWidth(Region.USE_PREF_SIZE);
        return tmpLabel;
    }
    //
    /**
     * Creates the grid of a method section.
     *
     * @return new grid
     */
    private static GridPane createGrid() {
        GridPane tmpGrid = new GridPane();
        tmpGrid.setHgap(GuiDefinitions.GUI_SPACING_VALUE);
        tmpGrid.setVgap(GuiDefinitions.GUI_SPACING_VALUE);
        tmpGrid.setAlignment(Pos.CENTER_LEFT);
        return tmpGrid;
    }
    //
    /**
     * Creates a column of the scan table whose cells hold the value of the given getter (so that the column sorts by the
     * value, numerically for numbers) and show it formatted.
     *
     * @param aHeader header text
     * @param aGetter value of an entry
     * @param aFormatter text of a value
     * @param <T> type of the value
     * @return new column
     */
    private static <T> TableColumn<ParameterScan.ScanEntry, T> createColumn(String aHeader, Function<ParameterScan.ScanEntry, T> aGetter,
                                                                            Function<T, String> aFormatter) {
        TableColumn<ParameterScan.ScanEntry, T> tmpColumn = new TableColumn<>(aHeader);
        tmpColumn.setCellValueFactory(aCellData -> new ReadOnlyObjectWrapper<>(aGetter.apply(aCellData.getValue())));
        tmpColumn.setCellFactory(aColumn -> new TableCell<>() {
            @Override
            protected void updateItem(T anItem, boolean anIsEmpty) {
                super.updateItem(anItem, anIsEmpty);
                this.setText(anIsEmpty || anItem == null ? null : aFormatter.apply(anItem));
                this.setAlignment(Pos.CENTER);
            }
        });
        tmpColumn.setEditable(false);
        tmpColumn.setReorderable(false);
        //the constrained resize policy keeps the proportions of the preferred widths, which fit the header texts
        tmpColumn.setPrefWidth(new Text(aHeader).getLayoutBounds().getWidth() + ParameterScanView.COLUMN_HEADER_RESERVE);
        return tmpColumn;
    }
    //</editor-fold>
}
