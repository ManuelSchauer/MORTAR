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

package de.unijena.cheminf.mortar.gui.controls;

import de.unijena.cheminf.mortar.controller.TabNames;
import de.unijena.cheminf.mortar.gui.util.GuiDefinitions;

import javafx.geometry.HPos;
import javafx.geometry.Insets;
import javafx.geometry.Pos;
import javafx.geometry.VPos;
import javafx.scene.Node;
import javafx.scene.control.Pagination;
import javafx.scene.control.Tab;
import javafx.scene.control.TableView;
import javafx.scene.layout.ColumnConstraints;
import javafx.scene.layout.GridPane;
import javafx.scene.layout.HBox;
import javafx.scene.layout.Priority;
import javafx.scene.layout.Region;
import javafx.scene.layout.RowConstraints;
import javafx.scene.layout.VBox;

/**
 * Custom tab which contains a grid pane with a paginated table view and a bar below the table. The bar holds two rows
 * of action buttons on the left, the navigation of the pagination in the centre (horizontally and vertically), and
 * the view buttons on the right. The nodes of the bar are added via the dedicated methods of this class.
 *
 * @author Felix Baensch
 * @version 1.0.0.0
 */
public class GridTabForTableView extends Tab {
    //<editor-fold desc="private class variables">
    /**
     * GridPane to align nodes.
     */
    private final GridPane gridPane;
    /**
     * Pagination for table view.
     */
    private Pagination pagination;
    /**
     * Encapsulated table view.
     */
    private final TableView tableView;
    /**
     * HBox for the first (upper) row of action buttons on the left of the bar.
     */
    private final HBox firstActionRowHBox;
    /**
     * HBox for the second (lower) row of action buttons on the left of the bar.
     */
    private final HBox secondActionRowHBox;
    /**
     * HBox for the view buttons on the right of the bar.
     */
    private final HBox viewButtonsHBox;
    //</editor-fold>
    //
    //<editor-fold desc="Constructors">
    /**
     * Constructor. Creates a 'No Title' grid tab
     *
     * @param aTableView TableView to add
     */
    public GridTabForTableView(TableView aTableView) {
        this("No Title", "", aTableView);
    }
    //
    /**
     * Constructor.
     *
     * @param aTitle String title of Tab
     * @param anIdString String ID of Tab
     * @param aTableView TableView to add
     */
    public GridTabForTableView(String aTitle, String anIdString, TableView aTableView) {
        super();
        this.setText(aTitle);
        this.setClosable(false);
        this.setId(anIdString);
        this.tableView = aTableView;
        //gridPane with the pagination spanning both rows and the bar nodes in the second row on top of it
        this.gridPane = new GridPane();
        this.setContent(this.gridPane);
        RowConstraints tmpRowCon1 = new RowConstraints();
        tmpRowCon1.setFillHeight(true);
        tmpRowCon1.setVgrow(Priority.ALWAYS);
        this.gridPane.getRowConstraints().add(tmpRowCon1);
        RowConstraints tmpRowCon2 = new RowConstraints();
        tmpRowCon2.setMaxHeight(GuiDefinitions.GUI_TABLE_VIEW_TAB_BAR_HEIGHT);
        tmpRowCon2.setMinHeight(GuiDefinitions.GUI_TABLE_VIEW_TAB_BAR_HEIGHT);
        tmpRowCon2.setPrefHeight(GuiDefinitions.GUI_TABLE_VIEW_TAB_BAR_HEIGHT);
        tmpRowCon2.setVgrow(Priority.NEVER);
        this.gridPane.getRowConstraints().add(tmpRowCon2);
        ColumnConstraints tmpColCon1 = new ColumnConstraints();
        tmpColCon1.setFillWidth(true);
        tmpColCon1.setHgrow(Priority.ALWAYS);
        this.gridPane.getColumnConstraints().add(tmpColCon1);
        //action buttons on the left, two rows of the height of a button each
        this.firstActionRowHBox = this.createBarHBox(Pos.CENTER_LEFT);
        this.firstActionRowHBox.setMinHeight(GuiDefinitions.GUI_BUTTON_HEIGHT_VALUE);
        this.firstActionRowHBox.setPrefHeight(GuiDefinitions.GUI_BUTTON_HEIGHT_VALUE);
        this.secondActionRowHBox = this.createBarHBox(Pos.CENTER_LEFT);
        this.secondActionRowHBox.setMinHeight(GuiDefinitions.GUI_BUTTON_HEIGHT_VALUE);
        this.secondActionRowHBox.setPrefHeight(GuiDefinitions.GUI_BUTTON_HEIGHT_VALUE);
        VBox tmpActionButtonsVBox = new VBox(this.firstActionRowHBox, this.secondActionRowHBox);
        tmpActionButtonsVBox.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE));
        tmpActionButtonsVBox.setSpacing(GuiDefinitions.GUI_SPACING_VALUE);
        tmpActionButtonsVBox.setAlignment(Pos.CENTER_LEFT);
        tmpActionButtonsVBox.setMaxWidth(Region.USE_PREF_SIZE);
        tmpActionButtonsVBox.setPickOnBounds(false);
        GridPane.setHalignment(tmpActionButtonsVBox, HPos.LEFT);
        GridPane.setValignment(tmpActionButtonsVBox, VPos.CENTER);
        this.gridPane.add(tmpActionButtonsVBox, 0, 1);
        //view buttons on the right, vertically centred
        this.viewButtonsHBox = this.createBarHBox(Pos.CENTER_RIGHT);
        this.viewButtonsHBox.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE));
        this.viewButtonsHBox.setMaxWidth(Region.USE_PREF_SIZE);
        GridPane.setHalignment(this.viewButtonsHBox, HPos.RIGHT);
        GridPane.setValignment(this.viewButtonsHBox, VPos.CENTER);
        this.gridPane.add(this.viewButtonsHBox, 0, 1);
    }
    //</editor-fold>
    //
    //<editor-fold desc="Public methods">
    /**
     * Adds the given node to the first (upper) row of action buttons on the left of the bar, after the nodes already
     * added to this row.
     *
     * @param aNode Node to add
     */
    public void addNodeToFirstActionRow(Node aNode) {
        this.firstActionRowHBox.getChildren().add(aNode);
    }
    //
    /**
     * Adds the given node to the second (lower) row of action buttons on the left of the bar, after the nodes already
     * added to this row.
     *
     * @param aNode Node to add
     */
    public void addNodeToSecondActionRow(Node aNode) {
        this.secondActionRowHBox.getChildren().add(aNode);
    }
    //
    /**
     * Adds the given node to the view buttons on the right of the bar, after the nodes already added there.
     *
     * @param aNode Node to add
     */
    public void addNodeToViewButtonRow(Node aNode) {
        this.viewButtonsHBox.getChildren().add(aNode);
    }
    //
    /**
     * Adds given Pagination to GridPane. The pagination spans the whole tab, behind the nodes of the bar; if it uses
     * a CustomPaginationSkin, its navigation is fixed to the height of the bar, so the page content ends where the
     * bar begins and the navigation is centred in the bar.
     * Necessary to add the pagination via MainViewController
     *
     * @param aPagination Pagination to add
     */
    public void addPaginationToGridPane(Pagination aPagination) {
        this.pagination = aPagination;
        if (this.pagination.getSkin() instanceof CustomPaginationSkin tmpCustomPaginationSkin) {
            tmpCustomPaginationSkin.setNavigationHeight(GuiDefinitions.GUI_TABLE_VIEW_TAB_BAR_HEIGHT);
        }
        GridPane.setConstraints(this.pagination, 0, 0, 1, 2);
        //added first, so that the bar nodes lie on top of the (transparent) navigation area and stay clickable
        this.gridPane.getChildren().addFirst(this.pagination);
    }
    //
    /**
     * Sets the given string as title of this tab.
     *
     * @param aTitle String
     */
    public void setTitle(String aTitle) {
        this.setText(aTitle);
    }
    //
    /**
     * Returns Pagination.
     *
     * @return pagination
     */
    public Pagination getPagination() {
        return this.pagination;
    }
    //
    /**
     * Returns TableView.
     *
     * @return tableView
     */
    public TableView getTableView() {
        return this.tableView;
    }
    //
    /**
     * Returns the title of this tab.
     *
     * @return title
     */
    public String getTitle() {
        return this.getText();
    }
    //
    /**
     * Returns the name of the fragmentation used. For a tab without a fragmentation name in its title (e.g. the
     * molecules or the descriptors tab), the tab ID is returned. For a clustering tab, the number of clusters at the end
     * of the title is not part of the name, e.g. "BRICS" for "Clustering - BRICS (12)".
     *
     * @return fragmentation name
     */
    public String getFragmentationNameOutOfTitle() {
        if (this.getId().equals(TabNames.MOLECULES.name())) {
            return TabNames.MOLECULES.name();
        }
        String[] tmpTitleParts = this.getText().split("-", 2);
        if (tmpTitleParts.length < 2) {
            return this.getId();
        }
        String tmpName = tmpTitleParts[1].trim();
        if (this.getId().equals(TabNames.CLUSTERING.name())) {
            tmpName = tmpName.replaceFirst("\\s*\\(\\d+\\)$", "");
        }
        return tmpName;
    }
    //</editor-fold>
    //
    //<editor-fold desc="Private methods">
    /**
     * Creates an empty HBox for buttons of the bar with the default spacing and the given alignment.
     *
     * @param anAlignment alignment of the buttons in the HBox
     * @return HBox
     */
    private HBox createBarHBox(Pos anAlignment) {
        HBox tmpHBox = new HBox();
        tmpHBox.setSpacing(GuiDefinitions.GUI_SPACING_VALUE);
        tmpHBox.setAlignment(anAlignment);
        tmpHBox.setPickOnBounds(false);
        return tmpHBox;
    }
    //</editor-fold>
}
