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

package de.unijena.cheminf.mortar.controller;

import de.unijena.cheminf.mortar.gui.controls.GridTabForTableView;
import de.unijena.cheminf.mortar.gui.util.ClusteringTableUtil;
import de.unijena.cheminf.mortar.gui.util.GuiDefinitions;
import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.gui.views.MoleculesDataTableView;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;

import javafx.beans.property.ReadOnlyObjectWrapper;
import javafx.event.EventHandler;
import javafx.scene.control.Button;
import javafx.scene.control.Label;
import javafx.scene.control.Pagination;
import javafx.scene.control.SortEvent;
import javafx.scene.control.TableColumn;
import javafx.scene.control.TableView;
import javafx.scene.control.Tooltip;
import javafx.stage.Stage;

import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.function.Consumer;

/**
 * Controls a tab with the molecules of the clusters that were selected in a clustering tab (button "Molecules" of the
 * clustering tab, see {@link ClusteringTabController#openClusterMoleculesTab()}), so that one or several clusters can be
 * fragmented or clustered on their own.
 * <p>
 * The tab is a snapshot of the clusters when it was opened: its rows are the molecules of these clusters in the order
 * of the rows of the clustering (molecules that could not be clustered are not included), held as a list of
 * <b>references</b> to the same {@link MoleculeDataModel} objects as the molecules tab shows them (no copies of
 * molecules, structures, properties or fragments); only the cluster number of every molecule is recorded, in a map by
 * identity. A later result of the clustering tab does not change the tab. The check boxes in the first column are
 * therefore the selection of the molecules themselves, the same state as in the molecules tab.
 * <p>
 * The table is a {@link MoleculesDataTableView}, as in the molecules tab (selection, name and structure, paging,
 * sorting, context menu), with an additional column "Cluster". The bar has the controls of the molecules tab, which
 * work on the selected molecules of this tab: the fragmentation button (the fragmentation of MORTAR, started via
 * {@link ClusteringViewController#getFragmentationStarter()}, so that it gives the usual fragments and items tabs) and
 * its "Cancel" button in the first row; the feature choice, "Descriptors" and the "Cancel" button of the clustering job
 * in the second row; "Overview" in the view buttons.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusterMoleculesTabController {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Fraction of the table width of the preferred width of the cluster column.
     */
    private static final double CLUSTER_COLUMN_WIDTH_FRACTION = 0.08;
    /**
     * Fraction of the table width of the preferred width of the structure column: as in the molecules tab, less the
     * width of the cluster column.
     */
    private static final double STRUCTURE_COLUMN_WIDTH_FRACTION = 0.796 - ClusterMoleculesTabController.CLUSTER_COLUMN_WIDTH_FRACTION;
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Controller of the clustering part of the main view.
     */
    private final ClusteringViewController clusteringViewController;
    /**
     * Main stage of the application.
     */
    private final Stage mainStage;
    /**
     * Global settings.
     */
    private final SettingsContainer settingsContainer;
    /**
     * Numbers of the clusters of the tab in ascending order.
     */
    private final List<Integer> clusterNumberList;
    /**
     * Molecules of the tab: references to the molecules of the clustering, in the order of its rows (sorted in place
     * when the table is sorted).
     */
    private final List<MoleculeDataModel> moleculeList;
    /**
     * Cluster number of every molecule of the tab, by identity.
     */
    private final Map<MoleculeDataModel, Integer> moleculeToClusterNumberMap;
    /**
     * Table of the molecules.
     */
    private final MoleculesDataTableView tableView;
    /**
     * Column of the cluster number.
     */
    private final TableColumn<MoleculeDataModel, Integer> clusterColumn;
    /**
     * Pagination of the table.
     */
    private final Pagination pagination;
    /**
     * The tab.
     */
    private final GridTabForTableView tab;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, creates the tab with the molecules of the given clusters of the given run, without adding it to the
     * tab pane.
     *
     * @param aClusteringViewController controller of the clustering part of the main view
     * @param aMainStage main stage of the application
     * @param aRun clustering run of the clustering tab
     * @param aClusterNumberList numbers of the selected clusters (1 to n), at least one
     * @param aSourceTitle title of the clustering tab, for the tooltip of the tab
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if no cluster is given
     */
    public ClusterMoleculesTabController(ClusteringViewController aClusteringViewController, Stage aMainStage, ClusteringRun aRun,
                                         List<Integer> aClusterNumberList, String aSourceTitle)
            throws NullPointerException, IllegalArgumentException {
        this.clusteringViewController = Objects.requireNonNull(aClusteringViewController, "Given clustering view controller is null.");
        this.mainStage = Objects.requireNonNull(aMainStage, "Given main stage is null.");
        Objects.requireNonNull(aRun, "Given run is null.");
        Objects.requireNonNull(aSourceTitle, "Given source title is null.");
        List<Integer> tmpNumbers = new ArrayList<>(Objects.requireNonNull(aClusterNumberList, "Given cluster numbers are null."));
        tmpNumbers.sort(Comparator.naturalOrder());
        this.clusterNumberList = Collections.unmodifiableList(tmpNumbers);
        this.settingsContainer = aClusteringViewController.getSettingsContainer();
        //references to the molecules of the run, no copies
        ClusteringResult tmpResult = aRun.getResult();
        this.moleculeList = ClusterMoleculesTabController.createMoleculeList(aRun, this.clusterNumberList);
        this.moleculeToClusterNumberMap = new IdentityHashMap<>(this.moleculeList.size() * 2);
        for (int i = 0; i < aRun.getMolecules().size(); i++) {
            int tmpLabel = tmpResult.getLabel(i);
            if (tmpLabel >= 0 && this.clusterNumberList.contains(ClusteringResult.toClusterNumber(tmpLabel))) {
                this.moleculeToClusterNumberMap.put(aRun.getMolecules().get(i), ClusteringResult.toClusterNumber(tmpLabel));
            }
        }
        //table as in the molecules tab, with the cluster column after the selection column
        this.tableView = new MoleculesDataTableView(aClusteringViewController.getConfiguration());
        this.tableView.setItemsList(this.moleculeList);
        this.clusterColumn = new TableColumn<>();
        Label tmpHeaderLabel = new Label(Message.get("MainTabPane.clusterMoleculesTab.clusterColumn.header"));
        tmpHeaderLabel.setTooltip(GuiUtil.createTooltip(Message.get("MainTabPane.clusterMoleculesTab.clusterColumn.tooltip")));
        this.clusterColumn.setGraphic(tmpHeaderLabel);
        this.clusterColumn.setEditable(false);
        this.clusterColumn.setSortable(true);
        this.clusterColumn.setCellValueFactory(aCellData -> new ReadOnlyObjectWrapper<>(this.moleculeToClusterNumberMap.get(aCellData.getValue())));
        this.clusterColumn.setStyle("-fx-alignment: CENTER");
        this.clusterColumn.prefWidthProperty().bind(this.tableView.widthProperty().multiply(ClusterMoleculesTabController.CLUSTER_COLUMN_WIDTH_FRACTION));
        this.tableView.getColumns().add(1, this.clusterColumn);
        this.tableView.getStructureColumn().prefWidthProperty().unbind();
        this.tableView.getStructureColumn().prefWidthProperty().bind(this.tableView.widthProperty()
                .multiply(ClusterMoleculesTabController.STRUCTURE_COLUMN_WIDTH_FRACTION));
        this.updateSelectAllCheckBox();
        this.tab = new GridTabForTableView(ClusteringTableUtil.createClusterMoleculesTabTitle(this.clusterNumberList),
                TabNames.CLUSTER_MOLECULES.name(), this.tableView);
        this.tab.setTooltip(GuiUtil.createTooltip(String.format(Message.get("MainTabPane.clusterMoleculesTab.tooltip"), aSourceTitle,
                ClusteringTableUtil.joinClusterNumbers(this.clusterNumberList), this.moleculeList.size())));
        this.pagination = ClusteringViewController.createPagination(this.moleculeList.size(), this.settingsContainer);
        this.pagination.setPageFactory(aPageIndex -> this.tableView.createMoleculeTableViewPage(aPageIndex, this.settingsContainer));
        this.tab.addPaginationToGridPane(this.pagination);
        this.createBar();
        //table behaviour as in the molecules tab
        this.tableView.addTableViewHeightListener(this.settingsContainer);
        this.tableView.getCopyMenuItem().setOnAction(anEvent -> GuiUtil.copySelectedTableViewCellsToClipboard(this.tableView));
        this.tableView.setOnKeyPressed(anEvent -> {
            if (GuiDefinitions.KEY_CODE_COPY.match(anEvent)) {
                GuiUtil.copySelectedTableViewCellsToClipboard(this.tableView);
            }
        });
        this.tableView.setOnSort((EventHandler<SortEvent<TableView>>) this::sortGlobally);
        this.tableView.widthProperty().addListener((anObservable, anOldValue, aNewValue) -> {
            for (Object tmpObject : this.tableView.getItems()) {
                ((MoleculeDataModel) tmpObject).setStructureImageWidth(this.tableView.getStructureColumn().getWidth());
            }
        });
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Opens the molecules of this tab in the overview, as "Overview" in the molecules tab; when the overview is closed
     * with a structure to return to, the page with this structure is shown and its cell selected.
     */
    public void openOverview() {
        ViewToolsManager tmpViewToolsManager = this.clusteringViewController.getViewToolsManager();
        tmpViewToolsManager.openOverviewView(this.mainStage, OverviewViewController.DataSources.MOLECULES_TAB, this.tab.getTitle(),
                this.tableView.getItemsList());
        int tmpIndex = tmpViewToolsManager.getCachedIndexOfStructureInMoleculeDataModelList();
        if (tmpIndex >= 0) {
            int tmpRowsPerPage = this.settingsContainer.getRowsPerPageSetting();
            this.pagination.setCurrentPageIndex(tmpIndex / tmpRowsPerPage);
            this.tableView.getSelectionModel().clearSelection();
            this.tableView.getSelectionModel().select(tmpIndex % tmpRowsPerPage, this.tableView.getStructureColumn());
        }
        tmpViewToolsManager.resetCachedIndexOfStructureInMoleculeDataModelList();
    }
    //
    /**
     * Returns the tab.
     *
     * @return tab
     */
    public GridTabForTableView getTab() {
        return this.tab;
    }
    //
    /**
     * Returns the table of the tab.
     *
     * @return table view
     */
    public MoleculesDataTableView getTableView() {
        return this.tableView;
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
     * Returns the molecules of the tab in the current order of the table: references to the molecules of the clustering.
     *
     * @return unmodifiable view of the list of molecules
     */
    public List<MoleculeDataModel> getMolecules() {
        return Collections.unmodifiableList(this.moleculeList);
    }
    //
    /**
     * Returns the numbers of the clusters of the tab.
     *
     * @return unmodifiable list of cluster numbers in ascending order
     */
    public List<Integer> getClusterNumbers() {
        return this.clusterNumberList;
    }
    //
    /**
     * Returns the cluster number of the given molecule of the tab.
     *
     * @param aMolecule molecule
     * @return cluster number, null if the molecule is not in the tab
     */
    public Integer getClusterNumber(MoleculeDataModel aMolecule) {
        return this.moleculeToClusterNumberMap.get(aMolecule);
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private static methods" defaultstate="collapsed">
    /**
     * Returns the molecules of the tab for the given clusters of the given run: references to the molecules of the
     * clusters in the order of the rows of the run, see
     * {@link ClusteringTableUtil#getMoleculesOfClusters(List, ClusteringResult, java.util.Collection)}.
     *
     * @param aRun clustering run
     * @param aClusterNumberList cluster numbers
     * @return new modifiable list
     */
    static List<MoleculeDataModel> createMoleculeList(ClusteringRun aRun, List<Integer> aClusterNumberList) {
        return ClusteringTableUtil.getMoleculesOfClusters(aRun.getMolecules(), aRun.getResult(), aClusterNumberList);
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Creates the bar of the tab, see the class description: the controls of the molecules tab for the molecules of
     * this tab.
     */
    private void createBar() {
        //first row: the fragmentation of the selected molecules of this tab, with the button of the molecules tab as model
        Button tmpModelButton = this.clusteringViewController.getFragmentationButton();
        Button tmpModelCancelButton = this.clusteringViewController.getCancelFragmentationButton();
        Consumer<List<MoleculeDataModel>> tmpStarter = this.clusteringViewController.getFragmentationStarter();
        if (tmpModelButton != null && tmpModelCancelButton != null && tmpStarter != null) {
            Button tmpFragmentationButton = new Button();
            tmpFragmentationButton.textProperty().bind(tmpModelButton.textProperty());
            if (tmpModelButton.getTooltip() != null) {
                Tooltip tmpTooltip = GuiUtil.createTooltip("");
                tmpTooltip.textProperty().bind(tmpModelButton.getTooltip().textProperty());
                tmpFragmentationButton.setTooltip(tmpTooltip);
            }
            tmpFragmentationButton.prefWidthProperty().bind(tmpModelButton.prefWidthProperty());
            tmpFragmentationButton.minWidthProperty().bind(tmpModelButton.minWidthProperty());
            tmpFragmentationButton.maxWidthProperty().bind(tmpModelButton.maxWidthProperty());
            tmpFragmentationButton.setPrefHeight(GuiDefinitions.GUI_BUTTON_HEIGHT_VALUE);
            //disabled while the fragmentation or a clustering job runs, as the button of the molecules tab
            tmpFragmentationButton.disableProperty().bind(tmpModelButton.disableProperty());
            tmpFragmentationButton.setOnAction(anEvent -> tmpStarter.accept(this.moleculeList));
            this.tab.addNodeToFirstActionRow(tmpFragmentationButton);
            Button tmpCancelButton = GuiUtil.getButtonOfStandardSize(Message.get("MainTabPane.moleculesTab.cancelFragmentationButton.text"));
            tmpCancelButton.setTooltip(GuiUtil.createTooltip(Message.get("MainTabPane.moleculesTab.cancelFragmentationButton.tooltip")));
            tmpCancelButton.visibleProperty().bind(tmpModelCancelButton.visibleProperty());
            //the cancel button takes the place of the fragmentation button while a fragmentation runs, as in the molecules tab
            tmpCancelButton.managedProperty().bind(tmpCancelButton.visibleProperty());
            tmpFragmentationButton.visibleProperty().bind(tmpCancelButton.visibleProperty().not());
            tmpFragmentationButton.managedProperty().bind(tmpFragmentationButton.visibleProperty());
            tmpCancelButton.setOnAction(anEvent -> tmpModelCancelButton.fire());
            this.tab.addNodeToFirstActionRow(tmpCancelButton);
        }
        //second row: feature choice and descriptors of the selected molecules of this tab
        this.clusteringViewController.addDescriptorControls(this.tab, this.moleculeList);
        this.tab.addNodeToSecondActionRow(this.clusteringViewController.createCancelJobButton());
        //view button
        Button tmpOverviewButton = GuiUtil.getButtonOfStandardSize(Message.get("MainView.showOverviewViewButton.text"));
        tmpOverviewButton.setTooltip(GuiUtil.createTooltip(Message.get("MainView.showOverviewViewButton.tooltip")));
        tmpOverviewButton.setOnAction(anEvent -> this.openOverview());
        this.tab.addNodeToViewButtonRow(tmpOverviewButton);
    }
    //
    /**
     * Sets the check box in the header of the selection column to the selection of the molecules of the tab: selected
     * if all are selected, not selected if none is, otherwise indeterminate.
     */
    private void updateSelectAllCheckBox() {
        int tmpCount = 0;
        for (MoleculeDataModel tmpMolecule : this.moleculeList) {
            if (tmpMolecule.isSelected()) {
                tmpCount++;
            }
        }
        boolean tmpIsAll = tmpCount == this.moleculeList.size();
        this.tableView.getSelectAllCheckBox().setSelected(tmpIsAll);
        this.tableView.getSelectAllCheckBox().setIndeterminate(!tmpIsAll && tmpCount > 0);
    }
    //
    /**
     * Sorts all molecules of the tab (not only the shown page) by the first column of the sort order: by the cluster
     * number for the cluster column (stable, so the order of the rows is kept within a cluster), otherwise as in the
     * molecules tab, see {@link GuiUtil#sortTableViewGlobally(SortEvent, Pagination, int)}.
     *
     * @param anEvent sort event of the table
     */
    @SuppressWarnings({"unchecked", "rawtypes"})
    private void sortGlobally(SortEvent<TableView> anEvent) {
        if (anEvent == null || this.tableView.getSortOrder().isEmpty()) {
            return;
        }
        int tmpRowsPerPage = this.settingsContainer.getRowsPerPageSetting();
        TableColumn<?, ?> tmpSortColumn = (TableColumn<?, ?>) this.tableView.getSortOrder().getFirst();
        if (tmpSortColumn != this.clusterColumn) {
            GuiUtil.sortTableViewGlobally(anEvent, this.pagination, tmpRowsPerPage);
            return;
        }
        Comparator<MoleculeDataModel> tmpComparator = Comparator.comparingInt(aMolecule -> this.moleculeToClusterNumberMap.get(aMolecule));
        this.tableView.getItemsList().sort(tmpSortColumn.getSortType() == TableColumn.SortType.ASCENDING ? tmpComparator : tmpComparator.reversed());
        List<MoleculeDataModel> tmpItems = this.tableView.getItemsList();
        int tmpFromIndex = Math.min(this.pagination.getCurrentPageIndex() * tmpRowsPerPage, tmpItems.size());
        int tmpToIndex = Math.min(tmpFromIndex + tmpRowsPerPage, tmpItems.size());
        this.tableView.getItems().clear();
        this.tableView.getItems().addAll(tmpItems.subList(tmpFromIndex, tmpToIndex));
    }
    //</editor-fold>
}
