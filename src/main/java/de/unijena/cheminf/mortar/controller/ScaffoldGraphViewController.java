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

import de.unijena.cheminf.mortar.configuration.IConfiguration;
import de.unijena.cheminf.mortar.gui.controls.ScaffoldGraphPane;
import de.unijena.cheminf.mortar.gui.util.GuiDefinitions;
import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.gui.views.ScaffoldGraphView;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.depict.DepictionUtil;
import de.unijena.cheminf.mortar.model.fragmentation.algorithm.ScaffoldGeneratorFragmenter;
import de.unijena.cheminf.mortar.model.scaffoldgraph.ScaffoldGraphCalculator;
import de.unijena.cheminf.mortar.model.scaffoldgraph.ScaffoldGraphState;
import de.unijena.cheminf.mortar.model.scaffoldgraph.ScaffoldNetwork;
import de.unijena.cheminf.mortar.model.scaffoldgraph.ScaffoldNetworkBuilder;
import de.unijena.cheminf.mortar.model.scaffoldgraph.ScaffoldTree;
import de.unijena.cheminf.mortar.model.scaffoldgraph.ScaffoldTreeBuilder;
import de.unijena.cheminf.mortar.model.scaffoldgraph.ScaffoldValidity;
import de.unijena.cheminf.mortar.model.scaffoldgraph.TileGridLayout;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;
import de.unijena.cheminf.mortar.model.util.ChemUtil;
import de.unijena.cheminf.mortar.model.util.FileUtil;
import de.unijena.cheminf.mortar.model.util.IDisplayEnum;
import de.unijena.cheminf.mortar.model.util.LogUtil;
import de.unijena.cheminf.mortar.model.util.SimpleIDisplayEnumConstantProperty;

import javafx.application.Platform;
import javafx.beans.property.Property;
import javafx.collections.ListChangeListener;
import javafx.collections.ObservableList;
import javafx.concurrent.Task;
import javafx.event.ActionEvent;
import javafx.scene.Scene;
import javafx.scene.control.Spinner;
import javafx.scene.control.TextFormatter;
import javafx.scene.image.Image;
import javafx.scene.image.WritableImage;
import javafx.stage.Modality;
import javafx.stage.Stage;
import javafx.stage.Window;
import javafx.util.StringConverter;

import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.tools.scaffold.ScaffoldGenerator;

import java.io.File;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.Collections;
import java.util.Iterator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Objects;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ForkJoinPool;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.function.IntSupplier;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.stream.Collectors;

/**
 * Controller of the window with the scaffold graph of the imported molecules (see {@link ScaffoldGraphView}): the merged
 * Schuffenhauer scaffold tree (see {@link ScaffoldTreeBuilder}) or the merged scaffold network (see
 * {@link ScaffoldNetworkBuilder}) of the molecules selected by the check boxes of the Molecules tab, the selection that
 * the fragmentation uses, with the molecules without ring system in a separate area below the graph. It needs neither a
 * fragmentation nor any other calculation. The window is opened by "Views > Scaffold Graph..." through the
 * {@link ViewToolsManager} (see {@link #openScaffoldGraphView(Stage, ObservableList, String)}); there is at most one
 * window, a second call brings it to the front. Unlike the other view tools, the window is not modal: it follows the
 * check boxes of the Molecules tab, so that the main window must stay usable while it is open. A changed selection
 * updates the graph (several changes at once cause one update), and the window closes when the molecules are discarded,
 * i.e. on a new import or when the GUI is cleared. The chosen graph type, scaffold type and part of a saved image are
 * settings of the view tool and are kept between sessions.
 * <p>
 * The scaffold chains and networks of the molecules are determined by a {@link ScaffoldGraphCalculator}, independent of
 * the settings of the "Scaffold Generator" fragmenter (only the scaffold type, i.e. the scaffold mode of the generator,
 * is chosen in the window) and without stereochemistry, which works on clones of the atom containers, so that the
 * molecules are only read and a running fragmentation is not disturbed; they are kept per scaffold type until the
 * molecules are discarded, so that a reopened window and a changed selection calculate only what is missing. The graph
 * is built in a background task with as many threads as the setting of the number of tasks for the fragmentation allows;
 * it shows its progress, can be cancelled, and is cancelled when another graph type, scaffold type or selection is
 * requested. The built graphs are kept per selection, graph type and scaffold type while the window is open, as are the
 * validity of the scaffolds and the drawings of the recently shown ones by their unique SMILES, which do not depend on
 * the scaffold type. The minimum number of molecules per shown scaffold, the network of one scaffold and the largest
 * number of drawn scaffolds, a setting of the preferences (see {@link #applyNodeLimitSetting()}), are handled by a
 * {@link ScaffoldGraphState}. A double click on a scaffold opens the selected molecules that
 * contain it in an overview window, unless a modal window of the main window, e.g. its own overview, is open.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ScaffoldGraphViewController implements IViewToolController {
    //<editor-fold desc="public enum ImageExtent" defaultstate="collapsed">
    /**
     * Part of the graph that "Save Image..." saves.
     */
    public enum ImageExtent implements IDisplayEnum {
        /**
         * What the graph area shows, at the current zoom.
         */
        VISIBLE_PART,
        /**
         * The whole graph at a fixed resolution independent of the zoom (see {@link ScaffoldGraphPane#createWholeGraphSnapshot()}).
         */
        WHOLE_GRAPH;
        //
        @Override
        public String getDisplayName() {
            return Message.get("ScaffoldGraphView.imageExtent." + this.name());
        }
        //
        @Override
        public String getTooltipText() {
            return Message.get("ScaffoldGraphView.imageExtent." + this.name() + ".tooltip");
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="private record Calculation" defaultstate="collapsed">
    /**
     * Result of the background calculation of a selection.
     *
     * @param key graph type and selection
     * @param tree whole scaffold tree of the selection, null for the network
     * @param network whole scaffold network of the selection, null for the tree
     */
    private record Calculation(ScaffoldGraphState.GraphKey key, ScaffoldTree tree, ScaffoldNetwork network) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="private record CalculationInput" defaultstate="collapsed">
    /**
     * Everything a background calculation reads, taken on the JavaFX application thread.
     *
     * @param key graph type and selection
     * @param molecules selected molecules in the order of the row indices of the key
     * @param wholeTree kept whole tree of the selection, null if it is to be built or a network is shown
     * @param wholeNetwork kept whole network of the selection, null if it is to be built or a tree is shown
     * @param state copy of the display state with the chosen minima and the focus
     * @param numberOfThreads number of threads of the calculation, at least 1
     */
    private record CalculationInput(ScaffoldGraphState.GraphKey key, List<MoleculeDataModel> molecules, ScaffoldTree wholeTree,
                                    ScaffoldNetwork wholeNetwork, ScaffoldGraphState state, int numberOfThreads) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * View tool name for display in the GUI.
     */
    public static final String VIEW_TOOL_NAME_FOR_DISPLAY = Message.get("MainView.menuBar.viewsMenu.scaffoldGraphMenuItem.text");
    /**
     * Default of the graph type shown when the window opens.
     */
    public static final ScaffoldGraphState.GraphType DEFAULT_GRAPH_TYPE = ScaffoldGraphState.GraphType.TREE;
    /**
     * Default of the part of the graph that "Save Image..." saves.
     */
    public static final ImageExtent DEFAULT_IMAGE_EXTENT = ImageExtent.VISIBLE_PART;
    /**
     * Default of the scaffold type, i.e. the scaffold mode of the scaffold generator: the scaffold (see
     * {@link ScaffoldGraphState#DEFAULT_SCAFFOLD_MODE}).
     */
    public static final ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption DEFAULT_SCAFFOLD_MODE =
            ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption.SCAFFOLD;
    /**
     * Largest number of characters of the unique SMILES of a scaffold named in the line of the network of one scaffold
     * and in the title of the overview of its molecules; a longer one is shortened, the tooltip of the line has the whole
     * one.
     */
    public static final int MAXIMUM_SHOWN_SMILES_LENGTH = 60;
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Number of molecules whose scaffold chains or networks are requested at once, so that the calculation can be
     * cancelled between two requests and shows its progress.
     */
    private static final int CHAIN_BATCH_SIZE = 64;
    /**
     * Number of molecules named in the line on the molecules that are not drawn; all are named in its tooltip.
     */
    private static final int NUMBER_OF_NAMED_MOLECULES = 4;
    /**
     * Largest number of molecules named in the tooltip of that line.
     */
    private static final int NUMBER_OF_NAMED_MOLECULES_IN_TOOLTIP = 60;
    /**
     * Number of drawings kept for the window in addition to the node limit and the tiles of the separate area, so that
     * the drawings of the shown graph and of the separate area stay while the minimum or the selection changes, but
     * bounded, since every drawing takes about 220 KB (see {@link #getNumberOfKeptImages(int)}).
     */
    private static final int NUMBER_OF_EXTRA_KEPT_IMAGES = 100;
    /**
     * Number of built whole graphs kept for the window, the most recently used ones, since every change of the selection
     * gives a new graph.
     */
    private static final int NUMBER_OF_KEPT_GRAPHS = 8;
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(ScaffoldGraphViewController.class.getName());
    //</editor-fold>
    //
    //<editor-fold desc="private final class variables" defaultstate="collapsed">
    /**
     * Configuration, e.g. for the style sheet.
     */
    private final IConfiguration configuration;
    /**
     * Global settings, e.g. the recent directory and the number of parallel tasks.
     */
    private final SettingsContainer settingsContainer;
    /**
     * Controller of the overview that shows the molecules of a scaffold.
     */
    private final OverviewViewController overviewViewController;
    /**
     * Determines and caches the scaffold chains and networks of the molecules until they are discarded.
     */
    private final ScaffoldGraphCalculator calculator;
    /**
     * Minimum chosen per selection and graph type, and the network of one scaffold.
     */
    private final ScaffoldGraphState state;
    /**
     * Settings of the view tool, for their persistence.
     */
    private final List<Property<?>> settings;
    /**
     * Graph type shown when the window opens, the last chosen one.
     */
    private final SimpleIDisplayEnumConstantProperty graphTypeSetting;
    /**
     * Part of the graph that "Save Image..." saves, the last chosen one.
     */
    private final SimpleIDisplayEnumConstantProperty imageExtentSetting;
    /**
     * Scaffold type, i.e. the scaffold mode of the scaffold generator, the last chosen one.
     */
    private final SimpleIDisplayEnumConstantProperty scaffoldModeSetting;
    /**
     * Listener of the observed molecule list: replacing or clearing it closes the window and discards the cached
     * scaffolds, a changed check box updates the open window.
     */
    private final ListChangeListener<MoleculeDataModel> moleculeListListener;
    //</editor-fold>
    //
    //<editor-fold desc="private class variables" defaultstate="collapsed">
    /**
     * Imported molecules whose check boxes are followed, null before the first window.
     */
    private ObservableList<MoleculeDataModel> observedMoleculeList;
    /**
     * Main window of the application, owner of the window.
     */
    private Stage mainStage;
    /**
     * Molecules of the open window in the order of the molecule list when it was opened; a new import or clearing
     * replaces the list and closes the window, so that the indices stay valid. Empty without window.
     */
    private List<MoleculeDataModel> moleculeList;
    /**
     * Name of the source of the molecules of the open window.
     */
    private String sourceName;
    /**
     * View of the open window, null without window.
     */
    private ScaffoldGraphView view;
    /**
     * Open window, null without window.
     */
    private Stage stage;
    /**
     * Whole scaffold tree of the recently built selections.
     */
    private Map<ScaffoldGraphState.GraphKey, ScaffoldTree> treeMap;
    /**
     * Whole scaffold network of the recently built selections.
     */
    private Map<ScaffoldGraphState.GraphKey, ScaffoldNetwork> networkMap;
    /**
     * Validity of every checked scaffold by its unique SMILES.
     */
    private Map<String, Boolean> validityMap;
    /**
     * Drawn scaffold or molecule by its unique SMILES, the most recently used ones (see {@link #numberOfKeptImages}).
     */
    private Map<String, Image> imageMap;
    /**
     * Number of drawings kept in {@link #imageMap}, by the node limit of the preferences (see
     * {@link #getNumberOfKeptImages(int)}); read by the calculation thread as well.
     */
    private volatile int numberOfKeptImages;
    /**
     * Running calculation of the window, null if none.
     */
    private Task<Calculation> runningTask;
    /**
     * Graph type and selection of the running calculation, null if none.
     */
    private ScaffoldGraphState.GraphKey runningKey;
    /**
     * Whether an update is scheduled for the next pulse, so that several changes of the check boxes cause one update.
     */
    private boolean isUpdateScheduled;
    /**
     * Whether the controls are set by the controller, so that their listeners do nothing.
     */
    private boolean isControlChangedByController;
    /**
     * Row indices of the molecules of the shown graph.
     */
    private int[] shownRowIndices;
    /**
     * Graph type and selection of the shown graph, null if no graph is shown.
     */
    private ScaffoldGraphState.GraphKey shownKey;
    //</editor-fold>
    //
    //<editor-fold desc="constructor" defaultstate="collapsed">
    /**
     * Constructor, initialises the settings with their default values; opens no window, see
     * {@link #openScaffoldGraphView(Stage, ObservableList, String)}.
     *
     * @param aConfiguration configuration of MORTAR
     * @param aSettingsContainer global settings
     * @param anOverviewViewController controller of the overview that shows the molecules of a scaffold
     * @throws NullPointerException if a parameter is null
     */
    public ScaffoldGraphViewController(IConfiguration aConfiguration, SettingsContainer aSettingsContainer,
                                       OverviewViewController anOverviewViewController) throws NullPointerException {
        this.configuration = Objects.requireNonNull(aConfiguration, "aConfiguration is null");
        this.settingsContainer = Objects.requireNonNull(aSettingsContainer, "aSettingsContainer is null");
        this.overviewViewController = Objects.requireNonNull(anOverviewViewController, "anOverviewViewController is null");
        this.calculator = new ScaffoldGraphCalculator();
        this.state = new ScaffoldGraphState();
        //the names could be displayed but are not used for that currently
        this.graphTypeSetting = new SimpleIDisplayEnumConstantProperty(this, "Graph type setting",
                ScaffoldGraphViewController.DEFAULT_GRAPH_TYPE, ScaffoldGraphState.GraphType.class);
        this.imageExtentSetting = new SimpleIDisplayEnumConstantProperty(this, "Image extent setting",
                ScaffoldGraphViewController.DEFAULT_IMAGE_EXTENT, ImageExtent.class);
        this.scaffoldModeSetting = new SimpleIDisplayEnumConstantProperty(this, "Scaffold mode setting",
                ScaffoldGraphViewController.DEFAULT_SCAFFOLD_MODE, ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption.class);
        this.settings = List.of(this.graphTypeSetting, this.imageExtentSetting, this.scaffoldModeSetting);
        this.moleculeList = List.of();
        this.shownRowIndices = new int[0];
        this.moleculeListListener = aChange -> {
            boolean tmpIsReplaced = false;
            while (aChange.next()) {
                tmpIsReplaced |= aChange.wasRemoved() || aChange.wasAdded();
            }
            if (tmpIsReplaced) {
                this.closeWindow();
                this.calculator.clear();
            } else if (this.isWindowShowing()) {
                //a check box changed or the list was sorted
                this.scheduleUpdate();
            }
        };
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    //<editor-fold desc="public methods inherited from IViewToolController" defaultstate="collapsed">
    @Override
    public List<Property<?>> settingsProperties() {
        return this.settings;
    }
    //
    @Override
    public String getViewToolNameForDisplay() {
        return ScaffoldGraphViewController.VIEW_TOOL_NAME_FOR_DISPLAY;
    }
    //
    /**
     * {@inheritDoc}
     *
     * <p>
     *     Note: An open window keeps its graph type and scaffold type until it is reopened.
     * </p>
     */
    @Override
    public void restoreDefaultSettings() {
        this.graphTypeSetting.set(ScaffoldGraphViewController.DEFAULT_GRAPH_TYPE);
        this.imageExtentSetting.set(ScaffoldGraphViewController.DEFAULT_IMAGE_EXTENT);
        this.scaffoldModeSetting.set(ScaffoldGraphViewController.DEFAULT_SCAFFOLD_MODE);
    }
    //
    /**
     * {@inheritDoc}
     *
     * <p>
     *     The scaffold graph is built for the molecules checked in the Molecules tab and can be opened on every tab.
     * </p>
     */
    @Override
    public boolean canBeUsedOnTab(TabNames aTabNameEnumConstant) {
        return true;
    }
    //</editor-fold>
    //
    /**
     * Opens the window with the scaffold graph of the selected molecules, with the last chosen graph type; if it is open,
     * brings it to the front and shows the graph of the current selection. Does nothing without molecules. From the
     * first call on, the given list is followed: replacing or clearing it closes the window and discards the cached
     * scaffolds, a changed check box updates the open window.
     *
     * @param aMainStage main window of the application, owner of the window
     * @param aMoleculeList imported molecules with an extractor of their selection property, so that a changed check box
     *                      is reported as update
     * @param aSourceName name of the source of the molecules, e.g. the imported file, for the title and the file names;
     *                    may be null
     * @throws NullPointerException if the stage or the list is null
     */
    public void openScaffoldGraphView(Stage aMainStage, ObservableList<MoleculeDataModel> aMoleculeList, String aSourceName)
            throws NullPointerException {
        Objects.requireNonNull(aMainStage, "aMainStage is null");
        Objects.requireNonNull(aMoleculeList, "aMoleculeList is null");
        if (this.observedMoleculeList != aMoleculeList) {
            this.closeWindow();
            this.calculator.clear();
            if (this.observedMoleculeList != null) {
                this.observedMoleculeList.removeListener(this.moleculeListListener);
            }
            this.observedMoleculeList = aMoleculeList;
            this.observedMoleculeList.addListener(this.moleculeListListener);
        }
        if (aMoleculeList.isEmpty()) {
            return;
        }
        if (this.isWindowShowing()) {
            this.stage.setIconified(false);
            this.stage.toFront();
            this.update();
            return;
        }
        this.mainStage = aMainStage;
        this.sourceName = aSourceName == null ? "" : aSourceName;
        this.createWindow();
        this.stage.show();
        this.update();
    }
    //
    /**
     * Closes the window, if open, and cancels its running calculation.
     */
    public void closeWindow() {
        if (this.stage != null) {
            this.stage.close();
        }
        this.release();
    }
    //
    /**
     * Returns whether the window is showing.
     *
     * @return true if the window is showing
     */
    public boolean isWindowShowing() {
        return this.stage != null && this.stage.isShowing();
    }
    //
    /**
     * Applies the maximum number of drawn scaffolds of the preferences (see
     * {@link SettingsContainer#getScaffoldGraphNodeLimitSetting()}) to the open window: the graph is reduced and drawn
     * again with it, without calculating the scaffolds again; the drawings of newly shown scaffolds are made in the
     * background. Does nothing without window; a window opened later reads the setting itself.
     */
    public void applyNodeLimitSetting() {
        if (!this.isWindowShowing()) {
            return;
        }
        this.readNodeLimitSetting();
        //fewer kept drawings: the least recently used ones are discarded at once
        synchronized (this.imageMap) {
            Iterator<String> tmpIterator = this.imageMap.keySet().iterator();
            for (int i = this.imageMap.size(); i > this.numberOfKeptImages && tmpIterator.hasNext(); i--) {
                tmpIterator.next();
                tmpIterator.remove();
            }
        }
        this.update();
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Creates the window with a new view and empty caches of the graphs, owned by the main window, at least as large as
     * the other views; its title names the chosen graph type and the source of the molecules.
     */
    private void createWindow() {
        this.moleculeList = List.copyOf(this.observedMoleculeList);
        this.treeMap = ScaffoldGraphViewController.createBoundedMap(ScaffoldGraphViewController.NUMBER_OF_KEPT_GRAPHS);
        this.networkMap = ScaffoldGraphViewController.createBoundedMap(ScaffoldGraphViewController.NUMBER_OF_KEPT_GRAPHS);
        this.validityMap = new ConcurrentHashMap<>();
        this.state.clear();
        this.readNodeLimitSetting();
        this.imageMap = ScaffoldGraphViewController.createBoundedMap(() -> this.numberOfKeptImages);
        this.shownRowIndices = new int[0];
        this.shownKey = null;
        this.isUpdateScheduled = false;
        this.view = new ScaffoldGraphView();
        this.stage = new Stage();
        this.stage.initOwner(this.mainStage);
        this.stage.setMinWidth(GuiDefinitions.GUI_MAIN_VIEW_WIDTH_VALUE);
        this.stage.setMinHeight(GuiDefinitions.GUI_MAIN_VIEW_HEIGHT_VALUE);
        this.stage.setScene(new Scene(this.view, GuiDefinitions.GUI_MAIN_VIEW_WIDTH_VALUE, GuiDefinitions.GUI_MAIN_VIEW_HEIGHT_VALUE));
        this.stage.getScene().getStylesheets().add(this.getClass().getClassLoader().getResource(this.configuration.getProperty("mortar.styleFolder")
                + this.configuration.getProperty("mortar.stylesheet.name")).toExternalForm());
        this.stage.getIcons().addAll(this.mainStage.getIcons());
        this.isControlChangedByController = true;
        try {
            boolean tmpIsTree = this.getGraphType() == ScaffoldGraphState.GraphType.TREE;
            (tmpIsTree ? this.view.getTreeToggleButton() : this.view.getNetworkToggleButton()).setSelected(true);
            (this.imageExtentSetting.get() == ImageExtent.WHOLE_GRAPH ? this.view.getWholeGraphMenuItem() : this.view.getVisiblePartMenuItem())
                    .setSelected(true);
            this.view.getScaffoldModeComboBox().setValue(this.getScaffoldModeOption());
        } finally {
            this.isControlChangedByController = false;
        }
        this.stage.setTitle(this.getTitle());
        this.addControlListeners();
        this.addMinimumFieldHandling();
        Stage tmpStage = this.stage;
        this.stage.setOnHidden(anEvent -> {
            //a window closed by its own close button
            if (this.stage == tmpStage) {
                this.release();
            }
        });
    }
    //
    /**
     * Sets the node limit of the state and the number of kept drawings from the maximum number of drawn scaffolds of the
     * preferences; a value outside the allowed range, e.g. of an old settings file, gives the default.
     */
    private void readNodeLimitSetting() {
        int tmpNodeLimit = this.settingsContainer.getScaffoldGraphNodeLimitSetting();
        if (!ScaffoldGraphState.isLegalNodeLimit(tmpNodeLimit)) {
            tmpNodeLimit = ScaffoldGraphState.NODE_LIMIT;
        }
        this.state.setNodeLimit(tmpNodeLimit);
        this.numberOfKeptImages = ScaffoldGraphViewController.getNumberOfKeptImages(tmpNodeLimit);
    }
    //
    /**
     * Connects the controls: graph type and minimum update the graph, the minimum is kept per selection and graph type or
     * for the network of one scaffold; the cancel button cancels the running calculation; the save button saves the
     * visible part or the whole graph; a double click on a scaffold or a molecule opens the molecules; the context menus
     * and the link show the network of one scaffold and the whole network again.
     */
    private void addControlListeners() {
        this.updateHint();
        this.view.getTreeToggleButton().getToggleGroup().selectedToggleProperty().addListener((anObservable, anOldValue, aNewValue) -> {
            //one graph type is always selected
            if (aNewValue == null) {
                anOldValue.setSelected(true);
                return;
            }
            if (this.isControlChangedByController) {
                return;
            }
            this.graphTypeSetting.set(aNewValue == this.view.getTreeToggleButton() ? ScaffoldGraphState.GraphType.TREE
                    : ScaffoldGraphState.GraphType.NETWORK);
            //the network of one scaffold is left with the network
            this.state.clearFocus();
            this.stage.setTitle(this.getTitle());
            this.updateHint();
            this.update();
        });
        this.view.getScaffoldModeComboBox().valueProperty().addListener((anObservable, anOldValue, aNewValue) -> {
            if (this.isControlChangedByController || aNewValue == null || aNewValue == anOldValue) {
                return;
            }
            this.scaffoldModeSetting.set(aNewValue);
            //the scaffold of a shown network of one scaffold may not exist with the other scaffold type
            this.state.clearFocus();
            this.stage.setTitle(this.getTitle());
            this.update();
        });
        this.view.getMinimumSpinner().valueProperty().addListener((anObservable, anOldValue, aNewValue) -> this.chooseMinimum(aNewValue));
        this.view.getCancelButton().setOnAction(anEvent -> {
            if (this.runningTask != null) {
                this.runningTask.cancel(true);
            }
        });
        this.view.getSaveImageButton().setOnAction(anEvent -> this.saveImage());
        this.view.getVisiblePartMenuItem().setOnAction(anEvent -> this.chooseImageExtentAndSave(ImageExtent.VISIBLE_PART));
        this.view.getWholeGraphMenuItem().setOnAction(anEvent -> this.chooseImageExtentAndSave(ImageExtent.WHOLE_GRAPH));
        this.view.getShowWholeNetworkHyperlink().setOnAction(anEvent -> {
            this.view.getShowWholeNetworkHyperlink().setVisited(false);
            this.showWholeNetwork();
        });
        ScaffoldGraphPane tmpGraphPane = this.view.getGraphPane();
        tmpGraphPane.setShowMoleculesAction(this::showMoleculesOfNode);
        tmpGraphPane.setShowScaffoldNetworkAction(this::showNetworkOfScaffold);
        tmpGraphPane.setShowWholeNetworkAction(this::showWholeNetwork);
        tmpGraphPane.setShowTileMoleculesAction(this::showMoleculesOfTile);
    }
    //
    /**
     * Lets the minimum field accept only digits and turns any committed text into a valid minimum: a number is clamped
     * to 1 to the number of selected molecules, any other text, e.g. an empty field, restores the previous minimum.
     */
    private void addMinimumFieldHandling() {
        Spinner<Integer> tmpSpinner = this.view.getMinimumSpinner();
        tmpSpinner.getEditor().setTextFormatter(new TextFormatter<>(GuiUtil.getPositiveIntegerFilter(false)));
        tmpSpinner.getValueFactory().setConverter(new StringConverter<>() {
            @Override
            public String toString(Integer anObject) {
                return anObject == null ? "" : anObject.toString();
            }
            @Override
            public Integer fromString(String aString) {
                int tmpPrevious = tmpSpinner.getValue() == null ? 1 : tmpSpinner.getValue();
                return ScaffoldGraphState.parseMinimum(aString, tmpPrevious, ScaffoldGraphViewController.this.shownRowIndices.length);
            }
        });
        //the field shows the minimum again if the committed text did not change it, e.g. an empty field
        tmpSpinner.getEditor().addEventHandler(ActionEvent.ACTION, anEvent -> Platform.runLater(this::showMinimumInField));
        tmpSpinner.getEditor().focusedProperty().addListener((anObservable, anOldValue, aNewValue) -> {
            if (!aNewValue) {
                Platform.runLater(this::showMinimumInField);
            }
        });
    }
    //
    /**
     * Shows the current minimum in the minimum field.
     */
    private void showMinimumInField() {
        if (this.view != null && this.view.getMinimumSpinner().getValue() != null) {
            this.view.getMinimumSpinner().getEditor().setText(this.view.getMinimumSpinner().getValue().toString());
        }
    }
    //
    /**
     * Stores a minimum chosen in the minimum field, clamped to 1 to the number of selected molecules, and updates the
     * graph.
     *
     * @param aValue new value of the field, null for none
     */
    private void chooseMinimum(Integer aValue) {
        if (this.isControlChangedByController || aValue == null) {
            return;
        }
        ScaffoldGraphState.GraphKey tmpKey = this.getGraphKey();
        if (tmpKey == null) {
            return;
        }
        int tmpMinimum = this.state.chooseMinimum(tmpKey, aValue, tmpKey.rowIndices().cardinality());
        if (tmpMinimum != aValue) {
            this.isControlChangedByController = true;
            try {
                this.view.setMinimum(tmpKey.rowIndices().cardinality(), tmpMinimum);
            } finally {
                this.isControlChangedByController = false;
            }
        }
        this.update();
    }
    //
    /**
     * Returns the chosen graph type.
     *
     * @return graph type of the setting
     */
    private ScaffoldGraphState.GraphType getGraphType() {
        return this.graphTypeSetting.get() == ScaffoldGraphState.GraphType.NETWORK ? ScaffoldGraphState.GraphType.NETWORK
                : ScaffoldGraphState.GraphType.TREE;
    }
    //
    /**
     * Returns the chosen scaffold type.
     *
     * @return scaffold mode option of the setting
     */
    private ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption getScaffoldModeOption() {
        return this.scaffoldModeSetting.get() instanceof ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption tmpOption ? tmpOption
                : ScaffoldGraphViewController.DEFAULT_SCAFFOLD_MODE;
    }
    //
    /**
     * Returns the title of the window: the chosen graph type, the scaffold type unless it is the default, and the name of
     * the source of the molecules.
     *
     * @return window title
     */
    private String getTitle() {
        String tmpTitle = String.format(Message.get(this.getGraphType() == ScaffoldGraphState.GraphType.TREE ? "ScaffoldGraphView.tree.window.title"
                : "ScaffoldGraphView.network.window.title"), this.sourceName);
        ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption tmpMode = this.getScaffoldModeOption();
        return tmpMode == ScaffoldGraphViewController.DEFAULT_SCAFFOLD_MODE ? tmpTitle
                : String.format(Message.get("ScaffoldGraphView.scaffoldMode.window.title"), tmpTitle, tmpMode.getDisplayName());
    }
    //
    /**
     * Sets the sentence on how to read the graph of the chosen type and the help in its tooltip: zoom, move and double
     * click, the difference of the numbers of tree and network, the fill by frequency, the network of one scaffold, the
     * molecules without ring system, and that the scaffolds are determined from the selected molecules without
     * stereochemistry and independent of the settings of the fragmenter.
     */
    private void updateHint() {
        boolean tmpIsTree = this.getGraphType() == ScaffoldGraphState.GraphType.TREE;
        String tmpTooltip = Message.get(tmpIsTree ? "ScaffoldGraphView.tree.hint.tooltip" : "ScaffoldGraphView.network.hint.tooltip") + "\n"
                + Message.get("ScaffoldGraphView.hint.frequency.tooltip") + "\n"
                + (tmpIsTree ? "" : Message.get("ScaffoldGraphView.network.hint.focus.tooltip") + "\n")
                + Message.get("ScaffoldGraphView.hint.noRingSystem.tooltip") + "\n"
                + Message.get("ScaffoldGraphView.hint.selection.tooltip");
        this.view.setHint(Message.get(tmpIsTree ? "ScaffoldGraphView.tree.hint.text" : "ScaffoldGraphView.network.hint.text"), tmpTooltip);
    }
    //
    /**
     * Shows the network of the scaffold of the given node of the shown network: the scaffold with its ancestors and
     * descendants in the whole network, starting with the minimum 1.
     *
     * @param aNodeIndex index of the node in the shown network
     */
    private void showNetworkOfScaffold(int aNodeIndex) {
        ScaffoldNetwork tmpShownNetwork = this.view.getGraphPane().getNetwork();
        if (tmpShownNetwork == null || aNodeIndex < 0 || aNodeIndex >= tmpShownNetwork.getNodes().size()) {
            return;
        }
        this.state.focus(tmpShownNetwork.getNodes().get(aNodeIndex).smiles());
        this.update();
    }
    //
    /**
     * Shows the whole network again, with the minimum it had before.
     */
    private void showWholeNetwork() {
        if (this.state.clearFocus()) {
            this.update();
        }
    }
    //
    /**
     * Makes the given part of the graph the one that "Save Image..." saves and saves it.
     *
     * @param anExtent part of the graph to save
     */
    private void chooseImageExtentAndSave(ImageExtent anExtent) {
        this.imageExtentSetting.set(anExtent);
        this.saveImage();
    }
    //
    /**
     * Saves an image of the graph as PNG file in a background thread, like the screenshot of the overview (see
     * {@link OverviewViewController#showPngSaveDialog} and {@link OverviewViewController#createSnapshotWriteThread}):
     * the visible part of the graph area or the whole graph independent of the zoom (see
     * {@link ScaffoldGraphPane#createWholeGraphSnapshot()}), with the separate area of the molecules without ring system;
     * what is shown, also the network of one scaffold. Does nothing without graph. The directory of the chosen file
     * becomes the new recent directory if it can be stored, otherwise the previous one is kept and the file is written
     * anyway (e.g. a protected folder on macOS).
     */
    private void saveImage() {
        ScaffoldGraphPane tmpGraphPane = this.view.getGraphPane();
        if (!tmpGraphPane.isShowingContent()) {
            return;
        }
        boolean tmpIsTree = this.getGraphType() == ScaffoldGraphState.GraphType.TREE;
        ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption tmpMode = this.shownKey == null ? this.getScaffoldModeOption()
                : ScaffoldGraphViewController.getModeOption(this.shownKey.scaffoldMode());
        //the scaffold type unless it is the default, e.g. "ScaffoldTree_Murcko-framework_[source]"
        String tmpModePart = tmpMode == ScaffoldGraphViewController.DEFAULT_SCAFFOLD_MODE ? "" : "_" + tmpMode.getDisplayName().trim().replaceAll("\\s+", "-");
        String tmpBaseName = FileUtil.replaceIllegalFileNameCharacters((Message.get(tmpIsTree ? "ScaffoldGraphView.tree.fileName.text"
                : "ScaffoldGraphView.network.fileName.text") + tmpModePart + "_" + this.sourceName).replaceAll("\\s+", ""), "_");
        File tmpFile = OverviewViewController.showPngSaveDialog(this.settingsContainer, tmpBaseName, Message.get(tmpIsTree
                ? "ScaffoldGraphView.tree.saveImageButton.fileChooser.title" : "ScaffoldGraphView.network.saveImageButton.fileChooser.title"), this.stage);
        if (tmpFile == null || !tmpGraphPane.isShowingContent()) {
            return;
        }
        try {
            this.settingsContainer.setRecentDirectoryPathSetting(tmpFile.getParent() + File.separator);
        } catch (IllegalArgumentException anException) {
            //a folder that cannot be remembered must not abort the save
            ScaffoldGraphViewController.LOGGER.log(Level.INFO, "The folder of the image cannot be stored as recent directory: {0}",
                    anException.getMessage());
        }
        WritableImage tmpImage = this.imageExtentSetting.get() == ImageExtent.WHOLE_GRAPH ? tmpGraphPane.createWholeGraphSnapshot()
                : tmpGraphPane.createVisiblePartSnapshot();
        this.view.getSaveImageButton().setDisable(true);
        OverviewViewController.createSnapshotWriteThread(tmpFile, tmpImage, this.view.getSaveImageButton(), this.stage).start();
    }
    //
    /**
     * Shows the graph of the chosen type and the selected molecules: from the kept graphs and drawings if possible,
     * otherwise after a background calculation of what is missing. A running calculation of the same graph type and
     * selection is waited for; one of another graph type or selection is cancelled.
     */
    private void update() {
        this.isUpdateScheduled = false;
        if (!this.isWindowShowing()) {
            return;
        }
        ScaffoldGraphState.GraphKey tmpKey = this.getGraphKey();
        if (tmpKey == null) {
            this.state.clearFocus();
            this.showMessage(Message.get("ScaffoldGraphView.noSelection.text"));
            return;
        }
        boolean tmpIsTree = tmpKey.type() == ScaffoldGraphState.GraphType.TREE;
        ScaffoldTree tmpWholeTree = tmpIsTree ? this.treeMap.get(tmpKey) : null;
        ScaffoldNetwork tmpWholeNetwork = tmpIsTree ? null : this.networkMap.get(tmpKey);
        if (tmpWholeTree != null || tmpWholeNetwork != null) {
            //the scaffold of a shown network of one scaffold can be missing from the network of a changed selection
            this.state.clearFocusIfMissing(tmpWholeNetwork);
            int tmpMinimum = this.state.getMinimum(tmpKey, tmpWholeTree, tmpWholeNetwork);
            List<String> tmpNeededSmiles = ScaffoldGraphViewController.getNeededSmiles(this.state, tmpWholeTree, tmpWholeNetwork, tmpMinimum,
                    this.getMolecules(tmpKey));
            //get, unlike containsKey, refreshes the access order of the kept drawings, so that the shown ones are kept
            if (tmpNeededSmiles.stream().allMatch(aSmiles -> this.imageMap.get(aSmiles) != null)) {
                this.display(tmpKey, tmpWholeTree, tmpWholeNetwork, tmpMinimum);
                return;
            }
        }
        if (this.runningTask != null) {
            if (tmpKey.equals(this.runningKey)) {
                //the running calculation shows the graph when it is done
                return;
            }
            //superseded
            this.runningTask.cancel(true);
            this.runningTask = null;
        }
        int tmpNumberOfThreads = Math.max(1, this.settingsContainer.getNumberOfTasksForFragmentationSetting());
        this.startCalculation(new CalculationInput(tmpKey, this.getMolecules(tmpKey), tmpWholeTree, tmpWholeNetwork, this.state.copy(),
                tmpNumberOfThreads));
    }
    //
    /**
     * Calculates in the background what is missing for the given graph type and selection: its whole graph if it is not
     * kept, and the drawings of the scaffolds and molecules to show; then shows the graph.
     *
     * @param anInput graph type, selection, kept graphs and state
     */
    private void startCalculation(CalculationInput anInput) {
        Task<Calculation> tmpTask = this.createCalculationTask(anInput);
        boolean tmpIsTree = anInput.key().type() == ScaffoldGraphState.GraphType.TREE;
        this.runningTask = tmpTask;
        this.runningKey = anInput.key();
        this.showMessage(Message.get(tmpIsTree ? "ScaffoldGraphView.tree.calculating.text" : "ScaffoldGraphView.network.calculating.text"));
        this.view.setCalculationRunning(true);
        this.view.getProgressBar().progressProperty().bind(tmpTask.progressProperty());
        tmpTask.setOnSucceeded(anEvent -> {
            if (this.runningTask != tmpTask) {
                return;
            }
            this.endCalculation();
            Calculation tmpCalculation = tmpTask.getValue();
            if (tmpCalculation == null) {
                this.showMessage(Message.get("ScaffoldGraphView.cancelled.text"));
                return;
            }
            if (tmpCalculation.tree() != null) {
                this.treeMap.put(tmpCalculation.key(), tmpCalculation.tree());
            } else {
                this.networkMap.put(tmpCalculation.key(), tmpCalculation.network());
            }
            //the selection, the graph type or the minimum may have changed meanwhile; the kept graphs and drawings are used
            this.update();
        });
        tmpTask.setOnCancelled(anEvent -> {
            if (this.runningTask != tmpTask) {
                return;
            }
            this.endCalculation();
            this.showMessage(Message.get("ScaffoldGraphView.cancelled.text"));
        });
        tmpTask.setOnFailed(anEvent -> {
            if (this.runningTask != tmpTask) {
                return;
            }
            this.endCalculation();
            this.showMessage(Message.get("ScaffoldGraphView.cancelled.text"));
            Throwable tmpCause = tmpTask.getException();
            ScaffoldGraphViewController.LOGGER.log(Level.SEVERE, String.valueOf(tmpCause), tmpCause);
            GuiUtil.guiExceptionAlert(Message.get(tmpIsTree ? "ScaffoldGraphView.tree.error.title" : "ScaffoldGraphView.network.error.title"),
                    Message.get(tmpIsTree ? "ScaffoldGraphView.tree.error.header" : "ScaffoldGraphView.network.error.header"),
                    Message.get("ScaffoldGraphView.error.text"), tmpCause instanceof Exception tmpException ? tmpException : new Exception(tmpCause));
        });
        Thread tmpThread = new Thread(tmpTask, "ScaffoldGraph_Calculation_Thread");
        tmpThread.setDaemon(true);
        tmpThread.setUncaughtExceptionHandler(LogUtil.getUncaughtExceptionHandler());
        tmpThread.start();
    }
    //
    /**
     * Creates the background calculation of the given input: the whole graph if it is not kept, then the drawings that
     * are missing; it runs in a pool of the given number of threads and returns null if it is cancelled.
     *
     * @param anInput graph type, selection, kept graphs and state
     * @return new task, not started
     */
    private Task<Calculation> createCalculationTask(CalculationInput anInput) {
        ScaffoldGraphCalculator tmpCalculator = this.calculator;
        Map<String, Boolean> tmpValidityMap = this.validityMap;
        Map<String, Image> tmpImageMap = this.imageMap;
        return new Task<>() {
            @Override
            protected Calculation call() throws Exception {
                ForkJoinPool tmpPool = new ForkJoinPool(anInput.numberOfThreads());
                try {
                    return tmpPool.submit(this::calculate).get();
                } catch (InterruptedException anException) {
                    //cancelled: the calculation in the pool stops at its next check of the cancellation
                    Thread.currentThread().interrupt();
                    return null;
                } catch (ExecutionException anException) {
                    throw anException.getCause() instanceof Exception tmpCause ? tmpCause : anException;
                } finally {
                    //not shutdownNow(), which would cancel the subtasks of a running parallel stream, so that it never ends
                    // while it holds the lock of the calculator
                    tmpPool.shutdown();
                }
            }
            //
            /**
             * Does the calculation, in the pool, so that its parallel streams use the threads of the pool.
             *
             * @return result, null if cancelled
             */
            private Calculation calculate() {
                boolean tmpIsTree = anInput.key().type() == ScaffoldGraphState.GraphType.TREE;
                boolean tmpIsParallel = anInput.numberOfThreads() > 1;
                List<MoleculeDataModel> tmpMolecules = anInput.molecules();
                ScaffoldTree tmpWholeTree = anInput.wholeTree();
                ScaffoldNetwork tmpWholeNetwork = anInput.wholeNetwork();
                long tmpTotalWork = 2L * tmpMolecules.size();
                if (tmpIsTree && tmpWholeTree == null) {
                    String[][] tmpChains = new String[tmpMolecules.size()][];
                    for (int tmpStart = 0; tmpStart < tmpMolecules.size() && !this.isCancelled(); tmpStart += ScaffoldGraphViewController.CHAIN_BATCH_SIZE) {
                        int tmpEnd = Math.min(tmpMolecules.size(), tmpStart + ScaffoldGraphViewController.CHAIN_BATCH_SIZE);
                        List<MoleculeDataModel> tmpBatch = tmpMolecules.subList(tmpStart, tmpEnd);
                        System.arraycopy(tmpCalculator.getScaffoldTreeChains(tmpBatch, anInput.key().scaffoldMode(), tmpIsParallel), 0, tmpChains, tmpStart,
                                tmpBatch.size());
                        this.updateProgress(tmpEnd, tmpTotalWork);
                    }
                    tmpWholeTree = this.isCancelled() ? null : ScaffoldTreeBuilder.build(tmpChains, aSmiles -> tmpValidityMap.computeIfAbsent(aSmiles,
                            ScaffoldValidity::isValid));
                } else if (!tmpIsTree && tmpWholeNetwork == null) {
                    ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = new ScaffoldNetworkBuilder.MoleculeNetwork[tmpMolecules.size()];
                    for (int tmpStart = 0; tmpStart < tmpMolecules.size() && !this.isCancelled(); tmpStart += ScaffoldGraphViewController.CHAIN_BATCH_SIZE) {
                        int tmpEnd = Math.min(tmpMolecules.size(), tmpStart + ScaffoldGraphViewController.CHAIN_BATCH_SIZE);
                        List<MoleculeDataModel> tmpBatch = tmpMolecules.subList(tmpStart, tmpEnd);
                        System.arraycopy(tmpCalculator.getScaffoldNetworks(tmpBatch, ScaffoldGraphState.NETWORK_RING_LIMIT, anInput.key().scaffoldMode(), tmpIsParallel), 0,
                                tmpNetworks, tmpStart, tmpBatch.size());
                        this.updateProgress(tmpEnd, tmpTotalWork);
                    }
                    tmpWholeNetwork = this.isCancelled() ? null : ScaffoldNetworkBuilder.build(tmpNetworks, aSmiles -> tmpValidityMap.computeIfAbsent(aSmiles,
                            ScaffoldValidity::isValid));
                }
                if (this.isCancelled()) {
                    return null;
                }
                ScaffoldGraphState tmpState = anInput.state();
                tmpState.clearFocusIfMissing(tmpWholeNetwork);
                int tmpMinimum = tmpState.getMinimum(anInput.key(), tmpWholeTree, tmpWholeNetwork);
                List<String> tmpMissingList = ScaffoldGraphViewController.getNeededSmiles(tmpState, tmpWholeTree, tmpWholeNetwork, tmpMinimum, tmpMolecules)
                        .stream().filter(aSmiles -> tmpImageMap.get(aSmiles) == null).toList();
                AtomicInteger tmpDone = new AtomicInteger();
                tmpMissingList.parallelStream().forEach(aSmiles -> {
                    if (!this.isCancelled()) {
                        tmpImageMap.put(aSmiles, ScaffoldGraphViewController.depictStructure(aSmiles));
                        long tmpWork = tmpMolecules.size() + (long) tmpMolecules.size() * tmpDone.incrementAndGet() / tmpMissingList.size();
                        this.updateProgress(tmpWork, tmpTotalWork);
                    }
                });
                return this.isCancelled() ? null : new Calculation(anInput.key(), tmpWholeTree, tmpWholeNetwork);
            }
        };
    }
    //
    /**
     * Ends the running calculation of the window: hides its progress and cancel button and forgets the task.
     */
    private void endCalculation() {
        this.runningTask = null;
        this.runningKey = null;
        if (this.view != null) {
            this.view.setCalculationRunning(false);
        }
    }
    //
    /**
     * Shows the given graph of the selection with its information lines and the separate area of the molecules without
     * ring system, and sets the minimum field; in the network, the network of one scaffold if one is chosen.
     *
     * @param aKey graph type and selection
     * @param aWholeTree whole tree of the selection, null for a network
     * @param aWholeNetwork whole network of the selection, null for a tree
     * @param aMinimum minimum number of molecules per shown scaffold
     */
    private void display(ScaffoldGraphState.GraphKey aKey, ScaffoldTree aWholeTree, ScaffoldNetwork aWholeNetwork, int aMinimum) {
        boolean tmpIsSameKey = aKey.equals(this.shownKey);
        this.shownKey = aKey;
        this.shownRowIndices = aKey.toRowIndexArray();
        this.isControlChangedByController = true;
        try {
            this.view.setMinimum(this.shownRowIndices.length, aMinimum);
        } finally {
            this.isControlChangedByController = false;
        }
        ScaffoldNetwork tmpLineage = this.state.selectLineage(aWholeNetwork);
        ScaffoldTree tmpShownTree = aWholeTree == null ? null : this.state.selectShownTree(aWholeTree, aMinimum);
        ScaffoldNetwork tmpShownNetwork = aWholeNetwork == null ? null : this.state.selectShownNetwork(aWholeNetwork, aMinimum);
        boolean tmpIsFocused = tmpLineage != null;
        int tmpShownFocusIndex = tmpIsFocused ? tmpShownNetwork.indexOf(this.state.getFocusedSmiles()) : -1;
        List<String> tmpShownSmiles = ScaffoldGraphViewController.getSmiles(tmpShownTree, tmpShownNetwork);
        int[] tmpAcyclic = aWholeTree != null ? aWholeTree.getAcyclicMoleculeIndices() : aWholeNetwork.getAcyclicMoleculeIndices();
        boolean tmpIsWholeGraphEmpty = aWholeTree != null ? aWholeTree.getNodes().isEmpty() : aWholeNetwork.getNodes().isEmpty();
        ScaffoldGraphPane.TileArea tmpTileArea = tmpIsFocused ? null : this.createTileArea(tmpAcyclic);
        String tmpLimit = ScaffoldGraphViewController.getLimitLine(tmpShownTree, tmpShownNetwork);
        if (tmpIsWholeGraphEmpty && tmpTileArea == null) {
            this.view.showMessage(Message.get("ScaffoldGraphView.noScaffold.text"));
        } else if (tmpShownSmiles.isEmpty() && !tmpIsWholeGraphEmpty && tmpTileArea == null) {
            this.view.showMessage(String.format(Message.get("ScaffoldGraphView.noFrequentScaffold.text"), aMinimum));
        } else {
            if (tmpShownSmiles.isEmpty() && !tmpIsWholeGraphEmpty) {
                tmpLimit = String.format(Message.get("ScaffoldGraphView.noFrequentScaffold.text"), aMinimum);
            }
            ScaffoldGraphPane tmpGraphPane = this.view.getGraphPane();
            boolean tmpIsAreaChanged = !Objects.equals(tmpTileArea == null ? null : tmpTileArea.tiles().size(),
                    tmpGraphPane.getTileArea() == null ? null : tmpGraphPane.getTileArea().tiles().size());
            //drawn again only if the shown scaffolds change, so that zoom and selection are kept otherwise
            if (!tmpIsSameKey || tmpIsAreaChanged || !tmpShownSmiles.equals(ScaffoldGraphViewController.getSmiles(tmpGraphPane.getTree(), tmpGraphPane.getNetwork()))
                    || tmpIsFocused != tmpGraphPane.isScaffoldNetworkShown() || tmpShownFocusIndex != tmpGraphPane.getFocusedIndex()
                    || !tmpGraphPane.isShowingContent()) {
                this.view.setMessage(null);
                if (tmpShownNetwork != null) {
                    tmpGraphPane.showNetwork(tmpShownNetwork, this.imageMap::get, tmpIsFocused, tmpShownFocusIndex, tmpTileArea);
                } else {
                    tmpGraphPane.showTree(tmpShownTree.getNodes().isEmpty() ? null : tmpShownTree, this.imageMap::get, tmpTileArea);
                }
            }
        }
        String tmpSummary = aWholeTree != null ? this.getTreeSummary(aWholeTree, tmpShownTree, aMinimum)
                : this.getNetworkSummary(aWholeNetwork, tmpShownNetwork, aMinimum);
        this.view.setInformation(new ScaffoldGraphView.Information(tmpSummary, this.getFocusLine(aWholeNetwork, tmpLineage, tmpShownNetwork),
                this.getNotDrawnLine(aWholeTree, aWholeNetwork), this.getReducedLine(aWholeNetwork), tmpLimit));
        this.view.getSaveImageButton().setDisable(!this.view.getGraphPane().isShowingContent());
    }
    //
    /**
     * Returns the separate area of the given molecules without ring system: the caption with their number and share, and
     * a tile with drawing and name of each molecule that gets one (see {@link TileGridLayout}).
     *
     * @param anAcyclicIndices indices of the molecules without ring system in the shown selection
     * @return area, null if there is no such molecule
     */
    private ScaffoldGraphPane.TileArea createTileArea(int[] anAcyclicIndices) {
        if (anAcyclicIndices.length == 0) {
            return null;
        }
        int tmpNumberOfTiles = TileGridLayout.getNumberOfMoleculeTiles(anAcyclicIndices.length, ScaffoldGraphState.NO_RING_SYSTEM_TILE_LIMIT);
        List<ScaffoldGraphPane.Tile> tmpTiles = new ArrayList<>(tmpNumberOfTiles);
        for (int k = 0; k < tmpNumberOfTiles; k++) {
            MoleculeDataModel tmpMolecule = this.moleculeList.get(this.shownRowIndices[anAcyclicIndices[k]]);
            tmpTiles.add(new ScaffoldGraphPane.Tile(tmpMolecule.getName(), String.format(Message.get("ScaffoldGraphView.noRingSystem.tile.tooltip"),
                    tmpMolecule.getName(), tmpMolecule.getUniqueSmiles()), this.imageMap.get(tmpMolecule.getUniqueSmiles())));
        }
        double tmpPercent = 100.0 * anAcyclicIndices.length / Math.max(1, this.shownRowIndices.length);
        String tmpCaption = String.format(Locale.getDefault(), Message.get("ScaffoldGraphView.noRingSystem.caption.text"),
                ScaffoldGraphViewController.count(anAcyclicIndices.length, "molecules"), tmpPercent);
        return new ScaffoldGraphPane.TileArea(tmpCaption, Message.get("ScaffoldGraphView.noRingSystem.caption.tooltip"), tmpTiles,
                anAcyclicIndices.length, ScaffoldGraphState.NO_RING_SYSTEM_TILE_LIMIT);
    }
    //
    /**
     * Returns the summary of a tree: molecules, scaffolds, trees and the shown part, with the left out invalid scaffolds
     * and the scaffolds of several components.
     *
     * @param aWholeTree whole tree
     * @param aShownTree shown tree
     * @param aMinimum minimum number of molecules per shown scaffold
     * @return summary
     */
    private String getTreeSummary(ScaffoldTree aWholeTree, ScaffoldTree aShownTree, int aMinimum) {
        String tmpSummary = String.format(Message.get("ScaffoldGraphView.tree.summary.text"), this.getScopeName(),
                ScaffoldGraphViewController.count(this.shownRowIndices.length, "molecules"),
                ScaffoldGraphViewController.count(aWholeTree.getNumberOfScaffolds(), "scaffolds"),
                ScaffoldGraphViewController.count(aWholeTree.getNumberOfTrees(), "trees"),
                ScaffoldGraphViewController.count(aShownTree.getNodes().size(), "scaffolds"), ScaffoldGraphViewController.count(aMinimum, "molecules"));
        return tmpSummary + ScaffoldGraphViewController.getSummarySuffix(aWholeTree.getNumberOfInvalidScaffolds(),
                aWholeTree.getNodes().stream().map(ScaffoldTree.Node::smiles).toList());
    }
    //
    /**
     * Returns the summary of a network: molecules, scaffolds, connections and the shown part, with the left out invalid
     * scaffolds and the scaffolds of several components.
     *
     * @param aWholeNetwork whole network
     * @param aShownNetwork shown network
     * @param aMinimum minimum number of molecules per shown scaffold
     * @return summary
     */
    private String getNetworkSummary(ScaffoldNetwork aWholeNetwork, ScaffoldNetwork aShownNetwork, int aMinimum) {
        String tmpSummary = String.format(Message.get("ScaffoldGraphView.network.summary.text"), this.getScopeName(),
                ScaffoldGraphViewController.count(this.shownRowIndices.length, "molecules"),
                ScaffoldGraphViewController.count(aWholeNetwork.getNumberOfScaffolds(), "scaffolds"),
                ScaffoldGraphViewController.count(aWholeNetwork.getNumberOfEdges(), "connections"),
                ScaffoldGraphViewController.count(aShownNetwork.getNodes().size(), "scaffolds"), ScaffoldGraphViewController.count(aMinimum, "molecules"));
        return tmpSummary + ScaffoldGraphViewController.getSummarySuffix(aWholeNetwork.getNumberOfInvalidScaffolds(),
                aWholeNetwork.getNodes().stream().map(ScaffoldNetwork.Node::smiles).toList());
    }
    //
    /**
     * Returns the name of the shown molecules at the start of the summary, with the scaffold type of the shown graph
     * unless it is the default.
     *
     * @return scope name
     */
    private String getScopeName() {
        ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption tmpMode = this.shownKey == null ? ScaffoldGraphViewController.DEFAULT_SCAFFOLD_MODE
                : ScaffoldGraphViewController.getModeOption(this.shownKey.scaffoldMode());
        return tmpMode == ScaffoldGraphViewController.DEFAULT_SCAFFOLD_MODE ? Message.get("ScaffoldGraphView.scopeName")
                : String.format(Message.get("ScaffoldGraphView.scaffoldMode.scopeName"), Message.get("ScaffoldGraphView.scopeName"), tmpMode.getDisplayName());
    }
    //
    /**
     * Returns the line on the shown network of one scaffold.
     *
     * @param aWholeNetwork whole network, null for a tree
     * @param aLineage network of the focused scaffold, null if none is shown
     * @param aShownNetwork shown part of it
     * @return line with the whole unique SMILES in its tooltip, null if no network of one scaffold is shown
     */
    private ScaffoldGraphView.Line getFocusLine(ScaffoldNetwork aWholeNetwork, ScaffoldNetwork aLineage, ScaffoldNetwork aShownNetwork) {
        if (aLineage == null) {
            return null;
        }
        String tmpSmiles = this.state.getFocusedSmiles();
        int tmpFocusIndex = aWholeNetwork.indexOf(tmpSmiles);
        String tmpText = String.format(Message.get("ScaffoldGraphView.focus.text"), ScaffoldGraphViewController.shorten(tmpSmiles),
                ScaffoldGraphViewController.count(aLineage.getNodes().size(), "scaffolds"), aWholeNetwork.getAncestorIndices(tmpFocusIndex).length,
                aWholeNetwork.getDescendantIndices(tmpFocusIndex).length, ScaffoldGraphViewController.count(aShownNetwork.getNodes().size(), "scaffolds"));
        return new ScaffoldGraphView.Line(tmpText, String.format(Message.get("ScaffoldGraphView.focus.tooltip"), tmpSmiles));
    }
    //
    /**
     * Returns the line on the molecules without valid scaffold, which are not drawn.
     *
     * @param aWholeTree whole tree, null for a network
     * @param aWholeNetwork whole network, null for a tree
     * @return line with all their names in its tooltip, null if there are none
     */
    private ScaffoldGraphView.Line getNotDrawnLine(ScaffoldTree aWholeTree, ScaffoldNetwork aWholeNetwork) {
        int[] tmpWithoutValid = aWholeTree != null ? aWholeTree.getMoleculeIndicesWithoutValidScaffold() : aWholeNetwork.getMoleculeIndicesWithoutValidScaffold();
        if (tmpWithoutValid.length == 0) {
            return null;
        }
        String tmpCount = ScaffoldGraphViewController.count(tmpWithoutValid.length, "molecules");
        String tmpText = String.format(Message.get("ScaffoldGraphView.notDrawn.text"), String.format(Message.get("ScaffoldGraphView.withoutValidScaffold.text"),
                tmpCount, this.joinNames(tmpWithoutValid, ScaffoldGraphViewController.NUMBER_OF_NAMED_MOLECULES)));
        String tmpTooltip = String.format(Message.get("ScaffoldGraphView.withoutValidScaffold.text"), tmpCount,
                this.joinNames(tmpWithoutValid, ScaffoldGraphViewController.NUMBER_OF_NAMED_MOLECULES_IN_TOOLTIP));
        return new ScaffoldGraphView.Line(tmpText, tmpTooltip);
    }
    //
    /**
     * Returns the line on the molecules that contribute only their scaffold tree chain to the network, because they have
     * too many rings or their network could not be enumerated.
     *
     * @param aWholeNetwork whole network, null for a tree
     * @return line with all their names in its tooltip, null if there are none
     */
    private ScaffoldGraphView.Line getReducedLine(ScaffoldNetwork aWholeNetwork) {
        if (aWholeNetwork == null) {
            return null;
        }
        List<String> tmpParts = new ArrayList<>(2);
        List<String> tmpTooltipParts = new ArrayList<>(2);
        int[] tmpReduced = aWholeNetwork.getReducedMoleculeIndices();
        if (tmpReduced.length > 0) {
            String tmpCount = ScaffoldGraphViewController.count(tmpReduced.length, "molecules");
            tmpParts.add(String.format(Message.get("ScaffoldGraphView.network.reduced.text"), tmpCount, ScaffoldGraphState.NETWORK_RING_LIMIT,
                    this.joinNames(tmpReduced, ScaffoldGraphViewController.NUMBER_OF_NAMED_MOLECULES)));
            tmpTooltipParts.add(String.format(Message.get("ScaffoldGraphView.network.reduced.text"), tmpCount, ScaffoldGraphState.NETWORK_RING_LIMIT,
                    this.joinNames(tmpReduced, ScaffoldGraphViewController.NUMBER_OF_NAMED_MOLECULES_IN_TOOLTIP)));
        }
        int[] tmpFailed = aWholeNetwork.getFailedMoleculeIndices();
        if (tmpFailed.length > 0) {
            String tmpCount = ScaffoldGraphViewController.count(tmpFailed.length, "molecules");
            tmpParts.add(String.format(Message.get("ScaffoldGraphView.network.failed.text"), tmpCount,
                    this.joinNames(tmpFailed, ScaffoldGraphViewController.NUMBER_OF_NAMED_MOLECULES)));
            tmpTooltipParts.add(String.format(Message.get("ScaffoldGraphView.network.failed.text"), tmpCount,
                    this.joinNames(tmpFailed, ScaffoldGraphViewController.NUMBER_OF_NAMED_MOLECULES_IN_TOOLTIP)));
        }
        return tmpParts.isEmpty() ? null : new ScaffoldGraphView.Line(String.join("; ", tmpParts), String.join("\n", tmpTooltipParts));
    }
    //
    /**
     * Removes the graph and its information and shows the given message instead.
     *
     * @param aMessage message
     */
    private void showMessage(String aMessage) {
        this.shownKey = null;
        this.view.showMessage(aMessage);
        this.view.setInformation(null);
        this.view.getSaveImageButton().setDisable(true);
    }
    //
    /**
     * Opens the selected molecules that contain the scaffold of the given node in an overview window, titled with the
     * scaffold.
     *
     * @param aNodeIndex index of the node in the shown graph
     */
    private void showMoleculesOfNode(int aNodeIndex) {
        ScaffoldGraphPane tmpGraphPane = this.view.getGraphPane();
        String tmpSmiles;
        int[] tmpMoleculeIndices;
        if (tmpGraphPane.getTree() != null && aNodeIndex >= 0 && aNodeIndex < tmpGraphPane.getTree().getNodes().size()) {
            ScaffoldTree.Node tmpNode = tmpGraphPane.getTree().getNodes().get(aNodeIndex);
            tmpSmiles = tmpNode.smiles();
            tmpMoleculeIndices = tmpNode.moleculeIndices();
        } else if (tmpGraphPane.getNetwork() != null && aNodeIndex >= 0 && aNodeIndex < tmpGraphPane.getNetwork().getNodes().size()) {
            ScaffoldNetwork.Node tmpNode = tmpGraphPane.getNetwork().getNodes().get(aNodeIndex);
            tmpSmiles = tmpNode.smiles();
            tmpMoleculeIndices = tmpNode.moleculeIndices();
        } else {
            return;
        }
        this.openOverview(String.format(Message.get("ScaffoldGraphView.overview.title"), ScaffoldGraphViewController.shorten(tmpSmiles)),
                tmpMoleculeIndices);
    }
    //
    /**
     * Opens the molecule of the given tile of the separate area in an overview window, or all molecules without ring
     * system.
     *
     * @param aTileIndex index of the tile, -1 for all molecules of the area
     */
    private void showMoleculesOfTile(int aTileIndex) {
        ScaffoldGraphState.GraphKey tmpKey = this.shownKey;
        ScaffoldTree tmpTree = tmpKey == null ? null : this.treeMap.get(tmpKey);
        ScaffoldNetwork tmpNetwork = tmpKey == null ? null : this.networkMap.get(tmpKey);
        if (tmpTree == null && tmpNetwork == null) {
            return;
        }
        int[] tmpAcyclic = tmpTree != null ? tmpTree.getAcyclicMoleculeIndices() : tmpNetwork.getAcyclicMoleculeIndices();
        if (aTileIndex >= tmpAcyclic.length) {
            return;
        }
        int[] tmpIndices = aTileIndex < 0 ? tmpAcyclic : new int[] {tmpAcyclic[aTileIndex]};
        String tmpTitle = aTileIndex < 0 ? Message.get("ScaffoldGraphView.noRingSystem.overview.title")
                : this.moleculeList.get(this.shownRowIndices[tmpIndices[0]]).getName();
        this.openOverview(tmpTitle, tmpIndices);
    }
    //
    /**
     * Opens the given molecules of the shown graph in the overview window with the given title, after the mouse event has
     * been processed. Brings a modal window of the main window to the front instead if one is open, e.g. its own
     * overview, since the overview of the application can show only one window at a time and this window is not blocked
     * by the modal windows of the main window.
     *
     * @param aTitle title of the overview (its tab name)
     * @param aMoleculeIndices indices of the molecules in the shown graph
     */
    private void openOverview(String aTitle, int[] aMoleculeIndices) {
        Stage tmpBlockingStage = ScaffoldGraphViewController.findModalStageOwnedBy(this.mainStage, Window.getWindows());
        if (tmpBlockingStage != null) {
            tmpBlockingStage.toFront();
            return;
        }
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>(aMoleculeIndices.length);
        for (int tmpIndex : aMoleculeIndices) {
            tmpMolecules.add(this.moleculeList.get(this.shownRowIndices[tmpIndex]));
        }
        Stage tmpStage = this.stage;
        //opened after the mouse event has been processed, so that the remaining events do not reach a blocked window
        Platform.runLater(() -> {
            if (tmpStage.isShowing() && ScaffoldGraphViewController.findModalStageOwnedBy(this.mainStage, Window.getWindows()) == null) {
                this.overviewViewController.initializeAndShowOverviewView(tmpStage, OverviewViewController.DataSources.SCAFFOLD_MOLECULES, aTitle,
                        tmpMolecules);
            }
        });
    }
    //
    /**
     * Returns the names of the given molecules of the shown graph, at most the given number of them followed by the
     * number of the others.
     *
     * @param anIndices indices of the molecules in the shown graph
     * @param aMaximumNumber largest number of named molecules
     * @return names separated by commas
     */
    private String joinNames(int[] anIndices, int aMaximumNumber) {
        String tmpNames = Arrays.stream(anIndices).limit(aMaximumNumber)
                .mapToObj(anIndex -> this.moleculeList.get(this.shownRowIndices[anIndex]).getName()).collect(Collectors.joining(", "));
        return anIndices.length > aMaximumNumber ? tmpNames + " " + String.format(Message.get("ScaffoldGraphView.moreNames.text"),
                anIndices.length - aMaximumNumber) : tmpNames;
    }
    //
    /**
     * Returns the graph type and the selected molecules, the key of a built graph and its minimum.
     *
     * @return graph type with the row indices of the molecules selected in the Molecules tab; null if none is selected
     */
    private ScaffoldGraphState.GraphKey getGraphKey() {
        BitSet tmpRowIndices = new BitSet(this.moleculeList.size());
        for (int i = 0; i < this.moleculeList.size(); i++) {
            if (this.moleculeList.get(i).isSelected()) {
                tmpRowIndices.set(i);
            }
        }
        return tmpRowIndices.isEmpty() ? null : new ScaffoldGraphState.GraphKey(this.getGraphType(), this.getScaffoldModeOption().getScaffoldModeOption(),
                tmpRowIndices);
    }
    //
    /**
     * Returns the selected molecules of the given key.
     *
     * @param aKey graph type and selection
     * @return molecules in the order of the row indices
     */
    private List<MoleculeDataModel> getMolecules(ScaffoldGraphState.GraphKey aKey) {
        return Arrays.stream(aKey.toRowIndexArray()).mapToObj(this.moleculeList::get).toList();
    }
    //
    /**
     * Schedules one update for the next pulse, so that several changes, e.g. of all check boxes at once, cause one update.
     */
    private void scheduleUpdate() {
        if (this.isUpdateScheduled) {
            return;
        }
        this.isUpdateScheduled = true;
        Platform.runLater(this::update);
    }
    //
    /**
     * Releases what the window holds when it is closed: cancels its running calculation and forgets the window, its
     * molecules and its graphs; the cached scaffolds of the calculator and the settings are kept.
     */
    private void release() {
        if (this.runningTask != null) {
            this.runningTask.cancel(true);
            this.runningTask = null;
        }
        this.runningKey = null;
        this.isUpdateScheduled = false;
        this.stage = null;
        this.view = null;
        this.mainStage = null;
        this.moleculeList = List.of();
        this.shownRowIndices = new int[0];
        this.shownKey = null;
        this.state.clear();
        this.treeMap = null;
        this.networkMap = null;
        this.validityMap = null;
        this.imageMap = null;
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private static methods" defaultstate="collapsed">
    /**
     * Returns a showing modal window owned by the given window, e.g. the overview, the histogram or the settings of the
     * main window, which disable the main window but not the windows it owns.
     *
     * @param anOwner owner, e.g. the main window
     * @param aWindows windows to search, e.g. all windows of the application
     * @return first showing stage with a modality other than none owned by the owner, null if there is none
     */
    static Stage findModalStageOwnedBy(Window anOwner, List<Window> aWindows) {
        if (anOwner == null) {
            return null;
        }
        for (Window tmpWindow : aWindows) {
            if (tmpWindow instanceof Stage tmpStage && tmpStage.isShowing() && tmpStage.getModality() != Modality.NONE && tmpStage.getOwner() == anOwner) {
                return tmpStage;
            }
        }
        return null;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Returns the unique SMILES of the scaffolds and molecules whose drawings are needed to show a whole graph with the
     * given minimum: the shown scaffolds and, unless the network of one scaffold is shown, the molecules without ring
     * system that get a tile.
     *
     * @param aState display state with the focus
     * @param aWholeTree whole tree, null for a network
     * @param aWholeNetwork whole network, null for a tree
     * @param aMinimum minimum number of molecules per shown scaffold
     * @param aMolecules selected molecules of the graph
     * @return unique SMILES of the needed drawings
     */
    private static List<String> getNeededSmiles(ScaffoldGraphState aState, ScaffoldTree aWholeTree, ScaffoldNetwork aWholeNetwork, int aMinimum,
                                                List<MoleculeDataModel> aMolecules) {
        List<String> tmpSmiles = new ArrayList<>(aState.getShownSmiles(aWholeTree, aWholeNetwork, aMinimum));
        if (aState.selectLineage(aWholeNetwork) == null) {
            int[] tmpAcyclic = aWholeTree != null ? aWholeTree.getAcyclicMoleculeIndices() : aWholeNetwork.getAcyclicMoleculeIndices();
            int tmpNumberOfTiles = TileGridLayout.getNumberOfMoleculeTiles(tmpAcyclic.length, ScaffoldGraphState.NO_RING_SYSTEM_TILE_LIMIT);
            for (int k = 0; k < tmpNumberOfTiles; k++) {
                tmpSmiles.add(aMolecules.get(tmpAcyclic[k]).getUniqueSmiles());
            }
        }
        return tmpSmiles;
    }
    //
    /**
     * Returns the line shown when the node limit applies.
     *
     * @param aShownTree shown tree, null for a network
     * @param aShownNetwork shown network, null for a tree
     * @return line, null if the limit does not apply
     */
    private static String getLimitLine(ScaffoldTree aShownTree, ScaffoldNetwork aShownNetwork) {
        if (aShownTree != null) {
            return aShownTree.isNodeLimitApplied() ? String.format(Message.get("ScaffoldGraphView.limit.text"), aShownTree.getNodes().size(),
                    aShownTree.getNumberOfScaffoldsAtMinimum()) : null;
        }
        return aShownNetwork.isNodeLimitApplied() ? String.format(Message.get("ScaffoldGraphView.limit.text"), aShownNetwork.getNodes().size(),
                aShownNetwork.getNumberOfScaffoldsAtMinimum()) : null;
    }
    //
    /**
     * Returns the end of a summary on the left out invalid scaffolds and the scaffolds that consist of several components,
     * i.e. of molecules with several disconnected ring systems.
     *
     * @param aNumberOfInvalidScaffolds number of invalid scaffolds
     * @param aSmilesList unique SMILES of all scaffolds of the whole graph
     * @return end of the summary, empty if there is nothing to add
     */
    private static String getSummarySuffix(int aNumberOfInvalidScaffolds, List<String> aSmilesList) {
        String tmpSuffix = "";
        if (aNumberOfInvalidScaffolds > 0) {
            tmpSuffix += String.format(Message.get("ScaffoldGraphView.invalid.text"),
                    ScaffoldGraphViewController.count(aNumberOfInvalidScaffolds, "invalidScaffolds"));
        }
        long tmpNumberOfComponentScaffolds = aSmilesList.stream().filter(aSmiles -> aSmiles.indexOf('.') >= 0).count();
        if (tmpNumberOfComponentScaffolds > 0) {
            tmpSuffix += String.format(Message.get("ScaffoldGraphView.components.text"),
                    ScaffoldGraphViewController.count((int) tmpNumberOfComponentScaffolds, "scaffolds"));
        }
        return tmpSuffix;
    }
    //
    /**
     * Returns a number with its noun in singular or plural, e.g. "1 molecule" or "3 molecules".
     *
     * @param aNumber number
     * @param aNoun noun of the message keys "ScaffoldGraphView.count.[noun].one" and "ScaffoldGraphView.count.[noun].other",
     *              e.g. "molecules"
     * @return number with its noun
     */
    private static String count(int aNumber, String aNoun) {
        return String.format(Locale.getDefault(), Message.get("ScaffoldGraphView.count." + aNoun + (aNumber == 1 ? ".one" : ".other")), aNumber);
    }
    //
    /**
     * Returns the given unique SMILES, shortened to {@link #MAXIMUM_SHOWN_SMILES_LENGTH} characters with "..." if longer.
     *
     * @param aSmiles unique SMILES
     * @return SMILES to show
     */
    private static String shorten(String aSmiles) {
        return aSmiles.length() <= ScaffoldGraphViewController.MAXIMUM_SHOWN_SMILES_LENGTH ? aSmiles
                : aSmiles.substring(0, ScaffoldGraphViewController.MAXIMUM_SHOWN_SMILES_LENGTH - 3) + "...";
    }
    //
    /**
     * Creates a map that keeps the given number of the most recently used entries.
     *
     * @param aCapacity largest number of entries
     * @param <K> type of the keys
     * @param <V> type of the values
     * @return synchronized map with access order
     */
    private static <K, V> Map<K, V> createBoundedMap(int aCapacity) {
        return ScaffoldGraphViewController.createBoundedMap(() -> aCapacity);
    }
    //
    /**
     * Creates a map that keeps the most recently used entries, as many as the given capacity returns when an entry is
     * added; a lowered capacity removes one eldest entry per added one.
     *
     * @param aCapacity returns the largest number of entries
     * @param <K> type of the keys
     * @param <V> type of the values
     * @return synchronized map with access order
     */
    private static <K, V> Map<K, V> createBoundedMap(IntSupplier aCapacity) {
        return Collections.synchronizedMap(new LinkedHashMap<>(16, 0.75f, true) {
            @Override
            protected boolean removeEldestEntry(Map.Entry<K, V> anEldest) {
                return this.size() > aCapacity.getAsInt();
            }
        });
    }
    //
    /**
     * Returns the scaffold type of the given scaffold mode of the generator.
     *
     * @param aScaffoldMode scaffold mode
     * @return scaffold mode option of the "Scaffold Generator" fragmenter that wraps it, the default if there is none
     */
    private static ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption getModeOption(ScaffoldGenerator.ScaffoldModeOption aScaffoldMode) {
        for (ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption tmpOption : ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption.values()) {
            if (tmpOption.getScaffoldModeOption() == aScaffoldMode) {
                return tmpOption;
            }
        }
        return ScaffoldGraphViewController.DEFAULT_SCAFFOLD_MODE;
    }
    //
    /**
     * Returns the number of drawings kept for the window: as many as the given node limit and the tiles of the separate
     * area need, and {@link #NUMBER_OF_EXTRA_KEPT_IMAGES} more.
     *
     * @param aNodeLimit largest number of shown scaffolds
     * @return number of kept drawings
     */
    private static int getNumberOfKeptImages(int aNodeLimit) {
        return aNodeLimit + ScaffoldGraphState.NO_RING_SYSTEM_TILE_LIMIT + ScaffoldGraphViewController.NUMBER_OF_EXTRA_KEPT_IMAGES;
    }
    //
    /**
     * Returns the unique SMILES of the nodes of a tree or network.
     *
     * @param aTree tree, null for none
     * @param aNetwork network, null for none
     * @return unique SMILES in the order of the nodes, empty without graph
     */
    private static List<String> getSmiles(ScaffoldTree aTree, ScaffoldNetwork aNetwork) {
        if (aTree != null) {
            return aTree.getNodes().stream().map(ScaffoldTree.Node::smiles).toList();
        }
        return aNetwork == null ? List.of() : aNetwork.getNodes().stream().map(ScaffoldNetwork.Node::smiles).toList();
    }
    //
    /**
     * Draws a scaffold or molecule at the size of a node of the graph, in a higher resolution so that it stays sharp when
     * zoomed in.
     *
     * @param aSmiles unique SMILES of the scaffold or molecule
     * @return drawing, or an image of the error
     */
    private static Image depictStructure(String aSmiles) {
        double tmpWidth = ScaffoldGraphPane.IMAGE_WIDTH * ScaffoldGraphPane.IMAGE_RESOLUTION_FACTOR;
        double tmpHeight = ScaffoldGraphPane.IMAGE_HEIGHT * ScaffoldGraphPane.IMAGE_RESOLUTION_FACTOR;
        try {
            IAtomContainer tmpStructure;
            try {
                tmpStructure = ChemUtil.parseSmilesToAtomContainer(aSmiles, true, true);
            } catch (CDKException anException) {
                tmpStructure = ChemUtil.parseSmilesToAtomContainer(aSmiles, false, false);
            }
            return DepictionUtil.depictImageWithTransparentBackground(tmpStructure, ScaffoldGraphPane.IMAGE_RESOLUTION_FACTOR * ScaffoldGraphPane.IMAGE_ZOOM,
                    tmpWidth, tmpHeight, false);
        } catch (CDKException anException) {
            ScaffoldGraphViewController.LOGGER.log(Level.WARNING, anException.toString(), anException);
            return DepictionUtil.depictErrorImage(anException.getMessage(), (int) tmpWidth, (int) tmpHeight);
        }
    }
    //</editor-fold>
}
