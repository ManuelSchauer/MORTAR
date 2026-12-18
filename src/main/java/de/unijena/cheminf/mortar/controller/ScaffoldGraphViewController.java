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
import javafx.scene.control.MenuItem;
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
import java.util.EnumSet;
import java.util.HashMap;
import java.util.Iterator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ForkJoinPool;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.function.IntConsumer;
import java.util.function.IntSupplier;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.stream.Collectors;

/**
 * Controller of the window with the scaffold graph of the imported molecules (see {@link ScaffoldGraphView}): the merged
 * Schuffenhauer scaffold tree (see {@link ScaffoldTreeBuilder}) or the merged scaffold network (see
 * {@link ScaffoldNetworkBuilder}) of the molecules selected by the check boxes of the Molecules tab, the selection that
 * the fragmentation uses, with the molecules that are not part of the graph in sections below it. It needs neither a
 * fragmentation nor any other calculation. The window is opened by "Views > Scaffold Graph" through the
 * {@link ViewToolsManager} (see {@link #openScaffoldGraphView(Stage, ObservableList, String)}); there is at most one
 * window, a second call brings it to the front. Unlike the other view tools, the window is not modal: the check boxes
 * of the Molecules tab choose the molecules of the graph, so that the main window must stay usable while it is open.
 * The window closes by its Close button or its title bar and when the molecules are discarded, i.e. on a new import or
 * when the GUI is cleared. The chosen graph type, scaffold type and part of a saved image are settings of the view tool
 * and are kept between sessions.
 * <p>
 * Nothing is calculated until the user presses "Build" (or Enter in the minimum field): the graph type, the scaffold
 * type, the minimum number of molecules per shown scaffold ("auto" for the default, see
 * {@link ScaffoldGraphState#AUTOMATIC_MINIMUM}), the selection and the maximum number of rings of a molecule, a setting
 * of the preferences (see {@link #applyMoleculeRingLimitSetting()}), are choices only. A molecule with more rings is left out
 * of the graph, since its scaffolds take very long to determine. Build builds the
 * graph of the current choices and shows it; the shown graph stays until the next Build has finished, and while the
 * choices differ from it, a notice says so and Build is enabled (see {@link ScaffoldGraphState#isBuildEnabled}).
 * Opening the window shows a request to choose and to press Build. The tree or network of one scaffold, the node limit
 * of the preferences, zoom, move and the overview of the molecules of a scaffold act on the shown graph at once.
 * <p>
 * The scaffold chains and networks of the molecules are determined by a {@link ScaffoldGraphCalculator}, independent of
 * the settings of the "Scaffold Generator" fragmenter (only the scaffold type, i.e. the scaffold mode of the generator,
 * is chosen in the window) and without stereochemistry, which works on clones of the atom containers, so that the
 * molecules are only read and a running fragmentation is not disturbed; they are kept per scaffold type while the
 * window is open, so that a changed selection or scaffold type calculates only what is missing. The graph is built in a
 * background task with as many threads as the setting of the number of tasks for the fragmentation allows, all missing
 * molecules in one run; it shows its progress and can be cancelled, which leaves the shown graph and takes effect after
 * the molecules in progress, while the scaffolds determined so far stay cached for the next Build. The built graphs are
 * kept per selection, graph type, scaffold type and maximum number of rings while the window is open, as are the
 * validity of the scaffolds and the drawings of the recently shown ones by their unique SMILES, which do not depend on
 * the scaffold type. Closing the window discards all of them, the cached scaffolds and the state of the shown graph
 * (see {@link #closeWindow()}), so that their memory is released and the reopened window calculates from scratch. The
 * minimum number of molecules per shown scaffold, the tree or network of one scaffold, the shown graph and the largest
 * number of drawn scaffolds, a setting of the preferences (see {@link #applyNodeLimitSetting()}), are handled by a
 * {@link ScaffoldGraphState}. A double click on a scaffold opens the selected molecules that contain it in an overview
 * window, unless a modal window of the main window, e.g. its own overview, is open. The context menus of a scaffold and
 * of the tile of a molecule offer the structure entries of the other views as well (see
 * {@link GuiUtil#createStructureMenuItems(MoleculeDataModel, Stage)}): copy image, SMILES and name, and the enlarged
 * structure, whose window is modal for this window only.
 * <p>
 * Below the graph, the molecules without ring system, which have no scaffold, and the molecules left out because of
 * their number of rings each have a section, if there are any (see {@link TileSection}). A section is collapsed to its
 * caption line by default; a click on the caption expands it to one tile per molecule (see {@link TileGridLayout}) or
 * collapses it again, without moving the graph or changing zoom and position. Whether a section is expanded is kept
 * for as long as the application runs, also for other graphs, a reopened window and new molecules, but not saved. The
 * drawings of the molecules of a section are made only while it is expanded: with the graph if it is expanded when the
 * graph is shown, otherwise in the background when it is expanded.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ScaffoldGraphViewController implements IViewToolController {
    //<editor-fold desc="public enum ImageExtent" defaultstate="collapsed">
    /**
     * Part of the graph that the "PNG" button saves.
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
    //<editor-fold desc="private enum TileSection" defaultstate="collapsed">
    /**
     * Section below the graph with molecules that are not part of it, in the order in which the sections are shown.
     */
    private enum TileSection {
        /**
         * Molecules without ring system, which have no scaffold.
         */
        NO_RING_SYSTEM,
        /**
         * Molecules with more rings than the maximum of the preferences, which are left out of the graph since their
         * scaffolds take very long to determine.
         */
        MORE_RINGS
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
     * @param expandedSections copy of the expanded sections, whose drawings are made as well
     * @param numberOfThreads number of threads of the calculation, at least 1
     */
    private record CalculationInput(ScaffoldGraphState.GraphKey key, List<MoleculeDataModel> molecules, ScaffoldTree wholeTree,
                                    ScaffoldNetwork wholeNetwork, ScaffoldGraphState state, Set<TileSection> expandedSections, int numberOfThreads) {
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
     * Default of the part of the graph that the "PNG" button saves.
     */
    public static final ImageExtent DEFAULT_IMAGE_EXTENT = ImageExtent.VISIBLE_PART;
    /**
     * Default of the scaffold type, i.e. the scaffold mode of the scaffold generator: the scaffold (see
     * {@link ScaffoldGraphState#DEFAULT_SCAFFOLD_MODE}).
     */
    public static final ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption DEFAULT_SCAFFOLD_MODE =
            ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption.SCAFFOLD;
    /**
     * Largest number of characters of the unique SMILES of a scaffold named in the line of the tree or network of one
     * scaffold and in the title of the overview of its molecules; a longer one is shortened, the tooltip of the line
     * has the whole one.
     */
    public static final int MAXIMUM_SHOWN_SMILES_LENGTH = 60;
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Number of steps in which the progress of the scaffolds of the molecules is shown at most, so that the progress bar
     * moves without an update per molecule.
     */
    private static final int NUMBER_OF_PROGRESS_STEPS = 1000;
    /**
     * Number of molecules named in the line on the molecules that are not drawn; all are named in its tooltip.
     */
    private static final int NUMBER_OF_NAMED_MOLECULES = 4;
    /**
     * Largest number of molecules named in the tooltip of that line.
     */
    private static final int NUMBER_OF_NAMED_MOLECULES_IN_TOOLTIP = 60;
    /**
     * Number of drawings kept for the window in addition to the node limit and the tiles of the sections, so that the
     * drawings of the shown graph and of its sections stay while the minimum or the selection changes, but bounded, since
     * every drawing takes about 220 KB (see {@link #getNumberOfKeptImages(int)}).
     */
    private static final int NUMBER_OF_EXTRA_KEPT_IMAGES = 100;
    /**
     * Number of built whole graphs kept for the molecules, the most recently used ones, since every change of the
     * selection gives a new graph.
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
     * Determines and caches the scaffold chains and networks of the molecules while the window is open.
     */
    private final ScaffoldGraphCalculator calculator;
    /**
     * Minimum chosen per selection and graph type, the tree or network of one scaffold and the shown graph, while the
     * window is open.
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
     * Part of the graph that the "PNG" button saves, the last chosen one.
     */
    private final SimpleIDisplayEnumConstantProperty imageExtentSetting;
    /**
     * Scaffold type, i.e. the scaffold mode of the scaffold generator, the last chosen one.
     */
    private final SimpleIDisplayEnumConstantProperty scaffoldModeSetting;
    /**
     * Listener of the observed molecule list: replacing or clearing it closes the window, which discards the cached
     * scaffolds and graphs, a changed check box updates the choices of the open window.
     */
    private final ListChangeListener<MoleculeDataModel> moleculeListListener;
    /**
     * Sections below the graph that are expanded; kept for as long as the application runs, also when the window is
     * closed, not saved.
     */
    private final EnumSet<TileSection> expandedSections;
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
     * Molecules of the open window in the order of the molecule list when the window was opened; a new import or
     * clearing replaces the list and closes the window, so that the indices stay valid. Empty without window.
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
     * Whole scaffold tree of the recently built selections, null without window.
     */
    private Map<ScaffoldGraphState.GraphKey, ScaffoldTree> treeMap;
    /**
     * Whole scaffold network of the recently built selections, null without window.
     */
    private Map<ScaffoldGraphState.GraphKey, ScaffoldNetwork> networkMap;
    /**
     * Validity of every checked scaffold by its unique SMILES, null without window.
     */
    private Map<String, Boolean> validityMap;
    /**
     * Drawn scaffold or molecule by its unique SMILES, the most recently used ones (see {@link #numberOfKeptImages}),
     * null without window.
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
     * Running background drawing of the molecules of a section that was expanded, null if none.
     */
    private Task<Void> drawingTask;
    /**
     * Sections shown below the graph, in the order of the graph area; empty if none.
     */
    private List<TileSection> shownSections;
    /**
     * Graph type and selection of the running calculation, null if none.
     */
    private ScaffoldGraphState.GraphKey runningKey;
    /**
     * Whether an update of the choices is scheduled for the next pulse, so that several changes of the check boxes cause
     * one update.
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
     * Graph type, scaffold type and selection of the choices for which the minimum field was last set, null if no
     * molecule is selected.
     */
    private ScaffoldGraphState.GraphKey choiceKey;
    /**
     * Whether the last calculation was cancelled or failed, until the next calculation or a change of the graph type,
     * scaffold type or selection; a calculation that only draws the shown graph again with a node limit changed meanwhile
     * keeps it (see {@link #handleCancelledCalculation(ScaffoldGraphState.GraphKey, int)}).
     */
    private boolean isCalculationCancelled;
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
        this.expandedSections = EnumSet.noneOf(TileSection.class);
        this.shownSections = List.of();
        this.moleculeListListener = aChange -> {
            boolean tmpIsReplaced = false;
            while (aChange.next()) {
                tmpIsReplaced |= aChange.wasRemoved() || aChange.wasAdded();
            }
            if (tmpIsReplaced) {
                this.closeWindow();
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
     * Opens the window of the scaffold graph of the selected molecules with the last chosen graph type and scaffold type,
     * without calculating anything: it shows a request to press Build. If the window is open, brings it to the front.
     * Does nothing without molecules. From the first call on, the given list is followed: replacing or clearing it
     * closes the window, which discards the cached scaffolds and graphs, a changed check box updates the choices of the
     * open window.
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
            return;
        }
        this.mainStage = aMainStage;
        this.sourceName = aSourceName == null ? "" : aSourceName;
        this.createWindow();
        this.stage.show();
        this.showOnOpening();
    }
    //
    /**
     * Closes the window, if open, like its Close button and its title bar: cancels its running calculation and discards
     * everything it calculated (see {@link #release()}); the settings of the view tool and which sections are expanded
     * are kept.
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
     * {@link SettingsContainer#getScaffoldGraphNodeLimitSetting()}) to the open window: the shown graph is reduced and
     * drawn again with it, without calculating the scaffolds again; the drawings of newly shown scaffolds are made in the
     * background. While a calculation runs, the graph it shows when it is done is drawn with the new limit; if it is
     * cancelled or fails, the graph that is still shown is drawn again with the new limit (see
     * {@link #handleCancelledCalculation(ScaffoldGraphState.GraphKey, int)}). Does nothing without window; a window opened
     * later reads the setting itself.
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
        if (this.runningTask == null && this.state.getShownKey() != null) {
            this.show(this.state.getShownKey());
        }
    }
    //
    /**
     * Applies the maximum number of rings of a molecule of the preferences (see
     * {@link SettingsContainer#getScaffoldGraphMoleculeRingLimitSetting()}) to the open window without calculating
     * anything: it becomes part of the choices, so that the shown graph stays and is marked as outdated, and the next
     * Build uses the new limit. The scaffolds of the molecules stay cached, so that only the molecules left out before
     * are calculated then. Does nothing without window; a window opened later reads the setting itself.
     */
    public void applyMoleculeRingLimitSetting() {
        this.updateChoices();
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Creates the window with a new view and empty caches of the graphs and drawings, owned by the main window, at least
     * as large as the other views; its title names the chosen graph type and the source of the molecules.
     */
    private void createWindow() {
        this.moleculeList = List.copyOf(this.observedMoleculeList);
        this.treeMap = ScaffoldGraphViewController.createBoundedMap(ScaffoldGraphViewController.NUMBER_OF_KEPT_GRAPHS);
        this.networkMap = ScaffoldGraphViewController.createBoundedMap(ScaffoldGraphViewController.NUMBER_OF_KEPT_GRAPHS);
        this.validityMap = new ConcurrentHashMap<>();
        this.imageMap = ScaffoldGraphViewController.createBoundedMap(() -> this.numberOfKeptImages);
        this.readNodeLimitSetting();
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
            //a window closed by its title bar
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
     * Returns the maximum number of rings of a molecule of the preferences (see
     * {@link SettingsContainer#getScaffoldGraphMoleculeRingLimitSetting()}); a value outside the allowed range, e.g. of
     * an old settings file, gives the default.
     *
     * @return limit of the number of rings of a molecule of the graph
     */
    private int getMoleculeRingLimit() {
        int tmpRingLimit = this.settingsContainer.getScaffoldGraphMoleculeRingLimitSetting();
        return ScaffoldGraphState.isLegalMoleculeRingLimit(tmpRingLimit) ? tmpRingLimit : ScaffoldGraphState.MOLECULE_RING_LIMIT;
    }
    //
    /**
     * Connects the controls: graph type, scaffold type, minimum and the check boxes of the Molecules tab are choices
     * that only update the minimum field, the build button and the notice (see {@link #updateChoices()}); the build
     * button and Enter in the minimum field build the graph of the choices; the cancel button cancels the running
     * calculation; the save button saves the visible part or the whole graph; the close button closes the window like
     * its title bar (see {@link #closeWindow()}); a double click on a scaffold or a molecule
     * opens the molecules; the context menus and the link show the tree or network of one scaffold and the whole graph
     * again; the context menus of a scaffold and of the tile of a molecule get their structure entries; a click on the
     * caption of a section expands or collapses it.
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
            this.updateChoices();
        });
        this.view.getScaffoldModeComboBox().valueProperty().addListener((anObservable, anOldValue, aNewValue) -> {
            if (this.isControlChangedByController || aNewValue == null || aNewValue == anOldValue) {
                return;
            }
            this.scaffoldModeSetting.set(aNewValue);
            this.updateChoices();
        });
        this.view.getMinimumSpinner().valueProperty().addListener((anObservable, anOldValue, aNewValue) -> {
            if (!this.isControlChangedByController) {
                this.updateBuildControls();
            }
        });
        this.view.getBuildButton().setOnAction(anEvent -> this.build());
        this.view.getCancelButton().setOnAction(anEvent -> {
            if (this.runningTask != null) {
                this.runningTask.cancel(true);
            }
        });
        this.view.getSaveImageButton().setOnAction(anEvent -> this.saveImage());
        this.view.getVisiblePartMenuItem().setOnAction(anEvent -> this.chooseImageExtentAndSave(ImageExtent.VISIBLE_PART));
        this.view.getWholeGraphMenuItem().setOnAction(anEvent -> this.chooseImageExtentAndSave(ImageExtent.WHOLE_GRAPH));
        this.view.getCloseButton().setOnAction(anEvent -> this.closeWindow());
        this.view.getShowWholeGraphHyperlink().setOnAction(anEvent -> {
            this.view.getShowWholeGraphHyperlink().setVisited(false);
            this.showWholeGraph();
        });
        ScaffoldGraphPane tmpGraphPane = this.view.getGraphPane();
        tmpGraphPane.setShowMoleculesAction(this::showMoleculesOfNode);
        tmpGraphPane.setShowGraphOfScaffoldAction(this::showGraphOfScaffold);
        tmpGraphPane.setShowWholeGraphAction(this::showWholeGraph);
        tmpGraphPane.setShowTileMoleculesAction(this::showMoleculesOfTile);
        tmpGraphPane.setNodeMenuItemsFunction(this::createScaffoldMenuItems);
        tmpGraphPane.setTileMenuItemsFunction(this::createTileMenuItems);
        tmpGraphPane.setToggleSectionAction(this::toggleSection);
    }
    //
    /**
     * Lets the minimum field accept only digits and the word for the default minimum, "auto" (see
     * {@link ScaffoldGraphState#isMinimumFieldText(String)}), and turns any committed text into a valid minimum: a number
     * is clamped to 1 to the number of selected molecules, the beginning of "auto" gives
     * {@link ScaffoldGraphState#AUTOMATIC_MINIMUM}, any other text, e.g. an empty field, restores the previous minimum.
     * Enter builds the graph like the build button if it is enabled.
     */
    private void addMinimumFieldHandling() {
        Spinner<Integer> tmpSpinner = this.view.getMinimumSpinner();
        tmpSpinner.getEditor().setTextFormatter(new TextFormatter<>(aChange -> ScaffoldGraphState.isMinimumFieldText(aChange.getControlNewText())
                ? aChange : null));
        tmpSpinner.getValueFactory().setConverter(new StringConverter<>() {
            @Override
            public String toString(Integer anObject) {
                return anObject == null ? "" : ScaffoldGraphState.formatMinimum(anObject);
            }
            @Override
            public Integer fromString(String aString) {
                int tmpPrevious = tmpSpinner.getValue() == null ? ScaffoldGraphState.AUTOMATIC_MINIMUM : tmpSpinner.getValue();
                return ScaffoldGraphState.parseMinimum(aString, tmpPrevious, ScaffoldGraphViewController.this.getChoiceMaximum());
            }
        });
        //the spinner commits the text on Enter as well; afterwards, the field shows the minimum again if the text did not
        // change it, e.g. an empty field, and the graph is built
        tmpSpinner.getEditor().addEventHandler(ActionEvent.ACTION, anEvent -> Platform.runLater(() -> {
            this.showMinimumInField();
            if (this.view != null && !this.view.getBuildButton().isDisabled()) {
                this.build();
            } else {
                this.showShownMinimumIfUnchanged();
            }
        }));
        tmpSpinner.getEditor().focusedProperty().addListener((anObservable, anOldValue, aNewValue) -> {
            if (!aNewValue) {
                Platform.runLater(() -> {
                    this.showMinimumInField();
                    this.showShownMinimumIfUnchanged();
                });
            }
        });
    }
    //
    /**
     * Shows the current minimum in the minimum field, "auto" for the default.
     */
    private void showMinimumInField() {
        if (this.view != null && this.view.getMinimumSpinner().getValue() != null) {
            this.view.getMinimumSpinner().getEditor().setText(ScaffoldGraphState.formatMinimum(this.view.getMinimumSpinner().getValue()));
        }
    }
    //
    /**
     * Shows the effective minimum of the shown graph in the minimum field again (see
     * {@link ScaffoldGraphState#getShownEffectiveMinimum()}) if a number was committed that does not change the shown
     * graph, e.g. the requested minimum typed again while the field showed the smallest number of molecules of the drawn
     * scaffolds; "auto" stays.
     */
    private void showShownMinimumIfUnchanged() {
        if (this.view == null || this.runningTask != null || this.choiceKey == null || !this.choiceKey.equals(this.state.getShownKey())) {
            return;
        }
        int tmpFieldMinimum = this.getFieldMinimum();
        if (tmpFieldMinimum > ScaffoldGraphState.AUTOMATIC_MINIMUM && !this.state.isPending(this.choiceKey, tmpFieldMinimum)
                && tmpFieldMinimum != this.state.getShownEffectiveMinimum()) {
            this.setFieldMinimum(this.state.getShownEffectiveMinimum());
        }
    }
    //
    /**
     * Returns the minimum of the minimum field.
     *
     * @return minimum, {@link ScaffoldGraphState#AUTOMATIC_MINIMUM} for the default
     */
    private int getFieldMinimum() {
        Integer tmpValue = this.view.getMinimumSpinner().getValue();
        return tmpValue == null ? ScaffoldGraphState.AUTOMATIC_MINIMUM : tmpValue;
    }
    //
    /**
     * Sets the minimum field to the given minimum, with the number of molecules of the chosen selection as largest value,
     * without reacting to the change.
     *
     * @param aMinimum minimum, {@link ScaffoldGraphState#AUTOMATIC_MINIMUM} for the default
     */
    private void setFieldMinimum(int aMinimum) {
        this.isControlChangedByController = true;
        try {
            this.view.setMinimum(this.getChoiceMaximum(), aMinimum);
        } finally {
            this.isControlChangedByController = false;
        }
        this.showMinimumInField();
    }
    //
    /**
     * Returns the largest minimum of the choices: the number of selected molecules.
     *
     * @return number of molecules selected in the Molecules tab, at least 1
     */
    private int getChoiceMaximum() {
        return this.choiceKey == null ? 1 : Math.max(1, this.choiceKey.rowIndices().cardinality());
    }
    //
    /**
     * Builds the graph of the choices, i.e. of the chosen graph type and scaffold type for the molecules selected in the
     * Molecules tab, and shows it with the minimum of the field: "auto" gives the default minimum of the graph, a number
     * is clamped to 1 to the number of selected molecules. The graph is shown from the kept graphs and drawings if
     * possible, otherwise after a background calculation of what is missing; the shown graph stays until then, and if the
     * calculation is cancelled or fails, the requested minimum is set back (see
     * {@link #handleCancelledCalculation(ScaffoldGraphState.GraphKey, int)}). Does
     * nothing while a calculation runs, without selected molecules, or if the choices are those of the shown graph.
     */
    private void build() {
        if (!this.isWindowShowing()) {
            return;
        }
        //a typed minimum that has not been committed yet, e.g. if Build is pressed by the keyboard
        this.view.getMinimumSpinner().commitValue();
        this.updateChoices();
        ScaffoldGraphState.GraphKey tmpKey = this.choiceKey;
        int tmpFieldMinimum = this.getFieldMinimum();
        if (!this.state.isBuildEnabled(tmpKey, tmpFieldMinimum, this.runningTask != null)) {
            return;
        }
        this.state.requestMinimum(tmpKey, tmpFieldMinimum, tmpKey.rowIndices().cardinality());
        this.isCalculationCancelled = false;
        this.show(tmpKey);
    }
    //
    /**
     * Updates the window after a change of the choices: if the graph type, scaffold type or selection changed, the
     * minimum field shows the minimum with which Build would show their graph (see
     * {@link ScaffoldGraphState#getFieldMinimum(ScaffoldGraphState.GraphKey)}); then the build button and the notice are
     * updated. Nothing is calculated.
     */
    private void updateChoices() {
        this.isUpdateScheduled = false;
        if (!this.isWindowShowing()) {
            return;
        }
        ScaffoldGraphState.GraphKey tmpKey = this.getGraphKey();
        if (!Objects.equals(tmpKey, this.choiceKey)) {
            this.choiceKey = tmpKey;
            this.isCalculationCancelled = false;
            this.setFieldMinimum(this.state.getFieldMinimum(tmpKey));
        }
        this.updateBuildControls();
    }
    //
    /**
     * Updates the build button, the notice line, the message shown instead of a graph, the title and the hint from the
     * choices, the shown graph and the running calculation: Build is enabled if the choices differ from the shown graph
     * (see {@link ScaffoldGraphState#isBuildEnabled(ScaffoldGraphState.GraphKey, int, boolean)}); with a shown graph, the
     * notice says that a calculation runs, that no molecule is selected, or that the choices differ from it; without
     * graph, the message area says so.
     */
    private void updateBuildControls() {
        if (!this.isWindowShowing()) {
            return;
        }
        boolean tmpIsRunning = this.runningTask != null;
        int tmpFieldMinimum = this.getFieldMinimum();
        this.view.getBuildButton().setDisable(!this.state.isBuildEnabled(this.choiceKey, tmpFieldMinimum, tmpIsRunning));
        boolean tmpIsGraphShown = this.state.getShownKey() != null;
        String tmpText;
        if (tmpIsRunning) {
            tmpText = Message.get(this.runningKey.type() == ScaffoldGraphState.GraphType.TREE ? "ScaffoldGraphView.tree.calculating.text"
                    : "ScaffoldGraphView.network.calculating.text");
        } else if (this.choiceKey == null) {
            tmpText = Message.get("ScaffoldGraphView.noSelection.text");
        } else if (tmpIsGraphShown && !this.state.isPending(this.choiceKey, tmpFieldMinimum)) {
            tmpText = null;
        } else if (this.isCalculationCancelled) {
            tmpText = Message.get("ScaffoldGraphView.cancelled.text");
        } else if (!tmpIsGraphShown) {
            tmpText = String.format(Message.get("ScaffoldGraphView.choose.text"), ScaffoldGraphState.DEFAULT_NUMBER_OF_SCAFFOLDS,
                    ScaffoldGraphState.DEFAULT_NUMBER_OF_NETWORK_SCAFFOLDS);
        } else {
            tmpText = Message.get("ScaffoldGraphView.pending.text");
        }
        if (tmpIsGraphShown) {
            this.view.setNotice(tmpText);
        } else {
            this.view.setNotice(null);
            this.showMessage(tmpText);
        }
        this.stage.setTitle(this.getTitle());
        this.updateHint();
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
     * Returns the graph type of the shown graph, or the chosen one if no graph is shown.
     *
     * @return graph type the window describes
     */
    private ScaffoldGraphState.GraphType getShownGraphType() {
        ScaffoldGraphState.GraphKey tmpKey = this.state.getShownKey();
        return tmpKey == null ? this.getGraphType() : tmpKey.type();
    }
    //
    /**
     * Returns the scaffold type of the shown graph, or the chosen one if no graph is shown.
     *
     * @return scaffold mode option the window describes
     */
    private ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption getShownScaffoldModeOption() {
        ScaffoldGraphState.GraphKey tmpKey = this.state.getShownKey();
        return tmpKey == null ? this.getScaffoldModeOption() : ScaffoldGraphViewController.getModeOption(tmpKey.scaffoldMode());
    }
    //
    /**
     * Returns the title of the window: the graph type, the scaffold type unless it is the default, both of the shown
     * graph or, without graph, the chosen ones, and the name of the source of the molecules.
     *
     * @return window title
     */
    private String getTitle() {
        String tmpTitle = String.format(Message.get(this.getShownGraphType() == ScaffoldGraphState.GraphType.TREE ? "ScaffoldGraphView.tree.window.title"
                : "ScaffoldGraphView.network.window.title"), this.sourceName);
        ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption tmpMode = this.getShownScaffoldModeOption();
        return tmpMode == ScaffoldGraphViewController.DEFAULT_SCAFFOLD_MODE ? tmpTitle
                : String.format(Message.get("ScaffoldGraphView.scaffoldMode.window.title"), tmpTitle, tmpMode.getDisplayName());
    }
    //
    /**
     * Sets the sentence on how to read the graph of the shown type (without graph, of the chosen type) and the help in
     * its tooltip: zoom, move and double click, the difference of the numbers of tree and network, the fill by
     * frequency, the tree or network of one scaffold, the sections of the molecules that are not part of the graph, and
     * that the scaffolds are determined from the selected molecules without stereochemistry and independent of the
     * settings of the fragmenter.
     */
    private void updateHint() {
        boolean tmpIsTree = this.getShownGraphType() == ScaffoldGraphState.GraphType.TREE;
        String tmpTooltip = Message.get(tmpIsTree ? "ScaffoldGraphView.tree.hint.tooltip" : "ScaffoldGraphView.network.hint.tooltip") + "\n"
                + Message.get("ScaffoldGraphView.hint.frequency.tooltip") + "\n"
                + Message.get(tmpIsTree ? "ScaffoldGraphView.tree.hint.focus.tooltip" : "ScaffoldGraphView.network.hint.focus.tooltip") + "\n"
                + Message.get("ScaffoldGraphView.hint.noRingSystem.tooltip") + "\n"
                + Message.get("ScaffoldGraphView.hint.selection.tooltip");
        this.view.setHint(Message.get(tmpIsTree ? "ScaffoldGraphView.tree.hint.text" : "ScaffoldGraphView.network.hint.text"), tmpTooltip);
    }
    //
    /**
     * Shows the graph of the scaffold of the given node of the shown graph, starting with the minimum 1: in the tree
     * the one tree of the whole tree that contains the scaffold, complete from its root, in the network the scaffold
     * with its ancestors and descendants in the whole network. Does nothing while a calculation runs.
     *
     * @param aNodeIndex index of the node in the shown graph
     */
    private void showGraphOfScaffold(int aNodeIndex) {
        String tmpSmiles = this.getShownNodeSmiles(aNodeIndex);
        ScaffoldGraphState.GraphKey tmpShownKey = this.state.getShownKey();
        if (this.runningTask != null || tmpShownKey == null || tmpSmiles == null) {
            return;
        }
        this.state.focus(tmpSmiles);
        this.show(tmpShownKey);
    }
    //
    /**
     * Shows the whole graph again, all trees or the whole network, with the minimum it had before. Does nothing while a
     * calculation runs.
     */
    private void showWholeGraph() {
        ScaffoldGraphState.GraphKey tmpShownKey = this.state.getShownKey();
        if (this.runningTask == null && tmpShownKey != null && this.state.clearFocus()) {
            this.show(tmpShownKey);
        }
    }
    //
    /**
     * Makes the given part of the graph the one that the "PNG" button saves and saves it.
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
     * {@link ScaffoldGraphPane#createWholeGraphSnapshot()}), with the sections below the graph as they are shown,
     * collapsed or expanded; what is shown, also the tree or network of one scaffold. The alerts after saving speak of
     * an image, not of the screenshot of the overview. Does nothing without graph. The directory of the chosen file
     * becomes the new recent directory if it can be stored, otherwise the previous one is kept and the file is written
     * anyway (e.g. a protected folder on macOS).
     */
    private void saveImage() {
        ScaffoldGraphPane tmpGraphPane = this.view.getGraphPane();
        if (!tmpGraphPane.isShowingContent()) {
            return;
        }
        boolean tmpIsTree = this.getShownGraphType() == ScaffoldGraphState.GraphType.TREE;
        ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption tmpMode = this.getShownScaffoldModeOption();
        //the scaffold type unless it is the default and the source without its file extension, e.g.
        // "ScaffoldTree_Murcko-framework_[source]"; the window title keeps the whole name of the source
        String tmpModeName = tmpMode == ScaffoldGraphViewController.DEFAULT_SCAFFOLD_MODE ? null : tmpMode.getDisplayName();
        String tmpBaseName = FileUtil.replaceIllegalFileNameCharacters(ScaffoldGraphState.getImageFileName(Message.get(tmpIsTree
                ? "ScaffoldGraphView.tree.fileName.text" : "ScaffoldGraphView.network.fileName.text"), tmpModeName, this.sourceName), "_");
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
        OverviewViewController.createSnapshotWriteThread(tmpFile, tmpImage, this.view.getSaveImageButton(), this.stage,
                Message.get("ScaffoldGraphView.saveImage.success.title"), Message.get("ScaffoldGraphView.saveImage.success.header"),
                Message.get("ScaffoldGraphView.saveImage.error.title"), Message.get("ScaffoldGraphView.saveImage.error.header"),
                Message.get("ScaffoldGraphView.error.text")).start();
    }
    //
    /**
     * Sets the window up for the current choices when it opens, without calculating anything: the window asks to choose
     * and to press Build, and the minimum field shows the minimum Build would use.
     */
    private void showOnOpening() {
        this.choiceKey = this.getGraphKey();
        this.setFieldMinimum(this.state.getFieldMinimum(this.choiceKey));
        this.updateBuildControls();
    }
    //
    /**
     * Shows the graph of the given key at once if its whole graph and all drawings it needs are kept.
     *
     * @param aKey graph type, scaffold type and selection
     * @return true if the graph is shown, false if something is missing
     */
    private boolean showIfComplete(ScaffoldGraphState.GraphKey aKey) {
        boolean tmpIsTree = aKey.type() == ScaffoldGraphState.GraphType.TREE;
        ScaffoldTree tmpWholeTree = tmpIsTree ? this.treeMap.get(aKey) : null;
        ScaffoldNetwork tmpWholeNetwork = tmpIsTree ? null : this.networkMap.get(aKey);
        if (tmpWholeTree == null && tmpWholeNetwork == null) {
            return false;
        }
        ScaffoldGraphState tmpState = this.state.copyFor(aKey);
        //the scaffold of a shown tree or network of one scaffold can be missing from the graph of a changed selection
        tmpState.clearFocusIfMissing(tmpWholeTree, tmpWholeNetwork);
        int tmpMinimum = tmpState.getMinimum(aKey, tmpWholeTree, tmpWholeNetwork);
        List<String> tmpNeededSmiles = ScaffoldGraphViewController.getNeededSmiles(tmpState, tmpWholeTree, tmpWholeNetwork, tmpMinimum,
                this.getMolecules(aKey), this.expandedSections);
        //get, unlike containsKey, refreshes the access order of the kept drawings, so that the shown ones are kept
        if (!tmpNeededSmiles.stream().allMatch(aSmiles -> this.imageMap.get(aSmiles) != null)) {
            return false;
        }
        this.display(aKey, tmpWholeTree, tmpWholeNetwork);
        return true;
    }
    //
    /**
     * Shows the graph of the given key: from the kept graphs and drawings if possible, otherwise after a background
     * calculation of what is missing, while the shown graph stays. A running calculation of the same key is waited for;
     * one of another key is cancelled.
     *
     * @param aKey graph type, scaffold type and selection, e.g. of the choices on Build or of the shown graph
     */
    private void show(ScaffoldGraphState.GraphKey aKey) {
        if (!this.isWindowShowing() || this.showIfComplete(aKey)) {
            return;
        }
        if (this.runningTask != null) {
            if (aKey.equals(this.runningKey)) {
                //the running calculation shows the graph when it is done
                return;
            }
            //superseded
            this.runningTask.cancel(true);
            this.endCalculation();
        }
        boolean tmpIsTree = aKey.type() == ScaffoldGraphState.GraphType.TREE;
        int tmpNumberOfThreads = Math.max(1, this.settingsContainer.getNumberOfTasksForFragmentationSetting());
        this.startCalculation(new CalculationInput(aKey, this.getMolecules(aKey), tmpIsTree ? this.treeMap.get(aKey) : null,
                tmpIsTree ? null : this.networkMap.get(aKey), this.state.copyFor(aKey), EnumSet.copyOf(this.expandedSections), tmpNumberOfThreads));
    }
    //
    /**
     * Calculates in the background what is missing for the given graph type and selection: its whole graph if it is not
     * kept, and the drawings of the scaffolds and molecules to show; then shows the graph. The shown graph stays while the
     * calculation runs, without its network changes (see {@link ScaffoldGraphView#setCalculationRunning(boolean)}); a
     * cancelled or failed calculation leaves it (see {@link #handleCancelledCalculation(ScaffoldGraphState.GraphKey, int)}).
     *
     * @param anInput graph type, selection, kept graphs and state
     */
    private void startCalculation(CalculationInput anInput) {
        Task<Calculation> tmpTask = this.createCalculationTask(anInput);
        boolean tmpIsTree = anInput.key().type() == ScaffoldGraphState.GraphType.TREE;
        //read before the calculation thread starts, which uses the state copy
        int tmpNodeLimit = anInput.state().getNodeLimit();
        this.runningTask = tmpTask;
        this.runningKey = anInput.key();
        this.isCalculationCancelled = false;
        this.view.setCalculationRunning(true);
        this.view.getProgressBar().progressProperty().bind(tmpTask.progressProperty());
        this.updateBuildControls();
        tmpTask.setOnSucceeded(anEvent -> {
            if (this.runningTask != tmpTask) {
                return;
            }
            ScaffoldGraphState.GraphKey tmpKey = this.runningKey;
            this.endCalculation();
            Calculation tmpCalculation = tmpTask.getValue();
            if (tmpCalculation == null) {
                this.handleCancelledCalculation(tmpKey, tmpNodeLimit);
                return;
            }
            if (tmpCalculation.tree() != null) {
                this.treeMap.put(tmpCalculation.key(), tmpCalculation.tree());
            } else {
                this.networkMap.put(tmpCalculation.key(), tmpCalculation.network());
            }
            //the node limit may have changed meanwhile; the kept graphs and drawings are used
            this.show(tmpCalculation.key());
        });
        tmpTask.setOnCancelled(anEvent -> {
            if (this.runningTask != tmpTask) {
                return;
            }
            ScaffoldGraphState.GraphKey tmpKey = this.runningKey;
            this.endCalculation();
            this.handleCancelledCalculation(tmpKey, tmpNodeLimit);
        });
        tmpTask.setOnFailed(anEvent -> {
            if (this.runningTask != tmpTask) {
                return;
            }
            ScaffoldGraphState.GraphKey tmpKey = this.runningKey;
            this.endCalculation();
            this.handleCancelledCalculation(tmpKey, tmpNodeLimit);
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
     * Leaves the shown graph after a cancelled or failed calculation and says so: a minimum requested by the Build that
     * started the calculation is set back to the one before (see
     * {@link ScaffoldGraphState#restoreRequestedMinimum(ScaffoldGraphState.GraphKey)}), so that later redraws of the
     * shown graph do not use it; if the calculation was for the shown graph itself, e.g. for its tree or network of one
     * scaffold, the state is set back to the graph that is still shown (see {@link ScaffoldGraphState#restoreFocus()}).
     * If the node limit of the preferences was changed since the shown graph was drawn, e.g. while the calculation ran,
     * the shown graph is drawn again with the current limit (see
     * {@link ScaffoldGraphState#isRedrawAfterCancellationNeeded(ScaffoldGraphState.GraphKey, int)}): at once if its
     * drawings are kept, otherwise after a calculation of the missing drawings, during which the window shows that a
     * calculation runs; a cancelled or failed calculation that drew the shown graph with the current limit does not
     * start another one. The notice that the calculation was cancelled is shown when no calculation runs and the
     * choices differ from the shown graph, and Build is enabled again then.
     *
     * @param aKey graph type, scaffold type and selection of the calculation
     * @param aNodeLimit node limit with which the calculation was started
     */
    private void handleCancelledCalculation(ScaffoldGraphState.GraphKey aKey, int aNodeLimit) {
        if (!this.isWindowShowing()) {
            return;
        }
        this.state.restoreRequestedMinimum(aKey);
        if (aKey != null && aKey.equals(this.state.getShownKey())) {
            //not from the graph area, where the scaffold whose network is shown may not be drawn
            this.state.restoreFocus();
        }
        //after the minimum and the focus are set back, so that the graph is drawn as it is shown, only with the new limit
        if (this.state.isRedrawAfterCancellationNeeded(aKey, aNodeLimit)) {
            this.show(this.state.getShownKey());
        }
        //set after show(), since a started calculation resets it; while that calculation runs, the window shows that it
        // runs instead of the notice
        this.isCalculationCancelled = true;
        this.updateBuildControls();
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
                int tmpRingLimit = anInput.key().moleculeRingLimit();
                //the progress of the scaffolds is the first half, shown from the first report on (e.g. what a cancelled
                // calculation kept), then in steps of at least one molecule, from the threads of the pool
                int tmpProgressStep = Math.max(1, tmpMolecules.size() / ScaffoldGraphViewController.NUMBER_OF_PROGRESS_STEPS);
                AtomicInteger tmpShownProgress = new AtomicInteger(-tmpProgressStep);
                IntConsumer tmpProgressListener = aNumberOfFinished -> {
                    int tmpLastShown = tmpShownProgress.get();
                    if ((aNumberOfFinished - tmpLastShown >= tmpProgressStep || aNumberOfFinished == tmpMolecules.size())
                            && tmpShownProgress.compareAndSet(tmpLastShown, aNumberOfFinished)) {
                        this.updateProgress(aNumberOfFinished, tmpTotalWork);
                    }
                };
                if (tmpIsTree && tmpWholeTree == null) {
                    String[][] tmpChains = tmpCalculator.getScaffoldTreeChains(tmpMolecules, anInput.key().scaffoldMode(), tmpRingLimit, tmpIsParallel,
                            this::isCancelled, tmpProgressListener);
                    tmpWholeTree = this.isCancelled() ? null : ScaffoldTreeBuilder.build(tmpChains, ScaffoldGraphCalculator.getLeftOutIndices(tmpMolecules,
                            tmpRingLimit), aSmiles -> tmpValidityMap.computeIfAbsent(aSmiles, ScaffoldValidity::isValid));
                } else if (!tmpIsTree && tmpWholeNetwork == null) {
                    ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = tmpCalculator.getScaffoldNetworks(tmpMolecules, ScaffoldGraphState.NETWORK_RING_LIMIT,
                            anInput.key().scaffoldMode(), tmpRingLimit, tmpIsParallel, this::isCancelled, tmpProgressListener);
                    tmpWholeNetwork = this.isCancelled() ? null : ScaffoldNetworkBuilder.build(tmpNetworks, ScaffoldGraphCalculator.getLeftOutIndices(tmpMolecules,
                            tmpRingLimit), aSmiles -> tmpValidityMap.computeIfAbsent(aSmiles, ScaffoldValidity::isValid));
                }
                if (this.isCancelled()) {
                    return null;
                }
                ScaffoldGraphState tmpState = anInput.state();
                tmpState.clearFocusIfMissing(tmpWholeTree, tmpWholeNetwork);
                int tmpMinimum = tmpState.getMinimum(anInput.key(), tmpWholeTree, tmpWholeNetwork);
                List<String> tmpMissingList = ScaffoldGraphViewController.getNeededSmiles(tmpState, tmpWholeTree, tmpWholeNetwork, tmpMinimum, tmpMolecules,
                        anInput.expandedSections()).stream().filter(aSmiles -> tmpImageMap.get(aSmiles) == null).toList();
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
     * Shows the given graph of the selection with its information lines and the sections of the molecules that are not
     * part of it (none in the tree or network of one scaffold), makes it the shown graph of the state (see
     * {@link ScaffoldGraphState#showGraph(ScaffoldGraphState.GraphKey, ScaffoldTree, ScaffoldNetwork)}), which gives
     * the minimum with which it is reduced and its effective minimum, and updates the controls; if the choices are
     * those of the shown graph, the minimum field shows the effective minimum, which the summary names as well: the
     * smallest number of molecules of the drawn scaffolds if the node limit applies, otherwise the minimum used. The
     * tree or network of one scaffold is shown if one is chosen, with the scaffold in an orange frame. If only the
     * sections differ from the shown ones, e.g. since one was expanded meanwhile, only they are replaced, so that zoom
     * and position are kept.
     *
     * @param aKey graph type and selection
     * @param aWholeTree whole tree of the selection, null for a network
     * @param aWholeNetwork whole network of the selection, null for a tree
     */
    private void display(ScaffoldGraphState.GraphKey aKey, ScaffoldTree aWholeTree, ScaffoldNetwork aWholeNetwork) {
        boolean tmpIsSameKey = aKey.equals(this.state.getShownKey());
        int tmpMinimum = this.state.showGraph(aKey, aWholeTree, aWholeNetwork);
        int tmpEffectiveMinimum = this.state.getShownEffectiveMinimum();
        this.shownRowIndices = aKey.toRowIndexArray();
        if (aKey.equals(this.choiceKey)) {
            this.setFieldMinimum(tmpEffectiveMinimum);
        }
        ScaffoldTree tmpShownTree = aWholeTree == null ? null : this.state.selectShownTree(aWholeTree, tmpMinimum);
        ScaffoldNetwork tmpShownNetwork = aWholeNetwork == null ? null : this.state.selectShownNetwork(aWholeNetwork, tmpMinimum);
        boolean tmpIsFocused = this.state.isFocusedIn(aWholeTree, aWholeNetwork);
        int tmpShownFocusIndex = -1;
        if (tmpIsFocused) {
            tmpShownFocusIndex = tmpShownTree != null ? tmpShownTree.indexOf(this.state.getFocusedSmiles()) : tmpShownNetwork.indexOf(this.state.getFocusedSmiles());
        }
        List<String> tmpShownSmiles = ScaffoldGraphViewController.getSmiles(tmpShownTree, tmpShownNetwork);
        boolean tmpIsWholeGraphEmpty = aWholeTree != null ? aWholeTree.getNodes().isEmpty() : aWholeNetwork.getNodes().isEmpty();
        List<TileSection> tmpSections = tmpIsFocused ? List.of() : ScaffoldGraphViewController.getSections(aWholeTree, aWholeNetwork);
        List<ScaffoldGraphPane.TileArea> tmpTileAreas = this.createTileAreas(tmpSections, aWholeTree, aWholeNetwork, aKey.moleculeRingLimit());
        String tmpLimit = ScaffoldGraphViewController.getLimitLine(tmpShownTree, tmpShownNetwork, tmpMinimum, tmpEffectiveMinimum);
        if (tmpIsWholeGraphEmpty && tmpTileAreas.isEmpty()) {
            //molecules without ring system and left out ones have sections, so that all selected molecules are without
            // valid scaffold; they are named in the line above the graph
            this.view.showMessage(Message.get("ScaffoldGraphView.noValidScaffold.text"));
        } else if (tmpShownSmiles.isEmpty() && !tmpIsWholeGraphEmpty && tmpTileAreas.isEmpty()) {
            this.view.showMessage(String.format(Message.get("ScaffoldGraphView.noFrequentScaffold.text"), tmpMinimum));
        } else {
            if (tmpShownSmiles.isEmpty() && !tmpIsWholeGraphEmpty) {
                tmpLimit = String.format(Message.get("ScaffoldGraphView.noFrequentScaffold.text"), tmpMinimum);
            }
            ScaffoldGraphPane tmpGraphPane = this.view.getGraphPane();
            //drawn again only if the shown scaffolds change, so that zoom and selection are kept otherwise; the sections
            // of one key differ only in what is expanded and drawn
            if (!tmpIsSameKey || !tmpShownSmiles.equals(ScaffoldGraphViewController.getSmiles(tmpGraphPane.getTree(), tmpGraphPane.getNetwork()))
                    || tmpIsFocused != tmpGraphPane.isGraphOfScaffoldShown() || tmpShownFocusIndex != tmpGraphPane.getFocusedIndex()
                    || !tmpGraphPane.isShowingContent()) {
                this.view.setMessage(null);
                if (tmpShownNetwork != null) {
                    tmpGraphPane.showNetwork(tmpShownNetwork, this.imageMap::get, tmpIsFocused, tmpShownFocusIndex, tmpTileAreas);
                } else {
                    tmpGraphPane.showTree(tmpShownTree.getNodes().isEmpty() ? null : tmpShownTree, this.imageMap::get, tmpIsFocused, tmpShownFocusIndex,
                            tmpTileAreas);
                }
            } else if (!tmpTileAreas.equals(tmpGraphPane.getTileAreas())) {
                tmpGraphPane.setTileAreas(tmpTileAreas);
            }
            this.shownSections = tmpSections;
        }
        String tmpSummary = aWholeTree != null ? this.getTreeSummary(aWholeTree, tmpShownTree, tmpEffectiveMinimum)
                : this.getNetworkSummary(aWholeNetwork, tmpShownNetwork, tmpEffectiveMinimum);
        this.view.setWholeGraphLinkType(aKey.type());
        this.view.setInformation(new ScaffoldGraphView.Information(tmpSummary, tmpIsFocused ? this.getFocusLine(aWholeTree, aWholeNetwork, tmpShownTree,
                tmpShownNetwork) : null, this.getNotDrawnLine(aWholeTree, aWholeNetwork), this.getReducedLine(aWholeNetwork), tmpLimit));
        this.view.getSaveImageButton().setDisable(!this.view.getGraphPane().isShowingContent());
        this.updateBuildControls();
    }
    //
    /**
     * Returns the content of the given sections of the shown graph: the caption with the number and share of their
     * molecules and its tooltip, and, for an expanded section, a tile with drawing and name of each molecule that gets
     * one (see {@link TileGridLayout}); a drawing that is not made yet is null.
     *
     * @param aSections sections in the order in which they are shown, each with molecules
     * @param aWholeTree whole tree of the shown graph, null for a network
     * @param aWholeNetwork whole network of the shown graph, null for a tree
     * @param aRingLimit maximum number of rings of a molecule with which the graph was built
     * @return sections in the given order
     */
    private List<ScaffoldGraphPane.TileArea> createTileAreas(List<TileSection> aSections, ScaffoldTree aWholeTree, ScaffoldNetwork aWholeNetwork,
                                                             int aRingLimit) {
        List<ScaffoldGraphPane.TileArea> tmpAreas = new ArrayList<>(aSections.size());
        for (TileSection tmpSection : aSections) {
            int[] tmpIndices = ScaffoldGraphViewController.getSectionMoleculeIndices(tmpSection, aWholeTree, aWholeNetwork);
            boolean tmpIsExpanded = this.expandedSections.contains(tmpSection);
            int tmpNumberOfTiles = tmpIsExpanded ? TileGridLayout.getNumberOfMoleculeTiles(tmpIndices.length, ScaffoldGraphState.SECTION_TILE_LIMIT) : 0;
            List<ScaffoldGraphPane.Tile> tmpTiles = new ArrayList<>(tmpNumberOfTiles);
            for (int k = 0; k < tmpNumberOfTiles; k++) {
                MoleculeDataModel tmpMolecule = this.moleculeList.get(this.shownRowIndices[tmpIndices[k]]);
                tmpTiles.add(new ScaffoldGraphPane.Tile(tmpMolecule.getName(), String.format(Message.get("ScaffoldGraphView.section.tile.tooltip"),
                        tmpMolecule.getName(), tmpMolecule.getUniqueSmiles()), this.imageMap.get(tmpMolecule.getUniqueSmiles())));
            }
            double tmpPercent = 100.0 * tmpIndices.length / Math.max(1, this.shownRowIndices.length);
            String tmpCount = ScaffoldGraphViewController.count(tmpIndices.length, "molecules");
            String tmpCaption;
            String tmpTooltip;
            if (tmpSection == TileSection.NO_RING_SYSTEM) {
                tmpCaption = String.format(Locale.getDefault(), Message.get("ScaffoldGraphView.noRingSystem.caption.text"), tmpCount, tmpPercent);
                tmpTooltip = Message.get("ScaffoldGraphView.noRingSystem.caption.tooltip");
            } else {
                tmpCaption = String.format(Locale.getDefault(), Message.get("ScaffoldGraphView.moreRings.caption.text"), aRingLimit, tmpCount, tmpPercent);
                tmpTooltip = String.format(Locale.getDefault(), Message.get("ScaffoldGraphView.moreRings.caption.tooltip"), aRingLimit);
            }
            tmpAreas.add(new ScaffoldGraphPane.TileArea(tmpCaption, tmpTooltip, tmpTiles, tmpIndices.length, ScaffoldGraphState.SECTION_TILE_LIMIT,
                    tmpIsExpanded));
        }
        return tmpAreas;
    }
    //
    /**
     * Expands or collapses the given section of the shown graph (see {@link #updateSections(boolean)}); the choice is
     * kept for other graphs as well.
     *
     * @param aSectionIndex index of the section in the graph area
     */
    private void toggleSection(int aSectionIndex) {
        if (!this.isWindowShowing() || aSectionIndex < 0 || aSectionIndex >= this.shownSections.size()) {
            return;
        }
        TileSection tmpSection = this.shownSections.get(aSectionIndex);
        if (!this.expandedSections.remove(tmpSection)) {
            this.expandedSections.add(tmpSection);
        }
        this.updateSections(true);
    }
    //
    /**
     * Gives the sections of the shown graph to the graph area again, e.g. after one was expanded or collapsed or the
     * drawings of an expanded one were made, which lays out only them again, without moving the graph or changing zoom
     * and position. A tile whose drawing is not made yet shows only the name of its molecule; if asked to, the missing
     * drawings of the expanded sections are made in the background (see {@link #startDrawing}). Does nothing without
     * shown sections, e.g. in the tree or network of one scaffold.
     *
     * @param anIsDrawingStarted true to start the drawing of the missing drawings of the expanded sections
     */
    private void updateSections(boolean anIsDrawingStarted) {
        ScaffoldGraphState.GraphKey tmpKey = this.state.getShownKey();
        if (!this.isWindowShowing() || tmpKey == null || this.view.getGraphPane().getTileAreas().isEmpty()) {
            return;
        }
        boolean tmpIsTree = tmpKey.type() == ScaffoldGraphState.GraphType.TREE;
        ScaffoldTree tmpTree = tmpIsTree ? this.treeMap.get(tmpKey) : null;
        ScaffoldNetwork tmpNetwork = tmpIsTree ? null : this.networkMap.get(tmpKey);
        if (tmpTree == null && tmpNetwork == null) {
            return;
        }
        List<TileSection> tmpSections = ScaffoldGraphViewController.getSections(tmpTree, tmpNetwork);
        this.view.getGraphPane().setTileAreas(this.createTileAreas(tmpSections, tmpTree, tmpNetwork, tmpKey.moleculeRingLimit()));
        this.shownSections = tmpSections;
        if (anIsDrawingStarted) {
            List<String> tmpMissingList = ScaffoldGraphViewController.getTileSmiles(tmpTree, tmpNetwork, this.getMolecules(tmpKey), this.expandedSections)
                    .stream().filter(aSmiles -> this.imageMap.get(aSmiles) == null).distinct().toList();
            if (!tmpMissingList.isEmpty()) {
                this.startDrawing(tmpKey, tmpMissingList);
            }
        }
    }
    //
    /**
     * Makes the given drawings of the molecules of expanded sections in the background, with as many threads as the
     * setting of the number of tasks for the fragmentation allows, and shows the sections again when they are done, if
     * the graph of the given key is still shown. A running drawing is cancelled; what it has drawn is kept.
     *
     * @param aKey key of the shown graph
     * @param aSmilesList unique SMILES of the molecules to draw
     */
    private void startDrawing(ScaffoldGraphState.GraphKey aKey, List<String> aSmilesList) {
        if (this.drawingTask != null) {
            this.drawingTask.cancel(true);
        }
        Map<String, Image> tmpImageMap = this.imageMap;
        int tmpNumberOfThreads = Math.max(1, this.settingsContainer.getNumberOfTasksForFragmentationSetting());
        Task<Void> tmpTask = new Task<>() {
            @Override
            protected Void call() throws Exception {
                ForkJoinPool tmpPool = new ForkJoinPool(tmpNumberOfThreads);
                try {
                    tmpPool.submit(() -> aSmilesList.parallelStream().forEach(aSmiles -> {
                        if (!this.isCancelled() && tmpImageMap.get(aSmiles) == null) {
                            tmpImageMap.put(aSmiles, ScaffoldGraphViewController.depictStructure(aSmiles));
                        }
                    })).get();
                } catch (InterruptedException anException) {
                    Thread.currentThread().interrupt();
                } catch (ExecutionException anException) {
                    throw anException.getCause() instanceof Exception tmpCause ? tmpCause : anException;
                } finally {
                    tmpPool.shutdown();
                }
                return null;
            }
        };
        this.drawingTask = tmpTask;
        tmpTask.setOnSucceeded(anEvent -> {
            if (this.drawingTask != tmpTask) {
                return;
            }
            this.drawingTask = null;
            if (aKey.equals(this.state.getShownKey())) {
                this.updateSections(false);
            }
        });
        tmpTask.setOnCancelled(anEvent -> {
            if (this.drawingTask == tmpTask) {
                this.drawingTask = null;
            }
        });
        tmpTask.setOnFailed(anEvent -> {
            if (this.drawingTask == tmpTask) {
                this.drawingTask = null;
            }
            Throwable tmpCause = tmpTask.getException();
            ScaffoldGraphViewController.LOGGER.log(Level.WARNING, String.valueOf(tmpCause), tmpCause);
        });
        Thread tmpThread = new Thread(tmpTask, "ScaffoldGraph_Drawing_Thread");
        tmpThread.setDaemon(true);
        tmpThread.setUncaughtExceptionHandler(LogUtil.getUncaughtExceptionHandler());
        tmpThread.start();
    }
    //
    /**
     * Returns the summary of a tree: molecules, scaffolds, trees and the shown part, with the left out invalid scaffolds
     * and the scaffolds of several components.
     *
     * @param aWholeTree whole tree
     * @param aShownTree shown tree
     * @param aMinimum effective minimum number of molecules per shown scaffold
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
     * @param aMinimum effective minimum number of molecules per shown scaffold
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
        ScaffoldGraphState.GraphKey tmpKey = this.state.getShownKey();
        ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption tmpMode = tmpKey == null ? ScaffoldGraphViewController.DEFAULT_SCAFFOLD_MODE
                : ScaffoldGraphViewController.getModeOption(tmpKey.scaffoldMode());
        return tmpMode == ScaffoldGraphViewController.DEFAULT_SCAFFOLD_MODE ? Message.get("ScaffoldGraphView.scopeName")
                : String.format(Message.get("ScaffoldGraphView.scaffoldMode.scopeName"), Message.get("ScaffoldGraphView.scopeName"), tmpMode.getDisplayName());
    }
    //
    /**
     * Returns the line on the shown tree or network of one scaffold, the focused scaffold of the state, which is part
     * of the given whole graph: in the tree the number of scaffolds of its tree, with the root in the tooltip, in the
     * network the number of scaffolds of its network with its smaller and larger scaffolds.
     *
     * @param aWholeTree whole tree, null for a network
     * @param aWholeNetwork whole network, null for a tree
     * @param aShownTree shown part of the tree of the scaffold, null for a network
     * @param aShownNetwork shown part of the network of the scaffold, null for a tree
     * @return line with the whole unique SMILES in its tooltip
     */
    private ScaffoldGraphView.Line getFocusLine(ScaffoldTree aWholeTree, ScaffoldNetwork aWholeNetwork, ScaffoldTree aShownTree,
                                                ScaffoldNetwork aShownNetwork) {
        String tmpSmiles = this.state.getFocusedSmiles();
        if (aWholeTree != null) {
            ScaffoldTree tmpTreeOfScaffold = this.state.selectFocusedTree(aWholeTree);
            String tmpRootSmiles = aWholeTree.getNodes().get(aWholeTree.getRootIndex(aWholeTree.indexOf(tmpSmiles))).smiles();
            String tmpText = String.format(Message.get("ScaffoldGraphView.focus.tree.text"), ScaffoldGraphViewController.shorten(tmpSmiles),
                    ScaffoldGraphViewController.count(tmpTreeOfScaffold.getNodes().size(), "scaffolds"),
                    ScaffoldGraphViewController.count(aShownTree.getNodes().size(), "scaffolds"));
            return new ScaffoldGraphView.Line(tmpText, String.format(Message.get("ScaffoldGraphView.focus.tree.tooltip"), tmpSmiles, tmpRootSmiles));
        }
        ScaffoldNetwork tmpLineage = this.state.selectLineage(aWholeNetwork);
        int tmpFocusIndex = aWholeNetwork.indexOf(tmpSmiles);
        String tmpText = String.format(Message.get("ScaffoldGraphView.focus.network.text"), ScaffoldGraphViewController.shorten(tmpSmiles),
                ScaffoldGraphViewController.count(tmpLineage.getNodes().size(), "scaffolds"), aWholeNetwork.getAncestorIndices(tmpFocusIndex).length,
                aWholeNetwork.getDescendantIndices(tmpFocusIndex).length, ScaffoldGraphViewController.count(aShownNetwork.getNodes().size(), "scaffolds"));
        return new ScaffoldGraphView.Line(tmpText, String.format(Message.get("ScaffoldGraphView.focus.network.tooltip"), tmpSmiles));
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
     * Removes the graph area and the information lines and shows the given message instead, while no graph is shown.
     *
     * @param aMessage message
     */
    private void showMessage(String aMessage) {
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
     * Opens the molecule of the given tile of a section in an overview window, or all molecules of the section.
     *
     * @param aSectionIndex index of the section in the graph area
     * @param aTileIndex index of the tile in the section, -1 for all molecules of the section
     */
    private void showMoleculesOfTile(int aSectionIndex, int aTileIndex) {
        int[] tmpSectionIndices = this.getShownSectionMoleculeIndices(aSectionIndex);
        if (tmpSectionIndices == null || aTileIndex >= tmpSectionIndices.length) {
            return;
        }
        ScaffoldGraphState.GraphKey tmpKey = this.state.getShownKey();
        TileSection tmpSection = this.shownSections.get(aSectionIndex);
        int[] tmpIndices = aTileIndex < 0 ? tmpSectionIndices : new int[] {tmpSectionIndices[aTileIndex]};
        String tmpTitle;
        if (aTileIndex >= 0) {
            tmpTitle = this.moleculeList.get(this.shownRowIndices[tmpIndices[0]]).getName();
        } else if (tmpSection == TileSection.NO_RING_SYSTEM) {
            tmpTitle = Message.get("ScaffoldGraphView.noRingSystem.overview.title");
        } else {
            tmpTitle = String.format(Message.get("ScaffoldGraphView.moreRings.overview.title"), tmpKey.moleculeRingLimit());
        }
        this.openOverview(tmpTitle, tmpIndices);
    }
    //
    /**
     * Returns the indices of the molecules of the given section of the shown graph.
     *
     * @param aSectionIndex index of the section in the graph area
     * @return indices of the molecules in the shown graph in ascending order, null if there is no such section
     */
    private int[] getShownSectionMoleculeIndices(int aSectionIndex) {
        ScaffoldGraphState.GraphKey tmpKey = this.state.getShownKey();
        if (tmpKey == null || aSectionIndex < 0 || aSectionIndex >= this.shownSections.size()) {
            return null;
        }
        boolean tmpIsTree = tmpKey.type() == ScaffoldGraphState.GraphType.TREE;
        ScaffoldTree tmpTree = tmpIsTree ? this.treeMap.get(tmpKey) : null;
        ScaffoldNetwork tmpNetwork = tmpIsTree ? null : this.networkMap.get(tmpKey);
        if (tmpTree == null && tmpNetwork == null) {
            return null;
        }
        return ScaffoldGraphViewController.getSectionMoleculeIndices(this.shownSections.get(aSectionIndex), tmpTree, tmpNetwork);
    }
    //
    /**
     * Returns the unique SMILES of the scaffold of the given node of the shown graph.
     *
     * @param aNodeIndex index of the node in the shown tree or network
     * @return unique SMILES, null if there is no such node
     */
    private String getShownNodeSmiles(int aNodeIndex) {
        if (this.view == null || aNodeIndex < 0) {
            return null;
        }
        ScaffoldGraphPane tmpGraphPane = this.view.getGraphPane();
        if (tmpGraphPane.getTree() != null) {
            List<ScaffoldTree.Node> tmpNodes = tmpGraphPane.getTree().getNodes();
            return aNodeIndex < tmpNodes.size() ? tmpNodes.get(aNodeIndex).smiles() : null;
        }
        if (tmpGraphPane.getNetwork() != null) {
            List<ScaffoldNetwork.Node> tmpNodes = tmpGraphPane.getNetwork().getNodes();
            return aNodeIndex < tmpNodes.size() ? tmpNodes.get(aNodeIndex).smiles() : null;
        }
        return null;
    }
    //
    /**
     * Returns the structure entries of the context menu of the given node of the shown graph, those of the other views
     * (see {@link GuiUtil#createStructureMenuItems(MoleculeDataModel, Stage)}), for a data model of its scaffold
     * created from its unique SMILES: a scaffold is no imported molecule and has no name, so that its unique SMILES
     * serves as its name as well, which "Copy Name/ID" copies. The enlarged structure is owned by this window and modal
     * for it only, so that the main window stays usable as with the window itself; unlike the overview (see
     * {@link #openOverview(String, int[])}), every enlarged structure is a window of its own, so that a modal window of
     * the main window does not prevent it.
     *
     * @param aNodeIndex index of the node in the shown graph
     * @return new menu items, empty if there is no such node or no window
     */
    private List<MenuItem> createScaffoldMenuItems(int aNodeIndex) {
        String tmpSmiles = this.getShownNodeSmiles(aNodeIndex);
        if (tmpSmiles == null || !this.isWindowShowing()) {
            return List.of();
        }
        return GuiUtil.createStructureMenuItems(new MoleculeDataModel(tmpSmiles, tmpSmiles, new HashMap<>()), this.stage);
    }
    //
    /**
     * Returns the structure entries of the context menu of the given tile of a section, those of the other views (see
     * {@link GuiUtil#createStructureMenuItems(MoleculeDataModel, Stage)}) for its molecule, with the enlarged structure
     * owned by this window as for a scaffold (see {@link #createScaffoldMenuItems(int)}).
     *
     * @param aSectionIndex index of the section in the graph area
     * @param aTileIndex index of the tile of a molecule in the section
     * @return new menu items, empty if there is no such tile or no window
     */
    private List<MenuItem> createTileMenuItems(int aSectionIndex, int aTileIndex) {
        int[] tmpSectionIndices = this.getShownSectionMoleculeIndices(aSectionIndex);
        if (tmpSectionIndices == null || aTileIndex < 0 || aTileIndex >= tmpSectionIndices.length || !this.isWindowShowing()) {
            return List.of();
        }
        return GuiUtil.createStructureMenuItems(this.moleculeList.get(this.shownRowIndices[tmpSectionIndices[aTileIndex]]), this.stage);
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
     * Returns the graph type, the scaffold type, the selected molecules and the maximum number of rings of a molecule of
     * the preferences, the key of a built graph and its minimum.
     *
     * @return key of the choices with the row indices of the molecules selected in the Molecules tab; null if none is
     * selected
     */
    private ScaffoldGraphState.GraphKey getGraphKey() {
        BitSet tmpRowIndices = new BitSet(this.moleculeList.size());
        for (int i = 0; i < this.moleculeList.size(); i++) {
            if (this.moleculeList.get(i).isSelected()) {
                tmpRowIndices.set(i);
            }
        }
        return tmpRowIndices.isEmpty() ? null : new ScaffoldGraphState.GraphKey(this.getGraphType(), this.getScaffoldModeOption().getScaffoldModeOption(),
                tmpRowIndices, this.getMoleculeRingLimit());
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
     * Schedules one update of the choices for the next pulse, so that several changes, e.g. of all check boxes at once,
     * cause one update.
     */
    private void scheduleUpdate() {
        if (this.isUpdateScheduled) {
            return;
        }
        this.isUpdateScheduled = true;
        Platform.runLater(this::updateChoices);
    }
    //
    /**
     * Releases everything the window holds when it is closed, by its Close button, its title bar, a new import or when
     * the GUI is cleared: cancels its running calculation and drawing, whose results are then dropped, and forgets the
     * window; discards the molecules, the built graphs, the validity of the scaffolds, all drawings, the state with the
     * shown graph, its tree or network of one scaffold and the chosen minima, and the cached scaffolds of the
     * calculator of all scaffold types, so that their memory is released and the reopened window is empty until Build,
     * which calculates from scratch. The settings of the view tool, which sections are expanded and the followed
     * molecule list are kept.
     */
    private void release() {
        if (this.runningTask != null) {
            this.runningTask.cancel(true);
            this.runningTask = null;
        }
        if (this.drawingTask != null) {
            this.drawingTask.cancel(true);
            this.drawingTask = null;
        }
        this.shownSections = List.of();
        this.runningKey = null;
        this.isUpdateScheduled = false;
        this.isCalculationCancelled = false;
        this.stage = null;
        this.view = null;
        this.mainStage = null;
        this.shownRowIndices = new int[0];
        this.choiceKey = null;
        this.moleculeList = List.of();
        this.treeMap = null;
        this.networkMap = null;
        this.validityMap = null;
        this.imageMap = null;
        this.state.clear();
        this.calculator.clear();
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
     * given minimum: the shown scaffolds and, unless the tree or network of one scaffold is shown, the molecules of the
     * expanded sections that get a tile; a collapsed section needs none.
     *
     * @param aState display state with the focus
     * @param aWholeTree whole tree, null for a network
     * @param aWholeNetwork whole network, null for a tree
     * @param aMinimum minimum number of molecules per shown scaffold
     * @param aMolecules selected molecules of the graph
     * @param anExpandedSections expanded sections
     * @return unique SMILES of the needed drawings
     */
    private static List<String> getNeededSmiles(ScaffoldGraphState aState, ScaffoldTree aWholeTree, ScaffoldNetwork aWholeNetwork, int aMinimum,
                                                List<MoleculeDataModel> aMolecules, Set<TileSection> anExpandedSections) {
        List<String> tmpSmiles = new ArrayList<>(aState.getShownSmiles(aWholeTree, aWholeNetwork, aMinimum));
        if (!aState.isFocusedIn(aWholeTree, aWholeNetwork)) {
            tmpSmiles.addAll(ScaffoldGraphViewController.getTileSmiles(aWholeTree, aWholeNetwork, aMolecules, anExpandedSections));
        }
        return tmpSmiles;
    }
    //
    /**
     * Returns the unique SMILES of the molecules of the given expanded sections of a whole graph that get a tile.
     *
     * @param aWholeTree whole tree, null for a network
     * @param aWholeNetwork whole network, null for a tree
     * @param aMolecules selected molecules of the graph
     * @param anExpandedSections expanded sections
     * @return unique SMILES of the molecules with tile, in the order of the sections and tiles
     */
    private static List<String> getTileSmiles(ScaffoldTree aWholeTree, ScaffoldNetwork aWholeNetwork, List<MoleculeDataModel> aMolecules,
                                              Set<TileSection> anExpandedSections) {
        List<String> tmpSmiles = new ArrayList<>();
        for (TileSection tmpSection : ScaffoldGraphViewController.getSections(aWholeTree, aWholeNetwork)) {
            if (!anExpandedSections.contains(tmpSection)) {
                continue;
            }
            int[] tmpIndices = ScaffoldGraphViewController.getSectionMoleculeIndices(tmpSection, aWholeTree, aWholeNetwork);
            int tmpNumberOfTiles = TileGridLayout.getNumberOfMoleculeTiles(tmpIndices.length, ScaffoldGraphState.SECTION_TILE_LIMIT);
            for (int k = 0; k < tmpNumberOfTiles; k++) {
                tmpSmiles.add(aMolecules.get(tmpIndices[k]).getUniqueSmiles());
            }
        }
        return tmpSmiles;
    }
    //
    /**
     * Returns the sections of a whole graph that have molecules, in the order in which they are shown.
     *
     * @param aWholeTree whole tree, null for a network
     * @param aWholeNetwork whole network, null for a tree
     * @return sections with molecules, empty if none
     */
    private static List<TileSection> getSections(ScaffoldTree aWholeTree, ScaffoldNetwork aWholeNetwork) {
        List<TileSection> tmpSections = new ArrayList<>(TileSection.values().length);
        for (TileSection tmpSection : TileSection.values()) {
            if (ScaffoldGraphViewController.getSectionMoleculeIndices(tmpSection, aWholeTree, aWholeNetwork).length > 0) {
                tmpSections.add(tmpSection);
            }
        }
        return tmpSections;
    }
    //
    /**
     * Returns the indices of the molecules of the given section of a whole graph.
     *
     * @param aSection section
     * @param aWholeTree whole tree, null for a network
     * @param aWholeNetwork whole network, null for a tree
     * @return indices of the molecules in the selection of the graph, in ascending order
     */
    private static int[] getSectionMoleculeIndices(TileSection aSection, ScaffoldTree aWholeTree, ScaffoldNetwork aWholeNetwork) {
        return switch (aSection) {
            case NO_RING_SYSTEM -> aWholeTree != null ? aWholeTree.getAcyclicMoleculeIndices() : aWholeNetwork.getAcyclicMoleculeIndices();
            case MORE_RINGS -> aWholeTree != null ? aWholeTree.getLeftOutMoleculeIndices() : aWholeNetwork.getLeftOutMoleculeIndices();
        };
    }
    //
    /**
     * Returns the line shown when the node limit applies, with a sentence on the effective minimum shown in the minimum
     * field if it is above the minimum with which the graph is reduced.
     *
     * @param aShownTree shown tree, null for a network
     * @param aShownNetwork shown network, null for a tree
     * @param aMinimum minimum with which the graph is reduced
     * @param anEffectiveMinimum smallest number of molecules of the drawn scaffolds if the limit applies
     * @return line, null if the limit does not apply
     */
    private static String getLimitLine(ScaffoldTree aShownTree, ScaffoldNetwork aShownNetwork, int aMinimum, int anEffectiveMinimum) {
        boolean tmpIsApplied = aShownTree != null ? aShownTree.isNodeLimitApplied() : aShownNetwork.isNodeLimitApplied();
        if (!tmpIsApplied) {
            return null;
        }
        String tmpLine = String.format(Message.get("ScaffoldGraphView.limit.text"), aShownTree != null ? aShownTree.getNodes().size()
                : aShownNetwork.getNodes().size(), aShownTree != null ? aShownTree.getNumberOfScaffoldsAtMinimum() : aShownNetwork.getNumberOfScaffoldsAtMinimum());
        return anEffectiveMinimum > aMinimum ? tmpLine + " " + String.format(Message.get("ScaffoldGraphView.limit.effectiveMinimum.text"),
                anEffectiveMinimum, anEffectiveMinimum) : tmpLine;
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
     * Returns the number of drawings kept for the window: as many as the given node limit and the tiles of all sections,
     * expanded, need, and {@link #NUMBER_OF_EXTRA_KEPT_IMAGES} more.
     *
     * @param aNodeLimit largest number of shown scaffolds
     * @return number of kept drawings
     */
    private static int getNumberOfKeptImages(int aNodeLimit) {
        return aNodeLimit + TileSection.values().length * ScaffoldGraphState.SECTION_TILE_LIMIT + ScaffoldGraphViewController.NUMBER_OF_EXTRA_KEPT_IMAGES;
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
