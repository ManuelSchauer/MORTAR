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

import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.scaffoldgraph.LayeredNetworkLayout;
import de.unijena.cheminf.mortar.model.scaffoldgraph.LayeredTreeLayout;
import de.unijena.cheminf.mortar.model.scaffoldgraph.ScaffoldNetwork;
import de.unijena.cheminf.mortar.model.scaffoldgraph.ScaffoldTree;
import de.unijena.cheminf.mortar.model.scaffoldgraph.TileGridLayout;

import javafx.event.EventHandler;
import javafx.geometry.Insets;
import javafx.geometry.Pos;
import javafx.geometry.Rectangle2D;
import javafx.scene.Cursor;
import javafx.scene.Group;
import javafx.scene.Node;
import javafx.scene.SnapshotParameters;
import javafx.scene.control.ContextMenu;
import javafx.scene.control.Label;
import javafx.scene.control.MenuItem;
import javafx.scene.control.SeparatorMenuItem;
import javafx.scene.control.Tooltip;
import javafx.scene.image.Image;
import javafx.scene.image.ImageView;
import javafx.scene.image.WritableImage;
import javafx.scene.input.MouseButton;
import javafx.scene.layout.Background;
import javafx.scene.layout.BackgroundFill;
import javafx.scene.layout.Border;
import javafx.scene.layout.BorderStroke;
import javafx.scene.layout.BorderStrokeStyle;
import javafx.scene.layout.BorderWidths;
import javafx.scene.layout.CornerRadii;
import javafx.scene.layout.Pane;
import javafx.scene.layout.Region;
import javafx.scene.layout.StackPane;
import javafx.scene.layout.VBox;
import javafx.scene.paint.Color;
import javafx.scene.shape.Line;
import javafx.scene.shape.Polygon;
import javafx.scene.shape.Rectangle;
import javafx.scene.text.Font;
import javafx.scene.text.FontWeight;
import javafx.scene.text.Text;
import javafx.scene.transform.Scale;
import javafx.scene.transform.Translate;
import javafx.stage.Window;
import javafx.stage.WindowEvent;

import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Objects;
import java.util.function.Function;
import java.util.function.IntConsumer;
import java.util.function.IntFunction;
import java.util.stream.IntStream;

/**
 * Graph area of the scaffold graph window: draws a scaffold tree or a scaffold network (see {@link ScaffoldTree} and
 * {@link ScaffoldNetwork}) with zoom, move, selection and emphasis, and optional sections below the graph with one
 * tile per molecule that is not part of the graph, e.g. the molecules without ring system. The scaffold tree is laid out
 * by {@link LayeredTreeLayout} with the roots (smallest ring systems) at the top and its trees distributed over rows so
 * that they fill the area; the scaffold network by {@link LayeredNetworkLayout} in layers by the number of rings, the
 * smallest at the top; the sections by {@link TileGridLayout}. Every node shows the drawn scaffold and the number and share of the molecules that contain
 * it; frequent scaffolds have a thicker border and a light fill; a small "+n" in the top right corner of a node counts
 * its larger scaffolds that the reduction of the graph left out (see {@link ScaffoldTree#getNumberOfHiddenChildren(int)}
 * and {@link ScaffoldNetwork#getNumberOfHiddenChildren(int)}). Hovering a node shows its unique SMILES and counts, a
 * click selects it, a double click or the context menu opens its molecules; in the network, hovering or selecting a node
 * emphasises its edges, parents and children and dims the rest. The context menu of a node shows the graph of this
 * scaffold only, in the tree the one tree that contains it and in the network its ancestors and descendants, with the
 * chosen scaffold in an orange frame, or the whole graph again, as does the context menu of the background. A section
 * is collapsed to its caption line, with a triangle in front that points to the right, or expanded, with the triangle
 * pointing down and the tiles below the caption; a click on the caption asks to expand or collapse it, which lays out
 * the sections again without moving the graph or changing zoom and position. A tile shows a molecule and its name; a
 * double click or its context menu opens the molecule, the note tile on the molecules without tile and the context menu
 * of the caption open all molecules of the section. The context menus of a node and of the tile of a molecule start
 * with the structure entries supplied by the owner, e.g. those of
 * {@link GuiUtil#createStructureMenuItems(de.unijena.cheminf.mortar.model.data.MoleculeDataModel, javafx.stage.Stage)},
 * followed by a separator and the entries of the graph; all context menus are shown by
 * {@link GuiUtil#showContextMenu(ContextMenu, Node, javafx.scene.input.ContextMenuEvent)}. The scroll
 * wheel zooms around the mouse position, dragging moves the graph, a double click on the background fits it into the
 * area. What happens on these requests is set by the actions of the owner.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ScaffoldGraphPane extends Pane {
    //<editor-fold desc="public record Tile" defaultstate="collapsed">
    /**
     * One molecule of a section below the graph.
     *
     * @param name name of the molecule, shown below its drawing
     * @param tooltip tooltip of the tile, e.g. the name and the unique SMILES
     * @param image drawn molecule, null while it is not drawn yet
     */
    public record Tile(String name, String tooltip, Image image) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="public record TileArea" defaultstate="collapsed">
    /**
     * Content of one section below the graph.
     *
     * @param caption caption of the section, e.g. with the number of molecules
     * @param captionTooltip tooltip of the caption, null for none
     * @param tiles tiles of the molecules shown while the section is expanded, in their order; at most as many as
     *              {@link TileGridLayout} places; empty while it is collapsed
     * @param numberOfMolecules number of molecules of the section, also of those without tile; at least 1
     * @param tileLimit largest number of tiles including the note on the molecules without tile, see
     *                  {@link TileGridLayout#layoutSections}
     * @param isExpanded true if the tiles are shown, false if only the caption is
     */
    public record TileArea(String caption, String captionTooltip, List<Tile> tiles, int numberOfMolecules, int tileLimit, boolean isExpanded) {
        /**
         * Constructor, copies the list of tiles.
         *
         * @param caption caption of the section
         * @param captionTooltip tooltip of the caption
         * @param tiles tiles of the molecules shown while expanded
         * @param numberOfMolecules number of molecules of the section
         * @param tileLimit largest number of tiles
         * @param isExpanded true if the tiles are shown
         * @throws NullPointerException if the caption or the tiles are null
         */
        public TileArea {
            Objects.requireNonNull(caption, "caption is null");
            tiles = List.copyOf(Objects.requireNonNull(tiles, "tiles is null"));
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public interface TileAction" defaultstate="collapsed">
    /**
     * Action on molecules of a section below the graph.
     */
    @FunctionalInterface
    public interface TileAction {
        /**
         * Performs the action.
         *
         * @param aSectionIndex index of the section in the shown sections
         * @param aTileIndex index of the tile in the section, -1 for all molecules of the section
         */
        void accept(int aSectionIndex, int aTileIndex);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public interface TileMenuItemsFunction" defaultstate="collapsed">
    /**
     * Supplier of the structure entries of the context menu of a tile of a section below the graph.
     */
    @FunctionalInterface
    public interface TileMenuItemsFunction {
        /**
         * Returns the structure entries of the context menu of a tile.
         *
         * @param aSectionIndex index of the section in the shown sections
         * @param aTileIndex index of the tile of a molecule in the section
         * @return new menu items, empty for none
         */
        List<MenuItem> apply(int aSectionIndex, int aTileIndex);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Width of the drawn scaffold of a node.
     */
    public static final double IMAGE_WIDTH = 140.0;
    /**
     * Height of the drawn scaffold of a node.
     */
    public static final double IMAGE_HEIGHT = 100.0;
    /**
     * Factor of the resolution of the drawn scaffolds, so that they stay sharp when zoomed in and in a saved image.
     */
    public static final double IMAGE_RESOLUTION_FACTOR = 2.0;
    /**
     * Zoom of the drawn scaffolds relative to the standard size of the structure drawings, so that small ring systems
     * fill their node; larger ones are shrunk to fit.
     */
    public static final double IMAGE_ZOOM = 1.4;
    /**
     * Scale of an image of the whole graph unless it would exceed {@link #MAXIMUM_IMAGE_SIDE} or
     * {@link #MAXIMUM_IMAGE_PIXELS}: the resolution of the drawn scaffolds, so that they are as sharp as they are drawn.
     */
    public static final double WHOLE_GRAPH_IMAGE_SCALE = ScaffoldGraphPane.IMAGE_RESOLUTION_FACTOR;
    /**
     * Largest width or height of an image of the whole graph in pixels.
     */
    public static final double MAXIMUM_IMAGE_SIDE = 16000.0;
    /**
     * Largest number of pixels of an image of the whole graph, about 128 MB in memory while it is written, twice that
     * with its copy for the PNG encoder.
     */
    public static final double MAXIMUM_IMAGE_PIXELS = 32.0e6;
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Inner distance between the border of a node and its content; at least the thickest border.
     */
    private static final double NODE_PADDING = 4.0;
    /**
     * Height of the line with the number of molecules below the scaffold.
     */
    private static final double LABEL_HEIGHT = 18.0;
    /**
     * Width of a node.
     */
    private static final double NODE_WIDTH = ScaffoldGraphPane.IMAGE_WIDTH + 2 * ScaffoldGraphPane.NODE_PADDING;
    /**
     * Height of a node.
     */
    private static final double NODE_HEIGHT = ScaffoldGraphPane.IMAGE_HEIGHT + ScaffoldGraphPane.LABEL_HEIGHT + 2 * ScaffoldGraphPane.NODE_PADDING;
    /**
     * Node size and gaps of the tree: horizontal gap between neighbouring nodes of one tree and between neighbouring
     * trees, vertical gap between the layers and between the rows of trees.
     */
    private static final LayeredTreeLayout.Spacing TREE_SPACING = new LayeredTreeLayout.Spacing(ScaffoldGraphPane.NODE_WIDTH,
            ScaffoldGraphPane.NODE_HEIGHT, 16.0, 48.0, 44.0, 72.0);
    /**
     * Node size and gaps of the network: wider horizontal gaps within a layer and a larger vertical gap between the
     * layers than in the tree, so that the edges of a node with several parents can be told apart.
     */
    private static final LayeredTreeLayout.Spacing NETWORK_SPACING = new LayeredTreeLayout.Spacing(ScaffoldGraphPane.NODE_WIDTH,
            ScaffoldGraphPane.NODE_HEIGHT, 24.0, 48.0, 72.0, 72.0);
    /**
     * Height of the caption line of a section below the graph.
     */
    private static final double CAPTION_HEIGHT = 22.0;
    /**
     * Font size of the caption of a section.
     */
    private static final double CAPTION_FONT_SIZE = 14.0;
    /**
     * Width and height of the triangle in front of the caption of a section that shows whether it is expanded.
     */
    private static final double DISCLOSURE_MARK_SIZE = 10.0;
    /**
     * Gap between the triangle and the text of the caption of a section.
     */
    private static final double DISCLOSURE_MARK_GAP = 6.0;
    /**
     * Aspect ratio of the graph area assumed before it has a size.
     */
    private static final double DEFAULT_ASPECT_RATIO = 1.6;
    /**
     * Font size of the number of molecules below a scaffold, large enough to be read in a fitted tree.
     */
    private static final double LABEL_FONT_SIZE = 12.0;
    /**
     * Distance of the number of hidden children from the top and right edge of a node: the inner distance of the content,
     * so that it stays inside the thickest border.
     */
    private static final double HIDDEN_CHILDREN_MARGIN = ScaffoldGraphPane.NODE_PADDING;
    /**
     * Margin around the graph when it is fitted into the area.
     */
    private static final double FIT_MARGIN = 12.0;
    /**
     * Largest zoom of a fitted graph, so that a small graph is not enlarged beyond the size of its drawings.
     */
    private static final double MAXIMUM_FIT_ZOOM = 1.0;
    /**
     * Largest zoom with the scroll wheel.
     */
    private static final double MAXIMUM_ZOOM = 4.0;
    /**
     * Smallest zoom with the scroll wheel, unless the fitted graph is smaller.
     */
    private static final double MINIMUM_ZOOM = 0.05;
    /**
     * Factor of one scroll step of the zoom.
     */
    private static final double ZOOM_FACTOR = 1.2;
    /**
     * Thinnest border of a node, for the least frequent scaffolds.
     */
    private static final double THINNEST_BORDER = 1.0;
    /**
     * Thickest border of a node, for the most frequent scaffold.
     */
    private static final double THICKEST_BORDER = 3.0;
    /**
     * Border of the selected node and of the scaffold whose tree or network is shown.
     */
    private static final double SELECTED_BORDER = 3.5;
    /**
     * Colour of the borders of the nodes.
     */
    private static final Color BORDER_COLOR = Color.web("#7a7a7a");
    /**
     * Colour of the border of the selected node.
     */
    private static final Color SELECTED_COLOR = Color.web("#1565c0");
    /**
     * Colour of the border of the scaffold whose tree or network is shown, unless it is selected.
     */
    private static final Color FOCUS_COLOR = Color.web("#e65100");
    /**
     * Fill of the most frequent scaffold; the others are filled with a mixture of white and this colour by frequency.
     */
    private static final Color FREQUENT_FILL_COLOR = Color.web("#dceaf7");
    /**
     * Colour of the edges and of the line that separates the sections from the graph.
     */
    private static final Color EDGE_COLOR = Color.web("#9e9e9e");
    /**
     * Width of the edges.
     */
    private static final double EDGE_WIDTH = 1.4;
    /**
     * Width of the emphasised edges of the hovered or selected node of the network.
     */
    private static final double EMPHASISED_EDGE_WIDTH = 2.6;
    /**
     * Opacity of the nodes of the network that are not emphasised while a node is hovered or selected.
     */
    private static final double DIMMED_NODE_OPACITY = 0.25;
    /**
     * Opacity of the edges of the network that are not emphasised while a node is hovered or selected.
     */
    private static final double DIMMED_EDGE_OPACITY = 0.12;
    /**
     * Margin around the whole graph in a saved image, before scaling.
     */
    private static final double WHOLE_GRAPH_IMAGE_MARGIN = 16.0;
    /**
     * Corner radius of the nodes and tiles.
     */
    private static final double CORNER_RADIUS = 4.0;
    /**
     * Key of the frequency of a drawn node in its properties.
     */
    private static final String FREQUENCY_KEY = "ScaffoldGraphPane.frequency";
    /**
     * Key of the tooltip of a menu item in its properties.
     */
    private static final String MENU_ITEM_TOOLTIP_KEY = "ScaffoldGraphPane.menuItemTooltip";
    //</editor-fold>
    //
    //<editor-fold desc="private final class variables" defaultstate="collapsed">
    /**
     * Graph moved and scaled in this pane.
     */
    private final Group contentGroup;
    /**
     * Edges, nodes and the sections without zoom and move, e.g. for an image of the whole graph.
     */
    private final Group graphGroup;
    /**
     * Edges of the graph, behind the nodes.
     */
    private final Group edgeGroup;
    /**
     * Drawn nodes of the graph.
     */
    private final Group nodeGroup;
    /**
     * Sections below the graph: dividing line, captions and tiles.
     */
    private final Group tileGroup;
    /**
     * Move of the graph in this pane.
     */
    private final Translate translate;
    /**
     * Zoom of the graph.
     */
    private final Scale scale;
    /**
     * Context menu of a node: the structure entries of the owner and the entries of the graph.
     */
    private final ContextMenu nodeContextMenu;
    /**
     * Entries of the graph in the context menu of a node, after the structure entries of the owner.
     */
    private final List<MenuItem> nodeGraphMenuItems;
    /**
     * Entry of the context menu of a node of the tree that shows the tree of its scaffold only.
     */
    private final MenuItem showScaffoldTreeMenuItem;
    /**
     * Entry of the context menu of a node that shows all trees again, visible in the tree of one scaffold.
     */
    private final MenuItem showAllTreesMenuItem;
    /**
     * Entry of the context menu of a node of the network that shows the network of its scaffold only.
     */
    private final MenuItem showScaffoldNetworkMenuItem;
    /**
     * Entry of the context menu of a node that shows the whole network again, visible in the network of one scaffold.
     */
    private final MenuItem showWholeNetworkMenuItem;
    /**
     * Context menu of the background, shown in the tree or network of one scaffold.
     */
    private final ContextMenu backgroundContextMenu;
    /**
     * Context menu of a tile of a section: for the tile of a molecule the structure entries of the owner and the entry
     * of the graph, for the note tile only the entry of the graph.
     */
    private final ContextMenu tileContextMenu;
    /**
     * Entry of the context menu of a tile that opens its molecule or, for the note tile, all molecules of the section.
     */
    private final MenuItem showTileMoleculesMenuItem;
    /**
     * Context menu of the caption of a section.
     */
    private final ContextMenu captionContextMenu;
    //</editor-fold>
    //
    //<editor-fold desc="private class variables" defaultstate="collapsed">
    /**
     * Shown tree, null if none.
     */
    private ScaffoldTree tree;
    /**
     * Shown network, null if none.
     */
    private ScaffoldNetwork network;
    /**
     * Shown sections below the graph, from top to bottom; empty if none.
     */
    private List<TileArea> tileAreas;
    /**
     * Drawn node of every node of the shown graph.
     */
    private Region[] nodeRegions;
    /**
     * Parent indices of every node of the shown graph, for the edges.
     */
    private int[][] parentIndices;
    /**
     * Drawn edges of the shown graph.
     */
    private Line[] edgeLines;
    /**
     * Child node of every drawn edge.
     */
    private int[] edgeChildIndices;
    /**
     * Parent node of every drawn edge.
     */
    private int[] edgeParentIndices;
    /**
     * Index of the selected node, -1 if none.
     */
    private int selectedIndex;
    /**
     * Index of the node whose context menu is open, -1 if none.
     */
    private int contextMenuIndex;
    /**
     * Index of the section whose tile or caption has its context menu open.
     */
    private int contextMenuSectionIndex;
    /**
     * Index of the tile whose context menu is open, -1 for the note tile.
     */
    private int contextMenuTileIndex;
    /**
     * Index of the node of the scaffold whose tree or network is shown, -1 if it is not drawn or the whole graph is
     * shown.
     */
    private int focusedIndex;
    /**
     * Whether the tree or network of one scaffold is shown instead of the whole graph.
     */
    private boolean isFocused;
    /**
     * Whether the context menu entries that show the tree or network of one scaffold or the whole graph again are
     * disabled, e.g. while the window calculates another graph.
     */
    private boolean areFocusChangesDisabled;
    /**
     * Action that opens the molecules of a node, given its index.
     */
    private IntConsumer showMoleculesAction;
    /**
     * Action that shows the tree or network of the scaffold of a node, given its index in the shown graph.
     */
    private IntConsumer showGraphOfScaffoldAction;
    /**
     * Action that shows the whole graph again.
     */
    private Runnable showWholeGraphAction;
    /**
     * Supplier of the structure entries of the context menu of a node, given its index in the shown graph; null for
     * none.
     */
    private IntFunction<List<MenuItem>> nodeMenuItemsFunction;
    /**
     * Supplier of the structure entries of the context menu of the tile of a molecule; null for none.
     */
    private TileMenuItemsFunction tileMenuItemsFunction;
    /**
     * Action that opens the molecule of a tile or all molecules of a section.
     */
    private TileAction showTileMoleculesAction;
    /**
     * Action that expands or collapses a section, given its index.
     */
    private IntConsumer toggleSectionAction;
    /**
     * Width of the laid out graph without the sections.
     */
    private double graphWidth;
    /**
     * Height of the laid out graph without the sections.
     */
    private double graphHeight;
    /**
     * Aspect ratio of the pane with which the graph was last laid out, also for the sections.
     */
    private double layoutAspectRatio;
    /**
     * Width of the laid out graph with the sections.
     */
    private double contentWidth;
    /**
     * Height of the laid out graph with the sections.
     */
    private double contentHeight;
    /**
     * Mouse position in the scene and move at the start of a drag, null if no drag is going on.
     */
    private double[] dragStart;
    /**
     * Whether the user zoomed or moved the graph since it was last fitted; otherwise it is fitted again when the pane is
     * resized.
     */
    private boolean isViewChangedByUser;
    //</editor-fold>
    //
    //<editor-fold desc="constructor" defaultstate="collapsed">
    /**
     * Constructor, creates the empty graph area with white background and its context menus.
     */
    public ScaffoldGraphPane() {
        super();
        this.selectedIndex = -1;
        this.contextMenuIndex = -1;
        this.focusedIndex = -1;
        this.tileAreas = List.of();
        this.layoutAspectRatio = ScaffoldGraphPane.DEFAULT_ASPECT_RATIO;
        this.nodeRegions = new Region[0];
        this.parentIndices = new int[0][];
        this.edgeLines = new Line[0];
        this.edgeChildIndices = new int[0];
        this.edgeParentIndices = new int[0];
        this.translate = new Translate();
        this.scale = new Scale(1.0, 1.0, 0.0, 0.0);
        this.edgeGroup = new Group();
        this.nodeGroup = new Group();
        this.tileGroup = new Group();
        this.graphGroup = new Group(this.edgeGroup, this.nodeGroup, this.tileGroup);
        this.contentGroup = new Group(this.graphGroup);
        this.contentGroup.getTransforms().setAll(this.translate, this.scale);
        this.getChildren().add(this.contentGroup);
        this.setBackground(new Background(new BackgroundFill(Color.WHITE, CornerRadii.EMPTY, Insets.EMPTY)));
        this.setMinSize(0.0, 0.0);
        Rectangle tmpClip = new Rectangle();
        tmpClip.widthProperty().bind(this.widthProperty());
        tmpClip.heightProperty().bind(this.heightProperty());
        this.setClip(tmpClip);
        this.addZoomAndMove();
        //a resized area shows the whole graph again unless the user has zoomed or moved it
        this.widthProperty().addListener((anObservable, anOldValue, aNewValue) -> this.fitIfNotChangedByUser());
        this.heightProperty().addListener((anObservable, anOldValue, aNewValue) -> this.fitIfNotChangedByUser());
        //context menus
        MenuItem tmpShowMoleculesMenuItem = ScaffoldGraphPane.createMenuItem("ScaffoldGraphView.showMoleculesMenuItem");
        tmpShowMoleculesMenuItem.setOnAction(anEvent -> {
            if (this.contextMenuIndex >= 0 && this.showMoleculesAction != null) {
                this.showMoleculesAction.accept(this.contextMenuIndex);
            }
        });
        this.showScaffoldTreeMenuItem = ScaffoldGraphPane.createMenuItem("ScaffoldGraphView.showScaffoldTreeMenuItem");
        this.showScaffoldTreeMenuItem.setOnAction(anEvent -> this.fireShowGraphOfScaffoldAction());
        this.showAllTreesMenuItem = ScaffoldGraphPane.createMenuItem("ScaffoldGraphView.showAllTreesMenuItem");
        this.showAllTreesMenuItem.setOnAction(anEvent -> this.fireShowWholeGraphAction());
        this.showScaffoldNetworkMenuItem = ScaffoldGraphPane.createMenuItem("ScaffoldGraphView.showScaffoldNetworkMenuItem");
        this.showScaffoldNetworkMenuItem.setOnAction(anEvent -> this.fireShowGraphOfScaffoldAction());
        this.showWholeNetworkMenuItem = ScaffoldGraphPane.createMenuItem("ScaffoldGraphView.showWholeNetworkMenuItem");
        this.showWholeNetworkMenuItem.setOnAction(anEvent -> this.fireShowWholeGraphAction());
        this.nodeGraphMenuItems = List.of(tmpShowMoleculesMenuItem, new SeparatorMenuItem(), this.showScaffoldTreeMenuItem, this.showAllTreesMenuItem,
                this.showScaffoldNetworkMenuItem, this.showWholeNetworkMenuItem);
        this.nodeContextMenu = new ContextMenu();
        MenuItem tmpBackgroundShowAllTreesMenuItem = ScaffoldGraphPane.createMenuItem("ScaffoldGraphView.showAllTreesMenuItem");
        tmpBackgroundShowAllTreesMenuItem.setOnAction(anEvent -> this.fireShowWholeGraphAction());
        MenuItem tmpBackgroundShowWholeNetworkMenuItem = ScaffoldGraphPane.createMenuItem("ScaffoldGraphView.showWholeNetworkMenuItem");
        tmpBackgroundShowWholeNetworkMenuItem.setOnAction(anEvent -> this.fireShowWholeGraphAction());
        this.backgroundContextMenu = new ContextMenu(tmpBackgroundShowAllTreesMenuItem, tmpBackgroundShowWholeNetworkMenuItem);
        this.setOnContextMenuRequested(anEvent -> {
            //the nodes and tiles consume their own requests
            if (this.isGraphOfScaffoldShown()) {
                tmpBackgroundShowAllTreesMenuItem.setVisible(this.tree != null);
                tmpBackgroundShowWholeNetworkMenuItem.setVisible(this.network != null);
                tmpBackgroundShowAllTreesMenuItem.setDisable(this.areFocusChangesDisabled);
                tmpBackgroundShowWholeNetworkMenuItem.setDisable(this.areFocusChangesDisabled);
                GuiUtil.showContextMenu(this.backgroundContextMenu, this, anEvent);
                anEvent.consume();
            }
        });
        this.showTileMoleculesMenuItem = ScaffoldGraphPane.createMenuItem("ScaffoldGraphView.showTileMoleculesMenuItem");
        this.showTileMoleculesMenuItem.setOnAction(anEvent -> this.fireShowTileMoleculesAction(this.contextMenuSectionIndex, this.contextMenuTileIndex));
        this.tileContextMenu = new ContextMenu();
        MenuItem tmpShowSectionMoleculesMenuItem = ScaffoldGraphPane.createMenuItem("ScaffoldGraphView.showSectionMoleculesMenuItem");
        tmpShowSectionMoleculesMenuItem.setOnAction(anEvent -> this.fireShowTileMoleculesAction(this.contextMenuSectionIndex, -1));
        this.captionContextMenu = new ContextMenu(tmpShowSectionMoleculesMenuItem);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Shows the given tree and sections: lays them out, draws every node with the image returned for its unique SMILES,
     * and fits them into the pane; the selection is cleared.
     *
     * @param aTree tree to show, already reduced to the shown scaffolds; null for the sections only
     * @param anImageFunction returns the drawn scaffold of a unique SMILES
     * @param anIsFocused true if the tree is the tree of one scaffold (see {@link ScaffoldTree#selectTreeOf(int)}),
     *                    false for the whole tree
     * @param aFocusedIndex index of the node of the scaffold whose tree is shown, marked with an orange frame; -1 if
     *                      none or if it is not shown
     * @param aTileAreas sections below the graph, from top to bottom; empty for none
     * @throws NullPointerException if the image function or the sections are null
     */
    public void showTree(ScaffoldTree aTree, Function<String, Image> anImageFunction, boolean anIsFocused, int aFocusedIndex, List<TileArea> aTileAreas)
            throws NullPointerException {
        Objects.requireNonNull(anImageFunction, "anImageFunction is null");
        Objects.requireNonNull(aTileAreas, "aTileAreas is null");
        this.tree = aTree;
        this.network = null;
        this.isFocused = aTree != null && anIsFocused;
        this.focusedIndex = this.isFocused && aFocusedIndex >= 0 && aFocusedIndex < aTree.getNodes().size() ? aFocusedIndex : -1;
        List<ScaffoldTree.Node> tmpNodes = aTree == null ? List.of() : aTree.getNodes();
        this.parentIndices = tmpNodes.stream().map(aNode -> aNode.parentIndex() < 0 ? new int[0] : new int[] {aNode.parentIndex()})
                .toArray(int[][]::new);
        this.showNodes(tmpNodes.stream().map(ScaffoldTree.Node::smiles).toList(),
                tmpNodes.stream().mapToInt(ScaffoldTree.Node::getNumberOfMolecules).toArray(),
                IntStream.range(0, tmpNodes.size()).map(aTree == null ? anIndex -> 0 : aTree::getNumberOfHiddenChildren).toArray(),
                aTree == null ? 1 : aTree.getNumberOfMolecules(), anImageFunction, aTileAreas);
    }
    //
    /**
     * Shows the given network and sections: lays them out, draws every node with the image returned for its unique
     * SMILES, and fits them into the pane; the selection is cleared.
     *
     * @param aNetwork network to show, already reduced to the shown scaffolds
     * @param anImageFunction returns the drawn scaffold of a unique SMILES
     * @param anIsFocused true if the network is the network of one scaffold (see
     *                    {@link ScaffoldNetwork#selectLineage(int)}), false for the whole network
     * @param aFocusedIndex index of the node of the scaffold whose network is shown, marked with an orange frame; -1 if
     *                      none or if it is not shown
     * @param aTileAreas sections below the graph, from top to bottom; empty for none
     * @throws NullPointerException if the network, the image function or the sections are null
     */
    public void showNetwork(ScaffoldNetwork aNetwork, Function<String, Image> anImageFunction, boolean anIsFocused, int aFocusedIndex,
                            List<TileArea> aTileAreas) throws NullPointerException {
        Objects.requireNonNull(aNetwork, "aNetwork is null");
        Objects.requireNonNull(anImageFunction, "anImageFunction is null");
        Objects.requireNonNull(aTileAreas, "aTileAreas is null");
        this.tree = null;
        this.network = aNetwork;
        this.isFocused = anIsFocused;
        this.focusedIndex = anIsFocused && aFocusedIndex >= 0 && aFocusedIndex < aNetwork.getNodes().size() ? aFocusedIndex : -1;
        List<ScaffoldNetwork.Node> tmpNodes = aNetwork.getNodes();
        this.parentIndices = aNetwork.getParentIndices();
        this.showNodes(tmpNodes.stream().map(ScaffoldNetwork.Node::smiles).toList(),
                tmpNodes.stream().mapToInt(ScaffoldNetwork.Node::getNumberOfMolecules).toArray(),
                IntStream.range(0, tmpNodes.size()).map(aNetwork::getNumberOfHiddenChildren).toArray(), aNetwork.getNumberOfMolecules(),
                anImageFunction, aTileAreas);
        //hovering emphasises the neighbourhood of a node, leaving it that of the selected node
        for (int i = 0; i < this.nodeRegions.length; i++) {
            int tmpIndex = i;
            this.nodeRegions[i].setOnMouseEntered(anEvent -> this.emphasise(tmpIndex));
            this.nodeRegions[i].setOnMouseExited(anEvent -> this.emphasise(this.selectedIndex));
        }
    }
    //
    /**
     * Replaces the shown sections below the graph, e.g. after one was expanded or collapsed or its drawings were made,
     * and lays out only them again: the graph keeps its positions, and zoom and position of the view are kept. Does
     * nothing while neither a graph nor sections are shown.
     *
     * @param aTileAreas sections below the graph, from top to bottom; empty for none
     * @throws NullPointerException if the sections are null
     */
    public void setTileAreas(List<TileArea> aTileAreas) throws NullPointerException {
        Objects.requireNonNull(aTileAreas, "aTileAreas is null");
        if (!this.isShowingContent()) {
            return;
        }
        this.tileAreas = List.copyOf(aTileAreas);
        if (this.isShowingContent()) {
            this.layoutTileAreas();
        } else {
            //neither graph nor sections left
            this.clear();
        }
    }
    //
    /**
     * Removes the graph and the sections, e.g. while the graph is calculated or if there is nothing to show.
     */
    public void clear() {
        this.tree = null;
        this.network = null;
        this.tileAreas = List.of();
        this.nodeRegions = new Region[0];
        this.parentIndices = new int[0][];
        this.edgeLines = new Line[0];
        this.edgeChildIndices = new int[0];
        this.edgeParentIndices = new int[0];
        this.selectedIndex = -1;
        this.focusedIndex = -1;
        this.isFocused = false;
        this.edgeGroup.getChildren().clear();
        this.nodeGroup.getChildren().clear();
        this.tileGroup.getChildren().clear();
        this.graphWidth = 0.0;
        this.graphHeight = 0.0;
        this.contentWidth = 0.0;
        this.contentHeight = 0.0;
    }
    //
    /**
     * Shows the whole graph with the sections in the pane, centred, but not larger than the size of its drawings.
     */
    public void fitToView() {
        this.isViewChangedByUser = false;
        double tmpWidth = this.getWidth();
        double tmpHeight = this.getHeight();
        if (!this.isShowingContent() || tmpWidth <= 0.0 || tmpHeight <= 0.0 || this.contentWidth <= 0.0) {
            return;
        }
        double tmpZoom = Math.min(ScaffoldGraphPane.MAXIMUM_FIT_ZOOM, Math.min((tmpWidth - 2 * ScaffoldGraphPane.FIT_MARGIN) / this.contentWidth,
                (tmpHeight - 2 * ScaffoldGraphPane.FIT_MARGIN) / this.contentHeight));
        tmpZoom = Math.max(tmpZoom, 1.0e-3);
        this.scale.setX(tmpZoom);
        this.scale.setY(tmpZoom);
        //centred horizontally, the roots at the top
        this.translate.setX((tmpWidth - tmpZoom * this.contentWidth) / 2.0);
        this.translate.setY(ScaffoldGraphPane.FIT_MARGIN);
    }
    //
    /**
     * Selects the node with the given index, or none; in the network, the neighbourhood of the selected node is
     * emphasised.
     *
     * @param anIndex index of the node in the shown graph, -1 for none
     */
    public void selectNode(int anIndex) {
        int tmpOld = this.selectedIndex;
        this.selectedIndex = anIndex < 0 || anIndex >= this.nodeRegions.length ? -1 : anIndex;
        if (tmpOld >= 0 && tmpOld < this.nodeRegions.length) {
            this.updateNodeStyle(tmpOld);
        }
        if (this.selectedIndex >= 0) {
            this.updateNodeStyle(this.selectedIndex);
        }
        this.emphasise(this.selectedIndex);
    }
    //
    /**
     * Returns whether a graph or a section is shown.
     *
     * @return true if there is something to save as image
     */
    public boolean isShowingContent() {
        return this.tree != null || this.network != null || !this.tileAreas.isEmpty();
    }
    //
    /**
     * Returns the shown tree.
     *
     * @return shown tree, null if a network or nothing is shown instead
     */
    public ScaffoldTree getTree() {
        return this.tree;
    }
    //
    /**
     * Returns the shown network.
     *
     * @return shown network, null if a tree or nothing is shown instead
     */
    public ScaffoldNetwork getNetwork() {
        return this.network;
    }
    //
    /**
     * Returns the shown sections below the graph.
     *
     * @return unmodifiable list of the shown sections from top to bottom, empty if none
     */
    public List<TileArea> getTileAreas() {
        return this.tileAreas;
    }
    //
    /**
     * Returns whether the shown graph is the graph of one scaffold: the tree of one scaffold or the network of one
     * scaffold.
     *
     * @return true if the tree or network of one scaffold is shown
     */
    public boolean isGraphOfScaffoldShown() {
        return (this.tree != null || this.network != null) && this.isFocused;
    }
    //
    /**
     * Returns the index of the node of the scaffold whose tree or network is shown, marked with an orange frame.
     *
     * @return index in the shown graph, -1 if none
     */
    public int getFocusedIndex() {
        return this.focusedIndex;
    }
    //
    /**
     * Sets the action that opens the molecules of a node, called with the index of the node in the shown graph by a
     * double click and by the context menu.
     *
     * @param anAction action, null for none
     */
    public void setShowMoleculesAction(IntConsumer anAction) {
        this.showMoleculesAction = anAction;
    }
    //
    /**
     * Sets the action that shows the graph of the scaffold of a node, its tree in the tree and its network in the
     * network, called with the index of the node in the shown graph by the context menu of the node.
     *
     * @param anAction action, null for none
     */
    public void setShowGraphOfScaffoldAction(IntConsumer anAction) {
        this.showGraphOfScaffoldAction = anAction;
    }
    //
    /**
     * Sets the action that shows the whole graph again, called by the context menus in the tree or network of one
     * scaffold.
     *
     * @param anAction action, null for none
     */
    public void setShowWholeGraphAction(Runnable anAction) {
        this.showWholeGraphAction = anAction;
    }
    //
    /**
     * Disables or enables the context menu entries that show the tree or network of one scaffold or the whole graph
     * again, e.g. while the window calculates another graph; the other entries stay enabled.
     *
     * @param anAreDisabled true to disable the entries
     */
    public void setFocusChangesDisabled(boolean anAreDisabled) {
        this.areFocusChangesDisabled = anAreDisabled;
    }
    //
    /**
     * Sets the supplier of the structure entries of the context menu of a node, called with the index of the node in
     * the shown graph whenever its context menu is requested; the entries are shown before those of the graph,
     * separated from them.
     *
     * @param aFunction supplier of new menu items, null for none
     */
    public void setNodeMenuItemsFunction(IntFunction<List<MenuItem>> aFunction) {
        this.nodeMenuItemsFunction = aFunction;
    }
    //
    /**
     * Sets the supplier of the structure entries of the context menu of the tile of a molecule, called with the index
     * of the section and of the tile whenever its context menu is requested; the entries are shown before the one of
     * the graph, separated from it. The note tile on the molecules without tile gets none.
     *
     * @param aFunction supplier of new menu items, null for none
     */
    public void setTileMenuItemsFunction(TileMenuItemsFunction aFunction) {
        this.tileMenuItemsFunction = aFunction;
    }
    //
    /**
     * Sets the action that opens molecules of a section, called with the index of the section and the index of a tile by
     * its double click and its context menu, and with -1 for all molecules of the section by a double click on the note
     * tile and by its context menu and by the context menu of the caption.
     *
     * @param anAction action, null for none
     */
    public void setShowTileMoleculesAction(TileAction anAction) {
        this.showTileMoleculesAction = anAction;
    }
    //
    /**
     * Sets the action that expands or collapses a section, called with its index by a click on its caption; the action is
     * expected to give the changed sections to {@link #setTileAreas(List)}.
     *
     * @param anAction action, null for none
     */
    public void setToggleSectionAction(IntConsumer anAction) {
        this.toggleSectionAction = anAction;
    }
    //
    /**
     * Takes a snapshot of the visible part of the pane at the output scale of its window, so that it is as sharp as on
     * the screen. To be called on the JavaFX application thread.
     *
     * @return image of the visible part
     */
    public WritableImage createVisiblePartSnapshot() {
        Window tmpWindow = this.getScene() == null ? null : this.getScene().getWindow();
        double tmpScale = tmpWindow == null ? 1.0 : Math.max(1.0, tmpWindow.getOutputScaleX());
        SnapshotParameters tmpParameters = new SnapshotParameters();
        tmpParameters.setTransform(new Scale(tmpScale, tmpScale));
        return this.snapshot(tmpParameters, null);
    }
    //
    /**
     * Returns the scale of an image of the whole graph: {@link #WHOLE_GRAPH_IMAGE_SCALE}, reduced if the image would get
     * wider or higher than {@link #MAXIMUM_IMAGE_SIDE} or larger than {@link #MAXIMUM_IMAGE_PIXELS}.
     *
     * @return scale relative to the size of the laid out graph, 0 without graph
     */
    public double getWholeGraphImageScale() {
        if (!this.isShowingContent() || this.contentWidth <= 0.0) {
            return 0.0;
        }
        double tmpWidth = this.contentWidth + 2 * ScaffoldGraphPane.WHOLE_GRAPH_IMAGE_MARGIN;
        double tmpHeight = this.contentHeight + 2 * ScaffoldGraphPane.WHOLE_GRAPH_IMAGE_MARGIN;
        return Math.min(Math.min(ScaffoldGraphPane.WHOLE_GRAPH_IMAGE_SCALE, ScaffoldGraphPane.MAXIMUM_IMAGE_SIDE / Math.max(tmpWidth, tmpHeight)),
                Math.sqrt(ScaffoldGraphPane.MAXIMUM_IMAGE_PIXELS / (tmpWidth * tmpHeight)));
    }
    //
    /**
     * Takes a snapshot of the whole graph with the sections as they are shown, independent of zoom and move, at the scale of
     * {@link #getWholeGraphImageScale()} with a white background and a small margin; the frame of a selected node is
     * kept, the dimming of the other nodes is not. To be called on the JavaFX application thread.
     *
     * @return image of the whole graph, null without graph
     */
    public WritableImage createWholeGraphSnapshot() {
        double tmpScale = this.getWholeGraphImageScale();
        if (tmpScale <= 0.0) {
            return null;
        }
        //neither the hovered nor the selected node dims the others in the image
        this.emphasise(-1);
        try {
            double tmpMargin = ScaffoldGraphPane.WHOLE_GRAPH_IMAGE_MARGIN;
            SnapshotParameters tmpParameters = new SnapshotParameters();
            tmpParameters.setFill(Color.WHITE);
            tmpParameters.setTransform(new Scale(tmpScale, tmpScale));
            //whole pixels from the origin on, so that the image is not one pixel larger than its limits
            double tmpOrigin = Math.round(tmpMargin * tmpScale);
            tmpParameters.setViewport(new Rectangle2D(-tmpOrigin, -tmpOrigin, Math.floor((this.contentWidth + 2 * tmpMargin) * tmpScale),
                    Math.floor((this.contentHeight + 2 * tmpMargin) * tmpScale)));
            return this.graphGroup.snapshot(tmpParameters, null);
        } finally {
            this.emphasise(this.selectedIndex);
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Draws the nodes of the shown graph and the sections, lays them out and fits them into the pane; the selection is
     * cleared.
     *
     * @param aSmilesList unique SMILES of every node
     * @param aCounts number of molecules of every node
     * @param aHiddenChildCounts number of hidden children of every node
     * @param aTotal number of molecules of the graph, the reference of the shares
     * @param anImageFunction returns the drawn scaffold of a unique SMILES
     * @param aTileAreas sections below the graph
     */
    private void showNodes(List<String> aSmilesList, int[] aCounts, int[] aHiddenChildCounts, int aTotal, Function<String, Image> anImageFunction,
                           List<TileArea> aTileAreas) {
        this.selectedIndex = -1;
        this.tileAreas = List.copyOf(aTileAreas);
        int tmpLargestCount = 1;
        for (int tmpCount : aCounts) {
            tmpLargestCount = Math.max(tmpLargestCount, tmpCount);
        }
        this.nodeRegions = new Region[aSmilesList.size()];
        for (int i = 0; i < this.nodeRegions.length; i++) {
            this.nodeRegions[i] = this.createNodeRegion(i, aSmilesList.get(i), aCounts[i], aHiddenChildCounts[i], aTotal,
                    anImageFunction.apply(aSmilesList.get(i)), tmpLargestCount);
        }
        this.nodeGroup.getChildren().setAll(this.nodeRegions);
        this.applyLayout();
        this.fitToView();
    }
    //
    /**
     * Calls the action that shows the tree or network of the scaffold of the node whose context menu is open.
     */
    private void fireShowGraphOfScaffoldAction() {
        if (this.contextMenuIndex >= 0 && this.showGraphOfScaffoldAction != null) {
            this.showGraphOfScaffoldAction.accept(this.contextMenuIndex);
        }
    }
    //
    /**
     * Calls the action that shows the whole graph again.
     */
    private void fireShowWholeGraphAction() {
        if (this.showWholeGraphAction != null) {
            this.showWholeGraphAction.run();
        }
    }
    //
    /**
     * Calls the action that opens molecules of a section.
     *
     * @param aSectionIndex index of the section
     * @param aTileIndex index of the tile, -1 for all molecules of the section
     */
    private void fireShowTileMoleculesAction(int aSectionIndex, int aTileIndex) {
        if (this.showTileMoleculesAction != null) {
            this.showTileMoleculesAction.accept(aSectionIndex, aTileIndex);
        }
    }
    //
    /**
     * Creates the drawn node: the scaffold, below it the number and share of the molecules that contain it, in the top
     * right corner the number of its hidden children if there are any; border and fill by its frequency; tooltip,
     * selection, double click and context menu.
     *
     * @param anIndex index of the node
     * @param aSmiles unique SMILES of the scaffold
     * @param aNumberOfMolecules number of molecules that contain the scaffold
     * @param aNumberOfHiddenChildren number of children of the scaffold that are not drawn
     * @param aTotal number of molecules, the reference of the share
     * @param anImage drawn scaffold
     * @param aLargestCount number of molecules of the most frequent shown scaffold
     * @return drawn node of fixed size
     */
    private Region createNodeRegion(int anIndex, String aSmiles, int aNumberOfMolecules, int aNumberOfHiddenChildren, int aTotal, Image anImage,
                                    int aLargestCount) {
        int tmpTotal = Math.max(1, aTotal);
        double tmpPercent = 100.0 * aNumberOfMolecules / tmpTotal;
        StackPane tmpNodePane = ScaffoldGraphPane.createBox(anImage, String.format(Locale.getDefault(), Message.get("ScaffoldGraphView.node.label"),
                aNumberOfMolecules, tmpPercent));
        //the tree counts the molecules whose scaffold tree passes through the node, the network those that contain it
        String tmpTooltipText = String.format(Locale.getDefault(), Message.get(this.tree != null ? "ScaffoldGraphView.node.tooltip"
                : "ScaffoldGraphView.network.node.tooltip"), aSmiles, aNumberOfMolecules, tmpTotal, tmpPercent);
        //frequency: share of the most frequent shown scaffold, for the border and the fill
        double tmpFrequency = (double) aNumberOfMolecules / Math.max(1, aLargestCount);
        tmpNodePane.getProperties().put(ScaffoldGraphPane.FREQUENCY_KEY, tmpFrequency);
        if (aNumberOfHiddenChildren > 0) {
            tmpNodePane.getChildren().add(ScaffoldGraphPane.createHiddenChildrenLabel(aNumberOfHiddenChildren, tmpFrequency));
            //in the whole graph, the tree or network of the scaffold shows them; in the graph of one scaffold, a lower minimum
            // or a higher limit
            String tmpKey;
            if (this.isFocused) {
                tmpKey = "ScaffoldGraphView.hiddenChildren.minimum";
            } else {
                tmpKey = this.network != null ? "ScaffoldGraphView.hiddenChildren.network" : "ScaffoldGraphView.hiddenChildren.tree";
            }
            tmpKey += aNumberOfHiddenChildren == 1 ? ".one" : ".other";
            tmpTooltipText += "\n" + String.format(Locale.getDefault(), Message.get(tmpKey), aNumberOfHiddenChildren);
        }
        Tooltip.install(tmpNodePane, GuiUtil.createTooltip(tmpTooltipText));
        tmpNodePane.setOnMouseClicked(anEvent -> {
            if (anEvent.getButton() != MouseButton.PRIMARY || !anEvent.isStillSincePress()) {
                return;
            }
            this.selectNode(anIndex);
            if (anEvent.getClickCount() == 2 && this.showMoleculesAction != null) {
                this.showMoleculesAction.accept(anIndex);
            }
            anEvent.consume();
        });
        tmpNodePane.setOnContextMenuRequested(anEvent -> {
            this.selectNode(anIndex);
            this.contextMenuIndex = anIndex;
            //the entries of the graph type; the way back only in the graph of one scaffold
            boolean tmpIsNetwork = this.network != null;
            boolean tmpIsShownScaffold = this.isFocused && anIndex == this.focusedIndex;
            this.showScaffoldTreeMenuItem.setVisible(!tmpIsNetwork);
            this.showScaffoldNetworkMenuItem.setVisible(tmpIsNetwork);
            this.showAllTreesMenuItem.setVisible(!tmpIsNetwork && this.isFocused);
            this.showWholeNetworkMenuItem.setVisible(tmpIsNetwork && this.isFocused);
            for (MenuItem tmpMenuItem : List.of(this.showScaffoldTreeMenuItem, this.showScaffoldNetworkMenuItem)) {
                tmpMenuItem.setDisable(this.areFocusChangesDisabled || tmpIsShownScaffold);
            }
            this.showAllTreesMenuItem.setDisable(this.areFocusChangesDisabled);
            this.showWholeNetworkMenuItem.setDisable(this.areFocusChangesDisabled);
            this.nodeContextMenu.getItems().setAll(ScaffoldGraphPane.combineMenuItems(this.nodeMenuItemsFunction == null ? List.of()
                    : this.nodeMenuItemsFunction.apply(anIndex), this.nodeGraphMenuItems));
            GuiUtil.showContextMenu(this.nodeContextMenu, tmpNodePane, anEvent);
            anEvent.consume();
        });
        ScaffoldGraphPane.applyNodeStyle(tmpNodePane, tmpFrequency, false, anIndex == this.focusedIndex);
        return tmpNodePane;
    }
    //
    /**
     * Creates the drawn tile of a molecule of a section, or the note tile on the molecules without tile; a double click
     * and its context menu open its molecule or, for the note tile, all molecules of the section; the context menu of
     * the tile of a molecule offers its structure entries as well.
     *
     * @param aSectionIndex index of the section
     * @param aTileIndex index of the tile, -1 for the note tile
     * @param anImage drawn molecule, null for the note tile or while it is not drawn yet
     * @param aText name of the molecule, or the note
     * @param aTooltip tooltip of the tile
     * @return drawn tile of the size of a node
     */
    private Region createTileRegion(int aSectionIndex, int aTileIndex, Image anImage, String aText, String aTooltip) {
        StackPane tmpTilePane = ScaffoldGraphPane.createBox(anImage, aText);
        ScaffoldGraphPane.applyNodeStyle(tmpTilePane, 0.0, false, false);
        Tooltip.install(tmpTilePane, GuiUtil.createTooltip(aTooltip));
        tmpTilePane.setOnMouseClicked(anEvent -> {
            if (anEvent.getButton() != MouseButton.PRIMARY || !anEvent.isStillSincePress()) {
                return;
            }
            if (anEvent.getClickCount() == 2) {
                this.fireShowTileMoleculesAction(aSectionIndex, aTileIndex);
            }
            anEvent.consume();
        });
        tmpTilePane.setOnContextMenuRequested(anEvent -> {
            this.contextMenuSectionIndex = aSectionIndex;
            this.contextMenuTileIndex = aTileIndex;
            //the structure entries only for the tile of a molecule, not for the note tile
            this.tileContextMenu.getItems().setAll(ScaffoldGraphPane.combineMenuItems(aTileIndex < 0 || this.tileMenuItemsFunction == null ? List.of()
                    : this.tileMenuItemsFunction.apply(aSectionIndex, aTileIndex), List.of(this.showTileMoleculesMenuItem)));
            GuiUtil.showContextMenu(this.tileContextMenu, tmpTilePane, anEvent);
            anEvent.consume();
        });
        return tmpTilePane;
    }
    //
    /**
     * Creates the caption line of a section: a triangle that points to the right while the section is collapsed and down
     * while it is expanded, in the colour of the text, followed by the caption in bold. A click asks to expand or collapse
     * the section, also the first click of a double click, the second one is ignored; its context menu opens all
     * molecules of the section.
     *
     * @param aSectionIndex index of the section
     * @param aTileArea section
     * @return caption line
     */
    private Label createCaption(int aSectionIndex, TileArea aTileArea) {
        Label tmpCaption = new Label(aTileArea.caption());
        tmpCaption.setFont(ScaffoldGraphPane.getCaptionFont());
        tmpCaption.setMinHeight(ScaffoldGraphPane.CAPTION_HEIGHT);
        double tmpSize = ScaffoldGraphPane.DISCLOSURE_MARK_SIZE;
        //pointing to the right; turned to point down while expanded
        Polygon tmpMark = new Polygon(0.0, 0.0, tmpSize, tmpSize / 2.0, 0.0, tmpSize);
        tmpMark.fillProperty().bind(tmpCaption.textFillProperty());
        tmpMark.setRotate(aTileArea.isExpanded() ? 90.0 : 0.0);
        tmpCaption.setGraphic(tmpMark);
        tmpCaption.setGraphicTextGap(ScaffoldGraphPane.DISCLOSURE_MARK_GAP);
        tmpCaption.setCursor(Cursor.HAND);
        if (aTileArea.captionTooltip() != null) {
            Tooltip.install(tmpCaption, GuiUtil.createTooltip(aTileArea.captionTooltip()));
        }
        tmpCaption.setOnMouseClicked(anEvent -> {
            if (anEvent.getButton() != MouseButton.PRIMARY || !anEvent.isStillSincePress()) {
                return;
            }
            if (anEvent.getClickCount() == 1 && this.toggleSectionAction != null) {
                this.toggleSectionAction.accept(aSectionIndex);
            }
            anEvent.consume();
        });
        tmpCaption.setOnContextMenuRequested(anEvent -> {
            this.contextMenuSectionIndex = aSectionIndex;
            GuiUtil.showContextMenu(this.captionContextMenu, tmpCaption, anEvent);
            anEvent.consume();
        });
        return tmpCaption;
    }
    //
    /**
     * Draws the node with the given index as selected or not.
     *
     * @param anIndex index of the node
     */
    private void updateNodeStyle(int anIndex) {
        Region tmpRegion = this.nodeRegions[anIndex];
        double tmpFrequency = tmpRegion.getProperties().get(ScaffoldGraphPane.FREQUENCY_KEY) instanceof Double tmpValue ? tmpValue : 0.0;
        ScaffoldGraphPane.applyNodeStyle(tmpRegion, tmpFrequency, anIndex == this.selectedIndex, anIndex == this.focusedIndex);
    }
    //
    /**
     * Emphasises the neighbourhood of a node of the shown network: the node, its parents and children stay opaque, its
     * edges are drawn thicker in the colour of the selection, all other nodes and edges are dimmed; without node,
     * everything is drawn normally. Does nothing for a tree.
     *
     * @param anIndex index of the node, -1 for none
     */
    private void emphasise(int anIndex) {
        if (this.network == null) {
            return;
        }
        int tmpIndex = anIndex >= 0 && anIndex < this.nodeRegions.length ? anIndex : -1;
        boolean[] tmpIsEmphasised = new boolean[this.nodeRegions.length];
        if (tmpIndex >= 0) {
            ScaffoldNetwork.Node tmpNode = this.network.getNodes().get(tmpIndex);
            tmpIsEmphasised[tmpIndex] = true;
            for (int tmpParent : tmpNode.parentIndices()) {
                tmpIsEmphasised[tmpParent] = true;
            }
            for (int tmpChild : tmpNode.childIndices()) {
                tmpIsEmphasised[tmpChild] = true;
            }
        }
        for (int i = 0; i < this.nodeRegions.length; i++) {
            this.nodeRegions[i].setOpacity(tmpIndex < 0 || tmpIsEmphasised[i] ? 1.0 : ScaffoldGraphPane.DIMMED_NODE_OPACITY);
        }
        List<Line> tmpEmphasisedLines = new ArrayList<>();
        for (int e = 0; e < this.edgeLines.length; e++) {
            boolean tmpIsIncident = tmpIndex >= 0 && (this.edgeChildIndices[e] == tmpIndex || this.edgeParentIndices[e] == tmpIndex);
            Line tmpLine = this.edgeLines[e];
            tmpLine.setStroke(tmpIsIncident ? ScaffoldGraphPane.SELECTED_COLOR : ScaffoldGraphPane.EDGE_COLOR);
            tmpLine.setStrokeWidth(tmpIsIncident ? ScaffoldGraphPane.EMPHASISED_EDGE_WIDTH : ScaffoldGraphPane.EDGE_WIDTH);
            tmpLine.setOpacity(tmpIndex < 0 || tmpIsIncident ? 1.0 : ScaffoldGraphPane.DIMMED_EDGE_OPACITY);
            if (tmpIsIncident) {
                tmpEmphasisedLines.add(tmpLine);
            }
        }
        //the emphasised edges in front of the others
        for (Line tmpLine : tmpEmphasisedLines) {
            tmpLine.toFront();
        }
    }
    //
    /**
     * Zooms with the scroll wheel around the mouse position, moves the graph by dragging, clears the selection by a click
     * on the background and fits the graph by a double click on it.
     */
    private void addZoomAndMove() {
        this.setOnScroll(anEvent -> {
            if (anEvent.getDeltaY() == 0.0 || !this.isShowingContent()) {
                return;
            }
            double tmpZoom = this.scale.getX();
            double tmpFactor = anEvent.getDeltaY() > 0.0 ? ScaffoldGraphPane.ZOOM_FACTOR : 1.0 / ScaffoldGraphPane.ZOOM_FACTOR;
            double tmpNewZoom = Math.max(Math.min(ScaffoldGraphPane.MINIMUM_ZOOM, tmpZoom), Math.min(ScaffoldGraphPane.MAXIMUM_ZOOM, tmpZoom * tmpFactor));
            //the point of the graph under the mouse stays there
            double tmpContentX = (anEvent.getX() - this.translate.getX()) / tmpZoom;
            double tmpContentY = (anEvent.getY() - this.translate.getY()) / tmpZoom;
            this.scale.setX(tmpNewZoom);
            this.scale.setY(tmpNewZoom);
            this.translate.setX(anEvent.getX() - tmpNewZoom * tmpContentX);
            this.translate.setY(anEvent.getY() - tmpNewZoom * tmpContentY);
            this.isViewChangedByUser = true;
            anEvent.consume();
        });
        this.setOnMousePressed(anEvent -> this.dragStart = new double[] {anEvent.getSceneX(), anEvent.getSceneY(),
                this.translate.getX(), this.translate.getY()});
        this.setOnMouseDragged(anEvent -> {
            if (this.dragStart == null || anEvent.getButton() != MouseButton.PRIMARY) {
                return;
            }
            this.translate.setX(this.dragStart[2] + anEvent.getSceneX() - this.dragStart[0]);
            this.translate.setY(this.dragStart[3] + anEvent.getSceneY() - this.dragStart[1]);
            this.isViewChangedByUser = true;
        });
        this.setOnMouseReleased(anEvent -> this.dragStart = null);
        this.setOnMouseClicked(anEvent -> {
            if (anEvent.getButton() != MouseButton.PRIMARY || !anEvent.isStillSincePress()) {
                return;
            }
            if (anEvent.getClickCount() == 2) {
                this.fitToView();
            } else {
                this.selectNode(-1);
            }
        });
    }
    //
    /**
     * Fits the graph into the pane if the user has not zoomed or moved it since it was last fitted.
     */
    private void fitIfNotChangedByUser() {
        if (!this.isViewChangedByUser && this.isShowingContent()) {
            this.applyLayout();
            this.fitToView();
        }
    }
    //
    /**
     * Lays out the shown graph for the shape of the pane, places the nodes and draws the edges from the bottom of every
     * parent to the top of its children: a tree with its trees distributed over rows (see
     * {@link LayeredTreeLayout#layoutInRows}), a network in layers by the number of rings (see
     * {@link LayeredNetworkLayout#layout}); below them the sections (see {@link #layoutTileAreas()}).
     */
    private void applyLayout() {
        if (!this.isShowingContent()) {
            return;
        }
        double tmpWidth = this.getWidth() - 2 * ScaffoldGraphPane.FIT_MARGIN;
        double tmpHeight = this.getHeight() - 2 * ScaffoldGraphPane.FIT_MARGIN;
        double tmpAspectRatio = tmpWidth > 0.0 && tmpHeight > 0.0 ? tmpWidth / tmpHeight : ScaffoldGraphPane.DEFAULT_ASPECT_RATIO;
        LayeredTreeLayout.Result tmpLayout;
        if (this.tree != null) {
            tmpLayout = LayeredTreeLayout.layoutInRows(this.tree.getParentIndices(), ScaffoldGraphPane.TREE_SPACING, tmpAspectRatio);
        } else if (this.network != null) {
            tmpLayout = LayeredNetworkLayout.layout(this.network.getLayers(), this.parentIndices, ScaffoldGraphPane.NETWORK_SPACING, tmpAspectRatio);
        } else {
            tmpLayout = new LayeredTreeLayout.Result(new double[0], new double[0], 0.0, 0.0);
        }
        double[] tmpX = tmpLayout.x();
        double[] tmpY = tmpLayout.y();
        List<Line> tmpLines = new ArrayList<>(this.parentIndices.length);
        List<Integer> tmpChildList = new ArrayList<>(this.parentIndices.length);
        List<Integer> tmpParentList = new ArrayList<>(this.parentIndices.length);
        for (int i = 0; i < this.parentIndices.length; i++) {
            this.nodeRegions[i].relocate(tmpX[i], tmpY[i]);
            for (int tmpParent : this.parentIndices[i]) {
                Line tmpLine = new Line(tmpX[tmpParent] + ScaffoldGraphPane.NODE_WIDTH / 2.0, tmpY[tmpParent] + ScaffoldGraphPane.NODE_HEIGHT,
                        tmpX[i] + ScaffoldGraphPane.NODE_WIDTH / 2.0, tmpY[i]);
                tmpLine.setStroke(ScaffoldGraphPane.EDGE_COLOR);
                tmpLine.setStrokeWidth(ScaffoldGraphPane.EDGE_WIDTH);
                tmpLines.add(tmpLine);
                tmpChildList.add(i);
                tmpParentList.add(tmpParent);
            }
        }
        this.edgeGroup.getChildren().setAll(tmpLines);
        this.edgeLines = tmpLines.toArray(new Line[0]);
        this.edgeChildIndices = tmpChildList.stream().mapToInt(Integer::intValue).toArray();
        this.edgeParentIndices = tmpParentList.stream().mapToInt(Integer::intValue).toArray();
        this.graphWidth = tmpLayout.width();
        this.graphHeight = tmpLayout.height();
        this.layoutAspectRatio = tmpAspectRatio;
        this.layoutTileAreas();
        this.emphasise(this.selectedIndex);
    }
    //
    /**
     * Draws and places the sections below the laid out graph, see {@link TileGridLayout#layoutSections}, with the size
     * and aspect ratio of the last layout of the graph, and sets the size of the content to that of the graph and the
     * sections together; without sections, only the graph. The graph itself is not changed. The tiles of a collapsed
     * section are not created.
     */
    private void layoutTileAreas() {
        List<TileGridLayout.Section> tmpSections = new ArrayList<>(this.tileAreas.size());
        for (TileArea tmpArea : this.tileAreas) {
            tmpSections.add(new TileGridLayout.Section(tmpArea.numberOfMolecules(), tmpArea.tileLimit(), tmpArea.isExpanded(),
                    ScaffoldGraphPane.getCaptionWidth(tmpArea.caption())));
        }
        TileGridLayout.SectionsResult tmpLayout = TileGridLayout.layoutSections(this.graphWidth, this.graphHeight, tmpSections,
                ScaffoldGraphPane.TREE_SPACING, ScaffoldGraphPane.CAPTION_HEIGHT, this.layoutAspectRatio);
        List<Node> tmpChildren = new ArrayList<>();
        if (!this.tileAreas.isEmpty() && this.graphHeight > 0.0) {
            double tmpLineY = this.graphHeight + (tmpLayout.top() - this.graphHeight) / 2.0;
            Line tmpSeparator = new Line(0.0, tmpLineY, tmpLayout.width(), tmpLineY);
            tmpSeparator.setStroke(ScaffoldGraphPane.EDGE_COLOR);
            tmpSeparator.setStrokeWidth(ScaffoldGraphPane.EDGE_WIDTH);
            tmpSeparator.getStrokeDashArray().setAll(8.0, 6.0);
            tmpChildren.add(tmpSeparator);
        }
        for (int s = 0; s < this.tileAreas.size(); s++) {
            TileArea tmpArea = this.tileAreas.get(s);
            TileGridLayout.Result tmpGrid = tmpLayout.sections().get(s);
            Label tmpCaption = this.createCaption(s, tmpArea);
            tmpCaption.relocate(0.0, tmpGrid.top());
            tmpChildren.add(tmpCaption);
            double[] tmpX = tmpGrid.x();
            double[] tmpY = tmpGrid.y();
            List<Tile> tmpTiles = tmpArea.tiles();
            for (int k = 0; k < tmpX.length; k++) {
                Region tmpRegion;
                if (k < tmpGrid.numberOfMoleculeTiles() && k < tmpTiles.size()) {
                    Tile tmpTile = tmpTiles.get(k);
                    tmpRegion = this.createTileRegion(s, k, tmpTile.image(), tmpTile.name(), tmpTile.tooltip());
                } else {
                    String tmpNote = String.format(Message.get("ScaffoldGraphView.section.more.text"),
                            tmpArea.numberOfMolecules() - tmpGrid.numberOfMoleculeTiles());
                    tmpRegion = this.createTileRegion(s, -1, null, tmpNote, Message.get("ScaffoldGraphView.section.more.tooltip"));
                }
                tmpRegion.relocate(tmpX[k], tmpY[k]);
                tmpChildren.add(tmpRegion);
            }
        }
        this.tileGroup.getChildren().setAll(tmpChildren);
        this.contentWidth = tmpLayout.width();
        this.contentHeight = tmpLayout.height();
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Creates a box of the size of a node: the given image, below it the given text in one line.
     *
     * @param anImage image, null for none
     * @param aText text below the image
     * @return box of fixed size without border
     */
    private static StackPane createBox(Image anImage, String aText) {
        ImageView tmpImageView = new ImageView(anImage);
        tmpImageView.setFitWidth(ScaffoldGraphPane.IMAGE_WIDTH);
        tmpImageView.setFitHeight(ScaffoldGraphPane.IMAGE_HEIGHT);
        tmpImageView.setPreserveRatio(true);
        tmpImageView.setSmooth(true);
        StackPane tmpImagePane = new StackPane(tmpImageView);
        tmpImagePane.setPrefSize(ScaffoldGraphPane.IMAGE_WIDTH, ScaffoldGraphPane.IMAGE_HEIGHT);
        tmpImagePane.setMinSize(ScaffoldGraphPane.IMAGE_WIDTH, ScaffoldGraphPane.IMAGE_HEIGHT);
        tmpImagePane.setMaxSize(ScaffoldGraphPane.IMAGE_WIDTH, ScaffoldGraphPane.IMAGE_HEIGHT);
        Label tmpLabel = new Label(aText);
        tmpLabel.setMinHeight(ScaffoldGraphPane.LABEL_HEIGHT);
        tmpLabel.setPrefHeight(ScaffoldGraphPane.LABEL_HEIGHT);
        tmpLabel.setMaxWidth(Double.MAX_VALUE);
        tmpLabel.setAlignment(Pos.CENTER);
        tmpLabel.setFont(Font.font(ScaffoldGraphPane.LABEL_FONT_SIZE));
        VBox tmpBox = new VBox(0.0, tmpImagePane, tmpLabel);
        tmpBox.setPadding(new Insets(ScaffoldGraphPane.NODE_PADDING));
        StackPane tmpPane = new StackPane(tmpBox);
        tmpPane.setPrefSize(ScaffoldGraphPane.NODE_WIDTH, ScaffoldGraphPane.NODE_HEIGHT);
        tmpPane.setMinSize(ScaffoldGraphPane.NODE_WIDTH, ScaffoldGraphPane.NODE_HEIGHT);
        tmpPane.setMaxSize(ScaffoldGraphPane.NODE_WIDTH, ScaffoldGraphPane.NODE_HEIGHT);
        return tmpPane;
    }
    //
    /**
     * Returns the font of the caption of a section.
     *
     * @return bold font of the caption size
     */
    private static Font getCaptionFont() {
        return Font.font(null, FontWeight.BOLD, ScaffoldGraphPane.CAPTION_FONT_SIZE);
    }
    //
    /**
     * Returns the width of the caption line of a section with the given text: the triangle, the gap and the text in the
     * font of the caption.
     *
     * @param aCaption text of the caption
     * @return width of the caption line
     */
    private static double getCaptionWidth(String aCaption) {
        Text tmpText = new Text(aCaption);
        tmpText.setFont(ScaffoldGraphPane.getCaptionFont());
        return ScaffoldGraphPane.DISCLOSURE_MARK_SIZE + ScaffoldGraphPane.DISCLOSURE_MARK_GAP + tmpText.getLayoutBounds().getWidth();
    }
    //
    /**
     * Creates the small number of hidden children in the top right corner of a node, inside its border, in the font of
     * the number of molecules below the scaffold, on the fill of the node, so that it stays legible where the drawing
     * reaches the corner; it does not change the size of the node and lets the mouse events through to the node.
     *
     * @param aNumberOfHiddenChildren number of hidden children, at least 1
     * @param aFrequency number of molecules relative to the most frequent shown scaffold, for the fill (see
     *                   {@link #applyNodeStyle(Region, double, boolean, boolean)})
     * @return label to add to the node
     */
    private static Label createHiddenChildrenLabel(int aNumberOfHiddenChildren, double aFrequency) {
        Label tmpLabel = new Label(String.format(Locale.getDefault(), Message.get("ScaffoldGraphView.hiddenChildren.label"), aNumberOfHiddenChildren));
        tmpLabel.setFont(Font.font(ScaffoldGraphPane.LABEL_FONT_SIZE));
        tmpLabel.setPadding(new Insets(0.0, 1.0, 0.0, 2.0));
        tmpLabel.setBackground(new Background(new BackgroundFill(ScaffoldGraphPane.getFill(aFrequency), new CornerRadii(ScaffoldGraphPane.CORNER_RADIUS),
                Insets.EMPTY)));
        tmpLabel.setMouseTransparent(true);
        StackPane.setAlignment(tmpLabel, Pos.TOP_RIGHT);
        StackPane.setMargin(tmpLabel, new Insets(ScaffoldGraphPane.HIDDEN_CHILDREN_MARGIN, ScaffoldGraphPane.HIDDEN_CHILDREN_MARGIN, 0.0, 0.0));
        return tmpLabel;
    }
    //
    /**
     * Returns the fill of a node: a mixture of white and {@link #FREQUENT_FILL_COLOR} by its frequency.
     *
     * @param aFrequency number of molecules relative to the most frequent shown scaffold, in [0, 1]
     * @return fill colour
     */
    private static Color getFill(double aFrequency) {
        return Color.WHITE.interpolate(ScaffoldGraphPane.FREQUENT_FILL_COLOR, aFrequency);
    }
    //
    /**
     * Sets border and fill of a node: the more frequent, the thicker the border and the stronger the light fill; the
     * selected node has a blue border, the scaffold whose tree or network is shown an orange one unless it is selected.
     *
     * @param aRegion drawn node
     * @param aFrequency number of molecules relative to the most frequent shown scaffold, in [0, 1]
     * @param anIsSelected true if the node is selected
     * @param anIsFocused true if the node is the scaffold whose tree or network is shown
     */
    private static void applyNodeStyle(Region aRegion, double aFrequency, boolean anIsSelected, boolean anIsFocused) {
        CornerRadii tmpRadii = new CornerRadii(ScaffoldGraphPane.CORNER_RADIUS);
        Color tmpFill = ScaffoldGraphPane.getFill(aFrequency);
        double tmpWidth;
        Color tmpColor;
        if (anIsSelected) {
            tmpWidth = ScaffoldGraphPane.SELECTED_BORDER;
            tmpColor = ScaffoldGraphPane.SELECTED_COLOR;
        } else if (anIsFocused) {
            tmpWidth = ScaffoldGraphPane.SELECTED_BORDER;
            tmpColor = ScaffoldGraphPane.FOCUS_COLOR;
        } else {
            tmpWidth = ScaffoldGraphPane.THINNEST_BORDER + (ScaffoldGraphPane.THICKEST_BORDER - ScaffoldGraphPane.THINNEST_BORDER) * aFrequency;
            tmpColor = ScaffoldGraphPane.BORDER_COLOR;
        }
        aRegion.setBackground(new Background(new BackgroundFill(tmpFill, tmpRadii, Insets.EMPTY)));
        aRegion.setBorder(new Border(new BorderStroke(tmpColor, BorderStrokeStyle.SOLID, tmpRadii, new BorderWidths(tmpWidth))));
    }
    //
    /**
     * Returns the entries of a context menu: the given structure entries, a separator if there are any, and the given
     * entries of the graph.
     *
     * @param aStructureMenuItems structure entries, e.g. those of {@link GuiUtil}; empty for none
     * @param aGraphMenuItems entries of the graph
     * @return new list of the entries
     */
    private static List<MenuItem> combineMenuItems(List<MenuItem> aStructureMenuItems, List<MenuItem> aGraphMenuItems) {
        List<MenuItem> tmpMenuItems = new ArrayList<>(aStructureMenuItems.size() + 1 + aGraphMenuItems.size());
        tmpMenuItems.addAll(aStructureMenuItems);
        if (!aStructureMenuItems.isEmpty()) {
            tmpMenuItems.add(new SeparatorMenuItem());
        }
        tmpMenuItems.addAll(aGraphMenuItems);
        return tmpMenuItems;
    }
    //
    /**
     * Returns a menu item with the text and tooltip of the given message key prefix ("[prefix].text" and
     * "[prefix].tooltip"), see {@link #setMenuItemTooltip(MenuItem, String)}.
     *
     * @param aMessageKeyPrefix prefix of the message keys
     * @return new menu item
     */
    private static MenuItem createMenuItem(String aMessageKeyPrefix) {
        MenuItem tmpMenuItem = new MenuItem(Message.get(aMessageKeyPrefix + ".text"));
        ScaffoldGraphPane.setMenuItemTooltip(tmpMenuItem, Message.get(aMessageKeyPrefix + ".tooltip"));
        return tmpMenuItem;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Gives a menu item a tooltip: a menu item is no node, so the tooltip is installed on its node whenever its menu is
     * shown, since the node exists only then. The menu item may be removed from its menu and added again, e.g. when the
     * entries of a context menu are set anew for every request; its menu then gets the one handler of the tooltip only
     * once.
     *
     * @param aMenuItem menu item
     * @param aTooltipText text of the tooltip
     */
    public static void setMenuItemTooltip(MenuItem aMenuItem, String aTooltipText) {
        Tooltip tmpTooltip = GuiUtil.createTooltip(aTooltipText);
        aMenuItem.getProperties().put(ScaffoldGraphPane.MENU_ITEM_TOOLTIP_KEY, tmpTooltip);
        EventHandler<WindowEvent> tmpInstallHandler = anEvent -> {
            Node tmpNode = aMenuItem.getStyleableNode();
            if (tmpNode != null) {
                Tooltip.install(tmpNode, tmpTooltip);
            }
        };
        aMenuItem.parentPopupProperty().addListener((anObservable, anOldPopup, aNewPopup) -> {
            if (anOldPopup != null) {
                anOldPopup.removeEventHandler(WindowEvent.WINDOW_SHOWN, tmpInstallHandler);
            }
            if (aNewPopup != null) {
                aNewPopup.addEventHandler(WindowEvent.WINDOW_SHOWN, tmpInstallHandler);
            }
        });
    }
    //</editor-fold>
}
