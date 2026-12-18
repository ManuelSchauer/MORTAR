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

package de.unijena.cheminf.mortar.model.scaffoldgraph;

import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.util.IDisplayEnum;

import org.openscience.cdk.tools.scaffold.ScaffoldGenerator;

import java.util.BitSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.stream.IntStream;

/**
 * State of the display of the scaffold graph window that does not depend on JavaFX, so that it can be tested: the
 * minimum number of molecules per shown scaffold chosen by the user for a selection, graph type and scaffold mode (see
 * {@link GraphKey}), the scaffold whose tree or network is shown (the "focus") with its own minimum, the selection of
 * the shown part of a whole graph, and the shown graph with its minimum. A selection without chosen minimum gets a
 * default minimum, so that its first picture shows about {@link #DEFAULT_NUMBER_OF_SCAFFOLDS} scaffolds of the tree or
 * {@link #DEFAULT_NUMBER_OF_NETWORK_SCAFFOLDS} of the network; at most the node limit of the state is shown,
 * {@link #NODE_LIMIT} unless it is set otherwise (see {@link #setNodeLimit(int)}). The graph of one scaffold, i.e. the
 * tree of one scaffold in a tree (see {@link ScaffoldTree#selectTreeOf(int)}) or the network of one scaffold in a
 * network (see {@link ScaffoldNetwork#selectLineage(int)}), starts with the minimum 1; leaving it restores the minimum
 * of the whole graph.
 * <p>
 * The window builds a graph only when the user asks for it ("Build"): the graph type, the scaffold mode, the minimum
 * field and the selection are choices, and the shown graph stays until the graph of other choices is shown. The state
 * tells which minimum the field shows for the choices (see {@link #getFieldMinimum(GraphKey)}), with
 * {@link #AUTOMATIC_MINIMUM} for the default minimum, which is known only after the graph is built; whether the choices
 * differ from the shown graph (see {@link #isPending(GraphKey, int)}) and so whether Build is enabled (see
 * {@link #isBuildEnabled(GraphKey, int, boolean)}); and which minimum a Build uses (see
 * {@link #requestMinimum(GraphKey, int, int)} and {@link #showGraph(GraphKey, ScaffoldTree, ScaffoldNetwork)}). The
 * requested minimum is in effect at once, also for copies handed to a calculation; the state remembers the minimum it
 * replaced until the graph is shown, so that a cancelled or failed calculation of the request can set it back (see
 * {@link #restoreRequestedMinimum(GraphKey)}) and the state agrees with the graph that is still shown. The graph of
 * one scaffold belongs to the shown graph: the graph of other choices is shown without it (see
 * {@link #copyFor(GraphKey)}). The state also remembers the node limit with which the shown graph is drawn, so that a
 * graph that is still shown after a cancelled or failed calculation can be drawn again with a limit changed meanwhile
 * (see {@link #isRedrawAfterCancellationNeeded(GraphKey, int)}).
 * <p>
 * If the node limit leaves out scaffolds that reach the minimum of the shown graph, the drawn scaffolds have more
 * molecules than this minimum: the state keeps the minimum with which the graph is reduced, the one requested by the
 * user or the default, and the effective minimum, the smallest number of molecules of the drawn scaffolds (see
 * {@link #getEffectiveMinimum(ScaffoldTree, ScaffoldNetwork, int)}), which the minimum field shows. Reducing the graph
 * with the effective minimum would draw the same scaffolds, since a scaffold never has more molecules than a smaller
 * one it contains; the graph is nevertheless always reduced with the requested minimum, so that a changed node limit or
 * leaving the graph of one scaffold starts from the choice of the user again. Instances are not thread-safe; they are
 * used on the JavaFX application thread.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ScaffoldGraphState {
    //<editor-fold desc="public enum GraphType" defaultstate="collapsed">
    /**
     * Kind of the shown scaffold graph.
     */
    public enum GraphType implements IDisplayEnum {
        /**
         * The merged scaffold tree: every scaffold has the one parent chosen by the rules of Schuffenhauer et al.
         */
        TREE,
        /**
         * The merged scaffold network: every scaffold has all parents that arise by removing one terminal ring.
         */
        NETWORK;
        //
        @Override
        public String getDisplayName() {
            return Message.get("ScaffoldGraphView.graphType." + this.name());
        }
        //
        @Override
        public String getTooltipText() {
            return Message.get("ScaffoldGraphView.graphType." + this.name() + ".tooltip");
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public record GraphKey" defaultstate="collapsed">
    /**
     * Key of a built graph and of the minimum chosen for it: the graph type, the scaffold mode with which the scaffolds
     * are generated, the selected molecules and the limit of the number of rings of a molecule, beyond which a molecule
     * is left out of the graph (see {@link ScaffoldGraphCalculator#getLeftOutIndices(List, int)}), so that a graph built
     * with one limit is never shown for another. The minimum chosen for a key does not depend on the limit. The bit set
     * is copied when the key is created and when it is returned.
     *
     * @param type graph type
     * @param scaffoldMode scaffold mode of the scaffold generator
     * @param rowIndices indices of the selected molecules in the molecule list of the window
     * @param moleculeRingLimit largest number of rings of a molecule that is not left out
     */
    public record GraphKey(GraphType type, ScaffoldGenerator.ScaffoldModeOption scaffoldMode, BitSet rowIndices, int moleculeRingLimit) {
        /**
         * Constructor, copies the bit set.
         *
         * @param type graph type
         * @param scaffoldMode scaffold mode of the scaffold generator
         * @param rowIndices indices of the selected molecules
         * @param moleculeRingLimit largest number of rings of a molecule that is not left out
         * @throws NullPointerException if a parameter is null
         */
        public GraphKey {
            Objects.requireNonNull(type, "type is null");
            Objects.requireNonNull(scaffoldMode, "scaffoldMode is null");
            rowIndices = (BitSet) Objects.requireNonNull(rowIndices, "rowIndices is null").clone();
        }
        //
        /**
         * Constructor with the default limit of the number of rings of a molecule {@link #MOLECULE_RING_LIMIT}, copies the
         * bit set.
         *
         * @param type graph type
         * @param scaffoldMode scaffold mode of the scaffold generator
         * @param rowIndices indices of the selected molecules
         * @throws NullPointerException if a parameter is null
         */
        public GraphKey(GraphType type, ScaffoldGenerator.ScaffoldModeOption scaffoldMode, BitSet rowIndices) {
            this(type, scaffoldMode, rowIndices, ScaffoldGraphState.MOLECULE_RING_LIMIT);
        }
        //
        /**
         * Constructor with the default scaffold mode {@link #DEFAULT_SCAFFOLD_MODE} and the default limit of the number of
         * rings of a molecule {@link #MOLECULE_RING_LIMIT}, copies the bit set.
         *
         * @param type graph type
         * @param rowIndices indices of the selected molecules
         * @throws NullPointerException if a parameter is null
         */
        public GraphKey(GraphType type, BitSet rowIndices) {
            this(type, ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE, rowIndices);
        }
        //
        /**
         * Returns the indices of the selected molecules.
         *
         * @return new bit set of the indices
         */
        @Override
        public BitSet rowIndices() {
            return (BitSet) this.rowIndices.clone();
        }
        //
        /**
         * Returns the indices of the selected molecules as array.
         *
         * @return new array of the indices in ascending order
         */
        public int[] toRowIndexArray() {
            return this.rowIndices.stream().toArray();
        }
        //
        /**
         * Returns the key under which the minimum chosen for this key is kept: the same key with the default limit of the
         * number of rings of a molecule, so that the chosen minimum does not depend on the limit.
         *
         * @return key of the chosen minimum
         */
        private GraphKey toMinimumKey() {
            return this.moleculeRingLimit == ScaffoldGraphState.MOLECULE_RING_LIMIT ? this
                    : new GraphKey(this.type, this.scaffoldMode, this.rowIndices, ScaffoldGraphState.MOLECULE_RING_LIMIT);
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Number of scaffolds the first picture of a tree should at most show; it determines the default minimum number of
     * molecules per shown scaffold (see {@link ScaffoldTree#getDefaultMinimum(int)}), so that the fitted tree stays
     * readable in a window of 1024 x 768 pixels.
     */
    public static final int DEFAULT_NUMBER_OF_SCAFFOLDS = 25;
    /**
     * Number of scaffolds the first picture of a network should at most show (see
     * {@link ScaffoldNetwork#getDefaultMinimum(int)}); fewer than for the tree, since the network has more nodes and
     * edges per molecule and its layers are wider, so that the fitted network stays readable in a window of 1024 x 768
     * pixels.
     */
    public static final int DEFAULT_NUMBER_OF_NETWORK_SCAFFOLDS = 20;
    /**
     * Default largest number of shown scaffolds (see {@link #setNodeLimit(int)}); beyond it, the most frequent scaffolds
     * are kept. The graph stays fast to lay out and to move, and the drawings stay recognisable when zoomed in.
     */
    public static final int NODE_LIMIT = 250;
    /**
     * Smallest allowed node limit: not below the number of scaffolds the default minimum aims at (see
     * {@link #DEFAULT_NUMBER_OF_SCAFFOLDS} and {@link #DEFAULT_NUMBER_OF_NETWORK_SCAFFOLDS}), so that the first picture
     * is not cut by the limit.
     */
    public static final int MINIMUM_NODE_LIMIT = 25;
    /**
     * Largest allowed node limit. Measured on the scaffold network of 2252 natural products at the minimum 1 (Apple
     * silicon, window of 1600 x 1000 pixels): 1000 drawn scaffolds take about 0.1 s to lay out, 0.15 to 0.2 s to the
     * first picture and 0.08 s per zoom step, 2000 scaffolds 0.2 s, 0.25 to 0.5 s and 0.14 to 0.3 s, which makes moving
     * and zooming sluggish; every drawing takes about 220 KB in memory, and an image of the whole network of 1000
     * scaffolds is already scaled down to a quarter by {@code ScaffoldGraphPane.MAXIMUM_IMAGE_SIDE}.
     */
    public static final int MAXIMUM_NODE_LIMIT = 1000;
    /**
     * Largest number of rings of the scaffold of a molecule whose scaffold network is enumerated; a molecule with more
     * rings contributes only its scaffold tree chain to the network. The number of parent scaffolds grows exponentially
     * with the number of terminal rings: a scaffold of 11 rings with 10 terminal ones has 2046 scaffolds in its network,
     * enumerated in about 2.4 s, one of 15 rings 32766 in about 110 s; with at most 10 rings, a molecule takes at most
     * about 1 s. Of the 583 molecules of the tutorial data set, 6 have more than 10 rings.
     */
    public static final int NETWORK_RING_LIMIT = 10;
    /**
     * Default largest number of rings of a molecule of the scaffold graph (see {@link GraphKey#moleculeRingLimit()}); a
     * molecule with more rings is left out of the tree, the network and the graph of one scaffold, since its scaffolds
     * take very long to determine: the scaffold tree chain of a molecule with 16 to 20 rings takes about 0.1 s, one with
     * more than 20 rings several seconds, so that a few such molecules can take most of the time of a large data set.
     */
    public static final int MOLECULE_RING_LIMIT = 20;
    /**
     * Smallest allowed limit of the number of rings of a molecule (see {@link #MOLECULE_RING_LIMIT}): the graph keeps at
     * least the molecules with one ring.
     */
    public static final int MINIMUM_MOLECULE_RING_LIMIT = 1;
    /**
     * Largest allowed limit of the number of rings of a molecule (see {@link #MOLECULE_RING_LIMIT}), high enough to switch
     * the limit off in practice.
     */
    public static final int MAXIMUM_MOLECULE_RING_LIMIT = 1000;
    /**
     * Largest number of selections and graph types whose chosen minimum is kept, the most recently used ones.
     */
    public static final int NUMBER_OF_KEPT_MINIMA = 32;
    /**
     * Largest number of tiles of an expanded section below the graph, e.g. of the molecules without ring system,
     * including the note on the molecules without tile (see {@link TileGridLayout}).
     */
    public static final int SECTION_TILE_LIMIT = 50;
    /**
     * Default scaffold mode of the scaffold generator: the scaffold that keeps the atoms bound by a multiple bond to a
     * ring or linker.
     */
    public static final ScaffoldGenerator.ScaffoldModeOption DEFAULT_SCAFFOLD_MODE = ScaffoldGenerator.ScaffoldModeOption.SCAFFOLD;
    /**
     * Value of the minimum field that stands for the default minimum ("auto"): of a whole graph the default of
     * {@link #getDefaultMinimum(ScaffoldTree, ScaffoldNetwork)}, which is known only after the graph is built, of the
     * graph of one scaffold 1. It is below every real minimum, so that the arrow of the field leads from 1 to it.
     */
    public static final int AUTOMATIC_MINIMUM = 0;
    //</editor-fold>
    //
    //<editor-fold desc="private final class variables" defaultstate="collapsed">
    /**
     * Minimum chosen by the user for a selection and graph type, the most recently used ones.
     */
    private final Map<GraphKey, Integer> chosenMinimumMap;
    //</editor-fold>
    //
    //<editor-fold desc="private class variables" defaultstate="collapsed">
    /**
     * Unique SMILES of the scaffold whose tree or network is shown, null if the whole graph is shown.
     */
    private String focusedSmiles;
    /**
     * Minimum number of molecules per shown scaffold of the graph of one scaffold.
     */
    private int focusMinimum;
    /**
     * Largest number of shown scaffolds, see {@link #setNodeLimit(int)}.
     */
    private int nodeLimit;
    /**
     * Graph type, scaffold mode and selection of the shown graph, null if no graph is shown.
     */
    private GraphKey shownKey;
    /**
     * Minimum number of molecules per shown scaffold with which the shown graph is reduced, of the graph of one
     * scaffold if it is shown: the one requested by the user or the default.
     */
    private int shownMinimum;
    /**
     * Smallest number of molecules of the drawn scaffolds of the shown graph if the node limit leaves out scaffolds that
     * reach {@link #shownMinimum}, otherwise {@link #shownMinimum}; 0 if no graph is shown.
     */
    private int shownEffectiveMinimum;
    /**
     * Default minimum of the whole shown graph (see {@link #getDefaultMinimum(ScaffoldTree, ScaffoldNetwork)}).
     */
    private int shownDefaultMinimum;
    /**
     * Unique SMILES of the scaffold whose tree or network the shown graph is, null if the whole graph or no graph is
     * shown; unlike {@link #focusedSmiles}, it does not change while the graph of another focus is calculated.
     */
    private String shownFocusedSmiles;
    /**
     * Node limit with which the shown graph is drawn (see {@link #setNodeLimit(int)}), 0 if no graph is shown.
     */
    private int shownNodeLimit;
    /**
     * Key of the last request of a minimum by Build (see {@link #requestMinimum(GraphKey, int, int)}) whose graph has not
     * been shown yet, null if there is none; the minima it replaced are {@link #chosenMinimumBeforeRequest} and
     * {@link #focusMinimumBeforeRequest}.
     */
    private GraphKey requestedKey;
    /**
     * Minimum chosen for {@link #requestedKey} before its request, null if none was chosen, i.e. the default was used.
     */
    private Integer chosenMinimumBeforeRequest;
    /**
     * Minimum of the graph of one scaffold before the request of {@link #requestedKey}.
     */
    private int focusMinimumBeforeRequest;
    //</editor-fold>
    //
    //<editor-fold desc="constructor" defaultstate="collapsed">
    /**
     * Constructor, creates a state without chosen minimum and without focus.
     */
    public ScaffoldGraphState() {
        this.chosenMinimumMap = new LinkedHashMap<>(16, 0.75f, true) {
            @Override
            protected boolean removeEldestEntry(Map.Entry<GraphKey, Integer> anEldest) {
                return this.size() > ScaffoldGraphState.NUMBER_OF_KEPT_MINIMA;
            }
        };
        this.focusMinimum = 1;
        this.nodeLimit = ScaffoldGraphState.NODE_LIMIT;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns a copy of this state, e.g. for a calculation in a background thread.
     *
     * @return new state with the same chosen minima, focus, node limit, shown graph and remembered request
     */
    public ScaffoldGraphState copy() {
        ScaffoldGraphState tmpCopy = new ScaffoldGraphState();
        tmpCopy.chosenMinimumMap.putAll(this.chosenMinimumMap);
        tmpCopy.focusedSmiles = this.focusedSmiles;
        tmpCopy.focusMinimum = this.focusMinimum;
        tmpCopy.nodeLimit = this.nodeLimit;
        tmpCopy.shownKey = this.shownKey;
        tmpCopy.shownMinimum = this.shownMinimum;
        tmpCopy.shownEffectiveMinimum = this.shownEffectiveMinimum;
        tmpCopy.shownDefaultMinimum = this.shownDefaultMinimum;
        tmpCopy.shownFocusedSmiles = this.shownFocusedSmiles;
        tmpCopy.shownNodeLimit = this.shownNodeLimit;
        tmpCopy.requestedKey = this.requestedKey;
        tmpCopy.chosenMinimumBeforeRequest = this.chosenMinimumBeforeRequest;
        tmpCopy.focusMinimumBeforeRequest = this.focusMinimumBeforeRequest;
        return tmpCopy;
    }
    //
    /**
     * Returns a copy of this state with which the graph of the given key is shown, e.g. for a calculation in a background
     * thread: the graph of one scaffold belongs to the shown graph, so that the copy keeps it only for the key of the
     * shown graph.
     *
     * @param aKey graph type, scaffold mode and selection of the graph to show
     * @return new state, without focus unless the key is the one of the shown graph
     * @throws NullPointerException if the key is null
     */
    public ScaffoldGraphState copyFor(GraphKey aKey) throws NullPointerException {
        Objects.requireNonNull(aKey, "aKey is null");
        ScaffoldGraphState tmpCopy = this.copy();
        if (!aKey.equals(this.shownKey)) {
            tmpCopy.clearFocus();
        }
        return tmpCopy;
    }
    //
    /**
     * Discards the chosen minima, the focus and the shown graph, e.g. when the window is closed; the node limit is kept.
     */
    public void clear() {
        this.chosenMinimumMap.clear();
        this.focusedSmiles = null;
        this.focusMinimum = 1;
        this.clearShown();
    }
    //
    /**
     * Makes the graph of the given key the shown graph and returns the minimum with which it is reduced: the graph of
     * one scaffold is left if the graph of another key was shown before or its scaffold is missing; then the minimum of
     * the graph of one scaffold, the one chosen for the key, or the default of the whole graph (see
     * {@link #getMinimum(GraphKey, ScaffoldTree, ScaffoldNetwork)}). The effective minimum of the drawn scaffolds is
     * determined as well (see {@link #getShownEffectiveMinimum()}), and the current node limit is remembered as the one
     * the graph is drawn with (see {@link #isShownNodeLimitOutdated()}). The minimum replaced by the last request is
     * forgotten, since a graph is shown with the requested one (see {@link #restoreRequestedMinimum(GraphKey)}).
     *
     * @param aKey graph type, scaffold mode and selection
     * @param aWholeTree whole tree of the key, null for a network
     * @param aWholeNetwork whole network of the key, null for a tree
     * @return minimum number of molecules per shown scaffold, at least 1
     * @throws NullPointerException if the key or both graphs are null
     */
    public int showGraph(GraphKey aKey, ScaffoldTree aWholeTree, ScaffoldNetwork aWholeNetwork) throws NullPointerException {
        Objects.requireNonNull(aKey, "aKey is null");
        if (!aKey.equals(this.shownKey)) {
            this.clearFocus();
        }
        this.clearFocusIfMissing(aWholeTree, aWholeNetwork);
        int tmpDefaultMinimum = ScaffoldGraphState.getDefaultMinimum(aWholeTree, aWholeNetwork);
        this.shownMinimum = this.getMinimum(aKey, aWholeTree, aWholeNetwork);
        this.shownDefaultMinimum = tmpDefaultMinimum;
        this.shownKey = aKey;
        this.shownFocusedSmiles = this.focusedSmiles;
        this.shownNodeLimit = this.nodeLimit;
        this.shownEffectiveMinimum = ScaffoldGraphState.getEffectiveMinimum(aWholeTree == null ? null : this.selectShownTree(aWholeTree, this.shownMinimum),
                aWholeNetwork == null ? null : this.selectShownNetwork(aWholeNetwork, this.shownMinimum), this.shownMinimum);
        this.requestedKey = null;
        return this.shownMinimum;
    }
    //
    /**
     * Forgets the shown graph with its graph of one scaffold and the node limit it is drawn with, e.g. when the window
     * shows a message instead of a graph, and the minimum replaced by the last request (see {@link #restoreRequestedMinimum(GraphKey)}), since there is no
     * shown graph left to agree with.
     */
    public void clearShown() {
        this.shownKey = null;
        this.shownMinimum = 0;
        this.shownEffectiveMinimum = 0;
        this.shownDefaultMinimum = 0;
        this.shownFocusedSmiles = null;
        this.shownNodeLimit = 0;
        this.focusedSmiles = null;
        this.requestedKey = null;
    }
    //
    /**
     * Returns the graph type, scaffold mode and selection of the shown graph.
     *
     * @return key of the shown graph, null if no graph is shown
     */
    public GraphKey getShownKey() {
        return this.shownKey;
    }
    //
    /**
     * Returns the minimum with which the shown graph is reduced, the one requested by the user or the default.
     *
     * @return minimum number of molecules per shown scaffold, 0 if no graph is shown
     */
    public int getShownMinimum() {
        return this.shownMinimum;
    }
    //
    /**
     * Returns the effective minimum of the shown graph: the smallest number of molecules of the drawn scaffolds if the
     * node limit leaves out scaffolds that reach the minimum with which it is reduced (see {@link #getShownMinimum()}),
     * otherwise that minimum.
     *
     * @return effective minimum number of molecules per drawn scaffold, 0 if no graph is shown
     */
    public int getShownEffectiveMinimum() {
        return this.shownEffectiveMinimum;
    }
    //
    /**
     * Returns whether the shown graph is drawn with another node limit than the current one (see
     * {@link #setNodeLimit(int)}), e.g. since the limit was changed while the graph of other choices was calculated.
     *
     * @return true if a graph is shown and the node limit has changed since it was shown
     */
    public boolean isShownNodeLimitOutdated() {
        return this.shownKey != null && this.shownNodeLimit != this.nodeLimit;
    }
    //
    /**
     * Returns whether the shown graph is to be drawn again with the current node limit after the calculation of the given
     * key, started with the given node limit, was cancelled or failed: if the shown graph is drawn with another node limit
     * (see {@link #isShownNodeLimitOutdated()}), unless the calculation was one of the key of the shown graph with the
     * current node limit, e.g. one that drew the shown graph again with this limit, since drawing it again would only
     * repeat what was cancelled or failed.
     *
     * @param aKey graph type, scaffold mode, selection and limit of the number of rings of the cancelled or failed
     *             calculation, may be null
     * @param aNodeLimit node limit with which that calculation was started
     * @return true if the shown graph is to be drawn again with the current node limit
     */
    public boolean isRedrawAfterCancellationNeeded(GraphKey aKey, int aNodeLimit) {
        if (!this.isShownNodeLimitOutdated()) {
            return false;
        }
        return !this.shownKey.equals(aKey) || aNodeLimit != this.nodeLimit;
    }
    //
    /**
     * Restores the graph of one scaffold of the shown graph after a calculation for it was cancelled, so that the state
     * agrees with what is still shown: the tree or network of the scaffold with which the graph was last shown (see
     * {@link #showGraph(GraphKey, ScaffoldTree, ScaffoldNetwork)}) with the minimum of the shown graph, or the whole
     * graph. It does not matter whether the scaffold itself is drawn, e.g. it is not if it has fewer molecules than the
     * minimum. The minimum chosen for the whole graph is set back by {@link #restoreRequestedMinimum(GraphKey)}.
     */
    public void restoreFocus() {
        if (this.shownFocusedSmiles == null || this.shownKey == null) {
            this.focusedSmiles = null;
            return;
        }
        this.focusedSmiles = this.shownFocusedSmiles;
        this.focusMinimum = Math.max(1, this.shownMinimum);
    }
    //
    /**
     * Sets the minima changed by the last request (see {@link #requestMinimum(GraphKey, int, int)}) back to what they
     * were before it, after the calculation of the graph of the given key was cancelled or failed, so that the state
     * agrees with the graph that is still shown: the minimum chosen for the key, i.e. the previous number or none for the
     * default, and the minimum of the graph of one scaffold. Does nothing if the graph of the last request has been
     * shown since (see {@link #showGraph(GraphKey, ScaffoldTree, ScaffoldNetwork)}), if there is no such request, or if
     * it was for another key, e.g. after a cancelled calculation that was not started by Build, so that a minimum of an
     * earlier request is never set back. The remembered minima are forgotten afterwards.
     *
     * @param aKey graph type, scaffold mode, selection and limit of the number of rings of the cancelled calculation,
     *             may be null
     * @return true if the minima were set back
     */
    public boolean restoreRequestedMinimum(GraphKey aKey) {
        if (this.requestedKey == null || !this.requestedKey.equals(aKey)) {
            return false;
        }
        GraphKey tmpMinimumKey = this.requestedKey.toMinimumKey();
        if (this.chosenMinimumBeforeRequest == null) {
            this.chosenMinimumMap.remove(tmpMinimumKey);
        } else {
            this.chosenMinimumMap.put(tmpMinimumKey, this.chosenMinimumBeforeRequest);
        }
        this.focusMinimum = this.focusMinimumBeforeRequest;
        this.requestedKey = null;
        return true;
    }
    //
    /**
     * Returns the minimum that the minimum field shows for the given choices: the effective minimum of the shown graph
     * (see {@link #getShownEffectiveMinimum()}) if the choices are those of the shown graph, otherwise the one chosen
     * for the key, with which Build would show their graph, otherwise {@link #AUTOMATIC_MINIMUM}.
     *
     * @param aKey graph type, scaffold mode and selection of the choices, null if no molecule is selected
     * @return minimum, {@link #AUTOMATIC_MINIMUM} for the default
     */
    public int getFieldMinimum(GraphKey aKey) {
        if (aKey == null) {
            return ScaffoldGraphState.AUTOMATIC_MINIMUM;
        }
        if (aKey.equals(this.shownKey)) {
            return this.shownEffectiveMinimum;
        }
        Integer tmpChosen = this.chosenMinimumMap.get(aKey.toMinimumKey());
        return tmpChosen != null ? tmpChosen : ScaffoldGraphState.AUTOMATIC_MINIMUM;
    }
    //
    /**
     * Returns whether the given choices differ from the shown graph, so that Build would show another graph: no graph is
     * shown, no molecule is selected, the graph type, scaffold mode, selection or limit of the number of rings of a
     * molecule differ, or the minimum of the field gives another minimum than the one with which the shown graph is
     * reduced; {@link #AUTOMATIC_MINIMUM} gives the default of the shown whole graph, or 1 for the graph of one
     * scaffold, a number is clamped to 1 to the number of selected molecules. The effective minimum of the shown graph
     * (see {@link #getShownEffectiveMinimum()}), which the field shows, is not a change either.
     *
     * @param aKey graph type, scaffold mode and selection of the choices, null if no molecule is selected
     * @param aFieldMinimum minimum of the field, {@link #AUTOMATIC_MINIMUM} or below for the default
     * @return true if the choices differ from the shown graph
     */
    public boolean isPending(GraphKey aKey, int aFieldMinimum) {
        if (aKey == null || !aKey.equals(this.shownKey)) {
            return true;
        }
        if (aFieldMinimum <= ScaffoldGraphState.AUTOMATIC_MINIMUM) {
            return (this.focusedSmiles != null ? 1 : this.shownDefaultMinimum) != this.shownMinimum;
        }
        int tmpMinimum = ScaffoldGraphState.clampMinimum(aFieldMinimum, aKey.rowIndices().cardinality());
        return tmpMinimum != this.shownMinimum && tmpMinimum != this.shownEffectiveMinimum;
    }
    //
    /**
     * Returns whether Build is enabled: molecules are selected, no calculation is running, and the choices differ from
     * the shown graph or no graph is shown (see {@link #isPending(GraphKey, int)}).
     *
     * @param aKey graph type, scaffold mode and selection of the choices, null if no molecule is selected
     * @param aFieldMinimum minimum of the field, {@link #AUTOMATIC_MINIMUM} or below for the default
     * @param anIsCalculationRunning true while a calculation runs
     * @return true if Build is enabled
     */
    public boolean isBuildEnabled(GraphKey aKey, int aFieldMinimum, boolean anIsCalculationRunning) {
        return !anIsCalculationRunning && aKey != null && this.isPending(aKey, aFieldMinimum);
    }
    //
    /**
     * Stores the minimum of the field with which Build shows the graph of the given key: for the shown graph of one
     * scaffold its minimum, 1 for {@link #AUTOMATIC_MINIMUM}; otherwise the minimum chosen for the key, forgotten for
     * {@link #AUTOMATIC_MINIMUM}, so that the default of the graph is used. A number is clamped to 1 to the given
     * maximum. The minimum is in effect at once, also for copies of the state, and is used when the graph is shown (see
     * {@link #showGraph(GraphKey, ScaffoldTree, ScaffoldNetwork)}); until then, the minima it replaces are remembered, so
     * that a cancelled or failed calculation can set them back (see {@link #restoreRequestedMinimum(GraphKey)}). A new
     * request replaces the remembered one.
     *
     * @param aKey graph type, scaffold mode and selection to build
     * @param aFieldMinimum minimum of the field, {@link #AUTOMATIC_MINIMUM} or below for the default
     * @param aMaximum largest minimum, e.g. the number of selected molecules
     * @return stored minimum, {@link #AUTOMATIC_MINIMUM} for the default of a whole graph
     * @throws NullPointerException if the key is null
     */
    public int requestMinimum(GraphKey aKey, int aFieldMinimum, int aMaximum) throws NullPointerException {
        Objects.requireNonNull(aKey, "aKey is null");
        this.requestedKey = aKey;
        this.chosenMinimumBeforeRequest = this.chosenMinimumMap.get(aKey.toMinimumKey());
        this.focusMinimumBeforeRequest = this.focusMinimum;
        boolean tmpIsFocusOfKey = this.focusedSmiles != null && aKey.equals(this.shownKey);
        if (aFieldMinimum <= ScaffoldGraphState.AUTOMATIC_MINIMUM) {
            if (tmpIsFocusOfKey) {
                this.focusMinimum = 1;
                return 1;
            }
            this.chosenMinimumMap.remove(aKey.toMinimumKey());
            return ScaffoldGraphState.AUTOMATIC_MINIMUM;
        }
        if (this.focusedSmiles != null && !tmpIsFocusOfKey) {
            //the focus of the shown graph does not apply to the graph of another key
            int tmpMinimum = ScaffoldGraphState.clampMinimum(aFieldMinimum, aMaximum);
            this.chosenMinimumMap.put(aKey.toMinimumKey(), tmpMinimum);
            return tmpMinimum;
        }
        return this.chooseMinimum(aKey, aFieldMinimum, aMaximum);
    }
    //
    /**
     * Stores the minimum chosen by the user: of the shown graph of one scaffold if there is one, otherwise of the given
     * selection and graph type. The value is clamped to 1 to the given maximum. The graph of one scaffold belongs to
     * the shown graph; a minimum for the graph of another key is stored by {@link #requestMinimum(GraphKey, int, int)}.
     *
     * @param aKey graph type and selection
     * @param aValue chosen minimum, e.g. typed by the user
     * @param aMaximum largest minimum, e.g. the number of selected molecules
     * @return stored minimum
     * @throws NullPointerException if the key is null
     */
    public int chooseMinimum(GraphKey aKey, int aValue, int aMaximum) throws NullPointerException {
        Objects.requireNonNull(aKey, "aKey is null");
        int tmpMinimum = ScaffoldGraphState.clampMinimum(aValue, aMaximum);
        if (this.focusedSmiles != null) {
            this.focusMinimum = tmpMinimum;
        } else {
            this.chosenMinimumMap.put(aKey.toMinimumKey(), tmpMinimum);
        }
        return tmpMinimum;
    }
    //
    /**
     * Returns the minimum number of molecules per shown scaffold: of the shown graph of one scaffold, i.e. the tree or
     * network of the focused scaffold, otherwise the one chosen by the user for the selection and graph type, otherwise
     * the default of its whole graph (see {@link #getDefaultMinimum(ScaffoldTree, ScaffoldNetwork)}).
     *
     * @param aKey graph type and selection
     * @param aWholeTree whole tree of the selection, null for a network
     * @param aWholeNetwork whole network of the selection, null for a tree
     * @return minimum number of molecules, at least 1
     * @throws NullPointerException if the key or both graphs are null
     */
    public int getMinimum(GraphKey aKey, ScaffoldTree aWholeTree, ScaffoldNetwork aWholeNetwork) throws NullPointerException {
        Objects.requireNonNull(aKey, "aKey is null");
        if (this.focusedSmiles != null) {
            return this.focusMinimum;
        }
        Integer tmpChosen = this.chosenMinimumMap.get(aKey.toMinimumKey());
        return tmpChosen != null ? tmpChosen : ScaffoldGraphState.getDefaultMinimum(aWholeTree, aWholeNetwork);
    }
    //
    /**
     * Shows the graph of the given scaffold, its tree in a tree and its network in a network, starting with the minimum
     * 1.
     *
     * @param aSmiles unique SMILES of the scaffold
     * @throws NullPointerException if the SMILES is null
     */
    public void focus(String aSmiles) throws NullPointerException {
        this.focusedSmiles = Objects.requireNonNull(aSmiles, "aSmiles is null");
        this.focusMinimum = 1;
    }
    //
    /**
     * Shows the whole graph again, with the minimum it had before.
     *
     * @return true if the graph of one scaffold was shown
     */
    public boolean clearFocus() {
        boolean tmpWasFocused = this.focusedSmiles != null;
        this.focusedSmiles = null;
        return tmpWasFocused;
    }
    //
    /**
     * Shows the whole graph again if the scaffold whose tree or network is shown is not part of the given whole graph,
     * e.g. after the selection has changed.
     *
     * @param aWholeTree whole tree of the current selection, null for a network
     * @param aWholeNetwork whole network of the current selection, null for a tree
     */
    public void clearFocusIfMissing(ScaffoldTree aWholeTree, ScaffoldNetwork aWholeNetwork) {
        if (this.focusedSmiles == null) {
            return;
        }
        if ((aWholeTree != null && aWholeTree.indexOf(this.focusedSmiles) < 0) || (aWholeNetwork != null && aWholeNetwork.indexOf(this.focusedSmiles) < 0)) {
            this.focusedSmiles = null;
        }
    }
    //
    /**
     * Returns whether a scaffold is focused that is part of the given whole graph, so that its tree or network is shown
     * instead of the whole graph.
     *
     * @param aWholeTree whole tree of the selection, null for a network
     * @param aWholeNetwork whole network of the selection, null for a tree
     * @return true if the graph of the focused scaffold is shown
     */
    public boolean isFocusedIn(ScaffoldTree aWholeTree, ScaffoldNetwork aWholeNetwork) {
        if (this.focusedSmiles == null) {
            return false;
        }
        return aWholeTree != null ? aWholeTree.indexOf(this.focusedSmiles) >= 0 : aWholeNetwork != null && aWholeNetwork.indexOf(this.focusedSmiles) >= 0;
    }
    //
    /**
     * Sets the largest number of shown scaffolds of the tree, the network and the graph of one scaffold, e.g. from the
     * preferences; beyond it, the most frequent scaffolds are kept.
     *
     * @param aNodeLimit node limit, from {@link #MINIMUM_NODE_LIMIT} to {@link #MAXIMUM_NODE_LIMIT}
     * @throws IllegalArgumentException if the limit is outside these bounds
     */
    public void setNodeLimit(int aNodeLimit) throws IllegalArgumentException {
        if (!ScaffoldGraphState.isLegalNodeLimit(aNodeLimit)) {
            throw new IllegalArgumentException("The node limit must be from " + ScaffoldGraphState.MINIMUM_NODE_LIMIT + " to "
                    + ScaffoldGraphState.MAXIMUM_NODE_LIMIT + ".");
        }
        this.nodeLimit = aNodeLimit;
    }
    //
    /**
     * Returns the largest number of shown scaffolds.
     *
     * @return node limit, {@link #NODE_LIMIT} unless it was set otherwise
     */
    public int getNodeLimit() {
        return this.nodeLimit;
    }
    //
    /**
     * Returns the unique SMILES of the scaffold whose tree or network is shown.
     *
     * @return unique SMILES, null if the whole graph is shown
     */
    public String getFocusedSmiles() {
        return this.focusedSmiles;
    }
    //
    /**
     * Returns the network to show of the given whole network: the network of the focused scaffold if it is part of the
     * whole network, otherwise the whole network, reduced to the scaffolds with at least the given number of molecules and
     * to the node limit (see {@link #setNodeLimit(int)}); the focused scaffold is kept within the limit (see
     * {@link ScaffoldNetwork#selectFrequent(int, int, int)}).
     *
     * @param aWholeNetwork whole network of the selection
     * @param aMinimum minimum number of molecules per shown scaffold, at least 1
     * @return network to show
     * @throws NullPointerException if the network is null
     */
    public ScaffoldNetwork selectShownNetwork(ScaffoldNetwork aWholeNetwork, int aMinimum) throws NullPointerException {
        Objects.requireNonNull(aWholeNetwork, "aWholeNetwork is null");
        ScaffoldNetwork tmpLineage = this.selectLineage(aWholeNetwork);
        if (tmpLineage == null) {
            return aWholeNetwork.selectFrequent(aMinimum, this.nodeLimit);
        }
        return tmpLineage.selectFrequent(aMinimum, this.nodeLimit, tmpLineage.indexOf(this.focusedSmiles));
    }
    //
    /**
     * Returns the network of the focused scaffold of the given whole network.
     *
     * @param aWholeNetwork whole network of the selection
     * @return lineage of the focused scaffold, null if no scaffold is focused or the focused one is not part of the network
     */
    public ScaffoldNetwork selectLineage(ScaffoldNetwork aWholeNetwork) {
        int tmpFocusIndex = aWholeNetwork == null || this.focusedSmiles == null ? -1 : aWholeNetwork.indexOf(this.focusedSmiles);
        return tmpFocusIndex < 0 ? null : aWholeNetwork.selectLineage(tmpFocusIndex);
    }
    //
    /**
     * Returns the unique SMILES of the scaffolds of a whole graph that are shown with the given minimum (see
     * {@link #selectShownTree(ScaffoldTree, int)} and {@link #selectShownNetwork(ScaffoldNetwork, int)}).
     *
     * @param aWholeTree whole tree, null for a network
     * @param aWholeNetwork whole network, null for a tree
     * @param aMinimum minimum number of molecules per shown scaffold, at least 1
     * @return unique SMILES of the shown scaffolds in the order of the nodes
     */
    public List<String> getShownSmiles(ScaffoldTree aWholeTree, ScaffoldNetwork aWholeNetwork, int aMinimum) {
        if (aWholeTree != null) {
            return this.selectShownTree(aWholeTree, aMinimum).getNodes().stream().map(ScaffoldTree.Node::smiles).toList();
        }
        return this.selectShownNetwork(aWholeNetwork, aMinimum).getNodes().stream().map(ScaffoldNetwork.Node::smiles).toList();
    }
    //
    /**
     * Returns the tree to show of the given whole tree: the tree of the focused scaffold if it is part of the whole
     * tree (see {@link #selectFocusedTree(ScaffoldTree)}), otherwise the whole tree, reduced to the scaffolds with at
     * least the given number of molecules and to the node limit (see {@link #setNodeLimit(int)}); the focused scaffold
     * is kept within the limit (see {@link ScaffoldTree#selectFrequent(int, int, int)}).
     *
     * @param aWholeTree whole tree of the selection
     * @param aMinimum minimum number of molecules per shown scaffold, at least 1
     * @return tree to show
     * @throws NullPointerException if the tree is null
     */
    public ScaffoldTree selectShownTree(ScaffoldTree aWholeTree, int aMinimum) throws NullPointerException {
        Objects.requireNonNull(aWholeTree, "aWholeTree is null");
        ScaffoldTree tmpFocusedTree = this.selectFocusedTree(aWholeTree);
        if (tmpFocusedTree == null) {
            return aWholeTree.selectFrequent(aMinimum, this.nodeLimit);
        }
        return tmpFocusedTree.selectFrequent(aMinimum, this.nodeLimit, tmpFocusedTree.indexOf(this.focusedSmiles));
    }
    //
    /**
     * Returns the tree of the focused scaffold of the given whole tree: the one tree of the forest that contains it,
     * complete from its root (see {@link ScaffoldTree#selectTreeOf(int)}).
     *
     * @param aWholeTree whole tree of the selection
     * @return tree of the focused scaffold, null if no scaffold is focused or the focused one is not part of the tree
     */
    public ScaffoldTree selectFocusedTree(ScaffoldTree aWholeTree) {
        int tmpFocusIndex = aWholeTree == null || this.focusedSmiles == null ? -1 : aWholeTree.indexOf(this.focusedSmiles);
        return tmpFocusIndex < 0 ? null : aWholeTree.selectTreeOf(tmpFocusIndex);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Returns whether the given number is an allowed node limit (see {@link #setNodeLimit(int)}).
     *
     * @param aNodeLimit node limit to check
     * @return true if it is from {@link #MINIMUM_NODE_LIMIT} to {@link #MAXIMUM_NODE_LIMIT}
     */
    public static boolean isLegalNodeLimit(int aNodeLimit) {
        return aNodeLimit >= ScaffoldGraphState.MINIMUM_NODE_LIMIT && aNodeLimit <= ScaffoldGraphState.MAXIMUM_NODE_LIMIT;
    }
    //
    /**
     * Returns whether the given number is an allowed limit of the number of rings of a molecule (see
     * {@link #MOLECULE_RING_LIMIT}).
     *
     * @param aMoleculeRingLimit limit to check
     * @return true if it is from {@link #MINIMUM_MOLECULE_RING_LIMIT} to {@link #MAXIMUM_MOLECULE_RING_LIMIT}
     */
    public static boolean isLegalMoleculeRingLimit(int aMoleculeRingLimit) {
        return aMoleculeRingLimit >= ScaffoldGraphState.MINIMUM_MOLECULE_RING_LIMIT && aMoleculeRingLimit <= ScaffoldGraphState.MAXIMUM_MOLECULE_RING_LIMIT;
    }
    //
    /**
     * Returns the effective minimum of a reduced graph: the smallest number of molecules of its scaffolds if the node
     * limit left out scaffolds that reach the minimum with which it was reduced, otherwise that minimum.
     *
     * @param aShownTree tree reduced by {@link #selectShownTree(ScaffoldTree, int)}, null for a network
     * @param aShownNetwork network reduced by {@link #selectShownNetwork(ScaffoldNetwork, int)}, null for a tree
     * @param aMinimum minimum with which it was reduced
     * @return effective minimum, at least the given minimum
     */
    public static int getEffectiveMinimum(ScaffoldTree aShownTree, ScaffoldNetwork aShownNetwork, int aMinimum) {
        IntStream tmpCounts;
        if (aShownTree != null && aShownTree.isNodeLimitApplied()) {
            tmpCounts = aShownTree.getNodes().stream().mapToInt(ScaffoldTree.Node::getNumberOfMolecules);
        } else if (aShownTree == null && aShownNetwork != null && aShownNetwork.isNodeLimitApplied()) {
            tmpCounts = aShownNetwork.getNodes().stream().mapToInt(ScaffoldNetwork.Node::getNumberOfMolecules);
        } else {
            return aMinimum;
        }
        return Math.max(aMinimum, tmpCounts.min().orElse(aMinimum));
    }
    //
    /**
     * Returns the default minimum number of molecules per shown scaffold of a whole graph, see
     * {@link #DEFAULT_NUMBER_OF_SCAFFOLDS} and {@link #DEFAULT_NUMBER_OF_NETWORK_SCAFFOLDS}.
     *
     * @param aWholeTree whole tree, null for a network
     * @param aWholeNetwork whole network, null for a tree
     * @return default minimum
     * @throws NullPointerException if both graphs are null
     */
    public static int getDefaultMinimum(ScaffoldTree aWholeTree, ScaffoldNetwork aWholeNetwork) throws NullPointerException {
        if (aWholeTree != null) {
            return aWholeTree.getDefaultMinimum(ScaffoldGraphState.DEFAULT_NUMBER_OF_SCAFFOLDS);
        }
        return Objects.requireNonNull(aWholeNetwork, "both graphs are null").getDefaultMinimum(ScaffoldGraphState.DEFAULT_NUMBER_OF_NETWORK_SCAFFOLDS);
    }
    //
    /**
     * Returns the given minimum clamped to 1 to the given maximum.
     *
     * @param aValue minimum, e.g. typed by the user
     * @param aMaximum largest minimum, e.g. the number of selected molecules; values below 1 count as 1
     * @return clamped minimum
     */
    public static int clampMinimum(int aValue, int aMaximum) {
        return Math.clamp(aValue, 1, Math.max(1, aMaximum));
    }
    //
    /**
     * Converts the text of the minimum field into a minimum: a number is clamped to 1 to the given maximum, also one
     * beyond the range of int; the beginning of the word for the default minimum (see
     * {@link #getAutomaticMinimumText()}, any case) gives {@link #AUTOMATIC_MINIMUM}; any other text, e.g. an empty field,
     * gives the previous minimum, which stays {@link #AUTOMATIC_MINIMUM} if it is.
     *
     * @param aText text of the field, may be null
     * @param aPrevious previous minimum, {@link #AUTOMATIC_MINIMUM} or below for the default
     * @param aMaximum largest minimum, e.g. the number of selected molecules
     * @return minimum, {@link #AUTOMATIC_MINIMUM} for the default
     */
    public static int parseMinimum(String aText, int aPrevious, int aMaximum) {
        String tmpText = aText == null ? "" : aText.trim();
        if (!tmpText.isEmpty() && ScaffoldGraphState.isAutomaticMinimumPrefix(tmpText)) {
            return ScaffoldGraphState.AUTOMATIC_MINIMUM;
        }
        if (!tmpText.matches("\\d+")) {
            return aPrevious <= ScaffoldGraphState.AUTOMATIC_MINIMUM ? ScaffoldGraphState.AUTOMATIC_MINIMUM
                    : ScaffoldGraphState.clampMinimum(aPrevious, aMaximum);
        }
        String tmpDigits = tmpText.replaceFirst("^0+(?=\\d)", "");
        //more than ten digits is beyond the range of int
        int tmpValue = tmpDigits.length() > 10 ? Integer.MAX_VALUE : (int) Math.min(Integer.MAX_VALUE, Long.parseLong(tmpDigits));
        return ScaffoldGraphState.clampMinimum(tmpValue, aMaximum);
    }
    //
    /**
     * Returns the text of the minimum field for the given minimum: the number, or the word for the default minimum (see
     * {@link #getAutomaticMinimumText()}) for {@link #AUTOMATIC_MINIMUM} and below.
     *
     * @param aMinimum minimum
     * @return text of the field
     */
    public static String formatMinimum(int aMinimum) {
        return aMinimum <= ScaffoldGraphState.AUTOMATIC_MINIMUM ? ScaffoldGraphState.getAutomaticMinimumText() : Integer.toString(aMinimum);
    }
    //
    /**
     * Returns whether the given text may stand in the minimum field while it is typed: empty, digits that are not only
     * "0", or the beginning of the word for the default minimum (see {@link #getAutomaticMinimumText()}, any case).
     *
     * @param aText text of the field after a change, may be null
     * @return true if the change is accepted
     */
    public static boolean isMinimumFieldText(String aText) {
        if (aText == null || aText.isEmpty()) {
            return true;
        }
        if (aText.matches("[0-9]+")) {
            return !aText.equals("0");
        }
        return ScaffoldGraphState.isAutomaticMinimumPrefix(aText);
    }
    //
    /**
     * Returns the word of the minimum field for the default minimum, {@link #AUTOMATIC_MINIMUM}.
     *
     * @return word, e.g. "auto"
     */
    public static String getAutomaticMinimumText() {
        return Message.get("ScaffoldGraphView.minimum.auto");
    }
    //
    /**
     * Returns the proposed name of an image file of the graph without the extension of the image: the given name of the
     * graph type, the given name of the scaffold type and the given name of the source of the molecules without its file
     * extension, joined by "_" and without whitespace, e.g. "ScaffoldTree_Murcko-framework_molecules" for the source
     * "molecules.sdf"; whitespace within the name of the scaffold type becomes "-". Only the last extension of the source
     * name is left out, so that "a.b.sdf" gives "a.b"; dots at the start of the source name do not begin an extension, so
     * that ".molecules" stays as it is and ".molecules.sdf" gives ".molecules". A name of the scaffold type or of the
     * source that is null or empty is left out with its "_". Illegal characters of a file name are not replaced.
     *
     * @param aGraphTypeName name of the graph type, e.g. "ScaffoldTree"
     * @param aScaffoldModeName name of the scaffold type, null or empty for none, e.g. for the default scaffold type
     * @param aSourceName name of the source of the molecules, e.g. the imported file with its extension, null or empty
     *                    for none
     * @return proposed file name without extension
     * @throws NullPointerException if the name of the graph type is null
     */
    public static String getImageFileName(String aGraphTypeName, String aScaffoldModeName, String aSourceName) throws NullPointerException {
        Objects.requireNonNull(aGraphTypeName, "aGraphTypeName is null");
        StringBuilder tmpFileName = new StringBuilder(aGraphTypeName.replaceAll("\\s+", ""));
        String tmpModeName = aScaffoldModeName == null ? "" : aScaffoldModeName.trim().replaceAll("\\s+", "-");
        if (!tmpModeName.isEmpty()) {
            tmpFileName.append('_').append(tmpModeName);
        }
        String tmpSourceName = aSourceName == null ? "" : aSourceName;
        int tmpFirstIndexAfterDots = 0;
        while (tmpFirstIndexAfterDots < tmpSourceName.length() && tmpSourceName.charAt(tmpFirstIndexAfterDots) == '.') {
            tmpFirstIndexAfterDots++;
        }
        int tmpExtensionIndex = tmpSourceName.lastIndexOf('.');
        if (tmpExtensionIndex > tmpFirstIndexAfterDots) {
            tmpSourceName = tmpSourceName.substring(0, tmpExtensionIndex);
        }
        tmpSourceName = tmpSourceName.replaceAll("\\s+", "");
        if (!tmpSourceName.isEmpty()) {
            tmpFileName.append('_').append(tmpSourceName);
        }
        return tmpFileName.toString();
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Returns whether the given non-empty text is the beginning of the word for the default minimum, in any case.
     *
     * @param aText text, not null
     * @return true if the word starts with the text
     */
    private static boolean isAutomaticMinimumPrefix(String aText) {
        String tmpWord = ScaffoldGraphState.getAutomaticMinimumText();
        return aText.length() <= tmpWord.length() && tmpWord.regionMatches(true, 0, aText, 0, aText.length());
    }
    //</editor-fold>
}
