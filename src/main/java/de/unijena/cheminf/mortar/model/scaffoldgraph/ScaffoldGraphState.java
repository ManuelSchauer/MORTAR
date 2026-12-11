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

/**
 * State of the display of the scaffold graph window that does not depend on JavaFX, so that it can be tested: the
 * minimum number of molecules per shown scaffold chosen by the user for a selection, graph type and scaffold mode (see
 * {@link GraphKey}), the scaffold whose network is shown (the "focus") with its own minimum, and the selection of the
 * shown part of a whole graph. A selection without chosen minimum gets a default minimum, so that its first picture
 * shows about {@link #DEFAULT_NUMBER_OF_SCAFFOLDS} scaffolds of the tree or {@link #DEFAULT_NUMBER_OF_NETWORK_SCAFFOLDS}
 * of the network; at most the node limit of the state is shown, {@link #NODE_LIMIT} unless it is set otherwise (see
 * {@link #setNodeLimit(int)}). The network of one scaffold starts with the minimum 1; leaving it restores the minimum
 * of the whole network. Instances are not thread-safe; they are used on the JavaFX
 * application thread.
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
     * are generated and the selected molecules. The bit set is copied when the key is created and when it is returned.
     *
     * @param type graph type
     * @param scaffoldMode scaffold mode of the scaffold generator
     * @param rowIndices indices of the selected molecules in the molecule list of the window
     */
    public record GraphKey(GraphType type, ScaffoldGenerator.ScaffoldModeOption scaffoldMode, BitSet rowIndices) {
        /**
         * Constructor, copies the bit set.
         *
         * @param type graph type
         * @param scaffoldMode scaffold mode of the scaffold generator
         * @param rowIndices indices of the selected molecules
         * @throws NullPointerException if a parameter is null
         */
        public GraphKey {
            Objects.requireNonNull(type, "type is null");
            Objects.requireNonNull(scaffoldMode, "scaffoldMode is null");
            rowIndices = (BitSet) Objects.requireNonNull(rowIndices, "rowIndices is null").clone();
        }
        //
        /**
         * Constructor with the default scaffold mode {@link #DEFAULT_SCAFFOLD_MODE}, copies the bit set.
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
     * Largest number of selections and graph types whose chosen minimum is kept, the most recently used ones.
     */
    public static final int NUMBER_OF_KEPT_MINIMA = 32;
    /**
     * Largest number of tiles of the separate area of the molecules without ring system, including the note on the
     * molecules without tile (see {@link TileGridLayout}).
     */
    public static final int NO_RING_SYSTEM_TILE_LIMIT = 50;
    /**
     * Default scaffold mode of the scaffold generator: the scaffold that keeps the atoms bound by a multiple bond to a
     * ring or linker.
     */
    public static final ScaffoldGenerator.ScaffoldModeOption DEFAULT_SCAFFOLD_MODE = ScaffoldGenerator.ScaffoldModeOption.SCAFFOLD;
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
     * Unique SMILES of the scaffold whose network is shown, null if the whole graph is shown.
     */
    private String focusedSmiles;
    /**
     * Minimum number of molecules per shown scaffold of the network of one scaffold.
     */
    private int focusMinimum;
    /**
     * Largest number of shown scaffolds, see {@link #setNodeLimit(int)}.
     */
    private int nodeLimit;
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
     * @return new state with the same chosen minima, focus and node limit
     */
    public ScaffoldGraphState copy() {
        ScaffoldGraphState tmpCopy = new ScaffoldGraphState();
        tmpCopy.chosenMinimumMap.putAll(this.chosenMinimumMap);
        tmpCopy.focusedSmiles = this.focusedSmiles;
        tmpCopy.focusMinimum = this.focusMinimum;
        tmpCopy.nodeLimit = this.nodeLimit;
        return tmpCopy;
    }
    //
    /**
     * Discards the chosen minima and the focus, e.g. when the window is closed; the node limit is kept.
     */
    public void clear() {
        this.chosenMinimumMap.clear();
        this.focusedSmiles = null;
        this.focusMinimum = 1;
    }
    //
    /**
     * Stores the minimum chosen by the user: of the shown network of one scaffold if there is one, otherwise of the given
     * selection and graph type. The value is clamped to 1 to the given maximum.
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
        if (this.focusedSmiles != null && aKey.type() == GraphType.NETWORK) {
            this.focusMinimum = tmpMinimum;
        } else {
            this.chosenMinimumMap.put(aKey, tmpMinimum);
        }
        return tmpMinimum;
    }
    //
    /**
     * Returns the minimum number of molecules per shown scaffold: of the shown network of one scaffold, otherwise the one
     * chosen by the user for the selection and graph type, otherwise the default of its whole graph (see
     * {@link #getDefaultMinimum(ScaffoldTree, ScaffoldNetwork)}).
     *
     * @param aKey graph type and selection
     * @param aWholeTree whole tree of the selection, null for a network
     * @param aWholeNetwork whole network of the selection, null for a tree
     * @return minimum number of molecules, at least 1
     * @throws NullPointerException if the key or both graphs are null
     */
    public int getMinimum(GraphKey aKey, ScaffoldTree aWholeTree, ScaffoldNetwork aWholeNetwork) throws NullPointerException {
        Objects.requireNonNull(aKey, "aKey is null");
        if (aWholeNetwork != null && this.focusedSmiles != null) {
            return this.focusMinimum;
        }
        Integer tmpChosen = this.chosenMinimumMap.get(aKey);
        return tmpChosen != null ? tmpChosen : ScaffoldGraphState.getDefaultMinimum(aWholeTree, aWholeNetwork);
    }
    //
    /**
     * Shows the network of the given scaffold, starting with the minimum 1.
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
     * @return true if the network of one scaffold was shown
     */
    public boolean clearFocus() {
        boolean tmpWasFocused = this.focusedSmiles != null;
        this.focusedSmiles = null;
        return tmpWasFocused;
    }
    //
    /**
     * Shows the whole graph again if the scaffold whose network is shown is not part of the given whole network, e.g.
     * after the selection has changed.
     *
     * @param aWholeNetwork whole network of the current selection, null for a tree
     */
    public void clearFocusIfMissing(ScaffoldNetwork aWholeNetwork) {
        if (aWholeNetwork != null && this.focusedSmiles != null && aWholeNetwork.indexOf(this.focusedSmiles) < 0) {
            this.focusedSmiles = null;
        }
    }
    //
    /**
     * Sets the largest number of shown scaffolds of the tree, the network and the network of one scaffold, e.g. from the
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
     * Returns the unique SMILES of the scaffold whose network is shown.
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
     * Returns the tree to show of the given whole tree: reduced to the scaffolds with at least the given number of
     * molecules and to the node limit (see {@link #setNodeLimit(int)}).
     *
     * @param aWholeTree whole tree of the selection
     * @param aMinimum minimum number of molecules per shown scaffold, at least 1
     * @return tree to show
     */
    public ScaffoldTree selectShownTree(ScaffoldTree aWholeTree, int aMinimum) {
        return aWholeTree.selectFrequent(aMinimum, this.nodeLimit);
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
     * beyond the range of int; a text that is no number, e.g. an empty field, gives the previous minimum.
     *
     * @param aText text of the field, may be null
     * @param aPrevious previous minimum
     * @param aMaximum largest minimum, e.g. the number of selected molecules
     * @return minimum
     */
    public static int parseMinimum(String aText, int aPrevious, int aMaximum) {
        String tmpText = aText == null ? "" : aText.trim();
        if (!tmpText.matches("\\d+")) {
            return ScaffoldGraphState.clampMinimum(aPrevious, aMaximum);
        }
        String tmpDigits = tmpText.replaceFirst("^0+(?=\\d)", "");
        //more than ten digits is beyond the range of int
        int tmpValue = tmpDigits.length() > 10 ? Integer.MAX_VALUE : (int) Math.min(Integer.MAX_VALUE, Long.parseLong(tmpDigits));
        return ScaffoldGraphState.clampMinimum(tmpValue, aMaximum);
    }
    //</editor-fold>
}
