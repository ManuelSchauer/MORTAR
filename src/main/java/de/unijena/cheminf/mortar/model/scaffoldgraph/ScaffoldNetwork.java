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

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.Objects;
import java.util.PriorityQueue;
import java.util.TreeSet;
import java.util.stream.IntStream;

/**
 * Merged scaffold network of a set of molecules, built by {@link ScaffoldNetworkBuilder}: every node is a unique
 * scaffold, its parents are all scaffolds that arise from it by removing one terminal ring, so that a node can have
 * several parents; the roots are the scaffolds without parent, i.e. the smallest ring systems. A molecule contains every
 * scaffold of its own network, i.e. its scaffold and every scaffold reached by removing terminal rings one at a time in
 * every possible way.
 * <p>
 * The nodes are ordered by their number of rings, the smallest first, then by the number of molecules that contain them,
 * the most frequent first, then by the unique SMILES; parents therefore come before their children. The molecules
 * without scaffold (acyclic), those without a valid scaffold and those left out because they have more rings than the
 * limit of the molecules are not part of the network, but counted, as are the molecules that contribute only their
 * scaffold tree chain because they have too many rings for the enumeration or because their network could not be
 * enumerated (see {@link ScaffoldNetworkBuilder}). The whole network is reduced for the display by
 * {@link #selectFrequent(int, int, int)}, which keeps every drawn scaffold connected to a drawn parent where it has one;
 * the network of one scaffold, i.e. the scaffold with all its ancestors and descendants, is selected by
 * {@link #selectLineage(int)}. A reduced network keeps for every node the number of its children that the reduction
 * left out (see {@link #getNumberOfHiddenChildren(int)}). Instances are immutable; the arrays of the nodes are copied
 * when they are handed out.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ScaffoldNetwork {
    //<editor-fold desc="public record Node" defaultstate="collapsed">
    /**
     * One scaffold of the network. The arrays are copied when the node is created and when they are returned.
     *
     * @param smiles unique SMILES of the scaffold
     * @param numberOfRings number of rings of the scaffold (see {@link ScaffoldNetworkBuilder#countRings(String)})
     * @param parentIndices indices of the parent scaffolds (one terminal ring removed) in the node list, ascending; empty
     *                      for a root
     * @param childIndices indices of the child scaffolds in the node list, ascending
     * @param moleculeIndices indices of the molecules that contain the scaffold in the molecule list of the network, in
     *                        ascending order
     */
    public record Node(String smiles, int numberOfRings, int[] parentIndices, int[] childIndices, int[] moleculeIndices) {
        /**
         * Constructor, copies the arrays.
         *
         * @param smiles unique SMILES of the scaffold
         * @param numberOfRings number of rings of the scaffold
         * @param parentIndices indices of the parent scaffolds
         * @param childIndices indices of the child scaffolds
         * @param moleculeIndices indices of the molecules that contain the scaffold
         * @throws NullPointerException if the SMILES or an array is null
         */
        public Node {
            Objects.requireNonNull(smiles, "smiles is null");
            parentIndices = Objects.requireNonNull(parentIndices, "parentIndices is null").clone();
            childIndices = Objects.requireNonNull(childIndices, "childIndices is null").clone();
            moleculeIndices = Objects.requireNonNull(moleculeIndices, "moleculeIndices is null").clone();
        }
        //
        /**
         * Returns the indices of the parent scaffolds.
         *
         * @return new array of the parent indices in ascending order
         */
        @Override
        public int[] parentIndices() {
            return this.parentIndices.clone();
        }
        //
        /**
         * Returns the indices of the child scaffolds.
         *
         * @return new array of the child indices in ascending order
         */
        @Override
        public int[] childIndices() {
            return this.childIndices.clone();
        }
        //
        /**
         * Returns the indices of the molecules that contain the scaffold.
         *
         * @return new array of the molecule indices in ascending order
         */
        @Override
        public int[] moleculeIndices() {
            return this.moleculeIndices.clone();
        }
        //
        /**
         * Returns the number of molecules that contain the scaffold.
         *
         * @return number of molecules
         */
        public int getNumberOfMolecules() {
            return this.moleculeIndices.length;
        }
        //
        /**
         * Returns whether the scaffold is a root, i.e. has no parent in this network.
         *
         * @return true for a root
         */
        public boolean isRoot() {
            return this.parentIndices.length == 0;
        }
        //
        @Override
        public boolean equals(Object anObject) {
            return anObject instanceof Node tmpNode && this.smiles.equals(tmpNode.smiles) && this.numberOfRings == tmpNode.numberOfRings
                    && Arrays.equals(this.parentIndices, tmpNode.parentIndices) && Arrays.equals(this.childIndices, tmpNode.childIndices)
                    && Arrays.equals(this.moleculeIndices, tmpNode.moleculeIndices);
        }
        //
        @Override
        public int hashCode() {
            return Objects.hash(this.smiles, this.numberOfRings, Arrays.hashCode(this.parentIndices), Arrays.hashCode(this.childIndices),
                    Arrays.hashCode(this.moleculeIndices));
        }
        //
        @Override
        public String toString() {
            return "Node[smiles=" + this.smiles + ", numberOfRings=" + this.numberOfRings + ", parentIndices=" + Arrays.toString(this.parentIndices)
                    + ", childIndices=" + Arrays.toString(this.childIndices) + ", moleculeIndices=" + Arrays.toString(this.moleculeIndices) + "]";
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="private final class variables" defaultstate="collapsed">
    /**
     * Nodes in the order of the class description, unmodifiable.
     */
    private final List<Node> nodes;
    /**
     * Molecules of the whole network that are not or only partly part of it.
     */
    private final MoleculeCounts moleculeCounts;
    /**
     * Number of scaffolds of the whole network.
     */
    private final int numberOfScaffolds;
    /**
     * Number of edges (scaffold to parent) of the whole network.
     */
    private final int numberOfEdges;
    /**
     * Minimum number of molecules of the kept scaffolds, 1 for the whole network.
     */
    private final int minimum;
    /**
     * Number of scaffolds of the whole network contained in at least the minimum number of molecules.
     */
    private final int numberOfScaffoldsAtMinimum;
    /**
     * Number of children of every node that are part of the network this one was reduced from but were left out by
     * {@link #selectFrequent(int, int, int)}, in the order of the nodes; all 0 if nothing was left out.
     */
    private final int[] numbersOfHiddenChildren;
    //</editor-fold>
    //
    //<editor-fold desc="constructor" defaultstate="collapsed">
    /**
     * Constructor, used by {@link ScaffoldNetworkBuilder} for the whole network and by the selections.
     *
     * @param aNodeList nodes in the order of the class description
     * @param aMoleculeCounts molecules of the whole network that are not or only partly part of it
     * @param aNumberOfScaffolds number of scaffolds of the whole network
     * @param aNumberOfEdges number of edges of the whole network
     * @param aMinimum minimum number of molecules of the kept scaffolds
     * @param aNumberOfScaffoldsAtMinimum number of scaffolds in at least the minimum number of molecules
     */
    ScaffoldNetwork(List<Node> aNodeList, MoleculeCounts aMoleculeCounts, int aNumberOfScaffolds, int aNumberOfEdges, int aMinimum,
                    int aNumberOfScaffoldsAtMinimum) {
        this(aNodeList, aMoleculeCounts, aNumberOfScaffolds, aNumberOfEdges, aMinimum, aNumberOfScaffoldsAtMinimum,
                new int[Objects.requireNonNull(aNodeList, "aNodeList is null").size()]);
    }
    //
    /**
     * Constructor of a reduced network, used by the selections.
     *
     * @param aNodeList nodes in the order of the class description
     * @param aMoleculeCounts molecules of the whole network that are not or only partly part of it
     * @param aNumberOfScaffolds number of scaffolds of the whole network
     * @param aNumberOfEdges number of edges of the whole network
     * @param aMinimum minimum number of molecules of the kept scaffolds
     * @param aNumberOfScaffoldsAtMinimum number of scaffolds in at least the minimum number of molecules
     * @param aNumbersOfHiddenChildren number of left out children of every node, in the order of the nodes; copied
     * @throws IllegalArgumentException if the number of hidden children is not given for every node
     */
    ScaffoldNetwork(List<Node> aNodeList, MoleculeCounts aMoleculeCounts, int aNumberOfScaffolds, int aNumberOfEdges, int aMinimum,
                    int aNumberOfScaffoldsAtMinimum, int[] aNumbersOfHiddenChildren) throws IllegalArgumentException {
        this.nodes = List.copyOf(Objects.requireNonNull(aNodeList, "aNodeList is null"));
        this.moleculeCounts = Objects.requireNonNull(aMoleculeCounts, "aMoleculeCounts is null");
        this.numberOfScaffolds = aNumberOfScaffolds;
        this.numberOfEdges = aNumberOfEdges;
        this.minimum = aMinimum;
        this.numberOfScaffoldsAtMinimum = aNumberOfScaffoldsAtMinimum;
        if (Objects.requireNonNull(aNumbersOfHiddenChildren, "aNumbersOfHiddenChildren is null").length != this.nodes.size()) {
            throw new IllegalArgumentException("The number of hidden children must be given for every node.");
        }
        this.numbersOfHiddenChildren = aNumbersOfHiddenChildren.clone();
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the reduced network for the display, see {@link #selectFrequent(int, int, int)} without a required node.
     *
     * @param aMinimum minimum number of molecules that contain a kept scaffold, at least 1
     * @param aNodeLimit maximum number of kept scaffolds, at least 1
     * @return reduced network, with the kept nodes in their order
     * @throws IllegalArgumentException if the minimum or the limit is smaller than 1
     */
    public ScaffoldNetwork selectFrequent(int aMinimum, int aNodeLimit) throws IllegalArgumentException {
        return this.selectFrequent(aMinimum, aNodeLimit, -1);
    }
    //
    /**
     * Returns the reduced network for the display: the scaffolds contained in at least the given number of molecules and,
     * if these are more than the given limit, only the most frequent of them (ties: fewer rings, then the order of the
     * nodes), so that every kept scaffold that has a parent reaching the minimum keeps at least one of these parents.
     * A required node that reaches the minimum, e.g. the scaffold of a shown network of one scaffold, is kept first with
     * one path of its most frequent parents reaching the minimum up to a root, so that the limit cannot leave it out: if
     * this path has more nodes than the limit, only the required node and its nearest ancestors on the path are kept, as
     * many as the limit allows, and nothing else; the topmost of them then has a parent reaching the minimum that is not
     * kept. The other scaffolds are taken in the order above, each as soon as it has no parent reaching the minimum or one of
     * its parents is kept, until the limit is reached; below the limit, all scaffolds reaching the minimum are kept. All
     * edges between kept scaffolds are kept. To be called on the whole network or a lineage; the counts of the whole
     * network are kept. Every kept scaffold gets the number of its children in this network that are left out, i.e.
     * that do not reach the minimum or are beyond the limit (see {@link #getNumberOfHiddenChildren(int)}), added to the
     * number it has in this network.
     *
     * @param aMinimum minimum number of molecules that contain a kept scaffold, at least 1
     * @param aNodeLimit maximum number of kept scaffolds, at least 1
     * @param aRequiredIndex index of a node to keep, -1 for none
     * @return reduced network, with the kept nodes in their order
     * @throws IllegalArgumentException if the minimum or the limit is smaller than 1
     * @throws IndexOutOfBoundsException if the required index is neither -1 nor the index of a node
     */
    public ScaffoldNetwork selectFrequent(int aMinimum, int aNodeLimit, int aRequiredIndex) throws IllegalArgumentException, IndexOutOfBoundsException {
        if (aMinimum < 1 || aNodeLimit < 1) {
            throw new IllegalArgumentException("Minimum and node limit must be at least 1.");
        }
        if (aRequiredIndex != -1) {
            Objects.checkIndex(aRequiredIndex, this.nodes.size());
        }
        int tmpSize = this.nodes.size();
        boolean[] tmpIsEligible = new boolean[tmpSize];
        int tmpNumberOfEligible = 0;
        for (int i = 0; i < tmpSize; i++) {
            tmpIsEligible[i] = this.nodes.get(i).getNumberOfMolecules() >= aMinimum;
            if (tmpIsEligible[i]) {
                tmpNumberOfEligible++;
            }
        }
        Comparator<Integer> tmpOrder = Comparator.comparingInt((Integer anIndex) -> -this.nodes.get(anIndex).getNumberOfMolecules())
                .thenComparingInt(anIndex -> this.nodes.get(anIndex).numberOfRings()).thenComparingInt(anIndex -> anIndex);
        boolean[] tmpIsKept = new boolean[tmpSize];
        int tmpCount = 0;
        if (aRequiredIndex >= 0 && tmpIsEligible[aRequiredIndex]) {
            List<Integer> tmpPath = this.getMostFrequentPath(aRequiredIndex, tmpIsEligible, tmpOrder);
            //the required node first, then its nearest ancestors, so that a limit shorter than the path cuts it at the root end
            for (int k = 0; k < tmpPath.size() && tmpCount < aNodeLimit; k++) {
                tmpIsKept[tmpPath.get(k)] = true;
                tmpCount++;
            }
        }
        //available: an eligible scaffold without eligible parent or with a kept parent
        PriorityQueue<Integer> tmpAvailableQueue = new PriorityQueue<>(tmpOrder);
        boolean[] tmpIsQueued = tmpIsKept.clone();
        for (int i = 0; i < tmpSize; i++) {
            boolean tmpIsAvailable = tmpIsKept[i] || Arrays.stream(this.nodes.get(i).parentIndices).noneMatch(aParent -> tmpIsEligible[aParent]);
            if (tmpIsEligible[i] && !tmpIsKept[i] && tmpIsAvailable) {
                tmpAvailableQueue.add(i);
                tmpIsQueued[i] = true;
            }
        }
        for (int i = 0; i < tmpSize; i++) {
            if (tmpIsKept[i]) {
                ScaffoldNetwork.queueChildren(this.nodes.get(i), tmpIsEligible, tmpIsQueued, tmpAvailableQueue);
            }
        }
        while (!tmpAvailableQueue.isEmpty() && tmpCount < aNodeLimit) {
            int tmpNode = tmpAvailableQueue.poll();
            tmpIsKept[tmpNode] = true;
            tmpCount++;
            ScaffoldNetwork.queueChildren(this.nodes.get(tmpNode), tmpIsEligible, tmpIsQueued, tmpAvailableQueue);
        }
        return new ScaffoldNetwork(this.selectInduced(tmpIsKept), this.moleculeCounts, this.numberOfScaffolds, this.numberOfEdges, aMinimum,
                tmpNumberOfEligible, this.countHiddenChildren(tmpIsKept));
    }
    //
    /**
     * Returns the network of one scaffold, the lineage of the node with the given index: the node itself, all its
     * ancestors (the scaffolds reached by following parents, i.e. all smaller scaffolds it contains, up to the roots, the
     * single ring systems) and all its descendants (the scaffolds reached by following children, i.e. all larger
     * scaffolds of the network that contain it), with every edge of this network between two of them (the induced
     * sub-network). The nodes keep their order, their molecules and their numbers of molecules, so that they are not
     * recounted; the counts of this network (molecules, scaffolds, edges, molecules without scaffold) are kept as well.
     * The result has the minimum 1 and can be reduced for the display by {@link #selectFrequent(int, int, int)}. To be
     * called on the whole network, so that the lineage is complete. The selection itself hides nothing: the children of
     * the ancestors outside the lineage are not part of it and therefore not counted as hidden children; the kept nodes
     * keep their numbers of hidden children of this network.
     *
     * @param aNodeIndex index of the node in this network
     * @return network of the scaffold, with its nodes in the order of this network
     * @throws IndexOutOfBoundsException if the index is not the index of a node
     */
    public ScaffoldNetwork selectLineage(int aNodeIndex) throws IndexOutOfBoundsException {
        Objects.checkIndex(aNodeIndex, this.nodes.size());
        boolean[] tmpIsKept = new boolean[this.nodes.size()];
        tmpIsKept[aNodeIndex] = true;
        for (int tmpAncestor : this.getAncestorIndices(aNodeIndex)) {
            tmpIsKept[tmpAncestor] = true;
        }
        for (int tmpDescendant : this.getDescendantIndices(aNodeIndex)) {
            tmpIsKept[tmpDescendant] = true;
        }
        List<Node> tmpKeptList = this.selectInduced(tmpIsKept);
        int[] tmpHidden = IntStream.range(0, this.nodes.size()).filter(i -> tmpIsKept[i]).map(i -> this.numbersOfHiddenChildren[i]).toArray();
        return new ScaffoldNetwork(tmpKeptList, this.moleculeCounts, this.numberOfScaffolds, this.numberOfEdges, 1, tmpKeptList.size(), tmpHidden);
    }
    //
    /**
     * Returns the ancestors of the node with the given index: all nodes reached from it by following parents, i.e. the
     * smaller scaffolds that it contains, up to the roots.
     *
     * @param aNodeIndex index of the node
     * @return new array of the indices of the ancestors in ascending order, without the node itself; empty for a root
     * @throws IndexOutOfBoundsException if the index is not the index of a node
     */
    public int[] getAncestorIndices(int aNodeIndex) throws IndexOutOfBoundsException {
        Objects.checkIndex(aNodeIndex, this.nodes.size());
        return this.collectReachable(aNodeIndex, true);
    }
    //
    /**
     * Returns the descendants of the node with the given index: all nodes reached from it by following children, i.e.
     * the larger scaffolds of the network that contain it.
     *
     * @param aNodeIndex index of the node
     * @return new array of the indices of the descendants in ascending order, without the node itself; empty for a leaf
     * @throws IndexOutOfBoundsException if the index is not the index of a node
     */
    public int[] getDescendantIndices(int aNodeIndex) throws IndexOutOfBoundsException {
        Objects.checkIndex(aNodeIndex, this.nodes.size());
        return this.collectReachable(aNodeIndex, false);
    }
    //
    /**
     * Returns the index of the node with the given unique SMILES.
     *
     * @param aSmiles unique SMILES of a scaffold
     * @return index of its node, -1 if the network has no such node
     */
    public int indexOf(String aSmiles) {
        for (int i = 0; i < this.nodes.size(); i++) {
            if (this.nodes.get(i).smiles().equals(aSmiles)) {
                return i;
            }
        }
        return -1;
    }
    //
    /**
     * Returns the smallest minimum number of molecules with which at most the given number of scaffolds are kept (see
     * {@link #selectFrequent(int, int)}), but not more than the number of molecules of the most frequent scaffold, so
     * that the network is not empty; 1 if the network has no more scaffolds than the given number.
     *
     * @param aTargetNumberOfScaffolds number of scaffolds that should at most be kept, at least 1
     * @return minimum number of molecules, at least 1
     * @throws IllegalArgumentException if the target number is smaller than 1
     */
    public int getDefaultMinimum(int aTargetNumberOfScaffolds) throws IllegalArgumentException {
        return GraphSelectionUtil.getDefaultMinimum(this.nodes.stream().mapToInt(Node::getNumberOfMolecules).toArray(), aTargetNumberOfScaffolds);
    }
    //
    /**
     * Returns the parent indices of every node, e.g. for the layout (see {@link LayeredNetworkLayout}).
     *
     * @return new array of the parent indices of every node in the order of the nodes
     */
    public int[][] getParentIndices() {
        return this.nodes.stream().map(Node::parentIndices).toArray(int[][]::new);
    }
    //
    /**
     * Returns the layer of every node for the layout: the rank of its number of rings among the distinct numbers of rings
     * of the nodes, 0 for the smallest; every parent has fewer rings and therefore a smaller layer than its child.
     *
     * @return new array of the layers in the order of the nodes
     */
    public int[] getLayers() {
        TreeSet<Integer> tmpRingCountSet = new TreeSet<>();
        for (Node tmpNode : this.nodes) {
            tmpRingCountSet.add(tmpNode.numberOfRings());
        }
        List<Integer> tmpRingCounts = new ArrayList<>(tmpRingCountSet);
        return this.nodes.stream().mapToInt(aNode -> tmpRingCounts.indexOf(aNode.numberOfRings())).toArray();
    }
    //
    /**
     * Returns the nodes in the order of the class description.
     *
     * @return unmodifiable list of the nodes
     */
    public List<Node> getNodes() {
        return this.nodes;
    }
    //
    /**
     * Returns the number of molecules of the network, including those without scaffold, the reference of the shares.
     *
     * @return number of molecules
     */
    public int getNumberOfMolecules() {
        return this.moleculeCounts.getNumberOfMolecules();
    }
    //
    /**
     * Returns the indices of the molecules without scaffold (acyclic).
     *
     * @return new array of the indices in ascending order
     */
    public int[] getAcyclicMoleculeIndices() {
        return this.moleculeCounts.getAcyclicMoleculeIndices();
    }
    //
    /**
     * Returns the indices of the molecules whose scaffolds could not be determined or are all invalid.
     *
     * @return new array of the indices in ascending order
     */
    public int[] getMoleculeIndicesWithoutValidScaffold() {
        return this.moleculeCounts.getMoleculeIndicesWithoutValidScaffold();
    }
    //
    /**
     * Returns the indices of the molecules left out because they have more rings than the limit of the molecules (see
     * {@link ScaffoldGraphCalculator#countRings(de.unijena.cheminf.mortar.model.data.MoleculeDataModel)}); like the
     * molecules without valid scaffold, they count for the number of molecules but are not part of any scaffold.
     *
     * @return new array of the indices in ascending order
     */
    public int[] getLeftOutMoleculeIndices() {
        return this.moleculeCounts.getLeftOutMoleculeIndices();
    }
    //
    /**
     * Returns the indices of the molecules that contribute only their scaffold tree chain instead of their network
     * because they have too many rings.
     *
     * @return new array of the indices in ascending order
     */
    public int[] getReducedMoleculeIndices() {
        return this.moleculeCounts.getReducedMoleculeIndices();
    }
    //
    /**
     * Returns the indices of the molecules that contribute only their scaffold tree chain instead of their network
     * because their network could not be enumerated.
     *
     * @return new array of the indices in ascending order
     */
    public int[] getFailedMoleculeIndices() {
        return this.moleculeCounts.getFailedMoleculeIndices();
    }
    //
    /**
     * Returns the number of unique scaffolds left out because they are invalid (see {@link ScaffoldValidity}).
     *
     * @return number of invalid scaffolds
     */
    public int getNumberOfInvalidScaffolds() {
        return this.moleculeCounts.getNumberOfInvalidScaffolds();
    }
    //
    /**
     * Returns the number of scaffolds of the whole network, also of a reduced one.
     *
     * @return number of scaffolds
     */
    public int getNumberOfScaffolds() {
        return this.numberOfScaffolds;
    }
    //
    /**
     * Returns the number of edges (scaffold to parent) of the whole network, also of a reduced one.
     *
     * @return number of edges
     */
    public int getNumberOfEdges() {
        return this.numberOfEdges;
    }
    //
    /**
     * Returns the minimum number of molecules of the kept scaffolds, 1 for the whole network.
     *
     * @return minimum number of molecules
     */
    public int getMinimum() {
        return this.minimum;
    }
    //
    /**
     * Returns the number of scaffolds contained in at least the minimum number of molecules; more than the number of
     * nodes if the node limit applies.
     *
     * @return number of scaffolds at the minimum
     */
    public int getNumberOfScaffoldsAtMinimum() {
        return this.numberOfScaffoldsAtMinimum;
    }
    //
    /**
     * Returns whether the node limit of {@link #selectFrequent(int, int, int)} left out scaffolds that reach the minimum.
     *
     * @return true if the node limit applies
     */
    public boolean isNodeLimitApplied() {
        return this.nodes.size() < this.numberOfScaffoldsAtMinimum;
    }
    //
    /**
     * Returns the number of children (scaffolds with one ring more that contain it) of the node with the given index that
     * belong to the network this one was reduced from, i.e. the whole network or the network of one scaffold, but are not
     * part of this one because {@link #selectFrequent(int, int, int)} left them out: they have fewer molecules than the
     * minimum or are beyond the node limit. Children of an ancestor outside the network of one scaffold are not counted.
     *
     * @param aNodeIndex index of the node
     * @return number of hidden children, 0 for the whole network and the unreduced network of one scaffold
     * @throws IndexOutOfBoundsException if the index is not the index of a node
     */
    public int getNumberOfHiddenChildren(int aNodeIndex) throws IndexOutOfBoundsException {
        Objects.checkIndex(aNodeIndex, this.nodes.size());
        return this.numbersOfHiddenChildren[aNodeIndex];
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Returns the path from the given node to a root along the most frequent eligible parent of every node.
     *
     * @param aNodeIndex index of the start node, eligible
     * @param anIsEligible whether every node reaches the minimum
     * @param anOrder order of the nodes, the most frequent first
     * @return indices of the nodes of the path, the start node first
     */
    private List<Integer> getMostFrequentPath(int aNodeIndex, boolean[] anIsEligible, Comparator<Integer> anOrder) {
        List<Integer> tmpPath = new ArrayList<>();
        int tmpNode = aNodeIndex;
        while (tmpNode >= 0) {
            tmpPath.add(tmpNode);
            int tmpBest = -1;
            for (int tmpParent : this.nodes.get(tmpNode).parentIndices) {
                if (anIsEligible[tmpParent] && (tmpBest < 0 || anOrder.compare(tmpParent, tmpBest) < 0)) {
                    tmpBest = tmpParent;
                }
            }
            tmpNode = tmpBest;
        }
        return tmpPath;
    }
    //
    /**
     * Returns the nodes reached from the given node by following parents or children, transitively.
     *
     * @param aNodeIndex index of the start node
     * @param anIsUpwards true to follow the parents (ancestors), false to follow the children (descendants)
     * @return indices of the reached nodes in ascending order, without the start node
     */
    private int[] collectReachable(int aNodeIndex, boolean anIsUpwards) {
        boolean[] tmpIsReached = new boolean[this.nodes.size()];
        List<Integer> tmpStack = new ArrayList<>();
        tmpStack.add(aNodeIndex);
        while (!tmpStack.isEmpty()) {
            Node tmpNode = this.nodes.get(tmpStack.removeLast());
            for (int tmpNext : anIsUpwards ? tmpNode.parentIndices : tmpNode.childIndices) {
                if (!tmpIsReached[tmpNext]) {
                    tmpIsReached[tmpNext] = true;
                    tmpStack.add(tmpNext);
                }
            }
        }
        tmpIsReached[aNodeIndex] = false;
        return IntStream.range(0, tmpIsReached.length).filter(i -> tmpIsReached[i]).toArray();
    }
    //
    /**
     * Returns the kept nodes with their parents and children among the kept nodes, re-indexed in the order of the nodes.
     *
     * @param anIsKept whether every node is kept
     * @return kept nodes in their order
     */
    private List<Node> selectInduced(boolean[] anIsKept) {
        int[] tmpNewIndexOfOld = GraphSelectionUtil.getNewIndices(anIsKept);
        List<Node> tmpKeptList = new ArrayList<>();
        for (int i = 0; i < this.nodes.size(); i++) {
            if (!anIsKept[i]) {
                continue;
            }
            Node tmpNode = this.nodes.get(i);
            tmpKeptList.add(new Node(tmpNode.smiles(), tmpNode.numberOfRings(), GraphSelectionUtil.reindex(tmpNode.parentIndices, tmpNewIndexOfOld),
                    GraphSelectionUtil.reindex(tmpNode.childIndices, tmpNewIndexOfOld), tmpNode.moleculeIndices));
        }
        return tmpKeptList;
    }
    //
    /**
     * Returns the number of hidden children of every kept node: its children in this network that are not kept, added to
     * the number it has in this network.
     *
     * @param anIsKept whether every node is kept
     * @return number of hidden children of every kept node, in the order of the kept nodes
     */
    private int[] countHiddenChildren(boolean[] anIsKept) {
        return IntStream.range(0, this.nodes.size()).filter(i -> anIsKept[i]).map(i -> this.numbersOfHiddenChildren[i]
                + (int) Arrays.stream(this.nodes.get(i).childIndices).filter(aChild -> !anIsKept[aChild]).count()).toArray();
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Adds the eligible children of a kept node that are not queued yet to the queue of the available nodes.
     *
     * @param aNode kept node
     * @param anIsEligible whether every node reaches the minimum
     * @param anIsQueued whether every node was queued or kept already; changed
     * @param aQueue queue of the available nodes; changed
     */
    private static void queueChildren(Node aNode, boolean[] anIsEligible, boolean[] anIsQueued, PriorityQueue<Integer> aQueue) {
        for (int tmpChild : aNode.childIndices) {
            if (anIsEligible[tmpChild] && !anIsQueued[tmpChild]) {
                aQueue.add(tmpChild);
                anIsQueued[tmpChild] = true;
            }
        }
    }
    //</editor-fold>
}
