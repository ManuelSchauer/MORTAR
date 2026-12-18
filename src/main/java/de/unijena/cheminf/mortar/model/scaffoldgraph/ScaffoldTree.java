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
import java.util.stream.IntStream;

/**
 * Merged scaffold tree (a forest) of a set of molecules, built by {@link ScaffoldTreeBuilder}: every node is a unique
 * scaffold, its parent the scaffold with one ring fewer under the rules of Schuffenhauer et al. (2007), the roots are the
 * smallest ring systems. A molecule contains every scaffold on the path from its own scaffold to its root, so that a
 * parent is contained in at least as many molecules as each of its children.
 * <p>
 * The nodes are kept in preorder: the roots and the children of every node ordered by the number of molecules that
 * contain them, the most frequent first (ties by the unique SMILES), each node followed by its subtree. The molecules
 * without scaffold (acyclic), those without a valid scaffold and those left out because they have more rings than the
 * limit of the molecules are not part of the tree, but counted. The whole tree
 * is reduced for the display by {@link #selectFrequent(int, int, int)}, which keeps it connected; the tree of one
 * scaffold, i.e. the one tree of the forest that contains it, is selected by {@link #selectTreeOf(int)}. A reduced tree
 * keeps for every node the number of its children that the reduction left out (see
 * {@link #getNumberOfHiddenChildren(int)}). Instances are immutable; the arrays of the nodes are copied when they are
 * handed out.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ScaffoldTree {
    //<editor-fold desc="public record Node" defaultstate="collapsed">
    /**
     * One scaffold of the tree. The arrays are copied when the node is created and when they are returned.
     *
     * @param smiles unique SMILES of the scaffold
     * @param parentIndex index of the parent scaffold (one ring fewer) in the node list, -1 for a root
     * @param childIndices indices of the child scaffolds in the node list, the most frequent first
     * @param depth number of ancestors in the whole tree, 0 for a root
     * @param moleculeIndices indices of the molecules that contain the scaffold in the molecule list of the tree, in
     *                        ascending order
     */
    public record Node(String smiles, int parentIndex, int[] childIndices, int depth, int[] moleculeIndices) {
        /**
         * Constructor, copies the arrays.
         *
         * @param smiles unique SMILES of the scaffold
         * @param parentIndex index of the parent scaffold, -1 for a root
         * @param childIndices indices of the child scaffolds
         * @param depth number of ancestors in the whole tree
         * @param moleculeIndices indices of the molecules that contain the scaffold
         * @throws NullPointerException if the SMILES or an array is null
         */
        public Node {
            Objects.requireNonNull(smiles, "smiles is null");
            childIndices = Objects.requireNonNull(childIndices, "childIndices is null").clone();
            moleculeIndices = Objects.requireNonNull(moleculeIndices, "moleculeIndices is null").clone();
        }
        //
        /**
         * Returns the indices of the child scaffolds.
         *
         * @return new array of the child indices, the most frequent first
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
         * Returns whether the scaffold is a root, i.e. a smallest ring system without parent.
         *
         * @return true for a root
         */
        public boolean isRoot() {
            return this.parentIndex < 0;
        }
        //
        @Override
        public boolean equals(Object anObject) {
            return anObject instanceof Node tmpNode && this.smiles.equals(tmpNode.smiles) && this.parentIndex == tmpNode.parentIndex
                    && this.depth == tmpNode.depth && Arrays.equals(this.childIndices, tmpNode.childIndices)
                    && Arrays.equals(this.moleculeIndices, tmpNode.moleculeIndices);
        }
        //
        @Override
        public int hashCode() {
            return Objects.hash(this.smiles, this.parentIndex, this.depth, Arrays.hashCode(this.childIndices), Arrays.hashCode(this.moleculeIndices));
        }
        //
        @Override
        public String toString() {
            return "Node[smiles=" + this.smiles + ", parentIndex=" + this.parentIndex + ", childIndices=" + Arrays.toString(this.childIndices)
                    + ", depth=" + this.depth + ", moleculeIndices=" + Arrays.toString(this.moleculeIndices) + "]";
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="private final class variables" defaultstate="collapsed">
    /**
     * Nodes in preorder, unmodifiable.
     */
    private final List<Node> nodes;
    /**
     * Molecules of the whole tree that are not part of it.
     */
    private final MoleculeCounts moleculeCounts;
    /**
     * Number of scaffolds of the whole tree.
     */
    private final int numberOfScaffolds;
    /**
     * Number of roots (trees) of the whole tree.
     */
    private final int numberOfTrees;
    /**
     * Minimum number of molecules of the kept scaffolds, 1 for the whole tree.
     */
    private final int minimum;
    /**
     * Number of scaffolds of the whole tree contained in at least the minimum number of molecules.
     */
    private final int numberOfScaffoldsAtMinimum;
    /**
     * Number of children of every node that are part of the whole tree but were left out by
     * {@link #selectFrequent(int, int, int)}, in the order of the nodes; all 0 for the whole tree.
     */
    private final int[] numbersOfHiddenChildren;
    //</editor-fold>
    //
    //<editor-fold desc="constructor" defaultstate="collapsed">
    /**
     * Constructor, used by {@link ScaffoldTreeBuilder} for the whole tree.
     *
     * @param aNodeList nodes in preorder
     * @param aMoleculeCounts molecules of the whole tree that are not part of it
     * @param aNumberOfScaffolds number of scaffolds of the whole tree
     * @param aNumberOfTrees number of roots of the whole tree
     * @param aMinimum minimum number of molecules of the kept scaffolds
     * @param aNumberOfScaffoldsAtMinimum number of scaffolds in at least the minimum number of molecules
     */
    ScaffoldTree(List<Node> aNodeList, MoleculeCounts aMoleculeCounts, int aNumberOfScaffolds, int aNumberOfTrees, int aMinimum,
                 int aNumberOfScaffoldsAtMinimum) {
        this(aNodeList, aMoleculeCounts, aNumberOfScaffolds, aNumberOfTrees, aMinimum, aNumberOfScaffoldsAtMinimum,
                new int[Objects.requireNonNull(aNodeList, "aNodeList is null").size()]);
    }
    //
    /**
     * Constructor of a reduced tree, used by the selections.
     *
     * @param aNodeList nodes in preorder
     * @param aMoleculeCounts molecules of the whole tree that are not part of it
     * @param aNumberOfScaffolds number of scaffolds of the whole tree
     * @param aNumberOfTrees number of roots of the whole tree
     * @param aMinimum minimum number of molecules of the kept scaffolds
     * @param aNumberOfScaffoldsAtMinimum number of scaffolds in at least the minimum number of molecules
     * @param aNumbersOfHiddenChildren number of left out children of every node, in the order of the nodes; copied
     * @throws IllegalArgumentException if the number of hidden children is not given for every node
     */
    ScaffoldTree(List<Node> aNodeList, MoleculeCounts aMoleculeCounts, int aNumberOfScaffolds, int aNumberOfTrees, int aMinimum,
                 int aNumberOfScaffoldsAtMinimum, int[] aNumbersOfHiddenChildren) throws IllegalArgumentException {
        this.nodes = List.copyOf(Objects.requireNonNull(aNodeList, "aNodeList is null"));
        this.moleculeCounts = Objects.requireNonNull(aMoleculeCounts, "aMoleculeCounts is null");
        this.numberOfScaffolds = aNumberOfScaffolds;
        this.numberOfTrees = aNumberOfTrees;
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
     * Returns the reduced tree for the display, see {@link #selectFrequent(int, int, int)} without a required node.
     *
     * @param aMinimum minimum number of molecules that contain a kept scaffold, at least 1
     * @param aNodeLimit maximum number of kept scaffolds, at least 1
     * @return reduced tree, with the kept nodes in preorder
     * @throws IllegalArgumentException if the minimum or the limit is smaller than 1
     */
    public ScaffoldTree selectFrequent(int aMinimum, int aNodeLimit) throws IllegalArgumentException {
        return this.selectFrequent(aMinimum, aNodeLimit, -1);
    }
    //
    /**
     * Returns the reduced tree for the display: the scaffolds contained in at least the given number of molecules and,
     * if these are more than the given limit, only the most frequent of them (ties: the smaller depth, then the
     * preorder), so that the parent of every kept scaffold is kept as well and the tree stays connected. A required
     * node that reaches the minimum, e.g. the scaffold of a shown tree of one scaffold, is kept first with its path of
     * ancestors up to its root, which all reach the minimum, so that the limit cannot leave it out; the other scaffolds
     * follow in the order above until the limit is reached. If the path has more nodes than the limit, i.e. the depth
     * of the required node is not smaller than the limit, only the required node and its nearest ancestors are kept, as
     * many as the limit allows, and nothing else: the required node is shown rather than the root of its tree, and the
     * topmost kept ancestor becomes a root of the reduced tree, although its parent reaches the minimum. To be called
     * on the whole tree or the tree of one scaffold; the counts of the whole tree are kept. Every kept scaffold gets
     * the number of its children that are left out, i.e. that do not reach the minimum or are beyond the limit (see
     * {@link #getNumberOfHiddenChildren(int)}), added to the number it has in this tree.
     *
     * @param aMinimum minimum number of molecules that contain a kept scaffold, at least 1
     * @param aNodeLimit maximum number of kept scaffolds, at least 1
     * @param aRequiredIndex index of a node to keep, -1 for none
     * @return reduced tree, with the kept nodes in preorder
     * @throws IllegalArgumentException if the minimum or the limit is smaller than 1
     * @throws IndexOutOfBoundsException if the required index is neither -1 nor the index of a node
     */
    public ScaffoldTree selectFrequent(int aMinimum, int aNodeLimit, int aRequiredIndex) throws IllegalArgumentException, IndexOutOfBoundsException {
        if (aMinimum < 1 || aNodeLimit < 1) {
            throw new IllegalArgumentException("Minimum and node limit must be at least 1.");
        }
        if (aRequiredIndex != -1) {
            Objects.checkIndex(aRequiredIndex, this.nodes.size());
        }
        List<Integer> tmpEligibleList = new ArrayList<>(this.nodes.size());
        for (int i = 0; i < this.nodes.size(); i++) {
            if (this.nodes.get(i).getNumberOfMolecules() >= aMinimum) {
                tmpEligibleList.add(i);
            }
        }
        boolean[] tmpIsKept = new boolean[this.nodes.size()];
        int tmpCount = 0;
        if (aRequiredIndex >= 0 && this.nodes.get(aRequiredIndex).getNumberOfMolecules() >= aMinimum) {
            //the required node first, then its nearest ancestors, so that a limit shorter than the path cuts it at the root
            // end; every ancestor has at least as many molecules and therefore reaches the minimum as well
            for (int tmpNode = aRequiredIndex; tmpNode >= 0 && tmpCount < aNodeLimit; tmpNode = this.nodes.get(tmpNode).parentIndex()) {
                tmpIsKept[tmpNode] = true;
                tmpCount++;
            }
        }
        //a parent is contained in at least as many molecules as its child and has a smaller depth, so that it comes first
        // and is kept before its child; a complete path of the required node is closed under parents as well
        tmpEligibleList.sort(Comparator.comparingInt((Integer anIndex) -> -this.nodes.get(anIndex).getNumberOfMolecules())
                .thenComparingInt(anIndex -> this.nodes.get(anIndex).depth()).thenComparingInt(anIndex -> anIndex));
        for (int i = 0; i < tmpEligibleList.size() && tmpCount < aNodeLimit; i++) {
            if (!tmpIsKept[tmpEligibleList.get(i)]) {
                tmpIsKept[tmpEligibleList.get(i)] = true;
                tmpCount++;
            }
        }
        return this.selectKept(tmpIsKept, aMinimum, tmpEligibleList.size());
    }
    //
    /**
     * Returns the tree of one scaffold: the one tree of the forest that contains the node with the given index, i.e.
     * the root of the node and all descendants of this root, complete, not only the path of the node and its subtree.
     * The nodes keep their preorder, depths, molecules and numbers of molecules, so that they are not recounted; the
     * counts of this tree (molecules, scaffolds, trees, molecules without scaffold) are kept as well. The result has
     * the minimum 1 and can be reduced for the display by {@link #selectFrequent(int, int, int)}. To be called on the
     * whole tree, so that the tree of the scaffold is complete. The selection itself hides nothing, since every child
     * of a kept node is kept; the kept nodes keep their numbers of hidden children of this tree.
     *
     * @param aNodeIndex index of the node in this tree
     * @return tree of the scaffold, with its nodes in preorder
     * @throws IndexOutOfBoundsException if the index is not the index of a node
     */
    public ScaffoldTree selectTreeOf(int aNodeIndex) throws IndexOutOfBoundsException {
        int tmpRoot = this.getRootIndex(aNodeIndex);
        boolean[] tmpIsKept = new boolean[this.nodes.size()];
        tmpIsKept[tmpRoot] = true;
        //preorder: the descendants of a node directly follow it, so that the tree of the root ends at the next node whose
        // parent is not kept
        for (int i = tmpRoot + 1; i < this.nodes.size() && this.nodes.get(i).parentIndex() >= 0 && tmpIsKept[this.nodes.get(i).parentIndex()]; i++) {
            tmpIsKept[i] = true;
        }
        int tmpNumberOfKept = (int) IntStream.range(0, tmpIsKept.length).filter(i -> tmpIsKept[i]).count();
        return this.selectKept(tmpIsKept, 1, tmpNumberOfKept);
    }
    //
    /**
     * Returns the root of the tree that contains the node with the given index, i.e. the last node reached from it by
     * following parents.
     *
     * @param aNodeIndex index of the node
     * @return index of the root, the given index for a root
     * @throws IndexOutOfBoundsException if the index is not the index of a node
     */
    public int getRootIndex(int aNodeIndex) throws IndexOutOfBoundsException {
        Objects.checkIndex(aNodeIndex, this.nodes.size());
        int tmpNode = aNodeIndex;
        while (this.nodes.get(tmpNode).parentIndex() >= 0) {
            tmpNode = this.nodes.get(tmpNode).parentIndex();
        }
        return tmpNode;
    }
    //
    /**
     * Returns the index of the node with the given unique SMILES.
     *
     * @param aSmiles unique SMILES of a scaffold
     * @return index of its node, -1 if the tree has no such node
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
     * that the tree is not empty; 1 if the tree has no more scaffolds than the given number.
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
     * Returns the parent index of every node, -1 for a root, e.g. for the layout (see {@link LayeredTreeLayout}).
     *
     * @return new array of the parent indices in the order of the nodes
     */
    public int[] getParentIndices() {
        return this.nodes.stream().mapToInt(Node::parentIndex).toArray();
    }
    //
    /**
     * Returns the nodes in preorder (see the class description).
     *
     * @return unmodifiable list of the nodes
     */
    public List<Node> getNodes() {
        return this.nodes;
    }
    //
    /**
     * Returns the number of molecules of the tree, including those without scaffold, the reference of the shares.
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
     * Returns the number of unique scaffolds left out because they are invalid (see {@link ScaffoldValidity}).
     *
     * @return number of invalid scaffolds
     */
    public int getNumberOfInvalidScaffolds() {
        return this.moleculeCounts.getNumberOfInvalidScaffolds();
    }
    //
    /**
     * Returns the number of scaffolds of the whole tree, also of a reduced one.
     *
     * @return number of scaffolds
     */
    public int getNumberOfScaffolds() {
        return this.numberOfScaffolds;
    }
    //
    /**
     * Returns the number of roots, i.e. of separate trees, of the whole tree, also of a reduced one.
     *
     * @return number of trees
     */
    public int getNumberOfTrees() {
        return this.numberOfTrees;
    }
    //
    /**
     * Returns the minimum number of molecules of the kept scaffolds, 1 for the whole tree.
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
     * Returns whether the node limit of {@link #selectFrequent(int, int, int)} left out scaffolds that reach the
     * minimum.
     *
     * @return true if the node limit applies
     */
    public boolean isNodeLimitApplied() {
        return this.nodes.size() < this.numberOfScaffoldsAtMinimum;
    }
    //
    /**
     * Returns the number of children (scaffolds with one ring more whose parent it is) of the node with the given index
     * that belong to the whole tree but are not part of this one because {@link #selectFrequent(int, int, int)} left
     * them out: they have fewer molecules than the minimum or are beyond the node limit.
     *
     * @param aNodeIndex index of the node
     * @return number of hidden children, 0 for the whole tree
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
     * Returns the tree of the kept nodes in preorder, re-indexed, with the counts of the whole tree: a kept node whose
     * parent is not kept becomes a root of the result. Every kept node gets the number of its children that are not
     * kept added to the number of hidden children it has in this tree.
     *
     * @param anIsKept whether every node is kept
     * @param aMinimum minimum number of molecules of the kept scaffolds
     * @param aNumberOfScaffoldsAtMinimum number of scaffolds in at least the minimum number of molecules
     * @return tree of the kept nodes
     */
    private ScaffoldTree selectKept(boolean[] anIsKept, int aMinimum, int aNumberOfScaffoldsAtMinimum) {
        int[] tmpNewIndexOfOld = GraphSelectionUtil.getNewIndices(anIsKept);
        List<Node> tmpKeptList = new ArrayList<>();
        for (int i = 0; i < this.nodes.size(); i++) {
            if (!anIsKept[i]) {
                continue;
            }
            Node tmpNode = this.nodes.get(i);
            int tmpParent = tmpNode.parentIndex() < 0 ? -1 : tmpNewIndexOfOld[tmpNode.parentIndex()];
            tmpKeptList.add(new Node(tmpNode.smiles(), tmpParent, GraphSelectionUtil.reindex(tmpNode.childIndices, tmpNewIndexOfOld),
                    tmpNode.depth(), tmpNode.moleculeIndices));
        }
        int[] tmpHidden = IntStream.range(0, this.nodes.size()).filter(i -> anIsKept[i]).map(i -> this.numbersOfHiddenChildren[i]
                + (int) Arrays.stream(this.nodes.get(i).childIndices).filter(aChild -> !anIsKept[aChild]).count()).toArray();
        return new ScaffoldTree(tmpKeptList, this.moleculeCounts, this.numberOfScaffolds, this.numberOfTrees, aMinimum, aNumberOfScaffoldsAtMinimum,
                tmpHidden);
    }
    //</editor-fold>
}
