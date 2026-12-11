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
import java.util.BitSet;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import java.util.TreeMap;
import java.util.TreeSet;
import java.util.function.Predicate;

/**
 * Builds the merged scaffold tree of a set of molecules (see {@link ScaffoldTree}) from the scaffold tree chain of every
 * molecule, i.e. its scaffold followed by the parent scaffolds under the rules of Schuffenhauer et al. (2007) down to the
 * smallest ring system, as determined by
 * {@link ScaffoldGraphCalculator#getScaffoldTreeChains}:
 * <ol>
 *     <li>Invalid scaffolds (see {@link ScaffoldValidity}) are left out of the chains; the scaffolds before and after an
 *     invalid one become neighbours. A molecule with an empty chain has no scaffold (acyclic), a molecule whose chain is
 *     unknown or contains only invalid scaffolds has no valid scaffold; both are counted, not drawn, as are the molecules
 *     left out because they have more rings than the limit of the molecules (see
 *     {@link ScaffoldGraphCalculator#getLeftOutIndices(List, int)}), whose chains are not used.</li>
 *     <li>The chains are merged by the unique SMILES of the scaffolds; consecutive scaffolds of a chain vote for an edge
 *     from the scaffold to its parent, the last scaffold of a chain for no parent.</li>
 *     <li>Under the rules of Schuffenhauer et al. the parent is a function of the scaffold, so that all votes of a
 *     scaffold should agree. If they do not (e.g. after an invalid scaffold was left out, or for stereoisomers that share
 *     a unique SMILES without stereochemistry), the parent with the most votes is taken, ties broken by a parent before no
 *     parent and then by the smaller unique SMILES, so that the result does not depend on the order of the molecules. A
 *     cycle, impossible since every parent has one ring fewer, would be cut at its scaffold with the smallest unique
 *     SMILES.</li>
 *     <li>A molecule contains its own scaffold and every ancestor of it in the merged tree, so that a parent is contained
 *     in at least as many molecules as each of its children. With disagreeing votes, a molecule follows the chosen parent
 *     from the disagreeing scaffold on, so that a parent with fewer votes can be missing from the tree. Of the 583
 *     molecules of the tutorial data set, no scaffold got different parents.</li>
 * </ol>
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ScaffoldTreeBuilder {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Key of the vote for no parent; a unique SMILES is never empty.
     */
    private static final String NO_PARENT = "";
    //</editor-fold>
    //
    //<editor-fold desc="private record ValidChains" defaultstate="collapsed">
    /**
     * Chains of the molecules without invalid scaffolds.
     *
     * @param chains valid chain of every molecule, null for a molecule without scaffold, without valid scaffold or left
     *               out
     * @param acyclicIndices indices of the molecules without scaffold
     * @param withoutValidIndices indices of the molecules without valid scaffold
     * @param leftOutIndices indices of the left out molecules
     * @param numberOfInvalidScaffolds number of unique invalid scaffolds
     */
    private record ValidChains(List<String[]> chains, List<Integer> acyclicIndices, List<Integer> withoutValidIndices, List<Integer> leftOutIndices,
                               int numberOfInvalidScaffolds) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="private constructor" defaultstate="collapsed">
    /**
     * Private parameter-less constructor.
     * Introduced because javadoc build complained about classes without declared default constructor.
     */
    private ScaffoldTreeBuilder() {
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Builds the whole merged scaffold tree of the given chains without left out molecules, see the class description.
     *
     * @param aChains scaffold tree chain of every molecule, the scaffold of the molecule first, its smallest ring system
     *                last; empty for a molecule without scaffold, null if the scaffolds could not be determined
     * @param anIsValidScaffold tells for a unique SMILES whether the scaffold is valid; asked once per unique scaffold
     * @return whole scaffold tree, minimum 1
     * @throws NullPointerException if the chains or the validity check are null
     */
    public static ScaffoldTree build(String[][] aChains, Predicate<String> anIsValidScaffold) throws NullPointerException {
        return ScaffoldTreeBuilder.build(aChains, new int[0], anIsValidScaffold);
    }
    //
    /**
     * Builds the whole merged scaffold tree of the given chains, see the class description; the given molecules are left
     * out, e.g. since they have more rings than the limit of the molecules: they count for the number of molecules, their
     * chains are not used.
     *
     * @param aChains scaffold tree chain of every molecule, the scaffold of the molecule first, its smallest ring system
     *                last; empty for a molecule without scaffold, null if the scaffolds could not be determined or the
     *                molecule is left out
     * @param aLeftOutIndices indices of the left out molecules, e.g. of {@link ScaffoldGraphCalculator#getLeftOutIndices(List, int)}
     * @param anIsValidScaffold tells for a unique SMILES whether the scaffold is valid; asked once per unique scaffold
     * @return whole scaffold tree, minimum 1
     * @throws NullPointerException if the chains, the indices or the validity check are null
     * @throws IndexOutOfBoundsException if an index of a left out molecule is out of range
     */
    public static ScaffoldTree build(String[][] aChains, int[] aLeftOutIndices, Predicate<String> anIsValidScaffold)
            throws NullPointerException, IndexOutOfBoundsException {
        Objects.requireNonNull(aChains, "aChains is null");
        Objects.requireNonNull(anIsValidScaffold, "anIsValidScaffold is null");
        BitSet tmpIsLeftOut = ScaffoldTreeBuilder.toBitSet(aLeftOutIndices, aChains.length);
        ValidChains tmpValidChains = ScaffoldTreeBuilder.removeInvalidScaffolds(aChains, tmpIsLeftOut, anIsValidScaffold);
        Map<String, String> tmpParentMap = ScaffoldTreeBuilder.chooseParents(tmpValidChains.chains());
        //molecules of every scaffold: its own scaffold and all ancestors
        Map<String, List<Integer>> tmpMoleculesMap = new HashMap<>();
        for (int i = 0; i < tmpValidChains.chains().size(); i++) {
            String[] tmpChain = tmpValidChains.chains().get(i);
            if (tmpChain == null) {
                continue;
            }
            String tmpScaffold = tmpChain[0];
            while (!tmpScaffold.equals(ScaffoldTreeBuilder.NO_PARENT)) {
                tmpMoleculesMap.computeIfAbsent(tmpScaffold, aKey -> new ArrayList<>()).add(i);
                tmpScaffold = tmpParentMap.get(tmpScaffold);
            }
        }
        List<ScaffoldTree.Node> tmpNodeList = new ArrayList<>(tmpMoleculesMap.size());
        int tmpNumberOfTrees = ScaffoldTreeBuilder.createNodesInPreorder(tmpMoleculesMap, tmpParentMap, tmpNodeList);
        MoleculeCounts tmpCounts = new MoleculeCounts(aChains.length, ScaffoldTreeBuilder.toArray(tmpValidChains.acyclicIndices()),
                ScaffoldTreeBuilder.toArray(tmpValidChains.withoutValidIndices()), ScaffoldTreeBuilder.toArray(tmpValidChains.leftOutIndices()),
                new int[0], new int[0], tmpValidChains.numberOfInvalidScaffolds());
        return new ScaffoldTree(tmpNodeList, tmpCounts, tmpNodeList.size(), tmpNumberOfTrees, 1, tmpNodeList.size());
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private static methods" defaultstate="collapsed">
    /**
     * Returns the given indices as bit set.
     *
     * @param anIndices indices of molecules
     * @param aNumberOfMolecules number of molecules
     * @return new bit set of the indices
     * @throws NullPointerException if the indices are null
     * @throws IndexOutOfBoundsException if an index is out of range
     */
    static BitSet toBitSet(int[] anIndices, int aNumberOfMolecules) throws NullPointerException, IndexOutOfBoundsException {
        Objects.requireNonNull(anIndices, "anIndices is null");
        BitSet tmpBitSet = new BitSet(aNumberOfMolecules);
        for (int tmpIndex : anIndices) {
            Objects.checkIndex(tmpIndex, aNumberOfMolecules);
            tmpBitSet.set(tmpIndex);
        }
        return tmpBitSet;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Leaves the invalid scaffolds out of the chains and sorts out the left out molecules and the molecules without
     * (valid) scaffold.
     *
     * @param aChains scaffold tree chain of every molecule
     * @param anIsLeftOut left out molecules, whose chains are not used
     * @param anIsValidScaffold validity check, asked once per unique scaffold
     * @return valid chains and the molecules without (valid) scaffold
     */
    private static ValidChains removeInvalidScaffolds(String[][] aChains, BitSet anIsLeftOut, Predicate<String> anIsValidScaffold) {
        Map<String, Boolean> tmpIsValidMap = new HashMap<>();
        Set<String> tmpInvalidSet = new HashSet<>();
        List<Integer> tmpAcyclicList = new ArrayList<>();
        List<Integer> tmpWithoutValidList = new ArrayList<>();
        List<Integer> tmpLeftOutList = new ArrayList<>();
        List<String[]> tmpValidChains = new ArrayList<>(aChains.length);
        for (int i = 0; i < aChains.length; i++) {
            tmpValidChains.add(null);
            if (anIsLeftOut.get(i)) {
                tmpLeftOutList.add(i);
                continue;
            }
            if (aChains[i] == null) {
                tmpWithoutValidList.add(i);
                continue;
            }
            if (aChains[i].length == 0) {
                tmpAcyclicList.add(i);
                continue;
            }
            List<String> tmpValidList = new ArrayList<>(aChains[i].length);
            for (String tmpSmiles : aChains[i]) {
                if (tmpIsValidMap.computeIfAbsent(tmpSmiles, anIsValidScaffold::test)) {
                    tmpValidList.add(tmpSmiles);
                } else {
                    tmpInvalidSet.add(tmpSmiles);
                }
            }
            if (tmpValidList.isEmpty()) {
                tmpWithoutValidList.add(i);
            } else {
                tmpValidChains.set(i, tmpValidList.toArray(new String[0]));
            }
        }
        return new ValidChains(tmpValidChains, tmpAcyclicList, tmpWithoutValidList, tmpLeftOutList, tmpInvalidSet.size());
    }
    //
    /**
     * Chooses the parent of every scaffold by the votes of the chains and cuts cycles, see the class description.
     *
     * @param aValidChains valid chain of every molecule, null for a molecule without valid scaffold
     * @return chosen parent of every scaffold, {@link #NO_PARENT} for none
     */
    private static Map<String, String> chooseParents(List<String[]> aValidChains) {
        //votes for the parent of every scaffold, sorted for a result independent of the order of the molecules
        Map<String, Map<String, Integer>> tmpVotesMap = new TreeMap<>();
        for (String[] tmpChain : aValidChains) {
            if (tmpChain == null) {
                continue;
            }
            for (int j = 0; j < tmpChain.length; j++) {
                String tmpParent = j + 1 < tmpChain.length ? tmpChain[j + 1] : ScaffoldTreeBuilder.NO_PARENT;
                tmpVotesMap.computeIfAbsent(tmpChain[j], aKey -> new TreeMap<>()).merge(tmpParent, 1, Integer::sum);
            }
        }
        Map<String, String> tmpParentMap = new HashMap<>();
        for (Map.Entry<String, Map<String, Integer>> tmpEntry : tmpVotesMap.entrySet()) {
            tmpParentMap.put(tmpEntry.getKey(), ScaffoldTreeBuilder.chooseParent(tmpEntry.getValue()));
        }
        ScaffoldTreeBuilder.cutCycles(tmpVotesMap.keySet(), tmpParentMap);
        return tmpParentMap;
    }
    //
    /**
     * Creates the nodes in preorder: the roots and the children of every node ordered by their number of molecules, the
     * most frequent first, ties by the unique SMILES.
     *
     * @param aMoleculesMap molecules of every scaffold of the tree
     * @param aParentMap chosen parent of every scaffold
     * @param aNodeList list to which the nodes are added
     * @return number of roots
     */
    private static int createNodesInPreorder(Map<String, List<Integer>> aMoleculesMap, Map<String, String> aParentMap,
                                             List<ScaffoldTree.Node> aNodeList) {
        Comparator<String> tmpFrequencyOrder = Comparator.comparingInt((String aSmiles) -> -aMoleculesMap.get(aSmiles).size())
                .thenComparing(Comparator.naturalOrder());
        Map<String, List<String>> tmpChildrenMap = new HashMap<>();
        List<String> tmpRootList = new ArrayList<>();
        for (String tmpSmiles : new TreeSet<>(aMoleculesMap.keySet())) {
            String tmpParent = aParentMap.get(tmpSmiles);
            if (tmpParent.equals(ScaffoldTreeBuilder.NO_PARENT)) {
                tmpRootList.add(tmpSmiles);
            } else {
                tmpChildrenMap.computeIfAbsent(tmpParent, aKey -> new ArrayList<>()).add(tmpSmiles);
            }
        }
        tmpRootList.sort(tmpFrequencyOrder);
        tmpChildrenMap.values().forEach(aList -> aList.sort(tmpFrequencyOrder));
        //preorder: indices first, then the nodes with their child indices
        List<String> tmpOrderList = new ArrayList<>(aMoleculesMap.size());
        Map<String, Integer> tmpDepthMap = new HashMap<>();
        List<String> tmpStack = new ArrayList<>();
        for (int r = tmpRootList.size() - 1; r >= 0; r--) {
            tmpStack.add(tmpRootList.get(r));
            tmpDepthMap.put(tmpRootList.get(r), 0);
        }
        while (!tmpStack.isEmpty()) {
            String tmpSmiles = tmpStack.removeLast();
            tmpOrderList.add(tmpSmiles);
            List<String> tmpChildren = tmpChildrenMap.getOrDefault(tmpSmiles, List.of());
            for (int c = tmpChildren.size() - 1; c >= 0; c--) {
                tmpStack.add(tmpChildren.get(c));
                tmpDepthMap.put(tmpChildren.get(c), tmpDepthMap.get(tmpSmiles) + 1);
            }
        }
        Map<String, Integer> tmpIndexMap = new HashMap<>();
        for (int i = 0; i < tmpOrderList.size(); i++) {
            tmpIndexMap.put(tmpOrderList.get(i), i);
        }
        for (String tmpSmiles : tmpOrderList) {
            String tmpParent = aParentMap.get(tmpSmiles);
            int[] tmpChildIndices = tmpChildrenMap.getOrDefault(tmpSmiles, List.of()).stream().mapToInt(tmpIndexMap::get).toArray();
            int[] tmpMoleculeIndices = aMoleculesMap.get(tmpSmiles).stream().mapToInt(Integer::intValue).sorted().toArray();
            aNodeList.add(new ScaffoldTree.Node(tmpSmiles, tmpParent.equals(ScaffoldTreeBuilder.NO_PARENT) ? -1 : tmpIndexMap.get(tmpParent),
                    tmpChildIndices, tmpDepthMap.get(tmpSmiles), tmpMoleculeIndices));
        }
        return tmpRootList.size();
    }
    //
    /**
     * Returns the parent with the most votes; ties are broken by a parent before no parent and then by the smaller
     * unique SMILES.
     *
     * @param aVotesMap number of votes of every parent, {@link #NO_PARENT} for no parent, sorted by the unique SMILES
     * @return chosen parent, {@link #NO_PARENT} for none
     */
    private static String chooseParent(Map<String, Integer> aVotesMap) {
        String tmpChosen = null;
        int tmpMostVotes = 0;
        for (Map.Entry<String, Integer> tmpEntry : aVotesMap.entrySet()) {
            //the map is sorted, so that no parent (the empty key) comes first and is replaced by a parent with as many votes
            boolean tmpIsBetter = tmpEntry.getValue() > tmpMostVotes
                    || tmpEntry.getValue() == tmpMostVotes && ScaffoldTreeBuilder.NO_PARENT.equals(tmpChosen);
            if (tmpIsBetter) {
                tmpChosen = tmpEntry.getKey();
                tmpMostVotes = tmpEntry.getValue();
            }
        }
        return tmpChosen;
    }
    //
    /**
     * Cuts every cycle of the chosen parents at its scaffold with the smallest unique SMILES, which then has no parent.
     *
     * @param aSortedScaffoldSet all scaffolds in ascending order of their unique SMILES
     * @param aParentMap chosen parent of every scaffold, {@link #NO_PARENT} for none; changed
     */
    private static void cutCycles(Set<String> aSortedScaffoldSet, Map<String, String> aParentMap) {
        for (String tmpStart : aSortedScaffoldSet) {
            Set<String> tmpVisitedSet = new HashSet<>();
            String tmpCurrent = aParentMap.get(tmpStart);
            while (!tmpCurrent.equals(ScaffoldTreeBuilder.NO_PARENT) && tmpVisitedSet.add(tmpCurrent)) {
                if (tmpCurrent.equals(tmpStart)) {
                    aParentMap.put(tmpStart, ScaffoldTreeBuilder.NO_PARENT);
                    break;
                }
                tmpCurrent = aParentMap.get(tmpCurrent);
            }
        }
    }
    //
    /**
     * Converts a list of integers into an array.
     *
     * @param aList list
     * @return new array in the order of the list
     */
    private static int[] toArray(List<Integer> aList) {
        return aList.stream().mapToInt(Integer::intValue).toArray();
    }
    //</editor-fold>
}
