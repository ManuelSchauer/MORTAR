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
import java.util.BitSet;
import java.util.Collection;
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
 * Builds the merged scaffold network of a set of molecules (see {@link ScaffoldNetwork}) from the scaffold network of
 * every molecule, i.e. its scaffold and all parent scaffolds that arise by removing one terminal ring at a time in every
 * possible way, as determined by
 * {@link ScaffoldGraphCalculator#getScaffoldNetworks}:
 * <ol>
 *     <li>Invalid scaffolds are left out like in the scaffold tree; the children of an invalid scaffold get its valid
 *     parents (through further invalid ones) instead. A molecule with an empty network has no scaffold (acyclic), a
 *     molecule whose network is unknown or contains only invalid scaffolds has no valid scaffold; both are counted, not
 *     drawn. A molecule whose network was reduced to its scaffold tree chain (too many rings, or the enumeration failed)
 *     is counted as well, as is a molecule left out because it has more rings than the limit of the molecules (see
 *     {@link ScaffoldGraphCalculator#getLeftOutIndices(List, int)}), whose network is not used.</li>
 *     <li>The networks are merged by the unique SMILES of the scaffolds; a scaffold gets every parent that one of the
 *     molecules gives it. Every parent has fewer rings than its child (see {@link #countRings(String)}); an edge that
 *     does not, impossible by construction, is left out.</li>
 *     <li>A molecule counts for every scaffold of its own network. Since the parents of a scaffold depend only on the
 *     scaffold, a parent is contained in at least as many molecules as its child, except for parents missing from the
 *     reduced molecules.</li>
 * </ol>
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ScaffoldNetworkBuilder {
    //<editor-fold desc="public enum Reduction" defaultstate="collapsed">
    /**
     * Whether and why the network of a molecule is only its scaffold tree chain.
     */
    public enum Reduction {
        /**
         * The network is complete.
         */
        NONE,
        /**
         * The scaffold of the molecule has more rings than the limit of the enumeration.
         */
        RING_LIMIT,
        /**
         * The enumeration of the network failed.
         */
        ENUMERATION_FAILED
    }
    //</editor-fold>
    //
    //<editor-fold desc="public record MoleculeNetwork" defaultstate="collapsed">
    /**
     * Scaffold network of one molecule. The arrays are copied when the network is created and when they are returned.
     *
     * @param scaffolds unique SMILES of the scaffolds of the molecule without duplicates, its own scaffold first; empty
     *                  for a molecule without scaffold
     * @param parentIndices indices of the parents of every scaffold in the scaffold array, i.e. of the scaffolds that
     *                      arise by removing one terminal ring
     * @param reduction whether and why the network is only the scaffold tree chain of the molecule
     */
    public record MoleculeNetwork(String[] scaffolds, int[][] parentIndices, Reduction reduction) {
        /**
         * Constructor, checks that every scaffold has its parent indices and copies the arrays.
         *
         * @param scaffolds unique SMILES of the scaffolds, the own scaffold first
         * @param parentIndices parent indices of every scaffold
         * @param reduction whether and why the network is only the scaffold tree chain
         * @throws NullPointerException if a parameter is null
         * @throws IllegalArgumentException if the arrays differ in length or a parent index is out of range
         */
        public MoleculeNetwork {
            Objects.requireNonNull(scaffolds, "scaffolds is null");
            Objects.requireNonNull(parentIndices, "parentIndices is null");
            Objects.requireNonNull(reduction, "reduction is null");
            if (scaffolds.length != parentIndices.length) {
                throw new IllegalArgumentException("Every scaffold needs its parent indices.");
            }
            for (int[] tmpParents : parentIndices) {
                for (int tmpParent : tmpParents) {
                    if (tmpParent < 0 || tmpParent >= scaffolds.length) {
                        throw new IllegalArgumentException("Parent index out of range: " + tmpParent);
                    }
                }
            }
            scaffolds = scaffolds.clone();
            parentIndices = ScaffoldNetworkBuilder.copy(parentIndices);
        }
        //
        /**
         * Returns the network of a molecule that consists of its scaffold tree chain only: every scaffold has the next one
         * of the chain as its only parent.
         *
         * @param aChain scaffold tree chain, the scaffold of the molecule first, its smallest ring system last; empty for a
         *               molecule without scaffold
         * @param aReduction why the chain replaces the network of the molecule, {@link Reduction#NONE} for a molecule
         *                   without scaffold or a chain that is its whole network
         * @return network of the chain
         * @throws NullPointerException if a parameter is null
         */
        public static MoleculeNetwork ofChain(String[] aChain, Reduction aReduction) throws NullPointerException {
            Objects.requireNonNull(aChain, "aChain is null");
            int[][] tmpParents = new int[aChain.length][];
            for (int i = 0; i < aChain.length; i++) {
                tmpParents[i] = i + 1 < aChain.length ? new int[] {i + 1} : new int[0];
            }
            return new MoleculeNetwork(aChain, tmpParents, aReduction);
        }
        //
        /**
         * Returns the unique SMILES of the scaffolds.
         *
         * @return new array of the scaffolds, the own scaffold first
         */
        @Override
        public String[] scaffolds() {
            return this.scaffolds.clone();
        }
        //
        /**
         * Returns the parent indices of every scaffold.
         *
         * @return new arrays of the parent indices
         */
        @Override
        public int[][] parentIndices() {
            return ScaffoldNetworkBuilder.copy(this.parentIndices);
        }
        //
        /**
         * Returns whether the network is only the scaffold tree chain of the molecule.
         *
         * @return true if the network is reduced
         */
        public boolean isReduced() {
            return this.reduction != Reduction.NONE;
        }
        //
        @Override
        public boolean equals(Object anObject) {
            return anObject instanceof MoleculeNetwork tmpNetwork && Arrays.equals(this.scaffolds, tmpNetwork.scaffolds)
                    && Arrays.deepEquals(this.parentIndices, tmpNetwork.parentIndices) && this.reduction == tmpNetwork.reduction;
        }
        //
        @Override
        public int hashCode() {
            return Objects.hash(Arrays.hashCode(this.scaffolds), Arrays.deepHashCode(this.parentIndices), this.reduction);
        }
        //
        @Override
        public String toString() {
            return "MoleculeNetwork[scaffolds=" + Arrays.toString(this.scaffolds) + ", parentIndices=" + Arrays.deepToString(this.parentIndices)
                    + ", reduction=" + this.reduction + "]";
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="private record MergedScaffolds" defaultstate="collapsed">
    /**
     * Valid scaffolds of all molecules merged by their unique SMILES.
     *
     * @param moleculesMap molecules of every valid scaffold, sorted by the unique SMILES
     * @param parentsMap parents of every valid scaffold
     * @param counts molecules that are not or only partly part of the network
     */
    private record MergedScaffolds(Map<String, List<Integer>> moleculesMap, Map<String, Set<String>> parentsMap, MoleculeCounts counts) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="private constructor" defaultstate="collapsed">
    /**
     * Private parameter-less constructor.
     * Introduced because javadoc build complained about classes without declared default constructor.
     */
    private ScaffoldNetworkBuilder() {
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Builds the whole merged scaffold network of the given molecule networks without left out molecules, see the class
     * description.
     *
     * @param aNetworks scaffold network of every molecule, null if its scaffolds could not be determined
     * @param anIsValidScaffold tells for a unique SMILES whether the scaffold is valid; asked once per unique scaffold
     * @return whole scaffold network, minimum 1
     * @throws NullPointerException if the networks or the validity check are null
     */
    public static ScaffoldNetwork build(MoleculeNetwork[] aNetworks, Predicate<String> anIsValidScaffold) throws NullPointerException {
        return ScaffoldNetworkBuilder.build(aNetworks, new int[0], anIsValidScaffold);
    }
    //
    /**
     * Builds the whole merged scaffold network of the given molecule networks, see the class description; the given
     * molecules are left out, e.g. since they have more rings than the limit of the molecules: they count for the number
     * of molecules, their networks are not used.
     *
     * @param aNetworks scaffold network of every molecule, null if its scaffolds could not be determined or the molecule
     *                  is left out
     * @param aLeftOutIndices indices of the left out molecules, e.g. of {@link ScaffoldGraphCalculator#getLeftOutIndices(List, int)}
     * @param anIsValidScaffold tells for a unique SMILES whether the scaffold is valid; asked once per unique scaffold
     * @return whole scaffold network, minimum 1
     * @throws NullPointerException if the networks, the indices or the validity check are null
     * @throws IndexOutOfBoundsException if an index of a left out molecule is out of range
     */
    public static ScaffoldNetwork build(MoleculeNetwork[] aNetworks, int[] aLeftOutIndices, Predicate<String> anIsValidScaffold)
            throws NullPointerException, IndexOutOfBoundsException {
        Objects.requireNonNull(aNetworks, "aNetworks is null");
        Objects.requireNonNull(anIsValidScaffold, "anIsValidScaffold is null");
        MergedScaffolds tmpMerged = ScaffoldNetworkBuilder.mergeValidScaffolds(aNetworks, ScaffoldTreeBuilder.toBitSet(aLeftOutIndices, aNetworks.length),
                anIsValidScaffold);
        Map<String, List<Integer>> tmpMoleculesMap = tmpMerged.moleculesMap();
        //order: fewer rings first, then the more frequent, then the unique SMILES
        Map<String, Integer> tmpRingsMap = new HashMap<>();
        for (String tmpSmiles : tmpMoleculesMap.keySet()) {
            tmpRingsMap.put(tmpSmiles, ScaffoldNetworkBuilder.countRings(tmpSmiles));
        }
        List<String> tmpOrderList = new ArrayList<>(tmpMoleculesMap.keySet());
        tmpOrderList.sort(Comparator.comparingInt((String aSmiles) -> tmpRingsMap.get(aSmiles))
                .thenComparingInt(aSmiles -> -tmpMoleculesMap.get(aSmiles).size()).thenComparing(Comparator.naturalOrder()));
        Map<String, Integer> tmpIndexMap = new HashMap<>();
        for (int i = 0; i < tmpOrderList.size(); i++) {
            tmpIndexMap.put(tmpOrderList.get(i), i);
        }
        List<TreeSet<Integer>> tmpParentIndexSets = new ArrayList<>(tmpOrderList.size());
        List<TreeSet<Integer>> tmpChildIndexSets = new ArrayList<>(tmpOrderList.size());
        for (int i = 0; i < tmpOrderList.size(); i++) {
            tmpParentIndexSets.add(new TreeSet<>());
            tmpChildIndexSets.add(new TreeSet<>());
        }
        int tmpNumberOfEdges = 0;
        for (int i = 0; i < tmpOrderList.size(); i++) {
            String tmpSmiles = tmpOrderList.get(i);
            for (String tmpParent : tmpMerged.parentsMap().get(tmpSmiles)) {
                //every parent has fewer rings, so that the network has no cycle
                if (tmpRingsMap.get(tmpParent) < tmpRingsMap.get(tmpSmiles)) {
                    int tmpParentIndex = tmpIndexMap.get(tmpParent);
                    tmpParentIndexSets.get(i).add(tmpParentIndex);
                    tmpChildIndexSets.get(tmpParentIndex).add(i);
                    tmpNumberOfEdges++;
                }
            }
        }
        List<ScaffoldNetwork.Node> tmpNodeList = new ArrayList<>(tmpOrderList.size());
        for (int i = 0; i < tmpOrderList.size(); i++) {
            String tmpSmiles = tmpOrderList.get(i);
            tmpNodeList.add(new ScaffoldNetwork.Node(tmpSmiles, tmpRingsMap.get(tmpSmiles), ScaffoldNetworkBuilder.toArray(tmpParentIndexSets.get(i)),
                    ScaffoldNetworkBuilder.toArray(tmpChildIndexSets.get(i)), ScaffoldNetworkBuilder.toArray(tmpMoleculesMap.get(tmpSmiles))));
        }
        return new ScaffoldNetwork(tmpNodeList, tmpMerged.counts(), tmpNodeList.size(), tmpNumberOfEdges, 1, tmpNodeList.size());
    }
    //
    /**
     * Returns the number of rings of a scaffold given as SMILES, i.e. its number of independent cycles (circuit rank),
     * which is the number of ring closures of the SMILES: every ring closure digit or two-digit number after a percent
     * sign outside of brackets opens or closes one. Removing a terminal ring lowers it by at least one.
     *
     * @param aSmiles SMILES of the scaffold
     * @return number of rings, 0 for an acyclic structure
     * @throws NullPointerException if the SMILES is null
     */
    public static int countRings(String aSmiles) throws NullPointerException {
        Objects.requireNonNull(aSmiles, "aSmiles is null");
        int tmpNumberOfClosures = 0;
        boolean tmpIsInBracket = false;
        for (int i = 0; i < aSmiles.length(); i++) {
            char tmpChar = aSmiles.charAt(i);
            if (tmpChar == '[') {
                tmpIsInBracket = true;
            } else if (tmpChar == ']') {
                tmpIsInBracket = false;
            } else if (!tmpIsInBracket && tmpChar == '%') {
                tmpNumberOfClosures++;
                //two digits, or a number in parentheses
                if (i + 1 < aSmiles.length() && aSmiles.charAt(i + 1) == '(') {
                    int tmpEnd = aSmiles.indexOf(')', i);
                    i = tmpEnd < 0 ? aSmiles.length() : tmpEnd;
                } else {
                    i += 2;
                }
            } else if (!tmpIsInBracket && tmpChar >= '0' && tmpChar <= '9') {
                tmpNumberOfClosures++;
            }
        }
        return tmpNumberOfClosures / 2;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Merges the valid scaffolds of all molecules by their unique SMILES with their molecules and parents and sorts out
     * the left out molecules, the molecules without (valid) scaffold and the reduced ones.
     *
     * @param aNetworks scaffold network of every molecule, null if its scaffolds could not be determined
     * @param anIsLeftOut left out molecules, whose networks are not used
     * @param anIsValidScaffold validity check, asked once per unique scaffold
     * @return merged scaffolds and counts
     */
    private static MergedScaffolds mergeValidScaffolds(MoleculeNetwork[] aNetworks, BitSet anIsLeftOut, Predicate<String> anIsValidScaffold) {
        Map<String, Boolean> tmpIsValidMap = new HashMap<>();
        Set<String> tmpInvalidSet = new HashSet<>();
        List<Integer> tmpAcyclicList = new ArrayList<>();
        List<Integer> tmpWithoutValidList = new ArrayList<>();
        List<Integer> tmpLeftOutList = new ArrayList<>();
        List<Integer> tmpReducedList = new ArrayList<>();
        List<Integer> tmpFailedList = new ArrayList<>();
        //molecules and parents of every valid scaffold, sorted for a result independent of the order of the molecules
        Map<String, List<Integer>> tmpMoleculesMap = new TreeMap<>();
        Map<String, Set<String>> tmpParentsMap = new HashMap<>();
        for (int i = 0; i < aNetworks.length; i++) {
            if (anIsLeftOut.get(i)) {
                tmpLeftOutList.add(i);
                continue;
            }
            MoleculeNetwork tmpNetwork = aNetworks[i];
            if (tmpNetwork == null) {
                tmpWithoutValidList.add(i);
                continue;
            }
            String[] tmpScaffolds = tmpNetwork.scaffolds;
            if (tmpScaffolds.length == 0) {
                tmpAcyclicList.add(i);
                continue;
            }
            boolean[] tmpIsValid = new boolean[tmpScaffolds.length];
            for (int j = 0; j < tmpScaffolds.length; j++) {
                tmpIsValid[j] = tmpIsValidMap.computeIfAbsent(tmpScaffolds[j], anIsValidScaffold::test);
                if (!tmpIsValid[j]) {
                    tmpInvalidSet.add(tmpScaffolds[j]);
                }
            }
            List<Set<Integer>> tmpValidParents = ScaffoldNetworkBuilder.getValidParents(tmpNetwork.parentIndices, tmpIsValid);
            Set<String> tmpMoleculeScaffoldSet = new HashSet<>();
            for (int j = 0; j < tmpScaffolds.length; j++) {
                if (!tmpIsValid[j] || !tmpMoleculeScaffoldSet.add(tmpScaffolds[j])) {
                    continue;
                }
                tmpMoleculesMap.computeIfAbsent(tmpScaffolds[j], aKey -> new ArrayList<>()).add(i);
                Set<String> tmpParentSet = tmpParentsMap.computeIfAbsent(tmpScaffolds[j], aKey -> new HashSet<>());
                for (int tmpParent : tmpValidParents.get(j)) {
                    if (!tmpScaffolds[tmpParent].equals(tmpScaffolds[j])) {
                        tmpParentSet.add(tmpScaffolds[tmpParent]);
                    }
                }
            }
            if (tmpMoleculeScaffoldSet.isEmpty()) {
                tmpWithoutValidList.add(i);
            } else if (tmpNetwork.reduction() == Reduction.RING_LIMIT) {
                tmpReducedList.add(i);
            } else if (tmpNetwork.reduction() == Reduction.ENUMERATION_FAILED) {
                tmpFailedList.add(i);
            }
        }
        MoleculeCounts tmpCounts = new MoleculeCounts(aNetworks.length, ScaffoldNetworkBuilder.toArray(tmpAcyclicList),
                ScaffoldNetworkBuilder.toArray(tmpWithoutValidList), ScaffoldNetworkBuilder.toArray(tmpLeftOutList), ScaffoldNetworkBuilder.toArray(tmpReducedList),
                ScaffoldNetworkBuilder.toArray(tmpFailedList), tmpInvalidSet.size());
        return new MergedScaffolds(tmpMoleculesMap, tmpParentsMap, tmpCounts);
    }
    //
    /**
     * Returns the valid parents of every scaffold of a molecule network: its valid parents and, instead of an invalid
     * parent, the valid parents of that one, recursively.
     *
     * @param aParentIndices parent indices of every scaffold
     * @param anIsValid validity of every scaffold
     * @return valid parent indices of every scaffold
     */
    private static List<Set<Integer>> getValidParents(int[][] aParentIndices, boolean[] anIsValid) {
        List<Set<Integer>> tmpResult = new ArrayList<>(aParentIndices.length);
        for (int j = 0; j < aParentIndices.length; j++) {
            Set<Integer> tmpValidSet = new TreeSet<>();
            Set<Integer> tmpVisitedSet = new HashSet<>();
            List<Integer> tmpStack = new ArrayList<>();
            for (int tmpParent : aParentIndices[j]) {
                tmpStack.add(tmpParent);
            }
            while (!tmpStack.isEmpty()) {
                int tmpParent = tmpStack.removeLast();
                if (!tmpVisitedSet.add(tmpParent) || tmpParent == j) {
                    continue;
                }
                if (anIsValid[tmpParent]) {
                    tmpValidSet.add(tmpParent);
                } else {
                    for (int tmpGrandparent : aParentIndices[tmpParent]) {
                        tmpStack.add(tmpGrandparent);
                    }
                }
            }
            tmpResult.add(tmpValidSet);
        }
        return tmpResult;
    }
    //
    /**
     * Converts a collection of integers into an array.
     *
     * @param aCollection collection, e.g. a list
     * @return new array in the order of the collection
     */
    private static int[] toArray(Collection<Integer> aCollection) {
        return aCollection.stream().mapToInt(Integer::intValue).toArray();
    }
    //
    /**
     * Returns a deep copy of the given parent indices.
     *
     * @param aParentIndices parent indices of every scaffold
     * @return copy
     */
    private static int[][] copy(int[][] aParentIndices) {
        int[][] tmpCopy = new int[aParentIndices.length][];
        for (int i = 0; i < aParentIndices.length; i++) {
            tmpCopy[i] = Objects.requireNonNull(aParentIndices[i], "parent indices are null").clone();
        }
        return tmpCopy;
    }
    //</editor-fold>
}
