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

package de.unijena.cheminf.mortar.model.fragmentation.algorithm;

import de.unijena.cheminf.mortar.model.util.CollectionUtil;

import org.openscience.cdk.aromaticity.Kekulization;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.graph.GraphUtil;
import org.openscience.cdk.graph.Matching;
import org.openscience.cdk.graph.invariant.Canon;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IChemObjectBuilder;
import org.openscience.cdk.interfaces.IDoubleBondStereochemistry;
import org.openscience.cdk.interfaces.IElement;
import org.openscience.cdk.interfaces.IPseudoAtom;
import org.openscience.cdk.interfaces.IStereoElement;
import org.openscience.cdk.interfaces.ITetrahedralChirality;
import org.openscience.cdk.isomorphism.Mappings;
import org.openscience.cdk.smarts.SmartsPattern;
import org.openscience.cdk.smiles.SmiFlavor;
import org.openscience.cdk.smiles.SmilesGenerator;
import org.openscience.cdk.stereo.Stereocenters;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.Comparator;
import java.util.Deque;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Chemistry shared by the fragmenters that work with user-defined patterns, i.e. the custom SMARTS fragmenter
 * ({@link SmartsFragmenter}) and the custom SMIRKS fragmenter ({@link SmirksFragmenter}): preparation of the input
 * molecule for the CDK SMARTS semantics, canonical ranks, construction of fragments from atoms of a prepared molecule
 * with saturation, Kekulé independent bond orders of partially contained aromatic systems, and transfer of stereo
 * elements including the stereogenicity filter. See the class documentation of {@link SmartsFragmenter} for the behaviour.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
final class PatternFragmentationUtil {
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(PatternFragmentationUtil.class.getName());
    //
    /**
     * Private constructor, this class only has static methods.
     */
    private PatternFragmentationUtil() {
    }
    //
    /**
     * Checks whether all bond orders of the given molecule are set or can be resolved by assigning a Kekulé structure
     * to the bonds with unset order, see {@link #prepareMolecule(IAtomContainer)}. Molecules without resolvable bond
     * orders are filtered, because SMARTS bond primitives cannot be evaluated on them.
     *
     * @param aMolecule the molecule to check, it is not altered
     * @return true if the molecule has no unset bond orders or if they can be resolved
     */
    static boolean hasResolvableBondOrders(IAtomContainer aMolecule) {
        if (!PatternFragmentationUtil.hasUnsetBondOrders(aMolecule)) {
            return true;
        }
        //unset bond orders of aromatic systems are resolved by kekulization, see prepareMolecule()
        try {
            IAtomContainer tmpMoleculeClone = aMolecule.clone();
            PatternFragmentationUtil.setUnsetImplicitHydrogenCountsToZero(tmpMoleculeClone);
            Kekulization.kekulize(tmpMoleculeClone);
            return !PatternFragmentationUtil.hasUnsetBondOrders(tmpMoleculeClone);
        } catch (CDKException | CloneNotSupportedException | RuntimeException anException) {
            return false;
        }
    }

    /**
     * Returns a clone of the given molecule that is prepared for matching all SMARTS patterns: unset implicit hydrogen
     * counts are set to zero, unset bond orders of aromatic systems are resolved by kekulization, and ring atoms and
     * bonds are marked and the Daylight aromaticity model is applied (see {@link SmartsPattern#prepare(IAtomContainer)}).
     *
     * @param aMolecule the molecule to fragment, it is not altered
     * @return prepared clone of the given molecule
     * @throws CloneNotSupportedException if the molecule cannot be cloned
     * @throws CDKException if unset bond orders cannot be resolved; such molecules should have been filtered
     */
    static IAtomContainer prepareMolecule(IAtomContainer aMolecule) throws CloneNotSupportedException, CDKException {
        IAtomContainer tmpMoleculeClone = aMolecule.clone();
        PatternFragmentationUtil.setUnsetImplicitHydrogenCountsToZero(tmpMoleculeClone);
        if (PatternFragmentationUtil.hasUnsetBondOrders(tmpMoleculeClone)) {
            Kekulization.kekulize(tmpMoleculeClone);
        }
        SmartsPattern.prepare(tmpMoleculeClone);
        return tmpMoleculeClone;
    }

    /**
     * Sets the implicit hydrogen counts of all atoms of the given molecule that have none to zero, as the importer does.
     *
     * @param aMolecule the molecule to alter
     */
    private static void setUnsetImplicitHydrogenCountsToZero(IAtomContainer aMolecule) {
        for (IAtom tmpAtom : aMolecule.atoms()) {
            if (Objects.isNull(tmpAtom.getImplicitHydrogenCount())) {
                tmpAtom.setImplicitHydrogenCount(0);
            }
        }
    }

    /**
     * Checks whether the given molecule has bonds with unset bond order.
     *
     * @param aMolecule the molecule to check
     * @return true if at least one bond order is null or unset
     */
    private static boolean hasUnsetBondOrders(IAtomContainer aMolecule) {
        for (IBond tmpBond : aMolecule.bonds()) {
            if (Objects.isNull(tmpBond.getOrder()) || tmpBond.getOrder() == IBond.Order.UNSET) {
                return true;
            }
        }
        return false;
    }

    /**
     * Computes the canonical rank of every atom as its position in the unique SMILES code of the molecule. This
     * numbering does not depend on the input atom order, and neighbouring atoms get close ranks because the SMILES code
     * is written by a depth-first traversal. Should the SMILES code not be creatable, the ranks of the CDK canonical
     * labelling are used instead, which do not depend on the input atom order either. Explicit hydrogen atoms (see
     * {@link #getExplicitHydrogenAtomFlags(IAtomContainer, int[][])}) are ranked last, by the ranks of their neighbours,
     * and the other atoms are ranked as if these hydrogen atoms were implicit, so that a molecule is processed the same
     * way with explicit and with implicit hydrogen atoms.
     *
     * @param aMolecule the molecule
     * @return canonical rank of every atom, indexed by atom index
     * @throws CloneNotSupportedException if an atom cannot be cloned
     */
    static int[] getCanonicalRanks(IAtomContainer aMolecule) throws CloneNotSupportedException {
        int[][] tmpAdjacencyList = GraphUtil.toAdjList(aMolecule);
        boolean[] tmpIsExplicitHydrogen = PatternFragmentationUtil.getExplicitHydrogenAtomFlags(aMolecule, tmpAdjacencyList);
        boolean tmpHasExplicitHydrogen = false;
        for (boolean tmpIsExplicitHydrogenAtom : tmpIsExplicitHydrogen) {
            tmpHasExplicitHydrogen = tmpHasExplicitHydrogen || tmpIsExplicitHydrogenAtom;
        }
        if (!tmpHasExplicitHydrogen) {
            return PatternFragmentationUtil.getCanonicalRanksOfAtoms(aMolecule);
        }
        int tmpAtomCount = aMolecule.getAtomCount();
        int[] tmpIndexInCopy = new int[tmpAtomCount];
        IChemObjectBuilder tmpBuilder = aMolecule.getBuilder();
        IAtomContainer tmpCopy = tmpBuilder.newAtomContainer();
        for (int i = 0; i < tmpAtomCount; i++) {
            tmpIndexInCopy[i] = -1;
            if (tmpIsExplicitHydrogen[i]) {
                continue;
            }
            IAtom tmpAtom = aMolecule.getAtom(i);
            int tmpHydrogenCount = Objects.requireNonNullElse(tmpAtom.getImplicitHydrogenCount(), 0);
            for (int tmpNeighbour : tmpAdjacencyList[i]) {
                tmpHydrogenCount += tmpIsExplicitHydrogen[tmpNeighbour] ? 1 : 0;
            }
            IAtom tmpCopiedAtom = tmpAtom.clone();
            tmpCopiedAtom.setImplicitHydrogenCount(tmpHydrogenCount);
            tmpCopiedAtom.setIsAromatic(tmpAtom.isAromatic());
            tmpCopy.addAtom(tmpCopiedAtom);
            tmpIndexInCopy[i] = tmpCopy.getAtomCount() - 1;
        }
        for (IBond tmpBond : aMolecule.bonds()) {
            int tmpBegin = tmpIndexInCopy[aMolecule.indexOf(tmpBond.getBegin())];
            int tmpEnd = tmpIndexInCopy[aMolecule.indexOf(tmpBond.getEnd())];
            if (tmpBegin >= 0 && tmpEnd >= 0) {
                IBond tmpCopiedBond = tmpBuilder.newInstance(IBond.class, tmpCopy.getAtom(tmpBegin), tmpCopy.getAtom(tmpEnd),
                        tmpBond.getOrder());
                tmpCopiedBond.setIsAromatic(tmpBond.isAromatic());
                tmpCopy.addBond(tmpCopiedBond);
            }
        }
        int[] tmpRanksInCopy = PatternFragmentationUtil.getCanonicalRanksOfAtoms(tmpCopy);
        //the other atoms by their ranks, then the explicit hydrogen atoms by the ranks of their neighbours; hydrogen
        // atoms of the same neighbour with the same mass number are equivalent
        long[] tmpLabels = new long[tmpAtomCount];
        for (int i = 0; i < tmpAtomCount; i++) {
            if (tmpIsExplicitHydrogen[i]) {
                tmpLabels[i] = ((long) (tmpAtomCount + tmpRanksInCopy[tmpIndexInCopy[tmpAdjacencyList[i][0]]]) << 10)
                        | (Objects.requireNonNullElse(aMolecule.getAtom(i).getMassNumber(), 0) & 0x3ff);
            } else {
                tmpLabels[i] = (long) tmpRanksInCopy[tmpIndexInCopy[i]] << 10;
            }
        }
        return PatternFragmentationUtil.getRanksOfLabels(tmpLabels);
    }

    /**
     * Computes the canonical rank of every atom of the given molecule as its position in the unique SMILES code of the
     * molecule or, should the SMILES code not be creatable, by the CDK canonical labelling, see
     * {@link #getCanonicalRanks(IAtomContainer)}.
     *
     * @param aMolecule the molecule
     * @return canonical rank of every atom, indexed by atom index
     */
    private static int[] getCanonicalRanksOfAtoms(IAtomContainer aMolecule) {
        int[] tmpSmilesOrder = new int[aMolecule.getAtomCount()];
        try {
            new SmilesGenerator(SmiFlavor.Unique).create(aMolecule, tmpSmilesOrder);
            return tmpSmilesOrder;
        } catch (CDKException anException) {
            PatternFragmentationUtil.LOGGER.log(Level.FINE, "Unique SMILES order not available, canonical labels are used instead.", anException);
        }
        return PatternFragmentationUtil.getRanksOfLabels(Canon.label(aMolecule, GraphUtil.toAdjList(aMolecule)));
    }

    /**
     * Turns canonical labels into ranks from zero to the number of atoms minus one, in the order of the labels.
     *
     * @param aLabels canonical label of every atom, indexed by atom index
     * @return rank of every atom, indexed by atom index
     */
    static int[] getRanksOfLabels(long[] aLabels) {
        Integer[] tmpIndices = new Integer[aLabels.length];
        for (int i = 0; i < aLabels.length; i++) {
            tmpIndices[i] = i;
        }
        Arrays.sort(tmpIndices, Comparator.comparingLong((Integer i) -> aLabels[i]).thenComparingInt(i -> i));
        int[] tmpRanks = new int[tmpIndices.length];
        for (int tmpRank = 0; tmpRank < tmpIndices.length; tmpRank++) {
            tmpRanks[tmpIndices[tmpRank]] = tmpRank;
        }
        return tmpRanks;
    }

    /**
     * Returns the connected components of the atoms that are not excluded, considering only the bonds between these
     * atoms, e.g. the remainder of a molecule after the atoms of the returned matches are excluded. The components are
     * ordered by the smallest canonical rank of their atoms.
     *
     * @param aMolecule the molecule
     * @param anIsAtomExcludedArray flags of the excluded atoms, indexed by atom index
     * @param aCanonicalRanks canonical rank of every atom, indexed by atom index
     * @return atom indices of every component
     */
    static List<int[]> getConnectedComponents(IAtomContainer aMolecule, boolean[] anIsAtomExcludedArray,
                                              int[] aCanonicalRanks) {
        int[][] tmpAdjacencyList = GraphUtil.toAdjList(aMolecule);
        boolean[] tmpIsVisited = new boolean[tmpAdjacencyList.length];
        //start atoms in canonical order, so that the components are ordered by their smallest canonical rank
        Integer[] tmpStartAtoms = new Integer[tmpAdjacencyList.length];
        for (int i = 0; i < tmpStartAtoms.length; i++) {
            tmpStartAtoms[i] = i;
        }
        Arrays.sort(tmpStartAtoms, Comparator.comparingInt((Integer i) -> aCanonicalRanks[i]));
        List<int[]> tmpComponents = new ArrayList<>();
        for (int tmpStartAtom : tmpStartAtoms) {
            if (anIsAtomExcludedArray[tmpStartAtom] || tmpIsVisited[tmpStartAtom]) {
                continue;
            }
            List<Integer> tmpComponent = new ArrayList<>();
            Deque<Integer> tmpQueue = new ArrayDeque<>();
            tmpQueue.add(tmpStartAtom);
            tmpIsVisited[tmpStartAtom] = true;
            while (!tmpQueue.isEmpty()) {
                int tmpAtom = tmpQueue.poll();
                tmpComponent.add(tmpAtom);
                for (int tmpNeighbour : tmpAdjacencyList[tmpAtom]) {
                    if (!anIsAtomExcludedArray[tmpNeighbour] && !tmpIsVisited[tmpNeighbour]) {
                        tmpIsVisited[tmpNeighbour] = true;
                        tmpQueue.add(tmpNeighbour);
                    }
                }
            }
            tmpComponents.add(tmpComponent.stream().mapToInt(Integer::intValue).toArray());
        }
        return tmpComponents;
    }

    /**
     * Returns the given mappings with a check of their number: the mappings are counted while they are enumerated, and
     * the enumeration fails with an exception as soon as there are more than the given maximum, so that unspecific
     * patterns whose number of mappings grows combinatorially with the size of the molecule cannot exhaust time or
     * memory.
     *
     * @param aMappings the mappings of a pattern onto a molecule, not enumerated yet
     * @param aMaximumNumberOfMappings maximum number of mappings
     * @param anExceptionMessage message of the exception thrown when the maximum is exceeded
     * @return the mappings, which throw an {@link IllegalArgumentException} during the enumeration if the maximum is
     * exceeded
     */
    static Mappings limitNumberOfMappings(Mappings aMappings, int aMaximumNumberOfMappings, String anExceptionMessage) {
        int[] tmpMappingCount = new int[1];
        //the mappings are enumerated lazily, so the enumeration stops as soon as the limit is exceeded
        return aMappings.filter(aMapping -> {
            if (++tmpMappingCount[0] > aMaximumNumberOfMappings) {
                throw new IllegalArgumentException(anExceptionMessage);
            }
            return true;
        });
    }

    /**
     * Sorts the given matches in the lexicographic order of the sorted canonical ranks of their atoms, so that the
     * matches are processed independently of the input atom order. The atom indices of the matches are not altered.
     *
     * @param aMatches matches, each given as atom indices
     * @param aCanonicalRanks canonical rank of every atom, indexed by atom index
     * @return the matches in canonical order
     */
    static List<int[]> sortByCanonicalRanks(int[][] aMatches, int[] aCanonicalRanks) {
        int[][] tmpSortedRanks = new int[aMatches.length][];
        Integer[] tmpOrder = new Integer[aMatches.length];
        for (int i = 0; i < aMatches.length; i++) {
            int[] tmpRanks = new int[aMatches[i].length];
            for (int j = 0; j < aMatches[i].length; j++) {
                tmpRanks[j] = aCanonicalRanks[aMatches[i][j]];
            }
            Arrays.sort(tmpRanks);
            tmpSortedRanks[i] = tmpRanks;
            tmpOrder[i] = i;
        }
        Arrays.sort(tmpOrder, (a, b) -> Arrays.compare(tmpSortedRanks[a], tmpSortedRanks[b]));
        List<int[]> tmpSortedMatches = new ArrayList<>(aMatches.length);
        for (int tmpIndex : tmpOrder) {
            tmpSortedMatches.add(aMatches[tmpIndex]);
        }
        return tmpSortedMatches;
    }

    /**
     * Checks whether any atom of the given match is flagged.
     *
     * @param aMatch atom indices of the match
     * @param anAtomFlagArray flags, indexed by atom index
     * @return true if at least one atom of the match is flagged
     */
    static boolean isAnyAtomFlagged(int[] aMatch, boolean[] anAtomFlagArray) {
        for (int tmpAtomIndex : aMatch) {
            if (anAtomFlagArray[tmpAtomIndex]) {
                return true;
            }
        }
        return false;
    }

    /**
     * Flags the explicit hydrogen atoms of the given molecule, i.e. the hydrogen atoms (atomic number one, any isotope)
     * that have exactly one neighbour, which is no hydrogen atom itself. The hydrogen atoms of molecular hydrogen and
     * hydrogen atoms with more than one neighbour are not flagged.
     *
     * @param aMolecule the molecule
     * @param anAdjacencyList adjacency list of the molecule
     * @return flags of the explicit hydrogen atoms, indexed by atom index
     */
    static boolean[] getExplicitHydrogenAtomFlags(IAtomContainer aMolecule, int[][] anAdjacencyList) {
        boolean[] tmpIsExplicitHydrogen = new boolean[anAdjacencyList.length];
        for (int i = 0; i < anAdjacencyList.length; i++) {
            tmpIsExplicitHydrogen[i] = Objects.equals(aMolecule.getAtom(i).getAtomicNumber(), IElement.H)
                    && anAdjacencyList[i].length == 1
                    && !Objects.equals(aMolecule.getAtom(anAdjacencyList[i][0]).getAtomicNumber(), IElement.H);
        }
        return tmpIsExplicitHydrogen;
    }

    /**
     * Checks whether the given atom is a pseudo atom, e.g. a dummy atom that marks an attachment point, i.e. an
     * {@link IPseudoAtom} or an atom with atomic number zero. Pseudo atoms never get hydrogen atoms by the saturation.
     *
     * @param anAtom the atom
     * @return true if the atom is a pseudo atom
     */
    static boolean isPseudoAtom(IAtom anAtom) {
        return anAtom instanceof IPseudoAtom || Objects.equals(anAtom.getAtomicNumber(), 0);
    }

    /**
     * Creates a fragment that consists of the given atoms and all bonds between them, see the class documentation.
     *
     * @param aMolecule the prepared molecule, see {@link #prepareMolecule(IAtomContainer)}
     * @param anAtomIndices indices of the atoms of the fragment
     * @param isSaturated whether free valences resulting from cut bonds are saturated with implicit hydrogen atoms
     * @return new atom container of the fragment
     * @throws CloneNotSupportedException if an atom cannot be cloned
     */
    static IAtomContainer createFragment(IAtomContainer aMolecule, int[] anAtomIndices, boolean isSaturated)
            throws CloneNotSupportedException {
        int[] tmpAddedHydrogenCounts = new int[anAtomIndices.length];
        boolean[] tmpHasCutAromaticBond = new boolean[anAtomIndices.length];
        IAtomContainer tmpFragment = PatternFragmentationUtil.copyAtomsAndBonds(aMolecule, anAtomIndices, tmpAddedHydrogenCounts,
                tmpHasCutAromaticBond);
        PatternFragmentationUtil.assignAromaticBondOrders(aMolecule, anAtomIndices, tmpFragment, tmpAddedHydrogenCounts,
                tmpHasCutAromaticBond);
        //ring perception and Daylight aromaticity detection, as for the molecule prior to SMARTS matching
        SmartsPattern.prepare(tmpFragment);
        if (!isSaturated) {
            //bond orders and aromaticity were determined for the saturated fragment, so that both options agree in them
            for (int i = 0; i < anAtomIndices.length; i++) {
                IAtom tmpAtom = tmpFragment.getAtom(i);
                tmpAtom.setImplicitHydrogenCount(tmpAtom.getImplicitHydrogenCount() - tmpAddedHydrogenCounts[i]);
            }
        }
        PatternFragmentationUtil.addStereoElements(aMolecule, anAtomIndices, tmpFragment, isSaturated);
        return tmpFragment;
    }

    /**
     * Copies the given atoms and all bonds between them into a new atom container and saturates the free valences
     * resulting from bonds to other atoms with implicit hydrogen atoms, except on pseudo atoms (see
     * {@link #isPseudoAtom(IAtom)}), which keep their open valences. The number of hydrogen atoms added to every
     * atom is stored in the given array, so that they can be removed again. The aromatic flags of the atoms and bonds
     * are copied, the orders of the aromatic bonds are left unset so that they can be assigned afterwards (see
     * {@link #assignAromaticBondOrders(IAtomContainer, int[], IAtomContainer, int[], boolean[])}), and every cut aromatic
     * bond counts as a single bond, whatever its order in the Kekulé structure of the given molecule is.
     *
     * @param aMolecule the prepared molecule
     * @param anAtomIndices indices of the atoms to copy; the i-th atom of the new container is a copy of the atom with
     *                      the i-th index
     * @param anAddedHydrogenCountArray array of the same length as the atom indices that is filled with the number of
     *                                  implicit hydrogen atoms added to each atom
     * @param aHasCutAromaticBondArray array of the same length as the atom indices that is filled with whether an
     *                                 aromatic bond of the respective atom was cut
     * @return new atom container of the given atoms and the bonds between them
     * @throws CloneNotSupportedException if an atom cannot be cloned
     */
    private static IAtomContainer copyAtomsAndBonds(IAtomContainer aMolecule, int[] anAtomIndices,
                                                    int[] anAddedHydrogenCountArray, boolean[] aHasCutAromaticBondArray)
            throws CloneNotSupportedException {
        IChemObjectBuilder tmpBuilder = aMolecule.getBuilder();
        IAtomContainer tmpFragment = tmpBuilder.newAtomContainer();
        int[] tmpFragmentIndexOfAtom = new int[aMolecule.getAtomCount()];
        Arrays.fill(tmpFragmentIndexOfAtom, -1);
        for (int i = 0; i < anAtomIndices.length; i++) {
            IAtom tmpOriginalAtom = aMolecule.getAtom(anAtomIndices[i]);
            IAtom tmpFragmentAtom = tmpOriginalAtom.clone();
            tmpFragmentAtom.setImplicitHydrogenCount(tmpOriginalAtom.getImplicitHydrogenCount());
            tmpFragmentAtom.setIsAromatic(tmpOriginalAtom.isAromatic());
            tmpFragmentAtom.setIsInRing(false);
            tmpFragment.addAtom(tmpFragmentAtom);
            tmpFragmentIndexOfAtom[anAtomIndices[i]] = i;
            anAddedHydrogenCountArray[i] = 0;
            aHasCutAromaticBondArray[i] = false;
        }
        for (IBond tmpBond : aMolecule.bonds()) {
            int tmpBegin = tmpFragmentIndexOfAtom[aMolecule.indexOf(tmpBond.getBegin())];
            int tmpEnd = tmpFragmentIndexOfAtom[aMolecule.indexOf(tmpBond.getEnd())];
            boolean tmpIsAromaticBond = tmpBond.isAromatic();
            if (tmpBegin >= 0 && tmpEnd >= 0) {
                IBond tmpFragmentBond = tmpBuilder.newInstance(IBond.class, tmpFragment.getAtom(tmpBegin),
                        tmpFragment.getAtom(tmpEnd), tmpIsAromaticBond ? IBond.Order.UNSET : tmpBond.getOrder());
                tmpFragmentBond.setIsAromatic(tmpIsAromaticBond);
                tmpFragment.addBond(tmpFragmentBond);
            } else if (tmpBegin >= 0 || tmpEnd >= 0) {
                //bond to an atom outside the fragment is cut, saturate the free valence with hydrogen atoms
                int tmpFragmentAtomIndex = tmpBegin >= 0 ? tmpBegin : tmpEnd;
                IAtom tmpAtom = tmpFragment.getAtom(tmpFragmentAtomIndex);
                aHasCutAromaticBondArray[tmpFragmentAtomIndex] = aHasCutAromaticBondArray[tmpFragmentAtomIndex] || tmpIsAromaticBond;
                if (PatternFragmentationUtil.isPseudoAtom(tmpAtom)) {
                    //a pseudo atom, e.g. a dummy atom marking an attachment point, never gets hydrogen atoms
                    continue;
                }
                int tmpHydrogenCount = tmpIsAromaticBond ? 1 : tmpBond.getOrder().numeric();
                tmpAtom.setImplicitHydrogenCount(tmpAtom.getImplicitHydrogenCount() + tmpHydrogenCount);
                anAddedHydrogenCountArray[tmpFragmentAtomIndex] += tmpHydrogenCount;
            }
        }
        return tmpFragment;
    }

    /**
     * Assigns orders to the aromatic bonds of the given fragment, which were left unset by
     * {@link #copyAtomsAndBonds(IAtomContainer, int[], int[], boolean[])}, in a way that depends neither on the Kekulé
     * structure of the molecule nor on its atom order. The atoms that carry a double bond of an aromatic system in the
     * molecule are the same in all of its Kekulé structures, see
     * {@link #assignAromaticBondOrders(IAtomContainer, boolean[], int[], boolean[])}.
     *
     * @param aMolecule the prepared molecule, with a Kekulé structure and aromatic flags
     * @param anAtomIndices indices of the atoms of the fragment; the i-th atom of the fragment is a copy of the atom
     *                      with the i-th index
     * @param aFragment the fragment whose aromatic bonds have unset orders
     * @param anAddedHydrogenCountArray number of implicit hydrogen atoms added to each atom of the fragment, updated
     *                                  for the atoms left without a double bond
     * @param aHasCutAromaticBondArray whether an aromatic bond of the respective atom of the fragment was cut
     */
    private static void assignAromaticBondOrders(IAtomContainer aMolecule, int[] anAtomIndices, IAtomContainer aFragment,
                                                 int[] anAddedHydrogenCountArray, boolean[] aHasCutAromaticBondArray) {
        boolean[] tmpNeedsDoubleBond = new boolean[anAtomIndices.length];
        for (int i = 0; i < anAtomIndices.length; i++) {
            for (IBond tmpBond : aMolecule.getConnectedBondsList(aMolecule.getAtom(anAtomIndices[i]))) {
                if (tmpBond.isAromatic() && tmpBond.getOrder() == IBond.Order.DOUBLE) {
                    tmpNeedsDoubleBond[i] = true;
                    break;
                }
            }
        }
        PatternFragmentationUtil.assignAromaticBondOrders(aFragment, tmpNeedsDoubleBond, anAddedHydrogenCountArray,
                aHasCutAromaticBondArray);
    }

    /**
     * Assigns orders to the aromatic bonds of the given fragment whose orders are unset, in a way that depends neither
     * on the Kekulé structure of the molecule the fragment was taken from nor on its atom order. The atoms that need a
     * double bond, i.e. that carry a double bond of an aromatic system in the molecule, are the same in all of its
     * Kekulé structures; in the fragment, as many of them as possible get a double bond to one another along the
     * aromatic bonds with unset order (maximum matching). If this is possible for all of them, the aromatic part of
     * the fragment gets a Kekulé structure. Otherwise, e.g. for three atoms of a benzene ring, every atom that is left
     * without a double bond gets one more hydrogen atom instead, which is counted in the given array like the hydrogen
     * atoms that saturate cut bonds; a pseudo atom (see {@link #isPseudoAtom(IAtom)}) keeps the open valence.
     * Since several assignments with the same number of double bonds can exist, which
     * are different compounds (tautomers), the atoms left without a double bond are chosen by fixed rules: preferably
     * atoms at a cut aromatic bond, because their double bond partner can be outside the fragment, among these
     * preferably carbon atoms, so that double bonds stay at heteroatoms, and then by the canonical numbering of the
     * fragment. All other bonds with unset order become single bonds.
     *
     * @param aFragment the fragment, the aromatic bonds to assign have unset orders and aromatic flags
     * @param aNeedsDoubleBondArray whether the respective atom of the fragment needs a double bond in the aromatic
     *                              system, indexed by atom index; atoms with other bonds of the fragment must not need one
     * @param anAddedHydrogenCountArray number of implicit hydrogen atoms added to each atom of the fragment, updated
     *                                  for the atoms left without a double bond
     * @param aHasCutAromaticBondArray whether an aromatic bond of the respective atom of the fragment was cut
     */
    static void assignAromaticBondOrders(IAtomContainer aFragment, boolean[] aNeedsDoubleBondArray,
                                         int[] anAddedHydrogenCountArray, boolean[] aHasCutAromaticBondArray) {
        int tmpAtomCount = aFragment.getAtomCount();
        boolean[] tmpNeedsDoubleBond = aNeedsDoubleBondArray;
        boolean tmpIsAnyDoubleBondNeeded = false;
        for (boolean tmpNeedsDoubleBondOfAtom : tmpNeedsDoubleBond) {
            tmpIsAnyDoubleBondNeeded = tmpIsAnyDoubleBondNeeded || tmpNeedsDoubleBondOfAtom;
        }
        if (tmpIsAnyDoubleBondNeeded) {
            //canonical numbering of the fragment that distinguishes the roles of the atoms in the assignment; the basic
            // invariants do not depend on whether hydrogen atoms are explicit or implicit
            int[][] tmpAdjacencyList = GraphUtil.toAdjList(aFragment);
            long[] tmpInvariants = Canon.basicInvariants(aFragment, tmpAdjacencyList);
            boolean[] tmpIsExplicitHydrogen = PatternFragmentationUtil.getExplicitHydrogenAtomFlags(aFragment, tmpAdjacencyList);
            for (int i = 0; i < tmpAtomCount; i++) {
                IAtom tmpAtom = aFragment.getAtom(i);
                int tmpBondOrderSum = 0;
                for (IBond tmpBond : aFragment.getConnectedBondsList(tmpAtom)) {
                    //aromatic bonds have no order yet, bonds to explicit hydrogen atoms are left out like implicit ones
                    if (!tmpBond.isAromatic() && !tmpIsExplicitHydrogen[aFragment.indexOf(tmpBond.getOther(tmpAtom))]) {
                        tmpBondOrderSum += tmpBond.getOrder().numeric();
                    }
                }
                //the number of added hydrogen atoms distinguishes atoms that differ only if no saturation is set
                tmpInvariants[i] = (tmpInvariants[i] << 11)
                        | ((anAddedHydrogenCountArray[i] & 0xf) << 7)
                        | ((tmpBondOrderSum & 0xf) << 3)
                        | (tmpAtom.isAromatic() ? 4 : 0)
                        | (tmpNeedsDoubleBond[i] ? 2 : 0)
                        | (aHasCutAromaticBondArray[i] ? 1 : 0);
            }
            //explicit hydrogen atoms are separated from the graph and ranked last, so that the other atoms are numbered
            // as with implicit hydrogen atoms
            int[][] tmpGraphWithoutHydrogens = new int[tmpAtomCount][];
            for (int i = 0; i < tmpAtomCount; i++) {
                tmpGraphWithoutHydrogens[i] = tmpIsExplicitHydrogen[i] ? new int[0]
                        : Arrays.stream(tmpAdjacencyList[i]).filter(aNeighbour -> !tmpIsExplicitHydrogen[aNeighbour]).toArray();
            }
            long[] tmpLabels = Canon.label(aFragment, tmpGraphWithoutHydrogens, tmpInvariants);
            for (int i = 0; i < tmpAtomCount; i++) {
                tmpLabels[i] += tmpIsExplicitHydrogen[i] ? tmpAtomCount : 0;
            }
            int[] tmpRanks = PatternFragmentationUtil.getRanksOfLabels(tmpLabels);
            int[] tmpAtomOfRank = new int[tmpAtomCount];
            for (int i = 0; i < tmpAtomCount; i++) {
                tmpAtomOfRank[tmpRanks[i]] = i;
            }
            //graph of the aromatic bonds between the atoms that need a double bond, in canonical numbering; the
            // additional last vertex has no edges, see getMaximumMatching()
            List<List<Integer>> tmpNeighbourLists = new ArrayList<>(tmpAtomCount + 1);
            for (int i = 0; i <= tmpAtomCount; i++) {
                tmpNeighbourLists.add(new ArrayList<>(3));
            }
            for (IBond tmpBond : aFragment.bonds()) {
                int tmpBegin = aFragment.indexOf(tmpBond.getBegin());
                int tmpEnd = aFragment.indexOf(tmpBond.getEnd());
                if (tmpBond.isAromatic() && tmpBond.getOrder() == IBond.Order.UNSET
                        && tmpNeedsDoubleBond[tmpBegin] && tmpNeedsDoubleBond[tmpEnd]) {
                    tmpNeighbourLists.get(tmpRanks[tmpBegin]).add(tmpRanks[tmpEnd]);
                    tmpNeighbourLists.get(tmpRanks[tmpEnd]).add(tmpRanks[tmpBegin]);
                }
            }
            int[][] tmpGraph = new int[tmpAtomCount + 1][];
            for (int i = 0; i <= tmpAtomCount; i++) {
                tmpGraph[i] = tmpNeighbourLists.get(i).stream().mapToInt(Integer::intValue).sorted().toArray();
            }
            BitSet tmpVertices = new BitSet(tmpAtomCount + 1);
            for (int i = 0; i < tmpAtomCount; i++) {
                if (tmpNeedsDoubleBond[i]) {
                    tmpVertices.set(tmpRanks[i]);
                }
            }
            Matching tmpMatching = PatternFragmentationUtil.getMaximumMatching(tmpGraph, tmpVertices);
            int tmpMatchedCount = PatternFragmentationUtil.countMatchedVertices(tmpMatching, tmpVertices);
            if (tmpMatchedCount < tmpVertices.cardinality()) {
                //not all atoms can get a double bond; choose the atoms that are left without one by priority: removing
                // an atom is accepted if as many double bonds as before can still be assigned
                Integer[] tmpCandidates = tmpVertices.stream().boxed().toArray(Integer[]::new);
                Arrays.sort(tmpCandidates, Comparator
                        .comparing((Integer aRank) -> !aHasCutAromaticBondArray[tmpAtomOfRank[aRank]])
                        .thenComparing(aRank -> !Objects.equals(aFragment.getAtom(tmpAtomOfRank[aRank]).getAtomicNumber(), IElement.C))
                        .thenComparingInt(aRank -> aRank));
                for (int tmpCandidate : tmpCandidates) {
                    if (tmpMatchedCount == tmpVertices.cardinality()) {
                        break;
                    }
                    tmpVertices.clear(tmpCandidate);
                    Matching tmpMatchingWithoutCandidate = PatternFragmentationUtil.getMaximumMatching(tmpGraph, tmpVertices);
                    if (PatternFragmentationUtil.countMatchedVertices(tmpMatchingWithoutCandidate, tmpVertices) == tmpMatchedCount) {
                        tmpMatching = tmpMatchingWithoutCandidate;
                    } else {
                        tmpVertices.set(tmpCandidate);
                    }
                }
            }
            for (int i = 0; i < tmpAtomCount; i++) {
                if (!tmpNeedsDoubleBond[i]) {
                    continue;
                }
                int tmpRank = tmpRanks[i];
                if (tmpVertices.get(tmpRank) && tmpMatching.matched(tmpRank)) {
                    int tmpPartner = tmpAtomOfRank[tmpMatching.other(tmpRank)];
                    aFragment.getBond(aFragment.getAtom(i), aFragment.getAtom(tmpPartner)).setOrder(IBond.Order.DOUBLE);
                } else if (!PatternFragmentationUtil.isPseudoAtom(aFragment.getAtom(i))) {
                    //a pseudo atom left without a double bond keeps the open valence instead
                    IAtom tmpAtom = aFragment.getAtom(i);
                    tmpAtom.setImplicitHydrogenCount(tmpAtom.getImplicitHydrogenCount() + 1);
                    anAddedHydrogenCountArray[i]++;
                }
            }
        }
        for (IBond tmpBond : aFragment.bonds()) {
            if (tmpBond.getOrder() == IBond.Order.UNSET) {
                tmpBond.setOrder(IBond.Order.SINGLE);
            }
        }
    }

    /**
     * Computes a maximum matching of the given vertices in the given graph, i.e. a largest possible set of edges
     * between these vertices that do not share a vertex.
     *
     * @param aGraph adjacency list of the graph; its last vertex must have no edges and must not be one of the given
     *               vertices, it is used to make the number of vertices even because {@link Matching#perfect(int[][], BitSet)}
     *               does not search for a matching of an odd number of vertices
     * @param aVertexSet the vertices to match, it is not altered
     * @return maximum matching of the given vertices
     */
    private static Matching getMaximumMatching(int[][] aGraph, BitSet aVertexSet) {
        Matching tmpMatching = Matching.withCapacity(aGraph.length);
        BitSet tmpVertices = (BitSet) aVertexSet.clone();
        if (tmpVertices.cardinality() % 2 == 1) {
            tmpVertices.set(aGraph.length - 1);
        }
        //if no perfect matching exists, the matching is maximised nevertheless
        tmpMatching.perfect(aGraph, tmpVertices);
        return tmpMatching;
    }

    /**
     * Counts the vertices of the given set that are matched in the given matching.
     *
     * @param aMatching the matching
     * @param aVertexSet the vertices to count
     * @return number of matched vertices
     */
    private static int countMatchedVertices(Matching aMatching, BitSet aVertexSet) {
        int tmpCount = 0;
        for (int tmpVertex = aVertexSet.nextSetBit(0); tmpVertex >= 0; tmpVertex = aVertexSet.nextSetBit(tmpVertex + 1)) {
            if (aMatching.matched(tmpVertex)) {
                tmpCount++;
            }
        }
        return tmpCount;
    }

    /**
     * Adds the stereo elements of the given molecule to the fragment that can be transferred and still describe a
     * stereogenic unit in the fragment. Elements whose atoms and bonds are all part of the fragment are transferred
     * as they are. If the fragment is saturated with hydrogen atoms, elements at the border of the fragment are
     * transferred as well where the cut bond is replaced by a hydrogen atom at the same position:
     * <ul>
     *   <li>A tetrahedral centre whose only cut neighbour is replaced by an implicit hydrogen atom is kept if it did not
     *   carry a hydrogen atom before; the central atom takes the place of the cut neighbour in the carriers, which is
     *   how the CDK encodes an implicit hydrogen atom, so the spatial arrangement is unchanged. Centres with more than
     *   one cut neighbour or with a hydrogen atom before end up with at least two hydrogen atoms and are dropped.</li>
     *   <li>A stereo double bond whose referenced substituent on one end was cut refers to the other substituent on
     *   this end instead, with the inverted configuration (cis/trans); if there is no other substituent on this end,
     *   i.e. it carries two hydrogen atoms now, the element is dropped.</li>
     * </ul>
     * Without saturation, the atoms at a cut bond have an open valence instead of a hydrogen atom, which is no valid
     * stereocentre or stereo double bond end, so these border elements are dropped. Other element types, e.g. extended
     * tetrahedral (allenes) or atropisomeric ones, are only transferred if they are completely part of the fragment.
     * Finally, tetrahedral and double bond elements are dropped if they do not describe a stereogenic unit of the
     * finished fragment (see {@link #getStereogenicElements(IAtomContainer, List)}), e.g. if a cut made two ligands of a
     * centre identical; otherwise, the two enantiomers of the input would yield two different SMILES codes for one and
     * the same achiral fragment.
     *
     * @param aMolecule the prepared molecule
     * @param anAtomIndices indices of the atoms of the fragment; the i-th atom of the fragment is a copy of the atom
     *                      with the i-th index
     * @param aFragment the finished fragment, saturated or not
     * @param isSaturated whether the free valences resulting from cut bonds were saturated with implicit hydrogen atoms
     */
    @SuppressWarnings({"rawtypes", "unchecked"})
    static void addStereoElements(IAtomContainer aMolecule, int[] anAtomIndices, IAtomContainer aFragment,
                                          boolean isSaturated) {
        if (!aMolecule.stereoElements().iterator().hasNext()) {
            return;
        }
        Map<IAtom, IAtom> tmpAtomMap = new HashMap<>(CollectionUtil.calculateInitialHashCollectionCapacity(anAtomIndices.length));
        for (int i = 0; i < anAtomIndices.length; i++) {
            tmpAtomMap.put(aMolecule.getAtom(anAtomIndices[i]), aFragment.getAtom(i));
        }
        Map<IBond, IBond> tmpBondMap = new HashMap<>(CollectionUtil.calculateInitialHashCollectionCapacity(aFragment.getBondCount()));
        for (IBond tmpBond : aMolecule.bonds()) {
            IAtom tmpBegin = tmpAtomMap.get(tmpBond.getBegin());
            IAtom tmpEnd = tmpAtomMap.get(tmpBond.getEnd());
            if (!Objects.isNull(tmpBegin) && !Objects.isNull(tmpEnd)) {
                tmpBondMap.put(tmpBond, aFragment.getBond(tmpBegin, tmpEnd));
            }
        }
        List<IStereoElement> tmpCandidates = new ArrayList<>();
        for (IStereoElement tmpStereoElement : aMolecule.stereoElements()) {
            IStereoElement tmpMappedElement;
            if (tmpStereoElement instanceof ITetrahedralChirality tmpTetrahedralElement) {
                tmpMappedElement = PatternFragmentationUtil.mapTetrahedralElement(aMolecule, tmpTetrahedralElement,
                        tmpAtomMap, tmpBondMap, isSaturated);
            } else if (tmpStereoElement instanceof IDoubleBondStereochemistry tmpDoubleBondElement) {
                tmpMappedElement = PatternFragmentationUtil.mapDoubleBondElement(aMolecule, tmpDoubleBondElement,
                        tmpAtomMap, tmpBondMap, isSaturated);
            } else {
                boolean tmpIsContained = PatternFragmentationUtil.isMapped(tmpStereoElement.getFocus(), tmpAtomMap, tmpBondMap);
                for (Object tmpCarrier : tmpStereoElement.getCarriers()) {
                    tmpIsContained = tmpIsContained && PatternFragmentationUtil.isMapped(tmpCarrier, tmpAtomMap, tmpBondMap);
                }
                tmpMappedElement = tmpIsContained ? tmpStereoElement.map(tmpAtomMap, tmpBondMap) : null;
            }
            if (!Objects.isNull(tmpMappedElement)) {
                tmpCandidates.add(tmpMappedElement);
            }
        }
        if (tmpCandidates.isEmpty()) {
            //nothing to transfer, the stereocentre perception of the fragment is not needed
            return;
        }
        for (IStereoElement tmpStereoElement : PatternFragmentationUtil.getStereogenicElements(aFragment, tmpCandidates)) {
            aFragment.addStereoElement(tmpStereoElement);
        }
    }

    /**
     * Maps a tetrahedral stereo element of the molecule onto the fragment, see
     * {@link #addStereoElements(IAtomContainer, int[], IAtomContainer, boolean)}.
     *
     * @param aMolecule the prepared molecule
     * @param anElement the tetrahedral element of the molecule
     * @param anAtomMap map of the molecule atoms to the fragment atoms
     * @param aBondMap map of the molecule bonds to the fragment bonds
     * @param isSaturated whether cut bonds were saturated with implicit hydrogen atoms
     * @return the element for the fragment or null if it cannot be transferred
     */
    @SuppressWarnings({"rawtypes", "unchecked"})
    private static IStereoElement mapTetrahedralElement(IAtomContainer aMolecule, ITetrahedralChirality anElement,
                                                        Map<IAtom, IAtom> anAtomMap, Map<IBond, IBond> aBondMap,
                                                        boolean isSaturated) {
        IAtom tmpFocus = anElement.getFocus();
        if (!anAtomMap.containsKey(tmpFocus)) {
            return null;
        }
        List<IAtom> tmpCutCarriers = new ArrayList<>(1);
        boolean tmpHasHydrogen = false;
        for (IAtom tmpCarrier : anElement.getCarriers()) {
            //the CDK gives the central atom itself as carrier for an implicit hydrogen atom
            if (tmpCarrier.equals(tmpFocus) || Objects.equals(tmpCarrier.getAtomicNumber(), IElement.H)) {
                tmpHasHydrogen = true;
            }
            if (!anAtomMap.containsKey(tmpCarrier)) {
                tmpCutCarriers.add(tmpCarrier);
            }
        }
        if (tmpCutCarriers.isEmpty()) {
            return anElement.map(anAtomMap, aBondMap);
        }
        if (!isSaturated || tmpCutCarriers.size() > 1 || tmpHasHydrogen
                || !Objects.equals(tmpFocus.getImplicitHydrogenCount(), 0)) {
            return null;
        }
        IBond tmpCutBond = aMolecule.getBond(tmpFocus, tmpCutCarriers.getFirst());
        if (Objects.isNull(tmpCutBond) || tmpCutBond.getOrder() != IBond.Order.SINGLE) {
            return null;
        }
        //the cut neighbour became the only (implicit) hydrogen atom of the centre, which takes its place
        Map<IAtom, IAtom> tmpAtomMap = new HashMap<>(anAtomMap);
        tmpAtomMap.put(tmpCutCarriers.getFirst(), anAtomMap.get(tmpFocus));
        return anElement.map(tmpAtomMap, aBondMap);
    }

    /**
     * Maps a double bond stereo element of the molecule onto the fragment, see
     * {@link #addStereoElements(IAtomContainer, int[], IAtomContainer, boolean)}.
     *
     * @param aMolecule the prepared molecule
     * @param anElement the double bond element of the molecule
     * @param anAtomMap map of the molecule atoms to the fragment atoms
     * @param aBondMap map of the molecule bonds to the fragment bonds
     * @param isSaturated whether cut bonds were saturated with implicit hydrogen atoms
     * @return the element for the fragment or null if it cannot be transferred
     */
    @SuppressWarnings({"rawtypes", "unchecked"})
    private static IStereoElement mapDoubleBondElement(IAtomContainer aMolecule, IDoubleBondStereochemistry anElement,
                                                       Map<IAtom, IAtom> anAtomMap, Map<IBond, IBond> aBondMap,
                                                       boolean isSaturated) {
        IBond tmpDoubleBond = anElement.getStereoBond();
        if (!aBondMap.containsKey(tmpDoubleBond)) {
            return null;
        }
        Map<IBond, IBond> tmpBondMap = aBondMap;
        boolean tmpIsInverted = false;
        for (IBond tmpCarrier : anElement.getBonds()) {
            if (aBondMap.containsKey(tmpCarrier)) {
                continue;
            }
            if (!isSaturated) {
                return null;
            }
            //the referenced substituent was cut, refer to the other substituent on this end instead
            IAtom tmpEndAtom = tmpCarrier.contains(tmpDoubleBond.getBegin()) ? tmpDoubleBond.getBegin() : tmpDoubleBond.getEnd();
            IBond tmpOtherCarrier = null;
            for (IBond tmpBond : aMolecule.getConnectedBondsList(tmpEndAtom)) {
                if (!tmpBond.equals(tmpDoubleBond) && !tmpBond.equals(tmpCarrier) && aBondMap.containsKey(tmpBond)) {
                    tmpOtherCarrier = tmpBond;
                }
            }
            if (Objects.isNull(tmpOtherCarrier)) {
                //only hydrogen atoms are left on this end
                return null;
            }
            if (tmpBondMap == aBondMap) {
                tmpBondMap = new HashMap<>(aBondMap);
            }
            tmpBondMap.put(tmpCarrier, aBondMap.get(tmpOtherCarrier));
            tmpIsInverted = !tmpIsInverted;
        }
        IStereoElement tmpMappedElement = anElement.map(anAtomMap, tmpBondMap);
        if (tmpIsInverted) {
            //the other substituent lies on the opposite side
            tmpMappedElement.setConfigOrder(tmpMappedElement.getConfigOrder() == IStereoElement.TOGETHER
                    ? IStereoElement.OPPOSITE : IStereoElement.TOGETHER);
        }
        return tmpMappedElement;
    }

    /**
     * Returns those of the given stereo elements of the fragment that describe a stereogenic unit of the fragment.
     * Tetrahedral and double bond elements are checked with the stereocentre perception of the CDK
     * ({@link Stereocenters}), which works on the constitution: an element is dropped if its central atom or one of its
     * double bond atoms is no stereocentre, e.g. because it carries two hydrogen atoms or two constitutionally
     * equivalent terminal ligands, or because it has an open valence. If an atom has constitutionally equivalent
     * ligands with further atoms (potential or para stereocentre), it is only stereogenic if these ligands differ in
     * their configuration; the element is then kept only if another stereo element of the fragment that is kept itself
     * lies in these ligands (e.g. the pseudo-asymmetric middle carbon atom of ribitol and xylitol), and dropped otherwise
     * (e.g. 3-methylpentan-3-ol). Whether ligands with the same constitution and the same configuration make a unit
     * non-stereogenic is not checked here. Elements of other types are returned unchanged.
     *
     * @param aFragment the fragment, without stereo elements
     * @param anElementList stereo elements mapped onto the fragment
     * @return stereo elements to keep, in the given order
     */
    @SuppressWarnings("rawtypes")
    static List<IStereoElement> getStereogenicElements(IAtomContainer aFragment, List<IStereoElement> anElementList) {
        Stereocenters tmpStereocenters = Stereocenters.of(aFragment);
        int[][] tmpAdjacencyList = GraphUtil.toAdjList(aFragment);
        long[] tmpSymmetryClasses = Canon.symmetry(aFragment, tmpAdjacencyList);
        //central atoms and double bond atoms of the elements, null for other element types
        List<int[]> tmpStereoAtomsOfElements = new ArrayList<>(anElementList.size());
        for (IStereoElement tmpElement : anElementList) {
            if (tmpElement instanceof ITetrahedralChirality tmpTetrahedralElement) {
                tmpStereoAtomsOfElements.add(new int[] {aFragment.indexOf(tmpTetrahedralElement.getFocus())});
            } else if (tmpElement instanceof IDoubleBondStereochemistry tmpDoubleBondElement) {
                tmpStereoAtomsOfElements.add(new int[] {aFragment.indexOf(tmpDoubleBondElement.getStereoBond().getBegin()),
                        aFragment.indexOf(tmpDoubleBondElement.getStereoBond().getEnd())});
            } else {
                tmpStereoAtomsOfElements.add(null);
            }
        }
        //elements with an atom that is no stereocentre are dropped right away
        boolean[] tmpIsKept = new boolean[anElementList.size()];
        for (int i = 0; i < anElementList.size(); i++) {
            tmpIsKept[i] = true;
            if (!Objects.isNull(tmpStereoAtomsOfElements.get(i))) {
                for (int tmpAtomIndex : tmpStereoAtomsOfElements.get(i)) {
                    if (tmpStereocenters.stereocenterType(tmpAtomIndex) == Stereocenters.Stereocenter.Non) {
                        tmpIsKept[i] = false;
                    }
                }
            }
        }
        //elements with equivalent ligands need another kept element in these ligands; dropping an element can take
        // this support from another one, so this is repeated until nothing changes anymore
        boolean tmpHasChanged;
        do {
            tmpHasChanged = false;
            for (int i = 0; i < anElementList.size(); i++) {
                int[] tmpStereoAtoms = tmpStereoAtomsOfElements.get(i);
                if (!tmpIsKept[i] || Objects.isNull(tmpStereoAtoms)) {
                    continue;
                }
                //atoms of the other kept elements, which can make a unit with equivalent ligands stereogenic
                boolean[] tmpIsAtomOfOtherElement = new boolean[aFragment.getAtomCount()];
                for (int j = 0; j < tmpStereoAtomsOfElements.size(); j++) {
                    if (j != i && tmpIsKept[j] && !Objects.isNull(tmpStereoAtomsOfElements.get(j))) {
                        for (int tmpAtomIndex : tmpStereoAtomsOfElements.get(j)) {
                            tmpIsAtomOfOtherElement[tmpAtomIndex] = true;
                        }
                    }
                }
                for (int tmpAtomIndex : tmpStereoAtoms) {
                    if (tmpStereocenters.stereocenterType(tmpAtomIndex) != Stereocenters.Stereocenter.True
                            && !PatternFragmentationUtil.hasStereoInEquivalentLigands(tmpAtomIndex, tmpStereoAtoms, tmpAdjacencyList,
                                    tmpSymmetryClasses, tmpIsAtomOfOtherElement)) {
                        tmpIsKept[i] = false;
                        tmpHasChanged = true;
                        break;
                    }
                }
            }
        } while (tmpHasChanged);
        List<IStereoElement> tmpStereogenicElements = new ArrayList<>(anElementList.size());
        for (int i = 0; i < anElementList.size(); i++) {
            if (tmpIsKept[i]) {
                tmpStereogenicElements.add(anElementList.get(i));
            }
        }
        return tmpStereogenicElements;
    }

    /**
     * Checks whether the constitutionally equivalent ligands of the given atom contain an atom of another stereo
     * element. The ligands are followed through the fragment without passing the atoms of the element itself.
     *
     * @param anAtomIndex index of the central atom or double bond atom
     * @param anElementAtoms indices of the central atom or both double bond atoms of the element
     * @param anAdjacencyList adjacency list of the fragment
     * @param aSymmetryClasses constitutional symmetry classes of the atoms of the fragment
     * @param anIsAtomOfOtherElementArray flags of the atoms of the other stereo elements, indexed by atom index
     * @return true if an atom of another element lies in the equivalent ligands, or if there are no equivalent ligands
     */
    private static boolean hasStereoInEquivalentLigands(int anAtomIndex, int[] anElementAtoms, int[][] anAdjacencyList,
                                                        long[] aSymmetryClasses, boolean[] anIsAtomOfOtherElementArray) {
        boolean[] tmpIsVisited = new boolean[anAdjacencyList.length];
        for (int tmpElementAtom : anElementAtoms) {
            tmpIsVisited[tmpElementAtom] = true;
        }
        Deque<Integer> tmpQueue = new ArrayDeque<>();
        for (int tmpLigand : anAdjacencyList[anAtomIndex]) {
            if (tmpIsVisited[tmpLigand]) {
                continue;
            }
            for (int tmpOtherLigand : anAdjacencyList[anAtomIndex]) {
                if (tmpOtherLigand != tmpLigand && !tmpIsVisited[tmpOtherLigand]
                        && aSymmetryClasses[tmpOtherLigand] == aSymmetryClasses[tmpLigand]) {
                    tmpQueue.add(tmpLigand);
                    break;
                }
            }
        }
        if (tmpQueue.isEmpty()) {
            //the stereocentre perception has another reason, keep the element
            return true;
        }
        for (int tmpLigand : tmpQueue) {
            tmpIsVisited[tmpLigand] = true;
        }
        while (!tmpQueue.isEmpty()) {
            int tmpAtom = tmpQueue.poll();
            if (anIsAtomOfOtherElementArray[tmpAtom]) {
                return true;
            }
            for (int tmpNeighbour : anAdjacencyList[tmpAtom]) {
                if (!tmpIsVisited[tmpNeighbour]) {
                    tmpIsVisited[tmpNeighbour] = true;
                    tmpQueue.add(tmpNeighbour);
                }
            }
        }
        return false;
    }

    /**
     * Checks whether the given focus or carrier of a stereo element is an atom or bond that is part of the fragment.
     *
     * @param anObject focus or carrier of a stereo element
     * @param anAtomMap map of the molecule atoms to the fragment atoms
     * @param aBondMap map of the molecule bonds to the fragment bonds
     * @return true if the object is a mapped atom or bond
     */
    private static boolean isMapped(Object anObject, Map<IAtom, IAtom> anAtomMap, Map<IBond, IBond> aBondMap) {
        if (anObject instanceof IAtom tmpAtom) {
            return anAtomMap.containsKey(tmpAtom);
        }
        if (anObject instanceof IBond tmpBond) {
            return aBondMap.containsKey(tmpBond);
        }
        return false;
    }
}
