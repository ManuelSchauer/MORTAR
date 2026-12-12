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

import org.openscience.cdk.graph.Cycles;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IChemObjectBuilder;
import org.openscience.cdk.interfaces.ILonePair;
import org.openscience.cdk.interfaces.IPseudoAtom;
import org.openscience.cdk.interfaces.ISingleElectron;
import org.openscience.cdk.interfaces.IStereoElement;
import org.openscience.cdk.stereo.Stereocenters;
import org.openscience.cdk.tools.manipulator.AtomContainerManipulator;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;

/**
 * Extracts the ring substituents of a molecule following the approach of P. Ertl (see references below): every
 * exocyclic single bond at a ring atom is cut on its own ("1-cut" principle), and the part of the molecule that is
 * separated from the ring by this cut is returned as a substituent, optionally together with the remaining part
 * ("core"). The class is a pure CDK implementation without any dependency on the MORTAR GUI or model, so it can be
 * reused e.g. for a data-set-wide matched molecular pair analysis based on (core, substituent) tuples.
 *
 * <p><b>Algorithm.</b>
 * <ol>
 *     <li>The input molecule is cloned, it is never changed. Explicit hydrogen atoms of the clone are suppressed with
 *     {@link AtomContainerManipulator#suppressHydrogens(IAtomContainer)}, which works in place and adapts the stereo
 *     elements (a suppressed hydrogen ligand is replaced by the focus atom). Hydrogen atoms that the CDK does not
 *     suppress, e.g. isotopic hydrogen atoms like deuterium or charged hydrogen atoms, remain explicit atoms and are
 *     simply part of the structure; they are never cut off and never counted as heavy atoms. Ring atoms and bonds
 *     are then always perceived anew with {@link Cycles#markRingAtomsAndBonds(IAtomContainer)}, incoming ring flags
 *     are ignored.</li>
 *     <li>A molecule without ring atoms gives no substituents.</li>
 *     <li>Candidate bonds for a cut are all bonds that are not in a ring, not flagged as aromatic, of order single
 *     (or double, if {@link Settings#cutExocyclicDoubleBonds()} is set), that have at least one ring atom as end
 *     atom, and whose end atoms are neither hydrogen atoms nor pseudo atoms (atomic number 0 or null, or
 *     {@link IPseudoAtom}). Bonds between two ring atoms ("ring-ring bonds", e.g. the biaryl bond) are candidates
 *     only if {@link Settings#cutRingRingBonds()} is set.</li>
 *     <li>Every candidate bond is evaluated on its own, independent of all other candidate bonds. The two sides of the
 *     bond are determined by a graph traversal from each end atom that does not cross the bond (the bond is a bridge,
 *     so the sides are disjoint). Disconnected parts of the input molecule, e.g. counter ions or solvent molecules,
 *     are never reached and therefore never appear in a fragment or in a heavy atom count.
 *     <ul>
 *         <li>Ring-chain bond: only the side of the non-ring atom is a substituent candidate, the side of the ring
 *         atom is the core (so toluene gives methyl, never phenyl).</li>
 *         <li>Ring-ring bond: both sides are tested, each one as substituent with the other one as core.</li>
 *     </ul>
 *     A side is accepted as substituent if its heavy atom count (HAC, atoms with an atomic number greater than one)
 *     lies within {@link Settings#minSubstituentHeavyAtoms()} and {@link Settings#maxSubstituentHeavyAtoms()} and
 *     its HAC relates to the HAC of the core as required by {@link Settings#sizeRelation()}. The default size
 *     relation is {@link SizeRelation#NONE}, i.e. only the absolute limits apply (by default 1 to 12 heavy atoms):
 *     biphenyl gives phenyl twice, 4-fluorobiphenyl gives fluoro, phenyl and 4-fluorophenyl, dodecylbenzene gives
 *     dodecyl, tert-butylcyclopropane gives tert-butyl, and diphenylmethane gives benzyl twice; toluene still gives
 *     only methyl because of the ring-chain rule above. If a size relation is set, it applies to both bond types,
 *     so e.g. tert-butylcyclopropane and diphenylmethane give no substituents with
 *     {@link SizeRelation#SMALLER_OR_EQUAL_TO_CORE}.</li>
 *     <li>The substituent (and the core, if {@link Settings#buildCores()} is set) is built as a new atom container
 *     from copies of the atoms of its side, in the relative atom order of the input, and all bonds between them. The
 *     open valence at the cut atom is capped either with a pseudo atom ('*', appended as last atom, bonded with the
 *     order of the cut bond) or with implicit hydrogen atoms (the implicit hydrogen count of the cut atom is raised
 *     by the order of the cut bond), see {@link AttachmentMode}. No atom typing and no hydrogen adding is done on the
 *     fragments. Molecule-level properties are not copied.</li>
 *     <li>Stereo elements are transferred, if {@link Settings#preserveStereochemistry()} is set (otherwise the
 *     fragments carry no stereo elements at all). Elements entirely inside a fragment are mapped onto its atoms and
 *     bonds. With pseudo atom capping, a cut-off ligand of a tetrahedral centre at the cut atom is replaced by the
 *     pseudo atom, and a cut carrier bond of a double bond element by the new attachment bond, at the same carrier
 *     position, so the configuration is preserved exactly. With hydrogen capping, a tetrahedral centre at the cut
 *     atom keeps its configuration with the focus atom in place of the cut-off ligand (the CDK convention for an
 *     implicit hydrogen atom) only if it had no hydrogen atom before, otherwise it is dropped; a double bond element
 *     whose carrier was cut gets the bond to the other substituent of that double bond atom as new carrier with
 *     inverted configuration, or is dropped if there is no other substituent. Elements whose focus is the cut bond
 *     (e.g. a cut exocyclic double bond, or an atropisomeric axis on a cut ring-ring bond) are dropped. All other
 *     element types (e.g. extended tetrahedral, atropisomeric) are kept only if all their atoms and bonds are part
 *     of the fragment. Finally, tetrahedral and double bond elements whose atoms were stereogenic in the molecule but
 *     are not stereogenic in the finished fragment any more (perceived with the CDK class {@link Stereocenters}, e.g.
 *     the remaining centre of a 1,4-disubstituted cyclohexane core after hydrogen capping) are removed.</li>
 *     <li>The cuts are returned in the order of the cut bonds in the input molecule. A ring-ring bond that yields
 *     two cuts gives first the cut with the side of its end atom ({@link IBond#getEnd()}) as substituent, then the
 *     cut with the side of its begin atom ({@link IBond#getBegin()}) as substituent.</li>
 * </ol>
 *
 * <p><b>Nested and overlapping substituents are intended.</b> Since every bond is cut on its own, composite
 * substituents stay whole (e.g. 4-fluorophenyl or benzyl), while their own ring substituents (e.g. -F) are extracted
 * additionally by their own cuts. There is no deduplication either: mesitylene gives three methyl cuts. A consequence
 * of the ring-chain rule is that in a structure core-O-phenyl the cut core|O-phenyl gives phenoxy, while the cut
 * core-O|phenyl has the non-ring side core-O as substituent candidate, which is accepted only if it is small enough
 * (by the maximum heavy atom count and, if set, the size relation); phenyl is never extracted on its own there.
 *
 * <p><b>Deliberately not in scope.</b>
 * <ul>
 *     <li>No aromaticity perception: the extractor only reads the existing aromatic flags of atoms and bonds and
 *     copies them to the fragments. The caller is responsible for perceiving aromaticity beforehand if aromatic
 *     fragments are wanted (aromatic bonds are never cut).</li>
 *     <li>No tautomer or charge standardisation, e.g. a charge-separated nitro group stays as given.</li>
 *     <li>Exocyclic double bonds (=O of lactams, pyridones and quinones, =CH2, =NH) are not cut by default.</li>
 *     <li>No special handling of metals or other inorganic atoms.</li>
 * </ul>
 *
 * <p><b>Thread safety.</b> An instance is immutable after construction and holds no caches or shared generators, so
 * one instance can be used concurrently from many threads. The input molecule is only read (it is cloned), so
 * concurrent calls with different input molecules are safe. All returned containers are independent of each other and
 * of the input molecule.
 *
 * <p>References:
 * <ul>
 *     <li>P. Ertl, "A Cheminformatics Analysis of Substituents in Bioactive Molecules and Their Bioisosteric
 *     Replacement Network", J. Chem. Inf. Model. 2026, 66 (22), 14597-14602,
 *     <a href="https://doi.org/10.1021/acs.jcim.6c03454">DOI: 10.1021/acs.jcim.6c03454</a></li>
 *     <li>P. Ertl, "Structural diversity and chemical space of natural product substituents across different organism
 *     groups", Bioorg. Med. Chem. 2027, 144, 118847 (published online in November 2026),
 *     <a href="https://doi.org/10.1016/j.bmc.2026.118847">DOI: 10.1016/j.bmc.2026.118847</a></li>
 * </ul>
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ErtlSubstituentExtractor {
    //<editor-fold desc="Enum AttachmentMode">
    /**
     * Enumeration of the ways to cap the open valence at the cut atom of a fragment.
     */
    public enum AttachmentMode {
        /**
         * The open valence is capped with a pseudo atom ('*', atomic number 0, no implicit hydrogen atoms, no formal
         * charge, no mass number) that is bonded to the cut atom with the order of the cut bond. The implicit hydrogen
         * count of the cut atom is not changed.
         */
        PSEUDO_ATOM,
        /**
         * The open valence is capped with implicit hydrogen atoms, i.e. the implicit hydrogen count of the cut atom is
         * raised by the order of the cut bond (1 or 2).
         */
        HYDROGEN
    }
    //</editor-fold>
    //
    //<editor-fold desc="Enum SizeRelation">
    /**
     * Enumeration of the required relations between the heavy atom counts of a substituent and its core.
     */
    public enum SizeRelation {
        /**
         * The heavy atom count of the core is not considered.
         */
        NONE,
        /**
         * The substituent must not have more heavy atoms than the core.
         */
        SMALLER_OR_EQUAL_TO_CORE,
        /**
         * The substituent must have fewer heavy atoms than the core.
         */
        SMALLER_THAN_CORE
    }
    //</editor-fold>
    //
    //<editor-fold desc="Record Settings">
    /**
     * Immutable settings of the extractor.
     *
     * @param minSubstituentHeavyAtoms minimum heavy atom count of a substituent (inclusive, at least 1)
     * @param maxSubstituentHeavyAtoms maximum heavy atom count of a substituent (inclusive, at least the minimum)
     * @param sizeRelation required relation between the heavy atom counts of substituent and core
     * @param cutRingRingBonds true if exocyclic bonds between two ring atoms (e.g. biaryl bonds) are cut
     * @param cutExocyclicDoubleBonds true if exocyclic double bonds at ring atoms (e.g. C=O of a cyclic ketone) are cut
     *                                in addition to single bonds
     * @param attachmentMode way to cap the open valence at the cut atom
     * @param preserveStereochemistry true if stereo elements are transferred to the fragments
     * @param buildCores true if the core is built for every cut in addition to the substituent
     */
    public record Settings(int minSubstituentHeavyAtoms, int maxSubstituentHeavyAtoms, SizeRelation sizeRelation,
                           boolean cutRingRingBonds, boolean cutExocyclicDoubleBonds, AttachmentMode attachmentMode,
                           boolean preserveStereochemistry, boolean buildCores) {
        /**
         * Default minimum heavy atom count of a substituent.
         */
        public static final int MIN_SUBSTITUENT_HEAVY_ATOMS_DEFAULT = 1;
        /**
         * Default maximum heavy atom count of a substituent.
         */
        public static final int MAX_SUBSTITUENT_HEAVY_ATOMS_DEFAULT = 12;
        /**
         * Default size relation between substituent and core: no restriction, only the absolute heavy atom limits
         * apply.
         */
        public static final SizeRelation SIZE_RELATION_DEFAULT = SizeRelation.NONE;
        /**
         * Default setting for cutting ring-ring bonds.
         */
        public static final boolean CUT_RING_RING_BONDS_DEFAULT = true;
        /**
         * Default setting for cutting exocyclic double bonds.
         */
        public static final boolean CUT_EXOCYCLIC_DOUBLE_BONDS_DEFAULT = false;
        /**
         * Default attachment mode.
         */
        public static final AttachmentMode ATTACHMENT_MODE_DEFAULT = AttachmentMode.PSEUDO_ATOM;
        /**
         * Default setting for preserving stereochemistry.
         */
        public static final boolean PRESERVE_STEREOCHEMISTRY_DEFAULT = true;
        /**
         * Default setting for building the cores.
         */
        public static final boolean BUILD_CORES_DEFAULT = false;
        //
        /**
         * Validates the settings.
         *
         * @throws IllegalArgumentException if the minimum heavy atom count is smaller than 1 or the maximum heavy atom
         *                                  count is smaller than the minimum
         * @throws NullPointerException if the size relation or the attachment mode is null
         */
        public Settings {
            Objects.requireNonNull(sizeRelation, "sizeRelation (instance of SizeRelation) is null.");
            Objects.requireNonNull(attachmentMode, "attachmentMode (instance of AttachmentMode) is null.");
            if (minSubstituentHeavyAtoms < 1) {
                throw new IllegalArgumentException("The minimum substituent heavy atom count must be at least 1 but is "
                        + minSubstituentHeavyAtoms + ".");
            }
            if (maxSubstituentHeavyAtoms < minSubstituentHeavyAtoms) {
                throw new IllegalArgumentException("The maximum substituent heavy atom count (" + maxSubstituentHeavyAtoms
                        + ") must not be smaller than the minimum (" + minSubstituentHeavyAtoms + ").");
            }
        }
        //
        /**
         * Returns the default settings: substituents with 1 to 12 heavy atoms without size relation to the core,
         * ring-ring bonds are cut, exocyclic double bonds are not, pseudo atom capping, stereochemistry is preserved,
         * cores are not built.
         *
         * @return default settings
         */
        public static Settings defaults() {
            return new Settings(Settings.MIN_SUBSTITUENT_HEAVY_ATOMS_DEFAULT, Settings.MAX_SUBSTITUENT_HEAVY_ATOMS_DEFAULT,
                    Settings.SIZE_RELATION_DEFAULT, Settings.CUT_RING_RING_BONDS_DEFAULT,
                    Settings.CUT_EXOCYCLIC_DOUBLE_BONDS_DEFAULT, Settings.ATTACHMENT_MODE_DEFAULT,
                    Settings.PRESERVE_STEREOCHEMISTRY_DEFAULT, Settings.BUILD_CORES_DEFAULT);
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="Record SubstituentCut">
    /**
     * Result of a single cut. The containers are new, independent objects; the original objects refer to the input
     * molecule given to {@link #extract(IAtomContainer)} (not to an internal copy).
     *
     * @param substituent the substituent, capped as defined by {@link Settings#attachmentMode()}
     * @param core the core, capped in the same way, or null if {@link Settings#buildCores()} is not set
     * @param originalCutBond the cut bond of the input molecule
     * @param originalSubstituentAtom the end atom of the cut bond on the substituent side, atom of the input molecule
     * @param originalCoreAtom the end atom of the cut bond on the core side, atom of the input molecule
     * @param substituentHeavyAtomCount heavy atom count of the substituent (without capping pseudo atom or hydrogen
     *                                  atoms)
     * @param coreHeavyAtomCount heavy atom count of the core (also given if the core is not built)
     */
    public record SubstituentCut(IAtomContainer substituent, IAtomContainer core, IBond originalCutBond,
                                 IAtom originalSubstituentAtom, IAtom originalCoreAtom,
                                 int substituentHeavyAtomCount, int coreHeavyAtomCount) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="Private records and classes">
    /**
     * One side of a candidate cut bond.
     *
     * @param members membership of the atoms of the working molecule (by index)
     * @param heavyAtomCount heavy atom count of the side
     */
    private record Side(boolean[] members, int heavyAtomCount) {
    }
    //
    /**
     * Per-call working data, never shared between calls or threads.
     */
    private static final class WorkingMolecule {
        /**
         * The prepared copy of the input molecule.
         */
        private final IAtomContainer molecule;
        /**
         * Atom indices of the begin atoms of the bonds (by bond index).
         */
        private final int[] bondBegins;
        /**
         * Atom indices of the end atoms of the bonds (by bond index).
         */
        private final int[] bondEnds;
        /**
         * Adjacency list: indices of the bonds of each atom.
         */
        private final int[][] atomBonds;
        /**
         * Stereo elements of the prepared molecule.
         */
        @SuppressWarnings("rawtypes")
        private final List<IStereoElement> stereoElements;
        /**
         * Atoms of the prepared molecule that are not stereogenic, lazily determined, null if not determined yet or if
         * they could not be determined.
         */
        private Set<IAtom> nonStereogenicAtoms;
        /**
         * True if the non-stereogenic atoms were determined (successfully or not).
         */
        private boolean isNonStereogenicAtomsDetermined;
        //
        /**
         * Constructor.
         *
         * @param aMolecule the prepared copy of the input molecule
         */
        @SuppressWarnings("rawtypes")
        private WorkingMolecule(IAtomContainer aMolecule) {
            this.molecule = aMolecule;
            int tmpAtomCount = aMolecule.getAtomCount();
            int tmpBondCount = aMolecule.getBondCount();
            Map<IAtom, Integer> tmpAtomIndexMap = new HashMap<>(tmpAtomCount * 2);
            for (int i = 0; i < tmpAtomCount; i++) {
                tmpAtomIndexMap.put(aMolecule.getAtom(i), i);
            }
            this.bondBegins = new int[tmpBondCount];
            this.bondEnds = new int[tmpBondCount];
            int[] tmpDegrees = new int[tmpAtomCount];
            for (int i = 0; i < tmpBondCount; i++) {
                IBond tmpBond = aMolecule.getBond(i);
                this.bondBegins[i] = tmpAtomIndexMap.get(tmpBond.getBegin());
                this.bondEnds[i] = tmpAtomIndexMap.get(tmpBond.getEnd());
                tmpDegrees[this.bondBegins[i]]++;
                tmpDegrees[this.bondEnds[i]]++;
            }
            this.atomBonds = new int[tmpAtomCount][];
            for (int i = 0; i < tmpAtomCount; i++) {
                this.atomBonds[i] = new int[tmpDegrees[i]];
            }
            int[] tmpFill = new int[tmpAtomCount];
            for (int i = 0; i < tmpBondCount; i++) {
                this.atomBonds[this.bondBegins[i]][tmpFill[this.bondBegins[i]]++] = i;
                this.atomBonds[this.bondEnds[i]][tmpFill[this.bondEnds[i]]++] = i;
            }
            this.stereoElements = new ArrayList<>();
            for (IStereoElement tmpElement : aMolecule.stereoElements()) {
                this.stereoElements.add(tmpElement);
            }
            this.nonStereogenicAtoms = null;
            this.isNonStereogenicAtomsDetermined = false;
        }
        //
        /**
         * Returns the index of the atom on the other side of the given bond.
         *
         * @param aBondIndex bond index
         * @param anAtomIndex index of one end atom of the bond
         * @return index of the other end atom
         */
        private int otherAtom(int aBondIndex, int anAtomIndex) {
            return this.bondBegins[aBondIndex] == anAtomIndex ? this.bondEnds[aBondIndex] : this.bondBegins[aBondIndex];
        }
        //
        /**
         * Returns the atoms of the prepared molecule that are not stereogenic, determined on first request.
         *
         * @return set of non-stereogenic atoms, or null if they could not be determined
         */
        private Set<IAtom> getNonStereogenicAtoms() {
            if (!this.isNonStereogenicAtomsDetermined) {
                this.nonStereogenicAtoms = ErtlSubstituentExtractor.findNonStereogenicAtoms(this.molecule);
                this.isNonStereogenicAtomsDetermined = true;
            }
            return this.nonStereogenicAtoms;
        }
    }
    //
    /**
     * A built fragment together with the data needed to transfer stereo elements.
     *
     * @param container the fragment
     * @param fragmentToWorkingAtomIndices index of the atom of the working molecule for every fragment atom, -1 for the
     *                                     capping pseudo atom
     */
    private record BuiltFragment(IAtomContainer container, int[] fragmentToWorkingAtomIndices) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="Private final variables">
    /**
     * The settings of this extractor.
     */
    private final Settings settings;
    //</editor-fold>
    //
    //<editor-fold desc="Constructors">
    /**
     * Constructor with the default settings, see {@link Settings#defaults()}.
     */
    public ErtlSubstituentExtractor() {
        this(Settings.defaults());
    }
    //
    /**
     * Constructor.
     *
     * @param aSettings settings
     * @throws NullPointerException if the settings are null
     */
    public ErtlSubstituentExtractor(Settings aSettings) throws NullPointerException {
        this.settings = Objects.requireNonNull(aSettings, "aSettings (instance of Settings) is null.");
    }
    //</editor-fold>
    //
    //<editor-fold desc="Public methods">
    /**
     * Returns the settings of this extractor.
     *
     * @return settings
     */
    public Settings getSettings() {
        return this.settings;
    }
    //
    /**
     * Extracts the ring substituents of the given molecule, see the class documentation. The molecule is not changed.
     * Aromaticity is not perceived, existing aromatic flags are used.
     *
     * @param aMolecule molecule
     * @return unmodifiable list of the cuts in the order of the cut bonds of the input molecule, empty if the molecule
     *         has no ring atoms or no accepted cuts
     * @throws NullPointerException if the molecule is null
     */
    public List<SubstituentCut> extract(IAtomContainer aMolecule) throws NullPointerException {
        Objects.requireNonNull(aMolecule, "aMolecule (instance of IAtomContainer) is null.");
        if (aMolecule.isEmpty()) {
            return Collections.emptyList();
        }
        IAtomContainer tmpClone;
        try {
            tmpClone = aMolecule.clone();
        } catch (CloneNotSupportedException anException) {
            throw new IllegalStateException("The molecule could not be cloned.", anException);
        }
        //the clone has the atom and bond order of the input; remember the input indices before hydrogen suppression
        Map<IAtom, Integer> tmpCloneAtomToInputIndexMap = new HashMap<>(tmpClone.getAtomCount() * 2);
        for (int i = 0; i < tmpClone.getAtomCount(); i++) {
            tmpCloneAtomToInputIndexMap.put(tmpClone.getAtom(i), i);
        }
        Map<IBond, Integer> tmpCloneBondToInputIndexMap = new HashMap<>(tmpClone.getBondCount() * 2);
        for (int i = 0; i < tmpClone.getBondCount(); i++) {
            tmpCloneBondToInputIndexMap.put(tmpClone.getBond(i), i);
        }
        //works in place (verified for CDK 2.13); hydrogen atoms that cannot be suppressed (e.g. isotopes) stay
        IAtomContainer tmpPrepared = AtomContainerManipulator.suppressHydrogens(tmpClone);
        for (IAtom tmpAtom : tmpPrepared.atoms()) {
            tmpAtom.setIsInRing(false);
        }
        for (IBond tmpBond : tmpPrepared.bonds()) {
            tmpBond.setIsInRing(false);
        }
        Cycles.markRingAtomsAndBonds(tmpPrepared);
        boolean tmpHasRingAtom = false;
        for (IAtom tmpAtom : tmpPrepared.atoms()) {
            if (tmpAtom.isInRing()) {
                tmpHasRingAtom = true;
                break;
            }
        }
        if (!tmpHasRingAtom) {
            return Collections.emptyList();
        }
        WorkingMolecule tmpWorking = new WorkingMolecule(tmpPrepared);
        List<SubstituentCut> tmpCuts = new ArrayList<>();
        //bonds of the prepared molecule are in the relative order of the input bonds
        for (int tmpBondIndex = 0; tmpBondIndex < tmpPrepared.getBondCount(); tmpBondIndex++) {
            IBond tmpBond = tmpPrepared.getBond(tmpBondIndex);
            if (!this.isCandidateBond(tmpBond)) {
                continue;
            }
            int tmpBegin = tmpWorking.bondBegins[tmpBondIndex];
            int tmpEnd = tmpWorking.bondEnds[tmpBondIndex];
            boolean tmpIsBeginInRing = tmpBond.getBegin().isInRing();
            boolean tmpIsEndInRing = tmpBond.getEnd().isInRing();
            if (tmpIsBeginInRing && tmpIsEndInRing) {
                Side tmpBeginSide = ErtlSubstituentExtractor.collectSide(tmpWorking, tmpBegin, tmpBondIndex);
                Side tmpEndSide = ErtlSubstituentExtractor.collectSide(tmpWorking, tmpEnd, tmpBondIndex);
                //fixed order: end atom side as substituent first, then begin atom side
                this.addCutIfAccepted(tmpCuts, tmpWorking, aMolecule, tmpCloneAtomToInputIndexMap,
                        tmpCloneBondToInputIndexMap, tmpBondIndex, tmpEnd, tmpEndSide, tmpBegin, tmpBeginSide);
                this.addCutIfAccepted(tmpCuts, tmpWorking, aMolecule, tmpCloneAtomToInputIndexMap,
                        tmpCloneBondToInputIndexMap, tmpBondIndex, tmpBegin, tmpBeginSide, tmpEnd, tmpEndSide);
            } else {
                int tmpRingAtom = tmpIsBeginInRing ? tmpBegin : tmpEnd;
                int tmpChainAtom = tmpIsBeginInRing ? tmpEnd : tmpBegin;
                Side tmpSubstituentSide = ErtlSubstituentExtractor.collectSide(tmpWorking, tmpChainAtom, tmpBondIndex);
                if (!this.isSubstituentSizeAccepted(tmpSubstituentSide.heavyAtomCount(), Integer.MAX_VALUE)) {
                    //early exit before traversing the (usually larger) core side
                    continue;
                }
                Side tmpCoreSide = ErtlSubstituentExtractor.collectSide(tmpWorking, tmpRingAtom, tmpBondIndex);
                this.addCutIfAccepted(tmpCuts, tmpWorking, aMolecule, tmpCloneAtomToInputIndexMap,
                        tmpCloneBondToInputIndexMap, tmpBondIndex, tmpChainAtom, tmpSubstituentSide, tmpRingAtom,
                        tmpCoreSide);
            }
        }
        return Collections.unmodifiableList(tmpCuts);
    }
    //</editor-fold>
    //
    //<editor-fold desc="Public static methods">
    /**
     * Counts the heavy atoms in the given collection, i.e. the atoms with an atomic number greater than one. Hydrogen
     * atoms (including isotopes like deuterium) and pseudo atoms are not counted.
     *
     * @param anAtomCollection atoms
     * @return heavy atom count
     * @throws NullPointerException if the collection is null
     */
    public static int countHeavyAtoms(Collection<IAtom> anAtomCollection) throws NullPointerException {
        Objects.requireNonNull(anAtomCollection, "anAtomCollection (instance of Collection<IAtom>) is null.");
        int tmpCount = 0;
        for (IAtom tmpAtom : anAtomCollection) {
            if (ErtlSubstituentExtractor.isHeavyAtom(tmpAtom)) {
                tmpCount++;
            }
        }
        return tmpCount;
    }
    //</editor-fold>
    //
    //<editor-fold desc="Private methods">
    /**
     * Checks whether the given bond of the prepared molecule is a candidate for a cut, see the class documentation.
     *
     * @param aBond bond with perceived ring flags
     * @return true if the bond may be cut
     */
    private boolean isCandidateBond(IBond aBond) {
        if (aBond.isInRing() || aBond.isAromatic()) {
            return false;
        }
        IBond.Order tmpOrder = aBond.getOrder();
        if (tmpOrder != IBond.Order.SINGLE
                && !(tmpOrder == IBond.Order.DOUBLE && this.settings.cutExocyclicDoubleBonds())) {
            return false;
        }
        IAtom tmpBegin = aBond.getBegin();
        IAtom tmpEnd = aBond.getEnd();
        if (!ErtlSubstituentExtractor.isHeavyAtom(tmpBegin) || !ErtlSubstituentExtractor.isHeavyAtom(tmpEnd)) {
            return false;
        }
        boolean tmpIsBeginInRing = tmpBegin.isInRing();
        boolean tmpIsEndInRing = tmpEnd.isInRing();
        if (!tmpIsBeginInRing && !tmpIsEndInRing) {
            return false;
        }
        return !(tmpIsBeginInRing && tmpIsEndInRing) || this.settings.cutRingRingBonds();
    }
    //
    /**
     * Checks the heavy atom count of a substituent candidate against the size limits and the size relation.
     *
     * @param aSubstituentHeavyAtomCount heavy atom count of the substituent candidate
     * @param aCoreHeavyAtomCount heavy atom count of the core
     * @return true if the candidate is accepted
     */
    private boolean isSubstituentSizeAccepted(int aSubstituentHeavyAtomCount, int aCoreHeavyAtomCount) {
        if (aSubstituentHeavyAtomCount < this.settings.minSubstituentHeavyAtoms()
                || aSubstituentHeavyAtomCount > this.settings.maxSubstituentHeavyAtoms()) {
            return false;
        }
        return switch (this.settings.sizeRelation()) {
            case NONE -> true;
            case SMALLER_OR_EQUAL_TO_CORE -> aSubstituentHeavyAtomCount <= aCoreHeavyAtomCount;
            case SMALLER_THAN_CORE -> aSubstituentHeavyAtomCount < aCoreHeavyAtomCount;
        };
    }
    //
    /**
     * Checks the given side as substituent against the other side as core and, if accepted, builds the fragments and
     * adds the cut to the list.
     *
     * @param aCutList list to add the cut to
     * @param aWorking working molecule
     * @param anInputMolecule the input molecule
     * @param aCloneAtomToInputIndexMap map of the atoms of the working molecule to the atom indices of the input
     * @param aCloneBondToInputIndexMap map of the bonds of the working molecule to the bond indices of the input
     * @param aBondIndex index of the cut bond in the working molecule
     * @param aSubstituentAtom index of the end atom of the cut bond on the substituent side
     * @param aSubstituentSide substituent side
     * @param aCoreAtom index of the end atom of the cut bond on the core side
     * @param aCoreSide core side
     */
    private void addCutIfAccepted(List<SubstituentCut> aCutList, WorkingMolecule aWorking, IAtomContainer anInputMolecule,
                                  Map<IAtom, Integer> aCloneAtomToInputIndexMap,
                                  Map<IBond, Integer> aCloneBondToInputIndexMap, int aBondIndex,
                                  int aSubstituentAtom, Side aSubstituentSide, int aCoreAtom, Side aCoreSide) {
        if (!this.isSubstituentSizeAccepted(aSubstituentSide.heavyAtomCount(), aCoreSide.heavyAtomCount())) {
            return;
        }
        IAtomContainer tmpSubstituent = this.buildFragment(aWorking, aSubstituentSide.members(), aSubstituentAtom,
                aCoreAtom, aBondIndex);
        IAtomContainer tmpCore = this.settings.buildCores()
                ? this.buildFragment(aWorking, aCoreSide.members(), aCoreAtom, aSubstituentAtom, aBondIndex)
                : null;
        IAtomContainer tmpPrepared = aWorking.molecule;
        Integer tmpInputBondIndex = aCloneBondToInputIndexMap.get(tmpPrepared.getBond(aBondIndex));
        Integer tmpInputSubstituentAtomIndex = aCloneAtomToInputIndexMap.get(tmpPrepared.getAtom(aSubstituentAtom));
        Integer tmpInputCoreAtomIndex = aCloneAtomToInputIndexMap.get(tmpPrepared.getAtom(aCoreAtom));
        if (tmpInputBondIndex == null || tmpInputSubstituentAtomIndex == null || tmpInputCoreAtomIndex == null) {
            //should not happen, hydrogen suppression keeps the identity of the remaining atoms and bonds
            throw new IllegalStateException("Atoms or bonds of the working copy could not be traced back to the input molecule.");
        }
        aCutList.add(new SubstituentCut(tmpSubstituent, tmpCore, anInputMolecule.getBond(tmpInputBondIndex),
                anInputMolecule.getAtom(tmpInputSubstituentAtomIndex), anInputMolecule.getAtom(tmpInputCoreAtomIndex),
                aSubstituentSide.heavyAtomCount(), aCoreSide.heavyAtomCount()));
    }
    //
    /**
     * Builds a fragment from the given side of a cut bond, caps the open valence at the cut atom, and transfers the
     * stereo elements if required.
     *
     * @param aWorking working molecule
     * @param aMembers membership of the atoms of the working molecule in the fragment (by index)
     * @param aCutAtom index of the end atom of the cut bond in the fragment
     * @param aCutNeighbour index of the end atom of the cut bond outside the fragment
     * @param aCutBondIndex index of the cut bond
     * @return new, independent fragment
     */
    private IAtomContainer buildFragment(WorkingMolecule aWorking, boolean[] aMembers, int aCutAtom, int aCutNeighbour,
                                         int aCutBondIndex) {
        IAtomContainer tmpMolecule = aWorking.molecule;
        IChemObjectBuilder tmpBuilder = tmpMolecule.getBuilder();
        IAtomContainer tmpFragment = tmpBuilder.newAtomContainer();
        int tmpAtomCount = tmpMolecule.getAtomCount();
        int[] tmpWorkingToFragment = new int[tmpAtomCount];
        Arrays.fill(tmpWorkingToFragment, -1);
        List<Integer> tmpFragmentToWorking = new ArrayList<>();
        for (int i = 0; i < tmpAtomCount; i++) {
            if (!aMembers[i]) {
                continue;
            }
            IAtom tmpCopy;
            try {
                //an atom (reference) clone is a new, independent atom with all data (element, isotope, charge,
                //implicit hydrogen count, flags, properties, coordinates)
                tmpCopy = tmpMolecule.getAtom(i).clone();
            } catch (CloneNotSupportedException anException) {
                throw new IllegalStateException("An atom could not be cloned.", anException);
            }
            tmpFragment.addAtom(tmpCopy);
            tmpWorkingToFragment[i] = tmpFragment.getAtomCount() - 1;
            tmpFragmentToWorking.add(i);
        }
        IBond[] tmpWorkingToFragmentBonds = new IBond[tmpMolecule.getBondCount()];
        for (int i = 0; i < tmpMolecule.getBondCount(); i++) {
            int tmpBegin = aWorking.bondBegins[i];
            int tmpEnd = aWorking.bondEnds[i];
            if (!aMembers[tmpBegin] || !aMembers[tmpEnd]) {
                continue;
            }
            IBond tmpOriginalBond = tmpMolecule.getBond(i);
            tmpFragment.addBond(tmpWorkingToFragment[tmpBegin], tmpWorkingToFragment[tmpEnd], tmpOriginalBond.getOrder());
            IBond tmpNewBond = tmpFragment.getBond(tmpFragment.getBondCount() - 1);
            tmpNewBond.set(tmpOriginalBond.flags());
            tmpNewBond.setIsAromatic(tmpOriginalBond.isAromatic());
            tmpNewBond.setIsInRing(tmpOriginalBond.isInRing());
            if (tmpOriginalBond.getElectronCount() != null) {
                tmpNewBond.setElectronCount(tmpOriginalBond.getElectronCount());
            }
            Map<Object, Object> tmpProperties = tmpOriginalBond.getProperties();
            if (tmpProperties != null && !tmpProperties.isEmpty()) {
                tmpNewBond.addProperties(tmpProperties);
            }
            tmpWorkingToFragmentBonds[i] = tmpNewBond;
        }
        for (ISingleElectron tmpSingleElectron : tmpMolecule.singleElectrons()) {
            int tmpIndex = tmpMolecule.indexOf(tmpSingleElectron.getAtom());
            if (tmpIndex >= 0 && aMembers[tmpIndex]) {
                tmpFragment.addSingleElectron(tmpWorkingToFragment[tmpIndex]);
            }
        }
        for (ILonePair tmpLonePair : tmpMolecule.lonePairs()) {
            int tmpIndex = tmpMolecule.indexOf(tmpLonePair.getAtom());
            if (tmpIndex >= 0 && aMembers[tmpIndex]) {
                tmpFragment.addLonePair(tmpWorkingToFragment[tmpIndex]);
            }
        }
        //capping of the open valence
        IBond tmpCutBond = tmpMolecule.getBond(aCutBondIndex);
        IAtom tmpFragmentCutAtom = tmpFragment.getAtom(tmpWorkingToFragment[aCutAtom]);
        IAtom tmpCapAtom = null;
        IBond tmpAttachmentBond = null;
        if (this.settings.attachmentMode() == AttachmentMode.PSEUDO_ATOM) {
            IPseudoAtom tmpPseudoAtom = tmpBuilder.newInstance(IPseudoAtom.class, "*");
            tmpPseudoAtom.setAtomicNumber(0);
            tmpPseudoAtom.setImplicitHydrogenCount(0);
            tmpPseudoAtom.setFormalCharge(0);
            tmpPseudoAtom.setMassNumber(null);
            tmpPseudoAtom.setIsAromatic(false);
            tmpPseudoAtom.setIsInRing(false);
            tmpFragment.addAtom(tmpPseudoAtom);
            tmpCapAtom = tmpFragment.getAtom(tmpFragment.getAtomCount() - 1);
            tmpFragmentToWorking.add(-1);
            tmpFragment.addBond(tmpWorkingToFragment[aCutAtom], tmpFragment.getAtomCount() - 1, tmpCutBond.getOrder());
            tmpAttachmentBond = tmpFragment.getBond(tmpFragment.getBondCount() - 1);
            tmpAttachmentBond.setIsAromatic(false);
            tmpAttachmentBond.setIsInRing(false);
        } else {
            int tmpHydrogenCount = Objects.requireNonNullElse(tmpFragmentCutAtom.getImplicitHydrogenCount(), 0);
            tmpFragmentCutAtom.setImplicitHydrogenCount(tmpHydrogenCount + tmpCutBond.getOrder().numeric());
        }
        if (this.settings.preserveStereochemistry() && !aWorking.stereoElements.isEmpty()) {
            int[] tmpFragmentToWorkingArray = new int[tmpFragmentToWorking.size()];
            for (int i = 0; i < tmpFragmentToWorkingArray.length; i++) {
                tmpFragmentToWorkingArray[i] = tmpFragmentToWorking.get(i);
            }
            this.transferStereoElements(aWorking, new BuiltFragment(tmpFragment, tmpFragmentToWorkingArray),
                    tmpWorkingToFragment, tmpWorkingToFragmentBonds, aCutAtom, aCutNeighbour, aCutBondIndex,
                    tmpCapAtom, tmpAttachmentBond);
        }
        return tmpFragment;
    }
    //
    /**
     * Transfers the stereo elements of the working molecule to the fragment and removes elements that lost their
     * stereogenicity, see the class documentation.
     *
     * @param aWorking working molecule
     * @param aFragment the built fragment
     * @param aWorkingToFragment fragment atom index for every atom of the working molecule, -1 if not in the fragment
     * @param aWorkingToFragmentBonds fragment bond for every bond of the working molecule, null if not in the fragment
     * @param aCutAtom index of the end atom of the cut bond in the fragment
     * @param aCutNeighbour index of the end atom of the cut bond outside the fragment
     * @param aCutBondIndex index of the cut bond
     * @param aCapAtom the capping pseudo atom of the fragment, null with hydrogen capping
     * @param anAttachmentBond the bond to the capping pseudo atom, null with hydrogen capping
     */
    @SuppressWarnings("rawtypes")
    private void transferStereoElements(WorkingMolecule aWorking, BuiltFragment aFragment, int[] aWorkingToFragment,
                                        IBond[] aWorkingToFragmentBonds, int aCutAtom, int aCutNeighbour,
                                        int aCutBondIndex, IAtom aCapAtom, IBond anAttachmentBond) {
        IAtomContainer tmpFragment = aFragment.container();
        List<IStereoElement> tmpTransferredElements = new ArrayList<>(aWorking.stereoElements.size());
        for (IStereoElement tmpElement : aWorking.stereoElements) {
            IStereoElement tmpTransferred = this.transferStereoElement(tmpElement, aWorking, tmpFragment,
                    aWorkingToFragment, aWorkingToFragmentBonds, aCutAtom, aCutNeighbour, aCutBondIndex, aCapAtom,
                    anAttachmentBond);
            if (tmpTransferred != null) {
                tmpTransferredElements.add(tmpTransferred);
            }
        }
        if (tmpTransferredElements.isEmpty()) {
            return;
        }
        tmpFragment.setStereoElements(tmpTransferredElements);
        ErtlSubstituentExtractor.removeStereoElementsMadeNonStereogenic(aWorking, aFragment);
    }
    //
    /**
     * Transfers a single stereo element of the working molecule to the fragment.
     *
     * @param anElement stereo element of the working molecule
     * @param aWorking working molecule
     * @param aFragment the fragment
     * @param aWorkingToFragment fragment atom index for every atom of the working molecule, -1 if not in the fragment
     * @param aWorkingToFragmentBonds fragment bond for every bond of the working molecule, null if not in the fragment
     * @param aCutAtom index of the end atom of the cut bond in the fragment
     * @param aCutNeighbour index of the end atom of the cut bond outside the fragment
     * @param aCutBondIndex index of the cut bond
     * @param aCapAtom the capping pseudo atom of the fragment, null with hydrogen capping
     * @param anAttachmentBond the bond to the capping pseudo atom, null with hydrogen capping
     * @return the transferred element, or null if it is dropped
     */
    @SuppressWarnings({"rawtypes", "unchecked"})
    private IStereoElement transferStereoElement(IStereoElement anElement, WorkingMolecule aWorking,
                                                 IAtomContainer aFragment, int[] aWorkingToFragment,
                                                 IBond[] aWorkingToFragmentBonds, int aCutAtom, int aCutNeighbour,
                                                 int aCutBondIndex, IAtom aCapAtom, IBond anAttachmentBond) {
        IAtomContainer tmpMolecule = aWorking.molecule;
        IBond tmpCutBond = tmpMolecule.getBond(aCutBondIndex);
        Object tmpFocus = anElement.getFocus();
        if (tmpFocus instanceof IBond tmpFocusBond && tmpFocusBond.equals(tmpCutBond)) {
            return null;
        }
        boolean tmpIsHydrogenMode = this.settings.attachmentMode() == AttachmentMode.HYDROGEN;
        int tmpConfigClass = anElement.getConfigClass();
        List<Object> tmpObjects = new ArrayList<>(anElement.getCarriers().size() + 1);
        tmpObjects.add(tmpFocus);
        tmpObjects.addAll(anElement.getCarriers());
        Map<IAtom, IAtom> tmpAtomMap = new HashMap<>();
        Map<IBond, IBond> tmpBondMap = new HashMap<>();
        boolean tmpIsConfigurationInverted = false;
        for (Object tmpObject : tmpObjects) {
            if (tmpObject instanceof IAtom tmpAtom) {
                int tmpIndex = tmpMolecule.indexOf(tmpAtom);
                if (tmpIndex < 0) {
                    return null;
                }
                if (aWorkingToFragment[tmpIndex] >= 0) {
                    tmpAtomMap.put(tmpAtom, aFragment.getAtom(aWorkingToFragment[tmpIndex]));
                } else if (tmpIndex == aCutNeighbour && tmpConfigClass == IStereoElement.TH
                        && tmpMolecule.getAtom(aCutAtom).equals(tmpFocus)) {
                    if (tmpIsHydrogenMode) {
                        //the cut-off ligand becomes an implicit hydrogen atom, represented by the focus atom
                        if (ErtlSubstituentExtractor.hasHydrogenLigand(anElement)) {
                            return null;
                        }
                        tmpAtomMap.put(tmpAtom, aFragment.getAtom(aWorkingToFragment[aCutAtom]));
                    } else {
                        tmpAtomMap.put(tmpAtom, aCapAtom);
                    }
                } else {
                    return null;
                }
            } else if (tmpObject instanceof IBond tmpBond) {
                int tmpIndex = tmpMolecule.indexOf(tmpBond);
                if (tmpIndex < 0) {
                    return null;
                }
                if (aWorkingToFragmentBonds[tmpIndex] != null) {
                    tmpBondMap.put(tmpBond, aWorkingToFragmentBonds[tmpIndex]);
                } else if (tmpIndex == aCutBondIndex && tmpConfigClass == IStereoElement.CT
                        && tmpFocus instanceof IBond tmpDoubleBond
                        && tmpDoubleBond.contains(tmpMolecule.getAtom(aCutAtom))) {
                    if (tmpIsHydrogenMode) {
                        int tmpOtherSubstituentBond = ErtlSubstituentExtractor.findOtherSubstituentBond(aWorking,
                                aCutAtom, tmpMolecule.indexOf(tmpDoubleBond), aCutBondIndex);
                        if (tmpOtherSubstituentBond < 0 || aWorkingToFragmentBonds[tmpOtherSubstituentBond] == null) {
                            return null;
                        }
                        tmpBondMap.put(tmpBond, aWorkingToFragmentBonds[tmpOtherSubstituentBond]);
                        tmpIsConfigurationInverted = true;
                    } else {
                        tmpBondMap.put(tmpBond, anAttachmentBond);
                    }
                } else {
                    return null;
                }
            } else {
                //unknown carrier type
                return null;
            }
        }
        IStereoElement tmpMapped = anElement.map(tmpAtomMap, tmpBondMap);
        if (tmpIsConfigurationInverted) {
            int tmpConfig = tmpMapped.getConfigOrder();
            tmpMapped.setConfigOrder(tmpConfig == IStereoElement.TOGETHER ? IStereoElement.OPPOSITE
                    : IStereoElement.TOGETHER);
        }
        return tmpMapped;
    }
    //</editor-fold>
    //
    //<editor-fold desc="Private static methods">
    /**
     * Checks whether the given atom is a heavy atom, i.e. its atomic number is greater than one and it is not a pseudo
     * atom.
     *
     * @param anAtom atom
     * @return true for heavy atoms
     */
    private static boolean isHeavyAtom(IAtom anAtom) {
        if (anAtom == null || anAtom instanceof IPseudoAtom) {
            return false;
        }
        Integer tmpAtomicNumber = anAtom.getAtomicNumber();
        return tmpAtomicNumber != null && tmpAtomicNumber > 1;
    }
    //
    /**
     * Collects the atoms on the side of the given start atom of a cut bond by a breadth-first traversal that does not
     * cross the cut bond.
     *
     * @param aWorking working molecule
     * @param aStartAtom index of the start atom (an end atom of the cut bond)
     * @param aCutBondIndex index of the cut bond
     * @return the side
     */
    private static Side collectSide(WorkingMolecule aWorking, int aStartAtom, int aCutBondIndex) {
        IAtomContainer tmpMolecule = aWorking.molecule;
        boolean[] tmpMembers = new boolean[tmpMolecule.getAtomCount()];
        ArrayDeque<Integer> tmpQueue = new ArrayDeque<>();
        tmpMembers[aStartAtom] = true;
        tmpQueue.add(aStartAtom);
        int tmpHeavyAtomCount = 0;
        while (!tmpQueue.isEmpty()) {
            int tmpAtom = tmpQueue.poll();
            if (ErtlSubstituentExtractor.isHeavyAtom(tmpMolecule.getAtom(tmpAtom))) {
                tmpHeavyAtomCount++;
            }
            for (int tmpBondIndex : aWorking.atomBonds[tmpAtom]) {
                if (tmpBondIndex == aCutBondIndex) {
                    continue;
                }
                int tmpNeighbour = aWorking.otherAtom(tmpBondIndex, tmpAtom);
                if (!tmpMembers[tmpNeighbour]) {
                    tmpMembers[tmpNeighbour] = true;
                    tmpQueue.add(tmpNeighbour);
                }
            }
        }
        return new Side(tmpMembers, tmpHeavyAtomCount);
    }
    //
    /**
     * Checks whether the focus atom of the given tetrahedral stereo element has a hydrogen ligand, i.e. an implicit
     * hydrogen atom or an explicit hydrogen atom among its carriers.
     *
     * @param anElement tetrahedral stereo element
     * @return true if the focus atom has a hydrogen ligand
     */
    @SuppressWarnings("rawtypes")
    private static boolean hasHydrogenLigand(IStereoElement anElement) {
        IAtom tmpFocus = (IAtom) anElement.getFocus();
        if (Objects.requireNonNullElse(tmpFocus.getImplicitHydrogenCount(), 0) > 0) {
            return true;
        }
        for (Object tmpCarrier : anElement.getCarriers()) {
            if (tmpCarrier instanceof IAtom tmpAtom && (tmpAtom.equals(tmpFocus)
                    || Integer.valueOf(1).equals(tmpAtom.getAtomicNumber()))) {
                return true;
            }
        }
        return false;
    }
    //
    /**
     * Finds the bond of the given double bond atom to its other substituent, i.e. the bond that is neither the double
     * bond nor the cut bond. The atom must not have implicit hydrogen atoms and exactly one such bond.
     *
     * @param aWorking working molecule
     * @param anAtom index of the double bond atom (the cut atom)
     * @param aDoubleBondIndex index of the double bond
     * @param aCutBondIndex index of the cut bond
     * @return index of the bond to the other substituent, -1 if there is none or if it is ambiguous
     */
    private static int findOtherSubstituentBond(WorkingMolecule aWorking, int anAtom, int aDoubleBondIndex,
                                                int aCutBondIndex) {
        if (Objects.requireNonNullElse(aWorking.molecule.getAtom(anAtom).getImplicitHydrogenCount(), 0) > 0) {
            return -1;
        }
        int tmpResult = -1;
        for (int tmpBondIndex : aWorking.atomBonds[anAtom]) {
            if (tmpBondIndex == aDoubleBondIndex || tmpBondIndex == aCutBondIndex) {
                continue;
            }
            if (tmpResult >= 0) {
                return -1;
            }
            tmpResult = tmpBondIndex;
        }
        return tmpResult;
    }
    //
    /**
     * Removes tetrahedral and double bond stereo elements of the fragment whose atoms were stereogenic in the molecule
     * but are not stereogenic in the fragment any more. Elements of atoms that are not perceived as stereogenic in the
     * molecule either (e.g. pseudo-asymmetric centres) are kept unchanged, as are all other element types.
     *
     * @param aWorking working molecule
     * @param aFragment the fragment with its transferred stereo elements
     */
    @SuppressWarnings("rawtypes")
    private static void removeStereoElementsMadeNonStereogenic(WorkingMolecule aWorking, BuiltFragment aFragment) {
        IAtomContainer tmpFragment = aFragment.container();
        Set<IAtom> tmpNonStereogenicInFragment = ErtlSubstituentExtractor.findNonStereogenicAtoms(tmpFragment);
        if (tmpNonStereogenicInFragment == null) {
            return;
        }
        Set<IAtom> tmpNonStereogenicInMolecule = aWorking.getNonStereogenicAtoms();
        List<IStereoElement> tmpRemainingElements = new ArrayList<>();
        for (IStereoElement tmpElement : tmpFragment.stereoElements()) {
            List<IAtom> tmpStereoAtoms = new ArrayList<>(2);
            if (tmpElement.getConfigClass() == IStereoElement.TH) {
                tmpStereoAtoms.add((IAtom) tmpElement.getFocus());
            } else if (tmpElement.getConfigClass() == IStereoElement.CT) {
                tmpStereoAtoms.add(((IBond) tmpElement.getFocus()).getBegin());
                tmpStereoAtoms.add(((IBond) tmpElement.getFocus()).getEnd());
            }
            boolean tmpIsStereogenicityLost = false;
            for (IAtom tmpAtom : tmpStereoAtoms) {
                if (!tmpNonStereogenicInFragment.contains(tmpAtom)) {
                    continue;
                }
                int tmpFragmentIndex = tmpFragment.indexOf(tmpAtom);
                int tmpWorkingIndex = tmpFragmentIndex < 0 ? -1 : aFragment.fragmentToWorkingAtomIndices()[tmpFragmentIndex];
                if (tmpNonStereogenicInMolecule == null || tmpWorkingIndex < 0
                        || !tmpNonStereogenicInMolecule.contains(aWorking.molecule.getAtom(tmpWorkingIndex))) {
                    tmpIsStereogenicityLost = true;
                    break;
                }
            }
            if (!tmpIsStereogenicityLost) {
                tmpRemainingElements.add(tmpElement);
            }
        }
        tmpFragment.setStereoElements(tmpRemainingElements);
    }
    //
    /**
     * Returns the atoms of the given molecule that are not stereogenic according to the CDK class
     * {@link Stereocenters}, which perceives stereocentres by constitutional symmetry.
     *
     * @param aMolecule molecule
     * @return set of non-stereogenic atoms, or null if the stereocentres cannot be determined
     */
    private static Set<IAtom> findNonStereogenicAtoms(IAtomContainer aMolecule) {
        try {
            Stereocenters tmpStereocenters = Stereocenters.of(aMolecule);
            Set<IAtom> tmpNonStereogenicAtoms = new HashSet<>();
            for (int i = 0; i < aMolecule.getAtomCount(); i++) {
                if (!tmpStereocenters.isStereocenter(i)) {
                    tmpNonStereogenicAtoms.add(aMolecule.getAtom(i));
                }
            }
            return tmpNonStereogenicAtoms;
        } catch (RuntimeException anException) {
            //the stereocentres cannot be determined for unusual structures, the elements are kept then
            return null;
        }
    }
    //</editor-fold>
}
