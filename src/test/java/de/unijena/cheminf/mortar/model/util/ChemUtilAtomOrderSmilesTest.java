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

package de.unijena.cheminf.mortar.model.util;

import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.io.Importer;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.ILonePair;
import org.openscience.cdk.interfaces.IPseudoAtom;
import org.openscience.cdk.interfaces.ISingleElectron;
import org.openscience.cdk.interfaces.IStereoElement;
import org.openscience.cdk.smiles.SmiFlavor;
import org.openscience.cdk.smiles.SmilesGenerator;

import java.io.File;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Random;

/**
 * Tests that the unique SMILES codes created by {@link ChemUtil#createUniqueSmiles(IAtomContainer, boolean, boolean)}
 * do not depend on the order of the atoms and bonds of the input if atoms differ only in the orders or aromaticity
 * flags of their bonds, e.g. the two pseudo (link) atoms bonded by a single and a double bond to the same atom in
 * fragments that are created by cleaving double bonds, and that the SMILES codes of all other molecules are unchanged.
 * The canonical atom order of the CDK SmilesGenerator does not regard bond orders and breaks ties by the order of the
 * atoms in the input, so "*C(=*)C(F)(F)F" was also written as "*=C(*)C(F)(F)F" before the fix.
 *
 * <p>The compound identities of the hand-picked notations were checked with RDKit 2026.09.1: all notations of a
 * compound and its expected SMILES codes give the same canonical isomeric RDKit SMILES code.</p>
 *
 * @author Manuel Schauer
 */
class ChemUtilAtomOrderSmilesTest {
    /**
     * Sets the default locale to British English, required for the settings container of the importer.
     */
    static {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Seed of the random permutations of atoms and bonds.
     */
    private static final long SEED = 42L;
    //
    /**
     * Number of random permutations per notation in the tests of hand-picked compounds.
     */
    private static final int PERMUTATIONS = 10;
    //
    /**
     * Pseudo (link) atoms bonded by bonds of different orders to the same atom: all notations of one compound, also
     * with randomly permuted atoms and bonds, give one SMILES code in all four modes (with and without
     * stereochemistry and aromaticity). The compounds are the fragment "*C(=*)C(F)(F)F" of the cleavage of the double
     * bond of CHEMBL6456 (C1=CC=C(C=C1)/C(=C(/C2=CC=C(C=C2)O)\C(F)(F)F)/C(F)(F)F) in the four notations of the bug
     * report, the analogue with a triple bond, and the analogue with a phenyl group with aromaticity flags.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    void testLinkAtomsWithDifferentBondOrders() throws Exception {
        Map<String[], String[]> tmpCompounds = new LinkedHashMap<>();
        //expected codes: stereo and aromatic, aromatic only, stereo and Kekulé, Kekulé only
        tmpCompounds.put(new String[] {"*C(=*)C(F)(F)F", "FC(F)(F)C(*)=*", "*=C(*)C(F)(F)F", "FC(F)(F)C(=*)*"},
                new String[] {"*C(=*)C(F)(F)F", "*C(=*)C(F)(F)F", "*C(=*)C(F)(F)F", "*C(=*)C(F)(F)F"});
        tmpCompounds.put(new String[] {"*C#*", "*#C*", "C(#*)*"},
                new String[] {"*C#*", "*C#*", "*C#*", "*C#*"});
        tmpCompounds.put(new String[] {"*C(=*)c1ccccc1", "c1ccc(cc1)C(*)=*", "*=C(*)c1ccccc1", "c1ccc(cc1)C(=*)*"},
                new String[] {"*C(=*)c1ccccc1", "*C(=*)c1ccccc1", "*C(=*)C=1C=CC=CC1", "*C(=*)C=1C=CC=CC1"});
        ChemUtilAtomOrderSmilesTest.assertOneSmilesCodePerCompound(tmpCompounds);
    }
    //
    /**
     * Pseudo atoms bonded by bonds of different orders to the same atom, with a tetrahedral stereocentre or a double
     * bond configuration elsewhere in the fragment: one SMILES code per compound in all four modes, with the
     * stereochemistry encoded where requested.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    void testLinkAtomsWithStereochemistryElsewhere() throws Exception {
        Map<String[], String[]> tmpCompounds = new LinkedHashMap<>();
        tmpCompounds.put(new String[] {"*C(=*)[C@@H](F)Cl", "*=C(*)[C@@H](F)Cl", "C(=*)(*)[C@@H](F)Cl", "*C([C@H](Cl)F)=*"},
                new String[] {"[C@@H](C(=*)*)(Cl)F", "*C(=*)C(F)Cl", "[C@@H](C(=*)*)(Cl)F", "*C(=*)C(F)Cl"});
        tmpCompounds.put(new String[] {"*C(=*)/C=C/C", "*=C(*)/C=C/C", "C(/C)=C\\C(=*)*", "C(/C=C/C)(=*)*"},
                new String[] {"C/C=C/C(=*)*", "*C(=*)C=CC", "C/C=C/C(=*)*", "*C(=*)C=CC"});
        ChemUtilAtomOrderSmilesTest.assertOneSmilesCodePerCompound(tmpCompounds);
        //the other enantiomer and the other double bond configuration are still distinguished
        Assertions.assertNotEquals("[C@@H](C(=*)*)(Cl)F", ChemUtil.createUniqueSmiles(
                ChemUtil.parseSmilesToAtomContainer("*C(=*)[C@H](F)Cl", true, true), true));
        Assertions.assertNotEquals("C/C=C/C(=*)*", ChemUtil.createUniqueSmiles(
                ChemUtil.parseSmilesToAtomContainer("*C(=*)/C=C\\C", true, true), true));
    }
    //
    /**
     * Real atoms that differ only in the orders of their bonds, i.e. the two end atoms of the allyl radical and the two
     * oxygen atoms of the nitrogen dioxide radical (one SMILES code per compound in all four modes), and two
     * constitutionally equivalent rings of which only one has aromaticity flags (one SMILES code per notation, also
     * with randomly permuted atoms and bonds).
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    void testRealAtomsWithDifferentBondOrders() throws Exception {
        Map<String[], String[]> tmpCompounds = new LinkedHashMap<>();
        tmpCompounds.put(new String[] {"[CH2]C=C", "C=C[CH2]", "C(=C)[CH2]"},
                new String[] {"[CH2]C=C", "[CH2]C=C", "[CH2]C=C", "[CH2]C=C"});
        tmpCompounds.put(new String[] {"[O]N=O", "O=N[O]", "N(=O)[O]"},
                new String[] {"[O]N=O", "[O]N=O", "[O]N=O", "[O]N=O"});
        ChemUtilAtomOrderSmilesTest.assertOneSmilesCodePerCompound(tmpCompounds);
        //biphenyl and 4,4'-dimethylbiphenyl with aromaticity flags in the first ring only
        for (String tmpSmiles : new String[] {"c1ccccc1-c1ccccc1", "Cc1ccc(cc1)-c1ccc(C)cc1"}) {
            IAtomContainer tmpMolecule = ChemUtil.parseSmilesToAtomContainer(tmpSmiles, true, false);
            int tmpFirstAtomOfSecondRing = tmpSmiles.startsWith("C") ? 7 : 6;
            for (IAtom tmpAtom : tmpMolecule.atoms()) {
                if (tmpMolecule.indexOf(tmpAtom) >= tmpFirstAtomOfSecondRing) {
                    tmpAtom.setIsAromatic(false);
                }
            }
            for (IBond tmpBond : tmpMolecule.bonds()) {
                if (!tmpBond.getBegin().isAromatic() || !tmpBond.getEnd().isAromatic()) {
                    tmpBond.setIsAromatic(false);
                }
            }
            Random tmpRandom = new Random(ChemUtilAtomOrderSmilesTest.SEED);
            for (boolean tmpIsStereo : new boolean[] {true, false}) {
                for (boolean tmpIsAromatic : new boolean[] {true, false}) {
                    String tmpExpected = ChemUtil.createUniqueSmiles(tmpMolecule, tmpIsStereo, tmpIsAromatic);
                    Assertions.assertNotNull(tmpExpected);
                    for (int i = 0; i < ChemUtilAtomOrderSmilesTest.PERMUTATIONS; i++) {
                        Assertions.assertEquals(tmpExpected, ChemUtil.createUniqueSmiles(ChemUtilAtomOrderSmilesTest.permuteAtomsAndBonds(
                                tmpMolecule, tmpRandom), tmpIsStereo, tmpIsAromatic), tmpSmiles + " stereo " + tmpIsStereo + " aromatic " + tmpIsAromatic);
                    }
                }
            }
        }
    }
    //
    /**
     * Pseudo atoms bonded by a single and a double bond to the same atom in a fragment that reaches the last fallback
     * of the unique SMILES creation with a kekulized clone: "*C(=*)c1ccccc1[C@@H](F)Cl" with aromaticity flags and
     * aromatic bonds without bond order (parsed without kekulization), with the SMILES code created without
     * aromaticity. The first attempt fails (no Kekulé SMILES for bonds without bond order), the aromatic nitrogen fix
     * does not apply, and the SMILES code is created for the kekulized clone. Without stereochemistry, the
     * SmilesGenerator writes this clone as "*C(=*)C=1C=CC=CC1C(F)Cl" or "*=C(*)C=1C=CC=CC1C(F)Cl" depending on the atom
     * order, so the fallback must also give one SMILES code for all orders of the atoms and bonds, the same as for the
     * molecule parsed with kekulization.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    void testLinkAtomsWithDifferentBondOrdersInKekulizedClone() throws Exception {
        String tmpSmiles = "*C(=*)c1ccccc1[C@@H](F)Cl";
        IAtomContainer tmpMolecule = ChemUtil.parseSmilesToAtomContainer(tmpSmiles, false, false);
        IAtomContainer tmpKekulizedMolecule = ChemUtil.parseSmilesToAtomContainer(tmpSmiles, true, false);
        Random tmpRandom = new Random(ChemUtilAtomOrderSmilesTest.SEED);
        List<IAtomContainer> tmpMolecules = new ArrayList<>(ChemUtilAtomOrderSmilesTest.PERMUTATIONS + 1);
        tmpMolecules.add(tmpMolecule);
        for (int i = 0; i < ChemUtilAtomOrderSmilesTest.PERMUTATIONS; i++) {
            tmpMolecules.add(ChemUtilAtomOrderSmilesTest.permuteAtomsAndBonds(tmpMolecule, tmpRandom));
        }
        for (boolean tmpIsStereo : new boolean[] {true, false}) {
            int tmpFlavor = tmpIsStereo ? SmiFlavor.Unique | SmiFlavor.Stereo : SmiFlavor.Unique;
            String tmpExpected = ChemUtil.createUniqueSmiles(tmpKekulizedMolecule, tmpIsStereo, false);
            Assertions.assertNotNull(tmpExpected);
            for (IAtomContainer tmpAtomContainer : tmpMolecules) {
                //the first attempt and the aromatic nitrogen fix fail, the SMILES code is created in the last fallback
                Assertions.assertThrows(CDKException.class, () -> SmilesGenerator.create(tmpAtomContainer, tmpFlavor,
                        new int[tmpAtomContainer.getAtomCount()]));
                Assertions.assertNull(ChemUtil.fixAromaticNitrogenAndCreateSMILES(tmpAtomContainer));
                Assertions.assertEquals(tmpExpected, ChemUtil.createUniqueSmiles(tmpAtomContainer, tmpIsStereo, false),
                        "stereo " + tmpIsStereo);
            }
        }
    }
    //
    /**
     * Pseudo atoms bonded by a single and a double bond to the same atom in a fragment that reaches the last fallback
     * of the unique SMILES creation without a Kekulé structure: the remnant of issue #281 (an opened aromatic ring with
     * an odd number of aromatic atoms and aromatic bonds without bond order, re-created from its SMILES) with a
     * "C(=*)*" group at an aromatic end atom. With stereochemistry, the first attempt fails (no InChI numbering for
     * bonds without bond order), the aromatic nitrogen fix does not apply, and the SMILES code is created for the clone
     * of {@link ChemUtil#createUniqueSmiles(IAtomContainer, boolean, boolean)} with single bonds instead of the aromatic
     * bonds without bond order. This SMILES code must keep the stereochemistry and must not depend on the order of the
     * atoms and bonds. Note that the InChI numbering already orders these two pseudo atoms independently of the atom
     * order (as far as tested), so this test checks the combination of both fixes rather than the tie breaking.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    void testLinkAtomsWithDifferentBondOrdersWithoutKekuleStructure() throws Exception {
        String tmpSmiles = "*C(=*)ccc1C[C@@H]2CCCC[C@H]2Cc1c";
        //no Kekulé structure can be assigned
        Assertions.assertThrows(CDKException.class, () -> ChemUtil.parseSmilesToAtomContainer(tmpSmiles, true, false));
        IAtomContainer tmpMolecule = ChemUtil.parseSmilesToAtomContainer(tmpSmiles, false, false);
        Random tmpRandom = new Random(ChemUtilAtomOrderSmilesTest.SEED);
        List<IAtomContainer> tmpMolecules = new ArrayList<>(ChemUtilAtomOrderSmilesTest.PERMUTATIONS + 1);
        tmpMolecules.add(tmpMolecule);
        for (int i = 0; i < ChemUtilAtomOrderSmilesTest.PERMUTATIONS; i++) {
            tmpMolecules.add(ChemUtilAtomOrderSmilesTest.permuteAtomsAndBonds(tmpMolecule, tmpRandom));
        }
        //the first attempt and the aromatic nitrogen fix fail, so the SMILES code is created in the last fallback
        for (IAtomContainer tmpAtomContainer : tmpMolecules) {
            Assertions.assertThrows(CDKException.class, () -> SmilesGenerator.create(tmpAtomContainer,
                    SmiFlavor.Unique | SmiFlavor.UseAromaticSymbols | SmiFlavor.Stereo, new int[tmpAtomContainer.getAtomCount()]));
            Assertions.assertNull(ChemUtil.fixAromaticNitrogenAndCreateSMILES(tmpAtomContainer));
        }
        String tmpExpected = ChemUtil.createUniqueSmiles(tmpMolecule, true, true);
        Assertions.assertNotNull(tmpExpected);
        Assertions.assertTrue(tmpExpected.contains("@"), tmpExpected);
        for (IAtomContainer tmpAtomContainer : tmpMolecules) {
            Assertions.assertEquals(tmpExpected, ChemUtil.createUniqueSmiles(tmpAtomContainer, true, true));
            //the two-argument variant encodes aromaticity
            Assertions.assertEquals(tmpExpected, ChemUtil.createUniqueSmiles(tmpAtomContainer, true));
        }
    }
    //
    /**
     * Aromatic atoms in a ring of alternating aromatic bonds and explicit single bonds, i.e. ring bonds of two written
     * types between atoms of one class: one SMILES code in all four modes, also with randomly permuted atoms and bonds.
     * Before the fix, the comparison of the bonds between classes did not regard single and double ring bonds at all,
     * so the tie between the aromatic and the single bond neighbours of an atom was not detected, and the code was
     * "c-1c-cc-cc-cc1" or "c1-cc-cc-cc-c1" depending on the atom order.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    void testRingOfAlternatingAromaticAndSingleBonds() throws Exception {
        Map<String[], String[]> tmpCompounds = new LinkedHashMap<>();
        tmpCompounds.put(new String[] {"c1c-cc-cc-cc-1", "c-1c-cc-cc-cc1"},
                new String[] {"c-1c-cc-cc-cc1", "c-1c-cc-cc-cc1", "C=1C=CC=CC=CC1", "C=1C=CC=CC=CC1"});
        ChemUtilAtomOrderSmilesTest.assertOneSmilesCodePerCompound(tmpCompounds);
    }
    //
    /**
     * SMILES codes of molecules without atoms that differ only in the orders of their bonds are unchanged, also if
     * they have equivalent atoms (e.g. the methyl groups of a tert-butyl group or the pseudo atoms of "*C(*)=O") or
     * double bonds. The expected codes were created before the fix.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    void testUnaffectedSmilesCodesAreUnchanged() throws Exception {
        //input, expected codes: stereo and aromatic, aromatic only, stereo and Kekulé, Kekulé only
        String[][] tmpCases = {
                {"CC(C)(C)c1ccc(O)cc1", "Oc1ccc(cc1)C(C)(C)C", "Oc1ccc(cc1)C(C)(C)C", "OC1=CC=C(C=C1)C(C)(C)C", "OC1=CC=C(C=C1)C(C)(C)C"},
                {"OC(=O)CC(O)(CC(=O)O)C(=O)O", "O=C(O)CC(O)(C(=O)O)CC(=O)O", "O=C(O)CC(O)(C(=O)O)CC(=O)O", "O=C(O)CC(O)(C(=O)O)CC(=O)O", "O=C(O)CC(O)(C(=O)O)CC(=O)O"},
                {"C[C@H](N)C(=O)O", "C[C@@H](C(=O)O)N", "O=C(O)C(N)C", "C[C@@H](C(=O)O)N", "O=C(O)C(N)C"},
                {"CC(=O)Oc1ccccc1C(=O)O", "O=C(O)c1ccccc1OC(=O)C", "O=C(O)c1ccccc1OC(=O)C", "O=C(O)C=1C=CC=CC1OC(=O)C", "O=C(O)C=1C=CC=CC1OC(=O)C"},
                {"O=C1C=CC(=O)C=C1", "O=C1C=CC(=O)C=C1", "O=C1C=CC(=O)C=C1", "O=C1C=CC(=O)C=C1", "O=C1C=CC(=O)C=C1"},
                {"*C(*)=O", "*C(*)=O", "*C(*)=O", "*C(*)=O", "*C(*)=O"},
                {"*OC(*)=O", "*OC(*)=O", "*OC(*)=O", "*OC(*)=O", "*OC(*)=O"},
                {"*N(*)C(*)=O", "*C(=O)N(*)*", "*C(=O)N(*)*", "*C(=O)N(*)*", "*C(=O)N(*)*"},
                {"C/C=C/C=C/C", "C/C=C/C=C/C", "C(C=CC)=CC", "C/C=C/C=C/C", "C(C=CC)=CC"},
                {"CC(C)=CCC/C(C)=C/CO", "CC(=CCC/C(=C/CO)/C)C", "OCC=C(C)CCC=C(C)C", "CC(=CCC/C(=C/CO)/C)C", "OCC=C(C)CCC=C(C)C"},
                {"Cn1cnc2c1c(=O)n(C)c(=O)n2C", "O=c1c2c(ncn2C)n(c(=O)n1C)C", "O=c1c2c(ncn2C)n(c(=O)n1C)C", "O=C1C2=C(N=CN2C)N(C(=O)N1C)C", "O=C1C2=C(N=CN2C)N(C(=O)N1C)C"},
                {"O=C(O)/C=C\\C(=O)O", "C(=C/C(=O)O)/C(=O)O", "O=C(O)C=CC(=O)O", "C(=C/C(=O)O)/C(=O)O", "O=C(O)C=CC(=O)O"},
                {"C[C@@H]1CC[C@H](C(C)C)[C@@H](O)C1", "CC(C)[C@H]1CC[C@@H](C)C[C@@H]1O", "OC1CC(C)CCC1C(C)C", "CC(C)[C@H]1CC[C@@H](C)C[C@@H]1O", "OC1CC(C)CCC1C(C)C"},
                {"OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O", "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O)O1)O)O)O)O", "OCC1OC(O)C(O)C(O)C1O",
                        "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O)O1)O)O)O)O", "OCC1OC(O)C(O)C(O)C1O"}};
        for (String[] tmpCase : tmpCases) {
            IAtomContainer tmpMolecule = ChemUtil.parseSmilesToAtomContainer(tmpCase[0], true, true);
            Assertions.assertEquals(tmpCase[1], ChemUtil.createUniqueSmiles(tmpMolecule, true, true), tmpCase[0]);
            Assertions.assertEquals(tmpCase[2], ChemUtil.createUniqueSmiles(tmpMolecule, false, true), tmpCase[0]);
            Assertions.assertEquals(tmpCase[3], ChemUtil.createUniqueSmiles(tmpMolecule, true, false), tmpCase[0]);
            Assertions.assertEquals(tmpCase[4], ChemUtil.createUniqueSmiles(tmpMolecule, false, false), tmpCase[0]);
            //the two-argument variant encodes aromaticity
            Assertions.assertEquals(tmpCase[1], ChemUtil.createUniqueSmiles(tmpMolecule, true), tmpCase[0]);
        }
    }
    //
    /**
     * The given atom container is not altered, also if the SMILES code is created for a clone with sorted atoms: the
     * atoms, bonds, bond orders, and stereo elements stay as they were, in their order.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    void testInputIsNotAltered() throws Exception {
        for (String tmpSmiles : new String[] {"FC(F)(F)C(=*)*", "Cl[C@H](F)C(=*)*", "C=C[CH2]"}) {
            IAtomContainer tmpMolecule = ChemUtil.parseSmilesToAtomContainer(tmpSmiles, true, true);
            List<IAtom> tmpAtoms = new ArrayList<>();
            tmpMolecule.atoms().forEach(tmpAtoms::add);
            List<IBond> tmpBonds = new ArrayList<>();
            List<IBond.Order> tmpOrders = new ArrayList<>();
            for (IBond tmpBond : tmpMolecule.bonds()) {
                tmpBonds.add(tmpBond);
                tmpOrders.add(tmpBond.getOrder());
            }
            int tmpStereoElementCount = ChemUtilAtomOrderSmilesTest.countStereoElements(tmpMolecule);
            String tmpInputOrderSmiles = SmilesGenerator.create(tmpMolecule, SmiFlavor.Stereo, new int[tmpMolecule.getAtomCount()]);
            for (boolean tmpIsStereo : new boolean[] {true, false}) {
                for (boolean tmpIsAromatic : new boolean[] {true, false}) {
                    Assertions.assertNotNull(ChemUtil.createUniqueSmiles(tmpMolecule, tmpIsStereo, tmpIsAromatic));
                }
            }
            for (int i = 0; i < tmpAtoms.size(); i++) {
                Assertions.assertSame(tmpAtoms.get(i), tmpMolecule.getAtom(i), tmpSmiles);
            }
            for (int i = 0; i < tmpBonds.size(); i++) {
                Assertions.assertSame(tmpBonds.get(i), tmpMolecule.getBond(i), tmpSmiles);
                Assertions.assertEquals(tmpOrders.get(i), tmpMolecule.getBond(i).getOrder(), tmpSmiles);
            }
            Assertions.assertEquals(tmpStereoElementCount, ChemUtilAtomOrderSmilesTest.countStereoElements(tmpMolecule), tmpSmiles);
            Assertions.assertEquals(tmpInputOrderSmiles, SmilesGenerator.create(tmpMolecule, SmiFlavor.Stereo, new int[tmpMolecule.getAtomCount()]), tmpSmiles);
        }
    }
    //
    /**
     * Data set check on BIOFACQUIM (Tutorial/biofacquim-06-2025.sdf), imported like in the GUI: for every molecule and
     * for a variant of it in which every terminal heavy atom is replaced by a pseudo atom (so that, e.g., carboxylic
     * acid groups become "C(=*)*"), the SMILES code does not change if the atoms and bonds are randomly permuted. The
     * SMILES codes are created without aromaticity (the SmilesGenerator then normalises the double bond placement in
     * rings, whose dependence on the Kekulé structure is not addressed here), and with stereochemistry only for the
     * molecules (the pseudo atoms can make stereocentres non-stereogenic, whose stereo marks are not addressed here).
     * Before the fix, the codes of 147 of the 583 variants with pseudo atoms (and of none of the molecules) changed
     * under three such permutations each.
     * <p>The tutorial data set of the repository is read directly instead of a copy in the test resources, since it is
     * a real natural product data set of several megabytes that is already part of the repository. The test therefore
     * only requires that the import is not empty and does not depend on the exact number of molecules in the current
     * version of the file.</p>
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    void testBiofacquimDataSet() throws Exception {
        File tmpFile = Paths.get("Tutorial", "biofacquim-06-2025.sdf").toFile();
        List<MoleculeDataModel> tmpMolecules = new Importer(new SettingsContainer()).importMoleculeFile(tmpFile, true, true, false);
        Assertions.assertFalse(tmpMolecules.isEmpty());
        Random tmpRandom = new Random(ChemUtilAtomOrderSmilesTest.SEED);
        for (MoleculeDataModel tmpMoleculeDataModel : tmpMolecules) {
            IAtomContainer tmpMolecule = tmpMoleculeDataModel.getAtomContainer();
            IAtomContainer tmpLinkAtomVariant = ChemUtilAtomOrderSmilesTest.replaceTerminalAtomsByPseudoAtoms(tmpMolecule);
            for (int i = 0; i < 3; i++) {
                for (boolean tmpIsStereo : new boolean[] {true, false}) {
                    Assertions.assertEquals(ChemUtil.createUniqueSmiles(tmpMolecule, tmpIsStereo, false),
                            ChemUtil.createUniqueSmiles(ChemUtilAtomOrderSmilesTest.permuteAtomsAndBonds(tmpMolecule, tmpRandom), tmpIsStereo, false),
                            tmpMoleculeDataModel.getName() + " stereo " + tmpIsStereo);
                }
                Assertions.assertEquals(ChemUtil.createUniqueSmiles(tmpLinkAtomVariant, false, false),
                        ChemUtil.createUniqueSmiles(ChemUtilAtomOrderSmilesTest.permuteAtomsAndBonds(tmpLinkAtomVariant, tmpRandom), false, false),
                        tmpMoleculeDataModel.getName() + " with link atoms");
            }
        }
    }
    //
    /**
     * Asserts that all notations of each compound, parsed with kekulization and atom type perception, and random
     * permutations of their atoms and bonds give the expected SMILES codes in the four modes.
     *
     * @param aCompoundMap notations of a compound mapped to its expected codes: with stereochemistry and aromaticity,
     *                     with aromaticity only, with stereochemistry only, without both
     * @throws Exception if anything goes wrong
     */
    private static void assertOneSmilesCodePerCompound(Map<String[], String[]> aCompoundMap) throws Exception {
        Random tmpRandom = new Random(ChemUtilAtomOrderSmilesTest.SEED);
        boolean[][] tmpModes = {{true, true}, {false, true}, {true, false}, {false, false}};
        for (Map.Entry<String[], String[]> tmpEntry : aCompoundMap.entrySet()) {
            for (String tmpNotation : tmpEntry.getKey()) {
                IAtomContainer tmpMolecule = ChemUtil.parseSmilesToAtomContainer(tmpNotation, true, true);
                for (int m = 0; m < tmpModes.length; m++) {
                    boolean tmpIsStereo = tmpModes[m][0];
                    boolean tmpIsAromatic = tmpModes[m][1];
                    String tmpExpected = tmpEntry.getValue()[m];
                    Assertions.assertEquals(tmpExpected, ChemUtil.createUniqueSmiles(tmpMolecule, tmpIsStereo, tmpIsAromatic),
                            tmpNotation + " stereo " + tmpIsStereo + " aromatic " + tmpIsAromatic);
                    for (int i = 0; i < ChemUtilAtomOrderSmilesTest.PERMUTATIONS; i++) {
                        IAtomContainer tmpPermutation = ChemUtilAtomOrderSmilesTest.permuteAtomsAndBonds(tmpMolecule, tmpRandom);
                        Assertions.assertEquals(tmpExpected, ChemUtil.createUniqueSmiles(tmpPermutation, tmpIsStereo, tmpIsAromatic),
                                tmpNotation + " permuted, stereo " + tmpIsStereo + " aromatic " + tmpIsAromatic);
                    }
                }
                if (tmpEntry.getValue()[0].equals(tmpEntry.getValue()[1])) {
                    //the two-argument variant encodes aromaticity
                    Assertions.assertEquals(tmpEntry.getValue()[0], ChemUtil.createUniqueSmiles(tmpMolecule, true), tmpNotation);
                }
            }
        }
    }
    //
    /**
     * Returns a copy of the given molecule with its atoms and bonds in random order. The atoms and bonds of the copy
     * are those of a clone of the molecule; the stereo elements are mapped to them, and single electrons, lone pairs,
     * and properties are transferred.
     *
     * @param aMolecule the molecule, it is not altered
     * @param aRandom random number generator
     * @return the permuted copy
     * @throws CloneNotSupportedException if the molecule cannot be cloned
     */
    @SuppressWarnings({"rawtypes", "unchecked"})
    private static IAtomContainer permuteAtomsAndBonds(IAtomContainer aMolecule, Random aRandom) throws CloneNotSupportedException {
        IAtomContainer tmpClone = aMolecule.clone();
        List<IAtom> tmpAtoms = new ArrayList<>(tmpClone.getAtomCount());
        tmpClone.atoms().forEach(tmpAtoms::add);
        List<IBond> tmpBonds = new ArrayList<>(tmpClone.getBondCount());
        tmpClone.bonds().forEach(tmpBonds::add);
        Collections.shuffle(tmpAtoms, aRandom);
        Collections.shuffle(tmpBonds, aRandom);
        IAtomContainer tmpPermutation = tmpClone.getBuilder().newAtomContainer();
        tmpPermutation.setAtoms(tmpAtoms.toArray(new IAtom[0]));
        tmpPermutation.setBonds(tmpBonds.toArray(new IBond[0]));
        for (IStereoElement tmpElement : tmpClone.stereoElements()) {
            tmpPermutation.addStereoElement(tmpElement);
        }
        for (ISingleElectron tmpElectron : tmpClone.singleElectrons()) {
            tmpPermutation.addSingleElectron(tmpPermutation.indexOf(tmpElectron.getAtom()));
        }
        for (ILonePair tmpLonePair : tmpClone.lonePairs()) {
            tmpPermutation.addLonePair(tmpPermutation.indexOf(tmpLonePair.getAtom()));
        }
        tmpPermutation.setProperties(tmpClone.getProperties());
        Assertions.assertEquals(ChemUtilAtomOrderSmilesTest.countStereoElements(aMolecule),
                ChemUtilAtomOrderSmilesTest.countStereoElements(tmpPermutation));
        return tmpPermutation;
    }
    //
    /**
     * Returns a clone of the given molecule in which every heavy atom with exactly one neighbour is replaced by a
     * pseudo atom ("*") that keeps its bond, e.g. "CC(=O)O" becomes "*C(=*)*". Stereo elements are updated by
     * {@link IAtomContainer#setAtom(int, IAtom)}.
     *
     * @param aMolecule the molecule, it is not altered
     * @return the clone with pseudo atoms
     * @throws CloneNotSupportedException if the molecule cannot be cloned
     */
    private static IAtomContainer replaceTerminalAtomsByPseudoAtoms(IAtomContainer aMolecule) throws CloneNotSupportedException {
        IAtomContainer tmpClone = aMolecule.clone();
        for (int i = 0; i < tmpClone.getAtomCount(); i++) {
            IAtom tmpAtom = tmpClone.getAtom(i);
            if (tmpAtom.getAtomicNumber() > 1 && tmpClone.getConnectedBondsCount(tmpAtom) == 1) {
                IPseudoAtom tmpPseudoAtom = tmpClone.getBuilder().newInstance(IPseudoAtom.class, "*");
                tmpPseudoAtom.setImplicitHydrogenCount(0);
                tmpClone.setAtom(i, tmpPseudoAtom);
            }
        }
        return tmpClone;
    }
    //
    /**
     * Returns the number of stereo elements of the given molecule.
     *
     * @param aMolecule the molecule
     * @return number of stereo elements
     */
    @SuppressWarnings("rawtypes")
    private static int countStereoElements(IAtomContainer aMolecule) {
        int tmpCount = 0;
        for (IStereoElement tmpElement : aMolecule.stereoElements()) {
            tmpCount++;
        }
        return tmpCount;
    }
}
