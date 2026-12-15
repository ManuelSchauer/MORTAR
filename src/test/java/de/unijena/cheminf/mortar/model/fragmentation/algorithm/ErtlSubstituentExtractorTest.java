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

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IPseudoAtom;
import org.openscience.cdk.interfaces.IStereoElement;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmiFlavor;
import org.openscience.cdk.smiles.SmilesGenerator;
import org.openscience.cdk.smiles.SmilesParser;
import org.openscience.cdk.stereo.Atropisomeric;
import org.openscience.cdk.tools.manipulator.AtomContainerManipulator;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.Collectors;
import java.util.stream.IntStream;

/**
 * Tests the {@link ErtlSubstituentExtractor}. Fragments are compared as sorted multisets of unique SMILES codes
 * (aromatic symbols and stereochemistry encoded); the expected SMILES codes are parsed and canonicalised in the same way
 * (explicit hydrogen atoms in expected SMILES codes are suppressed first, so e.g. "C[C@](F)(Cl)[H]" describes the
 * correctly derived configuration of a centre that received an implicit hydrogen atom).
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ErtlSubstituentExtractorTest {
    //<editor-fold desc="Private static final constants">
    /**
     * SMILES flavor used for all comparisons.
     */
    private static final int SMILES_FLAVOR = SmiFlavor.Unique | SmiFlavor.UseAromaticSymbols | SmiFlavor.Stereo;
    //
    /**
     * Varied test molecules (stereo, charged, fused, macrocyclic, bridged and cage structures, salts, explicit
     * hydrogen atoms, isotopes, pseudo atoms) for the immutability and thread safety tests.
     */
    private static final List<String> VARIED_SMILES = List.of(
            "Cc1ccccc1",
            "Cc1cc(C)cc(C)c1",
            "COc1ccc(F)cc1",
            "Fc1ccc(cc1)-c2ccccc2",
            "c1ccc(cc1)-c1ccccn1",
            "Cn1cccc1",
            "C[C@@H](O)c1ccccc1",
            "C[C@H](O)c1ccccc1",
            "C/C=C/c1ccccc1",
            "C/C=C\\c1ccccc1",
            "C/C=C(/C)c1ccccc1",
            "C[C@](F)(Cl)c1ccccc1",
            "C[C@H]1CC[C@@H](O)CC1",
            "Cc1ccccc1.[Na+].[Cl-]",
            "[O-][N+](=O)c1ccccc1",
            "O=C1CCCCC1",
            "O=c1cccc[nH]1",
            "C1CCC2(CC1)CCCCC2",
            "c1ccc2ccccc2c1",
            "CCCCCCCC(=O)O",
            "NC12CC3CC(CC(C3)C1)C2",
            "CC12C3C4C1C5C2C3C45",
            "OC(=O)C1CCCCCCCCCCCCCCC1",
            "CC1=CC(=O)c2ccccc2C1=O",
            "CC(=O)Oc1ccccc1C(=O)O",
            "CN1CCC[C@H]1c1cccnc1",
            "CC(C)Cc1ccc(cc1)[C@@H](C)C(=O)O",
            "C[N+](C)(C)Cc1ccccc1",
            "[2H]C([2H])([2H])c1ccccc1",
            "[H]C([H])([H])c1ccccc1",
            "*c1ccccc1C",
            "CC(C)(C)C1CC1",
            "c1ccc(cc1)Cc1ccccc1",
            "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
            "CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2",
            "C[C@@H]1CC[C@H]2C[C@@H](C)CC[C@@H]2C1",
            "Clc1ccc(cc1)C(c1ccc(Cl)cc1)C(Cl)(Cl)Cl",
            "CC(C)=CCC/C(C)=C/COc1ccc2ccc(=O)oc2c1"
    );
    //</editor-fold>
    //
    //<editor-fold desc="Basic substituents">
    /**
     * Tests toluene (only methyl, never phenyl), mesitylene (three methyl cuts, no deduplication) and
     * 4-fluoroanisole.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void basicSubstituentsTest() throws Exception {
        ErtlSubstituentExtractor tmpExtractor = new ErtlSubstituentExtractor();
        this.assertSubstituents(tmpExtractor, "Cc1ccccc1", "*C");
        this.assertSubstituents(tmpExtractor, "Cc1cc(C)cc(C)c1", "*C", "*C", "*C");
        this.assertSubstituents(tmpExtractor, "COc1ccc(F)cc1", "*OC", "*F");
    }
    //
    /**
     * Tests the heavy atom counts and original objects given in the cut records.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void cutRecordTest() throws Exception {
        IAtomContainer tmpMolecule = this.parse("COc1ccc(F)cc1");
        List<ErtlSubstituentExtractor.SubstituentCut> tmpCuts = new ErtlSubstituentExtractor().extract(tmpMolecule);
        Assertions.assertEquals(2, tmpCuts.size());
        //methoxy: bond O-c (index 1), then F-c (index 5), in bond order
        ErtlSubstituentExtractor.SubstituentCut tmpMethoxy = tmpCuts.get(0);
        Assertions.assertEquals(this.canonical("*OC"), this.smiles(tmpMethoxy.substituent()));
        Assertions.assertEquals(2, tmpMethoxy.substituentHeavyAtomCount());
        Assertions.assertEquals(7, tmpMethoxy.coreHeavyAtomCount());
        Assertions.assertNull(tmpMethoxy.core());
        Assertions.assertSame(tmpMolecule.getBond(1), tmpMethoxy.originalCutBond());
        Assertions.assertSame(tmpMolecule.getAtom(1), tmpMethoxy.originalSubstituentAtom());
        Assertions.assertSame(tmpMolecule.getAtom(2), tmpMethoxy.originalCoreAtom());
        ErtlSubstituentExtractor.SubstituentCut tmpFluoro = tmpCuts.get(1);
        Assertions.assertEquals(this.canonical("*F"), this.smiles(tmpFluoro.substituent()));
        Assertions.assertEquals(1, tmpFluoro.substituentHeavyAtomCount());
        Assertions.assertEquals(8, tmpFluoro.coreHeavyAtomCount());
        Assertions.assertSame(tmpMolecule.getBond(tmpMolecule.indexOf(tmpFluoro.originalCutBond())),
                tmpFluoro.originalCutBond());
        Assertions.assertEquals(9, tmpMolecule.getAtom(6).getAtomicNumber());
        Assertions.assertSame(tmpMolecule.getAtom(6), tmpFluoro.originalSubstituentAtom());
        Assertions.assertTrue(tmpFluoro.originalCutBond().contains(tmpFluoro.originalSubstituentAtom()));
        Assertions.assertTrue(tmpFluoro.originalCutBond().contains(tmpFluoro.originalCoreAtom()));
        //the pseudo atom is appended last and has the expected properties
        IAtomContainer tmpSubstituent = tmpMethoxy.substituent();
        IAtom tmpPseudoAtom = tmpSubstituent.getAtom(tmpSubstituent.getAtomCount() - 1);
        Assertions.assertInstanceOf(IPseudoAtom.class, tmpPseudoAtom);
        Assertions.assertEquals("*", ((IPseudoAtom) tmpPseudoAtom).getLabel());
        Assertions.assertEquals(0, tmpPseudoAtom.getAtomicNumber());
        Assertions.assertEquals(0, tmpPseudoAtom.getImplicitHydrogenCount());
        Assertions.assertEquals(0, tmpPseudoAtom.getFormalCharge());
        Assertions.assertNull(tmpPseudoAtom.getMassNumber());
        //relative input order: C (methyl) before O
        Assertions.assertEquals(6, tmpSubstituent.getAtom(0).getAtomicNumber());
        Assertions.assertEquals(8, tmpSubstituent.getAtom(1).getAtomicNumber());
        Assertions.assertEquals(3, tmpSubstituent.getAtom(0).getImplicitHydrogenCount());
        Assertions.assertEquals(0, tmpSubstituent.getAtom(1).getImplicitHydrogenCount());
        //cores, if requested
        ErtlSubstituentExtractor tmpCoreExtractor = new ErtlSubstituentExtractor(this.settings(
                ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE,
                ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM, true));
        List<ErtlSubstituentExtractor.SubstituentCut> tmpCoreCuts = tmpCoreExtractor.extract(tmpMolecule);
        Assertions.assertEquals(this.canonical("*c1ccc(F)cc1"), this.smiles(tmpCoreCuts.get(0).core()));
        Assertions.assertEquals(this.canonical("*c1ccc(OC)cc1"), this.smiles(tmpCoreCuts.get(1).core()));
        Assertions.assertEquals(7, ErtlSubstituentExtractor.countHeavyAtoms(
                this.atoms(tmpCoreCuts.get(0).core())));
    }
    //
    /**
     * Tests {@link ErtlSubstituentExtractor#countHeavyAtoms(java.util.Collection)}.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void countHeavyAtomsTest() throws Exception {
        IAtomContainer tmpMolecule = this.parse("[2H]OC([H])(*)[NH3+]");
        //atoms: D, O, C, H, *, N
        Assertions.assertEquals(6, tmpMolecule.getAtomCount());
        Assertions.assertEquals(3, ErtlSubstituentExtractor.countHeavyAtoms(this.atoms(tmpMolecule)));
        Assertions.assertEquals(0, ErtlSubstituentExtractor.countHeavyAtoms(Collections.emptyList()));
        Assertions.assertThrows(NullPointerException.class, () -> ErtlSubstituentExtractor.countHeavyAtoms(null));
    }
    //</editor-fold>
    //
    //<editor-fold desc="Ring-ring bonds">
    /**
     * Tests biphenyl and 2-phenylpyridine under all three size relations and with ring-ring cuts switched off.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void ringRingBondTest() throws Exception {
        for (String tmpSmiles : new String[] {"c1ccccc1-c1ccccc1", "c1ccc(cc1)-c1ccccn1"}) {
            String[] tmpBoth = tmpSmiles.contains("n")
                    ? new String[] {"*c1ccccc1", "*c1ccccn1"} : new String[] {"*c1ccccc1", "*c1ccccc1"};
            this.assertSubstituents(new ErtlSubstituentExtractor(), tmpSmiles, tmpBoth);
            this.assertSubstituents(this.extractor(ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE),
                    tmpSmiles, tmpBoth);
            this.assertSubstituents(this.extractor(ErtlSubstituentExtractor.SizeRelation.SMALLER_THAN_CORE), tmpSmiles);
            this.assertSubstituents(this.extractor(ErtlSubstituentExtractor.SizeRelation.NONE), tmpSmiles, tmpBoth);
            for (ErtlSubstituentExtractor.SizeRelation tmpRelation : ErtlSubstituentExtractor.SizeRelation.values()) {
                this.assertSubstituents(new ErtlSubstituentExtractor(new ErtlSubstituentExtractor.Settings(1, 12,
                        tmpRelation, false, false, ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM, true, false)),
                        tmpSmiles);
            }
        }
    }
    //
    /**
     * Tests 4-fluorobiphenyl: with the size relation "smaller or equal to core", 4-fluorophenyl (7 heavy atoms) is not
     * accepted on the phenyl core (6 heavy atoms), without size relation (the default) it is. Also tests the documented order of the two cuts of a
     * ring-ring bond (end atom side first) and that cutting ring-ring bonds can be switched off.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void fluorobiphenylTest() throws Exception {
        String tmpSmiles = "Fc1ccc(cc1)-c2ccccc2";
        this.assertSubstituents(this.extractor(ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE), tmpSmiles,
                "*F", "*c1ccccc1");
        //phenyl (6) is smaller than the 4-fluorophenyl core (7)
        this.assertSubstituents(this.extractor(ErtlSubstituentExtractor.SizeRelation.SMALLER_THAN_CORE), tmpSmiles,
                "*F", "*c1ccccc1");
        this.assertSubstituents(new ErtlSubstituentExtractor(), tmpSmiles, "*F", "*c1ccccc1", "*c1ccc(F)cc1");
        ErtlSubstituentExtractor tmpNoRelation = this.extractor(ErtlSubstituentExtractor.SizeRelation.NONE);
        this.assertSubstituents(tmpNoRelation, tmpSmiles, "*F", "*c1ccccc1", "*c1ccc(F)cc1");
        IAtomContainer tmpMolecule = this.parse(tmpSmiles);
        List<ErtlSubstituentExtractor.SubstituentCut> tmpCuts = tmpNoRelation.extract(tmpMolecule);
        //bond order: F-c first; then the biaryl bond (begin: fluorophenyl ring atom, end: phenyl ring atom)
        Assertions.assertEquals(List.of(this.canonical("*F"), this.canonical("*c1ccccc1"), this.canonical("*c1ccc(F)cc1")),
                tmpCuts.stream().map(aCut -> this.smiles(aCut.substituent())).toList());
        IBond tmpBiarylBond = tmpCuts.get(1).originalCutBond();
        Assertions.assertSame(tmpBiarylBond, tmpCuts.get(2).originalCutBond());
        Assertions.assertSame(tmpBiarylBond.getEnd(), tmpCuts.get(1).originalSubstituentAtom());
        Assertions.assertSame(tmpBiarylBond.getBegin(), tmpCuts.get(1).originalCoreAtom());
        Assertions.assertSame(tmpBiarylBond.getBegin(), tmpCuts.get(2).originalSubstituentAtom());
        Assertions.assertEquals(6, tmpCuts.get(1).substituentHeavyAtomCount());
        Assertions.assertEquals(7, tmpCuts.get(1).coreHeavyAtomCount());
        Assertions.assertEquals(7, tmpCuts.get(2).substituentHeavyAtomCount());
        Assertions.assertEquals(6, tmpCuts.get(2).coreHeavyAtomCount());
        this.assertSubstituents(new ErtlSubstituentExtractor(new ErtlSubstituentExtractor.Settings(1, 12,
                ErtlSubstituentExtractor.SizeRelation.NONE, false, false,
                ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM, true, false)), tmpSmiles, "*F");
    }
    //</editor-fold>
    //
    //<editor-fold desc="Attachment modes">
    /**
     * Tests N-methylpyrrole with both attachment modes; with hydrogen capping, the core must be pyrrole with [nH].
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void methylpyrroleTest() throws Exception {
        this.assertSubstituents(new ErtlSubstituentExtractor(), "Cn1cccc1", "*C");
        ErtlSubstituentExtractor tmpHydrogen = new ErtlSubstituentExtractor(this.settings(
                ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE,
                ErtlSubstituentExtractor.AttachmentMode.HYDROGEN, true));
        List<ErtlSubstituentExtractor.SubstituentCut> tmpCuts = tmpHydrogen.extract(this.parse("Cn1cccc1"));
        Assertions.assertEquals(1, tmpCuts.size());
        Assertions.assertEquals(this.canonical("C"), this.smiles(tmpCuts.get(0).substituent()));
        Assertions.assertEquals(4, tmpCuts.get(0).substituent().getAtom(0).getImplicitHydrogenCount());
        String tmpCoreSmiles = this.smiles(tmpCuts.get(0).core());
        Assertions.assertEquals(this.canonical("c1cc[nH]c1"), tmpCoreSmiles);
        //the core SMILES is valid and re-parses
        Assertions.assertEquals(tmpCoreSmiles, this.canonical(tmpCoreSmiles));
        for (IAtom tmpAtom : tmpCuts.get(0).core().atoms()) {
            Assertions.assertFalse(tmpAtom instanceof IPseudoAtom);
        }
    }
    //
    /**
     * Tests the cutting of exocyclic double bonds (cyclohexanone), which is switched off by default.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void exocyclicDoubleBondTest() throws Exception {
        this.assertSubstituents(new ErtlSubstituentExtractor(), "O=C1CCCCC1");
        ErtlSubstituentExtractor tmpPseudo = new ErtlSubstituentExtractor(new ErtlSubstituentExtractor.Settings(1, 12,
                ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE, true, true,
                ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM, true, true));
        List<ErtlSubstituentExtractor.SubstituentCut> tmpCuts = tmpPseudo.extract(this.parse("O=C1CCCCC1"));
        Assertions.assertEquals(1, tmpCuts.size());
        Assertions.assertEquals(this.canonical("*=O"), this.smiles(tmpCuts.get(0).substituent()));
        Assertions.assertEquals(this.canonical("*=C1CCCCC1"), this.smiles(tmpCuts.get(0).core()));
        ErtlSubstituentExtractor tmpHydrogen = new ErtlSubstituentExtractor(new ErtlSubstituentExtractor.Settings(1, 12,
                ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE, true, true,
                ErtlSubstituentExtractor.AttachmentMode.HYDROGEN, true, true));
        tmpCuts = tmpHydrogen.extract(this.parse("O=C1CCCCC1"));
        Assertions.assertEquals(1, tmpCuts.size());
        Assertions.assertEquals(this.canonical("O"), this.smiles(tmpCuts.get(0).substituent()));
        Assertions.assertEquals(2, tmpCuts.get(0).substituent().getAtom(0).getImplicitHydrogenCount());
        Assertions.assertEquals(this.canonical("C1CCCCC1"), this.smiles(tmpCuts.get(0).core()));
        //2-pyridone keeps its exocyclic double bond with the default settings
        this.assertSubstituents(new ErtlSubstituentExtractor(), "O=c1cccc[nH]1");
    }
    //</editor-fold>
    //
    //<editor-fold desc="Size limits and size relation">
    /**
     * Tests the maximum and minimum heavy atom counts, a benzyl group on a larger core, and the phenoxy case.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void sizeLimitTest() throws Exception {
        //without size relation, since the chains are larger than the phenyl core
        ErtlSubstituentExtractor tmpNoRelation = this.extractor(ErtlSubstituentExtractor.SizeRelation.NONE);
        this.assertSubstituents(tmpNoRelation, "CCCCCCCCCCCCc1ccccc1", "*CCCCCCCCCCCC");
        this.assertSubstituents(tmpNoRelation, "CCCCCCCCCCCCCc1ccccc1");
        //with the size relation "smaller or equal to core", the dodecyl group is larger than the phenyl core
        ErtlSubstituentExtractor tmpSmallerOrEqual = this.extractor(ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE);
        this.assertSubstituents(tmpSmallerOrEqual, "CCCCCCCCCCCCc1ccccc1");
        //the default (no size relation) gives dodecyl but not tridecyl
        this.assertSubstituents(new ErtlSubstituentExtractor(), "CCCCCCCCCCCCc1ccccc1", "*CCCCCCCCCCCC");
        this.assertSubstituents(new ErtlSubstituentExtractor(), "CCCCCCCCCCCCCc1ccccc1");
        ErtlSubstituentExtractor tmpMinTwo = new ErtlSubstituentExtractor(new ErtlSubstituentExtractor.Settings(2, 12,
                ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE, true, false,
                ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM, true, false));
        this.assertSubstituents(tmpMinTwo, "Cc1ccccc1");
        this.assertSubstituents(tmpMinTwo, "CCc1ccc(C)cc1", "*CC");
        ErtlSubstituentExtractor tmpMaxOne = new ErtlSubstituentExtractor(new ErtlSubstituentExtractor.Settings(1, 1,
                ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE, true, false,
                ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM, true, false));
        this.assertSubstituents(tmpMaxOne, "CCc1ccc(C)cc1", "*C");
        //benzyl on naphthalene; the cut phenyl|CH2-naphthyl gives a non-ring side that is larger than the phenyl core
        this.assertSubstituents(tmpSmallerOrEqual, "c1ccc(cc1)Cc1ccc2ccccc2c1", "*Cc1ccccc1");
        this.assertSubstituents(tmpNoRelation, "c1ccc(cc1)Cc1ccc2ccccc2c1", "*Cc1ccccc1", "*Cc1ccc2ccccc2c1");
        this.assertSubstituents(new ErtlSubstituentExtractor(), "c1ccc(cc1)Cc1ccc2ccccc2c1", "*Cc1ccccc1",
                "*Cc1ccc2ccccc2c1");
        //core|O-phenyl gives phenoxy, core-O|phenyl gives naphthyloxy only without size relation, phenyl is never
        //extracted on its own
        this.assertSubstituents(tmpSmallerOrEqual, "c1ccc2cc(Oc3ccccc3)ccc2c1", "*Oc1ccccc1");
        this.assertSubstituents(tmpNoRelation, "c1ccc2cc(Oc3ccccc3)ccc2c1", "*Oc1ccccc1", "*Oc1ccc2ccccc2c1");
        this.assertSubstituents(new ErtlSubstituentExtractor(), "c1ccc2cc(Oc3ccccc3)ccc2c1", "*Oc1ccccc1",
                "*Oc1ccc2ccccc2c1");
    }
    //
    /**
     * Tests that the size relation also applies to ring-chain bonds: tert-butylcyclopropane and diphenylmethane give
     * nothing with the size relation "smaller or equal to core", but tert-butyl and benzyl (twice) without size relation,
     * which is the default.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void sizeRelationTest() throws Exception {
        ErtlSubstituentExtractor tmpDefault = new ErtlSubstituentExtractor();
        ErtlSubstituentExtractor tmpSmallerOrEqual = this.extractor(ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE);
        ErtlSubstituentExtractor tmpNoRelation = this.extractor(ErtlSubstituentExtractor.SizeRelation.NONE);
        this.assertSubstituents(tmpSmallerOrEqual, "CC(C)(C)C1CC1");
        this.assertSubstituents(tmpNoRelation, "CC(C)(C)C1CC1", "*C(C)(C)C");
        this.assertSubstituents(tmpDefault, "CC(C)(C)C1CC1", "*C(C)(C)C");
        this.assertSubstituents(tmpSmallerOrEqual, "c1ccc(cc1)Cc1ccccc1");
        this.assertSubstituents(tmpNoRelation, "c1ccc(cc1)Cc1ccccc1", "*Cc1ccccc1", "*Cc1ccccc1");
        this.assertSubstituents(tmpDefault, "c1ccc(cc1)Cc1ccccc1", "*Cc1ccccc1", "*Cc1ccccc1");
        //toluene gives only methyl under every size relation (ring-chain direction rule)
        for (ErtlSubstituentExtractor.SizeRelation tmpRelation : ErtlSubstituentExtractor.SizeRelation.values()) {
            this.assertSubstituents(this.extractor(tmpRelation), "Cc1ccccc1", "*C");
        }
        //equal sizes: propyl (3) vs. cyclopropyl (3); smaller: ethyl (2) vs. cyclopropyl (3)
        this.assertSubstituents(tmpDefault, "CCCC1CC1", "*CCC");
        this.assertSubstituents(tmpSmallerOrEqual, "CCCC1CC1", "*CCC");
        this.assertSubstituents(this.extractor(ErtlSubstituentExtractor.SizeRelation.SMALLER_THAN_CORE), "CCCC1CC1");
        this.assertSubstituents(this.extractor(ErtlSubstituentExtractor.SizeRelation.SMALLER_THAN_CORE), "CCC1CC1",
                "*CC");
    }
    //</editor-fold>
    //
    //<editor-fold desc="No cuts">
    /**
     * Tests molecules without cuts: acyclic, 2-pyridone, spiro compound, naphthalene, empty container; and null input.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void noCutTest() throws Exception {
        ErtlSubstituentExtractor tmpExtractor = new ErtlSubstituentExtractor();
        for (String tmpSmiles : new String[] {"CCCCCCCC(=O)O", "O=c1cccc[nH]1", "C1CCC2(CC1)CCCCC2", "c1ccc2ccccc2c1",
                "C1CC1", "[Na+].[Cl-]"}) {
            this.assertSubstituents(tmpExtractor, tmpSmiles);
        }
        Assertions.assertTrue(tmpExtractor.extract(SilentChemObjectBuilder.getInstance().newAtomContainer()).isEmpty());
        Assertions.assertThrows(NullPointerException.class, () -> tmpExtractor.extract(null));
    }
    //</editor-fold>
    //
    //<editor-fold desc="Stereochemistry">
    /**
     * Tests a stereocentre next to the cut: with pseudo atom capping, the configuration is kept with '*' in place of
     * the ring; with hydrogen capping, achiral ethanol results.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void tetrahedralStereoTest() throws Exception {
        ErtlSubstituentExtractor tmpExtractor = new ErtlSubstituentExtractor();
        String tmpR = this.singleSubstituent(tmpExtractor, "C[C@@H](O)c1ccccc1");
        String tmpS = this.singleSubstituent(tmpExtractor, "C[C@H](O)c1ccccc1");
        Assertions.assertEquals(this.canonical("C[C@@H](O)*"), tmpR);
        Assertions.assertEquals(this.canonical("C[C@H](O)*"), tmpS);
        Assertions.assertNotEquals(tmpR, tmpS);
        Assertions.assertTrue(tmpR.contains("@"));
        //round trip
        Assertions.assertEquals(tmpR, this.canonical(tmpR));
        Assertions.assertEquals(tmpS, this.canonical(tmpS));
        //explicit hydrogen atom at the stereocentre gives the same result
        Assertions.assertEquals(tmpR, this.singleSubstituent(tmpExtractor, "[H][C@](C)(O)c1ccccc1"));
        //hydrogen capping: achiral ethanol
        ErtlSubstituentExtractor tmpHydrogen = new ErtlSubstituentExtractor(this.settings(
                ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE,
                ErtlSubstituentExtractor.AttachmentMode.HYDROGEN, true));
        List<ErtlSubstituentExtractor.SubstituentCut> tmpCuts = tmpHydrogen.extract(this.parse("C[C@@H](O)c1ccccc1"));
        Assertions.assertEquals(1, tmpCuts.size());
        Assertions.assertEquals(this.canonical("CCO"), this.smiles(tmpCuts.get(0).substituent()));
        Assertions.assertEquals(0, this.stereoElementCount(tmpCuts.get(0).substituent()));
        Assertions.assertEquals(this.canonical("c1ccccc1"), this.smiles(tmpCuts.get(0).core()));
        //quaternary centre with hydrogen capping keeps its configuration (hydrogen in place of the ring)
        String tmpQuaternary = this.singleSubstituent(tmpHydrogen, "C[C@](F)(Cl)c1ccccc1");
        String tmpQuaternaryMirror = this.singleSubstituent(tmpHydrogen, "C[C@@](F)(Cl)c1ccccc1");
        Assertions.assertEquals(this.canonical("C[C@](F)(Cl)[H]"), tmpQuaternary);
        Assertions.assertEquals(this.canonical("C[C@@](F)(Cl)[H]"), tmpQuaternaryMirror);
        Assertions.assertNotEquals(tmpQuaternary, tmpQuaternaryMirror);
        Assertions.assertTrue(tmpQuaternary.contains("@"));
        //and with pseudo atom capping
        Assertions.assertEquals(this.canonical("C[C@](F)(Cl)*"), this.singleSubstituent(tmpExtractor,
                "C[C@](F)(Cl)c1ccccc1"));
        //stereocentre in the core next to the cut: (S)-nicotine
        ErtlSubstituentExtractor tmpCores = new ErtlSubstituentExtractor(this.settings(
                ErtlSubstituentExtractor.SizeRelation.NONE, ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM, true));
        List<String> tmpNicotineCores = tmpCores.extract(this.parse("CN1CCC[C@H]1c1cccnc1")).stream()
                .map(aCut -> this.smiles(aCut.core())).sorted().toList();
        //methyl cut (core: *N...), ring-ring cut in both directions
        List<String> tmpExpectedCores = new ArrayList<>(List.of(this.canonical("*N1CCC[C@H]1c1cccnc1"),
                this.canonical("CN1CCC[C@H]1*"), this.canonical("*c1cccnc1")));
        Collections.sort(tmpExpectedCores);
        Assertions.assertEquals(tmpExpectedCores, tmpNicotineCores);
    }
    //
    /**
     * Tests E/Z double bonds next to the cut with both attachment modes.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void doubleBondStereoTest() throws Exception {
        ErtlSubstituentExtractor tmpExtractor = new ErtlSubstituentExtractor();
        String tmpE = this.singleSubstituent(tmpExtractor, "C/C=C/c1ccccc1");
        String tmpZ = this.singleSubstituent(tmpExtractor, "C/C=C\\c1ccccc1");
        Assertions.assertEquals(this.canonical("C/C=C/*"), tmpE);
        Assertions.assertEquals(this.canonical("C/C=C\\*"), tmpZ);
        Assertions.assertNotEquals(tmpE, tmpZ);
        Assertions.assertEquals(tmpE, this.canonical(tmpE));
        ErtlSubstituentExtractor tmpHydrogen = new ErtlSubstituentExtractor(this.settings(
                ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE,
                ErtlSubstituentExtractor.AttachmentMode.HYDROGEN, false));
        //the double bond atom at the cut gets a second hydrogen atom, the element is dropped
        for (String tmpSmiles : new String[] {"C/C=C/c1ccccc1", "C/C=C\\c1ccccc1"}) {
            List<ErtlSubstituentExtractor.SubstituentCut> tmpCuts = tmpHydrogen.extract(this.parse(tmpSmiles));
            Assertions.assertEquals(1, tmpCuts.size());
            Assertions.assertEquals(this.canonical("CC=C"), this.smiles(tmpCuts.get(0).substituent()));
            Assertions.assertEquals(0, this.stereoElementCount(tmpCuts.get(0).substituent()));
        }
        //trisubstituted double bond: the carrier is switched to the methyl group, the configuration inverted
        for (String tmpSmiles : new String[] {"C/C=C(/C)c1ccccc1", "C/C=C(\\C)c1ccccc1", "C/C=C(/CC)c1ccccc1",
                "C/C=C(\\CC)c1ccccc1"}) {
            String tmpExpectedHydrogen = this.canonical(tmpSmiles.replace("c1ccccc1", "[H]"));
            String tmpExpectedPseudo = this.canonical(tmpSmiles.replace("c1ccccc1", "*"));
            List<ErtlSubstituentExtractor.SubstituentCut> tmpHydrogenCuts = tmpHydrogen.extract(this.parse(tmpSmiles));
            List<ErtlSubstituentExtractor.SubstituentCut> tmpPseudoCuts = tmpExtractor.extract(this.parse(tmpSmiles));
            Assertions.assertEquals(1, tmpHydrogenCuts.size(), tmpSmiles);
            Assertions.assertEquals(1, tmpPseudoCuts.size(), tmpSmiles);
            String tmpHydrogenSmiles = this.smiles(tmpHydrogenCuts.get(0).substituent());
            Assertions.assertEquals(tmpExpectedHydrogen, tmpHydrogenSmiles, tmpSmiles);
            Assertions.assertTrue(tmpHydrogenSmiles.contains("/") || tmpHydrogenSmiles.contains("\\"), tmpSmiles);
            Assertions.assertEquals(tmpExpectedPseudo, this.smiles(tmpPseudoCuts.get(0).substituent()), tmpSmiles);
        }
        Assertions.assertNotEquals(this.singleSubstituent(tmpHydrogen, "C/C=C(/C)c1ccccc1"),
                this.singleSubstituent(tmpHydrogen, "C/C=C(\\C)c1ccccc1"));
        //double bond inside the core, cut at a double bond atom (styrene derivative with a ring at the double bond)
        ErtlSubstituentExtractor tmpHydrogenCores = new ErtlSubstituentExtractor(this.settings(
                ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE,
                ErtlSubstituentExtractor.AttachmentMode.HYDROGEN, true));
        List<ErtlSubstituentExtractor.SubstituentCut> tmpCuts = tmpHydrogenCores.extract(
                this.parse("C/C(F)=C(/C)c1ccccc1"));
        Assertions.assertEquals(1, tmpCuts.size());
        Assertions.assertEquals(this.canonical("C/C(F)=C(/C)[H]"), this.smiles(tmpCuts.get(0).substituent()));
        //stereo double bond in a macrocyclic core, the cut bond is a carrier of the core's double bond element
        ErtlSubstituentExtractor tmpPseudoCores = new ErtlSubstituentExtractor(this.settings(
                ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE,
                ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM, true));
        for (String tmpSmiles : new String[] {"C/C1=C/CCCCCCCC1", "C/C1=C\\CCCCCCCC1"}) {
            tmpCuts = tmpPseudoCores.extract(this.parse(tmpSmiles));
            Assertions.assertEquals(1, tmpCuts.size(), tmpSmiles);
            String tmpPseudoCore = this.smiles(tmpCuts.get(0).core());
            Assertions.assertEquals(this.canonical("*" + tmpSmiles.substring(1)), tmpPseudoCore, tmpSmiles);
            Assertions.assertTrue(tmpPseudoCore.contains("/") || tmpPseudoCore.contains("\\"), tmpSmiles);
            tmpCuts = tmpHydrogenCores.extract(this.parse(tmpSmiles));
            Assertions.assertEquals(1, tmpCuts.size(), tmpSmiles);
            String tmpHydrogenCore = this.smiles(tmpCuts.get(0).core());
            Assertions.assertEquals(this.canonical("[H]" + tmpSmiles.substring(1)), tmpHydrogenCore, tmpSmiles);
            Assertions.assertTrue(tmpHydrogenCore.contains("/") || tmpHydrogenCore.contains("\\"), tmpSmiles);
        }
        Assertions.assertNotEquals(this.smiles(tmpHydrogenCores.extract(this.parse("C/C1=C/CCCCCCCC1")).get(0).core()),
                this.smiles(tmpHydrogenCores.extract(this.parse("C/C1=C\\CCCCCCCC1")).get(0).core()));
    }
    //
    /**
     * Tests that no stereo elements are transferred if stereochemistry is not preserved.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void noStereoTest() throws Exception {
        for (ErtlSubstituentExtractor.AttachmentMode tmpMode : ErtlSubstituentExtractor.AttachmentMode.values()) {
            ErtlSubstituentExtractor tmpExtractor = new ErtlSubstituentExtractor(new ErtlSubstituentExtractor.Settings(
                    1, 12, ErtlSubstituentExtractor.SizeRelation.NONE, true, true, tmpMode, false, true));
            for (String tmpSmiles : ErtlSubstituentExtractorTest.VARIED_SMILES) {
                for (ErtlSubstituentExtractor.SubstituentCut tmpCut : tmpExtractor.extract(this.parse(tmpSmiles))) {
                    Assertions.assertEquals(0, this.stereoElementCount(tmpCut.substituent()), tmpSmiles);
                    Assertions.assertEquals(0, this.stereoElementCount(tmpCut.core()), tmpSmiles);
                }
            }
        }
        Assertions.assertEquals(this.canonical("CC(O)*"), this.singleSubstituent(new ErtlSubstituentExtractor(
                new ErtlSubstituentExtractor.Settings(1, 12, ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE,
                        true, false, ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM, false, false)),
                "C[C@@H](O)c1ccccc1"));
    }
    //
    /**
     * Tests a 1,4-disubstituted cyclohexane: with hydrogen capping, the remaining centre of the core loses its
     * stereogenicity and its element is removed; with pseudo atom capping, both elements of the core are kept.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void nonStereogenicCoreTest() throws Exception {
        String tmpSmiles = "C[C@H]1CC[C@@H](O)CC1";
        ErtlSubstituentExtractor tmpHydrogen = new ErtlSubstituentExtractor(this.settings(
                ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE,
                ErtlSubstituentExtractor.AttachmentMode.HYDROGEN, true));
        List<ErtlSubstituentExtractor.SubstituentCut> tmpCuts = tmpHydrogen.extract(this.parse(tmpSmiles));
        Assertions.assertEquals(2, tmpCuts.size());
        List<String> tmpCores = new ArrayList<>();
        for (ErtlSubstituentExtractor.SubstituentCut tmpCut : tmpCuts) {
            Assertions.assertEquals(0, this.stereoElementCount(tmpCut.core()));
            tmpCores.add(this.smiles(tmpCut.core()));
        }
        Collections.sort(tmpCores);
        List<String> tmpExpected = new ArrayList<>(List.of(this.canonical("OC1CCCCC1"), this.canonical("CC1CCCCC1")));
        Collections.sort(tmpExpected);
        Assertions.assertEquals(tmpExpected, tmpCores);
        ErtlSubstituentExtractor tmpPseudo = new ErtlSubstituentExtractor(this.settings(
                ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE,
                ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM, true));
        tmpCuts = tmpPseudo.extract(this.parse(tmpSmiles));
        Assertions.assertEquals(2, tmpCuts.size());
        Assertions.assertEquals(this.canonical("*[C@H]1CC[C@@H](O)CC1"), this.smiles(tmpCuts.get(0).core()));
        Assertions.assertEquals(this.canonical("C[C@H]1CC[C@@H](*)CC1"), this.smiles(tmpCuts.get(1).core()));
        for (ErtlSubstituentExtractor.SubstituentCut tmpCut : tmpCuts) {
            Assertions.assertEquals(2, this.stereoElementCount(tmpCut.core()));
        }
        //cis and trans give different cores with pseudo atoms
        Assertions.assertNotEquals(this.smiles(tmpCuts.get(0).core()),
                this.smiles(tmpPseudo.extract(this.parse("C[C@H]1CC[C@H](O)CC1")).get(0).core()));
    }
    //</editor-fold>
    //
    //<editor-fold desc="Special input">
    /**
     * Tests salts (counter ions are neither part of a fragment nor counted) and charged substituents.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void saltAndChargeTest() throws Exception {
        ErtlSubstituentExtractor tmpCores = new ErtlSubstituentExtractor(this.settings(
                ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE,
                ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM, true));
        List<ErtlSubstituentExtractor.SubstituentCut> tmpCuts = tmpCores.extract(this.parse("Cc1ccccc1.[Na+].[Cl-]"));
        Assertions.assertEquals(1, tmpCuts.size());
        Assertions.assertEquals(this.canonical("*C"), this.smiles(tmpCuts.get(0).substituent()));
        Assertions.assertEquals(this.canonical("*c1ccccc1"), this.smiles(tmpCuts.get(0).core()));
        Assertions.assertEquals(1, tmpCuts.get(0).substituentHeavyAtomCount());
        Assertions.assertEquals(6, tmpCuts.get(0).coreHeavyAtomCount());
        //nitro group with charges intact
        tmpCuts = tmpCores.extract(this.parse("[O-][N+](=O)c1ccccc1"));
        Assertions.assertEquals(1, tmpCuts.size());
        String tmpNitro = this.smiles(tmpCuts.get(0).substituent());
        Assertions.assertEquals(this.canonical("*[N+](=O)[O-]"), tmpNitro);
        Assertions.assertTrue(tmpNitro.contains("[N+]") && tmpNitro.contains("[O-]"));
        //quaternary ammonium substituent
        this.assertSubstituents(tmpCores, "C[N+](C)(C)Cc1ccccc1", "*C[N+](C)(C)C");
    }
    //
    /**
     * Tests input with explicit hydrogen atoms, isotopic hydrogen atoms, and pseudo atoms.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void explicitHydrogenAndPseudoAtomTest() throws Exception {
        ErtlSubstituentExtractor tmpExtractor = new ErtlSubstituentExtractor();
        this.assertSubstituents(tmpExtractor, "[H]C([H])([H])c1c([H])c([H])c([H])c([H])c1[H]", "*C");
        List<ErtlSubstituentExtractor.SubstituentCut> tmpCuts = tmpExtractor.extract(
                this.parse("[H]C([H])([H])c1c([H])c([H])c([H])c([H])c1[H]"));
        Assertions.assertEquals(1, tmpCuts.get(0).substituentHeavyAtomCount());
        Assertions.assertEquals(6, tmpCuts.get(0).coreHeavyAtomCount());
        //the same as implicit hydrogen atoms, also with hydrogen capping and cores
        ErtlSubstituentExtractor tmpHydrogen = new ErtlSubstituentExtractor(this.settings(
                ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE,
                ErtlSubstituentExtractor.AttachmentMode.HYDROGEN, true));
        Assertions.assertEquals(this.signature(tmpHydrogen.extract(this.parse("Cc1ccccc1"))),
                this.signature(tmpHydrogen.extract(this.parse("[H]C([H])([H])c1c([H])c([H])c([H])c([H])c1[H]"))));
        //deuterated methyl group: the deuterium atoms stay explicit atoms of the substituent and are not counted
        IAtomContainer tmpDeuterated = this.parse("[2H]C([2H])([2H])c1ccccc1");
        for (ErtlSubstituentExtractor tmpCurrent : new ErtlSubstituentExtractor[] {tmpExtractor, tmpHydrogen}) {
            tmpCuts = tmpCurrent.extract(tmpDeuterated);
            Assertions.assertEquals(1, tmpCuts.size());
            Assertions.assertEquals(1, tmpCuts.get(0).substituentHeavyAtomCount());
            int tmpHydrogenAtoms = 0;
            for (IAtom tmpAtom : tmpCuts.get(0).substituent().atoms()) {
                if (tmpAtom.getAtomicNumber() == 1) {
                    tmpHydrogenAtoms++;
                    Assertions.assertEquals(2, tmpAtom.getMassNumber());
                }
            }
            Assertions.assertEquals(3, tmpHydrogenAtoms);
            //throws an AssertionError if the SMILES code cannot be generated
            Assertions.assertFalse(this.smiles(tmpCuts.get(0).substituent()).isEmpty());
        }
        //deuterium at the ring is never cut off
        this.assertSubstituents(tmpExtractor, "[2H]c1ccccc1C", "*C");
        //deuterium at the stereocentre
        Assertions.assertDoesNotThrow(() -> tmpExtractor.extract(this.parse("[2H][C@](C)(O)c1ccccc1")));
        //input pseudo atoms are neither cut off nor counted
        tmpCuts = tmpExtractor.extract(this.parse("*c1ccccc1C"));
        Assertions.assertEquals(1, tmpCuts.size());
        Assertions.assertEquals(this.canonical("*C"), this.smiles(tmpCuts.get(0).substituent()));
        Assertions.assertEquals(6, tmpCuts.get(0).coreHeavyAtomCount());
        this.assertSubstituents(tmpExtractor, "*C1CC1");
        this.assertSubstituents(tmpExtractor, "*CC1CCCCC1", "*C*");
    }
    //
    /**
     * Tests that wrong ring flags of the input are ignored and not changed.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void staleRingFlagsTest() throws Exception {
        ErtlSubstituentExtractor tmpExtractor = new ErtlSubstituentExtractor();
        for (boolean tmpFlag : new boolean[] {true, false}) {
            IAtomContainer tmpMolecule = this.parse("Cc1ccccc1");
            for (IAtom tmpAtom : tmpMolecule.atoms()) {
                tmpAtom.setIsInRing(tmpFlag);
            }
            for (IBond tmpBond : tmpMolecule.bonds()) {
                tmpBond.setIsInRing(tmpFlag);
            }
            List<ErtlSubstituentExtractor.SubstituentCut> tmpCuts = tmpExtractor.extract(tmpMolecule);
            Assertions.assertEquals(1, tmpCuts.size());
            Assertions.assertEquals(this.canonical("*C"), this.smiles(tmpCuts.get(0).substituent()));
            for (IAtom tmpAtom : tmpMolecule.atoms()) {
                Assertions.assertEquals(tmpFlag, tmpAtom.isInRing());
            }
            for (IBond tmpBond : tmpMolecule.bonds()) {
                Assertions.assertEquals(tmpFlag, tmpBond.isInRing());
            }
        }
        //acyclic molecule with wrong ring flags
        IAtomContainer tmpAcyclic = this.parse("CCCCO");
        for (IAtom tmpAtom : tmpAcyclic.atoms()) {
            tmpAtom.setIsInRing(true);
        }
        Assertions.assertTrue(tmpExtractor.extract(tmpAcyclic).isEmpty());
    }
    //</editor-fold>
    //
    //<editor-fold desc="Immutability, independence, determinism, settings">
    /**
     * Tests that the input molecule is not changed by the extraction, for several molecules and settings.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void inputImmutabilityTest() throws Exception {
        for (ErtlSubstituentExtractor tmpExtractor : this.variedExtractors()) {
            for (String tmpSmiles : ErtlSubstituentExtractorTest.VARIED_SMILES) {
                IAtomContainer tmpMolecule = this.parse(tmpSmiles);
                tmpMolecule.setProperty("key", "value");
                tmpMolecule.getAtom(0).setProperty("atomKey", "atomValue");
                String tmpBefore = this.snapshot(tmpMolecule);
                tmpExtractor.extract(tmpMolecule);
                Assertions.assertEquals(tmpBefore, this.snapshot(tmpMolecule), tmpSmiles);
            }
        }
    }
    //
    /**
     * Tests that the returned fragments are independent of each other and of the input molecule.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void fragmentIndependenceTest() throws Exception {
        ErtlSubstituentExtractor tmpExtractor = new ErtlSubstituentExtractor(this.settings(
                ErtlSubstituentExtractor.SizeRelation.NONE, ErtlSubstituentExtractor.AttachmentMode.HYDROGEN, true));
        IAtomContainer tmpMolecule = this.parse("Fc1ccc(cc1)-c2ccc(C)cc2");
        List<ErtlSubstituentExtractor.SubstituentCut> tmpCuts = tmpExtractor.extract(tmpMolecule);
        Assertions.assertTrue(tmpCuts.size() >= 4);
        String tmpInputBefore = this.snapshot(tmpMolecule);
        List<String> tmpSignatureBefore = this.signature(tmpCuts.subList(1, tmpCuts.size()));
        //mutate the first cut's fragments
        IAtomContainer tmpFirstSubstituent = tmpCuts.get(0).substituent();
        IAtomContainer tmpFirstCore = tmpCuts.get(0).core();
        for (IAtom tmpAtom : tmpFirstSubstituent.atoms()) {
            tmpAtom.setFormalCharge(3);
            tmpAtom.setImplicitHydrogenCount(7);
            tmpAtom.setIsAromatic(!tmpAtom.isAromatic());
        }
        for (IAtom tmpAtom : tmpFirstCore.atoms()) {
            tmpAtom.setFormalCharge(-2);
            tmpAtom.setImplicitHydrogenCount(0);
        }
        for (IBond tmpBond : tmpFirstCore.bonds()) {
            tmpBond.setOrder(IBond.Order.TRIPLE);
        }
        tmpFirstCore.removeBond(tmpFirstCore.getBond(0));
        Assertions.assertEquals(tmpInputBefore, this.snapshot(tmpMolecule));
        Assertions.assertEquals(tmpSignatureBefore, this.signature(tmpCuts.subList(1, tmpCuts.size())));
        //no atom or bond object is shared between the fragments and the input
        List<IAtomContainer> tmpContainers = new ArrayList<>();
        tmpContainers.add(tmpMolecule);
        for (ErtlSubstituentExtractor.SubstituentCut tmpCut : tmpCuts) {
            tmpContainers.add(tmpCut.substituent());
            tmpContainers.add(tmpCut.core());
        }
        for (int i = 0; i < tmpContainers.size(); i++) {
            for (int j = i + 1; j < tmpContainers.size(); j++) {
                for (IAtom tmpAtom : tmpContainers.get(i).atoms()) {
                    Assertions.assertEquals(-1, tmpContainers.get(j).indexOf(tmpAtom));
                }
            }
        }
        //the returned list is unmodifiable
        Assertions.assertThrows(UnsupportedOperationException.class, () -> tmpCuts.add(tmpCuts.get(0)));
    }
    //
    /**
     * Tests that repeated extractions give identical results in identical order.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void determinismTest() throws Exception {
        for (ErtlSubstituentExtractor tmpExtractor : this.variedExtractors()) {
            for (String tmpSmiles : ErtlSubstituentExtractorTest.VARIED_SMILES) {
                IAtomContainer tmpMolecule = this.parse(tmpSmiles);
                List<String> tmpFirst = this.signature(tmpExtractor.extract(tmpMolecule));
                Assertions.assertEquals(tmpFirst, this.signature(tmpExtractor.extract(tmpMolecule)), tmpSmiles);
                Assertions.assertEquals(tmpFirst, this.signature(tmpExtractor.extract(this.parse(tmpSmiles))), tmpSmiles);
            }
        }
    }
    //
    /**
     * Tests the validation and the defaults of the settings.
     */
    @Test
    public void settingsTest() {
        ErtlSubstituentExtractor.Settings tmpDefaults = ErtlSubstituentExtractor.Settings.defaults();
        Assertions.assertEquals(1, tmpDefaults.minSubstituentHeavyAtoms());
        Assertions.assertEquals(12, tmpDefaults.maxSubstituentHeavyAtoms());
        Assertions.assertEquals(ErtlSubstituentExtractor.SizeRelation.NONE, tmpDefaults.sizeRelation());
        Assertions.assertTrue(tmpDefaults.cutRingRingBonds());
        Assertions.assertFalse(tmpDefaults.cutExocyclicDoubleBonds());
        Assertions.assertEquals(ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM, tmpDefaults.attachmentMode());
        Assertions.assertTrue(tmpDefaults.preserveStereochemistry());
        Assertions.assertFalse(tmpDefaults.buildCores());
        Assertions.assertEquals(tmpDefaults, new ErtlSubstituentExtractor().getSettings());
        Assertions.assertThrows(IllegalArgumentException.class, () -> new ErtlSubstituentExtractor.Settings(0, 12,
                ErtlSubstituentExtractor.SizeRelation.NONE, true, false,
                ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM, true, false));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new ErtlSubstituentExtractor.Settings(5, 4,
                ErtlSubstituentExtractor.SizeRelation.NONE, true, false,
                ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM, true, false));
        Assertions.assertThrows(NullPointerException.class, () -> new ErtlSubstituentExtractor.Settings(1, 12,
                null, true, false, ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM, true, false));
        Assertions.assertThrows(NullPointerException.class, () -> new ErtlSubstituentExtractor.Settings(1, 12,
                ErtlSubstituentExtractor.SizeRelation.NONE, true, false, null, true, false));
        Assertions.assertThrows(NullPointerException.class, () -> new ErtlSubstituentExtractor(null));
        Assertions.assertDoesNotThrow(() -> new ErtlSubstituentExtractor.Settings(3, 3,
                ErtlSubstituentExtractor.SizeRelation.NONE, true, false,
                ErtlSubstituentExtractor.AttachmentMode.HYDROGEN, true, false));
    }
    //
    /**
     * Tests that one shared extractor instance gives the same results in parallel as sequentially, for about 1000
     * molecules per setting.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void threadSafetyTest() throws Exception {
        int tmpRepetitions = 1000 / ErtlSubstituentExtractorTest.VARIED_SMILES.size() + 1;
        List<String> tmpSmilesList = new ArrayList<>();
        for (int i = 0; i < tmpRepetitions; i++) {
            tmpSmilesList.addAll(ErtlSubstituentExtractorTest.VARIED_SMILES);
        }
        Assertions.assertTrue(tmpSmilesList.size() >= 1000);
        ForkJoinPool tmpPool = new ForkJoinPool(8);
        try {
            for (ErtlSubstituentExtractor tmpExtractor : this.variedExtractors()) {
                List<IAtomContainer> tmpSequentialMolecules = new ArrayList<>();
                for (String tmpSmiles : tmpSmilesList) {
                    tmpSequentialMolecules.add(this.parse(tmpSmiles));
                }
                List<IAtomContainer> tmpParallelMolecules = new ArrayList<>();
                for (String tmpSmiles : tmpSmilesList) {
                    tmpParallelMolecules.add(this.parse(tmpSmiles));
                }
                List<List<String>> tmpSequential = new ArrayList<>();
                for (IAtomContainer tmpMolecule : tmpSequentialMolecules) {
                    tmpSequential.add(this.signature(tmpExtractor.extract(tmpMolecule)));
                }
                List<List<String>> tmpParallel = tmpPool.submit(() -> IntStream.range(0, tmpParallelMolecules.size())
                        .parallel()
                        .mapToObj(anIndex -> this.signature(tmpExtractor.extract(tmpParallelMolecules.get(anIndex))))
                        .collect(Collectors.toList())).get();
                Assertions.assertEquals(tmpSequential, tmpParallel);
            }
        } finally {
            tmpPool.shutdown();
        }
    }
    //
    /**
     * Tests an allene with extended tetrahedral stereo next to a ring: if the cut bond carries a peripheral atom of the
     * allene, the element is dropped without exception; if the allene lies entirely in the substituent, its
     * configuration is kept with both attachment modes.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void alleneStereoTest() throws Exception {
        ErtlSubstituentExtractor tmpPseudo = new ErtlSubstituentExtractor(this.settings(
                ErtlSubstituentExtractor.SizeRelation.NONE, ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM, true));
        ErtlSubstituentExtractor tmpHydrogen = new ErtlSubstituentExtractor(this.settings(
                ErtlSubstituentExtractor.SizeRelation.NONE, ErtlSubstituentExtractor.AttachmentMode.HYDROGEN, true));
        //the input really carries an extended tetrahedral element
        Assertions.assertEquals(IStereoElement.AL,
                this.parse("CC=[C@]=CCc1ccccc1").stereoElements().iterator().next().getConfigClass());
        //allene inside the substituent
        String tmpR = this.singleSubstituent(tmpPseudo, "CC=[C@]=CCc1ccccc1");
        String tmpS = this.singleSubstituent(tmpPseudo, "CC=[C@@]=CCc1ccccc1");
        Assertions.assertEquals(this.canonical("CC=[C@]=CC*"), tmpR);
        Assertions.assertEquals(this.canonical("CC=[C@@]=CC*"), tmpS);
        Assertions.assertNotEquals(tmpR, tmpS);
        Assertions.assertTrue(tmpR.contains("@"));
        Assertions.assertEquals(tmpR, this.canonical(tmpR));
        Assertions.assertEquals(this.canonical("CC=[C@]=CC"), this.singleSubstituent(tmpHydrogen, "CC=[C@]=CCc1ccccc1"));
        Assertions.assertNotEquals(this.singleSubstituent(tmpHydrogen, "CC=[C@]=CCc1ccccc1"),
                this.singleSubstituent(tmpHydrogen, "CC=[C@@]=CCc1ccccc1"));
        //allene directly at the ring: the ring atom is a peripheral atom of the element, which is dropped
        for (ErtlSubstituentExtractor tmpExtractor : new ErtlSubstituentExtractor[] {tmpPseudo, tmpHydrogen}) {
            for (String tmpSmiles : new String[] {"CC=[C@]=Cc1ccccc1", "CC=[C@@]=Cc1ccccc1"}) {
                List<ErtlSubstituentExtractor.SubstituentCut> tmpCuts = Assertions.assertDoesNotThrow(
                        () -> tmpExtractor.extract(this.parse(tmpSmiles)));
                Assertions.assertEquals(1, tmpCuts.size(), tmpSmiles);
                Assertions.assertEquals(0, this.stereoElementCount(tmpCuts.get(0).substituent()), tmpSmiles);
                Assertions.assertEquals(0, this.stereoElementCount(tmpCuts.get(0).core()), tmpSmiles);
                String tmpExpected = tmpExtractor == tmpPseudo ? "CC=C=C*" : "CC=C=C";
                Assertions.assertEquals(this.canonical(tmpExpected), this.smiles(tmpCuts.get(0).substituent()), tmpSmiles);
            }
        }
    }
    //
    /**
     * Tests an atropisomeric biaryl (2-methylbiphenyl-2'-ol with an explicitly added atropisomeric element): if the axis
     * is the cut bond, the element is dropped without exception; if the axis lies entirely in the core (methyl and
     * hydroxy cuts), the element is kept.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void atropisomerStereoTest() throws Exception {
        IAtomContainer tmpMolecule = this.parse("Cc1ccccc1-c1c(O)cccc1");
        IBond tmpAxis = null;
        for (IBond tmpBond : tmpMolecule.bonds()) {
            if (tmpBond.getBegin().isAromatic() && tmpBond.getEnd().isAromatic() && !tmpBond.isAromatic()) {
                tmpAxis = tmpBond;
            }
        }
        Assertions.assertNotNull(tmpAxis);
        List<IAtom> tmpCarriers = new ArrayList<>(4);
        for (IAtom tmpEndAtom : new IAtom[] {tmpAxis.getBegin(), tmpAxis.getEnd()}) {
            for (IBond tmpBond : tmpMolecule.getConnectedBondsList(tmpEndAtom)) {
                if (tmpBond != tmpAxis) {
                    tmpCarriers.add(tmpBond.getOther(tmpEndAtom));
                }
            }
        }
        Assertions.assertEquals(4, tmpCarriers.size());
        tmpMolecule.addStereoElement(new Atropisomeric(tmpAxis, tmpCarriers.toArray(new IAtom[4]), IStereoElement.LEFT));
        for (ErtlSubstituentExtractor.AttachmentMode tmpMode : ErtlSubstituentExtractor.AttachmentMode.values()) {
            ErtlSubstituentExtractor tmpExtractor = new ErtlSubstituentExtractor(this.settings(
                    ErtlSubstituentExtractor.SizeRelation.NONE, tmpMode, true));
            List<ErtlSubstituentExtractor.SubstituentCut> tmpCuts = Assertions.assertDoesNotThrow(
                    () -> tmpExtractor.extract(tmpMolecule));
            //methyl, hydroxy, and the axis in both directions
            Assertions.assertEquals(4, tmpCuts.size());
            for (ErtlSubstituentExtractor.SubstituentCut tmpCut : tmpCuts) {
                //throws an AssertionError if the SMILES code cannot be generated
                this.smiles(tmpCut.substituent());
                this.smiles(tmpCut.core());
                boolean tmpIsAxisCut = tmpCut.originalCutBond() == tmpAxis;
                Assertions.assertEquals(0, this.stereoElementCount(tmpCut.substituent(), IStereoElement.AT));
                Assertions.assertEquals(tmpIsAxisCut ? 0 : 1, this.stereoElementCount(tmpCut.core(), IStereoElement.AT));
            }
        }
        ErtlSubstituentExtractor tmpNoRingRing = new ErtlSubstituentExtractor(new ErtlSubstituentExtractor.Settings(1, 12,
                ErtlSubstituentExtractor.SizeRelation.NONE, false, false, ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM,
                true, true));
        Assertions.assertEquals(2, tmpNoRingRing.extract(tmpMolecule).size());
    }
    //
    /**
     * Tests that radicals (single electrons) are carried into the fragment that contains their atom.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void radicalTest() throws Exception {
        for (ErtlSubstituentExtractor.AttachmentMode tmpMode : ErtlSubstituentExtractor.AttachmentMode.values()) {
            ErtlSubstituentExtractor tmpExtractor = new ErtlSubstituentExtractor(this.settings(
                    ErtlSubstituentExtractor.SizeRelation.NONE, tmpMode, true));
            //benzyl radical: the radical centre is in the substituent
            IAtomContainer tmpBenzyl = this.parse("[CH2]c1ccccc1");
            tmpBenzyl.addSingleElectron(0);
            List<ErtlSubstituentExtractor.SubstituentCut> tmpCuts = tmpExtractor.extract(tmpBenzyl);
            Assertions.assertEquals(1, tmpCuts.size());
            IAtomContainer tmpSubstituent = tmpCuts.get(0).substituent();
            Assertions.assertEquals(1, tmpSubstituent.getSingleElectronCount());
            Assertions.assertEquals(6, tmpSubstituent.getSingleElectron(0).getAtom().getAtomicNumber());
            Assertions.assertTrue(tmpSubstituent.contains(tmpSubstituent.getSingleElectron(0).getAtom()));
            Assertions.assertEquals(0, tmpCuts.get(0).core().getSingleElectronCount());
            Assertions.assertEquals(1, tmpBenzyl.getSingleElectronCount());
            //1-methylcyclohexyl radical: the radical centre is in the core
            IAtomContainer tmpCyclohexyl = this.parse("C[C]1CCCCC1");
            tmpCyclohexyl.addSingleElectron(1);
            tmpCuts = tmpExtractor.extract(tmpCyclohexyl);
            Assertions.assertEquals(1, tmpCuts.size());
            Assertions.assertEquals(0, tmpCuts.get(0).substituent().getSingleElectronCount());
            IAtomContainer tmpCore = tmpCuts.get(0).core();
            Assertions.assertEquals(1, tmpCore.getSingleElectronCount());
            IAtom tmpRadicalAtom = tmpCore.getSingleElectron(0).getAtom();
            Assertions.assertTrue(tmpCore.contains(tmpRadicalAtom));
            //the radical centre is the cut atom of the core
            Assertions.assertEquals(tmpMode == ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM ? 3 : 2,
                    tmpCore.getConnectedBondsCount(tmpRadicalAtom));
            //throws an AssertionError if the SMILES code cannot be generated
            this.smiles(tmpSubstituent);
            this.smiles(tmpCore);
        }
    }
    //
    /**
     * Tests that one and the same input container can be extracted from several threads at once, with results
     * identical to the sequential ones and without changes to the input.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void sharedInputThreadSafetyTest() throws Exception {
        IAtomContainer tmpMolecule = this.parse("C[C@@H](O)c1ccc(cc1)-c1ccc(F)cc1.[Na+].[Cl-]");
        tmpMolecule.addSingleElectron(0);
        String tmpBefore = this.snapshot(tmpMolecule);
        ForkJoinPool tmpPool = new ForkJoinPool(8);
        try {
            for (ErtlSubstituentExtractor tmpExtractor : this.variedExtractors()) {
                List<String> tmpSequential = this.signature(tmpExtractor.extract(tmpMolecule));
                Assertions.assertFalse(tmpSequential.isEmpty());
                List<List<String>> tmpParallel = tmpPool.submit(() -> IntStream.range(0, 400).parallel()
                        .mapToObj(anIndex -> this.signature(tmpExtractor.extract(tmpMolecule)))
                        .collect(Collectors.toList())).get();
                for (List<String> tmpResult : tmpParallel) {
                    Assertions.assertEquals(tmpSequential, tmpResult);
                }
            }
        } finally {
            tmpPool.shutdown();
        }
        Assertions.assertEquals(tmpBefore, this.snapshot(tmpMolecule));
    }
    //</editor-fold>
    //
    //<editor-fold desc="Private helper methods">
    /**
     * Parses a SMILES code.
     *
     * @param aSmiles SMILES code
     * @return molecule
     * @throws CDKException if the SMILES code is invalid
     */
    private IAtomContainer parse(String aSmiles) throws CDKException {
        return new SmilesParser(SilentChemObjectBuilder.getInstance()).parseSmiles(aSmiles);
    }
    //
    /**
     * Creates the unique SMILES code of a container; fails the test if it cannot be generated.
     *
     * @param aContainer container
     * @return unique SMILES code
     */
    private String smiles(IAtomContainer aContainer) {
        try {
            return new SmilesGenerator(ErtlSubstituentExtractorTest.SMILES_FLAVOR).create(aContainer);
        } catch (CDKException anException) {
            throw new AssertionError("SMILES generation failed", anException);
        }
    }
    //
    /**
     * Parses the given SMILES code, suppresses explicit hydrogen atoms and returns the unique SMILES code.
     *
     * @param aSmiles SMILES code
     * @return canonical SMILES code
     * @throws CDKException if the SMILES code is invalid
     */
    private String canonical(String aSmiles) throws CDKException {
        IAtomContainer tmpMolecule = this.parse(aSmiles);
        AtomContainerManipulator.suppressHydrogens(tmpMolecule);
        return this.smiles(tmpMolecule);
    }
    //
    /**
     * Asserts that the substituents of the given molecule are exactly the given ones (as multiset). Also checks that
     * every fragment can be written as SMILES.
     *
     * @param anExtractor extractor
     * @param aSmiles input SMILES code
     * @param anExpectedSubstituents expected substituent SMILES codes
     * @throws CDKException if a SMILES code is invalid
     */
    private void assertSubstituents(ErtlSubstituentExtractor anExtractor, String aSmiles, String... anExpectedSubstituents)
            throws CDKException {
        List<String> tmpExpected = new ArrayList<>();
        for (String tmpSmiles : anExpectedSubstituents) {
            tmpExpected.add(this.canonical(tmpSmiles));
        }
        Collections.sort(tmpExpected);
        List<String> tmpActual = new ArrayList<>();
        for (ErtlSubstituentExtractor.SubstituentCut tmpCut : anExtractor.extract(this.parse(aSmiles))) {
            tmpActual.add(this.smiles(tmpCut.substituent()));
        }
        Collections.sort(tmpActual);
        Assertions.assertEquals(tmpExpected, tmpActual, aSmiles);
    }
    //
    /**
     * Extracts the substituents of the given molecule, asserts that there is exactly one, and returns its SMILES code.
     *
     * @param anExtractor extractor
     * @param aSmiles input SMILES code
     * @return unique SMILES code of the only substituent
     * @throws CDKException if the SMILES code is invalid
     */
    private String singleSubstituent(ErtlSubstituentExtractor anExtractor, String aSmiles) throws CDKException {
        List<ErtlSubstituentExtractor.SubstituentCut> tmpCuts = anExtractor.extract(this.parse(aSmiles));
        Assertions.assertEquals(1, tmpCuts.size(), aSmiles);
        return this.smiles(tmpCuts.get(0).substituent());
    }
    //
    /**
     * Returns a signature of the given cuts (in their order) for comparisons: substituent and core SMILES codes, heavy
     * atom counts, and indices of the original objects. Checks that all fragments can be written as SMILES.
     *
     * @param aCuts cuts
     * @return list of strings
     */
    private List<String> signature(List<ErtlSubstituentExtractor.SubstituentCut> aCuts) {
        List<String> tmpSignature = new ArrayList<>(aCuts.size());
        for (ErtlSubstituentExtractor.SubstituentCut tmpCut : aCuts) {
            tmpSignature.add(this.smiles(tmpCut.substituent()) + " | "
                    + (tmpCut.core() == null ? "-" : this.smiles(tmpCut.core())) + " | "
                    + tmpCut.substituentHeavyAtomCount() + " | " + tmpCut.coreHeavyAtomCount() + " | "
                    + tmpCut.originalCutBond().getOrder() + " | "
                    + tmpCut.originalSubstituentAtom().getSymbol() + " | " + tmpCut.originalCoreAtom().getSymbol());
        }
        return tmpSignature;
    }
    //
    /**
     * Returns a string snapshot of all relevant data of a molecule.
     *
     * @param aMolecule molecule
     * @return snapshot
     */
    @SuppressWarnings("rawtypes")
    private String snapshot(IAtomContainer aMolecule) {
        StringBuilder tmpBuilder = new StringBuilder();
        tmpBuilder.append(aMolecule.getAtomCount()).append(';').append(aMolecule.getBondCount()).append(';')
                .append(aMolecule.getProperties()).append(';').append(aMolecule.flags()).append('\n');
        for (IAtom tmpAtom : aMolecule.atoms()) {
            tmpBuilder.append(System.identityHashCode(tmpAtom)).append(',').append(tmpAtom.getSymbol()).append(',')
                    .append(tmpAtom.getAtomicNumber()).append(',').append(tmpAtom.getMassNumber()).append(',')
                    .append(tmpAtom.getFormalCharge()).append(',').append(tmpAtom.getImplicitHydrogenCount())
                    .append(',').append(tmpAtom.flags()).append(',').append(tmpAtom.getProperties()).append('\n');
        }
        for (IBond tmpBond : aMolecule.bonds()) {
            tmpBuilder.append(System.identityHashCode(tmpBond)).append(',').append(aMolecule.indexOf(tmpBond.getBegin()))
                    .append(',').append(aMolecule.indexOf(tmpBond.getEnd())).append(',').append(tmpBond.getOrder())
                    .append(',').append(tmpBond.flags()).append('\n');
        }
        int tmpStereoCount = 0;
        for (IStereoElement tmpElement : aMolecule.stereoElements()) {
            tmpStereoCount++;
            tmpBuilder.append(tmpElement.getConfigClass()).append(',').append(tmpElement.getConfigOrder()).append(',')
                    .append(System.identityHashCode(tmpElement.getFocus())).append(',');
            for (Object tmpCarrier : tmpElement.getCarriers()) {
                tmpBuilder.append(System.identityHashCode(tmpCarrier)).append(' ');
            }
            tmpBuilder.append('\n');
        }
        tmpBuilder.append(tmpStereoCount).append('\n').append(this.smiles(aMolecule));
        return tmpBuilder.toString();
    }
    //
    /**
     * Counts the stereo elements of a container.
     *
     * @param aContainer container
     * @return number of stereo elements
     */
    @SuppressWarnings("rawtypes")
    private int stereoElementCount(IAtomContainer aContainer) {
        int tmpCount = 0;
        for (IStereoElement tmpElement : aContainer.stereoElements()) {
            tmpCount++;
        }
        return tmpCount;
    }
    //
    /**
     * Counts the stereo elements of the given configuration class of a container.
     *
     * @param aContainer container
     * @param aConfigClass configuration class, e.g. {@link IStereoElement#AT}
     * @return number of stereo elements of the class
     */
    @SuppressWarnings("rawtypes")
    private int stereoElementCount(IAtomContainer aContainer, int aConfigClass) {
        int tmpCount = 0;
        for (IStereoElement tmpElement : aContainer.stereoElements()) {
            if (tmpElement.getConfigClass() == aConfigClass) {
                tmpCount++;
            }
        }
        return tmpCount;
    }
    //
    /**
     * Returns the atoms of a container as list.
     *
     * @param aContainer container
     * @return list of atoms
     */
    private List<IAtom> atoms(IAtomContainer aContainer) {
        List<IAtom> tmpAtoms = new ArrayList<>(aContainer.getAtomCount());
        for (IAtom tmpAtom : aContainer.atoms()) {
            tmpAtoms.add(tmpAtom);
        }
        return tmpAtoms;
    }
    //
    /**
     * Creates settings with the given size relation, attachment mode and core setting, the other settings are default.
     *
     * @param aRelation size relation
     * @param aMode attachment mode
     * @param isBuildCores true if cores are built
     * @return settings
     */
    private ErtlSubstituentExtractor.Settings settings(ErtlSubstituentExtractor.SizeRelation aRelation,
                                                       ErtlSubstituentExtractor.AttachmentMode aMode,
                                                       boolean isBuildCores) {
        return new ErtlSubstituentExtractor.Settings(1, 12, aRelation, true, false, aMode, true, isBuildCores);
    }
    //
    /**
     * Creates an extractor with the given size relation, the other settings are default.
     *
     * @param aRelation size relation
     * @return extractor
     */
    private ErtlSubstituentExtractor extractor(ErtlSubstituentExtractor.SizeRelation aRelation) {
        return new ErtlSubstituentExtractor(this.settings(aRelation, ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM,
                false));
    }
    //
    /**
     * Returns extractors with varied settings.
     *
     * @return list of extractors
     */
    private List<ErtlSubstituentExtractor> variedExtractors() {
        return List.of(
                new ErtlSubstituentExtractor(),
                new ErtlSubstituentExtractor(this.settings(ErtlSubstituentExtractor.SizeRelation.NONE,
                        ErtlSubstituentExtractor.AttachmentMode.HYDROGEN, true)),
                new ErtlSubstituentExtractor(new ErtlSubstituentExtractor.Settings(1, 20,
                        ErtlSubstituentExtractor.SizeRelation.SMALLER_THAN_CORE, true, true,
                        ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM, true, true)),
                new ErtlSubstituentExtractor(new ErtlSubstituentExtractor.Settings(1, 30,
                        ErtlSubstituentExtractor.SizeRelation.NONE, true, true,
                        ErtlSubstituentExtractor.AttachmentMode.HYDROGEN, true, true)));
    }
    //</editor-fold>
}
