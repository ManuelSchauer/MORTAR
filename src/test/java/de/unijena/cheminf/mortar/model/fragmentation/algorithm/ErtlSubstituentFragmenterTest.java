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

import de.unijena.cheminf.mortar.model.data.FragmentDataModel;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.fragmentation.FragmentationService;
import de.unijena.cheminf.mortar.model.fragmentation.FragmentationTask;
import de.unijena.cheminf.mortar.model.fragmentation.FragmentationTaskResult;
import de.unijena.cheminf.mortar.model.util.ChemUtil;
import de.unijena.cheminf.mortar.model.util.IDisplayEnum;
import de.unijena.cheminf.mortar.model.util.SimpleIDisplayEnumConstantProperty;
import de.unijena.cheminf.mortar.preference.PreferenceContainer;
import de.unijena.cheminf.mortar.preference.PreferenceUtil;
import de.unijena.cheminf.mortar.preference.SingleTermPreference;

import javafx.beans.property.Property;
import javafx.beans.property.SimpleBooleanProperty;
import javafx.beans.property.SimpleIntegerProperty;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.openscience.cdk.depict.DepictionGenerator;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IPseudoAtom;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;
import org.openscience.cdk.tools.manipulator.AtomContainerManipulator;

import java.awt.Color;
import java.awt.image.BufferedImage;
import java.io.File;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import java.util.TreeSet;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.Collectors;
import java.util.stream.IntStream;

/**
 * Tests the {@link ErtlSubstituentFragmenter}. Fragments are compared as sorted multisets of unique SMILES codes created
 * with {@link ChemUtil#createUniqueSmiles(IAtomContainer, boolean)} (stereochemistry encoded), as MORTAR does; the
 * expected SMILES codes are parsed and canonicalised in the same way (explicit hydrogen atoms in expected SMILES codes
 * are suppressed first).
 *
 * <p>The default of the size relation setting may change, so every test of default behaviour also pins the same case
 * under each explicitly set size relation.</p>
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ErtlSubstituentFragmenterTest {
    //<editor-fold desc="Private static final constants">
    /**
     * Varied test molecules (stereo, charged, fused, bridged and cage structures, macrocycles, salts, explicit hydrogen
     * atoms, isotopes, pseudo atoms, radicals are added separately) for the robustness and thread safety tests.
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
            "Clc1ccc(cc1)C(c1ccc(Cl)cc1)C(Cl)(Cl)Cl",
            "CC(C)=CCC/C(C)=C/COc1ccc2ccc(=O)oc2c1",
            "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
            "C[C@]12CC[C@H]3[C@@H](CCc4cc(O)ccc34)[C@@H]1CC[C@@H]2O",
            "O=C([O-])c1ccccc1.[K+]",
            "CC[n+]1ccccc1",
            "Cc1ccc(S(=O)(=O)N)cc1",
            "c1ccc2c(c1)[nH]c1ccccc12",
            "CC(=O)N[C@@H](Cc1ccc(O)cc1)C(=O)O",
            "FC(F)(F)c1cc(cc(c1)C(F)(F)F)C#N",
            "CC1=C(C)C(=O)C(C)=C(C)C1=O",
            "C1CC2CCC1C2c1ccccc1",
            "O=C1OC(=O)c2ccccc12",
            "Cc1cc2ccccc2o1"
    );
    //</editor-fold>
    //
    //<editor-fold desc="Constructor">
    /**
     * Constructor that sets the default locale to British English, which is important for the correct functioning of the
     * fragmenter because the settings tooltips are imported from the message.properties file.
     */
    public ErtlSubstituentFragmenterTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //</editor-fold>
    //
    //<editor-fold desc="Basic substituents">
    /**
     * Tests toluene (only methyl), mesitylene (three methyl fragments, one with deduplication) and 4-fluoroanisole, and
     * the fragment category property.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void basicSubstituentsTest() throws Exception {
        for (ErtlSubstituentFragmenter tmpFragmenter : this.fragmentersForAllSizeRelations()) {
            this.assertFragments(tmpFragmenter, "Cc1ccccc1", "*C");
            this.assertFragments(tmpFragmenter, "Cc1cc(C)cc(C)c1", "*C", "*C", "*C");
            this.assertFragments(tmpFragmenter, "COc1ccc(F)cc1", "*OC", "*F");
            tmpFragmenter.setDeduplicateSetting(true);
            this.assertFragments(tmpFragmenter, "Cc1cc(C)cc(C)c1", "*C");
            this.assertFragments(tmpFragmenter, "COc1ccc(F)cc1", "*OC", "*F");
        }
        ErtlSubstituentFragmenter tmpFragmenter = new ErtlSubstituentFragmenter();
        Assertions.assertFalse(tmpFragmenter.getDeduplicateSetting());
        this.assertFragments(tmpFragmenter, "Cc1cc(C)cc(C)c1", "*C", "*C", "*C");
        for (IAtomContainer tmpFragment : tmpFragmenter.fragmentMolecule(this.parse("COc1ccc(F)cc1"))) {
            Assertions.assertEquals(ErtlSubstituentFragmenter.FRAGMENT_CATEGORY_SUBSTITUENT_VALUE,
                    tmpFragment.getProperty(IMoleculeFragmenter.FRAGMENT_CATEGORY_PROPERTY_KEY));
        }
        //the input molecule is not changed
        IAtomContainer tmpMolecule = this.parse("COc1ccc(F)cc1");
        String tmpBefore = this.smiles(tmpMolecule);
        int tmpAtomCount = tmpMolecule.getAtomCount();
        tmpFragmenter.fragmentMolecule(tmpMolecule);
        Assertions.assertEquals(tmpBefore, this.smiles(tmpMolecule));
        Assertions.assertEquals(tmpAtomCount, tmpMolecule.getAtomCount());
    }
    //</editor-fold>
    //
    //<editor-fold desc="Size relation, size limits, ring-ring bonds">
    /**
     * Tests biphenyl, 4-fluorobiphenyl and 2-phenylpyridine under each size relation, with and without cutting
     * ring-ring bonds, and that the default gives the same as the explicitly set default option.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void sizeRelationTest() throws Exception {
        //the current default, decided by the user; must equal the default of the extractor
        Assertions.assertEquals(ErtlSubstituentFragmenter.SizeRelationOption.NO_RESTRICTION,
                ErtlSubstituentFragmenter.SIZE_RELATION_SETTING_DEFAULT);
        Assertions.assertEquals(ErtlSubstituentExtractor.Settings.SIZE_RELATION_DEFAULT,
                new ErtlSubstituentFragmenter().getSizeRelationSetting().getSizeRelation());
        String tmpBiphenyl = "c1ccc(cc1)-c1ccccc1";
        String tmpFluorobiphenyl = "Fc1ccc(cc1)-c2ccccc2";
        String tmpPhenylpyridine = "c1ccc(cc1)-c1ccccn1";
        ErtlSubstituentFragmenter tmpNone = this.fragmenter(ErtlSubstituentFragmenter.SizeRelationOption.NO_RESTRICTION);
        ErtlSubstituentFragmenter tmpSmallerOrEqual = this.fragmenter(
                ErtlSubstituentFragmenter.SizeRelationOption.SMALLER_OR_EQUAL_TO_CORE);
        ErtlSubstituentFragmenter tmpSmaller = this.fragmenter(ErtlSubstituentFragmenter.SizeRelationOption.SMALLER_THAN_CORE);
        this.assertFragments(tmpNone, tmpBiphenyl, "*c1ccccc1", "*c1ccccc1");
        this.assertFragments(tmpSmallerOrEqual, tmpBiphenyl, "*c1ccccc1", "*c1ccccc1");
        this.assertFragments(tmpSmaller, tmpBiphenyl);
        this.assertFragments(tmpNone, tmpFluorobiphenyl, "*F", "*c1ccccc1", "*c1ccc(F)cc1");
        this.assertFragments(tmpSmallerOrEqual, tmpFluorobiphenyl, "*F", "*c1ccccc1");
        this.assertFragments(tmpSmaller, tmpFluorobiphenyl, "*F", "*c1ccccc1");
        this.assertFragments(tmpNone, tmpPhenylpyridine, "*c1ccccc1", "*c1ccccn1");
        this.assertFragments(tmpSmallerOrEqual, tmpPhenylpyridine, "*c1ccccc1", "*c1ccccn1");
        this.assertFragments(tmpSmaller, tmpPhenylpyridine);
        //ring-chain bonds: tert-butylcyclopropane and diphenylmethane
        this.assertFragments(tmpNone, "CC(C)(C)C1CC1", "*C(C)(C)C");
        this.assertFragments(tmpSmallerOrEqual, "CC(C)(C)C1CC1");
        this.assertFragments(tmpNone, "c1ccc(cc1)Cc1ccccc1", "*Cc1ccccc1", "*Cc1ccccc1");
        this.assertFragments(tmpSmallerOrEqual, "c1ccc(cc1)Cc1ccccc1");
        //ring-ring bonds switched off
        for (ErtlSubstituentFragmenter tmpFragmenter : this.fragmentersForAllSizeRelations()) {
            tmpFragmenter.setCutRingRingBondsSetting(false);
            this.assertFragments(tmpFragmenter, tmpBiphenyl);
            this.assertFragments(tmpFragmenter, tmpPhenylpyridine);
            this.assertFragments(tmpFragmenter, tmpFluorobiphenyl, "*F");
        }
        //default behaviour equals the explicitly set default option
        ErtlSubstituentFragmenter tmpDefault = new ErtlSubstituentFragmenter();
        ErtlSubstituentFragmenter tmpExplicitDefault = this.fragmenter(ErtlSubstituentFragmenter.SIZE_RELATION_SETTING_DEFAULT);
        for (String tmpSmiles : ErtlSubstituentFragmenterTest.VARIED_SMILES) {
            Assertions.assertEquals(this.sortedFragmentSmiles(tmpExplicitDefault, tmpSmiles),
                    this.sortedFragmentSmiles(tmpDefault, tmpSmiles), tmpSmiles);
        }
    }
    //
    /**
     * Tests the maximum substituent heavy atom count with dodecylbenzene (12) and tridecylbenzene (13) under each
     * size relation, and the minimum.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void sizeLimitTest() throws Exception {
        String tmpDodecyl = "CCCCCCCCCCCCc1ccccc1";
        String tmpTridecyl = "CCCCCCCCCCCCCc1ccccc1";
        Assertions.assertEquals(12, new ErtlSubstituentFragmenter().getMaximumSubstituentHeavyAtomCountSetting());
        Assertions.assertEquals(1, new ErtlSubstituentFragmenter().getMinimumSubstituentHeavyAtomCountSetting());
        this.assertFragments(this.fragmenter(ErtlSubstituentFragmenter.SizeRelationOption.NO_RESTRICTION), tmpDodecyl,
                "*CCCCCCCCCCCC");
        this.assertFragments(this.fragmenter(ErtlSubstituentFragmenter.SizeRelationOption.SMALLER_OR_EQUAL_TO_CORE),
                tmpDodecyl);
        this.assertFragments(this.fragmenter(ErtlSubstituentFragmenter.SizeRelationOption.SMALLER_THAN_CORE), tmpDodecyl);
        for (ErtlSubstituentFragmenter tmpFragmenter : this.fragmentersForAllSizeRelations()) {
            this.assertFragments(tmpFragmenter, tmpTridecyl);
        }
        ErtlSubstituentFragmenter tmpLarger = this.fragmenter(ErtlSubstituentFragmenter.SizeRelationOption.NO_RESTRICTION);
        tmpLarger.setMaximumSubstituentHeavyAtomCountSetting(13);
        this.assertFragments(tmpLarger, tmpTridecyl, "*CCCCCCCCCCCCC");
        ErtlSubstituentFragmenter tmpMinTwo = this.fragmenter(ErtlSubstituentFragmenter.SizeRelationOption.NO_RESTRICTION);
        tmpMinTwo.setMinimumSubstituentHeavyAtomCountSetting(2);
        this.assertFragments(tmpMinTwo, "Cc1ccccc1");
        this.assertFragments(tmpMinTwo, "CCc1ccc(C)cc1", "*CC");
        ErtlSubstituentFragmenter tmpMaxOne = this.fragmenter(ErtlSubstituentFragmenter.SizeRelationOption.NO_RESTRICTION);
        tmpMaxOne.setMaximumSubstituentHeavyAtomCountSetting(1);
        this.assertFragments(tmpMaxOne, "CCc1ccc(C)cc1", "*C");
    }
    //</editor-fold>
    //
    //<editor-fold desc="Saturation, cores, exocyclic double bonds">
    /**
     * Tests N-methylpyrrole in both saturation modes with core fragments: the core directly follows its substituent,
     * the categories are set, and the hydrogen-saturated core is [nH] pyrrole that re-parses as MORTAR parses SMILES.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void saturationAndCoreTest() throws Exception {
        for (ErtlSubstituentFragmenter tmpFragmenter : this.fragmentersForAllSizeRelations()) {
            this.assertFragments(tmpFragmenter, "Cn1cccc1", "*C");
            tmpFragmenter.setIncludeCoresSetting(true);
            List<IAtomContainer> tmpFragments = tmpFragmenter.fragmentMolecule(this.parse("Cn1cccc1"));
            Assertions.assertEquals(2, tmpFragments.size());
            Assertions.assertEquals(this.canonical("*C"), this.smiles(tmpFragments.get(0)));
            Assertions.assertEquals(this.canonical("*n1cccc1"), this.smiles(tmpFragments.get(1)));
            Assertions.assertEquals(ErtlSubstituentFragmenter.FRAGMENT_CATEGORY_SUBSTITUENT_VALUE,
                    tmpFragments.get(0).getProperty(IMoleculeFragmenter.FRAGMENT_CATEGORY_PROPERTY_KEY));
            Assertions.assertEquals(ErtlSubstituentFragmenter.FRAGMENT_CATEGORY_CORE_VALUE,
                    tmpFragments.get(1).getProperty(IMoleculeFragmenter.FRAGMENT_CATEGORY_PROPERTY_KEY));
            tmpFragmenter.setSaturationSetting(ErtlSubstituentFragmenter.SaturationOption.HYDROGEN_SATURATION);
            tmpFragments = tmpFragmenter.fragmentMolecule(this.parse("Cn1cccc1"));
            Assertions.assertEquals(2, tmpFragments.size());
            Assertions.assertEquals(this.canonical("C"), this.smiles(tmpFragments.get(0)));
            String tmpCore = this.smiles(tmpFragments.get(1));
            Assertions.assertEquals(this.canonical("c1cc[nH]c1"), tmpCore);
            for (IAtom tmpAtom : tmpFragments.get(1).atoms()) {
                Assertions.assertFalse(tmpAtom instanceof IPseudoAtom);
            }
            //the core re-parses with kekulization, as MORTAR parses SMILES codes
            IAtomContainer tmpReparsed = ChemUtil.parseSmilesToAtomContainer(tmpCore);
            Assertions.assertEquals(tmpCore, this.smiles(tmpReparsed));
        }
        //order of substituents and cores follows the cut bonds, deduplication works per category
        ErtlSubstituentFragmenter tmpCores = new ErtlSubstituentFragmenter();
        tmpCores.setIncludeCoresSetting(true);
        List<IAtomContainer> tmpFragments = tmpCores.fragmentMolecule(this.parse("Cc1cc(C)cc(C)c1"));
        Assertions.assertEquals(6, tmpFragments.size());
        for (int i = 0; i < tmpFragments.size(); i++) {
            Assertions.assertEquals(i % 2 == 0 ? ErtlSubstituentFragmenter.FRAGMENT_CATEGORY_SUBSTITUENT_VALUE
                    : ErtlSubstituentFragmenter.FRAGMENT_CATEGORY_CORE_VALUE,
                    tmpFragments.get(i).getProperty(IMoleculeFragmenter.FRAGMENT_CATEGORY_PROPERTY_KEY));
        }
        tmpCores.setDeduplicateSetting(true);
        tmpFragments = tmpCores.fragmentMolecule(this.parse("Cc1cc(C)cc(C)c1"));
        Assertions.assertEquals(2, tmpFragments.size());
        Assertions.assertEquals(this.canonical("*C"), this.smiles(tmpFragments.get(0)));
        Assertions.assertEquals(this.canonical("*c1cc(C)cc(C)c1"), this.smiles(tmpFragments.get(1)));
    }
    //
    /**
     * Tests molecules without accepted cuts (empty list, no exception) and the cutting of exocyclic double bonds.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void noCutAndExocyclicDoubleBondTest() throws Exception {
        for (ErtlSubstituentFragmenter tmpFragmenter : this.fragmentersForAllSizeRelations()) {
            for (String tmpSmiles : new String[] {"CCCCCCCC(=O)O", "O=c1cccc[nH]1", "C1CCC2(CC1)CCCCC2",
                    "c1ccc2ccccc2c1", "O=C1CCCCC1", "C1CC1", "[Na+].[Cl-]"}) {
                IAtomContainer tmpMolecule = this.parse(tmpSmiles);
                Assertions.assertFalse(tmpFragmenter.shouldBeFiltered(tmpMolecule), tmpSmiles);
                Assertions.assertTrue(tmpFragmenter.fragmentMolecule(tmpMolecule).isEmpty(), tmpSmiles);
            }
            tmpFragmenter.setCutExocyclicDoubleBondsSetting(true);
            this.assertFragments(tmpFragmenter, "O=C1CCCCC1", "*=O");
            this.assertFragments(tmpFragmenter, "CCCCCCCC(=O)O");
            this.assertFragments(tmpFragmenter, "c1ccc2ccccc2c1");
        }
        ErtlSubstituentFragmenter tmpFragmenter = new ErtlSubstituentFragmenter();
        tmpFragmenter.setCutExocyclicDoubleBondsSetting(true);
        tmpFragmenter.setIncludeCoresSetting(true);
        this.assertFragments(tmpFragmenter, "O=C1CCCCC1", "*=O", "*=C1CCCCC1");
        //the pyridone ring stays aromatic with the attachment point at the exocyclic double bond (Daylight model)
        this.assertFragments(tmpFragmenter, "O=c1cccc[nH]1", "*=O", "*=c1cccc[nH]1");
        tmpFragmenter.setSaturationSetting(ErtlSubstituentFragmenter.SaturationOption.HYDROGEN_SATURATION);
        this.assertFragments(tmpFragmenter, "O=C1CCCCC1", "O", "C1CCCCC1");
        //the pyridone ring that lost its exocyclic double bond is not aromatic any more and re-parses
        this.assertFragments(tmpFragmenter, "O=c1cccc[nH]1", "O", "C1C=CC=CN1");
        for (IAtomContainer tmpFragment : tmpFragmenter.fragmentMolecule(this.parse("O=c1cccc[nH]1"))) {
            String tmpSmiles = this.smiles(tmpFragment);
            Assertions.assertEquals(tmpSmiles, this.smiles(ChemUtil.parseSmilesToAtomContainer(tmpSmiles)));
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="Stereochemistry">
    /**
     * Tests that the enantiomers of 1-phenylethanol give different, correct fragment SMILES codes that survive a round
     * trip, and that no stereochemistry is encoded if it is not preserved.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void stereochemistryTest() throws Exception {
        for (ErtlSubstituentFragmenter tmpFragmenter : this.fragmentersForAllSizeRelations()) {
            String tmpR = this.singleFragment(tmpFragmenter, "C[C@@H](O)c1ccccc1");
            String tmpS = this.singleFragment(tmpFragmenter, "C[C@H](O)c1ccccc1");
            Assertions.assertEquals(this.canonical("C[C@@H](O)*"), tmpR);
            Assertions.assertEquals(this.canonical("C[C@H](O)*"), tmpS);
            Assertions.assertNotEquals(tmpR, tmpS);
            Assertions.assertTrue(tmpR.contains("@") && tmpS.contains("@"));
            //round trip as MORTAR does it
            Assertions.assertEquals(tmpR, this.smiles(ChemUtil.parseSmilesToAtomContainer(tmpR)));
            Assertions.assertEquals(tmpS, this.smiles(ChemUtil.parseSmilesToAtomContainer(tmpS)));
            tmpFragmenter.setPreserveStereochemistrySetting(false);
            String tmpNoStereoR = this.singleFragment(tmpFragmenter, "C[C@@H](O)c1ccccc1");
            String tmpNoStereoS = this.singleFragment(tmpFragmenter, "C[C@H](O)c1ccccc1");
            Assertions.assertEquals(this.canonical("CC(O)*"), tmpNoStereoR);
            Assertions.assertEquals(tmpNoStereoR, tmpNoStereoS);
            Assertions.assertFalse(tmpNoStereoR.contains("@"));
            //E/Z
            tmpFragmenter.setPreserveStereochemistrySetting(true);
            Assertions.assertEquals(this.canonical("C/C=C/*"), this.singleFragment(tmpFragmenter, "C/C=C/c1ccccc1"));
            Assertions.assertEquals(this.canonical("C/C=C\\*"), this.singleFragment(tmpFragmenter, "C/C=C\\c1ccccc1"));
        }
        //deduplication is stereo-aware: two 1-hydroxyethyl groups are merged only if they have the same configuration
        ErtlSubstituentFragmenter tmpDeduplicating = new ErtlSubstituentFragmenter();
        tmpDeduplicating.setDeduplicateSetting(true);
        String tmpFirst = this.canonical("C[C@@H](O)*");
        int tmpTotal = 0;
        for (String tmpSecond : new String[] {"[C@H](C)O", "[C@@H](C)O"}) {
            String tmpSmiles = "C[C@@H](O)c1ccc(cc1)" + tmpSecond;
            List<String> tmpExpected = new ArrayList<>(new TreeSet<>(List.of(tmpFirst, this.canonical("*" + tmpSecond))));
            List<String> tmpActual = this.sortedFragmentSmiles(tmpDeduplicating, tmpSmiles);
            Assertions.assertEquals(tmpExpected, tmpActual, tmpSmiles);
            Assertions.assertEquals(2, this.sortedFragmentSmiles(new ErtlSubstituentFragmenter(), tmpSmiles).size());
            tmpTotal += tmpActual.size();
        }
        //one of the two molecules has two equal, the other two different substituents
        Assertions.assertEquals(3, tmpTotal);
    }
    //</editor-fold>
    //
    //<editor-fold desc="Special input">
    /**
     * Tests a salt (counter ions are never part of a fragment) and that charges are kept.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void saltAndChargeTest() throws Exception {
        for (ErtlSubstituentFragmenter tmpFragmenter : this.fragmentersForAllSizeRelations()) {
            this.assertFragments(tmpFragmenter, "Cc1ccccc1.[Na+].[Cl-]", "*C");
            List<IAtomContainer> tmpFragments = tmpFragmenter.fragmentMolecule(this.parse("[O-][N+](=O)c1ccccc1"));
            Assertions.assertEquals(1, tmpFragments.size());
            String tmpNitro = this.smiles(tmpFragments.get(0));
            Assertions.assertEquals(this.canonical("*[N+](=O)[O-]"), tmpNitro);
            Assertions.assertTrue(tmpNitro.contains("[N+]") && tmpNitro.contains("[O-]"));
        }
    }
    //
    /**
     * Tests that differently parsed input (as MORTAR parses SMILES codes with and without kekulization, Kekulé input
     * without aromaticity flags, both Kekulé structures) gives identical fragment SMILES codes.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void inputRepresentationTest() throws Exception {
        SmilesParser tmpPlainParser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        for (ErtlSubstituentFragmenter tmpFragmenter : this.fragmentersForAllSizeRelations()) {
            tmpFragmenter.setIncludeCoresSetting(true);
            String[][] tmpVariants = {
                    {"Cc1ccccc1", "CC1=CC=CC=C1", "CC=1C=CC=CC1"},
                    {"C1CCC(CC1)Cc1ccccc1", "C1CCC(CC1)CC1=CC=CC=C1", "C1CCC(CC1)CC=1C=CC=CC1"},
                    {"Cn1cccc1", "CN1C=CC=C1"},
                    {"c1ccc(cc1)-c1ccccn1", "C1=CC=C(C=C1)C1=CC=CC=N1", "C=1C=CC(=CC1)C=1C=CC=CN1"}
            };
            for (String[] tmpVariantGroup : tmpVariants) {
                List<String> tmpReference = null;
                for (String tmpSmiles : tmpVariantGroup) {
                    List<IAtomContainer> tmpInputs = List.of(
                            ChemUtil.parseSmilesToAtomContainer(tmpSmiles),
                            ChemUtil.parseSmilesToAtomContainer(tmpSmiles, false, false),
                            ChemUtil.parseSmilesToAtomContainer(tmpSmiles, true, false),
                            ChemUtil.parseSmilesToAtomContainer(tmpSmiles, false, true),
                            tmpPlainParser.parseSmiles(tmpSmiles));
                    for (IAtomContainer tmpInput : tmpInputs) {
                        Assertions.assertTrue(tmpFragmenter.canBeFragmented(tmpInput), tmpSmiles);
                        List<String> tmpResult = this.orderedFragmentSmiles(tmpFragmenter.fragmentMolecule(tmpInput));
                        Collections.sort(tmpResult);
                        if (tmpReference == null) {
                            tmpReference = tmpResult;
                        }
                        Assertions.assertEquals(tmpReference, tmpResult, tmpSmiles);
                    }
                }
            }
        }
        //benzyl and cyclohexylmethyl from benzylcyclohexane, the phenyl-containing substituent is aromatic
        List<String> tmpExpected = this.canonicalSorted("*Cc1ccccc1", "*CC1CCCCC1");
        for (String tmpSmiles : new String[] {"C1CCC(CC1)CC1=CC=CC=C1", "C1CCC(CC1)CC=1C=CC=CC1"}) {
            ErtlSubstituentFragmenter tmpNone = this.fragmenter(ErtlSubstituentFragmenter.SizeRelationOption.NO_RESTRICTION);
            Assertions.assertEquals(tmpExpected, this.sortedFragmentSmiles(tmpNone, tmpSmiles), tmpSmiles);
            Assertions.assertEquals(tmpExpected, this.sortedFragmentSmiles(tmpNone,
                    tmpPlainParser.parseSmiles(tmpSmiles)), tmpSmiles);
            ErtlSubstituentFragmenter tmpSmallerOrEqual = this.fragmenter(
                    ErtlSubstituentFragmenter.SizeRelationOption.SMALLER_OR_EQUAL_TO_CORE);
            //both substituents (7 heavy atoms) are larger than their cores (6 heavy atoms)
            Assertions.assertTrue(this.sortedFragmentSmiles(tmpSmallerOrEqual, tmpSmiles).isEmpty(), tmpSmiles);
            ErtlSubstituentFragmenter tmpSmaller = this.fragmenter(
                    ErtlSubstituentFragmenter.SizeRelationOption.SMALLER_THAN_CORE);
            Assertions.assertTrue(this.sortedFragmentSmiles(tmpSmaller, tmpSmiles).isEmpty(), tmpSmiles);
        }
    }
    //
    /**
     * Tests filtering and parameter checks.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void filterTest() throws Exception {
        ErtlSubstituentFragmenter tmpFragmenter = new ErtlSubstituentFragmenter();
        Assertions.assertTrue(tmpFragmenter.shouldBeFiltered(null));
        Assertions.assertTrue(tmpFragmenter.shouldBeFiltered(SilentChemObjectBuilder.getInstance().newAtomContainer()));
        Assertions.assertThrows(NullPointerException.class, () -> tmpFragmenter.fragmentMolecule(null));
        Assertions.assertThrows(NullPointerException.class, () -> tmpFragmenter.canBeFragmented(null));
        Assertions.assertThrows(NullPointerException.class, () -> tmpFragmenter.shouldBePreprocessed(null));
        IAtomContainer tmpEmpty = SilentChemObjectBuilder.getInstance().newAtomContainer();
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpFragmenter.fragmentMolecule(tmpEmpty));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpFragmenter.applyPreprocessing(tmpEmpty));
        //aromatic remnant that cannot be kekulized, parsed as MORTAR does it
        IAtomContainer tmpRemnant = this.parseAsMortar("Cc1cccc1");
        Assertions.assertTrue(tmpFragmenter.shouldBeFiltered(tmpRemnant));
        Assertions.assertFalse(tmpFragmenter.canBeFragmented(tmpRemnant));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpFragmenter.fragmentMolecule(tmpRemnant));
        //unset bond orders that can be kekulized are not filtered, and the molecule is not changed by the check
        IAtomContainer tmpUnset = ChemUtil.parseSmilesToAtomContainer("Cc1ccccc1", false, false);
        Assertions.assertFalse(tmpFragmenter.shouldBeFiltered(tmpUnset));
        Assertions.assertFalse(tmpFragmenter.shouldBePreprocessed(tmpUnset));
        Assertions.assertNotSame(tmpUnset, tmpFragmenter.applyPreprocessing(tmpUnset));
        this.assertFragments(tmpFragmenter, tmpUnset, "*C");
        //a non-aromatic bond of unset order cannot be kekulized and is filtered
        IAtomContainer tmpBroken = this.parse("C1CC1C");
        tmpBroken.getBond(0).setOrder(null);
        Assertions.assertTrue(tmpFragmenter.shouldBeFiltered(tmpBroken));
        //missing implicit hydrogen counts are determined
        IAtomContainer tmpNoHydrogenCounts = this.parse("Cc1ccccc1");
        for (IAtom tmpAtom : tmpNoHydrogenCounts.atoms()) {
            tmpAtom.setImplicitHydrogenCount(null);
        }
        this.assertFragments(tmpFragmenter, tmpNoHydrogenCounts, "*C");
        //an atom that cannot be typed and has no implicit hydrogen count does not cause an exception
        IAtomContainer tmpUntypeable = this.parse("C1CC1[Xe+7]");
        for (IAtom tmpAtom : tmpUntypeable.atoms()) {
            tmpAtom.setImplicitHydrogenCount(null);
            tmpAtom.setAtomTypeName(null);
        }
        Assertions.assertDoesNotThrow(() -> tmpFragmenter.fragmentMolecule(tmpUntypeable));
    }
    //
    /**
     * Tests pipeline input: fragments of the Ertl functional groups fragmenter and of this fragmenter itself (with
     * attachment pseudo atoms, and aromatic remnants with unset bond orders), parsed as MORTAR parses fragment SMILES
     * codes, are either filtered or fragmented without exception; input pseudo atoms are never cut off.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void pipelineInputTest() throws Exception {
        List<String> tmpFragmentSmiles = new ArrayList<>();
        ErtlFunctionalGroupsFinderFragmenter tmpErtlFGF = new ErtlFunctionalGroupsFinderFragmenter();
        tmpErtlFGF.setReturnedFragmentsSetting(ErtlFunctionalGroupsFinderFragmenter.EFGFFragmenterReturnedFragmentsOption.ALL_FRAGMENTS);
        ErtlSubstituentFragmenter tmpOwn = new ErtlSubstituentFragmenter();
        tmpOwn.setIncludeCoresSetting(true);
        tmpOwn.setMaximumSubstituentHeavyAtomCountSetting(30);
        for (String tmpSmiles : ErtlSubstituentFragmenterTest.VARIED_SMILES) {
            IAtomContainer tmpMolecule = this.parse(tmpSmiles);
            if (!tmpErtlFGF.shouldBeFiltered(tmpMolecule)) {
                IAtomContainer tmpInput = tmpErtlFGF.shouldBePreprocessed(tmpMolecule)
                        ? tmpErtlFGF.applyPreprocessing(tmpMolecule) : tmpMolecule;
                for (IAtomContainer tmpFragment : tmpErtlFGF.fragmentMolecule(tmpInput)) {
                    String tmpFragmentSmilesCode = ChemUtil.createUniqueSmiles(tmpFragment, true);
                    if (tmpFragmentSmilesCode != null) {
                        tmpFragmentSmiles.add(tmpFragmentSmilesCode);
                    }
                }
            }
            for (IAtomContainer tmpFragment : tmpOwn.fragmentMolecule(this.parse(tmpSmiles))) {
                tmpFragmentSmiles.add(this.smiles(tmpFragment));
            }
        }
        //aromatic remnants with unset bond orders, as produced by other fragmenters
        tmpFragmentSmiles.addAll(List.of("*c(c*)C", "*c1ccc(*)cc1", "*c1cc*cc1C", "c1cc*c(C)c1", "*n1cccc1",
                "*C(=O)c1ccc*c1", "[CH]1CC1C"));
        Assertions.assertTrue(tmpFragmentSmiles.size() > 50);
        int tmpFiltered = 0;
        int tmpFragmented = 0;
        for (ErtlSubstituentFragmenter tmpFragmenter : this.variedFragmenters()) {
            for (String tmpSmiles : tmpFragmentSmiles) {
                IAtomContainer tmpInput = this.parseAsMortar(tmpSmiles);
                int tmpInputPseudoAtoms = this.countPseudoAtoms(tmpInput);
                if (tmpFragmenter.shouldBeFiltered(tmpInput)) {
                    tmpFiltered++;
                    continue;
                }
                List<IAtomContainer> tmpFragments = Assertions.assertDoesNotThrow(
                        () -> tmpFragmenter.fragmentMolecule(tmpInput), tmpSmiles);
                tmpFragmented++;
                for (IAtomContainer tmpFragment : tmpFragments) {
                    Assertions.assertNotNull(ChemUtil.createUniqueSmiles(tmpFragment, true), tmpSmiles);
                    //an input pseudo atom is never a substituent on its own
                    Assertions.assertTrue(ErtlSubstituentExtractor.countHeavyAtoms(this.atoms(tmpFragment)) > 0,
                            tmpSmiles);
                }
                if (tmpFragmenter.getSaturationSetting() == ErtlSubstituentFragmenter.SaturationOption.HYDROGEN_SATURATION
                        && tmpFragmenter.getIncludeCoresSetting()) {
                    for (int i = 0; i + 1 < tmpFragments.size(); i += 2) {
                        //substituent and core together keep all input pseudo atoms
                        Assertions.assertEquals(tmpInputPseudoAtoms, this.countPseudoAtoms(tmpFragments.get(i))
                                + this.countPseudoAtoms(tmpFragments.get(i + 1)), tmpSmiles);
                    }
                }
            }
        }
        Assertions.assertTrue(tmpFiltered > 0);
        Assertions.assertTrue(tmpFragmented > 0);
        //input pseudo atoms are not cut off
        ErtlSubstituentFragmenter tmpFragmenter = new ErtlSubstituentFragmenter();
        this.assertFragments(tmpFragmenter, this.parseAsMortar("*c1ccc(C)cc1"), "*C");
        this.assertFragments(tmpFragmenter, this.parseAsMortar("*C1CC1"));
        this.assertFragments(tmpFragmenter, this.parseAsMortar("*CC1CCCCC1"), "*C*");
        tmpFragmenter.setIncludeCoresSetting(true);
        this.assertFragments(tmpFragmenter, this.parseAsMortar("*c1ccc(C)cc1"), "*C", "*c1ccc(*)cc1");
        //own fragments do not yield further fragments with the same settings if they are pure substituents
        ErtlSubstituentFragmenter tmpDefault = new ErtlSubstituentFragmenter();
        this.assertFragments(tmpDefault, this.parseAsMortar("*c1ccccc1"));
        this.assertFragments(tmpDefault, this.parseAsMortar("*c1ccc(F)cc1"), "*F");
    }
    //
    /**
     * Tests that every fragment of a varied list of molecules, with several settings, yields a unique SMILES code that
     * re-parses as MORTAR parses SMILES codes, and that fragments with attachment pseudo atoms can be depicted (with the
     * CDK depiction generator configured as in MORTAR's DepictionUtil, which itself needs the JavaFX toolkit).
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void variedMoleculesTest() throws Exception {
        List<String> tmpSmilesList = new ArrayList<>(ErtlSubstituentFragmenterTest.VARIED_SMILES);
        Assertions.assertTrue(tmpSmilesList.size() >= 30);
        int tmpFragmentCount = 0;
        int tmpDepictedCount = 0;
        for (ErtlSubstituentFragmenter tmpFragmenter : this.variedFragmenters()) {
            for (String tmpSmiles : tmpSmilesList) {
                IAtomContainer tmpMolecule = this.parse(tmpSmiles);
                Assertions.assertTrue(tmpFragmenter.canBeFragmented(tmpMolecule), tmpSmiles);
                for (IAtomContainer tmpFragment : tmpFragmenter.fragmentMolecule(tmpMolecule)) {
                    tmpFragmentCount++;
                    String tmpFragmentSmiles = ChemUtil.createUniqueSmiles(tmpFragment, true);
                    Assertions.assertNotNull(tmpFragmentSmiles, tmpSmiles);
                    //as in MoleculeDataModel.getAtomContainer(), but the kekulized parsing must succeed
                    IAtomContainer tmpReparsed = Assertions.assertDoesNotThrow(
                            () -> ChemUtil.parseSmilesToAtomContainer(tmpFragmentSmiles), tmpSmiles + " -> " + tmpFragmentSmiles);
                    Assertions.assertEquals(tmpFragmentSmiles, ChemUtil.createUniqueSmiles(tmpReparsed, true),
                            tmpSmiles + " -> " + tmpFragmentSmiles);
                    if (tmpDepictedCount < 200 && this.countPseudoAtoms(tmpReparsed) > 0) {
                        BufferedImage tmpImage = new DepictionGenerator()
                                .withAtomColors()
                                .withAromaticDisplay()
                                .withSize(250, 250)
                                .withBackgroundColor(new Color(1.0f, 1.0f, 1.0f, 0.0f))
                                .depict(tmpReparsed)
                                .toImg();
                        Assertions.assertNotNull(tmpImage);
                        tmpDepictedCount++;
                    }
                }
            }
        }
        Assertions.assertTrue(tmpFragmentCount > 100);
        Assertions.assertTrue(tmpDepictedCount > 0);
    }
    //</editor-fold>
    //
    //<editor-fold desc="Settings">
    /**
     * Tests that copy() transfers every setting (iterating all setting properties, so that a future setting cannot be
     * forgotten), gives the same fragmentation result, and is independent of the original; and that
     * restoreDefaultSettings() resets every setting.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void copyAndRestoreDefaultsTest() throws Exception {
        ErtlSubstituentFragmenter tmpDefault = new ErtlSubstituentFragmenter();
        ErtlSubstituentFragmenter tmpOriginal = new ErtlSubstituentFragmenter();
        this.setAllSettingsToNonDefaultValues(tmpOriginal);
        Map<String, Object> tmpDefaultValues = this.settingValues(tmpDefault);
        Map<String, Object> tmpOriginalValues = this.settingValues(tmpOriginal);
        Assertions.assertEquals(tmpDefault.settingsProperties().size(), tmpDefaultValues.size());
        for (String tmpName : tmpDefaultValues.keySet()) {
            Assertions.assertNotEquals(tmpDefaultValues.get(tmpName), tmpOriginalValues.get(tmpName), tmpName);
        }
        IMoleculeFragmenter tmpCopy = tmpOriginal.copy();
        Assertions.assertInstanceOf(ErtlSubstituentFragmenter.class, tmpCopy);
        Assertions.assertNotSame(tmpOriginal, tmpCopy);
        Assertions.assertEquals(tmpOriginalValues, this.settingValues(tmpCopy));
        for (String tmpSmiles : ErtlSubstituentFragmenterTest.VARIED_SMILES) {
            Assertions.assertEquals(this.orderedFragmentSmiles(tmpOriginal.fragmentMolecule(this.parse(tmpSmiles))),
                    this.orderedFragmentSmiles(tmpCopy.fragmentMolecule(this.parse(tmpSmiles))), tmpSmiles);
        }
        //independence
        tmpOriginal.restoreDefaultSettings();
        Assertions.assertEquals(tmpDefaultValues, this.settingValues(tmpOriginal));
        Assertions.assertEquals(tmpOriginalValues, this.settingValues(tmpCopy));
        tmpCopy.restoreDefaultSettings();
        Assertions.assertEquals(tmpDefaultValues, this.settingValues(tmpCopy));
        //copy and restoration of ranges above the default maximum cannot fail by the order of setting min and max
        ErtlSubstituentFragmenter tmpHighRange = new ErtlSubstituentFragmenter();
        tmpHighRange.setSubstituentHeavyAtomCountRange(15, 20);
        Assertions.assertEquals(15, tmpHighRange.getMinimumSubstituentHeavyAtomCountSetting());
        Assertions.assertEquals(20, tmpHighRange.getMaximumSubstituentHeavyAtomCountSetting());
        ErtlSubstituentFragmenter tmpHighCopy = (ErtlSubstituentFragmenter) tmpHighRange.copy();
        Assertions.assertEquals(15, tmpHighCopy.getMinimumSubstituentHeavyAtomCountSetting());
        Assertions.assertEquals(20, tmpHighCopy.getMaximumSubstituentHeavyAtomCountSetting());
        tmpHighRange.restoreDefaultSettings();
        Assertions.assertEquals(tmpDefaultValues, this.settingValues(tmpHighRange));
        ErtlSubstituentFragmenter tmpSingleValue = new ErtlSubstituentFragmenter();
        tmpSingleValue.setSubstituentHeavyAtomCountRange(13, 13);
        Assertions.assertEquals(13, ((ErtlSubstituentFragmenter) tmpSingleValue.copy())
                .getMinimumSubstituentHeavyAtomCountSetting());
        tmpSingleValue.setSubstituentHeavyAtomCountRange(1, 1);
        tmpSingleValue.restoreDefaultSettings();
        Assertions.assertEquals(tmpDefaultValues, this.settingValues(tmpSingleValue));
        //the defaults come from the extractor
        Assertions.assertEquals(ErtlSubstituentExtractor.Settings.defaults(), this.extractorSettings(tmpDefault));
    }
    //
    /**
     * Tests the rejection of invalid integer settings and the consistency of minimum and maximum.
     */
    @Test
    public void invalidSettingsTest() {
        ErtlSubstituentFragmenter tmpFragmenter = new ErtlSubstituentFragmenter();
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpFragmenter.setMaximumSubstituentHeavyAtomCountSetting(0));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpFragmenter.setMaximumSubstituentHeavyAtomCountSetting(-3));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpFragmenter.setMinimumSubstituentHeavyAtomCountSetting(0));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpFragmenter.setMinimumSubstituentHeavyAtomCountSetting(13));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpFragmenter.setSubstituentHeavyAtomCountRange(0, 5));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpFragmenter.setSubstituentHeavyAtomCountRange(5, 4));
        Assertions.assertEquals(1, tmpFragmenter.getMinimumSubstituentHeavyAtomCountSetting());
        Assertions.assertEquals(12, tmpFragmenter.getMaximumSubstituentHeavyAtomCountSetting());
        tmpFragmenter.setMinimumSubstituentHeavyAtomCountSetting(6);
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpFragmenter.setMaximumSubstituentHeavyAtomCountSetting(5));
        Assertions.assertEquals(12, tmpFragmenter.getMaximumSubstituentHeavyAtomCountSetting());
        tmpFragmenter.setMaximumSubstituentHeavyAtomCountSetting(6);
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpFragmenter.setMinimumSubstituentHeavyAtomCountSetting(7));
        Assertions.assertEquals(6, tmpFragmenter.getMinimumSubstituentHeavyAtomCountSetting());
        Assertions.assertEquals(6, tmpFragmenter.getMaximumSubstituentHeavyAtomCountSetting());
        tmpFragmenter.setSubstituentHeavyAtomCountRange(2, 3);
        Assertions.assertEquals(2, tmpFragmenter.getMinimumSubstituentHeavyAtomCountSetting());
        Assertions.assertEquals(3, tmpFragmenter.getMaximumSubstituentHeavyAtomCountSetting());
        //the properties do not reject a value beyond the other limit but adjust the other limit
        tmpFragmenter.minimumSubstituentHeavyAtomCountSettingProperty().set(8);
        Assertions.assertEquals(8, tmpFragmenter.getMinimumSubstituentHeavyAtomCountSetting());
        Assertions.assertEquals(8, tmpFragmenter.getMaximumSubstituentHeavyAtomCountSetting());
        tmpFragmenter.maximumSubstituentHeavyAtomCountSettingProperty().set(4);
        Assertions.assertEquals(4, tmpFragmenter.getMinimumSubstituentHeavyAtomCountSetting());
        Assertions.assertEquals(4, tmpFragmenter.getMaximumSubstituentHeavyAtomCountSetting());
        Assertions.assertThrows(NullPointerException.class, () -> tmpFragmenter.setSizeRelationSetting(null));
        Assertions.assertThrows(NullPointerException.class, () -> tmpFragmenter.setSaturationSetting(null));
        Assertions.assertThrows(NullPointerException.class,
                () -> ErtlSubstituentFragmenter.SizeRelationOption.fromSizeRelation(null));
        Assertions.assertThrows(NullPointerException.class,
                () -> ErtlSubstituentFragmenter.SaturationOption.fromAttachmentMode(null));
        for (ErtlSubstituentExtractor.SizeRelation tmpRelation : ErtlSubstituentExtractor.SizeRelation.values()) {
            Assertions.assertEquals(tmpRelation,
                    ErtlSubstituentFragmenter.SizeRelationOption.fromSizeRelation(tmpRelation).getSizeRelation());
        }
        for (ErtlSubstituentExtractor.AttachmentMode tmpMode : ErtlSubstituentExtractor.AttachmentMode.values()) {
            Assertions.assertEquals(tmpMode,
                    ErtlSubstituentFragmenter.SaturationOption.fromAttachmentMode(tmpMode).getAttachmentMode());
        }
    }
    //
    /**
     * Tests that all settings can be reset to earlier values one after the other in the order of the settings list,
     * as the fragmentation settings dialog does on cancel, for every combination of an earlier and an edited heavy
     * atom count range (in particular an edited minimum above the earlier maximum).
     */
    @Test
    @SuppressWarnings({"rawtypes", "unchecked"})
    public void resetInSettingsListOrderTest() {
        int[][] tmpRanges = {{1, 12}, {15, 20}, {13, 13}, {1, 1}, {5, 8}, {2, 30}};
        for (int[] tmpEarlierRange : tmpRanges) {
            for (int[] tmpEditedRange : tmpRanges) {
                ErtlSubstituentFragmenter tmpFragmenter = new ErtlSubstituentFragmenter();
                tmpFragmenter.setSubstituentHeavyAtomCountRange(tmpEarlierRange[0], tmpEarlierRange[1]);
                Map<String, Object> tmpEarlierValues = this.settingValues(tmpFragmenter);
                this.setAllSettingsToNonDefaultValues(tmpFragmenter);
                tmpFragmenter.setSubstituentHeavyAtomCountRange(tmpEditedRange[0], tmpEditedRange[1]);
                for (Property tmpProperty : tmpFragmenter.settingsProperties()) {
                    tmpProperty.setValue(tmpEarlierValues.get(tmpProperty.getName()));
                }
                Assertions.assertEquals(tmpEarlierValues, this.settingValues(tmpFragmenter),
                        Arrays.toString(tmpEarlierRange) + " <- " + Arrays.toString(tmpEditedRange));
            }
        }
    }
    //
    /**
     * Tests that the algorithm name, display name, setting names and values pass the persistence rules that
     * FragmentationService checks, that the tooltip and display name maps contain every setting, that persisted
     * settings can be restored onto a new instance, and that the fragmenter is registered in the FragmentationService.
     *
     * @param aTempDir temporary directory for the preference container file path
     * @throws Exception if anything goes wrong
     */
    @Test
    public void persistenceAndRegistrationTest(@TempDir Path aTempDir) throws Exception {
        ErtlSubstituentFragmenter tmpFragmenter = new ErtlSubstituentFragmenter();
        for (String tmpName : new String[] {tmpFragmenter.getFragmentationAlgorithmName(),
                tmpFragmenter.getFragmentationAlgorithmDisplayName()}) {
            Assertions.assertTrue(PreferenceUtil.isValidName(tmpName), tmpName);
            Assertions.assertTrue(SingleTermPreference.isValidContent(tmpName), tmpName);
        }
        Assertions.assertNotEquals(new ErtlFunctionalGroupsFinderFragmenter().getFragmentationAlgorithmDisplayName(),
                tmpFragmenter.getFragmentationAlgorithmDisplayName());
        Assertions.assertNotEquals(ErtlFunctionalGroupsFinderFragmenter.ALGORITHM_NAME, ErtlSubstituentFragmenter.ALGORITHM_NAME);
        Assertions.assertDoesNotThrow(() -> PreferenceUtil.checkPropertiesForPreferenceRestrictions(tmpFragmenter.settingsProperties()));
        Set<String> tmpNames = new HashSet<>();
        for (Property<?> tmpProperty : tmpFragmenter.settingsProperties()) {
            Assertions.assertTrue(tmpNames.add(tmpProperty.getName()));
            Assertions.assertFalse(Objects.requireNonNullElse(
                    tmpFragmenter.getSettingNameToTooltipTextMap().get(tmpProperty.getName()), "").isBlank(), tmpProperty.getName());
            Assertions.assertFalse(Objects.requireNonNullElse(
                    tmpFragmenter.getSettingNameToDisplayNameMap().get(tmpProperty.getName()), "").isBlank(), tmpProperty.getName());
        }
        Assertions.assertEquals(tmpNames, tmpFragmenter.getSettingNameToTooltipTextMap().keySet());
        Assertions.assertEquals(tmpNames, tmpFragmenter.getSettingNameToDisplayNameMap().keySet());
        List<IDisplayEnum> tmpEnumConstants = new ArrayList<>();
        tmpEnumConstants.addAll(List.of(ErtlSubstituentFragmenter.SizeRelationOption.values()));
        tmpEnumConstants.addAll(List.of(ErtlSubstituentFragmenter.SaturationOption.values()));
        for (IDisplayEnum tmpConstant : tmpEnumConstants) {
            Assertions.assertFalse(tmpConstant.getDisplayName().isBlank());
            Assertions.assertFalse(tmpConstant.getTooltipText().isBlank());
        }
        //non-default values pass, too, and can be persisted and restored onto a new instance
        this.setAllSettingsToNonDefaultValues(tmpFragmenter);
        tmpFragmenter.setSubstituentHeavyAtomCountRange(15, 20);
        Assertions.assertDoesNotThrow(() -> PreferenceUtil.checkPropertiesForPreferenceRestrictions(tmpFragmenter.settingsProperties()));
        PreferenceContainer tmpContainer = PreferenceUtil.translateJavaFxPropertiesToPreferences(
                tmpFragmenter.settingsProperties(), aTempDir.toAbsolutePath() + File.separator + "ErtlSubstituentFragmenter.txt");
        ErtlSubstituentFragmenter tmpRestored = new ErtlSubstituentFragmenter();
        PreferenceUtil.updatePropertiesFromPreferences(tmpRestored.settingsProperties(), tmpContainer);
        Assertions.assertEquals(this.settingValues(tmpFragmenter), this.settingValues(tmpRestored));
        //registration
        FragmentationService tmpService = new FragmentationService();
        IMoleculeFragmenter[] tmpFragmenters = tmpService.getFragmenters();
        Assertions.assertEquals(7, tmpFragmenters.length);
        int tmpCount = 0;
        Set<String> tmpAlgorithmNames = new HashSet<>();
        Set<String> tmpDisplayNames = new HashSet<>();
        for (IMoleculeFragmenter tmpRegistered : tmpFragmenters) {
            Assertions.assertTrue(tmpAlgorithmNames.add(tmpRegistered.getFragmentationAlgorithmName()));
            Assertions.assertTrue(tmpDisplayNames.add(tmpRegistered.getFragmentationAlgorithmDisplayName()));
            if (tmpRegistered instanceof ErtlSubstituentFragmenter) {
                tmpCount++;
            }
        }
        Assertions.assertEquals(1, tmpCount);
        Assertions.assertInstanceOf(ErtlSubstituentFragmenter.class,
                tmpService.createNewFragmenterObjectByAlgorithmName(ErtlSubstituentFragmenter.ALGORITHM_NAME));
    }
    //</editor-fold>
    //
    //<editor-fold desc="Thread safety and FragmentationTask">
    /**
     * Tests that one shared instance and copies per task give the same results in parallel as sequentially, for about
     * 1000 molecules.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void threadSafetyTest() throws Exception {
        int tmpRepetitions = 1000 / ErtlSubstituentFragmenterTest.VARIED_SMILES.size() + 1;
        List<String> tmpSmilesList = new ArrayList<>();
        for (int i = 0; i < tmpRepetitions; i++) {
            tmpSmilesList.addAll(ErtlSubstituentFragmenterTest.VARIED_SMILES);
        }
        Assertions.assertTrue(tmpSmilesList.size() >= 1000);
        ForkJoinPool tmpPool = new ForkJoinPool(8);
        try {
            for (ErtlSubstituentFragmenter tmpFragmenter : this.variedFragmenters()) {
                List<List<String>> tmpSequential = new ArrayList<>();
                for (String tmpSmiles : tmpSmilesList) {
                    tmpSequential.add(this.orderedFragmentSmiles(tmpFragmenter.fragmentMolecule(this.parse(tmpSmiles))));
                }
                List<IAtomContainer> tmpMolecules = new ArrayList<>();
                for (String tmpSmiles : tmpSmilesList) {
                    tmpMolecules.add(this.parse(tmpSmiles));
                }
                List<List<String>> tmpShared = tmpPool.submit(() -> IntStream.range(0, tmpMolecules.size()).parallel()
                        .mapToObj(anIndex -> this.fragmentUnchecked(tmpFragmenter, tmpMolecules.get(anIndex)))
                        .collect(Collectors.toList())).get();
                Assertions.assertEquals(tmpSequential, tmpShared);
                List<List<String>> tmpCopies = tmpPool.submit(() -> IntStream.range(0, tmpMolecules.size()).parallel()
                        .mapToObj(anIndex -> this.fragmentUnchecked(tmpFragmenter.copy(), tmpMolecules.get(anIndex)))
                        .collect(Collectors.toList())).get();
                Assertions.assertEquals(tmpSequential, tmpCopies);
            }
        } finally {
            tmpPool.shutdown();
        }
    }
    //
    /**
     * Tests the fragmenter through a FragmentationTask as MORTAR runs it: the fragment frequency of methyl in mesitylene
     * is 3, an acyclic molecule ends with an empty fragment list and is counted as having produced no fragments.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void fragmentationTaskTest() throws Exception {
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>();
        MoleculeDataModel tmpMesitylene = new MoleculeDataModel(this.parse("Cc1cc(C)cc(C)c1"), true);
        MoleculeDataModel tmpOctane = new MoleculeDataModel(this.parse("CCCCCCCC"), true);
        MoleculeDataModel tmpPhenylethanol = new MoleculeDataModel("C[C@@H](O)c1ccccc1", "Phenylethanol", new HashMap<>());
        tmpMolecules.add(tmpMesitylene);
        tmpMolecules.add(tmpOctane);
        tmpMolecules.add(tmpPhenylethanol);
        Map<String, FragmentDataModel> tmpFragments = new ConcurrentHashMap<>();
        String tmpFragmentationName = "Test";
        FragmentationTask tmpTask = new FragmentationTask(tmpMolecules, new ErtlSubstituentFragmenter().copy(),
                tmpFragments, tmpFragmentationName, true);
        FragmentationTaskResult tmpResult = tmpTask.call();
        Assertions.assertEquals(2, tmpResult.moleculeProducedFragmentsCount());
        Assertions.assertEquals(1, tmpResult.moleculeProducedNoFragmentsCount());
        Assertions.assertEquals(0, tmpResult.exceptionsCount());
        Assertions.assertEquals(0, tmpResult.unexpectedExceptionsCount());
        Assertions.assertEquals(0, tmpResult.filteredMoleculesCount());
        Assertions.assertEquals(0, tmpResult.fragmentFailedSmilesGenerationCount());
        String tmpMethyl = this.canonical("*C");
        Assertions.assertEquals(3, tmpMesitylene.getFragmentFrequencyOfSpecificFragmentation(tmpFragmentationName).get(tmpMethyl));
        Assertions.assertEquals(1, tmpMesitylene.getAllFragments().get(tmpFragmentationName).size());
        Assertions.assertEquals(3, tmpFragments.get(tmpMethyl).getAbsoluteFrequency());
        Assertions.assertEquals(1, tmpFragments.get(tmpMethyl).getMoleculeFrequency());
        Assertions.assertTrue(tmpOctane.getAllFragments().get(tmpFragmentationName).isEmpty());
        Assertions.assertTrue(tmpOctane.getFragmentFrequencyOfSpecificFragmentation(tmpFragmentationName).isEmpty());
        Assertions.assertEquals(1, tmpPhenylethanol.getFragmentFrequencyOfSpecificFragmentation(tmpFragmentationName)
                .get(this.canonical("C[C@@H](O)*")));
        Assertions.assertEquals(2, tmpFragments.size());
    }
    //</editor-fold>
    //
    //<editor-fold desc="Private helper methods">
    /**
     * Parses a SMILES code as MORTAR does it on import (kekulization and atom type perception).
     *
     * @param aSmiles SMILES code
     * @return molecule
     * @throws CDKException if the SMILES code is invalid
     */
    private IAtomContainer parse(String aSmiles) throws CDKException {
        return ChemUtil.parseSmilesToAtomContainer(aSmiles);
    }
    //
    /**
     * Parses a fragment SMILES code as MORTAR does it for fragments (MoleculeDataModel.getAtomContainer()): with
     * kekulization and atom type perception, or without both if this fails.
     *
     * @param aSmiles SMILES code
     * @return molecule
     * @throws CDKException if the SMILES code is invalid
     */
    private IAtomContainer parseAsMortar(String aSmiles) throws CDKException {
        try {
            return ChemUtil.parseSmilesToAtomContainer(aSmiles, true, true);
        } catch (CDKException anException) {
            return ChemUtil.parseSmilesToAtomContainer(aSmiles, false, false);
        }
    }
    //
    /**
     * Creates the unique SMILES code of a container as MORTAR does it (stereochemistry encoded); fails the test if it
     * cannot be generated.
     *
     * @param aContainer container
     * @return unique SMILES code
     */
    private String smiles(IAtomContainer aContainer) {
        String tmpSmiles = ChemUtil.createUniqueSmiles(aContainer, true);
        Assertions.assertNotNull(tmpSmiles);
        return tmpSmiles;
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
        IAtomContainer tmpMolecule = new SmilesParser(SilentChemObjectBuilder.getInstance()).parseSmiles(aSmiles);
        AtomContainerManipulator.suppressHydrogens(tmpMolecule);
        return this.smiles(tmpMolecule);
    }
    //
    /**
     * Returns the canonical SMILES codes of the given SMILES codes, sorted.
     *
     * @param aSmilesCodes SMILES codes
     * @return sorted list of canonical SMILES codes
     * @throws CDKException if a SMILES code is invalid
     */
    private List<String> canonicalSorted(String... aSmilesCodes) throws CDKException {
        List<String> tmpResult = new ArrayList<>(aSmilesCodes.length);
        for (String tmpSmiles : aSmilesCodes) {
            tmpResult.add(this.canonical(tmpSmiles));
        }
        Collections.sort(tmpResult);
        return tmpResult;
    }
    //
    /**
     * Returns the unique SMILES codes of the fragments in their order.
     *
     * @param aFragments fragments
     * @return list of SMILES codes
     */
    private List<String> orderedFragmentSmiles(List<IAtomContainer> aFragments) {
        List<String> tmpResult = new ArrayList<>(aFragments.size());
        for (IAtomContainer tmpFragment : aFragments) {
            tmpResult.add(this.smiles(tmpFragment) + " | "
                    + tmpFragment.getProperty(IMoleculeFragmenter.FRAGMENT_CATEGORY_PROPERTY_KEY));
        }
        return tmpResult;
    }
    //
    /**
     * Fragments the given molecule and returns the sorted unique SMILES codes of the fragments.
     *
     * @param aFragmenter fragmenter
     * @param aMolecule molecule
     * @return sorted list of SMILES codes
     * @throws Exception if anything goes wrong
     */
    private List<String> sortedFragmentSmiles(IMoleculeFragmenter aFragmenter, IAtomContainer aMolecule) throws Exception {
        List<String> tmpResult = new ArrayList<>();
        for (IAtomContainer tmpFragment : aFragmenter.fragmentMolecule(aMolecule)) {
            tmpResult.add(this.smiles(tmpFragment));
        }
        Collections.sort(tmpResult);
        return tmpResult;
    }
    //
    /**
     * Parses the given SMILES code as MORTAR does, fragments it and returns the sorted unique SMILES codes of the
     * fragments.
     *
     * @param aFragmenter fragmenter
     * @param aSmiles SMILES code
     * @return sorted list of SMILES codes
     * @throws Exception if anything goes wrong
     */
    private List<String> sortedFragmentSmiles(IMoleculeFragmenter aFragmenter, String aSmiles) throws Exception {
        return this.sortedFragmentSmiles(aFragmenter, this.parse(aSmiles));
    }
    //
    /**
     * Fragments the molecule and returns the ordered fragment SMILES codes, wrapping checked exceptions.
     *
     * @param aFragmenter fragmenter
     * @param aMolecule molecule
     * @return ordered fragment SMILES codes
     */
    private List<String> fragmentUnchecked(IMoleculeFragmenter aFragmenter, IAtomContainer aMolecule) {
        try {
            return this.orderedFragmentSmiles(aFragmenter.fragmentMolecule(aMolecule));
        } catch (CloneNotSupportedException anException) {
            throw new IllegalStateException(anException);
        }
    }
    //
    /**
     * Asserts that the fragments of the given molecule (parsed as MORTAR does) are exactly the given ones, as multiset.
     *
     * @param aFragmenter fragmenter
     * @param aSmiles input SMILES code
     * @param anExpectedFragments expected fragment SMILES codes
     * @throws Exception if anything goes wrong
     */
    private void assertFragments(IMoleculeFragmenter aFragmenter, String aSmiles, String... anExpectedFragments)
            throws Exception {
        Assertions.assertEquals(this.canonicalSorted(anExpectedFragments), this.sortedFragmentSmiles(aFragmenter, aSmiles),
                aSmiles);
    }
    //
    /**
     * Asserts that the fragments of the given molecule are exactly the given ones, as multiset.
     *
     * @param aFragmenter fragmenter
     * @param aMolecule input molecule
     * @param anExpectedFragments expected fragment SMILES codes
     * @throws Exception if anything goes wrong
     */
    private void assertFragments(IMoleculeFragmenter aFragmenter, IAtomContainer aMolecule, String... anExpectedFragments)
            throws Exception {
        Assertions.assertEquals(this.canonicalSorted(anExpectedFragments), this.sortedFragmentSmiles(aFragmenter, aMolecule));
    }
    //
    /**
     * Fragments the given molecule, asserts that there is exactly one fragment and returns its SMILES code.
     *
     * @param aFragmenter fragmenter
     * @param aSmiles input SMILES code
     * @return unique SMILES code of the only fragment
     * @throws Exception if anything goes wrong
     */
    private String singleFragment(IMoleculeFragmenter aFragmenter, String aSmiles) throws Exception {
        List<IAtomContainer> tmpFragments = aFragmenter.fragmentMolecule(this.parse(aSmiles));
        Assertions.assertEquals(1, tmpFragments.size(), aSmiles);
        return this.smiles(tmpFragments.get(0));
    }
    //
    /**
     * Counts the pseudo atoms of a container.
     *
     * @param aContainer container
     * @return number of pseudo atoms
     */
    private int countPseudoAtoms(IAtomContainer aContainer) {
        int tmpCount = 0;
        for (IAtom tmpAtom : aContainer.atoms()) {
            if (tmpAtom instanceof IPseudoAtom || Integer.valueOf(0).equals(tmpAtom.getAtomicNumber())) {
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
     * Creates a fragmenter with the given size relation, the other settings are default.
     *
     * @param anOption size relation option
     * @return fragmenter
     */
    private ErtlSubstituentFragmenter fragmenter(ErtlSubstituentFragmenter.SizeRelationOption anOption) {
        ErtlSubstituentFragmenter tmpFragmenter = new ErtlSubstituentFragmenter();
        tmpFragmenter.setSizeRelationSetting(anOption);
        return tmpFragmenter;
    }
    //
    /**
     * Returns one fragmenter for every size relation, all other settings are default.
     *
     * @return list of fragmenters
     */
    private List<ErtlSubstituentFragmenter> fragmentersForAllSizeRelations() {
        List<ErtlSubstituentFragmenter> tmpFragmenters = new ArrayList<>();
        for (ErtlSubstituentFragmenter.SizeRelationOption tmpOption : ErtlSubstituentFragmenter.SizeRelationOption.values()) {
            tmpFragmenters.add(this.fragmenter(tmpOption));
        }
        return tmpFragmenters;
    }
    //
    /**
     * Returns fragmenters with varied settings.
     *
     * @return list of fragmenters
     */
    private List<ErtlSubstituentFragmenter> variedFragmenters() {
        List<ErtlSubstituentFragmenter> tmpFragmenters = new ArrayList<>();
        tmpFragmenters.add(new ErtlSubstituentFragmenter());
        ErtlSubstituentFragmenter tmpHydrogenCores = new ErtlSubstituentFragmenter();
        tmpHydrogenCores.setSaturationSetting(ErtlSubstituentFragmenter.SaturationOption.HYDROGEN_SATURATION);
        tmpHydrogenCores.setIncludeCoresSetting(true);
        tmpHydrogenCores.setSizeRelationSetting(ErtlSubstituentFragmenter.SizeRelationOption.SMALLER_OR_EQUAL_TO_CORE);
        tmpFragmenters.add(tmpHydrogenCores);
        ErtlSubstituentFragmenter tmpEverything = new ErtlSubstituentFragmenter();
        tmpEverything.setSubstituentHeavyAtomCountRange(1, 30);
        tmpEverything.setCutExocyclicDoubleBondsSetting(true);
        tmpEverything.setIncludeCoresSetting(true);
        tmpEverything.setDeduplicateSetting(true);
        tmpFragmenters.add(tmpEverything);
        ErtlSubstituentFragmenter tmpHydrogenEverything = new ErtlSubstituentFragmenter();
        tmpHydrogenEverything.setSubstituentHeavyAtomCountRange(1, 30);
        tmpHydrogenEverything.setCutExocyclicDoubleBondsSetting(true);
        tmpHydrogenEverything.setIncludeCoresSetting(true);
        tmpHydrogenEverything.setSaturationSetting(ErtlSubstituentFragmenter.SaturationOption.HYDROGEN_SATURATION);
        tmpHydrogenEverything.setSizeRelationSetting(ErtlSubstituentFragmenter.SizeRelationOption.SMALLER_THAN_CORE);
        tmpFragmenters.add(tmpHydrogenEverything);
        return tmpFragmenters;
    }
    //
    /**
     * Sets every setting of the given fragmenter to a value that differs from its default; fails for setting types that
     * are not handled, so that a future setting cannot be forgotten.
     *
     * @param aFragmenter fragmenter
     */
    private void setAllSettingsToNonDefaultValues(ErtlSubstituentFragmenter aFragmenter) {
        aFragmenter.setSubstituentHeavyAtomCountRange(2, 20);
        for (Property<?> tmpProperty : aFragmenter.settingsProperties()) {
            switch (tmpProperty) {
                case SimpleBooleanProperty tmpBoolean -> tmpBoolean.set(!tmpBoolean.get());
                case SimpleIntegerProperty tmpInteger -> {
                    //already set via the range
                }
                case SimpleIDisplayEnumConstantProperty tmpEnum -> {
                    Object[] tmpConstants = tmpEnum.getAssociatedEnum().getEnumConstants();
                    for (Object tmpConstant : tmpConstants) {
                        if (tmpConstant != tmpEnum.get()) {
                            tmpEnum.set((IDisplayEnum) tmpConstant);
                            break;
                        }
                    }
                }
                default -> Assertions.fail("Setting type not handled: " + tmpProperty.getName());
            }
        }
    }
    //
    /**
     * Returns the values of all settings by setting name.
     *
     * @param aFragmenter fragmenter
     * @return map of setting names to values
     */
    private Map<String, Object> settingValues(IMoleculeFragmenter aFragmenter) {
        Map<String, Object> tmpValues = new HashMap<>();
        for (Property<?> tmpProperty : aFragmenter.settingsProperties()) {
            tmpValues.put(tmpProperty.getName(), tmpProperty.getValue());
        }
        return tmpValues;
    }
    //
    /**
     * Returns the extractor settings that correspond to the settings of the fragmenter.
     *
     * @param aFragmenter fragmenter
     * @return extractor settings
     */
    private ErtlSubstituentExtractor.Settings extractorSettings(ErtlSubstituentFragmenter aFragmenter) {
        return new ErtlSubstituentExtractor.Settings(aFragmenter.getMinimumSubstituentHeavyAtomCountSetting(),
                aFragmenter.getMaximumSubstituentHeavyAtomCountSetting(),
                aFragmenter.getSizeRelationSetting().getSizeRelation(), aFragmenter.getCutRingRingBondsSetting(),
                aFragmenter.getCutExocyclicDoubleBondsSetting(), aFragmenter.getSaturationSetting().getAttachmentMode(),
                aFragmenter.getPreserveStereochemistrySetting(), aFragmenter.getIncludeCoresSetting());
    }
    //</editor-fold>
}
