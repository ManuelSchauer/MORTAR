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

import de.unijena.cheminf.mortar.model.fragmentation.FragmentationService;
import de.unijena.cheminf.mortar.model.util.ChemUtil;
import de.unijena.cheminf.mortar.preference.PreferenceUtil;
import de.unijena.cheminf.mortar.preference.SingleTermPreference;

import javafx.beans.property.Property;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IElement;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;
import org.openscience.cdk.tools.manipulator.AtomContainerManipulator;

import java.time.Duration;
import java.util.ArrayList;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Locale;
import java.util.Random;
import java.util.Set;

/**
 * Class to test the correct working of {@link SmirksFragmenter}. Several rules are taken from the RECAP rules in
 * SMIRKS notation (Lewell et al. 1998), with the bond type numbers as isotopic labels of the dummy atoms.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class SmirksFragmenterTest {
    /**
     * RECAP rule 1, amide.
     */
    private static final String AMIDE = "[C;$(C=O);!$(C(~[#7])~[#7]):1]-!@[#7;+0:2]";
    /**
     * RECAP rule 2, ester.
     */
    private static final String ESTER = "[C;$(C=O):1]-!@[O;D2;$(O([#6,#0])[#6,#0]):2]";
    /**
     * RECAP rule 3, amine.
     */
    private static final String AMINE = "[C;X4:1]-!@[N;+0;X3;!$(N[#6]=,#[#7,#8,#16]);!$(N[#7,#8,#15,#16]):2]";
    /**
     * RECAP rule 5, ether.
     */
    private static final String ETHER = "[C;X4:1]-!@[O;D2;+0;$(O([#6,#0])[#6,#0]);!$(O[#6]=,#[#7,#8,#16]):2]";
    /**
     * RECAP rule 8, aromatic nitrogen - aliphatic carbon.
     */
    private static final String AROMATIC_NITROGEN_ALIPHATIC_CARBON = "[n:1]-!@[C:2]";
    /**
     * RECAP rule 10, aromatic carbon - aromatic carbon.
     */
    private static final String AROMATIC_CARBON_AROMATIC_CARBON = "[c:1]-!@[c:2]";
    /**
     * RECAP rule 11, sulphonamide.
     */
    private static final String SULPHONAMIDE = "[#7;+0:1]-!@[S;X4;$(S(=O)=O):2]";
    //
    /**
     * SMILES parser that assigns a Kekulé structure and keeps the aromaticity flags of aromatic SMILES.
     */
    private final SmilesParser smilesParser;
    //
    /**
     * Constructor that sets the default locale to British English, which is important for the correct functioning of
     * the fragmenter because the settings tooltips are imported from the message.properties file.
     */
    public SmirksFragmenterTest() {
        Locale.setDefault(Locale.of("en", "GB"));
        this.smilesParser = new SmilesParser(SilentChemObjectBuilder.getInstance());
    }
    //
    /**
     * Tests instantiation, default settings, names, and that the settings can be persisted.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void basicTest() throws Exception {
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        Assertions.assertEquals(SmirksFragmenter.ALGORITHM_NAME, tmpFragmenter.getFragmentationAlgorithmName());
        Assertions.assertEquals("Custom SMIRKS", tmpFragmenter.getFragmentationAlgorithmDisplayName());
        Assertions.assertTrue(PreferenceUtil.isValidName(tmpFragmenter.getFragmentationAlgorithmName()));
        Assertions.assertTrue(SingleTermPreference.isValidContent(tmpFragmenter.getFragmentationAlgorithmName()));
        Assertions.assertTrue(PreferenceUtil.isValidName(tmpFragmenter.getFragmentationAlgorithmDisplayName()));
        Assertions.assertTrue(SingleTermPreference.isValidContent(tmpFragmenter.getFragmentationAlgorithmDisplayName()));
        Assertions.assertEquals("", tmpFragmenter.getRulesSetting());
        Assertions.assertTrue(tmpFragmenter.getApplyRulesRepeatedlySetting());
        Assertions.assertEquals(IMoleculeFragmenter.FragmentSaturationOption.HYDROGEN_SATURATION, tmpFragmenter.getFragmentSaturationSetting());
        Assertions.assertEquals(3, tmpFragmenter.settingsProperties().size());
        for (Property<?> tmpSetting : tmpFragmenter.settingsProperties()) {
            Assertions.assertTrue(tmpFragmenter.getSettingNameToDisplayNameMap().containsKey(tmpSetting.getName()));
            Assertions.assertTrue(tmpFragmenter.getSettingNameToTooltipTextMap().containsKey(tmpSetting.getName()));
        }
        //the empty default and rules with special characters must be persistable
        Assertions.assertDoesNotThrow(() -> PreferenceUtil.checkPropertiesForPreferenceRestrictions(tmpFragmenter.settingsProperties()));
        tmpFragmenter.setRulesSetting(SmirksFragmenterTest.AMINE + ">>[*:1]-[3*].[*:2]-[3*] amine (RECAP 3)\n"
                + "[C@:1]([F:2])([Cl:3])[Br:4]>>[C@@:1]([F:2])([Cl:3])[Br:4] inversion; #$!&~%");
        Assertions.assertDoesNotThrow(() -> PreferenceUtil.checkPropertiesForPreferenceRestrictions(tmpFragmenter.settingsProperties()));
    }
    //
    /**
     * Tests that the fragmenter is registered in the fragmentation service, passes its checks of the settings, and can
     * be instantiated by its algorithm name, as done for pipeline fragmenters.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void fragmentationServiceRegistrationTest() throws Exception {
        //the constructor checks all fragmenters and their settings for persistability
        FragmentationService tmpService = new FragmentationService();
        long tmpCount = 0;
        for (IMoleculeFragmenter tmpFragmenter : tmpService.getFragmenters()) {
            if (tmpFragmenter instanceof SmirksFragmenter) {
                tmpCount++;
            }
        }
        Assertions.assertEquals(1, tmpCount);
        Assertions.assertInstanceOf(SmirksFragmenter.class,
                tmpService.createNewFragmenterObjectByAlgorithmName(SmirksFragmenter.ALGORITHM_NAME));
    }
    //
    /**
     * Tests cleavage rules of RECAP with hydrogen saturation, with hand-checked fragments.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void recapRulesWithHydrogenSaturationTest() throws Exception {
        String[][] tmpRuleMoleculeAndFragments = new String[][] {
                //N-methylacetamide: acetaldehyde and methylamine
                {SmirksFragmenterTest.AMIDE, "CC(=O)NC", "CC=O", "CN"},
                //methyl acetate: acetaldehyde and methanol
                {SmirksFragmenterTest.ESTER, "CC(=O)OC", "CC=O", "CO"},
                //N-methylcyclohexylamine, both C-N bonds: methane, ammonia, cyclohexane
                {SmirksFragmenterTest.AMINE, "CNC1CCCCC1", "C", "N", "C1CCCCC1"},
                //diethyl ether: ethane and ethanol, whose hydroxy group is no ether oxygen atom anymore
                {SmirksFragmenterTest.ETHER, "CCOCC", "CC", "CCO"},
                //1-methylpyrrole: methane and pyrrole, whose nitrogen atom gets the hydrogen atom
                {SmirksFragmenterTest.AROMATIC_NITROGEN_ALIPHATIC_CARBON, "Cn1cccc1", "C", "c1cc[nH]c1"},
                //biphenyl: benzene twice
                {SmirksFragmenterTest.AROMATIC_CARBON_AROMATIC_CARBON, "c1ccccc1-c1ccccc1", "c1ccccc1", "c1ccccc1"},
                //N-methylmethanesulphonamide: methanesulphinic acid tautomer with S-H, and methylamine
                {SmirksFragmenterTest.SULPHONAMIDE, "CS(=O)(=O)NC", "C[SH](=O)=O", "CN"},
                //paracetamol: amide bond, the aryl-nitrogen bond is not cleaved
                {SmirksFragmenterTest.AMIDE, "CC(=O)Nc1ccc(O)cc1", "CC=O", "Nc1ccc(O)cc1"}
        };
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        for (String[] tmpCase : tmpRuleMoleculeAndFragments) {
            tmpFragmenter.setRulesSetting(tmpCase[0] + ">>[*:1].[*:2]");
            List<IAtomContainer> tmpFragments = tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles(tmpCase[1]));
            String[] tmpExpected = new String[tmpCase.length - 2];
            System.arraycopy(tmpCase, 2, tmpExpected, 0, tmpExpected.length);
            Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles(tmpExpected), FragmenterTestUtil.fragmentSmiles(tmpFragments), tmpCase[1]);
            FragmenterTestUtil.assertRoundTrip(tmpFragments);
        }
    }
    //
    /**
     * Tests RECAP rules that attach labelled dummy atoms as attachment points, so that no hydrogen atoms are added and
     * both saturation options give the same fragments. The isotopic labels are not part of the unique SMILES codes of
     * MORTAR, which encode no isotopes.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void recapRulesWithDummyAtomsTest() throws Exception {
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        tmpFragmenter.setRulesSetting(String.join("\n",
                SmirksFragmenterTest.AMIDE + ">>[*:1]-[1*].[*:2]-[1*] amide",
                SmirksFragmenterTest.ESTER + ">>[*:1]-[2*].[*:2]-[2*] ester",
                SmirksFragmenterTest.AMINE + ">>[*:1]-[3*].[*:2]-[3*] amine",
                SmirksFragmenterTest.ETHER + ">>[*:1]-[5*].[*:2]-[5*] ether",
                SmirksFragmenterTest.AROMATIC_NITROGEN_ALIPHATIC_CARBON + ">>[*:1]-[8*].[*:2]-[8*] aromatic N - aliphatic C",
                SmirksFragmenterTest.AROMATIC_CARBON_AROMATIC_CARBON + ">>[*:1]-[10*].[*:2]-[10*] aromatic C - aromatic C"));
        //an ester of an amino acid amide with an aryl ether and a biphenyl
        IAtomContainer tmpMolecule = this.smilesParser.parseSmiles("COc1ccc(-c2ccccc2)cc1CC(=O)NCCC(=O)OCC");
        //the nitrogen atom of the cleaved amide is no amide nitrogen atom anymore, so the amine rule cleaves it off its
        // carbon atom, and the oxygen atom of the cleaved ester is cleaved off as ether oxygen atom
        List<String> tmpExpected = FragmenterTestUtil.normalisedSmiles("*C", "*Oc1ccc(*)cc1CC(*)=O", "*c1ccccc1", "*N*", "*CCC(*)=O",
                "*O*", "*CC");
        for (IMoleculeFragmenter.FragmentSaturationOption tmpOption : IMoleculeFragmenter.FragmentSaturationOption.values()) {
            tmpFragmenter.setFragmentSaturationSetting(tmpOption);
            List<IAtomContainer> tmpFragments = tmpFragmenter.fragmentMolecule(tmpMolecule);
            Assertions.assertEquals(tmpExpected, FragmenterTestUtil.fragmentSmiles(tmpFragments), tmpOption.name());
            FragmenterTestUtil.assertRoundTrip(tmpFragments);
            //the isotopic labels are kept on the dummy atoms
            Set<Integer> tmpLabels = new LinkedHashSet<>();
            for (IAtomContainer tmpFragment : tmpFragments) {
                for (IAtom tmpAtom : tmpFragment.atoms()) {
                    if (tmpAtom.getAtomicNumber() == 0) {
                        tmpLabels.add(tmpAtom.getMassNumber());
                    }
                }
            }
            Assertions.assertEquals(Set.of(1, 2, 3, 5, 10), tmpLabels);
        }
    }
    //
    /**
     * Tests that the rules are applied in the order of the list: a rule can remove or create the environment that
     * another rule needs.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void ruleOrderTest() throws Exception {
        //the ester rule needs an oxygen atom with two neighbours, the methoxy rule removes one of them
        String tmpEsterRule = "[C:1](=[O:3])-!@[O;D2:2]>>[C:1]=[O:3].[O:2] ester";
        String tmpMethoxyRule = "[CH3:1]-!@[O:2]>>[C:1].[O:2] methoxy";
        IAtomContainer tmpMethylAcetate = this.smilesParser.parseSmiles("CC(=O)OC");
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        for (boolean tmpIsRepeated : new boolean[] {true, false}) {
            tmpFragmenter.setApplyRulesRepeatedlySetting(tmpIsRepeated);
            tmpFragmenter.setRulesSetting(tmpEsterRule + "\n" + tmpMethoxyRule);
            Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("CC=O", "C", "O"),
                    FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(tmpMethylAcetate)));
            tmpFragmenter.setRulesSetting(tmpMethoxyRule + "\n" + tmpEsterRule);
            Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C", "CC(=O)O"),
                    FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(tmpMethylAcetate)));
        }
    }
    //
    /**
     * Tests single and repeated application of the rule list: overlapping sites are only transformed in later
     * applications, and sites created by another rule are transformed if the list is applied again.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void repeatedApplicationTest() throws Exception {
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        tmpFragmenter.setRulesSetting("[C:1]-!@[C:2]>>[C:1].[C:2]");
        IAtomContainer tmpPentane = this.smilesParser.parseSmiles("CCCCC");
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C", "C", "C", "C", "C"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(tmpPentane)));
        tmpFragmenter.setApplyRulesRepeatedlySetting(false);
        //the overlapping bonds in the middle remain, the two terminal bonds are cleaved
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C", "C", "CCC"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(tmpPentane)));
        //the amine nitrogen atom of N-methylcyclohexylamine is part of both sites
        tmpFragmenter.setRulesSetting(SmirksFragmenterTest.AMINE + ">>[*:1].[*:2]");
        List<String> tmpSinglePass = FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("CNC1CCCCC1")));
        Assertions.assertEquals(2, tmpSinglePass.size());
        Assertions.assertTrue(tmpSinglePass.equals(FragmenterTestUtil.normalisedSmiles("C", "NC1CCCCC1"))
                || tmpSinglePass.equals(FragmenterTestUtil.normalisedSmiles("CN", "C1CCCCC1")), tmpSinglePass.toString());
        //a site created by the second rule is only transformed by the first rule if the list is applied again
        tmpFragmenter.setRulesSetting("[Cl:1]-[C:2]>>[Cl:1].[C:2]\n[Br:1]>>[Cl:1]");
        IAtomContainer tmpBromoethane = this.smilesParser.parseSmiles("BrCC");
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("ClCC"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(tmpBromoethane)));
        tmpFragmenter.setApplyRulesRepeatedlySetting(true);
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("Cl", "CC"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(tmpBromoethane)));
    }
    //
    /**
     * Tests that molecules that no rule changes and all molecules with an empty rule list are returned as they are,
     * split into their unconnected parts, and that the input molecule is not altered.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void noMatchAndEmptyRuleListTest() throws Exception {
        String[] tmpSmilesCodes = new String[] {"C[C@@H](N)C(=O)O", "C/C=C/c1ccccc1", "CC(=O)[O-].[Na+]",
                "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O"};
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        for (String tmpRules : new String[] {"", "# only a comment\n\n", "[Br:1]-[C:2]>>[Br:1].[C:2]"}) {
            tmpFragmenter.setRulesSetting(tmpRules);
            for (IMoleculeFragmenter.FragmentSaturationOption tmpOption : IMoleculeFragmenter.FragmentSaturationOption.values()) {
                tmpFragmenter.setFragmentSaturationSetting(tmpOption);
                for (String tmpSmiles : tmpSmilesCodes) {
                    IAtomContainer tmpMolecule = this.smilesParser.parseSmiles(tmpSmiles);
                    String tmpSmilesBefore = FragmenterTestUtil.createSmiles(tmpMolecule);
                    Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles(tmpSmiles.split("\\.")),
                            FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(tmpMolecule)), tmpSmiles);
                    Assertions.assertEquals(tmpSmilesBefore, FragmenterTestUtil.createSmiles(tmpMolecule));
                }
            }
        }
        //a rule that matches but changes nothing ends the repeated application
        tmpFragmenter.setRulesSetting("[N:1]>>[N:1]");
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("CCN"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("CCN"))));
    }
    //
    /**
     * Tests the fragment saturation setting: valences that a rule opens are saturated with hydrogen atoms or left
     * open, while atoms that the rule attaches (explicit hydrogen atoms, dummy atoms, other atoms) need no saturation,
     * and both options agree in all atoms and bonds.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void saturationTest() throws Exception {
        IAtomContainer tmpMolecule = this.smilesParser.parseSmiles("CC(=O)NC");
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        tmpFragmenter.setRulesSetting(SmirksFragmenterTest.AMIDE + ">>[*:1].[*:2]");
        List<IAtomContainer> tmpSaturatedFragments = tmpFragmenter.fragmentMolecule(tmpMolecule);
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("CC=O", "CN"), FragmenterTestUtil.fragmentSmiles(tmpSaturatedFragments));
        tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.NO_SATURATION);
        List<IAtomContainer> tmpUnsaturatedFragments = tmpFragmenter.fragmentMolecule(tmpMolecule);
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C[NH]", "O=[C]C"), FragmenterTestUtil.fragmentSmiles(tmpUnsaturatedFragments));
        int tmpSaturatedHydrogenCount = 0;
        int tmpUnsaturatedHydrogenCount = 0;
        for (int i = 0; i < 2; i++) {
            tmpSaturatedHydrogenCount += FragmenterTestUtil.getTotalHydrogenCount(tmpSaturatedFragments.get(i));
            tmpUnsaturatedHydrogenCount += FragmenterTestUtil.getTotalHydrogenCount(tmpUnsaturatedFragments.get(i));
        }
        Assertions.assertEquals(2, tmpSaturatedHydrogenCount - tmpUnsaturatedHydrogenCount);
        //a cleaved double bond leaves two open valences on each side
        tmpFragmenter.setRulesSetting("[C:1]=!@[C:2]>>[C:1].[C:2]");
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("[CH]C", "[CH]C"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("CC=CC"))));
        tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.HYDROGEN_SATURATION);
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("CC", "CC"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("CC=CC"))));
        //rules that attach explicit hydrogen atoms, dummy atoms, or other atoms: the same fragments with both options
        String[][] tmpRulesAndFragments = new String[][] {
                {"[C:1]-[O:2]>>[C:1][H].[O:2][H]", "CC", "C", "O"},
                {"[C:1]-[O:2]>>[C:1]*.*[O:2]", "*CC", "*C", "*O*"},
                {"[C:1]-[O:2]>>[C:1]Cl.Cl[O:2]", "ClCC", "ClC", "ClOCl"}};
        IAtomContainer tmpEthylMethylEther = this.smilesParser.parseSmiles("CCOC");
        for (String[] tmpCase : tmpRulesAndFragments) {
            tmpFragmenter.setRulesSetting(tmpCase[0]);
            String[] tmpExpected = new String[tmpCase.length - 1];
            System.arraycopy(tmpCase, 1, tmpExpected, 0, tmpExpected.length);
            for (IMoleculeFragmenter.FragmentSaturationOption tmpOption : IMoleculeFragmenter.FragmentSaturationOption.values()) {
                tmpFragmenter.setFragmentSaturationSetting(tmpOption);
                Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles(tmpExpected),
                        FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(tmpEthylMethylEther)), tmpCase[0] + " " + tmpOption);
            }
        }
        //deleting an atom opens the valences of its neighbours
        tmpFragmenter.setRulesSetting("[C:1]-[O:2]>>[C:1]");
        tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.HYDROGEN_SATURATION);
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C", "CC"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(tmpEthylMethylEther)));
        //a rule that changes the charge of an atom is not saturated at this atom: quaternary ammonium cleavage
        tmpFragmenter.setRulesSetting("[N+:1]-!@[CH3:2]>>[N+0:1].[C:2]");
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C", "CN(C)C"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C[N+](C)(C)C"))));
    }
    //
    /**
     * Tests that explicit hydrogen atoms stay with their atoms, since the fragments are the unconnected parts of the
     * transformed molecule, so that molecules with explicit hydrogen atoms yield the same fragments as with implicit ones.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void explicitHydrogenAtomsTest() throws Exception {
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        tmpFragmenter.setRulesSetting(SmirksFragmenterTest.AMIDE + ">>[*:1].[*:2]");
        List<IAtomContainer> tmpFragments = tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("[H]N(C)C(=O)C([H])([H])[H]"));
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("CN", "CC=O"),
                FragmenterTestUtil.normalisedSmiles(FragmenterTestUtil.fragmentSmiles(tmpFragments).toArray(new String[0])));
        Assertions.assertEquals(2, tmpFragments.size());
        String[][] tmpRulesAndMolecules = new String[][] {
                {SmirksFragmenterTest.AMIDE + ">>[*:1].[*:2]", "CC(=O)NC", "CC(=O)Nc1ccc(O)cc1"},
                {"[C:1]-[$(C(=O)[OH]):2]>>[*:1].[*:2]", "C[C@](O)(CC)C(=O)O", "C/C=C(/C(=O)O)C", "N[C@@H](C)C(=O)O"},
                {SmirksFragmenterTest.AROMATIC_CARBON_AROMATIC_CARBON + ">>[*:1].[*:2]", "c1ccccc1-c1ccncc1"},
                {"[c:1]:[n:2]>>[c:1].[n:2]", "Cc1cccnc1", "Cc1ccc2ccccc2n1"}};
        for (String[] tmpCase : tmpRulesAndMolecules) {
            tmpFragmenter.setRulesSetting(tmpCase[0]);
            for (IMoleculeFragmenter.FragmentSaturationOption tmpOption : IMoleculeFragmenter.FragmentSaturationOption.values()) {
                tmpFragmenter.setFragmentSaturationSetting(tmpOption);
                for (int i = 1; i < tmpCase.length; i++) {
                    String tmpMessage = tmpCase[0] + " " + tmpCase[i] + " " + tmpOption;
                    IAtomContainer tmpExplicitHydrogenMolecule = this.smilesParser.parseSmiles(tmpCase[i]);
                    AtomContainerManipulator.convertImplicitToExplicitHydrogens(tmpExplicitHydrogenMolecule);
                    List<IAtomContainer> tmpExplicitFragments = tmpFragmenter.fragmentMolecule(tmpExplicitHydrogenMolecule);
                    Assertions.assertEquals(
                            FragmenterTestUtil.hydrogenSuppressedSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles(tmpCase[i]))),
                            FragmenterTestUtil.hydrogenSuppressedSmiles(tmpExplicitFragments), tmpMessage);
                    for (IAtomContainer tmpFragment : tmpExplicitFragments) {
                        boolean tmpHasHeavyAtom = false;
                        for (IAtom tmpAtom : tmpFragment.atoms()) {
                            tmpHasHeavyAtom = tmpHasHeavyAtom || tmpAtom.getAtomicNumber() != IElement.H;
                        }
                        Assertions.assertTrue(tmpHasHeavyAtom, tmpMessage);
                    }
                }
            }
        }
    }
    //
    /**
     * Tests that pseudo atoms, e.g. dummy atoms that mark attachment points, get no hydrogen atoms where a rule opens
     * their valences, while the other atoms are saturated as usual, and that both saturation options agree.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void pseudoAtomSaturationTest() throws Exception {
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        tmpFragmenter.setRulesSetting("[C:1]-[#0:2]>>[C:1].[#0:2] dummy atom");
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("*", "CC"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("*CC"))));
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("*", "C", "C"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C*C"))));
        //a double bond to a dummy atom
        tmpFragmenter.setRulesSetting("[C:1]=[#0:2]>>[C:1].[#0:2] dummy atom");
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("*", "CC"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("*=CC"))));
        tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.NO_SATURATION);
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("*", "[CH]C"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("*=CC"))));
        tmpFragmenter.setRulesSetting("[C:1]-[#0:2]>>[C:1].[#0:2] dummy atom");
        List<IAtomContainer> tmpFragments = tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("*CC"));
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("*", "[CH2]C"), FragmenterTestUtil.fragmentSmiles(tmpFragments));
        for (IAtomContainer tmpFragment : tmpFragments) {
            for (IAtom tmpAtom : tmpFragment.atoms()) {
                if (tmpAtom.getAtomicNumber() == 0) {
                    Assertions.assertEquals(0, tmpAtom.getImplicitHydrogenCount());
                }
            }
        }
    }
    //
    /**
     * Tests rules that cleave bonds of aromatic systems: the remaining atoms get valid bond orders, independently of
     * the Kekulé structure, and aromaticity is detected again in the fragments.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void aromaticCleavageTest() throws Exception {
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        tmpFragmenter.setRulesSetting("[c:1]:[c:2]>>[c:1].[c:2]");
        tmpFragmenter.setApplyRulesRepeatedlySetting(false);
        //every second bond of benzene is cleaved, every pair of atoms keeps a double bond: ethene three times
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C=C", "C=C", "C=C"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("c1ccccc1"))));
        tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.NO_SATURATION);
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("[CH]=[CH]", "[CH]=[CH]", "[CH]=[CH]"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("c1ccccc1"))));
        tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.HYDROGEN_SATURATION);
        //one bond of pyridine next to the nitrogen atom: the chain keeps three double bonds, the double bond stays at
        // the nitrogen atom
        tmpFragmenter.setRulesSetting("[c:1]:[n:2]>>[c:1].[n:2]");
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C=CC=CC=N"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("c1ccncc1"))));
        //a cleaved ring bond of 2-methylnaphthalene: the other ring stays aromatic, the chains get double bonds
        tmpFragmenter.setRulesSetting("[c;$(c-[CH3]):1]:[cH;!$(c:[cR2]):2]>>[c:1].[c:2]");
        List<IAtomContainer> tmpFragments = tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("Cc1ccc2ccccc2c1"));
        Assertions.assertEquals(1, tmpFragments.size());
        int tmpAromaticAtomCount = 0;
        for (IAtom tmpAtom : tmpFragments.getFirst().atoms()) {
            tmpAromaticAtomCount += tmpAtom.isAromatic() ? 1 : 0;
        }
        Assertions.assertEquals(6, tmpAromaticAtomCount);
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("CC=Cc1ccccc1C=C"), FragmenterTestUtil.fragmentSmiles(tmpFragments));
        //a cleaved exocyclic bond: the rings stay aromatic
        tmpFragmenter.setRulesSetting(SmirksFragmenterTest.AROMATIC_CARBON_AROMATIC_CARBON + ">>[*:1].[*:2]");
        for (IAtomContainer tmpFragment : tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("c1ccccc1-c1ccncc1"))) {
            for (IAtom tmpAtom : tmpFragment.atoms()) {
                Assertions.assertTrue(tmpAtom.isAromatic());
            }
        }
        FragmenterTestUtil.assertRoundTrip(tmpFragments);
    }
    //
    /**
     * Tests rules that set the order of aromatic bonds: the bond keeps the order that the rule sets, the atoms that are
     * left without their double bond get a hydrogen atom, no atom gets a second double bond, the result does not depend
     * on the Kekulé structure of the input, and both saturation options agree in atoms, bonds, and aromaticity.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void aromaticBondOrderChangeTest() throws Exception {
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        //every carbon atom of benzene loses its double bond and gets a hydrogen atom: cyclohexane, also if the rule is
        // applied only once, because the remaining bonds between atoms of transformed bonds become single bonds
        tmpFragmenter.setRulesSetting("[c:1]:[c:2]>>[C:1]-[C:2]");
        for (boolean tmpIsRepeated : new boolean[] {true, false}) {
            tmpFragmenter.setApplyRulesRepeatedlySetting(tmpIsRepeated);
            for (String tmpSmiles : new String[] {"c1ccccc1", "C1=CC=CC=C1", "C=1C=CC=CC1"}) {
                Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C1CCCCC1"),
                        FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles(tmpSmiles))),
                        tmpSmiles + " " + tmpIsRepeated);
            }
        }
        tmpFragmenter.setApplyRulesRepeatedlySetting(true);
        //without saturation, every carbon atom keeps its original hydrogen atom and has an open valence
        tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.NO_SATURATION);
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("[CH]1[CH][CH][CH][CH][CH]1"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("c1ccccc1"))));
        tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.HYDROGEN_SATURATION);
        //toluene: the bond between the ipso carbon atom and an ortho carbon atom becomes a single bond, both atoms get a
        // hydrogen atom, the other four atoms keep two double bonds: 5-methylcyclohexa-1,3-diene
        tmpFragmenter.setRulesSetting("[cH0:1]:[cH:2]>>[C:1]-[C:2]");
        for (String tmpSmiles : new String[] {"Cc1ccccc1", "CC1=CC=CC=C1", "CC=1C=CC=CC1"}) {
            Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("CC1CC=CC=C1"),
                    FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles(tmpSmiles))), tmpSmiles);
        }
        tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.NO_SATURATION);
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C[C]1[CH]C=CC=C1"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("Cc1ccccc1"))));
        tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.HYDROGEN_SATURATION);
        //the same bond raised to a double bond: the other atoms keep a Kekulé structure, which is toluene again
        tmpFragmenter.setRulesSetting("[cH0:1]:[cH:2]>>[C:1]=[C:2]");
        for (String tmpSmiles : new String[] {"Cc1ccccc1", "CC1=CC=CC=C1", "CC=1C=CC=CC1"}) {
            Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("Cc1ccccc1"),
                    FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles(tmpSmiles))), tmpSmiles);
        }
        //no atom gets a second double bond or more bonds than its valence allows, and both saturation options agree
        String[][] tmpRulesAndMolecules = new String[][] {
                {"[c:1]:[c:2]>>[C:1]=[C:2]", "c1ccccc1", "Cc1ccccc1", "c1ccc2ccccc2c1", "Cc1ccc2ccccc2n1", "c1ccncc1"},
                {"[c:1]:[c:2]>>[C:1]-[C:2]", "c1ccc2ccccc2c1", "Cc1ccc2ccccc2n1", "c1ccncc1", "c1cc[nH]c1"},
                {"[c:1]:[n:2]>>[C:1]=[N:2]", "Cc1ccc2ccccc2n1", "c1ccncc1"},
                {"[c:1]:[n:2]>>[C:1]-[N:2]", "Cc1ccc2ccccc2n1", "c1ccncc1", "c1cc[nH]c1"}};
        for (String[] tmpCase : tmpRulesAndMolecules) {
            tmpFragmenter.setRulesSetting(tmpCase[0]);
            for (boolean tmpIsRepeated : new boolean[] {true, false}) {
                tmpFragmenter.setApplyRulesRepeatedlySetting(tmpIsRepeated);
                for (int i = 1; i < tmpCase.length; i++) {
                    String tmpMessage = tmpCase[0] + " " + tmpCase[i] + " " + tmpIsRepeated;
                    tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.HYDROGEN_SATURATION);
                    List<IAtomContainer> tmpSaturatedFragments = tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles(tmpCase[i]));
                    tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.NO_SATURATION);
                    List<IAtomContainer> tmpUnsaturatedFragments = tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles(tmpCase[i]));
                    Assertions.assertEquals(tmpSaturatedFragments.size(), tmpUnsaturatedFragments.size(), tmpMessage);
                    for (int j = 0; j < tmpSaturatedFragments.size(); j++) {
                        IAtomContainer tmpSaturatedFragment = tmpSaturatedFragments.get(j);
                        IAtomContainer tmpUnsaturatedFragment = tmpUnsaturatedFragments.get(j);
                        Assertions.assertEquals(tmpSaturatedFragment.getAtomCount(), tmpUnsaturatedFragment.getAtomCount(), tmpMessage);
                        Assertions.assertEquals(tmpSaturatedFragment.getBondCount(), tmpUnsaturatedFragment.getBondCount(), tmpMessage);
                        for (int k = 0; k < tmpSaturatedFragment.getBondCount(); k++) {
                            Assertions.assertEquals(tmpSaturatedFragment.getBond(k).getOrder(), tmpUnsaturatedFragment.getBond(k).getOrder(), tmpMessage);
                            Assertions.assertEquals(tmpSaturatedFragment.getBond(k).isAromatic(), tmpUnsaturatedFragment.getBond(k).isAromatic(), tmpMessage);
                        }
                        for (IAtom tmpAtom : tmpSaturatedFragment.atoms()) {
                            int tmpDoubleBondCount = 0;
                            int tmpValence = tmpAtom.getImplicitHydrogenCount();
                            for (IBond tmpBond : tmpSaturatedFragment.getConnectedBondsList(tmpAtom)) {
                                tmpValence += tmpBond.getOrder().numeric();
                                tmpDoubleBondCount += tmpBond.getOrder() == IBond.Order.DOUBLE ? 1 : 0;
                            }
                            Assertions.assertTrue(tmpDoubleBondCount <= 1, tmpMessage);
                            //carbon atoms are saturated to four, nitrogen atoms to three bonds
                            Assertions.assertEquals(tmpAtom.getAtomicNumber() == 6 ? 4 : 3, tmpValence, tmpMessage);
                        }
                    }
                }
            }
        }
    }
    //
    /**
     * Tests that stereo elements that a rule does not touch are kept with the correct configuration.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void untouchedStereoTest() throws Exception {
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        tmpFragmenter.setRulesSetting(SmirksFragmenterTest.ESTER + ">>[*:1].[*:2]");
        //methyl esters of L- and D-alanine: the expected fragment is the parent with the methoxy group replaced by a
        // hydrogen atom at its position, i.e. the geometry is compared
        for (String tmpSmiles : new String[] {"C[C@H](N)C(=O)OC", "C[C@@H](N)C(=O)OC"}) {
            List<IAtomContainer> tmpFragments = tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles(tmpSmiles));
            Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles(tmpSmiles.replace("OC", "[H]"), "CO"),
                    FragmenterTestUtil.fragmentSmiles(tmpFragments), tmpSmiles);
            FragmenterTestUtil.assertRoundTrip(tmpFragments);
        }
        Assertions.assertNotEquals(
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C[C@H](N)C(=O)OC"))),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C[C@@H](N)C(=O)OC"))));
        //E and Z double bonds far from the cleaved bond
        for (String tmpSmiles : new String[] {"C/C=C/CC(=O)OC", "C/C=C\\CC(=O)OC"}) {
            Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles(tmpSmiles.replace("OC", "[H]"), "CO"),
                    FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles(tmpSmiles))), tmpSmiles);
        }
        //the stereo elements are kept without saturation as well, since their atoms keep all bonds
        tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.NO_SATURATION);
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C[C@H](N)[C]=O", "C[O]"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C[C@H](N)C(=O)OC"))));
    }
    //
    /**
     * Tests stereocentres at a cleavage site: with hydrogen saturation, a centre that lost one neighbour and had no
     * hydrogen atom keeps its configuration with the new hydrogen atom at the position of the lost neighbour; a centre
     * whose lost neighbour the rule replaces by a dummy atom keeps it with the dummy atom at this position; without
     * saturation, the centre loses its configuration.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void borderStereocentreTest() throws Exception {
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        tmpFragmenter.setRulesSetting("[C:1]-[$(C(=O)[OH]):2]>>[*:1].[*:2] carboxylic acid");
        //2-hydroxy-2-methylbutanoic acid, the remainder is butan-2-ol with the hydrogen atom at the position of the
        // carboxyl group
        List<String> tmpFragmentsOfS = FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C[C@](O)(CC)C(=O)O")));
        List<String> tmpFragmentsOfR = FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C[C@@](O)(CC)C(=O)O")));
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C[C@](O)(CC)[H]", "OC=O"), tmpFragmentsOfS);
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C[C@@](O)(CC)[H]", "OC=O"), tmpFragmentsOfR);
        Assertions.assertNotEquals(tmpFragmentsOfS, tmpFragmentsOfR);
        //the cleaved group written at another position of the parent SMILES code
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("[H][C@@](O)(C)CC", "OC=O"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("OC(=O)[C@@](O)(C)CC"))));
        //the rule replaces the carboxyl group by a dummy atom, which takes its position
        tmpFragmenter.setRulesSetting("[C:1]-[$(C(=O)[OH]):2]>>[*:1]*.[*:2]");
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C[C@](O)(CC)*", "OC=O"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C[C@](O)(CC)C(=O)O"))));
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C[C@@](O)(CC)*", "OC=O"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C[C@@](O)(CC)C(=O)O"))));
        //without saturation, the centre has an open valence and loses its configuration
        tmpFragmenter.setRulesSetting("[C:1]-[$(C(=O)[OH]):2]>>[*:1].[*:2]");
        tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.NO_SATURATION);
        for (IAtomContainer tmpFragment : tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C[C@](O)(CC)C(=O)O"))) {
            Assertions.assertFalse(tmpFragment.stereoElements().iterator().hasNext());
        }
        //the rule replaces the implicit hydrogen atom of the centre by a chlorine atom, which takes its position
        tmpFragmenter.setRulesSetting("[CH1;$(C[OH]):1][H]>>[C:1]Cl");
        tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.HYDROGEN_SATURATION);
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C[C@](Cl)(O)CC"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C[C@]([H])(O)CC"))));
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C[C@@](Cl)(O)CC"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C[C@@H](O)CC"))));
        //a centre that had a hydrogen atom ends up with two of them and loses its configuration without exception
        tmpFragmenter.setRulesSetting("[C:1]-[$(C(=O)[OH]):2]>>[*:1].[*:2]");
        tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.HYDROGEN_SATURATION);
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("CCO", "OC=O"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C[C@H](O)C(=O)O"))));
    }
    //
    /**
     * Tests stereo double bonds at a cleavage site: if the referenced substituent is cleaved off, the other substituent
     * on this end is referenced with the inverted configuration; if no other substituent is left, the element is
     * dropped.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void borderDoubleBondTest() throws Exception {
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        tmpFragmenter.setRulesSetting("[C:1]-[$(C(=O)[OH]):2]>>[*:1].[*:2]");
        //2-methylbut-2-enoic acids, the parsed element refers to the carboxyl group, which is cleaved off
        for (String tmpSmiles : new String[] {"C/C=C(/C(=O)O)C", "C/C=C(\\C(=O)O)C"}) {
            //the parent SMILES code with the carboxyl group replaced by a hydrogen atom at the same position
            Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles(tmpSmiles.replace("C(=O)O", "[H]"), "OC=O"),
                    FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles(tmpSmiles))), tmpSmiles);
        }
        //cross-check: the carboxyl group trans to the methyl group of the other end means cis-but-2-ene
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C/C=C\\C", "OC=O"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C/C=C(/C(=O)O)C"))));
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C/C=C/C", "OC=O"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C/C=C(\\C(=O)O)C"))));
        //crotonic acid: the end becomes =CH2, the element is dropped
        List<IAtomContainer> tmpFragments = tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C/C=C/C(=O)O"));
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C=CC", "OC=O"), FragmenterTestUtil.fragmentSmiles(tmpFragments));
        for (IAtomContainer tmpFragment : tmpFragments) {
            Assertions.assertFalse(tmpFragment.stereoElements().iterator().hasNext());
        }
        //the rule replaces the carboxyl group by a dummy atom, which is referenced with the same configuration
        tmpFragmenter.setRulesSetting("[C:1]-[$(C(=O)[OH]):2]>>[*:1]*.[*:2]");
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C/C=C(/*)C", "OC=O"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C/C=C(/C(=O)O)C"))));
        //without saturation, the element at the cleavage site is dropped
        tmpFragmenter.setRulesSetting("[C:1]-[$(C(=O)[OH]):2]>>[*:1].[*:2]");
        tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.NO_SATURATION);
        for (IAtomContainer tmpFragment : tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C/C=C(/C(=O)O)C"))) {
            Assertions.assertFalse(tmpFragment.stereoElements().iterator().hasNext());
        }
    }
    //
    /**
     * Tests that stereo elements that are no longer stereogenic in a fragment are dropped, so that both enantiomers
     * of the parent give the same achiral fragment, and that the configuration set by the right side of a rule is
     * applied.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void lostStereogenicityAndRuleStereoTest() throws Exception {
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        tmpFragmenter.setRulesSetting("[C:1]-[$(C(=O)[OH]):2]>>[*:1].[*:2] carboxylic acid");
        String[][] tmpEnantiomersAndFragments = new String[][] {
                //citramalic acid: both carboxyl groups are cleaved off, the centre gets a hydrogen atom and two methyl groups
                {"C[C@](O)(CC(=O)O)C(=O)O", "C[C@@](O)(CC(=O)O)C(=O)O", "CC(C)O"},
                //completely contained centre that gets two ethyl groups
                {"CC[C@](C)(O)CCC(=O)O", "CC[C@@](C)(O)CCC(=O)O", "CCC(C)(O)CC"},
                //double bond whose end gets two methyl groups
                {"C/C(CC(=O)O)=C/C", "C/C(CC(=O)O)=C\\C", "CC(C)=CC"}};
        for (String[] tmpCase : tmpEnantiomersAndFragments) {
            List<IAtomContainer> tmpFragmentsOfFirst = tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles(tmpCase[0]));
            List<IAtomContainer> tmpFragmentsOfSecond = tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles(tmpCase[1]));
            Assertions.assertEquals(FragmenterTestUtil.fragmentSmiles(tmpFragmentsOfFirst), FragmenterTestUtil.fragmentSmiles(tmpFragmentsOfSecond), tmpCase[0]);
            Assertions.assertTrue(FragmenterTestUtil.fragmentSmiles(tmpFragmentsOfFirst).contains(FragmenterTestUtil.normalisedSmiles(tmpCase[2]).getFirst()), tmpCase[0]);
            for (IAtomContainer tmpFragment : tmpFragmentsOfFirst) {
                Assertions.assertFalse(tmpFragment.stereoElements().iterator().hasNext(), tmpCase[0]);
            }
        }
        //the right side of a rule sets the configuration of a double bond, also if it had another one before
        tmpFragmenter.setRulesSetting("[CH3:1][CH:2]=[CH:3][CH3:4]>>[CH3:1]/[CH:2]=[CH:3]/[CH3:4] to E");
        for (String tmpSmiles : new String[] {"CC=CC", "C/C=C\\C", "C/C=C/C"}) {
            Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C/C=C/C"),
                    FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles(tmpSmiles))), tmpSmiles);
        }
    }
    //
    /**
     * Tests that the fragments depend neither on the input atom and bond order nor on the Kekulé structure of the
     * input, for rules whose sites overlap, rules that cleave aromatic bonds, and molecules with stereochemistry. The
     * last case are two sites that are mirror images in a meso compound, where only one can be transformed.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void atomOrderAndKekuleStructureIndependenceTest() throws Exception {
        String[][] tmpRulesAndMolecules = new String[][] {
                {"[c:1]:[c:2]>>[c:1].[c:2]", "CC1=CC=CN=C1", "CC=1C=CC=NC1"},
                {"[c:1]:[c:2]>>[c:1].[c:2]", "CC1=NC2=CC=CC=C2C=C1", "CC=1N=C2C=CC=CC2=CC1"},
                {"[c:1]:[n:2]>>[c:1]*.*[n:2]", "CC1=NC2=CC=CC=C2C=C1", "CC=1N=C2C=CC=CC2=CC1"},
                //rules that set the order of aromatic bonds
                {"[c:1]:[c:2]>>[C:1]-[C:2]", "C1=CC=CC=C1", "C=1C=CC=CC1"},
                {"[cH0:1]:[cH:2]>>[C:1]-[C:2]", "CC1=CC=CC=C1", "CC=1C=CC=CC1"},
                {"[c:1]:[c:2]>>[C:1]-[C:2]", "CC1=NC2=CC=CC=C2C=C1", "CC=1N=C2C=CC=CC2=CC1"},
                {"[c:1]:[c:2]>>[C:1]=[C:2]", "CC1=NC2=CC=CC=C2C=C1", "CC=1N=C2C=CC=CC2=CC1"},
                {"[c:1]:[n:2]>>[C:1]-[N:2]", "CC1=CC=CN=C1", "CC=1C=CC=NC1"},
                {"[C:1]-!@[C:2]>>[C:1].[C:2]", "CC(C)CC(C)C(C)CCC(C)(C)C"},
                {"[C:1]-!@[*:2]>>[C:1].[*:2]", "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O"},
                {SmirksFragmenterTest.ESTER + ">>[*:1].[*:2]\n" + SmirksFragmenterTest.ETHER + ">>[*:1].[*:2]",
                        "OC[C@H]1O[C@@H](OC(C)=O)[C@H](O)[C@@H](O)[C@@H]1O"},
                {"[C:1]-[O:2]>>[C:1].[O:2]", "C/C=C/C=C\\CC(=O)OC/C=C/C"},
                //meso-pentane-2,4-diol: the two bonds of the middle carbon atom are mirror images
                {"[CH2:1]-[C:2]>>[C:1]*.*[C:2]", "C[C@H](O)C[C@H](O)C"}};
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        Random tmpRandom = new Random(42L);
        for (String[] tmpCase : tmpRulesAndMolecules) {
            tmpFragmenter.setRulesSetting(tmpCase[0]);
            List<IAtomContainer> tmpMolecules = new ArrayList<>();
            for (int i = 1; i < tmpCase.length; i++) {
                IAtomContainer tmpMolecule = this.smilesParser.parseSmiles(tmpCase[i]);
                tmpMolecules.add(tmpMolecule);
                for (int j = 0; j < 8; j++) {
                    tmpMolecules.add(FragmenterTestUtil.permuteAtoms(tmpMolecule, tmpRandom));
                }
            }
            if (tmpCase.length > 2) {
                //sanity check: the same molecule with different bond orders
                Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles(tmpCase[1]), FragmenterTestUtil.normalisedSmiles(tmpCase[2]));
                Assertions.assertTrue(SmirksFragmenterTest.hasDifferentBondOrders(tmpMolecules.getFirst(), tmpMolecules.get(9)));
            }
            for (boolean tmpIsRepeated : new boolean[] {true, false}) {
                tmpFragmenter.setApplyRulesRepeatedlySetting(tmpIsRepeated);
                for (IMoleculeFragmenter.FragmentSaturationOption tmpOption : IMoleculeFragmenter.FragmentSaturationOption.values()) {
                    tmpFragmenter.setFragmentSaturationSetting(tmpOption);
                    List<String> tmpExpected = FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(tmpMolecules.getFirst()));
                    for (IAtomContainer tmpMolecule : tmpMolecules) {
                        Assertions.assertEquals(tmpExpected, FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(tmpMolecule)),
                                tmpCase[0] + " " + tmpCase[1] + " " + tmpIsRepeated + " " + tmpOption);
                    }
                }
            }
        }
    }
    //
    /**
     * Tests that a rule set that does not terminate, a rule with too many mappings, and a rule that adds atoms
     * endlessly make the fragmentation of the molecule fail with an exception that names the rule, in reasonable time.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void guardTest() throws Exception {
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        IAtomContainer tmpEthanol = this.smilesParser.parseSmiles("CCO");
        //two rules that undo each other
        tmpFragmenter.setRulesSetting("[O:1]>>[N:1] O to N\n[N:1]>>[O:1] N to O");
        IllegalArgumentException tmpException = Assertions.assertTimeoutPreemptively(Duration.ofSeconds(60),
                () -> Assertions.assertThrows(IllegalArgumentException.class, () -> tmpFragmenter.fragmentMolecule(tmpEthanol)));
        Assertions.assertTrue(tmpException.getMessage().contains("\"O to N\", \"N to O\""), tmpException.getMessage());
        Assertions.assertTrue(tmpException.getMessage().contains(String.valueOf(SmirksFragmenter.MAXIMUM_NUMBER_OF_PASSES)), tmpException.getMessage());
        //applied once, the same rules terminate
        tmpFragmenter.setApplyRulesRepeatedlySetting(false);
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("CCO"), FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(tmpEthanol)));
        tmpFragmenter.setApplyRulesRepeatedlySetting(true);
        //a rule that attaches a methyl group to every carbon atom
        tmpFragmenter.setRulesSetting("[C:1]>>[C:1]C growth");
        tmpException = Assertions.assertTimeoutPreemptively(Duration.ofSeconds(60),
                () -> Assertions.assertThrows(IllegalArgumentException.class, () -> tmpFragmenter.fragmentMolecule(tmpEthanol)));
        Assertions.assertTrue(tmpException.getMessage().contains("\"growth\"") && tmpException.getMessage().contains("larger than"),
                tmpException.getMessage());
        //any two carbon atoms, i.e. n * (n - 1) mappings for n carbon atoms
        tmpFragmenter.setRulesSetting("[C:1].[C:2]>>[C:1].[C:2] any two carbon atoms");
        //159600 mappings
        Assertions.assertTrue(400 * 399 > SmirksFragmenter.MAXIMUM_NUMBER_OF_MAPPINGS_PER_RULE);
        IAtomContainer tmpLargeMolecule = this.smilesParser.parseSmiles("C".repeat(400));
        tmpException = Assertions.assertTimeoutPreemptively(Duration.ofSeconds(60),
                () -> Assertions.assertThrows(IllegalArgumentException.class, () -> tmpFragmenter.fragmentMolecule(tmpLargeMolecule)));
        Assertions.assertTrue(tmpException.getMessage().contains("\"any two carbon atoms\""), tmpException.getMessage());
        Assertions.assertTrue(tmpException.getMessage().contains(String.valueOf(SmirksFragmenter.MAXIMUM_NUMBER_OF_MAPPINGS_PER_RULE)), tmpException.getMessage());
        //9900 mappings are fine, and the fragmenter is still usable afterwards
        Assertions.assertEquals(1, tmpFragmenter.fragmentMolecule(this.smilesParser.parseSmiles("C".repeat(100))).size());
    }
    //
    /**
     * Tests that invalid rules are rejected without changing the setting.
     */
    @Test
    public void invalidRulesTest() {
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        String tmpValidRules = SmirksFragmenterTest.AMIDE + ">>[*:1].[*:2] amide";
        tmpFragmenter.setRulesSetting(tmpValidRules);
        for (String tmpInvalidRules : new String[] {
                tmpValidRules + "\n[C:1]>>[C:1", "CO no reaction", "[C:1][O:2]", "[", "[C:1]>>[", ">>C",
                "[C:1][C:1]>>[C:1] duplicate atom map", "[C@:1]([H])(F)(Cl)Br>>[C@@:1]([H])(F)(Cl)Br"}) {
            Assertions.assertThrows(IllegalArgumentException.class, () -> tmpFragmenter.setRulesSetting(tmpInvalidRules), tmpInvalidRules);
        }
        Assertions.assertThrows(NullPointerException.class, () -> tmpFragmenter.setRulesSetting(null));
        Assertions.assertEquals(tmpValidRules, tmpFragmenter.getRulesSetting());
    }
    //
    /**
     * Tests that a copy has the same settings, produces the same fragments, and is independent of the original, and
     * that changed rules are compiled again.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void copyTest() throws Exception {
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        tmpFragmenter.setRulesSetting(SmirksFragmenterTest.ESTER + ">>[*:1].[*:2] ester\n" + SmirksFragmenterTest.ETHER + ">>[*:1].[*:2] ether");
        tmpFragmenter.setApplyRulesRepeatedlySetting(false);
        tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.NO_SATURATION);
        IAtomContainer tmpMolecule = this.smilesParser.parseSmiles("CC(=O)OCCOC");
        List<String> tmpOriginalResult = FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(tmpMolecule));
        SmirksFragmenter tmpCopy = (SmirksFragmenter) tmpFragmenter.copy();
        Assertions.assertEquals(tmpFragmenter.getRulesSetting(), tmpCopy.getRulesSetting());
        Assertions.assertEquals(tmpFragmenter.getApplyRulesRepeatedlySetting(), tmpCopy.getApplyRulesRepeatedlySetting());
        Assertions.assertEquals(tmpFragmenter.getFragmentSaturationSetting(), tmpCopy.getFragmentSaturationSetting());
        Assertions.assertEquals(tmpOriginalResult, FragmenterTestUtil.fragmentSmiles(tmpCopy.fragmentMolecule(tmpMolecule)));
        //changing the original does not change the copy, and the original compiles its changed rules
        tmpFragmenter.setRulesSetting(SmirksFragmenterTest.ESTER + ">>[*:1].[*:2] ester");
        Assertions.assertEquals(2, tmpFragmenter.fragmentMolecule(tmpMolecule).size());
        Assertions.assertEquals(tmpOriginalResult.size(), tmpCopy.fragmentMolecule(tmpMolecule).size());
        Assertions.assertEquals(tmpOriginalResult, FragmenterTestUtil.fragmentSmiles(tmpCopy.fragmentMolecule(tmpMolecule)));
    }
    //
    /**
     * Tests that the default settings are restored.
     */
    @Test
    public void restoreDefaultSettingsTest() {
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        tmpFragmenter.setRulesSetting(SmirksFragmenterTest.AMIDE + ">>[*:1].[*:2]");
        tmpFragmenter.setApplyRulesRepeatedlySetting(false);
        tmpFragmenter.setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption.NO_SATURATION);
        tmpFragmenter.restoreDefaultSettings();
        Assertions.assertEquals(SmirksFragmenter.RULES_SETTING_DEFAULT, tmpFragmenter.getRulesSetting());
        Assertions.assertEquals(SmirksFragmenter.APPLY_RULES_REPEATEDLY_SETTING_DEFAULT, tmpFragmenter.getApplyRulesRepeatedlySetting());
        Assertions.assertEquals(IMoleculeFragmenter.FRAGMENT_SATURATION_OPTION_DEFAULT, tmpFragmenter.getFragmentSaturationSetting());
    }
    //
    /**
     * Tests the filter and that molecules with unset aromatic bond orders are fragmented like their Kekulé structures.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void filterTest() throws Exception {
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        tmpFragmenter.setRulesSetting(SmirksFragmenterTest.AROMATIC_NITROGEN_ALIPHATIC_CARBON + ">>[*:1].[*:2]");
        Assertions.assertTrue(tmpFragmenter.shouldBeFiltered(null));
        Assertions.assertTrue(tmpFragmenter.shouldBeFiltered(SilentChemObjectBuilder.getInstance().newAtomContainer()));
        Assertions.assertFalse(tmpFragmenter.shouldBePreprocessed(this.smilesParser.parseSmiles("CCO")));
        SmilesParser tmpNonKekulisingParser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        tmpNonKekulisingParser.kekulise(false);
        IAtomContainer tmpNotKekulizable = tmpNonKekulisingParser.parseSmiles("c1ccnc1");
        Assertions.assertTrue(tmpFragmenter.shouldBeFiltered(tmpNotKekulizable));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpFragmenter.fragmentMolecule(tmpNotKekulizable));
        IAtomContainer tmpUnsetBondOrders = tmpNonKekulisingParser.parseSmiles("Cn1cccc1");
        Assertions.assertTrue(tmpFragmenter.canBeFragmented(tmpUnsetBondOrders));
        Assertions.assertEquals(FragmenterTestUtil.normalisedSmiles("C", "c1cc[nH]c1"),
                FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(tmpUnsetBondOrders)));
    }
    //
    /**
     * Tests that the fragments of a natural product, with hydrogen atoms or dummy atoms at the attachment points, can
     * be written as SMILES codes, parsed again, and passed to the fragmenter again, as in a pipeline.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void fragmentRoundTripTest() throws Exception {
        //CNP0151033, see ErtlFunctionalGroupsFinderFragmenterTest
        IAtomContainer tmpMolecule = this.smilesParser.parseSmiles(
                "O=C(OC1C(OCC2=COC(OC(=O)CC(C)C)C3C2CC(O)C3(O)COC(=O)C)OC(CO)C(O)C1O)C=CC4=CC=C(O)C=C4");
        SmirksFragmenter tmpFragmenter = new SmirksFragmenter();
        for (String tmpRightSide : new String[] {">>[*:1].[*:2]", ">>[*:1]-*.*-[*:2]"}) {
            tmpFragmenter.setRulesSetting(SmirksFragmenterTest.ESTER + tmpRightSide + "\n" + SmirksFragmenterTest.ETHER + tmpRightSide
                    + "\n[C;!$(C(=*)=*):1]=!@[C;!$(C(=*)=*):2]" + tmpRightSide.replace("-", "="));
            List<IAtomContainer> tmpFragments = tmpFragmenter.fragmentMolecule(tmpMolecule);
            Assertions.assertTrue(tmpFragments.size() > 5, tmpRightSide);
            FragmenterTestUtil.assertRoundTrip(tmpFragments);
            for (IAtomContainer tmpFragment : tmpFragments) {
                String tmpSmiles = ChemUtil.createUniqueSmiles(tmpFragment, true);
                IAtomContainer tmpReparsedFragment = ChemUtil.parseSmilesToAtomContainer(tmpSmiles);
                Assertions.assertTrue(tmpFragmenter.canBeFragmented(tmpReparsedFragment), tmpSmiles);
                //the fragments are not cleaved further
                Assertions.assertEquals(List.of(tmpSmiles), FragmenterTestUtil.fragmentSmiles(tmpFragmenter.fragmentMolecule(tmpReparsedFragment)));
            }
        }
    }
    //
    //<editor-fold desc="Private static methods">
    /**
     * Checks whether two molecules with the same atom order have different bond orders.
     *
     * @param aMolecule the first molecule
     * @param anotherMolecule the second molecule
     * @return true if a bond of the first molecule has another order in the second one or does not exist there
     */
    private static boolean hasDifferentBondOrders(IAtomContainer aMolecule, IAtomContainer anotherMolecule) {
        for (IBond tmpBond : aMolecule.bonds()) {
            IBond tmpOtherBond = anotherMolecule.getBond(anotherMolecule.getAtom(tmpBond.getBegin().getIndex()),
                    anotherMolecule.getAtom(tmpBond.getEnd().getIndex()));
            if (tmpOtherBond == null || tmpOtherBond.getOrder() != tmpBond.getOrder()) {
                return true;
            }
        }
        return false;
    }
    //</editor-fold>
}
