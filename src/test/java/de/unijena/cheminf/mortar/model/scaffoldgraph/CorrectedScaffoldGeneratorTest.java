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

import de.unijena.cheminf.mortar.model.fragmentation.algorithm.IMoleculeFragmenter;
import de.unijena.cheminf.mortar.model.fragmentation.algorithm.ScaffoldGeneratorFragmenter;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmiFlavor;
import org.openscience.cdk.smiles.SmilesGenerator;
import org.openscience.cdk.smiles.SmilesParser;
import org.openscience.cdk.tools.manipulator.AtomContainerManipulator;
import org.openscience.cdk.tools.scaffold.ScaffoldGenerator;

import java.util.ArrayList;
import java.util.List;
import java.util.Locale;

/**
 * Tests the correction of the scaffold generator for amide-type nitrogen atoms (see {@link CorrectedScaffoldGenerator}):
 * the original generator of the CDK returns these nitrogen atoms without hydrogen, the corrected one with hydrogen, and
 * both agree for pyrrole-type nitrogen atoms, which a reset of all hybridisations would break. The tests of the original
 * generator document the defect of cdk-scaffold (checked with version 2.14); they fail by design once cdk-scaffold is
 * corrected, which is the signal to remove {@link CorrectedScaffoldGenerator} and these assertions.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
class CorrectedScaffoldGeneratorTest {
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    CorrectedScaffoldGeneratorTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Tests the parent scaffold of N-benzoylpiperidine: removing the benzene ring makes the carbonyl group a side chain,
     * and the original generator leaves the piperidine nitrogen without hydrogen ("[N]1CCCCC1"), which the validity check
     * reports as open valence; the corrected generator returns piperidine.
     *
     * @throws Exception if a structure cannot be parsed or processed
     */
    @Test
    void testParentScaffoldOfAmide() throws Exception {
        String tmpSmiles = "O=C(N1CCCCC1)c1ccccc1";
        List<String> tmpOriginal = CorrectedScaffoldGeneratorTest.getTree(new ScaffoldGenerator(), tmpSmiles);
        List<String> tmpCorrected = CorrectedScaffoldGeneratorTest.getTree(new CorrectedScaffoldGenerator(), tmpSmiles);
        Assertions.assertEquals(2, tmpOriginal.size());
        Assertions.assertEquals("[N]1CCCCC1", tmpOriginal.get(1));
        Assertions.assertFalse(ScaffoldValidity.isValid(tmpOriginal.get(1)));
        Assertions.assertEquals(List.of(tmpOriginal.getFirst(), "N1CCCCC1"), tmpCorrected);
        Assertions.assertTrue(ScaffoldValidity.isValid(tmpCorrected.get(1)));
    }
    //
    /**
     * Tests the scaffold of N-acetylpiperidine with perceived atom types, as the molecules of MORTAR have them after the
     * import: cutting off the acetyl group leaves the nitrogen without hydrogen in the original generator, not in the
     * corrected one.
     *
     * @throws Exception if a structure cannot be parsed or processed
     */
    @Test
    void testScaffoldOfTypedAmide() throws Exception {
        Assertions.assertEquals("[N]1CCCCC1", CorrectedScaffoldGeneratorTest.getScaffold(new ScaffoldGenerator(), "CC(=O)N1CCCCC1"));
        Assertions.assertEquals("N1CCCCC1", CorrectedScaffoldGeneratorTest.getScaffold(new CorrectedScaffoldGenerator(), "CC(=O)N1CCCCC1"));
        //a thioamide-type nitrogen of a thiourea
        Assertions.assertEquals("N1CCCCC1", CorrectedScaffoldGeneratorTest.getScaffold(new CorrectedScaffoldGenerator(), "CNC(=S)N1CCCCC1"));
    }
    //
    /**
     * Tests that both generators agree where the original one is right: nitrogen atoms of imidazole and purine that
     * lose a benzyl group, an N-methyl piperidine, and a molecule without amide; all scaffolds are valid.
     *
     * @throws Exception if a structure cannot be parsed or processed
     */
    @Test
    void testNoChangeWithoutAmideNitrogen() throws Exception {
        for (String tmpSmiles : List.of("c1ccc(Cn2ccnc2)cc1", "c1ccc(Cn2cnc3cncnc32)cc1", "CN1CCC(Cc2ccccc2)CC1", "c1ccc(-c2ccccc2)cc1")) {
            List<String> tmpOriginal = CorrectedScaffoldGeneratorTest.getTree(new ScaffoldGenerator(), tmpSmiles);
            List<String> tmpCorrected = CorrectedScaffoldGeneratorTest.getTree(new CorrectedScaffoldGenerator(), tmpSmiles);
            Assertions.assertEquals(tmpOriginal, tmpCorrected, tmpSmiles);
            for (String tmpScaffold : tmpCorrected) {
                Assertions.assertTrue(ScaffoldValidity.isValid(tmpScaffold), tmpSmiles + " -> " + tmpScaffold);
            }
        }
    }
    //
    /**
     * Tests that the aromaticity model of the corrected generator is the one of the "Scaffold Generator" fragmenter in
     * its default settings (electron donation model of the CDK atom types, CDK aromatic set), so that its scaffolds
     * equal the fragments of the fragmenter apart from the correction; fails if the defaults of the fragmenter change.
     */
    @Test
    void testAromaticityModelOfFragmenterDefaults() {
        Assertions.assertEquals(IMoleculeFragmenter.ElectronDonationModelOption.CDK, ScaffoldGeneratorFragmenter.Electron_Donation_MODEL_OPTION_DEFAULT);
        Assertions.assertEquals(IMoleculeFragmenter.CycleFinderOption.CDK_AROMATIC_SET, ScaffoldGeneratorFragmenter.CYCLE_FINDER_OPTION_DEFAULT);
        Assertions.assertNotNull(CorrectedScaffoldGenerator.createAromaticityModel());
    }
    //
    /**
     * Returns the scaffold and parent scaffolds of the given molecule with perceived atom types as unique SMILES.
     *
     * @param aGenerator scaffold generator
     * @param aSmiles SMILES of the molecule
     * @return unique SMILES of the scaffolds
     * @throws Exception if the structure cannot be parsed or processed
     */
    private static List<String> getTree(ScaffoldGenerator aGenerator, String aSmiles) throws Exception {
        List<String> tmpSmilesList = new ArrayList<>();
        for (IAtomContainer tmpScaffold : aGenerator.applySchuffenhauerRules(CorrectedScaffoldGeneratorTest.parseTyped(aSmiles))) {
            tmpSmilesList.add(new SmilesGenerator(SmiFlavor.Unique).create(tmpScaffold));
        }
        return tmpSmilesList;
    }
    //
    /**
     * Returns the scaffold of the given molecule with perceived atom types as unique SMILES.
     *
     * @param aGenerator scaffold generator
     * @param aSmiles SMILES of the molecule
     * @return unique SMILES of the scaffold
     * @throws Exception if the structure cannot be parsed or processed
     */
    private static String getScaffold(ScaffoldGenerator aGenerator, String aSmiles) throws Exception {
        return new SmilesGenerator(SmiFlavor.Unique).create(aGenerator.getScaffold(CorrectedScaffoldGeneratorTest.parseTyped(aSmiles), true));
    }
    //
    /**
     * Parses the given SMILES and perceives the atom types, like the import of MORTAR.
     *
     * @param aSmiles SMILES
     * @return molecule with atom types
     * @throws Exception if the SMILES cannot be parsed or typed
     */
    private static IAtomContainer parseTyped(String aSmiles) throws Exception {
        IAtomContainer tmpMolecule = new SmilesParser(SilentChemObjectBuilder.getInstance()).parseSmiles(aSmiles);
        AtomContainerManipulator.percieveAtomTypesAndConfigureAtoms(tmpMolecule);
        return tmpMolecule;
    }
}
