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

import de.unijena.cheminf.mortar.model.util.ChemUtil;

import org.junit.jupiter.api.Assertions;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IStereoElement;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smarts.SmartsPattern;
import org.openscience.cdk.smiles.SmiFlavor;
import org.openscience.cdk.smiles.SmilesGenerator;
import org.openscience.cdk.smiles.SmilesParser;
import org.openscience.cdk.tools.manipulator.AtomContainerManipulator;

import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;

/**
 * Helper methods shared by the tests of the fragmenters that work with user-defined patterns, i.e. of
 * {@link SmartsFragmenter} and {@link SmirksFragmenter}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
final class FragmenterTestUtil {
    /**
     * SMILES parser that assigns a Kekulé structure and keeps the aromaticity flags of aromatic SMILES.
     */
    static final SmilesParser SMILES_PARSER = new SmilesParser(SilentChemObjectBuilder.getInstance());
    //
    /**
     * Private constructor, this class only has static methods.
     */
    private FragmenterTestUtil() {
    }
    //
    /**
     * Creates the unique SMILES code with stereochemistry that MORTAR uses to identify fragments.
     *
     * @param aMolecule the molecule
     * @return unique SMILES code
     */
    static String createSmiles(IAtomContainer aMolecule) {
        return ChemUtil.createUniqueSmiles(aMolecule, true);
    }
    //
    /**
     * Returns the sorted unique SMILES codes of the given fragments.
     *
     * @param aFragmentList fragments
     * @return sorted SMILES codes
     */
    static List<String> fragmentSmiles(List<IAtomContainer> aFragmentList) {
        List<String> tmpSmilesList = new ArrayList<>(aFragmentList.size());
        for (IAtomContainer tmpFragment : aFragmentList) {
            tmpSmilesList.add(FragmenterTestUtil.createSmiles(tmpFragment));
        }
        Collections.sort(tmpSmilesList);
        return tmpSmilesList;
    }
    //
    /**
     * Returns the sorted unique SMILES codes of copies of the given fragments whose explicit hydrogen atoms are made
     * implicit, without parsing the SMILES codes again, so that the bond orders and aromaticity flags of the fragments
     * are compared as they are, also for fragments with open valences. Used to compare the fragments of molecules with
     * explicit hydrogen atoms with those of the same molecules with implicit ones.
     *
     * @param aFragmentList fragments
     * @return sorted SMILES codes
     * @throws Exception if a fragment cannot be cloned
     */
    static List<String> hydrogenSuppressedSmiles(List<IAtomContainer> aFragmentList) throws Exception {
        List<IAtomContainer> tmpSuppressedFragments = new ArrayList<>(aFragmentList.size());
        for (IAtomContainer tmpFragment : aFragmentList) {
            tmpSuppressedFragments.add(AtomContainerManipulator.suppressHydrogens(tmpFragment.clone()));
        }
        return FragmenterTestUtil.fragmentSmiles(tmpSuppressedFragments);
    }
    //
    /**
     * Parses the given SMILES codes, makes explicit hydrogen atoms implicit, applies the Daylight aromaticity model as
     * the fragmenter does, and returns their sorted unique SMILES codes.
     *
     * @param aSmilesCodes SMILES codes
     * @return sorted unique SMILES codes
     * @throws Exception if a SMILES code cannot be parsed
     */
    static List<String> normalisedSmiles(String... aSmilesCodes) throws Exception {
        List<String> tmpSmilesList = new ArrayList<>(aSmilesCodes.length);
        for (String tmpSmiles : aSmilesCodes) {
            //explicit hydrogen atoms become implicit ones, the CDK adapts the stereo elements accordingly
            IAtomContainer tmpMolecule = AtomContainerManipulator.suppressHydrogens(FragmenterTestUtil.SMILES_PARSER.parseSmiles(tmpSmiles));
            SmartsPattern.prepare(tmpMolecule);
            tmpSmilesList.add(FragmenterTestUtil.createSmiles(tmpMolecule));
        }
        Collections.sort(tmpSmilesList);
        return tmpSmilesList;
    }
    //
    /**
     * Asserts that the unique SMILES code of every given fragment is parsed again to an atom container with the same
     * unique SMILES code, as the fragment data model does it in MORTAR, e.g. for the next step of a pipeline.
     *
     * @param aFragmentList fragments
     * @throws Exception if a SMILES code cannot be parsed
     */
    static void assertRoundTrip(List<IAtomContainer> aFragmentList) throws Exception {
        for (IAtomContainer tmpFragment : aFragmentList) {
            String tmpSmiles = FragmenterTestUtil.createSmiles(tmpFragment);
            Assertions.assertNotNull(tmpSmiles);
            IAtomContainer tmpParsedFragment;
            try {
                tmpParsedFragment = ChemUtil.parseSmilesToAtomContainer(tmpSmiles, true, true);
            } catch (CDKException anException) {
                tmpParsedFragment = ChemUtil.parseSmilesToAtomContainer(tmpSmiles, false, false);
            }
            Assertions.assertEquals(tmpSmiles, FragmenterTestUtil.createSmiles(tmpParsedFragment), tmpSmiles);
        }
    }
    //
    /**
     * Returns the number of implicit hydrogen atoms of the given molecule.
     *
     * @param aMolecule the molecule
     * @return sum of the implicit hydrogen counts
     */
    static int getTotalHydrogenCount(IAtomContainer aMolecule) {
        int tmpCount = 0;
        for (IAtom tmpAtom : aMolecule.atoms()) {
            tmpCount += tmpAtom.getImplicitHydrogenCount();
        }
        return tmpCount;
    }
    //
    /**
     * Returns a copy of the given molecule with randomly permuted atoms and bonds, including its stereo elements.
     *
     * @param aMolecule the molecule
     * @param aRandom random number generator
     * @return permuted copy
     * @throws Exception if an atom cannot be cloned
     */
    static IAtomContainer permuteAtoms(IAtomContainer aMolecule, Random aRandom) throws Exception {
        List<Integer> tmpAtomOrder = new ArrayList<>();
        for (int i = 0; i < aMolecule.getAtomCount(); i++) {
            tmpAtomOrder.add(i);
        }
        Collections.shuffle(tmpAtomOrder, aRandom);
        IAtomContainer tmpPermuted = aMolecule.getBuilder().newAtomContainer();
        Map<IAtom, IAtom> tmpAtomMap = new HashMap<>();
        for (int tmpIndex : tmpAtomOrder) {
            tmpPermuted.addAtom(aMolecule.getAtom(tmpIndex).clone());
            tmpAtomMap.put(aMolecule.getAtom(tmpIndex), tmpPermuted.getAtom(tmpPermuted.getAtomCount() - 1));
        }
        List<IBond> tmpBonds = new ArrayList<>();
        aMolecule.bonds().forEach(tmpBonds::add);
        Collections.shuffle(tmpBonds, aRandom);
        Map<IBond, IBond> tmpBondMap = new HashMap<>();
        for (IBond tmpBond : tmpBonds) {
            IBond tmpNewBond = aMolecule.getBuilder().newInstance(IBond.class,
                    tmpAtomMap.get(tmpBond.getBegin()), tmpAtomMap.get(tmpBond.getEnd()), tmpBond.getOrder());
            tmpNewBond.setIsAromatic(tmpBond.isAromatic());
            tmpPermuted.addBond(tmpNewBond);
            tmpBondMap.put(tmpBond, tmpPermuted.getBond(tmpPermuted.getBondCount() - 1));
        }
        for (IStereoElement tmpStereoElement : aMolecule.stereoElements()) {
            tmpPermuted.addStereoElement(tmpStereoElement.map(tmpAtomMap, tmpBondMap));
        }
        //sanity check
        Assertions.assertEquals(new SmilesGenerator(SmiFlavor.Absolute).create(aMolecule),
                new SmilesGenerator(SmiFlavor.Absolute).create(tmpPermuted));
        return tmpPermuted;
    }
}
