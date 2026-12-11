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

import de.unijena.cheminf.mortar.model.util.ChemUtil;

import org.openscience.cdk.aromaticity.Kekulization;
import org.openscience.cdk.atomtype.CDKAtomTypeMatcher;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IAtomType;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.tools.CDKHydrogenAdder;
import org.openscience.cdk.tools.manipulator.AtomTypeManipulator;

import java.util.Objects;

/**
 * Validity check of the scaffolds of the scaffold graph (see {@link ScaffoldTreeBuilder} and
 * {@link ScaffoldNetworkBuilder}), which leave out invalid scaffolds: a scaffold is valid if its unique SMILES can be
 * parsed, its aromatic system can be kekulized and no atom has an open valence, i.e. an unpaired electron or fewer
 * hydrogens than its atom type demands. The check guards against defects of the scaffold generator such as the one that
 * {@link CorrectedScaffoldGenerator} corrects ("[N]1CCCCC1" instead of "N1CCCCC1"); with the correction, no scaffold of
 * the tutorial data set is invalid. Atoms that the CDK cannot type (atom type "X") cannot be checked for open valences
 * and are accepted.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ScaffoldValidity {
    //<editor-fold desc="private constructor" defaultstate="collapsed">
    /**
     * Private parameter-less constructor.
     * Introduced because javadoc build complained about classes without declared default constructor.
     */
    private ScaffoldValidity() {
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Returns whether the given scaffold is valid, see the class description.
     *
     * @param aSmiles unique SMILES of the scaffold
     * @return true if the SMILES can be parsed and kekulized and no atom has an open valence
     * @throws NullPointerException if the SMILES is null
     */
    public static boolean isValid(String aSmiles) throws NullPointerException {
        Objects.requireNonNull(aSmiles, "aSmiles is null");
        IAtomContainer tmpMolecule;
        try {
            //without kekulization, so that its failure is detected here
            tmpMolecule = ChemUtil.parseSmilesToAtomContainer(aSmiles, false, false);
            Kekulization.kekulize(tmpMolecule);
        } catch (CDKException anException) {
            return false;
        }
        return !ScaffoldValidity.hasOpenValence(tmpMolecule);
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Returns whether an atom has an unpaired electron or fewer implicit hydrogens than its atom type demands. The atom
     * types are perceived on a copy whose implicit hydrogen counts are unset, so that the demanded number follows from
     * the neighbours and bonds only.
     *
     * @param aKekulizedMolecule kekulized structure (IS NOT CHANGED)
     * @return true if an atom has an open valence
     */
    private static boolean hasOpenValence(IAtomContainer aKekulizedMolecule) {
        if (aKekulizedMolecule.getSingleElectronCount() > 0) {
            return true;
        }
        IAtomContainer tmpCopy;
        try {
            tmpCopy = aKekulizedMolecule.clone();
        } catch (CloneNotSupportedException anException) {
            //cannot happen for the CDK atom containers
            return false;
        }
        CDKAtomTypeMatcher tmpMatcher = CDKAtomTypeMatcher.getInstance(SilentChemObjectBuilder.getInstance());
        CDKHydrogenAdder tmpAdder = CDKHydrogenAdder.getInstance(SilentChemObjectBuilder.getInstance());
        for (IAtom tmpAtom : tmpCopy.atoms()) {
            tmpAtom.setImplicitHydrogenCount(null);
        }
        for (int i = 0; i < tmpCopy.getAtomCount(); i++) {
            IAtom tmpAtom = tmpCopy.getAtom(i);
            try {
                IAtomType tmpType = tmpMatcher.findMatchingAtomType(tmpCopy, tmpAtom);
                //an untyped atom cannot be checked
                if (tmpType == null || "X".equals(tmpType.getAtomTypeName())) {
                    continue;
                }
                AtomTypeManipulator.configure(tmpAtom, tmpType);
                tmpAdder.addImplicitHydrogens(tmpCopy, tmpAtom);
            } catch (CDKException anException) {
                continue;
            }
            Integer tmpDemanded = tmpAtom.getImplicitHydrogenCount();
            Integer tmpGiven = aKekulizedMolecule.getAtom(i).getImplicitHydrogenCount();
            if (tmpDemanded != null && tmpDemanded > (tmpGiven == null ? 0 : tmpGiven)) {
                return true;
            }
        }
        return false;
    }
    //</editor-fold>
}
