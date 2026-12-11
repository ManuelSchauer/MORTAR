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

import org.openscience.cdk.CDKConstants;
import org.openscience.cdk.aromaticity.Aromaticity;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.graph.Cycles;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IAtomType;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.tools.scaffold.ScaffoldGenerator;

import java.util.Objects;
import java.util.Set;

/**
 * Scaffold generator of the CDK (module cdk-scaffold, checked with version 2.14) with a correction for amide-type
 * nitrogen atoms, used for the scaffold graph. The settings are the defaults of the CDK generator with the aromaticity
 * model of the "Scaffold Generator" fragmenter of MORTAR in its default settings, so that the scaffolds equal its
 * fragments, apart from the correction. The scaffold mode can be chosen (see
 * {@link #CorrectedScaffoldGenerator(ScaffoldModeOption)}); all other settings stay fixed.
 * <p>
 * The defect: when {@code ScaffoldGenerator.getScaffoldInternal} cuts out a scaffold (the scaffold of a molecule and every
 * parent scaffold of the Schuffenhauer rules and of the scaffold network), a nitrogen atom that loses its acyl or
 * thioacyl neighbour (amide, urea, thiourea, carbamate) is returned without hydrogen, e.g. "[N]1CCCCC1" instead of
 * "N1CCCCC1" for the parent scaffold of N-benzoylpiperidine or the scaffold of N-acetylpiperidine. The method calls
 * {@code AtomContainerManipulator.percieveAtomTypesAndConfigureAtoms} on the cut out scaffold without resetting the
 * hybridisation of its atoms, although its comment says that the hybridisation is deleted and determined again. The
 * former amide nitrogen keeps the hybridisation SP2 of its CDK atom type N.amide (or N.thioamide), which is due to the
 * removed carbonyl (or thiocarbonyl) group; with two neighbours and SP2, the atom type matcher assigns the imine type
 * N.sp2, for which the hydrogen adder adds no hydrogen. The scaffold then has an open valence, and its unique SMILES
 * differs from that of the same ring system cut out of another molecule.
 * <p>
 * The correction resets the hybridisation of the atoms with the atom type N.amide or N.thioamide of a copy of the
 * molecule before the scaffold is cut out, so that their type follows from their remaining neighbours. Resetting the
 * hybridisation of all atoms is not enough: pyrrole-type nitrogen atoms of imidazoles and purines that lose a substituent
 * would then be typed as pyridine-type nitrogen atoms and lose their hydrogen instead. The correction changes no
 * scaffold of the tutorial data set of MORTAR; the corrected cases are covered by the tests of this class.
 * <p>
 * The same defect affects the scaffold modes that remove all side chains, i.e. all modes except
 * {@link ScaffoldModeOption#SCAFFOLD}: an atom of the Murcko framework that loses a multiple bond to a removed side chain
 * atom, e.g. the carbonyl carbon atom of a cyclohexanone, keeps its hybridisation SP2 and is returned as a radical
 * ("[CH]1CCCCC1" instead of "C1CCCCC1" for the Murcko framework of cyclohexanone), which {@link ScaffoldValidity} then
 * rejects; the carbonyl carbon atom of a chromone also keeps its aromaticity flag. In these modes, the correction also
 * resets the hybridisation and removes the aromaticity flags (of the atom and its bonds) of the atoms of the Murcko
 * framework of the copy that have a multiple bond to an atom outside of it. In the mode
 * {@link ScaffoldModeOption#BASIC_FRAMEWORK}, it does so as well for the hetero atoms of the framework, which become
 * carbon atoms but would otherwise keep the hybridisation of the hetero atom (e.g. the oxygen atom of a chromone returned
 * as "[C]"), and removes their formal charge, so that a charged nitrogen atom does not become a carbocation ("[c+]"). In
 * the mode {@link ScaffoldModeOption#SCAFFOLD}, the atoms with multiple bonds keep them, so that nothing changes there.
 * <p>
 * This class can be removed once the scaffold generator of the CDK contains the correction. Instances are not
 * thread-safe, like the scaffold generator.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
final class CorrectedScaffoldGenerator extends ScaffoldGenerator {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * CDK atom type names of the amide-type nitrogen atoms whose hybridisation depends on a neighbour.
     */
    private static final Set<String> AMIDE_NITROGEN_ATOM_TYPE_NAMES = Set.of("N.amide", "N.thioamide");
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, creates a generator with the default settings of the CDK and the aromaticity model of the "Scaffold
     * Generator" fragmenter of MORTAR in its default settings.
     */
    CorrectedScaffoldGenerator() {
        this(ScaffoldModeOption.SCAFFOLD);
    }
    //
    /**
     * Constructor, creates a generator with the given scaffold mode and otherwise the default settings of the CDK and the
     * aromaticity model of the "Scaffold Generator" fragmenter of MORTAR in its default settings.
     *
     * @param aScaffoldMode scaffold mode, e.g. {@link ScaffoldModeOption#MURCKO_FRAMEWORK}
     * @throws NullPointerException if the mode is null
     */
    CorrectedScaffoldGenerator(ScaffoldModeOption aScaffoldMode) throws NullPointerException {
        super();
        this.setAromaticityModelSetting(CorrectedScaffoldGenerator.createAromaticityModel());
        this.setScaffoldModeSetting(Objects.requireNonNull(aScaffoldMode, "aScaffoldMode is null"));
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private static methods" defaultstate="collapsed">
    /**
     * Creates the aromaticity model of the "Scaffold Generator" fragmenter of MORTAR in its default settings: the electron
     * donation model of the CDK atom types with the CDK aromatic set as cycle finder.
     *
     * @return new aromaticity model
     */
    static Aromaticity createAromaticityModel() {
        return new Aromaticity(Aromaticity.Model.CDK_AtomTypes, Cycles.cdkAromaticSet());
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Resets the hybridisation of the given atom and removes the aromaticity flags of the atom and its bonds, so that its
     * atom type follows from its remaining neighbours and bond orders, e.g. for the carbonyl carbon atom of a chromone,
     * whose ring is no longer aromatic without the carbonyl group; the aromaticity model is applied again to the scaffold.
     *
     * @param aMolecule molecule of the atom (IS CHANGED)
     * @param anAtom atom (IS CHANGED)
     */
    private static void resetHybridisationAndAromaticity(IAtomContainer aMolecule, IAtom anAtom) {
        anAtom.setHybridization((IAtomType.Hybridization) CDKConstants.UNSET);
        anAtom.setIsAromatic(false);
        for (IBond tmpBond : aMolecule.getConnectedBondsList(anAtom)) {
            tmpBond.setIsAromatic(false);
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="overridden methods" defaultstate="collapsed">
    /**
     * Cuts out the scaffold like the scaffold generator of the CDK, after resetting the hybridisation of the amide-type
     * nitrogen atoms of a copy of the given molecule and, in the modes that remove all side chains, of the framework atoms
     * that lose a multiple bond (see the class description).
     *
     * @param aMolecule molecule whose scaffold is cut out (IS NOT CHANGED)
     * @param anAddImplicitHydrogens true to saturate open valences with hydrogen
     * @param anIsAromaticitySet true to apply the aromaticity model to the scaffold
     * @param anAromaticity aromaticity model
     * @param aScaffoldModeOption scaffold mode
     * @return scaffold
     * @throws CDKException if the atom types or hydrogens cannot be determined
     * @throws CloneNotSupportedException if the molecule cannot be cloned
     */
    @Override
    protected IAtomContainer getScaffoldInternal(IAtomContainer aMolecule, boolean anAddImplicitHydrogens, boolean anIsAromaticitySet,
                                                 Aromaticity anAromaticity, ScaffoldModeOption aScaffoldModeOption)
            throws CDKException, CloneNotSupportedException {
        IAtomContainer tmpCopy = aMolecule.clone();
        for (IAtom tmpAtom : tmpCopy.atoms()) {
            if (tmpAtom.getAtomTypeName() != null && CorrectedScaffoldGenerator.AMIDE_NITROGEN_ATOM_TYPE_NAMES.contains(tmpAtom.getAtomTypeName())) {
                tmpAtom.setHybridization((IAtomType.Hybridization) CDKConstants.UNSET);
            }
        }
        if (aScaffoldModeOption != ScaffoldModeOption.SCAFFOLD) {
            //the framework atoms that lose a multiple bond to a removed side chain atom
            IAtomContainer tmpFramework = this.getMurckoFragment(tmpCopy);
            for (IBond tmpBond : tmpCopy.bonds()) {
                if (tmpBond.getOrder() == null || tmpBond.getOrder() == IBond.Order.SINGLE || tmpBond.getOrder() == IBond.Order.UNSET) {
                    continue;
                }
                boolean tmpIsBeginInFramework = tmpFramework.contains(tmpBond.getBegin());
                boolean tmpIsEndInFramework = tmpFramework.contains(tmpBond.getEnd());
                if (tmpIsBeginInFramework != tmpIsEndInFramework) {
                    CorrectedScaffoldGenerator.resetHybridisationAndAromaticity(tmpCopy, tmpIsBeginInFramework ? tmpBond.getBegin() : tmpBond.getEnd());
                }
            }
            //the hetero atoms that become carbon atoms, without the charge of the hetero atom
            if (aScaffoldModeOption == ScaffoldModeOption.BASIC_FRAMEWORK) {
                for (IAtom tmpAtom : tmpCopy.atoms()) {
                    if (!"C".equals(tmpAtom.getSymbol()) && tmpFramework.contains(tmpAtom)) {
                        CorrectedScaffoldGenerator.resetHybridisationAndAromaticity(tmpCopy, tmpAtom);
                        tmpAtom.setFormalCharge(0);
                    }
                }
            }
        }
        return super.getScaffoldInternal(tmpCopy, anAddImplicitHydrogens, anIsAromaticitySet, anAromaticity, aScaffoldModeOption);
    }
    //</editor-fold>
}
