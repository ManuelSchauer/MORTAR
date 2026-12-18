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

import org.openscience.cdk.CDKConstants;
import org.openscience.cdk.aromaticity.Kekulization;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.graph.GraphUtil;
import org.openscience.cdk.graph.invariant.Canon;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IElement;
import org.openscience.cdk.interfaces.IMolecularFormula;
import org.openscience.cdk.interfaces.ISingleElectron;
import org.openscience.cdk.layout.StructureDiagramGenerator;
import org.openscience.cdk.ringsearch.RingSearch;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmiFlavor;
import org.openscience.cdk.smiles.SmilesGenerator;
import org.openscience.cdk.smiles.SmilesParser;
import org.openscience.cdk.tools.CDKHydrogenAdder;
import org.openscience.cdk.tools.LonePairElectronChecker;
import org.openscience.cdk.tools.manipulator.AtomContainerManipulator;
import org.openscience.cdk.tools.manipulator.MolecularFormulaManipulator;

import javax.vecmath.Point2d;
import javax.vecmath.Point3d;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Chemistry utility.
 *
 * @author Samuel Behr
 * @author Jonas Schaub
 * @version 1.0.0.0
 */
public final class ChemUtil {
    //<editor-fold desc="Public static final class constants">
    /**
     * Maximum number of different tautomers with explicit Hydrogen atoms added to aromatic Nitrogen atoms generated to
     * get a structure that can be kekulized in {@link #fixAromaticNitrogenAndCreateSMILES(IAtomContainer)}.
     */
    public static final int MAX_TAUTOMER_COMBINATIONS = 1000;

    /**
     * Pattern to match both 'n' and '[nH]' in SMILES (but not 'n' in Rn, Sn, In, Cn, Zn, Mn)
     */
    public static final String AROMATIC_N_REGEX = "\\[nH]|(?<!\\[[RSICZM])n";
    //</editor-fold>
    //
    //<editor-fold defaultstate="collapsed" desc="Private static final class constants">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(ChemUtil.class.getName());

    /**
     * Common type of the single and double bonds in rings that are not written with an aromatic symbol, in the
     * comparison of the bonds between classes of atoms in
     * {@link #hasEquivalentAtomsWithDifferentBonds(IAtomContainer, int)}. It differs from the numbers of all written
     * bond types of {@link #getWrittenBondType(IBond, boolean)}.
     */
    private static final int RING_SINGLE_OR_DOUBLE_BOND_TYPE = 7;
    //</editor-fold>
    //
    //<editor-fold desc="Private constructor" defaultstate="collapsed">
    /**
     * Private parameter-less constructor.
     * Introduced because javadoc build complained about classes without declared default constructor.
     */
    private ChemUtil() {
    }
    //</editor-fold>
    //
    //<editor-fold defaultstate="collapsed" desc="Public static methods">
    /**
     * Creates a unique SMILES string out of the given atom container or returns null, if the creation was not possible.
     * If the SMILES could not be created in the first place, it is retried with a kekulized clone of the given atom
     * container. If no Kekulé structure can be assigned, aromatic bonds without bond order are treated as single bonds
     * in the clone, so that the SMILES can still be canonised with stereochemistry. Aromaticity information is encoded
     * in the returned SMILES string, if there is any given. Unique SMILES codes do NOT encode stereochemistry by
     * default! This can be turned on with the second parameter. Atoms that differ only in the orders or aromaticity
     * flags of their bonds do not make the returned SMILES code depend on the order of the atoms and bonds in the given
     * atom container; for the cases in which the SMILES code can still depend on this order, see
     * {@link #createUniqueSmiles(IAtomContainer, boolean, boolean)}.
     *
     * @param anAtomContainer atom container the unique SMILES should be created of
     * @param isStereoChemEncoded whether stereochemistry should be encoded
     * @return unique SMILES of the given atom container or 'null' if no creation was possible
     */
    public static String createUniqueSmiles(IAtomContainer anAtomContainer, boolean isStereoChemEncoded) {
        return ChemUtil.createUniqueSmiles(anAtomContainer, isStereoChemEncoded, true);
    }

    /**
     * Creates a unique SMILES string out of the given atom container or returns null, if the creation was not possible.
     * If the SMILES could not be created in the first place, it is retried with a kekulized clone of the given atom
     * container. If no Kekulé structure can be assigned and aromaticity is encoded, aromatic bonds without bond order
     * are treated as single bonds in the clone, so that the SMILES can still be canonised with stereochemistry. Unique
     * SMILES codes do NOT encode stereochemistry or aromaticity by default! This can be turned on with the parameters.
     * <br>Atoms that differ only in the orders or aromaticity flags of their bonds do not make the returned SMILES code
     * depend on the order of the atoms and bonds in the given atom container, e.g. the two pseudo atoms of the fragment
     * "*C(=*)C(F)(F)F", which would otherwise be written as "*C(=*)C(F)(F)F" or "*=C(*)C(F)(F)F" depending on the atom
     * order (see {@link #createSmilesIndependentOfAtomOrder(IAtomContainer, int)}). This does not hold in two cases, in
     * which the returned SMILES code can still depend on the atom order: stereo marks at centres that are not
     * stereogenic, if stereochemistry is encoded (e.g. "C[C@@H](C)C" and "C[C@H](C)C" for one atom container with
     * permuted atoms), and rings without aromaticity flags (Kekulé structures), if aromaticity is encoded, since their
     * double bonds are written as placed in the given atom container and are not normalised (e.g. "C1=CC=C(C=C1)C" and
     * "C=1C=CC(=CC1)C" for toluene). The given atom container is not altered by this; if needed, the SMILES code is
     * created for a clone of it with sorted atoms.
     *
     * @param anAtomContainer atom container the unique SMILES should be created of
     * @param isStereoChemEncoded whether stereochemistry should be encoded
     * @param isAromaticityEncoded whether aromaticity should be encoded
     * @return unique SMILES of the given atom container or 'null' if no creation was possible
     */
    public static String createUniqueSmiles(IAtomContainer anAtomContainer, boolean isStereoChemEncoded, boolean isAromaticityEncoded) {
        int tmpFlavor = SmiFlavor.Unique;
        if (isAromaticityEncoded) {
            tmpFlavor = tmpFlavor | SmiFlavor.UseAromaticSymbols;
        }
        if (isStereoChemEncoded && anAtomContainer.stereoElements().iterator().hasNext()) {
            tmpFlavor = tmpFlavor | SmiFlavor.Stereo;
        }
        String tmpSmiles = null;
        try {
            try {
                tmpSmiles = ChemUtil.createSmilesIndependentOfAtomOrder(anAtomContainer, tmpFlavor);
            } catch (CDKException anException) {
                String tmpFixedSmiles = ChemUtil.fixAromaticNitrogenAndCreateSMILES(anAtomContainer);
                if (tmpFixedSmiles != null) {
                    IAtomContainer tmpFixedMol = ChemUtil.parseSmilesToAtomContainer(tmpFixedSmiles, true, false);
                    tmpSmiles = ChemUtil.createSmilesIndependentOfAtomOrder(tmpFixedMol, tmpFlavor);
                    ChemUtil.LOGGER.log(Level.INFO, String.format("Added hydrogen atom to aromatic nitrogen atom to produce valid Kekule structure of molecule %s", (String) anAtomContainer.getProperty(Importer.MOLECULE_NAME_PROPERTY_KEY)));
                } else {
                    IAtomContainer tmpAtomContainer = ChemUtil.createCloneWithBondOrders(anAtomContainer, isAromaticityEncoded);
                    tmpSmiles = ChemUtil.createSmilesIndependentOfAtomOrder(tmpAtomContainer, tmpFlavor);
                }
            }
        } catch (CDKException | NullPointerException | IllegalArgumentException | CloneNotSupportedException | ArrayIndexOutOfBoundsException anException){
            ChemUtil.LOGGER.log(Level.SEVERE, String.format("%s; molecule name: %s", anException.toString(), anAtomContainer.getProperty(Importer.MOLECULE_NAME_PROPERTY_KEY)), anException);
        }
        return tmpSmiles;
    }

    /**
     * Returns an IAtomContainer instance which represents the molecule parsed from the SMILES string. Bond types and
     * atom types are assigned to it (the former through kekulization) if required. Aromaticity flags are set only if
     * there is aromaticity information present in the SMILES code, no aromaticity perception is performed here.
     *
     * @param aSmilesCode SMILES representation
     * @param shouldBeKekulized whether explicit bond orders should be assigned or "aromatic bond" can be used if present;
     *                          does not affect aromaticity flags
     * @param shouldAtomTypesBePerceived whether atom types should be perceived and configured
     * @return IAtomContainer atom container of the molecule
     * @throws CDKException if the given SMILES is invalid or if kekulization or atom type matching fails
     */
    public static IAtomContainer parseSmilesToAtomContainer(String aSmilesCode, boolean shouldBeKekulized, boolean shouldAtomTypesBePerceived)
            throws CDKException {
        //no checks because .parseSmiles() checks and throws InvalidSmilesException (subclass of CDKException) if the SMILES cannot be parsed
        IAtomContainer tmpAtomContainer;
        SmilesParser tmpSmiPar = new SmilesParser(SilentChemObjectBuilder.getInstance());
        tmpSmiPar.kekulise(false);
        //throws InvalidSmilesException
        tmpAtomContainer = tmpSmiPar.parseSmiles(aSmilesCode);
        if (shouldBeKekulized) {
            //throws CDKException
            Kekulization.kekulize(tmpAtomContainer);
        }
        if (shouldAtomTypesBePerceived) {
            //throws CDKException
            AtomContainerManipulator.percieveAtomTypesAndConfigureAtoms(tmpAtomContainer);
        }
        return tmpAtomContainer;
    }

    /**
     * Call to {@link #parseSmilesToAtomContainer(String, boolean, boolean)} with kekulization and atom type perception
     * set to true.
     *
     * @param aSmilesCode SMILES representation
     * @return IAtomContainer atom container of the molecule
     * @throws CDKException if the given SMILES is invalid or if kekulization or atom type matching fails
     */
    public static IAtomContainer parseSmilesToAtomContainer(String aSmilesCode) throws CDKException {
        return ChemUtil.parseSmilesToAtomContainer(aSmilesCode, true, true);
    }

    /**
     * Generates the molecular formula of a given atom container.
     *
     * @param anAtomContainer AtomContainer to generate the molecular formula of
     * @return String containing the molecular formula of the given atom container
     * @author Samuel Behr, Jonas Schaub
     */
    public static String generateMolecularFormula(IAtomContainer anAtomContainer) {
        /* the doc of MolecularFormulaManipulator.getMolecularFormula() says "The hydrogens must be implicit." but the
           CDK tests indicate that both implicit and explicit hydrogens are working fine */
        IMolecularFormula tmpMolecularFormula = MolecularFormulaManipulator.getMolecularFormula(anAtomContainer);
        return MolecularFormulaManipulator.getString(tmpMolecularFormula);
    }

    /**
     * Checks whether 3D coordinates are set for all atoms in the given molecule data model.
     *
     * @param aMolecule to check for 3D coordinates
     * @return true if 3D coordinates are set for ALL atoms in the given molecule
     */
    public static boolean has3DCoordinates(MoleculeDataModel aMolecule) {
        IAtomContainer tmpFragment;
        try {
            tmpFragment = aMolecule.getAtomContainer();
        } catch(CDKException anException){
            ChemUtil.LOGGER.log(Level.SEVERE, String.format("%s molecule name: %s", anException.toString(), aMolecule.getName()), anException);
            return false;
        }
        boolean tmpHas3DCoords = true;
        for (IAtom tmpAtom : tmpFragment.atoms()) {
            if (tmpAtom.getPoint3d() == null) {
                tmpHas3DCoords = false;
                break;
            }
        }
        return tmpHas3DCoords;
    }

    /**
     * Checks whether 2D coordinates are set for all atoms in the given molecule data model.
     *
     * @param aMolecule to check for 2D coordinates
     * @return true if 2D coordinates are set for ALL atoms in the given molecule
     */
    public static boolean has2DCoordinates(MoleculeDataModel aMolecule) {
        IAtomContainer tmpFragment;
        try {
            tmpFragment = aMolecule.getAtomContainer();
        } catch(CDKException anException){
            ChemUtil.LOGGER.log(Level.SEVERE, String.format("%s molecule name: %s", anException.toString(), aMolecule.getName()), anException);
            return false;
        }
        boolean tmpHas2DCoords = true;
        for (IAtom tmpAtom : tmpFragment.atoms()) {
            if (tmpAtom.getPoint2d() == null) {
                tmpHas2DCoords = false;
                break;
            }
        }
        return tmpHas2DCoords;
    }

    /**
     * Checks all atoms in all molecules in the given list for 3D or 2D coordinates. If only one atom has neither,
     * false is returned.
     *
     * @param aListOfMolecules to check for 2D or 3D coordinates
     * @return true if 2D or 3D coordinates are set for EVERY atom in EVERY molecule in the given list
     */
    public static boolean checkMoleculeListForCoordinates(List<MoleculeDataModel> aListOfMolecules) {
        if (aListOfMolecules == null || aListOfMolecules.isEmpty()) {
            return false;
        }
        boolean tmpHasCoords = true;
        for (MoleculeDataModel tmpMolecule : aListOfMolecules) {
            if (!ChemUtil.has3DCoordinates(tmpMolecule) && !ChemUtil.has2DCoordinates(tmpMolecule)) {
                tmpHasCoords = false;
                break;
            }
        }
        return tmpHasCoords;
    }

    /**
     * Generates 2D coordinates for the atoms of the given molecule using the CDK StructureDiagramGenerator. Therefore,
     * these coordinates are originally intended for layout! Note that the given atm container is directly manipulated,
     * not cloned. And note that the z coordinate is not set to 0 but left undefined.
     *
     * @param aMolecule the molecule to generate coordinates for
     * @throws NullPointerException if given molecule is null
     * @throws CDKException if coordinates generation fails
     */
    public static void generate2DCoordinates(IAtomContainer aMolecule) throws NullPointerException, CDKException {
        Objects.requireNonNull(aMolecule, "Given molecule is null.");
        if (aMolecule.isEmpty()) {
            return;
        }
        StructureDiagramGenerator tmpStructureDiagramGenerator = new StructureDiagramGenerator();
        tmpStructureDiagramGenerator.generateCoordinates(aMolecule);
    }

    /**
     * Generates pseudo-3D coordinates for the atoms of the given molecule by retrieving their 2D coordinates and
     * setting z=0. Note that the given atm container is directly manipulated, not cloned.
     *
     * @param aMolecule the molecule to generate coordinates for
     * @throws NullPointerException if given molecule is null
     * @throws IllegalArgumentException if at least one atom of the molecule has no 2D coordinates defined
     */
    public static void generatePseudo3Dfrom2DCoordinates(IAtomContainer aMolecule) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aMolecule, "Given molecule is null.");
        if (aMolecule.isEmpty()) {
            return;
        }
        for (IAtom tmpAtom : aMolecule.atoms()) {
            Point2d tmpAtom2Dcoords = tmpAtom.getPoint2d();
            if (Objects.isNull(tmpAtom2Dcoords)) {
                throw new IllegalArgumentException("At least one atom has no 2D coordinates.");
            }
            Point3d tmpPoint3d = new Point3d(tmpAtom2Dcoords.x, tmpAtom2Dcoords.y, 0.0);
            tmpAtom.setPoint3d(tmpPoint3d);
        }
    }

    /**
     * Sets the 3D coordinates of all atoms in the given molecule to (0,0,0).
     * Note that the given atm container is directly manipulated, not cloned.
     * Use this with caution, if a molecular simulation with these molecules is attempted, it might crash!
     *
     * @param aMolecule the molecule to set (0,0,0) coordinates for
     * @throws NullPointerException if given molecule is null
     */
    public static void generateZero3DCoordinates(IAtomContainer aMolecule) throws NullPointerException {
        Objects.requireNonNull(aMolecule, "Given molecule is null.");
        if (aMolecule.isEmpty()) {
            return;
        }
        for (IAtom tmpAtom : aMolecule.atoms()) {
            tmpAtom.setPoint3d(new Point3d(0.0, 0.0, 0.0));
        }
    }

    /**
     * Saturates free valences in the given molecule or molecular fragment with implicit hydrogen atoms.
     *
     * @param aMolecule to saturate
     * @throws NullPointerException if the given molecule is null
     * @throws CDKException if atom types cannot be assigned to all atoms of the molecule
     */
    public static void saturateWithHydrogen(IAtomContainer aMolecule) throws NullPointerException, CDKException {
        Objects.requireNonNull(aMolecule, "Given molecule is null.");
        if (aMolecule.isEmpty()) {
            //fragments might be empty on purpose, e.g. when there is no aglycone in a molecule, so throw no exception
            return;
        }
        AtomContainerManipulator.percieveAtomTypesAndConfigureAtoms(aMolecule);
        CDKHydrogenAdder.getInstance(SilentChemObjectBuilder.getInstance()).addImplicitHydrogens(aMolecule);
        //just a precaution, you never know what can happen with fragment atom containers
        for (IAtom tmpAtom : aMolecule.atoms()) {
            if (tmpAtom.getImplicitHydrogenCount() == CDKConstants.UNSET) {
                tmpAtom.setImplicitHydrogenCount(0);
            }
        }
    }

    /**
     * Checks whether atoms in the given molecule have free atom pairs correctly assigned if chemically needed. If not,
     * they are added. Note: it does not work really well on most fragments...
     *
     * @param aMolecule to check for missing free electron pairs
     * @throws NullPointerException if the given molecule is null
     * @throws CDKException if atom types cannot be assigned to all atoms of the molecule
     */
    public static void checkAndCorrectElectronConfiguration(IAtomContainer aMolecule)
            throws NullPointerException, CDKException {
        Objects.requireNonNull(aMolecule, "Given molecule is null.");
        if (aMolecule.isEmpty()) {
            //fragments might be empty on purpose, e.g. when there is no aglycon in a molecule, so throw no exception
            return;
        }
        AtomContainerManipulator.percieveAtomTypesAndConfigureAtoms(aMolecule);
        LonePairElectronChecker tmpElectronChecker = new LonePairElectronChecker();
        try {
            tmpElectronChecker.saturate(aMolecule);
        } catch (NullPointerException aNullPointerException) {
            /* Too many fragment molecules cause this exception, the log file would be overflowing
            ChemUtil.LOGGER.log(Level.WARNING, "Saturation with lone electron pairs not possible, molecule name: "
                    + aMolecule.getProperty(Importer.MOLECULE_NAME_PROPERTY_KEY), aNullPointerException);
             */
        }
    }

    /**
     * Fixes radical atoms in a molecule by replacing the single electron with an implicit hydrogen atom.
     * This method converts radical centers to closed-shell configurations by:
     * <ol>
     * <li>Adding an implicit hydrogen to each radical center</li>
     * <li>Removing all single electrons from the molecule</li>
     * <li>Reperceiving atom types to ensure correct configuration</li>
     * </ol>
     * This process effectively caps each radical site with a hydrogen atom, resulting in
     * a more stable molecular representation suitable for further processing.
     * <br><br><b>Important note: expects atom types to be perceived beforehand!</b>
     *
     * @param aMolecule The molecule to process; will be modified in place
     * @throws NullPointerException If the provided molecule is null
     * @throws CDKException If atom type perception fails or other CDK operations encounter problems
     */
    public static void fixRadicals(IAtomContainer aMolecule) throws NullPointerException, CDKException {
        Objects.requireNonNull(aMolecule, "Given molecule is null.");
        if (aMolecule.isEmpty()) {
            return;
        }
        if (aMolecule.getSingleElectronCount() > 0) {
            //fix properties of the atoms that are radicals
            for (ISingleElectron tmpSingleElectron : aMolecule.singleElectrons()) {
                IAtom tmpAtom = tmpSingleElectron.getAtom();
                //setting to null now, will be re-detected correctly by AtomContainerManipulator.percieveAtomTypesAndConfigureAtoms(aMolecule) below
                tmpAtom.setHybridization(null);
                tmpAtom.setValency(null);
                tmpAtom.setFormalNeighbourCount(null);
                Integer tmpHCount = tmpAtom.getImplicitHydrogenCount();
                if (tmpHCount == null) {
                    tmpHCount = 0;
                }
                tmpAtom.setImplicitHydrogenCount(tmpHCount + 1);
            }
            //remove all single electrons from the molecule
            int tmpSingleElectronCount = aMolecule.getSingleElectronCount();
            // the electron array is re-ordered after a removal, so we need to remove them in reverse order
            for (int i = tmpSingleElectronCount - 1; i >= 0; i--) {
                aMolecule.removeSingleElectron(i);
            }
            //needs to be redone now to set the correct atom types
            AtomContainerManipulator.percieveAtomTypesAndConfigureAtoms(aMolecule);
            ChemUtil.LOGGER.log(Level.INFO, "{0}", String.format("Fixed %d radicals in molecule with name %s.",
                    tmpSingleElectronCount, aMolecule.getProperty(Importer.MOLECULE_NAME_PROPERTY_KEY)));
        } //else: do nothing
    }

    /**
     * For cases where an atom container cannot be kekulized (which is among other things necessary for absolute SMILES code generation)
     * because of insufficient valence saturation of aromatic nitrogen atoms (i.e. the SMILES code that was originally
     * parsed was missing an "[nH]" instead of "n"), this method tries to fix this by adding such explicit hydrogen atoms
     * to aromatic nitrogen atoms in all possible combinations. If successful, a valid (*non-unique!*) SMILES code will
     * be returned that encodes aromaticity and stereochemistry. If this does not fix the non-kekulizable molecule or
     * the molecule does not contain aromatic nitrogen atoms, null is returned. This method does not check whether the
     * input molecule can be kekulized or not. If the molecule cannot be fixed with the first 1,000 possible solutions
     * generated, the routine is aborted and null is returned. This limit is imposed to prevent excessive computation time
     * (consider the exponential scaling of possible solutions) and most molecules should be fixed within this margin.
     * Note: we generate a SMILES code first, operate on it to generate all the possible solutions, and check for validity
     * by checking whether it can be parsed again by a SmilesParser that is kekulizing. This round-trip may not be optimal
     * but operating on the atom container directly would require making multiple copies of it. This solution here
     * is therefore less memory-intensive. Plus, since the problem originated from a faulty SMILES code at import in most
     * cases, it is also easiest to correct it this way.
     *
     * @param aMolecule the molecule to attempt to fix
     * @return a (*non-unique!*) SMILES code if successful, null otherwise
     * @throws NullPointerException if the given molecule is null
     */
    public static String fixAromaticNitrogenAndCreateSMILES(IAtomContainer aMolecule) throws NullPointerException{
        //checks:
        Objects.requireNonNull(aMolecule, "Given molecule is null.");
        if (aMolecule.isEmpty()) {
            return null;
        }
        //count aromatic nitrogen atoms to choose appropriate initial collection sizes below and reject molecules without any
        int tmpAromaticNCount = 0;
        for (IAtom tmpAtom : aMolecule.atoms()) {
            if (tmpAtom.getAtomicNumber().equals(IElement.N) && tmpAtom.isAromatic()) {
                tmpAromaticNCount++;
            }
        }
        if (tmpAromaticNCount == 0) {
            return null;
        }
        //end of checks
        //generate SMILES code of molecule to operate on it; encodes aromaticity and stereochemistry but is not(!) unique
        String tmpSmiles;
        try {
            tmpSmiles = SmilesGenerator.create(aMolecule, SmiFlavor.UseAromaticSymbols | SmiFlavor.Stereo, new int[aMolecule.getAtomCount()]);
        } catch (CDKException anException) {
            return null;
        }
        // Pattern to match both 'n' and '[nH]' in SMILES (but not 'n' in Rn, Sn, In, Cn, Zn, Mn)
        Pattern tmpNPattern = Pattern.compile(ChemUtil.AROMATIC_N_REGEX);
        Matcher tmpNMatcher = tmpNPattern.matcher(tmpSmiles);
        // Find all aromatic nitrogen positions
        List<Integer> tmpAromaticNPositions = new ArrayList<>(tmpAromaticNCount);
        List<String> tmpAromaticNTypes = new ArrayList<>(tmpAromaticNCount);
        while (tmpNMatcher.find()) {
            tmpAromaticNPositions.add(tmpNMatcher.start());
            tmpAromaticNTypes.add(tmpNMatcher.group());
        }
        if (tmpAromaticNPositions.isEmpty()) {
            return null;
        }
        //SmilesParser for validation
        SmilesParser tmpSmiPar = new SmilesParser(SilentChemObjectBuilder.getInstance());
        //needs to fail if kekulization is not possible
        tmpSmiPar.kekulise(true);
        // Generate all 2^n combinations but already validate while generating and return the first valid solution
        int tmpNCount = tmpAromaticNPositions.size();
        int tmpNrOfTotalCombinations = Math.min((int) Math.pow(2, tmpNCount), ChemUtil.MAX_TAUTOMER_COMBINATIONS);
        tautomerLoop:
        for (int i = 0; i < tmpNrOfTotalCombinations; i++) {
            StringBuilder tmpTautomerBuilder = new StringBuilder(tmpSmiles);
            int tmpOffset = 0;
            for (int j = 0; j < tmpNCount; j++) {
                int tmpPos = tmpAromaticNPositions.get(j) + tmpOffset;
                String tmpCurrentType = tmpAromaticNTypes.get(j);
                boolean tmpIsUseNH = ((i >> j) & 1) == 1;
                String tmpReplacement = tmpIsUseNH ? "[nH]" : "n";
                int tmpOldLength = tmpCurrentType.length();
                int tmpNewLength = tmpReplacement.length();
                tmpTautomerBuilder.replace(tmpPos, tmpPos + tmpOldLength, tmpReplacement);
                tmpOffset += (tmpNewLength - tmpOldLength);
            }
            String tmpTautomerSMILESCode = tmpTautomerBuilder.toString();
            //validation:
            IAtomContainer tmpTautomerAtomContainer;
            try {
                tmpTautomerAtomContainer = tmpSmiPar.parseSmiles(tmpTautomerSMILESCode);
                AtomContainerManipulator.percieveAtomTypesAndConfigureAtoms(tmpTautomerAtomContainer);
            } catch (CDKException | NullPointerException anException) {
                continue;
            }
            for (IAtom tmpAtom : tmpTautomerAtomContainer.atoms()) {
                if (tmpAtom.getAtomicNumber().equals(IElement.N) && tmpAtom.isAromatic()) {
                    Integer tmpImplicitH = tmpAtom.getImplicitHydrogenCount();
                    int tmpValence = tmpTautomerAtomContainer.getConnectedBondsCount(tmpAtom) + (tmpImplicitH == null ? 0 : tmpImplicitH);
                    int tmpCharge = tmpAtom.getFormalCharge();
                    if (tmpValence == 4 && tmpCharge == 0) {
                        //the routine created a Nitrogen atom with valence 4 but no charge - invalid!
                        continue tautomerLoop;
                    }
                }
            }
            //if it can be parsed with kekulization, it is valid and therefore returned
            return tmpTautomerSMILESCode;
        }
        //no tautomer was valid, return null
        return null;
    }
    //</editor-fold>
    //
    //<editor-fold defaultstate="collapsed" desc="Private static methods">
    /**
     * Returns a kekulized clone of the given atom container for the SMILES creation. If no Kekulé structure can be
     * assigned and aromaticity is encoded, a clone in which the aromatic bonds without bond order are single bonds is
     * returned instead. This is the case e.g. for an opened aromatic ring left by the Ertl algorithm that a following
     * pipeline step re-created from its aromatic SMILES (issue #281). Unique SMILES with stereochemistry are canonised
     * via the InChI numbering, which fails for bonds without bond order; the SMILES is still written with the
     * aromatic symbols of the aromaticity flags.
     *
     * @param anAtomContainer atom container to clone
     * @param isAromaticityEncoded whether aromaticity is encoded in the SMILES that is created of the clone
     * @return kekulized clone or clone with single bonds instead of aromatic bonds without bond order
     * @throws CDKException if no Kekulé structure can be assigned and aromaticity is not encoded
     * @throws CloneNotSupportedException if the atom container cannot be cloned
     */
    private static IAtomContainer createCloneWithBondOrders(IAtomContainer anAtomContainer, boolean isAromaticityEncoded)
            throws CDKException, CloneNotSupportedException {
        IAtomContainer tmpAtomContainer = anAtomContainer.clone();
        try {
            Kekulization.kekulize(tmpAtomContainer);
            ChemUtil.LOGGER.log(Level.INFO, String.format("Kekulized molecule %s", anAtomContainer.getProperty(Importer.MOLECULE_NAME_PROPERTY_KEY)));
            return tmpAtomContainer;
        } catch (CDKException aKekulizationException) {
            if (!isAromaticityEncoded) {
                throw aKekulizationException;
            }
        }
        //fresh clone because the kekulization may have assigned bond orders before it failed
        tmpAtomContainer = anAtomContainer.clone();
        for (IBond tmpBond : tmpAtomContainer.bonds()) {
            if (tmpBond.isAromatic() && (tmpBond.getOrder() == null || tmpBond.getOrder() == IBond.Order.UNSET)) {
                tmpBond.setOrder(IBond.Order.SINGLE);
            }
        }
        ChemUtil.LOGGER.log(Level.INFO, String.format("No Kekulé structure for molecule %s, aromatic bonds without bond order were treated as single bonds for the SMILES creation", anAtomContainer.getProperty(Importer.MOLECULE_NAME_PROPERTY_KEY)));
        return tmpAtomContainer;
    }

    /**
     * Creates a canonical SMILES code of the given atom container with the given SMILES flavor, see
     * {@link SmilesGenerator#create(IAtomContainer, int, int[])}, in which atoms that differ only in the orders or
     * aromaticity flags of their bonds do not make the SMILES code depend on the order of the atoms and bonds in the
     * atom container. Other dependencies on this order are not removed here, i.e. stereo marks at centres that are not
     * stereogenic (if stereochemistry is encoded, the tied neighbours of such a centre are ordered as given, and its
     * stereo mark is written relative to this order) and the placement of double bonds in rings without aromaticity
     * flags if aromatic symbols are used (see below).
     * <br>Background: The SmilesGenerator determines the canonical atom order with the CDK class {@link Canon} and the
     * atom invariants of {@link SmilesGenerator#createComparator(IAtomContainer, int)} (number of connections, degree,
     * element, formal charge, and hydrogen count) or, if stereochemistry is encoded, with the InChI numbering. Bond
     * orders and aromaticity flags are not among the invariants of Canon, and ties between atoms that are equivalent
     * with respect to them are broken by the order of the atoms in the atom container. This does not matter if the
     * tied atoms are really equivalent, but it does if they differ in the bond orders or aromaticity flags that are
     * written to the SMILES code. Examples are the two pseudo atoms of the fragment "*C(=*)C(F)(F)F" (written as
     * "*C(=*)C(F)(F)F" or as "*=C(*)C(F)(F)F"), the two end atoms of the allyl radical, and two equivalent rings of
     * which only one has aromaticity flags.
     * <br>Therefore, if the atom container has atoms of this kind (see
     * {@link #hasEquivalentAtomsWithDifferentBonds(IAtomContainer, int)}), the SMILES code is created for a clone of it
     * whose atoms are sorted by canonical labels that regard the written bond types and aromaticity flags (see
     * {@link #cloneInCanonicalAtomOrder(IAtomContainer, int)}), so that the ties are broken in the same way for every
     * order of the input (apart from the rare ties that these labels leave, see
     * {@link #createBondAwareCanonicalLabels(IAtomContainer, int)}). Otherwise, the SMILES code is created for the
     * given atom container as it is, since the order of its atoms does not change the SMILES code in this respect.
     * Ties that only concern the placement of double bonds in rings without aromatic symbols (Kekulé structures) are
     * not regarded here, see {@link #hasEquivalentAtomsWithDifferentBonds(IAtomContainer, int)}. The given atom
     * container is also used if the check or the clone fails, e.g. because an atom has no implicit hydrogen count; a
     * warning is logged then, since the SMILES code can depend on the atom order in this case.
     *
     * @param aMolecule the atom container to create the SMILES code of, it is not altered
     * @param aFlavor SMILES flavor, a combination of {@link SmiFlavor} constants
     * @return the SMILES code
     * @throws CDKException if the SMILES code cannot be created
     */
    private static String createSmilesIndependentOfAtomOrder(IAtomContainer aMolecule, int aFlavor) throws CDKException {
        IAtomContainer tmpMoleculeToWrite = aMolecule;
        try {
            if (ChemUtil.hasEquivalentAtomsWithDifferentBonds(aMolecule, aFlavor)) {
                tmpMoleculeToWrite = ChemUtil.cloneInCanonicalAtomOrder(aMolecule, aFlavor);
            }
        } catch (CloneNotSupportedException | RuntimeException anException) {
            ChemUtil.LOGGER.log(Level.WARNING, String.format("Atoms could not be sorted canonically for molecule %s, the SMILES"
                    + " code is created in the given atom order: %s", aMolecule.getProperty(Importer.MOLECULE_NAME_PROPERTY_KEY),
                    anException), anException);
            tmpMoleculeToWrite = aMolecule;
        }
        return SmilesGenerator.create(tmpMoleculeToWrite, aFlavor, new int[tmpMoleculeToWrite.getAtomCount()]);
    }

    /**
     * Checks whether the canonical atom order of the SmilesGenerator could break a tie between atoms that differ in the
     * bonds or aromaticity flags written to a SMILES code with the given flavor, i.e. whether two atoms of the same
     * class of equivalent atoms differ in the numbers of their bonds of each written type (see
     * {@link #getWrittenBondType(IBond, boolean)}) or, if aromatic symbols are used, in their aromaticity flags, or
     * whether two bonds with different written types connect atoms of the same two classes. If false is returned, the
     * regarded bond types and the aromaticity flags are determined by the classes of the atoms, and every way of
     * breaking the ties leads to the same SMILES code in this respect.
     * <br>In the comparison of the bonds between two classes, single and double bonds in rings that are not written
     * with an aromatic symbol get one common type ({@link #RING_SINGLE_OR_DOUBLE_BOND_TYPE}), i.e. ties that only
     * concern the placement of the double bonds in rings are not regarded, as in Kekulé structures (e.g. the two ortho
     * carbon atoms of toluene with double bonds but without aromaticity flags, which both have one single and one double
     * bond in the ring). Ring bonds of this common type and bonds of another written type between the same two classes
     * are still regarded, e.g. in a ring of alternating aromatic and single bonds between aromatic atoms. Without aromatic symbols, the SmilesGenerator
     * places the double bonds of conjugated rings itself after the canonical permutation. With aromatic symbols, the
     * placement depends on the Kekulé structure of the given atom container anyway, so that it is a matter of a
     * normalisation of the double bond placement and not of the atom order. Atoms that differ in the numbers of their
     * bond types, e.g. the radical and the double-bonded carbon atoms of a ring, are always regarded.
     * <br>The check is made first for the classes of atoms with the same invariants of
     * {@link SmilesGenerator#createComparator(IAtomContainer, int)} (see
     * {@link #createAtomInvariant(IAtom, int, int, boolean)}), which are the initial classes of the canonical atom
     * order of the SmilesGenerator and need no refinement, and for all bonds. Only if it finds such atoms or bonds,
     * it is repeated without the ring bonds described above (ring search) and then for the intersection of these
     * classes with the constitutional symmetry classes of the CDK class {@link Canon} (with its basic invariants, which
     * do not regard bond orders and aromaticity flags either). Neither of the classes is finer than the classes within
     * which the SmilesGenerator breaks ties, so the result is true for every atom container whose SMILES code could
     * depend on the order of its atoms for this reason.
     *
     * @param aMolecule the atom container to check
     * @param aFlavor SMILES flavor that the SMILES code will be created with
     * @return true if such atoms or bonds are present
     * @throws NullPointerException if an atom that is not a pseudo atom has no implicit hydrogen count or atomic number
     *                              and the symmetry classes are needed
     * @throws IllegalArgumentException if a bond does not connect exactly two atoms
     */
    private static boolean hasEquivalentAtomsWithDifferentBonds(IAtomContainer aMolecule, int aFlavor)
            throws NullPointerException, IllegalArgumentException {
        boolean tmpAreAromaticSymbolsUsed = (aFlavor & SmiFlavor.UseAromaticSymbols) == SmiFlavor.UseAromaticSymbols;
        int tmpAtomCount = aMolecule.getAtomCount();
        int[] tmpDegrees = new int[tmpAtomCount];
        int[] tmpHydrogenNeighbourCounts = new int[tmpAtomCount];
        ChemUtil.countNeighbours(aMolecule, tmpDegrees, tmpHydrogenNeighbourCounts);
        long[] tmpInvariants = new long[tmpAtomCount];
        for (int i = 0; i < tmpAtomCount; i++) {
            tmpInvariants[i] = ChemUtil.createAtomInvariant(aMolecule.getAtom(i), tmpDegrees[i], tmpHydrogenNeighbourCounts[i], false);
        }
        int[] tmpBondTypes = new int[aMolecule.getBondCount()];
        //numbers of bonds of each written type (4 bits each) and aromaticity flag (lowest bit) of every atom
        long[] tmpAtomSignatures = new long[tmpAtomCount];
        for (int i = 0; i < tmpBondTypes.length; i++) {
            IBond tmpBond = aMolecule.getBond(i);
            tmpBondTypes[i] = ChemUtil.getWrittenBondType(tmpBond, tmpAreAromaticSymbolsUsed);
            int tmpShift = 4 * tmpBondTypes[i] - 3;
            int[] tmpAtomIndices = {aMolecule.indexOf(tmpBond.getBegin()), aMolecule.indexOf(tmpBond.getEnd())};
            for (int tmpAtomIndex : tmpAtomIndices) {
                //the count is capped at 15
                if (((tmpAtomSignatures[tmpAtomIndex] >>> tmpShift) & 0xFL) < 0xFL) {
                    tmpAtomSignatures[tmpAtomIndex] += 1L << tmpShift;
                }
            }
        }
        for (int i = 0; i < tmpAtomCount; i++) {
            if (tmpAreAromaticSymbolsUsed && aMolecule.getAtom(i).isAromatic()) {
                tmpAtomSignatures[i] |= 1L;
            }
        }
        if (!ChemUtil.hasClassesWithDifferentBonds(aMolecule, tmpInvariants, tmpAtomSignatures, tmpBondTypes)) {
            return false;
        }
        //single and double bonds in rings without aromatic symbol get one common type in the comparison of bonds
        int[][] tmpAdjacencyList = GraphUtil.toAdjList(aMolecule);
        RingSearch tmpRingSearch = new RingSearch(aMolecule, tmpAdjacencyList);
        for (int i = 0; i < tmpBondTypes.length; i++) {
            IBond tmpBond = aMolecule.getBond(i);
            if ((tmpBondTypes[i] == 1 || tmpBondTypes[i] == 2)
                    && tmpRingSearch.cyclic(aMolecule.indexOf(tmpBond.getBegin()), aMolecule.indexOf(tmpBond.getEnd()))) {
                tmpBondTypes[i] = ChemUtil.RING_SINGLE_OR_DOUBLE_BOND_TYPE;
            }
        }
        if (!ChemUtil.hasClassesWithDifferentBonds(aMolecule, tmpInvariants, tmpAtomSignatures, tmpBondTypes)) {
            return false;
        }
        //symmetry classes are numbers from 1 to the number of atoms
        long[] tmpSymmetryClasses = Canon.symmetry(aMolecule, tmpAdjacencyList);
        Map<Long, Integer> tmpInvariantNumberMap = new HashMap<>(CollectionUtil.calculateInitialHashCollectionCapacity(tmpAtomCount));
        long[] tmpIntersectionClasses = new long[tmpAtomCount];
        for (int i = 0; i < tmpAtomCount; i++) {
            tmpInvariantNumberMap.putIfAbsent(tmpInvariants[i], tmpInvariantNumberMap.size());
            tmpIntersectionClasses[i] = (long) tmpInvariantNumberMap.get(tmpInvariants[i]) * (tmpAtomCount + 1) + tmpSymmetryClasses[i];
        }
        return ChemUtil.hasClassesWithDifferentBonds(aMolecule, tmpIntersectionClasses, tmpAtomSignatures, tmpBondTypes);
    }

    /**
     * Checks whether two atoms of the same class have different signatures or whether two regarded bonds with
     * different written types connect atoms of the same two classes. See
     * {@link #hasEquivalentAtomsWithDifferentBonds(IAtomContainer, int)}.
     *
     * @param aMolecule the atom container to check
     * @param aClassArray class of each atom, by atom index; atoms with the same value belong to the same class
     * @param anAtomSignatureArray signature of each atom (numbers of its bonds of each written type and aromaticity
     *                             flag), by atom index
     * @param aBondTypeArray written type of each bond (see {@link #getWrittenBondType(IBond, boolean)}) or
     *                       {@link #RING_SINGLE_OR_DOUBLE_BOND_TYPE}, by bond index
     * @return true if such atoms or bonds are present
     */
    private static boolean hasClassesWithDifferentBonds(IAtomContainer aMolecule, long[] aClassArray, long[] anAtomSignatureArray,
                                                        int[] aBondTypeArray) {
        int tmpAtomCount = aMolecule.getAtomCount();
        //consecutive numbers of the classes, in the order of their first atom
        Map<Long, Integer> tmpClassNumberMap = new HashMap<>(CollectionUtil.calculateInitialHashCollectionCapacity(tmpAtomCount));
        int[] tmpClassNumbers = new int[tmpAtomCount];
        for (int i = 0; i < tmpAtomCount; i++) {
            Integer tmpClassNumber = tmpClassNumberMap.putIfAbsent(aClassArray[i], tmpClassNumberMap.size());
            tmpClassNumbers[i] = tmpClassNumber == null ? tmpClassNumberMap.size() - 1 : tmpClassNumber;
        }
        Long[] tmpSignatureOfClassArray = new Long[tmpClassNumberMap.size()];
        for (int i = 0; i < tmpAtomCount; i++) {
            Long tmpSignatureOfClass = tmpSignatureOfClassArray[tmpClassNumbers[i]];
            if (tmpSignatureOfClass == null) {
                tmpSignatureOfClassArray[tmpClassNumbers[i]] = anAtomSignatureArray[i];
            } else if (tmpSignatureOfClass != anAtomSignatureArray[i]) {
                return true;
            }
        }
        Map<Long, Integer> tmpBondTypeOfClassPairMap = new HashMap<>(CollectionUtil.calculateInitialHashCollectionCapacity(aMolecule.getBondCount()));
        for (int i = 0; i < aBondTypeArray.length; i++) {
            int tmpBondType = aBondTypeArray[i];
            IBond tmpBond = aMolecule.getBond(i);
            int tmpBeginClassNumber = tmpClassNumbers[aMolecule.indexOf(tmpBond.getBegin())];
            int tmpEndClassNumber = tmpClassNumbers[aMolecule.indexOf(tmpBond.getEnd())];
            long tmpClassPair = (long) Math.min(tmpBeginClassNumber, tmpEndClassNumber) * tmpAtomCount
                    + Math.max(tmpBeginClassNumber, tmpEndClassNumber);
            Integer tmpBondTypeOfClassPair = tmpBondTypeOfClassPairMap.putIfAbsent(tmpClassPair, tmpBondType);
            if (tmpBondTypeOfClassPair != null && tmpBondTypeOfClassPair != tmpBondType) {
                return true;
            }
        }
        return false;
    }

    /**
     * Returns a clone of the given atom container whose atoms are sorted by the canonical labels of
     * {@link #createBondAwareCanonicalLabels(IAtomContainer, int)}. Apart from the order of the atoms, the clone is
     * the one of {@link IAtomContainer#clone()}, including the bonds in their order and the stereo elements. The order
     * of the bonds does not need to be changed, since the SmilesGenerator sorts the bonds by the canonical atom order.
     *
     * @param aMolecule the atom container to clone, it is not altered
     * @param aFlavor SMILES flavor that the SMILES code will be created with
     * @return clone with sorted atoms
     * @throws CloneNotSupportedException if the atom container cannot be cloned
     * @throws NullPointerException if an atom has no atomic number
     * @throws IllegalArgumentException if a bond does not connect exactly two atoms
     */
    private static IAtomContainer cloneInCanonicalAtomOrder(IAtomContainer aMolecule, int aFlavor)
            throws CloneNotSupportedException, NullPointerException, IllegalArgumentException {
        long[] tmpLabels = ChemUtil.createBondAwareCanonicalLabels(aMolecule, aFlavor);
        IAtomContainer tmpClone = aMolecule.clone();
        IAtom[] tmpSortedAtoms = new IAtom[tmpClone.getAtomCount()];
        for (int i = 0; i < tmpLabels.length; i++) {
            tmpSortedAtoms[(int) tmpLabels[i] - 1] = tmpClone.getAtom(i);
        }
        tmpClone.setAtoms(tmpSortedAtoms);
        return tmpClone;
    }

    /**
     * Returns canonical labels of the atoms of the given atom container (CDK class {@link Canon}) that regard the
     * bond types and aromaticity flags written to a SMILES code with the given flavor. The initial invariants are those
     * of {@link #createAtomInvariant(IAtom, int, int, boolean)}, with the aromaticity flag if aromatic symbols are
     * used. The bonds are given to Canon as multiple edges: in the adjacency list of an atom, each
     * neighbour appears as many times as the number of the written type of the bond between them (see
     * {@link #getWrittenBondType(IBond, boolean)}), so that the products of primes that Canon uses to refine the
     * classes distinguish, e.g., a double bond from a single bond to atoms of the same class. In rare cases, different
     * combinations of bond types to atoms of the same class can give the same product, which leaves such atoms tied.
     * Pseudo atom labels, mass numbers, and stereo elements are not regarded, since the unique SMILES code does not
     * contain them (stereo elements are regarded by the InChI numbering of the SmilesGenerator).
     *
     * @param aMolecule the atom container
     * @param aFlavor SMILES flavor that the SMILES code will be created with
     * @return canonical labels from 1 to the number of atoms, by atom index
     * @throws NullPointerException if an atom has no atomic number
     * @throws IllegalArgumentException if a bond does not connect exactly two atoms
     */
    private static long[] createBondAwareCanonicalLabels(IAtomContainer aMolecule, int aFlavor)
            throws NullPointerException, IllegalArgumentException {
        boolean tmpAreAromaticSymbolsUsed = (aFlavor & SmiFlavor.UseAromaticSymbols) == SmiFlavor.UseAromaticSymbols;
        int tmpAtomCount = aMolecule.getAtomCount();
        int[] tmpDegrees = new int[tmpAtomCount];
        int[] tmpHydrogenNeighbourCounts = new int[tmpAtomCount];
        ChemUtil.countNeighbours(aMolecule, tmpDegrees, tmpHydrogenNeighbourCounts);
        int[] tmpBondTypeSums = new int[tmpAtomCount];
        for (IBond tmpBond : aMolecule.bonds()) {
            int tmpBondType = ChemUtil.getWrittenBondType(tmpBond, tmpAreAromaticSymbolsUsed);
            tmpBondTypeSums[aMolecule.indexOf(tmpBond.getBegin())] += tmpBondType;
            tmpBondTypeSums[aMolecule.indexOf(tmpBond.getEnd())] += tmpBondType;
        }
        int[][] tmpMultiEdgeAdjacencyList = new int[tmpAtomCount][];
        for (int i = 0; i < tmpAtomCount; i++) {
            tmpMultiEdgeAdjacencyList[i] = new int[tmpBondTypeSums[i]];
        }
        int[] tmpFillLevels = new int[tmpAtomCount];
        for (IBond tmpBond : aMolecule.bonds()) {
            int tmpBeginIndex = aMolecule.indexOf(tmpBond.getBegin());
            int tmpEndIndex = aMolecule.indexOf(tmpBond.getEnd());
            int tmpBondType = ChemUtil.getWrittenBondType(tmpBond, tmpAreAromaticSymbolsUsed);
            for (int i = 0; i < tmpBondType; i++) {
                tmpMultiEdgeAdjacencyList[tmpBeginIndex][tmpFillLevels[tmpBeginIndex]++] = tmpEndIndex;
                tmpMultiEdgeAdjacencyList[tmpEndIndex][tmpFillLevels[tmpEndIndex]++] = tmpBeginIndex;
            }
        }
        long[] tmpInvariants = new long[tmpAtomCount];
        for (int i = 0; i < tmpAtomCount; i++) {
            tmpInvariants[i] = ChemUtil.createAtomInvariant(aMolecule.getAtom(i), tmpDegrees[i], tmpHydrogenNeighbourCounts[i],
                    tmpAreAromaticSymbolsUsed);
        }
        return Canon.label(aMolecule, tmpMultiEdgeAdjacencyList, tmpInvariants);
    }

    /**
     * Counts the neighbours and the hydrogen neighbours (explicit hydrogen atoms) of all atoms of the given atom
     * container.
     *
     * @param aMolecule the atom container
     * @param aDegreeArray array to add the number of neighbours of each atom to, by atom index
     * @param aHydrogenNeighbourCountArray array to add the number of hydrogen neighbours of each atom to, by atom index
     * @throws IllegalArgumentException if a bond does not connect exactly two atoms
     */
    private static void countNeighbours(IAtomContainer aMolecule, int[] aDegreeArray, int[] aHydrogenNeighbourCountArray)
            throws IllegalArgumentException {
        for (IBond tmpBond : aMolecule.bonds()) {
            if (tmpBond.getAtomCount() != 2) {
                throw new IllegalArgumentException("Bond does not connect exactly two atoms.");
            }
            int tmpBeginIndex = aMolecule.indexOf(tmpBond.getBegin());
            int tmpEndIndex = aMolecule.indexOf(tmpBond.getEnd());
            aDegreeArray[tmpBeginIndex]++;
            aDegreeArray[tmpEndIndex]++;
            if (Objects.requireNonNullElse(tmpBond.getEnd().getAtomicNumber(), 0) == IElement.H) {
                aHydrogenNeighbourCountArray[tmpBeginIndex]++;
            }
            if (Objects.requireNonNullElse(tmpBond.getBegin().getAtomicNumber(), 0) == IElement.H) {
                aHydrogenNeighbourCountArray[tmpEndIndex]++;
            }
        }
    }

    /**
     * Returns an invariant of the given atom that comprises the information of the atom invariants of
     * {@link SmilesGenerator#createComparator(IAtomContainer, int)}, i.e. the element, formal charge, implicit hydrogen
     * count, number of hydrogen neighbours, and degree, and optionally the aromaticity flag. Atoms with the same
     * invariant are equal in this respect (values beyond the bit ranges are capped). An unset atomic number, formal
     * charge, or implicit hydrogen count is taken as zero, as by the comparator.
     *
     * @param anAtom the atom
     * @param aDegree number of neighbours of the atom
     * @param aHydrogenNeighbourCount number of hydrogen neighbours (explicit hydrogen atoms) of the atom
     * @param isAromaticityRegarded whether the aromaticity flag is part of the invariant
     * @return the invariant
     */
    private static long createAtomInvariant(IAtom anAtom, int aDegree, int aHydrogenNeighbourCount, boolean isAromaticityRegarded) {
        int tmpCharge = Objects.requireNonNullElse(anAtom.getFormalCharge(), 0);
        long tmpInvariant = Math.clamp(Objects.requireNonNullElse(anAtom.getAtomicNumber(), 0), 0, 255);
        tmpInvariant = (tmpInvariant << 8) | (Math.clamp(tmpCharge, -128, 127) + 128);
        tmpInvariant = (tmpInvariant << 8) | Math.clamp(Objects.requireNonNullElse(anAtom.getImplicitHydrogenCount(), 0), 0, 255);
        tmpInvariant = (tmpInvariant << 8) | Math.min(aHydrogenNeighbourCount, 255);
        tmpInvariant = (tmpInvariant << 16) | Math.min(aDegree, 65_535);
        tmpInvariant = (tmpInvariant << 1) | (isAromaticityRegarded && anAtom.isAromatic() ? 1 : 0);
        return tmpInvariant;
    }

    /**
     * Returns a number for the way the given bond is written to a SMILES code: 1, 2, 3, and 4 for single, double,
     * triple, and quadruple bonds, 5 for bonds with aromaticity flag if aromatic symbols are used (their bond order is
     * not written then), and 6 for bonds with another or no bond order. The numbers are positive, since they serve as
     * edge multiplicities in {@link #createBondAwareCanonicalLabels(IAtomContainer, int)}.
     *
     * @param aBond the bond
     * @param areAromaticSymbolsUsed whether the SMILES code will be written with aromatic symbols
     * @return number of the written bond type
     */
    private static int getWrittenBondType(IBond aBond, boolean areAromaticSymbolsUsed) {
        if (areAromaticSymbolsUsed && aBond.isAromatic()) {
            return 5;
        }
        IBond.Order tmpOrder = aBond.getOrder();
        if (tmpOrder == null) {
            return 6;
        }
        return switch (tmpOrder) {
            case SINGLE -> 1;
            case DOUBLE -> 2;
            case TRIPLE -> 3;
            case QUADRUPLE -> 4;
            default -> 6;
        };
    }
    //</editor-fold>
}
