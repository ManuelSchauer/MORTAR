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

package de.unijena.cheminf.mortar.model.clustering.feature;

import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.descriptor.Descriptor;
import de.unijena.cheminf.mortar.model.fragmentation.algorithm.IMoleculeFragmenter;
import de.unijena.cheminf.mortar.model.util.ChemUtil;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.openscience.cdk.aromaticity.Aromaticity;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;

import javax.vecmath.Point3d;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.concurrent.CancellationException;
import java.util.concurrent.atomic.AtomicInteger;

/**
 * Tests for {@link DescriptorSource}.
 *
 * @author Manuel Schauer
 */
class DescriptorSourceTest {
    /**
     * SMILES of small test molecules.
     */
    static final String[] TEST_SMILES = {"c1ccccc1O", "CCO", "CC(=O)O", "c1ccc2ccccc2c1", "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
            "CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "OC1C(O)C(O)C(O)C(O)C1O", "C1CCNCC1", "c1ccncc1", "CC(=O)Oc1ccccc1C(=O)O",
            "ClC(Cl)Cl", "C=CC=C", "CCCCCCCCCCCCCCCC(=O)O", "c1ccc(cc1)-c1ccccc1", "NCC(=O)O", "O=C1CCCC1", "CSC", "C#N",
            "CC1=CC(=O)C=CC1=O", "FC(F)(F)c1ccccc1"};
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle
     * that is used by the enums of IMoleculeFragmenter.
     */
    DescriptorSourceTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Creates the given number of molecules from the test SMILES (repeated as new data models if necessary).
     *
     * @param aNumber number of molecules
     * @return molecules
     */
    static List<MoleculeDataModel> createMolecules(int aNumber) {
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>(aNumber);
        for (int i = 0; i < aNumber; i++) {
            tmpMolecules.add(new MoleculeDataModel(DescriptorSourceTest.TEST_SMILES[i % DescriptorSourceTest.TEST_SMILES.length],
                    "m" + i, new HashMap<>()));
        }
        return tmpMolecules;
    }
    //
    /**
     * Creates the default aromaticity model of MORTAR.
     *
     * @return aromaticity model
     */
    private static Aromaticity defaultAromaticity() {
        return DescriptorSource.createAromaticityModel(IMoleculeFragmenter.ElectronDonationModelOption.DAYLIGHT,
                IMoleculeFragmenter.CycleFinderOption.CDK_AROMATIC_SET);
    }
    //
    /**
     * Tests that the calculation applies the given aromaticity model (MORTAR default Daylight with CDK aromatic set)
     * and does not change the atom container of the data model, and tests the column names, types, groups and kinds,
     * including the exception of the Wiener polarity number.
     */
    @Test
    void testColumnsAndAromaticity() {
        MoleculeDataModel tmpBenzene = new MoleculeDataModel("C1=CC=CC=C1", "benzene", new HashMap<>());
        tmpBenzene.setKeepAtomContainer(true);
        IAtomContainer tmpOriginal = Assertions.assertDoesNotThrow(tmpBenzene::getAtomContainer);
        FeatureMatrix tmpMatrix = DescriptorSource.buildDescriptorMatrix(List.of(tmpBenzene),
                new Descriptor[] {Descriptor.AROMATIC_ATOMS_COUNT, Descriptor.ATOM_COUNT_C, Descriptor.WIENER_NUMBER, Descriptor.MACCS_FINGERPRINTER},
                DescriptorSourceTest.defaultAromaticity(), DescriptorSource.getDescriptorCalculator(1024), false, () -> false, aProgress -> { });
        Assertions.assertEquals(4 + 166, tmpMatrix.getColumnCount());
        Assertions.assertEquals(6.0f, tmpMatrix.getValue(0, 0));
        Assertions.assertEquals(6.0f, tmpMatrix.getValue(0, 1));
        Assertions.assertEquals("naAromAtom", tmpMatrix.getColumn(0).name());
        Assertions.assertEquals(FeatureType.COUNT, tmpMatrix.getColumn(0).type());
        Assertions.assertEquals(Descriptor.AROMATIC_ATOMS_COUNT.name(), tmpMatrix.getColumn(0).groupName());
        Assertions.assertEquals(DescriptorSource.ID, tmpMatrix.getColumn(0).sourceId());
        Assertions.assertEquals(FeatureKind.MOLECULAR_DESCRIPTOR, tmpMatrix.getColumn(0).kind());
        Assertions.assertEquals("nC", tmpMatrix.getColumn(1).name());
        //exception: the Wiener polarity number is a count, the Wiener path number continuous
        Assertions.assertEquals("WPATH", tmpMatrix.getColumn(2).name());
        Assertions.assertEquals(FeatureType.CONTINUOUS, tmpMatrix.getColumn(2).type());
        Assertions.assertEquals("WPOL", tmpMatrix.getColumn(3).name());
        Assertions.assertEquals(FeatureType.COUNT, tmpMatrix.getColumn(3).type());
        //the Wiener path number of benzene is a whole number, so the column is integer-valued, but stays CONTINUOUS
        Assertions.assertTrue(tmpMatrix.getColumn(2).isIntegerValued());
        Assertions.assertEquals(FeatureType.BIT, tmpMatrix.getColumn(4).type());
        Assertions.assertEquals(FeatureKind.FINGERPRINT, tmpMatrix.getColumn(4).kind());
        Assertions.assertEquals(Descriptor.MACCS_FINGERPRINTER.name(), tmpMatrix.getColumn(4).groupName());
        //the atom container of the data model must not have been aromatised
        for (IAtom tmpAtom : tmpOriginal.atoms()) {
            Assertions.assertFalse(tmpAtom.isAromatic());
        }
        //the columns of a source are known without calculation
        DescriptorSource tmpSource = new DescriptorSource(new Descriptor[] {Descriptor.AROMATIC_ATOMS_COUNT, Descriptor.ATOM_COUNT_C,
                Descriptor.WIENER_NUMBER, Descriptor.MACCS_FINGERPRINTER}, IMoleculeFragmenter.ElectronDonationModelOption.DAYLIGHT,
                IMoleculeFragmenter.CycleFinderOption.CDK_AROMATIC_SET, 1024, false, null);
        Assertions.assertEquals(tmpMatrix.getColumns().stream().map(FeatureColumn::name).toList(),
                tmpSource.getColumns().stream().map(FeatureColumn::name).toList());
    }
    //
    /**
     * Tests that a molecule that cannot be prepared gets a row of NaN values while the descriptors of the other molecules
     * are calculated, and that descriptors needing 3D coordinates are rejected by the calculation and by the source,
     * also for a molecule with 3D coordinates.
     *
     * @throws Exception if the test molecule cannot be created
     */
    @Test
    void testFailedMoleculesAnd3DDescriptorsRejected() throws Exception {
        MoleculeDataModel tmpInvalid = new MoleculeDataModel("C1CC", "invalid", new HashMap<>());
        MoleculeDataModel tmpFlat = new MoleculeDataModel("CCCC", "flat", new HashMap<>());
        FeatureMatrix tmpMatrix = DescriptorSource.buildDescriptorMatrix(List.of(tmpInvalid, tmpFlat),
                new Descriptor[] {Descriptor.WIENER_NUMBER, Descriptor.ATOM_COUNT_C}, DescriptorSourceTest.defaultAromaticity(),
                DescriptorSource.getDescriptorCalculator(1024), true, () -> false, aProgress -> { });
        Assertions.assertEquals(3, tmpMatrix.getColumnCount());
        Assertions.assertEquals("nC", tmpMatrix.getColumn(2).name());
        for (int j = 0; j < 3; j++) {
            Assertions.assertTrue(Float.isNaN(tmpMatrix.getValue(0, j)));
        }
        Assertions.assertEquals(4.0f, tmpMatrix.getValue(1, 2));
        IAtomContainer tmp3DContainer = ChemUtil.parseSmilesToAtomContainer("CCCC", true, true);
        for (int i = 0; i < tmp3DContainer.getAtomCount(); i++) {
            tmp3DContainer.getAtom(i).setPoint3d(new Point3d(1.5 * i, 0.3 * (i % 2), 0.1 * i));
        }
        MoleculeDataModel tmpWith3D = new MoleculeDataModel(tmp3DContainer, false);
        for (Descriptor tmpDescriptor : Descriptor.getAllDescriptors()) {
            if (!tmpDescriptor.requires3DCoordinates()) {
                continue;
            }
            Descriptor[] tmpDescriptors = {Descriptor.ATOM_COUNT_C, tmpDescriptor};
            Assertions.assertThrows(IllegalArgumentException.class, () -> DescriptorSource.buildDescriptorMatrix(List.of(tmpWith3D),
                    tmpDescriptors, DescriptorSourceTest.defaultAromaticity(), DescriptorSource.getDescriptorCalculator(1024), false,
                    () -> false, aProgress -> { }), tmpDescriptor.name());
            Assertions.assertThrows(IllegalArgumentException.class, () -> new DescriptorSource(tmpDescriptors,
                    IMoleculeFragmenter.ElectronDonationModelOption.DAYLIGHT, IMoleculeFragmenter.CycleFinderOption.CDK_AROMATIC_SET, 1024,
                    false, null), tmpDescriptor.name());
        }
    }
    //
    /**
     * Tests that the parallel and the sequential calculation (both in several chunks) give identical values, that the
     * progress increases up to 1 and that the source calculates the same values.
     */
    @Test
    void testParallelEqualsSequentialAndProgress() {
        List<MoleculeDataModel> tmpMolecules = DescriptorSourceTest.createMolecules(150);
        Descriptor[] tmpDescriptors = {Descriptor.TPSA, Descriptor.X_LOG_P, Descriptor.CIRCULAR_FINGERPRINTER_ECFP_4,
                Descriptor.ATOM_COUNT_HEAVY, Descriptor.PUBCHEM_FINGERPRINTER};
        List<Double> tmpProgress = new ArrayList<>();
        FeatureMatrix tmpSequential = DescriptorSource.buildDescriptorMatrix(tmpMolecules, tmpDescriptors,
                DescriptorSourceTest.defaultAromaticity(), DescriptorSource.getDescriptorCalculator(512), false, () -> false, tmpProgress::add);
        FeatureMatrix tmpParallel = DescriptorSource.buildDescriptorMatrix(tmpMolecules, tmpDescriptors,
                DescriptorSourceTest.defaultAromaticity(), DescriptorSource.getDescriptorCalculator(512), true, () -> false, aProgress -> { });
        Assertions.assertEquals(2 + 512 + 1 + 881, tmpSequential.getColumnCount());
        Assertions.assertArrayEquals(tmpSequential.getDataCopy(), tmpParallel.getDataCopy());
        Assertions.assertTrue(tmpProgress.size() > 1);
        for (int i = 1; i < tmpProgress.size(); i++) {
            Assertions.assertTrue(tmpProgress.get(i) > tmpProgress.get(i - 1));
        }
        Assertions.assertEquals(1.0, tmpProgress.getLast(), 1.0e-12);
        DescriptorSource tmpSource = new DescriptorSource(tmpDescriptors, IMoleculeFragmenter.ElectronDonationModelOption.DAYLIGHT,
                IMoleculeFragmenter.CycleFinderOption.CDK_AROMATIC_SET, 512, true, null);
        Assertions.assertArrayEquals(tmpSequential.getDataCopy(), tmpSource.calculate(tmpMolecules, () -> false).getDataCopy());
        Assertions.assertEquals(512, tmpSource.getCircularFingerprintSize());
        Assertions.assertTrue(tmpSource.isParallelCalculation());
        Assertions.assertArrayEquals(tmpDescriptors, tmpSource.getDescriptors());
    }
    //
    /**
     * Tests that the calculation is aborted with a cancellation exception if the supplier returns true, before and
     * during the calculation, and if the thread is interrupted.
     */
    @Test
    void testCancellation() {
        List<MoleculeDataModel> tmpMolecules = DescriptorSourceTest.createMolecules(60);
        Descriptor[] tmpDescriptors = {Descriptor.TPSA, Descriptor.ATOM_COUNT_HEAVY};
        DescriptorSource tmpSource = new DescriptorSource(tmpDescriptors, IMoleculeFragmenter.ElectronDonationModelOption.DAYLIGHT,
                IMoleculeFragmenter.CycleFinderOption.CDK_AROMATIC_SET, 1024, false, null);
        Assertions.assertThrows(CancellationException.class, () -> tmpSource.calculate(tmpMolecules, () -> true));
        //cancelled after the preparation of the molecules and the first chunk: queried once per molecule, before and
        // after every chunk
        AtomicInteger tmpQueries = new AtomicInteger();
        List<Double> tmpProgress = new ArrayList<>();
        Assertions.assertThrows(CancellationException.class, () -> tmpSource.calculate(tmpMolecules,
                () -> tmpQueries.incrementAndGet() > tmpMolecules.size() + 2, tmpProgress::add));
        Assertions.assertEquals(1, tmpProgress.size());
        Assertions.assertTrue(tmpProgress.getFirst() < 1.0);
        //cancelled during the first chunk: its values are not used and no progress is reported
        AtomicInteger tmpChunkQueries = new AtomicInteger();
        List<Double> tmpChunkProgress = new ArrayList<>();
        Assertions.assertThrows(CancellationException.class, () -> tmpSource.calculate(tmpMolecules,
                () -> tmpChunkQueries.incrementAndGet() > tmpMolecules.size() + 1, tmpChunkProgress::add));
        Assertions.assertEquals(tmpMolecules.size() + 2, tmpChunkQueries.get());
        Assertions.assertTrue(tmpChunkProgress.isEmpty());
        Thread.currentThread().interrupt();
        try {
            Assertions.assertThrows(CancellationException.class, () -> tmpSource.calculate(tmpMolecules, () -> false));
        } finally {
            //clears the interrupted flag
            Thread.interrupted();
        }
        Assertions.assertEquals(tmpMolecules.size(), tmpSource.calculate(tmpMolecules, () -> false).getRowCount());
    }
    //
    /**
     * Tests the creation of aromaticity models, the reuse of the descriptor calculator and the checks of the
     * constructor.
     */
    @Test
    void testAromaticityModelsCalculatorAndChecks() {
        for (IMoleculeFragmenter.ElectronDonationModelOption tmpModel : IMoleculeFragmenter.ElectronDonationModelOption.values()) {
            for (IMoleculeFragmenter.CycleFinderOption tmpCycleFinder : IMoleculeFragmenter.CycleFinderOption.values()) {
                Assertions.assertNotNull(DescriptorSource.createAromaticityModel(tmpModel, tmpCycleFinder));
            }
        }
        Assertions.assertSame(DescriptorSource.getDescriptorCalculator(1024), DescriptorSource.getDescriptorCalculator(1024));
        Assertions.assertEquals(2048, DescriptorSource.getDescriptorCalculator(2048).getCircularFingerprintSize());
        Assertions.assertThrows(IllegalArgumentException.class, () -> new DescriptorSource(new Descriptor[0],
                IMoleculeFragmenter.ElectronDonationModelOption.DAYLIGHT, IMoleculeFragmenter.CycleFinderOption.CDK_AROMATIC_SET, 0, false, null));
        Assertions.assertThrows(NullPointerException.class, () -> new DescriptorSource(new Descriptor[] {null},
                IMoleculeFragmenter.ElectronDonationModelOption.DAYLIGHT, IMoleculeFragmenter.CycleFinderOption.CDK_AROMATIC_SET, 1024, false, null));
        DescriptorSource tmpEmptySource = new DescriptorSource(new Descriptor[0], IMoleculeFragmenter.ElectronDonationModelOption.DAYLIGHT,
                IMoleculeFragmenter.CycleFinderOption.CDK_AROMATIC_SET, 1024, false, null);
        FeatureMatrix tmpEmpty = tmpEmptySource.calculate(DescriptorSourceTest.createMolecules(3), () -> false);
        Assertions.assertEquals(3, tmpEmpty.getRowCount());
        Assertions.assertEquals(0, tmpEmpty.getColumnCount());
        Assertions.assertEquals(DescriptorSource.ID, tmpEmptySource.getId());
        Assertions.assertFalse(tmpEmptySource.getDisplayName().isBlank());
    }
}
