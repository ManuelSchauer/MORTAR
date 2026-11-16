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

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.concurrent.CancellationException;

/**
 * Tests for {@link FragmentFingerprintSource}, the fragment fingerprint part of the tests of the previous
 * FeatureMatrixBuilder.
 *
 * @author Manuel Schauer
 */
class FragmentFingerprintSourceTest {
    /**
     * Name of the test fragmentation.
     */
    private static final String FRAGMENTATION_NAME = "TestFragmentation";
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    FragmentFingerprintSourceTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Creates a molecule data model with the given fragment frequencies for the test fragmentation.
     *
     * @param aName name of the molecule
     * @param aFrequencies fragment frequencies, null if the molecule was not fragmented
     * @return molecule data model
     */
    private static MoleculeDataModel createMolecule(String aName, Map<String, Integer> aFrequencies) {
        MoleculeDataModel tmpMolecule = new MoleculeDataModel("C", aName, new HashMap<>());
        if (aFrequencies != null) {
            tmpMolecule.getFragmentFrequencies().put(FragmentFingerprintSourceTest.FRAGMENTATION_NAME, aFrequencies);
        }
        return tmpMolecule;
    }
    //
    /**
     * Creates the test molecules: "C" occurs in three molecules, "O" and "N" in two, "S" in one; the last molecule was
     * not fragmented.
     *
     * @return test molecules
     */
    private static List<MoleculeDataModel> createMolecules() {
        return List.of(
                FragmentFingerprintSourceTest.createMolecule("m1", Map.of("C", 2, "O", 1, "S", 4)),
                FragmentFingerprintSourceTest.createMolecule("m2", Map.of("C", 1, "N", 3)),
                FragmentFingerprintSourceTest.createMolecule("m3", Map.of("C", 5, "O", 2, "N", 1)),
                FragmentFingerprintSourceTest.createMolecule("m4", null));
    }
    //
    /**
     * Tests the count fingerprint: the dictionary (minimum molecule frequency 2), the column order (descending
     * molecule frequency, then SMILES), the values, the zero row of a molecule without fragmentation and the columns.
     */
    @Test
    void testCountFingerprint() {
        List<MoleculeDataModel> tmpMolecules = FragmentFingerprintSourceTest.createMolecules();
        FragmentFingerprintSource tmpSource = new FragmentFingerprintSource(FragmentFingerprintSourceTest.FRAGMENTATION_NAME, FeatureType.COUNT);
        List<Double> tmpProgress = new ArrayList<>();
        FeatureMatrix tmpMatrix = tmpSource.calculate(tmpMolecules, () -> false, tmpProgress::add);
        Assertions.assertEquals(List.of("C", "N", "O"), tmpMatrix.getColumns().stream().map(FeatureColumn::name).toList());
        Assertions.assertArrayEquals(new float[] {2, 0, 1}, tmpMatrix.getRowValues(0));
        Assertions.assertArrayEquals(new float[] {1, 3, 0}, tmpMatrix.getRowValues(1));
        Assertions.assertArrayEquals(new float[] {5, 1, 2}, tmpMatrix.getRowValues(2));
        Assertions.assertArrayEquals(new float[] {0, 0, 0}, tmpMatrix.getRowValues(3));
        for (FeatureColumn tmpColumn : tmpMatrix.getColumns()) {
            Assertions.assertEquals(FeatureType.COUNT, tmpColumn.type());
            Assertions.assertEquals(FeatureKind.FRAGMENT, tmpColumn.kind());
            Assertions.assertEquals(FragmentFingerprintSource.ID, tmpColumn.sourceId());
            Assertions.assertEquals(FragmentFingerprintSourceTest.FRAGMENTATION_NAME, tmpColumn.groupName());
        }
        Assertions.assertSame(tmpMolecules.get(3), tmpMatrix.getMolecule(3));
        Assertions.assertEquals(1.0, tmpProgress.getLast());
        Assertions.assertTrue(tmpSource.getDisplayName().contains(FragmentFingerprintSourceTest.FRAGMENTATION_NAME));
    }
    //
    /**
     * Tests the bit fingerprint and a fragmentation that no molecule underwent (no columns).
     */
    @Test
    void testBitFingerprintAndUnknownFragmentation() {
        List<MoleculeDataModel> tmpMolecules = FragmentFingerprintSourceTest.createMolecules();
        FeatureMatrix tmpMatrix = new FragmentFingerprintSource(FragmentFingerprintSourceTest.FRAGMENTATION_NAME, FeatureType.BIT)
                .calculate(tmpMolecules, () -> false);
        Assertions.assertArrayEquals(new float[] {1, 1, 1}, tmpMatrix.getRowValues(2));
        Assertions.assertArrayEquals(new float[] {1, 1, 0}, tmpMatrix.getRowValues(1));
        Assertions.assertEquals(FeatureType.BIT, tmpMatrix.getColumn(0).type());
        FeatureMatrix tmpEmpty = new FragmentFingerprintSource("Other", FeatureType.BIT).calculate(tmpMolecules, () -> false);
        Assertions.assertEquals(0, tmpEmpty.getColumnCount());
        Assertions.assertEquals(4, tmpEmpty.getRowCount());
        Assertions.assertThrows(IllegalArgumentException.class, () -> new FragmentFingerprintSource("Other", FeatureType.CONTINUOUS));
    }
    //
    /**
     * Tests that the calculation is cancelled.
     */
    @Test
    void testCancellation() {
        FragmentFingerprintSource tmpSource = new FragmentFingerprintSource(FragmentFingerprintSourceTest.FRAGMENTATION_NAME, FeatureType.COUNT);
        Assertions.assertThrows(CancellationException.class, () -> tmpSource.calculate(FragmentFingerprintSourceTest.createMolecules(), () -> true));
    }
}
