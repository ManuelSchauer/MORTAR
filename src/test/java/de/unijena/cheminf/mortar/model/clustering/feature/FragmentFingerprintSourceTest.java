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
     * Creates the test molecules of the limits: ten fragmented molecules and one without fragmentation (not counted
     * for the shares). "O" (one heavy atom) occurs in 10 molecules, "C(=O)O" in 9, "c1ccccc1" in 5, "CC" in 3, "N" and
     * "*C" (one heavy atom besides the pseudo atom) in 2, "S" in 1.
     *
     * @return test molecules
     */
    private static List<MoleculeDataModel> createLimitMolecules() {
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>();
        for (int i = 0; i < 10; i++) {
            Map<String, Integer> tmpFrequencies = new HashMap<>();
            tmpFrequencies.put("O", 1);
            if (i < 9) {
                tmpFrequencies.put("C(=O)O", 2);
            }
            if (i < 5) {
                tmpFrequencies.put("c1ccccc1", 1);
            }
            if (i < 3) {
                tmpFrequencies.put("CC", 1);
            }
            if (i < 2) {
                tmpFrequencies.put("N", 1);
            } else if (i < 4) {
                tmpFrequencies.put("*C", 1);
            }
            if (i == 9) {
                tmpFrequencies.put("S", 1);
            }
            tmpMolecules.add(FragmentFingerprintSourceTest.createMolecule("m" + i, tmpFrequencies));
        }
        tmpMolecules.add(FragmentFingerprintSourceTest.createMolecule("unfragmented", null));
        return tmpMolecules;
    }
    //
    /**
     * Calculates the fingerprint of the limit molecules with the given limits.
     *
     * @param aLimits limits of the dictionary
     * @return source after the calculation
     */
    private static FragmentFingerprintSource calculateWithLimits(FragmentFingerprintSource.Limits aLimits) {
        FragmentFingerprintSource tmpSource = new FragmentFingerprintSource(FragmentFingerprintSourceTest.FRAGMENTATION_NAME, FeatureType.COUNT,
                aLimits);
        Assertions.assertNull(tmpSource.getLastDictionaryStatistics());
        FeatureMatrix tmpMatrix = tmpSource.calculate(FragmentFingerprintSourceTest.createLimitMolecules(), () -> false);
        Assertions.assertEquals(tmpSource.getLastDictionaryStatistics().numberOfColumns(), tmpMatrix.getColumnCount());
        return tmpSource;
    }
    //
    /**
     * Returns the column names of the fingerprint of the limit molecules with the given limits.
     *
     * @param aLimits limits of the dictionary
     * @return column names in column order
     */
    private static List<String> getColumnNames(FragmentFingerprintSource.Limits aLimits) {
        return new FragmentFingerprintSource(FragmentFingerprintSourceTest.FRAGMENTATION_NAME, FeatureType.COUNT, aLimits)
                .calculate(FragmentFingerprintSourceTest.createLimitMolecules(), () -> false).getColumns().stream().map(FeatureColumn::name).toList();
    }
    //
    /**
     * Tests the dictionary without limits (only the absolute minimum frequency) and its statistics; the molecule without
     * fragmentation is not counted.
     */
    @Test
    void testNoLimits() {
        Assertions.assertEquals(List.of("O", "C(=O)O", "c1ccccc1", "CC", "*C", "N"),
                FragmentFingerprintSourceTest.getColumnNames(FragmentFingerprintSource.Limits.NONE));
        FragmentFingerprintSource.DictionaryStatistics tmpStatistics = FragmentFingerprintSourceTest.calculateWithLimits(
                FragmentFingerprintSource.Limits.NONE).getLastDictionaryStatistics();
        Assertions.assertEquals(new FragmentFingerprintSource.DictionaryStatistics(FragmentFingerprintSource.Limits.NONE, 10, 7, 0, 1, 0, 0, 0, 6),
                tmpStatistics);
    }
    //
    /**
     * Tests the maximum share: a fragment in more than the share of the fragmented molecules is dropped, one in exactly
     * the share is kept, and 1 drops none.
     */
    @Test
    void testMaximumShare() {
        FragmentFingerprintSource.Limits tmpLimits = new FragmentFingerprintSource.Limits(0.9, 0.0, Integer.MAX_VALUE, 1);
        Assertions.assertEquals(List.of("C(=O)O", "c1ccccc1", "CC", "*C", "N"), FragmentFingerprintSourceTest.getColumnNames(tmpLimits));
        Assertions.assertEquals(1, FragmentFingerprintSourceTest.calculateWithLimits(tmpLimits).getLastDictionaryStatistics().droppedByMaximumShare());
        Assertions.assertEquals(List.of("c1ccccc1", "CC", "*C", "N"),
                FragmentFingerprintSourceTest.getColumnNames(new FragmentFingerprintSource.Limits(0.8, 0.0, Integer.MAX_VALUE, 1)));
    }
    //
    /**
     * Tests the minimum share: a fragment in less than the share of the fragmented molecules (the molecule without
     * fragmentation does not count) is dropped, one in exactly the share is kept, and the absolute minimum of two
     * molecules applies in addition and first.
     */
    @Test
    void testMinimumShare() {
        //2 of the 10 fragmented molecules are exactly 20 %
        Assertions.assertEquals(List.of("O", "C(=O)O", "c1ccccc1", "CC", "*C", "N"),
                FragmentFingerprintSourceTest.getColumnNames(new FragmentFingerprintSource.Limits(1.0, 0.2, Integer.MAX_VALUE, 1)));
        FragmentFingerprintSource.Limits tmpLimits = new FragmentFingerprintSource.Limits(1.0, 0.25, Integer.MAX_VALUE, 1);
        Assertions.assertEquals(List.of("O", "C(=O)O", "c1ccccc1", "CC"), FragmentFingerprintSourceTest.getColumnNames(tmpLimits));
        FragmentFingerprintSource.DictionaryStatistics tmpStatistics = FragmentFingerprintSourceTest.calculateWithLimits(tmpLimits)
                .getLastDictionaryStatistics();
        Assertions.assertEquals(1, tmpStatistics.droppedByMinimumFrequency());
        Assertions.assertEquals(2, tmpStatistics.droppedByMinimumShare());
    }
    //
    /**
     * Tests the maximum number of fragments: the most frequent ones are kept, equally frequent ones in the order of
     * their SMILES codes.
     */
    @Test
    void testMaximumNumber() {
        FragmentFingerprintSource.Limits tmpLimits = new FragmentFingerprintSource.Limits(1.0, 0.0, 2, 1);
        Assertions.assertEquals(List.of("O", "C(=O)O"), FragmentFingerprintSourceTest.getColumnNames(tmpLimits));
        Assertions.assertEquals(4, FragmentFingerprintSourceTest.calculateWithLimits(tmpLimits).getLastDictionaryStatistics().droppedByMaximumNumber());
        //"*C" and "N" occur in two molecules each, "*C" comes first by its SMILES code
        Assertions.assertEquals(List.of("O", "C(=O)O", "c1ccccc1", "CC", "*C"),
                FragmentFingerprintSourceTest.getColumnNames(new FragmentFingerprintSource.Limits(1.0, 0.0, 5, 1)));
    }
    //
    /**
     * Tests the minimum number of heavy atoms: hydrogen and pseudo atoms are not counted, 1 drops none, and a fragment
     * is counted for this limit before the frequency limits.
     */
    @Test
    void testMinimumNumberOfHeavyAtoms() {
        Assertions.assertEquals(1, FragmentFingerprintSource.countHeavyAtoms("O"));
        Assertions.assertEquals(1, FragmentFingerprintSource.countHeavyAtoms("*C"));
        Assertions.assertEquals(1, FragmentFingerprintSource.countHeavyAtoms("[H]O[H]"));
        Assertions.assertEquals(6, FragmentFingerprintSource.countHeavyAtoms("c1ccccc1"));
        Assertions.assertEquals(0, FragmentFingerprintSource.countHeavyAtoms("[H][H]"));
        Assertions.assertEquals(-1, FragmentFingerprintSource.countHeavyAtoms("C1CC"));
        FragmentFingerprintSource.Limits tmpLimits = new FragmentFingerprintSource.Limits(1.0, 0.0, Integer.MAX_VALUE, 2);
        Assertions.assertEquals(List.of("C(=O)O", "c1ccccc1", "CC"), FragmentFingerprintSourceTest.getColumnNames(tmpLimits));
        FragmentFingerprintSource.DictionaryStatistics tmpStatistics = FragmentFingerprintSourceTest.calculateWithLimits(tmpLimits)
                .getLastDictionaryStatistics();
        //"S" occurs in a single molecule but is counted for the heavy atoms, the first limit
        Assertions.assertEquals(4, tmpStatistics.droppedByHeavyAtoms());
        Assertions.assertEquals(0, tmpStatistics.droppedByMinimumFrequency());
        Assertions.assertEquals(List.of("c1ccccc1"),
                FragmentFingerprintSourceTest.getColumnNames(new FragmentFingerprintSource.Limits(1.0, 0.0, Integer.MAX_VALUE, 4)));
    }
    //
    /**
     * Tests the combination of all limits and their order: heavy atoms, minimum frequency and share, maximum share,
     * maximum number (the maximum number applies to the fragments within the shares); and the validation of the limits.
     */
    @Test
    void testCombinationAndOrderOfLimits() {
        FragmentFingerprintSource.Limits tmpLimits = new FragmentFingerprintSource.Limits(0.9, 0.25, 2, 2);
        Assertions.assertEquals(List.of("C(=O)O", "c1ccccc1"), FragmentFingerprintSourceTest.getColumnNames(tmpLimits));
        Assertions.assertEquals(new FragmentFingerprintSource.DictionaryStatistics(tmpLimits, 10, 7, 4, 0, 0, 0, 1, 2),
                FragmentFingerprintSourceTest.calculateWithLimits(tmpLimits).getLastDictionaryStatistics());
        //the maximum share drops "O" before the maximum number keeps the two most frequent fragments
        FragmentFingerprintSource.Limits tmpShareAndNumber = new FragmentFingerprintSource.Limits(0.9, 0.0, 2, 1);
        Assertions.assertEquals(List.of("C(=O)O", "c1ccccc1"), FragmentFingerprintSourceTest.getColumnNames(tmpShareAndNumber));
        Assertions.assertEquals(new FragmentFingerprintSource.DictionaryStatistics(tmpShareAndNumber, 10, 7, 0, 1, 0, 1, 3, 2),
                FragmentFingerprintSourceTest.calculateWithLimits(tmpShareAndNumber).getLastDictionaryStatistics());
        //"O" exceeds the maximum share and has too few heavy atoms: counted for the heavy atoms
        FragmentFingerprintSource.Limits tmpShareAndAtoms = new FragmentFingerprintSource.Limits(0.9, 0.0, Integer.MAX_VALUE, 2);
        Assertions.assertEquals(0, FragmentFingerprintSourceTest.calculateWithLimits(tmpShareAndAtoms).getLastDictionaryStatistics().droppedByMaximumShare());
        Assertions.assertThrows(IllegalArgumentException.class, () -> new FragmentFingerprintSource.Limits(0.0, 0.0, 1, 1));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new FragmentFingerprintSource.Limits(1.1, 0.0, 1, 1));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new FragmentFingerprintSource.Limits(1.0, -0.1, 1, 1));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new FragmentFingerprintSource.Limits(1.0, 0.0, 0, 1));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new FragmentFingerprintSource.Limits(1.0, 0.0, 1, 0));
        Assertions.assertThrows(NullPointerException.class, () -> new FragmentFingerprintSource("x", FeatureType.BIT, null));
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
