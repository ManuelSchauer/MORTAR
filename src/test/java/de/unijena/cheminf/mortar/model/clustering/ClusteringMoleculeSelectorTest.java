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

package de.unijena.cheminf.mortar.model.clustering;

import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Random;

/**
 * Tests of {@link ClusteringMoleculeSelector}: canonical order independent of the order of the list, selection and
 * fragmentation conditions, order of molecules that were not recorded.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringMoleculeSelectorTest {
    /**
     * Name of the fragmentation of the tests.
     */
    private static final String FRAGMENTATION = "Test fragmentation";
    //
    /**
     * Whatever the order of the list (e.g. after sorting the molecules table), the selected molecules are returned in
     * import order; molecules with the same SMILES and name are told apart by identity.
     */
    @Test
    public void canonicalOrderTest() {
        List<MoleculeDataModel> tmpImportOrder = new ArrayList<>();
        for (int i = 0; i < 30; i++) {
            //duplicates of SMILES and name
            tmpImportOrder.add(new MoleculeDataModel(i % 3 == 0 ? "CCO" : "C" + "C".repeat(i), i % 3 == 0 ? "same" : "m" + i, new HashMap<>()));
        }
        ClusteringMoleculeSelector tmpSelector = new ClusteringMoleculeSelector(tmpImportOrder);
        Random tmpRandom = new Random(3L);
        for (int tmpRepetition = 0; tmpRepetition < 5; tmpRepetition++) {
            List<MoleculeDataModel> tmpShuffled = new ArrayList<>(tmpImportOrder);
            Collections.shuffle(tmpShuffled, tmpRandom);
            List<MoleculeDataModel> tmpSelected = tmpSelector.select(tmpShuffled, null);
            Assertions.assertEquals(tmpImportOrder.size(), tmpSelected.size());
            for (int i = 0; i < tmpImportOrder.size(); i++) {
                Assertions.assertSame(tmpImportOrder.get(i), tmpSelected.get(i));
            }
        }
        //the given list is not changed
        List<MoleculeDataModel> tmpReversed = new ArrayList<>(tmpImportOrder.reversed());
        List<MoleculeDataModel> tmpCopy = new ArrayList<>(tmpReversed);
        tmpSelector.sort(tmpReversed);
        Assertions.assertEquals(tmpCopy, tmpReversed);
    }
    //
    /**
     * Only selected molecules are returned; with a fragmentation, only the selected ones that underwent it.
     */
    @Test
    public void selectionTest() {
        List<MoleculeDataModel> tmpMolecules = ClusteringTestUtil.createMolecules(10);
        for (int i = 0; i < tmpMolecules.size(); i++) {
            //molecules 0 to 5 underwent the fragmentation, the even ones are selected
            if (i <= 5) {
                tmpMolecules.get(i).getAllFragments().put(ClusteringMoleculeSelectorTest.FRAGMENTATION, new ArrayList<>());
            }
            tmpMolecules.get(i).setSelection(i % 2 == 0);
        }
        ClusteringMoleculeSelector tmpSelector = new ClusteringMoleculeSelector(tmpMolecules);
        List<MoleculeDataModel> tmpReversed = tmpMolecules.reversed();
        Assertions.assertEquals(List.of(tmpMolecules.get(0), tmpMolecules.get(2), tmpMolecules.get(4), tmpMolecules.get(6), tmpMolecules.get(8)),
                tmpSelector.select(tmpReversed, null));
        Assertions.assertEquals(List.of(tmpMolecules.get(0), tmpMolecules.get(2), tmpMolecules.get(4)),
                tmpSelector.select(tmpReversed, ClusteringMoleculeSelectorTest.FRAGMENTATION));
        //filter keeps the order of the given list
        Assertions.assertEquals(List.of(tmpMolecules.get(4), tmpMolecules.get(2), tmpMolecules.get(0)),
                ClusteringMoleculeSelector.filter(tmpReversed, ClusteringMoleculeSelectorTest.FRAGMENTATION));
        //nothing selected or no selected molecule underwent the fragmentation
        for (MoleculeDataModel tmpMolecule : tmpMolecules) {
            tmpMolecule.setSelection(false);
        }
        Assertions.assertTrue(tmpSelector.select(tmpMolecules, null).isEmpty());
        tmpMolecules.get(7).setSelection(true);
        Assertions.assertEquals(List.of(tmpMolecules.get(7)), tmpSelector.select(tmpMolecules, null));
        Assertions.assertTrue(tmpSelector.select(tmpMolecules, ClusteringMoleculeSelectorTest.FRAGMENTATION).isEmpty());
        Assertions.assertTrue(tmpSelector.select(tmpMolecules, "Other fragmentation").isEmpty());
    }
    //
    /**
     * Molecules that were not recorded come after the recorded ones, ordered by SMILES and name, stable for equal keys.
     */
    @Test
    public void unrecordedMoleculesTest() {
        MoleculeDataModel tmpRecorded = new MoleculeDataModel("Z", "recorded", new HashMap<>());
        ClusteringMoleculeSelector tmpSelector = new ClusteringMoleculeSelector(List.of(tmpRecorded));
        MoleculeDataModel tmpB = new MoleculeDataModel("CC", "b", new HashMap<>());
        MoleculeDataModel tmpA = new MoleculeDataModel("CC", "a", new HashMap<>());
        MoleculeDataModel tmpFirst = new MoleculeDataModel("C", "x", new HashMap<>());
        MoleculeDataModel tmpDuplicate1 = new MoleculeDataModel("O", "d", new HashMap<>());
        MoleculeDataModel tmpDuplicate2 = new MoleculeDataModel("O", "d", new HashMap<>());
        Assertions.assertFalse(tmpSelector.isRecorded(tmpA));
        Assertions.assertTrue(tmpSelector.isRecorded(tmpRecorded));
        List<MoleculeDataModel> tmpSorted = tmpSelector.sort(List.of(tmpDuplicate1, tmpB, tmpRecorded, tmpA, tmpDuplicate2, tmpFirst));
        Assertions.assertEquals(6, tmpSorted.size());
        Assertions.assertSame(tmpRecorded, tmpSorted.get(0));
        Assertions.assertSame(tmpFirst, tmpSorted.get(1));
        Assertions.assertSame(tmpA, tmpSorted.get(2));
        Assertions.assertSame(tmpB, tmpSorted.get(3));
        Assertions.assertSame(tmpDuplicate1, tmpSorted.get(4));
        Assertions.assertSame(tmpDuplicate2, tmpSorted.get(5));
        //without any recorded molecule, e.g. before the molecules tab exists
        Assertions.assertEquals(List.of(tmpFirst, tmpA, tmpB), new ClusteringMoleculeSelector(List.of()).sort(List.of(tmpB, tmpFirst, tmpA)));
    }
}
