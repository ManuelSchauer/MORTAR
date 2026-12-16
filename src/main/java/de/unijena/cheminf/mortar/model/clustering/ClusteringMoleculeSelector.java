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

import java.util.ArrayList;
import java.util.Collection;
import java.util.Comparator;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;

/**
 * Assembles the molecules of a clustering job (a descriptor calculation or a clustering) in a canonical order that
 * does not depend on the current order of the molecules list, which changes when the user sorts the molecules table.
 * The order matters because the result of ART-2A depends on the order of the rows.
 * <p>
 * The canonical order is the import order of the molecules: the position of every molecule in the molecules list is
 * recorded when the list is still in import order (the molecules tab is created directly after the import, before the
 * user can sort it), see {@link #ClusteringMoleculeSelector(List)}. Molecules that were not recorded (not expected) come
 * after the recorded ones, ordered by unique SMILES and then by name; the sort is stable, so molecules with equal SMILES
 * and name keep their relative order.
 * <p>
 * Selection rule, the same as for the fragmentation: the molecules whose selection check box in the molecules tab is
 * set; for a fragments or items tab, additionally only the molecules that underwent its fragmentation, see
 * {@link #select(List, String)}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ClusteringMoleculeSelector {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Order of molecules that were not recorded: by unique SMILES, then by name (a missing name first).
     */
    private static final Comparator<MoleculeDataModel> UNRECORDED_ORDER = Comparator
            .comparing(MoleculeDataModel::getUniqueSmiles, Comparator.nullsFirst(Comparator.naturalOrder()))
            .thenComparing(MoleculeDataModel::getName, Comparator.nullsFirst(Comparator.naturalOrder()));
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Import position of every recorded molecule, by identity (two molecules can have the same SMILES and name).
     */
    private final Map<MoleculeDataModel, Integer> importPositionMap;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, records the order of the given list as canonical order; the list is not kept.
     *
     * @param aMoleculeListInImportOrder all molecules in import order, e.g. the molecules list right after the import
     * @throws NullPointerException if the list or a molecule is null
     */
    public ClusteringMoleculeSelector(List<MoleculeDataModel> aMoleculeListInImportOrder) throws NullPointerException {
        Objects.requireNonNull(aMoleculeListInImportOrder, "Given molecule list is null.");
        this.importPositionMap = new IdentityHashMap<>(aMoleculeListInImportOrder.size() * 2);
        for (int i = 0; i < aMoleculeListInImportOrder.size(); i++) {
            //the first position counts if a molecule is in the list twice
            this.importPositionMap.putIfAbsent(Objects.requireNonNull(aMoleculeListInImportOrder.get(i), "A given molecule is null."), i);
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the molecules of a job from the given list in canonical order: the selected molecules (selection check box
     * of the molecules tab) and, if a fragmentation is given, only those of them that underwent the fragmentation.
     *
     * @param aMoleculeList molecules, e.g. the molecules list in its current (possibly sorted) order
     * @param aFragmentationName name of the fragmentation the molecules must have undergone; null for no such condition
     * @return new list in canonical order, empty if no molecule fulfils the conditions
     * @throws NullPointerException if the list or a molecule is null
     */
    public List<MoleculeDataModel> select(List<MoleculeDataModel> aMoleculeList, String aFragmentationName) throws NullPointerException {
        return this.sort(ClusteringMoleculeSelector.filter(aMoleculeList, aFragmentationName));
    }
    //
    /**
     * Returns the given molecules in canonical order, see the class description; the given collection is not changed.
     *
     * @param aMolecules molecules
     * @return new list in canonical order
     * @throws NullPointerException if the collection or a molecule is null
     */
    public List<MoleculeDataModel> sort(Collection<MoleculeDataModel> aMolecules) throws NullPointerException {
        Objects.requireNonNull(aMolecules, "Given molecules are null.");
        List<MoleculeDataModel> tmpRecorded = new ArrayList<>(aMolecules.size());
        List<MoleculeDataModel> tmpUnrecorded = new ArrayList<>(0);
        for (MoleculeDataModel tmpMolecule : aMolecules) {
            Objects.requireNonNull(tmpMolecule, "A given molecule is null.");
            (this.importPositionMap.containsKey(tmpMolecule) ? tmpRecorded : tmpUnrecorded).add(tmpMolecule);
        }
        tmpRecorded.sort(Comparator.comparingInt(this.importPositionMap::get));
        //a stable sort
        tmpUnrecorded.sort(ClusteringMoleculeSelector.UNRECORDED_ORDER);
        tmpRecorded.addAll(tmpUnrecorded);
        return tmpRecorded;
    }
    //
    /**
     * Returns whether the given molecule was recorded in the canonical order.
     *
     * @param aMolecule molecule
     * @return true if the molecule has an import position
     */
    public boolean isRecorded(MoleculeDataModel aMolecule) {
        return this.importPositionMap.containsKey(aMolecule);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Returns the selected molecules of the given list in its order and, if a fragmentation is given, only those that
     * underwent the fragmentation.
     *
     * @param aMoleculeList molecules
     * @param aFragmentationName name of the fragmentation the molecules must have undergone; null for no such condition
     * @return new list in the order of the given list
     * @throws NullPointerException if the list or a molecule is null
     */
    public static List<MoleculeDataModel> filter(List<MoleculeDataModel> aMoleculeList, String aFragmentationName) throws NullPointerException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        List<MoleculeDataModel> tmpSelected = new ArrayList<>(aMoleculeList.size());
        for (MoleculeDataModel tmpMolecule : aMoleculeList) {
            Objects.requireNonNull(tmpMolecule, "A given molecule is null.");
            if (tmpMolecule.isSelected() && (aFragmentationName == null || tmpMolecule.hasMoleculeUndergoneSpecificFragmentation(aFragmentationName))) {
                tmpSelected.add(tmpMolecule);
            }
        }
        return tmpSelected;
    }
    //</editor-fold>
}
