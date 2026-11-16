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

import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;
import java.util.function.DoubleConsumer;

/**
 * Feature source of the fragment fingerprint of a fragmentation: one column per fragment of the dictionary, with the
 * frequency of the fragment in the molecule (type {@link FeatureType#COUNT}) or its presence (type
 * {@link FeatureType#BIT}).
 * <p>
 * The dictionary consists of the fragments of the given fragmentation (keys of
 * {@link MoleculeDataModel#getFragmentFrequencyOfSpecificFragmentation(String)}, i.e. the unique SMILES codes) that
 * occur in at least {@link #MINIMUM_MOLECULE_FREQUENCY} of the given molecules, sorted by descending molecule frequency
 * and then by SMILES, so that the column order is reproducible. Molecules that did not undergo the fragmentation get a
 * row of zeros. The columns are named by the SMILES codes of the fragments, their group is the name of the fragmentation
 * and their kind {@link FeatureKind#FRAGMENT}.
 * <p>
 * The fragment fingerprint of the previous MORTAR clustering in its plain form (all fragments above the minimum
 * frequency, no limit of the number of fragments, no selection of fragments), implemented without the
 * FragmentFingerprints library.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class FragmentFingerprintSource implements IFeatureSource {
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Id of this source, stored in its columns.
     */
    public static final String ID = "FragmentFingerprint";
    /**
     * Minimum number of molecules a fragment must occur in to become a column; a fragment that occurs in a single
     * molecule cannot make molecules similar.
     */
    public static final int MINIMUM_MOLECULE_FREQUENCY = 2;
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Name of the fragmentation whose fragment frequencies are used.
     */
    private final String fragmentationName;
    /**
     * Type of the columns, BIT or COUNT.
     */
    private final FeatureType featureType;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor.
     *
     * @param aFragmentationName name of the fragmentation whose fragment frequencies are used
     * @param aFeatureType type of the columns: {@link FeatureType#COUNT} for the frequencies, {@link FeatureType#BIT}
     *                     for the presence of the fragments
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the type is CONTINUOUS
     */
    public FragmentFingerprintSource(String aFragmentationName, FeatureType aFeatureType) throws NullPointerException, IllegalArgumentException {
        this.fragmentationName = Objects.requireNonNull(aFragmentationName, "Given fragmentation name is null.");
        this.featureType = Objects.requireNonNull(aFeatureType, "Given feature type is null.");
        if (aFeatureType == FeatureType.CONTINUOUS) {
            throw new IllegalArgumentException("The fragment fingerprint is of type BIT or COUNT.");
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * {@inheritDoc}
     */
    @Override
    public String getId() {
        return FragmentFingerprintSource.ID;
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    public String getDisplayName() {
        return String.format(Message.get("FragmentFingerprintSource.displayName"), this.fragmentationName);
    }
    //
    /**
     * Calculates the fragment fingerprint of the given molecules, see the class description. The cancellation is
     * checked before every molecule of both passes (dictionary and values).
     *
     * @param aMoleculeList molecules
     * @param anIsCancelledSupplier queried regularly during the calculation; if it returns true, the calculation is
     *                              aborted with a {@link CancellationException}
     * @param aProgressConsumer receives the progress of the calculation as fraction between 0 and 1
     * @return feature matrix of the fragment fingerprint, may have zero columns
     * @throws NullPointerException if a parameter or a molecule is null
     * @throws CancellationException if the calculation was cancelled or the calculating thread was interrupted
     */
    @Override
    public FeatureMatrix calculate(List<MoleculeDataModel> aMoleculeList, BooleanSupplier anIsCancelledSupplier,
                                   DoubleConsumer aProgressConsumer) throws NullPointerException, CancellationException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        Objects.requireNonNull(aProgressConsumer, "Given progress consumer is null.");
        int tmpNumberOfMolecules = aMoleculeList.size();
        //pass 1: in how many molecules every fragment occurs
        Map<String, Integer> tmpMoleculeFrequencyMap = new HashMap<>();
        for (int i = 0; i < tmpNumberOfMolecules; i++) {
            this.checkCancellation(anIsCancelledSupplier);
            for (String tmpSmiles : this.getFragmentFrequencies(aMoleculeList.get(i)).keySet()) {
                tmpMoleculeFrequencyMap.merge(tmpSmiles, 1, Integer::sum);
            }
            aProgressConsumer.accept(0.5 * (i + 1) / tmpNumberOfMolecules);
        }
        List<String> tmpDictionary = new ArrayList<>();
        for (Map.Entry<String, Integer> tmpEntry : tmpMoleculeFrequencyMap.entrySet()) {
            if (tmpEntry.getValue() >= FragmentFingerprintSource.MINIMUM_MOLECULE_FREQUENCY) {
                tmpDictionary.add(tmpEntry.getKey());
            }
        }
        tmpDictionary.sort(Comparator.comparing((String aSmiles) -> -tmpMoleculeFrequencyMap.get(aSmiles))
                .thenComparing(Comparator.naturalOrder()));
        //pass 2: values
        int tmpColumnCount = tmpDictionary.size();
        float[][] tmpData = new float[tmpNumberOfMolecules][tmpColumnCount];
        boolean tmpIsCount = this.featureType == FeatureType.COUNT;
        for (int i = 0; i < tmpNumberOfMolecules; i++) {
            this.checkCancellation(anIsCancelledSupplier);
            Map<String, Integer> tmpFrequencies = this.getFragmentFrequencies(aMoleculeList.get(i));
            if (!tmpFrequencies.isEmpty()) {
                for (int j = 0; j < tmpColumnCount; j++) {
                    Integer tmpFrequency = tmpFrequencies.get(tmpDictionary.get(j));
                    if (tmpFrequency != null && tmpFrequency > 0) {
                        tmpData[i][j] = tmpIsCount ? tmpFrequency : 1.0f;
                    }
                }
            }
            aProgressConsumer.accept(0.5 + 0.5 * (i + 1) / tmpNumberOfMolecules);
        }
        List<FeatureColumn> tmpColumns = new ArrayList<>(tmpColumnCount);
        for (String tmpSmiles : tmpDictionary) {
            tmpColumns.add(FeatureColumn.of(tmpSmiles, this.featureType, FragmentFingerprintSource.ID, this.fragmentationName,
                    FeatureKind.FRAGMENT));
        }
        aProgressConsumer.accept(1.0);
        return FeatureMatrix.wrap(aMoleculeList, tmpColumns, tmpData);
    }
    //
    /**
     * Returns the name of the fragmentation whose fragment frequencies are used.
     *
     * @return fragmentation name
     */
    public String getFragmentationName() {
        return this.fragmentationName;
    }
    //
    /**
     * Returns the type of the columns, BIT or COUNT.
     *
     * @return feature type
     */
    public FeatureType getFeatureType() {
        return this.featureType;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Returns the fragment frequencies of the given molecule in the fragmentation of this source.
     *
     * @param aMolecule molecule
     * @return map of unique SMILES to frequency; empty if the molecule did not undergo the fragmentation
     * @throws NullPointerException if the molecule is null
     */
    private Map<String, Integer> getFragmentFrequencies(MoleculeDataModel aMolecule) throws NullPointerException {
        Objects.requireNonNull(aMolecule, "A given molecule is null.");
        Map<String, Integer> tmpFrequencies = aMolecule.getFragmentFrequencyOfSpecificFragmentation(this.fragmentationName);
        return tmpFrequencies == null ? Collections.emptyMap() : tmpFrequencies;
    }
    //
    /**
     * Throws a cancellation exception if the calculation was cancelled or the thread was interrupted.
     *
     * @param anIsCancelledSupplier returns true if the calculation is to be aborted
     * @throws CancellationException if the calculation is to be aborted
     */
    private void checkCancellation(BooleanSupplier anIsCancelledSupplier) throws CancellationException {
        if (anIsCancelledSupplier.getAsBoolean() || Thread.currentThread().isInterrupted()) {
            throw new CancellationException("Fragment fingerprint calculation cancelled.");
        }
    }
    //</editor-fold>
}
