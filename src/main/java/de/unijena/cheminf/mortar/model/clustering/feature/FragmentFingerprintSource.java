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

import org.openscience.cdk.exception.InvalidSmilesException;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IPseudoAtom;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;
import java.util.function.DoubleConsumer;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Feature source of the fragment fingerprint of a fragmentation: one column per fragment of the dictionary, with the
 * frequency of the fragment in the molecule (type {@link FeatureType#COUNT}) or its presence (type
 * {@link FeatureType#BIT}).
 * <p>
 * The dictionary consists of the fragments of the given fragmentation (keys of
 * {@link MoleculeDataModel#getFragmentFrequencyOfSpecificFragmentation(String)}, i.e. the unique SMILES codes) that
 * remain after the limits of the dictionary (see {@link Limits}), applied in this order to the molecule frequency of
 * every fragment (the number of the given molecules it occurs in) relative to the number of the given molecules that
 * underwent the fragmentation: fragments with fewer heavy atoms than the minimum are dropped, then fragments that
 * occur in fewer than {@link #MINIMUM_MOLECULE_FREQUENCY} molecules or in a smaller share of the molecules than the
 * minimum share, then fragments that occur in a larger share of the molecules than the maximum share; if more
 * fragments than the maximum number remain, the most frequent ones are kept. The dictionary is sorted by descending
 * molecule frequency and then by SMILES, so that the column order and the fragments kept by the maximum number are
 * reproducible. How many fragments every limit dropped is logged and available as {@link DictionaryStatistics} of the
 * last calculation. Molecules that did not undergo the fragmentation get a row of zeros. The columns are named by the
 * SMILES codes of the fragments, their group is the name of the fragmentation and their kind
 * {@link FeatureKind#FRAGMENT}.
 * <p>
 * The fragment fingerprint of the previous MORTAR clustering in its plain form (no selection of fragments beyond the
 * limits), implemented without the FragmentFingerprints library.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class FragmentFingerprintSource implements IFeatureSource {
    //<editor-fold desc="Record Limits" defaultstate="collapsed">
    /**
     * Limits of the dictionary of the fragment fingerprint, see the class description.
     *
     * @param maximumMoleculeShare a fragment that occurs in a larger share of the molecules is dropped, in (0,1]; 1
     *                             drops none
     * @param minimumMoleculeShare a fragment that occurs in a smaller share of the molecules is dropped, in [0,1]; 0
     *                             drops none (the absolute minimum {@link #MINIMUM_MOLECULE_FREQUENCY} applies in
     *                             addition)
     * @param maximumNumberOfFragments maximum number of fragments, at least 1; the most frequent ones are kept
     * @param minimumNumberOfHeavyAtoms a fragment with fewer heavy atoms (atoms other than hydrogen and pseudo atoms)
     *                                  is dropped, at least 1; 1 drops none
     */
    public record Limits(double maximumMoleculeShare, double minimumMoleculeShare, int maximumNumberOfFragments,
                         int minimumNumberOfHeavyAtoms) {
        /**
         * Limits that drop no fragment beyond the absolute minimum frequency.
         */
        public static final Limits NONE = new Limits(1.0, 0.0, Integer.MAX_VALUE, 1);
        //
        /**
         * Compact constructor that checks the limits.
         *
         * @throws IllegalArgumentException if a limit is out of its range
         */
        public Limits {
            if (!(maximumMoleculeShare > 0.0 && maximumMoleculeShare <= 1.0)) {
                throw new IllegalArgumentException("The maximum molecule share must be in (0,1] but is " + maximumMoleculeShare + ".");
            }
            if (!(minimumMoleculeShare >= 0.0 && minimumMoleculeShare <= 1.0)) {
                throw new IllegalArgumentException("The minimum molecule share must be in [0,1] but is " + minimumMoleculeShare + ".");
            }
            if (maximumNumberOfFragments < 1) {
                throw new IllegalArgumentException("The maximum number of fragments must be at least 1 but is " + maximumNumberOfFragments + ".");
            }
            if (minimumNumberOfHeavyAtoms < 1) {
                throw new IllegalArgumentException("The minimum number of heavy atoms must be at least 1 but is " + minimumNumberOfHeavyAtoms + ".");
            }
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="Record DictionaryStatistics" defaultstate="collapsed">
    /**
     * Numbers of a calculated dictionary: how many fragments every limit dropped, in the order in which the limits are
     * applied (a fragment is counted for the first limit that drops it), see the class description.
     *
     * @param limits limits of the dictionary
     * @param numberOfFragmentedMolecules number of the given molecules that underwent the fragmentation, the reference of
     *                                    the shares
     * @param numberOfFragments number of different fragments of these molecules
     * @param droppedByHeavyAtoms fragments with fewer heavy atoms than the minimum
     * @param droppedByMinimumFrequency fragments in fewer than {@link #MINIMUM_MOLECULE_FREQUENCY} molecules
     * @param droppedByMinimumShare fragments in a smaller share of the molecules than the minimum share
     * @param droppedByMaximumShare fragments in a larger share of the molecules than the maximum share
     * @param droppedByMaximumNumber fragments beyond the maximum number of fragments
     * @param numberOfColumns fragments of the dictionary, i.e. columns of the fingerprint
     */
    public record DictionaryStatistics(Limits limits, int numberOfFragmentedMolecules, int numberOfFragments, int droppedByHeavyAtoms,
                                       int droppedByMinimumFrequency, int droppedByMinimumShare, int droppedByMaximumShare,
                                       int droppedByMaximumNumber, int numberOfColumns) {
        /**
         * Compact constructor that checks the parameters.
         *
         * @throws NullPointerException if the limits are null
         */
        public DictionaryStatistics {
            Objects.requireNonNull(limits, "Given limits are null.");
        }
    }
    //</editor-fold>
    //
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
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(FragmentFingerprintSource.class.getName());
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
    /**
     * Limits of the dictionary.
     */
    private final Limits limits;
    //</editor-fold>
    //
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * Numbers of the dictionary of the last calculation, null before.
     */
    private volatile DictionaryStatistics lastDictionaryStatistics;
    //</editor-fold>
    //
    //<editor-fold desc="Constructors" defaultstate="collapsed">
    /**
     * Constructor of a source without limits of the dictionary beyond the absolute minimum frequency, see
     * {@link Limits#NONE}.
     *
     * @param aFragmentationName name of the fragmentation whose fragment frequencies are used
     * @param aFeatureType type of the columns: {@link FeatureType#COUNT} for the frequencies, {@link FeatureType#BIT}
     *                     for the presence of the fragments
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the type is CONTINUOUS
     */
    public FragmentFingerprintSource(String aFragmentationName, FeatureType aFeatureType) throws NullPointerException, IllegalArgumentException {
        this(aFragmentationName, aFeatureType, Limits.NONE);
    }
    //
    /**
     * Constructor.
     *
     * @param aFragmentationName name of the fragmentation whose fragment frequencies are used
     * @param aFeatureType type of the columns: {@link FeatureType#COUNT} for the frequencies, {@link FeatureType#BIT}
     *                     for the presence of the fragments
     * @param aLimits limits of the dictionary
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the type is CONTINUOUS
     */
    public FragmentFingerprintSource(String aFragmentationName, FeatureType aFeatureType, Limits aLimits)
            throws NullPointerException, IllegalArgumentException {
        this.fragmentationName = Objects.requireNonNull(aFragmentationName, "Given fragmentation name is null.");
        this.featureType = Objects.requireNonNull(aFeatureType, "Given feature type is null.");
        this.limits = Objects.requireNonNull(aLimits, "Given limits are null.");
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
        int tmpNumberOfFragmentedMolecules = 0;
        for (int i = 0; i < tmpNumberOfMolecules; i++) {
            this.checkCancellation(anIsCancelledSupplier);
            Map<String, Integer> tmpFrequencies = this.getFragmentFrequencies(aMoleculeList.get(i));
            if (tmpFrequencies != null) {
                tmpNumberOfFragmentedMolecules++;
                for (String tmpSmiles : tmpFrequencies.keySet()) {
                    tmpMoleculeFrequencyMap.merge(tmpSmiles, 1, Integer::sum);
                }
            }
            aProgressConsumer.accept(0.5 * (i + 1) / tmpNumberOfMolecules);
        }
        List<String> tmpDictionary = this.createDictionary(tmpMoleculeFrequencyMap, tmpNumberOfFragmentedMolecules, anIsCancelledSupplier);
        //pass 2: values
        int tmpColumnCount = tmpDictionary.size();
        float[][] tmpData = new float[tmpNumberOfMolecules][tmpColumnCount];
        boolean tmpIsCount = this.featureType == FeatureType.COUNT;
        for (int i = 0; i < tmpNumberOfMolecules; i++) {
            this.checkCancellation(anIsCancelledSupplier);
            Map<String, Integer> tmpFrequencies = this.getFragmentFrequencies(aMoleculeList.get(i));
            if (tmpFrequencies != null && !tmpFrequencies.isEmpty()) {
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
    //
    /**
     * Returns the limits of the dictionary.
     *
     * @return limits
     */
    public Limits getLimits() {
        return this.limits;
    }
    //
    /**
     * Returns the numbers of the dictionary of the last completed calculation, e.g. for the tooltip of a clustering.
     *
     * @return dictionary statistics, null if no calculation was completed
     */
    public DictionaryStatistics getLastDictionaryStatistics() {
        return this.lastDictionaryStatistics;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Returns the number of heavy atoms of the fragment with the given SMILES code: the atoms other than hydrogen and
     * pseudo atoms (e.g. attachment points).
     *
     * @param aSmiles SMILES code of the fragment
     * @return number of heavy atoms, -1 if the SMILES code cannot be parsed
     * @throws NullPointerException if the SMILES code is null
     */
    public static int countHeavyAtoms(String aSmiles) throws NullPointerException {
        Objects.requireNonNull(aSmiles, "Given SMILES code is null.");
        IAtomContainer tmpFragment;
        try {
            tmpFragment = new SmilesParser(SilentChemObjectBuilder.getInstance()).parseSmiles(aSmiles);
        } catch (InvalidSmilesException anException) {
            return -1;
        }
        int tmpCount = 0;
        for (IAtom tmpAtom : tmpFragment.atoms()) {
            if (!(tmpAtom instanceof IPseudoAtom) && tmpAtom.getAtomicNumber() != null && tmpAtom.getAtomicNumber() > 1) {
                tmpCount++;
            }
        }
        return tmpCount;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Creates the dictionary from the given molecule frequencies with the limits of this source and records and logs
     * its numbers, see the class description.
     *
     * @param aMoleculeFrequencyMap number of molecules every fragment occurs in, by SMILES code
     * @param aNumberOfFragmentedMolecules number of molecules that underwent the fragmentation
     * @param anIsCancelledSupplier returns true if the calculation is to be aborted
     * @return fragments of the dictionary in column order
     * @throws CancellationException if the calculation is to be aborted
     */
    private List<String> createDictionary(Map<String, Integer> aMoleculeFrequencyMap, int aNumberOfFragmentedMolecules,
                                          BooleanSupplier anIsCancelledSupplier) throws CancellationException {
        int tmpDroppedByHeavyAtoms = 0;
        int tmpDroppedByMinimumFrequency = 0;
        int tmpDroppedByMinimumShare = 0;
        int tmpDroppedByMaximumShare = 0;
        List<String> tmpDictionary = new ArrayList<>();
        //a fragment occurs in at least one fragmented molecule, so the reference is never 0 here
        double tmpReference = Math.max(1, aNumberOfFragmentedMolecules);
        for (Map.Entry<String, Integer> tmpEntry : aMoleculeFrequencyMap.entrySet()) {
            int tmpFrequency = tmpEntry.getValue();
            double tmpShare = tmpFrequency / tmpReference;
            //the number of heavy atoms is only determined (by parsing the SMILES code) if the minimum restricts
            if (this.limits.minimumNumberOfHeavyAtoms() > 1) {
                this.checkCancellation(anIsCancelledSupplier);
                int tmpHeavyAtoms = FragmentFingerprintSource.countHeavyAtoms(tmpEntry.getKey());
                //a fragment whose SMILES code cannot be parsed is kept
                if (tmpHeavyAtoms >= 0 && tmpHeavyAtoms < this.limits.minimumNumberOfHeavyAtoms()) {
                    tmpDroppedByHeavyAtoms++;
                    continue;
                }
            }
            if (tmpFrequency < FragmentFingerprintSource.MINIMUM_MOLECULE_FREQUENCY) {
                tmpDroppedByMinimumFrequency++;
            } else if (tmpShare < this.limits.minimumMoleculeShare()) {
                tmpDroppedByMinimumShare++;
            } else if (tmpShare > this.limits.maximumMoleculeShare()) {
                tmpDroppedByMaximumShare++;
            } else {
                tmpDictionary.add(tmpEntry.getKey());
            }
        }
        tmpDictionary.sort(Comparator.comparing((String aSmiles) -> -aMoleculeFrequencyMap.get(aSmiles))
                .thenComparing(Comparator.naturalOrder()));
        int tmpDroppedByMaximumNumber = Math.max(0, tmpDictionary.size() - this.limits.maximumNumberOfFragments());
        if (tmpDroppedByMaximumNumber > 0) {
            tmpDictionary = new ArrayList<>(tmpDictionary.subList(0, this.limits.maximumNumberOfFragments()));
        }
        DictionaryStatistics tmpStatistics = new DictionaryStatistics(this.limits, aNumberOfFragmentedMolecules, aMoleculeFrequencyMap.size(),
                tmpDroppedByHeavyAtoms, tmpDroppedByMinimumFrequency, tmpDroppedByMinimumShare, tmpDroppedByMaximumShare,
                tmpDroppedByMaximumNumber, tmpDictionary.size());
        this.lastDictionaryStatistics = tmpStatistics;
        FragmentFingerprintSource.LOGGER.log(Level.INFO, "Fragment fingerprint of {0}: {1}", new Object[] {this.fragmentationName, tmpStatistics});
        return tmpDictionary;
    }
    //
    /**
     * Returns the fragment frequencies of the given molecule in the fragmentation of this source.
     *
     * @param aMolecule molecule
     * @return map of unique SMILES to frequency; null if the molecule did not undergo the fragmentation
     * @throws NullPointerException if the molecule is null
     */
    private Map<String, Integer> getFragmentFrequencies(MoleculeDataModel aMolecule) throws NullPointerException {
        Objects.requireNonNull(aMolecule, "A given molecule is null.");
        return aMolecule.getFragmentFrequencyOfSpecificFragmentation(this.fragmentationName);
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
