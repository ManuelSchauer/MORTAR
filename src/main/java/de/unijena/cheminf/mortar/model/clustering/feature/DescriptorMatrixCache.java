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
import de.unijena.cheminf.mortar.model.descriptor.DescriptorCalculator;
import de.unijena.cheminf.mortar.model.fragmentation.algorithm.IMoleculeFragmenter;

import org.openscience.cdk.aromaticity.Aromaticity;

import java.util.ArrayList;
import java.util.EnumMap;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;
import java.util.function.DoubleConsumer;

/**
 * Cache of calculated descriptor values, so that a second request for the same molecules and descriptors (e.g. the
 * descriptor table and a following clustering on the same values) does not calculate them again. The values are kept
 * per descriptor for one list of molecules and one aromaticity model:
 * <ul>
 *     <li>a request for (a subset of) the cached molecules is served from the cache; only descriptors that are not
 *     cached yet are calculated, for all cached molecules;</li>
 *     <li>a request with molecules that are not cached, or with a missing descriptor for a real subset of the cached
 *     molecules, or with another aromaticity model replaces the cached molecules;</li>
 *     <li>a request with another circular fingerprint size discards the cached fingerprints.</li>
 * </ul>
 * Molecules are compared by identity. The cache is thread-safe; requests are served one after the other. A cancelled
 * calculation leaves the cache as it was before the request (apart from a replacement of the cached molecules).
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class DescriptorMatrixCache {
    //<editor-fold desc="Interface IDescriptorMatrixBuilder" defaultstate="collapsed">
    /**
     * Function that calculates a descriptor matrix, see
     * {@link DescriptorSource#buildDescriptorMatrix(List, Descriptor[], Aromaticity, DescriptorCalculator, boolean, BooleanSupplier, DoubleConsumer)},
     * which is the default; tests may use their own builder.
     */
    @FunctionalInterface
    public interface IDescriptorMatrixBuilder {
        /**
         * Calculates the given descriptors of the given molecules.
         *
         * @param aMoleculeList molecules (rows of the matrix)
         * @param aDescriptorArray descriptors in column order
         * @param anAromaticityModel aromaticity model applied to copies of the molecules
         * @param aDescriptorCalculator calculator
         * @param anIsParallelCalculation true: molecules are processed in parallel
         * @param anIsCancelledSupplier cancellation supplier
         * @param aProgressConsumer progress consumer
         * @return descriptor matrix
         * @throws CancellationException if the calculation was cancelled
         */
        FeatureMatrix build(List<MoleculeDataModel> aMoleculeList, Descriptor[] aDescriptorArray, Aromaticity anAromaticityModel,
                            DescriptorCalculator aDescriptorCalculator, boolean anIsParallelCalculation,
                            BooleanSupplier anIsCancelledSupplier, DoubleConsumer aProgressConsumer) throws CancellationException;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Builder of the matrices of missing descriptors.
     */
    private final IDescriptorMatrixBuilder matrixBuilder;
    /**
     * Matrix of every cached descriptor, with the cached molecules as rows.
     */
    private final Map<Descriptor, FeatureMatrix> blockOfDescriptorMap;
    //</editor-fold>
    //
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * Cached molecules (rows of the cached blocks).
     */
    private List<MoleculeDataModel> moleculeList;
    /**
     * Row index of every cached molecule, by identity.
     */
    private Map<MoleculeDataModel, Integer> rowIndexOfMoleculeMap;
    /**
     * Electron donation model of the cached values; null if nothing is cached.
     */
    private IMoleculeFragmenter.ElectronDonationModelOption electronDonationModelOption;
    /**
     * Cycle finder of the cached values; null if nothing is cached.
     */
    private IMoleculeFragmenter.CycleFinderOption cycleFinderOption;
    /**
     * Circular fingerprint size of the cached fingerprints.
     */
    private int circularFingerprintSize;
    /**
     * Whether the cached circular fingerprints are count fingerprints.
     */
    private boolean isCircularFingerprintCounts;
    //</editor-fold>
    //
    //<editor-fold desc="Constructors" defaultstate="collapsed">
    /**
     * Constructor, creates an empty cache that calculates missing descriptors with
     * {@link DescriptorSource#buildDescriptorMatrix}.
     */
    public DescriptorMatrixCache() {
        this(DescriptorSource::buildDescriptorMatrix);
    }
    //
    /**
     * Constructor, creates an empty cache that calculates missing descriptors with the given builder.
     *
     * @param aMatrixBuilder builder of the matrices of missing descriptors
     * @throws NullPointerException if the builder is null
     */
    public DescriptorMatrixCache(IDescriptorMatrixBuilder aMatrixBuilder) throws NullPointerException {
        this.matrixBuilder = Objects.requireNonNull(aMatrixBuilder, "Given matrix builder is null.");
        this.blockOfDescriptorMap = new EnumMap<>(Descriptor.class);
        this.moleculeList = List.of();
        this.rowIndexOfMoleculeMap = new IdentityHashMap<>();
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the descriptor matrix of the given molecules and descriptors, taken from the cache as far as possible;
     * missing values are calculated and cached, see the class description. A descriptor that occurs more than once in
     * the given array gives its columns more than once.
     *
     * @param aMoleculeList molecules (rows of the matrix), in the order of the rows
     * @param aDescriptorArray descriptors in column order
     * @param anElectronDonationModelOption electron donation model of the aromaticity model
     * @param aCycleFinderOption cycle finder of the aromaticity model
     * @param aDescriptorCalculator calculator, which defines the circular fingerprint size
     * @param anIsParallelCalculation true: missing values are calculated in parallel
     * @param anIsCancelledSupplier cancellation supplier of the calculation of missing values
     * @param aProgressConsumer progress consumer of the calculation of missing values
     * @return descriptor matrix
     * @throws NullPointerException if a parameter or a molecule is null
     * @throws CancellationException if the calculation of missing values was cancelled
     */
    public synchronized FeatureMatrix getDescriptorMatrix(List<MoleculeDataModel> aMoleculeList,
                                                          Descriptor[] aDescriptorArray,
                                                          IMoleculeFragmenter.ElectronDonationModelOption anElectronDonationModelOption,
                                                          IMoleculeFragmenter.CycleFinderOption aCycleFinderOption,
                                                          DescriptorCalculator aDescriptorCalculator,
                                                          boolean anIsParallelCalculation,
                                                          BooleanSupplier anIsCancelledSupplier,
                                                          DoubleConsumer aProgressConsumer)
            throws NullPointerException, CancellationException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        Objects.requireNonNull(aDescriptorArray, "Given descriptor array is null.");
        Objects.requireNonNull(anElectronDonationModelOption, "Given electron donation model is null.");
        Objects.requireNonNull(aCycleFinderOption, "Given cycle finder is null.");
        Objects.requireNonNull(aDescriptorCalculator, "Given descriptor calculator is null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        Objects.requireNonNull(aProgressConsumer, "Given progress consumer is null.");
        if (aDescriptorArray.length == 0) {
            return FeatureMatrix.empty(aMoleculeList);
        }
        if (anElectronDonationModelOption != this.electronDonationModelOption || aCycleFinderOption != this.cycleFinderOption
                || !this.containsAll(aMoleculeList)) {
            this.reset(aMoleculeList, anElectronDonationModelOption, aCycleFinderOption);
        }
        if (aDescriptorCalculator.getCircularFingerprintSize() != this.circularFingerprintSize
                || aDescriptorCalculator.isCircularFingerprintCounts() != this.isCircularFingerprintCounts) {
            this.blockOfDescriptorMap.keySet().removeIf(Descriptor::isFingerprint);
            this.circularFingerprintSize = aDescriptorCalculator.getCircularFingerprintSize();
            this.isCircularFingerprintCounts = aDescriptorCalculator.isCircularFingerprintCounts();
        }
        List<Descriptor> tmpMissingDescriptors = this.getMissingDescriptors(aDescriptorArray);
        //missing descriptors are calculated for the cached molecules only if exactly these are requested, so that no
        // values are calculated for molecules that are not needed
        if (!tmpMissingDescriptors.isEmpty() && aMoleculeList.size() != this.moleculeList.size()) {
            this.reset(aMoleculeList, anElectronDonationModelOption, aCycleFinderOption);
            tmpMissingDescriptors = this.getMissingDescriptors(aDescriptorArray);
        }
        if (!tmpMissingDescriptors.isEmpty()) {
            FeatureMatrix tmpCalculated = this.matrixBuilder.build(this.moleculeList, tmpMissingDescriptors.toArray(new Descriptor[0]),
                    DescriptorSource.createAromaticityModel(anElectronDonationModelOption, aCycleFinderOption), aDescriptorCalculator,
                    anIsParallelCalculation, anIsCancelledSupplier, aProgressConsumer);
            //a matrix calculated while the calculation was cancelled or interrupted may be incomplete and is never cached
            if (anIsCancelledSupplier.getAsBoolean() || Thread.currentThread().isInterrupted()) {
                throw new CancellationException("Descriptor calculation cancelled.");
            }
            this.addBlocks(tmpCalculated, tmpMissingDescriptors, aDescriptorCalculator);
        }
        //the requested rows of every block, in the order of the requested descriptors
        int[] tmpRowIndices = new int[aMoleculeList.size()];
        boolean tmpIsIdentity = aMoleculeList.size() == this.moleculeList.size();
        for (int i = 0; i < tmpRowIndices.length; i++) {
            tmpRowIndices[i] = this.rowIndexOfMoleculeMap.get(aMoleculeList.get(i));
            tmpIsIdentity = tmpIsIdentity && tmpRowIndices[i] == i;
        }
        FeatureMatrix[] tmpBlocks = new FeatureMatrix[aDescriptorArray.length];
        for (int d = 0; d < aDescriptorArray.length; d++) {
            FeatureMatrix tmpBlock = this.blockOfDescriptorMap.get(aDescriptorArray[d]);
            tmpBlocks[d] = tmpIsIdentity ? tmpBlock : tmpBlock.selectRows(tmpRowIndices);
        }
        return FeatureMatrix.concatenate(tmpBlocks);
    }
    //
    /**
     * Returns whether the values of the given descriptor are cached for all given molecules and the given aromaticity
     * model.
     *
     * @param aMoleculeList molecules
     * @param aDescriptor descriptor
     * @param anElectronDonationModelOption electron donation model of the aromaticity model
     * @param aCycleFinderOption cycle finder of the aromaticity model
     * @return true if the values are cached
     */
    public synchronized boolean isCached(List<MoleculeDataModel> aMoleculeList, Descriptor aDescriptor,
                                         IMoleculeFragmenter.ElectronDonationModelOption anElectronDonationModelOption,
                                         IMoleculeFragmenter.CycleFinderOption aCycleFinderOption) {
        return anElectronDonationModelOption == this.electronDonationModelOption && aCycleFinderOption == this.cycleFinderOption
                && this.containsAll(aMoleculeList) && this.blockOfDescriptorMap.containsKey(aDescriptor);
    }
    //
    /**
     * Discards all cached values, e.g. when new molecules are imported.
     */
    public synchronized void clear() {
        this.reset(List.of(), null, null);
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Returns the given descriptors that are not cached, without duplicates, in the given order.
     *
     * @param aDescriptorArray descriptors
     * @return missing descriptors
     */
    private List<Descriptor> getMissingDescriptors(Descriptor[] aDescriptorArray) {
        List<Descriptor> tmpMissingDescriptors = new ArrayList<>();
        for (Descriptor tmpDescriptor : aDescriptorArray) {
            Objects.requireNonNull(tmpDescriptor, "A given descriptor is null.");
            if (!this.blockOfDescriptorMap.containsKey(tmpDescriptor) && !tmpMissingDescriptors.contains(tmpDescriptor)) {
                tmpMissingDescriptors.add(tmpDescriptor);
            }
        }
        return tmpMissingDescriptors;
    }
    //
    /**
     * Returns whether all given molecules are cached; an empty list is contained only in an empty cache.
     *
     * @param aMoleculeList molecules
     * @return true if all molecules are cached
     */
    private boolean containsAll(List<MoleculeDataModel> aMoleculeList) {
        if (this.moleculeList.isEmpty()) {
            return aMoleculeList.isEmpty();
        }
        for (MoleculeDataModel tmpMolecule : aMoleculeList) {
            if (!this.rowIndexOfMoleculeMap.containsKey(tmpMolecule)) {
                return false;
            }
        }
        return true;
    }
    //
    /**
     * Discards the cached values and caches the given molecules and aromaticity model without values.
     *
     * @param aMoleculeList molecules
     * @param anElectronDonationModelOption electron donation model, may be null
     * @param aCycleFinderOption cycle finder, may be null
     */
    private void reset(List<MoleculeDataModel> aMoleculeList, IMoleculeFragmenter.ElectronDonationModelOption anElectronDonationModelOption,
                       IMoleculeFragmenter.CycleFinderOption aCycleFinderOption) {
        this.blockOfDescriptorMap.clear();
        this.moleculeList = List.copyOf(aMoleculeList);
        this.rowIndexOfMoleculeMap = new IdentityHashMap<>(this.moleculeList.size());
        for (int i = this.moleculeList.size() - 1; i >= 0; i--) {
            //descending, so that the first row of a molecule that occurs more than once wins
            this.rowIndexOfMoleculeMap.put(this.moleculeList.get(i), i);
        }
        this.electronDonationModelOption = anElectronDonationModelOption;
        this.cycleFinderOption = aCycleFinderOption;
    }
    //
    /**
     * Splits the given matrix into one block per descriptor and caches the blocks.
     *
     * @param aMatrix matrix of the given descriptors
     * @param aDescriptorList descriptors of the matrix in column order
     * @param aDescriptorCalculator calculator, which gives the number of columns of every descriptor
     */
    private void addBlocks(FeatureMatrix aMatrix, List<Descriptor> aDescriptorList, DescriptorCalculator aDescriptorCalculator) {
        int tmpColumn = 0;
        for (Descriptor tmpDescriptor : aDescriptorList) {
            int tmpNumberOfComponents = aDescriptorCalculator.getNumberOfComponents(tmpDescriptor);
            int[] tmpColumnIndices = new int[tmpNumberOfComponents];
            for (int c = 0; c < tmpNumberOfComponents; c++) {
                tmpColumnIndices[c] = tmpColumn++;
            }
            this.blockOfDescriptorMap.put(tmpDescriptor, aMatrix.selectColumns(tmpColumnIndices));
        }
    }
    //</editor-fold>
}
