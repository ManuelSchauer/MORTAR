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
import de.unijena.cheminf.mortar.model.descriptor.Descriptor;
import de.unijena.cheminf.mortar.model.descriptor.DescriptorCalculator;
import de.unijena.cheminf.mortar.model.descriptor.DescriptorComponentType;
import de.unijena.cheminf.mortar.model.fragmentation.algorithm.IMoleculeFragmenter;

import org.openscience.cdk.aromaticity.Aromaticity;
import org.openscience.cdk.aromaticity.ElectronDonation;
import org.openscience.cdk.geometry.GeometryUtil;
import org.openscience.cdk.graph.CycleFinder;
import org.openscience.cdk.graph.Cycles;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.tools.manipulator.AtomContainerManipulator;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Objects;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;
import java.util.function.DoubleConsumer;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Feature source of the molecular descriptors and CDK fingerprints, calculated with the descriptor engine
 * ({@link DescriptorCalculator}). An instance is an immutable snapshot of a descriptor selection (descriptors and
 * fingerprints in column order), the aromaticity model and the circular fingerprint size, see
 * {@link DescriptorSelection#getSelectedDescriptors()}.
 * <p>
 * Every molecule is copied, its atom types are perceived and the aromaticity model is applied to the copy before the
 * descriptors are calculated, so the atom containers of the data models are never changed. A molecule whose
 * preparation fails gets a row of NaN values; failed descriptor calculations also result in NaN values. Descriptors
 * that need 3D coordinates are calculated only for molecules that have them and are NaN for the others.
 * <p>
 * The columns get the CDK component names as names (e.g. "MW", "WPATH" or "ECFP4_1023"), the component types of the
 * engine as types (see {@link FeatureType#of(DescriptorComponentType)}), the descriptor enum constant names as group
 * names and the kind {@link FeatureKind#FINGERPRINT} for fingerprints and {@link FeatureKind#MOLECULAR_DESCRIPTOR}
 * otherwise. Exception: the Wiener polarity number ("WPOL") of {@link Descriptor#WIENER_NUMBER} gets the type COUNT,
 * while the Wiener path number stays CONTINUOUS.
 * <p>
 * If a {@link DescriptorMatrixCache} is given, the values are taken from it and only missing descriptors are
 * calculated.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class DescriptorSource implements IFeatureSource {
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Id of this feature source, stored in the columns it creates.
     */
    public static final String ID = "Descriptors";
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(DescriptorSource.class.getName());
    /**
     * Component index of the Wiener polarity number ("WPOL") in {@link Descriptor#WIENER_NUMBER}. The descriptor engine
     * defines one type per descriptor, CONTINUOUS for the Wiener numbers because of the Wiener path number ("WPATH"), but
     * the Wiener polarity number is the number of atom pairs with a distance of three bonds, i.e. a count; this single
     * exception is handled here instead of in the engine.
     */
    private static final int WIENER_POLARITY_NUMBER_COMPONENT_INDEX = 1;
    /**
     * Number of molecules calculated in one call of the engine in a sequential calculation; between two calls, the
     * cancellation is checked and the progress is reported.
     */
    private static final int SEQUENTIAL_CHUNK_SIZE = 16;
    /**
     * Minimum number of molecules calculated in one call of the engine in a parallel calculation; the chunk size is
     * this value or eight molecules per available processor, whichever is larger.
     */
    private static final int MINIMUM_PARALLEL_CHUNK_SIZE = 64;
    //</editor-fold>
    //
    //<editor-fold desc="private static variables" defaultstate="collapsed">
    /**
     * Descriptor calculator of the last requested circular fingerprint size; reused, because creating a calculator
     * creates all CDK descriptor and fingerprinter instances, and replaced when another size is requested. A calculator
     * is immutable and thread-safe, so it can be shared.
     */
    private static volatile DescriptorCalculator descriptorCalculator;
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Descriptors and fingerprints in column order.
     */
    private final Descriptor[] descriptors;
    /**
     * Electron donation model of the aromaticity model.
     */
    private final IMoleculeFragmenter.ElectronDonationModelOption electronDonationModelOption;
    /**
     * Cycle finder of the aromaticity model.
     */
    private final IMoleculeFragmenter.CycleFinderOption cycleFinderOption;
    /**
     * Size of circular fingerprints in bits.
     */
    private final int circularFingerprintSize;
    /**
     * True if the molecules are calculated in parallel.
     */
    private final boolean isParallelCalculation;
    /**
     * Cache of calculated values, may be null.
     */
    private final DescriptorMatrixCache cache;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor.
     *
     * @param aDescriptorArray descriptors and fingerprints in column order; copied
     * @param anElectronDonationModelOption electron donation model of the aromaticity model
     * @param aCycleFinderOption cycle finder of the aromaticity model
     * @param aCircularFingerprintSize size of circular fingerprints in bits, at least 1
     * @param anIsParallelCalculation true if the molecules are to be calculated in parallel
     * @param aCache cache of calculated values; null if no cache is used
     * @throws NullPointerException if a parameter other than the cache, or a descriptor, is null
     * @throws IllegalArgumentException if the circular fingerprint size is smaller than 1
     */
    public DescriptorSource(Descriptor[] aDescriptorArray,
                            IMoleculeFragmenter.ElectronDonationModelOption anElectronDonationModelOption,
                            IMoleculeFragmenter.CycleFinderOption aCycleFinderOption,
                            int aCircularFingerprintSize,
                            boolean anIsParallelCalculation,
                            DescriptorMatrixCache aCache)
            throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aDescriptorArray, "Given descriptor array is null.");
        for (Descriptor tmpDescriptor : aDescriptorArray) {
            Objects.requireNonNull(tmpDescriptor, "A given descriptor is null.");
        }
        if (aCircularFingerprintSize < 1) {
            throw new IllegalArgumentException("The circular fingerprint size must be at least 1.");
        }
        this.descriptors = aDescriptorArray.clone();
        this.electronDonationModelOption = Objects.requireNonNull(anElectronDonationModelOption,
                "Given electron donation model option is null.");
        this.cycleFinderOption = Objects.requireNonNull(aCycleFinderOption, "Given cycle finder option is null.");
        this.circularFingerprintSize = aCircularFingerprintSize;
        this.isParallelCalculation = anIsParallelCalculation;
        this.cache = aCache;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * {@inheritDoc}
     */
    @Override
    public String getId() {
        return DescriptorSource.ID;
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    public String getDisplayName() {
        return Message.get("DescriptorSource.displayName");
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    public FeatureMatrix calculate(List<MoleculeDataModel> aMoleculeList, BooleanSupplier anIsCancelledSupplier,
                                   DoubleConsumer aProgressConsumer) throws NullPointerException, CancellationException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        Objects.requireNonNull(aProgressConsumer, "Given progress consumer is null.");
        DescriptorCalculator tmpCalculator = DescriptorSource.getDescriptorCalculator(this.circularFingerprintSize);
        FeatureMatrix tmpMatrix;
        if (this.cache == null) {
            tmpMatrix = DescriptorSource.buildDescriptorMatrix(aMoleculeList, this.descriptors,
                    DescriptorSource.createAromaticityModel(this.electronDonationModelOption, this.cycleFinderOption),
                    tmpCalculator, this.isParallelCalculation, anIsCancelledSupplier, aProgressConsumer);
        } else {
            tmpMatrix = this.cache.getDescriptorMatrix(aMoleculeList, this.descriptors, this.electronDonationModelOption,
                    this.cycleFinderOption, tmpCalculator, this.isParallelCalculation, anIsCancelledSupplier, aProgressConsumer);
        }
        aProgressConsumer.accept(1.0);
        return tmpMatrix;
    }
    //
    /**
     * Returns the descriptors and fingerprints of this source in column order.
     *
     * @return copy of the descriptor array
     */
    public Descriptor[] getDescriptors() {
        return this.descriptors.clone();
    }
    //
    /**
     * Returns the electron donation model of the aromaticity model.
     *
     * @return electron donation model option
     */
    public IMoleculeFragmenter.ElectronDonationModelOption getElectronDonationModelOption() {
        return this.electronDonationModelOption;
    }
    //
    /**
     * Returns the cycle finder of the aromaticity model.
     *
     * @return cycle finder option
     */
    public IMoleculeFragmenter.CycleFinderOption getCycleFinderOption() {
        return this.cycleFinderOption;
    }
    //
    /**
     * Returns the size of circular fingerprints in bits.
     *
     * @return circular fingerprint size
     */
    public int getCircularFingerprintSize() {
        return this.circularFingerprintSize;
    }
    //
    /**
     * Returns whether the molecules are calculated in parallel.
     *
     * @return true for a parallel calculation
     */
    public boolean isParallelCalculation() {
        return this.isParallelCalculation;
    }
    //
    /**
     * Returns the columns this source creates, without calculating anything, e.g. to show the column names before the
     * calculation; the integer flags are set according to the types.
     *
     * @return unmodifiable list of columns
     */
    public List<FeatureColumn> getColumns() {
        return DescriptorSource.createColumns(this.descriptors, DescriptorSource.getDescriptorCalculator(this.circularFingerprintSize));
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Calculates the given descriptors of the given molecules without a cache, see the class description.
     *
     * @param aMoleculeList molecules (rows of the matrix)
     * @param aDescriptorArray descriptors to calculate, in column order
     * @param anAromaticityModel aromaticity model applied to the copies of the molecules, see
     *                           {@link #createAromaticityModel}
     * @param aDescriptorCalculator calculator, which defines e.g. the circular fingerprint size, see
     *                              {@link #getDescriptorCalculator(int)}
     * @param anIsParallelCalculation true: molecules are processed in parallel
     * @param anIsCancelledSupplier queried between the molecules and between chunks of molecules; true aborts the
     *                              calculation
     * @param aProgressConsumer receives the fraction of the calculated molecules
     * @return descriptor matrix
     * @throws NullPointerException if a parameter or a molecule is null
     * @throws CancellationException if the calculation was cancelled or the calculating thread was interrupted
     */
    public static FeatureMatrix buildDescriptorMatrix(List<MoleculeDataModel> aMoleculeList,
                                                      Descriptor[] aDescriptorArray,
                                                      Aromaticity anAromaticityModel,
                                                      DescriptorCalculator aDescriptorCalculator,
                                                      boolean anIsParallelCalculation,
                                                      BooleanSupplier anIsCancelledSupplier,
                                                      DoubleConsumer aProgressConsumer)
            throws NullPointerException, CancellationException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        Objects.requireNonNull(aDescriptorArray, "Given descriptor array is null.");
        Objects.requireNonNull(anAromaticityModel, "Given aromaticity model is null.");
        Objects.requireNonNull(aDescriptorCalculator, "Given descriptor calculator is null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        Objects.requireNonNull(aProgressConsumer, "Given progress consumer is null.");
        List<FeatureColumn> tmpColumns = DescriptorSource.createColumns(aDescriptorArray, aDescriptorCalculator);
        int tmpRowCount = aMoleculeList.size();
        float[][] tmpData = new float[tmpRowCount][tmpColumns.size()];
        if (tmpColumns.isEmpty() || tmpRowCount == 0) {
            return new FeatureMatrix(aMoleculeList, tmpColumns, tmpData);
        }
        //prepare copies of the molecules, a failed molecule gets a row of NaN values
        IAtomContainer[] tmpPreparedMolecules = new IAtomContainer[tmpRowCount];
        for (int i = 0; i < tmpRowCount; i++) {
            DescriptorSource.checkCancellation(anIsCancelledSupplier);
            MoleculeDataModel tmpMolecule = Objects.requireNonNull(aMoleculeList.get(i), "A given molecule is null.");
            try {
                IAtomContainer tmpCopy = tmpMolecule.getAtomContainer().clone();
                DescriptorSource.prepareMolecule(tmpCopy, anAromaticityModel);
                tmpPreparedMolecules[i] = tmpCopy;
            } catch (Exception anException) {
                //one line per molecule without stack trace, since a data set can have many such molecules
                DescriptorSource.LOGGER.log(Level.WARNING, String.format(
                        "Molecule %s could not be prepared for descriptor calculation: %s", tmpMolecule.getName(), anException));
                Arrays.fill(tmpData[i], Float.NaN);
            }
        }
        //first column of every descriptor
        int[] tmpColumnOffsets = new int[aDescriptorArray.length];
        int tmpOffset = 0;
        for (int d = 0; d < aDescriptorArray.length; d++) {
            tmpColumnOffsets[d] = tmpOffset;
            tmpOffset += aDescriptorCalculator.getNumberOfComponents(aDescriptorArray[d]);
        }
        //the engine aborts a whole calculation if a descriptor needs 3D coordinates that a molecule does not have, so
        // these descriptors are calculated separately for the molecules with 3D coordinates
        List<Integer> tmp2DDescriptorIndices = new ArrayList<>(aDescriptorArray.length);
        List<Integer> tmp3DDescriptorIndices = new ArrayList<>(0);
        for (int d = 0; d < aDescriptorArray.length; d++) {
            (aDescriptorArray[d].requires3DCoordinates() ? tmp3DDescriptorIndices : tmp2DDescriptorIndices).add(d);
        }
        List<Integer> tmpRowsOf2D = new ArrayList<>(tmpRowCount);
        List<Integer> tmpRowsOf3D = new ArrayList<>(tmp3DDescriptorIndices.isEmpty() ? 0 : tmpRowCount);
        for (int i = 0; i < tmpRowCount; i++) {
            if (tmpPreparedMolecules[i] == null) {
                continue;
            }
            tmpRowsOf2D.add(i);
            if (!tmp3DDescriptorIndices.isEmpty()) {
                if (GeometryUtil.has3DCoordinates(tmpPreparedMolecules[i])) {
                    tmpRowsOf3D.add(i);
                } else {
                    for (int tmpDescriptorIndex : tmp3DDescriptorIndices) {
                        Arrays.fill(tmpData[i], tmpColumnOffsets[tmpDescriptorIndex], tmpColumnOffsets[tmpDescriptorIndex]
                                + aDescriptorCalculator.getNumberOfComponents(aDescriptorArray[tmpDescriptorIndex]), Float.NaN);
                    }
                }
            }
        }
        int tmpTotalWork = (tmp2DDescriptorIndices.isEmpty() ? 0 : tmpRowsOf2D.size()) + (tmp3DDescriptorIndices.isEmpty() ? 0 : tmpRowsOf3D.size());
        int[] tmpWorkDone = new int[1];
        DescriptorSource.calculateDescriptorGroup(tmpPreparedMolecules, tmpRowsOf2D, aDescriptorArray, tmp2DDescriptorIndices,
                tmpColumnOffsets, tmpData, aDescriptorCalculator, anIsParallelCalculation, anIsCancelledSupplier,
                aProgressConsumer, tmpWorkDone, tmpTotalWork);
        DescriptorSource.calculateDescriptorGroup(tmpPreparedMolecules, tmpRowsOf3D, aDescriptorArray, tmp3DDescriptorIndices,
                tmpColumnOffsets, tmpData, aDescriptorCalculator, anIsParallelCalculation, anIsCancelledSupplier,
                aProgressConsumer, tmpWorkDone, tmpTotalWork);
        DescriptorSource.checkCancellation(anIsCancelledSupplier);
        //the data array is not used afterwards, so it is taken over without a copy
        return FeatureMatrix.wrap(aMoleculeList, tmpColumns, tmpData);
    }
    //
    /**
     * Returns the columns of the given descriptors, see the class description; the integer flags are set according to
     * the types.
     *
     * @param aDescriptorArray descriptors in column order
     * @param aDescriptorCalculator calculator, which defines the number of components of circular fingerprints
     * @return unmodifiable list of columns
     * @throws NullPointerException if a parameter is null
     */
    public static List<FeatureColumn> createColumns(Descriptor[] aDescriptorArray, DescriptorCalculator aDescriptorCalculator)
            throws NullPointerException {
        Objects.requireNonNull(aDescriptorArray, "Given descriptor array is null.");
        Objects.requireNonNull(aDescriptorCalculator, "Given descriptor calculator is null.");
        if (aDescriptorArray.length == 0) {
            return List.of();
        }
        String[] tmpNames = aDescriptorCalculator.getColumnNames(aDescriptorArray);
        DescriptorComponentType[] tmpComponentTypes = aDescriptorCalculator.getComponentTypes(aDescriptorArray);
        List<FeatureColumn> tmpColumns = new ArrayList<>(tmpNames.length);
        int tmpColumnIndex = 0;
        for (Descriptor tmpDescriptor : aDescriptorArray) {
            int tmpComponentNumber = aDescriptorCalculator.getNumberOfComponents(tmpDescriptor);
            FeatureKind tmpKind = tmpDescriptor.isFingerprint() ? FeatureKind.FINGERPRINT : FeatureKind.MOLECULAR_DESCRIPTOR;
            for (int c = 0; c < tmpComponentNumber; c++) {
                //the Wiener polarity number is a count, unlike the Wiener path number, see the constant
                FeatureType tmpType = tmpDescriptor == Descriptor.WIENER_NUMBER
                        && c == DescriptorSource.WIENER_POLARITY_NUMBER_COMPONENT_INDEX
                        ? FeatureType.COUNT
                        : FeatureType.of(tmpComponentTypes[tmpColumnIndex]);
                tmpColumns.add(FeatureColumn.of(tmpNames[tmpColumnIndex], tmpType, DescriptorSource.ID, tmpDescriptor.name(), tmpKind));
                tmpColumnIndex++;
            }
        }
        return List.copyOf(tmpColumns);
    }
    //
    /**
     * Prepares a molecule for the descriptor calculation: perceives atom types, clears existing aromaticity flags,
     * marks ring atoms and bonds and applies the given aromaticity model. The given molecule is changed.
     *
     * @param aMolecule molecule to prepare (IS CHANGED)
     * @param anAromaticityModel aromaticity model to apply
     * @throws Exception if atom type perception or aromaticity detection fails
     */
    public static void prepareMolecule(IAtomContainer aMolecule, Aromaticity anAromaticityModel) throws Exception {
        AtomContainerManipulator.percieveAtomTypesAndConfigureAtoms(aMolecule);
        Aromaticity.clear(aMolecule);
        Cycles.markRingAtomsAndBonds(aMolecule);
        anAromaticityModel.apply(aMolecule);
    }
    //
    /**
     * Returns a descriptor calculator with the given circular fingerprint size; circular fingerprints are calculated as
     * bit fingerprints. The calculator of the last request is reused if it has the same size, otherwise a new one is
     * created and kept.
     *
     * @param aCircularFingerprintSize size (number of components) of circular fingerprints
     * @return descriptor calculator
     * @throws IllegalArgumentException if the size is not positive
     */
    public static DescriptorCalculator getDescriptorCalculator(int aCircularFingerprintSize) throws IllegalArgumentException {
        DescriptorCalculator tmpCalculator = DescriptorSource.descriptorCalculator;
        if (tmpCalculator == null || tmpCalculator.getCircularFingerprintSize() != aCircularFingerprintSize) {
            tmpCalculator = new DescriptorCalculator(DescriptorCalculator.DEFAULT_FINGERPRINT_POOL_SIZE, aCircularFingerprintSize, false);
            DescriptorSource.descriptorCalculator = tmpCalculator;
        }
        return tmpCalculator;
    }
    //
    /**
     * Creates a CDK aromaticity model from the given electron donation model option and cycle finder option. The
     * mapping is the one of the fragmenters (e.g. ErtlFunctionalGroupsFinderFragmenter): every cycle finder option
     * except CDK_AROMATIC_SET is combined with the CDK aromatic set as auxiliary cycle finder to be able to process
     * molecules with very complex ring systems. MORTAR's default is DAYLIGHT combined with CDK_AROMATIC_SET.
     *
     * @param anElectronDonationModelOption electron donation model option
     * @param aCycleFinderOption cycle finder option
     * @return new aromaticity model
     * @throws NullPointerException if an option is null
     */
    public static Aromaticity createAromaticityModel(IMoleculeFragmenter.ElectronDonationModelOption anElectronDonationModelOption,
                                                     IMoleculeFragmenter.CycleFinderOption aCycleFinderOption)
            throws NullPointerException {
        Objects.requireNonNull(anElectronDonationModelOption, "Given electron donation model option is null.");
        Objects.requireNonNull(aCycleFinderOption, "Given cycle finder option is null.");
        ElectronDonation tmpElectronDonation = switch (anElectronDonationModelOption) {
            case CDK -> Aromaticity.Model.CDK_AtomTypes;
            case DAYLIGHT -> Aromaticity.Model.Daylight;
            case CDK_ALLOWING_EXOCYCLIC -> ElectronDonation.cdkAllowingExocyclic();
            case CDK_1X -> Aromaticity.Model.CDK_1x;
            case CDK_2X -> Aromaticity.Model.CDK_2x;
            case MDL -> Aromaticity.Model.Mdl;
            case OPEN_SMILES -> Aromaticity.Model.OpenSmiles;
            case PI_BONDS -> Aromaticity.Model.PiBonds;
        };
        //auxiliary cycle finder for molecules where the primary cycle finder fails, as used in the fragmenters
        CycleFinder tmpAuxiliaryCycleFinder = Cycles.cdkAromaticSet();
        CycleFinder tmpCycleFinder = switch (aCycleFinderOption) {
            case ALL -> Cycles.or(Cycles.all(), tmpAuxiliaryCycleFinder);
            case MCB -> Cycles.or(Cycles.mcb(), tmpAuxiliaryCycleFinder);
            case RELEVANT -> Cycles.or(Cycles.relevant(), tmpAuxiliaryCycleFinder);
            case ESSENTIAL -> Cycles.or(Cycles.essential(), tmpAuxiliaryCycleFinder);
            case EDGE_SHORT -> Cycles.or(Cycles.edgeShort(), tmpAuxiliaryCycleFinder);
            case VERTEX_SHORT -> Cycles.or(Cycles.vertexShort(), tmpAuxiliaryCycleFinder);
            case TRIPLET_SHORT -> Cycles.or(Cycles.tripletShort(), tmpAuxiliaryCycleFinder);
            case CDK_AROMATIC_SET -> Cycles.cdkAromaticSet();
        };
        return new Aromaticity(tmpElectronDonation, tmpCycleFinder);
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Calculates the given group of descriptors for the given rows in chunks and writes the values into the given data
     * matrix at the columns of the descriptors. Before and after every chunk, the cancellation is checked, so that the
     * values of a chunk during which the calculation was cancelled or interrupted are never used; after every chunk, the
     * progress is reported.
     *
     * @param aPreparedMoleculeArray prepared molecules, one per row of the data matrix
     * @param aRowList rows to calculate
     * @param aDescriptorArray all descriptors of the data matrix
     * @param aDescriptorIndexList indices of the descriptors of the group in the descriptor array
     * @param aColumnOffsetArray first column of every descriptor in the data matrix
     * @param aData data matrix (IS CHANGED)
     * @param aDescriptorCalculator calculator
     * @param anIsParallelCalculation true: the molecules of a chunk are processed in parallel
     * @param anIsCancelledSupplier cancellation supplier
     * @param aProgressConsumer progress consumer
     * @param aWorkDone number of calculated rows of all groups so far, one element (IS CHANGED)
     * @param aTotalWork number of rows of all groups to calculate
     * @throws CancellationException if the calculation was cancelled or the thread was interrupted
     */
    private static void calculateDescriptorGroup(IAtomContainer[] aPreparedMoleculeArray,
                                                 List<Integer> aRowList,
                                                 Descriptor[] aDescriptorArray,
                                                 List<Integer> aDescriptorIndexList,
                                                 int[] aColumnOffsetArray,
                                                 float[][] aData,
                                                 DescriptorCalculator aDescriptorCalculator,
                                                 boolean anIsParallelCalculation,
                                                 BooleanSupplier anIsCancelledSupplier,
                                                 DoubleConsumer aProgressConsumer,
                                                 int[] aWorkDone,
                                                 int aTotalWork)
            throws CancellationException {
        if (aDescriptorIndexList.isEmpty() || aRowList.isEmpty()) {
            return;
        }
        Descriptor[] tmpGroupDescriptors = new Descriptor[aDescriptorIndexList.size()];
        int[] tmpComponentNumbers = new int[tmpGroupDescriptors.length];
        for (int k = 0; k < tmpGroupDescriptors.length; k++) {
            tmpGroupDescriptors[k] = aDescriptorArray[aDescriptorIndexList.get(k)];
            tmpComponentNumbers[k] = aDescriptorCalculator.getNumberOfComponents(tmpGroupDescriptors[k]);
        }
        int tmpGroupColumnCount = aDescriptorCalculator.getNumberOfComponents(tmpGroupDescriptors);
        int tmpChunkSize = anIsParallelCalculation
                ? Math.max(DescriptorSource.MINIMUM_PARALLEL_CHUNK_SIZE, 8 * Runtime.getRuntime().availableProcessors())
                : DescriptorSource.SEQUENTIAL_CHUNK_SIZE;
        for (int tmpStart = 0; tmpStart < aRowList.size(); tmpStart += tmpChunkSize) {
            DescriptorSource.checkCancellation(anIsCancelledSupplier);
            int tmpEnd = Math.min(tmpStart + tmpChunkSize, aRowList.size());
            IAtomContainer[] tmpChunkMolecules = new IAtomContainer[tmpEnd - tmpStart];
            for (int i = tmpStart; i < tmpEnd; i++) {
                tmpChunkMolecules[i - tmpStart] = aPreparedMoleculeArray[aRowList.get(i)];
            }
            float[][] tmpChunkData = new float[tmpChunkMolecules.length][tmpGroupColumnCount];
            //NaN positions are tracked by the engine, the NaN values themselves are kept in the matrix
            List<int[]> tmpNaNPositionList = new ArrayList<>();
            try {
                aDescriptorCalculator.setDescriptorsForMoleculesByMoleculeParallelization(tmpGroupDescriptors, tmpChunkMolecules,
                        tmpChunkData, 0, anIsParallelCalculation, tmpNaNPositionList);
            } catch (InterruptedException anException) {
                Thread.currentThread().interrupt();
                CancellationException tmpCancellationException = new CancellationException("Descriptor calculation interrupted.");
                tmpCancellationException.initCause(anException);
                throw tmpCancellationException;
            }
            //an interrupt during the chunk can make the engine skip molecules, which then keep zeros instead of their values,
            // so that the values of a chunk are used only if the calculation was not cancelled meanwhile
            DescriptorSource.checkCancellation(anIsCancelledSupplier);
            for (int i = 0; i < tmpChunkData.length; i++) {
                float[] tmpTargetRow = aData[aRowList.get(tmpStart + i)];
                int tmpSourceColumn = 0;
                for (int k = 0; k < tmpGroupDescriptors.length; k++) {
                    System.arraycopy(tmpChunkData[i], tmpSourceColumn, tmpTargetRow, aColumnOffsetArray[aDescriptorIndexList.get(k)],
                            tmpComponentNumbers[k]);
                    tmpSourceColumn += tmpComponentNumbers[k];
                }
            }
            aWorkDone[0] += tmpChunkMolecules.length;
            aProgressConsumer.accept(aTotalWork == 0 ? 1.0 : (double) aWorkDone[0] / aTotalWork);
        }
    }
    //
    /**
     * Throws a cancellation exception if the given supplier returns true or the current thread is interrupted.
     *
     * @param anIsCancelledSupplier cancellation supplier
     * @throws CancellationException if the calculation is to be cancelled
     */
    private static void checkCancellation(BooleanSupplier anIsCancelledSupplier) throws CancellationException {
        if (anIsCancelledSupplier.getAsBoolean() || Thread.currentThread().isInterrupted()) {
            throw new CancellationException("Descriptor calculation cancelled.");
        }
    }
    //</editor-fold>
}
