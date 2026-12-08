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

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.concurrent.CancellationException;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.function.BooleanSupplier;

/**
 * Tests for {@link DescriptorMatrixCache}.
 *
 * @author Manuel Schauer
 */
class DescriptorMatrixCacheTest {
    //the static constants below need the message bundle, which needs the locale; the test classes run in one JVM in no
    // fixed order, so the locale is set before them
    static {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Electron donation model of the tests.
     */
    private static final IMoleculeFragmenter.ElectronDonationModelOption ELECTRON_DONATION =
            IMoleculeFragmenter.ElectronDonationModelOption.DAYLIGHT;
    /**
     * Cycle finder of the tests.
     */
    private static final IMoleculeFragmenter.CycleFinderOption CYCLE_FINDER = IMoleculeFragmenter.CycleFinderOption.CDK_AROMATIC_SET;
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the message resources of the
     * fragmenter enums.
     */
    DescriptorMatrixCacheTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Creates test molecules.
     *
     * @return molecules
     */
    private static List<MoleculeDataModel> createMolecules() {
        return List.of(new MoleculeDataModel("c1ccccc1O", "phenol", new HashMap<>()),
                new MoleculeDataModel("CCO", "ethanol", new HashMap<>()),
                new MoleculeDataModel("CC(=O)O", "acetic acid", new HashMap<>()));
    }
    //
    /**
     * Requests the given descriptors from the given cache with the test aromaticity model.
     *
     * @param aCache cache
     * @param aMoleculeList molecules
     * @param aDescriptorArray descriptors
     * @param aCalculator calculator
     * @return descriptor matrix
     */
    private static FeatureMatrix get(DescriptorMatrixCache aCache, List<MoleculeDataModel> aMoleculeList, Descriptor[] aDescriptorArray,
                                     DescriptorCalculator aCalculator) {
        return aCache.getDescriptorMatrix(aMoleculeList, aDescriptorArray, DescriptorMatrixCacheTest.ELECTRON_DONATION,
                DescriptorMatrixCacheTest.CYCLE_FINDER, aCalculator, false, () -> false, aProgress -> { });
    }
    //
    /**
     * Returns whether the given descriptor is cached for the given molecules with the test aromaticity model.
     *
     * @param aCache cache
     * @param aMoleculeList molecules
     * @param aDescriptor descriptor
     * @return true if cached
     */
    private static boolean isCached(DescriptorMatrixCache aCache, List<MoleculeDataModel> aMoleculeList, Descriptor aDescriptor) {
        return aCache.isCached(aMoleculeList, aDescriptor, DescriptorMatrixCacheTest.ELECTRON_DONATION, DescriptorMatrixCacheTest.CYCLE_FINDER);
    }
    //
    /**
     * Tests that the cache returns the same values as a direct calculation, in the requested descriptor and molecule
     * order, and that the descriptors are cached afterwards.
     */
    @Test
    void testCachedValuesEqualDirectCalculation() {
        List<MoleculeDataModel> tmpMolecules = DescriptorMatrixCacheTest.createMolecules();
        Descriptor[] tmpDescriptors = {Descriptor.TPSA, Descriptor.ATOM_COUNT_HEAVY};
        DescriptorCalculator tmpCalculator = DescriptorSource.getDescriptorCalculator(1024);
        FeatureMatrix tmpDirect = DescriptorSource.buildDescriptorMatrix(tmpMolecules, tmpDescriptors,
                DescriptorSource.createAromaticityModel(DescriptorMatrixCacheTest.ELECTRON_DONATION, DescriptorMatrixCacheTest.CYCLE_FINDER),
                tmpCalculator, false, () -> false, aProgress -> { });
        DescriptorMatrixCache tmpCache = new DescriptorMatrixCache();
        FeatureMatrix tmpCached = DescriptorMatrixCacheTest.get(tmpCache, tmpMolecules, tmpDescriptors, tmpCalculator);
        Assertions.assertArrayEquals(tmpDirect.getDataCopy(), tmpCached.getDataCopy());
        Assertions.assertEquals(tmpDirect.getColumns(), tmpCached.getColumns());
        Assertions.assertTrue(DescriptorMatrixCacheTest.isCached(tmpCache, tmpMolecules, Descriptor.TPSA));
        //another order of descriptors and a subset of the molecules in another order come from the cache
        FeatureMatrix tmpSubset = DescriptorMatrixCacheTest.get(tmpCache, List.of(tmpMolecules.get(2), tmpMolecules.get(0)),
                new Descriptor[] {Descriptor.ATOM_COUNT_HEAVY, Descriptor.TPSA}, tmpCalculator);
        Assertions.assertSame(tmpMolecules.get(2), tmpSubset.getMolecule(0));
        Assertions.assertEquals(0, tmpSubset.getRowIndex(tmpMolecules.get(2)));
        Assertions.assertEquals(tmpDirect.getValue(2, 1), tmpSubset.getValue(0, 0));
        Assertions.assertEquals(tmpDirect.getValue(0, 0), tmpSubset.getValue(1, 1));
        Assertions.assertEquals("TopoPSA", tmpSubset.getColumn(1).name());
        //the cache still holds all molecules
        Assertions.assertTrue(DescriptorMatrixCacheTest.isCached(tmpCache, tmpMolecules, Descriptor.TPSA));
    }
    //
    /**
     * Tests a cache with its own builder: the builder is called only for the missing descriptors, a second identical
     * request is not calculated again, a cancelled calculation leaves no values in the cache, and a null builder is
     * rejected.
     */
    @Test
    void testOwnBuilderCalculatesOnlyMissingDescriptors() {
        List<MoleculeDataModel> tmpMolecules = DescriptorMatrixCacheTest.createMolecules();
        List<List<Descriptor>> tmpRequests = new ArrayList<>();
        DescriptorMatrixCache tmpCache = new DescriptorMatrixCache((aMoleculeList, aDescriptorArray, anAromaticityModel, aCalculator,
                                                                    anIsParallel, anIsCancelledSupplier, aProgressConsumer) -> {
            tmpRequests.add(List.of(aDescriptorArray));
            return DescriptorSource.buildDescriptorMatrix(aMoleculeList, aDescriptorArray, anAromaticityModel, aCalculator, anIsParallel,
                    anIsCancelledSupplier, aProgressConsumer);
        });
        DescriptorCalculator tmpCalculator = DescriptorSource.getDescriptorCalculator(1024);
        for (Descriptor[] tmpDescriptors : List.of(new Descriptor[] {Descriptor.TPSA, Descriptor.ATOM_COUNT_HEAVY},
                new Descriptor[] {Descriptor.TPSA, Descriptor.ATOM_COUNT_HEAVY},
                new Descriptor[] {Descriptor.ATOM_COUNT_HEAVY, Descriptor.MOLECULAR_WEIGHT},
                new Descriptor[] {Descriptor.TPSA, Descriptor.MOLECULAR_WEIGHT})) {
            DescriptorMatrixCacheTest.get(tmpCache, tmpMolecules, tmpDescriptors, tmpCalculator);
        }
        Assertions.assertEquals(List.of(List.of(Descriptor.TPSA, Descriptor.ATOM_COUNT_HEAVY), List.of(Descriptor.MOLECULAR_WEIGHT)), tmpRequests);
        //a descriptor requested twice gives its columns twice and is calculated once
        Assertions.assertEquals(2, DescriptorMatrixCacheTest.get(tmpCache, tmpMolecules,
                new Descriptor[] {Descriptor.X_LOG_P, Descriptor.X_LOG_P}, tmpCalculator).getColumnCount());
        Assertions.assertEquals(List.of(Descriptor.X_LOG_P), tmpRequests.getLast());
        //a cancelled calculation is not cached
        Assertions.assertThrows(CancellationException.class, () -> tmpCache.getDescriptorMatrix(tmpMolecules,
                new Descriptor[] {Descriptor.A_LOG_P}, DescriptorMatrixCacheTest.ELECTRON_DONATION, DescriptorMatrixCacheTest.CYCLE_FINDER,
                tmpCalculator, false, () -> true, aProgress -> { }));
        Assertions.assertFalse(DescriptorMatrixCacheTest.isCached(tmpCache, tmpMolecules, Descriptor.A_LOG_P));
        Assertions.assertTrue(DescriptorMatrixCacheTest.isCached(tmpCache, tmpMolecules, Descriptor.TPSA));
        Assertions.assertThrows(NullPointerException.class, () -> new DescriptorMatrixCache(null));
    }
    //
    /**
     * Tests that missing descriptors are added, that another aromaticity model, a missing descriptor for a subset of
     * the molecules or new molecules reset the cache, that another circular fingerprint size discards the cached
     * fingerprints and that clear empties the cache.
     */
    @Test
    void testResetAndClear() {
        List<MoleculeDataModel> tmpMolecules = DescriptorMatrixCacheTest.createMolecules();
        DescriptorMatrixCache tmpCache = new DescriptorMatrixCache();
        DescriptorCalculator tmpCalculator = DescriptorSource.getDescriptorCalculator(1024);
        DescriptorMatrixCacheTest.get(tmpCache, tmpMolecules, new Descriptor[] {Descriptor.TPSA, Descriptor.MACCS_FINGERPRINTER}, tmpCalculator);
        FeatureMatrix tmpExtended = DescriptorMatrixCacheTest.get(tmpCache, tmpMolecules,
                new Descriptor[] {Descriptor.TPSA, Descriptor.ATOM_COUNT_HEAVY}, tmpCalculator);
        Assertions.assertEquals(2, tmpExtended.getColumnCount());
        Assertions.assertTrue(DescriptorMatrixCacheTest.isCached(tmpCache, tmpMolecules, Descriptor.TPSA));
        //another circular fingerprint size discards the fingerprints, but keeps the descriptors
        DescriptorMatrixCacheTest.get(tmpCache, tmpMolecules, new Descriptor[] {Descriptor.TPSA}, DescriptorSource.getDescriptorCalculator(512));
        Assertions.assertFalse(DescriptorMatrixCacheTest.isCached(tmpCache, tmpMolecules, Descriptor.MACCS_FINGERPRINTER));
        Assertions.assertTrue(DescriptorMatrixCacheTest.isCached(tmpCache, tmpMolecules, Descriptor.ATOM_COUNT_HEAVY));
        //another aromaticity model is not served from the cache
        IMoleculeFragmenter.ElectronDonationModelOption tmpOtherModel = Arrays.stream(IMoleculeFragmenter.ElectronDonationModelOption.values())
                .filter(anOption -> anOption != DescriptorMatrixCacheTest.ELECTRON_DONATION).findFirst().orElseThrow();
        Assertions.assertFalse(tmpCache.isCached(tmpMolecules, Descriptor.TPSA, tmpOtherModel, DescriptorMatrixCacheTest.CYCLE_FINDER));
        //a new descriptor for a subset resets the cache to the subset
        List<MoleculeDataModel> tmpSubset = tmpMolecules.subList(0, 2);
        DescriptorMatrixCacheTest.get(tmpCache, tmpSubset, new Descriptor[] {Descriptor.X_LOG_P}, tmpCalculator);
        Assertions.assertTrue(DescriptorMatrixCacheTest.isCached(tmpCache, tmpSubset, Descriptor.X_LOG_P));
        Assertions.assertFalse(DescriptorMatrixCacheTest.isCached(tmpCache, tmpMolecules, Descriptor.TPSA));
        //new molecules (equal SMILES, other objects) reset the cache
        List<MoleculeDataModel> tmpOtherMolecules = DescriptorMatrixCacheTest.createMolecules();
        DescriptorMatrixCacheTest.get(tmpCache, tmpOtherMolecules, new Descriptor[] {Descriptor.TPSA}, tmpCalculator);
        Assertions.assertFalse(DescriptorMatrixCacheTest.isCached(tmpCache, tmpSubset, Descriptor.X_LOG_P));
        Assertions.assertTrue(DescriptorMatrixCacheTest.isCached(tmpCache, tmpOtherMolecules, Descriptor.TPSA));
        tmpCache.clear();
        Assertions.assertFalse(DescriptorMatrixCacheTest.isCached(tmpCache, tmpOtherMolecules, Descriptor.TPSA));
        //no descriptors: an empty matrix with one row per molecule
        Assertions.assertEquals(3, DescriptorMatrixCacheTest.get(tmpCache, tmpMolecules, new Descriptor[0], tmpCalculator).getRowCount());
    }
    //
    /**
     * Tests that a matrix built while the calculation was cancelled is not cached (review finding B1): the builder,
     * like the descriptor engine after an interrupt, returns a matrix with zeros instead of values, and the cancellation
     * becomes visible only afterwards.
     */
    @Test
    void testMatrixBuiltWhileCancelledIsNotCached() {
        List<MoleculeDataModel> tmpMolecules = DescriptorMatrixCacheTest.createMolecules();
        AtomicBoolean tmpIsCancelled = new AtomicBoolean(false);
        DescriptorMatrixCache tmpCache = new DescriptorMatrixCache((aMoleculeList, aDescriptorArray, anAromaticityModel, aCalculator,
                anIsParallel, anIsCancelledSupplier, aProgressConsumer) -> {
            FeatureMatrix tmpMatrix = DescriptorSource.buildDescriptorMatrix(aMoleculeList, aDescriptorArray, anAromaticityModel, aCalculator,
                    anIsParallel, () -> false, aProgressConsumer);
            //the job is cancelled while the engine finishes the last chunk
            tmpIsCancelled.set(true);
            return tmpMatrix;
        });
        Assertions.assertThrows(CancellationException.class, () -> tmpCache.getDescriptorMatrix(tmpMolecules, new Descriptor[] {Descriptor.TPSA},
                DescriptorMatrixCacheTest.ELECTRON_DONATION, DescriptorMatrixCacheTest.CYCLE_FINDER, DescriptorSource.getDescriptorCalculator(1024),
                false, tmpIsCancelled::get, aProgress -> { }));
        Assertions.assertFalse(DescriptorMatrixCacheTest.isCached(tmpCache, tmpMolecules, Descriptor.TPSA));
    }
    //
    /**
     * Tests that a parallel fingerprint calculation interrupted at its only chunk is cancelled and caches nothing
     * (review finding B1): the interrupt can make the engine skip molecules, whose columns would stay 0, or throw; in
     * both cases the calculation must end with a cancellation; a following uncancelled calculation gives the same
     * values as one in a new cache.
     */
    @Test
    void testInterruptedCalculationIsNotCached() {
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>();
        for (int i = 0; i < 24; i++) {
            tmpMolecules.add(new MoleculeDataModel(i % 2 == 0 ? "c1ccccc1" + "C".repeat(i) + "O" : "C1CCCCC1" + "N".repeat(1 + i % 3), "m" + i,
                    new HashMap<>()));
        }
        DescriptorCalculator tmpCalculator = DescriptorSource.getDescriptorCalculator(1024);
        Descriptor[] tmpDescriptors = {Descriptor.PUBCHEM_FINGERPRINTER};
        DescriptorMatrixCache tmpCache = new DescriptorMatrixCache();
        //the supplier is queried once per prepared molecule, then before the chunk: there, the thread is interrupted, as
        // by cancel(true) of the job, and from then on the job counts as cancelled
        AtomicInteger tmpCalls = new AtomicInteger();
        int tmpInterruptCall = tmpMolecules.size() + 1;
        BooleanSupplier tmpSupplier = () -> {
            int tmpCall = tmpCalls.incrementAndGet();
            if (tmpCall == tmpInterruptCall) {
                Thread.currentThread().interrupt();
                return false;
            }
            return tmpCall > tmpInterruptCall;
        };
        try {
            Assertions.assertThrows(CancellationException.class, () -> tmpCache.getDescriptorMatrix(tmpMolecules, tmpDescriptors,
                    DescriptorMatrixCacheTest.ELECTRON_DONATION, DescriptorMatrixCacheTest.CYCLE_FINDER, tmpCalculator, true, tmpSupplier,
                    aProgress -> { }));
        } finally {
            //clears the interrupt flag of the test thread
            Thread.interrupted();
        }
        Assertions.assertFalse(DescriptorMatrixCacheTest.isCached(tmpCache, tmpMolecules, Descriptor.PUBCHEM_FINGERPRINTER));
        FeatureMatrix tmpAfterCancel = DescriptorMatrixCacheTest.get(tmpCache, tmpMolecules, tmpDescriptors, tmpCalculator);
        FeatureMatrix tmpFresh = DescriptorMatrixCacheTest.get(new DescriptorMatrixCache(), tmpMolecules, tmpDescriptors, tmpCalculator);
        Assertions.assertEquals(tmpFresh.getColumnCount(), tmpAfterCancel.getColumnCount());
        for (int i = 0; i < tmpMolecules.size(); i++) {
            for (int j = 0; j < tmpFresh.getColumnCount(); j++) {
                Assertions.assertEquals(tmpFresh.getValue(i, j), tmpAfterCancel.getValue(i, j), "row " + i + ", column " + j);
            }
        }
    }
}
