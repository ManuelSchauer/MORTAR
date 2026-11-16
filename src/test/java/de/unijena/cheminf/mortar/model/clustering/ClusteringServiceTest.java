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

import de.unijena.cheminf.mortar.model.clustering.feature.CircularFingerprintRadiusOption;
import de.unijena.cheminf.mortar.model.clustering.feature.CircularFingerprintTypeOption;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorPresetOption;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorSelection;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorSource;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureKind;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.descriptor.Descriptor;
import de.unijena.cheminf.mortar.model.fragmentation.algorithm.IMoleculeFragmenter;
import de.unijena.cheminf.mortar.model.util.BasicDefinitions;

import javafx.beans.property.Property;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Set;

/**
 * Tests for {@link ClusteringService}: settings, defaults, persistence round trips and the feature calculation. All
 * tests use a temporary settings directory.
 *
 * @author Manuel Schauer
 */
class ClusteringServiceTest {
    /**
     * Temporary settings directory provided by JUnit.
     */
    @TempDir
    Path tempDirectory;
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    ClusteringServiceTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Creates a service in the temporary directory.
     *
     * @return new service
     */
    private ClusteringService createService() {
        return new ClusteringService(this.tempDirectory.toString());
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
     * Tests the defaults (MORTAR's standard aromaticity model, default preset) and that all settings have a display
     * name and a tooltip.
     */
    @Test
    void testDefaultsAndDisplayTexts() {
        ClusteringService tmpService = this.createService();
        Assertions.assertEquals(IMoleculeFragmenter.ElectronDonationModelOption.DAYLIGHT, tmpService.getElectronDonationModelOption());
        Assertions.assertEquals(IMoleculeFragmenter.CycleFinderOption.CDK_AROMATIC_SET, tmpService.getCycleFinderOption());
        Assertions.assertEquals(List.of(tmpService.electronDonationModelProperty(), tmpService.cycleFinderProperty()),
                tmpService.aromaticitySettingsProperties());
        Assertions.assertEquals(tmpService.aromaticitySettingsProperties(), tmpService.settingsProperties());
        Assertions.assertEquals(DescriptorPresetOption.FAST.name(), tmpService.getDescriptorSelection().descriptorPresetKeyProperty().get());
        Assertions.assertTrue(tmpService.getSettingsDirectoryPath().endsWith(java.io.File.separator));
        for (List<Property<?>> tmpList : List.of(tmpService.settingsProperties(), tmpService.getDescriptorSelection().settingsProperties())) {
            for (Property<?> tmpSetting : tmpList) {
                Assertions.assertFalse(tmpService.getSettingNameToDisplayNameMap().get(tmpSetting.getName()).isBlank(), tmpSetting.getName());
                Assertions.assertFalse(tmpService.getSettingNameToTooltipTextMap().get(tmpSetting.getName()).isBlank(), tmpSetting.getName());
            }
        }
    }
    //
    /**
     * Tests the persistence round trip of all settings into a new service instance: aromaticity model, custom
     * selection, fingerprints, and a selected user-defined preset; and that a reload without files keeps the defaults.
     *
     * @throws Exception if the presets cannot be written
     */
    @Test
    void testPersistenceRoundTrip() throws Exception {
        ClusteringService tmpService = this.createService();
        //nothing persisted yet: the defaults stay
        tmpService.reloadSettings();
        Assertions.assertEquals(DescriptorPresetOption.FAST.name(), tmpService.getDescriptorSelection().descriptorPresetKeyProperty().get());
        tmpService.electronDonationModelProperty().set(IMoleculeFragmenter.ElectronDonationModelOption.CDK);
        tmpService.cycleFinderProperty().set(IMoleculeFragmenter.CycleFinderOption.RELEVANT);
        DescriptorSelection tmpSelection = tmpService.getDescriptorSelection();
        tmpSelection.selectDescriptorPreset(DescriptorPresetOption.BASIC.name());
        tmpSelection.setDescriptorSelected(Descriptor.CHI_PATH, true);
        tmpSelection.setDescriptorSelected(Descriptor.TPSA, false);
        tmpSelection.circularFingerprintProperty().set(true);
        tmpSelection.circularFingerprintTypeProperty().set(CircularFingerprintTypeOption.FCFP);
        tmpSelection.circularFingerprintRadiusProperty().set(CircularFingerprintRadiusOption.RADIUS_3);
        tmpSelection.circularFingerprintSizeProperty().set(2048);
        tmpSelection.pubChemFingerprintProperty().set(true);
        Descriptor[] tmpExpected = tmpSelection.getSelectedDescriptors();
        tmpService.persistSettings();
        Assertions.assertTrue(Files.isRegularFile(this.tempDirectory.resolve(ClusteringService.CLUSTERING_SETTINGS_FILE_NAME
                + BasicDefinitions.PREFERENCE_CONTAINER_FILE_EXTENSION)));
        Assertions.assertTrue(Files.isRegularFile(this.tempDirectory.resolve(ClusteringService.DESCRIPTOR_SELECTION_FILE_NAME
                + BasicDefinitions.PREFERENCE_CONTAINER_FILE_EXTENSION)));
        ClusteringService tmpReloaded = this.createService();
        tmpReloaded.reloadSettings();
        Assertions.assertEquals(IMoleculeFragmenter.ElectronDonationModelOption.CDK, tmpReloaded.getElectronDonationModelOption());
        Assertions.assertEquals(IMoleculeFragmenter.CycleFinderOption.RELEVANT, tmpReloaded.getCycleFinderOption());
        DescriptorSelection tmpReloadedSelection = tmpReloaded.getDescriptorSelection();
        Assertions.assertEquals(DescriptorSelection.CUSTOM_PRESET_KEY, tmpReloadedSelection.descriptorPresetKeyProperty().get());
        Assertions.assertArrayEquals(tmpExpected, tmpReloadedSelection.getSelectedDescriptors());
        Assertions.assertEquals(Descriptor.CIRCULAR_FINGERPRINTER_FCFP_6, tmpExpected[tmpExpected.length - 2]);
        Assertions.assertEquals(2048, tmpReloadedSelection.getCircularFingerprintSize());
        //a selected user-defined preset is resolved after the reload
        tmpSelection.applyDescriptorPreset(DescriptorPresetOption.NONE);
        tmpSelection.setDescriptorSelected(Descriptor.X_LOG_P, true);
        String tmpKey = tmpSelection.saveCurrentDescriptorSelectionAsPreset("Lipophilicity");
        tmpService.persistSettings();
        ClusteringService tmpThird = this.createService();
        tmpThird.reloadSettings();
        Assertions.assertEquals(tmpKey, tmpThird.getDescriptorSelection().descriptorPresetKeyProperty().get());
        Assertions.assertEquals(Set.of(Descriptor.X_LOG_P), Set.of(tmpThird.getDescriptorSelection().getSelectedNonFingerprintDescriptors()));
        //restoring the defaults keeps the user-defined presets
        tmpThird.restoreDefaultSettings();
        Assertions.assertEquals(IMoleculeFragmenter.ElectronDonationModelOption.DAYLIGHT, tmpThird.getElectronDonationModelOption());
        Assertions.assertEquals(IMoleculeFragmenter.CycleFinderOption.CDK_AROMATIC_SET, tmpThird.getCycleFinderOption());
        Assertions.assertEquals(DescriptorPresetOption.FAST.name(), tmpThird.getDescriptorSelection().descriptorPresetKeyProperty().get());
        Assertions.assertEquals(1024, tmpThird.getDescriptorSelection().getCircularFingerprintSize());
        Assertions.assertFalse(tmpThird.getDescriptorSelection().pubChemFingerprintProperty().get());
        Assertions.assertNotNull(tmpThird.getDescriptorSelection().getDescriptorPreset(tmpKey));
    }
    //
    /**
     * Tests that the descriptor source is a snapshot of the current settings and that the feature calculation uses the
     * cache of the service: a second request is served from the cache, another aromaticity model is calculated anew.
     */
    @Test
    void testFeatureCalculationAndCache() {
        ClusteringService tmpService = this.createService();
        List<MoleculeDataModel> tmpMolecules = ClusteringServiceTest.createMolecules();
        DescriptorSelection tmpSelection = tmpService.getDescriptorSelection();
        tmpSelection.applyDescriptorPreset(DescriptorPresetOption.NONE);
        tmpSelection.setDescriptorSelected(Descriptor.TPSA, true);
        tmpSelection.maccsFingerprintProperty().set(true);
        DescriptorSource tmpSource = tmpService.createDescriptorSource(false);
        Assertions.assertArrayEquals(new Descriptor[] {Descriptor.TPSA, Descriptor.MACCS_FINGERPRINTER}, tmpSource.getDescriptors());
        //later changes do not affect the source
        tmpSelection.setDescriptorSelected(Descriptor.X_LOG_P, true);
        Assertions.assertEquals(2, tmpSource.getDescriptors().length);
        FeatureMatrix tmpMatrix = tmpService.calculateFeatures(tmpMolecules, false, () -> false);
        Assertions.assertEquals(1 + 1 + 166, tmpMatrix.getColumnCount());
        Assertions.assertArrayEquals(new int[] {0, 1}, tmpMatrix.getColumnIndices(FeatureKind.MOLECULAR_DESCRIPTOR));
        Assertions.assertTrue(tmpService.getDescriptorMatrixCache().isCached(tmpMolecules, Descriptor.X_LOG_P,
                ClusteringService.ELECTRON_DONATION_MODEL_OPTION_DEFAULT, ClusteringService.CYCLE_FINDER_OPTION_DEFAULT));
        //the second request is served from the cache, even if the calculation would be cancelled
        FeatureMatrix tmpCached = tmpService.calculateFeatures(tmpMolecules, true, () -> true);
        Assertions.assertArrayEquals(tmpMatrix.getDataCopy(), tmpCached.getDataCopy());
        Assertions.assertEquals(tmpMatrix.getColumns(), tmpCached.getColumns());
        //exactly given descriptors, also from the cache
        FeatureMatrix tmpGiven = tmpService.createDescriptorSource(new Descriptor[] {Descriptor.X_LOG_P}, false)
                .calculate(tmpMolecules, () -> true);
        Assertions.assertEquals(tmpMatrix.getValue(1, 1), tmpGiven.getValue(1, 0));
        //another aromaticity model is calculated anew
        tmpService.electronDonationModelProperty().set(IMoleculeFragmenter.ElectronDonationModelOption.CDK);
        Assertions.assertFalse(tmpService.getDescriptorMatrixCache().isCached(tmpMolecules, Descriptor.TPSA,
                IMoleculeFragmenter.ElectronDonationModelOption.CDK, ClusteringService.CYCLE_FINDER_OPTION_DEFAULT));
        Assertions.assertEquals(tmpMatrix.getColumnCount(), tmpService.calculateFeatures(tmpMolecules, false, () -> false).getColumnCount());
        tmpService.clearFeatureCache();
        Assertions.assertFalse(tmpService.getDescriptorMatrixCache().isCached(tmpMolecules, Descriptor.TPSA,
                IMoleculeFragmenter.ElectronDonationModelOption.CDK, ClusteringService.CYCLE_FINDER_OPTION_DEFAULT));
        //the task calculates the same features as the direct calculation
        FeatureCalculationTask tmpTask = tmpService.createFeatureCalculationTask(tmpMolecules, false);
        Assertions.assertEquals(1, tmpTask.getFeatureSources().size());
        Assertions.assertEquals(DescriptorSource.ID, tmpTask.getFeatureSources().getFirst().getId());
        FeatureMatrix tmpTaskResult = tmpTask.call();
        Assertions.assertEquals(tmpMatrix.getColumns(), tmpTaskResult.getColumns());
        Assertions.assertSame(tmpMolecules.getFirst(), tmpTaskResult.getMolecule(0));
    }
}
