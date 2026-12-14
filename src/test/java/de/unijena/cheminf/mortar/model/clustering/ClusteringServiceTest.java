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

import de.unijena.cheminf.mortar.model.clustering.algorithm.AbstractArt2aClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aCosineClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aEuclidClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.clustering.algorithm.StepDirection;
import de.unijena.cheminf.mortar.model.clustering.feature.CircularFingerprintRadiusOption;
import de.unijena.cheminf.mortar.model.clustering.feature.CircularFingerprintTypeOption;
import de.unijena.cheminf.mortar.model.clustering.feature.ContinuousTransformationOption;
import de.unijena.cheminf.mortar.model.clustering.feature.CorrelationMethodOption;
import de.unijena.cheminf.mortar.model.clustering.feature.CountTransformationOption;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorPresetOption;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorSelection;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorSource;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureColumn;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureFilter;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureKind;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeaturePreprocessing;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureTransformation;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureType;
import de.unijena.cheminf.mortar.model.clustering.feature.FragmentFingerprintSource;
import de.unijena.cheminf.mortar.model.clustering.feature.FragmentFingerprintTypeOption;
import de.unijena.cheminf.mortar.model.clustering.feature.IFeatureSource;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.descriptor.Descriptor;
import de.unijena.cheminf.mortar.model.fragmentation.algorithm.IMoleculeFragmenter;
import de.unijena.cheminf.mortar.model.util.BasicDefinitions;
import de.unijena.cheminf.mortar.preference.PreferenceUtil;

import javafx.beans.property.Property;
import javafx.beans.property.SimpleBooleanProperty;
import javafx.beans.property.SimpleDoubleProperty;
import javafx.beans.property.SimpleIntegerProperty;
import javafx.beans.property.SimpleStringProperty;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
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
        Assertions.assertEquals(DescriptorPresetOption.COMPOSITION.name(), tmpService.getDescriptorSelection().descriptorPresetKeyProperty().get());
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
        Assertions.assertEquals(DescriptorPresetOption.COMPOSITION.name(), tmpService.getDescriptorSelection().descriptorPresetKeyProperty().get());
        tmpService.electronDonationModelProperty().set(IMoleculeFragmenter.ElectronDonationModelOption.CDK);
        tmpService.cycleFinderProperty().set(IMoleculeFragmenter.CycleFinderOption.RELEVANT);
        DescriptorSelection tmpSelection = tmpService.getDescriptorSelection();
        tmpSelection.selectDescriptorPreset(DescriptorPresetOption.CORE.name());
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
        Assertions.assertEquals(DescriptorPresetOption.COMPOSITION.name(), tmpThird.getDescriptorSelection().descriptorPresetKeyProperty().get());
        Assertions.assertEquals(1024, tmpThird.getDescriptorSelection().getCircularFingerprintSize());
        Assertions.assertFalse(tmpThird.getDescriptorSelection().pubChemFingerprintProperty().get());
        Assertions.assertNotNull(tmpThird.getDescriptorSelection().getDescriptorPreset(tmpKey));
    }
    //
    /**
     * Tests that a persisted descriptor preset that no longer exists ("Basic" of an earlier version, persisted with its
     * check boxes) is replaced by the default preset with its descriptors after a reload.
     *
     * @throws Exception if the settings file cannot be written
     */
    @Test
    void testRemovedPersistedPresetFallsBackToDefault() throws Exception {
        List<Property<?>> tmpSelectionFile = new ArrayList<>();
        tmpSelectionFile.add(new SimpleStringProperty(this, "Descriptor preset setting", "BASIC"));
        for (Descriptor tmpDescriptor : new Descriptor[] {Descriptor.MOLECULAR_WEIGHT, Descriptor.ATOM_COUNT_HEAVY, Descriptor.FRAGMENT_COMPLEXITY}) {
            tmpSelectionFile.add(new SimpleBooleanProperty(this, DescriptorSelection.getDescriptorSettingName(tmpDescriptor), true));
        }
        tmpSelectionFile.add(new SimpleBooleanProperty(this, DescriptorSelection.getDescriptorSettingName(Descriptor.TPSA), false));
        PreferenceUtil.translateJavaFxPropertiesToPreferences(tmpSelectionFile, this.tempDirectory.toString() + java.io.File.separator
                + ClusteringService.DESCRIPTOR_SELECTION_FILE_NAME + BasicDefinitions.PREFERENCE_CONTAINER_FILE_EXTENSION).writeRepresentation();
        ClusteringService tmpService = this.createService();
        tmpService.reloadSettings();
        DescriptorSelection tmpSelection = tmpService.getDescriptorSelection();
        Assertions.assertEquals(DescriptorSelection.DESCRIPTOR_PRESET_OPTION_DEFAULT.name(), tmpSelection.descriptorPresetKeyProperty().get());
        Assertions.assertEquals(DescriptorPresetOption.COMPOSITION_DESCRIPTORS, Set.of(tmpSelection.getSelectedNonFingerprintDescriptors()));
    }
    //
    /**
     * Tests the reload of settings of an earlier version with the removed preset "ALL" (all descriptors including the
     * ones that need 3D coordinates, persisted with all check boxes switched on) as descriptor preset and as both feature
     * choices: the preset and the choices become {@link DescriptorPresetOption#ALL_2D} with all offered descriptors, the
     * check boxes of the descriptors that need 3D coordinates are ignored, without an exception or an error dialog.
     *
     * @throws Exception if the settings files cannot be written
     */
    @Test
    void testPersistedAllPresetOfEarlierVersionBecomesAll2D() throws Exception {
        List<Property<?>> tmpSelectionFile = new ArrayList<>();
        tmpSelectionFile.add(new SimpleStringProperty(this, "Descriptor preset setting", "ALL"));
        for (Descriptor tmpDescriptor : Descriptor.getAllDescriptors()) {
            if (!tmpDescriptor.isFingerprint()) {
                tmpSelectionFile.add(new SimpleBooleanProperty(this, DescriptorSelection.getDescriptorSettingName(tmpDescriptor), true));
            }
        }
        this.writeSettingsFile(ClusteringService.DESCRIPTOR_SELECTION_FILE_NAME, tmpSelectionFile);
        this.writeSettingsFile(ClusteringService.FEATURE_CHOICES_FILE_NAME, List.of(
                new SimpleStringProperty(this, "Molecules feature choice setting", "ALL"),
                new SimpleStringProperty(this, "Fragmentation feature choice setting", "ALL")));
        ClusteringService tmpService = this.createService();
        Assertions.assertDoesNotThrow(tmpService::reloadSettings);
        DescriptorSelection tmpSelection = tmpService.getDescriptorSelection();
        Assertions.assertEquals(DescriptorPresetOption.ALL_2D.name(), tmpSelection.descriptorPresetKeyProperty().get());
        Assertions.assertEquals(DescriptorSelection.OFFERED_DESCRIPTORS, Set.of(tmpSelection.getSelectedNonFingerprintDescriptors()));
        Assertions.assertEquals(DescriptorPresetOption.ALL_2D.name(), tmpService.moleculesFeatureChoiceProperty().get());
        Assertions.assertEquals(DescriptorPresetOption.ALL_2D.name(), tmpService.fragmentationFeatureChoiceProperty().get());
        Assertions.assertArrayEquals(DescriptorSelection.OFFERED_DESCRIPTORS.toArray(new Descriptor[0]),
                tmpService.getDescriptors(tmpService.getFeatureChoice(false)));
    }
    //
    /**
     * Tests the reload of settings of an earlier version with switched-on check boxes of the descriptors that need 3D
     * coordinates in a custom selection and with user-defined presets that contain such descriptors: the check boxes are
     * ignored, the presets are loaded without these descriptors (a preset of only such descriptors is kept as empty
     * preset), and the next persistence writes neither of them again.
     *
     * @throws Exception if the settings files cannot be written or read
     */
    @Test
    void testPersistedDescriptorsNeeding3DCoordinatesAreIgnored() throws Exception {
        List<Descriptor> tmpRemovedDescriptors = Arrays.stream(Descriptor.getAllDescriptors()).filter(Descriptor::requires3DCoordinates).toList();
        Assertions.assertEquals(List.of(Descriptor.CPSA, Descriptor.GRAVITATIONAL_INDEX, Descriptor.MOMENT_OF_INERTIA, Descriptor.WHIM,
                Descriptor.LENGTH_OVER_BREADTH, Descriptor.PETITJEAN_SHAPE_INDEX), tmpRemovedDescriptors);
        List<Property<?>> tmpSelectionFile = new ArrayList<>();
        tmpSelectionFile.add(new SimpleStringProperty(this, "Descriptor preset setting", DescriptorSelection.CUSTOM_PRESET_KEY));
        for (Descriptor tmpDescriptor : Descriptor.getAllDescriptors()) {
            if (!tmpDescriptor.isFingerprint()) {
                tmpSelectionFile.add(new SimpleBooleanProperty(this, DescriptorSelection.getDescriptorSettingName(tmpDescriptor),
                        tmpDescriptor.requires3DCoordinates() || tmpDescriptor == Descriptor.TPSA || tmpDescriptor == Descriptor.CHI_PATH));
            }
        }
        this.writeSettingsFile(ClusteringService.DESCRIPTOR_SELECTION_FILE_NAME, tmpSelectionFile);
        Path tmpPresetsFile = this.tempDirectory.resolve(DescriptorSelection.USER_DESCRIPTOR_PRESETS_FILE_NAME);
        Files.writeString(tmpPresetsFile, "Mixed=TPSA,CPSA,WHIM\nOnly\\ 3D=" + String.join(",", tmpRemovedDescriptors.stream()
                .map(Descriptor::name).toList()) + "\n", StandardCharsets.UTF_8);
        ClusteringService tmpService = this.createService();
        Assertions.assertDoesNotThrow(tmpService::reloadSettings);
        DescriptorSelection tmpSelection = tmpService.getDescriptorSelection();
        Assertions.assertEquals(DescriptorSelection.CUSTOM_PRESET_KEY, tmpSelection.descriptorPresetKeyProperty().get());
        Assertions.assertEquals(Set.of(Descriptor.TPSA, Descriptor.CHI_PATH), Set.of(tmpSelection.getSelectedNonFingerprintDescriptors()));
        Assertions.assertEquals(Set.of(Descriptor.TPSA), tmpSelection.getDescriptorPreset("USER:Mixed").descriptors());
        Assertions.assertEquals(Set.of(), tmpSelection.getDescriptorPreset("USER:Only 3D").descriptors());
        for (Descriptor tmpDescriptor : tmpRemovedDescriptors) {
            Assertions.assertThrows(IllegalArgumentException.class, () -> tmpSelection.descriptorSelectionProperty(tmpDescriptor));
        }
        tmpService.persistSettings();
        String tmpSelectionText = Files.readString(this.tempDirectory.resolve(ClusteringService.DESCRIPTOR_SELECTION_FILE_NAME
                + BasicDefinitions.PREFERENCE_CONTAINER_FILE_EXTENSION), StandardCharsets.UTF_8);
        String tmpPresetsText = Files.readString(tmpPresetsFile, StandardCharsets.UTF_8);
        for (Descriptor tmpDescriptor : tmpRemovedDescriptors) {
            Assertions.assertFalse(tmpSelectionText.contains(DescriptorSelection.getDescriptorSettingName(tmpDescriptor)), tmpDescriptor.name());
            Assertions.assertFalse(tmpPresetsText.contains(tmpDescriptor.name()), tmpDescriptor.name());
        }
    }
    //
    /**
     * Writes the given settings into a preference container file with the given name in the temporary directory, as a
     * settings file of an earlier version.
     *
     * @param aFileName file name without extension
     * @param aSettings settings to write
     * @throws Exception if the file cannot be written
     */
    private void writeSettingsFile(String aFileName, List<Property<?>> aSettings) throws Exception {
        PreferenceUtil.translateJavaFxPropertiesToPreferences(aSettings, this.tempDirectory.toString() + java.io.File.separator
                + aFileName + BasicDefinitions.PREFERENCE_CONTAINER_FILE_EXTENSION).writeRepresentation();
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
    //
    /**
     * Tests the defaults, groups, display names and tooltips of the feature and clustering settings and the available
     * algorithms.
     */
    @Test
    void testFeatureAndClusteringSettingsDefaults() {
        ClusteringService tmpService = this.createService();
        Assertions.assertTrue(tmpService.isFragmentFingerprintUsed());
        Assertions.assertEquals(FeatureType.COUNT, tmpService.getFragmentFingerprintType());
        Assertions.assertEquals(CountTransformationOption.NONE, tmpService.countTransformationProperty().get());
        Assertions.assertEquals(ContinuousTransformationOption.WINSORIZE, tmpService.continuousTransformationProperty().get());
        Assertions.assertFalse(tmpService.correlationFilterProperty().get());
        Assertions.assertEquals(0.95, tmpService.correlationThresholdProperty().get());
        Assertions.assertEquals(CorrelationMethodOption.SPEARMAN, tmpService.correlationMethodProperty().get());
        Assertions.assertEquals(0.1, tmpService.maximumNaNFractionProperty().get());
        Assertions.assertEquals(1.0, tmpService.fragmentMaximumMoleculeShareProperty().get());
        Assertions.assertEquals(0.0, tmpService.fragmentMinimumMoleculeShareProperty().get());
        Assertions.assertEquals(512, tmpService.fragmentMaximumNumberProperty().get());
        Assertions.assertEquals(1, tmpService.fragmentMinimumNumberOfHeavyAtomsProperty().get());
        Assertions.assertEquals(new FragmentFingerprintSource.Limits(1.0, 0.0, 512, 1), tmpService.getFragmentFingerprintLimits());
        Assertions.assertEquals(List.of(tmpService.fragmentFingerprintProperty(), tmpService.fragmentFingerprintTypeProperty(),
                        tmpService.fragmentMaximumMoleculeShareProperty(), tmpService.fragmentMinimumMoleculeShareProperty(),
                        tmpService.fragmentMaximumNumberProperty(), tmpService.fragmentMinimumNumberOfHeavyAtomsProperty()),
                tmpService.fragmentFingerprintSettingsProperties());
        Assertions.assertEquals(List.of(tmpService.countTransformationProperty(), tmpService.continuousTransformationProperty()),
                tmpService.transformationSettingsProperties());
        Assertions.assertEquals(List.of(tmpService.correlationFilterProperty(), tmpService.correlationThresholdProperty(),
                tmpService.correlationMethodProperty()), tmpService.featureFilterSettingsProperties());
        Assertions.assertEquals(List.of(tmpService.maximumNaNFractionProperty()), tmpService.advancedFeatureFilterSettingsProperties());
        Assertions.assertEquals(12, tmpService.featureSettingsProperties().size());
        Assertions.assertEquals(List.of(tmpService.selectedAlgorithmNameProperty(), tmpService.openOverviewAfterClusteringProperty()),
                tmpService.clusteringSettingsProperties());
        Assertions.assertTrue(tmpService.isOverviewOpenedAfterClustering());
        for (List<Property<?>> tmpList : List.of(tmpService.featureSettingsProperties(), tmpService.clusteringSettingsProperties())) {
            for (Property<?> tmpSetting : tmpList) {
                Assertions.assertFalse(tmpService.getSettingNameToDisplayNameMap().get(tmpSetting.getName()).isBlank(), tmpSetting.getName());
                Assertions.assertFalse(tmpService.getSettingNameToTooltipTextMap().get(tmpSetting.getName()).isBlank(), tmpSetting.getName());
            }
        }
        Assertions.assertEquals(List.of(Art2aCosineClustering.ALGORITHM_NAME, Art2aEuclidClustering.ALGORITHM_NAME),
                tmpService.getAvailableAlgorithms().stream().map(IClusteringAlgorithm::getName).toList());
        Assertions.assertEquals(Art2aCosineClustering.ALGORITHM_NAME, tmpService.getSelectedAlgorithm().getName());
        Assertions.assertSame(tmpService.getAlgorithm(Art2aEuclidClustering.ALGORITHM_NAME), tmpService.getAvailableAlgorithms().get(1));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpService.getAlgorithm("K_MEANS"));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpService.setSelectedAlgorithm("K_MEANS"));
        tmpService.setSelectedAlgorithm(Art2aEuclidClustering.ALGORITHM_NAME);
        Assertions.assertEquals(Art2aEuclidClustering.ALGORITHM_NAME, tmpService.getSelectedAlgorithm().getName());
    }
    //
    /**
     * Tests the persistence round trip of the feature settings, the selected algorithm and the settings of each
     * algorithm (each kernel keeps its own convergence threshold), and the restoration of their defaults.
     */
    @Test
    void testFeatureAndAlgorithmSettingsRoundTrip() {
        ClusteringService tmpService = this.createService();
        tmpService.fragmentFingerprintProperty().set(false);
        tmpService.fragmentFingerprintTypeProperty().set(FragmentFingerprintTypeOption.BIT);
        tmpService.countTransformationProperty().set(CountTransformationOption.SQRT);
        tmpService.continuousTransformationProperty().set(ContinuousTransformationOption.NONE);
        tmpService.correlationFilterProperty().set(true);
        tmpService.correlationThresholdProperty().set(0.8);
        tmpService.correlationMethodProperty().set(CorrelationMethodOption.PEARSON);
        tmpService.maximumNaNFractionProperty().set(0.25);
        tmpService.setSelectedAlgorithm(Art2aEuclidClustering.ALGORITHM_NAME);
        tmpService.openOverviewAfterClusteringProperty().set(false);
        AbstractArt2aClustering tmpCosine = (AbstractArt2aClustering) tmpService.getAlgorithm(Art2aCosineClustering.ALGORITHM_NAME);
        AbstractArt2aClustering tmpEuclid = (AbstractArt2aClustering) tmpService.getAlgorithm(Art2aEuclidClustering.ALGORITHM_NAME);
        tmpCosine.convergenceThresholdProperty().set(0.95);
        tmpCosine.maximumNumberOfEpochsProperty().set(20);
        tmpEuclid.convergenceThresholdProperty().set(0.3);
        tmpEuclid.randomSeedProperty().set(5);
        tmpEuclid.offsetForContrastEnhancementProperty().set(2.5);
        tmpService.persistSettings();
        for (String tmpFileName : List.of(ClusteringService.FEATURE_SETTINGS_FILE_NAME, ClusteringService.SELECTED_ALGORITHM_FILE_NAME,
                ClusteringService.ALGORITHM_SETTINGS_FILE_NAME_PREFIX + Art2aCosineClustering.ALGORITHM_NAME,
                ClusteringService.ALGORITHM_SETTINGS_FILE_NAME_PREFIX + Art2aEuclidClustering.ALGORITHM_NAME)) {
            Assertions.assertTrue(Files.isRegularFile(this.tempDirectory.resolve(tmpFileName + BasicDefinitions.PREFERENCE_CONTAINER_FILE_EXTENSION)),
                    tmpFileName);
        }
        ClusteringService tmpReloaded = this.createService();
        tmpReloaded.reloadSettings();
        for (int i = 0; i < tmpService.featureSettingsProperties().size(); i++) {
            Assertions.assertEquals(tmpService.featureSettingsProperties().get(i).getValue(), tmpReloaded.featureSettingsProperties().get(i).getValue());
        }
        Assertions.assertEquals(Art2aEuclidClustering.ALGORITHM_NAME, tmpReloaded.getSelectedAlgorithm().getName());
        Assertions.assertFalse(tmpReloaded.isOverviewOpenedAfterClustering());
        for (IClusteringAlgorithm tmpAlgorithm : tmpService.getAvailableAlgorithms()) {
            IClusteringAlgorithm tmpReloadedAlgorithm = tmpReloaded.getAlgorithm(tmpAlgorithm.getName());
            for (int i = 0; i < tmpAlgorithm.settingsProperties().size(); i++) {
                Assertions.assertEquals(tmpAlgorithm.settingsProperties().get(i).getValue(), tmpReloadedAlgorithm.settingsProperties().get(i).getValue(),
                        tmpAlgorithm.getName() + " " + tmpAlgorithm.settingsProperties().get(i).getName());
            }
        }
        Assertions.assertEquals(0.95, ((AbstractArt2aClustering) tmpReloaded.getAlgorithm(Art2aCosineClustering.ALGORITHM_NAME))
                .convergenceThresholdProperty().get());
        Assertions.assertEquals(0.3, ((AbstractArt2aClustering) tmpReloaded.getAlgorithm(Art2aEuclidClustering.ALGORITHM_NAME))
                .convergenceThresholdProperty().get());
        FeaturePreprocessing tmpPreprocessing = tmpReloaded.createFeaturePreprocessing();
        Assertions.assertEquals(FeatureTransformation.SQRT, tmpPreprocessing.countTransformation());
        Assertions.assertEquals(FeatureTransformation.NONE, tmpPreprocessing.continuousTransformation());
        Assertions.assertTrue(tmpPreprocessing.isCorrelationFilterEnabled());
        Assertions.assertEquals(0.8, tmpPreprocessing.correlationThreshold());
        Assertions.assertEquals(FeatureFilter.CorrelationMethod.PEARSON, tmpPreprocessing.correlationMethod());
        Assertions.assertEquals(0.25, tmpPreprocessing.maximumNaNFraction());
        //defaults
        tmpReloaded.restoreDefaultSettings();
        Assertions.assertTrue(tmpReloaded.isFragmentFingerprintUsed());
        Assertions.assertEquals(0.1, tmpReloaded.maximumNaNFractionProperty().get());
        Assertions.assertEquals(Art2aCosineClustering.ALGORITHM_NAME, tmpReloaded.getSelectedAlgorithm().getName());
        Assertions.assertTrue(tmpReloaded.isOverviewOpenedAfterClustering());
        Assertions.assertEquals(0.99, ((AbstractArt2aClustering) tmpReloaded.getAlgorithm(Art2aCosineClustering.ALGORITHM_NAME))
                .convergenceThresholdProperty().get());
        Assertions.assertEquals(1, ((AbstractArt2aClustering) tmpReloaded.getAlgorithm(Art2aEuclidClustering.ALGORITHM_NAME))
                .randomSeedProperty().get());
    }
    //
    /**
     * Tests that the reload is robust: unknown entries are ignored, missing entries and an unknown algorithm name leave
     * the respective settings unchanged.
     *
     * @throws Exception if the test files cannot be written
     */
    @Test
    void testReloadIgnoresUnknownAndMissingEntries() throws Exception {
        String tmpDirectory = this.tempDirectory.toString() + java.io.File.separator;
        List<Property<?>> tmpSelectionFile = List.of(new SimpleStringProperty(this, "Clustering algorithm setting", "K_MEANS"),
                new SimpleIntegerProperty(this, "Unknown setting", 3));
        PreferenceUtil.translateJavaFxPropertiesToPreferences(tmpSelectionFile, tmpDirectory + ClusteringService.SELECTED_ALGORITHM_FILE_NAME
                + BasicDefinitions.PREFERENCE_CONTAINER_FILE_EXTENSION).writeRepresentation();
        List<Property<?>> tmpAlgorithmFile = List.of(new SimpleIntegerProperty(this, "Random seed setting", 7),
                new SimpleBooleanProperty(this, "Unknown setting", true));
        PreferenceUtil.translateJavaFxPropertiesToPreferences(tmpAlgorithmFile, tmpDirectory + ClusteringService.ALGORITHM_SETTINGS_FILE_NAME_PREFIX
                + Art2aEuclidClustering.ALGORITHM_NAME + BasicDefinitions.PREFERENCE_CONTAINER_FILE_EXTENSION).writeRepresentation();
        List<Property<?>> tmpFeatureFile = List.of(new SimpleDoubleProperty(this, "Maximum NaN fraction setting", 0.5),
                new SimpleStringProperty(this, "Count transformation setting", "UNKNOWN_OPTION"));
        PreferenceUtil.translateJavaFxPropertiesToPreferences(tmpFeatureFile, tmpDirectory + ClusteringService.FEATURE_SETTINGS_FILE_NAME
                + BasicDefinitions.PREFERENCE_CONTAINER_FILE_EXTENSION).writeRepresentation();
        ClusteringService tmpService = this.createService();
        tmpService.reloadSettings();
        Assertions.assertEquals(Art2aCosineClustering.ALGORITHM_NAME, tmpService.getSelectedAlgorithm().getName());
        AbstractArt2aClustering tmpEuclid = (AbstractArt2aClustering) tmpService.getAlgorithm(Art2aEuclidClustering.ALGORITHM_NAME);
        Assertions.assertEquals(7, tmpEuclid.randomSeedProperty().get());
        Assertions.assertEquals(0.1, tmpEuclid.convergenceThresholdProperty().get());
        Assertions.assertEquals(1, ((AbstractArt2aClustering) tmpService.getAlgorithm(Art2aCosineClustering.ALGORITHM_NAME)).randomSeedProperty().get());
        Assertions.assertEquals(0.5, tmpService.maximumNaNFractionProperty().get());
        Assertions.assertEquals(ClusteringService.COUNT_TRANSFORMATION_OPTION_DEFAULT, tmpService.countTransformationProperty().get());
    }
    //
    /**
     * Tests the feature sources with and without fragmentation and the switch of the fragment fingerprint, the
     * clustering task of the service and the step task.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void testFeatureSourcesAndClusteringTask() throws Exception {
        ClusteringService tmpService = this.createService();
        Assertions.assertEquals(List.of(DescriptorSource.ID), tmpService.createFeatureSources(false).stream().map(IFeatureSource::getId).toList());
        Assertions.assertEquals(List.of(FragmentFingerprintSource.ID, DescriptorSource.ID),
                tmpService.createFeatureSources("Frag", false).stream().map(IFeatureSource::getId).toList());
        tmpService.fragmentFingerprintProperty().set(false);
        Assertions.assertEquals(List.of(DescriptorSource.ID), tmpService.createFeatureSources("Frag", false).stream().map(IFeatureSource::getId).toList());
        Assertions.assertNull(tmpService.createClusteringTask(ClusteringServiceTest.createMolecules(), "Frag", false).getFragmentationName());
        tmpService.fragmentFingerprintProperty().set(true);
        tmpService.fragmentFingerprintTypeProperty().set(FragmentFingerprintTypeOption.BIT);
        Assertions.assertEquals(FeatureType.BIT, tmpService.createFragmentFingerprintSource("Frag").getFeatureType());
        //molecules with fragments, clustered with the fragment fingerprint and two descriptors
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>();
        String[] tmpSmiles = new String[] {"c1ccccc1O", "c1ccccc1N", "CCO", "CCCO", "CC(=O)O", "CCC(=O)O"};
        String[] tmpFragments = new String[] {"c1ccccc1", "c1ccccc1", "CO", "CO", "C(=O)O", "C(=O)O"};
        for (int i = 0; i < tmpSmiles.length; i++) {
            MoleculeDataModel tmpMolecule = new MoleculeDataModel(tmpSmiles[i], "m" + i, new HashMap<>());
            tmpMolecule.getFragmentFrequencies().put("Frag", Map.of(tmpFragments[i], 1, "C", i % 3 + 1));
            tmpMolecules.add(tmpMolecule);
        }
        DescriptorSelection tmpSelection = tmpService.getDescriptorSelection();
        tmpSelection.applyDescriptorPreset(DescriptorPresetOption.NONE);
        tmpSelection.setDescriptorSelected(Descriptor.TPSA, true);
        tmpSelection.setDescriptorSelected(Descriptor.X_LOG_P, true);
        tmpService.setSelectedAlgorithm(Art2aEuclidClustering.ALGORITHM_NAME);
        ClusteringTask tmpTask = tmpService.createClusteringTask(tmpMolecules, "Frag", false);
        Assertions.assertEquals("Frag", tmpTask.getFragmentationName());
        Assertions.assertEquals(Art2aEuclidClustering.ALGORITHM_NAME, tmpTask.getAlgorithmName());
        ClusteringRun tmpRun = tmpTask.call();
        Assertions.assertEquals(6, tmpRun.getResult().getRowCount());
        //with the defaults (no share limits) every fragment that occurs in at least two molecules is used
        Assertions.assertEquals(List.of("C", "C(=O)O", "CO", "c1ccccc1"), tmpRun.getRawMatrix().getColumns().subList(0, 4).stream()
                .map(FeatureColumn::name).toList());
        Assertions.assertEquals(0, tmpRun.getFragmentDictionaryStatistics().droppedByMaximumShare());
        //"C" occurs in every molecule, more than a maximum share of 90 %
        tmpService.fragmentMaximumMoleculeShareProperty().set(0.9);
        ClusteringRun tmpLimitedRun = tmpService.createClusteringTask(tmpMolecules, "Frag", false).call();
        Assertions.assertEquals(List.of("C(=O)O", "CO", "c1ccccc1"), tmpLimitedRun.getRawMatrix().getColumns().subList(0, 3).stream()
                .map(FeatureColumn::name).toList());
        FragmentFingerprintSource.DictionaryStatistics tmpStatistics = tmpLimitedRun.getFragmentDictionaryStatistics();
        Assertions.assertEquals(6, tmpStatistics.numberOfFragmentedMolecules());
        Assertions.assertEquals(4, tmpStatistics.numberOfFragments());
        Assertions.assertEquals(1, tmpStatistics.droppedByMaximumShare());
        Assertions.assertEquals(3, tmpStatistics.numberOfColumns());
        Assertions.assertSame(tmpStatistics, tmpLimitedRun.withResult(tmpLimitedRun.getResult()).getFragmentDictionaryStatistics());
        Assertions.assertEquals(FeatureKind.FRAGMENT, tmpRun.getPreparedMatrix().getColumn(0).kind());
        Assertions.assertEquals(Art2aEuclidClustering.ALGORITHM_NAME, tmpRun.getAlgorithmName());
        ResolutionStepTask tmpStepTask = tmpService.createResolutionStepTask(tmpRun, StepDirection.FINER);
        ResolutionStepResult tmpStep = tmpStepTask.call();
        Assertions.assertNotEquals(ResolutionStepResult.Status.CANCELLED, tmpStep.status());
        Assertions.assertFalse(tmpStep.evaluatedResults().isEmpty());
    }
}
