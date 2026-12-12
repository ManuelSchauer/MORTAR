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
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureChoice;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureKind;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureType;
import de.unijena.cheminf.mortar.model.clustering.feature.FragmentFingerprintSource;
import de.unijena.cheminf.mortar.model.clustering.feature.FragmentFingerprintTypeOption;
import de.unijena.cheminf.mortar.model.clustering.feature.IFeatureSource;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.descriptor.Descriptor;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

/**
 * Tests of the feature choice of the bar ({@link FeatureChoice}) and its resolution by the {@link ClusteringService}:
 * every kind of entry, "as in settings" with a combination, the fallback of a choice that does not exist, the two
 * stored choices and their persistence.
 *
 * @author Manuel Schauer
 */
class FeatureChoiceTest {
    /**
     * Name of the test fragmentation.
     */
    private static final String FRAGMENTATION_NAME = "Frag";
    /**
     * Temporary settings directory, provided by JUnit.
     */
    @TempDir
    Path tempDirectory;
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    FeatureChoiceTest() {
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
     * Returns the descriptors of the descriptor source among the given sources.
     *
     * @param aSourceList feature sources
     * @return descriptors, null if there is no descriptor source
     */
    private static List<Descriptor> getDescriptors(List<IFeatureSource> aSourceList) {
        for (IFeatureSource tmpSource : aSourceList) {
            if (tmpSource instanceof DescriptorSource tmpDescriptorSource) {
                return List.of(tmpDescriptorSource.getDescriptors());
            }
        }
        return null;
    }
    //
    /**
     * Returns the ids of the given sources.
     *
     * @param aSourceList feature sources
     * @return ids in column order
     */
    private static List<String> getIds(List<IFeatureSource> aSourceList) {
        return aSourceList.stream().map(IFeatureSource::getId).toList();
    }
    //
    /**
     * Tests the keys of the choices and the checks of the record.
     */
    @Test
    void testKeys() {
        for (FeatureChoice tmpChoice : List.of(FeatureChoice.CIRCULAR_FINGERPRINT, FeatureChoice.MACCS_FINGERPRINT,
                FeatureChoice.PUBCHEM_FINGERPRINT, FeatureChoice.FRAGMENT_FINGERPRINT, FeatureChoice.AS_IN_SETTINGS,
                FeatureChoice.ofPreset("CORE"), FeatureChoice.ofPreset("USER:My set"))) {
            Assertions.assertEquals(tmpChoice, FeatureChoice.fromKey(tmpChoice.key()));
        }
        Assertions.assertEquals("CORE", FeatureChoice.ofPreset("CORE").key());
        Assertions.assertEquals("AS_IN_SETTINGS", FeatureChoice.AS_IN_SETTINGS.key());
        Assertions.assertNull(FeatureChoice.fromKey(null));
        Assertions.assertNull(FeatureChoice.fromKey(" "));
        Assertions.assertThrows(NullPointerException.class, () -> new FeatureChoice(FeatureChoice.Kind.PRESET, null));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new FeatureChoice(FeatureChoice.Kind.MACCS_FINGERPRINT, "CORE"));
        Assertions.assertThrows(UnsupportedOperationException.class, FeatureChoice.Kind.PRESET::getDisplayName);
        Assertions.assertEquals("MACCS keys", FeatureChoice.Kind.MACCS_FINGERPRINT.getDisplayName());
    }
    //
    /**
     * Tests the defaults and the offered choices: the molecules tab offers no fragment fingerprint, "None" is offered
     * nowhere.
     */
    @Test
    void testDefaultsAndAvailableChoices() {
        ClusteringService tmpService = this.createService();
        Assertions.assertEquals(FeatureChoice.ofPreset(DescriptorPresetOption.COMPOSITION.name()), tmpService.getFeatureChoice(false));
        Assertions.assertEquals(FeatureChoice.FRAGMENT_FINGERPRINT, tmpService.getFeatureChoice(true));
        List<FeatureChoice> tmpMoleculeChoices = tmpService.getAvailableFeatureChoices(false);
        Assertions.assertFalse(tmpMoleculeChoices.contains(FeatureChoice.FRAGMENT_FINGERPRINT));
        Assertions.assertFalse(tmpMoleculeChoices.contains(FeatureChoice.ofPreset(DescriptorPresetOption.NONE.name())));
        Assertions.assertEquals(12, tmpMoleculeChoices.size());
        List<FeatureChoice> tmpFragmentationChoices = tmpService.getAvailableFeatureChoices(true);
        Assertions.assertEquals(FeatureChoice.FRAGMENT_FINGERPRINT, tmpFragmentationChoices.get(8));
        Assertions.assertEquals(FeatureChoice.AS_IN_SETTINGS, tmpFragmentationChoices.getLast());
    }
    //
    /**
     * Tests a preset entry: exactly the descriptors of the preset, no fingerprint, whatever the settings say.
     */
    @Test
    void testPresetChoice() {
        ClusteringService tmpService = this.createService();
        DescriptorSelection tmpSelection = tmpService.getDescriptorSelection();
        tmpSelection.selectDescriptorPreset(DescriptorPresetOption.EXTENDED.name());
        tmpSelection.maccsFingerprintProperty().set(true);
        FeatureChoice tmpChoice = FeatureChoice.ofPreset(DescriptorPresetOption.CORE.name());
        List<IFeatureSource> tmpSources = tmpService.createFeatureSources(tmpChoice, FeatureChoiceTest.FRAGMENTATION_NAME, false);
        Assertions.assertEquals(List.of(DescriptorSource.ID), FeatureChoiceTest.getIds(tmpSources));
        Assertions.assertEquals(List.of(Descriptor.MOLECULAR_WEIGHT, Descriptor.TPSA, Descriptor.FRACTIONAL_CSP3, Descriptor.X_LOG_P),
                FeatureChoiceTest.getDescriptors(tmpSources));
        Assertions.assertEquals(DescriptorPresetOption.CORE_DESCRIPTORS, Set.copyOf(FeatureChoiceTest.getDescriptors(tmpSources)));
        Assertions.assertTrue(tmpService.hasFeatures(tmpChoice, false));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpService.getDescriptors(FeatureChoice.ofPreset("USER:unknown")));
    }
    //
    /**
     * Tests the fingerprint entries: exactly one fingerprint with the parameters of the settings, no descriptors; the
     * fragment fingerprint also if its switch is off, but only for a fragmentation.
     */
    @Test
    void testFingerprintChoices() {
        ClusteringService tmpService = this.createService();
        DescriptorSelection tmpSelection = tmpService.getDescriptorSelection();
        tmpSelection.circularFingerprintTypeProperty().set(CircularFingerprintTypeOption.FCFP);
        tmpSelection.circularFingerprintRadiusProperty().set(CircularFingerprintRadiusOption.RADIUS_3);
        tmpSelection.circularFingerprintSizeProperty().set(2048);
        List<IFeatureSource> tmpCircular = tmpService.createFeatureSources(FeatureChoice.CIRCULAR_FINGERPRINT, null, false);
        Assertions.assertEquals(List.of(Descriptor.CIRCULAR_FINGERPRINTER_FCFP_6), FeatureChoiceTest.getDescriptors(tmpCircular));
        Assertions.assertEquals(2048, ((DescriptorSource) tmpCircular.getFirst()).getCircularFingerprintSize());
        Assertions.assertEquals(List.of(Descriptor.MACCS_FINGERPRINTER),
                FeatureChoiceTest.getDescriptors(tmpService.createFeatureSources(FeatureChoice.MACCS_FINGERPRINT, null, false)));
        Assertions.assertEquals(List.of(Descriptor.PUBCHEM_FINGERPRINTER),
                FeatureChoiceTest.getDescriptors(tmpService.createFeatureSources(FeatureChoice.PUBCHEM_FINGERPRINT, null, false)));
        //the fragment fingerprint: its switch does not matter, type and limits come from the settings
        tmpService.fragmentFingerprintProperty().set(false);
        tmpService.fragmentFingerprintTypeProperty().set(FragmentFingerprintTypeOption.BIT);
        tmpService.fragmentMaximumNumberProperty().set(7);
        List<IFeatureSource> tmpFragment = tmpService.createFeatureSources(FeatureChoice.FRAGMENT_FINGERPRINT, FeatureChoiceTest.FRAGMENTATION_NAME,
                false);
        Assertions.assertEquals(List.of(FragmentFingerprintSource.ID), FeatureChoiceTest.getIds(tmpFragment));
        FragmentFingerprintSource tmpFragmentSource = (FragmentFingerprintSource) tmpFragment.getFirst();
        Assertions.assertEquals(FeatureType.BIT, tmpFragmentSource.getFeatureType());
        Assertions.assertEquals(7, tmpFragmentSource.getLimits().maximumNumberOfFragments());
        Assertions.assertTrue(tmpService.hasFeatures(FeatureChoice.FRAGMENT_FINGERPRINT, true));
        //without a fragmentation there is nothing
        Assertions.assertTrue(tmpService.createFeatureSources(FeatureChoice.FRAGMENT_FINGERPRINT, null, false).isEmpty());
        Assertions.assertFalse(tmpService.hasFeatures(FeatureChoice.FRAGMENT_FINGERPRINT, false));
        Assertions.assertFalse(tmpService.isAvailableFeatureChoice(FeatureChoice.FRAGMENT_FINGERPRINT, false));
    }
    //
    /**
     * Tests "as in settings": the descriptor selection, the fingerprint switches and, for a fragmentation, the fragment
     * fingerprint switch of the settings, in any combination; nothing switched on gives no feature.
     */
    @Test
    void testAsInSettings() {
        ClusteringService tmpService = this.createService();
        DescriptorSelection tmpSelection = tmpService.getDescriptorSelection();
        tmpSelection.selectDescriptorPreset(DescriptorPresetOption.CORE.name());
        tmpSelection.setDescriptorSelected(Descriptor.ATOM_COUNT_N, true);
        tmpSelection.maccsFingerprintProperty().set(true);
        tmpSelection.circularFingerprintProperty().set(true);
        tmpService.fragmentFingerprintProperty().set(true);
        List<IFeatureSource> tmpSources = tmpService.createFeatureSources(FeatureChoice.AS_IN_SETTINGS, FeatureChoiceTest.FRAGMENTATION_NAME, false);
        Assertions.assertEquals(List.of(FragmentFingerprintSource.ID, DescriptorSource.ID), FeatureChoiceTest.getIds(tmpSources));
        Assertions.assertEquals(List.of(tmpSelection.getSelectedDescriptors()), FeatureChoiceTest.getDescriptors(tmpSources));
        Assertions.assertEquals(7, FeatureChoiceTest.getDescriptors(tmpSources).size());
        //molecules without fragmentation: no fragment fingerprint
        Assertions.assertEquals(List.of(DescriptorSource.ID), FeatureChoiceTest.getIds(tmpService.createFeatureSources(FeatureChoice.AS_IN_SETTINGS,
                null, false)));
        //only the fragment fingerprint switched on: a feature for a fragmentation, none for the molecules tab
        tmpSelection.selectDescriptorPreset(DescriptorPresetOption.NONE.name());
        tmpSelection.maccsFingerprintProperty().set(false);
        tmpSelection.circularFingerprintProperty().set(false);
        Assertions.assertTrue(tmpService.hasFeatures(FeatureChoice.AS_IN_SETTINGS, true));
        Assertions.assertFalse(tmpService.hasFeatures(FeatureChoice.AS_IN_SETTINGS, false));
        tmpService.fragmentFingerprintProperty().set(false);
        Assertions.assertFalse(tmpService.hasFeatures(FeatureChoice.AS_IN_SETTINGS, true));
        Assertions.assertTrue(tmpService.createFeatureSources(FeatureChoice.AS_IN_SETTINGS, FeatureChoiceTest.FRAGMENTATION_NAME, false).isEmpty());
        //every other entry gives features
        for (FeatureChoice tmpChoice : tmpService.getAvailableFeatureChoices(true)) {
            Assertions.assertEquals(tmpChoice != FeatureChoice.AS_IN_SETTINGS, tmpService.hasFeatures(tmpChoice, true), tmpChoice.key());
        }
    }
    //
    /**
     * Tests the fallback of a stored choice that does not exist: an unknown or deleted own preset, the preset without
     * descriptors and, for the molecules tab, the fragment fingerprint fall back to the default; and that the switch to
     * "as in settings" sets both choices.
     *
     * @throws Exception if the presets cannot be written
     */
    @Test
    void testFallbackAndSwitchToSettings() throws Exception {
        ClusteringService tmpService = this.createService();
        tmpService.moleculesFeatureChoiceProperty().set("USER:does not exist");
        Assertions.assertEquals(ClusteringService.MOLECULES_FEATURE_CHOICE_DEFAULT.key(), tmpService.moleculesFeatureChoiceProperty().get());
        tmpService.moleculesFeatureChoiceProperty().set(FeatureChoice.FRAGMENT_FINGERPRINT.key());
        Assertions.assertEquals(ClusteringService.MOLECULES_FEATURE_CHOICE_DEFAULT.key(), tmpService.moleculesFeatureChoiceProperty().get());
        tmpService.fragmentationFeatureChoiceProperty().set(DescriptorPresetOption.NONE.name());
        Assertions.assertEquals(ClusteringService.FRAGMENTATION_FEATURE_CHOICE_DEFAULT.key(), tmpService.fragmentationFeatureChoiceProperty().get());
        //an own preset that is deleted
        DescriptorSelection tmpSelection = tmpService.getDescriptorSelection();
        tmpSelection.setDescriptorSelected(Descriptor.CHI_PATH, true);
        String tmpKey = tmpSelection.saveCurrentDescriptorSelectionAsPreset("My set");
        tmpService.moleculesFeatureChoiceProperty().set(tmpKey);
        tmpService.fragmentationFeatureChoiceProperty().set(tmpKey);
        Assertions.assertEquals(FeatureChoice.ofPreset(tmpKey), tmpService.getFeatureChoice(false));
        Assertions.assertEquals(FeatureChoice.ofPreset(tmpKey), tmpService.getFeatureChoice(true));
        tmpSelection.deleteUserDescriptorPreset(tmpKey);
        Assertions.assertEquals(ClusteringService.MOLECULES_FEATURE_CHOICE_DEFAULT, tmpService.getFeatureChoice(false));
        Assertions.assertEquals(ClusteringService.FRAGMENTATION_FEATURE_CHOICE_DEFAULT, tmpService.getFeatureChoice(true));
        tmpService.useSettingsForFeatureChoices();
        Assertions.assertEquals(FeatureChoice.AS_IN_SETTINGS, tmpService.getFeatureChoice(false));
        Assertions.assertEquals(FeatureChoice.AS_IN_SETTINGS, tmpService.getFeatureChoice(true));
        tmpService.restoreDefaultSettings();
        Assertions.assertEquals(ClusteringService.MOLECULES_FEATURE_CHOICE_DEFAULT, tmpService.getFeatureChoice(false));
        Assertions.assertEquals(ClusteringService.FRAGMENTATION_FEATURE_CHOICE_DEFAULT, tmpService.getFeatureChoice(true));
    }
    //
    /**
     * Tests the persistence of both choices, also of an own preset, which is resolved after the reload.
     *
     * @throws Exception if the presets cannot be written
     */
    @Test
    void testPersistence() throws Exception {
        ClusteringService tmpService = this.createService();
        tmpService.getDescriptorSelection().setDescriptorSelected(Descriptor.CHI_PATH, true);
        String tmpKey = tmpService.getDescriptorSelection().saveCurrentDescriptorSelectionAsPreset("My set");
        tmpService.moleculesFeatureChoiceProperty().set(tmpKey);
        tmpService.fragmentationFeatureChoiceProperty().set(FeatureChoice.MACCS_FINGERPRINT.key());
        tmpService.persistSettings();
        ClusteringService tmpReloaded = this.createService();
        tmpReloaded.reloadSettings();
        Assertions.assertEquals(FeatureChoice.ofPreset(tmpKey), tmpReloaded.getFeatureChoice(false));
        Assertions.assertEquals(FeatureChoice.MACCS_FINGERPRINT, tmpReloaded.getFeatureChoice(true));
    }
    //
    /**
     * Tests clusterings with the choices: the fragment fingerprint alone gives only fragment columns and the run names
     * the fragmentation; a preset gives only its descriptors and no fragmentation.
     *
     * @throws Exception if the clustering fails
     */
    @Test
    void testClusteringWithChoices() throws Exception {
        ClusteringService tmpService = this.createService();
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>();
        String[] tmpSmiles = new String[] {"c1ccccc1O", "c1ccccc1N", "CCO", "CCCO", "CC(=O)O", "CCC(=O)O"};
        String[] tmpFragments = new String[] {"c1ccccc1", "c1ccccc1", "CO", "CO", "C(=O)O", "C(=O)O"};
        for (int i = 0; i < tmpSmiles.length; i++) {
            MoleculeDataModel tmpMolecule = new MoleculeDataModel(tmpSmiles[i], "m" + i, new HashMap<>());
            tmpMolecule.getFragmentFrequencies().put(FeatureChoiceTest.FRAGMENTATION_NAME, Map.of(tmpFragments[i], 1));
            tmpMolecules.add(tmpMolecule);
        }
        ClusteringRun tmpFragmentRun = tmpService.createClusteringTask(tmpMolecules, tmpService.getFeatureChoice(true),
                FeatureChoiceTest.FRAGMENTATION_NAME, false).call();
        Assertions.assertEquals(FeatureChoiceTest.FRAGMENTATION_NAME, tmpFragmentRun.getFragmentationName());
        Assertions.assertEquals(3, tmpFragmentRun.getRawMatrix().getColumnCount());
        Assertions.assertEquals(3, tmpFragmentRun.getRawMatrix().getColumnIndices(FeatureKind.FRAGMENT).length);
        ClusteringRun tmpPresetRun = tmpService.createClusteringTask(tmpMolecules, FeatureChoice.ofPreset(DescriptorPresetOption.CORE.name()),
                FeatureChoiceTest.FRAGMENTATION_NAME, false).call();
        Assertions.assertNull(tmpPresetRun.getFragmentationName());
        Assertions.assertEquals(4, tmpPresetRun.getRawMatrix().getColumnCount());
        Assertions.assertEquals(10, tmpService.createFeatureCalculationTask(tmpMolecules, tmpService.getFeatureChoice(false), false).call()
                .getColumnCount());
    }
}
