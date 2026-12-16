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

import de.unijena.cheminf.mortar.model.descriptor.Descriptor;
import de.unijena.cheminf.mortar.preference.PreferenceUtil;

import javafx.beans.property.Property;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.Set;

/**
 * Tests for {@link DescriptorSelection}, {@link DescriptorPreset}, {@link DescriptorPresetOption} and the fingerprint
 * options. All tests use a temporary settings directory.
 *
 * @author Manuel Schauer
 */
class DescriptorSelectionTest {
    /**
     * Temporary settings directory provided by JUnit.
     */
    @TempDir
    Path tempDirectory;
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    DescriptorSelectionTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Creates a selection in the temporary directory.
     *
     * @return new selection
     */
    private DescriptorSelection createSelection() {
        return new DescriptorSelection(this.tempDirectory.toString());
    }
    //
    /**
     * Tests the defaults, that all settings are persistable and have a display name and a tooltip and that the preset
     * comes first in the persistence order.
     */
    @Test
    void testDefaultsAndSettings() {
        DescriptorSelection tmpSelection = this.createSelection();
        Assertions.assertEquals(DescriptorPresetOption.COMPOSITION.name(), tmpSelection.descriptorPresetKeyProperty().get());
        Assertions.assertEquals(DescriptorPresetOption.COMPOSITION_DESCRIPTORS, Set.of(tmpSelection.getSelectedDescriptors()));
        Assertions.assertFalse(tmpSelection.circularFingerprintProperty().get());
        Assertions.assertFalse(tmpSelection.maccsFingerprintProperty().get());
        Assertions.assertFalse(tmpSelection.pubChemFingerprintProperty().get());
        Assertions.assertEquals(CircularFingerprintTypeOption.ECFP, tmpSelection.circularFingerprintTypeProperty().get());
        Assertions.assertEquals(CircularFingerprintRadiusOption.RADIUS_2, tmpSelection.circularFingerprintRadiusProperty().get());
        Assertions.assertEquals(1024, tmpSelection.getCircularFingerprintSize());
        List<Property<?>> tmpSettings = tmpSelection.settingsProperties();
        Assertions.assertSame(tmpSelection.descriptorPresetKeyProperty(), tmpSettings.getFirst());
        Assertions.assertEquals(1 + 4 + 2 + tmpSelection.descriptorSelectionSettingsProperties().size(), tmpSettings.size());
        Assertions.assertDoesNotThrow(() -> PreferenceUtil.checkPropertiesForPreferenceRestrictions(tmpSettings));
        for (Property<?> tmpSetting : tmpSettings) {
            Assertions.assertFalse(tmpSelection.getSettingNameToDisplayNameMap().get(tmpSetting.getName()).isBlank(), tmpSetting.getName());
            Assertions.assertFalse(tmpSelection.getSettingNameToTooltipTextMap().get(tmpSetting.getName()).isBlank(), tmpSetting.getName());
        }
        //the descriptor list contains the offered descriptors: no fingerprint and no descriptor that needs 3D coordinates
        Assertions.assertEquals(Arrays.stream(Descriptor.getAllDescriptors()).filter(aDescriptor -> !aDescriptor.isFingerprint()
                && !aDescriptor.requires3DCoordinates()).toList(), List.copyOf(DescriptorSelection.OFFERED_DESCRIPTORS));
        Assertions.assertEquals(62, DescriptorSelection.OFFERED_DESCRIPTORS.size());
        Assertions.assertEquals(DescriptorSelection.OFFERED_DESCRIPTORS.size(), tmpSelection.descriptorSelectionSettingsProperties().size());
        Assertions.assertFalse(tmpSelection.getSettingNameToDisplayNameMap().containsKey(DescriptorSelection.getDescriptorSettingName(Descriptor.CPSA)));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpSelection.setDescriptorSelected(Descriptor.WHIM, true));
        Assertions.assertEquals("Descriptor X LOG P", DescriptorSelection.getDescriptorSettingName(Descriptor.X_LOG_P));
        Assertions.assertEquals("Chi Path (slow)", DescriptorSelection.getDescriptorDisplayName(Descriptor.CHI_PATH));
        Assertions.assertEquals("TPSA", DescriptorSelection.getDescriptorDisplayName(Descriptor.TPSA));
    }
    //
    /**
     * Tests the curated presets: five presets with 4, 7, 10, 13 and 18 descriptors, each a superset of the previous one,
     * all of them fast, reliable offered descriptors with one column, and members of the preset of all fast descriptors;
     * and the presets of all fast and of all descriptors with 52 and 62 offered descriptors.
     */
    @Test
    void testCuratedPresets() {
        List<Set<Descriptor>> tmpPresets = List.of(DescriptorPresetOption.CORE_DESCRIPTORS, DescriptorPresetOption.DRUG_LIKE_DESCRIPTORS,
                DescriptorPresetOption.COMPOSITION_DESCRIPTORS, DescriptorPresetOption.SHAPE_DESCRIPTORS,
                DescriptorPresetOption.EXTENDED_DESCRIPTORS);
        List<DescriptorPresetOption> tmpOptions = List.of(DescriptorPresetOption.CORE, DescriptorPresetOption.DRUG_LIKE,
                DescriptorPresetOption.COMPOSITION, DescriptorPresetOption.SHAPE, DescriptorPresetOption.EXTENDED);
        Assertions.assertEquals(List.of(4, 7, 10, 13, 18), tmpPresets.stream().map(Set::size).toList());
        for (int i = 0; i < tmpPresets.size(); i++) {
            Assertions.assertEquals(tmpPresets.get(i), tmpOptions.get(i).toDescriptorPreset().descriptors());
            if (i > 0) {
                Assertions.assertTrue(tmpPresets.get(i).containsAll(tmpPresets.get(i - 1)));
            }
            for (Descriptor tmpDescriptor : tmpPresets.get(i)) {
                Assertions.assertTrue(DescriptorPresetOption.FAST.includes(tmpDescriptor), tmpDescriptor.name());
                Assertions.assertEquals(1, tmpDescriptor.getDescriptorComponentNumber(), tmpDescriptor.name());
            }
            Assertions.assertTrue(tmpOptions.get(i).getTooltipText().startsWith(tmpPresets.get(i).size() + " descriptors"));
        }
        Assertions.assertEquals(DescriptorPresetOption.COMPOSITION, DescriptorSelection.DESCRIPTOR_PRESET_OPTION_DEFAULT);
        Assertions.assertEquals(52, DescriptorPresetOption.FAST.toDescriptorPreset().descriptors().size());
        Assertions.assertEquals(DescriptorSelection.OFFERED_DESCRIPTORS, DescriptorPresetOption.ALL_2D.toDescriptorPreset().descriptors());
        Assertions.assertEquals("All fast", DescriptorPresetOption.FAST.getDisplayName());
        Assertions.assertEquals("All", DescriptorPresetOption.ALL_2D.getDisplayName());
        Assertions.assertEquals(DescriptorPresetOption.ALL_2D, DescriptorPresetOption.getSuccessorOfRemovedPreset("ALL"));
        Assertions.assertNull(DescriptorPresetOption.getSuccessorOfRemovedPreset("BASIC"));
        Assertions.assertNull(DescriptorPresetOption.getSuccessorOfRemovedPreset(null));
    }
    //
    /**
     * Tests that a preset sets the check boxes, that a deviating manual change switches the selection to custom, that a
     * change that makes the selection equal to a preset switches to this preset, and that restoring the defaults
     * selects the default preset again.
     */
    @Test
    void testPresets() {
        DescriptorSelection tmpSelection = this.createSelection();
        tmpSelection.selectDescriptorPreset(DescriptorPresetOption.CORE.name());
        Assertions.assertEquals(DescriptorPresetOption.CORE_DESCRIPTORS, Set.of(tmpSelection.getSelectedDescriptors()));
        //selecting a descriptor of the preset again keeps the preset
        tmpSelection.setDescriptorSelected(Descriptor.TPSA, true);
        Assertions.assertEquals(DescriptorPresetOption.CORE.name(), tmpSelection.descriptorPresetKeyProperty().get());
        //a deviation switches to custom and keeps the check boxes
        tmpSelection.setDescriptorSelected(Descriptor.CHI_PATH, true);
        Assertions.assertTrue(tmpSelection.isDescriptorSelected(Descriptor.CHI_PATH));
        Assertions.assertEquals(DescriptorSelection.CUSTOM_PRESET_KEY, tmpSelection.descriptorPresetKeyProperty().get());
        Assertions.assertEquals(DescriptorPresetOption.CORE_DESCRIPTORS.size() + 1, tmpSelection.getSelectedDescriptors().length);
        Assertions.assertEquals("Core (4) (custom)", tmpSelection.getProposedUserPresetName());
        Assertions.assertEquals("Custom (not saved)", tmpSelection.getDescriptorPresetDisplayName(DescriptorSelection.CUSTOM_PRESET_KEY));
        Assertions.assertEquals("Core (4)", tmpSelection.getDescriptorPresetDisplayName(DescriptorPresetOption.CORE.name()));
        //undoing the deviation switches back to the preset
        tmpSelection.setDescriptorSelected(Descriptor.CHI_PATH, false);
        Assertions.assertEquals(DescriptorPresetOption.CORE.name(), tmpSelection.descriptorPresetKeyProperty().get());
        //switching on the descriptors the next preset adds ends at that preset, custom in between
        tmpSelection.setDescriptorSelected(Descriptor.ROTATABLE_BONDS_COUNT, true);
        tmpSelection.setDescriptorSelected(Descriptor.H_BOND_DONOR_COUNT, true);
        Assertions.assertEquals(DescriptorSelection.CUSTOM_PRESET_KEY, tmpSelection.descriptorPresetKeyProperty().get());
        tmpSelection.setDescriptorSelected(Descriptor.AROMATIC_ATOMS_COUNT, true);
        Assertions.assertEquals(DescriptorPresetOption.DRUG_LIKE.name(), tmpSelection.descriptorPresetKeyProperty().get());
        //switching off every descriptor ends at the preset without descriptors
        for (Descriptor tmpDescriptor : DescriptorPresetOption.DRUG_LIKE_DESCRIPTORS) {
            tmpSelection.setDescriptorSelected(tmpDescriptor, false);
        }
        Assertions.assertEquals(DescriptorPresetOption.NONE.name(), tmpSelection.descriptorPresetKeyProperty().get());
        Assertions.assertFalse(tmpSelection.getDescriptorPresetTooltipText(DescriptorSelection.CUSTOM_PRESET_KEY).isBlank());
        //setting the key applies the preset
        tmpSelection.descriptorPresetKeyProperty().set(DescriptorPresetOption.ALL_2D.name());
        Assertions.assertEquals(tmpSelection.descriptorSelectionSettingsProperties().size(), tmpSelection.getSelectedDescriptors().length);
        tmpSelection.selectDescriptorPreset(DescriptorPresetOption.NONE.name());
        Assertions.assertEquals(0, tmpSelection.getSelectedDescriptors().length);
        //the removed preset of all descriptors including the ones that need 3D coordinates is replaced by its successor,
        // which is applied again after the reload
        tmpSelection.descriptorPresetKeyProperty().set("ALL");
        Assertions.assertEquals(DescriptorPresetOption.ALL_2D.name(), tmpSelection.descriptorPresetKeyProperty().get());
        Assertions.assertEquals(DescriptorSelection.OFFERED_DESCRIPTORS, Set.of(tmpSelection.getSelectedDescriptors()));
        tmpSelection.setDescriptorSelected(Descriptor.CHI_PATH, false);
        Assertions.assertTrue(tmpSelection.reapplyReplacedPreset());
        Assertions.assertEquals(DescriptorPresetOption.ALL_2D.name(), tmpSelection.descriptorPresetKeyProperty().get());
        Assertions.assertEquals(DescriptorSelection.OFFERED_DESCRIPTORS, Set.of(tmpSelection.getSelectedDescriptors()));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpSelection.selectDescriptorPreset("ALL"));
        //an unknown own preset switches to custom
        tmpSelection.descriptorPresetKeyProperty().set("USER:does not exist");
        Assertions.assertEquals(DescriptorSelection.CUSTOM_PRESET_KEY, tmpSelection.descriptorPresetKeyProperty().get());
        //a built-in preset that no longer exists is replaced by the default preset, which is applied again after the reload
        tmpSelection.descriptorPresetKeyProperty().set("BASIC");
        Assertions.assertEquals(DescriptorSelection.DESCRIPTOR_PRESET_OPTION_DEFAULT.name(), tmpSelection.descriptorPresetKeyProperty().get());
        tmpSelection.setDescriptorSelected(Descriptor.CHI_PATH, true);
        Assertions.assertEquals(DescriptorSelection.CUSTOM_PRESET_KEY, tmpSelection.descriptorPresetKeyProperty().get());
        Assertions.assertTrue(tmpSelection.reapplyReplacedPreset());
        Assertions.assertEquals(DescriptorSelection.DESCRIPTOR_PRESET_OPTION_DEFAULT.name(), tmpSelection.descriptorPresetKeyProperty().get());
        Assertions.assertEquals(DescriptorPresetOption.COMPOSITION_DESCRIPTORS, Set.of(tmpSelection.getSelectedDescriptors()));
        Assertions.assertFalse(tmpSelection.reapplyReplacedPreset());
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpSelection.selectDescriptorPreset("unknown"));
        tmpSelection.restoreDefaultSettings();
        Assertions.assertEquals(DescriptorSelection.DESCRIPTOR_PRESET_OPTION_DEFAULT.name(), tmpSelection.descriptorPresetKeyProperty().get());
        Assertions.assertEquals(DescriptorPresetOption.COMPOSITION_DESCRIPTORS.size(), tmpSelection.getSelectedDescriptors().length);
        Assertions.assertEquals(List.of("NONE", "CORE", "DRUG_LIKE", "COMPOSITION", "SHAPE", "EXTENDED", "FAST", "ALL_2D",
                        DescriptorSelection.CUSTOM_PRESET_KEY), tmpSelection.getDescriptorPresetKeyList());
    }
    //
    /**
     * Tests the fingerprint settings: they are selected via their own settings and appended to the descriptors in the
     * order circular, MACCS, PubChem; type and radius are mapped to the correct circular fingerprint (radius 2 =
     * ECFP4); fingerprints are not selectable in the descriptor list and do not change the preset.
     */
    @Test
    void testFingerprints() {
        DescriptorSelection tmpSelection = this.createSelection();
        tmpSelection.selectDescriptorPreset(DescriptorPresetOption.CORE.name());
        tmpSelection.pubChemFingerprintProperty().set(true);
        tmpSelection.circularFingerprintProperty().set(true);
        tmpSelection.circularFingerprintTypeProperty().set(CircularFingerprintTypeOption.FCFP);
        tmpSelection.maccsFingerprintProperty().set(true);
        Descriptor[] tmpSelected = tmpSelection.getSelectedDescriptors();
        Assertions.assertEquals(List.of(Descriptor.CIRCULAR_FINGERPRINTER_FCFP_4, Descriptor.MACCS_FINGERPRINTER, Descriptor.PUBCHEM_FINGERPRINTER),
                Arrays.asList(tmpSelected).subList(tmpSelected.length - 3, tmpSelected.length));
        Assertions.assertEquals(DescriptorPresetOption.CORE_DESCRIPTORS, Set.of(tmpSelection.getSelectedNonFingerprintDescriptors()));
        Assertions.assertEquals(DescriptorPresetOption.CORE.name(), tmpSelection.descriptorPresetKeyProperty().get());
        for (CircularFingerprintTypeOption tmpType : CircularFingerprintTypeOption.values()) {
            for (CircularFingerprintRadiusOption tmpRadius : CircularFingerprintRadiusOption.values()) {
                Descriptor tmpDescriptor = DescriptorSelection.getCircularFingerprintDescriptor(tmpType, tmpRadius);
                Assertions.assertTrue(tmpDescriptor.isFingerprint());
                Assertions.assertTrue(tmpDescriptor.name().endsWith(tmpType.name() + "_" + 2 * tmpRadius.getRadius()));
            }
        }
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpSelection.setDescriptorSelected(Descriptor.MACCS_FINGERPRINTER, true));
        tmpSelection.restoreDefaultSettings();
        Assertions.assertFalse(Arrays.stream(tmpSelection.getSelectedDescriptors()).anyMatch(Descriptor::isFingerprint));
        Assertions.assertEquals(CircularFingerprintTypeOption.ECFP, tmpSelection.circularFingerprintTypeProperty().get());
    }
    //
    /**
     * Tests saving a modified selection as own preset: it is listed after the built-in presets, survives a reload in a
     * new instance, can be replaced and deleted, invalid names are rejected, a selection equal to it switches to it, and
     * the file is written in the settings directory.
     *
     * @throws Exception if the presets cannot be written
     */
    @Test
    void testUserPresetsRoundTrip() throws Exception {
        DescriptorSelection tmpSelection = this.createSelection();
        tmpSelection.applyDescriptorPreset(DescriptorPresetOption.NONE);
        tmpSelection.setDescriptorSelected(Descriptor.TPSA, true);
        tmpSelection.setDescriptorSelected(Descriptor.X_LOG_P, true);
        String tmpKey = tmpSelection.saveCurrentDescriptorSelectionAsPreset("  My polarity set ");
        Assertions.assertEquals("USER:My polarity set", tmpKey);
        Assertions.assertEquals(tmpKey, tmpSelection.descriptorPresetKeyProperty().get());
        int tmpNumberOfBuiltInPresets = DescriptorPresetOption.values().length;
        Assertions.assertEquals(tmpKey, tmpSelection.getDescriptorPresetKeyList().get(tmpNumberOfBuiltInPresets));
        DescriptorPreset tmpFirstPreset = tmpSelection.getDescriptorPresets().get(tmpNumberOfBuiltInPresets);
        Assertions.assertTrue(tmpFirstPreset.isUserDefined());
        Assertions.assertEquals(Set.of(Descriptor.TPSA, Descriptor.X_LOG_P), tmpFirstPreset.descriptors());
        Assertions.assertTrue(Files.isRegularFile(this.tempDirectory.resolve(DescriptorSelection.USER_DESCRIPTOR_PRESETS_FILE_NAME)));
        for (String tmpInvalidName : new String[] {"All fast", "all", "core (4)", "all_2d", "CUSTOM", "  ", "a=b", "a#b"}) {
            Assertions.assertThrows(IllegalArgumentException.class, () -> tmpSelection.saveCurrentDescriptorSelectionAsPreset(tmpInvalidName),
                    tmpInvalidName);
        }
        //a second preset, then the first one is replaced (same name in other case)
        tmpSelection.setDescriptorSelected(Descriptor.MOLECULAR_WEIGHT, true);
        String tmpSecondKey = tmpSelection.saveCurrentDescriptorSelectionAsPreset("A third set");
        //the selection equals the first own preset again
        tmpSelection.setDescriptorSelected(Descriptor.MOLECULAR_WEIGHT, false);
        Assertions.assertEquals(tmpKey, tmpSelection.descriptorPresetKeyProperty().get());
        tmpSelection.setDescriptorSelected(Descriptor.TPSA, false);
        Assertions.assertEquals(DescriptorSelection.CUSTOM_PRESET_KEY, tmpSelection.descriptorPresetKeyProperty().get());
        String tmpReplacedKey = tmpSelection.saveCurrentDescriptorSelectionAsPreset("my polarity set");
        Assertions.assertEquals(List.of(tmpSecondKey, tmpReplacedKey), tmpSelection.getDescriptorPresets().stream()
                .filter(DescriptorPreset::isUserDefined).map(DescriptorPreset::key).toList());
        //a new instance reloads the presets
        DescriptorSelection tmpReloaded = this.createSelection();
        Assertions.assertFalse(tmpReloaded.getDescriptorPresets().getLast().isUserDefined());
        tmpReloaded.reloadUserDescriptorPresets();
        Assertions.assertEquals(Set.of(Descriptor.X_LOG_P), tmpReloaded.getDescriptorPreset(tmpReplacedKey).descriptors());
        Assertions.assertEquals(Set.of(Descriptor.TPSA, Descriptor.X_LOG_P, Descriptor.MOLECULAR_WEIGHT),
                tmpReloaded.getDescriptorPreset(tmpSecondKey).descriptors());
        Assertions.assertEquals(List.of("NONE", "CORE", "DRUG_LIKE", "COMPOSITION", "SHAPE", "EXTENDED", "FAST", "ALL_2D",
                tmpSecondKey, tmpReplacedKey, DescriptorSelection.CUSTOM_PRESET_KEY), tmpReloaded.getDescriptorPresetKeyList());
        tmpReloaded.selectDescriptorPreset(tmpSecondKey);
        Assertions.assertEquals(3, tmpReloaded.getSelectedDescriptors().length);
        //deleting the selected preset switches to custom and keeps the check boxes
        tmpReloaded.deleteUserDescriptorPreset(tmpSecondKey);
        Assertions.assertEquals(DescriptorSelection.CUSTOM_PRESET_KEY, tmpReloaded.descriptorPresetKeyProperty().get());
        Assertions.assertEquals(3, tmpReloaded.getSelectedDescriptors().length);
        Assertions.assertNull(tmpReloaded.getDescriptorPreset(tmpSecondKey));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpReloaded.deleteUserDescriptorPreset(DescriptorPresetOption.FAST.name()));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpReloaded.deleteUserDescriptorPreset(tmpSecondKey));
        DescriptorSelection tmpAfterDeletion = this.createSelection();
        tmpAfterDeletion.reloadUserDescriptorPresets();
        Assertions.assertEquals(List.of(tmpReplacedKey), tmpAfterDeletion.getDescriptorPresets().stream()
                .filter(DescriptorPreset::isUserDefined).map(DescriptorPreset::key).toList());
    }
    //
    /**
     * Tests that the reload of the user-defined presets skips invalid names, unknown descriptors and fingerprints and
     * keeps empty presets, and that a missing file changes nothing.
     *
     * @throws Exception if the test file cannot be written
     */
    @Test
    void testReloadOfEditedPresetFile() throws Exception {
        DescriptorSelection tmpSelection = this.createSelection();
        tmpSelection.reloadUserDescriptorPresets();
        Assertions.assertFalse(tmpSelection.getDescriptorPresets().getFirst().isUserDefined());
        Files.writeString(this.tempDirectory.resolve(DescriptorSelection.USER_DESCRIPTOR_PRESETS_FILE_NAME),
                "Mixed=TPSA, NOT_A_DESCRIPTOR,MACCS_FINGERPRINTER\nEmpty=\nFast=TPSA\n", StandardCharsets.UTF_8);
        tmpSelection.reloadUserDescriptorPresets();
        Assertions.assertEquals(Set.of(Descriptor.TPSA), tmpSelection.getDescriptorPreset("USER:Mixed").descriptors());
        Assertions.assertEquals(Set.of(), tmpSelection.getDescriptorPreset("USER:Empty").descriptors());
        Assertions.assertNull(tmpSelection.getDescriptorPreset("USER:Fast"));
        Assertions.assertEquals(2, tmpSelection.getDescriptorPresets().stream().filter(DescriptorPreset::isUserDefined).count());
    }
}
