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
        Assertions.assertEquals(DescriptorPresetOption.FAST.name(), tmpSelection.descriptorPresetKeyProperty().get());
        for (Descriptor tmpDescriptor : tmpSelection.getSelectedDescriptors()) {
            Assertions.assertTrue(tmpDescriptor.isFast() && tmpDescriptor.isSafe() && !tmpDescriptor.requires3DCoordinates()
                    && !tmpDescriptor.isFingerprint());
        }
        Assertions.assertEquals(52, tmpSelection.getSelectedDescriptors().length);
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
        //no fingerprint in the descriptor list
        Assertions.assertEquals(Arrays.stream(Descriptor.getAllDescriptors()).filter(aDescriptor -> !aDescriptor.isFingerprint()).count(),
                tmpSelection.descriptorSelectionSettingsProperties().size());
        Assertions.assertEquals("Descriptor X LOG P", DescriptorSelection.getDescriptorSettingName(Descriptor.X_LOG_P));
        Assertions.assertEquals("Chi Path (slow)", DescriptorSelection.getDescriptorDisplayName(Descriptor.CHI_PATH));
        Assertions.assertEquals("TPSA", DescriptorSelection.getDescriptorDisplayName(Descriptor.TPSA));
    }
    //
    /**
     * Tests that a preset sets the check boxes, that a deviating manual change switches the selection to custom and that
     * restoring the defaults selects the default preset again.
     */
    @Test
    void testPresets() {
        DescriptorSelection tmpSelection = this.createSelection();
        tmpSelection.selectDescriptorPreset(DescriptorPresetOption.BASIC.name());
        Assertions.assertEquals(DescriptorPresetOption.BASIC_DESCRIPTORS, Set.of(tmpSelection.getSelectedDescriptors()));
        //selecting a descriptor of the preset again keeps the preset
        tmpSelection.setDescriptorSelected(Descriptor.TPSA, true);
        Assertions.assertEquals(DescriptorPresetOption.BASIC.name(), tmpSelection.descriptorPresetKeyProperty().get());
        //a deviation switches to custom and keeps the check boxes
        tmpSelection.setDescriptorSelected(Descriptor.CHI_PATH, true);
        Assertions.assertTrue(tmpSelection.isDescriptorSelected(Descriptor.CHI_PATH));
        Assertions.assertEquals(DescriptorSelection.CUSTOM_PRESET_KEY, tmpSelection.descriptorPresetKeyProperty().get());
        Assertions.assertEquals(DescriptorPresetOption.BASIC_DESCRIPTORS.size() + 1, tmpSelection.getSelectedDescriptors().length);
        Assertions.assertEquals("Basic (custom)", tmpSelection.getProposedUserPresetName());
        Assertions.assertEquals("Custom (not saved)", tmpSelection.getDescriptorPresetDisplayName(DescriptorSelection.CUSTOM_PRESET_KEY));
        Assertions.assertEquals("Basic", tmpSelection.getDescriptorPresetDisplayName(DescriptorPresetOption.BASIC.name()));
        Assertions.assertFalse(tmpSelection.getDescriptorPresetTooltipText(DescriptorSelection.CUSTOM_PRESET_KEY).isBlank());
        //setting the key applies the preset
        tmpSelection.descriptorPresetKeyProperty().set(DescriptorPresetOption.ALL_2D.name());
        Assertions.assertEquals(62, tmpSelection.getSelectedDescriptors().length);
        for (Descriptor tmpDescriptor : tmpSelection.getSelectedDescriptors()) {
            Assertions.assertFalse(tmpDescriptor.requires3DCoordinates());
        }
        tmpSelection.selectDescriptorPreset(DescriptorPresetOption.NONE.name());
        Assertions.assertEquals(0, tmpSelection.getSelectedDescriptors().length);
        tmpSelection.selectDescriptorPreset(DescriptorPresetOption.ALL.name());
        Assertions.assertEquals(tmpSelection.descriptorSelectionSettingsProperties().size(), tmpSelection.getSelectedDescriptors().length);
        //an unknown key switches to custom
        tmpSelection.descriptorPresetKeyProperty().set("USER:does not exist");
        Assertions.assertEquals(DescriptorSelection.CUSTOM_PRESET_KEY, tmpSelection.descriptorPresetKeyProperty().get());
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpSelection.selectDescriptorPreset("unknown"));
        tmpSelection.restoreDefaultSettings();
        Assertions.assertEquals(DescriptorSelection.DESCRIPTOR_PRESET_OPTION_DEFAULT.name(), tmpSelection.descriptorPresetKeyProperty().get());
        Assertions.assertEquals(52, tmpSelection.getSelectedDescriptors().length);
        Assertions.assertEquals(List.of("NONE", "BASIC", "FAST", "ALL_2D", "ALL", DescriptorSelection.CUSTOM_PRESET_KEY),
                tmpSelection.getDescriptorPresetKeyList());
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
        tmpSelection.selectDescriptorPreset(DescriptorPresetOption.BASIC.name());
        tmpSelection.pubChemFingerprintProperty().set(true);
        tmpSelection.circularFingerprintProperty().set(true);
        tmpSelection.circularFingerprintTypeProperty().set(CircularFingerprintTypeOption.FCFP);
        tmpSelection.maccsFingerprintProperty().set(true);
        Descriptor[] tmpSelected = tmpSelection.getSelectedDescriptors();
        Assertions.assertEquals(List.of(Descriptor.CIRCULAR_FINGERPRINTER_FCFP_4, Descriptor.MACCS_FINGERPRINTER, Descriptor.PUBCHEM_FINGERPRINTER),
                Arrays.asList(tmpSelected).subList(tmpSelected.length - 3, tmpSelected.length));
        Assertions.assertEquals(DescriptorPresetOption.BASIC_DESCRIPTORS, Set.of(tmpSelection.getSelectedNonFingerprintDescriptors()));
        Assertions.assertEquals(DescriptorPresetOption.BASIC.name(), tmpSelection.descriptorPresetKeyProperty().get());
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
     * Tests saving a modified selection as own preset: it is listed first, survives a reload in a new instance, can be
     * replaced and deleted, invalid names are rejected, and the file is written in the settings directory.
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
        Assertions.assertEquals(tmpKey, tmpSelection.getDescriptorPresetKeyList().getFirst());
        DescriptorPreset tmpFirstPreset = tmpSelection.getDescriptorPresets().getFirst();
        Assertions.assertTrue(tmpFirstPreset.isUserDefined());
        Assertions.assertEquals(Set.of(Descriptor.TPSA, Descriptor.X_LOG_P), tmpFirstPreset.descriptors());
        Assertions.assertTrue(Files.isRegularFile(this.tempDirectory.resolve(DescriptorSelection.USER_DESCRIPTOR_PRESETS_FILE_NAME)));
        for (String tmpInvalidName : new String[] {"Fast", "all 2d", "CUSTOM", "  ", "a=b", "a#b"}) {
            Assertions.assertThrows(IllegalArgumentException.class, () -> tmpSelection.saveCurrentDescriptorSelectionAsPreset(tmpInvalidName),
                    tmpInvalidName);
        }
        //a second preset, then the first one is replaced (same name in other case)
        tmpSelection.setDescriptorSelected(Descriptor.MOLECULAR_WEIGHT, true);
        String tmpSecondKey = tmpSelection.saveCurrentDescriptorSelectionAsPreset("A third set");
        tmpSelection.setDescriptorSelected(Descriptor.MOLECULAR_WEIGHT, false);
        Assertions.assertEquals(DescriptorSelection.CUSTOM_PRESET_KEY, tmpSelection.descriptorPresetKeyProperty().get());
        tmpSelection.setDescriptorSelected(Descriptor.TPSA, false);
        String tmpReplacedKey = tmpSelection.saveCurrentDescriptorSelectionAsPreset("my polarity set");
        Assertions.assertEquals(List.of(tmpSecondKey, tmpReplacedKey), tmpSelection.getDescriptorPresets().stream()
                .filter(DescriptorPreset::isUserDefined).map(DescriptorPreset::key).toList());
        //a new instance reloads the presets
        DescriptorSelection tmpReloaded = this.createSelection();
        Assertions.assertFalse(tmpReloaded.getDescriptorPresets().getFirst().isUserDefined());
        tmpReloaded.reloadUserDescriptorPresets();
        Assertions.assertEquals(Set.of(Descriptor.X_LOG_P), tmpReloaded.getDescriptorPreset(tmpReplacedKey).descriptors());
        Assertions.assertEquals(Set.of(Descriptor.TPSA, Descriptor.X_LOG_P, Descriptor.MOLECULAR_WEIGHT),
                tmpReloaded.getDescriptorPreset(tmpSecondKey).descriptors());
        Assertions.assertEquals(List.of(tmpSecondKey, tmpReplacedKey, "NONE", "BASIC", "FAST", "ALL_2D", "ALL", DescriptorSelection.CUSTOM_PRESET_KEY),
                tmpReloaded.getDescriptorPresetKeyList());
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
