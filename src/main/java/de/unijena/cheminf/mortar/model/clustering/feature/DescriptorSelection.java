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

import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.descriptor.Descriptor;
import de.unijena.cheminf.mortar.model.descriptor.DescriptorCalculator;
import de.unijena.cheminf.mortar.model.io.CsvTableWriter;
import de.unijena.cheminf.mortar.model.util.IDisplayEnum;
import de.unijena.cheminf.mortar.model.util.SimpleIDisplayEnumConstantProperty;
import de.unijena.cheminf.mortar.preference.SingleTermPreference;

import javafx.beans.property.Property;
import javafx.beans.property.SimpleBooleanProperty;
import javafx.beans.property.SimpleIntegerProperty;
import javafx.beans.property.SimpleStringProperty;
import javafx.collections.FXCollections;
import javafx.collections.ObservableList;

import java.io.File;
import java.io.IOException;
import java.io.Reader;
import java.io.Writer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.EnumMap;
import java.util.EnumSet;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Properties;
import java.util.Set;
import java.util.TreeMap;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Selection of the molecular descriptors and CDK fingerprints that form the features of the descriptor source (see
 * {@link DescriptorSource}): the descriptor preset, the check boxes of the single descriptors, the fingerprints
 * (circular fingerprint with type, radius and size, MACCS, PubChem) and the store of the user-defined presets.
 * <p>
 * Choosing a preset sets the check boxes; changing a check box afterwards so that it deviates from the preset switches
 * the preset to {@link #CUSTOM_PRESET_KEY}, except while a preset is applied, and a change of a check box that makes
 * the selection equal to a preset switches to this preset (the preset applied last first, then the presets in the
 * order of {@link #getDescriptorPresetKeyList()}), so that custom means a selection that differs from every preset.
 * The display name of the preset applied last is kept to propose a name when the modified selection is saved as a
 * user-defined preset. A persisted key of a built-in preset that no longer exists is replaced by its successor (e.g.
 * "ALL" by {@link DescriptorPresetOption#ALL_2D}) or, if it has none (e.g. "BASIC" of an earlier version), by the
 * default preset, without a message, see {@link #reapplyReplacedPreset()}.
 * <p>
 * Only the descriptors of {@link #OFFERED_DESCRIPTORS} can be selected: MORTAR keeps the molecules with 2D coordinates,
 * so the descriptors that need 3D coordinates are not offered; persisted check box values of them are ignored, and
 * they are removed from user-defined presets when these are reloaded.
 * <p>
 * The settings are JavaFX properties with display names and tooltips, see {@link #settingsProperties()}; they are
 * persisted by the owner in this order (the preset first, so that a reload applies the preset before the check boxes
 * are set). The user-defined presets are persisted in their own properties file
 * ({@link #USER_DESCRIPTOR_PRESETS_FILE_NAME}) in the given settings directory every time a preset is saved or
 * deleted; they have to be reloaded before the settings, so that a persisted selection of a user-defined preset can be
 * resolved, see {@link #reloadUserDescriptorPresets()}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class DescriptorSelection {
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Default descriptor preset.
     */
    public static final DescriptorPresetOption DESCRIPTOR_PRESET_OPTION_DEFAULT = DescriptorPresetOption.COMPOSITION;
    /**
     * Descriptors offered for selection, in enum order: all descriptors of the engine except the fingerprints (chosen
     * via their own settings) and the descriptors that need 3D coordinates (MORTAR keeps the molecules with 2D
     * coordinates). The descriptor list, the presets, the persistence and the calculation of a selection use only these.
     */
    public static final Set<Descriptor> OFFERED_DESCRIPTORS = Collections.unmodifiableSet(EnumSet.copyOf(
            Arrays.stream(Descriptor.getAllDescriptors())
                    .filter(aDescriptor -> !aDescriptor.isFingerprint() && !aDescriptor.requires3DCoordinates()).toList()));
    /**
     * Key of the selected preset if the descriptor selection does not correspond to a preset.
     */
    public static final String CUSTOM_PRESET_KEY = "CUSTOM";
    /**
     * File name of the user-defined descriptor presets in the settings directory.
     */
    public static final String USER_DESCRIPTOR_PRESETS_FILE_NAME = "DescriptorPresets.properties";
    /**
     * Default of the setting whether a circular fingerprint is calculated.
     */
    public static final boolean CIRCULAR_FINGERPRINT_DEFAULT = false;
    /**
     * Default circular fingerprint type.
     */
    public static final CircularFingerprintTypeOption CIRCULAR_FINGERPRINT_TYPE_OPTION_DEFAULT = CircularFingerprintTypeOption.ECFP;
    /**
     * Default circular fingerprint radius (ECFP4/FCFP4).
     */
    public static final CircularFingerprintRadiusOption CIRCULAR_FINGERPRINT_RADIUS_OPTION_DEFAULT = CircularFingerprintRadiusOption.RADIUS_2;
    /**
     * Default circular fingerprint size in bits.
     */
    public static final int CIRCULAR_FINGERPRINT_SIZE_DEFAULT = 1024;
    /**
     * Largest size of circular fingerprints; a larger value, e.g. from an edited settings file, would make every row of
     * the feature matrix as large.
     */
    public static final int CIRCULAR_FINGERPRINT_SIZE_MAXIMUM = 16384;
    /**
     * Default of the setting whether the MACCS fingerprint is calculated.
     */
    public static final boolean MACCS_FINGERPRINT_DEFAULT = false;
    /**
     * Default of the setting whether the PubChem fingerprint is calculated.
     */
    public static final boolean PUBCHEM_FINGERPRINT_DEFAULT = false;
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Maximum number of component names listed in the tooltip of a descriptor.
     */
    private static final int MAXIMUM_NUMBER_OF_COMPONENT_NAMES_IN_TOOLTIP = 10;
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(DescriptorSelection.class.getName());
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Directory in which the user-defined presets are persisted, ending with a file separator.
     */
    private final String settingsDirectoryPath;
    /**
     * Keys of all descriptor presets for the selection in the GUI (built-in presets first, then own, then custom);
     * shared by all preset combo boxes so that they are updated when presets are saved or deleted.
     */
    private final ObservableList<String> descriptorPresetKeyList;
    /**
     * All settings in persistence order: preset, fingerprints, advanced fingerprint settings, descriptor check boxes.
     */
    private final List<Property<?>> settings;
    /**
     * Settings of the fingerprint section.
     */
    private final List<Property<?>> fingerprintSettings;
    /**
     * Advanced settings of the fingerprint section (radius and size of the circular fingerprint).
     */
    private final List<Property<?>> advancedFingerprintSettings;
    /**
     * Check box settings of the descriptor list in display order.
     */
    private final List<Property<?>> descriptorSelectionSettings;
    /**
     * Map of descriptor to its check box setting, in enum order.
     */
    private final Map<Descriptor, SimpleBooleanProperty> descriptorToSettingMap;
    /**
     * Map of setting name to display name.
     */
    private final Map<String, String> settingNameToDisplayNameMap;
    /**
     * Map of setting name to tooltip text.
     */
    private final Map<String, String> settingNameToTooltipTextMap;
    /**
     * User-defined descriptor presets, sorted by name (case-insensitive).
     */
    private final Map<String, Set<Descriptor>> userDescriptorPresetMap;
    /**
     * Setting of the key of the selected preset.
     */
    private final SimpleStringProperty descriptorPresetSetting;
    /**
     * Setting whether a circular fingerprint is calculated.
     */
    private final SimpleBooleanProperty circularFingerprintSetting;
    /**
     * Circular fingerprint type setting.
     */
    private final SimpleIDisplayEnumConstantProperty circularFingerprintTypeSetting;
    /**
     * Circular fingerprint radius setting.
     */
    private final SimpleIDisplayEnumConstantProperty circularFingerprintRadiusSetting;
    /**
     * Circular fingerprint size setting.
     */
    private final SimpleIntegerProperty circularFingerprintSizeSetting;
    /**
     * Setting whether the MACCS fingerprint is calculated.
     */
    private final SimpleBooleanProperty maccsFingerprintSetting;
    /**
     * Setting whether the PubChem fingerprint is calculated.
     */
    private final SimpleBooleanProperty pubChemFingerprintSetting;
    //</editor-fold>
    //
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * True while a preset is applied to the descriptor check boxes, so that the changes do not switch the preset to
     * custom.
     */
    private boolean isPresetBeingApplied;
    /**
     * Display name of the preset that was applied last, used to propose a name when the modified selection is saved.
     */
    private String lastAppliedPresetDisplayName;
    /**
     * Key of the preset that was applied last, preferred when a changed selection equals several presets.
     */
    private String lastAppliedPresetKey;
    /**
     * Key of the preset that replaced a key of a built-in preset that no longer exists (its successor or the default
     * preset), until {@link #reapplyReplacedPreset()} applies it again; null if no key was replaced.
     */
    private String replacingPresetKey;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, creates the settings with their default values; the user-defined presets are not read, see
     * {@link #reloadUserDescriptorPresets()}.
     *
     * @param aSettingsDirectoryPath directory in which the user-defined presets are persisted
     * @throws NullPointerException if the path is null
     */
    public DescriptorSelection(String aSettingsDirectoryPath) throws NullPointerException {
        Objects.requireNonNull(aSettingsDirectoryPath, "Given settings directory path is null.");
        this.settingsDirectoryPath = aSettingsDirectoryPath.endsWith(File.separator)
                ? aSettingsDirectoryPath
                : aSettingsDirectoryPath + File.separator;
        int tmpNumberOfDescriptors = DescriptorSelection.OFFERED_DESCRIPTORS.size();
        this.settings = new ArrayList<>(tmpNumberOfDescriptors + 8);
        this.fingerprintSettings = new ArrayList<>(4);
        this.advancedFingerprintSettings = new ArrayList<>(2);
        this.descriptorSelectionSettings = new ArrayList<>(tmpNumberOfDescriptors);
        this.settingNameToDisplayNameMap = new HashMap<>(2 * tmpNumberOfDescriptors);
        this.settingNameToTooltipTextMap = new HashMap<>(2 * tmpNumberOfDescriptors);
        this.userDescriptorPresetMap = new TreeMap<>(String.CASE_INSENSITIVE_ORDER);
        this.isPresetBeingApplied = false;
        //the preset is a string setting (key of a built-in or user-defined preset) and has its own control in the view
        this.descriptorPresetSetting = new SimpleStringProperty(this, "Descriptor preset setting",
                DescriptorSelection.DESCRIPTOR_PRESET_OPTION_DEFAULT.name());
        this.registerSetting(this.settings, this.descriptorPresetSetting, "descriptorPresetSetting");
        this.lastAppliedPresetDisplayName = DescriptorSelection.DESCRIPTOR_PRESET_OPTION_DEFAULT.getDisplayName();
        this.lastAppliedPresetKey = DescriptorSelection.DESCRIPTOR_PRESET_OPTION_DEFAULT.name();
        this.replacingPresetKey = null;
        this.descriptorPresetKeyList = FXCollections.observableArrayList();
        this.updateDescriptorPresetKeyList();
        this.circularFingerprintSetting = new SimpleBooleanProperty(this, "Circular fingerprint setting",
                DescriptorSelection.CIRCULAR_FINGERPRINT_DEFAULT);
        this.registerSetting(this.fingerprintSettings, this.circularFingerprintSetting, "circularFingerprintSetting");
        this.circularFingerprintTypeSetting = DescriptorSelection.createEnumSetting(this, "Circular fingerprint type setting",
                DescriptorSelection.CIRCULAR_FINGERPRINT_TYPE_OPTION_DEFAULT, CircularFingerprintTypeOption.class);
        this.registerSetting(this.fingerprintSettings, this.circularFingerprintTypeSetting, "circularFingerprintTypeSetting");
        this.maccsFingerprintSetting = new SimpleBooleanProperty(this, "MACCS fingerprint setting",
                DescriptorSelection.MACCS_FINGERPRINT_DEFAULT);
        this.registerSetting(this.fingerprintSettings, this.maccsFingerprintSetting, "maccsFingerprintSetting");
        this.pubChemFingerprintSetting = new SimpleBooleanProperty(this, "PubChem fingerprint setting",
                DescriptorSelection.PUBCHEM_FINGERPRINT_DEFAULT);
        this.registerSetting(this.fingerprintSettings, this.pubChemFingerprintSetting, "pubChemFingerprintSetting");
        this.circularFingerprintRadiusSetting = DescriptorSelection.createEnumSetting(this, "Circular fingerprint radius setting",
                DescriptorSelection.CIRCULAR_FINGERPRINT_RADIUS_OPTION_DEFAULT, CircularFingerprintRadiusOption.class);
        this.registerSetting(this.advancedFingerprintSettings, this.circularFingerprintRadiusSetting, "circularFingerprintRadiusSetting");
        this.circularFingerprintSizeSetting = new SimpleIntegerProperty(this, "Circular fingerprint size setting",
                DescriptorSelection.CIRCULAR_FINGERPRINT_SIZE_DEFAULT) {
            @Override
            public void set(int newValue) throws IllegalArgumentException {
                if (newValue < 1 || newValue > DescriptorSelection.CIRCULAR_FINGERPRINT_SIZE_MAXIMUM) {
                    IllegalArgumentException tmpException = new IllegalArgumentException(String.format(
                            "%s must be between 1 and %d but is %d.", this.getName(), DescriptorSelection.CIRCULAR_FINGERPRINT_SIZE_MAXIMUM, newValue));
                    DescriptorSelection.handleIllegalSettingValue(tmpException);
                    //thrown to properly reset a binding
                    throw tmpException;
                }
                super.set(newValue);
            }
        };
        this.registerSetting(this.advancedFingerprintSettings, this.circularFingerprintSizeSetting, "circularFingerprintSizeSetting");
        //the list only contains the offered descriptors, the fingerprints are chosen via the settings above; the calculator
        // gives the CDK names of their components for the tooltips
        DescriptorCalculator tmpCalculator = DescriptorSource.getDescriptorCalculator(this.circularFingerprintSizeSetting.get());
        this.descriptorToSettingMap = new EnumMap<>(Descriptor.class);
        for (Descriptor tmpDescriptor : DescriptorSelection.OFFERED_DESCRIPTORS) {
            SimpleBooleanProperty tmpSetting = new SimpleBooleanProperty(this,
                    DescriptorSelection.getDescriptorSettingName(tmpDescriptor),
                    DescriptorSelection.DESCRIPTOR_PRESET_OPTION_DEFAULT.includes(tmpDescriptor));
            this.descriptorSelectionSettings.add(tmpSetting);
            this.descriptorToSettingMap.put(tmpDescriptor, tmpSetting);
            String[] tmpComponentNames = tmpCalculator.getColumnNames(new Descriptor[] {tmpDescriptor});
            String tmpComponentNamesText = String.join(", ", Arrays.asList(tmpComponentNames).subList(0,
                    Math.min(tmpComponentNames.length, DescriptorSelection.MAXIMUM_NUMBER_OF_COMPONENT_NAMES_IN_TOOLTIP)))
                    + (tmpComponentNames.length > DescriptorSelection.MAXIMUM_NUMBER_OF_COMPONENT_NAMES_IN_TOOLTIP ? ", ..." : "");
            this.settingNameToDisplayNameMap.put(tmpSetting.getName(), DescriptorSelection.getDescriptorDisplayName(tmpDescriptor));
            this.settingNameToTooltipTextMap.put(tmpSetting.getName(), String.format(
                    Message.get("DescriptorSelection.descriptorSetting.tooltip"),
                    tmpComponentNames.length, tmpComponentNamesText,
                    //the Wiener polarity number is used as count, see DescriptorSource
                    tmpDescriptor == Descriptor.WIENER_NUMBER ? tmpDescriptor.getComponentType() + " (WPOL: COUNT)"
                            : tmpDescriptor.getComponentType().name(), tmpDescriptor.isFast(),
                    tmpDescriptor.isSafe()));
            //a manual change of a descriptor that deviates from the selected preset switches the selection to custom, a
            // change that makes the selection equal to a preset switches to this preset
            tmpSetting.addListener((anObservable, anOldValue, aNewValue) -> {
                if (this.isPresetBeingApplied) {
                    return;
                }
                DescriptorPreset tmpPreset = this.getDescriptorPreset(this.descriptorPresetSetting.get());
                if (tmpPreset != null && aNewValue != tmpPreset.includes(tmpDescriptor)) {
                    this.descriptorPresetSetting.set(DescriptorSelection.CUSTOM_PRESET_KEY);
                }
                if (DescriptorSelection.CUSTOM_PRESET_KEY.equals(this.descriptorPresetSetting.get())) {
                    String tmpMatchingKey = this.findPresetKeyOfSelection();
                    if (tmpMatchingKey != null) {
                        //applying the preset does not change a check box, it equals the selection
                        this.descriptorPresetSetting.set(tmpMatchingKey);
                    }
                }
            });
        }
        //all settings in persistence order: the preset first, so that a reload applies it first
        this.settings.addAll(this.fingerprintSettings);
        this.settings.addAll(this.advancedFingerprintSettings);
        this.settings.addAll(this.descriptorSelectionSettings);
        //choosing a preset sets the descriptor check boxes accordingly
        this.descriptorPresetSetting.addListener((anObservable, anOldValue, aNewValue) -> {
            DescriptorPreset tmpPreset = this.getDescriptorPreset(aNewValue);
            if (tmpPreset != null) {
                this.applyDescriptorPreset(tmpPreset);
            } else if (aNewValue != null && aNewValue.startsWith(DescriptorPreset.USER_PRESET_KEY_PREFIX)) {
                //unknown own preset, e.g. a deleted user preset in the persisted settings; the check boxes are kept
                this.descriptorPresetSetting.set(DescriptorSelection.CUSTOM_PRESET_KEY);
            } else if (aNewValue != null && !DescriptorSelection.CUSTOM_PRESET_KEY.equals(aNewValue)) {
                //built-in preset that no longer exists in the persisted settings, e.g. "ALL" (replaced by its successor) or
                // "BASIC" of an earlier version (replaced by the default preset)
                DescriptorPresetOption tmpSuccessor = DescriptorPresetOption.getSuccessorOfRemovedPreset(aNewValue);
                DescriptorPresetOption tmpReplacement = tmpSuccessor == null ? DescriptorSelection.DESCRIPTOR_PRESET_OPTION_DEFAULT : tmpSuccessor;
                DescriptorSelection.LOGGER.log(Level.INFO, "Descriptor preset {0} no longer exists, replaced by the preset {1}.",
                        new Object[] {aNewValue, tmpReplacement.name()});
                this.replacingPresetKey = tmpReplacement.name();
                this.descriptorPresetSetting.set(tmpReplacement.name());
            }
        });
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns all settings in persistence order: the preset, the fingerprint settings, the advanced fingerprint
     * settings and the descriptor check boxes.
     *
     * @return unmodifiable list of settings
     */
    public List<Property<?>> settingsProperties() {
        return Collections.unmodifiableList(this.settings);
    }
    //
    /**
     * Returns the check box settings of the descriptor list in display (enum) order.
     *
     * @return unmodifiable list of settings
     */
    public List<Property<?>> descriptorSelectionSettingsProperties() {
        return Collections.unmodifiableList(this.descriptorSelectionSettings);
    }
    //
    /**
     * Returns the map of setting names to display names of all settings.
     *
     * @return unmodifiable map
     */
    public Map<String, String> getSettingNameToDisplayNameMap() {
        return Collections.unmodifiableMap(this.settingNameToDisplayNameMap);
    }
    //
    /**
     * Returns the map of setting names to tooltip texts of all settings.
     *
     * @return unmodifiable map
     */
    public Map<String, String> getSettingNameToTooltipTextMap() {
        return Collections.unmodifiableMap(this.settingNameToTooltipTextMap);
    }
    //
    /**
     * Returns the selected descriptors and fingerprints in column order: the checked descriptors in enum order,
     * followed by the switched-on fingerprints (circular, MACCS, PubChem).
     *
     * @return descriptors and fingerprints, may be empty
     */
    public Descriptor[] getSelectedDescriptors() {
        List<Descriptor> tmpSelected = new ArrayList<>(Arrays.asList(this.getSelectedNonFingerprintDescriptors()));
        if (this.circularFingerprintSetting.get()) {
            tmpSelected.add(DescriptorSelection.getCircularFingerprintDescriptor(
                    (CircularFingerprintTypeOption) this.circularFingerprintTypeSetting.get(),
                    (CircularFingerprintRadiusOption) this.circularFingerprintRadiusSetting.get()));
        }
        if (this.maccsFingerprintSetting.get()) {
            tmpSelected.add(Descriptor.MACCS_FINGERPRINTER);
        }
        if (this.pubChemFingerprintSetting.get()) {
            tmpSelected.add(Descriptor.PUBCHEM_FINGERPRINTER);
        }
        return tmpSelected.toArray(new Descriptor[0]);
    }
    //
    /**
     * Returns the checked descriptors without the fingerprints.
     *
     * @return checked descriptors in enum order, may be empty
     */
    public Descriptor[] getSelectedNonFingerprintDescriptors() {
        List<Descriptor> tmpSelected = new ArrayList<>();
        for (Map.Entry<Descriptor, SimpleBooleanProperty> tmpEntry : this.descriptorToSettingMap.entrySet()) {
            if (tmpEntry.getValue().get()) {
                tmpSelected.add(tmpEntry.getKey());
            }
        }
        return tmpSelected.toArray(new Descriptor[0]);
    }
    //
    /**
     * Returns whether the given descriptor is checked.
     *
     * @param aDescriptor offered descriptor, see {@link #OFFERED_DESCRIPTORS}
     * @return true if checked
     * @throws NullPointerException if the descriptor is null
     * @throws IllegalArgumentException if the descriptor is not offered, e.g. a fingerprint
     */
    boolean isDescriptorSelected(Descriptor aDescriptor) throws NullPointerException, IllegalArgumentException {
        return this.descriptorSelectionProperty(aDescriptor).get();
    }
    //
    /**
     * Checks or unchecks the given descriptor; a deviation from the current preset switches it to custom.
     *
     * @param aDescriptor offered descriptor, see {@link #OFFERED_DESCRIPTORS}
     * @param anIsSelected true to check
     * @throws NullPointerException if the descriptor is null
     * @throws IllegalArgumentException if the descriptor is not offered, e.g. a fingerprint
     */
    public void setDescriptorSelected(Descriptor aDescriptor, boolean anIsSelected) throws NullPointerException, IllegalArgumentException {
        this.descriptorSelectionProperty(aDescriptor).set(anIsSelected);
    }
    //
    /**
     * Returns the check box setting of the given descriptor, e.g. to bind a check box of the descriptor list.
     *
     * @param aDescriptor offered descriptor, see {@link #OFFERED_DESCRIPTORS}
     * @return check box setting
     * @throws NullPointerException if the descriptor is null
     * @throws IllegalArgumentException if the descriptor is not offered, e.g. a fingerprint
     */
    public SimpleBooleanProperty descriptorSelectionProperty(Descriptor aDescriptor) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aDescriptor, "Given descriptor is null.");
        if (!DescriptorSelection.OFFERED_DESCRIPTORS.contains(aDescriptor)) {
            throw new IllegalArgumentException("Descriptor " + aDescriptor.name() + " is not offered in the descriptor list; fingerprints "
                    + "are selected via the fingerprint settings, descriptors that need 3D coordinates are not offered.");
        }
        return this.descriptorToSettingMap.get(aDescriptor);
    }
    //
    /**
     * Restores the default preset and fingerprint settings, which also resets the descriptor check boxes. The
     * user-defined presets are kept.
     */
    public void restoreDefaultSettings() {
        this.selectDescriptorPreset(DescriptorSelection.DESCRIPTOR_PRESET_OPTION_DEFAULT.name());
        this.circularFingerprintSetting.set(DescriptorSelection.CIRCULAR_FINGERPRINT_DEFAULT);
        this.circularFingerprintTypeSetting.set(DescriptorSelection.CIRCULAR_FINGERPRINT_TYPE_OPTION_DEFAULT);
        this.circularFingerprintRadiusSetting.set(DescriptorSelection.CIRCULAR_FINGERPRINT_RADIUS_OPTION_DEFAULT);
        this.circularFingerprintSizeSetting.set(DescriptorSelection.CIRCULAR_FINGERPRINT_SIZE_DEFAULT);
        this.maccsFingerprintSetting.set(DescriptorSelection.MACCS_FINGERPRINT_DEFAULT);
        this.pubChemFingerprintSetting.set(DescriptorSelection.PUBCHEM_FINGERPRINT_DEFAULT);
    }
    //
    /**
     * Returns all presets for the selection in the GUI: the built-in presets first (in enum order), then the
     * user-defined presets (sorted by name).
     *
     * @return list of presets
     */
    public List<DescriptorPreset> getDescriptorPresets() {
        List<DescriptorPreset> tmpPresets = new ArrayList<>(this.userDescriptorPresetMap.size() + DescriptorPresetOption.values().length);
        for (DescriptorPresetOption tmpOption : DescriptorPresetOption.values()) {
            tmpPresets.add(tmpOption.toDescriptorPreset());
        }
        for (Map.Entry<String, Set<Descriptor>> tmpEntry : this.userDescriptorPresetMap.entrySet()) {
            tmpPresets.add(DescriptorSelection.createUserPreset(tmpEntry.getKey(), tmpEntry.getValue()));
        }
        return tmpPresets;
    }
    //
    /**
     * Returns the preset with the given key.
     *
     * @param aKey preset key
     * @return preset or null if there is no preset with this key (e.g. for {@link #CUSTOM_PRESET_KEY})
     */
    public DescriptorPreset getDescriptorPreset(String aKey) {
        if (aKey == null) {
            return null;
        }
        if (aKey.startsWith(DescriptorPreset.USER_PRESET_KEY_PREFIX)) {
            String tmpName = aKey.substring(DescriptorPreset.USER_PRESET_KEY_PREFIX.length());
            Set<Descriptor> tmpDescriptors = this.userDescriptorPresetMap.get(tmpName);
            return tmpDescriptors == null ? null : DescriptorSelection.createUserPreset(tmpName, tmpDescriptors);
        }
        for (DescriptorPresetOption tmpOption : DescriptorPresetOption.values()) {
            if (tmpOption.name().equals(aKey)) {
                return tmpOption.toDescriptorPreset();
            }
        }
        return null;
    }
    //
    /**
     * Returns the display name of the preset with the given key for a preset combo box: the display name of the preset
     * or, for {@link #CUSTOM_PRESET_KEY} and unknown keys, the display name of a custom selection.
     *
     * @param aKey preset key
     * @return display name
     */
    public String getDescriptorPresetDisplayName(String aKey) {
        DescriptorPreset tmpPreset = this.getDescriptorPreset(aKey);
        return tmpPreset == null ? Message.get("DescriptorSelection.customPreset.displayName") : tmpPreset.displayName();
    }
    //
    /**
     * Returns the tooltip of the preset with the given key, see {@link #getDescriptorPresetDisplayName(String)}.
     *
     * @param aKey preset key
     * @return tooltip text
     */
    public String getDescriptorPresetTooltipText(String aKey) {
        DescriptorPreset tmpPreset = this.getDescriptorPreset(aKey);
        return tmpPreset == null ? Message.get("DescriptorSelection.customPreset.tooltip") : tmpPreset.tooltip();
    }
    //
    /**
     * Returns the setting holding the key of the selected preset ({@link #CUSTOM_PRESET_KEY} if the check boxes were
     * changed after the preset was applied).
     *
     * @return preset key setting
     */
    public SimpleStringProperty descriptorPresetKeyProperty() {
        return this.descriptorPresetSetting;
    }
    //
    /**
     * Selects the preset with the given key and sets the descriptor check boxes accordingly, also if the preset was
     * already selected but the check boxes were changed in the meantime.
     *
     * @param aKey preset key
     * @throws IllegalArgumentException if there is no preset with this key
     */
    public void selectDescriptorPreset(String aKey) throws IllegalArgumentException {
        DescriptorPreset tmpPreset = this.getDescriptorPreset(aKey);
        if (tmpPreset == null) {
            throw new IllegalArgumentException("Unknown descriptor preset: " + aKey);
        }
        this.descriptorPresetSetting.set(aKey);
        this.applyDescriptorPreset(tmpPreset);
    }
    //
    /**
     * Sets the descriptor check boxes according to the given preset without switching the selection to custom; the
     * preset key setting is not changed.
     *
     * @param aPreset preset to apply
     * @throws NullPointerException if the preset is null
     */
    public void applyDescriptorPreset(DescriptorPreset aPreset) throws NullPointerException {
        Objects.requireNonNull(aPreset, "Given preset is null.");
        this.isPresetBeingApplied = true;
        try {
            for (Map.Entry<Descriptor, SimpleBooleanProperty> tmpEntry : this.descriptorToSettingMap.entrySet()) {
                tmpEntry.getValue().set(aPreset.includes(tmpEntry.getKey()));
            }
            this.lastAppliedPresetDisplayName = aPreset.displayName();
            this.lastAppliedPresetKey = aPreset.key();
        } finally {
            this.isPresetBeingApplied = false;
        }
    }
    //
    /**
     * Sets the descriptor check boxes according to the given built-in preset, see
     * {@link #applyDescriptorPreset(DescriptorPreset)}.
     *
     * @param aPresetOption built-in preset to apply
     * @throws NullPointerException if the preset is null
     */
    public void applyDescriptorPreset(DescriptorPresetOption aPresetOption) throws NullPointerException {
        this.applyDescriptorPreset(Objects.requireNonNull(aPresetOption, "Given preset option is null.").toDescriptorPreset());
    }
    //
    /**
     * Returns the observable list of all preset keys (built-in presets first, then own presets, then the custom key).
     * It is updated when presets are saved, deleted or reloaded.
     *
     * @return unmodifiable observable list of preset keys
     */
    public ObservableList<String> getDescriptorPresetKeyList() {
        return FXCollections.unmodifiableObservableList(this.descriptorPresetKeyList);
    }
    //
    /**
     * Applies the replacing preset again if a persisted key of a built-in preset that no longer exists was replaced by
     * its successor or the default preset (see the class description), because the persisted check boxes of the removed
     * preset were set after the replacement and may have switched the selection to custom; to be called after the
     * settings were reloaded. Nothing happens otherwise.
     *
     * @return true if the replacing preset was applied again
     */
    public boolean reapplyReplacedPreset() {
        if (this.replacingPresetKey == null) {
            return false;
        }
        String tmpKey = this.replacingPresetKey;
        this.replacingPresetKey = null;
        this.selectDescriptorPreset(tmpKey);
        return true;
    }
    //
    /**
     * Returns a proposal for the name under which the current (modified) selection could be saved, e.g.
     * "Core properties (4) (custom)".
     *
     * @return proposed preset name
     */
    public String getProposedUserPresetName() {
        return this.lastAppliedPresetDisplayName + " " + Message.get("DescriptorSelection.userPreset.proposedNameSuffix");
    }
    //
    /**
     * Saves the currently checked descriptors as user-defined preset with the given name, selects it and writes all
     * user-defined presets to the settings directory. An existing user-defined preset with the same name (ignoring
     * case) is replaced.
     *
     * @param aName preset name, see {@link #isValidUserPresetName(String)}; leading and trailing white space is removed
     * @return key of the saved preset
     * @throws NullPointerException if the name is null
     * @throws IllegalArgumentException if the name is invalid
     * @throws IOException if the presets cannot be written; the preset is saved in memory nevertheless
     */
    public String saveCurrentDescriptorSelectionAsPreset(String aName) throws NullPointerException, IllegalArgumentException, IOException {
        String tmpName = Objects.requireNonNull(aName, "Given preset name is null.").trim();
        if (!DescriptorSelection.isValidUserPresetName(tmpName)) {
            throw new IllegalArgumentException(Message.get("DescriptorSelection.userPreset.invalidName"));
        }
        Set<Descriptor> tmpDescriptors = EnumSet.noneOf(Descriptor.class);
        for (Map.Entry<Descriptor, SimpleBooleanProperty> tmpEntry : this.descriptorToSettingMap.entrySet()) {
            if (tmpEntry.getValue().get()) {
                tmpDescriptors.add(tmpEntry.getKey());
            }
        }
        //a preset with the same name in another case is replaced under the new spelling
        this.userDescriptorPresetMap.remove(tmpName);
        this.userDescriptorPresetMap.put(tmpName, tmpDescriptors);
        this.updateDescriptorPresetKeyList();
        String tmpKey = DescriptorPreset.getUserPresetKey(tmpName);
        this.descriptorPresetSetting.set(tmpKey);
        this.lastAppliedPresetDisplayName = tmpName;
        this.lastAppliedPresetKey = tmpKey;
        this.persistUserDescriptorPresets();
        return tmpKey;
    }
    //
    /**
     * Deletes the user-defined preset with the given key and writes the remaining user-defined presets. If it was
     * selected, the selection becomes custom (the check boxes are kept).
     *
     * @param aKey key of a user-defined preset
     * @throws IllegalArgumentException if the key does not belong to a user-defined preset
     * @throws IOException if the presets cannot be written; the preset is deleted in memory nevertheless
     */
    public void deleteUserDescriptorPreset(String aKey) throws IllegalArgumentException, IOException {
        DescriptorPreset tmpPreset = this.getDescriptorPreset(aKey);
        if (tmpPreset == null || !tmpPreset.isUserDefined()) {
            throw new IllegalArgumentException("No user-defined descriptor preset: " + aKey);
        }
        this.userDescriptorPresetMap.remove(tmpPreset.displayName());
        this.updateDescriptorPresetKeyList();
        if (aKey.equals(this.descriptorPresetSetting.get())) {
            this.descriptorPresetSetting.set(DescriptorSelection.CUSTOM_PRESET_KEY);
        }
        this.persistUserDescriptorPresets();
    }
    //
    /**
     * Writes the user-defined presets to {@link #USER_DESCRIPTOR_PRESETS_FILE_NAME} in the settings directory (preset
     * name as key, comma-separated descriptor constant names as value, UTF-8).
     *
     * @throws IOException if the directory cannot be created or the file cannot be written
     */
    public void persistUserDescriptorPresets() throws IOException {
        File tmpDirectory = new File(this.settingsDirectoryPath);
        if (!tmpDirectory.exists() && !tmpDirectory.mkdirs()) {
            throw new IOException("Settings directory " + this.settingsDirectoryPath + " could not be created.");
        }
        Properties tmpProperties = new Properties();
        for (Map.Entry<String, Set<Descriptor>> tmpEntry : this.userDescriptorPresetMap.entrySet()) {
            tmpProperties.setProperty(tmpEntry.getKey(),
                    String.join(",", tmpEntry.getValue().stream().map(Descriptor::name).toList()));
        }
        //written to a temporary file that replaces the presets file only when it is complete, so that a failed writing
        // never destroys the existing presets
        Path tmpFile = this.getUserDescriptorPresetsFile().toPath().toAbsolutePath();
        Path tmpTemporaryFile = CsvTableWriter.createTemporaryFile(tmpFile.getParent(), "." + tmpFile.getFileName(), ".tmp");
        try {
            try (Writer tmpWriter = Files.newBufferedWriter(tmpTemporaryFile, StandardCharsets.UTF_8)) {
                tmpProperties.store(tmpWriter, "MORTAR user-defined descriptor presets");
            }
            CsvTableWriter.moveIntoPlace(tmpTemporaryFile, tmpFile);
        } finally {
            Files.deleteIfExists(tmpTemporaryFile);
        }
    }
    //
    /**
     * Reads the user-defined presets from {@link #USER_DESCRIPTOR_PRESETS_FILE_NAME} in the settings directory if it
     * exists and replaces the presets in memory with them; invalid preset names, unknown descriptor names, fingerprints
     * and descriptors that are not offered (see {@link #OFFERED_DESCRIPTORS}) are skipped, and a preset that keeps no
     * descriptor is kept as empty preset. If the file cannot be read, the presets in memory are kept and the problem is
     * logged.
     */
    public void reloadUserDescriptorPresets() {
        File tmpFile = this.getUserDescriptorPresetsFile();
        if (!tmpFile.isFile()) {
            DescriptorSelection.LOGGER.log(Level.INFO, "No user-defined descriptor presets available.");
            return;
        }
        Properties tmpProperties = new Properties();
        try (Reader tmpReader = Files.newBufferedReader(tmpFile.toPath(), StandardCharsets.UTF_8)) {
            tmpProperties.load(tmpReader);
        } catch (IOException | IllegalArgumentException anException) {
            DescriptorSelection.LOGGER.log(Level.WARNING, "Unable to reload the user-defined descriptor presets.", anException);
            return;
        }
        this.userDescriptorPresetMap.clear();
        for (String tmpName : tmpProperties.stringPropertyNames()) {
            if (!DescriptorSelection.isValidUserPresetName(tmpName)) {
                DescriptorSelection.LOGGER.log(Level.WARNING, "Invalid name of a user-defined descriptor preset skipped: {0}", tmpName);
                continue;
            }
            Set<Descriptor> tmpDescriptors = EnumSet.noneOf(Descriptor.class);
            for (String tmpDescriptorName : tmpProperties.getProperty(tmpName).split(",")) {
                if (tmpDescriptorName.isBlank()) {
                    //empty preset
                    continue;
                }
                try {
                    Descriptor tmpDescriptor = Descriptor.valueOf(tmpDescriptorName.trim());
                    if (DescriptorSelection.OFFERED_DESCRIPTORS.contains(tmpDescriptor)) {
                        tmpDescriptors.add(tmpDescriptor);
                    } else if (!tmpDescriptor.isFingerprint()) {
                        //e.g. a descriptor that needs 3D coordinates, saved by an earlier version
                        DescriptorSelection.LOGGER.log(Level.INFO, "Descriptor {0} in user preset {1} is no longer offered and skipped.",
                                new Object[] {tmpDescriptorName.trim(), tmpName});
                    }
                } catch (IllegalArgumentException anException) {
                    //descriptor no longer available
                    DescriptorSelection.LOGGER.log(Level.INFO, "Unknown descriptor {0} in user preset skipped.", tmpDescriptorName);
                }
            }
            this.userDescriptorPresetMap.put(tmpName.trim(), tmpDescriptors);
        }
        this.updateDescriptorPresetKeyList();
    }
    //
    /**
     * Returns the setting whether the circular fingerprint (ECFP/FCFP) is calculated.
     *
     * @return circular fingerprint setting
     */
    public SimpleBooleanProperty circularFingerprintProperty() {
        return this.circularFingerprintSetting;
    }
    //
    /**
     * Returns the setting of the type of the circular fingerprint (ECFP or FCFP).
     *
     * @return circular fingerprint type setting
     */
    public SimpleIDisplayEnumConstantProperty circularFingerprintTypeProperty() {
        return this.circularFingerprintTypeSetting;
    }
    //
    /**
     * Returns the setting of the radius of the circular fingerprint.
     *
     * @return circular fingerprint radius setting
     */
    public SimpleIDisplayEnumConstantProperty circularFingerprintRadiusProperty() {
        return this.circularFingerprintRadiusSetting;
    }
    //
    /**
     * Returns the setting of the size of the circular fingerprint in bits.
     *
     * @return circular fingerprint size setting
     */
    public SimpleIntegerProperty circularFingerprintSizeProperty() {
        return this.circularFingerprintSizeSetting;
    }
    //
    /**
     * Returns the setting whether the MACCS fingerprint is calculated.
     *
     * @return MACCS fingerprint setting
     */
    public SimpleBooleanProperty maccsFingerprintProperty() {
        return this.maccsFingerprintSetting;
    }
    //
    /**
     * Returns the setting whether the PubChem fingerprint is calculated.
     *
     * @return PubChem fingerprint setting
     */
    public SimpleBooleanProperty pubChemFingerprintProperty() {
        return this.pubChemFingerprintSetting;
    }
    //
    /**
     * Returns the size of the circular fingerprint in bits.
     *
     * @return circular fingerprint size
     */
    public int getCircularFingerprintSize() {
        return this.circularFingerprintSizeSetting.get();
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Returns whether the given name can be used for a user-defined preset: it must not be blank, must be a valid
     * preference term (letters, digits, spaces and simple punctuation) and must not equal the key or display name of a
     * built-in preset or the custom key (case-insensitive, ignoring leading and trailing white space).
     *
     * @param aName preset name
     * @return true if the name is valid
     */
    public static boolean isValidUserPresetName(String aName) {
        if (aName == null || aName.isBlank() || !SingleTermPreference.isValidContent(aName)
                || DescriptorSelection.CUSTOM_PRESET_KEY.equalsIgnoreCase(aName.trim())) {
            return false;
        }
        for (DescriptorPresetOption tmpOption : DescriptorPresetOption.values()) {
            if (tmpOption.name().equalsIgnoreCase(aName.trim()) || tmpOption.getDisplayName().equalsIgnoreCase(aName.trim())) {
                return false;
            }
        }
        return true;
    }
    //
    /**
     * Returns the circular fingerprint descriptor of the given type and radius, e.g. CIRCULAR_FINGERPRINTER_ECFP_4 for
     * ECFP with radius 2.
     *
     * @param aType fingerprint type
     * @param aRadius fingerprint radius
     * @return circular fingerprint descriptor
     * @throws NullPointerException if a parameter is null
     */
    public static Descriptor getCircularFingerprintDescriptor(CircularFingerprintTypeOption aType, CircularFingerprintRadiusOption aRadius)
            throws NullPointerException {
        Objects.requireNonNull(aType, "Given type is null.");
        Objects.requireNonNull(aRadius, "Given radius is null.");
        return Descriptor.valueOf("CIRCULAR_FINGERPRINTER_" + aType.name() + "_" + aRadius.getDiameter());
    }
    //
    /**
     * Returns the display name of a descriptor in the descriptor list, with hints for slow and unsafe descriptors, e.g.
     * "Chi Path (slow)".
     *
     * @param aDescriptor descriptor
     * @return display name
     */
    public static String getDescriptorDisplayName(Descriptor aDescriptor) {
        List<String> tmpHints = new ArrayList<>(2);
        if (!aDescriptor.isFast()) {
            tmpHints.add(Message.get("DescriptorSelection.descriptorSetting.slowHint"));
        }
        if (!aDescriptor.isSafe()) {
            tmpHints.add(Message.get("DescriptorSelection.descriptorSetting.unsafeHint"));
        }
        return tmpHints.isEmpty() ? aDescriptor.getName() : aDescriptor.getName() + " (" + String.join(", ", tmpHints) + ")";
    }
    //
    /**
     * Returns the name of the check box setting of the given descriptor. Underscores are replaced by spaces because
     * preference names must not contain them.
     *
     * @param aDescriptor descriptor
     * @return setting name
     */
    public static String getDescriptorSettingName(Descriptor aDescriptor) {
        return "Descriptor " + aDescriptor.name().replace('_', ' ');
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Adds the given setting to the given list and registers its display name and tooltip from the message properties
     * ("DescriptorSelection.[key].displayName" and "DescriptorSelection.[key].tooltip").
     *
     * @param aTargetList settings list the setting is added to
     * @param aSetting setting
     * @param aMessageKey key of the setting in the message properties (without prefix and suffix)
     */
    private void registerSetting(List<Property<?>> aTargetList, Property<?> aSetting, String aMessageKey) {
        aTargetList.add(aSetting);
        this.settingNameToDisplayNameMap.put(aSetting.getName(), Message.get("DescriptorSelection." + aMessageKey + ".displayName"));
        this.settingNameToTooltipTextMap.put(aSetting.getName(), Message.get("DescriptorSelection." + aMessageKey + ".tooltip"));
    }
    //
    /**
     * Returns the file of the user-defined presets.
     *
     * @return file in the settings directory
     */
    private File getUserDescriptorPresetsFile() {
        return new File(this.settingsDirectoryPath + DescriptorSelection.USER_DESCRIPTOR_PRESETS_FILE_NAME);
    }
    //
    /**
     * Returns the key of a preset whose descriptors are exactly the checked ones: the preset applied last if it
     * matches, otherwise the first matching preset in the order of {@link #getDescriptorPresets()}.
     *
     * @return preset key or null if the selection differs from every preset
     */
    private String findPresetKeyOfSelection() {
        Set<Descriptor> tmpSelected = EnumSet.noneOf(Descriptor.class);
        tmpSelected.addAll(Arrays.asList(this.getSelectedNonFingerprintDescriptors()));
        DescriptorPreset tmpLastApplied = this.getDescriptorPreset(this.lastAppliedPresetKey);
        if (tmpLastApplied != null && tmpLastApplied.descriptors().equals(tmpSelected)) {
            return tmpLastApplied.key();
        }
        for (DescriptorPreset tmpPreset : this.getDescriptorPresets()) {
            if (tmpPreset.descriptors().equals(tmpSelected)) {
                return tmpPreset.key();
            }
        }
        return null;
    }
    //
    /**
     * Refills the observable list of preset keys: the built-in presets first, then own presets, then the custom key.
     * The currently selected key is kept, because a combo box bound to it may reset it while its items are replaced.
     */
    private void updateDescriptorPresetKeyList() {
        List<String> tmpKeys = new ArrayList<>();
        for (DescriptorPreset tmpPreset : this.getDescriptorPresets()) {
            tmpKeys.add(tmpPreset.key());
        }
        tmpKeys.add(DescriptorSelection.CUSTOM_PRESET_KEY);
        String tmpSelectedKey = this.descriptorPresetSetting.get();
        this.descriptorPresetKeyList.setAll(tmpKeys);
        if (tmpSelectedKey != null && !tmpSelectedKey.equals(this.descriptorPresetSetting.get())) {
            this.descriptorPresetSetting.set(tmpSelectedKey);
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Creates an enum setting that logs an illegal value and shows it to the user, as done for the fragmenter
     * settings.
     *
     * @param aBean bean of the setting
     * @param aName setting name (must be a valid preference name)
     * @param aDefault default value
     * @param anEnumClass enum class of the options
     * @return new setting
     */
    private static SimpleIDisplayEnumConstantProperty createEnumSetting(Object aBean, String aName, IDisplayEnum aDefault, Class<?> anEnumClass) {
        return new SimpleIDisplayEnumConstantProperty(aBean, aName, aDefault, anEnumClass) {
            @Override
            public void set(IDisplayEnum newValue) throws NullPointerException, IllegalArgumentException {
                try {
                    super.set(newValue);
                } catch (NullPointerException | IllegalArgumentException anException) {
                    DescriptorSelection.handleIllegalSettingValue(anException);
                    //re-throws the exception to properly reset the binding
                    throw anException;
                }
            }
        };
    }
    //
    /**
     * Logs an illegal setting value and shows it to the user, as done for the fragmenter settings.
     *
     * @param anException exception describing the illegal value
     */
    private static void handleIllegalSettingValue(RuntimeException anException) {
        DescriptorSelection.LOGGER.log(Level.WARNING, anException.toString(), anException);
        GuiUtil.guiExceptionAlert(Message.get("Fragmenter.IllegalSettingValue.Title"),
                Message.get("Fragmenter.IllegalSettingValue.Header"),
                anException.toString(),
                anException);
    }
    //
    /**
     * Creates the preset object of a user-defined preset.
     *
     * @param aName preset name
     * @param aDescriptors descriptors of the preset
     * @return descriptor preset
     */
    private static DescriptorPreset createUserPreset(String aName, Set<Descriptor> aDescriptors) {
        return new DescriptorPreset(DescriptorPreset.getUserPresetKey(aName), aName,
                String.format(Message.get("DescriptorSelection.userPreset.tooltip"), aDescriptors.size()), aDescriptors, true);
    }
    //</editor-fold>
}
