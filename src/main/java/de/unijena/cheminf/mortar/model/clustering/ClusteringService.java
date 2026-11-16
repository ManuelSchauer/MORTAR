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

import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorMatrixCache;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorSelection;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorSource;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.IFeatureSource;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.descriptor.Descriptor;
import de.unijena.cheminf.mortar.model.fragmentation.algorithm.IMoleculeFragmenter;
import de.unijena.cheminf.mortar.model.util.BasicDefinitions;
import de.unijena.cheminf.mortar.model.util.FileUtil;
import de.unijena.cheminf.mortar.model.util.IDisplayEnum;
import de.unijena.cheminf.mortar.model.util.SimpleIDisplayEnumConstantProperty;
import de.unijena.cheminf.mortar.preference.PreferenceContainer;
import de.unijena.cheminf.mortar.preference.PreferenceUtil;

import javafx.beans.property.Property;
import javafx.scene.control.Alert;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.SequencedMap;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Service of the clustering. In this version, it owns the settings of the features (the descriptor selection, see
 * {@link DescriptorSelection}, and the aromaticity model of the descriptor calculation), persists and reloads them,
 * restores their defaults and is the entry point for the calculation of the features of a list of molecules, see
 * {@link #createFeatureCalculationTask(List, boolean)}. Calculated descriptor values are kept in a
 * {@link DescriptorMatrixCache}, so that a second request for the same molecules and the same selection does not
 * calculate them again.
 * <p>
 * The settings are persisted in preference container files in the subfolder {@link #CLUSTERING_SETTINGS_SUBFOLDER_NAME}
 * of the MORTAR settings directory: the general settings in {@link #CLUSTERING_SETTINGS_FILE_NAME}, the descriptor
 * selection in {@link #DESCRIPTOR_SELECTION_FILE_NAME} and the user-defined descriptor presets in
 * {@link DescriptorSelection#USER_DESCRIPTOR_PRESETS_FILE_NAME}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringService {
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Name of the subfolder of the settings directory in which the clustering settings are persisted.
     */
    public static final String CLUSTERING_SETTINGS_SUBFOLDER_NAME = "Clustering_Settings";
    /**
     * File name (without extension) of the persisted general clustering settings.
     */
    public static final String CLUSTERING_SETTINGS_FILE_NAME = "ClusteringSettings";
    /**
     * File name (without extension) of the persisted descriptor selection.
     */
    public static final String DESCRIPTOR_SELECTION_FILE_NAME = "DescriptorSelection";
    /**
     * Default electron donation model of the aromaticity model of the descriptor calculation, MORTAR's standard model.
     */
    public static final IMoleculeFragmenter.ElectronDonationModelOption ELECTRON_DONATION_MODEL_OPTION_DEFAULT =
            IMoleculeFragmenter.ElectronDonationModelOption.DAYLIGHT;
    /**
     * Default cycle finder of the aromaticity model of the descriptor calculation, MORTAR's standard cycle finder.
     */
    public static final IMoleculeFragmenter.CycleFinderOption CYCLE_FINDER_OPTION_DEFAULT =
            IMoleculeFragmenter.CycleFinderOption.CDK_AROMATIC_SET;
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(ClusteringService.class.getName());
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Directory in which the settings are persisted, ending with a file separator.
     */
    private final String settingsDirectoryPath;
    /**
     * General clustering settings in persistence order.
     */
    private final List<Property<?>> settings;
    /**
     * Settings of the aromaticity model of the descriptor calculation.
     */
    private final List<Property<?>> aromaticitySettings;
    /**
     * Map of setting name to display name of the general settings.
     */
    private final Map<String, String> settingNameToDisplayNameMap;
    /**
     * Map of setting name to tooltip text of the general settings.
     */
    private final Map<String, String> settingNameToTooltipTextMap;
    /**
     * Electron donation model setting of the aromaticity model.
     */
    private final SimpleIDisplayEnumConstantProperty electronDonationModelSetting;
    /**
     * Cycle finder setting of the aromaticity model.
     */
    private final SimpleIDisplayEnumConstantProperty cycleFinderSetting;
    /**
     * Selection of the descriptors and fingerprints.
     */
    private final DescriptorSelection descriptorSelection;
    /**
     * Cache of calculated descriptor values.
     */
    private final DescriptorMatrixCache descriptorMatrixCache;
    //</editor-fold>
    //
    //<editor-fold desc="Constructors" defaultstate="collapsed">
    /**
     * Constructor, creates all settings with their default values. The settings are persisted in the subfolder
     * {@link #CLUSTERING_SETTINGS_SUBFOLDER_NAME} of the MORTAR settings directory; call
     * {@link #reloadSettings()} to load them.
     */
    public ClusteringService() {
        this(FileUtil.getSettingsDirPath() + ClusteringService.CLUSTERING_SETTINGS_SUBFOLDER_NAME + File.separator);
    }
    //
    /**
     * Constructor, creates all settings with their default values. The settings are persisted in the given directory,
     * which is e.g. used by tests to not touch the MORTAR settings directory.
     *
     * @param aSettingsDirectoryPath directory for the persisted settings and presets
     * @throws NullPointerException if the path is null
     * @throws UnsupportedOperationException if a setting does not fulfil the restrictions of the preferences
     */
    public ClusteringService(String aSettingsDirectoryPath) throws NullPointerException, UnsupportedOperationException {
        Objects.requireNonNull(aSettingsDirectoryPath, "Given settings directory path is null.");
        this.settingsDirectoryPath = aSettingsDirectoryPath.endsWith(File.separator)
                ? aSettingsDirectoryPath
                : aSettingsDirectoryPath + File.separator;
        this.settings = new ArrayList<>(2);
        this.aromaticitySettings = new ArrayList<>(2);
        this.settingNameToDisplayNameMap = new HashMap<>(4);
        this.settingNameToTooltipTextMap = new HashMap<>(4);
        this.electronDonationModelSetting = ClusteringService.createEnumSetting(this, "Electron donation model setting",
                ClusteringService.ELECTRON_DONATION_MODEL_OPTION_DEFAULT, IMoleculeFragmenter.ElectronDonationModelOption.class);
        this.registerSetting(this.aromaticitySettings, this.electronDonationModelSetting, "electronDonationModelSetting");
        this.cycleFinderSetting = ClusteringService.createEnumSetting(this, "Cycle finder algorithm setting",
                ClusteringService.CYCLE_FINDER_OPTION_DEFAULT, IMoleculeFragmenter.CycleFinderOption.class);
        this.registerSetting(this.aromaticitySettings, this.cycleFinderSetting, "cycleFinderSetting");
        //general settings in persistence order
        this.settings.addAll(this.aromaticitySettings);
        this.descriptorSelection = new DescriptorSelection(this.settingsDirectoryPath);
        this.descriptorMatrixCache = new DescriptorMatrixCache();
        PreferenceUtil.checkPropertiesForPreferenceRestrictions(this.settings);
        PreferenceUtil.checkPropertiesForPreferenceRestrictions(this.descriptorSelection.settingsProperties());
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the general clustering settings in persistence order (in this version the aromaticity settings).
     *
     * @return unmodifiable list of settings
     */
    public List<Property<?>> settingsProperties() {
        return Collections.unmodifiableList(this.settings);
    }
    //
    /**
     * Returns the settings of the aromaticity model of the descriptor calculation (electron donation model, cycle
     * finder), shown under "Advanced" in the descriptor settings.
     *
     * @return unmodifiable list of settings
     */
    public List<Property<?>> aromaticitySettingsProperties() {
        return Collections.unmodifiableList(this.aromaticitySettings);
    }
    //
    /**
     * Returns the descriptor selection (presets, check boxes, fingerprints, user-defined presets).
     *
     * @return descriptor selection
     */
    public DescriptorSelection getDescriptorSelection() {
        return this.descriptorSelection;
    }
    //
    /**
     * Returns the map of setting names to display names of the general settings and of the descriptor selection.
     *
     * @return unmodifiable map
     */
    public Map<String, String> getSettingNameToDisplayNameMap() {
        Map<String, String> tmpMap = new HashMap<>(this.descriptorSelection.getSettingNameToDisplayNameMap());
        tmpMap.putAll(this.settingNameToDisplayNameMap);
        return Collections.unmodifiableMap(tmpMap);
    }
    //
    /**
     * Returns the map of setting names to tooltip texts of the general settings and of the descriptor selection.
     *
     * @return unmodifiable map
     */
    public Map<String, String> getSettingNameToTooltipTextMap() {
        Map<String, String> tmpMap = new HashMap<>(this.descriptorSelection.getSettingNameToTooltipTextMap());
        tmpMap.putAll(this.settingNameToTooltipTextMap);
        return Collections.unmodifiableMap(tmpMap);
    }
    //
    /**
     * Returns the electron donation model setting of the aromaticity model.
     *
     * @return electron donation model setting
     */
    public SimpleIDisplayEnumConstantProperty electronDonationModelProperty() {
        return this.electronDonationModelSetting;
    }
    //
    /**
     * Returns the cycle finder setting of the aromaticity model.
     *
     * @return cycle finder setting
     */
    public SimpleIDisplayEnumConstantProperty cycleFinderProperty() {
        return this.cycleFinderSetting;
    }
    //
    /**
     * Returns the electron donation model of the aromaticity model.
     *
     * @return electron donation model option
     */
    public IMoleculeFragmenter.ElectronDonationModelOption getElectronDonationModelOption() {
        return (IMoleculeFragmenter.ElectronDonationModelOption) this.electronDonationModelSetting.get();
    }
    //
    /**
     * Returns the cycle finder of the aromaticity model.
     *
     * @return cycle finder option
     */
    public IMoleculeFragmenter.CycleFinderOption getCycleFinderOption() {
        return (IMoleculeFragmenter.CycleFinderOption) this.cycleFinderSetting.get();
    }
    //
    /**
     * Restores the default values of all settings; the user-defined descriptor presets are kept.
     */
    public void restoreDefaultSettings() {
        this.restoreDefaultAromaticitySettings();
        this.descriptorSelection.restoreDefaultSettings();
    }
    //
    /**
     * Restores the default aromaticity model (MORTAR's standard model).
     */
    public void restoreDefaultAromaticitySettings() {
        this.electronDonationModelSetting.set(ClusteringService.ELECTRON_DONATION_MODEL_OPTION_DEFAULT);
        this.cycleFinderSetting.set(ClusteringService.CYCLE_FINDER_OPTION_DEFAULT);
    }
    //
    /**
     * Creates the descriptor source of the current selection and aromaticity model; it is a snapshot that is not
     * affected by later changes of the settings and uses the descriptor cache of this service.
     *
     * @param anIsParallelCalculation true: the molecules are calculated in parallel
     * @return descriptor source
     */
    public DescriptorSource createDescriptorSource(boolean anIsParallelCalculation) {
        return this.createDescriptorSource(this.descriptorSelection.getSelectedDescriptors(), anIsParallelCalculation);
    }
    //
    /**
     * Creates a descriptor source with exactly the given descriptors and fingerprints instead of the selected ones (e.g.
     * the ones calculated for a descriptor table, which are then taken from the cache), with the current aromaticity
     * model and circular fingerprint size and the descriptor cache of this service.
     *
     * @param aDescriptorArray descriptors and fingerprints in column order
     * @param anIsParallelCalculation true: the molecules are calculated in parallel
     * @return descriptor source
     * @throws NullPointerException if the array or a descriptor is null
     */
    public DescriptorSource createDescriptorSource(Descriptor[] aDescriptorArray, boolean anIsParallelCalculation)
            throws NullPointerException {
        return new DescriptorSource(aDescriptorArray, this.getElectronDonationModelOption(), this.getCycleFinderOption(),
                this.descriptorSelection.getCircularFingerprintSize(), anIsParallelCalculation, this.descriptorMatrixCache);
    }
    //
    /**
     * Creates the feature sources of the current settings in column order; in this version only the descriptor source.
     *
     * @param anIsParallelCalculation true: the molecules are calculated in parallel
     * @return list of feature sources
     */
    public List<IFeatureSource> createFeatureSources(boolean anIsParallelCalculation) {
        return List.of(this.createDescriptorSource(anIsParallelCalculation));
    }
    //
    /**
     * Creates a task that calculates the features of the given molecules with the current settings, to be run in a
     * background thread.
     *
     * @param aMoleculeList molecules
     * @param anIsParallelCalculation true: the molecules are calculated in parallel
     * @return new feature calculation task, not started
     * @throws NullPointerException if the list or a molecule is null
     */
    public FeatureCalculationTask createFeatureCalculationTask(List<MoleculeDataModel> aMoleculeList, boolean anIsParallelCalculation)
            throws NullPointerException {
        return new FeatureCalculationTask(aMoleculeList, this.createFeatureSources(anIsParallelCalculation));
    }
    //
    /**
     * Calculates the features of the given molecules with the current settings in the calling thread.
     *
     * @param aMoleculeList molecules
     * @param anIsParallelCalculation true: the molecules are calculated in parallel
     * @param anIsCancelledSupplier queried regularly; true aborts the calculation
     * @return feature matrix with the molecules as rows
     * @throws NullPointerException if a parameter or a molecule is null
     * @throws CancellationException if the calculation was cancelled
     */
    public FeatureMatrix calculateFeatures(List<MoleculeDataModel> aMoleculeList, boolean anIsParallelCalculation,
                                           BooleanSupplier anIsCancelledSupplier) throws NullPointerException, CancellationException {
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        List<IFeatureSource> tmpSources = this.createFeatureSources(anIsParallelCalculation);
        FeatureMatrix[] tmpMatrices = new FeatureMatrix[tmpSources.size()];
        for (int s = 0; s < tmpMatrices.length; s++) {
            tmpMatrices[s] = tmpSources.get(s).calculate(aMoleculeList, anIsCancelledSupplier);
        }
        return tmpMatrices.length == 0 ? FeatureMatrix.empty(aMoleculeList) : FeatureMatrix.concatenate(tmpMatrices);
    }
    //
    /**
     * Returns the cache of calculated descriptor values.
     *
     * @return descriptor cache
     */
    public DescriptorMatrixCache getDescriptorMatrixCache() {
        return this.descriptorMatrixCache;
    }
    //
    /**
     * Discards all cached feature values, e.g. when new molecules are imported.
     */
    public void clearFeatureCache() {
        this.descriptorMatrixCache.clear();
    }
    //
    /**
     * Returns the directory in which the settings are persisted.
     *
     * @return directory path ending with a file separator
     */
    public String getSettingsDirectoryPath() {
        return this.settingsDirectoryPath;
    }
    //
    /**
     * Persists the general settings, the descriptor selection and the user-defined descriptor presets in the settings
     * directory. Failures are logged and shown to the user, as done for the fragmenter settings.
     */
    public void persistSettings() {
        File tmpDirectory = new File(this.settingsDirectoryPath);
        if (!tmpDirectory.exists() && !tmpDirectory.mkdirs() || !tmpDirectory.canWrite()) {
            ClusteringService.LOGGER.log(Level.WARNING, "Clustering settings directory {0} cannot be created or written.",
                    this.settingsDirectoryPath);
            GuiUtil.guiMessageAlert(Alert.AlertType.ERROR, Message.get("Error.ExceptionAlert.Title"),
                    Message.get("Error.ExceptionAlert.Header"),
                    Message.get("ClusteringService.Error.settingsPersistence"));
            return;
        }
        try {
            for (Map.Entry<String, List<Property<?>>> tmpEntry : this.getPersistedSettingsMap().entrySet()) {
                PreferenceContainer tmpContainer = PreferenceUtil.translateJavaFxPropertiesToPreferences(tmpEntry.getValue(),
                        this.settingsDirectoryPath + tmpEntry.getKey() + BasicDefinitions.PREFERENCE_CONTAINER_FILE_EXTENSION);
                tmpContainer.writeRepresentation();
            }
            this.descriptorSelection.persistUserDescriptorPresets();
        } catch (NullPointerException | IllegalArgumentException | IOException | SecurityException anException) {
            ClusteringService.LOGGER.log(Level.WARNING, String.format("Clustering settings persistence went wrong, exception: %s",
                    anException.toString()), anException);
            GuiUtil.guiExceptionAlert(Message.get("Error.ExceptionAlert.Title"),
                    Message.get("Error.ExceptionAlert.Header"),
                    Message.get("ClusteringService.Error.settingsPersistence"),
                    anException);
        }
    }
    //
    /**
     * Reloads the user-defined descriptor presets, the general settings and the descriptor selection, in this order, so
     * that a persisted selection of a user-defined preset can be resolved and the preset is applied before the check
     * boxes are set. If a file is missing or cannot be read, the respective settings keep their values and the problem
     * is logged.
     */
    public void reloadSettings() {
        this.descriptorSelection.reloadUserDescriptorPresets();
        for (Map.Entry<String, List<Property<?>>> tmpEntry : this.getPersistedSettingsMap().entrySet()) {
            File tmpFile = new File(this.settingsDirectoryPath + tmpEntry.getKey() + BasicDefinitions.PREFERENCE_CONTAINER_FILE_EXTENSION);
            if (!tmpFile.isFile() || !tmpFile.canRead()) {
                ClusteringService.LOGGER.log(Level.INFO, "No persisted clustering settings available in {0}.", tmpFile.getName());
                continue;
            }
            try {
                PreferenceUtil.updatePropertiesFromPreferences(tmpEntry.getValue(), new PreferenceContainer(tmpFile));
            } catch (IllegalArgumentException | IOException anException) {
                ClusteringService.LOGGER.log(Level.WARNING, String.format("Unable to reload clustering settings from %s: %s",
                        tmpFile.getName(), anException.toString()), anException);
            }
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Adds the given setting to the given list and registers its display name and tooltip from the message properties
     * ("ClusteringService.[key].displayName" and "ClusteringService.[key].tooltip").
     *
     * @param aTargetList settings list the setting is added to
     * @param aSetting setting
     * @param aMessageKey key of the setting in the message properties (without prefix and suffix)
     */
    private void registerSetting(List<Property<?>> aTargetList, Property<?> aSetting, String aMessageKey) {
        aTargetList.add(aSetting);
        this.settingNameToDisplayNameMap.put(aSetting.getName(), Message.get("ClusteringService." + aMessageKey + ".displayName"));
        this.settingNameToTooltipTextMap.put(aSetting.getName(), Message.get("ClusteringService." + aMessageKey + ".tooltip"));
    }
    //
    /**
     * Returns the persisted settings lists by the names of their files, in the order in which they are written and
     * reloaded: the general settings, then the descriptor selection (the preset first).
     *
     * @return file names (without extension) and settings lists
     */
    private SequencedMap<String, List<Property<?>>> getPersistedSettingsMap() {
        SequencedMap<String, List<Property<?>>> tmpMap = new LinkedHashMap<>(4);
        tmpMap.put(ClusteringService.CLUSTERING_SETTINGS_FILE_NAME, this.settings);
        tmpMap.put(ClusteringService.DESCRIPTOR_SELECTION_FILE_NAME, this.descriptorSelection.settingsProperties());
        return tmpMap;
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
                    ClusteringService.LOGGER.log(Level.WARNING, anException.toString(), anException);
                    GuiUtil.guiExceptionAlert(Message.get("Fragmenter.IllegalSettingValue.Title"),
                            Message.get("Fragmenter.IllegalSettingValue.Header"),
                            anException.toString(),
                            anException);
                    //re-throws the exception to properly reset the binding
                    throw anException;
                }
            }
        };
    }
    //</editor-fold>
}
