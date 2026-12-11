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
import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aCosineClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.Art2aEuclidClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.clustering.algorithm.StepDirection;
import de.unijena.cheminf.mortar.model.clustering.feature.ContinuousTransformationOption;
import de.unijena.cheminf.mortar.model.clustering.feature.CorrelationMethodOption;
import de.unijena.cheminf.mortar.model.clustering.feature.CountTransformationOption;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorMatrixCache;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorSelection;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorSource;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeaturePreprocessing;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureType;
import de.unijena.cheminf.mortar.model.clustering.feature.FragmentFingerprintSource;
import de.unijena.cheminf.mortar.model.clustering.feature.FragmentFingerprintTypeOption;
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
import javafx.beans.property.SimpleBooleanProperty;
import javafx.beans.property.SimpleDoubleProperty;
import javafx.beans.property.SimpleStringProperty;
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
 * Service of the clustering. It owns the settings of the features (the descriptor selection, see
 * {@link DescriptorSelection}, the aromaticity model of the descriptor calculation, the fragment fingerprint, the
 * transformations and the feature filter) and of the clustering (the available algorithms with their settings and the
 * selected algorithm), persists and reloads them, restores their defaults and is the entry point for the calculation
 * of the features of a list of molecules (see {@link #createFeatureCalculationTask(List, boolean)}), for a clustering
 * (see {@link #createClusteringTask(List, String, boolean)}) and for the steps "Finer" and "Coarser" of a clustering
 * run (see {@link #createResolutionStepTask(ClusteringRun, StepDirection)}). Calculated descriptor values are kept in a
 * {@link DescriptorMatrixCache}, so that a second request for the same molecules and the same selection does not
 * calculate them again.
 * <p>
 * The settings are grouped for the tabs of the settings window: "Features" with the fragment fingerprint
 * ({@link #fragmentFingerprintSettingsProperties()}), the transformations ({@link #transformationSettingsProperties()})
 * and the feature filter ({@link #featureFilterSettingsProperties()}, advanced part
 * {@link #advancedFeatureFilterSettingsProperties()}); "Clustering" with the algorithm choice
 * ({@link #clusteringSettingsProperties()}) and, as advanced part, the settings of every algorithm
 * ({@link IClusteringAlgorithm#settingsProperties()} of {@link #getAvailableAlgorithms()}).
 * <p>
 * The settings are persisted in preference container files in the subfolder {@link #CLUSTERING_SETTINGS_SUBFOLDER_NAME}
 * of the MORTAR settings directory: the general settings (aromaticity model) in {@link #CLUSTERING_SETTINGS_FILE_NAME},
 * the descriptor selection in {@link #DESCRIPTOR_SELECTION_FILE_NAME}, the user-defined descriptor presets in
 * {@link DescriptorSelection#USER_DESCRIPTOR_PRESETS_FILE_NAME}, the feature settings in
 * {@link #FEATURE_SETTINGS_FILE_NAME}, the settings of the clustering tab (the selected algorithm and the overview after
 * a clustering) in {@link #SELECTED_ALGORITHM_FILE_NAME} and the settings of every algorithm in a file named {@link #ALGORITHM_SETTINGS_FILE_NAME_PREFIX} plus the name of the algorithm.
 * Missing files and missing or unknown entries are tolerated: the respective settings keep their values.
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
    /**
     * File name (without extension) of the persisted feature settings (fragment fingerprint, transformations, filter).
     */
    public static final String FEATURE_SETTINGS_FILE_NAME = "FeatureSettings";
    /**
     * File name (without extension) of the persisted selected clustering algorithm.
     */
    public static final String SELECTED_ALGORITHM_FILE_NAME = "SelectedClusteringAlgorithm";
    /**
     * Beginning of the file names (without extension) of the persisted settings of the clustering algorithms; the name
     * of the algorithm (see {@link IClusteringAlgorithm#getName()}) follows.
     */
    public static final String ALGORITHM_SETTINGS_FILE_NAME_PREFIX = "ClusteringAlgorithm_";
    /**
     * Name of the default clustering algorithm, ART-2A with the cosine kernel.
     */
    public static final String ALGORITHM_NAME_DEFAULT = Art2aCosineClustering.ALGORITHM_NAME;
    /**
     * Default of the switch of the fragment fingerprint: used when clustering molecules with a fragmentation.
     */
    public static final boolean FRAGMENT_FINGERPRINT_DEFAULT = true;
    /**
     * Default type of the fragment fingerprint: fragment frequencies.
     */
    public static final FragmentFingerprintTypeOption FRAGMENT_FINGERPRINT_TYPE_OPTION_DEFAULT = FragmentFingerprintTypeOption.COUNT;
    /**
     * Default transformation of the COUNT features.
     */
    public static final CountTransformationOption COUNT_TRANSFORMATION_OPTION_DEFAULT = CountTransformationOption.LOG1P;
    /**
     * Default transformation of the CONTINUOUS features.
     */
    public static final ContinuousTransformationOption CONTINUOUS_TRANSFORMATION_OPTION_DEFAULT = ContinuousTransformationOption.WINSORIZE;
    /**
     * Default maximum fraction of missing values per feature.
     */
    public static final double MAXIMUM_NAN_FRACTION_DEFAULT = 0.1;
    /**
     * Default of the switch of the correlation filter.
     */
    public static final boolean CORRELATION_FILTER_DEFAULT = false;
    /**
     * Default threshold of the correlation filter.
     */
    public static final double CORRELATION_THRESHOLD_DEFAULT = 0.95;
    /**
     * Default correlation coefficient of the correlation filter.
     */
    public static final CorrelationMethodOption CORRELATION_METHOD_OPTION_DEFAULT = CorrelationMethodOption.SPEARMAN;
    /**
     * Default of the switch that opens the overview of the cluster representatives after every clustering shown in a
     * clustering tab.
     */
    public static final boolean OPEN_OVERVIEW_AFTER_CLUSTERING_DEFAULT = true;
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
    /**
     * Feature settings in persistence order: fragment fingerprint, transformations, filter, advanced filter.
     */
    private final List<Property<?>> featureSettings;
    /**
     * Settings of the fragment fingerprint.
     */
    private final List<Property<?>> fragmentFingerprintSettings;
    /**
     * Settings of the transformations.
     */
    private final List<Property<?>> transformationSettings;
    /**
     * Settings of the correlation filter.
     */
    private final List<Property<?>> featureFilterSettings;
    /**
     * Advanced settings of the feature filter.
     */
    private final List<Property<?>> advancedFeatureFilterSettings;
    /**
     * Settings of the clustering tab (the algorithm choice and the overview after a clustering), persisted in their own
     * file.
     */
    private final List<Property<?>> clusteringSettings;
    /**
     * Fragment fingerprint switch setting.
     */
    private final SimpleBooleanProperty fragmentFingerprintSetting;
    /**
     * Fragment fingerprint type setting.
     */
    private final SimpleIDisplayEnumConstantProperty fragmentFingerprintTypeSetting;
    /**
     * Count transformation setting.
     */
    private final SimpleIDisplayEnumConstantProperty countTransformationSetting;
    /**
     * Continuous transformation setting.
     */
    private final SimpleIDisplayEnumConstantProperty continuousTransformationSetting;
    /**
     * Correlation filter switch setting.
     */
    private final SimpleBooleanProperty correlationFilterSetting;
    /**
     * Correlation threshold setting.
     */
    private final SimpleDoubleProperty correlationThresholdSetting;
    /**
     * Correlation method setting.
     */
    private final SimpleIDisplayEnumConstantProperty correlationMethodSetting;
    /**
     * Maximum NaN fraction setting.
     */
    private final SimpleDoubleProperty maximumNaNFractionSetting;
    /**
     * Name of the selected clustering algorithm.
     */
    private final SimpleStringProperty selectedAlgorithmNameSetting;
    /**
     * Switch that opens the overview of the cluster representatives after every clustering shown in a clustering tab.
     */
    private final SimpleBooleanProperty openOverviewAfterClusteringSetting;
    /**
     * Available clustering algorithms by their names, in display order.
     */
    private final SequencedMap<String, IClusteringAlgorithm> algorithmMap;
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
        //feature settings
        this.fragmentFingerprintSettings = new ArrayList<>(2);
        this.transformationSettings = new ArrayList<>(2);
        this.featureFilterSettings = new ArrayList<>(3);
        this.advancedFeatureFilterSettings = new ArrayList<>(1);
        this.fragmentFingerprintSetting = new SimpleBooleanProperty(this, "Fragment fingerprint setting",
                ClusteringService.FRAGMENT_FINGERPRINT_DEFAULT);
        this.registerSetting(this.fragmentFingerprintSettings, this.fragmentFingerprintSetting, "fragmentFingerprintSetting");
        this.fragmentFingerprintTypeSetting = ClusteringService.createEnumSetting(this, "Fragment fingerprint type setting",
                ClusteringService.FRAGMENT_FINGERPRINT_TYPE_OPTION_DEFAULT, FragmentFingerprintTypeOption.class);
        this.registerSetting(this.fragmentFingerprintSettings, this.fragmentFingerprintTypeSetting, "fragmentFingerprintTypeSetting");
        this.countTransformationSetting = ClusteringService.createEnumSetting(this, "Count transformation setting",
                ClusteringService.COUNT_TRANSFORMATION_OPTION_DEFAULT, CountTransformationOption.class);
        this.registerSetting(this.transformationSettings, this.countTransformationSetting, "countTransformationSetting");
        this.continuousTransformationSetting = ClusteringService.createEnumSetting(this, "Continuous transformation setting",
                ClusteringService.CONTINUOUS_TRANSFORMATION_OPTION_DEFAULT, ContinuousTransformationOption.class);
        this.registerSetting(this.transformationSettings, this.continuousTransformationSetting, "continuousTransformationSetting");
        this.correlationFilterSetting = new SimpleBooleanProperty(this, "Correlation filter setting", ClusteringService.CORRELATION_FILTER_DEFAULT);
        this.registerSetting(this.featureFilterSettings, this.correlationFilterSetting, "correlationFilterSetting");
        this.correlationThresholdSetting = ClusteringService.createFractionSetting(this, "Correlation threshold setting",
                ClusteringService.CORRELATION_THRESHOLD_DEFAULT);
        this.registerSetting(this.featureFilterSettings, this.correlationThresholdSetting, "correlationThresholdSetting");
        this.correlationMethodSetting = ClusteringService.createEnumSetting(this, "Correlation method setting",
                ClusteringService.CORRELATION_METHOD_OPTION_DEFAULT, CorrelationMethodOption.class);
        this.registerSetting(this.featureFilterSettings, this.correlationMethodSetting, "correlationMethodSetting");
        this.maximumNaNFractionSetting = ClusteringService.createFractionSetting(this, "Maximum NaN fraction setting",
                ClusteringService.MAXIMUM_NAN_FRACTION_DEFAULT);
        this.registerSetting(this.advancedFeatureFilterSettings, this.maximumNaNFractionSetting, "maximumNaNFractionSetting");
        this.featureSettings = new ArrayList<>(8);
        this.featureSettings.addAll(this.fragmentFingerprintSettings);
        this.featureSettings.addAll(this.transformationSettings);
        this.featureSettings.addAll(this.featureFilterSettings);
        this.featureSettings.addAll(this.advancedFeatureFilterSettings);
        //clustering algorithms and the selection; every algorithm class must be added only once (persistence by name)
        this.algorithmMap = new LinkedHashMap<>(4);
        for (IClusteringAlgorithm tmpAlgorithm : new IClusteringAlgorithm[] {new Art2aCosineClustering(), new Art2aEuclidClustering()}) {
            if (this.algorithmMap.putIfAbsent(tmpAlgorithm.getName(), tmpAlgorithm) != null) {
                throw new UnsupportedOperationException("Algorithm name " + tmpAlgorithm.getName() + " is used multiple times.");
            }
            PreferenceUtil.checkPropertiesForPreferenceRestrictions(tmpAlgorithm.settingsProperties());
        }
        this.clusteringSettings = new ArrayList<>(2);
        this.selectedAlgorithmNameSetting = new SimpleStringProperty(this, "Clustering algorithm setting", ClusteringService.ALGORITHM_NAME_DEFAULT) {
            @Override
            public void set(String newValue) throws NullPointerException, IllegalArgumentException {
                Objects.requireNonNull(newValue, "Given algorithm name is null.");
                if (!ClusteringService.this.algorithmMap.containsKey(newValue)) {
                    //only possible for a persisted value, the GUI offers the available algorithms only
                    IllegalArgumentException tmpException = new IllegalArgumentException("Unknown clustering algorithm: " + newValue);
                    ClusteringService.LOGGER.log(Level.WARNING, tmpException.toString());
                    throw tmpException;
                }
                super.set(newValue);
            }
        };
        this.registerSetting(this.clusteringSettings, this.selectedAlgorithmNameSetting, "selectedAlgorithmSetting");
        this.openOverviewAfterClusteringSetting = new SimpleBooleanProperty(this, "Open cluster overview after clustering setting",
                ClusteringService.OPEN_OVERVIEW_AFTER_CLUSTERING_DEFAULT);
        this.registerSetting(this.clusteringSettings, this.openOverviewAfterClusteringSetting, "openOverviewAfterClusteringSetting");
        PreferenceUtil.checkPropertiesForPreferenceRestrictions(this.settings);
        PreferenceUtil.checkPropertiesForPreferenceRestrictions(this.descriptorSelection.settingsProperties());
        PreferenceUtil.checkPropertiesForPreferenceRestrictions(this.featureSettings);
        PreferenceUtil.checkPropertiesForPreferenceRestrictions(this.clusteringSettings);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the general clustering settings in persistence order, persisted in {@link #CLUSTERING_SETTINGS_FILE_NAME}
     * (the aromaticity settings; the feature and clustering settings are given by their own methods, e.g.
     * {@link #featureSettingsProperties()} and {@link #clusteringSettingsProperties()}).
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
     * Restores the default values of all settings, including the feature settings, the selected algorithm and the
     * settings of all algorithms; the user-defined descriptor presets are kept.
     */
    public void restoreDefaultSettings() {
        this.restoreDefaultAromaticitySettings();
        this.descriptorSelection.restoreDefaultSettings();
        this.restoreDefaultFeatureSettings();
        this.restoreDefaultClusteringSettings();
    }
    //
    /**
     * Restores the default values of the feature settings (fragment fingerprint, transformations, feature filter).
     */
    public void restoreDefaultFeatureSettings() {
        this.fragmentFingerprintSetting.set(ClusteringService.FRAGMENT_FINGERPRINT_DEFAULT);
        this.fragmentFingerprintTypeSetting.set(ClusteringService.FRAGMENT_FINGERPRINT_TYPE_OPTION_DEFAULT);
        this.countTransformationSetting.set(ClusteringService.COUNT_TRANSFORMATION_OPTION_DEFAULT);
        this.continuousTransformationSetting.set(ClusteringService.CONTINUOUS_TRANSFORMATION_OPTION_DEFAULT);
        this.correlationFilterSetting.set(ClusteringService.CORRELATION_FILTER_DEFAULT);
        this.correlationThresholdSetting.set(ClusteringService.CORRELATION_THRESHOLD_DEFAULT);
        this.correlationMethodSetting.set(ClusteringService.CORRELATION_METHOD_OPTION_DEFAULT);
        this.maximumNaNFractionSetting.set(ClusteringService.MAXIMUM_NAN_FRACTION_DEFAULT);
    }
    //
    /**
     * Restores the default algorithm, the default settings of all algorithms and the default of the overview after a
     * clustering.
     */
    public void restoreDefaultClusteringSettings() {
        this.selectedAlgorithmNameSetting.set(ClusteringService.ALGORITHM_NAME_DEFAULT);
        this.openOverviewAfterClusteringSetting.set(ClusteringService.OPEN_OVERVIEW_AFTER_CLUSTERING_DEFAULT);
        for (IClusteringAlgorithm tmpAlgorithm : this.algorithmMap.values()) {
            tmpAlgorithm.restoreDefaultSettings();
        }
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
     * Creates a descriptor source with exactly the given descriptors and fingerprints instead of the selected ones, with
     * the current aromaticity model and circular fingerprint size and the descriptor cache of this service. (The
     * clustering of the descriptor table does not use it but the calculated values of the table, see
     * {@link de.unijena.cheminf.mortar.model.clustering.feature.MatrixFeatureSource}, so that changed settings cannot
     * change them.)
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
     * Creates the feature sources of the current settings for molecules without fragmentation, i.e. only the
     * descriptor source; same as {@link #createFeatureSources(String, boolean)} without fragmentation name.
     *
     * @param anIsParallelCalculation true: the molecules are calculated in parallel
     * @return list of feature sources
     */
    public List<IFeatureSource> createFeatureSources(boolean anIsParallelCalculation) {
        return this.createFeatureSources(null, anIsParallelCalculation);
    }
    //
    /**
     * Creates the feature sources of the current settings in column order: the fragment fingerprint of the given
     * fragmentation (if a fragmentation name is given and the fragment fingerprint is switched on), then the descriptor
     * source (descriptors and CDK fingerprints of the current selection). The sources are snapshots that are not
     * affected by later changes of the settings.
     *
     * @param aFragmentationName name of the fragmentation whose fragment fingerprint is used; null for molecules
     *                           without fragmentation (no fragment fingerprint)
     * @param anIsParallelCalculation true: the descriptors of the molecules are calculated in parallel
     * @return unmodifiable list of feature sources
     */
    public List<IFeatureSource> createFeatureSources(String aFragmentationName, boolean anIsParallelCalculation) {
        List<IFeatureSource> tmpSources = new ArrayList<>(2);
        if (aFragmentationName != null && this.isFragmentFingerprintUsed()) {
            tmpSources.add(this.createFragmentFingerprintSource(aFragmentationName));
        }
        tmpSources.add(this.createDescriptorSource(anIsParallelCalculation));
        return Collections.unmodifiableList(tmpSources);
    }
    //
    /**
     * Creates the fragment fingerprint source of the given fragmentation with the current fingerprint type,
     * regardless of the switch of the fragment fingerprint.
     *
     * @param aFragmentationName name of the fragmentation
     * @return fragment fingerprint source
     * @throws NullPointerException if the name is null
     */
    public FragmentFingerprintSource createFragmentFingerprintSource(String aFragmentationName) throws NullPointerException {
        return new FragmentFingerprintSource(aFragmentationName, this.getFragmentFingerprintType());
    }
    //
    /**
     * Creates the preprocessing settings of the current feature settings (transformations and feature filter); a
     * snapshot that is not affected by later changes of the settings.
     *
     * @return preprocessing settings
     */
    public FeaturePreprocessing createFeaturePreprocessing() {
        return new FeaturePreprocessing(
                ((CountTransformationOption) this.countTransformationSetting.get()).getTransformation(),
                ((ContinuousTransformationOption) this.continuousTransformationSetting.get()).getTransformation(),
                this.maximumNaNFractionSetting.get(),
                this.correlationFilterSetting.get(),
                this.correlationThresholdSetting.get(),
                ((CorrelationMethodOption) this.correlationMethodSetting.get()).getMethod());
    }
    //
    /**
     * Creates a task that clusters the given molecules with the current settings and the selected algorithm, to be run
     * in a background thread: from a fragments or items tab with the fragment fingerprint of the fragmentation of the
     * tab (if switched on), from the molecules or descriptors tab without fragmentation.
     *
     * @param aMoleculeList molecules, at least one
     * @param aFragmentationName name of the fragmentation whose fragment fingerprint is used; null for none
     * @param anIsParallelCalculation true: the descriptors of the molecules are calculated in parallel
     * @return new clustering task, not started
     * @throws NullPointerException if the list or a molecule is null
     * @throws IllegalArgumentException if no molecule is given
     */
    public ClusteringTask createClusteringTask(List<MoleculeDataModel> aMoleculeList, String aFragmentationName, boolean anIsParallelCalculation)
            throws NullPointerException, IllegalArgumentException {
        boolean tmpIsFragmentFingerprintUsed = aFragmentationName != null && this.isFragmentFingerprintUsed();
        return this.createClusteringTask(aMoleculeList, this.createFeatureSources(aFragmentationName, anIsParallelCalculation),
                tmpIsFragmentFingerprintUsed ? aFragmentationName : null);
    }
    //
    /**
     * Creates a task that clusters the given molecules with the given feature sources (e.g. the calculated values of the
     * descriptor table, see {@link de.unijena.cheminf.mortar.model.clustering.feature.MatrixFeatureSource}), the current
     * preprocessing settings and the selected algorithm.
     *
     * @param aMoleculeList molecules, at least one
     * @param aFeatureSourceList feature sources in column order
     * @param aFragmentationName name of the fragmentation whose fragment fingerprint is among the sources, null if none
     *                           (only stored in the run)
     * @return new clustering task, not started
     * @throws NullPointerException if the list, a molecule, the source list or a source is null
     * @throws IllegalArgumentException if no molecule is given
     */
    public ClusteringTask createClusteringTask(List<MoleculeDataModel> aMoleculeList, List<IFeatureSource> aFeatureSourceList,
                                               String aFragmentationName) throws NullPointerException, IllegalArgumentException {
        return new ClusteringTask(aMoleculeList, aFeatureSourceList, this.createFeaturePreprocessing(), this.getSelectedAlgorithm(),
                aFragmentationName);
    }
    //
    /**
     * Creates a task that performs the step "Finer" or "Coarser" from the current result of the given run, to be run in
     * a background thread; the run keeps its algorithm and settings, see {@link ClusteringRun#step}.
     *
     * @param aRun clustering run
     * @param aDirection direction of the step
     * @return new step task, not started
     * @throws NullPointerException if a parameter is null
     */
    public ResolutionStepTask createResolutionStepTask(ClusteringRun aRun, StepDirection aDirection) throws NullPointerException {
        return new ResolutionStepTask(aRun, aDirection);
    }
    //
    /**
     * Creates a task that performs a range scan of the given run, to be run in a background thread; the run keeps its
     * algorithm and settings, see {@link ParameterScan#scanRange} and {@link ParameterScan#getRangeValues}.
     *
     * @param aRun clustering run
     * @param aStart first value of the resolution parameter
     * @param anEnd last value, not smaller than the start
     * @param aStepSize step size, greater than 0
     * @return new scan task, not started
     * @throws NullPointerException if the run is null
     * @throws IllegalArgumentException with a message for the user if the range is not valid for the resolution scale of
     *                                  the run or gives too many values
     */
    public ParameterScanTask<ParameterScan.RangeScanResult> createRangeScanTask(ClusteringRun aRun, double aStart, double anEnd,
                                                                               double aStepSize)
            throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aRun, "Given run is null.");
        return ParameterScanTask.createRangeScan(aRun, ParameterScan.getRangeValues(aRun.getResolutionScale(), aStart, anEnd, aStepSize));
    }
    //
    /**
     * Creates a task that searches the resolution of the given run whose clustering has the given number of clusters,
     * to be run in a background thread; the run keeps its algorithm and settings, see
     * {@link ParameterScan#searchForNumberOfClusters}.
     *
     * @param aRun clustering run
     * @param aTargetNumberOfClusters wanted number of clusters, at least 1
     * @return new scan task, not started
     * @throws NullPointerException if the run is null
     * @throws IllegalArgumentException with a message for the user if the target is smaller than 1
     */
    public ParameterScanTask<ParameterScan.TargetSearchResult> createTargetSearchTask(ClusteringRun aRun, int aTargetNumberOfClusters)
            throws NullPointerException, IllegalArgumentException {
        return ParameterScanTask.createTargetSearch(aRun, aTargetNumberOfClusters);
    }
    //
    /**
     * Returns the available clustering algorithms in display order; their settings are the ones edited in the settings
     * window and persisted.
     *
     * @return unmodifiable list of algorithms
     */
    public List<IClusteringAlgorithm> getAvailableAlgorithms() {
        return List.copyOf(this.algorithmMap.values());
    }
    //
    /**
     * Returns the available algorithm with the given name.
     *
     * @param anAlgorithmName stable name of the algorithm, see {@link IClusteringAlgorithm#getName()}
     * @return algorithm
     * @throws IllegalArgumentException if there is no algorithm with this name
     */
    public IClusteringAlgorithm getAlgorithm(String anAlgorithmName) throws IllegalArgumentException {
        IClusteringAlgorithm tmpAlgorithm = this.algorithmMap.get(anAlgorithmName);
        if (tmpAlgorithm == null) {
            throw new IllegalArgumentException("Unknown clustering algorithm: " + anAlgorithmName);
        }
        return tmpAlgorithm;
    }
    //
    /**
     * Returns the selected algorithm (the instance whose settings are edited, not a copy).
     *
     * @return selected algorithm
     */
    public IClusteringAlgorithm getSelectedAlgorithm() {
        return this.algorithmMap.get(this.selectedAlgorithmNameSetting.get());
    }
    //
    /**
     * Selects the algorithm with the given name.
     *
     * @param anAlgorithmName stable name of the algorithm
     * @throws NullPointerException if the name is null
     * @throws IllegalArgumentException if there is no algorithm with this name
     */
    public void setSelectedAlgorithm(String anAlgorithmName) throws NullPointerException, IllegalArgumentException {
        this.selectedAlgorithmNameSetting.set(anAlgorithmName);
    }
    //
    /**
     * Returns the setting with the name of the selected algorithm (see {@link IClusteringAlgorithm#getName()}); only
     * names of available algorithms can be set.
     *
     * @return selected algorithm setting
     */
    public SimpleStringProperty selectedAlgorithmNameProperty() {
        return this.selectedAlgorithmNameSetting;
    }
    //
    /**
     * Returns the feature settings in persistence order: fragment fingerprint, transformations, feature filter and its
     * advanced part.
     *
     * @return unmodifiable list of settings
     */
    public List<Property<?>> featureSettingsProperties() {
        return Collections.unmodifiableList(this.featureSettings);
    }
    //
    /**
     * Returns the settings of the fragment fingerprint: the switch and the type (count or bit).
     *
     * @return unmodifiable list of settings
     */
    public List<Property<?>> fragmentFingerprintSettingsProperties() {
        return Collections.unmodifiableList(this.fragmentFingerprintSettings);
    }
    //
    /**
     * Returns the settings of the transformations of the count and of the continuous features.
     *
     * @return unmodifiable list of settings
     */
    public List<Property<?>> transformationSettingsProperties() {
        return Collections.unmodifiableList(this.transformationSettings);
    }
    //
    /**
     * Returns the settings of the feature filter shown by default: the correlation filter switch, its threshold and its
     * correlation coefficient.
     *
     * @return unmodifiable list of settings
     */
    public List<Property<?>> featureFilterSettingsProperties() {
        return Collections.unmodifiableList(this.featureFilterSettings);
    }
    //
    /**
     * Returns the advanced settings of the feature filter: the maximum fraction of missing values.
     *
     * @return unmodifiable list of settings
     */
    public List<Property<?>> advancedFeatureFilterSettingsProperties() {
        return Collections.unmodifiableList(this.advancedFeatureFilterSettings);
    }
    //
    /**
     * Returns the settings of the clustering tab: the algorithm choice (see {@link #selectedAlgorithmNameProperty()})
     * and the overview after a clustering (see {@link #openOverviewAfterClusteringProperty()}); the settings of every
     * algorithm are given by the algorithm itself.
     *
     * @return unmodifiable list of settings
     */
    public List<Property<?>> clusteringSettingsProperties() {
        return Collections.unmodifiableList(this.clusteringSettings);
    }
    //
    /**
     * Returns the switch that opens the overview of the cluster representatives after every clustering shown in a
     * clustering tab ("Cluster", "Finer", "Coarser" and a clustering taken over from the parameter scan).
     *
     * @return setting
     */
    public SimpleBooleanProperty openOverviewAfterClusteringProperty() {
        return this.openOverviewAfterClusteringSetting;
    }
    //
    /**
     * Returns whether the overview of the cluster representatives is opened after every clustering shown in a
     * clustering tab.
     *
     * @return true if switched on
     */
    public boolean isOverviewOpenedAfterClustering() {
        return this.openOverviewAfterClusteringSetting.get();
    }
    //
    /**
     * Returns the fragment fingerprint switch setting.
     *
     * @return setting
     */
    public SimpleBooleanProperty fragmentFingerprintProperty() {
        return this.fragmentFingerprintSetting;
    }
    //
    /**
     * Returns the fragment fingerprint type setting, whose values are {@link FragmentFingerprintTypeOption}s.
     *
     * @return setting
     */
    public SimpleIDisplayEnumConstantProperty fragmentFingerprintTypeProperty() {
        return this.fragmentFingerprintTypeSetting;
    }
    //
    /**
     * Returns the count transformation setting, whose values are {@link CountTransformationOption}s.
     *
     * @return setting
     */
    public SimpleIDisplayEnumConstantProperty countTransformationProperty() {
        return this.countTransformationSetting;
    }
    //
    /**
     * Returns the continuous transformation setting, whose values are {@link ContinuousTransformationOption}s.
     *
     * @return setting
     */
    public SimpleIDisplayEnumConstantProperty continuousTransformationProperty() {
        return this.continuousTransformationSetting;
    }
    //
    /**
     * Returns the correlation filter switch setting.
     *
     * @return setting
     */
    public SimpleBooleanProperty correlationFilterProperty() {
        return this.correlationFilterSetting;
    }
    //
    /**
     * Returns the correlation threshold setting, in [0,1].
     *
     * @return setting
     */
    public SimpleDoubleProperty correlationThresholdProperty() {
        return this.correlationThresholdSetting;
    }
    //
    /**
     * Returns the correlation method setting, whose values are {@link CorrelationMethodOption}s.
     *
     * @return setting
     */
    public SimpleIDisplayEnumConstantProperty correlationMethodProperty() {
        return this.correlationMethodSetting;
    }
    //
    /**
     * Returns the maximum NaN fraction setting, in [0,1].
     *
     * @return setting
     */
    public SimpleDoubleProperty maximumNaNFractionProperty() {
        return this.maximumNaNFractionSetting;
    }
    //
    /**
     * Returns whether the fragment fingerprint is used when molecules with a fragmentation are clustered.
     *
     * @return true if the fragment fingerprint is switched on
     */
    public boolean isFragmentFingerprintUsed() {
        return this.fragmentFingerprintSetting.get();
    }
    //
    /**
     * Returns the type of the fragment fingerprint columns, BIT or COUNT.
     *
     * @return feature type
     */
    public FeatureType getFragmentFingerprintType() {
        return ((FragmentFingerprintTypeOption) this.fragmentFingerprintTypeSetting.get()).getFeatureType();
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
    FeatureMatrix calculateFeatures(List<MoleculeDataModel> aMoleculeList, boolean anIsParallelCalculation,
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
    DescriptorMatrixCache getDescriptorMatrixCache() {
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
     * Persists the general settings, the descriptor selection, the user-defined descriptor presets, the feature
     * settings, the selected algorithm and the settings of every algorithm in the settings directory. Failures are
     * logged and shown to the user, as done for the fragmenter settings.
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
     * Reloads the user-defined descriptor presets, the general settings, the descriptor selection, the feature
     * settings, the selected algorithm and the settings of every algorithm, in this order, so that a persisted selection
     * of a user-defined preset can be resolved and the preset is applied before the check boxes are set. If a file is
     * missing or cannot be read, the respective settings keep their values and the problem is logged; entries of
     * unknown settings are ignored, missing entries and entries with invalid values (e.g. the name of an algorithm that
     * no longer exists) leave the respective setting unchanged.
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
     * reloaded: the general settings, the descriptor selection (the preset first), the feature settings, the selected
     * algorithm and the settings of every algorithm.
     *
     * @return file names (without extension) and settings lists
     */
    private SequencedMap<String, List<Property<?>>> getPersistedSettingsMap() {
        SequencedMap<String, List<Property<?>>> tmpMap = new LinkedHashMap<>(8);
        tmpMap.put(ClusteringService.CLUSTERING_SETTINGS_FILE_NAME, this.settings);
        tmpMap.put(ClusteringService.DESCRIPTOR_SELECTION_FILE_NAME, this.descriptorSelection.settingsProperties());
        tmpMap.put(ClusteringService.FEATURE_SETTINGS_FILE_NAME, this.featureSettings);
        tmpMap.put(ClusteringService.SELECTED_ALGORITHM_FILE_NAME, this.clusteringSettings);
        for (IClusteringAlgorithm tmpAlgorithm : this.algorithmMap.values()) {
            tmpMap.put(ClusteringService.ALGORITHM_SETTINGS_FILE_NAME_PREFIX + tmpAlgorithm.getName(), tmpAlgorithm.settingsProperties());
        }
        return tmpMap;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Creates a decimal setting with values in [0,1] that logs an illegal value and shows it to the user, as done for
     * the fragmenter settings.
     *
     * @param aBean bean of the setting
     * @param aName setting name (must be a valid preference name)
     * @param aDefault default value
     * @return new setting
     */
    private static SimpleDoubleProperty createFractionSetting(Object aBean, String aName, double aDefault) {
        return new SimpleDoubleProperty(aBean, aName, aDefault) {
            @Override
            public void set(double newValue) throws IllegalArgumentException {
                if (!(newValue >= 0.0 && newValue <= 1.0)) {
                    IllegalArgumentException tmpException = new IllegalArgumentException(String.format(
                            "%s must be in [0,1] but is %s.", this.getName(), newValue));
                    ClusteringService.LOGGER.log(Level.WARNING, tmpException.toString(), tmpException);
                    GuiUtil.guiExceptionAlert(Message.get("Fragmenter.IllegalSettingValue.Title"),
                            Message.get("Fragmenter.IllegalSettingValue.Header"),
                            tmpException.toString(),
                            tmpException);
                    //re-throws the exception to properly reset the binding
                    throw tmpException;
                }
                super.set(newValue);
            }
        };
    }
    //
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
