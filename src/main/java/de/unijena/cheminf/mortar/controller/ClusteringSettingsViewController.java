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

package de.unijena.cheminf.mortar.controller;

import de.unijena.cheminf.mortar.configuration.IConfiguration;
import de.unijena.cheminf.mortar.gui.controls.AdvancedSection;
import de.unijena.cheminf.mortar.gui.controls.ToggleSwitch;
import de.unijena.cheminf.mortar.gui.util.GuiDefinitions;
import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.gui.views.SettingsView;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusteringService;
import de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorPreset;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorSelection;

import javafx.beans.binding.Bindings;
import javafx.beans.binding.BooleanBinding;
import javafx.beans.property.BooleanProperty;
import javafx.beans.property.Property;
import javafx.collections.FXCollections;
import javafx.geometry.HPos;
import javafx.geometry.Insets;
import javafx.geometry.Pos;
import javafx.scene.Node;
import javafx.scene.Scene;
import javafx.scene.control.Alert;
import javafx.scene.control.Button;
import javafx.scene.control.ButtonType;
import javafx.scene.control.ComboBox;
import javafx.scene.control.Label;
import javafx.scene.control.ListCell;
import javafx.scene.control.Separator;
import javafx.scene.control.Tab;
import javafx.scene.control.TextInputDialog;
import javafx.scene.image.Image;
import javafx.scene.layout.ColumnConstraints;
import javafx.scene.layout.GridPane;
import javafx.scene.layout.HBox;
import javafx.scene.layout.Priority;
import javafx.scene.layout.Region;
import javafx.scene.layout.VBox;
import javafx.scene.text.Font;
import javafx.scene.text.FontWeight;
import javafx.stage.Modality;
import javafx.stage.Stage;

import java.io.IOException;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Optional;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Controls a {@link SettingsView} for the clustering settings, in the layout and with the buttons of the other settings
 * windows: the changes take effect immediately, "Apply" closes the window, "Cancel" (and closing the window) restores
 * the values the settings had when the window was opened, "Default" restores the defaults of the selected tab.
 * Saving and deleting an own descriptor preset is the exception: it is written to the settings directory at once and
 * is not undone by "Cancel".
 * <p>
 * The window has three tabs:
 * <ul>
 *     <li>"Descriptors": the fingerprints (circular fingerprint with type, radius and length, MACCS, PubChem), in the
 *     collapsed section "Advanced" the aromaticity model of the descriptor calculation and, last, the descriptor preset
 *     (built-in and own presets) with "Save as..." and "Delete" above one row with a toggle switch per descriptor (a
 *     change of a toggle switches the preset to custom).</li>
 *     <li>"Features": the fragment fingerprint (on/off, type, limits of its dictionary: maximum and minimum share of
 *     the molecules, maximum number of fragments, minimum number of heavy atoms), the transformations of the count
 *     and continuous features, the correlation filter (on/off, threshold, coefficient) and, under "Advanced", the
 *     maximum fraction of missing values.</li>
 *     <li>"Clustering": the algorithm, the switch that opens the overview of the cluster representatives after a
 *     clustering and, under "Advanced", the settings of every available algorithm, each in a section of its own titled
 *     with the display name of the algorithm (an algorithm added to the clustering service appears without a change of
 *     this class).</li>
 * </ul>
 * The descriptor selection, the fingerprint switches and the fragment fingerprint switch define the features of the entry
 * "As in settings" of the feature choice beside "Descriptors" and "Cluster" (see {@link ClusteringFeatureControls});
 * "Apply" after a change of one of them switches both feature choices to "As in settings".
 * "Default" restores only the settings of the selected tab. The settings take effect for the next "Cluster"; a
 * clustering tab keeps the algorithm and preprocessing of its run for "Finer" and "Coarser".
 * Further tabs are added in {@link #openClusteringSettingsView()} via
 * {@link #addSettingsTab(String, Node, List, Runnable)}, with the settings whose values "Cancel" restores and the action
 * of the "Default" button.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringSettingsViewController {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(ClusteringSettingsViewController.class.getName());
    /**
     * Height of a row of a settings grid, as in the {@link SettingsView}.
     */
    private static final double SETTING_ROW_HEIGHT = 50.0;
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Main stage of the application.
     */
    private final Stage mainStage;
    /**
     * Clustering service whose settings are shown.
     */
    private final ClusteringService clusteringService;
    /**
     * Configuration class to read resource file paths from.
     */
    private final IConfiguration configuration;
    /**
     * Values of the shown settings when the window was opened, in the order in which they are restored.
     */
    private final Map<Property<?>, Object> recentValueMap;
    /**
     * Action of the "Default" button per tab.
     */
    private final Map<Tab, Runnable> tabToDefaultActionMap;
    //</editor-fold>
    //
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * Stage of the settings view.
     */
    private Stage clusteringSettingsViewStage;
    /**
     * Settings view.
     */
    private SettingsView settingsView;
    /**
     * Combo box of the descriptor presets.
     */
    private ComboBox<String> presetComboBox;
    /**
     * Grid with one row and toggle switch per descriptor, in the order of
     * {@link DescriptorSelection#descriptorSelectionSettingsProperties()}.
     */
    private GridPane descriptorGrid;
    /**
     * Collapsible section with the aromaticity model.
     */
    private AdvancedSection advancedSection;
    /**
     * Collapsible section of the features tab with the advanced feature filter settings.
     */
    private AdvancedSection featuresAdvancedSection;
    /**
     * Combo box of the clustering algorithm.
     */
    private ComboBox<String> algorithmComboBox;
    /**
     * Collapsible section of the clustering tab with the settings of the algorithms.
     */
    private AdvancedSection clusteringAdvancedSection;
    /**
     * Binding of the disabled state of the button "Delete Preset" to the preset key and the preset list; disposed when
     * the window is hidden.
     */
    private BooleanBinding deletePresetDisabledBinding;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, opens the window.
     *
     * @param aMainStage main stage of the application
     * @param aClusteringService clustering service whose settings are shown
     * @param aConfiguration configuration instance to read resource file paths from
     * @throws NullPointerException if a parameter is null
     */
    public ClusteringSettingsViewController(Stage aMainStage, ClusteringService aClusteringService, IConfiguration aConfiguration)
            throws NullPointerException {
        this.mainStage = Objects.requireNonNull(aMainStage, "Given main stage is null.");
        this.clusteringService = Objects.requireNonNull(aClusteringService, "Given clustering service is null.");
        this.configuration = Objects.requireNonNull(aConfiguration, "Given configuration is null.");
        this.recentValueMap = new LinkedHashMap<>();
        this.tabToDefaultActionMap = new HashMap<>();
        this.openClusteringSettingsView();
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Initialises and opens the settings window.
     */
    private void openClusteringSettingsView() {
        this.settingsView = new SettingsView();
        this.clusteringSettingsViewStage = new Stage();
        Scene tmpScene = new Scene(this.settingsView, GuiDefinitions.GUI_MAIN_VIEW_WIDTH_VALUE, GuiDefinitions.GUI_MAIN_VIEW_HEIGHT_VALUE);
        this.clusteringSettingsViewStage.setScene(tmpScene);
        this.clusteringSettingsViewStage.initModality(Modality.WINDOW_MODAL);
        this.clusteringSettingsViewStage.initOwner(this.mainStage);
        this.clusteringSettingsViewStage.setTitle(Message.get("ClusteringSettingsView.title.text"));
        this.clusteringSettingsViewStage.setMinHeight(GuiDefinitions.GUI_MAIN_VIEW_HEIGHT_VALUE);
        this.clusteringSettingsViewStage.setMinWidth(GuiDefinitions.GUI_MAIN_VIEW_WIDTH_VALUE);
        String tmpIconURL = this.getClass().getClassLoader().getResource(
                this.configuration.getProperty("mortar.imagesFolder")
                        + this.configuration.getProperty("mortar.logo.icon.name")).toExternalForm();
        this.clusteringSettingsViewStage.getIcons().add(new Image(tmpIconURL));
        //descriptors tab: aromaticity model and descriptor selection (the preset first, so that it is restored before the
        // descriptor toggles)
        List<Property<?>> tmpDescriptorTabSettings = new ArrayList<>(this.clusteringService.aromaticitySettingsProperties());
        tmpDescriptorTabSettings.addAll(this.clusteringService.getDescriptorSelection().settingsProperties());
        this.addSettingsTab(Message.get("ClusteringSettingsView.descriptorsTab.title"), this.createDescriptorsTabContent(),
                tmpDescriptorTabSettings, () -> {
                    this.clusteringService.restoreDefaultAromaticitySettings();
                    this.clusteringService.getDescriptorSelection().restoreDefaultSettings();
                });
        //features tab: fragment fingerprint, transformations, feature filter
        this.addSettingsTab(Message.get("ClusteringSettingsView.featuresTab.title"), this.createFeaturesTabContent(),
                new ArrayList<>(this.clusteringService.featureSettingsProperties()), this.clusteringService::restoreDefaultFeatureSettings);
        //clustering tab: the algorithm choice first, then the settings of all algorithms
        List<Property<?>> tmpClusteringTabSettings = new ArrayList<>(this.clusteringService.clusteringSettingsProperties());
        for (IClusteringAlgorithm tmpAlgorithm : this.clusteringService.getAvailableAlgorithms()) {
            tmpClusteringTabSettings.addAll(tmpAlgorithm.settingsProperties());
        }
        this.addSettingsTab(Message.get("ClusteringSettingsView.clusteringTab.title"), this.createClusteringTabContent(),
                tmpClusteringTabSettings, this.clusteringService::restoreDefaultClusteringSettings);
        this.addListener();
        this.clusteringSettingsViewStage.show();
    }
    //
    /**
     * Adds a tab to the settings view and records the values of its settings, so that "Cancel" restores them.
     *
     * @param aTitle title of the tab
     * @param aContent content of the tab
     * @param aSettingList settings shown in the tab, in the order in which their values are restored
     * @param aDefaultAction restores the defaults of the settings of the tab
     * @return the new tab
     */
    private Tab addSettingsTab(String aTitle, Node aContent, List<Property<?>> aSettingList, Runnable aDefaultAction) {
        for (Property<?> tmpSetting : aSettingList) {
            this.recentValueMap.put(tmpSetting, tmpSetting.getValue());
        }
        Tab tmpTab = this.settingsView.addTab(aTitle, aContent);
        this.tabToDefaultActionMap.put(tmpTab, aDefaultAction);
        return tmpTab;
    }
    //
    /**
     * Adds the listeners of the buttons and of the close request.
     */
    private void addListener() {
        //closing the window discards the changes, like the cancel button
        this.clusteringSettingsViewStage.setOnCloseRequest(anEvent -> this.restoreRecentValues());
        //nothing of the closed window stays reachable from the long-lived settings
        this.clusteringSettingsViewStage.setOnHidden(anEvent -> this.removeListenersFromSettings());
        this.settingsView.getApplyButton().setOnAction(anEvent -> {
            //what was just set is what the bar uses
            if (this.isFeatureSelectionChanged()) {
                this.clusteringService.useSettingsForFeatureChoices();
            }
            this.clusteringSettingsViewStage.close();
        });
        this.settingsView.getCancelButton().setOnAction(anEvent -> {
            this.restoreRecentValues();
            this.clusteringSettingsViewStage.close();
        });
        this.settingsView.getDefaultButton().setOnAction(anEvent -> {
            Runnable tmpDefaultAction = this.tabToDefaultActionMap.get(this.settingsView.getSelectionModel().getSelectedItem());
            if (tmpDefaultAction != null) {
                tmpDefaultAction.run();
            }
        });
    }
    //
    /**
     * Returns whether the features of "As in settings" were changed since the window was opened: the descriptor preset,
     * a descriptor switch, a fingerprint switch (circular, MACCS, PubChem) or the switch of the fragment fingerprint.
     *
     * @return true if one of these settings has another value than when the window was opened
     */
    private boolean isFeatureSelectionChanged() {
        DescriptorSelection tmpSelection = this.clusteringService.getDescriptorSelection();
        List<Property<?>> tmpSettings = new ArrayList<>(List.of(tmpSelection.descriptorPresetKeyProperty(),
                tmpSelection.circularFingerprintProperty(), tmpSelection.maccsFingerprintProperty(), tmpSelection.pubChemFingerprintProperty(),
                this.clusteringService.fragmentFingerprintProperty()));
        tmpSettings.addAll(tmpSelection.descriptorSelectionSettingsProperties());
        for (Property<?> tmpSetting : tmpSettings) {
            if (!Objects.equals(this.recentValueMap.get(tmpSetting), tmpSetting.getValue())) {
                return true;
            }
        }
        return false;
    }
    //
    /**
     * Removes what the window added to the long-lived settings of the clustering service when it is hidden, so that the
     * closed window can be garbage-collected, does not keep reacting to changes and leaves no listener at the
     * properties: the bidirectional bindings of the descriptor toggle switches, of the preset and of the algorithm
     * combo box, the binding of the button "Delete Preset" and the observation of the preset list by the preset combo
     * box. The other controls created by the {@link SettingsView} (fingerprints, aromaticity model, features, algorithm
     * settings) are bound bidirectionally, which JavaFX does with weak references, as in the other settings windows;
     * they do not keep the window either. The descriptor toggles are unbound nevertheless, because there are many of
     * them and their properties live as long as the application.
     */
    private void removeListenersFromSettings() {
        DescriptorSelection tmpSelection = this.clusteringService.getDescriptorSelection();
        if (this.descriptorGrid != null) {
            //the rows of the grid are in the order of the descriptor settings
            List<Property<?>> tmpDescriptorSettings = tmpSelection.descriptorSelectionSettingsProperties();
            for (Node tmpNode : this.descriptorGrid.getChildren()) {
                if (tmpNode instanceof ToggleSwitch tmpToggle) {
                    Integer tmpRowIndex = GridPane.getRowIndex(tmpToggle);
                    tmpToggle.getSwitchStateProperty().unbindBidirectional(
                            (BooleanProperty) tmpDescriptorSettings.get(tmpRowIndex == null ? 0 : tmpRowIndex));
                }
            }
        }
        if (this.presetComboBox != null) {
            this.presetComboBox.valueProperty().unbindBidirectional(tmpSelection.descriptorPresetKeyProperty());
            //the combo box observes the long-lived preset list
            this.presetComboBox.setItems(FXCollections.observableArrayList());
        }
        if (this.deletePresetDisabledBinding != null) {
            this.deletePresetDisabledBinding.dispose();
            this.deletePresetDisabledBinding = null;
        }
        if (this.algorithmComboBox != null) {
            this.algorithmComboBox.valueProperty().unbindBidirectional(this.clusteringService.selectedAlgorithmNameProperty());
        }
    }
    //
    /**
     * Sets all shown settings back to the values they had when the window was opened, in the recorded order.
     */
    @SuppressWarnings({"unchecked", "rawtypes"})
    private void restoreRecentValues() {
        for (Map.Entry<Property<?>, Object> tmpEntry : this.recentValueMap.entrySet()) {
            ((Property) tmpEntry.getKey()).setValue(tmpEntry.getValue());
        }
    }
    //
    /**
     * Creates the content of the descriptors tab: fingerprints, the collapsed section "Advanced" with the aromaticity
     * model and, last because of its length, the section "Descriptors" with the preset and one row with a toggle switch
     * per descriptor.
     *
     * @return content of the tab
     */
    private VBox createDescriptorsTabContent() {
        DescriptorSelection tmpSelection = this.clusteringService.getDescriptorSelection();
        Map<String, String> tmpDisplayNameMap = this.clusteringService.getSettingNameToDisplayNameMap();
        Map<String, String> tmpTooltipMap = this.clusteringService.getSettingNameToTooltipTextMap();
        //<editor-fold desc="preset">
        this.presetComboBox = new ComboBox<>(tmpSelection.getDescriptorPresetKeyList());
        this.presetComboBox.setPrefWidth(GuiDefinitions.GUI_SETTING_COMBO_BOX_PREF_WIDTH_VALUE);
        this.presetComboBox.setMaxWidth(GuiDefinitions.GUI_SETTING_COMBO_BOX_MAX_WIDTH_VALUE);
        this.presetComboBox.setCellFactory(aListView -> this.createPresetListCell());
        this.presetComboBox.setButtonCell(this.createPresetListCell());
        this.presetComboBox.valueProperty().bindBidirectional(tmpSelection.descriptorPresetKeyProperty());
        String tmpPresetSettingName = tmpSelection.descriptorPresetKeyProperty().getName();
        this.presetComboBox.setTooltip(GuiUtil.createTooltip(tmpTooltipMap.get(tmpPresetSettingName)));
        Button tmpSavePresetButton = GuiUtil.getButtonOfStandardSize(Message.get("ClusteringSettingsView.savePresetButton.text"));
        tmpSavePresetButton.setTooltip(GuiUtil.createTooltip(Message.get("ClusteringSettingsView.savePresetButton.tooltip")));
        tmpSavePresetButton.setOnAction(anEvent -> this.askForNameAndSavePreset());
        Button tmpDeletePresetButton = GuiUtil.getButtonOfStandardSize(Message.get("ClusteringSettingsView.deletePresetButton.text"));
        tmpDeletePresetButton.setTooltip(GuiUtil.createTooltip(Message.get("ClusteringSettingsView.deletePresetButton.tooltip")));
        tmpDeletePresetButton.setOnAction(anEvent -> this.confirmAndDeleteSelectedPreset());
        //only own presets can be deleted
        this.deletePresetDisabledBinding = Bindings.createBooleanBinding(() -> {
            DescriptorPreset tmpPreset = tmpSelection.getDescriptorPreset(tmpSelection.descriptorPresetKeyProperty().get());
            return tmpPreset == null || !tmpPreset.isUserDefined();
        }, tmpSelection.descriptorPresetKeyProperty(), tmpSelection.getDescriptorPresetKeyList());
        tmpDeletePresetButton.disableProperty().bind(this.deletePresetDisabledBinding);
        HBox tmpPresetControlBox = new HBox(GuiDefinitions.GUI_SPACING_VALUE, this.presetComboBox, tmpSavePresetButton,
                tmpDeletePresetButton);
        tmpPresetControlBox.setAlignment(Pos.CENTER_RIGHT);
        GridPane tmpPresetGrid = ClusteringSettingsViewController.createSingleRowGrid(tmpDisplayNameMap.get(tmpPresetSettingName),
                tmpTooltipMap.get(tmpPresetSettingName), tmpPresetControlBox);
        //</editor-fold>
        //<editor-fold desc="descriptors: one row with a toggle switch per descriptor">
        //the toggles are unbound again when the window is hidden, see removeListenersFromSettings()
        this.descriptorGrid = this.settingsView.createPropertyGridPane(tmpSelection.descriptorSelectionSettingsProperties(),
                tmpDisplayNameMap, tmpTooltipMap, new HashMap<>());
        //</editor-fold>
        //<editor-fold desc="fingerprints: circular fingerprint with type, radius and length, then MACCS and PubChem">
        List<Property<?>> tmpFingerprintSettings = new ArrayList<>(List.of(tmpSelection.circularFingerprintProperty(),
                tmpSelection.circularFingerprintTypeProperty(), tmpSelection.circularFingerprintRadiusProperty(),
                tmpSelection.circularFingerprintSizeProperty(), tmpSelection.maccsFingerprintProperty(),
                tmpSelection.pubChemFingerprintProperty()));
        GridPane tmpFingerprintGrid = this.settingsView.createPropertyGridPane(tmpFingerprintSettings, tmpDisplayNameMap,
                tmpTooltipMap, new HashMap<>());
        //</editor-fold>
        //<editor-fold desc="advanced: aromaticity model">
        GridPane tmpAromaticityGrid = this.settingsView.createPropertyGridPane(this.clusteringService.aromaticitySettingsProperties(),
                tmpDisplayNameMap, tmpTooltipMap, new HashMap<>());
        VBox tmpAdvancedContent = new VBox(GuiDefinitions.GUI_SPACING_VALUE,
                ClusteringSettingsViewController.createExplanationLabel(Message.get("ClusteringSettingsView.aromaticity.explanation")),
                tmpAromaticityGrid);
        this.advancedSection = new AdvancedSection(tmpAdvancedContent);
        //</editor-fold>
        //the long list of descriptor rows comes last
        VBox tmpContent = new VBox(GuiDefinitions.GUI_SPACING_VALUE,
                ClusteringSettingsViewController.createSectionTitle(Message.get("ClusteringSettingsView.fingerprintSection.title")),
                tmpFingerprintGrid,
                this.advancedSection,
                ClusteringSettingsViewController.createSectionTitle(Message.get("ClusteringSettingsView.descriptorSection.title")),
                ClusteringSettingsViewController.createExplanationLabel(Message.get("ClusteringSettingsView.descriptorSection.explanation")),
                tmpPresetGrid,
                this.descriptorGrid);
        tmpContent.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE));
        return tmpContent;
    }
    //
    /**
     * Creates the content of the features tab: the sections fragment fingerprint, transformation and feature filter,
     * and the collapsed section "Advanced" with the maximum fraction of missing values.
     *
     * @return content of the tab
     */
    private VBox createFeaturesTabContent() {
        Map<String, String> tmpDisplayNameMap = this.clusteringService.getSettingNameToDisplayNameMap();
        Map<String, String> tmpTooltipMap = this.clusteringService.getSettingNameToTooltipTextMap();
        GridPane tmpAdvancedGrid = this.settingsView.createPropertyGridPane(this.clusteringService.advancedFeatureFilterSettingsProperties(),
                tmpDisplayNameMap, tmpTooltipMap, new HashMap<>());
        this.featuresAdvancedSection = new AdvancedSection(new VBox(GuiDefinitions.GUI_SPACING_VALUE,
                ClusteringSettingsViewController.createExplanationLabel(Message.get("ClusteringSettingsView.featuresAdvanced.explanation")),
                tmpAdvancedGrid));
        VBox tmpContent = new VBox(GuiDefinitions.GUI_SPACING_VALUE,
                ClusteringSettingsViewController.createExplanationLabel(Message.get("ClusteringSettingsView.nextClustering.explanation")),
                ClusteringSettingsViewController.createSectionTitle(Message.get("ClusteringSettingsView.fragmentFingerprintSection.title")),
                ClusteringSettingsViewController.createExplanationLabel(Message.get("ClusteringSettingsView.fragmentFingerprintSection.explanation")),
                this.settingsView.createPropertyGridPane(this.clusteringService.fragmentFingerprintSettingsProperties(),
                        tmpDisplayNameMap, tmpTooltipMap, new HashMap<>()),
                ClusteringSettingsViewController.createSectionTitle(Message.get("ClusteringSettingsView.transformationSection.title")),
                ClusteringSettingsViewController.createExplanationLabel(Message.get("ClusteringSettingsView.transformationSection.explanation")),
                this.settingsView.createPropertyGridPane(this.clusteringService.transformationSettingsProperties(),
                        tmpDisplayNameMap, tmpTooltipMap, new HashMap<>()),
                ClusteringSettingsViewController.createSectionTitle(Message.get("ClusteringSettingsView.featureFilterSection.title")),
                ClusteringSettingsViewController.createExplanationLabel(Message.get("ClusteringSettingsView.featureFilterSection.explanation")),
                this.settingsView.createPropertyGridPane(this.clusteringService.featureFilterSettingsProperties(),
                        tmpDisplayNameMap, tmpTooltipMap, new HashMap<>()),
                this.featuresAdvancedSection);
        tmpContent.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE));
        return tmpContent;
    }
    //
    /**
     * Creates the content of the clustering tab: the algorithm, the section "Result" with the switch that opens the
     * overview of the cluster representatives after a clustering, and the collapsed section "Advanced" with the settings
     * of every available algorithm, each in a section titled with the display name of the algorithm.
     *
     * @return content of the tab
     */
    private VBox createClusteringTabContent() {
        String tmpAlgorithmSettingName = this.clusteringService.selectedAlgorithmNameProperty().getName();
        Map<String, String> tmpAlgorithmDisplayNameMap = new HashMap<>();
        List<String> tmpAlgorithmNames = new ArrayList<>();
        List<Node> tmpAdvancedNodes = new ArrayList<>();
        tmpAdvancedNodes.add(ClusteringSettingsViewController.createExplanationLabel(Message.get("ClusteringSettingsView.algorithmSettings.explanation")));
        for (IClusteringAlgorithm tmpAlgorithm : this.clusteringService.getAvailableAlgorithms()) {
            tmpAlgorithmNames.add(tmpAlgorithm.getName());
            tmpAlgorithmDisplayNameMap.put(tmpAlgorithm.getName(), tmpAlgorithm.getDisplayName());
            tmpAdvancedNodes.add(ClusteringSettingsViewController.createSectionTitle(tmpAlgorithm.getDisplayName()));
            tmpAdvancedNodes.add(this.settingsView.createPropertyGridPane(tmpAlgorithm.settingsProperties(),
                    tmpAlgorithm.getSettingNameToDisplayNameMap(), tmpAlgorithm.getSettingNameToTooltipTextMap(), new HashMap<>()));
        }
        this.algorithmComboBox = new ComboBox<>(FXCollections.observableArrayList(tmpAlgorithmNames));
        this.algorithmComboBox.setPrefWidth(GuiDefinitions.GUI_SETTING_COMBO_BOX_PREF_WIDTH_VALUE);
        this.algorithmComboBox.setMaxWidth(GuiDefinitions.GUI_SETTING_COMBO_BOX_MAX_WIDTH_VALUE);
        this.algorithmComboBox.setCellFactory(aListView -> ClusteringSettingsViewController.createDisplayNameListCell(tmpAlgorithmDisplayNameMap));
        this.algorithmComboBox.setButtonCell(ClusteringSettingsViewController.createDisplayNameListCell(tmpAlgorithmDisplayNameMap));
        this.algorithmComboBox.valueProperty().bindBidirectional(this.clusteringService.selectedAlgorithmNameProperty());
        this.algorithmComboBox.setTooltip(GuiUtil.createTooltip(this.clusteringService.getSettingNameToTooltipTextMap().get(tmpAlgorithmSettingName)));
        GridPane tmpAlgorithmGrid = ClusteringSettingsViewController.createSingleRowGrid(
                this.clusteringService.getSettingNameToDisplayNameMap().get(tmpAlgorithmSettingName),
                this.clusteringService.getSettingNameToTooltipTextMap().get(tmpAlgorithmSettingName), this.algorithmComboBox);
        VBox tmpAdvancedContent = new VBox(GuiDefinitions.GUI_SPACING_VALUE);
        tmpAdvancedContent.getChildren().addAll(tmpAdvancedNodes);
        this.clusteringAdvancedSection = new AdvancedSection(tmpAdvancedContent);
        //bound bidirectionally by the settings view, like the other toggle switches
        GridPane tmpResultGrid = this.settingsView.createPropertyGridPane(List.<Property<?>>of(this.clusteringService.openOverviewAfterClusteringProperty()),
                this.clusteringService.getSettingNameToDisplayNameMap(), this.clusteringService.getSettingNameToTooltipTextMap(), new HashMap<>());
        VBox tmpContent = new VBox(GuiDefinitions.GUI_SPACING_VALUE,
                ClusteringSettingsViewController.createExplanationLabel(Message.get("ClusteringSettingsView.nextClustering.explanation")),
                ClusteringSettingsViewController.createSectionTitle(Message.get("ClusteringSettingsView.algorithmSection.title")),
                ClusteringSettingsViewController.createExplanationLabel(Message.get("ClusteringSettingsView.algorithmSection.explanation")),
                tmpAlgorithmGrid,
                ClusteringSettingsViewController.createSectionTitle(Message.get("ClusteringSettingsView.resultSection.title")),
                tmpResultGrid,
                this.clusteringAdvancedSection);
        tmpContent.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE));
        return tmpContent;
    }
    //
    /**
     * Creates a cell of the preset combo box that shows the display name of a preset key and its tooltip.
     *
     * @return list cell
     */
    private ListCell<String> createPresetListCell() {
        return new ListCell<>() {
            @Override
            protected void updateItem(String aKey, boolean anIsEmpty) {
                super.updateItem(aKey, anIsEmpty);
                if (anIsEmpty || aKey == null) {
                    this.setText(null);
                    this.setTooltip(null);
                    return;
                }
                DescriptorSelection tmpSelection = ClusteringSettingsViewController.this.clusteringService.getDescriptorSelection();
                this.setText(tmpSelection.getDescriptorPresetDisplayName(aKey));
                this.setTooltip(GuiUtil.createTooltip(tmpSelection.getDescriptorPresetTooltipText(aKey)));
            }
        };
    }
    //
    /**
     * Asks for a name and saves the switched-on descriptors as own preset under this name, see
     * {@link #saveDescriptorSelectionAsPreset(String)}.
     */
    private void askForNameAndSavePreset() {
        TextInputDialog tmpDialog = new TextInputDialog(this.clusteringService.getDescriptorSelection().getProposedUserPresetName());
        tmpDialog.initOwner(this.clusteringSettingsViewStage);
        tmpDialog.setTitle(Message.get("ClusteringSettingsView.savePresetDialog.title"));
        tmpDialog.setHeaderText(Message.get("ClusteringSettingsView.savePresetDialog.header"));
        tmpDialog.setContentText(Message.get("ClusteringSettingsView.savePresetDialog.content"));
        Optional<String> tmpName = tmpDialog.showAndWait();
        tmpName.ifPresent(this::saveDescriptorSelectionAsPreset);
    }
    //
    /**
     * Saves the switched-on descriptors as own preset with the given name and selects it; an own preset with the same
     * name (ignoring case) is replaced. An invalid name is rejected with a message.
     *
     * @param aName preset name
     * @return true if the preset was saved
     */
    private boolean saveDescriptorSelectionAsPreset(String aName) {
        if (!DescriptorSelection.isValidUserPresetName(aName)) {
            GuiUtil.guiMessageAlert(Alert.AlertType.WARNING, Message.get("ClusteringSettingsView.presetError.title"),
                    Message.get("ClusteringSettingsView.invalidPresetName.header"),
                    Message.get("DescriptorSelection.userPreset.invalidName"));
            return false;
        }
        try {
            this.clusteringService.getDescriptorSelection().saveCurrentDescriptorSelectionAsPreset(aName);
            return true;
        } catch (IllegalArgumentException | IOException anException) {
            //an IOException means that the preset is saved for this session but could not be written
            ClusteringSettingsViewController.LOGGER.log(Level.WARNING, anException.toString(), anException);
            GuiUtil.guiExceptionAlert(Message.get("ClusteringSettingsView.presetError.title"),
                    Message.get("ClusteringSettingsView.presetError.header"), anException.getMessage(), anException);
            return anException instanceof IOException;
        }
    }
    //
    /**
     * Asks for confirmation and deletes the selected own preset, see {@link #deleteUserPreset(String)}.
     */
    private void confirmAndDeleteSelectedPreset() {
        String tmpKey = this.presetComboBox.getValue();
        DescriptorPreset tmpPreset = this.clusteringService.getDescriptorSelection().getDescriptorPreset(tmpKey);
        if (tmpPreset == null || !tmpPreset.isUserDefined()) {
            return;
        }
        ButtonType tmpAnswer = GuiUtil.guiConfirmationAlert(Message.get("ClusteringSettingsView.deletePresetDialog.title"),
                String.format(Message.get("ClusteringSettingsView.deletePresetDialog.header"), tmpPreset.displayName()),
                Message.get("ClusteringSettingsView.deletePresetDialog.content"));
        if (tmpAnswer == ButtonType.OK) {
            this.deleteUserPreset(tmpKey);
        }
    }
    //
    /**
     * Deletes the own preset with the given key; if it was selected, the selection becomes custom and the toggles
     * are kept.
     *
     * @param aKey key of an own preset
     * @return true if the preset was deleted
     */
    private boolean deleteUserPreset(String aKey) {
        try {
            this.clusteringService.getDescriptorSelection().deleteUserDescriptorPreset(aKey);
            return true;
        } catch (IllegalArgumentException | IOException anException) {
            ClusteringSettingsViewController.LOGGER.log(Level.WARNING, anException.toString(), anException);
            GuiUtil.guiExceptionAlert(Message.get("ClusteringSettingsView.presetError.title"),
                    Message.get("ClusteringSettingsView.presetError.header"), anException.getMessage(), anException);
            return anException instanceof IOException;
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Creates the title of a section of a tab: a bold label above a separator.
     *
     * @param aTitle title text
     * @return box with title and separator
     */
    private static VBox createSectionTitle(String aTitle) {
        Label tmpTitleLabel = new Label(aTitle);
        tmpTitleLabel.setFont(Font.font(Font.getDefault().getFamily(), FontWeight.BOLD, Font.getDefault().getSize()));
        VBox tmpBox = new VBox(GuiDefinitions.GUI_SPACING_VALUE, tmpTitleLabel, new Separator());
        tmpBox.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE, 0.0, 0.0, 0.0));
        return tmpBox;
    }
    //
    /**
     * Creates a list cell that shows the display name of a key from the given map, or the key itself if it has none.
     *
     * @param aDisplayNameMap map of keys to display names
     * @return list cell
     */
    private static ListCell<String> createDisplayNameListCell(Map<String, String> aDisplayNameMap) {
        return new ListCell<>() {
            @Override
            protected void updateItem(String aKey, boolean anIsEmpty) {
                super.updateItem(aKey, anIsEmpty);
                this.setText(anIsEmpty || aKey == null ? null : aDisplayNameMap.getOrDefault(aKey, aKey));
            }
        };
    }
    //
    /**
     * Creates a wrapped explanation of a section.
     *
     * @param aText explanation text
     * @return label
     */
    private static Label createExplanationLabel(String aText) {
        Label tmpLabel = new Label(aText);
        tmpLabel.setWrapText(true);
        tmpLabel.setPadding(new Insets(0.0, GuiDefinitions.GUI_INSETS_VALUE, 0.0, GuiDefinitions.GUI_INSETS_VALUE));
        return tmpLabel;
    }
    //
    /**
     * Creates a grid with one settings row in the look of the rows of the {@link SettingsView}: the name of the
     * setting with its tooltip on the left, the given control on the right.
     *
     * @param aDisplayName name of the setting
     * @param aTooltipText tooltip of the setting
     * @param aControl control of the setting
     * @return grid pane
     */
    private static GridPane createSingleRowGrid(String aDisplayName, String aTooltipText, Node aControl) {
        GridPane tmpGridPane = new GridPane();
        tmpGridPane.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE));
        ColumnConstraints tmpNameColumn = new ColumnConstraints();
        tmpNameColumn.setHalignment(HPos.LEFT);
        tmpNameColumn.setHgrow(Priority.ALWAYS);
        ColumnConstraints tmpControlColumn = new ColumnConstraints();
        tmpControlColumn.setHalignment(HPos.RIGHT);
        tmpControlColumn.setHgrow(Priority.NEVER);
        tmpGridPane.getColumnConstraints().addAll(tmpNameColumn, tmpControlColumn);
        Region tmpBackgroundRegion = new Region();
        tmpBackgroundRegion.setPrefHeight(ClusteringSettingsViewController.SETTING_ROW_HEIGHT);
        tmpBackgroundRegion.setStyle(SettingsView.EVEN_ROW_COLOR);
        tmpGridPane.add(tmpBackgroundRegion, 0, 0, 2, 1);
        Label tmpNameLabel = new Label(aDisplayName);
        tmpNameLabel.setTooltip(GuiUtil.createTooltip(aTooltipText));
        tmpGridPane.add(tmpNameLabel, 0, 0);
        GridPane.setMargin(tmpNameLabel, new Insets(GuiDefinitions.GUI_INSETS_VALUE));
        tmpGridPane.add(aControl, 1, 0);
        GridPane.setMargin(aControl, new Insets(GuiDefinitions.GUI_INSETS_VALUE));
        tmpGridPane.setMinHeight(ClusteringSettingsViewController.SETTING_ROW_HEIGHT);
        return tmpGridPane;
    }
    //</editor-fold>
}
