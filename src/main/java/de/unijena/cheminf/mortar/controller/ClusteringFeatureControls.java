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

import de.unijena.cheminf.mortar.gui.util.GuiDefinitions;
import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusteringService;
import de.unijena.cheminf.mortar.model.clustering.feature.CircularFingerprintRadiusOption;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorPreset;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorSelection;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureChoice;
import de.unijena.cheminf.mortar.model.clustering.feature.FragmentFingerprintSource;

import javafx.beans.InvalidationListener;
import javafx.beans.Observable;
import javafx.beans.WeakInvalidationListener;
import javafx.beans.binding.Bindings;
import javafx.beans.binding.BooleanBinding;
import javafx.beans.value.ObservableBooleanValue;
import javafx.scene.Node;
import javafx.scene.control.Button;
import javafx.scene.control.ComboBox;
import javafx.scene.control.ListCell;
import javafx.scene.control.Separator;
import javafx.scene.control.Tooltip;
import javafx.scene.layout.StackPane;

import java.util.ArrayList;
import java.util.List;
import java.util.Objects;
import java.util.function.Supplier;

/**
 * Creates the combo box "feature choice" of the bar of the molecules tab and of the fragments and items tabs, with which
 * the features of a descriptor calculation or a clustering are chosen without opening the clustering settings window
 * (see {@link FeatureChoice}): one descriptor preset (the built-in presets except "None", then the own presets), one
 * fingerprint (in a fragments or items tab the fragment fingerprint first), or "As in settings", the groups separated
 * by a separator, also the built-in presets from the own presets. The molecules tab and the fragments and items tabs have one stored choice each (see
 * {@link ClusteringService#featureChoiceProperty(boolean)}), so combo boxes of the same kind show the same choice. The
 * combo boxes observe the long-lived settings with weak listeners, so that a removed tab with its combo box can be
 * garbage-collected.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
final class ClusteringFeatureControls {
    //<editor-fold desc="Class FeatureChoiceComboBox" defaultstate="collapsed">
    /**
     * Combo box of the feature choice of the molecules tab or of the fragments and items tabs; its items are the keys of
     * the choices (see {@link FeatureChoice#key()}) and the keys of the separators.
     */
    static final class FeatureChoiceComboBox extends ComboBox<String> {
        /**
         * Creates the display names and tooltips of the entries.
         */
        private final ClusteringFeatureControls controls;
        /**
         * True for the fragments and items tabs.
         */
        private final boolean isFragmentation;
        /**
         * Updates the combo box from the settings; held here, because the settings only hold it weakly.
         */
        private final InvalidationListener settingsListener;
        /**
         * True while the combo box is updated from the settings, so that the update is not taken as a choice.
         */
        private boolean isUpdating;
        //
        /**
         * Constructor.
         *
         * @param aControls creates the display names and tooltips of the entries
         * @param anIsFragmentation true for the fragments and items tabs
         */
        FeatureChoiceComboBox(ClusteringFeatureControls aControls, boolean anIsFragmentation) {
            this.controls = aControls;
            this.isFragmentation = anIsFragmentation;
            this.isUpdating = false;
            //fixed width, so that the bar ends left of the navigation at the minimum window width; a long own preset
            // name is cut with an ellipsis, the tooltip names it in full
            this.setMinWidth(ClusteringFeatureControls.COMBO_BOX_WIDTH);
            this.setPrefWidth(ClusteringFeatureControls.COMBO_BOX_WIDTH);
            this.setMaxWidth(ClusteringFeatureControls.COMBO_BOX_WIDTH);
            //all entries without scrolling, unless there are many own presets
            this.setVisibleRowCount(ClusteringFeatureControls.VISIBLE_ROW_COUNT);
            this.setCellFactory(aListView -> this.createCell(true));
            this.setButtonCell(this.createCell(false));
            Tooltip tmpTooltip = GuiUtil.createTooltip("");
            tmpTooltip.setOnShowing(anEvent -> {
                FeatureChoice tmpChoice = FeatureChoice.fromKey(this.getValue());
                tmpTooltip.setText(tmpChoice == null ? Message.get("ClusteringFeatureControls.comboBox.tooltip")
                        : String.format(Message.get("ClusteringFeatureControls.comboBox.chosen.tooltip"),
                        this.controls.getDisplayName(tmpChoice), this.controls.getTooltipText(tmpChoice, this.isFragmentation)));
            });
            this.setTooltip(tmpTooltip);
            ClusteringService tmpService = aControls.clusteringService;
            this.settingsListener = anObservable -> this.update();
            WeakInvalidationListener tmpWeakListener = new WeakInvalidationListener(this.settingsListener);
            tmpService.featureChoiceProperty(anIsFragmentation).addListener(tmpWeakListener);
            tmpService.getDescriptorSelection().getDescriptorPresetKeyList().addListener(tmpWeakListener);
            this.valueProperty().addListener((anObservable, anOldValue, aNewValue) -> {
                if (this.isUpdating) {
                    return;
                }
                if (aNewValue == null || aNewValue.startsWith(ClusteringFeatureControls.SEPARATOR_KEY_PREFIX)) {
                    //a separator is no choice, e.g. reached with the arrow keys
                    this.update();
                    return;
                }
                tmpService.featureChoiceProperty(this.isFragmentation).set(aNewValue);
            });
            this.update();
        }
        //
        /**
         * Sets the entries and the value from the settings.
         */
        void update() {
            this.isUpdating = true;
            try {
                List<String> tmpItems = this.controls.createItemKeys(this.isFragmentation);
                if (!tmpItems.equals(this.getItems())) {
                    this.getItems().setAll(tmpItems);
                }
                this.setValue(this.controls.clusteringService.getFeatureChoice(this.isFragmentation).key());
            } finally {
                this.isUpdating = false;
            }
        }
        //
        /**
         * Creates a cell that shows the display name of an entry (with its tooltip in the list) or a separator.
         *
         * @param anIsWithTooltip true for the cells of the list, false for the button cell
         * @return list cell
         */
        private ListCell<String> createCell(boolean anIsWithTooltip) {
            return new ListCell<>() {
                @Override
                protected void updateItem(String aKey, boolean anIsEmpty) {
                    super.updateItem(aKey, anIsEmpty);
                    this.setGraphic(null);
                    this.setDisable(false);
                    this.setTooltip(null);
                    if (anIsEmpty || aKey == null) {
                        this.setText(null);
                        return;
                    }
                    if (aKey.startsWith(ClusteringFeatureControls.SEPARATOR_KEY_PREFIX)) {
                        this.setText(null);
                        Separator tmpSeparator = new Separator();
                        tmpSeparator.setPrefWidth(ClusteringFeatureControls.COMBO_BOX_WIDTH - 20.0);
                        this.setGraphic(tmpSeparator);
                        this.setDisable(true);
                        return;
                    }
                    FeatureChoice tmpChoice = FeatureChoice.fromKey(aKey);
                    this.setText(FeatureChoiceComboBox.this.controls.getDisplayName(tmpChoice));
                    if (anIsWithTooltip) {
                        Tooltip tmpTooltip = GuiUtil.createTooltip("");
                        //the settings can change while the cell exists
                        tmpTooltip.setOnShowing(anEvent -> tmpTooltip.setText(FeatureChoiceComboBox.this.controls.getTooltipText(tmpChoice,
                                FeatureChoiceComboBox.this.isFragmentation)));
                        this.setTooltip(tmpTooltip);
                    }
                }
            };
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private static final class constants" defaultstate="collapsed">
    /**
     * Width of the combo box: two buttons and the spacing between them, so that it ends with the second button of the
     * row above it, and so that combo box, action button and "Cancel" end left of the centred navigation at the minimum
     * window width of 1024 pixels.
     */
    static final double COMBO_BOX_WIDTH = GuiDefinitions.GUI_BUTTON_WIDTH_VALUE * 2 + GuiDefinitions.GUI_SPACING_VALUE;
    /**
     * Number of entries the opened combo box shows without scrolling.
     */
    static final int VISIBLE_ROW_COUNT = 20;
    /**
     * Beginning of the item keys of the separators of the combo box.
     */
    static final String SEPARATOR_KEY_PREFIX = "SEPARATOR:";
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Clustering service whose settings are shown and changed.
     */
    private final ClusteringService clusteringService;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor.
     *
     * @param aClusteringService clustering service whose settings are shown and changed
     * @throws NullPointerException if the service is null
     */
    ClusteringFeatureControls(ClusteringService aClusteringService) throws NullPointerException {
        this.clusteringService = Objects.requireNonNull(aClusteringService, "Given clustering service is null.");
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private methods" defaultstate="collapsed">
    /**
     * Creates the combo box of the feature choice.
     *
     * @param anIsFragmentation true for a fragments or items tab, false for the molecules tab
     * @param aDisabledCondition disables the combo box while true, e.g. while a job runs
     * @return new combo box
     */
    FeatureChoiceComboBox createFeatureChoiceComboBox(boolean anIsFragmentation, ObservableBooleanValue aDisabledCondition) {
        FeatureChoiceComboBox tmpComboBox = new FeatureChoiceComboBox(this, anIsFragmentation);
        tmpComboBox.disableProperty().bind(aDisabledCondition);
        return tmpComboBox;
    }
    //
    /**
     * Creates a binding that is true while the feature choice of the molecules tab or of the fragments and items tabs
     * gives no feature ("As in settings" with nothing switched on).
     *
     * @param anIsFragmentation true for the fragments and items tabs
     * @return binding
     */
    BooleanBinding createNoFeatureBinding(boolean anIsFragmentation) {
        DescriptorSelection tmpSelection = this.clusteringService.getDescriptorSelection();
        List<Observable> tmpDependencies = new ArrayList<>(List.of(this.clusteringService.featureChoiceProperty(anIsFragmentation),
                tmpSelection.descriptorPresetKeyProperty(), tmpSelection.getDescriptorPresetKeyList(),
                tmpSelection.circularFingerprintProperty(), tmpSelection.maccsFingerprintProperty(), tmpSelection.pubChemFingerprintProperty(),
                this.clusteringService.fragmentFingerprintProperty()));
        tmpDependencies.addAll(tmpSelection.descriptorSelectionSettingsProperties());
        return Bindings.createBooleanBinding(() -> !this.clusteringService.hasFeatures(this.clusteringService.getFeatureChoice(anIsFragmentation),
                anIsFragmentation), tmpDependencies.toArray(new Observable[0]));
    }
    //
    /**
     * Returns the item keys of the combo box: the built-in presets, a separator, the presets saved by the user (if
     * there are any), a separator, the fingerprints, a separator, "As in settings".
     *
     * @param anIsFragmentation true for the fragments and items tabs
     * @return new list of keys
     */
    List<String> createItemKeys(boolean anIsFragmentation) {
        List<String> tmpKeys = new ArrayList<>();
        int tmpSeparatorCount = 0;
        FeatureChoice.Kind tmpPreviousKind = null;
        boolean tmpIsPreviousUserPreset = false;
        for (FeatureChoice tmpChoice : this.clusteringService.getAvailableFeatureChoices(anIsFragmentation)) {
            boolean tmpIsUserPreset = this.isUserPreset(tmpChoice);
            boolean tmpIsGroupChange = tmpPreviousKind != null && (tmpChoice.kind() == FeatureChoice.Kind.AS_IN_SETTINGS
                    || tmpPreviousKind == FeatureChoice.Kind.PRESET && tmpChoice.kind() != FeatureChoice.Kind.PRESET
                    || tmpIsUserPreset && !tmpIsPreviousUserPreset);
            if (tmpIsGroupChange) {
                tmpSeparatorCount++;
                tmpKeys.add(ClusteringFeatureControls.SEPARATOR_KEY_PREFIX + tmpSeparatorCount);
            }
            tmpKeys.add(tmpChoice.key());
            tmpPreviousKind = tmpChoice.kind();
            tmpIsPreviousUserPreset = tmpIsUserPreset;
        }
        return tmpKeys;
    }
    //
    /**
     * Returns whether the given choice is a preset saved by the user.
     *
     * @param aChoice feature choice
     * @return true for a user-defined preset, false for a built-in preset and every other choice
     */
    boolean isUserPreset(FeatureChoice aChoice) {
        if (aChoice.kind() != FeatureChoice.Kind.PRESET) {
            return false;
        }
        DescriptorPreset tmpPreset = this.clusteringService.getDescriptorSelection().getDescriptorPreset(aChoice.presetKey());
        return tmpPreset != null && tmpPreset.isUserDefined();
    }
    //
    /**
     * Returns the display name of a choice: the name of the preset or of the fingerprint, or "As in settings".
     *
     * @param aChoice feature choice
     * @return display name
     */
    String getDisplayName(FeatureChoice aChoice) {
        return aChoice.kind() == FeatureChoice.Kind.PRESET
                ? this.clusteringService.getDescriptorSelection().getDescriptorPresetDisplayName(aChoice.presetKey())
                : aChoice.kind().getDisplayName();
    }
    //
    /**
     * Returns the tooltip of a choice: the tooltip of the preset; for a fingerprint its current parameters; for "As in
     * settings" what the settings currently give.
     *
     * @param aChoice feature choice
     * @param anIsFragmentation true for the fragments and items tabs
     * @return tooltip text
     */
    String getTooltipText(FeatureChoice aChoice, boolean anIsFragmentation) {
        DescriptorSelection tmpSelection = this.clusteringService.getDescriptorSelection();
        return switch (aChoice.kind()) {
            case PRESET -> tmpSelection.getDescriptorPresetTooltipText(aChoice.presetKey());
            case CIRCULAR_FINGERPRINT -> {
                CircularFingerprintRadiusOption tmpRadius = (CircularFingerprintRadiusOption) tmpSelection.circularFingerprintRadiusProperty().get();
                yield String.format(aChoice.kind().getTooltipText(), tmpSelection.circularFingerprintTypeProperty().get().getDisplayName(),
                        tmpRadius.getDiameter(), tmpRadius.getRadius(), tmpSelection.getCircularFingerprintSize());
            }
            case FRAGMENT_FINGERPRINT -> {
                FragmentFingerprintSource.Limits tmpLimits = this.clusteringService.getFragmentFingerprintLimits();
                yield String.format(aChoice.kind().getTooltipText(), this.clusteringService.fragmentFingerprintTypeProperty().get().getDisplayName(),
                        ClusteringTabController.formatShare(tmpLimits.minimumMoleculeShare()),
                        ClusteringTabController.formatShare(tmpLimits.maximumMoleculeShare()), tmpLimits.maximumNumberOfFragments(),
                        tmpLimits.minimumNumberOfHeavyAtoms());
            }
            case AS_IN_SETTINGS -> String.format(aChoice.kind().getTooltipText(), this.describeSettings(anIsFragmentation));
            case MACCS_FINGERPRINT, PUBCHEM_FINGERPRINT -> aChoice.kind().getTooltipText();
        };
    }
    //
    /**
     * Returns what the settings currently give, e.g. "Core (4) + MACCS keys": the preset (or the number of switched-on
     * descriptors of a custom selection), the switched-on fingerprints and, for the fragments and items tabs, the
     * fragment fingerprint if switched on.
     *
     * @param anIsFragmentation true for the fragments and items tabs
     * @return description
     */
    String describeSettings(boolean anIsFragmentation) {
        DescriptorSelection tmpSelection = this.clusteringService.getDescriptorSelection();
        List<String> tmpParts = new ArrayList<>(5);
        int tmpNumberOfDescriptors = tmpSelection.getSelectedNonFingerprintDescriptors().length;
        if (tmpNumberOfDescriptors > 0) {
            String tmpPresetKey = tmpSelection.descriptorPresetKeyProperty().get();
            tmpParts.add(tmpSelection.getDescriptorPreset(tmpPresetKey) == null
                    ? String.format(Message.get("ClusteringFeatureControls.settings.descriptors"), tmpNumberOfDescriptors)
                    : tmpSelection.getDescriptorPresetDisplayName(tmpPresetKey));
        }
        if (anIsFragmentation && this.clusteringService.isFragmentFingerprintUsed()) {
            tmpParts.add(FeatureChoice.Kind.FRAGMENT_FINGERPRINT.getDisplayName());
        }
        if (tmpSelection.circularFingerprintProperty().get()) {
            tmpParts.add(FeatureChoice.Kind.CIRCULAR_FINGERPRINT.getDisplayName());
        }
        if (tmpSelection.maccsFingerprintProperty().get()) {
            tmpParts.add(FeatureChoice.Kind.MACCS_FINGERPRINT.getDisplayName());
        }
        if (tmpSelection.pubChemFingerprintProperty().get()) {
            tmpParts.add(FeatureChoice.Kind.PUBCHEM_FINGERPRINT.getDisplayName());
        }
        return tmpParts.isEmpty() ? Message.get("ClusteringFeatureControls.settings.nothing") : String.join(" + ", tmpParts);
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private static methods" defaultstate="collapsed">
    /**
     * Wraps the given action button, whose tooltip is given, in a container with the tooltip: a tooltip of a disabled
     * button is not shown, so the container shows the tooltip, which tells while no feature is chosen that a
     * descriptor preset or a fingerprint must be chosen.
     *
     * @param aButton action button
     * @param aTooltipText tooltip while a feature is chosen
     * @param aNoFeatureCondition true while no feature is chosen
     * @return container with the button
     */
    static Node wrapActionButton(Button aButton, String aTooltipText, ObservableBooleanValue aNoFeatureCondition) {
        StackPane tmpWrapper = new StackPane(aButton);
        tmpWrapper.setMaxSize(StackPane.USE_PREF_SIZE, StackPane.USE_PREF_SIZE);
        Tooltip tmpTooltip = GuiUtil.createTooltip(aTooltipText);
        Supplier<String> tmpTextSupplier = () -> aNoFeatureCondition.get()
                ? Message.get("ClusteringFeatureControls.noFeature.tooltip") : aTooltipText;
        tmpTooltip.textProperty().bind(Bindings.createStringBinding(tmpTextSupplier::get, aNoFeatureCondition));
        Tooltip.install(tmpWrapper, tmpTooltip);
        return tmpWrapper;
    }
    //</editor-fold>
}
