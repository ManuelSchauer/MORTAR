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

package de.unijena.cheminf.mortar.gui.views;

import de.unijena.cheminf.mortar.gui.util.GuiDefinitions;
import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.DiverseSubsetSelector;

import javafx.collections.FXCollections;
import javafx.scene.control.CheckBox;
import javafx.scene.control.ComboBox;
import javafx.scene.control.Label;
import javafx.scene.control.TextField;
import javafx.scene.control.TextFormatter;

/**
 * View of the dialog of the export of a diverse subset (File &gt; Export &gt; Diverse Subset), with the common layout of
 * {@link AbstractClusteringExportView}: "Data" and "Clusters"; "Molecules per cluster" with a text field for a whole
 * number; "Selection within a cluster" with the combo box of the {@link DiverseSubsetSelector.SelectionMode}; the check
 * box "Include the not clusterable molecules"; a grey line with the number of selected molecules and the files, or the
 * problem of the input; "Folder", the line of the new folder, "Cancel" and "Export".
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class DiverseSubsetExportView extends AbstractClusteringExportView {
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Text field of the number of molecules per cluster.
     */
    private final TextField numberPerClusterTextField;
    /**
     * Combo box of the selection mode within a cluster.
     */
    private final ComboBox<DiverseSubsetSelector.SelectionMode> selectionModeComboBox;
    /**
     * Check box that adds the not clusterable molecules.
     */
    private final CheckBox unclusteredCheckBox;
    /**
     * Line with the number of selected molecules and the files, or the problem of the input.
     */
    private final Label hintLabel;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, lays out the view with the default values of the options.
     */
    public DiverseSubsetExportView() {
        super(Message.get("ClusteringSubsetExportView.data.tooltip"), Message.get("ClusteringSubsetExportView.allClusters.tooltip"),
                Message.get("ClusteringSubsetExportView.selectedClusters.tooltip"));
        this.numberPerClusterTextField = new TextField(Integer.toString(DiverseSubsetSelector.NUMBER_PER_CLUSTER_DEFAULT));
        this.numberPerClusterTextField.setTextFormatter(new TextFormatter<>(GuiUtil.getPositiveIntegerFilter(false)));
        this.numberPerClusterTextField.setPrefWidth(GuiDefinitions.GUI_TEXT_FIELD_PREF_WIDTH_VALUE);
        this.numberPerClusterTextField.setMaxWidth(GuiDefinitions.GUI_TEXT_FIELD_PREF_WIDTH_VALUE);
        this.numberPerClusterTextField.setTooltip(GuiUtil.createTooltip(Message.get("DiverseSubsetExportView.numberPerCluster.tooltip")));
        this.addRow(Message.get("DiverseSubsetExportView.numberPerCluster.text"), this.numberPerClusterTextField);
        this.selectionModeComboBox = new ComboBox<>(FXCollections.observableArrayList(DiverseSubsetSelector.SelectionMode.values()));
        this.selectionModeComboBox.setConverter(AbstractClusteringExportView.createDisplayNameConverter());
        this.selectionModeComboBox.setValue(DiverseSubsetSelector.SELECTION_MODE_DEFAULT);
        this.selectionModeComboBox.setTooltip(GuiUtil.createTooltip(Message.get("DiverseSubset.selectionMode.tooltip")));
        this.addRow(Message.get("DiverseSubsetExportView.selectionMode.text"), this.selectionModeComboBox);
        this.unclusteredCheckBox = new CheckBox(Message.get("DiverseSubsetExportView.unclustered.text"));
        this.unclusteredCheckBox.setTooltip(GuiUtil.createTooltip(Message.get("DiverseSubsetExportView.unclustered.tooltip")));
        this.addRow(null, this.unclusteredCheckBox);
        this.hintLabel = AbstractClusteringExportView.createWrappingHintLabel();
        this.addRow(null, this.hintLabel);
        this.addFolderRowsAndButtons(Message.get("ClusteringSubsetExportView.folder.tooltip"),
                Message.get("ClusteringSubsetExportView.exportButton.tooltip"));
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the text field of the number of molecules per cluster.
     *
     * @return text field
     */
    public TextField getNumberPerClusterTextField() {
        return this.numberPerClusterTextField;
    }
    //
    /**
     * Returns the combo box of the selection mode within a cluster.
     *
     * @return combo box
     */
    public ComboBox<DiverseSubsetSelector.SelectionMode> getSelectionModeComboBox() {
        return this.selectionModeComboBox;
    }
    //
    /**
     * Returns the check box that adds the not clusterable molecules.
     *
     * @return check box
     */
    public CheckBox getUnclusteredCheckBox() {
        return this.unclusteredCheckBox;
    }
    //
    /**
     * Returns the line with the number of selected molecules and the files, or the problem of the input.
     *
     * @return label
     */
    public Label getHintLabel() {
        return this.hintLabel;
    }
    //</editor-fold>
}
