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
import de.unijena.cheminf.mortar.model.clustering.TrainTestSplitter;

import javafx.collections.FXCollections;
import javafx.scene.control.ComboBox;
import javafx.scene.control.Label;
import javafx.scene.control.TextField;

/**
 * View of the dialog of the export of a training/test split (File &gt; Export &gt; Train/Test Split), with the common
 * layout of {@link AbstractClusteringExportView}: "Data" and "Clusters"; "Training:test ratio" with a text field (e.g.
 * "80:20", "80" or "0.8") whose tooltip tells the rules of the split; "Training molecules of a cluster" with the combo box
 * of the {@link TrainTestSplitter.SelectionMode}; a grey line with the numbers of training and test molecules and the
 * actual training fraction, or the problem of the input; "Folder", the line of the new folder, "Cancel" and "Export".
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class TrainTestSplitExportView extends AbstractClusteringExportView {
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Text field of the training:test ratio.
     */
    private final TextField ratioTextField;
    /**
     * Combo box of the selection mode of the training molecules of a cluster.
     */
    private final ComboBox<TrainTestSplitter.SelectionMode> selectionModeComboBox;
    /**
     * Line with the numbers of the sets and the actual training fraction, or the problem of the input.
     */
    private final Label hintLabel;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, lays out the view with the default values of the options.
     */
    public TrainTestSplitExportView() {
        super(Message.get("ClusteringSubsetExportView.data.tooltip"), Message.get("ClusteringSubsetExportView.allClusters.tooltip"),
                Message.get("ClusteringSubsetExportView.selectedClusters.tooltip"));
        this.ratioTextField = new TextField(TrainTestSplitter.RATIO_DEFAULT);
        this.ratioTextField.setPromptText(TrainTestSplitter.RATIO_DEFAULT);
        this.ratioTextField.setPrefWidth(GuiDefinitions.GUI_TEXT_FIELD_PREF_WIDTH_VALUE);
        this.ratioTextField.setMaxWidth(GuiDefinitions.GUI_TEXT_FIELD_PREF_WIDTH_VALUE);
        this.ratioTextField.setTooltip(GuiUtil.createTooltip(Message.get("TrainTestSplit.rules.text")));
        this.addRow(Message.get("TrainTestSplitExportView.ratio.text"), this.ratioTextField);
        this.selectionModeComboBox = new ComboBox<>(FXCollections.observableArrayList(TrainTestSplitter.SelectionMode.values()));
        this.selectionModeComboBox.setConverter(AbstractClusteringExportView.createDisplayNameConverter());
        this.selectionModeComboBox.setValue(TrainTestSplitter.SELECTION_MODE_DEFAULT);
        this.selectionModeComboBox.setTooltip(GuiUtil.createTooltip(Message.get("TrainTestSplit.selectionMode.tooltip")));
        this.addRow(Message.get("TrainTestSplitExportView.selectionMode.text"), this.selectionModeComboBox);
        this.hintLabel = AbstractClusteringExportView.createWrappingHintLabel();
        this.hintLabel.setTooltip(GuiUtil.createTooltip(Message.get("TrainTestSplit.rules.text")));
        this.addRow(null, this.hintLabel);
        this.addFolderRowsAndButtons(Message.get("ClusteringSubsetExportView.folder.tooltip"),
                Message.get("ClusteringSubsetExportView.exportButton.tooltip"));
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the text field of the training:test ratio.
     *
     * @return text field
     */
    public TextField getRatioTextField() {
        return this.ratioTextField;
    }
    //
    /**
     * Returns the combo box of the selection mode of the training molecules of a cluster.
     *
     * @return combo box
     */
    public ComboBox<TrainTestSplitter.SelectionMode> getSelectionModeComboBox() {
        return this.selectionModeComboBox;
    }
    //
    /**
     * Returns the line with the numbers of the sets and the actual training fraction, or the problem of the input.
     *
     * @return label
     */
    public Label getHintLabel() {
        return this.hintLabel;
    }
    //</editor-fold>
}
