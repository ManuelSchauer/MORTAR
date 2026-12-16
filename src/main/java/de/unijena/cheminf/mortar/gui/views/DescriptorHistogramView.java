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

import javafx.geometry.Insets;
import javafx.geometry.Pos;
import javafx.scene.Node;
import javafx.scene.control.Button;
import javafx.scene.control.CheckBox;
import javafx.scene.control.ComboBox;
import javafx.scene.control.Label;
import javafx.scene.control.TextField;
import javafx.scene.layout.BorderPane;
import javafx.scene.layout.GridPane;
import javafx.scene.layout.HBox;
import javafx.scene.layout.Priority;
import javafx.scene.layout.Region;
import javafx.scene.layout.StackPane;
import javafx.scene.layout.VBox;

/**
 * View of the histogram of a molecular descriptor, in the layout of the fragment histogram ({@link HistogramView}): the
 * chart in the centre with a line above it that says what is shown and how to read it (see
 * {@link #getExplanationLabel()}) and a line for the molecules without a value below it, and a bar at the bottom with the
 * controls on the left (descriptor, number of bins and "Apply" in the first row; cluster and "Show all molecules" in
 * the second row, only in the context of a clustering) and "CSV", "PNG" (image of the chart) and "Close" on the right. All buttons
 * have the standard size. The chart is created and set by the controller, see {@link #setChart(Node)}.
 * <p>
 * In the context of a clustering, the first choice is labelled "Show:", since it also offers the profile of the
 * cluster ({@link ClusterProfileView}, set in place of the chart); while the profile is shown, the choice of the
 * fragmentation takes the place of "Show all molecules", see {@link #setProfileControlsShown(boolean)}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class DescriptorHistogramView extends BorderPane {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Width of the first choice and of the cluster choice in the context of a clustering, wide enough for the entry of
     * the profile.
     */
    private static final double PROFILE_COMBO_BOX_WIDTH = 260.0;
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Container of the chart.
     */
    private final StackPane chartContainer;
    /**
     * Line above the chart that says what is shown, what is compared and how to read it.
     */
    private final Label explanationLabel;
    /**
     * Line below the chart, e.g. the number of molecules without a value.
     */
    private final Label infoLabel;
    /**
     * Choice of the descriptor column, by column index.
     */
    private final ComboBox<Integer> descriptorComboBox;
    /**
     * Number of bins of a continuous descriptor.
     */
    private final TextField binsTextField;
    /**
     * Label of the number of bins.
     */
    private final Label binsLabel;
    /**
     * Label of the cluster choice.
     */
    private final Label clusterLabel;
    /**
     * Choice of the cluster, by cluster number.
     */
    private final ComboBox<Integer> clusterComboBox;
    /**
     * Shows all molecules as second series.
     */
    private final CheckBox allMoleculesCheckBox;
    /**
     * Choice of the fragmentation of the profile, by fragmentation name; only shown with the profile.
     */
    private final ComboBox<String> fragmentationComboBox;
    /**
     * Label and choice of the fragmentation of the profile.
     */
    private final HBox fragmentationBox;
    /**
     * Applies the descriptor, the number of bins and the cluster.
     */
    private final Button applyButton;
    /**
     * Exports the bins as CSV.
     */
    private final Button csvButton;
    /**
     * Saves the chart as PNG.
     */
    private final Button pngButton;
    /**
     * Closes the window.
     */
    private final Button closeButton;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, lays out the view.
     *
     * @param anIsClusterChoiceShown true: the second row with the cluster choice and "Show all molecules" is shown (the
     *                               context of a clustering); false: there is one series, all molecules
     */
    public DescriptorHistogramView(boolean anIsClusterChoiceShown) {
        super();
        //centre: explanation line, chart and info line
        this.explanationLabel = new Label();
        this.explanationLabel.setWrapText(true);
        this.explanationLabel.setMinHeight(Region.USE_PREF_SIZE);
        this.chartContainer = new StackPane();
        VBox.setVgrow(this.chartContainer, Priority.ALWAYS);
        this.infoLabel = new Label();
        this.infoLabel.setWrapText(true);
        VBox tmpCenterBox = new VBox(GuiDefinitions.GUI_SPACING_VALUE, this.explanationLabel, this.chartContainer, this.infoLabel);
        tmpCenterBox.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE));
        this.setCenter(tmpCenterBox);
        //bottom left: controls; in the context of a clustering, the first choice also offers the profile
        Label tmpDescriptorLabel = new Label(Message.get(anIsClusterChoiceShown ? "DescriptorHistogramView.showLabel.text"
                : "DescriptorHistogramView.descriptorLabel.text"));
        tmpDescriptorLabel.setTooltip(GuiUtil.createTooltip(Message.get(anIsClusterChoiceShown ? "DescriptorHistogramView.showLabel.tooltip"
                : "DescriptorHistogramView.descriptorLabel.tooltip")));
        this.descriptorComboBox = new ComboBox<>();
        this.descriptorComboBox.setPrefWidth(anIsClusterChoiceShown ? DescriptorHistogramView.PROFILE_COMBO_BOX_WIDTH
                : GuiDefinitions.GUI_SETTING_COMBO_BOX_PREF_WIDTH_VALUE);
        this.descriptorComboBox.setMaxWidth(anIsClusterChoiceShown ? DescriptorHistogramView.PROFILE_COMBO_BOX_WIDTH
                : GuiDefinitions.GUI_SETTING_COMBO_BOX_MAX_WIDTH_VALUE);
        this.descriptorComboBox.setPrefHeight(GuiDefinitions.GUI_BUTTON_HEIGHT_VALUE);
        this.binsLabel = new Label(Message.get("DescriptorHistogramView.binsLabel.text"));
        this.binsLabel.setTooltip(GuiUtil.createTooltip(Message.get("DescriptorHistogramView.binsLabel.tooltip")));
        this.binsTextField = new TextField();
        this.binsTextField.setTooltip(GuiUtil.createTooltip(Message.get("DescriptorHistogramView.binsLabel.tooltip")));
        this.binsTextField.setMinWidth(GuiDefinitions.GUI_BUTTON_WIDTH_VALUE);
        this.binsTextField.setMaxWidth(GuiDefinitions.GUI_BUTTON_WIDTH_VALUE);
        this.binsTextField.setPrefWidth(GuiDefinitions.GUI_BUTTON_WIDTH_VALUE);
        this.binsTextField.setPrefHeight(GuiDefinitions.GUI_BUTTON_HEIGHT_VALUE);
        this.binsTextField.setAlignment(Pos.CENTER_RIGHT);
        this.applyButton = GuiUtil.getButtonOfStandardSize(Message.get("HistogramView.refreshButton.text"));
        this.applyButton.setTooltip(GuiUtil.createTooltip(Message.get("DescriptorHistogramView.applyButton.tooltip")));
        this.clusterLabel = new Label(Message.get("DescriptorHistogramView.clusterLabel.text"));
        this.clusterLabel.setTooltip(GuiUtil.createTooltip(Message.get("DescriptorHistogramView.clusterLabel.tooltip")));
        this.clusterComboBox = new ComboBox<>();
        this.clusterComboBox.setPrefWidth(anIsClusterChoiceShown ? DescriptorHistogramView.PROFILE_COMBO_BOX_WIDTH
                : GuiDefinitions.GUI_SETTING_COMBO_BOX_PREF_WIDTH_VALUE);
        this.clusterComboBox.setMaxWidth(anIsClusterChoiceShown ? DescriptorHistogramView.PROFILE_COMBO_BOX_WIDTH
                : GuiDefinitions.GUI_SETTING_COMBO_BOX_MAX_WIDTH_VALUE);
        this.clusterComboBox.setPrefHeight(GuiDefinitions.GUI_BUTTON_HEIGHT_VALUE);
        this.allMoleculesCheckBox = new CheckBox(Message.get("DescriptorHistogramView.allMoleculesCheckBox.text"));
        this.allMoleculesCheckBox.setTooltip(GuiUtil.createTooltip(Message.get("DescriptorHistogramView.allMoleculesCheckBox.tooltip")));
        Label tmpFragmentationLabel = new Label(Message.get("DescriptorHistogramView.fragmentationLabel.text"));
        tmpFragmentationLabel.setTooltip(GuiUtil.createTooltip(Message.get("DescriptorHistogramView.fragmentationLabel.tooltip")));
        tmpFragmentationLabel.setMinWidth(Region.USE_PREF_SIZE);
        this.fragmentationComboBox = new ComboBox<>();
        this.fragmentationComboBox.setTooltip(GuiUtil.createTooltip(Message.get("DescriptorHistogramView.fragmentationLabel.tooltip")));
        this.fragmentationComboBox.setPrefWidth(GuiDefinitions.GUI_SETTING_COMBO_BOX_PREF_WIDTH_VALUE);
        this.fragmentationComboBox.setMaxWidth(GuiDefinitions.GUI_SETTING_COMBO_BOX_MAX_WIDTH_VALUE);
        this.fragmentationComboBox.setPrefHeight(GuiDefinitions.GUI_BUTTON_HEIGHT_VALUE);
        this.fragmentationBox = new HBox(GuiDefinitions.GUI_INSETS_VALUE, tmpFragmentationLabel, this.fragmentationComboBox);
        this.fragmentationBox.setAlignment(Pos.CENTER_LEFT);
        this.fragmentationBox.setVisible(false);
        this.fragmentationBox.setManaged(false);
        GridPane tmpControlGrid = new GridPane();
        tmpControlGrid.setHgap(GuiDefinitions.GUI_INSETS_VALUE);
        tmpControlGrid.setVgap(GuiDefinitions.GUI_INSETS_VALUE);
        tmpControlGrid.add(tmpDescriptorLabel, 0, 0);
        tmpControlGrid.add(this.descriptorComboBox, 1, 0);
        tmpControlGrid.add(this.binsLabel, 2, 0);
        tmpControlGrid.add(this.binsTextField, 3, 0);
        tmpControlGrid.add(this.applyButton, 4, 0);
        if (anIsClusterChoiceShown) {
            tmpControlGrid.add(this.clusterLabel, 0, 1);
            tmpControlGrid.add(this.clusterComboBox, 1, 1);
            tmpControlGrid.add(this.allMoleculesCheckBox, 2, 1, 3, 1);
            //in the same place, shown instead of the check box with the profile
            tmpControlGrid.add(this.fragmentationBox, 2, 1, 3, 1);
        }
        //bottom right: export and close
        this.csvButton = GuiUtil.getButtonOfStandardSize(Message.get("HistogramView.exportCSVButton.text"));
        this.csvButton.setTooltip(GuiUtil.createTooltip(Message.get("DescriptorHistogramView.csvButton.tooltip")));
        this.pngButton = GuiUtil.getButtonOfStandardSize(Message.get("DescriptorHistogramView.pngButton.text"));
        this.pngButton.setTooltip(GuiUtil.createTooltip(Message.get("DescriptorHistogramView.pngButton.tooltip")));
        this.closeButton = GuiUtil.getButtonOfStandardSize(Message.get("HistogramView.cancelButton.text"));
        this.closeButton.setTooltip(GuiUtil.createTooltip(Message.get("HistogramView.cancelButton.toolTip")));
        HBox tmpButtonBox = new HBox(GuiDefinitions.GUI_SPACING_VALUE, this.csvButton, this.pngButton, this.closeButton);
        tmpButtonBox.setAlignment(Pos.BOTTOM_RIGHT);
        Region tmpSpacer = new Region();
        HBox.setHgrow(tmpSpacer, Priority.ALWAYS);
        HBox tmpBottomBox = new HBox(GuiDefinitions.GUI_SPACING_VALUE, tmpControlGrid, tmpSpacer, tmpButtonBox);
        tmpBottomBox.setAlignment(Pos.BOTTOM_LEFT);
        tmpBottomBox.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE));
        this.setBottom(tmpBottomBox);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Shows the given chart in the centre, replacing the previous one.
     *
     * @param aChart chart
     */
    public void setChart(Node aChart) {
        this.chartContainer.getChildren().setAll(aChart);
    }
    //
    /**
     * Shows the controls of the profile instead of those of the histogram, or the other way round: with the profile, the
     * choice of the fragmentation takes the place of "Show all molecules"; the number of bins and "Apply" are disabled,
     * and the tooltips of "CSV" and "PNG" describe the export of the profile.
     *
     * @param anIsProfileShown true if the profile is shown
     */
    public void setProfileControlsShown(boolean anIsProfileShown) {
        this.allMoleculesCheckBox.setVisible(!anIsProfileShown);
        this.allMoleculesCheckBox.setManaged(!anIsProfileShown);
        this.fragmentationBox.setVisible(anIsProfileShown);
        this.fragmentationBox.setManaged(anIsProfileShown);
        this.applyButton.setDisable(anIsProfileShown);
        this.csvButton.setTooltip(GuiUtil.createTooltip(Message.get(anIsProfileShown ? "DescriptorHistogramView.csvButton.profileTooltip"
                : "DescriptorHistogramView.csvButton.tooltip")));
        this.pngButton.setTooltip(GuiUtil.createTooltip(Message.get(anIsProfileShown ? "DescriptorHistogramView.pngButton.profileTooltip"
                : "DescriptorHistogramView.pngButton.tooltip")));
        if (anIsProfileShown) {
            this.binsLabel.setDisable(true);
            this.binsTextField.setDisable(true);
        }
    }
    //
    /**
     * Returns the chart shown in the centre.
     *
     * @return chart, null if none is set
     */
    public Node getChart() {
        return this.chartContainer.getChildren().isEmpty() ? null : this.chartContainer.getChildren().getFirst();
    }
    //
    /**
     * Returns the line above the chart that says what is shown, what is compared and how to read it.
     *
     * @return explanation label
     */
    public Label getExplanationLabel() {
        return this.explanationLabel;
    }
    //
    /**
     * Returns the line below the chart.
     *
     * @return info label
     */
    public Label getInfoLabel() {
        return this.infoLabel;
    }
    //
    /**
     * Returns the choice of the descriptor column, whose items are column indices.
     *
     * @return combo box
     */
    public ComboBox<Integer> getDescriptorComboBox() {
        return this.descriptorComboBox;
    }
    //
    /**
     * Returns the text field of the number of bins.
     *
     * @return text field
     */
    public TextField getBinsTextField() {
        return this.binsTextField;
    }
    //
    /**
     * Returns the label of the number of bins.
     *
     * @return label
     */
    public Label getBinsLabel() {
        return this.binsLabel;
    }
    //
    /**
     * Returns the choice of the cluster, whose items are cluster numbers; only shown in the context of a clustering.
     *
     * @return combo box
     */
    public ComboBox<Integer> getClusterComboBox() {
        return this.clusterComboBox;
    }
    //
    /**
     * Returns the check box that shows all molecules as second series; only shown in the context of a clustering.
     *
     * @return check box
     */
    public CheckBox getAllMoleculesCheckBox() {
        return this.allMoleculesCheckBox;
    }
    //
    /**
     * Returns the choice of the fragmentation of the profile, whose items are fragmentation names; only shown with the
     * profile.
     *
     * @return combo box
     */
    public ComboBox<String> getFragmentationComboBox() {
        return this.fragmentationComboBox;
    }
    //
    /**
     * Returns the button that applies the descriptor, the number of bins and the cluster.
     *
     * @return apply button
     */
    public Button getApplyButton() {
        return this.applyButton;
    }
    //
    /**
     * Returns the button of the CSV export.
     *
     * @return CSV button
     */
    public Button getCsvButton() {
        return this.csvButton;
    }
    //
    /**
     * Returns the button that saves the chart as PNG.
     *
     * @return PNG button
     */
    public Button getPngButton() {
        return this.pngButton;
    }
    //
    /**
     * Returns the button that closes the window.
     *
     * @return close button
     */
    public Button getCloseButton() {
        return this.closeButton;
    }
    //</editor-fold>
}
