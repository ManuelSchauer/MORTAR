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

import de.unijena.cheminf.mortar.gui.controls.ScaffoldGraphPane;
import de.unijena.cheminf.mortar.gui.util.GuiDefinitions;
import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.fragmentation.algorithm.ScaffoldGeneratorFragmenter;
import de.unijena.cheminf.mortar.model.scaffoldgraph.ScaffoldGraphState;

import javafx.geometry.Insets;
import javafx.geometry.Pos;
import javafx.scene.control.Button;
import javafx.scene.control.ComboBox;
import javafx.scene.control.Hyperlink;
import javafx.scene.control.Label;
import javafx.scene.control.ListCell;
import javafx.scene.control.ProgressBar;
import javafx.scene.control.RadioMenuItem;
import javafx.scene.control.Spinner;
import javafx.scene.control.SpinnerValueFactory;
import javafx.scene.control.SplitMenuButton;
import javafx.scene.control.ToggleButton;
import javafx.scene.control.ToggleGroup;
import javafx.scene.layout.Border;
import javafx.scene.layout.BorderPane;
import javafx.scene.layout.BorderStroke;
import javafx.scene.layout.BorderStrokeStyle;
import javafx.scene.layout.BorderWidths;
import javafx.scene.layout.CornerRadii;
import javafx.scene.layout.HBox;
import javafx.scene.layout.Priority;
import javafx.scene.layout.Region;
import javafx.scene.layout.StackPane;
import javafx.scene.layout.VBox;
import javafx.scene.paint.Color;
import javafx.scene.text.TextAlignment;
import javafx.util.StringConverter;

import java.util.List;

/**
 * View of the window with the scaffold graph of molecules: at the top, one row of controls (the graph type "Tree |
 * Network", the scaffold type, i.e. the scaffold mode of the scaffold generator, the minimum number of molecules per
 * scaffold with "auto" for the default, the button "Build" that builds the graph of these choices, the progress and the
 * cancel button of a running calculation), a notice when the choices differ from the shown graph, a summary, a line on
 * the shown tree or network of one scaffold, a line on the molecules that are not drawn, a line on the molecules that
 * contribute only their scaffold tree chain to the network, a line if the node limit applies and one sentence on how to
 * read the graph; in the middle, the graph area (see {@link ScaffoldGraphPane}) and a message shown instead of the
 * graph; at the bottom, a bar like the one of the overview (see {@link OverviewView}) with the button "PNG", which
 * saves an image with the choice of the visible part or the whole graph, and the button that closes the window. The
 * view only holds and displays the controls; the window controller connects them.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ScaffoldGraphView extends BorderPane {
    //<editor-fold desc="public record Line" defaultstate="collapsed">
    /**
     * One information line with its tooltip.
     *
     * @param text text of the line, null or empty to hide the line
     * @param tooltip tooltip of the line, null for none
     */
    public record Line(String text, String tooltip) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="public record Information" defaultstate="collapsed">
    /**
     * Information lines above the graph; a line without text is hidden.
     *
     * @param summary summary of molecules, scaffolds and the shown part, null for none
     * @param focus line on the shown tree or network of one scaffold, e.g. with the whole unique SMILES of the scaffold
     *              in its tooltip; null for none (the whole graph is shown)
     * @param molecules line on the molecules that are not drawn, with all their names in its tooltip; null for none
     * @param reduced line on the molecules that contribute only their scaffold tree chain to the network, with all their
     *                names in its tooltip; null for none
     * @param limit line shown when the node limit applies or no scaffold reaches the minimum, null for none
     */
    public record Information(String summary, Line focus, Line molecules, Line reduced, String limit) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Width of the progress bar of a running calculation.
     */
    private static final double PROGRESS_BAR_WIDTH = 120.0;
    /**
     * Smallest width of the progress bar of a running calculation: in a narrow window, the progress bar gets narrower,
     * so that the other controls keep their width, e.g. at the smallest window width of 1024 pixels.
     */
    private static final double PROGRESS_BAR_MINIMUM_WIDTH = 50.0;
    /**
     * Distance of the message shown instead of a graph to the left and the right edge of the graph area, about one
     * centimetre.
     */
    private static final double MESSAGE_SIDE_MARGIN = 40.0;
    /**
     * Style of the explanation and the messages: dark grey text.
     */
    private static final String HINT_TEXT_STYLE = "-fx-text-fill: #505050;";
    /**
     * Style of the summary: bold text.
     */
    private static final String EMPHASIS_TEXT_STYLE = "-fx-font-weight: bold;";
    /**
     * Style of the line on the shown tree or network of one scaffold: bold text in a dark variant of the orange frame
     * of the scaffold.
     */
    private static final String FOCUS_TEXT_STYLE = "-fx-font-weight: bold; -fx-text-fill: #bf360c;";
    /**
     * Style of the line shown when the node limit applies: dark red text.
     */
    private static final String WARNING_TEXT_STYLE = "-fx-text-fill: darkred;";
    //</editor-fold>
    //
    //<editor-fold desc="private final class variables" defaultstate="collapsed">
    /**
     * Shows the scaffold tree.
     */
    private final ToggleButton treeToggleButton;
    /**
     * Shows the scaffold network.
     */
    private final ToggleButton networkToggleButton;
    /**
     * Chooses the scaffold mode with which the scaffolds are generated.
     */
    private final ComboBox<ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption> scaffoldModeComboBox;
    /**
     * Minimum number of molecules that contain a shown scaffold, {@link ScaffoldGraphState#AUTOMATIC_MINIMUM} for the
     * default.
     */
    private final Spinner<Integer> minimumSpinner;
    /**
     * Builds the graph of the chosen graph type, scaffold type and minimum for the selected molecules.
     */
    private final Button buildButton;
    /**
     * Progress of a running calculation, visible while it runs.
     */
    private final ProgressBar progressBar;
    /**
     * Cancels a running calculation, visible while it runs.
     */
    private final Button cancelButton;
    /**
     * Saves the visible part or the whole graph as PNG image; its menu chooses which.
     */
    private final SplitMenuButton saveImageButton;
    /**
     * Closes the window.
     */
    private final Button closeButton;
    /**
     * Entry of the menu of the save button for the visible part of the graph.
     */
    private final RadioMenuItem visiblePartMenuItem;
    /**
     * Entry of the menu of the save button for the whole graph.
     */
    private final RadioMenuItem wholeGraphMenuItem;
    /**
     * Notice that the choices differ from the shown graph, or on a running or cancelled calculation.
     */
    private final Label noticeLabel;
    /**
     * Summary: molecules, scaffolds, trees or connections and the shown part.
     */
    private final Label summaryLabel;
    /**
     * Line naming the scaffold whose tree or network is shown, with the way back to the whole graph.
     */
    private final Label focusLabel;
    /**
     * Shows the whole graph again, all trees or the whole network, part of the line of the shown tree or network of one
     * scaffold.
     */
    private final Hyperlink showWholeGraphHyperlink;
    /**
     * Line of the shown tree or network of one scaffold: its label and the way back.
     */
    private final HBox focusBox;
    /**
     * Line on the molecules without valid scaffold, which are not drawn.
     */
    private final Label moleculesLabel;
    /**
     * Line on the molecules that contribute only their scaffold tree chain to the network.
     */
    private final Label reducedLabel;
    /**
     * Line shown when the node limit applies.
     */
    private final Label limitLabel;
    /**
     * Sentence on how to read the graph.
     */
    private final Label hintLabel;
    /**
     * Graph area.
     */
    private final ScaffoldGraphPane graphPane;
    /**
     * Message shown instead of a graph, e.g. while it is calculated.
     */
    private final Label messageLabel;
    //</editor-fold>
    //
    //<editor-fold desc="constructor" defaultstate="collapsed">
    /**
     * Constructor, creates the controls, the empty graph area and the bottom bar; the tree is chosen, the minimum is
     * "auto" and the visible part is saved.
     */
    public ScaffoldGraphView() {
        super();
        //controls
        this.treeToggleButton = ScaffoldGraphView.createToggleButton("ScaffoldGraphView.graphType.TREE");
        this.networkToggleButton = ScaffoldGraphView.createToggleButton("ScaffoldGraphView.graphType.NETWORK");
        ToggleGroup tmpGraphTypeGroup = new ToggleGroup();
        this.treeToggleButton.setToggleGroup(tmpGraphTypeGroup);
        this.networkToggleButton.setToggleGroup(tmpGraphTypeGroup);
        this.treeToggleButton.setSelected(true);
        this.scaffoldModeComboBox = ScaffoldGraphView.createScaffoldModeComboBox();
        this.minimumSpinner = new Spinner<>(ScaffoldGraphState.AUTOMATIC_MINIMUM, Integer.MAX_VALUE, ScaffoldGraphState.AUTOMATIC_MINIMUM);
        this.minimumSpinner.setEditable(true);
        this.minimumSpinner.setPrefWidth(GuiDefinitions.GUI_TEXT_FIELD_PREF_WIDTH_VALUE + 30.0);
        this.minimumSpinner.setMinWidth(Region.USE_PREF_SIZE);
        this.minimumSpinner.setTooltip(GuiUtil.createTooltip(ScaffoldGraphView.getMinimumTooltipText()));
        this.buildButton = GuiUtil.getButtonOfStandardSize(Message.get("ScaffoldGraphView.buildButton.text"));
        this.buildButton.setTooltip(GuiUtil.createTooltip(Message.get("ScaffoldGraphView.buildButton.tooltip")));
        this.progressBar = new ProgressBar();
        this.progressBar.setPrefWidth(ScaffoldGraphView.PROGRESS_BAR_WIDTH);
        this.progressBar.setMinWidth(ScaffoldGraphView.PROGRESS_BAR_MINIMUM_WIDTH);
        this.cancelButton = GuiUtil.getButtonOfStandardSize(Message.get("ScaffoldGraphView.cancelButton.text"));
        this.cancelButton.setTooltip(GuiUtil.createTooltip(Message.get("ScaffoldGraphView.cancelButton.tooltip")));
        for (Region tmpRegion : List.of(this.progressBar, this.cancelButton)) {
            tmpRegion.managedProperty().bind(tmpRegion.visibleProperty());
            tmpRegion.setVisible(false);
        }
        this.saveImageButton = new SplitMenuButton();
        this.saveImageButton.setText(Message.get("ScaffoldGraphView.saveImageButton.text"));
        //at least the standard width of the export buttons, wider only if the text and the arrow need it
        this.saveImageButton.setMinWidth(GuiDefinitions.GUI_BUTTON_WIDTH_VALUE);
        this.saveImageButton.setPrefHeight(GuiDefinitions.GUI_BUTTON_HEIGHT_VALUE);
        this.saveImageButton.setTooltip(GuiUtil.createTooltip(Message.get("ScaffoldGraphView.saveImageButton.tooltip")));
        this.visiblePartMenuItem = ScaffoldGraphView.createRadioMenuItem("ScaffoldGraphView.imageExtent.VISIBLE_PART");
        this.wholeGraphMenuItem = ScaffoldGraphView.createRadioMenuItem("ScaffoldGraphView.imageExtent.WHOLE_GRAPH");
        ToggleGroup tmpImageExtentGroup = new ToggleGroup();
        this.visiblePartMenuItem.setToggleGroup(tmpImageExtentGroup);
        this.wholeGraphMenuItem.setToggleGroup(tmpImageExtentGroup);
        this.visiblePartMenuItem.setSelected(true);
        this.saveImageButton.getItems().addAll(this.visiblePartMenuItem, this.wholeGraphMenuItem);
        this.closeButton = GuiUtil.getButtonOfStandardSize(Message.get("ScaffoldGraphView.closeButton.text"));
        this.closeButton.setTooltip(GuiUtil.createTooltip(Message.get("ScaffoldGraphView.closeButton.tooltip")));
        //information lines
        this.noticeLabel = new Label();
        this.noticeLabel.setStyle(ScaffoldGraphView.WARNING_TEXT_STYLE);
        this.summaryLabel = new Label();
        this.summaryLabel.setStyle(ScaffoldGraphView.EMPHASIS_TEXT_STYLE);
        this.focusLabel = new Label();
        this.focusLabel.setStyle(ScaffoldGraphView.FOCUS_TEXT_STYLE);
        this.focusLabel.setMinWidth(0.0);
        this.showWholeGraphHyperlink = new Hyperlink();
        this.showWholeGraphHyperlink.setMinWidth(Region.USE_PREF_SIZE);
        this.showWholeGraphHyperlink.setPadding(Insets.EMPTY);
        this.setWholeGraphLinkType(ScaffoldGraphState.GraphType.TREE);
        this.focusBox = new HBox(GuiDefinitions.GUI_INSETS_VALUE, this.focusLabel, this.showWholeGraphHyperlink);
        this.focusBox.setAlignment(Pos.CENTER_LEFT);
        this.focusBox.managedProperty().bind(this.focusBox.visibleProperty());
        this.focusBox.setVisible(false);
        this.moleculesLabel = new Label();
        this.reducedLabel = new Label();
        this.limitLabel = new Label();
        this.limitLabel.setStyle(ScaffoldGraphView.WARNING_TEXT_STYLE);
        //two sentences if the minimum field shows the effective minimum
        this.limitLabel.setWrapText(true);
        this.hintLabel = new Label(Message.get("ScaffoldGraphView.tree.hint.text"));
        this.hintLabel.setStyle(ScaffoldGraphView.HINT_TEXT_STYLE);
        this.hintLabel.setWrapText(true);
        for (Label tmpLabel : List.of(this.noticeLabel, this.summaryLabel, this.moleculesLabel, this.reducedLabel, this.limitLabel)) {
            tmpLabel.setMinWidth(0.0);
            tmpLabel.managedProperty().bind(tmpLabel.visibleProperty());
            tmpLabel.setVisible(false);
        }
        VBox tmpTopBox = new VBox(GuiDefinitions.GUI_SPACING_VALUE, this.createControlBox(), this.noticeLabel, this.summaryLabel, this.focusBox,
                this.moleculesLabel, this.reducedLabel, this.limitLabel, this.hintLabel);
        tmpTopBox.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE));
        this.setTop(tmpTopBox);
        //graph area with the message in front of it
        this.graphPane = new ScaffoldGraphPane();
        this.messageLabel = new Label();
        this.messageLabel.setWrapText(true);
        this.messageLabel.setStyle(ScaffoldGraphView.HINT_TEXT_STYLE);
        this.messageLabel.setMouseTransparent(true);
        this.messageLabel.setTextAlignment(TextAlignment.CENTER);
        StackPane.setMargin(this.messageLabel, new Insets(0.0, ScaffoldGraphView.MESSAGE_SIDE_MARGIN, 0.0, ScaffoldGraphView.MESSAGE_SIDE_MARGIN));
        StackPane tmpCentrePane = new StackPane(this.graphPane, this.messageLabel);
        tmpCentrePane.setBorder(new Border(new BorderStroke(Color.LIGHTGREY, BorderStrokeStyle.SOLID, CornerRadii.EMPTY, new BorderWidths(1.0, 0.0, 1.0, 0.0))));
        this.setCenter(tmpCentrePane);
        this.setBottom(this.createBottomBox());
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Removes the graph and shows the given message instead, e.g. while the graph is calculated or if there is nothing
     * to show.
     *
     * @param aMessage message, null for none
     */
    public void showMessage(String aMessage) {
        this.graphPane.clear();
        this.setMessage(aMessage);
    }
    //
    /**
     * Shows the given message in front of the graph area without changing it, or hides the message.
     *
     * @param aMessage message, null for none
     */
    public void setMessage(String aMessage) {
        this.messageLabel.setText(aMessage);
        this.messageLabel.setVisible(aMessage != null);
    }
    //
    /**
     * Sets the information lines above the graph; a line without text is hidden.
     *
     * @param anInformation information lines, null to hide them all
     */
    public void setInformation(Information anInformation) {
        Information tmpInformation = anInformation == null ? new Information(null, null, null, null, null) : anInformation;
        ScaffoldGraphView.setLine(this.summaryLabel, tmpInformation.summary(), null);
        String tmpFocusText = tmpInformation.focus() == null ? null : tmpInformation.focus().text();
        this.focusLabel.setText(tmpFocusText);
        this.focusLabel.setTooltip(tmpInformation.focus() == null || tmpInformation.focus().tooltip() == null ? null
                : GuiUtil.createTooltip(tmpInformation.focus().tooltip()));
        this.focusBox.setVisible(tmpFocusText != null && !tmpFocusText.isEmpty());
        ScaffoldGraphView.setLine(this.moleculesLabel, tmpInformation.molecules());
        ScaffoldGraphView.setLine(this.reducedLabel, tmpInformation.reduced());
        ScaffoldGraphView.setLine(this.limitLabel, tmpInformation.limit(), null);
    }
    //
    /**
     * Sets the notice above the summary, e.g. that the choices differ from the shown graph, or hides it.
     *
     * @param aNotice notice, null or empty to hide the line
     */
    public void setNotice(String aNotice) {
        ScaffoldGraphView.setLine(this.noticeLabel, aNotice, null);
    }
    //
    /**
     * Sets the sentence on how to read the graph and the help in its tooltip.
     *
     * @param aText sentence
     * @param aTooltip help on zoom, move and the markers, null for none
     */
    public void setHint(String aText, String aTooltip) {
        this.hintLabel.setText(aText);
        this.hintLabel.setTooltip(aTooltip == null ? null : GuiUtil.createTooltip(aTooltip));
    }
    //
    /**
     * Sets the text and tooltip of the link in the line of the shown tree or network of one scaffold that shows the
     * whole graph again: all trees for a tree, the whole network for a network.
     *
     * @param aGraphType type of the shown graph
     */
    public void setWholeGraphLinkType(ScaffoldGraphState.GraphType aGraphType) {
        boolean tmpIsTree = aGraphType == ScaffoldGraphState.GraphType.TREE;
        this.showWholeGraphHyperlink.setText(Message.get(tmpIsTree ? "ScaffoldGraphView.focus.showAllTrees.text" : "ScaffoldGraphView.focus.showWholeNetwork.text"));
        this.showWholeGraphHyperlink.setTooltip(GuiUtil.createTooltip(Message.get(tmpIsTree ? "ScaffoldGraphView.showAllTreesMenuItem.tooltip"
                : "ScaffoldGraphView.showWholeNetworkMenuItem.tooltip")));
    }
    //
    /**
     * Shows or hides the progress bar and the cancel button of a running calculation; while it runs, the shown graph
     * cannot change to the tree or network of one scaffold or back to the whole graph (see
     * {@link ScaffoldGraphPane#setFocusChangesDisabled(boolean)}).
     *
     * @param anIsRunning true while a calculation runs
     */
    public void setCalculationRunning(boolean anIsRunning) {
        this.progressBar.setVisible(anIsRunning);
        this.cancelButton.setVisible(anIsRunning);
        this.graphPane.setFocusChangesDisabled(anIsRunning);
        this.showWholeGraphHyperlink.setDisable(anIsRunning);
        if (!anIsRunning) {
            this.progressBar.progressProperty().unbind();
            this.progressBar.setProgress(ProgressBar.INDETERMINATE_PROGRESS);
        }
    }
    //
    /**
     * Sets the largest value of the minimum spinner, e.g. the number of molecules, and its value, without changing the
     * step of the spinner.
     *
     * @param aMaximum largest value, at least 1
     * @param aValue value, clamped to {@link ScaffoldGraphState#AUTOMATIC_MINIMUM} ("auto") to the largest value
     */
    public void setMinimum(int aMaximum, int aValue) {
        int tmpMaximum = Math.max(1, aMaximum);
        if (this.minimumSpinner.getValueFactory() instanceof SpinnerValueFactory.IntegerSpinnerValueFactory tmpFactory) {
            tmpFactory.setMax(tmpMaximum);
            tmpFactory.setValue(Math.clamp(aValue, ScaffoldGraphState.AUTOMATIC_MINIMUM, tmpMaximum));
        }
    }
    //
    /**
     * Returns the toggle button that shows the scaffold tree.
     *
     * @return tree toggle button
     */
    public ToggleButton getTreeToggleButton() {
        return this.treeToggleButton;
    }
    //
    /**
     * Returns the toggle button that shows the scaffold network.
     *
     * @return network toggle button
     */
    public ToggleButton getNetworkToggleButton() {
        return this.networkToggleButton;
    }
    //
    /**
     * Returns the combo box of the scaffold mode with which the scaffolds are generated.
     *
     * @return scaffold mode combo box
     */
    public ComboBox<ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption> getScaffoldModeComboBox() {
        return this.scaffoldModeComboBox;
    }
    //
    /**
     * Returns the spinner of the minimum number of molecules of a shown scaffold.
     *
     * @return minimum spinner
     */
    public Spinner<Integer> getMinimumSpinner() {
        return this.minimumSpinner;
    }
    //
    /**
     * Returns the button that builds the graph of the chosen graph type, scaffold type and minimum.
     *
     * @return build button
     */
    public Button getBuildButton() {
        return this.buildButton;
    }
    //
    /**
     * Returns the progress bar of a running calculation.
     *
     * @return progress bar
     */
    public ProgressBar getProgressBar() {
        return this.progressBar;
    }
    //
    /**
     * Returns the button that cancels a running calculation.
     *
     * @return cancel button
     */
    public Button getCancelButton() {
        return this.cancelButton;
    }
    //
    /**
     * Returns the button that saves an image of the graph; its menu chooses the visible part or the whole graph.
     *
     * @return save image button
     */
    public SplitMenuButton getSaveImageButton() {
        return this.saveImageButton;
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
    //
    /**
     * Returns the entry of the menu of the save button for the visible part of the graph.
     *
     * @return visible part menu item
     */
    public RadioMenuItem getVisiblePartMenuItem() {
        return this.visiblePartMenuItem;
    }
    //
    /**
     * Returns the entry of the menu of the save button for the whole graph.
     *
     * @return whole graph menu item
     */
    public RadioMenuItem getWholeGraphMenuItem() {
        return this.wholeGraphMenuItem;
    }
    //
    /**
     * Returns the link in the line of the shown tree or network of one scaffold that shows the whole graph again.
     *
     * @return show whole graph hyperlink
     */
    public Hyperlink getShowWholeGraphHyperlink() {
        return this.showWholeGraphHyperlink;
    }
    //
    /**
     * Returns the graph area.
     *
     * @return graph pane
     */
    public ScaffoldGraphPane getGraphPane() {
        return this.graphPane;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Creates the row of controls at the top: graph type, scaffold type, minimum, build button, progress and cancel
     * button.
     *
     * @return row of controls
     */
    private HBox createControlBox() {
        HBox tmpGraphTypeBox = new HBox(GuiDefinitions.GUI_BUTTON_SPACING_VALUE, this.treeToggleButton, this.networkToggleButton);
        tmpGraphTypeBox.setMinWidth(Region.USE_PREF_SIZE);
        Label tmpScaffoldModeLabel = new Label(Message.get("ScaffoldGraphView.scaffoldMode.label"));
        tmpScaffoldModeLabel.setMinWidth(Region.USE_PREF_SIZE);
        tmpScaffoldModeLabel.setTooltip(GuiUtil.createTooltip(Message.get("ScaffoldGraphView.scaffoldMode.tooltip")));
        tmpScaffoldModeLabel.setLabelFor(this.scaffoldModeComboBox);
        Label tmpMinimumLabel = new Label(Message.get("ScaffoldGraphView.minimum.label"));
        tmpMinimumLabel.setMinWidth(Region.USE_PREF_SIZE);
        tmpMinimumLabel.setTooltip(GuiUtil.createTooltip(ScaffoldGraphView.getMinimumTooltipText()));
        Label tmpMinimumUnitLabel = new Label(Message.get("ScaffoldGraphView.minimum.unit"));
        tmpMinimumUnitLabel.setMinWidth(Region.USE_PREF_SIZE);
        Region tmpSpacer = new Region();
        HBox.setHgrow(tmpSpacer, Priority.ALWAYS);
        HBox tmpControlBox = new HBox(GuiDefinitions.GUI_SPACING_VALUE, tmpGraphTypeBox, tmpScaffoldModeLabel, this.scaffoldModeComboBox,
                tmpMinimumLabel, this.minimumSpinner, tmpMinimumUnitLabel, this.buildButton, tmpSpacer, this.progressBar, this.cancelButton);
        tmpControlBox.setAlignment(Pos.CENTER_LEFT);
        HBox.setMargin(tmpScaffoldModeLabel, new Insets(0.0, 0.0, 0.0, GuiDefinitions.GUI_INSETS_VALUE));
        HBox.setMargin(tmpMinimumLabel, new Insets(0.0, 0.0, 0.0, GuiDefinitions.GUI_INSETS_VALUE));
        HBox.setMargin(this.buildButton, new Insets(0.0, 0.0, 0.0, GuiDefinitions.GUI_INSETS_VALUE));
        return tmpControlBox;
    }
    //
    /**
     * Creates the bar at the bottom with the save button and the close button at the right, with the height, insets,
     * spacing and alignment of the bar at the bottom of the overview (see {@link OverviewView}); the save button, "PNG"
     * with the arrow of its menu, has at least the standard width of the close button.
     *
     * @return bottom bar
     */
    private HBox createBottomBox() {
        HBox tmpBottomBox = new HBox(GuiDefinitions.GUI_SPACING_VALUE, this.saveImageButton, this.closeButton);
        tmpBottomBox.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE));
        tmpBottomBox.setAlignment(Pos.CENTER_RIGHT);
        tmpBottomBox.setMinHeight(GuiDefinitions.GUI_CONTROL_CONTAINER_HEIGHT);
        tmpBottomBox.setPrefHeight(GuiDefinitions.GUI_CONTROL_CONTAINER_HEIGHT);
        tmpBottomBox.setMaxHeight(GuiDefinitions.GUI_CONTROL_CONTAINER_HEIGHT);
        return tmpBottomBox;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Returns the tooltip of the minimum field and its label, with the numbers of scaffolds that "auto" aims at.
     *
     * @return tooltip text
     */
    private static String getMinimumTooltipText() {
        return String.format(Message.get("ScaffoldGraphView.minimum.tooltip"), ScaffoldGraphState.DEFAULT_NUMBER_OF_SCAFFOLDS,
                ScaffoldGraphState.DEFAULT_NUMBER_OF_NETWORK_SCAFFOLDS);
    }
    //
    /**
     * Sets the text and tooltip of an information line and hides it without text.
     *
     * @param aLabel label of the line
     * @param aLine text and tooltip, null to hide the line
     */
    private static void setLine(Label aLabel, Line aLine) {
        ScaffoldGraphView.setLine(aLabel, aLine == null ? null : aLine.text(), aLine == null ? null : aLine.tooltip());
    }
    //
    /**
     * Sets the text and tooltip of an information line and hides it without text.
     *
     * @param aLabel label of the line
     * @param aText text, null or empty to hide the line
     * @param aTooltip tooltip, null for none
     */
    private static void setLine(Label aLabel, String aText, String aTooltip) {
        aLabel.setText(aText);
        aLabel.setVisible(aText != null && !aText.isEmpty());
        aLabel.setTooltip(aTooltip == null ? null : GuiUtil.createTooltip(aTooltip));
    }
    //
    /**
     * Returns a toggle button with the text and tooltip of the given message key ("[key]" and "[key].tooltip"), as wide
     * as its text with the standard height of the buttons of the GUI.
     *
     * @param aMessageKey message key of the text
     * @return new toggle button
     */
    private static ToggleButton createToggleButton(String aMessageKey) {
        ToggleButton tmpToggleButton = new ToggleButton(Message.get(aMessageKey));
        ScaffoldGraphView.setTextWidthAndStandardHeight(tmpToggleButton);
        tmpToggleButton.setTooltip(GuiUtil.createTooltip(Message.get(aMessageKey + ".tooltip")));
        return tmpToggleButton;
    }
    //
    /**
     * Returns the combo box of the scaffold modes with their display names and, on every entry, their tooltips, as
     * defined for the "Scaffold Generator" fragmenter; the default mode, the scaffold, is chosen.
     *
     * @return new combo box
     */
    private static ComboBox<ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption> createScaffoldModeComboBox() {
        ComboBox<ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption> tmpComboBox = new ComboBox<>();
        tmpComboBox.getItems().setAll(ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption.values());
        tmpComboBox.setValue(ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption.SCAFFOLD);
        tmpComboBox.setConverter(new StringConverter<>() {
            @Override
            public String toString(ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption anOption) {
                return anOption == null ? "" : anOption.getDisplayName();
            }
            @Override
            public ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption fromString(String aString) {
                for (ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption tmpOption : ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption.values()) {
                    if (tmpOption.getDisplayName().equals(aString)) {
                        return tmpOption;
                    }
                }
                return null;
            }
        });
        tmpComboBox.setCellFactory(aListView -> new ListCell<>() {
            @Override
            protected void updateItem(ScaffoldGeneratorFragmenter.SGFragmenterScaffoldModeOption anOption, boolean anIsEmpty) {
                super.updateItem(anOption, anIsEmpty);
                this.setText(anIsEmpty || anOption == null ? null : anOption.getDisplayName());
                this.setTooltip(anIsEmpty || anOption == null ? null : GuiUtil.createTooltip(anOption.getTooltipText()));
            }
        });
        tmpComboBox.setTooltip(GuiUtil.createTooltip(Message.get("ScaffoldGraphView.scaffoldMode.tooltip")));
        tmpComboBox.setMinWidth(Region.USE_PREF_SIZE);
        return tmpComboBox;
    }
    //
    /**
     * Returns a radio menu item with the text and tooltip of the given message key ("[key]" and "[key].tooltip").
     *
     * @param aMessageKey message key of the text
     * @return new radio menu item
     */
    private static RadioMenuItem createRadioMenuItem(String aMessageKey) {
        RadioMenuItem tmpMenuItem = new RadioMenuItem(Message.get(aMessageKey));
        ScaffoldGraphPane.setMenuItemTooltip(tmpMenuItem, Message.get(aMessageKey + ".tooltip"));
        return tmpMenuItem;
    }
    //
    /**
     * Makes a control as wide as its text with the standard height of the buttons of the GUI.
     *
     * @param aRegion control, e.g. a toggle button
     */
    private static void setTextWidthAndStandardHeight(Region aRegion) {
        aRegion.setMinWidth(Region.USE_PREF_SIZE);
        aRegion.setPrefHeight(GuiDefinitions.GUI_BUTTON_HEIGHT_VALUE);
    }
    //</editor-fold>
}
