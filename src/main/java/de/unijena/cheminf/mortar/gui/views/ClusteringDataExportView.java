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
import de.unijena.cheminf.mortar.model.io.ClusteringExportContent;

import javafx.geometry.Insets;
import javafx.geometry.Pos;
import javafx.scene.control.Button;
import javafx.scene.control.CheckBox;
import javafx.scene.control.ComboBox;
import javafx.scene.control.Label;
import javafx.scene.control.RadioButton;
import javafx.scene.control.TextField;
import javafx.scene.control.ToggleGroup;
import javafx.scene.control.Tooltip;
import javafx.scene.layout.BorderPane;
import javafx.scene.layout.ColumnConstraints;
import javafx.scene.layout.GridPane;
import javafx.scene.layout.HBox;
import javafx.scene.layout.Priority;
import javafx.scene.layout.StackPane;

import java.util.EnumMap;
import java.util.Map;
import java.util.Objects;

/**
 * View of the dialog of the export of clustering data (File &gt; Export &gt; Clustering Data): bold row labels at the
 * left; "Data" with the combo box of the data (the clustering tabs and the descriptors tab); "Clusters" with the radio
 * buttons "All" and "Selected only" (the clusters selected in the clustering tab); "Content" with one check
 * box per {@link ClusteringExportContent} in the groups "Features" and "Clustering", each with the names of its files
 * in grey beside it, and beside the fragment profiles the combo box of the fragmentation; "Folder" with a text field
 * and "Browse...", below it the line with the name of the new folder; "Cancel" and "Export" at the bottom right. All
 * buttons have the standard size. The tooltip of a check box sits on a container around it, so that it is also shown
 * while the check box is disabled (it then tells why), see {@link #setContentTooltipText}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringDataExportView extends BorderPane {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Style of the row labels.
     */
    private static final String ROW_LABEL_STYLE = "-fx-font-weight: bold;";
    /**
     * Style of the group headings of the contents.
     */
    private static final String GROUP_LABEL_STYLE = "-fx-font-style: italic;";
    /**
     * Style of the file names and the line of the new folder.
     */
    private static final String HINT_LABEL_STYLE = "-fx-text-fill: gray;";
    /**
     * Preferred width of the folder text field.
     */
    private static final double FOLDER_TEXT_FIELD_PREF_WIDTH = 380.0;
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Combo box of the data.
     */
    private final ComboBox<String> dataComboBox;
    /**
     * Radio button that exports all clusters.
     */
    private final RadioButton allClustersRadioButton;
    /**
     * Radio button that exports only the selected clusters.
     */
    private final RadioButton selectedClustersRadioButton;
    /**
     * Check boxes of the contents.
     */
    private final Map<ClusteringExportContent, CheckBox> contentCheckBoxMap;
    /**
     * Tooltips of the containers of the check boxes.
     */
    private final Map<ClusteringExportContent, Tooltip> contentTooltipMap;
    /**
     * Combo box of the fragmentation of the fragment profiles.
     */
    private final ComboBox<String> fragmentationComboBox;
    /**
     * Text field of the folder in which the export folder is created.
     */
    private final TextField folderTextField;
    /**
     * Opens the directory chooser.
     */
    private final Button browseButton;
    /**
     * Line with the name of the new folder.
     */
    private final Label newFolderLabel;
    /**
     * Closes the dialog without export.
     */
    private final Button cancelButton;
    /**
     * Starts the export.
     */
    private final Button exportButton;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, lays out the view.
     */
    public ClusteringDataExportView() {
        super();
        GridPane tmpGrid = new GridPane();
        tmpGrid.setHgap(GuiDefinitions.GUI_INSETS_VALUE);
        tmpGrid.setVgap(GuiDefinitions.GUI_SPACING_VALUE + 2.0);
        tmpGrid.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE));
        ColumnConstraints tmpLabelColumn = new ColumnConstraints();
        ColumnConstraints tmpCheckBoxColumn = new ColumnConstraints();
        ColumnConstraints tmpFileColumn = new ColumnConstraints();
        tmpFileColumn.setHgrow(Priority.ALWAYS);
        ColumnConstraints tmpExtraColumn = new ColumnConstraints();
        tmpGrid.getColumnConstraints().addAll(tmpLabelColumn, tmpCheckBoxColumn, tmpFileColumn, tmpExtraColumn);
        int tmpRow = 0;
        //data
        this.dataComboBox = new ComboBox<>();
        this.dataComboBox.setTooltip(GuiUtil.createTooltip(Message.get("ClusteringDataExportView.data.tooltip")));
        this.dataComboBox.setMaxWidth(Double.MAX_VALUE);
        tmpGrid.add(ClusteringDataExportView.createRowLabel(Message.get("ClusteringDataExportView.data.text")), 0, tmpRow);
        tmpGrid.add(this.dataComboBox, 1, tmpRow, 2, 1);
        tmpRow++;
        //clusters: all or the selected ones
        ToggleGroup tmpClustersToggleGroup = new ToggleGroup();
        this.allClustersRadioButton = new RadioButton();
        this.allClustersRadioButton.setToggleGroup(tmpClustersToggleGroup);
        this.allClustersRadioButton.setTooltip(GuiUtil.createTooltip(Message.get("ClusteringDataExportView.allClusters.tooltip")));
        this.allClustersRadioButton.setSelected(true);
        this.selectedClustersRadioButton = new RadioButton();
        this.selectedClustersRadioButton.setToggleGroup(tmpClustersToggleGroup);
        this.selectedClustersRadioButton.setTooltip(GuiUtil.createTooltip(Message.get("ClusteringDataExportView.selectedClusters.tooltip")));
        HBox tmpClustersBox = new HBox(GuiDefinitions.GUI_INSETS_VALUE, this.allClustersRadioButton, this.selectedClustersRadioButton);
        tmpClustersBox.setAlignment(Pos.CENTER_LEFT);
        tmpGrid.add(ClusteringDataExportView.createRowLabel(Message.get("ClusteringDataExportView.clusters.text")), 0, tmpRow);
        tmpGrid.add(tmpClustersBox, 1, tmpRow, 2, 1);
        tmpRow++;
        //contents in two groups
        this.contentCheckBoxMap = new EnumMap<>(ClusteringExportContent.class);
        this.contentTooltipMap = new EnumMap<>(ClusteringExportContent.class);
        this.fragmentationComboBox = new ComboBox<>();
        this.fragmentationComboBox.setTooltip(GuiUtil.createTooltip(Message.get("ClusteringDataExportView.fragmentation.tooltip")));
        tmpGrid.add(ClusteringDataExportView.createRowLabel(Message.get("ClusteringDataExportView.content.text")), 0, tmpRow);
        boolean tmpIsClusteringGroupAdded = false;
        tmpGrid.add(ClusteringDataExportView.createGroupLabel(Message.get("ClusteringDataExportView.featuresGroup.text")), 1, tmpRow++);
        for (ClusteringExportContent tmpContent : ClusteringExportContent.values()) {
            if (tmpContent.isClusteringContent() && !tmpIsClusteringGroupAdded) {
                tmpGrid.add(ClusteringDataExportView.createGroupLabel(Message.get("ClusteringDataExportView.clusteringGroup.text")), 1, tmpRow++);
                tmpIsClusteringGroupAdded = true;
            }
            CheckBox tmpCheckBox = new CheckBox(tmpContent.getDisplayName());
            Tooltip tmpTooltip = GuiUtil.createTooltip(tmpContent.getTooltipText());
            //a tooltip of a disabled control is not shown, so the container shows it
            StackPane tmpWrapper = new StackPane(tmpCheckBox);
            tmpWrapper.setAlignment(Pos.CENTER_LEFT);
            Tooltip.install(tmpWrapper, tmpTooltip);
            this.contentCheckBoxMap.put(tmpContent, tmpCheckBox);
            this.contentTooltipMap.put(tmpContent, tmpTooltip);
            Label tmpFileLabel = new Label(String.join(", ", tmpContent.getFileNames()));
            tmpFileLabel.setStyle(ClusteringDataExportView.HINT_LABEL_STYLE);
            tmpGrid.add(tmpWrapper, 1, tmpRow);
            tmpGrid.add(tmpFileLabel, 2, tmpRow);
            if (tmpContent == ClusteringExportContent.CLUSTER_PROFILES_FRAGMENTS) {
                Label tmpFragmentationLabel = new Label(Message.get("ClusteringDataExportView.fragmentation.text"));
                tmpFragmentationLabel.setLabelFor(this.fragmentationComboBox);
                HBox tmpFragmentationBox = new HBox(GuiDefinitions.GUI_SPACING_VALUE, tmpFragmentationLabel, this.fragmentationComboBox);
                tmpFragmentationBox.setAlignment(Pos.CENTER_LEFT);
                tmpGrid.add(tmpFragmentationBox, 3, tmpRow);
            }
            tmpRow++;
        }
        //folder
        this.folderTextField = new TextField();
        this.folderTextField.setPrefWidth(ClusteringDataExportView.FOLDER_TEXT_FIELD_PREF_WIDTH);
        this.folderTextField.setTooltip(GuiUtil.createTooltip(Message.get("ClusteringDataExportView.folder.tooltip")));
        this.browseButton = GuiUtil.getButtonOfStandardSize(Message.get("ClusteringDataExportView.browseButton.text"));
        this.browseButton.setTooltip(GuiUtil.createTooltip(Message.get("ClusteringDataExportView.browseButton.tooltip")));
        GridPane.setMargin(this.folderTextField, new Insets(GuiDefinitions.GUI_INSETS_VALUE, 0.0, 0.0, 0.0));
        GridPane.setMargin(this.browseButton, new Insets(GuiDefinitions.GUI_INSETS_VALUE, 0.0, 0.0, 0.0));
        Label tmpFolderLabel = ClusteringDataExportView.createRowLabel(Message.get("ClusteringDataExportView.folder.text"));
        tmpFolderLabel.setLabelFor(this.folderTextField);
        GridPane.setMargin(tmpFolderLabel, new Insets(GuiDefinitions.GUI_INSETS_VALUE, 0.0, 0.0, 0.0));
        tmpGrid.add(tmpFolderLabel, 0, tmpRow);
        tmpGrid.add(this.folderTextField, 1, tmpRow, 2, 1);
        tmpGrid.add(this.browseButton, 3, tmpRow);
        tmpRow++;
        this.newFolderLabel = new Label();
        this.newFolderLabel.setStyle(ClusteringDataExportView.HINT_LABEL_STYLE);
        tmpGrid.add(this.newFolderLabel, 1, tmpRow, 3, 1);
        this.setCenter(tmpGrid);
        //buttons
        this.cancelButton = GuiUtil.getButtonOfStandardSize(Message.get("ClusteringDataExportView.cancelButton.text"));
        this.cancelButton.setTooltip(GuiUtil.createTooltip(Message.get("ClusteringDataExportView.cancelButton.tooltip")));
        this.cancelButton.setCancelButton(true);
        this.exportButton = GuiUtil.getButtonOfStandardSize(Message.get("ClusteringDataExportView.exportButton.text"));
        this.exportButton.setTooltip(GuiUtil.createTooltip(Message.get("ClusteringDataExportView.exportButton.tooltip")));
        this.exportButton.setDefaultButton(true);
        HBox tmpButtonBox = new HBox(GuiDefinitions.GUI_SPACING_VALUE, this.cancelButton, this.exportButton);
        tmpButtonBox.setAlignment(Pos.CENTER_RIGHT);
        tmpButtonBox.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE));
        this.setBottom(tmpButtonBox);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the combo box of the data.
     *
     * @return combo box
     */
    public ComboBox<String> getDataComboBox() {
        return this.dataComboBox;
    }
    //
    /**
     * Returns the radio button that exports all clusters.
     *
     * @return radio button
     */
    public RadioButton getAllClustersRadioButton() {
        return this.allClustersRadioButton;
    }
    //
    /**
     * Returns the radio button that exports only the clusters selected in the clustering tab.
     *
     * @return radio button
     */
    public RadioButton getSelectedClustersRadioButton() {
        return this.selectedClustersRadioButton;
    }
    //
    /**
     * Returns the check box of the given content.
     *
     * @param aContent content
     * @return check box
     * @throws NullPointerException if the content is null
     */
    public CheckBox getContentCheckBox(ClusteringExportContent aContent) throws NullPointerException {
        return this.contentCheckBoxMap.get(Objects.requireNonNull(aContent, "Given content is null."));
    }
    //
    /**
     * Sets the tooltip text of the check box of the given content, e.g. the reason why it is disabled.
     *
     * @param aContent content
     * @param aText tooltip text
     * @throws NullPointerException if a parameter is null
     */
    public void setContentTooltipText(ClusteringExportContent aContent, String aText) throws NullPointerException {
        this.contentTooltipMap.get(Objects.requireNonNull(aContent, "Given content is null."))
                .setText(Objects.requireNonNull(aText, "Given text is null."));
    }
    //
    /**
     * Returns the tooltip text of the check box of the given content.
     *
     * @param aContent content
     * @return tooltip text
     * @throws NullPointerException if the content is null
     */
    public String getContentTooltipText(ClusteringExportContent aContent) throws NullPointerException {
        return this.contentTooltipMap.get(Objects.requireNonNull(aContent, "Given content is null.")).getText();
    }
    //
    /**
     * Returns the combo box of the fragmentation of the fragment profiles.
     *
     * @return combo box
     */
    public ComboBox<String> getFragmentationComboBox() {
        return this.fragmentationComboBox;
    }
    //
    /**
     * Returns the text field of the folder.
     *
     * @return text field
     */
    public TextField getFolderTextField() {
        return this.folderTextField;
    }
    //
    /**
     * Returns the button that opens the directory chooser.
     *
     * @return button
     */
    public Button getBrowseButton() {
        return this.browseButton;
    }
    //
    /**
     * Returns the line with the name of the new folder.
     *
     * @return label
     */
    public Label getNewFolderLabel() {
        return this.newFolderLabel;
    }
    //
    /**
     * Returns the button that closes the dialog without export.
     *
     * @return button
     */
    public Button getCancelButton() {
        return this.cancelButton;
    }
    //
    /**
     * Returns the button that starts the export.
     *
     * @return button
     */
    public Button getExportButton() {
        return this.exportButton;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Creates a bold row label.
     *
     * @param aText text
     * @return label
     */
    private static Label createRowLabel(String aText) {
        Label tmpLabel = new Label(aText);
        tmpLabel.setStyle(ClusteringDataExportView.ROW_LABEL_STYLE);
        return tmpLabel;
    }
    //
    /**
     * Creates the heading of a group of contents.
     *
     * @param aText text
     * @return label
     */
    private static Label createGroupLabel(String aText) {
        Label tmpLabel = new Label(aText);
        tmpLabel.setStyle(ClusteringDataExportView.GROUP_LABEL_STYLE);
        return tmpLabel;
    }
    //</editor-fold>
}
