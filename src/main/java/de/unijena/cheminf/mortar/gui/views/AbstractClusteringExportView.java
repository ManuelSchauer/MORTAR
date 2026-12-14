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
import de.unijena.cheminf.mortar.model.util.IDisplayEnum;

import javafx.geometry.Insets;
import javafx.geometry.Pos;
import javafx.scene.Node;
import javafx.scene.control.Button;
import javafx.scene.control.ComboBox;
import javafx.scene.control.Label;
import javafx.scene.control.RadioButton;
import javafx.scene.control.TextField;
import javafx.scene.control.ToggleGroup;
import javafx.scene.layout.BorderPane;
import javafx.scene.layout.ColumnConstraints;
import javafx.scene.layout.GridPane;
import javafx.scene.layout.HBox;
import javafx.scene.layout.Priority;
import javafx.scene.layout.Region;
import javafx.util.StringConverter;

import java.util.Objects;

/**
 * Common layout of the export dialogs of the clustering (File &gt; Export): a grid with bold row labels at the left,
 * four columns (label, control, a growing column and an extra column at the right); "Data" with the combo box of the
 * data and "Clusters" with the radio buttons "All" and "Selected only" (the clusters selected in the clustering tab) at
 * the top; the rows of the concrete dialog below them (see {@link #addRow(String, Node)} and {@link #getGrid()}); "Folder"
 * with a text field and "Browse...", below it the grey line with the name of the new folder (see
 * {@link #addFolderRowsAndButtons(String, String)}); "Cancel" and "Export" at the bottom right. All buttons have the
 * standard size. A concrete view adds its rows in its constructor and calls
 * {@link #addFolderRowsAndButtons(String, String)} at its end.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public abstract class AbstractClusteringExportView extends BorderPane {
    //<editor-fold desc="protected static final class constants" defaultstate="collapsed">
    /**
     * Style of the row labels.
     */
    protected static final String ROW_LABEL_STYLE = "-fx-font-weight: bold;";
    /**
     * Style of hint lines, e.g. file names and the line of the new folder.
     */
    protected static final String HINT_LABEL_STYLE = "-fx-text-fill: gray;";
    /**
     * Preferred width of the folder text field.
     */
    protected static final double FOLDER_TEXT_FIELD_PREF_WIDTH = 380.0;
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Grid of the rows.
     */
    private final GridPane grid;
    /**
     * Combo box of the data.
     */
    private final ComboBox<String> dataComboBox;
    /**
     * Radio button that uses all clusters.
     */
    private final RadioButton allClustersRadioButton;
    /**
     * Radio button that uses only the selected clusters.
     */
    private final RadioButton selectedClustersRadioButton;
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
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * Index of the next free row of the grid.
     */
    private int nextRow;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, lays out the rows "Data" and "Clusters" and creates the controls of the folder and the buttons, which
     * are laid out by {@link #addFolderRowsAndButtons(String, String)}.
     *
     * @param aDataTooltipText tooltip of the data combo box
     * @param anAllClustersTooltipText tooltip of "All"
     * @param aSelectedClustersTooltipText tooltip of "Selected only"
     * @throws NullPointerException if a text is null
     */
    protected AbstractClusteringExportView(String aDataTooltipText, String anAllClustersTooltipText, String aSelectedClustersTooltipText)
            throws NullPointerException {
        super();
        Objects.requireNonNull(aDataTooltipText, "Given text is null.");
        Objects.requireNonNull(anAllClustersTooltipText, "Given text is null.");
        Objects.requireNonNull(aSelectedClustersTooltipText, "Given text is null.");
        this.grid = new GridPane();
        this.grid.setHgap(GuiDefinitions.GUI_INSETS_VALUE);
        this.grid.setVgap(GuiDefinitions.GUI_SPACING_VALUE + 2.0);
        this.grid.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE));
        ColumnConstraints tmpLabelColumn = new ColumnConstraints();
        ColumnConstraints tmpControlColumn = new ColumnConstraints();
        ColumnConstraints tmpGrowingColumn = new ColumnConstraints();
        tmpGrowingColumn.setHgrow(Priority.ALWAYS);
        ColumnConstraints tmpExtraColumn = new ColumnConstraints();
        this.grid.getColumnConstraints().addAll(tmpLabelColumn, tmpControlColumn, tmpGrowingColumn, tmpExtraColumn);
        this.nextRow = 0;
        //data
        this.dataComboBox = new ComboBox<>();
        this.dataComboBox.setTooltip(GuiUtil.createTooltip(aDataTooltipText));
        this.dataComboBox.setMaxWidth(Double.MAX_VALUE);
        this.grid.add(AbstractClusteringExportView.createRowLabel(Message.get("ClusteringDataExportView.data.text")), 0, this.nextRow);
        this.grid.add(this.dataComboBox, 1, this.nextRow, 2, 1);
        this.nextRow++;
        //clusters: all or the selected ones
        ToggleGroup tmpClustersToggleGroup = new ToggleGroup();
        this.allClustersRadioButton = new RadioButton();
        this.allClustersRadioButton.setToggleGroup(tmpClustersToggleGroup);
        this.allClustersRadioButton.setTooltip(GuiUtil.createTooltip(anAllClustersTooltipText));
        this.allClustersRadioButton.setSelected(true);
        this.selectedClustersRadioButton = new RadioButton();
        this.selectedClustersRadioButton.setToggleGroup(tmpClustersToggleGroup);
        this.selectedClustersRadioButton.setTooltip(GuiUtil.createTooltip(aSelectedClustersTooltipText));
        HBox tmpClustersBox = new HBox(GuiDefinitions.GUI_INSETS_VALUE, this.allClustersRadioButton, this.selectedClustersRadioButton);
        tmpClustersBox.setAlignment(Pos.CENTER_LEFT);
        this.grid.add(AbstractClusteringExportView.createRowLabel(Message.get("ClusteringDataExportView.clusters.text")), 0, this.nextRow);
        this.grid.add(tmpClustersBox, 1, this.nextRow, 2, 1);
        this.nextRow++;
        //folder and buttons, laid out by addFolderRowsAndButtons()
        this.folderTextField = new TextField();
        this.folderTextField.setPrefWidth(AbstractClusteringExportView.FOLDER_TEXT_FIELD_PREF_WIDTH);
        this.browseButton = GuiUtil.getButtonOfStandardSize(Message.get("ClusteringDataExportView.browseButton.text"));
        this.browseButton.setTooltip(GuiUtil.createTooltip(Message.get("ClusteringDataExportView.browseButton.tooltip")));
        this.newFolderLabel = new Label();
        this.newFolderLabel.setStyle(AbstractClusteringExportView.HINT_LABEL_STYLE);
        this.cancelButton = GuiUtil.getButtonOfStandardSize(Message.get("ClusteringDataExportView.cancelButton.text"));
        this.cancelButton.setTooltip(GuiUtil.createTooltip(Message.get("ClusteringDataExportView.cancelButton.tooltip")));
        this.cancelButton.setCancelButton(true);
        this.exportButton = GuiUtil.getButtonOfStandardSize(Message.get("ClusteringDataExportView.exportButton.text"));
        this.exportButton.setDefaultButton(true);
        this.setCenter(this.grid);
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
     * Returns the radio button that uses all clusters.
     *
     * @return radio button
     */
    public RadioButton getAllClustersRadioButton() {
        return this.allClustersRadioButton;
    }
    //
    /**
     * Returns the radio button that uses only the clusters selected in the clustering tab.
     *
     * @return radio button
     */
    public RadioButton getSelectedClustersRadioButton() {
        return this.selectedClustersRadioButton;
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
    //<editor-fold desc="protected methods" defaultstate="collapsed">
    /**
     * Returns the grid of the rows, for rows that do not fit {@link #addRow(String, Node)}.
     *
     * @return grid
     */
    protected GridPane getGrid() {
        return this.grid;
    }
    //
    /**
     * Returns the index of the next free row of the grid and reserves it.
     *
     * @return row index
     */
    protected int takeNextRow() {
        return this.nextRow++;
    }
    //
    /**
     * Adds a row with the given bold label and the given node in the control column. The node does not span the growing
     * column, since the grid would add the widths of several nodes that span the same columns to its preferred width
     * (a dialog of more than 1300 pixels instead of about 650).
     *
     * @param aLabelText text of the row label, null for none
     * @param aNode node of the row
     * @return row index
     * @throws NullPointerException if the node is null
     */
    protected int addRow(String aLabelText, Node aNode) throws NullPointerException {
        Objects.requireNonNull(aNode, "Given node is null.");
        int tmpRow = this.takeNextRow();
        if (aLabelText != null) {
            Label tmpLabel = AbstractClusteringExportView.createRowLabel(aLabelText);
            tmpLabel.setLabelFor(aNode);
            this.grid.add(tmpLabel, 0, tmpRow);
        }
        this.grid.add(aNode, 1, tmpRow);
        return tmpRow;
    }
    //
    /**
     * Lays out the row "Folder" with the text field and "Browse...", the line of the new folder below it and the buttons
     * "Cancel" and "Export" at the bottom right; called at the end of the constructor of a concrete view.
     *
     * @param aFolderTooltipText tooltip of the folder text field
     * @param anExportTooltipText tooltip of "Export"
     * @throws NullPointerException if a text is null
     */
    protected final void addFolderRowsAndButtons(String aFolderTooltipText, String anExportTooltipText) throws NullPointerException {
        this.folderTextField.setTooltip(GuiUtil.createTooltip(Objects.requireNonNull(aFolderTooltipText, "Given text is null.")));
        this.exportButton.setTooltip(GuiUtil.createTooltip(Objects.requireNonNull(anExportTooltipText, "Given text is null.")));
        GridPane.setMargin(this.folderTextField, new Insets(GuiDefinitions.GUI_INSETS_VALUE, 0.0, 0.0, 0.0));
        GridPane.setMargin(this.browseButton, new Insets(GuiDefinitions.GUI_INSETS_VALUE, 0.0, 0.0, 0.0));
        Label tmpFolderLabel = AbstractClusteringExportView.createRowLabel(Message.get("ClusteringDataExportView.folder.text"));
        tmpFolderLabel.setLabelFor(this.folderTextField);
        GridPane.setMargin(tmpFolderLabel, new Insets(GuiDefinitions.GUI_INSETS_VALUE, 0.0, 0.0, 0.0));
        int tmpRow = this.takeNextRow();
        this.grid.add(tmpFolderLabel, 0, tmpRow);
        this.grid.add(this.folderTextField, 1, tmpRow, 2, 1);
        this.grid.add(this.browseButton, 3, tmpRow);
        this.grid.add(this.newFolderLabel, 1, this.takeNextRow(), 3, 1);
        HBox tmpButtonBox = new HBox(GuiDefinitions.GUI_SPACING_VALUE, this.cancelButton, this.exportButton);
        tmpButtonBox.setAlignment(Pos.CENTER_RIGHT);
        tmpButtonBox.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE));
        this.setBottom(tmpButtonBox);
    }
    //</editor-fold>
    //
    //<editor-fold desc="protected static methods" defaultstate="collapsed">
    /**
     * Creates a bold row label.
     *
     * @param aText text
     * @return label
     */
    protected static Label createRowLabel(String aText) {
        Label tmpLabel = new Label(aText);
        tmpLabel.setStyle(AbstractClusteringExportView.ROW_LABEL_STYLE);
        return tmpLabel;
    }
    //
    /**
     * Creates a grey hint label for a row of the control column that wraps its text at the width of the folder text
     * field, so that a long hint does not widen the dialog.
     *
     * @return label without text
     */
    protected static Label createWrappingHintLabel() {
        Label tmpLabel = AbstractClusteringExportView.createHintLabel("");
        tmpLabel.setWrapText(true);
        tmpLabel.setPrefWidth(AbstractClusteringExportView.FOLDER_TEXT_FIELD_PREF_WIDTH);
        tmpLabel.setMinHeight(Region.USE_PREF_SIZE);
        return tmpLabel;
    }
    //
    /**
     * Creates a converter that shows the display name of an option in a combo box; an option is not converted back.
     *
     * @param <T> type of the option
     * @return new converter
     */
    protected static <T extends IDisplayEnum> StringConverter<T> createDisplayNameConverter() {
        return new StringConverter<>() {
            @Override
            public String toString(T anOption) {
                return anOption == null ? "" : anOption.getDisplayName();
            }
            //
            @Override
            public T fromString(String aString) {
                return null;
            }
        };
    }
    //
    /**
     * Creates a grey hint label.
     *
     * @param aText text, may be empty
     * @return label
     */
    protected static Label createHintLabel(String aText) {
        Label tmpLabel = new Label(aText);
        tmpLabel.setStyle(AbstractClusteringExportView.HINT_LABEL_STYLE);
        return tmpLabel;
    }
    //</editor-fold>
}
