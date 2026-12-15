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

import de.unijena.cheminf.mortar.configuration.Configuration;
import de.unijena.cheminf.mortar.configuration.IConfiguration;
import de.unijena.cheminf.mortar.gui.util.GuiDefinitions;
import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;
import de.unijena.cheminf.mortar.model.util.PatternListSyntax;
import de.unijena.cheminf.mortar.model.util.SimplePatternListProperty;

import javafx.beans.InvalidationListener;
import javafx.beans.property.SimpleBooleanProperty;
import javafx.beans.property.SimpleStringProperty;
import javafx.beans.property.StringProperty;
import javafx.collections.FXCollections;
import javafx.collections.ObservableList;
import javafx.geometry.Bounds;
import javafx.geometry.Insets;
import javafx.geometry.Pos;
import javafx.scene.Node;
import javafx.scene.control.Alert;
import javafx.scene.control.Button;
import javafx.scene.control.ButtonBar;
import javafx.scene.control.ButtonType;
import javafx.scene.control.ContentDisplay;
import javafx.scene.control.Dialog;
import javafx.scene.control.DialogPane;
import javafx.scene.control.Label;
import javafx.scene.control.ListCell;
import javafx.scene.control.ListView;
import javafx.scene.control.TextArea;
import javafx.scene.control.TextField;
import javafx.scene.image.Image;
import javafx.scene.layout.BorderPane;
import javafx.scene.layout.HBox;
import javafx.scene.layout.Priority;
import javafx.scene.layout.Region;
import javafx.scene.layout.VBox;
import javafx.stage.FileChooser;
import javafx.stage.Modality;
import javafx.stage.Stage;
import javafx.stage.Window;

import java.io.File;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.charset.CharacterCodingException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Objects;
import java.util.Set;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Modal dialog for editing a pattern list (see {@link SimplePatternListProperty}), e.g. the SMARTS patterns of the
 * custom SMARTS fragmenter. The dialog is the same for all pattern syntaxes; the syntax (see {@link PatternListSyntax})
 * defines how a pattern is validated, the texts that describe the patterns, and the file name patterns offered for
 * import and export. Every pattern is shown in a row with a field for the pattern, a field for its optional name, and
 * buttons to move or remove it. Invalid patterns are highlighted while typing, with the message of the respective CDK
 * parser as tooltip, and the changes can only be applied while all non-empty rows are valid.
 * The return key in a field moves on to the next row and appends a new one after the last row. Only the visible rows
 * have controls, so that long pattern lists, e.g. imported from a file, do not slow down the dialog.
 * Patterns can be appended from a text file in the format of the property, and the patterns can be exported in this
 * format. The dialog returns the new pattern list text if the changes are applied and no result if they are cancelled;
 * empty rows are dropped and comments are not kept.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class PatternListEditorView extends Dialog<String> {
    //<editor-fold desc="Private static final constants">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(PatternListEditorView.class.getName());

    /**
     * Style of a text field with an invalid entry.
     */
    private static final String INVALID_FIELD_STYLE = "-fx-text-box-border: red; -fx-focus-color: red; -fx-control-inner-background: #ffecec;";

    /**
     * Preferred width of the pattern fields.
     */
    private static final double PATTERN_FIELD_PREF_WIDTH = 380.0;

    /**
     * Preferred width of the name fields.
     */
    private static final double NAME_FIELD_PREF_WIDTH = 220.0;

    /**
     * Width of the buttons of a row.
     */
    private static final double ROW_BUTTON_WIDTH = 32.0;

    /**
     * Preferred width of the dialog content.
     */
    private static final double CONTENT_PREF_WIDTH = 820.0;

    /**
     * Preferred height of the dialog content.
     */
    private static final double CONTENT_PREF_HEIGHT = 480.0;

    /**
     * Maximum number of layout passes of the list view that are done to find the cell of a row that should get the
     * input focus, see {@link #focusRow(PatternRow)}.
     */
    private static final int MAXIMUM_NUMBER_OF_LAYOUT_PASSES = 6;
    //</editor-fold>
    //
    //<editor-fold desc="Private final variables">
    /**
     * The pattern rows, in pattern order.
     */
    private final ObservableList<PatternRow> rows;

    /**
     * List view of the rows. It creates controls only for the visible rows, so that the dialog stays usable with
     * thousands of patterns.
     */
    private final ListView<PatternRow> rowsListView;

    /**
     * Whether at least one non-empty row is invalid.
     */
    private final SimpleBooleanProperty hasInvalidRows;

    /**
     * Recent directory path setting of the application used for the file choosers, may be null.
     */
    private final StringProperty recentDirectoryPathProperty;

    /**
     * Syntax of the patterns, which defines their validation and the syntax-dependent texts of the dialog.
     */
    private final PatternListSyntax syntax;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor">
    /**
     * Constructor, creates the dialog with one row per pattern of the given text, or one empty row if the text holds no
     * patterns. Call {@link #showAndWait()} to show it.
     *
     * @param anOwner owner window of the dialog, may be null
     * @param aPatternListText the current pattern list text
     * @param aSyntax the syntax of the patterns
     * @param aRecentDirectoryPathProperty recent directory path setting that the file choosers start in and update; may
     *                                     be null, then the user home directory is used
     * @throws NullPointerException if the given pattern list text or syntax is null
     */
    public PatternListEditorView(Window anOwner, String aPatternListText, PatternListSyntax aSyntax,
                                 StringProperty aRecentDirectoryPathProperty) throws NullPointerException {
        super();
        Objects.requireNonNull(aPatternListText, "Given pattern list text is null.");
        this.syntax = Objects.requireNonNull(aSyntax, "Given syntax is null.");
        this.recentDirectoryPathProperty = aRecentDirectoryPathProperty;
        this.hasInvalidRows = new SimpleBooleanProperty(false);
        if (!Objects.isNull(anOwner)) {
            this.initOwner(anOwner);
        }
        this.initModality(Modality.WINDOW_MODAL);
        this.setResizable(true);
        this.setTitle(this.syntax.getText("Editor.title"));
        this.setHeaderText(this.syntax.getText("Editor.headerText"));
        DialogPane tmpDialogPane = this.getDialogPane();
        //rows
        this.rows = FXCollections.observableArrayList();
        this.rowsListView = new ListView<>(this.rows);
        this.rowsListView.setCellFactory(aListView -> new PatternRowCell());
        //the list itself is no control to work with, only the fields and buttons of its rows are
        this.rowsListView.setFocusTraversable(false);
        //column headers, aligned with the fields of the rows
        Label tmpPatternHeader = new Label(this.syntax.getText("Editor.patternColumn"));
        tmpPatternHeader.setMaxWidth(Double.MAX_VALUE);
        HBox.setHgrow(tmpPatternHeader, Priority.ALWAYS);
        Label tmpNameHeader = new Label(Message.get("PatternListEditorView.nameColumn.text"));
        tmpNameHeader.setPrefWidth(PatternListEditorView.NAME_FIELD_PREF_WIDTH);
        tmpNameHeader.setMinWidth(PatternListEditorView.NAME_FIELD_PREF_WIDTH);
        Region tmpButtonsSpacer = new Region();
        tmpButtonsSpacer.setMinWidth(3 * PatternListEditorView.ROW_BUTTON_WIDTH + 3 * GuiDefinitions.GUI_SPACING_VALUE);
        HBox tmpHeaderBox = new HBox(GuiDefinitions.GUI_SPACING_VALUE, tmpPatternHeader, tmpNameHeader, tmpButtonsSpacer);
        //padding of the cells and border of the list view
        tmpHeaderBox.setPadding(new Insets(0, GuiDefinitions.GUI_INSETS_VALUE, GuiDefinitions.GUI_SPACING_VALUE,
                GuiDefinitions.GUI_SPACING_VALUE + 1));
        //tool buttons
        Button tmpAddRowButton = new Button(Message.get("PatternListEditorView.addRowButton.text"));
        tmpAddRowButton.setTooltip(GuiUtil.createTooltip(this.syntax.getText("Editor.addRowButton.tooltip")));
        tmpAddRowButton.setStyle("-fx-font-weight: bold");
        tmpAddRowButton.setMinWidth(GuiDefinitions.GUI_PIPELINE_SETTINGS_VIEW_BUTTON_WIDTH_VALUE);
        tmpAddRowButton.setOnAction(anEvent -> {
            PatternRow tmpRow = this.addRow("", "");
            this.updateValidity();
            this.focusRow(tmpRow);
        });
        Button tmpImportButton = new Button(Message.get("PatternListEditorView.importButton.text"));
        tmpImportButton.setTooltip(GuiUtil.createTooltip(this.syntax.getText("Editor.importButton.tooltip")));
        tmpImportButton.setOnAction(anEvent -> this.importPatterns());
        Button tmpExportButton = new Button(Message.get("PatternListEditorView.exportButton.text"));
        tmpExportButton.setTooltip(GuiUtil.createTooltip(this.syntax.getText("Editor.exportButton.tooltip")));
        tmpExportButton.setOnAction(anEvent -> this.exportPatterns());
        tmpExportButton.disableProperty().bind(this.hasInvalidRows);
        Button tmpRemoveAllButton = new Button(Message.get("PatternListEditorView.removeAllButton.text"));
        tmpRemoveAllButton.setTooltip(GuiUtil.createTooltip(this.syntax.getText("Editor.removeAllButton.tooltip")));
        tmpRemoveAllButton.setOnAction(anEvent -> {
            this.rows.clear();
            this.updateValidity();
        });
        HBox tmpToolBox = new HBox(GuiDefinitions.GUI_SPACING_VALUE, tmpAddRowButton, tmpImportButton, tmpExportButton,
                tmpRemoveAllButton);
        tmpToolBox.setAlignment(Pos.CENTER_LEFT);
        Label tmpInvalidRowsHint = new Label(this.syntax.getText("Editor.invalidRowsHint"));
        tmpInvalidRowsHint.setStyle("-fx-text-fill: red;");
        tmpInvalidRowsHint.visibleProperty().bind(this.hasInvalidRows);
        tmpInvalidRowsHint.managedProperty().bind(this.hasInvalidRows);
        VBox tmpBottomBox = new VBox(GuiDefinitions.GUI_SPACING_VALUE, tmpToolBox, tmpInvalidRowsHint);
        tmpBottomBox.setPadding(new Insets(GuiDefinitions.GUI_SPACING_VALUE, 0, 0, 0));
        BorderPane tmpContentPane = new BorderPane(this.rowsListView, tmpHeaderBox, null, tmpBottomBox, null);
        tmpContentPane.setPrefSize(PatternListEditorView.CONTENT_PREF_WIDTH, PatternListEditorView.CONTENT_PREF_HEIGHT);
        tmpDialogPane.setContent(tmpContentPane);
        //apply and cancel buttons
        ButtonType tmpApplyButtonType = new ButtonType(Message.get("PatternListEditorView.applyButton.text"),
                ButtonBar.ButtonData.OK_DONE);
        ButtonType tmpCancelButtonType = new ButtonType(Message.get("PatternListEditorView.cancelButton.text"),
                ButtonBar.ButtonData.CANCEL_CLOSE);
        tmpDialogPane.getButtonTypes().addAll(tmpApplyButtonType, tmpCancelButtonType);
        tmpDialogPane.lookupButton(tmpApplyButtonType).disableProperty().bind(this.hasInvalidRows);
        this.setResultConverter(aButtonType -> aButtonType == tmpApplyButtonType ? this.getPatternListText() : null);
        PatternListEditorView.addIcon((Stage) tmpDialogPane.getScene().getWindow());
        //initial rows
        List<SimplePatternListProperty.PatternEntry> tmpEntries = SimplePatternListProperty.parseEntries(aPatternListText, this.syntax);
        List<PatternRow> tmpInitialRows = new ArrayList<>(tmpEntries.size());
        for (SimplePatternListProperty.PatternEntry tmpEntry : tmpEntries) {
            tmpInitialRows.add(new PatternRow(tmpEntry.pattern(), tmpEntry.name()));
        }
        this.rows.addAll(tmpInitialRows);
        if (this.rows.isEmpty()) {
            this.addRow("", "");
        }
        this.updateValidity();
    }
    //</editor-fold>
    //
    //<editor-fold desc="Private methods">
    /**
     * Appends a row with the given pattern and name.
     *
     * @param aPattern pattern, may be empty
     * @param aName name, may be empty
     * @return the new row
     */
    private PatternRow addRow(String aPattern, String aName) {
        PatternRow tmpRow = new PatternRow(aPattern, aName);
        this.rows.add(tmpRow);
        return tmpRow;
    }

    /**
     * Moves the given row up or down by the given offset, if possible.
     *
     * @param aRow the row to move
     * @param anOffset -1 to move it up, 1 to move it down
     */
    private void moveRow(PatternRow aRow, int anOffset) {
        int tmpIndex = this.rows.indexOf(aRow);
        int tmpNewIndex = tmpIndex + anOffset;
        if (tmpIndex < 0 || tmpNewIndex < 0 || tmpNewIndex >= this.rows.size()) {
            return;
        }
        this.rows.remove(tmpIndex);
        this.rows.add(tmpNewIndex, aRow);
    }

    /**
     * Moves the input focus from the given row to the pattern field of the next row. If the given row is the last one,
     * a new empty row is appended for this, unless the given row is empty itself.
     *
     * @param aRow the row whose field the return key was pressed in, may be null
     */
    private void goToNextRow(PatternRow aRow) {
        int tmpIndex = this.rows.indexOf(aRow);
        if (tmpIndex < 0) {
            return;
        }
        if (tmpIndex < this.rows.size() - 1) {
            this.focusRow(this.rows.get(tmpIndex + 1));
        } else if (!aRow.isEmpty()) {
            PatternRow tmpNewRow = this.addRow("", "");
            this.updateValidity();
            this.focusRow(tmpNewRow);
        }
    }

    /**
     * Sets the input focus to the pattern field of the given row and scrolls the list to the row if it is not shown.
     *
     * @param aRow the row to focus
     */
    private void focusRow(PatternRow aRow) {
        int tmpIndex = this.rows.indexOf(aRow);
        if (tmpIndex < 0) {
            return;
        }
        //the list view assigns its cells to the rows when it is laid out, so a row that was just added or is scrolled
        // out of view has no cell yet. The pending layout is therefore done here, and repeated until the same cell
        // shows the row in two passes in a row, so that the focus does not go to a cell that is exchanged afterwards
        PatternRowCell tmpCell = null;
        boolean tmpIsScrolled = false;
        for (int i = 0; i < PatternListEditorView.MAXIMUM_NUMBER_OF_LAYOUT_PASSES; i++) {
            this.rowsListView.applyCss();
            this.rowsListView.layout();
            PatternRowCell tmpCellOfPass = this.getShownCell(aRow);
            if (Objects.isNull(tmpCellOfPass) && !tmpIsScrolled) {
                this.rowsListView.scrollTo(tmpIndex);
                tmpIsScrolled = true;
            } else if (!Objects.isNull(tmpCellOfPass) && tmpCellOfPass == tmpCell) {
                break;
            }
            tmpCell = tmpCellOfPass;
        }
        if (!Objects.isNull(tmpCell)) {
            tmpCell.patternField.requestFocus();
        }
    }

    /**
     * Returns the cell that shows the given row completely, i.e. not cut off at the upper or lower edge of the list.
     *
     * @param aRow the row
     * @return the cell of the row, null if the row is not shown completely at the moment
     */
    private PatternRowCell getShownCell(PatternRow aRow) {
        Bounds tmpListBounds = this.rowsListView.localToScene(this.rowsListView.getBoundsInLocal());
        for (Node tmpNode : this.rowsListView.lookupAll(".list-cell")) {
            if (tmpNode instanceof PatternRowCell tmpCell && tmpCell.boundRow == aRow
                    && PatternListEditorView.isShown(tmpCell)) {
                Bounds tmpCellBounds = tmpCell.localToScene(tmpCell.getBoundsInLocal());
                if (tmpCellBounds.getMinY() >= tmpListBounds.getMinY() && tmpCellBounds.getMaxY() <= tmpListBounds.getMaxY()) {
                    return tmpCell;
                }
            }
        }
        return null;
    }

    /**
     * Updates whether at least one row is invalid; empty rows are valid.
     */
    private void updateValidity() {
        boolean tmpHasInvalidRows = false;
        for (PatternRow tmpRow : this.rows) {
            if (!tmpRow.isValid()) {
                tmpHasInvalidRows = true;
                break;
            }
        }
        this.hasInvalidRows.set(tmpHasInvalidRows);
    }

    /**
     * Returns the pattern list text of all non-empty rows, which must be valid.
     *
     * @return pattern list text
     */
    private String getPatternListText() {
        List<SimplePatternListProperty.PatternEntry> tmpEntries = new ArrayList<>(this.rows.size());
        for (PatternRow tmpRow : this.rows) {
            if (!tmpRow.isEmpty()) {
                tmpEntries.add(new SimplePatternListProperty.PatternEntry(tmpRow.getPattern(), tmpRow.getName()));
            }
        }
        return SimplePatternListProperty.toText(tmpEntries);
    }

    /**
     * Lets the user choose a text file and appends its valid patterns that are not in the list yet. Afterwards, a
     * summary lists every skipped line with its line number and the reason.
     */
    private void importPatterns() {
        FileChooser tmpFileChooser = this.createFileChooser(this.syntax.getText("Editor.importTitle"));
        File tmpFile = tmpFileChooser.showOpenDialog(this.getDialogPane().getScene().getWindow());
        if (Objects.isNull(tmpFile)) {
            return;
        }
        this.updateRecentDirectory(tmpFile);
        String tmpText;
        try {
            tmpText = PatternListEditorView.readTextFile(tmpFile);
        } catch (IOException | SecurityException anException) {
            PatternListEditorView.LOGGER.log(Level.WARNING, anException.toString(), anException);
            GuiUtil.guiExceptionAlert(Message.get("Error.ExceptionAlert.Title"),
                    Message.get("PatternListEditorView.importError.header"),
                    anException.toString(),
                    anException);
            return;
        }
        //empty rows would end up between the existing and the imported patterns
        this.rows.removeIf(PatternRow::isEmpty);
        Set<String> tmpPatternsInList = new HashSet<>();
        for (PatternRow tmpRow : this.rows) {
            tmpPatternsInList.add(tmpRow.getPattern());
        }
        List<PatternRow> tmpImportedRows = new ArrayList<>();
        List<SimplePatternListProperty.ParsedLine> tmpSkippedLines = new ArrayList<>(0);
        int tmpImportedCount = 0;
        for (SimplePatternListProperty.ParsedLine tmpLine : SimplePatternListProperty.parseLines(tmpText, this.syntax)) {
            if (!tmpLine.isValid()) {
                tmpSkippedLines.add(tmpLine);
            } else if (!tmpPatternsInList.add(tmpLine.entry().pattern())) {
                tmpSkippedLines.add(new SimplePatternListProperty.ParsedLine(tmpLine.lineNumber(), tmpLine.line(),
                        null, this.syntax.getText("Editor.importSummary.duplicate")));
            } else {
                tmpImportedRows.add(new PatternRow(tmpLine.entry().pattern(), tmpLine.entry().name()));
                tmpImportedCount++;
            }
        }
        //added at once, so that the list view is updated only once
        this.rows.addAll(tmpImportedRows);
        if (this.rows.isEmpty()) {
            this.addRow("", "");
        }
        this.updateValidity();
        PatternListEditorView.LOGGER.log(Level.INFO, "Imported {0} {1} patterns from {2}, {3} lines skipped.",
                new Object[] {tmpImportedCount, this.syntax.name(), tmpFile.getAbsolutePath(), tmpSkippedLines.size()});
        this.showImportSummary(tmpFile.getName(), tmpImportedCount, tmpSkippedLines);
    }

    /**
     * Shows a summary of an import with all skipped lines in an expanded details area.
     *
     * @param aFileName name of the imported file
     * @param anImportedCount number of imported patterns
     * @param aSkippedLineList skipped lines with the reasons
     */
    private void showImportSummary(String aFileName, int anImportedCount, List<SimplePatternListProperty.ParsedLine> aSkippedLineList) {
        Alert tmpAlert = new Alert(aSkippedLineList.isEmpty() ? Alert.AlertType.INFORMATION : Alert.AlertType.WARNING);
        tmpAlert.initOwner(this.getDialogPane().getScene().getWindow());
        tmpAlert.setTitle(this.syntax.getText("Editor.importSummary.title"));
        tmpAlert.setHeaderText(String.format(this.syntax.getText("Editor.importSummary.header"),
                anImportedCount, aFileName));
        if (aSkippedLineList.isEmpty()) {
            tmpAlert.setContentText(this.syntax.getText("Editor.importSummary.allImported"));
        } else {
            tmpAlert.setContentText(String.format(Message.get("PatternListEditorView.importSummary.linesSkipped"),
                    aSkippedLineList.size()));
            TextArea tmpTextArea = new TextArea(SimplePatternListProperty.describeInvalidLines(aSkippedLineList));
            tmpTextArea.setEditable(false);
            tmpTextArea.setWrapText(false);
            tmpTextArea.setMaxWidth(Double.MAX_VALUE);
            tmpTextArea.setMaxHeight(Double.MAX_VALUE);
            VBox.setVgrow(tmpTextArea, Priority.ALWAYS);
            VBox tmpDetailsBox = new VBox(GuiDefinitions.GUI_SPACING_VALUE,
                    new Label(Message.get("PatternListEditorView.importSummary.detailsLabel")), tmpTextArea);
            tmpDetailsBox.setMaxWidth(Double.MAX_VALUE);
            tmpAlert.getDialogPane().setExpandableContent(tmpDetailsBox);
            tmpAlert.getDialogPane().setExpanded(true);
            tmpAlert.setResizable(true);
        }
        tmpAlert.getDialogPane().setMinHeight(Region.USE_PREF_SIZE);
        tmpAlert.getDialogPane().setMinWidth(Region.USE_PREF_SIZE);
        PatternListEditorView.addIcon((Stage) tmpAlert.getDialogPane().getScene().getWindow());
        tmpAlert.showAndWait();
    }

    /**
     * Lets the user choose a file and writes the patterns into it, preceded by a comment line that describes the format.
     */
    private void exportPatterns() {
        FileChooser tmpFileChooser = this.createFileChooser(this.syntax.getText("Editor.exportTitle"));
        tmpFileChooser.setInitialFileName(this.syntax.getText("Editor.exportFile.defaultName"));
        File tmpFile = tmpFileChooser.showSaveDialog(this.getDialogPane().getScene().getWindow());
        if (Objects.isNull(tmpFile)) {
            return;
        }
        this.updateRecentDirectory(tmpFile);
        String tmpContent = SimplePatternListProperty.COMMENT_LINE_PREFIX + " "
                + this.syntax.getText("Editor.exportFile.header")
                + SimplePatternListProperty.LINE_SEPARATOR
                + this.getPatternListText()
                + SimplePatternListProperty.LINE_SEPARATOR;
        try {
            Files.writeString(tmpFile.toPath(), tmpContent, StandardCharsets.UTF_8);
        } catch (IOException | SecurityException anException) {
            PatternListEditorView.LOGGER.log(Level.WARNING, anException.toString(), anException);
            GuiUtil.guiExceptionAlert(Message.get("Error.ExceptionAlert.Title"),
                    Message.get("PatternListEditorView.exportError.header"),
                    anException.toString(),
                    anException);
        }
    }

    /**
     * Creates a file chooser for text files that starts in the recent directory and offers the file name patterns of
     * the syntax.
     *
     * @param aTitle title of the file chooser
     * @return file chooser
     */
    private FileChooser createFileChooser(String aTitle) {
        FileChooser tmpFileChooser = new FileChooser();
        tmpFileChooser.setTitle(aTitle);
        tmpFileChooser.getExtensionFilters().addAll(
                new FileChooser.ExtensionFilter(Message.get("PatternListEditorView.fileChooser.textFilesDescription"),
                        this.syntax.getFileNamePatterns()),
                new FileChooser.ExtensionFilter(Message.get("PatternListEditorView.fileChooser.allFilesDescription"),
                        "*.*"));
        File tmpDirectory = null;
        if (!Objects.isNull(this.recentDirectoryPathProperty) && !Objects.isNull(this.recentDirectoryPathProperty.get())) {
            tmpDirectory = new File(this.recentDirectoryPathProperty.get());
        }
        if (Objects.isNull(tmpDirectory) || !tmpDirectory.isDirectory()) {
            tmpDirectory = new File(SettingsContainer.RECENT_DIRECTORY_PATH_SETTING_DEFAULT);
        }
        if (tmpDirectory.isDirectory()) {
            tmpFileChooser.setInitialDirectory(tmpDirectory);
        }
        return tmpFileChooser;
    }

    /**
     * Sets the recent directory path setting to the directory of the given file, if the setting is available and
     * accepts the path.
     *
     * @param aFile the chosen file
     */
    private void updateRecentDirectory(File aFile) {
        if (Objects.isNull(this.recentDirectoryPathProperty) || Objects.isNull(aFile.getParent())) {
            return;
        }
        try {
            this.recentDirectoryPathProperty.set(aFile.getParent() + File.separator);
        } catch (IllegalArgumentException anException) {
            //the setting rejects some paths, e.g. with characters that cannot be persisted; it is logged by the setting
            PatternListEditorView.LOGGER.log(Level.FINE, anException.toString(), anException);
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="Private static methods">
    /**
     * Returns whether the given node and all of its parents are visible. The list view also keeps cells that it does
     * not show, e.g. one that it only uses to measure the height of the rows; these are in an invisible parent.
     *
     * @param aNode the node
     * @return true if neither the node nor one of its parents is set invisible
     */
    private static boolean isShown(Node aNode) {
        for (Node tmpNode = aNode; !Objects.isNull(tmpNode); tmpNode = tmpNode.getParent()) {
            if (!tmpNode.isVisible()) {
                return false;
            }
        }
        return true;
    }

    /**
     * Reads the given text file as UTF-8 or, if it is no valid UTF-8 text, as ISO-8859-1.
     *
     * @param aFile the file
     * @return the content of the file
     * @throws IOException if the file cannot be read
     */
    private static String readTextFile(File aFile) throws IOException {
        byte[] tmpBytes = Files.readAllBytes(aFile.toPath());
        try {
            return StandardCharsets.UTF_8.newDecoder().decode(ByteBuffer.wrap(tmpBytes)).toString();
        } catch (CharacterCodingException anException) {
            PatternListEditorView.LOGGER.log(Level.INFO, "File {0} is no valid UTF-8 text and is read as ISO-8859-1.",
                    aFile.getAbsolutePath());
            return new String(tmpBytes, StandardCharsets.ISO_8859_1);
        }
    }

    /**
     * Adds the MORTAR icon to the given dialog stage, as done for the alerts of the application.
     *
     * @param aStage the stage of a dialog
     */
    private static void addIcon(Stage aStage) {
        try {
            IConfiguration tmpConfiguration = Configuration.getInstance();
            String tmpIconURL = PatternListEditorView.class.getClassLoader().getResource(
                    tmpConfiguration.getProperty("mortar.imagesFolder")
                            + tmpConfiguration.getProperty("mortar.logo.icon.name")).toExternalForm();
            aStage.getIcons().add(new Image(tmpIconURL));
        } catch (IOException | NullPointerException anException) {
            PatternListEditorView.LOGGER.log(Level.WARNING, anException.toString(), anException);
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="Class PatternRow">
    /**
     * One pattern of the list, i.e. the content of one row of the dialog: the pattern and the name as the user
     * typed them, and the problems found in them. The row is validated whenever its content changes. It holds no
     * controls, these belong to the cell that currently shows the row (see {@link PatternRowCell}).
     */
    private final class PatternRow {
        /**
         * The pattern as typed.
         */
        private final SimpleStringProperty pattern;
        /**
         * The optional name as typed.
         */
        private final SimpleStringProperty name;
        /**
         * Description of the problem of the pattern, null if it is valid or the row is empty.
         */
        private final SimpleStringProperty patternError;
        /**
         * Description of the problem of the name, null if it is valid.
         */
        private final SimpleStringProperty nameError;
        /**
         * Constructor.
         *
         * @param aPattern pattern, may be empty
         * @param aName name, may be empty
         */
        private PatternRow(String aPattern, String aName) {
            this.pattern = new SimpleStringProperty(aPattern);
            this.name = new SimpleStringProperty(aName);
            this.patternError = new SimpleStringProperty(null);
            this.nameError = new SimpleStringProperty(null);
            this.pattern.addListener((anObservable, anOldValue, aNewValue) -> {
                this.validate();
                PatternListEditorView.this.updateValidity();
            });
            this.name.addListener((anObservable, anOldValue, aNewValue) -> {
                this.validate();
                PatternListEditorView.this.updateValidity();
            });
            this.validate();
        }
        //
        /**
         * Returns the pattern without leading and trailing whitespace.
         *
         * @return pattern, may be empty
         */
        private String getPattern() {
            return Objects.requireNonNullElse(this.pattern.get(), "").strip();
        }
        //
        /**
         * Returns the name without leading and trailing whitespace.
         *
         * @return name, may be empty
         */
        private String getName() {
            return Objects.requireNonNullElse(this.name.get(), "").strip();
        }
        //
        /**
         * Returns whether both the pattern and the name are empty.
         *
         * @return true if the row is empty
         */
        private boolean isEmpty() {
            return this.getPattern().isEmpty() && this.getName().isEmpty();
        }
        //
        /**
         * Returns whether the row is valid or empty.
         *
         * @return true if the row has no problem
         */
        private boolean isValid() {
            return Objects.isNull(this.patternError.get()) && Objects.isNull(this.nameError.get());
        }
        //
        /**
         * Validates the pattern with the syntax of the dialog and the name and stores the descriptions of their problems.
         */
        private void validate() {
            this.patternError.set(this.isEmpty() ? null : PatternListEditorView.this.syntax.validatePattern(this.getPattern()));
            this.nameError.set(SimplePatternListProperty.validateName(Objects.requireNonNullElse(this.name.get(), "")));
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="Class PatternRowCell">
    /**
     * Cell of the list view that shows one row, with fields for the pattern and the name and buttons to move the
     * row up or down and to remove it. The list view creates cells only for the visible rows and reuses them while
     * scrolling, so a cell is bound to the row it currently shows. Invalid fields are marked with a style and a tooltip
     * that describes the problem. The return key in a field moves on to the next row instead of applying the dialog.
     */
    private final class PatternRowCell extends ListCell<PatternRow> {
        /**
         * Field for the pattern.
         */
        private final TextField patternField;
        /**
         * Field for the optional name.
         */
        private final TextField nameField;
        /**
         * Container of the controls of the cell.
         */
        private final HBox controlsBox;
        /**
         * Updates the marking of invalid fields when the problems of the shown row change.
         */
        private final InvalidationListener errorListener;
        /**
         * The row whose content the fields are currently bound to, null if the cell is empty.
         */
        private PatternRow boundRow;
        /**
         * Constructor.
         */
        private PatternRowCell() {
            super();
            this.patternField = new TextField();
            this.patternField.setPromptText(PatternListEditorView.this.syntax.getText("Editor.patternField.promptText"));
            this.patternField.setPrefWidth(PatternListEditorView.PATTERN_FIELD_PREF_WIDTH);
            HBox.setHgrow(this.patternField, Priority.ALWAYS);
            this.nameField = new TextField();
            this.nameField.setPromptText(Message.get("PatternListEditorView.nameField.promptText"));
            this.nameField.setPrefWidth(PatternListEditorView.NAME_FIELD_PREF_WIDTH);
            this.nameField.setMinWidth(PatternListEditorView.NAME_FIELD_PREF_WIDTH);
            //a field with an action handler consumes the return key, which would trigger the apply button otherwise
            this.patternField.setOnAction(anEvent -> PatternListEditorView.this.goToNextRow(this.boundRow));
            this.nameField.setOnAction(anEvent -> PatternListEditorView.this.goToNextRow(this.boundRow));
            Button tmpMoveUpButton = this.createButton("moveUpButton");
            tmpMoveUpButton.setOnAction(anEvent -> PatternListEditorView.this.moveRow(this.boundRow, -1));
            Button tmpMoveDownButton = this.createButton("moveDownButton");
            tmpMoveDownButton.setOnAction(anEvent -> PatternListEditorView.this.moveRow(this.boundRow, 1));
            Button tmpRemoveButton = this.createButton("removeRowButton");
            tmpRemoveButton.setStyle("-fx-font-weight: bold");
            tmpRemoveButton.setOnAction(anEvent -> {
                PatternListEditorView.this.rows.remove(this.boundRow);
                PatternListEditorView.this.updateValidity();
            });
            this.controlsBox = new HBox(GuiDefinitions.GUI_SPACING_VALUE, this.patternField, this.nameField,
                    tmpMoveUpButton, tmpMoveDownButton, tmpRemoveButton);
            this.controlsBox.setAlignment(Pos.CENTER_LEFT);
            this.errorListener = anObservable -> this.showErrors();
            this.setText(null);
            this.setContentDisplay(ContentDisplay.GRAPHIC_ONLY);
            this.setPadding(new Insets(GuiDefinitions.GUI_SPACING_VALUE / 2.0, GuiDefinitions.GUI_SPACING_VALUE,
                    GuiDefinitions.GUI_SPACING_VALUE / 2.0, GuiDefinitions.GUI_SPACING_VALUE));
        }
        //
        @Override
        protected void updateItem(PatternRow aRow, boolean isEmpty) {
            super.updateItem(aRow, isEmpty);
            PatternRow tmpRow = isEmpty ? null : aRow;
            if (tmpRow != this.boundRow) {
                if (!Objects.isNull(this.boundRow)) {
                    this.patternField.textProperty().unbindBidirectional(this.boundRow.pattern);
                    this.nameField.textProperty().unbindBidirectional(this.boundRow.name);
                    this.boundRow.patternError.removeListener(this.errorListener);
                    this.boundRow.nameError.removeListener(this.errorListener);
                }
                this.boundRow = tmpRow;
                if (!Objects.isNull(tmpRow)) {
                    //the fields take over the content of the row
                    this.patternField.textProperty().bindBidirectional(tmpRow.pattern);
                    this.nameField.textProperty().bindBidirectional(tmpRow.name);
                    tmpRow.patternError.addListener(this.errorListener);
                    tmpRow.nameError.addListener(this.errorListener);
                    this.showErrors();
                }
            }
            this.setGraphic(Objects.isNull(tmpRow) ? null : this.controlsBox);
        }
        //
        @Override
        public void updateSelected(boolean isSelected) {
            //the rows are no selectable items, so a cell never gets the appearance of a selected one
            super.updateSelected(false);
        }
        //
        /**
         * Marks the fields whose content is invalid in the shown row with a style and a tooltip that describes the
         * problem, and removes the marking from valid ones.
         */
        private void showErrors() {
            if (Objects.isNull(this.boundRow)) {
                return;
            }
            String tmpPatternError = this.boundRow.patternError.get();
            String tmpNameError = this.boundRow.nameError.get();
            this.patternField.setStyle(Objects.isNull(tmpPatternError) ? "" : PatternListEditorView.INVALID_FIELD_STYLE);
            this.patternField.setTooltip(Objects.isNull(tmpPatternError) ? null : GuiUtil.createTooltip(tmpPatternError));
            this.nameField.setStyle(Objects.isNull(tmpNameError) ? "" : PatternListEditorView.INVALID_FIELD_STYLE);
            this.nameField.setTooltip(GuiUtil.createTooltip(Objects.isNull(tmpNameError)
                    ? PatternListEditorView.this.syntax.getText("Editor.nameField.tooltip") : tmpNameError));
        }
        //
        /**
         * Creates a small button of the cell with the text of the given key in the messages of the dialog and the
         * tooltip of the given key in the texts of the syntax.
         *
         * @param aKey key of the button, e.g. "moveUpButton", without the prefix and without ".text" and ".tooltip"
         * @return the button
         */
        private Button createButton(String aKey) {
            Button tmpButton = new Button(Message.get("PatternListEditorView." + aKey + ".text"));
            tmpButton.setTooltip(GuiUtil.createTooltip(PatternListEditorView.this.syntax.getText("Editor." + aKey + ".tooltip")));
            tmpButton.setMinWidth(PatternListEditorView.ROW_BUTTON_WIDTH);
            tmpButton.setPrefWidth(PatternListEditorView.ROW_BUTTON_WIDTH);
            tmpButton.setMaxWidth(PatternListEditorView.ROW_BUTTON_WIDTH);
            return tmpButton;
        }
    }
    //</editor-fold>
}
