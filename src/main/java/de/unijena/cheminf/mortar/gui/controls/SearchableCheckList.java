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

package de.unijena.cheminf.mortar.gui.controls;

import de.unijena.cheminf.mortar.gui.util.GuiDefinitions;
import de.unijena.cheminf.mortar.gui.util.GuiUtil;

import javafx.beans.property.BooleanProperty;
import javafx.collections.FXCollections;
import javafx.collections.transformation.FilteredList;
import javafx.scene.control.CheckBox;
import javafx.scene.control.ListCell;
import javafx.scene.control.ListView;
import javafx.scene.control.TextField;
import javafx.scene.layout.VBox;

import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Objects;
import java.util.function.Function;

/**
 * List of entries with a check box each and a search field above it that filters the list: an entry is shown if its
 * search text contains the text of the search field (ignoring case and leading and trailing white space). The check
 * boxes are bound bidirectionally to boolean properties of the entries, so a change of a check box changes the property
 * and vice versa; filtering does not change the check boxes. Standard controls only (text field, list view with cells
 * of a check box, like a {@code CheckBoxListCell}, which, however, does not unbind its check box when it becomes
 * empty). {@link #dispose()} removes all bindings to the properties of the entries, e.g. when the window of the list
 * is closed, so that no binding of the closed list remains at the long-lived properties.
 *
 * @param <T> type of the entries
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class SearchableCheckList<T> extends VBox {
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Search field that filters the list.
     */
    private final TextField searchField;
    /**
     * List of the shown entries.
     */
    private final ListView<T> listView;
    /**
     * Entries filtered by the search text.
     */
    private final FilteredList<T> filteredEntryList;
    /**
     * Cells created by the list view, to remove their bindings in {@link #dispose()}.
     */
    private final List<CheckListCell> cellList;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor.
     *
     * @param anEntryList entries in display order; copied
     * @param aCheckedPropertyFunction returns the property bound to the check box of an entry
     * @param aDisplayTextFunction returns the text shown for an entry
     * @param aTooltipTextFunction returns the tooltip of an entry
     * @param aSearchTextFunction returns the text an entry is searched in, e.g. its display text and further names
     * @param aSearchPromptText prompt text of the search field
     * @param aSearchTooltipText tooltip of the search field
     * @throws NullPointerException if a parameter is null
     */
    public SearchableCheckList(List<T> anEntryList, Function<T, BooleanProperty> aCheckedPropertyFunction,
                               Function<T, String> aDisplayTextFunction, Function<T, String> aTooltipTextFunction,
                               Function<T, String> aSearchTextFunction, String aSearchPromptText, String aSearchTooltipText)
            throws NullPointerException {
        super(GuiDefinitions.GUI_SPACING_VALUE);
        Objects.requireNonNull(anEntryList, "Given entry list is null.");
        Objects.requireNonNull(aCheckedPropertyFunction, "Given checked property function is null.");
        Objects.requireNonNull(aDisplayTextFunction, "Given display text function is null.");
        Objects.requireNonNull(aTooltipTextFunction, "Given tooltip text function is null.");
        Objects.requireNonNull(aSearchTextFunction, "Given search text function is null.");
        this.searchField = new TextField();
        this.searchField.setPromptText(Objects.requireNonNull(aSearchPromptText, "Given search prompt text is null."));
        this.searchField.setTooltip(GuiUtil.createTooltip(Objects.requireNonNull(aSearchTooltipText, "Given search tooltip text is null.")));
        this.filteredEntryList = new FilteredList<>(FXCollections.observableArrayList(anEntryList));
        this.searchField.textProperty().addListener((anObservable, anOldValue, aNewValue) -> {
            String tmpSearchText = aNewValue == null ? "" : aNewValue.trim().toLowerCase(Locale.ROOT);
            this.filteredEntryList.setPredicate(tmpSearchText.isEmpty() ? null
                    : anEntry -> aSearchTextFunction.apply(anEntry).toLowerCase(Locale.ROOT).contains(tmpSearchText));
        });
        this.listView = new ListView<>(this.filteredEntryList);
        this.cellList = new ArrayList<>();
        this.listView.setCellFactory(aListView -> {
            CheckListCell tmpCell = new CheckListCell(aCheckedPropertyFunction, aDisplayTextFunction, aTooltipTextFunction);
            this.cellList.add(tmpCell);
            return tmpCell;
        });
        this.getChildren().addAll(this.searchField, this.listView);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the search field.
     *
     * @return search field
     */
    public TextField getSearchField() {
        return this.searchField;
    }
    //
    /**
     * Returns the list view of the shown entries.
     *
     * @return list view
     */
    public ListView<T> getListView() {
        return this.listView;
    }
    //
    /**
     * Removes the bindings of all check boxes to the properties of the entries, e.g. when the window of the list is
     * closed; the list must not be used afterwards.
     */
    public void dispose() {
        for (CheckListCell tmpCell : this.cellList) {
            tmpCell.unbindCheckBox();
        }
        this.cellList.clear();
    }
    //
    /**
     * Returns the entries that are currently shown, i.e. that match the search text.
     *
     * @return unmodifiable view of the shown entries
     */
    public List<T> getShownEntries() {
        return FXCollections.unmodifiableObservableList(this.filteredEntryList);
    }
    //</editor-fold>
    //
    //<editor-fold desc="Class CheckListCell" defaultstate="collapsed">
    /**
     * Cell of the list with a check box that is bound bidirectionally to the property of its entry, and unbound when the
     * cell gets another entry or becomes empty.
     */
    private final class CheckListCell extends ListCell<T> {
        /**
         * Check box of the cell.
         */
        private final CheckBox checkBox;
        /**
         * Returns the property of the checked state of an entry.
         */
        private final Function<T, BooleanProperty> checkedPropertyFunction;
        /**
         * Returns the text shown for an entry.
         */
        private final Function<T, String> displayTextFunction;
        /**
         * Returns the tooltip text of an entry.
         */
        private final Function<T, String> tooltipTextFunction;
        /**
         * Property the check box is bound to, null if none.
         */
        private BooleanProperty boundProperty;
        //
        /**
         * Constructor.
         *
         * @param aCheckedPropertyFunction returns the property of the checked state of an entry
         * @param aDisplayTextFunction returns the text shown for an entry
         * @param aTooltipTextFunction returns the tooltip text of an entry
         */
        private CheckListCell(Function<T, BooleanProperty> aCheckedPropertyFunction, Function<T, String> aDisplayTextFunction,
                              Function<T, String> aTooltipTextFunction) {
            this.checkBox = new CheckBox();
            this.checkedPropertyFunction = aCheckedPropertyFunction;
            this.displayTextFunction = aDisplayTextFunction;
            this.tooltipTextFunction = aTooltipTextFunction;
            this.boundProperty = null;
        }
        //
        /**
         * Shows the check box bound to the property of the given entry and its text and tooltip.
         *
         * @param anItem entry
         * @param anIsEmpty true if the cell is empty
         */
        @Override
        protected void updateItem(T anItem, boolean anIsEmpty) {
            super.updateItem(anItem, anIsEmpty);
            this.unbindCheckBox();
            if (anIsEmpty || anItem == null) {
                this.setText(null);
                this.setGraphic(null);
                this.setTooltip(null);
                return;
            }
            this.boundProperty = this.checkedPropertyFunction.apply(anItem);
            if (this.boundProperty != null) {
                this.checkBox.selectedProperty().bindBidirectional(this.boundProperty);
            }
            this.setText(this.displayTextFunction.apply(anItem));
            this.setGraphic(this.checkBox);
            this.setTooltip(GuiUtil.createTooltip(this.tooltipTextFunction.apply(anItem)));
        }
        //
        /**
         * Removes the binding of the check box to the property of the entry, if there is one.
         */
        private void unbindCheckBox() {
            if (this.boundProperty != null) {
                this.checkBox.selectedProperty().unbindBidirectional(this.boundProperty);
                this.boundProperty = null;
            }
        }
    }
    //</editor-fold>
}
