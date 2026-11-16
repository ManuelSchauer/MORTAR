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
import javafx.scene.control.ListView;
import javafx.scene.control.TextField;
import javafx.scene.control.cell.CheckBoxListCell;
import javafx.scene.layout.VBox;
import javafx.util.StringConverter;

import java.util.List;
import java.util.Locale;
import java.util.Objects;
import java.util.function.Function;

/**
 * List of entries with a check box each and a search field above it that filters the list: an entry is shown if its
 * search text contains the text of the search field (ignoring case and leading and trailing white space). The check
 * boxes are bound bidirectionally to boolean properties of the entries, so a change of a check box changes the property
 * and vice versa; filtering does not change the check boxes. Standard controls only (text field, list view with
 * {@link CheckBoxListCell}).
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
        StringConverter<T> tmpConverter = new StringConverter<>() {
            @Override
            public String toString(T anEntry) {
                return anEntry == null ? "" : aDisplayTextFunction.apply(anEntry);
            }
            //
            @Override
            public T fromString(String aString) {
                throw new UnsupportedOperationException("The entries are not edited.");
            }
        };
        this.listView.setCellFactory(aListView -> {
            CheckBoxListCell<T> tmpCell = new CheckBoxListCell<>(aCheckedPropertyFunction::apply, tmpConverter) {
                @Override
                public void updateItem(T anItem, boolean anIsEmpty) {
                    super.updateItem(anItem, anIsEmpty);
                    this.setTooltip(anIsEmpty || anItem == null ? null : GuiUtil.createTooltip(aTooltipTextFunction.apply(anItem)));
                }
            };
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
     * Returns the entries that are currently shown, i.e. that match the search text.
     *
     * @return unmodifiable view of the shown entries
     */
    public List<T> getShownEntries() {
        return FXCollections.unmodifiableObservableList(this.filteredEntryList);
    }
    //</editor-fold>
}
