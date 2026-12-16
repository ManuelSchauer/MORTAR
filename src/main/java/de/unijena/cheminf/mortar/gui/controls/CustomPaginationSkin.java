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
import de.unijena.cheminf.mortar.message.Message;

import javafx.collections.ListChangeListener;
import javafx.geometry.Insets;
import javafx.geometry.Pos;
import javafx.scene.Node;
import javafx.scene.control.Button;
import javafx.scene.control.Control;
import javafx.scene.control.Pagination;
import javafx.scene.control.TextField;
import javafx.scene.control.TextFormatter;
import javafx.scene.control.Tooltip;
import javafx.scene.control.skin.PaginationSkin;
import javafx.scene.input.KeyCode;
import javafx.scene.layout.HBox;
import javafx.scene.layout.Region;

import java.util.Objects;

/**
 * Customized pagination skin to add first and last page button and a text field to jump to a page specified by the user.
 * See kleopatra's comment on https://stackoverflow.com/questions/31540001/how-to-extend-javafx-pagination-navigation-to-display-additional-controls
 * (retrieved August 18, 2022) for more details
 *
 * @author kleopatra (https://stackoverflow.com/users/203657/kleopatra, retrieved August 18, 2022)
 * @author Felix Baensch
 */
public class CustomPaginationSkin extends PaginationSkin {
    //<editor-fold desc="private class variables" defaultstate="collapsed">
    /**
     * HBox to hold the control elements.
     */
    private HBox controlHBox;
    /**
     * Button to jump to next page, necessary here to add the new control elements.
     */
    private Button nextButton;
    /**
     * Button to jump to the first page.
     */
    private Button firstButton;
    /**
     * Button to jump to the last page.
     */
    private Button lastButton;
    /**
     * TextField to jump to a page specified by the user.
     */
    private TextField jumpToTextField;
    /**
     * Navigation area of the pagination below the page content; holds the control box and the page information.
     */
    private Region navigationRegion;
    /**
     * Page information of the navigation area (e.g. "1/117"), shown below the control box.
     */
    private Node pageInformationNode;
    /**
     * Fixed height of the navigation area, or Region.USE_COMPUTED_SIZE if the navigation area keeps its computed
     * height.
     */
    private double navigationHeight = Region.USE_COMPUTED_SIZE;
    //</editor-fold>
    //
    /**
     * Creates a new PaginationSkin instance, installing the necessary child
     * nodes into the Control {@link Control}  children list, as
     * well as the necessary input mappings for handling key, mouse, etc. events.
     *
     * @param control The control that this skin should be installed onto.
     */
    public CustomPaginationSkin(Pagination control) {
        super(control);
        this.patchNavigation();
    }
    //
    /**
     * Fixes the height of the navigation area below the page content to the given value, so that the page content
     * ends exactly where the navigation area begins, and centres the visible navigation (buttons and page information
     * below them) vertically in it. Without a call of this method, the navigation area keeps its computed height.
     *
     * @param aHeight height of the navigation area, must be positive
     * @throws IllegalArgumentException if the given height is not positive
     */
    public void setNavigationHeight(double aHeight) throws IllegalArgumentException {
        if (!(aHeight > 0.0)) {
            throw new IllegalArgumentException("aHeight must be positive but is " + aHeight);
        }
        this.navigationHeight = aHeight;
        if (Objects.nonNull(this.navigationRegion)) {
            this.navigationRegion.setMinHeight(aHeight);
            this.navigationRegion.setPrefHeight(aHeight);
            this.navigationRegion.setMaxHeight(aHeight);
        }
        this.getSkinnable().requestLayout();
    }
    //
    /**
     * {@inheritDoc}
     * <br>If a fixed navigation height is set, the navigation area gets a top padding beforehand that centres its
     * visible content vertically.
     */
    @Override
    protected void layoutChildren(double x, double y, double w, double h) {
        if (this.navigationHeight > 0.0 && Objects.nonNull(this.navigationRegion)) {
            this.centreNavigationVertically();
        }
        super.layoutChildren(x, y, w, h);
    }
    //
    /**
     * Adds new control elements and their functionality.
     */
    private void patchNavigation() {
        Pagination tmpPagination = this.getSkinnable();
        Node tmpControl = tmpPagination.lookup(".control-box");
        if (!(tmpControl instanceof HBox)) {
            return;
        }
        this.controlHBox = (HBox) tmpControl;
        if (this.controlHBox.getParent() instanceof Region tmpNavigationRegion) {
            this.navigationRegion = tmpNavigationRegion;
        }
        this.pageInformationNode = tmpPagination.lookup(".page-information");
//        prev = (Button) controlBox.getChildren().get(0);
        this.nextButton = (Button) this.controlHBox.getChildren().getLast();
        this.firstButton = new Button(Message.get("CustomPaginationSkin.controlBox.firstButton.text"));
        this.firstButton.setTooltip(new Tooltip(Message.get("CustomPaginationSkin.controlBox.firstButton.tooltip")));
        this.firstButton.setOnAction(e -> tmpPagination.setCurrentPageIndex(0));
        this.firstButton.disableProperty().bind(
                tmpPagination.currentPageIndexProperty().isEqualTo(0));
        this.lastButton = new Button(Message.get("CustomPaginationSkin.controlBox.lastButton.text"));
        this.lastButton.setTooltip(new Tooltip(Message.get("CustomPaginationSkin.controlBox.lastButton.tooltip")));
        this.lastButton.setOnAction(e -> tmpPagination.setCurrentPageIndex(tmpPagination.pageCountProperty().get()));
        this.lastButton.disableProperty().bind(
                tmpPagination.currentPageIndexProperty().isEqualTo(
                        tmpPagination.pageCountProperty().subtract(1)));
        this.jumpToTextField = new TextField();
        this.jumpToTextField.setTooltip(new Tooltip(Message.get("CustomPaginationSkin.controlBox.textField.tooltip")));
        this.jumpToTextField.setMaxWidth(GuiDefinitions.PAGINATION_TEXT_FIELD_WIDTH);
        this.jumpToTextField.setMinWidth(GuiDefinitions.PAGINATION_TEXT_FIELD_WIDTH);
        this.jumpToTextField.setPrefWidth(GuiDefinitions.PAGINATION_TEXT_FIELD_WIDTH);
        this.jumpToTextField.setAlignment(Pos.CENTER_RIGHT);
        int tmpDefaultValue = tmpPagination.getCurrentPageIndex() + 1;
        this.jumpToTextField.setTextFormatter(new TextFormatter<>(GuiUtil.getStringToIntegerConverter(),
                tmpDefaultValue,
                GuiUtil.getPositiveIntegerFilter(false)));
        this.jumpToTextField.setOnKeyPressed(key -> {
            if (key.getCode().equals(KeyCode.ENTER)) {
                int tmpPageNumber = Integer.parseInt(jumpToTextField.getText()) - 1;
                if (tmpPageNumber > tmpPagination.pageCountProperty().get()) {
                    tmpPageNumber = tmpPagination.pageCountProperty().get();
                }
                tmpPagination.setCurrentPageIndex(tmpPageNumber);
            }
        });
        tmpPagination.currentPageIndexProperty().addListener((observable, oldValue, newValue) -> {
            if ((newValue.intValue() + 1) != Integer.parseInt(this.jumpToTextField.getText())) {
                this.jumpToTextField.setText(Integer.toString(newValue.intValue() + 1));
            }
        });
        ListChangeListener childrenListener = c -> {
            while (c.next()) {
                // implementation detail: when nextButton is added, the setup is complete
                if (c.wasAdded() && !c.wasRemoved() // real addition
                        && c.getAddedSize() == 1 // single addition
                        && c.getAddedSubList().getFirst() == this.nextButton) {
                    this.addCustomNodes();
                }
            }
        };
        this.controlHBox.getChildren().addListener(childrenListener);
        this.addCustomNodes();
    }
    //
    /**
     * Adds the control elements to the control box.
     */
    protected void addCustomNodes() {
        // guarding against duplicate child exception
        // (some weird internals that I don't fully understand...)
        if (this.firstButton.getParent() == this.controlHBox) {
            return;
        }
        this.controlHBox.getChildren().addFirst(this.firstButton);
        this.controlHBox.getChildren().add(this.lastButton);
        this.controlHBox.getChildren().add(this.jumpToTextField);
    }
    //
    /**
     * Sets the top padding of the navigation area so that its visible content is centred vertically in the fixed
     * navigation height. The navigation area places the control box at its top padding and the page information
     * directly below the control box (default page information alignment). The visible content starts below the top
     * padding of the control box (empty space above the buttons set by the default stylesheet) and ends with the
     * page information, if it is visible.
     */
    private void centreNavigationVertically() {
        double tmpControlBoxHeight = this.controlHBox.prefHeight(-1);
        double tmpControlBoxTopInset = this.controlHBox.getInsets().getTop();
        double tmpPageInformationHeight = 0.0;
        if (Objects.nonNull(this.pageInformationNode) && this.pageInformationNode.isVisible()) {
            tmpPageInformationHeight = this.pageInformationNode.prefHeight(-1);
        }
        double tmpVisibleContentHeight = tmpControlBoxHeight - tmpControlBoxTopInset + tmpPageInformationHeight;
        double tmpTopPadding = Math.max(0.0, (this.navigationHeight - tmpVisibleContentHeight) / 2.0 - tmpControlBoxTopInset);
        Insets tmpPadding = new Insets(tmpTopPadding, 0.0, 0.0, 0.0);
        if (!tmpPadding.equals(this.navigationRegion.getPadding())) {
            this.navigationRegion.setPadding(tmpPadding);
        }
    }
}
