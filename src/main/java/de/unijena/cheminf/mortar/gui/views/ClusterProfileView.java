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

import de.unijena.cheminf.mortar.gui.util.ClusteringTableUtil;
import de.unijena.cheminf.mortar.gui.util.FeatureTableUtil;
import de.unijena.cheminf.mortar.gui.util.GuiDefinitions;
import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusterProfile;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureColumn;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.depict.DepictionUtil;

import javafx.beans.property.ReadOnlyObjectWrapper;
import javafx.geometry.Insets;
import javafx.geometry.Pos;
import javafx.scene.control.ContextMenu;
import javafx.scene.control.Label;
import javafx.scene.control.MenuItem;
import javafx.scene.control.SelectionMode;
import javafx.scene.control.TableCell;
import javafx.scene.control.TableColumn;
import javafx.scene.control.TableView;
import javafx.scene.image.Image;
import javafx.scene.image.ImageView;
import javafx.scene.layout.ColumnConstraints;
import javafx.scene.layout.GridPane;
import javafx.scene.layout.Priority;
import javafx.scene.layout.Region;
import javafx.scene.layout.RowConstraints;
import javafx.scene.layout.VBox;
import javafx.scene.paint.Color;
import javafx.scene.shape.Line;
import javafx.scene.shape.Rectangle;
import javafx.scene.text.Font;
import javafx.scene.text.FontWeight;
import javafx.scene.text.TextAlignment;

import org.openscience.cdk.exception.CDKException;

import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Objects;
import java.util.function.Function;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * View of the profile of a cluster in the histogram window (see {@link ClusterProfile}): two tables side by side, each
 * with a caption, "Descriptors" on the left and "Fragments" on the right, which share the width equally.
 * <ul>
 *     <li>Descriptor table: descriptor (the tooltip names the descriptor), mean of the cluster, mean of all molecules,
 *     difference in standard deviations of all molecules (with sign, two decimals) and a bar of the difference.</li>
 *     <li>Fragment table: structure (the tooltip gives the unique SMILES), share of the molecules of the cluster and of
 *     all molecules that contain the fragment, difference in percentage points (with sign, two decimals) and a bar of
 *     the difference.</li>
 * </ul>
 * The numbers are right-aligned and have a fixed number of decimals: three for the means, two for the shares and
 * the differences.
 * Every column but the bar sorts by a click on its header; without a sort column, the rows are in the default order of
 * the model. The bar starts at a centre line and goes to the right for a positive and to the left for a negative
 * difference, its length is the absolute difference relative to the largest one of the table; the two colours are the
 * orange of the cluster series of the histogram and a blue, which can be told apart with the common colour vision
 * deficiencies. The context menu of a row offers "Show Histogram" (descriptor) or "Show Molecules" (fragment); the
 * actions and the double click are set by the controller. For a clustering without descriptor columns, the descriptor
 * table keeps its place but is disabled, see {@link #setDescriptorTableEnabled(boolean)}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusterProfileView extends GridPane {
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Colour of a bar of a positive difference (higher or more frequent in the cluster), the colour of the cluster
     * series of the histogram.
     */
    public static final Color POSITIVE_BAR_COLOR = Color.web("#f3622d");
    /**
     * Colour of a bar of a negative difference (lower or less frequent in the cluster), a blue that can be told apart
     * from the orange with the common colour vision deficiencies.
     */
    public static final Color NEGATIVE_BAR_COLOR = Color.web("#0072b2");
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(ClusterProfileView.class.getName());
    /**
     * Width of the depictions of the fragments.
     */
    private static final double STRUCTURE_IMAGE_WIDTH = 150.0;
    /**
     * Height of the depictions of the fragments.
     */
    private static final double STRUCTURE_IMAGE_HEIGHT = 80.0;
    /**
     * Height of a bar.
     */
    private static final double BAR_HEIGHT = 12.0;
    /**
     * Preferred width of a bar column.
     */
    private static final double BAR_COLUMN_WIDTH = 120.0;
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Table of the descriptor differences.
     */
    private final TableView<ClusterProfile.DescriptorDifference> descriptorTableView;
    /**
     * Table of the fragment differences.
     */
    private final TableView<ClusterProfile.FragmentDifference> fragmentTableView;
    /**
     * Context menu entry of a descriptor row that shows its histogram.
     */
    private final MenuItem showHistogramMenuItem;
    /**
     * Context menu entry of a fragment row that shows the molecules of the cluster that contain it.
     */
    private final MenuItem showMoleculesMenuItem;
    /**
     * Caption and table of the descriptors.
     */
    private final VBox descriptorBox;
    /**
     * Depictions of the fragments by their keys, for the rows that were shown.
     */
    private final Map<String, Image> structureImageMap;
    //</editor-fold>
    //
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * Descriptor columns by the column positions of the descriptor differences.
     */
    private List<FeatureColumn> descriptorColumnList;
    /**
     * Fragments by their keys, for the depictions.
     */
    private Map<String, ? extends MoleculeDataModel> fragmentMap;
    /**
     * Largest absolute difference of the descriptor table, full length of its bars.
     */
    private double maximumDescriptorDifference;
    /**
     * Largest absolute difference of the fragment table, full length of its bars.
     */
    private double maximumFragmentDifference;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, lays out the two empty tables.
     */
    public ClusterProfileView() {
        super();
        this.descriptorColumnList = List.of();
        this.fragmentMap = Map.of();
        this.structureImageMap = new HashMap<>();
        //descriptor table
        this.descriptorTableView = ClusterProfileView.createTableView();
        this.descriptorTableView.getColumns().add(ClusterProfileView.createColumn(Message.get("ClusterProfileView.descriptorColumn.text"),
                Message.get("ClusterProfileView.descriptorColumn.tooltip"), this::getDescriptorName, null, this::getDescriptorTooltipText));
        this.descriptorTableView.getColumns().add(ClusterProfileView.createColumn(Message.get("ClusterProfileView.clusterMeanColumn.text"),
                Message.get("ClusterProfileView.clusterMeanColumn.tooltip"), ClusterProfile.DescriptorDifference::clusterMean,
                FeatureTableUtil::formatCellValue, null));
        this.descriptorTableView.getColumns().add(ClusterProfileView.createColumn(Message.get("ClusterProfileView.allMeanColumn.text"),
                Message.get("ClusterProfileView.allMeanColumn.tooltip"), ClusterProfile.DescriptorDifference::allMean,
                FeatureTableUtil::formatCellValue, null));
        this.descriptorTableView.getColumns().add(ClusterProfileView.createColumn(Message.get("ClusterProfileView.descriptorDifferenceColumn.text"),
                Message.get("ClusterProfileView.descriptorDifferenceColumn.tooltip"), ClusterProfile.DescriptorDifference::difference,
                aValue -> ClusterProfileView.formatSignedNumber(aValue, 2), null));
        this.descriptorTableView.getColumns().add(this.createBarColumn(Message.get("ClusterProfileView.descriptorBarColumn.text"),
                Message.get("ClusterProfileView.descriptorBarColumn.tooltip"), ClusterProfile.DescriptorDifference::difference, true));
        this.descriptorTableView.setPlaceholder(ClusterProfileView.createPlaceholder(""));
        this.showHistogramMenuItem = new MenuItem(Message.get("ClusterProfileView.showHistogramMenuItem.text"));
        this.descriptorTableView.setContextMenu(new ContextMenu(this.showHistogramMenuItem));
        //fragment table
        this.fragmentTableView = ClusterProfileView.createTableView();
        TableColumn<ClusterProfile.FragmentDifference, String> tmpStructureColumn = new TableColumn<>();
        ClusterProfileView.setHeader(tmpStructureColumn, Message.get("ClusterProfileView.structureColumn.text"),
                Message.get("ClusterProfileView.structureColumn.tooltip"));
        //the column sorts by the SMILES
        tmpStructureColumn.setCellValueFactory(aCellData -> new ReadOnlyObjectWrapper<>(aCellData.getValue().key()));
        tmpStructureColumn.setCellFactory(aColumn -> new TableCell<>() {
            @Override
            protected void updateItem(String anItem, boolean anIsEmpty) {
                super.updateItem(anItem, anIsEmpty);
                this.setText(null);
                if (anIsEmpty || anItem == null) {
                    this.setGraphic(null);
                    this.setTooltip(null);
                    return;
                }
                this.setGraphic(new ImageView(ClusterProfileView.this.getStructureImage(anItem)));
                this.setTooltip(GuiUtil.createTooltip(anItem));
                this.setAlignment(Pos.CENTER);
            }
        });
        tmpStructureColumn.setPrefWidth(ClusterProfileView.STRUCTURE_IMAGE_WIDTH + 10.0);
        tmpStructureColumn.setMinWidth(ClusterProfileView.STRUCTURE_IMAGE_WIDTH + 10.0);
        tmpStructureColumn.setReorderable(false);
        this.fragmentTableView.getColumns().add(tmpStructureColumn);
        this.fragmentTableView.getColumns().add(ClusterProfileView.createColumn(Message.get("ClusterProfileView.clusterShareColumn.text"),
                Message.get("ClusterProfileView.clusterShareColumn.tooltip"), ClusterProfile.FragmentDifference::clusterShare,
                ClusteringTableUtil::formatShare, null));
        this.fragmentTableView.getColumns().add(ClusterProfileView.createColumn(Message.get("ClusterProfileView.allShareColumn.text"),
                Message.get("ClusterProfileView.allShareColumn.tooltip"), ClusterProfile.FragmentDifference::allShare,
                ClusteringTableUtil::formatShare, null));
        this.fragmentTableView.getColumns().add(ClusterProfileView.createColumn(Message.get("ClusterProfileView.fragmentDifferenceColumn.text"),
                Message.get("ClusterProfileView.fragmentDifferenceColumn.tooltip"), ClusterProfile.FragmentDifference::difference,
                aValue -> ClusterProfileView.formatSignedNumber(aValue, 2), null));
        this.fragmentTableView.getColumns().add(this.createBarColumn(Message.get("ClusterProfileView.fragmentBarColumn.text"),
                Message.get("ClusterProfileView.fragmentBarColumn.tooltip"), ClusterProfile.FragmentDifference::difference, false));
        this.fragmentTableView.setPlaceholder(ClusterProfileView.createPlaceholder(""));
        this.showMoleculesMenuItem = new MenuItem(Message.get("ClusterProfileView.showMoleculesMenuItem.text"));
        this.fragmentTableView.setContextMenu(new ContextMenu(this.showMoleculesMenuItem));
        //layout: two columns of equal width with a caption above each table
        ColumnConstraints tmpLeftColumn = new ColumnConstraints();
        tmpLeftColumn.setPercentWidth(50.0);
        ColumnConstraints tmpRightColumn = new ColumnConstraints();
        tmpRightColumn.setPercentWidth(50.0);
        this.getColumnConstraints().addAll(tmpLeftColumn, tmpRightColumn);
        RowConstraints tmpRow = new RowConstraints();
        tmpRow.setVgrow(Priority.ALWAYS);
        this.getRowConstraints().add(tmpRow);
        this.setHgap(GuiDefinitions.GUI_INSETS_VALUE);
        this.descriptorBox = ClusterProfileView.createCaptionedBox(Message.get("ClusterProfileView.descriptorsCaption.text"), this.descriptorTableView);
        this.add(this.descriptorBox, 0, 0);
        this.add(ClusterProfileView.createCaptionedBox(Message.get("ClusterProfileView.fragmentsCaption.text"), this.fragmentTableView), 1, 0);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Shows the given descriptor differences; a sort column chosen by the user is kept.
     *
     * @param aDifferenceList descriptor differences in the default order
     * @param aColumnList descriptor columns by the column positions of the differences
     * @param aPlaceholderText text shown if the list is empty
     * @throws NullPointerException if a parameter is null
     */
    public void setDescriptorDifferences(List<ClusterProfile.DescriptorDifference> aDifferenceList, List<FeatureColumn> aColumnList,
                                         String aPlaceholderText) throws NullPointerException {
        Objects.requireNonNull(aDifferenceList, "Given list is null.");
        this.descriptorColumnList = List.copyOf(Objects.requireNonNull(aColumnList, "Given column list is null."));
        this.maximumDescriptorDifference = ClusterProfile.getMaximumAbsoluteDescriptorDifference(aDifferenceList);
        this.descriptorTableView.setPlaceholder(ClusterProfileView.createPlaceholder(Objects.requireNonNull(aPlaceholderText,
                "Given placeholder text is null.")));
        //the list of the table is kept, so that a sort column chosen by the user stays
        this.descriptorTableView.getItems().setAll(aDifferenceList);
        this.descriptorTableView.sort();
    }
    //
    /**
     * Shows the given fragment differences; a sort column chosen by the user is kept.
     *
     * @param aDifferenceList fragment differences in the default order
     * @param aFragmentMap fragments by their keys, for the depictions
     * @param aPlaceholderText text shown if the list is empty
     * @throws NullPointerException if a parameter is null
     */
    public void setFragmentDifferences(List<ClusterProfile.FragmentDifference> aDifferenceList, Map<String, ? extends MoleculeDataModel> aFragmentMap,
                                       String aPlaceholderText) throws NullPointerException {
        Objects.requireNonNull(aDifferenceList, "Given list is null.");
        this.fragmentMap = Objects.requireNonNull(aFragmentMap, "Given fragment map is null.");
        this.structureImageMap.clear();
        this.maximumFragmentDifference = ClusterProfile.getMaximumAbsoluteFragmentDifference(aDifferenceList);
        this.fragmentTableView.setPlaceholder(ClusterProfileView.createPlaceholder(Objects.requireNonNull(aPlaceholderText,
                "Given placeholder text is null.")));
        //the list of the table is kept, so that a sort column chosen by the user stays
        this.fragmentTableView.getItems().setAll(aDifferenceList);
        this.fragmentTableView.sort();
    }
    //
    /**
     * Enables or disables (greys) the caption and the table of the descriptors, e.g. disables them for a clustering
     * without descriptor columns; the table keeps its place.
     *
     * @param anIsEnabled true to enable
     */
    public void setDescriptorTableEnabled(boolean anIsEnabled) {
        this.descriptorBox.setDisable(!anIsEnabled);
    }
    //
    /**
     * Returns the table of the descriptor differences.
     *
     * @return table view
     */
    public TableView<ClusterProfile.DescriptorDifference> getDescriptorTableView() {
        return this.descriptorTableView;
    }
    //
    /**
     * Returns the table of the fragment differences.
     *
     * @return table view
     */
    public TableView<ClusterProfile.FragmentDifference> getFragmentTableView() {
        return this.fragmentTableView;
    }
    //
    /**
     * Returns the context menu entry of a descriptor row that shows its histogram.
     *
     * @return menu item
     */
    public MenuItem getShowHistogramMenuItem() {
        return this.showHistogramMenuItem;
    }
    //
    /**
     * Returns the context menu entry of a fragment row that shows the molecules of the cluster that contain it.
     *
     * @return menu item
     */
    public MenuItem getShowMoleculesMenuItem() {
        return this.showMoleculesMenuItem;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Formats a difference with sign and the given number of decimals, e.g. "+1.25" or "-0.40"; a value that is rounded
     * to zero is shown without sign.
     *
     * @param aValue value
     * @param aNumberOfDecimals number of decimals
     * @return text with a decimal point
     */
    public static String formatSignedNumber(double aValue, int aNumberOfDecimals) {
        String tmpText = String.format(Locale.ROOT, "%+." + aNumberOfDecimals + "f", aValue);
        if (tmpText.chars().noneMatch(aChar -> aChar >= '1' && aChar <= '9')) {
            return tmpText.substring(1);
        }
        return tmpText;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Returns the name of the column of the given descriptor difference, as in the descriptor choice.
     *
     * @param aDifference descriptor difference
     * @return column name
     */
    private String getDescriptorName(ClusterProfile.DescriptorDifference aDifference) {
        return this.descriptorColumnList.get(aDifference.columnPosition()).name();
    }
    //
    /**
     * Returns the tooltip of a descriptor cell: the name of the descriptor the column belongs to.
     *
     * @param aDifference descriptor difference
     * @return tooltip text
     */
    private String getDescriptorTooltipText(ClusterProfile.DescriptorDifference aDifference) {
        return FeatureTableUtil.getDescriptorDisplayName(this.descriptorColumnList.get(aDifference.columnPosition()));
    }
    //
    /**
     * Returns the depiction of the fragment with the given key, created once per shown table.
     *
     * @param aKey key of the fragment, its unique SMILES
     * @return image
     */
    private Image getStructureImage(String aKey) {
        return this.structureImageMap.computeIfAbsent(aKey, aMapKey -> {
            MoleculeDataModel tmpFragment = this.fragmentMap.get(aMapKey);
            int tmpWidth = (int) ClusterProfileView.STRUCTURE_IMAGE_WIDTH;
            int tmpHeight = (int) ClusterProfileView.STRUCTURE_IMAGE_HEIGHT;
            if (tmpFragment == null) {
                return DepictionUtil.depictErrorImage(aMapKey, tmpWidth, tmpHeight);
            }
            try {
                return DepictionUtil.depictImageWithTransparentBackground(tmpFragment.getAtomContainer(), 1.0,
                        ClusterProfileView.STRUCTURE_IMAGE_WIDTH, ClusterProfileView.STRUCTURE_IMAGE_HEIGHT, false);
            } catch (CDKException anException) {
                ClusterProfileView.LOGGER.log(Level.WARNING, anException.toString(), anException);
                return DepictionUtil.depictErrorImage(anException.getMessage(), tmpWidth, tmpHeight);
            }
        });
    }
    //
    /**
     * Creates the column of the bars of the differences, which does not sort.
     *
     * @param aHeader header text
     * @param aTooltipText tooltip of the header
     * @param aGetter difference of a row
     * @param anIsDescriptorTable true for the descriptor table, false for the fragment table (full length of the bars)
     * @param <S> type of the rows
     * @return new column
     */
    private <S> TableColumn<S, Double> createBarColumn(String aHeader, String aTooltipText, Function<S, Double> aGetter,
                                                       boolean anIsDescriptorTable) {
        TableColumn<S, Double> tmpColumn = new TableColumn<>();
        ClusterProfileView.setHeader(tmpColumn, aHeader, aTooltipText);
        tmpColumn.setCellValueFactory(aCellData -> new ReadOnlyObjectWrapper<>(aGetter.apply(aCellData.getValue())));
        tmpColumn.setCellFactory(aColumn -> new TableCell<>() {
            @Override
            protected void updateItem(Double anItem, boolean anIsEmpty) {
                super.updateItem(anItem, anIsEmpty);
                this.setText(null);
                if (anIsEmpty || anItem == null) {
                    this.setGraphic(null);
                    return;
                }
                double tmpMaximum = anIsDescriptorTable ? ClusterProfileView.this.maximumDescriptorDifference
                        : ClusterProfileView.this.maximumFragmentDifference;
                DifferenceBar tmpBar = new DifferenceBar(tmpMaximum > 0.0 ? anItem / tmpMaximum : 0.0);
                tmpBar.prefWidthProperty().bind(aColumn.widthProperty().subtract(GuiDefinitions.GUI_INSETS_VALUE));
                this.setGraphic(tmpBar);
                this.setAlignment(Pos.CENTER);
            }
        });
        tmpColumn.setSortable(false);
        tmpColumn.setReorderable(false);
        tmpColumn.setPrefWidth(ClusterProfileView.BAR_COLUMN_WIDTH);
        return tmpColumn;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Creates a table in the style of the parameter scan: constrained columns, one selected row.
     *
     * @param <S> type of the rows
     * @return new table
     */
    private static <S> TableView<S> createTableView() {
        TableView<S> tmpTableView = new TableView<>();
        tmpTableView.setColumnResizePolicy(TableView.CONSTRAINED_RESIZE_POLICY_ALL_COLUMNS);
        tmpTableView.getSelectionModel().setSelectionMode(SelectionMode.SINGLE);
        tmpTableView.setEditable(false);
        VBox.setVgrow(tmpTableView, Priority.ALWAYS);
        return tmpTableView;
    }
    //
    /**
     * Creates a column whose cells hold the value of the given getter (so that the column sorts by the value,
     * numerically for numbers) and show it formatted; numbers are right-aligned, texts centred.
     *
     * @param aHeader header text
     * @param aTooltipText tooltip of the header
     * @param aGetter value of a row
     * @param aFormatter text of a value; null for the text of the value itself
     * @param aCellTooltipFunction tooltip text of a cell from its row; null for no tooltip
     * @param <S> type of the rows
     * @param <T> type of the values
     * @return new column
     */
    private static <S, T> TableColumn<S, T> createColumn(String aHeader, String aTooltipText, Function<S, T> aGetter, Function<T, String> aFormatter,
                                                         Function<S, String> aCellTooltipFunction) {
        TableColumn<S, T> tmpColumn = new TableColumn<>();
        ClusterProfileView.setHeader(tmpColumn, aHeader, aTooltipText);
        tmpColumn.setCellValueFactory(aCellData -> new ReadOnlyObjectWrapper<>(aGetter.apply(aCellData.getValue())));
        tmpColumn.setCellFactory(aColumn -> new TableCell<>() {
            @Override
            protected void updateItem(T anItem, boolean anIsEmpty) {
                super.updateItem(anItem, anIsEmpty);
                if (anIsEmpty || anItem == null) {
                    this.setText(null);
                    this.setTooltip(null);
                    return;
                }
                this.setText(aFormatter == null ? anItem.toString() : aFormatter.apply(anItem));
                S tmpRow = this.getTableRow() == null ? null : this.getTableRow().getItem();
                this.setTooltip(aCellTooltipFunction == null || tmpRow == null ? null : GuiUtil.createTooltip(aCellTooltipFunction.apply(tmpRow)));
                //numbers right-aligned, so that their decimal points are below each other
                this.setAlignment(anItem instanceof Number ? Pos.CENTER_RIGHT : Pos.CENTER);
            }
        });
        tmpColumn.setReorderable(false);
        return tmpColumn;
    }
    //
    /**
     * Sets the header of a column as label with a tooltip; a line break in the text gives a header of two lines.
     *
     * @param aColumn column
     * @param aText header text
     * @param aTooltipText tooltip of the header
     */
    private static void setHeader(TableColumn<?, ?> aColumn, String aText, String aTooltipText) {
        Label tmpLabel = new Label(aText);
        tmpLabel.setTooltip(GuiUtil.createTooltip(aTooltipText));
        tmpLabel.setTextAlignment(TextAlignment.CENTER);
        aColumn.setGraphic(tmpLabel);
    }
    //
    /**
     * Creates the placeholder of an empty table.
     *
     * @param aText text
     * @return wrapped label
     */
    private static Label createPlaceholder(String aText) {
        Label tmpLabel = new Label(aText);
        tmpLabel.setWrapText(true);
        tmpLabel.setPadding(new Insets(GuiDefinitions.GUI_INSETS_VALUE));
        return tmpLabel;
    }
    //
    /**
     * Creates a box with a bold caption above the given table.
     *
     * @param aCaption caption
     * @param aTableView table
     * @return box
     */
    private static VBox createCaptionedBox(String aCaption, TableView<?> aTableView) {
        Label tmpCaption = new Label(aCaption);
        tmpCaption.setFont(Font.font(Font.getDefault().getFamily(), FontWeight.BOLD, Font.getDefault().getSize()));
        return new VBox(GuiDefinitions.GUI_SPACING_VALUE, tmpCaption, aTableView);
    }
    //</editor-fold>
    //
    //<editor-fold desc="Class DifferenceBar" defaultstate="collapsed">
    /**
     * Bar of a difference: a thin centre line and a bar from it to the right (positive) or to the left (negative)
     * whose length is the given fraction of half the width.
     */
    private static final class DifferenceBar extends Region {
        /**
         * Signed fraction of half the width, in [-1,1].
         */
        private final double fraction;
        /**
         * The bar.
         */
        private final Rectangle bar;
        /**
         * The centre line.
         */
        private final Line centreLine;
        //
        /**
         * Constructor.
         *
         * @param aFraction signed fraction of half the width; clamped to [-1,1]
         */
        DifferenceBar(double aFraction) {
            this.fraction = Double.isNaN(aFraction) ? 0.0 : Math.max(-1.0, Math.min(1.0, aFraction));
            this.bar = new Rectangle();
            this.bar.setFill(this.fraction >= 0.0 ? ClusterProfileView.POSITIVE_BAR_COLOR : ClusterProfileView.NEGATIVE_BAR_COLOR);
            this.centreLine = new Line();
            this.centreLine.setStroke(Color.GREY);
            this.getChildren().addAll(this.bar, this.centreLine);
            this.setMinWidth(0.0);
            this.setPrefHeight(ClusterProfileView.BAR_HEIGHT + 4.0);
            this.setMinHeight(ClusterProfileView.BAR_HEIGHT + 4.0);
        }
        //
        /**
         * Places the centre line and the bar for the current size.
         */
        @Override
        protected void layoutChildren() {
            double tmpWidth = this.getWidth();
            double tmpHeight = this.getHeight();
            double tmpCentre = Math.floor(tmpWidth / 2.0) + 0.5;
            double tmpLength = Math.abs(this.fraction) * (tmpWidth / 2.0 - 1.0);
            this.bar.setX(this.fraction >= 0.0 ? tmpCentre : tmpCentre - tmpLength);
            this.bar.setY((tmpHeight - ClusterProfileView.BAR_HEIGHT) / 2.0);
            this.bar.setWidth(Math.max(0.0, tmpLength));
            this.bar.setHeight(ClusterProfileView.BAR_HEIGHT);
            this.centreLine.setStartX(tmpCentre);
            this.centreLine.setEndX(tmpCentre);
            this.centreLine.setStartY(0.0);
            this.centreLine.setEndY(tmpHeight);
        }
    }
    //</editor-fold>
}
