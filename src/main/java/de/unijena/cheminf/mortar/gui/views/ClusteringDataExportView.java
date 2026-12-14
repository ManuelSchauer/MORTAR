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

import javafx.geometry.Pos;
import javafx.scene.control.CheckBox;
import javafx.scene.control.ComboBox;
import javafx.scene.control.Label;
import javafx.scene.control.Tooltip;
import javafx.scene.layout.GridPane;
import javafx.scene.layout.HBox;
import javafx.scene.layout.StackPane;

import java.util.EnumMap;
import java.util.Map;
import java.util.Objects;

/**
 * View of the dialog of the export of clustering data (File &gt; Export &gt; Clustering Data), with the common layout of
 * {@link AbstractClusteringExportView}: bold row labels at the left; "Data" with the combo box of the data (the
 * clustering tabs and the descriptors tab); "Clusters" with the radio buttons "All" and "Selected only" (the clusters
 * selected in the clustering tab); "Content" with one check box per {@link ClusteringExportContent} in the groups
 * "Features" and "Clustering", each with the names of its files in grey beside it, and beside the fragment profiles the
 * combo box of the fragmentation; "Folder" with a text field and "Browse...", below it the line with the name of the new
 * folder; "Cancel" and "Export" at the bottom right. All buttons have the standard size. The tooltip of a check box sits
 * on a container around it, so that it is also shown while the check box is disabled (it then tells why), see
 * {@link #setContentTooltipText}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringDataExportView extends AbstractClusteringExportView {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Style of the group headings of the contents.
     */
    private static final String GROUP_LABEL_STYLE = "-fx-font-style: italic;";
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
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
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, lays out the view.
     */
    public ClusteringDataExportView() {
        super(Message.get("ClusteringDataExportView.data.tooltip"), Message.get("ClusteringDataExportView.allClusters.tooltip"),
                Message.get("ClusteringDataExportView.selectedClusters.tooltip"));
        GridPane tmpGrid = this.getGrid();
        //contents in two groups
        this.contentCheckBoxMap = new EnumMap<>(ClusteringExportContent.class);
        this.contentTooltipMap = new EnumMap<>(ClusteringExportContent.class);
        this.fragmentationComboBox = new ComboBox<>();
        this.fragmentationComboBox.setTooltip(GuiUtil.createTooltip(Message.get("ClusteringDataExportView.fragmentation.tooltip")));
        int tmpRow = this.takeNextRow();
        tmpGrid.add(AbstractClusteringExportView.createRowLabel(Message.get("ClusteringDataExportView.content.text")), 0, tmpRow);
        boolean tmpIsClusteringGroupAdded = false;
        tmpGrid.add(ClusteringDataExportView.createGroupLabel(Message.get("ClusteringDataExportView.featuresGroup.text")), 1, tmpRow);
        for (ClusteringExportContent tmpContent : ClusteringExportContent.values()) {
            if (tmpContent.isClusteringContent() && !tmpIsClusteringGroupAdded) {
                tmpGrid.add(ClusteringDataExportView.createGroupLabel(Message.get("ClusteringDataExportView.clusteringGroup.text")), 1,
                        this.takeNextRow());
                tmpIsClusteringGroupAdded = true;
            }
            tmpRow = this.takeNextRow();
            CheckBox tmpCheckBox = new CheckBox(tmpContent.getDisplayName());
            Tooltip tmpTooltip = GuiUtil.createTooltip(tmpContent.getTooltipText());
            //a tooltip of a disabled control is not shown, so the container shows it
            StackPane tmpWrapper = new StackPane(tmpCheckBox);
            tmpWrapper.setAlignment(Pos.CENTER_LEFT);
            Tooltip.install(tmpWrapper, tmpTooltip);
            this.contentCheckBoxMap.put(tmpContent, tmpCheckBox);
            this.contentTooltipMap.put(tmpContent, tmpTooltip);
            Label tmpFileLabel = AbstractClusteringExportView.createHintLabel(String.join(", ", tmpContent.getFileNames()));
            tmpGrid.add(tmpWrapper, 1, tmpRow);
            tmpGrid.add(tmpFileLabel, 2, tmpRow);
            if (tmpContent == ClusteringExportContent.CLUSTER_PROFILES_FRAGMENTS) {
                Label tmpFragmentationLabel = new Label(Message.get("ClusteringDataExportView.fragmentation.text"));
                tmpFragmentationLabel.setLabelFor(this.fragmentationComboBox);
                HBox tmpFragmentationBox = new HBox(GuiDefinitions.GUI_SPACING_VALUE, tmpFragmentationLabel, this.fragmentationComboBox);
                tmpFragmentationBox.setAlignment(Pos.CENTER_LEFT);
                tmpGrid.add(tmpFragmentationBox, 3, tmpRow);
            }
        }
        this.addFolderRowsAndButtons(Message.get("ClusteringDataExportView.folder.tooltip"), Message.get("ClusteringDataExportView.exportButton.tooltip"));
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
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
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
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
