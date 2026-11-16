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

package de.unijena.cheminf.mortar.controller;

import de.unijena.cheminf.mortar.configuration.IConfiguration;
import de.unijena.cheminf.mortar.gui.util.ClusteringTableUtil;
import de.unijena.cheminf.mortar.gui.util.FeatureTableUtil;
import de.unijena.cheminf.mortar.gui.util.GuiDefinitions;
import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.gui.views.DescriptorHistogramView;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.clustering.DescriptorHistogram;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureColumn;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.io.Exporter;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;
import de.unijena.cheminf.mortar.model.util.FileUtil;
import de.unijena.cheminf.mortar.model.util.LogUtil;

import javafx.beans.value.ChangeListener;
import javafx.collections.FXCollections;
import javafx.concurrent.Task;
import javafx.embed.swing.SwingFXUtils;
import javafx.scene.Node;
import javafx.scene.Scene;
import javafx.scene.chart.BarChart;
import javafx.scene.chart.CategoryAxis;
import javafx.scene.chart.NumberAxis;
import javafx.scene.chart.XYChart;
import javafx.scene.control.Alert;
import javafx.scene.control.ContextMenu;
import javafx.scene.control.ListCell;
import javafx.scene.control.MenuItem;
import javafx.scene.control.Tab;
import javafx.scene.control.TabPane;
import javafx.scene.control.TextFormatter;
import javafx.scene.control.Tooltip;
import javafx.scene.image.Image;
import javafx.scene.image.WritableImage;
import javafx.scene.input.Clipboard;
import javafx.scene.input.ClipboardContent;
import javafx.stage.FileChooser;
import javafx.stage.Modality;
import javafx.stage.Stage;

import javax.imageio.ImageIO;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Objects;
import java.util.function.BiConsumer;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Controls a window with the histogram of a molecular descriptor (see {@link DescriptorHistogram} and
 * {@link DescriptorHistogramView}), in two contexts:
 * <ul>
 *     <li>a clustering tab ({@link #DescriptorHistogramViewController(Stage, SettingsContainer, IConfiguration,
 *     BiConsumer, ClusteringRun, String, int)}): the raw matrix of the run; the members of the chosen cluster, and
 *     optionally all molecules of the run as second series for comparison;</li>
 *     <li>the descriptors tab ({@link #DescriptorHistogramViewController(Stage, SettingsContainer, IConfiguration,
 *     BiConsumer, FeatureMatrix, String)}): all molecules of the table, one series.</li>
 * </ul>
 * The bins are always defined by all molecules of the matrix, so that the series can be compared; the chart shows the
 * relative frequency in percent per bin (share of the molecules of the series with a value), the tooltip of a bar the
 * absolute number and the percentage; the number of molecules without a value is stated below the chart if it is not 0.
 * <p>
 * The choice of the descriptor and of the cluster and the check box "Show all molecules" take effect at once; the
 * number of bins is applied with "Apply" (or Enter in its field), can only be edited for a continuous descriptor and is
 * checked against the bounds of the model. "CSV" exports the bins with the absolute and relative frequencies (in
 * percent) of the shown series, "PNG" saves the chart as image file, its context menu copies it as image.
 * <p>
 * The window is not modal, so that it can stay open next to the clustering tab; it follows a new result of its
 * clustering tab (see {@link #followRun(ClusteringRun, String)}): since the clusters are numbered by size, a number
 * means another cluster after the change, so the window shows cluster 1 and says in its info line that the clustering
 * changed. It is closed when its tab is removed (see {@link #closeWhenRemoved(Tab)}).
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class DescriptorHistogramViewController {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(DescriptorHistogramViewController.class.getName());
    /**
     * Minimum width of the window.
     */
    private static final double MINIMUM_WIDTH = 640.0;
    /**
     * Minimum height of the window.
     */
    private static final double MINIMUM_HEIGHT = 480.0;
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Main stage of the application, owner of the window.
     */
    private final Stage mainStage;
    /**
     * Global settings.
     */
    private final SettingsContainer settingsContainer;
    /**
     * Configuration to read resource file paths from.
     */
    private final IConfiguration configuration;
    /**
     * Updates the status bar of the main view, for the CSV export.
     */
    private final BiConsumer<Thread, String> statusBarUpdater;
    /**
     * True in the context of a clustering tab (cluster choice), false in the context of the descriptors tab.
     */
    private final boolean isClusteringContext;
    //</editor-fold>
    //
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * Matrix whose descriptor columns are shown, the raw matrix of the run in the context of a clustering.
     */
    private FeatureMatrix matrix;
    /**
     * Clustering run, null in the context of the descriptors tab.
     */
    private ClusteringRun run;
    /**
     * Name of the source in the window title, e.g. the title of the clustering tab.
     */
    private String titleSource;
    /**
     * Indices of the descriptor columns of the matrix.
     */
    private int[] selectableColumnIndices;
    /**
     * Applied column index.
     */
    private int appliedColumnIndex;
    /**
     * Applied number of bins of a continuous descriptor.
     */
    private int appliedNumberOfBins;
    /**
     * Applied cluster number (1 to n), 0 if the clustering has no cluster.
     */
    private int appliedClusterNumber;
    /**
     * Shown histogram, null before the window is shown.
     */
    private DescriptorHistogram histogram;
    /**
     * Window, null if not shown.
     */
    private Stage stage;
    /**
     * View of the window.
     */
    private DescriptorHistogramView view;
    /**
     * CSV export of the bins, owned by the window.
     */
    private CsvExportRunner csvExportRunner;
    /**
     * Tab whose removal closes the window, null if none.
     */
    private Tab observedTab;
    /**
     * Listener on the tab pane of the observed tab.
     */
    private ChangeListener<TabPane> tabRemovalListener;
    /**
     * True while the controls are filled with the applied values, so that their listeners do not apply them again.
     */
    private boolean isFillingControls;
    /**
     * Note in the info line that the clustering of the tab changed, empty if there is none; cleared by the next choice
     * of the user.
     */
    private String clusteringChangedNote;
    //</editor-fold>
    //
    //<editor-fold desc="Constructors" defaultstate="collapsed">
    /**
     * Constructor for the context of the descriptors tab: one series with all molecules of the given matrix. The window
     * is shown by {@link #show()}.
     *
     * @param aMainStage main stage, owner of the window
     * @param aSettingsContainer global settings
     * @param aConfiguration configuration to read resource file paths from
     * @param aStatusBarUpdater updates the status bar of the main view
     * @param aMatrix features of the molecules of the descriptors tab
     * @param aTitleSource name of the source in the window title
     * @throws NullPointerException if a parameter is null
     */
    public DescriptorHistogramViewController(Stage aMainStage, SettingsContainer aSettingsContainer, IConfiguration aConfiguration,
                                             BiConsumer<Thread, String> aStatusBarUpdater, FeatureMatrix aMatrix, String aTitleSource)
            throws NullPointerException {
        this(aMainStage, aSettingsContainer, aConfiguration, aStatusBarUpdater, false);
        this.setData(Objects.requireNonNull(aMatrix, "Given matrix is null."), null, aTitleSource);
        this.appliedClusterNumber = 0;
    }
    //
    /**
     * Constructor for the context of a clustering tab: the members of a cluster, optionally with all molecules of the
     * run as second series. The window is shown by {@link #show()}.
     *
     * @param aMainStage main stage, owner of the window
     * @param aSettingsContainer global settings
     * @param aConfiguration configuration to read resource file paths from
     * @param aStatusBarUpdater updates the status bar of the main view
     * @param aRun clustering run of the tab
     * @param aTitleSource name of the source in the window title, e.g. the title of the clustering tab
     * @param aClusterNumber cluster shown first (1 to n); another value gives cluster 1
     * @throws NullPointerException if a parameter is null
     */
    public DescriptorHistogramViewController(Stage aMainStage, SettingsContainer aSettingsContainer, IConfiguration aConfiguration,
                                             BiConsumer<Thread, String> aStatusBarUpdater, ClusteringRun aRun, String aTitleSource,
                                             int aClusterNumber) throws NullPointerException {
        this(aMainStage, aSettingsContainer, aConfiguration, aStatusBarUpdater, true);
        Objects.requireNonNull(aRun, "Given run is null.");
        this.setData(aRun.getRawMatrix(), aRun, aTitleSource);
        this.appliedClusterNumber = DescriptorHistogramViewController.getValidClusterNumber(aClusterNumber,
                aRun.getResult().getNumberOfClusters());
    }
    //
    /**
     * Common constructor.
     *
     * @param aMainStage main stage, owner of the window
     * @param aSettingsContainer global settings
     * @param aConfiguration configuration to read resource file paths from
     * @param aStatusBarUpdater updates the status bar of the main view
     * @param anIsClusteringContext true in the context of a clustering tab
     */
    private DescriptorHistogramViewController(Stage aMainStage, SettingsContainer aSettingsContainer, IConfiguration aConfiguration,
                                              BiConsumer<Thread, String> aStatusBarUpdater, boolean anIsClusteringContext) {
        this.mainStage = Objects.requireNonNull(aMainStage, "Given main stage is null.");
        this.settingsContainer = Objects.requireNonNull(aSettingsContainer, "Given settings container is null.");
        this.configuration = Objects.requireNonNull(aConfiguration, "Given configuration is null.");
        this.statusBarUpdater = Objects.requireNonNull(aStatusBarUpdater, "Given status bar updater is null.");
        this.isClusteringContext = anIsClusteringContext;
        this.appliedNumberOfBins = DescriptorHistogram.DEFAULT_NUMBER_OF_BINS;
        this.isFillingControls = false;
        this.clusteringChangedNote = "";
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns whether the matrix has a descriptor column for a histogram; without one, the window cannot be shown.
     *
     * @return true if there is at least one molecular descriptor column
     */
    public boolean hasDescriptorColumns() {
        return this.selectableColumnIndices.length > 0;
    }
    //
    /**
     * Creates and shows the window with the first descriptor column, the default number of bins and the cluster given
     * to the constructor. Nothing happens if the window is shown already or there is no descriptor column.
     */
    public void show() {
        if (this.stage != null || !this.hasDescriptorColumns()) {
            return;
        }
        this.appliedColumnIndex = this.selectableColumnIndices[0];
        this.stage = new Stage();
        this.stage.initOwner(this.mainStage);
        //not modal: the window stays open next to its tab and follows its result
        this.stage.initModality(Modality.NONE);
        this.stage.setMinWidth(DescriptorHistogramViewController.MINIMUM_WIDTH);
        this.stage.setMinHeight(DescriptorHistogramViewController.MINIMUM_HEIGHT);
        String tmpIconURL = this.getClass().getClassLoader().getResource(this.configuration.getProperty("mortar.imagesFolder")
                + this.configuration.getProperty("mortar.logo.icon.name")).toExternalForm();
        this.stage.getIcons().add(new Image(tmpIconURL));
        this.view = new DescriptorHistogramView(this.isClusteringContext);
        this.csvExportRunner = new CsvExportRunner(this.stage, this.settingsContainer, this.statusBarUpdater);
        this.initializeControls();
        this.updateTitle();
        this.fillControls();
        this.updateChart();
        this.stage.setScene(new Scene(this.view, GuiDefinitions.GUI_MAIN_VIEW_WIDTH_VALUE, GuiDefinitions.GUI_MAIN_VIEW_HEIGHT_VALUE));
        this.stage.setOnHidden(anEvent -> this.dispose());
        this.stage.show();
    }
    //
    /**
     * Returns whether the window is showing.
     *
     * @return true if shown
     */
    public boolean isShowing() {
        return this.stage != null && this.stage.isShowing();
    }
    //
    /**
     * Brings the window to the front.
     */
    public void toFront() {
        if (this.stage != null) {
            this.stage.setIconified(false);
            this.stage.toFront();
            this.stage.requestFocus();
        }
    }
    //
    /**
     * Closes the window, if it is shown.
     */
    public void close() {
        if (this.stage != null) {
            //the stage calls dispose() when hidden
            this.stage.close();
        }
        this.dispose();
    }
    //
    /**
     * Closes the window when the given tab is removed from its tab pane (e.g. on import, "Clear", or when the
     * descriptors tab is replaced).
     *
     * @param aTab tab
     * @throws NullPointerException if the tab is null
     */
    public void closeWhenRemoved(Tab aTab) throws NullPointerException {
        Objects.requireNonNull(aTab, "Given tab is null.");
        this.removeTabListener();
        this.observedTab = aTab;
        this.tabRemovalListener = (anObservable, anOldTabPane, aNewTabPane) -> {
            if (aNewTabPane == null) {
                this.close();
            }
        };
        aTab.tabPaneProperty().addListener(this.tabRemovalListener);
    }
    //
    /**
     * Shows the histogram of the given run, e.g. after "Finer", "Coarser", "Use" in the parameter scan or clustering the
     * source again: the applied descriptor is kept if the new raw matrix has a descriptor column with its name (otherwise
     * the first one is shown), the number of bins is kept, and cluster 1 is shown, since the clusters are numbered by
     * size and a kept number would silently show another cluster; the info line says that the clustering changed.
     * Nothing happens in the context of the descriptors tab or if the window is not shown.
     *
     * @param aRun new run of the clustering tab
     * @param aTitleSource name of the source in the window title, e.g. the new title of the clustering tab
     * @throws NullPointerException if a parameter is null
     */
    public void followRun(ClusteringRun aRun, String aTitleSource) throws NullPointerException {
        Objects.requireNonNull(aRun, "Given run is null.");
        Objects.requireNonNull(aTitleSource, "Given title source is null.");
        if (!this.isClusteringContext || this.stage == null) {
            return;
        }
        String tmpColumnName = this.matrix.getColumn(this.appliedColumnIndex).name();
        this.setData(aRun.getRawMatrix(), aRun, aTitleSource);
        if (!this.hasDescriptorColumns()) {
            this.close();
            return;
        }
        this.appliedColumnIndex = this.selectableColumnIndices[0];
        for (int tmpIndex : this.selectableColumnIndices) {
            if (this.matrix.getColumn(tmpIndex).name().equals(tmpColumnName)) {
                this.appliedColumnIndex = tmpIndex;
                break;
            }
        }
        this.appliedClusterNumber = DescriptorHistogramViewController.getValidClusterNumber(1, aRun.getResult().getNumberOfClusters());
        this.clusteringChangedNote = String.format(Message.get("DescriptorHistogramViewController.clusteringChanged"),
                aRun.getResult().getNumberOfClusters());
        this.updateTitle();
        this.fillControls();
        this.updateChart();
    }
    //
    /**
     * Returns the matrix whose descriptor columns are shown.
     *
     * @return matrix
     */
    public FeatureMatrix getMatrix() {
        return this.matrix;
    }
    //
    /**
     * Returns the shown histogram.
     *
     * @return histogram, null if the window was not shown
     */
    public DescriptorHistogram getHistogram() {
        return this.histogram;
    }
    //
    /**
     * Returns the window.
     *
     * @return stage, null if the window is not shown
     */
    public Stage getStage() {
        return this.stage;
    }
    //
    /**
     * Returns the view of the window.
     *
     * @return view, null if the window is not shown
     */
    public DescriptorHistogramView getView() {
        return this.view;
    }
    //
    /**
     * Returns the CSV export runner of the window.
     *
     * @return CSV export runner, null before the window was shown
     */
    public CsvExportRunner getCsvExportRunner() {
        return this.csvExportRunner;
    }
    //
    /**
     * Applies the descriptor, the number of bins and the cluster of the controls, like "Apply": an invalid number of
     * bins is reported in a message and nothing is changed. The descriptor and the cluster are also applied at once when
     * they are chosen.
     *
     * @return true if the values were applied
     */
    public boolean apply() {
        if (this.view == null) {
            return false;
        }
        this.clusteringChangedNote = "";
        Integer tmpColumnIndex = this.view.getDescriptorComboBox().getValue();
        if (tmpColumnIndex == null) {
            return false;
        }
        int tmpNumberOfBins = this.appliedNumberOfBins;
        if (!this.view.getBinsTextField().isDisabled()) {
            Integer tmpParsed = DescriptorHistogramViewController.parseNumberOfBins(this.view.getBinsTextField().getText());
            if (tmpParsed == null) {
                GuiUtil.guiMessageAlert(Alert.AlertType.WARNING, Message.get("DescriptorHistogramViewController.invalidBins.title"),
                        Message.get("DescriptorHistogramViewController.invalidBins.header"),
                        String.format(Message.get("DescriptorHistogramViewController.invalidBins.content"),
                                DescriptorHistogram.MINIMUM_NUMBER_OF_BINS, DescriptorHistogram.MAXIMUM_NUMBER_OF_BINS));
                return false;
            }
            tmpNumberOfBins = tmpParsed;
        }
        this.appliedColumnIndex = tmpColumnIndex;
        this.appliedNumberOfBins = tmpNumberOfBins;
        Integer tmpClusterNumber = this.view.getClusterComboBox().getValue();
        if (this.run != null && tmpClusterNumber != null) {
            this.appliedClusterNumber = tmpClusterNumber;
        }
        this.updateChart();
        return true;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Shows the message that the features contain no descriptor column for a histogram (e.g. only fingerprints or the
     * fragment fingerprint were selected).
     */
    public static void showNoDescriptorColumnsMessage() {
        GuiUtil.guiMessageAlert(Alert.AlertType.INFORMATION, Message.get("DescriptorHistogramViewController.noDescriptors.title"),
                Message.get("DescriptorHistogramViewController.noDescriptors.header"),
                Message.get("DescriptorHistogramViewController.noDescriptors.content"));
    }
    //
    /**
     * Parses the number of bins typed by the user.
     *
     * @param aText text of the field
     * @return number of bins between {@link DescriptorHistogram#MINIMUM_NUMBER_OF_BINS} and
     *         {@link DescriptorHistogram#MAXIMUM_NUMBER_OF_BINS}, null if the text is not such a number
     */
    public static Integer parseNumberOfBins(String aText) {
        if (aText == null) {
            return null;
        }
        try {
            int tmpValue = Integer.parseInt(aText.trim());
            return tmpValue >= DescriptorHistogram.MINIMUM_NUMBER_OF_BINS && tmpValue <= DescriptorHistogram.MAXIMUM_NUMBER_OF_BINS
                    ? tmpValue : null;
        } catch (NumberFormatException anException) {
            return null;
        }
    }
    //
    /**
     * Returns the heights of the bars of the given scope: the relative frequency of every bin in percent.
     *
     * @param aScopeFrequencies frequencies of a scope
     * @return relative frequencies in percent, one per bin
     */
    public static double[] getBarHeights(DescriptorHistogram.ScopeFrequencies aScopeFrequencies) {
        double[] tmpRelative = aScopeFrequencies.relativeFrequencies();
        double[] tmpHeights = new double[tmpRelative.length];
        for (int k = 0; k < tmpRelative.length; k++) {
            tmpHeights[k] = ClusteringTableUtil.toPercentage(tmpRelative[k]);
        }
        return tmpHeights;
    }
    //
    /**
     * Returns the tooltip text of a bar: bin label, name of the scope, absolute number of the bin among the molecules of
     * the scope with a value, and percentage, e.g. "0.25 - 0.50, Cluster 3: 12 of 140 molecules (8.57 %)".
     *
     * @param aBin bin
     * @param aScopeFrequencies frequencies of the scope
     * @param aBinIndex index of the bin
     * @return tooltip text
     */
    public static String getBarTooltipText(DescriptorHistogram.Bin aBin, DescriptorHistogram.ScopeFrequencies aScopeFrequencies, int aBinIndex) {
        return String.format(Locale.ROOT, Message.get("DescriptorHistogramViewController.barTooltip"), aBin.label(), aScopeFrequencies.name(),
                aScopeFrequencies.absoluteFrequencies()[aBinIndex], aScopeFrequencies.getNumberOfFiniteValues(),
                ClusteringTableUtil.formatShare(aScopeFrequencies.relativeFrequencies()[aBinIndex]));
    }
    //
    /**
     * Returns the text of the line below the chart: the molecules without a value per scope, if there are any, or that no
     * molecule has a value.
     *
     * @param aHistogram histogram
     * @return text, empty if all molecules have a value
     */
    public static String getMissingValuesText(DescriptorHistogram aHistogram) {
        if (aHistogram.getBinningMode() == DescriptorHistogram.BinningMode.NO_VALUES) {
            return Message.get("DescriptorHistogramViewController.noValues");
        }
        List<String> tmpParts = new ArrayList<>(2);
        for (DescriptorHistogram.ScopeFrequencies tmpScope : aHistogram.getScopeFrequencies()) {
            if (tmpScope.numberOfMissingValues() > 0) {
                tmpParts.add(String.format(Locale.ROOT, Message.get("DescriptorHistogramViewController.missingValues.scope"),
                        tmpScope.name(), tmpScope.numberOfMissingValues(), tmpScope.numberOfRows()));
            }
        }
        return tmpParts.isEmpty() ? "" : String.format(Message.get("DescriptorHistogramViewController.missingValues"),
                String.join("; ", tmpParts));
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Sets the matrix, the run and the title source and determines the descriptor columns.
     *
     * @param aMatrix matrix
     * @param aRun run, null in the context of the descriptors tab
     * @param aTitleSource title source
     */
    private void setData(FeatureMatrix aMatrix, ClusteringRun aRun, String aTitleSource) {
        this.matrix = aMatrix;
        this.run = aRun;
        this.titleSource = Objects.requireNonNull(aTitleSource, "Given title source is null.");
        this.selectableColumnIndices = DescriptorHistogram.getSelectableColumnIndices(aMatrix);
    }
    //
    /**
     * Sets up the controls of the view: cells of the descriptor and cluster choices, the input of the number of bins,
     * and the actions of the buttons and the check box.
     */
    private void initializeControls() {
        this.view.getDescriptorComboBox().setCellFactory(aListView -> this.createDescriptorCell());
        this.view.getDescriptorComboBox().setButtonCell(this.createDescriptorCell());
        this.view.getDescriptorComboBox().valueProperty().addListener((anObservable, anOldValue, aNewValue) -> {
            if (aNewValue != null) {
                this.view.getDescriptorComboBox().setTooltip(GuiUtil.createTooltip(
                        FeatureTableUtil.getDescriptorDisplayName(this.matrix.getColumn(aNewValue))));
                this.updateBinsControl(aNewValue);
                //the choice takes effect at once, with the applied number of bins
                if (!this.isFillingControls && aNewValue != this.appliedColumnIndex) {
                    this.appliedColumnIndex = aNewValue;
                    this.clusteringChangedNote = "";
                    this.updateChart();
                }
            }
        });
        this.view.getClusterComboBox().setCellFactory(aListView -> this.createClusterCell());
        this.view.getClusterComboBox().setButtonCell(this.createClusterCell());
        this.view.getClusterComboBox().valueProperty().addListener((anObservable, anOldValue, aNewValue) -> {
            //the choice takes effect at once
            if (!this.isFillingControls && this.run != null && aNewValue != null && aNewValue != this.appliedClusterNumber) {
                this.appliedClusterNumber = aNewValue;
                this.clusteringChangedNote = "";
                this.updateChart();
            }
        });
        this.view.getBinsTextField().setTextFormatter(new TextFormatter<>(GuiUtil.getStringToIntegerConverter(),
                this.appliedNumberOfBins, GuiUtil.getPositiveIntegerFilter(false)));
        this.view.getBinsTextField().setOnAction(anEvent -> this.apply());
        this.view.getApplyButton().setOnAction(anEvent -> this.apply());
        this.view.getAllMoleculesCheckBox().selectedProperty().addListener((anObservable, anOldValue, aNewValue) -> this.updateChart());
        this.view.getCsvButton().disableProperty().bind(this.csvExportRunner.isRunningProperty());
        this.view.getCsvButton().setOnAction(anEvent -> this.exportCsv());
        this.view.getPngButton().setOnAction(anEvent -> this.savePng());
        this.view.getCloseButton().setOnAction(anEvent -> this.close());
    }
    //
    /**
     * Fills the descriptor and cluster choices and the number of bins with the applied values.
     */
    private void fillControls() {
        this.isFillingControls = true;
        try {
            this.fillControlsWithAppliedValues();
        } finally {
            this.isFillingControls = false;
        }
    }
    //
    /**
     * Sets the items and values of the controls, see {@link #fillControls()}.
     */
    private void fillControlsWithAppliedValues() {
        List<Integer> tmpColumns = new ArrayList<>(this.selectableColumnIndices.length);
        for (int tmpIndex : this.selectableColumnIndices) {
            tmpColumns.add(tmpIndex);
        }
        this.view.getDescriptorComboBox().setItems(FXCollections.observableArrayList(tmpColumns));
        this.view.getDescriptorComboBox().setValue(this.appliedColumnIndex);
        this.updateBinsControl(this.appliedColumnIndex);
        this.view.getBinsTextField().setText(Integer.toString(this.appliedNumberOfBins));
        if (this.run != null) {
            int tmpNumberOfClusters = this.run.getResult().getNumberOfClusters();
            List<Integer> tmpClusters = new ArrayList<>(tmpNumberOfClusters);
            for (int i = 1; i <= tmpNumberOfClusters; i++) {
                tmpClusters.add(i);
            }
            this.view.getClusterComboBox().setItems(FXCollections.observableArrayList(tmpClusters));
            this.view.getClusterComboBox().setValue(this.appliedClusterNumber == 0 ? null : this.appliedClusterNumber);
            this.view.getClusterComboBox().setDisable(tmpNumberOfClusters == 0);
        }
    }
    //
    /**
     * Enables the number of bins only if the given column is binned as continuous column.
     *
     * @param aColumnIndex column index
     */
    private void updateBinsControl(int aColumnIndex) {
        boolean tmpIsSelectable = DescriptorHistogram.create(this.matrix, aColumnIndex,
                List.of(DescriptorHistogram.Scope.ofAllRows("", this.matrix)), DescriptorHistogram.DEFAULT_NUMBER_OF_BINS)
                .isNumberOfBinsSelectable();
        this.view.getBinsTextField().setDisable(!tmpIsSelectable);
        this.view.getBinsLabel().setDisable(!tmpIsSelectable);
    }
    //
    /**
     * Creates the histogram of the applied values and shows it as bar chart.
     */
    private void updateChart() {
        if (this.view == null) {
            return;
        }
        List<DescriptorHistogram.Scope> tmpScopes = new ArrayList<>(2);
        String tmpAllMoleculesName = Message.get("DescriptorHistogramViewController.allMolecules");
        if (this.run != null && this.appliedClusterNumber > 0) {
            ClusteringResult tmpResult = this.run.getResult();
            tmpScopes.add(new DescriptorHistogram.Scope(String.format(Message.get("DescriptorHistogramViewController.cluster"),
                    this.appliedClusterNumber), tmpResult.getMemberRows(this.appliedClusterNumber - 1)));
            if (this.view.getAllMoleculesCheckBox().isSelected()) {
                tmpScopes.add(DescriptorHistogram.Scope.ofAllRows(tmpAllMoleculesName, this.matrix));
            }
        } else {
            tmpScopes.add(DescriptorHistogram.Scope.ofAllRows(tmpAllMoleculesName, this.matrix));
        }
        this.histogram = DescriptorHistogram.create(this.matrix, this.appliedColumnIndex, tmpScopes, this.appliedNumberOfBins);
        this.view.setChart(this.createChart(this.histogram));
        String tmpInfoText = DescriptorHistogramViewController.joinInfoTexts(this.clusteringChangedNote,
                DescriptorHistogramViewController.getMissingValuesText(this.histogram));
        this.view.getInfoLabel().setText(tmpInfoText);
        this.view.getInfoLabel().setVisible(!tmpInfoText.isEmpty());
        this.view.getInfoLabel().setManaged(!tmpInfoText.isEmpty());
    }
    //
    /**
     * Creates the bar chart of the given histogram: one series per scope, the bins on the x axis with the labels of the
     * model, the relative frequency in percent on the y axis, a tooltip per bar, and a context menu that copies the chart
     * as image.
     *
     * @param aHistogram histogram
     * @return new chart
     */
    private BarChart<String, Number> createChart(DescriptorHistogram aHistogram) {
        FeatureColumn tmpColumn = aHistogram.getColumn();
        List<String> tmpLabels = new ArrayList<>(aHistogram.getNumberOfBins());
        for (DescriptorHistogram.Bin tmpBin : aHistogram.getBins()) {
            tmpLabels.add(tmpBin.label());
        }
        CategoryAxis tmpXAxis = new CategoryAxis(FXCollections.observableArrayList(tmpLabels));
        tmpXAxis.setLabel(String.format(Message.get("DescriptorHistogramViewController.xAxis.label"), tmpColumn.name(),
                FeatureTableUtil.getDescriptorDisplayName(tmpColumn)));
        NumberAxis tmpYAxis = new NumberAxis();
        tmpYAxis.setLabel(Message.get("DescriptorHistogramViewController.yAxis.label"));
        tmpYAxis.setForceZeroInRange(true);
        BarChart<String, Number> tmpChart = new BarChart<>(tmpXAxis, tmpYAxis);
        tmpChart.setAnimated(false);
        tmpChart.setTitle(tmpColumn.name());
        tmpChart.setBarGap(0.0);
        tmpChart.setCategoryGap(aHistogram.getNumberOfBins() > 30 ? 1.0 : 4.0);
        for (DescriptorHistogram.ScopeFrequencies tmpScope : aHistogram.getScopeFrequencies()) {
            XYChart.Series<String, Number> tmpSeries = new XYChart.Series<>();
            tmpSeries.setName(String.format(Message.get("DescriptorHistogramViewController.series.name"), tmpScope.name(),
                    tmpScope.getNumberOfFiniteValues()));
            double[] tmpHeights = DescriptorHistogramViewController.getBarHeights(tmpScope);
            for (int k = 0; k < tmpHeights.length; k++) {
                tmpSeries.getData().add(new XYChart.Data<>(tmpLabels.get(k), tmpHeights[k]));
            }
            tmpChart.getData().add(tmpSeries);
            //the nodes of the bars exist once the series is added
            for (int k = 0; k < tmpSeries.getData().size(); k++) {
                Node tmpBar = tmpSeries.getData().get(k).getNode();
                if (tmpBar != null) {
                    Tooltip.install(tmpBar, GuiUtil.createTooltip(DescriptorHistogramViewController.getBarTooltipText(
                            aHistogram.getBins().get(k), tmpScope, k)));
                }
            }
        }
        MenuItem tmpCopyMenuItem = new MenuItem(Message.get("DescriptorHistogramViewController.copyImage.text"));
        tmpCopyMenuItem.setOnAction(anEvent -> {
            ClipboardContent tmpContent = new ClipboardContent();
            tmpContent.putImage(tmpChart.snapshot(null, null));
            Clipboard.getSystemClipboard().setContent(tmpContent);
        });
        ContextMenu tmpContextMenu = new ContextMenu(tmpCopyMenuItem);
        tmpChart.setOnContextMenuRequested(anEvent -> tmpContextMenu.show(tmpChart, anEvent.getScreenX(), anEvent.getScreenY()));
        return tmpChart;
    }
    //
    /**
     * Creates a cell of the descriptor choice: the column name, the display name of the descriptor as tooltip.
     *
     * @return new cell
     */
    private ListCell<Integer> createDescriptorCell() {
        return new ListCell<>() {
            @Override
            protected void updateItem(Integer anItem, boolean anIsEmpty) {
                super.updateItem(anItem, anIsEmpty);
                if (anIsEmpty || anItem == null) {
                    this.setText(null);
                    this.setTooltip(null);
                } else {
                    FeatureColumn tmpColumn = DescriptorHistogramViewController.this.matrix.getColumn(anItem);
                    this.setText(tmpColumn.name());
                    this.setTooltip(GuiUtil.createTooltip(FeatureTableUtil.getDescriptorDisplayName(tmpColumn)));
                }
            }
        };
    }
    //
    /**
     * Creates a cell of the cluster choice: "Cluster n".
     *
     * @return new cell
     */
    private ListCell<Integer> createClusterCell() {
        return new ListCell<>() {
            @Override
            protected void updateItem(Integer anItem, boolean anIsEmpty) {
                super.updateItem(anItem, anIsEmpty);
                this.setText(anIsEmpty || anItem == null ? null
                        : String.format(Message.get("DescriptorHistogramViewController.cluster"), anItem));
            }
        };
    }
    //
    /**
     * Updates the window title: "Histogram - " and the title source.
     */
    private void updateTitle() {
        if (this.stage != null) {
            this.stage.setTitle(String.format(Message.get("DescriptorHistogramViewController.title"), this.titleSource));
        }
    }
    //
    /**
     * Exports the bins of the shown histogram with the frequencies of the shown series and a last row with the molecules
     * without a value.
     *
     * @return true if the export was started
     */
    private boolean exportCsv() {
        if (this.histogram == null) {
            return false;
        }
        String tmpFileName = FileUtil.replaceIllegalFileNameCharacters(String.format(Message.get("DescriptorHistogramViewController.csvFileName"),
                this.histogram.getColumn().name(), this.titleSource), "_");
        return this.csvExportRunner.export(tmpFileName, this.histogram.getTableHeader(), this.histogram.getTableRows(true));
    }
    //
    /**
     * Saves a snapshot of the chart as PNG file chosen by the user, as the screenshot of the overview: the file chooser
     * starts in the recent directory, the file is written in a background thread, and the outcome is reported in an
     * alert.
     */
    private void savePng() {
        Node tmpChart = this.view.getChart();
        if (tmpChart == null) {
            return;
        }
        File tmpRecentDirectory = new File(this.settingsContainer.getRecentDirectoryPathSetting());
        if (!tmpRecentDirectory.isDirectory()) {
            tmpRecentDirectory = new File(SettingsContainer.RECENT_DIRECTORY_PATH_SETTING_DEFAULT);
        }
        String tmpBaseName = FileUtil.replaceIllegalFileNameCharacters(String.format(Message.get("DescriptorHistogramViewController.csvFileName"),
                this.histogram.getColumn().name(), this.titleSource).replaceAll("\\s+", "_"), "_");
        String tmpProposal = FileUtil.getNonExistingFilePath(tmpRecentDirectory + File.separator + tmpBaseName, Exporter.FileExtension.PNG.toString());
        FileChooser tmpFileChooser = new FileChooser();
        tmpFileChooser.setTitle(Message.get("OverviewView.screenshotButton.fileChooser.title"));
        tmpFileChooser.getExtensionFilters().add(new FileChooser.ExtensionFilter("PNG", "*" + Exporter.FileExtension.PNG));
        tmpFileChooser.setInitialDirectory(tmpRecentDirectory);
        tmpFileChooser.setInitialFileName(tmpProposal.substring(tmpProposal.lastIndexOf(File.separator) + 1));
        File tmpFile = tmpFileChooser.showSaveDialog(this.stage);
        if (tmpFile == null) {
            return;
        }
        if (!tmpFile.getName().toLowerCase(Locale.ROOT).endsWith(Exporter.FileExtension.PNG.toString())) {
            tmpFile = new File(tmpFile.getAbsolutePath() + Exporter.FileExtension.PNG);
        }
        this.settingsContainer.setRecentDirectoryPathSetting(tmpFile.getParent() + File.separator);
        this.writeImage(tmpChart.snapshot(null, null), tmpFile);
    }
    //
    /**
     * Writes the given image as PNG file in a background thread and reports the outcome in an alert.
     *
     * @param anImage image, taken on the JavaFX application thread
     * @param aFile destination file
     */
    void writeImage(WritableImage anImage, File aFile) {
        Task<Void> tmpTask = new Task<>() {
            @Override
            protected Void call() throws IOException {
                ImageIO.write(SwingFXUtils.fromFXImage(anImage, null), "png", aFile);
                return null;
            }
        };
        tmpTask.setOnSucceeded(anEvent -> GuiUtil.guiMessageAlert(Alert.AlertType.INFORMATION,
                Message.get("OverviewView.screenshotButton.success.title"), Message.get("OverviewView.screenshotButton.success.header"),
                aFile.getAbsolutePath()));
        tmpTask.setOnFailed(anEvent -> {
            Throwable tmpCause = tmpTask.getException();
            DescriptorHistogramViewController.LOGGER.log(Level.SEVERE, String.valueOf(tmpCause), tmpCause);
            GuiUtil.guiExceptionAlert(Message.get("OverviewView.screenshotButton.error.title"),
                    Message.get("OverviewView.screenshotButton.error.header"), Message.get("OverviewView.screenshotButton.error.text"),
                    tmpCause instanceof Exception tmpException ? tmpException : new Exception(tmpCause));
        });
        Thread tmpThread = new Thread(tmpTask, "DescriptorHistogram_Screenshot_Thread");
        tmpThread.setDaemon(true);
        tmpThread.setUncaughtExceptionHandler(LogUtil.getUncaughtExceptionHandler());
        tmpThread.start();
    }
    //
    /**
     * Forgets the window after it was closed and stops observing the tab.
     */
    private void dispose() {
        this.removeTabListener();
        this.stage = null;
        this.view = null;
    }
    //
    /**
     * Removes the listener on the observed tab, if any.
     */
    private void removeTabListener() {
        if (this.observedTab != null && this.tabRemovalListener != null) {
            this.observedTab.tabPaneProperty().removeListener(this.tabRemovalListener);
        }
        this.observedTab = null;
        this.tabRemovalListener = null;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Joins the non-empty given texts of the info line with a space.
     *
     * @param aTexts texts, may be empty
     * @return joined text, empty if all texts are empty
     */
    private static String joinInfoTexts(String... aTexts) {
        List<String> tmpParts = new ArrayList<>(aTexts.length);
        for (String tmpText : aTexts) {
            if (tmpText != null && !tmpText.isEmpty()) {
                tmpParts.add(tmpText);
            }
        }
        return String.join(" ", tmpParts);
    }
    //
    /**
     * Returns the given cluster number if the result has that cluster, otherwise cluster 1, or 0 if there is no cluster.
     *
     * @param aClusterNumber cluster number
     * @param aNumberOfClusters number of clusters of the result
     * @return valid cluster number or 0
     */
    private static int getValidClusterNumber(int aClusterNumber, int aNumberOfClusters) {
        if (aNumberOfClusters == 0) {
            return 0;
        }
        return aClusterNumber >= 1 && aClusterNumber <= aNumberOfClusters ? aClusterNumber : 1;
    }
    //</editor-fold>
}
