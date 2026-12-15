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
import de.unijena.cheminf.mortar.gui.views.ClusterProfileView;
import de.unijena.cheminf.mortar.gui.views.DescriptorHistogramView;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusterProfile;
import de.unijena.cheminf.mortar.model.clustering.ClusterSummary;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.clustering.DescriptorHistogram;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureColumn;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.data.FragmentDataModel;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.io.Exporter;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;
import de.unijena.cheminf.mortar.model.util.FileUtil;
import de.unijena.cheminf.mortar.model.util.LogUtil;

import javafx.application.Platform;
import javafx.beans.property.SimpleBooleanProperty;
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
import javafx.scene.control.TableView;
import javafx.scene.control.TextFormatter;
import javafx.scene.control.Tooltip;
import javafx.scene.image.Image;
import javafx.scene.image.WritableImage;
import javafx.scene.input.Clipboard;
import javafx.scene.input.ClipboardContent;
import javafx.scene.input.MouseButton;
import javafx.stage.FileChooser;
import javafx.stage.Modality;
import javafx.stage.Stage;

import javax.imageio.ImageIO;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Objects;
import java.util.function.BiConsumer;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Controls a window with the histogram of a molecular descriptor (see {@link DescriptorHistogram} and
 * {@link DescriptorHistogramView}), in two contexts:
 * <ul>
 *     <li>a clustering tab ({@link #DescriptorHistogramViewController(Stage, SettingsContainer, IConfiguration,
 *     BiConsumer, ClusteringRun, String, int, ClusteringTabController)}): the raw matrix of the run; the profile of the
 *     chosen cluster, or its members and optionally all molecules of the run as second series for comparison;</li>
 *     <li>the descriptors tab ({@link #DescriptorHistogramViewController(Stage, SettingsContainer, IConfiguration,
 *     BiConsumer, FeatureMatrix, String)}): all molecules of the table, one series.</li>
 * </ul>
 * The bins are always defined by all molecules of the matrix, so that the series can be compared; the chart shows the
 * relative frequency in percent per bin (share of the molecules of the series with a value), the tooltip of a bar the
 * absolute number and the percentage; the number of molecules without a value is stated below the chart if it is not 0.
 * A line above the chart (or the profile) says in plain words what is shown, what is compared with what and how the
 * bars are to be read, see {@link #getHistogramExplanationText(DescriptorHistogram, int)}.
 * <p>
 * The choice of the descriptor and of the cluster and the check box "Show all molecules" take effect at once; the
 * number of bins is applied with "Apply" (or Enter in its field), can only be edited for a continuous descriptor and is
 * checked against the bounds of the model. "CSV" exports the bins with the absolute and relative frequencies (in
 * percent) of the shown series, "PNG" saves the chart as image file, its context menu copies it as image.
 * <p>
 * The window title names what is shown and follows every change, e.g. "Cluster Profile - Clustering - Molecules (5) -
 * Cluster 1" or "Histogram - Descriptors", see {@link #createTitle(String, boolean, int)}; the file name proposals of the
 * exports use the title source only.
 * <p>
 * The window is not modal, so that it can stay open next to the clustering tab; it follows a new result of its
 * clustering tab (see {@link #followRun(ClusteringRun, String)}): since the clusters are numbered by size, a number
 * means another cluster after the change, so the window shows cluster 1 and says in its info line that the clustering
 * changed. It is closed when its tab is removed (see {@link #closeWhenRemoved(Tab)}). The cluster choice lists only the
 * clusters selected in the clustering tab (all clusters if none is selected) and follows a changed selection, see
 * {@link #onClusterSelectionChanged()}; a cluster shown on request (e.g. from the overview of the representatives) is
 * listed in addition. The comparison is always with all molecules of the clustering.
 * <p>
 * In the context of a clustering tab, the first entry of the choice ("Show:") is the <b>profile</b> of the chosen
 * cluster, which is shown when the window opens: instead of the chart, two tables ({@link ClusterProfileView}) compare
 * the cluster with all molecules of the clustering, one with the descriptors of the choice and one with the fragments of
 * a fragmentation chosen in place of "Show all molecules" (see {@link ClusterProfile}). The fragmentations are read again
 * whenever the profile is built, so that a fragmentation made in the meantime appears. A double click on a descriptor
 * shows its histogram with all molecules, a double click on a fragment opens the molecules of the cluster that contain
 * it in the overview. "CSV" exports both tables, "PNG" saves the profile as shown.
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
    /**
     * Item of the descriptor choice that stands for the profile of the cluster, not a column index.
     */
    private static final int PROFILE_ITEM = -1;
    /**
     * Applied column index if the matrix has no descriptor column (only the profile is shown).
     */
    private static final int NO_DESCRIPTOR_COLUMN = -2;
    /**
     * Colour of the series "All molecules" when it is shown next to a cluster: a neutral dark grey, so that the
     * cluster keeps the first default colour (orange-red) and stands out; the grey is darker than the orange-red, so that
     * the two can also be told apart with a colour vision deficiency and in a greyscale print.
     */
    private static final String ALL_MOLECULES_SERIES_COLOR = "#666666";
    /**
     * Suffix of the file name of the fragment table of the CSV export of the profile.
     */
    private static final String FRAGMENTS_CSV_FILE_NAME_SUFFIX = "_fragments";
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
    /**
     * Controller of the clustering tab, for the fragmentations of the profile and the overview of molecules; null in the
     * context of the descriptors tab.
     */
    private final ClusteringTabController tabController;
    /**
     * True while the profile is shown and none of its tables has a row, which disables "CSV".
     */
    private final SimpleBooleanProperty isProfileWithoutRows;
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
    /**
     * True if the profile of the cluster is shown instead of a histogram (only in the context of a clustering tab).
     */
    private boolean isProfileShown;
    /**
     * View of the profile, null if the window is not shown.
     */
    private ClusterProfileView profileView;
    /**
     * Fragmentation of the shown profile, null if there is none.
     */
    private String profileFragmentationName;
    /**
     * Descriptor differences of the shown profile, by column positions in {@link #selectableColumnIndices}.
     */
    private List<ClusterProfile.DescriptorDifference> descriptorDifferenceList;
    /**
     * Fragment comparison of the shown profile, null if there is no fragmentation.
     */
    private ClusterProfile.FragmentComparison fragmentComparison;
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
        this(aMainStage, aSettingsContainer, aConfiguration, aStatusBarUpdater, null);
        this.setData(Objects.requireNonNull(aMatrix, "Given matrix is null."), null, aTitleSource);
        this.appliedClusterNumber = 0;
    }
    //
    /**
     * Constructor for the context of a clustering tab: the profile of a cluster, or the members of a cluster, optionally
     * with all molecules of the run as second series. The window is shown by {@link #show()}, with the profile.
     *
     * @param aMainStage main stage, owner of the window
     * @param aSettingsContainer global settings
     * @param aConfiguration configuration to read resource file paths from
     * @param aStatusBarUpdater updates the status bar of the main view
     * @param aRun clustering run of the tab
     * @param aTitleSource name of the source in the window title, e.g. the title of the clustering tab
     * @param aClusterNumber cluster shown first (1 to n); another value gives cluster 1
     * @param aTabController controller of the clustering tab, for the fragmentations of the profile and the overview of
     *                       molecules
     * @throws NullPointerException if a parameter is null
     */
    public DescriptorHistogramViewController(Stage aMainStage, SettingsContainer aSettingsContainer, IConfiguration aConfiguration,
                                             BiConsumer<Thread, String> aStatusBarUpdater, ClusteringRun aRun, String aTitleSource,
                                             int aClusterNumber, ClusteringTabController aTabController) throws NullPointerException {
        this(aMainStage, aSettingsContainer, aConfiguration, aStatusBarUpdater, Objects.requireNonNull(aTabController,
                "Given tab controller is null."));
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
     * @param aTabController controller of the clustering tab in the context of a clustering tab, null in the context of
     *                       the descriptors tab
     */
    private DescriptorHistogramViewController(Stage aMainStage, SettingsContainer aSettingsContainer, IConfiguration aConfiguration,
                                              BiConsumer<Thread, String> aStatusBarUpdater, ClusteringTabController aTabController) {
        this.mainStage = Objects.requireNonNull(aMainStage, "Given main stage is null.");
        this.settingsContainer = Objects.requireNonNull(aSettingsContainer, "Given settings container is null.");
        this.configuration = Objects.requireNonNull(aConfiguration, "Given configuration is null.");
        this.statusBarUpdater = Objects.requireNonNull(aStatusBarUpdater, "Given status bar updater is null.");
        this.tabController = aTabController;
        this.isClusteringContext = aTabController != null;
        this.appliedNumberOfBins = DescriptorHistogram.DEFAULT_NUMBER_OF_BINS;
        this.isFillingControls = false;
        this.clusteringChangedNote = "";
        this.isProfileWithoutRows = new SimpleBooleanProperty(this, "isProfileWithoutRows", false);
        //the window of a clustering tab opens with the profile
        this.isProfileShown = this.isClusteringContext;
        this.descriptorDifferenceList = List.of();
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns whether the matrix has a descriptor column for a histogram; without one, the window of the descriptors tab
     * cannot be shown, while the window of a clustering tab shows only the profile with its fragments.
     *
     * @return true if there is at least one molecular descriptor column
     */
    public boolean hasDescriptorColumns() {
        return this.selectableColumnIndices.length > 0;
    }
    //
    /**
     * Creates and shows the window with the first descriptor column, the default number of bins and the cluster given
     * to the constructor; in the context of a clustering tab with the profile of the cluster, also without a descriptor
     * column. Nothing happens if the window is shown already or, in the context of the descriptors tab, there is no
     * descriptor column.
     */
    public void show() {
        if (this.stage != null || !this.isClusteringContext && !this.hasDescriptorColumns()) {
            return;
        }
        this.appliedColumnIndex = this.hasDescriptorColumns() ? this.selectableColumnIndices[0] : DescriptorHistogramViewController.NO_DESCRIPTOR_COLUMN;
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
        if (this.isClusteringContext) {
            this.profileView = new ClusterProfileView();
            this.initializeProfileView();
        }
        this.initializeControls();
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
     * size and a kept number would silently show another cluster; the info line says that the clustering changed. A
     * shown profile stays shown, with cluster 1; without a descriptor column, only the profile is shown. Nothing happens
     * in the context of the descriptors tab or if the window is not shown.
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
        String tmpColumnName = this.appliedColumnIndex >= 0 ? this.matrix.getColumn(this.appliedColumnIndex).name() : null;
        this.setData(aRun.getRawMatrix(), aRun, aTitleSource);
        if (this.hasDescriptorColumns()) {
            this.appliedColumnIndex = this.selectableColumnIndices[0];
            for (int tmpIndex : this.selectableColumnIndices) {
                if (this.matrix.getColumn(tmpIndex).name().equals(tmpColumnName)) {
                    this.appliedColumnIndex = tmpIndex;
                    break;
                }
            }
        } else {
            this.appliedColumnIndex = DescriptorHistogramViewController.NO_DESCRIPTOR_COLUMN;
            this.isProfileShown = true;
        }
        this.appliedClusterNumber = DescriptorHistogramViewController.getValidClusterNumber(1, aRun.getResult().getNumberOfClusters());
        this.clusteringChangedNote = String.format(Message.get("DescriptorHistogramViewController.clusteringChanged"),
                aRun.getResult().getNumberOfClusters());
        this.fillControls();
        this.updateChart();
    }
    //
    /**
     * Follows a changed selection of the clusters in the clustering tab: the cluster choice lists the selected clusters
     * (all if none is selected); if the shown cluster is no longer selected, the first selected cluster is shown.
     * Nothing happens in the context of the descriptors tab or if the window is not shown.
     */
    public void onClusterSelectionChanged() {
        if (!this.isClusteringContext || this.view == null || this.run == null) {
            return;
        }
        int tmpClusterNumber = ClusteringTableUtil.getShownClusterAfterSelectionChange(this.run.getResult().getNumberOfClusters(),
                this.tabController.getSelectedClusterNumbers(), this.appliedClusterNumber);
        boolean tmpIsChanged = tmpClusterNumber != this.appliedClusterNumber;
        this.appliedClusterNumber = tmpClusterNumber;
        this.fillControls();
        if (tmpIsChanged) {
            this.clusteringChangedNote = "";
            this.updateChart();
        }
    }
    //
    /**
     * Shows the profile of the given cluster, e.g. chosen in the overview of the cluster representatives; the cluster
     * choice lists it also if it is not selected in the clustering tab. Nothing happens in the context of the descriptors
     * tab or if the window is not shown.
     *
     * @param aClusterNumber cluster number (1 to n); another value gives cluster 1
     */
    public void showProfile(int aClusterNumber) {
        if (!this.isClusteringContext || this.view == null) {
            return;
        }
        this.isProfileShown = true;
        this.appliedClusterNumber = DescriptorHistogramViewController.getValidClusterNumber(aClusterNumber,
                this.run.getResult().getNumberOfClusters());
        this.clusteringChangedNote = "";
        this.fillControls();
        this.updateChart();
    }
    //
    /**
     * Shows the histogram of the given descriptor column for the applied cluster with all molecules as second series,
     * e.g. after a double click on its row of the profile. Nothing happens if the window is not shown or the column is
     * no descriptor column of the choice.
     *
     * @param aColumnIndex index of a descriptor column of the matrix
     * @return true if the histogram is shown
     */
    public boolean showDescriptorHistogram(int aColumnIndex) {
        if (this.view == null || Arrays.stream(this.selectableColumnIndices).noneMatch(anIndex -> anIndex == aColumnIndex)) {
            return false;
        }
        this.isProfileShown = false;
        this.appliedColumnIndex = aColumnIndex;
        this.clusteringChangedNote = "";
        this.isFillingControls = true;
        try {
            this.view.getAllMoleculesCheckBox().setSelected(true);
        } finally {
            this.isFillingControls = false;
        }
        this.fillControls();
        this.updateChart();
        return true;
    }
    //
    /**
     * Returns whether the profile of the cluster is shown instead of a histogram.
     *
     * @return true if the profile is shown
     */
    public boolean isProfileShown() {
        return this.isProfileShown;
    }
    //
    /**
     * Returns the view of the profile.
     *
     * @return profile view, null if the window is not shown or in the context of the descriptors tab
     */
    public ClusterProfileView getProfileView() {
        return this.profileView;
    }
    //
    /**
     * Returns the fragmentation of the shown profile.
     *
     * @return fragmentation name, null if there is none
     */
    public String getProfileFragmentationName() {
        return this.profileFragmentationName;
    }
    //
    /**
     * Returns the descriptor differences of the shown profile.
     *
     * @return unmodifiable list, empty if no profile was shown
     */
    public List<ClusterProfile.DescriptorDifference> getDescriptorDifferences() {
        return this.descriptorDifferenceList;
    }
    //
    /**
     * Returns the fragment comparison of the shown profile.
     *
     * @return comparison, null if there is no fragmentation or no profile was shown
     */
    public ClusterProfile.FragmentComparison getFragmentComparison() {
        return this.fragmentComparison;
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
        if (tmpColumnIndex == DescriptorHistogramViewController.PROFILE_ITEM) {
            //the profile has no bins, only the cluster is applied
            Integer tmpClusterNumber = this.view.getClusterComboBox().getValue();
            if (this.run != null && tmpClusterNumber != null) {
                this.appliedClusterNumber = tmpClusterNumber;
            }
            this.isProfileShown = true;
            this.updateChart();
            return true;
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
        this.isProfileShown = false;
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
    //
    /**
     * Returns the text of the line above the chart, which says what the histogram shows: the descriptor and the molecules
     * of the series (all molecules, a cluster, or a cluster compared with all molecules), and how the bar heights are to
     * be read (one value or a range of values per bar). Without values, only the first sentence is given; the info line
     * below the chart says that there are none.
     *
     * @param aHistogram histogram whose first scope is the cluster and whose second scope, if any, is all molecules; or
     *                   whose only scope is all molecules
     * @param aClusterNumber number of the cluster of the first scope (1 to n), 0 if the only scope is all molecules
     * @return text
     */
    public static String getHistogramExplanationText(DescriptorHistogram aHistogram, int aClusterNumber) {
        String tmpName = aHistogram.getColumn().name();
        int tmpNumberOfMolecules = aHistogram.getNumberOfReferenceRows();
        boolean tmpIsComparison = aHistogram.getScopeFrequencies().size() > 1;
        String tmpSeriesText;
        if (aClusterNumber <= 0) {
            tmpSeriesText = String.format(Message.get("DescriptorHistogramViewController.explanation.allMolecules"), tmpName, tmpNumberOfMolecules);
        } else {
            tmpSeriesText = String.format(Message.get(tmpIsComparison ? "DescriptorHistogramViewController.explanation.clusterAndAll"
                            : "DescriptorHistogramViewController.explanation.cluster"), tmpName, aClusterNumber,
                    aHistogram.getScopeFrequencies().getFirst().numberOfRows(), tmpNumberOfMolecules);
        }
        if (aHistogram.getBinningMode() == DescriptorHistogram.BinningMode.NO_VALUES) {
            return tmpSeriesText;
        }
        boolean tmpIsOneValuePerBar = aHistogram.getBinningMode() == DescriptorHistogram.BinningMode.INTEGER_VALUES;
        String tmpBarKey = "DescriptorHistogramViewController.explanation." + (tmpIsComparison ? "twoSeries" : "oneSeries")
                + (tmpIsOneValuePerBar ? ".value" : ".range");
        return tmpSeriesText + " " + Message.get(tmpBarKey);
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
            if (aNewValue == null) {
                return;
            }
            if (aNewValue == DescriptorHistogramViewController.PROFILE_ITEM) {
                this.view.getDescriptorComboBox().setTooltip(GuiUtil.createTooltip(Message.get("DescriptorHistogramViewController.profileItem.tooltip")));
                //the choice takes effect at once
                if (!this.isFillingControls && !this.isProfileShown) {
                    this.isProfileShown = true;
                    this.clusteringChangedNote = "";
                    this.updateChart();
                }
                return;
            }
            this.view.getDescriptorComboBox().setTooltip(GuiUtil.createTooltip(
                    FeatureTableUtil.getDescriptorDisplayName(this.matrix.getColumn(aNewValue))));
            this.updateBinsControl(aNewValue);
            //the choice takes effect at once, with the applied number of bins
            if (!this.isFillingControls && (aNewValue != this.appliedColumnIndex || this.isProfileShown)) {
                this.appliedColumnIndex = aNewValue;
                this.isProfileShown = false;
                this.clusteringChangedNote = "";
                this.updateChart();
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
        this.view.getAllMoleculesCheckBox().selectedProperty().addListener((anObservable, anOldValue, aNewValue) -> {
            if (!this.isFillingControls) {
                this.updateChart();
            }
        });
        this.view.getFragmentationComboBox().valueProperty().addListener((anObservable, anOldValue, aNewValue) -> {
            //the choice takes effect at once
            if (!this.isFillingControls && aNewValue != null && !aNewValue.equals(this.profileFragmentationName)) {
                this.profileFragmentationName = aNewValue;
                this.clusteringChangedNote = "";
                this.updateChart();
            }
        });
        //with the profile, "CSV" needs a table with rows
        this.view.getCsvButton().disableProperty().bind(this.csvExportRunner.isRunningProperty().or(this.isProfileWithoutRows));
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
        this.view.getDescriptorComboBox().setItems(FXCollections.observableArrayList(
                DescriptorHistogramViewController.createChoiceItems(this.selectableColumnIndices, this.isClusteringContext)));
        this.view.getDescriptorComboBox().setValue(this.isProfileShown ? DescriptorHistogramViewController.PROFILE_ITEM : this.appliedColumnIndex);
        //without a descriptor column, the profile is the only entry
        this.view.getDescriptorComboBox().setDisable(!this.hasDescriptorColumns());
        if (this.hasDescriptorColumns()) {
            this.updateBinsControl(this.appliedColumnIndex);
        }
        this.view.getBinsTextField().setText(Integer.toString(this.appliedNumberOfBins));
        if (this.run != null) {
            int tmpNumberOfClusters = this.run.getResult().getNumberOfClusters();
            //the selected clusters of the tab (all if none is selected) and the shown one
            List<Integer> tmpClusters = ClusteringTableUtil.getClusterChoiceNumbers(tmpNumberOfClusters,
                    this.tabController == null ? List.of() : this.tabController.getSelectedClusterNumbers(), this.appliedClusterNumber);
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
     * Creates the histogram of the applied values and shows it as bar chart, or shows the profile, see
     * {@link #updateProfile()}; the window title follows what is shown, see {@link #updateTitle()}.
     */
    private void updateChart() {
        if (this.view == null) {
            return;
        }
        this.updateTitle();
        if (this.isClusteringContext) {
            this.view.setProfileControlsShown(this.isProfileShown);
            if (this.isProfileShown) {
                this.updateProfile();
                return;
            }
            this.isProfileWithoutRows.set(false);
            //the controls of the bins after the profile
            this.updateBinsControl(this.appliedColumnIndex);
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
        this.setExplanationText(DescriptorHistogramViewController.getHistogramExplanationText(this.histogram,
                this.run != null ? this.appliedClusterNumber : 0));
        String tmpInfoText = DescriptorHistogramViewController.joinInfoTexts(this.clusteringChangedNote,
                DescriptorHistogramViewController.getMissingValuesText(this.histogram));
        this.view.getInfoLabel().setText(tmpInfoText);
        this.view.getInfoLabel().setVisible(!tmpInfoText.isEmpty());
        this.view.getInfoLabel().setManaged(!tmpInfoText.isEmpty());
    }
    //
    /**
     * Shows the given text in the line above the chart or the profile; the line is hidden if the text is empty.
     *
     * @param aText text, may be empty
     */
    private void setExplanationText(String aText) {
        this.view.getExplanationLabel().setText(aText);
        this.view.getExplanationLabel().setVisible(!aText.isEmpty());
        this.view.getExplanationLabel().setManaged(!aText.isEmpty());
    }
    //
    /**
     * Creates the bar chart of the given histogram: one series per scope, the bins on the x axis with the labels of the
     * model, the relative frequency in percent on the y axis, a tooltip per bar, and a context menu that copies the chart
     * as image. With two series (a cluster and all molecules), the series of all molecules is grey (see
     * {@link #ALL_MOLECULES_SERIES_COLOR}), the cluster keeps the first default colour.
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
        if (aHistogram.getScopeFrequencies().size() > 1) {
            //the second series is all molecules: grey instead of the second default colour, for its bars and its legend
            // symbol; the looked-up colour of the default style sheet (Modena) is overridden for this chart only
            tmpChart.setStyle("CHART_COLOR_2: " + DescriptorHistogramViewController.ALL_MOLECULES_SERIES_COLOR + ";");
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
     * Creates a cell of the descriptor choice: the column name, the display name of the descriptor as tooltip; the entry
     * of the profile in the context of a clustering tab.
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
                } else if (anItem == DescriptorHistogramViewController.PROFILE_ITEM) {
                    this.setText(Message.get("DescriptorHistogramViewController.profileItem.text"));
                    this.setTooltip(GuiUtil.createTooltip(Message.get("DescriptorHistogramViewController.profileItem.tooltip")));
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
     * Updates the window title to what is shown, see {@link #createTitle(String, boolean, int)}.
     */
    private void updateTitle() {
        if (this.stage != null) {
            this.stage.setTitle(DescriptorHistogramViewController.createTitle(this.titleSource, this.isClusteringContext && this.isProfileShown,
                    this.run != null ? this.appliedClusterNumber : 0));
        }
    }
    //
    /**
     * Exports the bins of the shown histogram with the frequencies of the shown series and a last row with the molecules
     * without a value; with the profile, its tables, see {@link #exportProfileCsv()}.
     *
     * @return true if the export was started
     */
    private boolean exportCsv() {
        if (this.isProfileShown) {
            return this.exportProfileCsv();
        }
        if (this.histogram == null) {
            return false;
        }
        String tmpFileName = FileUtil.replaceIllegalFileNameCharacters(String.format(Message.get("DescriptorHistogramViewController.csvFileName"),
                this.histogram.getColumn().name(), this.titleSource), "_");
        return this.csvExportRunner.export(tmpFileName, this.histogram.getTableHeader(), this.histogram.getTableRows(true));
    }
    //
    /**
     * Saves a snapshot of the chart (or of the profile as shown) as PNG file chosen by the user, as the screenshot of the
     * overview: the file chooser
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
        String tmpBaseName = FileUtil.replaceIllegalFileNameCharacters((this.isProfileShown ? this.getProfileFileName()
                : String.format(Message.get("DescriptorHistogramViewController.csvFileName"), this.histogram.getColumn().name(), this.titleSource))
                .replaceAll("\\s+", "_"), "_");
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
     * Sets up the profile view: a double click on a descriptor row or its context menu entry shows the histogram of the
     * descriptor, a double click on a fragment row or its context menu entry opens the molecules of the cluster that
     * contain the fragment.
     */
    private void initializeProfileView() {
        TableView<ClusterProfile.DescriptorDifference> tmpDescriptorTable = this.profileView.getDescriptorTableView();
        tmpDescriptorTable.setOnMouseClicked(anEvent -> {
            if (anEvent.getButton() == MouseButton.PRIMARY && anEvent.getClickCount() == 2) {
                this.showHistogramOfSelectedDescriptor();
            }
        });
        this.profileView.getShowHistogramMenuItem().setOnAction(anEvent -> this.showHistogramOfSelectedDescriptor());
        TableView<ClusterProfile.FragmentDifference> tmpFragmentTable = this.profileView.getFragmentTableView();
        tmpFragmentTable.setOnMouseClicked(anEvent -> {
            if (anEvent.getButton() == MouseButton.PRIMARY && anEvent.getClickCount() == 2) {
                //after the mouse event, so that its further events do not reach the window blocked by the overview
                Platform.runLater(this::openMoleculesOfSelectedFragment);
            }
        });
        this.profileView.getShowMoleculesMenuItem().setOnAction(anEvent -> Platform.runLater(this::openMoleculesOfSelectedFragment));
    }
    //
    /**
     * Shows the histogram of the descriptor of the selected row of the profile, see {@link #showDescriptorHistogram(int)}.
     *
     * @return true if the histogram is shown
     */
    private boolean showHistogramOfSelectedDescriptor() {
        if (this.profileView == null) {
            return false;
        }
        ClusterProfile.DescriptorDifference tmpDifference = this.profileView.getDescriptorTableView().getSelectionModel().getSelectedItem();
        if (tmpDifference == null || tmpDifference.columnPosition() >= this.selectableColumnIndices.length) {
            return false;
        }
        return this.showDescriptorHistogram(this.selectableColumnIndices[tmpDifference.columnPosition()]);
    }
    //
    /**
     * Opens the molecules of the applied cluster that contain the fragment of the selected row of the profile in the
     * overview, owned by this window, in the order of the overview of the cluster (the representative first if it contains
     * the fragment, then descending similarity to the representative, see
     * {@link ClusteringTableUtil#getClusterMolecules(ClusteringRun, ClusterSummary)}).
     *
     * @return true if the overview was opened
     */
    private boolean openMoleculesOfSelectedFragment() {
        if (this.profileView == null || this.stage == null || this.run == null || this.appliedClusterNumber == 0
                || this.profileFragmentationName == null) {
            return false;
        }
        ClusterProfile.FragmentDifference tmpDifference = this.profileView.getFragmentTableView().getSelectionModel().getSelectedItem();
        if (tmpDifference == null) {
            return false;
        }
        String tmpFragmentationName = this.profileFragmentationName;
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>();
        ClusterSummary tmpSummary = this.run.getResult().getClusterSummary(this.appliedClusterNumber - 1);
        for (MoleculeDataModel tmpMolecule : ClusteringTableUtil.getClusterMolecules(this.run, tmpSummary)) {
            Collection<String> tmpKeys = DescriptorHistogramViewController.getFragmentKeys(tmpMolecule, tmpFragmentationName);
            if (tmpKeys != null && tmpKeys.contains(tmpDifference.key())) {
                tmpMolecules.add(tmpMolecule);
            }
        }
        if (tmpMolecules.isEmpty()) {
            return false;
        }
        this.tabController.openMoleculesOverview(this.stage, String.format(Message.get("DescriptorHistogramViewController.fragmentMolecules.title"),
                this.titleSource, this.appliedClusterNumber, tmpDifference.key()), tmpMolecules);
        return true;
    }
    //
    /**
     * Builds the profile of the applied cluster and shows it in place of the chart: the descriptor differences of the
     * descriptor columns of the choice, the fragmentations of the molecules (read again, so that a fragmentation made in
     * the meantime appears; the applied one is kept if it is still there, otherwise see
     * {@link #getPreselectedFragmentationName(List)}), the fragment differences of the applied fragmentation, the
     * line above the tables with what is compared and how to read the tables, and the info line below them.
     */
    private void updateProfile() {
        ClusteringResult tmpResult = this.run.getResult();
        int[] tmpClusterRows = this.appliedClusterNumber > 0 ? tmpResult.getMemberRows(this.appliedClusterNumber - 1) : new int[0];
        //descriptors
        List<float[]> tmpColumnValues = new ArrayList<>(this.selectableColumnIndices.length);
        List<FeatureColumn> tmpColumns = new ArrayList<>(this.selectableColumnIndices.length);
        for (int tmpIndex : this.selectableColumnIndices) {
            tmpColumnValues.add(this.matrix.getColumnValues(tmpIndex));
            tmpColumns.add(this.matrix.getColumn(tmpIndex));
        }
        this.descriptorDifferenceList = this.appliedClusterNumber > 0
                ? ClusterProfile.compareDescriptors(tmpColumnValues, tmpClusterRows) : List.of();
        //without descriptor columns, the descriptor table keeps its place but is disabled
        this.profileView.setDescriptorTableEnabled(this.hasDescriptorColumns());
        this.profileView.setDescriptorDifferences(this.descriptorDifferenceList, tmpColumns, Message.get(!this.hasDescriptorColumns()
                ? "DescriptorHistogramViewController.profile.noDescriptorColumns" : this.appliedClusterNumber > 0
                ? "DescriptorHistogramViewController.profile.noDescriptorDifference" : "DescriptorHistogramViewController.profile.noCluster"));
        //fragmentations, read again every time
        List<String> tmpFragmentationNames = this.getAvailableFragmentationNames();
        if (this.profileFragmentationName == null || !tmpFragmentationNames.contains(this.profileFragmentationName)) {
            this.profileFragmentationName = this.getPreselectedFragmentationName(tmpFragmentationNames);
        }
        this.isFillingControls = true;
        try {
            this.view.getFragmentationComboBox().setItems(FXCollections.observableArrayList(tmpFragmentationNames));
            this.view.getFragmentationComboBox().setValue(this.profileFragmentationName);
            this.view.getFragmentationComboBox().setDisable(tmpFragmentationNames.isEmpty());
        } finally {
            this.isFillingControls = false;
        }
        //fragments
        String tmpFragmentsPlaceholder;
        Map<String, FragmentDataModel> tmpFragmentMap = new HashMap<>();
        if (this.profileFragmentationName == null) {
            this.fragmentComparison = null;
            tmpFragmentsPlaceholder = Message.get("DescriptorHistogramViewController.profile.notFragmented");
        } else {
            List<Collection<String>> tmpFragmentKeys = new ArrayList<>(this.run.getMolecules().size());
            for (MoleculeDataModel tmpMolecule : this.run.getMolecules()) {
                tmpFragmentKeys.add(DescriptorHistogramViewController.collectFragments(tmpMolecule, this.profileFragmentationName, tmpFragmentMap));
            }
            this.fragmentComparison = ClusterProfile.compareFragments(tmpFragmentKeys, tmpClusterRows);
            tmpFragmentsPlaceholder = Message.get(this.appliedClusterNumber == 0 ? "DescriptorHistogramViewController.profile.noCluster"
                    : this.fragmentComparison.clusterFragmentedCount() == 0 ? "DescriptorHistogramViewController.profile.clusterNotFragmented"
                    : "DescriptorHistogramViewController.profile.noFragments");
        }
        this.profileView.setFragmentDifferences(this.fragmentComparison == null ? List.of() : this.fragmentComparison.differences(),
                tmpFragmentMap, tmpFragmentsPlaceholder);
        this.view.setChart(this.profileView);
        this.isProfileWithoutRows.set(this.descriptorDifferenceList.isEmpty()
                && (this.fragmentComparison == null || this.fragmentComparison.differences().isEmpty()));
        //explanation line above the tables, info line below them
        this.setExplanationText(this.appliedClusterNumber == 0 ? "" : String.format(Message.get("DescriptorHistogramViewController.profile.explanation"),
                this.appliedClusterNumber, tmpClusterRows.length, this.matrix.getRowCount()));
        String tmpUnfragmentedText = this.fragmentComparison == null || this.fragmentComparison.allUnfragmentedCount() == 0 ? ""
                : String.format(Message.get("DescriptorHistogramViewController.profile.unfragmented"), this.fragmentComparison.allUnfragmentedCount(),
                        this.profileFragmentationName, this.fragmentComparison.clusterUnfragmentedCount());
        String tmpInfoText = DescriptorHistogramViewController.joinInfoTexts(this.clusteringChangedNote, tmpUnfragmentedText);
        this.view.getInfoLabel().setText(tmpInfoText);
        this.view.getInfoLabel().setVisible(!tmpInfoText.isEmpty());
        this.view.getInfoLabel().setManaged(!tmpInfoText.isEmpty());
    }
    //
    /**
     * Returns the fragmentations that at least one molecule of the run underwent, in the order in which they were done
     * (see {@link ClusteringTabController#getFragmentationNamesInCreationOrder()}); a fragmentation that is still running
     * has no tab yet and is not offered.
     *
     * @return new list of fragmentation names, the most recent one last
     */
    private List<String> getAvailableFragmentationNames() {
        List<String> tmpNames = new ArrayList<>();
        for (String tmpName : this.tabController.getFragmentationNamesInCreationOrder()) {
            for (MoleculeDataModel tmpMolecule : this.run.getMolecules()) {
                if (tmpMolecule.hasMoleculeUndergoneSpecificFragmentation(tmpName)) {
                    tmpNames.add(tmpName);
                    break;
                }
            }
        }
        return tmpNames;
    }
    //
    /**
     * Returns the fragmentation that is chosen when the profile has none yet: the fragmentation of the source of the
     * clustering tab (a fragments or items tab), otherwise the one of the fragment fingerprint of the run, otherwise the
     * most recent one; each only if it is available.
     *
     * @param anAvailableNameList available fragmentation names, the most recent one last
     * @return fragmentation name, null if none is available
     */
    private String getPreselectedFragmentationName(List<String> anAvailableNameList) {
        if (anAvailableNameList.isEmpty()) {
            return null;
        }
        String tmpSourceName = this.tabController.getSourceFragmentationName();
        if (tmpSourceName != null && anAvailableNameList.contains(tmpSourceName)) {
            return tmpSourceName;
        }
        String tmpFingerprintName = this.run.getFragmentationName();
        if (tmpFingerprintName != null && anAvailableNameList.contains(tmpFingerprintName)) {
            return tmpFingerprintName;
        }
        return anAvailableNameList.getLast();
    }
    //
    /**
     * Exports the tables of the shown profile that have rows, in their default order, with one file chooser, see
     * {@link #createProfileCsvTables(List, List, ClusterProfile.FragmentComparison)}: the descriptor table under the
     * chosen name and the fragment table under the chosen name with the suffix {@value #FRAGMENTS_CSV_FILE_NAME_SUFFIX};
     * if there is only the fragment table, the proposed name already has the suffix.
     *
     * @return true if the export was started
     */
    private boolean exportProfileCsv() {
        List<String> tmpColumnNames = new ArrayList<>(this.selectableColumnIndices.length);
        for (int tmpIndex : this.selectableColumnIndices) {
            tmpColumnNames.add(this.matrix.getColumn(tmpIndex).name());
        }
        List<CsvExportRunner.Table> tmpTables = DescriptorHistogramViewController.createProfileCsvTables(this.descriptorDifferenceList,
                tmpColumnNames, this.fragmentComparison);
        if (tmpTables.isEmpty()) {
            return false;
        }
        return this.csvExportRunner.exportTables(FileUtil.replaceIllegalFileNameCharacters(this.getProfileFileName()
                + tmpTables.getFirst().fileNameSuffix(), "_"), tmpTables);
    }
    //
    /**
     * Returns the proposed file name (without extension) of the exports of the profile, e.g.
     * "ClusterProfile_2_Clustering - Molecules (12)".
     *
     * @return file name proposal
     */
    private String getProfileFileName() {
        return String.format(Message.get("DescriptorHistogramViewController.profileFileName"), this.appliedClusterNumber, this.titleSource);
    }
    //
    /**
     * Forgets the window after it was closed and stops observing the tab.
     */
    private void dispose() {
        this.removeTabListener();
        this.stage = null;
        this.view = null;
        this.profileView = null;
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
    //<editor-fold desc="package-private static methods" defaultstate="collapsed">
    /**
     * Returns the items of the descriptor choice: in the context of a clustering tab the profile first, then the given
     * descriptor columns; without descriptor columns, the profile is the only item of a clustering tab.
     *
     * @param aSelectableColumnIndices indices of the descriptor columns
     * @param anIsClusteringContext true in the context of a clustering tab
     * @return new list of items, {@link #PROFILE_ITEM} for the profile
     */
    static List<Integer> createChoiceItems(int[] aSelectableColumnIndices, boolean anIsClusteringContext) {
        List<Integer> tmpItems = new ArrayList<>(aSelectableColumnIndices.length + 1);
        if (anIsClusteringContext) {
            tmpItems.add(DescriptorHistogramViewController.PROFILE_ITEM);
        }
        for (int tmpIndex : aSelectableColumnIndices) {
            tmpItems.add(tmpIndex);
        }
        return tmpItems;
    }
    //
    /**
     * Returns the window title, which names what is shown, in the form of the other windows of a clustering tab (kind of
     * window, title of the tab, cluster): "Cluster Profile - " or "Histogram - ", the title source and, if a cluster is
     * shown, " - Cluster n", e.g. "Cluster Profile - Clustering - Molecules (5) - Cluster 1" or "Histogram - Descriptors".
     *
     * @param aTitleSource name of the source, e.g. the title of the clustering tab
     * @param anIsProfileShown true if the profile of the cluster is shown, false for a histogram
     * @param aClusterNumber shown cluster (1 to n), 0 if no cluster is shown (descriptors tab, clustering without cluster)
     * @return window title
     */
    static String createTitle(String aTitleSource, boolean anIsProfileShown, int aClusterNumber) {
        String tmpTitle = String.format(Message.get(anIsProfileShown ? "DescriptorHistogramViewController.profileTitle"
                : "DescriptorHistogramViewController.title"), aTitleSource);
        return aClusterNumber > 0 ? String.format(Message.get("DescriptorHistogramViewController.clusterTitle"), tmpTitle, aClusterNumber) : tmpTitle;
    }
    //
    /**
     * Returns the tables of the CSV export of a profile that have rows: the descriptor table (no file name suffix) if
     * there is a descriptor difference, and the fragment table (suffix {@value #FRAGMENTS_CSV_FILE_NAME_SUFFIX}) if there
     * is a fragment difference.
     *
     * @param aDescriptorDifferenceList descriptor differences
     * @param aColumnNameList names of the descriptor columns by the column positions of the differences
     * @param aFragmentComparison fragment comparison, null if there is no fragmentation
     * @return new list of tables, empty if no table has rows
     */
    static List<CsvExportRunner.Table> createProfileCsvTables(List<ClusterProfile.DescriptorDifference> aDescriptorDifferenceList,
                                                              List<String> aColumnNameList, ClusterProfile.FragmentComparison aFragmentComparison) {
        List<CsvExportRunner.Table> tmpTables = new ArrayList<>(2);
        if (!aDescriptorDifferenceList.isEmpty()) {
            tmpTables.add(new CsvExportRunner.Table("", ClusterProfile.getDescriptorTableHeader(),
                    ClusterProfile.getDescriptorTableRows(aDescriptorDifferenceList, aColumnNameList)));
        }
        if (aFragmentComparison != null && !aFragmentComparison.differences().isEmpty()) {
            tmpTables.add(new CsvExportRunner.Table(DescriptorHistogramViewController.FRAGMENTS_CSV_FILE_NAME_SUFFIX,
                    ClusterProfile.getFragmentTableHeader(), ClusterProfile.getFragmentTableRows(aFragmentComparison.differences())));
        }
        return tmpTables;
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
     * Returns the unique SMILES of the fragments of the given molecule from the given fragmentation.
     *
     * @param aMolecule molecule
     * @param aFragmentationName fragmentation name
     * @return unique SMILES of the fragments, null if the molecule did not undergo the fragmentation
     */
    private static Collection<String> getFragmentKeys(MoleculeDataModel aMolecule, String aFragmentationName) {
        return DescriptorHistogramViewController.collectFragments(aMolecule, aFragmentationName, new HashMap<>());
    }
    //
    /**
     * Returns the unique SMILES of the fragments of the given molecule from the given fragmentation and adds the
     * fragments that are not in the given map yet to it.
     *
     * @param aMolecule molecule
     * @param aFragmentationName fragmentation name
     * @param aFragmentMap fragments by their unique SMILES, extended
     * @return unique SMILES of the fragments, null if the molecule did not undergo the fragmentation
     */
    private static Collection<String> collectFragments(MoleculeDataModel aMolecule, String aFragmentationName,
                                                       Map<String, FragmentDataModel> aFragmentMap) {
        if (!aMolecule.hasMoleculeUndergoneSpecificFragmentation(aFragmentationName)) {
            return null;
        }
        List<FragmentDataModel> tmpFragments = aMolecule.getFragmentsOfSpecificFragmentation(aFragmentationName);
        if (tmpFragments == null) {
            //removed in the meantime
            return null;
        }
        List<String> tmpKeys = new ArrayList<>(tmpFragments.size());
        for (FragmentDataModel tmpFragment : List.copyOf(tmpFragments)) {
            tmpKeys.add(tmpFragment.getUniqueSmiles());
            aFragmentMap.putIfAbsent(tmpFragment.getUniqueSmiles(), tmpFragment);
        }
        return tmpKeys;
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
