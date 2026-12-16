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
import de.unijena.cheminf.mortar.gui.controls.CustomPaginationSkin;
import de.unijena.cheminf.mortar.gui.controls.GridTabForTableView;
import de.unijena.cheminf.mortar.gui.util.ClusteringTableUtil;
import de.unijena.cheminf.mortar.gui.util.GuiDefinitions;
import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.gui.views.DescriptorsDataTableView;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusteringInputException;
import de.unijena.cheminf.mortar.model.clustering.ClusteringMoleculeSelector;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.clustering.ClusteringService;
import de.unijena.cheminf.mortar.model.clustering.ClusteringTask;
import de.unijena.cheminf.mortar.model.clustering.FeatureCalculationTask;
import de.unijena.cheminf.mortar.model.clustering.algorithm.StepDirection;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureChoice;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureSetup;
import de.unijena.cheminf.mortar.model.clustering.feature.MatrixFeatureSource;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.io.FeatureMatrixCsvTable;
import de.unijena.cheminf.mortar.model.settings.SettingsContainer;
import de.unijena.cheminf.mortar.model.util.LogUtil;

import javafx.application.Platform;
import javafx.beans.binding.Bindings;
import javafx.beans.binding.BooleanBinding;
import javafx.beans.property.Property;
import javafx.beans.property.ReadOnlyBooleanProperty;
import javafx.beans.property.ReadOnlyBooleanWrapper;
import javafx.beans.value.ObservableBooleanValue;
import javafx.collections.ListChangeListener;
import javafx.concurrent.Task;
import javafx.scene.control.Alert;
import javafx.scene.control.Button;
import javafx.scene.control.Pagination;
import javafx.scene.control.Tab;
import javafx.scene.control.TabPane;
import javafx.scene.layout.HBox;
import javafx.scene.layout.Priority;
import javafx.scene.layout.VBox;
import javafx.stage.Stage;

import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.concurrent.CancellationException;
import java.util.concurrent.TimeUnit;
import java.util.function.BiConsumer;
import java.util.function.Consumer;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Controls the clustering part of the main view, so that the {@link MainViewController} only delegates to it: the
 * controls of the clustering actions in the second action row of the table tabs (in the molecules tab the combo box
 * of the feature choice, see {@link ClusteringFeatureControls}, and "Descriptors"; in the fragments and items tabs the
 * combo box of their feature choice, which offers the fragment fingerprint, and "Cluster"; in the descriptors tab
 * "Cluster"; each followed by the "Cancel" button of the running job), the background job of the
 * clustering (the calculation of the descriptors, a clustering, or a step "Finer" or "Coarser"), the tab "Descriptors"
 * with its CSV export, the tabs "Clustering" (one per source, see {@link ClusteringTabController}), the clustering
 * settings window, and the export of the clustering data (File &gt; Export, see
 * {@link ClusteringDataExportViewController}), which is possible while the descriptors tab or a clustering tab exists
 * (see {@link #hasExportableDataProperty()}), and the exports of a diverse subset and a training/test split (File &gt;
 * Export, see {@link DiverseSubsetExportViewController} and {@link TrainTestSplitExportViewController}), which are
 * possible while a clustering tab exists (see {@link #hasClusteringDataProperty()}). The description of the features of the descriptors tab and of every
 * clustering tab (see {@link FeatureSetup}) is kept for this export.
 * A clustering tab can open the molecules of its selected clusters in a tab of their own (see
 * {@link ClusterMoleculesTabController}), whose controls are those of the molecules tab for these molecules: the
 * fragmentation (via the starter given to {@link #addMoleculesTabButtons(GridTabForTableView, List, Button, Button, Consumer)})
 * and "Descriptors" (see {@link #addDescriptorControls(GridTabForTableView, List)}).
 * <p>
 * "Cluster" clusters with the base value of the resolution scale of the selected algorithm; the source decides the
 * molecules and features: from the descriptors tab the molecules and the calculated values of that table (its feature
 * matrix, see {@link MatrixFeatureSource}, so that changed settings cannot change them), and from a fragments or items
 * tab the selected molecules that underwent its fragmentation, with the features of the feature choice of the
 * fragments and items tabs (the fragment fingerprint of the fragmentation is built from these molecules). "Descriptors"
 * in the molecules tab calculates the features of the feature choice of the molecules tab (see
 * {@link ClusteringService#getFeatureChoice(boolean)}); the molecules tab has no "Cluster", its molecules are clustered
 * via "Descriptors" and the descriptors tab. Clustering a source again updates its clustering tab in place. The action
 * buttons are disabled while the feature choice gives no feature.
 * <p>
 * The molecules of a job are assembled in one place, {@link #selectMolecules(List, String)}, in the canonical order of a
 * {@link ClusteringMoleculeSelector} (the import order), so that sorting a table does not change a clustering; every
 * clustering and descriptor calculation runs on the canonical order (see
 * {@link #startClustering(List, String, FeatureMatrix, String, String)}), while the descriptors tab shows its molecules
 * in the order of the molecules table.
 * <p>
 * Only one job of this controller runs at a time; while it runs, the "Cancel" button next to its button is visible and
 * the fragmentation button is disabled, and while the fragmentation runs, the buttons of this controller are disabled
 * (the disabled state of the fragmentation button tells that the fragmentation runs). The status bar shows the job
 * like the other background jobs. The results are shown in tabs that are removed, together with all other tabs, when
 * new molecules are imported, see {@link #reset()}.
 * <p>
 * Extension points of the later steps: further clustering buttons are added in
 * {@link #addMoleculesTabButtons(GridTabForTableView, List, Button, Button, Consumer)}, {@link #createDescriptorsTab(FeatureMatrix, List)}
 * and {@link ClusteringTabController} (second action row, before the cancel button) and run via
 * {@link #startJob(Task, MainViewController.ThreadType, String)}; further CSV buttons use a {@link CsvExportRunner}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ClusteringViewController {
    //<editor-fold desc="Class DescriptorJob" defaultstate="collapsed">
    /**
     * Job of the descriptor calculation. Its cancellation neither cancels the JavaFX task nor interrupts its thread: an
     * interrupt can make the descriptor engine skip molecules, and a task cancelled at once would end the job while its
     * thread still calculates (until the end of the current chunk of molecules) and holds the descriptor cache. The
     * calculation stops at its next check of the cancellation instead and ends with a {@link CancellationException}, so
     * the job ends (fails with this exception) only when its thread has ended.
     */
    static class DescriptorJob extends Task<FeatureMatrix> {
        /**
         * Calculation of the job.
         */
        private final FeatureCalculationTask featureCalculationTask;
        /**
         * Receives the job when it is cancelled, e.g. to show that the calculation stops after its current chunk.
         */
        private final Consumer<DescriptorJob> cancellationListener;
        //
        /**
         * Constructor.
         *
         * @param aFeatureCalculationTask calculation of the job
         * @param aCancellationListener receives the job when it is cancelled, from the thread that cancels it
         * @throws NullPointerException if a parameter is null
         */
        DescriptorJob(FeatureCalculationTask aFeatureCalculationTask, Consumer<DescriptorJob> aCancellationListener)
                throws NullPointerException {
            this.featureCalculationTask = Objects.requireNonNull(aFeatureCalculationTask, "Given calculation is null.");
            this.cancellationListener = Objects.requireNonNull(aCancellationListener, "Given cancellation listener is null.");
        }
        //
        /**
         * Calculates the features and reports the progress.
         *
         * @return feature matrix
         * @throws CancellationException if the calculation was cancelled
         */
        @Override
        protected FeatureMatrix call() throws CancellationException {
            this.featureCalculationTask.setProgressListener(aProgress -> this.updateProgress(aProgress, 1.0));
            return this.featureCalculationTask.call();
        }
        //
        /**
         * Cancels the calculation, see the class description; the job itself is not cancelled.
         *
         * @param anInterruptThread ignored, the thread is never interrupted
         * @return true
         */
        @Override
        public boolean cancel(boolean anInterruptThread) {
            this.featureCalculationTask.cancel();
            this.cancellationListener.accept(this);
            return true;
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(ClusteringViewController.class.getName());
    /**
     * Proposed file name (without extension) of the CSV export of the descriptor table.
     */
    private static final String DESCRIPTORS_CSV_FILE_NAME = "Descriptors";
    /**
     * Key of the source "descriptors tab" of a clustering tab.
     */
    private static final String DESCRIPTORS_SOURCE_KEY = "DESCRIPTORS";
    /**
     * Prefix of the key of the source "fragmentation" of a clustering tab, followed by the fragmentation name.
     */
    private static final String FRAGMENTATION_SOURCE_KEY_PREFIX = "FRAGMENTATION:";
    /**
     * Maximum time in milliseconds that {@link #cancelExportsAndWait()} waits in total for the cancelled exports to
     * delete their temporary files and folders.
     */
    private static final long EXPORT_CLEAN_UP_TIMEOUT_MILLIS = 3000L;
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Main stage of the application.
     */
    private final Stage mainStage;
    /**
     * Tab pane of the main view.
     */
    private final TabPane mainTabPane;
    /**
     * Global settings.
     */
    private final SettingsContainer settingsContainer;
    /**
     * Clustering service with the settings of the features and the clustering.
     */
    private final ClusteringService clusteringService;
    /**
     * Configuration class to read resource file paths from.
     */
    private final IConfiguration configuration;
    /**
     * Updates the status bar of the main view when a thread starts and ends.
     */
    private final BiConsumer<Thread, String> statusBarUpdater;
    /**
     * Sets the text of the status bar of the main view, e.g. the phase of the running clustering.
     */
    private final Consumer<String> statusMessageSetter;
    /**
     * Manager of the view tools with the overview view controller whose settings are used.
     */
    private final ViewToolsManager viewToolsManager;
    /**
     * Controllers of the clustering tabs by the keys of their sources, in the order of creation.
     */
    private final Map<String, ClusteringTabController> clusteringTabControllerMap;
    /**
     * True while a job of this controller runs.
     */
    private final ReadOnlyBooleanWrapper isJobRunning;
    /**
     * CSV export of the descriptor table.
     */
    private final CsvExportRunner descriptorsCsvExportRunner;
    /**
     * Creates the combo boxes of the feature choice.
     */
    private final ClusteringFeatureControls featureControls;
    /**
     * True while the descriptors tab or a clustering tab is in the tab pane, i.e. while there is clustering data to
     * export.
     */
    private final ReadOnlyBooleanWrapper exportableDataFlag;
    /**
     * Export of the clustering data: its dialog and its background job.
     */
    private final ClusteringDataExportViewController clusteringDataExportViewController;
    /**
     * True while a clustering tab with a run is in the tab pane, i.e. while a diverse subset or a training/test split
     * can be exported.
     */
    private final ReadOnlyBooleanWrapper clusteringDataFlag;
    /**
     * Export of a diverse subset: its dialog and its background job.
     */
    private final DiverseSubsetExportViewController diverseSubsetExportViewController;
    /**
     * Export of a training/test split: its dialog and its background job.
     */
    private final TrainTestSplitExportViewController trainTestSplitExportViewController;
    //</editor-fold>
    //
    //<editor-fold desc="private variables" defaultstate="collapsed">
    /**
     * Running job, null if no job runs.
     */
    private Task<?> currentJob;
    /**
     * Thread of the running job, null if no job runs.
     */
    private Thread currentJobThread;
    /**
     * Button that starts the descriptor calculation, in the molecules tab.
     */
    private Button descriptorsButton;
    /**
     * Button that cancels the running job, in the molecules tab.
     */
    private Button cancelJobButton;
    /**
     * Button that starts the fragmentation, disabled while a job of this controller runs.
     */
    private Button fragmentationButton;
    /**
     * Button of the molecules tab that cancels the running fragmentation, null before the molecules tab was created.
     */
    private Button cancelFragmentationButton;
    /**
     * Starts the fragmentation of the selected molecules of a given list, as the fragmentation button of the molecules
     * tab does it for all molecules; null before the molecules tab was created.
     */
    private Consumer<List<MoleculeDataModel>> fragmentationStarter;
    /**
     * Tab "Descriptors", null if there is none.
     */
    private GridTabForTableView descriptorsTab;
    /**
     * Canonical order (import order) of the molecules of the molecules tab, recorded when the molecules tab is created;
     * null before.
     */
    private ClusteringMoleculeSelector moleculeSelector;
    /**
     * Histogram window of the tab "Descriptors", null if none was opened.
     */
    private DescriptorHistogramViewController descriptorsHistogramController;
    /**
     * Table of the tab "Descriptors", null if there is none.
     */
    private DescriptorsDataTableView descriptorsTableView;
    /**
     * Description of the features of the tab "Descriptors", null if there is none.
     */
    private FeatureSetup descriptorsFeatureSetup;
    /**
     * Controller of the clustering tab that was selected last, null if none was.
     */
    private ClusteringTabController lastShownClusteringTabController;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor.
     *
     * @param aMainStage main stage of the application
     * @param aMainTabPane tab pane of the main view
     * @param aSettingsContainer global settings
     * @param aClusteringService clustering service
     * @param aConfiguration configuration instance to read resource file paths from
     * @param aStatusBarUpdater updates the status bar of the main view with a thread that starts or ends and the message
     *                          to show
     * @param aStatusMessageSetter sets the text of the status bar of the main view
     * @param aViewToolsManager manager of the view tools with the overview view controller whose settings are used
     * @throws NullPointerException if a parameter is null
     */
    public ClusteringViewController(Stage aMainStage, TabPane aMainTabPane, SettingsContainer aSettingsContainer,
                                    ClusteringService aClusteringService, IConfiguration aConfiguration,
                                    BiConsumer<Thread, String> aStatusBarUpdater, Consumer<String> aStatusMessageSetter,
                                    ViewToolsManager aViewToolsManager) throws NullPointerException {
        this.mainStage = Objects.requireNonNull(aMainStage, "Given main stage is null.");
        this.mainTabPane = Objects.requireNonNull(aMainTabPane, "Given main tab pane is null.");
        this.settingsContainer = Objects.requireNonNull(aSettingsContainer, "Given settings container is null.");
        this.clusteringService = Objects.requireNonNull(aClusteringService, "Given clustering service is null.");
        this.configuration = Objects.requireNonNull(aConfiguration, "Given configuration is null.");
        this.statusBarUpdater = Objects.requireNonNull(aStatusBarUpdater, "Given status bar updater is null.");
        this.statusMessageSetter = Objects.requireNonNull(aStatusMessageSetter, "Given status message setter is null.");
        this.viewToolsManager = Objects.requireNonNull(aViewToolsManager, "Given view tools manager is null.");
        this.clusteringTabControllerMap = new LinkedHashMap<>();
        this.isJobRunning = new ReadOnlyBooleanWrapper(this, "isJobRunning", false);
        this.descriptorsCsvExportRunner = new CsvExportRunner(aMainStage, aSettingsContainer, aStatusBarUpdater);
        this.featureControls = new ClusteringFeatureControls(aClusteringService);
        this.exportableDataFlag = new ReadOnlyBooleanWrapper(this, "exportableDataFlag", false);
        this.clusteringDataExportViewController = new ClusteringDataExportViewController(this, aMainStage);
        this.clusteringDataFlag = new ReadOnlyBooleanWrapper(this, "clusteringDataFlag", false);
        this.diverseSubsetExportViewController = new DiverseSubsetExportViewController(this, aMainStage);
        this.trainTestSplitExportViewController = new TrainTestSplitExportViewController(this, aMainStage);
        //the export needs the descriptors tab or a clustering tab; tabs are removed by an import, "Clear" or closing them
        this.mainTabPane.getTabs().addListener((ListChangeListener<Tab>) aChange -> this.updateExportableData());
        this.mainTabPane.getSelectionModel().selectedItemProperty().addListener((anObservable, anOldTab, aNewTab) -> {
            ClusteringTabController tmpController = this.getClusteringTabController(aNewTab);
            if (tmpController != null) {
                this.lastShownClusteringTabController = tmpController;
            }
        });
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Adds the clustering controls to the second action row of the given molecules tab: the combo box of the feature
     * choice of the molecules tab, "Descriptors" (disabled while the choice gives no feature) and the "Cancel" button of
     * the running job (only visible while a job runs). The given fragmentation button is disabled while a job of this controller runs, and its disabled state
     * (the fragmentation runs) disables the controls of this controller. The current order of the given list is
     * recorded as canonical order of the jobs (see {@link ClusteringMoleculeSelector}); the molecules tab is created
     * directly after the import, so the list is in import order. The fragmentation buttons and the given starter of the
     * fragmentation are kept for the tabs with the molecules of selected clusters (see
     * {@link ClusterMoleculesTabController}), which start the fragmentation of their own molecules.
     *
     * @param aMoleculesTab molecules tab
     * @param aMoleculeList all molecules in import order; the selected ones are used, like for the fragmentation
     * @param aFragmentationButton button that starts the fragmentation
     * @param aCancelFragmentationButton button that cancels the running fragmentation
     * @param aFragmentationStarter starts the fragmentation of the selected molecules of a given list, as the
     *                              fragmentation button does it for all molecules
     * @throws NullPointerException if a parameter is null
     */
    public void addMoleculesTabButtons(GridTabForTableView aMoleculesTab, List<MoleculeDataModel> aMoleculeList, Button aFragmentationButton,
                                       Button aCancelFragmentationButton, Consumer<List<MoleculeDataModel>> aFragmentationStarter)
            throws NullPointerException {
        Objects.requireNonNull(aMoleculesTab, "Given molecules tab is null.");
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        this.fragmentationButton = Objects.requireNonNull(aFragmentationButton, "Given fragmentation button is null.");
        this.cancelFragmentationButton = Objects.requireNonNull(aCancelFragmentationButton, "Given cancel button is null.");
        this.fragmentationStarter = Objects.requireNonNull(aFragmentationStarter, "Given fragmentation starter is null.");
        this.moleculeSelector = new ClusteringMoleculeSelector(aMoleculeList);
        this.descriptorsButton = this.addDescriptorControls(aMoleculesTab, aMoleculeList);
        this.cancelJobButton = this.createCancelJobButton();
        aMoleculesTab.addNodeToSecondActionRow(this.cancelJobButton);
    }
    //
    /**
     * Adds the combo box of the feature choice of the fragments and items tabs, "Cluster" (disabled while the choice
     * gives no feature) and the "Cancel" button of the running job to the second action row of the given fragments or
     * items tab. "Cluster" clusters the selected molecules of the given list (selection check box of the molecules tab)
     * that underwent the given fragmentation, in canonical order, with the features of the feature choice (a fragment
     * fingerprint of the fragmentation is built from these molecules), see
     * {@link #selectMolecules(List, String)} and {@link #startClustering(List, String, FeatureMatrix, String, String)};
     * if no such molecule exists, a message is shown. The fragments and the items tab of a fragmentation share one
     * clustering tab.
     *
     * @param aFragmentationTab fragments or items tab of the fragmentation
     * @param aFragmentationName name of the fragmentation
     * @param aMoleculeList all molecules, e.g. the list of the molecules tab; the selection is read when "Cluster" is
     *                      clicked
     * @throws NullPointerException if a parameter is null
     */
    public void addFragmentationTabButtons(GridTabForTableView aFragmentationTab, String aFragmentationName,
                                           List<MoleculeDataModel> aMoleculeList) throws NullPointerException {
        Objects.requireNonNull(aFragmentationTab, "Given tab is null.");
        Objects.requireNonNull(aFragmentationName, "Given fragmentation name is null.");
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        aFragmentationTab.addNodeToSecondActionRow(this.featureControls.createFeatureChoiceComboBox(true, this.createActionsBlockedBinding()));
        BooleanBinding tmpNoFeatureBinding = this.featureControls.createNoFeatureBinding(true);
        Button tmpClusterButton = this.createClusterButton(null, tmpNoFeatureBinding,
                () -> this.startClustering(this.selectMolecules(aMoleculeList, aFragmentationName), aFragmentationName, null,
                        ClusteringViewController.FRAGMENTATION_SOURCE_KEY_PREFIX + aFragmentationName, aFragmentationName));
        aFragmentationTab.addNodeToSecondActionRow(ClusteringFeatureControls.wrapActionButton(tmpClusterButton,
                Message.get("ClusteringViewController.fragmentationClusterButton.tooltip"), tmpNoFeatureBinding));
        aFragmentationTab.addNodeToSecondActionRow(this.createCancelJobButton());
    }
    //
    /**
     * Clusters the given molecules in the background with the features of the feature choice of the source (of the
     * fragments and items tabs if a fragmentation is given, otherwise of the molecules tab) or the given matrix, the
     * current preprocessing settings and the base value of the resolution scale of the selected algorithm and shows the result in the clustering tab of the given source, which is created
     * or updated in place and selected. The molecules are clustered in canonical order (see
     * {@link ClusteringMoleculeSelector}), whatever the order of the given list. The status bar shows the phases of the
     * clustering; a cancelled clustering shows the result of the completed epochs, or leaves the tabs unchanged if there
     * is none. Nothing is started if a job is running; a message is shown if no molecule is given or no feature is
     * selected.
     *
     * @param aMoleculeList molecules to cluster, e.g. from {@link #selectMolecules(List, String)}
     * @param aFragmentationName name of the fragmentation of the molecules (fragments or items tab), whose fragment
     *                           fingerprint is used if the feature choice uses it; null for none
     * @param aFeatureMatrix calculated features to cluster instead of the features of the feature choice,
     *                       e.g. the matrix of the descriptors tab, whose rows must include the given molecules; it is
     *                       used as raw matrix of the clustering (see {@link MatrixFeatureSource}), so neither the
     *                       aromaticity model nor the fingerprint size nor the descriptor selection of the settings can
     *                       change the values; null for the features of the feature choice
     * @param aSourceKey key of the source, one clustering tab per key
     * @param aSourceDisplayName name of the source shown in the title of the clustering tab
     * @return true if the clustering was started
     * @throws NullPointerException if the list, a molecule, the key or the display name is null
     */
    public boolean startClustering(List<MoleculeDataModel> aMoleculeList, String aFragmentationName, FeatureMatrix aFeatureMatrix,
                                   String aSourceKey, String aSourceDisplayName) throws NullPointerException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        Objects.requireNonNull(aSourceKey, "Given source key is null.");
        Objects.requireNonNull(aSourceDisplayName, "Given source display name is null.");
        if (this.isJobRunning.get()) {
            return false;
        }
        if (aMoleculeList.isEmpty()) {
            GuiUtil.guiMessageAlert(Alert.AlertType.INFORMATION, Message.get("ClusteringViewController.NoMoleculeSelected.title"),
                    Message.get(aFragmentationName == null ? "ClusteringViewController.NoMoleculeSelected.header"
                            : "ClusteringViewController.NoFragmentedMolecule.header"),
                    Message.get(aFragmentationName == null ? "ClusteringViewController.NoMoleculeToCluster.content"
                            : "ClusteringViewController.NoFragmentedMolecule.content"));
            return false;
        }
        //the features of a molecules, fragments or items tab come from the feature choice of its kind of tab
        boolean tmpIsFragmentation = aFragmentationName != null;
        FeatureChoice tmpChoice = aFeatureMatrix == null ? this.clusteringService.getFeatureChoice(tmpIsFragmentation) : null;
        boolean tmpHasFeatures = aFeatureMatrix != null ? aFeatureMatrix.getColumnCount() > 0
                : this.clusteringService.hasFeatures(tmpChoice, tmpIsFragmentation);
        if (!tmpHasFeatures) {
            GuiUtil.guiMessageAlert(Alert.AlertType.INFORMATION, Message.get("ClusteringViewController.NoDescriptorSelected.title"),
                    Message.get("ClusteringViewController.NoDescriptorSelected.header"),
                    Message.get("ClusteringViewController.NoFeatureSelected.content"));
            return false;
        }
        //the task is a snapshot of the current settings and the selected algorithm, on the canonical order of the molecules
        List<MoleculeDataModel> tmpMolecules = this.getMoleculeSelector().sort(aMoleculeList);
        ClusteringTask tmpClusteringTask = aFeatureMatrix == null
                ? this.clusteringService.createClusteringTask(tmpMolecules, tmpChoice, aFragmentationName, true)
                : this.clusteringService.createClusteringTask(tmpMolecules, List.of(new MatrixFeatureSource(aFeatureMatrix)), null);
        //description of the features for the export: of the choice, or of the descriptors tab whose matrix is clustered
        FeatureSetup tmpFeatureSetup = aFeatureMatrix == null
                ? new FeatureSetup(this.featureControls.getDisplayName(tmpChoice), tmpClusteringTask.getFeatureSources())
                : this.getDescriptorsFeatureSetup(aFeatureMatrix);
        Task<ClusteringRun> tmpJob = new Task<>() {
            @Override
            protected ClusteringRun call() throws Exception {
                tmpClusteringTask.setProgressListener(aProgress -> this.updateProgress(aProgress, 1.0));
                tmpClusteringTask.setPhaseListener(aPhase -> Platform.runLater(() -> {
                    if (ClusteringViewController.this.isCurrentJob(this)) {
                        ClusteringViewController.this.statusMessageSetter.accept(aPhase.getMessage());
                    }
                }));
                return tmpClusteringTask.call();
            }
            //
            @Override
            public boolean cancel(boolean anInterruptThread) {
                //a clustering cancelled during the kernel returns the result of the completed epochs, so the job itself
                // is not cancelled; before the kernel, the task ends with a CancellationException
                tmpClusteringTask.cancel();
                if (tmpClusteringTask.getPhase() == ClusteringTask.Phase.CLUSTERING) {
                    //the kernel stops only after its current epoch, which can take seconds
                    Platform.runLater(() -> {
                        if (ClusteringViewController.this.isCurrentJob(this)) {
                            ClusteringViewController.this.statusMessageSetter.accept(Message.get("Status.cancellingAfterEpoch"));
                        }
                    });
                }
                return true;
            }
        };
        tmpJob.setOnSucceeded(anEvent -> {
            if (!this.isCurrentJob(tmpJob)) {
                //outdated, e.g. new molecules were imported in the meantime
                return;
            }
            ClusteringRun tmpRun = tmpJob.getValue();
            try {
                this.showClusteringRun(aSourceKey, aSourceDisplayName, aFragmentationName, tmpRun, tmpFeatureSetup);
                this.finishJob(ClusteringViewController.createResultStatusText(tmpRun));
            } catch (RuntimeException anException) {
                this.finishJob(Message.get("Status.failed"));
                ClusteringViewController.LOGGER.log(Level.SEVERE, anException.toString(), anException);
                GuiUtil.guiExceptionAlert(Message.get("Error.ExceptionAlert.Title"),
                        Message.get("ClusteringViewController.ClusteringError.header"),
                        Message.get("ClusteringViewController.ClusteringError.content"), anException);
            }
        });
        tmpJob.setOnCancelled(anEvent -> {
            if (this.isCurrentJob(tmpJob)) {
                this.finishJob(Message.get("ClusteringViewController.clusteringCancelled.status"));
            }
        });
        tmpJob.setOnFailed(anEvent -> {
            if (!this.isCurrentJob(tmpJob)) {
                return;
            }
            Throwable tmpCause = tmpJob.getException();
            if (tmpCause instanceof CancellationException) {
                //cancelled before the clustering algorithm started, there is no result
                this.finishJob(Message.get("ClusteringViewController.clusteringCancelled.status"));
                ClusteringViewController.LOGGER.info("Clustering cancelled by user before a result was available.");
                return;
            }
            this.finishJob(Message.get("Status.failed"));
            if (tmpCause instanceof ClusteringInputException) {
                //e.g. fewer than two usable feature columns, a message for the user
                ClusteringViewController.LOGGER.log(Level.INFO, tmpCause.getMessage());
                GuiUtil.guiMessageAlert(Alert.AlertType.INFORMATION, Message.get("ClusteringViewController.ClusteringInput.title"),
                        Message.get("ClusteringViewController.ClusteringInput.header"), tmpCause.getMessage());
                return;
            }
            ClusteringViewController.LOGGER.log(Level.SEVERE, String.valueOf(tmpCause), tmpCause);
            GuiUtil.guiExceptionAlert(Message.get("Error.ExceptionAlert.Title"),
                    Message.get("ClusteringViewController.ClusteringError.header"),
                    Message.get("ClusteringViewController.ClusteringError.content"),
                    tmpCause instanceof Exception tmpException ? tmpException : new Exception(tmpCause));
        });
        this.startJob(tmpJob, MainViewController.ThreadType.CLUSTERING_THREAD, Message.get("Status.clustering"));
        return true;
    }
    //
    /**
     * Opens the overview of the selected tab (Views &gt; Overview): of the cluster representatives if it is a clustering
     * tab (see {@link ClusteringTabController#openRepresentativesOverview()}), of its molecules if it is a tab with the
     * molecules of selected clusters (see {@link ClusterMoleculesTabController#openOverview()}).
     *
     * @return true if the selected tab is one of these tabs
     */
    public boolean openRepresentativesOverviewOfSelectedTab() {
        Tab tmpSelectedTab = this.mainTabPane.getSelectionModel().getSelectedItem();
        ClusteringTabController tmpController = this.getClusteringTabController(tmpSelectedTab);
        if (tmpController != null) {
            tmpController.openRepresentativesOverview();
            return true;
        }
        for (ClusteringTabController tmpTabController : this.clusteringTabControllerMap.values()) {
            ClusterMoleculesTabController tmpMoleculesTabController = tmpTabController.getClusterMoleculesTabController();
            if (tmpMoleculesTabController != null && tmpMoleculesTabController.getTab() == tmpSelectedTab) {
                tmpMoleculesTabController.openOverview();
                return true;
            }
        }
        return false;
    }
    //
    /**
     * Returns the controller of the given clustering tab.
     *
     * @param aTab tab
     * @return controller or null if the tab is no clustering tab of this controller
     */
    public ClusteringTabController getClusteringTabController(Tab aTab) {
        for (ClusteringTabController tmpController : this.clusteringTabControllerMap.values()) {
            if (tmpController.getTab() == aTab) {
                return tmpController;
            }
        }
        return null;
    }
    //
    /**
     * Returns the controllers of the clustering tabs in the order of their creation.
     *
     * @return unmodifiable list of controllers
     */
    public List<ClusteringTabController> getClusteringTabControllers() {
        return List.copyOf(this.clusteringTabControllerMap.values());
    }
    //
    /**
     * Calculates the descriptors and fingerprints of the feature choice of the molecules tab (see
     * {@link ClusteringService#getFeatureChoice(boolean)}) for the selected molecules of the given list in the background and shows them in the tab "Descriptors", which replaces an
     * existing one. The calculation runs on the canonical order of the molecules (see {@link #selectMolecules(List, String)}),
     * the tab shows them in the order of the given list. Nothing is started if a job is running; a message is shown if
     * no molecule is selected or the choice gives no feature.
     *
     * @param aMoleculeList all molecules; the selected ones are used
     * @return true if the calculation was started
     * @throws NullPointerException if the list is null
     */
    public boolean startDescriptorCalculation(List<MoleculeDataModel> aMoleculeList) throws NullPointerException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        if (this.isJobRunning.get()) {
            return false;
        }
        //the table shows the molecules in the order of the given list, the calculation uses the canonical order
        List<MoleculeDataModel> tmpSelectedMolecules = ClusteringMoleculeSelector.filter(aMoleculeList, null);
        if (tmpSelectedMolecules.isEmpty()) {
            GuiUtil.guiMessageAlert(Alert.AlertType.INFORMATION, Message.get("ClusteringViewController.NoMoleculeSelected.title"),
                    Message.get("ClusteringViewController.NoMoleculeSelected.header"),
                    Message.get("ClusteringViewController.NoMoleculeSelected.content"));
            return false;
        }
        FeatureChoice tmpChoice = this.clusteringService.getFeatureChoice(false);
        if (!this.clusteringService.hasFeatures(tmpChoice, false)) {
            GuiUtil.guiMessageAlert(Alert.AlertType.INFORMATION, Message.get("ClusteringViewController.NoDescriptorSelected.title"),
                    Message.get("ClusteringViewController.NoDescriptorSelected.header"),
                    Message.get("ClusteringViewController.NoDescriptorSelected.content"));
            return false;
        }
        //the task is a snapshot of the current settings
        FeatureCalculationTask tmpFeatureCalculationTask = this.clusteringService.createFeatureCalculationTask(
                this.selectMolecules(aMoleculeList, null), tmpChoice, true);
        FeatureSetup tmpFeatureSetup = new FeatureSetup(this.featureControls.getDisplayName(tmpChoice),
                tmpFeatureCalculationTask.getFeatureSources());
        //the job stays running until its thread has ended, see DescriptorJob
        DescriptorJob tmpJob = new DescriptorJob(tmpFeatureCalculationTask, aJob -> Platform.runLater(() -> {
            if (this.isCurrentJob(aJob)) {
                this.statusMessageSetter.accept(Message.get("Status.cancellingDescriptors"));
            }
        }));
        tmpJob.setOnSucceeded(anEvent -> {
            if (this.currentJob != tmpJob) {
                //outdated, e.g. new molecules were imported in the meantime
                return;
            }
            if (tmpFeatureCalculationTask.isCancelled()) {
                //cancelled after the last check of the calculation, the result is not shown
                this.finishJob(Message.get("Status.canceled"));
                return;
            }
            this.finishJob(Message.get("Status.finished"));
            try {
                this.showDescriptorsTab(tmpJob.getValue(), tmpSelectedMolecules, tmpFeatureSetup);
            } catch (RuntimeException anException) {
                ClusteringViewController.LOGGER.log(Level.SEVERE, anException.toString(), anException);
                GuiUtil.guiExceptionAlert(Message.get("Error.ExceptionAlert.Title"),
                        Message.get("ClusteringViewController.DescriptorCalculationError.header"),
                        Message.get("ClusteringViewController.DescriptorCalculationError.content"), anException);
            }
        });
        tmpJob.setOnFailed(anEvent -> {
            if (this.currentJob != tmpJob) {
                return;
            }
            Throwable tmpCause = tmpJob.getException();
            if (tmpCause instanceof CancellationException) {
                //cancelled by the user (the thread has ended, see DescriptorJob) or by an interrupt
                this.finishJob(Message.get("Status.canceled"));
                ClusteringViewController.LOGGER.info("Descriptor calculation cancelled by user.");
                return;
            }
            this.finishJob(Message.get("Status.failed"));
            ClusteringViewController.LOGGER.log(Level.SEVERE, String.valueOf(tmpCause), tmpCause);
            GuiUtil.guiExceptionAlert(Message.get("Error.ExceptionAlert.Title"),
                    Message.get("ClusteringViewController.DescriptorCalculationError.header"),
                    Message.get("ClusteringViewController.DescriptorCalculationError.content"),
                    tmpCause instanceof Exception tmpException ? tmpException : new Exception(tmpCause));
        });
        this.startJob(tmpJob, MainViewController.ThreadType.FEATURE_CALCULATION_THREAD,
                Message.get("Status.calculatingDescriptors"));
        return true;
    }
    //
    /**
     * Cancels the running job of this controller, if any.
     */
    public void cancelJob() {
        if (this.currentJob != null && this.isJobRunning.get()) {
            this.currentJob.cancel(true);
        }
    }
    //
    /**
     * Cancels the running job and the CSV exports and removes the result tabs (descriptors and clustering tabs) and the
     * cached features, e.g. when new molecules are imported.
     */
    public void reset() {
        Task<?> tmpJob = this.currentJob;
        this.cancelJob();
        if (tmpJob != null && this.isJobRunning.get()) {
            //the handlers of the cancelled job ignore it from now on
            this.finishJob(Message.get("Status.canceled"));
        }
        this.descriptorsCsvExportRunner.cancel();
        this.clusteringDataExportViewController.cancelExport();
        this.diverseSubsetExportViewController.cancelExport();
        this.trainTestSplitExportViewController.cancelExport();
        this.mainTabPane.getTabs().remove(this.descriptorsTab);
        this.descriptorsTab = null;
        this.descriptorsTableView = null;
        this.descriptorsFeatureSetup = null;
        this.lastShownClusteringTabController = null;
        if (this.descriptorsHistogramController != null) {
            this.descriptorsHistogramController.close();
            this.descriptorsHistogramController = null;
        }
        for (ClusteringTabController tmpController : this.clusteringTabControllerMap.values()) {
            tmpController.cancelExport();
            tmpController.removeClusterMoleculesTab();
            //removing the tab closes its windows (scan and histogram)
            this.mainTabPane.getTabs().remove(tmpController.getTab());
        }
        this.clusteringTabControllerMap.clear();
        this.updateExportableData();
        this.moleculeSelector = null;
        this.descriptorsButton = null;
        this.cancelJobButton = null;
        this.fragmentationButton = null;
        this.cancelFragmentationButton = null;
        this.fragmentationStarter = null;
        //the cache is locked while a cancelled calculation finishes, so it is cleared in the background
        Thread tmpClearCacheThread = new Thread(this.clusteringService::clearFeatureCache, "Clear_Feature_Cache_Thread");
        tmpClearCacheThread.setDaemon(true);
        tmpClearCacheThread.setUncaughtExceptionHandler(LogUtil.getUncaughtExceptionHandler());
        tmpClearCacheThread.start();
    }
    //
    /**
     * Cancels all running exports of the clustering (the CSV exports of the descriptors tab, of the clustering tabs and
     * of their parameter scan and histogram windows, and the exports of File &gt; Export) and waits at most
     * {@link #EXPORT_CLEAN_UP_TIMEOUT_MILLIS} in total until their threads have ended, so that they can delete their
     * hidden temporary files and folders, e.g. before the application exits. Returns at once if no export runs. Only the
     * export threads are waited for, which do not need the application thread to end; the handlers of the cancelled
     * exports run later on the application thread.
     *
     * @return true if no export thread is alive any more
     */
    public boolean cancelExportsAndWait() {
        List<Thread> tmpThreads = new ArrayList<>();
        tmpThreads.add(ClusteringViewController.cancelAndGetThread(this.descriptorsCsvExportRunner));
        tmpThreads.add(this.clusteringDataExportViewController.cancelExportAndGetThread());
        tmpThreads.add(this.diverseSubsetExportViewController.cancelExportAndGetThread());
        tmpThreads.add(this.trainTestSplitExportViewController.cancelExportAndGetThread());
        if (this.descriptorsHistogramController != null) {
            tmpThreads.add(ClusteringViewController.cancelAndGetThread(this.descriptorsHistogramController.getCsvExportRunner()));
        }
        for (ClusteringTabController tmpController : this.clusteringTabControllerMap.values()) {
            tmpThreads.add(ClusteringViewController.cancelAndGetThread(tmpController.getCsvExportRunner()));
            if (tmpController.getParameterScanViewController() != null) {
                tmpThreads.add(ClusteringViewController.cancelAndGetThread(tmpController.getParameterScanViewController().getCsvExportRunner()));
            }
            if (tmpController.getHistogramViewController() != null) {
                tmpThreads.add(ClusteringViewController.cancelAndGetThread(tmpController.getHistogramViewController().getCsvExportRunner()));
            }
        }
        return ClusteringViewController.joinThreads(tmpThreads, ClusteringViewController.EXPORT_CLEAN_UP_TIMEOUT_MILLIS);
    }
    //
    /**
     * Opens the clustering settings window.
     */
    public void openClusteringSettingsView() {
        new ClusteringSettingsViewController(this.mainStage, this.clusteringService, this.configuration);
    }
    //
    /**
     * Returns whether a job of this controller runs.
     *
     * @return true while a job runs
     */
    public boolean isJobRunning() {
        return this.isJobRunning.get();
    }
    //
    /**
     * Returns the property that is true while a job of this controller runs.
     *
     * @return read-only property
     */
    public ReadOnlyBooleanProperty isJobRunningProperty() {
        return this.isJobRunning.getReadOnlyProperty();
    }
    //
    /**
     * Returns the tab "Descriptors".
     *
     * @return descriptors tab or null if there is none
     */
    public GridTabForTableView getDescriptorsTab() {
        return this.descriptorsTab;
    }
    //
    /**
     * Opens the dialog of the export of the clustering data (File &gt; Export), see
     * {@link ClusteringDataExportViewController}; nothing happens if there is no data to export.
     *
     * @return true if the dialog was opened
     */
    public boolean openClusteringDataExportView() {
        if (!this.exportableDataFlag.get()) {
            return false;
        }
        return this.clusteringDataExportViewController.show();
    }
    //
    /**
     * Returns the property that is true while the descriptors tab or a clustering tab exists, i.e. while there is
     * clustering data to export.
     *
     * @return read-only property
     */
    public ReadOnlyBooleanProperty hasExportableDataProperty() {
        return this.exportableDataFlag.getReadOnlyProperty();
    }
    //
    /**
     * Returns the controller of the export of the clustering data.
     *
     * @return export controller
     */
    public ClusteringDataExportViewController getClusteringDataExportViewController() {
        return this.clusteringDataExportViewController;
    }
    //
    /**
     * Opens the dialog of the export of a diverse subset (File &gt; Export), see
     * {@link DiverseSubsetExportViewController}; nothing happens if there is no clustering tab.
     *
     * @return true if the dialog was opened
     */
    public boolean openDiverseSubsetExportView() {
        if (!this.clusteringDataFlag.get()) {
            return false;
        }
        return this.diverseSubsetExportViewController.show();
    }
    //
    /**
     * Opens the dialog of the export of a training/test split (File &gt; Export), see
     * {@link TrainTestSplitExportViewController}; nothing happens if there is no clustering tab.
     *
     * @return true if the dialog was opened
     */
    public boolean openTrainTestSplitExportView() {
        if (!this.clusteringDataFlag.get()) {
            return false;
        }
        return this.trainTestSplitExportViewController.show();
    }
    //
    /**
     * Returns the property that is true while a clustering tab with a result exists, i.e. while a diverse subset or a
     * training/test split can be exported; the descriptors tab alone is not enough.
     *
     * @return read-only property
     */
    public ReadOnlyBooleanProperty hasClusteringDataProperty() {
        return this.clusteringDataFlag.getReadOnlyProperty();
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private methods" defaultstate="collapsed">
    /**
     * Starts the given job in a thread of its own, shows it in the status bar, shows the cancel button and disables the
     * fragmentation button. The handlers of the job have to call {@link #finishJob(String)} when it ends, if it is still
     * the current job (see {@link #isCurrentJob(Task)}).
     *
     * @param aJob job
     * @param aThreadType type of the thread, also used for the status bar
     * @param aStatusMessage message shown in the status bar while the job runs
     */
    void startJob(Task<?> aJob, MainViewController.ThreadType aThreadType, String aStatusMessage) {
        this.currentJob = aJob;
        this.currentJobThread = new Thread(aJob);
        this.currentJobThread.setName(aThreadType.getThreadName());
        this.currentJobThread.setUncaughtExceptionHandler(LogUtil.getUncaughtExceptionHandler());
        this.currentJobThread.setPriority(Thread.currentThread().getPriority() - 2); //magic number, as for the fragmentation
        this.isJobRunning.set(true);
        if (this.fragmentationButton != null) {
            this.fragmentationButton.setDisable(true);
        }
        this.statusBarUpdater.accept(this.currentJobThread, aStatusMessage);
        this.currentJobThread.start();
    }
    //
    /**
     * Ends the running job: updates the status bar, hides the cancel button and enables the fragmentation button again.
     *
     * @param aStatusMessage message shown in the status bar
     */
    void finishJob(String aStatusMessage) {
        this.statusBarUpdater.accept(this.currentJobThread, aStatusMessage);
        this.currentJob = null;
        this.currentJobThread = null;
        this.isJobRunning.set(false);
        if (this.fragmentationButton != null) {
            this.fragmentationButton.setDisable(false);
        }
    }
    //
    /**
     * Returns whether the given job is the running job; the handlers of a job ignore it otherwise (e.g. after new
     * molecules were imported).
     *
     * @param aJob job
     * @return true if the given job is the current one
     */
    boolean isCurrentJob(Task<?> aJob) {
        return aJob != null && this.currentJob == aJob;
    }
    //
    /**
     * Assembles the molecules of a job, the single place where this is done: the selected molecules of the given list
     * (selection check box of the molecules tab) and, if a fragmentation is given, only those that underwent it, in the
     * canonical order of {@link ClusteringMoleculeSelector} (the import order), so that the order of the molecules table
     * does not matter.
     *
     * @param aMoleculeList molecules, e.g. the molecules list in its current order
     * @param aFragmentationName name of the fragmentation the molecules must have undergone; null for none
     * @return new list in canonical order, possibly empty
     */
    List<MoleculeDataModel> selectMolecules(List<MoleculeDataModel> aMoleculeList, String aFragmentationName) {
        return this.getMoleculeSelector().select(aMoleculeList, aFragmentationName);
    }
    //
    /**
     * Returns the canonical order of the molecules; before the molecules tab was created (not expected for a job), an
     * order without recorded molecules, i.e. by unique SMILES and name.
     *
     * @return molecule selector
     */
    ClusteringMoleculeSelector getMoleculeSelector() {
        return this.moleculeSelector != null ? this.moleculeSelector : new ClusteringMoleculeSelector(List.of());
    }
    //
    /**
     * Returns the global settings.
     *
     * @return settings container
     */
    SettingsContainer getSettingsContainer() {
        return this.settingsContainer;
    }
    //
    /**
     * Returns the configuration to read resource file paths from.
     *
     * @return configuration
     */
    IConfiguration getConfiguration() {
        return this.configuration;
    }
    //
    /**
     * Returns the updater of the status bar of the main view, e.g. for a CSV export.
     *
     * @return status bar updater
     */
    BiConsumer<Thread, String> getStatusBarUpdater() {
        return this.statusBarUpdater;
    }
    //
    /**
     * Returns the clustering service.
     *
     * @return clustering service
     */
    ClusteringService getClusteringService() {
        return this.clusteringService;
    }
    //
    /**
     * Returns the main tab pane.
     *
     * @return tab pane
     */
    TabPane getMainTabPane() {
        return this.mainTabPane;
    }
    //
    /**
     * Returns the controllers of the clustering tabs that are in the tab pane and show a run, in the order of the tabs.
     *
     * @return new list of controllers
     */
    List<ClusteringTabController> getShownClusteringTabControllers() {
        List<ClusteringTabController> tmpControllers = new ArrayList<>();
        for (Tab tmpTab : this.mainTabPane.getTabs()) {
            ClusteringTabController tmpController = this.getClusteringTabController(tmpTab);
            if (tmpController != null && tmpController.getRun() != null) {
                tmpControllers.add(tmpController);
            }
        }
        return tmpControllers;
    }
    //
    /**
     * Returns the controller of the clustering tab that was selected last, if it is still in the tab pane.
     *
     * @return controller, null if there is none
     */
    ClusteringTabController getLastShownClusteringTabController() {
        ClusteringTabController tmpController = this.lastShownClusteringTabController;
        return tmpController != null && this.mainTabPane.getTabs().contains(tmpController.getTab()) ? tmpController : null;
    }
    //
    /**
     * Returns the table of the tab "Descriptors", if the tab is in the tab pane.
     *
     * @return table view, null if there is none
     */
    DescriptorsDataTableView getDescriptorsTableView() {
        return this.descriptorsTab != null && this.mainTabPane.getTabs().contains(this.descriptorsTab) ? this.descriptorsTableView : null;
    }
    //
    /**
     * Returns the description of the features of the tab "Descriptors".
     *
     * @return feature setup, null if there is no descriptors tab or it is unknown
     */
    FeatureSetup getDescriptorsFeatureSetup() {
        return this.descriptorsFeatureSetup;
    }
    //
    /**
     * Creates a binding that is true while a job of this controller or the fragmentation runs, to disable the buttons of
     * the clustering actions.
     *
     * @return binding
     */
    ObservableBooleanValue createActionsBlockedBinding() {
        return this.fragmentationButton == null ? this.isJobRunning
                : Bindings.or(this.isJobRunning, this.fragmentationButton.disableProperty());
    }
    //
    /**
     * Adds the combo box of the feature choice of the molecules tab and "Descriptors" (disabled while a job or the
     * fragmentation runs and while the choice gives no feature) to the second action row of the given tab;
     * "Descriptors" calculates the features for the selected molecules of the given list, see
     * {@link #startDescriptorCalculation(List)}.
     *
     * @param aTab molecules tab or tab with the molecules of selected clusters
     * @param aMoleculeList molecules of the tab; the selected ones are used
     * @return the "Descriptors" button
     */
    Button addDescriptorControls(GridTabForTableView aTab, List<MoleculeDataModel> aMoleculeList) {
        aTab.addNodeToSecondActionRow(this.featureControls.createFeatureChoiceComboBox(false, this.createActionsBlockedBinding()));
        BooleanBinding tmpNoFeatureBinding = this.featureControls.createNoFeatureBinding(false);
        Button tmpDescriptorsButton = GuiUtil.getButtonOfStandardSize(Message.get("MainTabPane.moleculesTab.descriptorsButton.text"));
        tmpDescriptorsButton.disableProperty().bind(Bindings.or(this.createActionsBlockedBinding(), tmpNoFeatureBinding));
        tmpDescriptorsButton.setOnAction(anEvent -> this.startDescriptorCalculation(aMoleculeList));
        aTab.addNodeToSecondActionRow(ClusteringFeatureControls.wrapActionButton(tmpDescriptorsButton,
                Message.get("MainTabPane.moleculesTab.descriptorsButton.tooltip"), tmpNoFeatureBinding));
        return tmpDescriptorsButton;
    }
    //
    /**
     * Returns the button of the molecules tab that starts the fragmentation.
     *
     * @return button, null before the molecules tab was created
     */
    Button getFragmentationButton() {
        return this.fragmentationButton;
    }
    //
    /**
     * Returns the button of the molecules tab that cancels the running fragmentation.
     *
     * @return button, null before the molecules tab was created
     */
    Button getCancelFragmentationButton() {
        return this.cancelFragmentationButton;
    }
    //
    /**
     * Returns the starter of the fragmentation of the selected molecules of a given list.
     *
     * @return starter, null before the molecules tab was created
     */
    Consumer<List<MoleculeDataModel>> getFragmentationStarter() {
        return this.fragmentationStarter;
    }
    //
    /**
     * Returns the manager of the view tools.
     *
     * @return view tools manager
     */
    ViewToolsManager getViewToolsManager() {
        return this.viewToolsManager;
    }
    //
    /**
     * Creates a "Cancel" button of standard size that cancels the running job and is only visible while a job runs.
     *
     * @return new button
     */
    Button createCancelJobButton() {
        Button tmpButton = GuiUtil.getButtonOfStandardSize(Message.get("MainTabPane.moleculesTab.cancelClusteringJobButton.text"));
        tmpButton.setTooltip(GuiUtil.createTooltip(Message.get("ClusteringViewController.cancelJobButton.tooltip")));
        tmpButton.visibleProperty().bind(this.isJobRunning);
        tmpButton.setOnAction(anEvent -> this.cancelJob());
        return tmpButton;
    }
    //
    /**
     * Returns the overview view controller of the view tools manager, whose settings (rows and columns per page) are
     * persisted; if its view is open, a new controller with its settings is returned, see
     * {@link #createOverviewViewController()}.
     *
     * @return overview view controller whose view is not open
     */
    OverviewViewController getOverviewViewController() {
        OverviewViewController tmpSharedController = this.getSharedOverviewViewController();
        if (tmpSharedController == null || tmpSharedController.getOverviewViewStage() != null) {
            return this.createOverviewViewController();
        }
        return tmpSharedController;
    }
    //
    /**
     * Creates a new overview view controller with the settings of the one of the view tools manager, e.g. to open the
     * molecules of a cluster from the overview of the cluster representatives.
     *
     * @return new overview view controller
     */
    @SuppressWarnings({"unchecked", "rawtypes"})
    OverviewViewController createOverviewViewController() {
        OverviewViewController tmpController = new OverviewViewController(this.configuration, this.settingsContainer);
        OverviewViewController tmpSharedController = this.getSharedOverviewViewController();
        if (tmpSharedController != null) {
            List<Property<?>> tmpSharedSettings = tmpSharedController.settingsProperties();
            List<Property<?>> tmpSettings = tmpController.settingsProperties();
            for (int i = 0; i < Math.min(tmpSharedSettings.size(), tmpSettings.size()); i++) {
                ((Property) tmpSettings.get(i)).setValue(tmpSharedSettings.get(i).getValue());
            }
        }
        return tmpController;
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private static methods" defaultstate="collapsed">
    /**
     * Creates a pagination with the MORTAR pagination skin and the page count for the given number of rows and the
     * rows per page setting, like the pagination of the other table tabs; the page factory is not set.
     *
     * @param aListSize number of rows
     * @param aSettingsContainer settings with the rows per page setting
     * @return new pagination
     */
    static Pagination createPagination(int aListSize, SettingsContainer aSettingsContainer) {
        int tmpRowsPerPage = aSettingsContainer.getRowsPerPageSetting();
        int tmpPageCount = Math.max(1, (aListSize + tmpRowsPerPage - 1) / tmpRowsPerPage);
        Pagination tmpPagination = new Pagination(tmpPageCount, 0);
        tmpPagination.setSkin(new CustomPaginationSkin(tmpPagination));
        VBox.setVgrow(tmpPagination, Priority.ALWAYS);
        HBox.setHgrow(tmpPagination, Priority.ALWAYS);
        return tmpPagination;
    }
    //
    /**
     * Returns the hints of the given result for the user: cancelled after n epochs (then the result of the completed
     * epochs is shown), not converged, maximum number of clusters reached.
     *
     * @param aResult clustering result
     * @return hints, empty if there is none
     */
    static List<String> createResultHints(ClusteringResult aResult) {
        List<String> tmpHints = new ArrayList<>(3);
        if (aResult.isCancelled()) {
            tmpHints.add(String.format(Message.get("ClusteringViewController.hint.cancelled"), aResult.getNumberOfEpochs()));
        } else if (!aResult.isConverged()) {
            tmpHints.add(Message.get("ClusteringViewController.hint.notConverged"));
        }
        if (aResult.isClusterLimitReached()) {
            tmpHints.add(Message.get("ClusteringViewController.hint.clusterLimitReached"));
        }
        return tmpHints;
    }
    //
    /**
     * Returns the status bar text after a clustering or a step: the numbers of clusters and molecules and the hints of
     * the result, see {@link #createResultHints(ClusteringResult)}.
     *
     * @param aResult clustering result
     * @return status text
     */
    static String createResultStatusText(ClusteringResult aResult) {
        List<String> tmpParts = new ArrayList<>(4);
        tmpParts.add(String.format(Message.get("ClusteringViewController.result.status"), aResult.getNumberOfClusters(),
                aResult.getRowCount()));
        tmpParts.addAll(ClusteringViewController.createResultHints(aResult));
        return String.join(" - ", tmpParts);
    }
    //
    /**
     * Returns the status bar text after a clustering or a step of the given run, see
     * {@link #createResultStatusText(ClusteringResult)}; if all molecules are in a single cluster and a finer step is
     * possible, the hint to use "Finer" is added.
     *
     * @param aRun clustering run with the result to describe
     * @return status text
     */
    static String createResultStatusText(ClusteringRun aRun) {
        String tmpText = ClusteringViewController.createResultStatusText(aRun.getResult());
        if (aRun.getResult().getNumberOfClusters() == 1 && aRun.canStep(StepDirection.FINER)) {
            tmpText = tmpText + " - " + Message.get("ClusteringViewController.hint.singleCluster");
        }
        return tmpText;
    }
    //
    /**
     * Waits until the given threads have ended, at most the given time in total; returns at once if no thread is alive.
     * An interrupt of the waiting thread ends the waiting, and the interrupt status is kept.
     *
     * @param aThreadList threads to wait for; null entries are ignored
     * @param aTimeoutMillis maximum waiting time in total in milliseconds; 0 or less does not wait
     * @return true if none of the threads is alive any more
     * @throws NullPointerException if the list is null
     */
    static boolean joinThreads(List<Thread> aThreadList, long aTimeoutMillis) throws NullPointerException {
        Objects.requireNonNull(aThreadList, "Given thread list is null.");
        long tmpDeadline = System.nanoTime() + TimeUnit.MILLISECONDS.toNanos(Math.max(0L, aTimeoutMillis));
        boolean tmpAreAllEnded = true;
        for (Thread tmpThread : aThreadList) {
            if (tmpThread == null || !tmpThread.isAlive()) {
                continue;
            }
            long tmpRemainingMillis = TimeUnit.NANOSECONDS.toMillis(tmpDeadline - System.nanoTime());
            //note: join(0) would wait forever
            if (tmpRemainingMillis > 0L && !Thread.currentThread().isInterrupted()) {
                try {
                    tmpThread.join(tmpRemainingMillis);
                } catch (InterruptedException anException) {
                    Thread.currentThread().interrupt();
                }
            }
            tmpAreAllEnded = tmpAreAllEnded && !tmpThread.isAlive();
        }
        return tmpAreAllEnded;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Cancels a running export of the given CSV export runner and returns its thread, see
     * {@link CsvExportRunner#cancelAndGetThread()}.
     *
     * @param aRunner CSV export runner, may be null (e.g. of a window that was never shown)
     * @return thread of the export if it is still alive, otherwise null
     */
    private static Thread cancelAndGetThread(CsvExportRunner aRunner) {
        return aRunner == null ? null : aRunner.cancelAndGetThread();
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Creates a "Cluster" button of standard size that runs the given action; it is disabled while a job of this
     * controller or the fragmentation runs and while the given condition is true.
     *
     * @param aTooltipText tooltip of the button, telling which molecules are clustered; null for none, e.g. if a
     *                     container shows the tooltip
     * @param aFurtherDisabledCondition further condition that disables the button, e.g. that no feature is chosen;
     *                                  null for none
     * @param anAction action that starts the clustering
     * @return new button
     */
    private Button createClusterButton(String aTooltipText, ObservableBooleanValue aFurtherDisabledCondition, Runnable anAction) {
        Button tmpButton = GuiUtil.getButtonOfStandardSize(Message.get("ClusteringViewController.clusterButton.text"));
        if (aTooltipText != null) {
            tmpButton.setTooltip(GuiUtil.createTooltip(aTooltipText));
        }
        tmpButton.disableProperty().bind(aFurtherDisabledCondition == null ? this.createActionsBlockedBinding()
                : Bindings.or(this.createActionsBlockedBinding(), aFurtherDisabledCondition));
        tmpButton.setOnAction(anEvent -> anAction.run());
        return tmpButton;
    }
    //
    /**
     * Shows the given run in the clustering tab of the given source: an existing tab is updated in place, otherwise a
     * new tab is added at the end; the tab is selected.
     *
     * @param aSourceKey key of the source
     * @param aSourceDisplayName name of the source shown in the title
     * @param aSourceFragmentationName name of the fragmentation whose fragments or items tab is the source, null for
     *                                 another source
     * @param aRun clustering run
     * @param aFeatureSetup description of the features of the run, null if unknown
     */
    private void showClusteringRun(String aSourceKey, String aSourceDisplayName, String aSourceFragmentationName, ClusteringRun aRun,
                                   FeatureSetup aFeatureSetup) {
        ClusteringTabController tmpController = this.clusteringTabControllerMap.get(aSourceKey);
        if (tmpController == null || !this.mainTabPane.getTabs().contains(tmpController.getTab())) {
            tmpController = new ClusteringTabController(this, this.mainStage, this.mainTabPane, this.settingsContainer, this.configuration,
                    this.statusBarUpdater, aSourceDisplayName, aSourceFragmentationName);
            this.clusteringTabControllerMap.put(aSourceKey, tmpController);
            this.mainTabPane.getTabs().add(tmpController.getTab());
        }
        tmpController.setFeatureSetup(aFeatureSetup);
        tmpController.showRun(aRun);
        this.mainTabPane.getSelectionModel().select(tmpController.getTab());
        this.updateExportableData();
    }
    //
    /**
     * Returns the overview view controller of the view tools manager.
     *
     * @return overview view controller or null if there is none
     */
    private OverviewViewController getSharedOverviewViewController() {
        for (IViewToolController tmpViewTool : this.viewToolsManager.getViewToolControllers()) {
            if (tmpViewTool instanceof OverviewViewController tmpOverviewViewController) {
                return tmpOverviewViewController;
            }
        }
        return null;
    }
    //
    /**
     * Shows the given matrix in the tab "Descriptors": an existing descriptors tab is replaced at its position, otherwise
     * the tab is added at the end; the tab is selected.
     *
     * @param aFeatureMatrix calculated features of the molecules
     * @param aMoleculeList molecules in the order in which the table shows them
     * @param aFeatureSetup description of the features
     */
    private void showDescriptorsTab(FeatureMatrix aFeatureMatrix, List<MoleculeDataModel> aMoleculeList, FeatureSetup aFeatureSetup) {
        this.descriptorsFeatureSetup = aFeatureSetup;
        GridTabForTableView tmpNewTab = this.createDescriptorsTab(aFeatureMatrix, aMoleculeList);
        int tmpIndex = this.descriptorsTab == null ? -1 : this.mainTabPane.getTabs().indexOf(this.descriptorsTab);
        if (tmpIndex >= 0) {
            this.mainTabPane.getTabs().set(tmpIndex, tmpNewTab);
        } else {
            this.mainTabPane.getTabs().add(tmpNewTab);
        }
        this.descriptorsTab = tmpNewTab;
        this.mainTabPane.getSelectionModel().select(tmpNewTab);
        this.updateExportableData();
    }
    //
    /**
     * Creates the tab "Descriptors" with the table of the given matrix in a pagination, like the other table tabs, and
     * the bar below: "CSV" in the first action row, "Cluster" (the molecules of the table with its descriptors) and the
     * "Cancel" button of the running job in the second action row, "Hist" (histogram of a descriptor, see
     * {@link DescriptorHistogramViewController}) in the view buttons. The tooltip of the tab tells the numbers of
     * molecules, shown descriptor columns and fingerprint bits (calculated, part of the CSV export, but not shown).
     *
     * @param aFeatureMatrix calculated features of the molecules
     * @param aMoleculeList molecules in the order in which the table shows them
     * @return new tab, not added to the tab pane
     */
    private GridTabForTableView createDescriptorsTab(FeatureMatrix aFeatureMatrix, List<MoleculeDataModel> aMoleculeList) {
        DescriptorsDataTableView tmpTableView = new DescriptorsDataTableView(aFeatureMatrix, this.configuration);
        //a modifiable list, it is sorted in place
        tmpTableView.setItemsList(new ArrayList<>(aMoleculeList));
        this.descriptorsTableView = tmpTableView;
        GridTabForTableView tmpTab = new GridTabForTableView(Message.get("MainTabPane.descriptorsTab.title"),
                TabNames.DESCRIPTORS.name(), tmpTableView);
        tmpTab.setTooltip(GuiUtil.createTooltip(tmpTableView.getNumberOfHiddenColumns() == 0
                ? String.format(Message.get("MainTabPane.descriptorsTab.tooltip.withoutFingerprints"), aMoleculeList.size(),
                        tmpTableView.getNumberOfShownValueColumns())
                : String.format(Message.get("MainTabPane.descriptorsTab.tooltip"), aMoleculeList.size(),
                        tmpTableView.getNumberOfShownValueColumns(), tmpTableView.getNumberOfHiddenColumns())));
        Pagination tmpPagination = ClusteringViewController.createPagination(aMoleculeList.size(), this.settingsContainer);
        tmpPagination.setPageFactory(aPageIndex -> tmpTableView.createDescriptorsTableViewPage(aPageIndex, this.settingsContainer));
        tmpTab.addPaginationToGridPane(tmpPagination);
        //first action row: export
        Button tmpCsvButton = GuiUtil.getButtonOfStandardSize(Message.get("MainTabPane.descriptorsTab.csvButton.text"));
        tmpCsvButton.setTooltip(GuiUtil.createTooltip(tmpTableView.getNumberOfHiddenColumns() == 0
                ? Message.get("MainTabPane.descriptorsTab.csvButton.tooltip.withoutFingerprints")
                : String.format(Message.get("MainTabPane.descriptorsTab.csvButton.tooltip"), tmpTableView.getNumberOfHiddenColumns())));
        tmpCsvButton.disableProperty().bind(this.descriptorsCsvExportRunner.isRunningProperty());
        tmpCsvButton.setOnAction(anEvent -> this.exportDescriptorsCsv(tmpTableView));
        tmpTab.addNodeToFirstActionRow(tmpCsvButton);
        //second action row: clustering of exactly the molecules and values of this table
        tmpTab.addNodeToSecondActionRow(this.createClusterButton(Message.get("ClusteringViewController.descriptorsClusterButton.tooltip"), null,
                () -> this.startClustering(aFeatureMatrix.getMolecules(), null, aFeatureMatrix,
                        ClusteringViewController.DESCRIPTORS_SOURCE_KEY, Message.get("ClusteringViewController.source.descriptors"))));
        tmpTab.addNodeToSecondActionRow(this.createCancelJobButton());
        //view button: histogram of a descriptor over all molecules of the table
        Button tmpHistogramButton = GuiUtil.getButtonOfStandardSize(Message.get("MainView.showHistogramViewButton.text"));
        tmpHistogramButton.setTooltip(GuiUtil.createTooltip(Message.get("MainTabPane.descriptorsTab.histogramButton.tooltip")));
        tmpHistogramButton.setOnAction(anEvent -> this.openDescriptorsHistogram(tmpTab, aFeatureMatrix));
        tmpTab.addNodeToViewButtonRow(tmpHistogramButton);
        //table behaviour like in the other tabs
        tmpTableView.setOnSort(anEvent -> tmpTableView.sortGlobally(anEvent, tmpPagination, this.settingsContainer.getRowsPerPageSetting()));
        tmpTableView.addTableViewHeightListener(this.settingsContainer);
        //copying gives the shown text (e.g. the value with three decimal places), not the raw value
        tmpTableView.getCopyMenuItem().setOnAction(anEvent -> ClusteringTableUtil.copySelectedCellText(tmpTableView, tmpTableView::getCellText));
        tmpTableView.setOnKeyPressed(anEvent -> {
            if (GuiDefinitions.KEY_CODE_COPY.match(anEvent)) {
                ClusteringTableUtil.copySelectedCellText(tmpTableView, tmpTableView::getCellText);
            }
        });
        return tmpTab;
    }
    //
    /**
     * Opens the histogram window of the given descriptors tab, or brings an open one to the front. The window shows one
     * series, all molecules of the table, and is closed when the tab is removed or replaced.
     *
     * @param aTab descriptors tab
     * @param aFeatureMatrix features of the molecules of the tab
     */
    private void openDescriptorsHistogram(GridTabForTableView aTab, FeatureMatrix aFeatureMatrix) {
        if (this.descriptorsHistogramController != null && this.descriptorsHistogramController.isShowing()
                && this.descriptorsHistogramController.getMatrix() == aFeatureMatrix) {
            this.descriptorsHistogramController.toFront();
            return;
        }
        if (this.descriptorsHistogramController != null) {
            this.descriptorsHistogramController.close();
        }
        DescriptorHistogramViewController tmpController = new DescriptorHistogramViewController(this.mainStage, this.settingsContainer,
                this.configuration, this.statusBarUpdater, aFeatureMatrix, Message.get("ClusteringViewController.source.descriptors"));
        if (!tmpController.hasDescriptorColumns()) {
            DescriptorHistogramViewController.showNoDescriptorColumnsMessage();
            return;
        }
        this.descriptorsHistogramController = tmpController;
        tmpController.closeWhenRemoved(aTab);
        tmpController.show();
    }
    //
    /**
     * Returns the description of the features of the given matrix if it is the matrix of the tab "Descriptors".
     *
     * @param aFeatureMatrix matrix
     * @return feature setup of the descriptors tab, null for another matrix
     */
    private FeatureSetup getDescriptorsFeatureSetup(FeatureMatrix aFeatureMatrix) {
        return this.descriptorsTableView != null && this.descriptorsTableView.getFeatureMatrix() == aFeatureMatrix
                ? this.descriptorsFeatureSetup : null;
    }
    //
    /**
     * Updates whether there is clustering data to export: the descriptors tab or a clustering tab is in the tab pane; and
     * whether there is a clustering tab, for the diverse subset and the training/test split.
     */
    private void updateExportableData() {
        boolean tmpHasClustering = !this.getShownClusteringTabControllers().isEmpty();
        boolean tmpHasData = this.descriptorsTab != null && this.mainTabPane.getTabs().contains(this.descriptorsTab)
                || tmpHasClustering;
        this.exportableDataFlag.set(tmpHasData);
        this.clusteringDataFlag.set(tmpHasClustering);
    }
    //
    /**
     * Exports the descriptor table to a CSV file: name, SMILES and all calculated columns (also the fingerprint bits),
     * in the current order of the table.
     *
     * @param aTableView descriptor table
     * @return true if the export was started
     */
    private boolean exportDescriptorsCsv(DescriptorsDataTableView aTableView) {
        FeatureMatrixCsvTable tmpTable = new FeatureMatrixCsvTable(aTableView.getFeatureMatrix(), aTableView.getItemsList());
        return this.descriptorsCsvExportRunner.export(ClusteringViewController.DESCRIPTORS_CSV_FILE_NAME, tmpTable.getHeader(),
                tmpTable.getRows());
    }
    //</editor-fold>
}
