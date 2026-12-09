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

package de.unijena.cheminf.mortar.model.clustering.algorithm;

import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusteringInputException;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;

import javafx.beans.property.Property;
import javafx.beans.property.SimpleDoubleProperty;
import javafx.beans.property.SimpleIntegerProperty;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;
import java.util.function.DoublePredicate;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Common part of the two ART-2A clustering algorithms, {@link Art2aCosineClustering} and {@link Art2aEuclidClustering},
 * which run the kernels of {@link de.unijena.cheminf.mortar.model.clustering.art2a}. The resolution parameter is the
 * vigilance in (0,1); its scale (steps, base value and search grid) is defined per kernel by
 * {@link #createResolutionScale()}; the settings are the maximum number of clusters, the
 * maximum number of epochs, the convergence threshold (whose meaning and default depend on the kernel), the learning
 * parameter, the offset of the contrast enhancement and the random seed, with the default values of the kernels.
 * <p>
 * The kernels are called with their own data preprocessing (min-max scaling of every column to [0,1] and contrast
 * enhancement), without column weights, with the sequential search of the winner cluster (which gives the same result
 * as the parallel one and is faster unless there are very many clusters, also because the scans run several
 * clusterings in parallel) and with the vigilance converted to float. The preprocessing does not depend on the
 * vigilance; {@link #prepare(FeatureMatrix)} does it once for all vigilance values of a run and creates a new kernel of
 * the preprocessed data for every clustering, which gives the same results as a kernel of the raw data. Rows whose
 * vector has the length zero after the scaling (all values at the minimum of their columns) are ignored by the
 * kernels and get the label {@link ClusteringResult#UNCLUSTERED_LABEL}. The kernels can be cancelled after every
 * epoch and then return the result of the completed epochs.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public abstract class AbstractArt2aClustering implements IClusteringAlgorithm {
    //<editor-fold desc="Record KernelResult" defaultstate="collapsed">
    /**
     * Result of a kernel, before the numbering of the clusters by size.
     *
     * @param labels cluster index of every row, -1 for rows that could not be clustered
     * @param numberOfClusters number of clusters
     * @param representativeRows representative of every cluster, as given by the kernel
     * @param numberOfEpochs number of completed epochs
     * @param isConverged true if converged
     * @param isCancelled true if cancelled after an epoch
     * @param isClusterOverflow true if the maximum number of clusters was reached
     */
    protected record KernelResult(int[] labels, int numberOfClusters, int[] representativeRows, int numberOfEpochs,
                                  boolean isConverged, boolean isCancelled, boolean isClusterOverflow) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="Interface KernelRunner" defaultstate="collapsed">
    /**
     * Runs the kernel of an algorithm on data that was preprocessed once, see {@link #createKernelRunner(float[][])};
     * must allow concurrent calls.
     */
    @FunctionalInterface
    protected interface KernelRunner {
        /**
         * Runs a new kernel of the preprocessed data with the given vigilance.
         *
         * @param aVigilance vigilance in (0,1)
         * @param anIsParallelWinnerCalculation true: the winner cluster is searched in parallel
         * @param anIsCancelledSupplier queried at the end of every epoch (and before the start)
         * @return kernel result
         * @throws CancellationException if the clustering was cancelled before it started
         * @throws Exception if the kernel fails
         */
        KernelResult run(float aVigilance, boolean anIsParallelWinnerCalculation, BooleanSupplier anIsCancelledSupplier)
                throws CancellationException, Exception;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Default maximum number of clusters.
     */
    public static final int MAXIMUM_NUMBER_OF_CLUSTERS_DEFAULT = 1000;
    /**
     * Default maximum number of epochs (default of the kernels).
     */
    public static final int MAXIMUM_NUMBER_OF_EPOCHS_DEFAULT = 10;
    /**
     * Default learning parameter (default of the kernels).
     */
    public static final double LEARNING_PARAMETER_DEFAULT = 0.01;
    /**
     * Default offset of the contrast enhancement threshold 1/sqrt(n + offset) (default of the kernels).
     */
    public static final double OFFSET_FOR_CONTRAST_ENHANCEMENT_DEFAULT = 1.0;
    /**
     * Smallest offset of the contrast enhancement threshold; a smaller positive offset can make the cosine kernel fail
     * (e.g. 1e-7 with three bit columns and a row of ones gives an index of -1 in the kernel).
     */
    public static final double MINIMUM_OFFSET_FOR_CONTRAST_ENHANCEMENT = 0.001;
    /**
     * Default seed of the random number generator that shuffles the order of the rows in every epoch.
     */
    public static final int RANDOM_SEED_DEFAULT = 1;
    /**
     * Minimum number of columns of the prepared matrix (requirement of the kernels).
     */
    public static final int MINIMUM_NUMBER_OF_COLUMNS = 2;
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(AbstractArt2aClustering.class.getName());
    /**
     * True: the winner cluster is searched in parallel; the result is the same as with the sequential search, which is
     * faster unless there are about a thousand clusters, and much faster inside the parallel scans.
     */
    private static final boolean IS_PARALLEL_WINNER_CALCULATION = false;
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Settings in persistence and display order.
     */
    private final List<Property<?>> settings;
    /**
     * Map of setting name to display name.
     */
    private final Map<String, String> settingNameToDisplayNameMap;
    /**
     * Map of setting name to tooltip text.
     */
    private final Map<String, String> settingNameToTooltipTextMap;
    /**
     * Maximum number of clusters setting.
     */
    private final SimpleIntegerProperty maximumNumberOfClustersSetting;
    /**
     * Maximum number of epochs setting.
     */
    private final SimpleIntegerProperty maximumNumberOfEpochsSetting;
    /**
     * Convergence threshold setting.
     */
    private final SimpleDoubleProperty convergenceThresholdSetting;
    /**
     * Learning parameter setting.
     */
    private final SimpleDoubleProperty learningParameterSetting;
    /**
     * Offset for contrast enhancement setting.
     */
    private final SimpleDoubleProperty offsetForContrastEnhancementSetting;
    /**
     * Random seed setting.
     */
    private final SimpleIntegerProperty randomSeedSetting;
    /**
     * Scale of the vigilance.
     */
    private final ResolutionScale resolutionScale;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, creates the settings with their default values.
     *
     * @param aMessageKeyPrefix prefix of the message keys of the kernel-specific texts, e.g. "Art2aCosineClustering"
     */
    protected AbstractArt2aClustering(String aMessageKeyPrefix) {
        Objects.requireNonNull(aMessageKeyPrefix, "Given message key prefix is null.");
        this.settings = new ArrayList<>(6);
        this.settingNameToDisplayNameMap = new HashMap<>(12);
        this.settingNameToTooltipTextMap = new HashMap<>(12);
        this.maximumNumberOfClustersSetting = this.createIntegerSetting("Maximum number of clusters setting",
                AbstractArt2aClustering.MAXIMUM_NUMBER_OF_CLUSTERS_DEFAULT, 2, "Art2aClustering.maximumNumberOfClustersSetting");
        this.maximumNumberOfEpochsSetting = this.createIntegerSetting("Maximum number of epochs setting",
                AbstractArt2aClustering.MAXIMUM_NUMBER_OF_EPOCHS_DEFAULT, 1, "Art2aClustering.maximumNumberOfEpochsSetting");
        this.convergenceThresholdSetting = this.createDoubleSetting("Convergence threshold setting", this.getConvergenceThresholdDefault(),
                this::isValidConvergenceThreshold, "Art2aClustering.convergenceThresholdSetting");
        //the tooltip of the convergence threshold depends on the kernel
        this.settingNameToTooltipTextMap.put(this.convergenceThresholdSetting.getName(),
                Message.get(aMessageKeyPrefix + ".convergenceThresholdSetting.tooltip"));
        this.learningParameterSetting = this.createDoubleSetting("Learning parameter setting", AbstractArt2aClustering.LEARNING_PARAMETER_DEFAULT,
                aValue -> (float) aValue > 0.0f && (float) aValue < 1.0f, "Art2aClustering.learningParameterSetting");
        this.offsetForContrastEnhancementSetting = this.createDoubleSetting("Offset for contrast enhancement setting",
                AbstractArt2aClustering.OFFSET_FOR_CONTRAST_ENHANCEMENT_DEFAULT, AbstractArt2aClustering::isValidOffsetForContrastEnhancement,
                "Art2aClustering.offsetForContrastEnhancementSetting");
        this.randomSeedSetting = this.createIntegerSetting("Random seed setting", AbstractArt2aClustering.RANDOM_SEED_DEFAULT, 1,
                "Art2aClustering.randomSeedSetting");
        this.resolutionScale = this.createResolutionScale();
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Returns whether the given value is a valid offset of the contrast enhancement (checked as float, as the kernels
     * get it): finite and at least {@link #MINIMUM_OFFSET_FOR_CONTRAST_ENHANCEMENT}.
     *
     * @param aValue offset
     * @return true if valid
     */
    public static boolean isValidOffsetForContrastEnhancement(double aValue) {
        float tmpValue = (float) aValue;
        return Float.isFinite(tmpValue) && tmpValue >= (float) AbstractArt2aClustering.MINIMUM_OFFSET_FOR_CONTRAST_ENHANCEMENT;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * {@inheritDoc}
     */
    @Override
    public List<Property<?>> settingsProperties() {
        return Collections.unmodifiableList(this.settings);
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    public Map<String, String> getSettingNameToTooltipTextMap() {
        return Collections.unmodifiableMap(this.settingNameToTooltipTextMap);
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    public Map<String, String> getSettingNameToDisplayNameMap() {
        return Collections.unmodifiableMap(this.settingNameToDisplayNameMap);
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    public void restoreDefaultSettings() {
        this.maximumNumberOfClustersSetting.set(AbstractArt2aClustering.MAXIMUM_NUMBER_OF_CLUSTERS_DEFAULT);
        this.maximumNumberOfEpochsSetting.set(AbstractArt2aClustering.MAXIMUM_NUMBER_OF_EPOCHS_DEFAULT);
        this.convergenceThresholdSetting.set(this.getConvergenceThresholdDefault());
        this.learningParameterSetting.set(AbstractArt2aClustering.LEARNING_PARAMETER_DEFAULT);
        this.offsetForContrastEnhancementSetting.set(AbstractArt2aClustering.OFFSET_FOR_CONTRAST_ENHANCEMENT_DEFAULT);
        this.randomSeedSetting.set(AbstractArt2aClustering.RANDOM_SEED_DEFAULT);
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    public IClusteringAlgorithm copy() {
        AbstractArt2aClustering tmpCopy = this.createNewInstance();
        tmpCopy.maximumNumberOfClustersSetting.set(this.maximumNumberOfClustersSetting.get());
        tmpCopy.maximumNumberOfEpochsSetting.set(this.maximumNumberOfEpochsSetting.get());
        tmpCopy.convergenceThresholdSetting.set(this.convergenceThresholdSetting.get());
        tmpCopy.learningParameterSetting.set(this.learningParameterSetting.get());
        tmpCopy.offsetForContrastEnhancementSetting.set(this.offsetForContrastEnhancementSetting.get());
        tmpCopy.randomSeedSetting.set(this.randomSeedSetting.get());
        return tmpCopy;
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    public ResolutionScale getResolutionScale() {
        return this.resolutionScale;
    }
    //
    /**
     * Clusters the rows of the given prepared matrix with the ART-2A kernel of this algorithm and the given vigilance,
     * see the class description and {@link IClusteringAlgorithm#cluster}.
     *
     * @param aPreparedMatrix prepared feature matrix without missing values (IS NOT CHANGED)
     * @param aResolution vigilance in (0,1)
     * @param anIsCancelledSupplier returns true if the clustering is to be cancelled; queried before the start and at
     *                              the end of every epoch
     * @return clustering result
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the vigilance is not in (0,1) or the matrix has non-finite values
     * @throws ClusteringInputException if the matrix has fewer than {@link #MINIMUM_NUMBER_OF_COLUMNS} columns or no row
     * @throws CancellationException if the clustering was cancelled before it started
     * @throws Exception if the kernel fails
     */
    @Override
    public ClusteringResult cluster(FeatureMatrix aPreparedMatrix, double aResolution, BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, IllegalArgumentException, ClusteringInputException, CancellationException, Exception {
        Objects.requireNonNull(aPreparedMatrix, "Given prepared matrix is null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        AbstractArt2aClustering.toVigilance(aResolution);
        return this.prepare(aPreparedMatrix).cluster(aResolution, anIsCancelledSupplier);
    }
    //
    /**
     * Prepares the clustering of the rows of the given prepared matrix with the ART-2A kernel of this algorithm and its
     * current settings for any vigilance: the data is read and preprocessed once (see the class description and
     * {@link IClusteringAlgorithm#prepare(FeatureMatrix)}); every clustering runs a new kernel of the preprocessed data,
     * so that concurrent clusterings are possible.
     *
     * @param aPreparedMatrix prepared feature matrix without missing values (IS NOT CHANGED)
     * @return clustering of the matrix for any vigilance in (0,1); it throws an IllegalArgumentException for a vigilance
     * outside (0,1) and a CancellationException if the clustering was cancelled before it started
     * @throws NullPointerException if the matrix is null
     * @throws IllegalArgumentException if the matrix has non-finite values
     * @throws ClusteringInputException if the matrix has fewer than {@link #MINIMUM_NUMBER_OF_COLUMNS} columns or no row
     * @throws Exception if the preprocessing fails
     */
    @Override
    public PreparedClustering prepare(FeatureMatrix aPreparedMatrix)
            throws NullPointerException, IllegalArgumentException, ClusteringInputException, Exception {
        Objects.requireNonNull(aPreparedMatrix, "Given prepared matrix is null.");
        if (aPreparedMatrix.getColumnCount() < AbstractArt2aClustering.MINIMUM_NUMBER_OF_COLUMNS) {
            throw new ClusteringInputException(String.format(Message.get("Art2aClustering.tooFewFeatures.text"),
                    aPreparedMatrix.getColumnCount(), AbstractArt2aClustering.MINIMUM_NUMBER_OF_COLUMNS));
        }
        if (aPreparedMatrix.getRowCount() == 0) {
            throw new ClusteringInputException(Message.get("Art2aClustering.noMolecules.text"));
        }
        //the copy is only read by the preprocessing and released afterwards
        KernelRunner tmpKernelRunner = this.createKernelRunner(aPreparedMatrix.getDataCopy());
        String tmpName = this.getName();
        int tmpRowCount = aPreparedMatrix.getRowCount();
        return (aResolution, anIsCancelledSupplier) -> {
            Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
            float tmpVigilance = AbstractArt2aClustering.toVigilance(aResolution);
            if (anIsCancelledSupplier.getAsBoolean()) {
                throw new CancellationException("The clustering was cancelled before it started.");
            }
            long tmpStartTime = System.nanoTime();
            KernelResult tmpKernelResult = tmpKernelRunner.run(tmpVigilance, AbstractArt2aClustering.IS_PARALLEL_WINNER_CALCULATION,
                    anIsCancelledSupplier);
            AbstractArt2aClustering.LOGGER.log(Level.INFO, "{0} with vigilance {1} of {2} rows: {3} clusters, {4} epochs, {5} ms.",
                    new Object[] {tmpName, this.resolutionScale.formatValue(aResolution), tmpRowCount, tmpKernelResult.numberOfClusters(),
                            tmpKernelResult.numberOfEpochs(), (System.nanoTime() - tmpStartTime) / 1000000L});
            return ClusteringResult.create(tmpKernelResult.labels(), tmpKernelResult.numberOfClusters(), tmpKernelResult.representativeRows(),
                    aResolution, tmpName, tmpKernelResult.numberOfEpochs(), tmpKernelResult.isConverged(), tmpKernelResult.isCancelled(),
                    tmpKernelResult.isClusterOverflow());
        };
    }
    //
    /**
     * Returns the maximum number of clusters setting.
     *
     * @return setting
     */
    public SimpleIntegerProperty maximumNumberOfClustersProperty() {
        return this.maximumNumberOfClustersSetting;
    }
    //
    /**
     * Returns the maximum number of epochs setting.
     *
     * @return setting
     */
    public SimpleIntegerProperty maximumNumberOfEpochsProperty() {
        return this.maximumNumberOfEpochsSetting;
    }
    //
    /**
     * Returns the convergence threshold setting.
     *
     * @return setting
     */
    public SimpleDoubleProperty convergenceThresholdProperty() {
        return this.convergenceThresholdSetting;
    }
    //
    /**
     * Returns the learning parameter setting.
     *
     * @return setting
     */
    public SimpleDoubleProperty learningParameterProperty() {
        return this.learningParameterSetting;
    }
    //
    /**
     * Returns the offset for contrast enhancement setting.
     *
     * @return setting
     */
    public SimpleDoubleProperty offsetForContrastEnhancementProperty() {
        return this.offsetForContrastEnhancementSetting;
    }
    //
    /**
     * Returns the random seed setting.
     *
     * @return setting
     */
    public SimpleIntegerProperty randomSeedProperty() {
        return this.randomSeedSetting;
    }
    //</editor-fold>
    //
    //<editor-fold desc="protected methods" defaultstate="collapsed">
    /**
     * Returns the maximum number of clusters.
     *
     * @return maximum number of clusters
     */
    protected int getMaximumNumberOfClusters() {
        return this.maximumNumberOfClustersSetting.get();
    }
    //
    /**
     * Returns the maximum number of epochs.
     *
     * @return maximum number of epochs
     */
    protected int getMaximumNumberOfEpochs() {
        return this.maximumNumberOfEpochsSetting.get();
    }
    //
    /**
     * Returns the convergence threshold as float, as the kernels take it.
     *
     * @return convergence threshold
     */
    protected float getConvergenceThreshold() {
        return (float) this.convergenceThresholdSetting.get();
    }
    //
    /**
     * Returns the learning parameter as float, as the kernels take it.
     *
     * @return learning parameter
     */
    protected float getLearningParameter() {
        return (float) this.learningParameterSetting.get();
    }
    //
    /**
     * Returns the offset for contrast enhancement as float, as the kernels take it.
     *
     * @return offset for contrast enhancement
     */
    protected float getOffsetForContrastEnhancement() {
        return (float) this.offsetForContrastEnhancementSetting.get();
    }
    //
    /**
     * Returns the random seed.
     *
     * @return random seed
     */
    protected long getRandomSeed() {
        return this.randomSeedSetting.get();
    }
    //
    /**
     * Returns the default convergence threshold of the kernel. Called by the constructor of this class, so it must not
     * depend on fields of the subclass.
     *
     * @return default convergence threshold
     */
    protected abstract double getConvergenceThresholdDefault();
    //
    /**
     * Returns whether the given value is a valid convergence threshold of the kernel (checked as float, as the kernel
     * gets it). Used by the setting created in the constructor of this class, so it must not depend on fields of the
     * subclass.
     *
     * @param aValue convergence threshold
     * @return true if valid
     */
    protected abstract boolean isValidConvergenceThreshold(double aValue);
    //
    /**
     * Creates a new instance of the concrete class with default settings, for {@link #copy()}.
     *
     * @return new instance
     */
    protected abstract AbstractArt2aClustering createNewInstance();
    //
    /**
     * Creates the scale of the vigilance of the kernel; the default (cosine kernel) has the steps 0.1 to 0.9 in steps
     * of 0.1, the base value 0.1, the allowed values in the open interval (0,1), in which higher values give more
     * clusters, and the search grid 0.01, 0.02, ..., 0.99 over the whole allowed range, see {@link ResolutionScale}; a
     * value is only allowed if it is also in (0,1) as float, see {@link #isValidVigilance(double)}. A kernel whose number
     * of clusters changes only in a part of the range overrides this method. Called by the constructor of this class, so
     * it must not depend on fields of the subclass.
     *
     * @return resolution scale
     */
    protected ResolutionScale createResolutionScale() {
        return new ResolutionScale(Message.get("Art2aClustering.resolutionScale.displayName"),
                Message.get("Art2aClustering.resolutionScale.tooltip"), "0.1", "0.9", "0.1", "0.1",
                0.0, false, 1.0, false, true, "0", "1", ResolutionScale.DEFAULT_NUMBER_OF_SEARCH_INTERVALS,
                AbstractArt2aClustering::isValidVigilance);
    }
    //
    /**
     * Preprocesses the given data once with the current settings and returns a runner that clusters it with a new kernel
     * per call and the settings of the time of this call. The data are valid if they are a non-empty matrix of finite
     * values with equal row lengths, as the kernels require.
     *
     * @param aData data matrix, one row per molecule, at least two finite columns; only read
     * @return kernel runner, which allows concurrent calls
     * @throws IllegalArgumentException if the data or a setting is invalid for the kernel
     * @throws Exception if the preprocessing fails
     */
    protected abstract KernelRunner createKernelRunner(float[][] aData) throws IllegalArgumentException, Exception;
    //</editor-fold>
    //
    //<editor-fold desc="protected static methods" defaultstate="collapsed">
    /**
     * Returns whether the given resolution is a valid vigilance of the kernels, which use it as float: it must be in
     * (0,1) as float, e.g. 0.99999999 is not (1 as float), see {@link #createResolutionScale()}.
     *
     * @param aResolution resolution
     * @return true if the resolution converted to float is in (0,1)
     */
    protected static boolean isValidVigilance(double aResolution) {
        float tmpVigilance = (float) aResolution;
        return tmpVigilance > 0.0f && tmpVigilance < 1.0f;
    }
    //
    /**
     * Converts the clusters of a kernel result into labels: every member of cluster k gets the label k, all other rows
     * (vectors of length zero) get -1.
     *
     * @param aNumberOfRows number of rows
     * @param aClusterMembers row indices of the members of every cluster, as given by the kernel result
     * @return labels
     */
    protected static int[] toLabels(int aNumberOfRows, int[][] aClusterMembers) {
        int[] tmpLabels = new int[aNumberOfRows];
        Arrays.fill(tmpLabels, ClusteringResult.UNCLUSTERED_LABEL);
        for (int k = 0; k < aClusterMembers.length; k++) {
            for (int tmpRow : aClusterMembers[k]) {
                tmpLabels[tmpRow] = k;
            }
        }
        return tmpLabels;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Creates an integer setting with a minimum, registers it with its display name and tooltip and adds it to the
     * settings.
     *
     * @param aName setting name
     * @param aDefault default value
     * @param aMinimum smallest allowed value
     * @param aMessageKey message key of the setting without the suffixes ".displayName" and ".tooltip"
     * @return new setting
     */
    private SimpleIntegerProperty createIntegerSetting(String aName, int aDefault, int aMinimum, String aMessageKey) {
        SimpleIntegerProperty tmpSetting = new SimpleIntegerProperty(this, aName, aDefault) {
            @Override
            public void set(int newValue) throws IllegalArgumentException {
                if (newValue < aMinimum) {
                    IllegalArgumentException tmpException = new IllegalArgumentException(String.format(
                            "%s must be at least %d but is %d.", this.getName(), aMinimum, newValue));
                    AbstractArt2aClustering.handleIllegalSettingValue(tmpException);
                    //re-thrown to properly reset a binding
                    throw tmpException;
                }
                super.set(newValue);
            }
        };
        this.registerSetting(tmpSetting, aMessageKey);
        return tmpSetting;
    }
    //
    /**
     * Creates a decimal setting with a validity check, registers it with its display name and tooltip and adds it to
     * the settings.
     *
     * @param aName setting name
     * @param aDefault default value
     * @param anIsValidPredicate returns true for a valid value
     * @param aMessageKey message key of the setting without the suffixes ".displayName" and ".tooltip"
     * @return new setting
     */
    private SimpleDoubleProperty createDoubleSetting(String aName, double aDefault, DoublePredicate anIsValidPredicate, String aMessageKey) {
        SimpleDoubleProperty tmpSetting = new SimpleDoubleProperty(this, aName, aDefault) {
            @Override
            public void set(double newValue) throws IllegalArgumentException {
                if (!anIsValidPredicate.test(newValue)) {
                    IllegalArgumentException tmpException = new IllegalArgumentException(String.format(
                            "%s has an invalid value: %s.", this.getName(), newValue));
                    AbstractArt2aClustering.handleIllegalSettingValue(tmpException);
                    //re-thrown to properly reset a binding
                    throw tmpException;
                }
                super.set(newValue);
            }
        };
        this.registerSetting(tmpSetting, aMessageKey);
        return tmpSetting;
    }
    //
    /**
     * Adds the given setting to the settings and registers its display name and tooltip.
     *
     * @param aSetting setting
     * @param aMessageKey message key of the setting without the suffixes ".displayName" and ".tooltip"
     */
    private void registerSetting(Property<?> aSetting, String aMessageKey) {
        this.settings.add(aSetting);
        this.settingNameToDisplayNameMap.put(aSetting.getName(), Message.get(aMessageKey + ".displayName"));
        this.settingNameToTooltipTextMap.put(aSetting.getName(), Message.get(aMessageKey + ".tooltip"));
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Returns the given resolution as vigilance of the kernels.
     *
     * @param aResolution resolution
     * @return vigilance as float
     * @throws IllegalArgumentException if the vigilance is not in (0,1)
     */
    private static float toVigilance(double aResolution) throws IllegalArgumentException {
        if (!AbstractArt2aClustering.isValidVigilance(aResolution)) {
            throw new IllegalArgumentException("The vigilance must be in (0,1), but is " + aResolution + ".");
        }
        return (float) aResolution;
    }
    //
    /**
     * Logs an illegal setting value and shows it to the user, as done for the fragmenter settings.
     *
     * @param anException exception describing the illegal value
     */
    private static void handleIllegalSettingValue(RuntimeException anException) {
        AbstractArt2aClustering.LOGGER.log(Level.WARNING, anException.toString(), anException);
        GuiUtil.guiExceptionAlert(Message.get("Fragmenter.IllegalSettingValue.Title"),
                Message.get("Fragmenter.IllegalSettingValue.Header"),
                anException.toString(),
                anException);
    }
    //</editor-fold>
}
