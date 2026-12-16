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

import de.unijena.cheminf.mortar.model.clustering.ClusteringInputException;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;

import javafx.beans.property.Property;

import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;

/**
 * Interface of the clustering algorithms, the extension point for later clustering methods, modelled on
 * {@link de.unijena.cheminf.mortar.model.fragmentation.algorithm.IMoleculeFragmenter}. An algorithm has a stable name
 * (the key of its persisted settings), a display name, its settings as JavaFX properties with display names and
 * tooltips, and a {@link ResolutionScale} for its resolution parameter, with which "Cluster", "Finer", "Coarser" and the
 * parameter scan work without knowing what the parameter is.
 * <p>
 * The settings must be properties whose types can be persisted by
 * {@link de.unijena.cheminf.mortar.preference.PreferenceUtil} and whose names are valid preference names; the
 * resolution parameter is not a setting.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public interface IClusteringAlgorithm {
    /**
     * Returns the stable name of the algorithm, which is used as key of its persisted settings and in the clustering
     * results; must not change between versions.
     *
     * @return name of the algorithm
     */
    String getName();
    //
    /**
     * Returns the language-specific name of the algorithm to show in the GUI.
     *
     * @return display name
     */
    String getDisplayName();
    //
    /**
     * Returns the settings of the algorithm in persistence and display order. Changing them changes the algorithm
     * object; a run uses a copy (see {@link #copy()}).
     *
     * @return unmodifiable list of settings
     */
    List<Property<?>> settingsProperties();
    //
    /**
     * Returns the map of setting names to tooltip texts.
     *
     * @return unmodifiable map
     */
    Map<String, String> getSettingNameToTooltipTextMap();
    //
    /**
     * Returns the map of setting names to display names.
     *
     * @return unmodifiable map
     */
    Map<String, String> getSettingNameToDisplayNameMap();
    //
    /**
     * Restores the default values of all settings.
     */
    void restoreDefaultSettings();
    //
    /**
     * Returns a new instance of the algorithm with the same settings, independent of this one.
     *
     * @return copy
     */
    IClusteringAlgorithm copy();
    //
    /**
     * Returns the scale of the resolution parameter of the algorithm.
     *
     * @return resolution scale
     */
    ResolutionScale getResolutionScale();
    //
    /**
     * Clusters the rows of the given prepared feature matrix with the current settings and the given value of the
     * resolution parameter. The result is created with {@link ClusteringResult#create}, i.e. its clusters are numbered
     * by size and every representative is a member of its cluster.
     * <p>
     * Cancellation: the supplier is queried before the clustering starts; if it returns true, a
     * {@link CancellationException} is thrown. An algorithm that can stop during the clustering with a valid partial
     * result (e.g. ART-2A after an epoch) returns that result, marked as cancelled (see
     * {@link ClusteringResult#isCancelled()}); otherwise it throws a {@link CancellationException}.
     *
     * @param aPreparedMatrix prepared feature matrix without missing values (IS NOT CHANGED)
     * @param aResolution value of the resolution parameter, valid for the resolution scale
     * @param anIsCancelledSupplier returns true if the clustering is to be cancelled; queried in the calling thread
     * @return clustering result
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the resolution or a setting is invalid
     * @throws ClusteringInputException if the algorithm cannot cluster the matrix, e.g. because it has too few columns
     * @throws CancellationException if the clustering was cancelled before it started
     * @throws Exception if the clustering fails for another reason
     */
    ClusteringResult cluster(FeatureMatrix aPreparedMatrix, double aResolution, BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, IllegalArgumentException, ClusteringInputException, CancellationException, Exception;
    //
    /**
     * Prepares the clustering of the given prepared feature matrix with the current settings for several values of the
     * resolution parameter, e.g. for the steps and scans of one run: whatever does not depend on the resolution (e.g.
     * reading and scaling the data) is done once here, and the returned object clusters with a given resolution. The
     * results must be identical to those of {@link #cluster(FeatureMatrix, double, BooleanSupplier)}, and the returned
     * object must allow concurrent calls, since the scans cluster several values in parallel. The settings are those of
     * the time of the preparation. The default implementation prepares nothing and calls
     * {@link #cluster(FeatureMatrix, double, BooleanSupplier)} of a copy of this algorithm; an algorithm overrides it
     * only to save repeated work.
     *
     * @param aPreparedMatrix prepared feature matrix without missing values (IS NOT CHANGED)
     * @return clustering of the matrix for any resolution
     * @throws NullPointerException if the matrix is null
     * @throws IllegalArgumentException if the matrix or a setting is invalid
     * @throws ClusteringInputException if the algorithm cannot cluster the matrix, e.g. because it has too few columns
     * @throws Exception if the preparation fails for another reason
     */
    default PreparedClustering prepare(FeatureMatrix aPreparedMatrix)
            throws NullPointerException, IllegalArgumentException, ClusteringInputException, Exception {
        Objects.requireNonNull(aPreparedMatrix, "Given prepared matrix is null.");
        IClusteringAlgorithm tmpSnapshot = this.copy();
        return (aResolution, anIsCancelledSupplier) -> tmpSnapshot.cluster(aPreparedMatrix, aResolution, anIsCancelledSupplier);
    }
    //
    //<editor-fold desc="Interface PreparedClustering" defaultstate="collapsed">
    /**
     * Clustering of one prepared feature matrix with fixed settings for any value of the resolution parameter, see
     * {@link #prepare(FeatureMatrix)}.
     */
    @FunctionalInterface
    interface PreparedClustering {
        /**
         * Clusters the prepared matrix with the given value of the resolution parameter, like
         * {@link IClusteringAlgorithm#cluster(FeatureMatrix, double, BooleanSupplier)}.
         *
         * @param aResolution value of the resolution parameter, valid for the resolution scale
         * @param anIsCancelledSupplier returns true if the clustering is to be cancelled; queried in the calling thread
         * @return clustering result
         * @throws NullPointerException if the supplier is null
         * @throws IllegalArgumentException if the resolution is invalid
         * @throws ClusteringInputException if the algorithm cannot cluster the matrix
         * @throws CancellationException if the clustering was cancelled before it started
         * @throws Exception if the clustering fails for another reason
         */
        ClusteringResult cluster(double aResolution, BooleanSupplier anIsCancelledSupplier)
                throws NullPointerException, IllegalArgumentException, ClusteringInputException, CancellationException, Exception;
    }
    //</editor-fold>
}
