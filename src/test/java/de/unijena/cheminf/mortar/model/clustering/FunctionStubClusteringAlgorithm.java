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

package de.unijena.cheminf.mortar.model.clustering;

import de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.clustering.algorithm.ResolutionScale;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;

import javafx.beans.property.Property;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;
import java.util.function.DoubleConsumer;
import java.util.function.DoubleFunction;

/**
 * Clustering algorithm for tests of the parameter scan: a function gives the number of clusters and of singletons at
 * every resolution; the rows are distributed so that exactly these numbers result (the singletons take one row each,
 * the other clusters at least two rows). A hook is called at the start of every clustering (e.g. to cancel a scan or to
 * delay a clustering), and the function can mark a clustering as cancelled after an epoch or let it fail. Every
 * clustering is recorded; the algorithm is thread-safe.
 *
 * @author Manuel Schauer
 */
public class FunctionStubClusteringAlgorithm implements IClusteringAlgorithm {
    /**
     * Outcome of a clustering at a resolution.
     *
     * @param numberOfClusters number of clusters
     * @param numberOfSingletons number of clusters with one row
     * @param isCancelled true: the result is marked as cancelled after an epoch
     * @param isFailing true: the clustering throws a {@link ClusteringInputException}
     */
    public record Outcome(int numberOfClusters, int numberOfSingletons, boolean isCancelled, boolean isFailing) {
        /**
         * Creates a regular outcome.
         *
         * @param aNumberOfClusters number of clusters
         * @param aNumberOfSingletons number of singletons
         * @return outcome
         */
        public static Outcome of(int aNumberOfClusters, int aNumberOfSingletons) {
            return new Outcome(aNumberOfClusters, aNumberOfSingletons, false, false);
        }
    }
    //
    /**
     * Outcome per resolution.
     */
    private final DoubleFunction<Outcome> outcomeFunction;
    /**
     * Hook called at the start of every clustering with its resolution.
     */
    private final DoubleConsumer hook;
    /**
     * Scale of the algorithm.
     */
    private final ResolutionScale scale;
    /**
     * Resolutions of the clusterings in the order of their start, shared by the copies.
     */
    private final List<Double> clusteredResolutions;
    //
    /**
     * Constructor with a vigilance-like scale: steps 0.1 to 0.9, allowed range (0,1), finer at higher values.
     *
     * @param anOutcomeFunction outcome per resolution
     * @param aHook hook called at the start of every clustering
     */
    public FunctionStubClusteringAlgorithm(DoubleFunction<Outcome> anOutcomeFunction, DoubleConsumer aHook) {
        this(anOutcomeFunction, aHook, new ResolutionScale("Parameter", "Tooltip", "0.1", "0.9", "0.1", "0.1", 0.0, false, 1.0,
                false, true), Collections.synchronizedList(new ArrayList<>()));
    }
    //
    /**
     * Constructor with a given scale.
     *
     * @param anOutcomeFunction outcome per resolution
     * @param aHook hook called at the start of every clustering
     * @param aScale resolution scale
     */
    public FunctionStubClusteringAlgorithm(DoubleFunction<Outcome> anOutcomeFunction, DoubleConsumer aHook, ResolutionScale aScale) {
        this(anOutcomeFunction, aHook, aScale, Collections.synchronizedList(new ArrayList<>()));
    }
    //
    /**
     * Constructor with the list of recorded resolutions.
     *
     * @param anOutcomeFunction outcome per resolution
     * @param aHook hook
     * @param aScale resolution scale
     * @param aClusteredResolutionList recorded resolutions
     */
    private FunctionStubClusteringAlgorithm(DoubleFunction<Outcome> anOutcomeFunction, DoubleConsumer aHook, ResolutionScale aScale,
                                            List<Double> aClusteredResolutionList) {
        this.outcomeFunction = anOutcomeFunction;
        this.hook = aHook;
        this.scale = aScale;
        this.clusteredResolutions = aClusteredResolutionList;
    }
    //
    /**
     * Returns a copy of the resolutions of all clusterings of this algorithm and its copies, in the order of their start.
     *
     * @return resolutions
     */
    public List<Double> getClusteredResolutions() {
        synchronized (this.clusteredResolutions) {
            return new ArrayList<>(this.clusteredResolutions);
        }
    }
    //
    @Override
    public String getName() {
        return "FUNCTION_STUB";
    }
    //
    @Override
    public String getDisplayName() {
        return "Function stub";
    }
    //
    @Override
    public List<Property<?>> settingsProperties() {
        return List.of();
    }
    //
    @Override
    public Map<String, String> getSettingNameToTooltipTextMap() {
        return Map.of();
    }
    //
    @Override
    public Map<String, String> getSettingNameToDisplayNameMap() {
        return Map.of();
    }
    //
    @Override
    public void restoreDefaultSettings() {
        //no settings
    }
    //
    @Override
    public IClusteringAlgorithm copy() {
        return new FunctionStubClusteringAlgorithm(this.outcomeFunction, this.hook, this.scale, this.clusteredResolutions);
    }
    //
    @Override
    public ResolutionScale getResolutionScale() {
        return this.scale;
    }
    //
    @Override
    public ClusteringResult cluster(FeatureMatrix aPreparedMatrix, double aResolution, BooleanSupplier anIsCancelledSupplier)
            throws CancellationException, ClusteringInputException {
        if (anIsCancelledSupplier.getAsBoolean()) {
            throw new CancellationException("Cancelled before the start.");
        }
        this.clusteredResolutions.add(aResolution);
        this.hook.accept(aResolution);
        Outcome tmpOutcome = this.outcomeFunction.apply(aResolution);
        if (tmpOutcome.isFailing()) {
            throw new ClusteringInputException("Failing at " + aResolution + ".");
        }
        int tmpRowCount = aPreparedMatrix.getRowCount();
        int tmpClusters = tmpOutcome.numberOfClusters();
        int tmpSingletons = tmpOutcome.numberOfSingletons();
        if (tmpSingletons + 2 * (tmpClusters - tmpSingletons) > tmpRowCount) {
            throw new IllegalStateException("Too few rows for the outcome " + tmpOutcome + ".");
        }
        int[] tmpLabels = new int[tmpRowCount];
        int tmpRow = 0;
        int[] tmpRepresentatives = new int[tmpClusters];
        for (int k = 0; k < tmpClusters; k++) {
            tmpRepresentatives[k] = tmpRow;
            int tmpSize = k < tmpSingletons ? 1 : 2;
            for (int i = 0; i < tmpSize; i++) {
                tmpLabels[tmpRow++] = k;
            }
        }
        //the remaining rows go to the first non-singleton cluster, or are unclustered if there is none
        int tmpRemainingLabel = tmpClusters > tmpSingletons ? tmpSingletons : ClusteringResult.UNCLUSTERED_LABEL;
        while (tmpRow < tmpRowCount) {
            tmpLabels[tmpRow++] = tmpRemainingLabel;
        }
        return ClusteringResult.create(tmpLabels, tmpClusters, tmpRepresentatives, aResolution, this.getName(),
                tmpOutcome.isCancelled() ? 1 : 3, !tmpOutcome.isCancelled(), tmpOutcome.isCancelled(), false);
    }
}
