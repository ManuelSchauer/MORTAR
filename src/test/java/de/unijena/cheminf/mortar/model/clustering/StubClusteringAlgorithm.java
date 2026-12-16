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
import java.util.List;
import java.util.Map;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;

/**
 * Clustering algorithm for tests of the steps and the task: the number of clusters at a resolution 0.1, 0.2, ..., 0.9
 * is given, row i gets the label i modulo that number. Optionally, the clustering at one resolution behaves as if it
 * was cancelled after an epoch and returns a result marked as cancelled. Every clustering is recorded.
 *
 * @author Manuel Schauer
 */
public class StubClusteringAlgorithm implements IClusteringAlgorithm {
    /**
     * Number of clusters at the steps 0.1 to 0.9.
     */
    private final int[] numberOfClustersAtStep;
    /**
     * Index of the step at which the clustering returns a cancelled result, -1 for none.
     */
    private final int cancelledStepIndex;
    /**
     * Resolutions of the clusterings, shared by the copies.
     */
    private final List<Double> clusteredResolutions;
    //
    /**
     * Constructor.
     *
     * @param aNumberOfClustersAtStep number of clusters at the steps 0.1 to 0.9 (nine values)
     * @param aCancelledStepIndex index of the step at which the clustering returns a cancelled result, -1 for none
     */
    public StubClusteringAlgorithm(int[] aNumberOfClustersAtStep, int aCancelledStepIndex) {
        this(aNumberOfClustersAtStep, aCancelledStepIndex, new ArrayList<>());
    }
    //
    /**
     * Constructor with the list of recorded resolutions.
     *
     * @param aNumberOfClustersAtStep number of clusters at the steps
     * @param aCancelledStepIndex index of the cancelled step, -1 for none
     * @param aClusteredResolutionList list of recorded resolutions
     */
    private StubClusteringAlgorithm(int[] aNumberOfClustersAtStep, int aCancelledStepIndex, List<Double> aClusteredResolutionList) {
        this.numberOfClustersAtStep = aNumberOfClustersAtStep.clone();
        this.cancelledStepIndex = aCancelledStepIndex;
        this.clusteredResolutions = aClusteredResolutionList;
    }
    //
    /**
     * Returns the resolutions of all clusterings of this algorithm and its copies, in order.
     *
     * @return resolutions
     */
    public List<Double> getClusteredResolutions() {
        return this.clusteredResolutions;
    }
    //
    @Override
    public String getName() {
        return "STUB";
    }
    //
    @Override
    public String getDisplayName() {
        return "Stub";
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
        return new StubClusteringAlgorithm(this.numberOfClustersAtStep, this.cancelledStepIndex, this.clusteredResolutions);
    }
    //
    @Override
    public ResolutionScale getResolutionScale() {
        return new ResolutionScale("Parameter", "Tooltip", "0.1", "0.9", "0.1", "0.1", 0.0, false, 1.0, false, true);
    }
    //
    @Override
    public ClusteringResult cluster(FeatureMatrix aPreparedMatrix, double aResolution, BooleanSupplier anIsCancelledSupplier)
            throws CancellationException {
        if (anIsCancelledSupplier.getAsBoolean()) {
            throw new CancellationException("Cancelled before the start.");
        }
        this.clusteredResolutions.add(aResolution);
        int tmpStepIndex = (int) Math.round(aResolution * 10.0) - 1;
        int tmpNumberOfClusters = this.numberOfClustersAtStep[tmpStepIndex];
        int[] tmpLabels = new int[aPreparedMatrix.getRowCount()];
        for (int i = 0; i < tmpLabels.length; i++) {
            tmpLabels[i] = i % tmpNumberOfClusters;
        }
        int[] tmpRepresentatives = new int[tmpNumberOfClusters];
        for (int k = 0; k < tmpNumberOfClusters; k++) {
            tmpRepresentatives[k] = k;
        }
        boolean tmpIsCancelled = tmpStepIndex == this.cancelledStepIndex;
        return ClusteringResult.create(tmpLabels, tmpNumberOfClusters, tmpRepresentatives, aResolution, this.getName(),
                tmpIsCancelled ? 1 : 3, !tmpIsCancelled, tmpIsCancelled, false);
    }
}
