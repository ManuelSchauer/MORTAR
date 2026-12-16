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

import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.algorithm.AbstractArt2aClustering;
import de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.util.IDisplayEnum;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Objects;
import java.util.Random;
import java.util.Set;

/**
 * Creates a training/test partitioning of the molecules of a clustering run based on its current result, so that both
 * sets cover the chemical space of the data in the same way (cluster-stratified split). The rules follow the
 * training/test split of the ART2a-Clustering-for-Java library (Art2aResult.getTrainingAndTestIndices):
 * <ul>
 *     <li>A cluster with one molecule goes completely into the training set.</li>
 *     <li>A cluster with n &ge; 2 molecules contributes round(n * training fraction) molecules to the training set,
 *     but at least one and at most n - 1, so that every such cluster is represented in both sets (see
 *     {@link #getNumberOfTrainingMolecules(int, double)}).</li>
 *     <li>Molecules that could not be clustered go into the training set, like single-molecule clusters.</li>
 * </ul>
 * Because of these rules, the actual training fraction can deviate from the requested one, especially with many small
 * clusters; it is part of the result and depends only on the cluster sizes (see {@link #countSets}).
 * <p>
 * Which molecules of a cluster go into the training set is decided by the selection mode: the molecules closest to the
 * centre of the cluster (the test set then contains the less typical molecules) or a random selection with a fixed seed.
 * The centre is the representative of the cluster, since a {@link ClusteringResult} keeps no cluster vectors, and the
 * order is the order of typicality of {@link ClusterSimilarity#sortByTypicality(int[], int)} (representative first,
 * then descending similarity to it in the space of the kernel of the run, ties by row index). The random selection
 * shuffles the members of every cluster with one random number generator, going through the clusters in the order of
 * their numbers (largest first), so the same seed gives the same split only for the same clustering; the seed is the
 * random seed setting of the ART-2A algorithm of the run, or {@value #RANDOM_SEED_DEFAULT} for another algorithm (see
 * {@link #getRandomSeed(ClusteringRun)}).
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class TrainTestSplitter {
    //<editor-fold desc="Enum SelectionMode" defaultstate="collapsed">
    /**
     * Enumeration of the ways to select the training molecules of a cluster.
     */
    public enum SelectionMode implements IDisplayEnum {
        /**
         * The molecules closest to the centre (representative) of the cluster go into the training set.
         */
        CLOSEST_TO_CLUSTER_CENTER,
        /**
         * The training molecules of every cluster are selected randomly with a fixed seed, cluster after cluster in the
         * order of the cluster numbers.
         */
        RANDOM;
        //
        /**
         * {@inheritDoc}
         */
        @Override
        public String getDisplayName() {
            return Message.get("TrainTestSplit.selectionMode." + this.name());
        }
        //
        /**
         * {@inheritDoc}
         */
        @Override
        public String getTooltipText() {
            return Message.get("TrainTestSplit.selectionMode.tooltip");
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="Record TrainTestSplit" defaultstate="collapsed">
    /**
     * Result of a training/test partitioning.
     *
     * @param trainingIndices row indices of the training molecules in the run, ascending
     * @param testIndices row indices of the test molecules in the run, ascending
     * @param requestedTrainingFraction requested fraction of training molecules
     * @param selectionMode way the training molecules of a cluster were selected
     * @param randomSeed seed of the random selection (also given for the other mode)
     */
    public record TrainTestSplit(int[] trainingIndices, int[] testIndices, double requestedTrainingFraction, SelectionMode selectionMode,
                                 long randomSeed) {
        /**
         * Returns the actual fraction of training molecules.
         *
         * @return number of training molecules divided by the number of all molecules of the split, 0 if it has none
         */
        public double getActualTrainingFraction() {
            int tmpTotal = this.trainingIndices.length + this.testIndices.length;
            return tmpTotal == 0 ? 0.0 : (double) this.trainingIndices.length / tmpTotal;
        }
        //
        /**
         * Returns whether the molecule with the given row index is in the training set.
         *
         * @param aRowIndex row index
         * @return true for training, false for test or a molecule that is in neither set
         */
        public boolean isTraining(int aRowIndex) {
            return Arrays.binarySearch(this.trainingIndices, aRowIndex) >= 0;
        }
        //
        /**
         * Returns whether the molecule with the given row index is in the test set.
         *
         * @param aRowIndex row index
         * @return true for test
         */
        public boolean isTest(int aRowIndex) {
            return Arrays.binarySearch(this.testIndices, aRowIndex) >= 0;
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Default training:test ratio.
     */
    public static final String RATIO_DEFAULT = "80:20";
    /**
     * Default selection mode.
     */
    public static final SelectionMode SELECTION_MODE_DEFAULT = SelectionMode.CLOSEST_TO_CLUSTER_CENTER;
    /**
     * Seed of the random selection for an algorithm without random seed setting (the default seed of the ART-2A
     * algorithms).
     */
    public static final long RANDOM_SEED_DEFAULT = AbstractArt2aClustering.RANDOM_SEED_DEFAULT;
    //</editor-fold>
    //
    //<editor-fold desc="Private constructor" defaultstate="collapsed">
    /**
     * Private constructor, this class only has static methods.
     */
    private TrainTestSplitter() {
        //not instantiated
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Creates the cluster-based training/test partitioning of the molecules of the given clusters of the current result
     * of the run, see the class description. If clusters are given (e.g. the ones selected in the clustering tab), the
     * molecules of the other clusters and the molecules that could not be clustered are in neither set.
     *
     * @param aSimilarity similarities of the run
     * @param aTrainingFraction requested fraction of training molecules in (0,1)
     * @param aSelectionMode way to select the training molecules of a cluster
     * @param aRandomSeed seed for {@link SelectionMode#RANDOM}
     * @param aClusterIndices indices of the clusters to partition; null or empty for all molecules
     * @return training/test partitioning
     * @throws NullPointerException if the similarity or the mode is null
     * @throws IllegalArgumentException if the fraction is not in (0,1)
     */
    public static TrainTestSplit split(ClusterSimilarity aSimilarity, double aTrainingFraction, SelectionMode aSelectionMode, long aRandomSeed,
                                       Set<Integer> aClusterIndices) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aSimilarity, "Given similarity is null.");
        Objects.requireNonNull(aSelectionMode, "Given selection mode is null.");
        TrainTestSplitter.checkFraction(aTrainingFraction);
        ClusteringResult tmpResult = aSimilarity.getRun().getResult();
        boolean tmpIsRestricted = aClusterIndices != null && !aClusterIndices.isEmpty();
        List<Integer> tmpTraining = new ArrayList<>();
        List<Integer> tmpTest = new ArrayList<>();
        if (!tmpIsRestricted) {
            //not clusterable molecules are treated like single-molecule clusters
            for (int i = 0; i < tmpResult.getRowCount(); i++) {
                if (tmpResult.getLabel(i) < 0) {
                    tmpTraining.add(i);
                }
            }
        }
        Random tmpRandom = new Random(aRandomSeed);
        for (int k = 0; k < tmpResult.getNumberOfClusters(); k++) {
            if (tmpIsRestricted && !aClusterIndices.contains(k)) {
                continue;
            }
            int[] tmpMembers = tmpResult.getMemberRows(k);
            int tmpSize = tmpMembers.length;
            if (tmpSize == 1) {
                tmpTraining.add(tmpMembers[0]);
                continue;
            }
            List<Integer> tmpOrdered = new ArrayList<>(tmpSize);
            if (aSelectionMode == SelectionMode.CLOSEST_TO_CLUSTER_CENTER) {
                for (int tmpRow : aSimilarity.sortByTypicality(tmpMembers, tmpResult.getRepresentativeRow(k))) {
                    tmpOrdered.add(tmpRow);
                }
            } else {
                for (int tmpRow : tmpMembers) {
                    tmpOrdered.add(tmpRow);
                }
                Collections.shuffle(tmpOrdered, tmpRandom);
            }
            int tmpNumberOfTraining = TrainTestSplitter.getNumberOfTrainingMolecules(tmpSize, aTrainingFraction);
            tmpTraining.addAll(tmpOrdered.subList(0, tmpNumberOfTraining));
            tmpTest.addAll(tmpOrdered.subList(tmpNumberOfTraining, tmpSize));
        }
        return new TrainTestSplit(tmpTraining.stream().mapToInt(Integer::intValue).sorted().toArray(),
                tmpTest.stream().mapToInt(Integer::intValue).sorted().toArray(), aTrainingFraction, aSelectionMode, aRandomSeed);
    }
    //
    /**
     * Returns the number of training molecules of a cluster of the given size: all of a single-molecule cluster,
     * otherwise round(size * fraction), but at least 1 and at most size - 1.
     *
     * @param aClusterSize number of molecules of the cluster, at least 1
     * @param aTrainingFraction requested fraction of training molecules in (0,1)
     * @return number of training molecules
     * @throws IllegalArgumentException if the size is smaller than 1 or the fraction is not in (0,1)
     */
    public static int getNumberOfTrainingMolecules(int aClusterSize, double aTrainingFraction) throws IllegalArgumentException {
        if (aClusterSize < 1) {
            throw new IllegalArgumentException("The cluster size must be at least 1.");
        }
        TrainTestSplitter.checkFraction(aTrainingFraction);
        if (aClusterSize == 1) {
            return 1;
        }
        return (int) Math.max(1L, Math.min(aClusterSize - 1L, Math.round(aClusterSize * aTrainingFraction)));
    }
    //
    /**
     * Returns the numbers of training and test molecules of the split of the given result without calculating it: they
     * depend only on the cluster sizes, not on the selection mode, see the class description.
     *
     * @param aResult clustering result
     * @param aTrainingFraction requested fraction of training molecules in (0,1)
     * @param aClusterIndices indices of the clusters to partition; null or empty for all molecules
     * @return array {number of training molecules, number of test molecules}
     * @throws NullPointerException if the result is null
     * @throws IllegalArgumentException if the fraction is not in (0,1)
     */
    public static int[] countSets(ClusteringResult aResult, double aTrainingFraction, Set<Integer> aClusterIndices)
            throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aResult, "Given result is null.");
        TrainTestSplitter.checkFraction(aTrainingFraction);
        boolean tmpIsRestricted = aClusterIndices != null && !aClusterIndices.isEmpty();
        int tmpTraining = tmpIsRestricted ? 0 : aResult.getNumberOfUnclusteredRows();
        int tmpTest = 0;
        for (int k = 0; k < aResult.getNumberOfClusters(); k++) {
            if (tmpIsRestricted && !aClusterIndices.contains(k)) {
                continue;
            }
            int tmpSize = aResult.getClusterSize(k);
            int tmpNumberOfTraining = TrainTestSplitter.getNumberOfTrainingMolecules(tmpSize, aTrainingFraction);
            tmpTraining += tmpNumberOfTraining;
            tmpTest += tmpSize - tmpNumberOfTraining;
        }
        return new int[] {tmpTraining, tmpTest};
    }
    //
    /**
     * Returns the seed of the random selection for the given run: the random seed setting of its ART-2A algorithm,
     * otherwise {@value #RANDOM_SEED_DEFAULT}.
     *
     * @param aRun clustering run
     * @return seed
     * @throws NullPointerException if the run is null
     */
    public static long getRandomSeed(ClusteringRun aRun) throws NullPointerException {
        IClusteringAlgorithm tmpAlgorithm = Objects.requireNonNull(aRun, "Given run is null.").getAlgorithm();
        return tmpAlgorithm instanceof AbstractArt2aClustering tmpArt2aAlgorithm
                ? tmpArt2aAlgorithm.randomSeedProperty().get() : TrainTestSplitter.RANDOM_SEED_DEFAULT;
    }
    //
    /**
     * Parses a training:test ratio: "80:20" (training:test, any non-negative numbers, "/" also accepted), "80" (percent
     * of training, a value of at least 1) or "0.8" (fraction of training); a decimal comma and a percent sign are
     * accepted.
     *
     * @param aRatio ratio text
     * @return training fraction in (0,1)
     * @throws IllegalArgumentException if the text cannot be read or the fraction is not in (0,1)
     */
    public static double parseTrainingFraction(String aRatio) throws IllegalArgumentException {
        if (aRatio == null || aRatio.isBlank()) {
            throw new IllegalArgumentException("No training/test ratio given.");
        }
        double tmpFraction;
        try {
            String tmpRatio = aRatio.trim().replace(',', '.').replace("%", "");
            if (tmpRatio.contains(":") || tmpRatio.contains("/")) {
                String[] tmpParts = tmpRatio.split("[:/]", -1);
                if (tmpParts.length != 2) {
                    throw new IllegalArgumentException("A ratio must have the form training:test, e.g. 80:20.");
                }
                double tmpTraining = Double.parseDouble(tmpParts[0].trim());
                double tmpTest = Double.parseDouble(tmpParts[1].trim());
                if (tmpTraining < 0 || tmpTest < 0 || tmpTraining + tmpTest == 0) {
                    throw new IllegalArgumentException("The parts of the ratio must not be negative or both zero.");
                }
                tmpFraction = tmpTraining / (tmpTraining + tmpTest);
            } else {
                double tmpValue = Double.parseDouble(tmpRatio);
                tmpFraction = tmpValue >= 1.0 ? tmpValue / 100.0 : tmpValue;
            }
        } catch (NumberFormatException anException) {
            throw new IllegalArgumentException("The training/test ratio could not be read: " + aRatio, anException);
        }
        if (!(tmpFraction > 0.0 && tmpFraction < 1.0)) {
            throw new IllegalArgumentException("The training fraction must be between 0 and 1 (exclusive): " + aRatio);
        }
        return tmpFraction;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Checks that the given training fraction is in (0,1).
     *
     * @param aTrainingFraction training fraction
     * @throws IllegalArgumentException if the fraction is not in (0,1)
     */
    private static void checkFraction(double aTrainingFraction) throws IllegalArgumentException {
        if (!(aTrainingFraction > 0.0 && aTrainingFraction < 1.0)) {
            throw new IllegalArgumentException("The training fraction must be in (0,1).");
        }
    }
    //</editor-fold>
}
