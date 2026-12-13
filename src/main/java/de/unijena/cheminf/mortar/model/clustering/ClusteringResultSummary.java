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

import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Objects;

/**
 * The one-line summary of a clustering result shown above the cluster table of a clustering tab, without GUI, e.g.
 * "583 molecules, 7 clusters, 2 singletons, 3 not clustered, 10 of 12 features used, ART-2A (cosine), vigilance 0.1":
 * the numbers of molecules, clusters, singletons (clusters with exactly one molecule) and molecules that could not be
 * clustered, the features used of the calculated ones, the algorithm and the resolution with its name. Counts of 1 use
 * the singular, counts of 0 are shown. A cancelled partial result gets the hint of the branch for it at the end.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ClusteringResultSummary {
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Value of the number of epochs for a result that was not cancelled.
     */
    public static final int NOT_CANCELLED = -1;
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Separator of the parts of the line.
     */
    private static final String PART_SEPARATOR = ", ";
    /**
     * Separator before the hint of a cancelled result, as in the status bar.
     */
    private static final String HINT_SEPARATOR = " - ";
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Private constructor, this class only has static methods.
     */
    private ClusteringResultSummary() {
        //not instantiated
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Returns the summary line of the given run: its molecules, the numbers of its current result, the columns of the
     * prepared matrix of the columns of the raw matrix, the algorithm and the resolution of the result.
     *
     * @param aRun clustering run
     * @return summary line
     * @throws NullPointerException if the run is null
     */
    public static String createText(ClusteringRun aRun) throws NullPointerException {
        Objects.requireNonNull(aRun, "Given run is null.");
        ClusteringResult tmpResult = aRun.getResult();
        return ClusteringResultSummary.createText(tmpResult.getRowCount(), tmpResult.getNumberOfClusters(), tmpResult.getNumberOfSingletons(),
                tmpResult.getNumberOfUnclusteredRows(), aRun.getPreparedMatrix().getColumnCount(), aRun.getRawMatrix().getColumnCount(),
                aRun.getAlgorithmDisplayName(), aRun.getResolutionScale().getParameterDisplayName(),
                aRun.getResolutionScale().formatValue(tmpResult.getResolution()),
                tmpResult.isCancelled() ? tmpResult.getNumberOfEpochs() : ClusteringResultSummary.NOT_CANCELLED);
    }
    //
    /**
     * Returns the summary line of the given numbers, see the class description.
     *
     * @param aNumberOfMolecules number of molecules of the clustering
     * @param aNumberOfClusters number of clusters
     * @param aNumberOfSingletons number of clusters with exactly one molecule
     * @param aNumberOfUnclusteredMolecules number of molecules that could not be clustered
     * @param aNumberOfUsedFeatures number of feature columns used by the clustering
     * @param aNumberOfCalculatedFeatures number of calculated feature columns
     * @param anAlgorithmDisplayName display name of the algorithm, e.g. "ART-2A (cosine)"
     * @param aResolutionDisplayName display name of the resolution parameter, e.g. "Vigilance"; written with a lower-case
     *                               first letter unless it starts with an abbreviation
     * @param aResolutionText formatted value of the resolution, e.g. "0.1"
     * @param aNumberOfEpochsOfCancelledResult number of completed epochs of a cancelled result, or
     *                                         {@link #NOT_CANCELLED}
     * @return summary line
     * @throws NullPointerException if a text is null
     */
    public static String createText(int aNumberOfMolecules, int aNumberOfClusters, int aNumberOfSingletons, int aNumberOfUnclusteredMolecules,
                                    int aNumberOfUsedFeatures, int aNumberOfCalculatedFeatures, String anAlgorithmDisplayName,
                                    String aResolutionDisplayName, String aResolutionText, int aNumberOfEpochsOfCancelledResult)
            throws NullPointerException {
        Objects.requireNonNull(anAlgorithmDisplayName, "Given algorithm display name is null.");
        Objects.requireNonNull(aResolutionDisplayName, "Given resolution display name is null.");
        Objects.requireNonNull(aResolutionText, "Given resolution text is null.");
        List<String> tmpParts = new ArrayList<>(7);
        tmpParts.add(ClusteringResultSummary.formatCount("ClusteringResultSummary.molecules", aNumberOfMolecules));
        tmpParts.add(ClusteringResultSummary.formatCount("ClusteringResultSummary.clusters", aNumberOfClusters));
        tmpParts.add(ClusteringResultSummary.formatCount("ClusteringResultSummary.singletons", aNumberOfSingletons));
        tmpParts.add(String.format(Message.get("ClusteringResultSummary.unclustered"), aNumberOfUnclusteredMolecules));
        tmpParts.add(String.format(Message.get(aNumberOfCalculatedFeatures == 1 ? "ClusteringResultSummary.features.one"
                : "ClusteringResultSummary.features.other"), aNumberOfUsedFeatures, aNumberOfCalculatedFeatures));
        tmpParts.add(anAlgorithmDisplayName);
        tmpParts.add(ClusteringResultSummary.toLowerCaseName(aResolutionDisplayName) + " " + aResolutionText);
        String tmpText = String.join(ClusteringResultSummary.PART_SEPARATOR, tmpParts);
        if (aNumberOfEpochsOfCancelledResult != ClusteringResultSummary.NOT_CANCELLED) {
            tmpText = tmpText + ClusteringResultSummary.HINT_SEPARATOR
                    + String.format(Message.get("ClusteringViewController.hint.cancelled"), aNumberOfEpochsOfCancelledResult);
        }
        return tmpText;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Formats a count with the singular message (key + ".one") for 1 and the plural message (key + ".other") otherwise.
     *
     * @param aKeyPrefix key of the messages without suffix
     * @param aCount count
     * @return text
     */
    private static String formatCount(String aKeyPrefix, int aCount) {
        return String.format(Message.get(aKeyPrefix + (aCount == 1 ? ".one" : ".other")), aCount);
    }
    //
    /**
     * Returns the given name with a lower-case first letter, e.g. "vigilance" for "Vigilance"; a name that starts with
     * an abbreviation (two upper-case letters, e.g. "DBSCAN epsilon") is returned unchanged.
     *
     * @param aName name
     * @return name in the running text
     */
    private static String toLowerCaseName(String aName) {
        if (aName.length() >= 2 && Character.isUpperCase(aName.charAt(0)) && Character.isUpperCase(aName.charAt(1))) {
            return aName;
        }
        return aName.isEmpty() ? aName : aName.substring(0, 1).toLowerCase(Locale.ROOT) + aName.substring(1);
    }
    //</editor-fold>
}
