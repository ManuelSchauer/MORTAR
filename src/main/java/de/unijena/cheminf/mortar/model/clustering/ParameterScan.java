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
import de.unijena.cheminf.mortar.model.clustering.algorithm.ResolutionScale;
import de.unijena.cheminf.mortar.model.io.CsvTableWriter;

import java.math.BigDecimal;
import java.math.RoundingMode;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Objects;
import java.util.concurrent.CancellationException;
import java.util.concurrent.atomic.AtomicReference;
import java.util.function.BooleanSupplier;
import java.util.function.Consumer;
import java.util.function.DoubleConsumer;
import java.util.stream.IntStream;

/**
 * Parameter scan of a {@link ClusteringRun}: the prepared feature matrix of the run is clustered again for a series of
 * values of the resolution parameter of its algorithm (e.g. the vigilance of ART-2A), with all other settings of the
 * run kept, so that the user can choose a resolution. Two methods, both independent of the algorithm (they only use its
 * {@link ResolutionScale}) and without quality measures:
 * <ul>
 *     <li><b>Range scan</b> ({@link #scanRange}): one clustering per value from a start to an end with a step size (see
 *     {@link #getRangeValues}), with the number of clusters, singletons, the largest cluster and so on per value.</li>
 *     <li><b>Target search</b> ({@link #searchForNumberOfClusters}): the resolution whose clustering has a wanted number
 *     of clusters is searched by bisection on a grid over the allowed range of the parameter.</li>
 * </ul>
 * Every entry keeps the complete {@link ClusteringResult}, so that a chosen entry can be applied to the run with
 * {@link ClusteringRun#withResult(ClusteringResult)} without clustering again.
 * <p>
 * The values of a range scan (and the two ends of a target search) are clustered at the same time in a parallel
 * stream: although ART-2A already searches the winner cluster in parallel, a measurement of nine values on the tutorial
 * data set (583 molecules) and a data set of 2252 natural products gave a parallel scan 3 to 15 times faster than a
 * sequential one, with identical results. Every clustering is independent of the others, so the results do not depend on
 * the order in which the clusterings finish: the entries of a result are in the order of the values (range scan) or of
 * the evaluation (target search). The entry listener, however, receives every entry as soon as its clustering is
 * finished, i.e. in the order of completion, so that a consumer can show finished entries at once (sorted by itself,
 * e.g. by the resolution). The listeners are called from the threads of the calculation, one call at a time.
 * <p>
 * The clusterings are evaluated with {@link ClusteringRun#getOrCluster(double, BooleanSupplier)}: a result the run
 * keeps (at a step of its scale, e.g. from "Finer") is taken without clustering again, and a new complete result at a
 * step is kept for the steps "Finer" and "Coarser".
 * <p>
 * Cancellation: the cancellation supplier is queried before every clustering and passed to the algorithm, which can
 * stop after an epoch. A cancellation ends the method after the running clusterings; the entries evaluated so far are
 * returned in a result marked as cancelled (with a parallel range scan, these are not necessarily the first values).
 * The result of a clustering that was itself cancelled before its end is not added as an entry. No
 * {@link CancellationException} is thrown, even if nothing was evaluated. The supplier is queried from several threads,
 * so it must not depend on the calling thread (e.g. on its interruption status).
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ParameterScan {
    //<editor-fold desc="Record ScanEntry" defaultstate="collapsed">
    /**
     * Clustering of the prepared matrix of a run at one value of the resolution parameter.
     *
     * @param resolution value of the resolution parameter
     * @param numberOfClusters number of clusters
     * @param numberOfSingletons number of clusters with exactly one molecule
     * @param largestClusterSize size of the largest cluster, 0 if there is no cluster
     * @param largestClusterShare share of the clustered molecules in the largest cluster (as in the clustering tab), 0
     *                            if there is no cluster
     * @param numberOfUnclusteredRows number of molecules that could not be clustered
     * @param numberOfEpochs number of epochs or iterations of the clustering
     * @param isConverged true if the clustering converged
     * @param isClusterLimitReached true if the maximum number of clusters of the algorithm was reached
     * @param result complete clustering result, e.g. to apply it to the run
     */
    public record ScanEntry(double resolution, int numberOfClusters, int numberOfSingletons, int largestClusterSize,
                            double largestClusterShare, int numberOfUnclusteredRows, int numberOfEpochs, boolean isConverged,
                            boolean isClusterLimitReached, ClusteringResult result) {
        /**
         * Constructor, checks that the result is given.
         *
         * @param resolution value of the resolution parameter
         * @param numberOfClusters number of clusters
         * @param numberOfSingletons number of clusters with exactly one molecule
         * @param largestClusterSize size of the largest cluster
         * @param largestClusterShare share of the clustered molecules in the largest cluster
         * @param numberOfUnclusteredRows number of molecules that could not be clustered
         * @param numberOfEpochs number of epochs or iterations
         * @param isConverged true if converged
         * @param isClusterLimitReached true if the maximum number of clusters was reached
         * @param result complete clustering result
         * @throws NullPointerException if the result is null
         */
        public ScanEntry {
            Objects.requireNonNull(result, "Given result is null.");
        }
        //
        /**
         * Creates the entry of the given clustering result.
         *
         * @param aResult clustering result
         * @return entry
         * @throws NullPointerException if the result is null
         */
        public static ScanEntry of(ClusteringResult aResult) throws NullPointerException {
            Objects.requireNonNull(aResult, "Given result is null.");
            boolean tmpHasClusters = aResult.getNumberOfClusters() > 0;
            //the clusters are numbered by size, cluster 0 is the largest
            return new ScanEntry(aResult.getResolution(), aResult.getNumberOfClusters(), aResult.getNumberOfSingletons(),
                    tmpHasClusters ? aResult.getClusterSize(0) : 0, tmpHasClusters ? aResult.getClusterShare(0) : 0.0,
                    aResult.getNumberOfUnclusteredRows(), aResult.getNumberOfEpochs(), aResult.isConverged(),
                    aResult.isClusterLimitReached(), aResult);
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="Record RangeScanResult" defaultstate="collapsed">
    /**
     * Result of a range scan.
     *
     * @param values requested values of the resolution parameter in the order of the scan; unmodifiable
     * @param entries entries of the evaluated values in the order of the values; all values if the scan was not
     *                cancelled, otherwise the values evaluated before the cancellation; unmodifiable
     * @param isCancelled true if the scan was cancelled
     */
    public record RangeScanResult(List<Double> values, List<ScanEntry> entries, boolean isCancelled) {
        /**
         * Constructor, copies the lists.
         *
         * @param values requested values
         * @param entries evaluated entries
         * @param isCancelled true if cancelled
         * @throws NullPointerException if a list or an element is null
         */
        public RangeScanResult {
            values = List.copyOf(values);
            entries = List.copyOf(entries);
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="Record TargetSearchResult" defaultstate="collapsed">
    /**
     * Result of a target search.
     *
     * @param targetNumberOfClusters wanted number of clusters
     * @param entries entries of all clusterings of the search in the order of evaluation; unmodifiable
     * @param bestEntry entry whose number of clusters is closest to the target (see
     *                  {@link ParameterScan#searchForNumberOfClusters}); null only if the search was cancelled before
     *                  the first clustering was finished
     * @param isCancelled true if the search was cancelled
     */
    public record TargetSearchResult(int targetNumberOfClusters, List<ScanEntry> entries, ScanEntry bestEntry, boolean isCancelled) {
        /**
         * Constructor, copies the list.
         *
         * @param targetNumberOfClusters wanted number of clusters
         * @param entries evaluated entries
         * @param bestEntry best entry, null if there is no entry
         * @param isCancelled true if cancelled
         * @throws NullPointerException if the list or an element is null
         * @throws IllegalArgumentException if there are entries but no best entry or vice versa
         */
        public TargetSearchResult {
            entries = List.copyOf(entries);
            if (entries.isEmpty() != (bestEntry == null)) {
                throw new IllegalArgumentException("A best entry is required if and only if there are entries.");
            }
        }
        //
        /**
         * Returns whether the best entry has exactly the wanted number of clusters.
         *
         * @return true if the target was hit exactly; false if not or if there is no entry
         */
        public boolean isExact() {
            return this.bestEntry != null && this.bestEntry.numberOfClusters() == this.targetNumberOfClusters;
        }
        //
        /**
         * Returns the entries in ascending order of the resolution value, e.g. for a table.
         *
         * @return unmodifiable list of entries
         */
        public List<ScanEntry> getEntriesByResolution() {
            return this.entries.stream().sorted(Comparator.comparingDouble(ScanEntry::resolution)).toList();
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Maximum number of values of a range scan.
     */
    public static final int MAXIMUM_NUMBER_OF_RANGE_VALUES = 1000;
    //</editor-fold>
    //
    //<editor-fold desc="Private constructor" defaultstate="collapsed">
    /**
     * Private parameter-less constructor.
     * Introduced because javadoc build complained about classes without declared default constructor.
     */
    private ParameterScan() {
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Returns the values of the default range of the given scale: from its scan start to its scan end with its step
     * size, the steps of the scale (for the cosine ART-2A 0.1, 0.2, ..., 0.9, for the Euclidean ART-2A 0.90, 0.91, ...,
     * 0.99).
     *
     * @param aScale resolution scale
     * @return values in ascending order, unmodifiable
     * @throws NullPointerException if the scale is null
     */
    public static List<Double> getDefaultRangeValues(ResolutionScale aScale) throws NullPointerException {
        Objects.requireNonNull(aScale, "Given scale is null.");
        return ParameterScan.getRangeValues(aScale, aScale.getScanStart(), aScale.getScanEnd(), aScale.getStepSize());
    }
    //
    /**
     * Returns the values of a range scan from the given start to the given end with the given step size: start,
     * start + step, start + 2 * step, ... up to the end; the end is included if it is reached exactly. The values are
     * calculated with the decimal values of the parameters (see {@link BigDecimal#valueOf(double)}), so there is no
     * drift: 0.1 to 0.9 in steps of 0.1 gives exactly the doubles 0.1, 0.2, 0.3 (not 0.30000000000000004), ..., 0.9.
     *
     * @param aScale resolution scale whose bounds the start and the end must keep
     * @param aStart first value
     * @param anEnd last value, not smaller than the start
     * @param aStepSize step size, greater than 0
     * @return values in ascending order, at most {@link #MAXIMUM_NUMBER_OF_RANGE_VALUES}, unmodifiable
     * @throws NullPointerException if the scale is null
     * @throws IllegalArgumentException with a message for the user if the start or the end is not a valid value of the
     *                                  scale, the end is smaller than the start, the step size is not greater than 0 or
     *                                  the range gives more than {@link #MAXIMUM_NUMBER_OF_RANGE_VALUES} values
     */
    public static List<Double> getRangeValues(ResolutionScale aScale, double aStart, double anEnd, double aStepSize)
            throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aScale, "Given scale is null.");
        if (!aScale.isValidValue(aStart) || !aScale.isValidValue(anEnd) || anEnd < aStart) {
            throw new IllegalArgumentException(String.format(Message.get("ParameterScan.invalidRange.text"),
                    aScale.getParameterDisplayName(), ParameterScan.formatAllowedRange(aScale)));
        }
        if (!(aStepSize > 0.0) || !Double.isFinite(aStepSize)) {
            throw new IllegalArgumentException(Message.get("ParameterScan.invalidStepSize.text"));
        }
        BigDecimal tmpStart = BigDecimal.valueOf(aStart);
        BigDecimal tmpStepSize = BigDecimal.valueOf(aStepSize);
        BigDecimal tmpNumberOfValues = BigDecimal.valueOf(anEnd).subtract(tmpStart).divide(tmpStepSize, 0, RoundingMode.FLOOR)
                .add(BigDecimal.ONE);
        if (tmpNumberOfValues.compareTo(BigDecimal.valueOf(ParameterScan.MAXIMUM_NUMBER_OF_RANGE_VALUES)) > 0) {
            throw new IllegalArgumentException(String.format(Message.get("ParameterScan.tooManyValues.text"),
                    tmpNumberOfValues.toPlainString(), ParameterScan.MAXIMUM_NUMBER_OF_RANGE_VALUES));
        }
        int tmpCount = tmpNumberOfValues.intValueExact();
        List<Double> tmpValues = new ArrayList<>(tmpCount);
        for (int i = 0; i < tmpCount; i++) {
            tmpValues.add(tmpStart.add(tmpStepSize.multiply(BigDecimal.valueOf(i))).doubleValue());
        }
        return List.copyOf(tmpValues);
    }
    //
    /**
     * Returns the grid of the target search for the given scale in ascending order, which the scale defines (see
     * {@link ResolutionScale#getSearchGrid()}): for the cosine ART-2A 0.01, 0.02, ..., 0.99 over the whole allowed range,
     * for the Euclidean ART-2A 0.85, 0.8505, ..., 0.995 around the range in which its number of clusters changes.
     *
     * @param aScale resolution scale
     * @return grid points in ascending order, at least one, unmodifiable
     * @throws NullPointerException if the scale is null
     */
    public static List<Double> getSearchGrid(ResolutionScale aScale) throws NullPointerException {
        Objects.requireNonNull(aScale, "Given scale is null.");
        return aScale.getSearchGrid();
    }
    //
    /**
     * Returns the maximum number of clusterings of a target search with the given scale: the two ends of the grid and
     * the bisection of the grid points between them (9 for the cosine ART-2A, 11 for the Euclidean ART-2A).
     *
     * @param aScale resolution scale
     * @return maximum number of clusterings
     * @throws NullPointerException if the scale is null
     */
    public static int getMaximumNumberOfSearchClusterings(ResolutionScale aScale) throws NullPointerException {
        int tmpNumberOfGridPoints = ParameterScan.getSearchGrid(aScale).size();
        if (tmpNumberOfGridPoints <= 2) {
            return tmpNumberOfGridPoints;
        }
        //the bisection halves the distance between the bounds until it is 1
        int tmpBisectionSteps = 0;
        for (int tmpDistance = tmpNumberOfGridPoints - 1; tmpDistance > 1; tmpDistance = (tmpDistance + 1) / 2) {
            tmpBisectionSteps++;
        }
        return 2 + tmpBisectionSteps;
    }
    //
    /**
     * Range scan: clusters the prepared matrix of the given run once for every given value, the values at the same
     * time, see the class description. The run is not changed.
     *
     * @param aRun clustering run
     * @param aValueList values of the resolution parameter, at least one, each valid for the scale of the run (e.g. from
     *                   {@link #getRangeValues})
     * @param anIsCancelledSupplier returns true if the scan is to be cancelled; queried from several threads
     * @param anEntryListener receives every finished entry as soon as it is finished (order of completion), from a
     *                        thread of the calculation; may be null
     * @param aProgressListener receives the fraction of the values done so far, from a thread of the calculation; may be
     *                          null
     * @return result with one entry per evaluated value, in the order of the values
     * @throws NullPointerException if the run, the value list, a value or the supplier is null
     * @throws IllegalArgumentException if no value is given or a value is not valid for the scale of the run
     * @throws ClusteringInputException if the algorithm cannot cluster the prepared matrix
     * @throws Exception if a clustering fails for another reason
     */
    public static RangeScanResult scanRange(ClusteringRun aRun, List<Double> aValueList, BooleanSupplier anIsCancelledSupplier,
                                            Consumer<ScanEntry> anEntryListener, DoubleConsumer aProgressListener)
            throws NullPointerException, IllegalArgumentException, ClusteringInputException, Exception {
        Objects.requireNonNull(aRun, "Given run is null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        List<Double> tmpValues = ParameterScan.checkValues(aRun.getResolutionScale(), aValueList);
        Evaluator tmpEvaluator = new Evaluator(aRun, anIsCancelledSupplier, anEntryListener, aProgressListener, tmpValues.size());
        tmpEvaluator.evaluateInParallel(tmpValues);
        return new RangeScanResult(tmpValues, tmpEvaluator.getEntries(), tmpEvaluator.isCancelled());
    }
    //
    /**
     * Target search: searches the resolution whose clustering has the given number of clusters, with the strategy of
     * the previous MORTAR clustering, generalised to any resolution scale. The grid points of {@link #getSearchGrid}
     * are ordered from the coarse end (fewest clusters) to the fine end (see
     * {@link ResolutionScale#isFinerAtHigherValues()}); for the cosine ART-2A, this is 0.01 to 0.99.
     * <ol>
     *     <li>Both ends are clustered at the same time (the coarse end is recorded first). If the target is not above the
     *     number of clusters of the coarse end or not below the one of the fine end, the search ends.</li>
     *     <li>Bisection: the lower bound (fewer clusters than the target) and the upper bound (more clusters) start at
     *     the two ends; the grid point in the middle between them is clustered and becomes the bound on its side, until a
     *     clustering hits the target exactly or no grid point lies between the bounds.</li>
     * </ol>
     * The number of clusters is not strictly monotone in the resolution (ART-2A), so the bisection can miss a resolution
     * with the target, and the best entry is chosen among all clusterings of the search, not only the last one: the
     * smallest deviation from the target, then the fewest singletons, then the resolution closer to the fine end. (The
     * previous MORTAR clustering decided the last tie by the higher mean similarity of the molecules to their cluster
     * vector, a quality measure that is not calculated here; it tends to rise with the resolution, so the finer clustering is
     * its closest substitute.) At most {@link #getMaximumNumberOfSearchClusterings} clusterings are performed. The run
     * is not changed.
     *
     * @param aRun clustering run
     * @param aTargetNumberOfClusters wanted number of clusters, at least 1
     * @param anIsCancelledSupplier returns true if the search is to be cancelled; queried from several threads
     * @param anEntryListener receives every finished entry as soon as it is finished (the two ends of the grid in the
     *                        order of completion), from a thread of the calculation; may be null
     * @param aProgressListener receives the fraction of the maximum number of clusterings done so far, and 1 at the end,
     *                          from a thread of the calculation; may be null
     * @return result with the entries in the order of evaluation and the best entry
     * @throws NullPointerException if the run or the supplier is null
     * @throws IllegalArgumentException if the target is smaller than 1
     * @throws ClusteringInputException if the algorithm cannot cluster the prepared matrix
     * @throws Exception if a clustering fails for another reason
     */
    public static TargetSearchResult searchForNumberOfClusters(ClusteringRun aRun, int aTargetNumberOfClusters,
                                                               BooleanSupplier anIsCancelledSupplier, Consumer<ScanEntry> anEntryListener,
                                                               DoubleConsumer aProgressListener)
            throws NullPointerException, IllegalArgumentException, ClusteringInputException, Exception {
        Objects.requireNonNull(aRun, "Given run is null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        ParameterScan.checkTarget(aTargetNumberOfClusters);
        ResolutionScale tmpScale = aRun.getResolutionScale();
        List<Double> tmpGrid = ParameterScan.getSearchGrid(tmpScale);
        //grid in the order from the coarse to the fine end
        List<Double> tmpCoarseToFine = tmpScale.isFinerAtHigherValues() ? tmpGrid : tmpGrid.reversed();
        Evaluator tmpEvaluator = new Evaluator(aRun, anIsCancelledSupplier, anEntryListener, aProgressListener,
                ParameterScan.getMaximumNumberOfSearchClusterings(tmpScale));
        ParameterScan.bisect(tmpCoarseToFine, aTargetNumberOfClusters, tmpEvaluator);
        List<ScanEntry> tmpEntries = tmpEvaluator.getEntries();
        Comparator<ScanEntry> tmpFinerFirst = tmpScale.isFinerAtHigherValues()
                ? Comparator.comparingDouble(ScanEntry::resolution).reversed()
                : Comparator.comparingDouble(ScanEntry::resolution);
        ScanEntry tmpBest = tmpEntries.stream().min(Comparator
                .comparingInt((ScanEntry anEntry) -> Math.abs(anEntry.numberOfClusters() - aTargetNumberOfClusters))
                .thenComparingInt(ScanEntry::numberOfSingletons)
                .thenComparing(tmpFinerFirst)).orElse(null);
        if (!tmpEvaluator.isCancelled()) {
            tmpEvaluator.reportProgress(1.0);
        }
        return new TargetSearchResult(aTargetNumberOfClusters, tmpEntries, tmpBest, tmpEvaluator.isCancelled());
    }
    //
    /**
     * Returns the header of the table of scan entries in the GUI: the display name of the parameter, the number of
     * clusters, singletons, the size and share of the largest cluster, the number of unclustered molecules, epochs,
     * converged and cluster limit reached.
     *
     * @param aScale resolution scale of the scanned run
     * @return unmodifiable list of column names
     * @throws NullPointerException if the scale is null
     */
    public static List<String> getTableHeader(ResolutionScale aScale) throws NullPointerException {
        Objects.requireNonNull(aScale, "Given scale is null.");
        return List.of(aScale.getParameterDisplayName(),
                Message.get("ParameterScan.column.numberOfClusters"),
                Message.get("ParameterScan.column.numberOfSingletons"),
                Message.get("ParameterScan.column.largestClusterSize"),
                Message.get("ParameterScan.column.largestClusterShare"),
                Message.get("ParameterScan.column.numberOfUnclusteredMolecules"),
                Message.get("ParameterScan.column.numberOfEpochs"),
                Message.get("ParameterScan.column.isConverged"),
                Message.get("ParameterScan.column.isClusterLimitReached"));
    }
    //
    /**
     * Returns the header of the CSV export of scan entries with {@link de.unijena.cheminf.mortar.model.io.CsvTableWriter}:
     * the columns of {@link #getTableHeader}, the share of the largest cluster marked "(%)", as in the other CSV
     * exports of the clustering.
     *
     * @param aScale resolution scale of the scanned run
     * @return unmodifiable list of column names
     * @throws NullPointerException if the scale is null
     */
    public static List<String> getCsvHeader(ResolutionScale aScale) throws NullPointerException {
        List<String> tmpHeader = new ArrayList<>(ParameterScan.getTableHeader(aScale));
        tmpHeader.set(4, Message.get("ParameterScan.csvColumn.largestClusterShare"));
        return List.copyOf(tmpHeader);
    }
    //
    /**
     * Returns the row of the given entry in the CSV export of {@link #getCsvHeader}, with the rules of the CSV exports
     * of the clustering: the resolution formatted with the scale (e.g. "0.3"), the counts as integers, the share of the
     * largest cluster in percent (between 0 and 100, with all digits) and the flags as "yes" or "no", as the table shows
     * them.
     *
     * @param aScale resolution scale of the scanned run
     * @param anEntry scan entry
     * @return unmodifiable list of cells
     * @throws NullPointerException if a parameter is null
     */
    public static List<Object> getCsvRow(ResolutionScale aScale, ScanEntry anEntry) throws NullPointerException {
        Objects.requireNonNull(aScale, "Given scale is null.");
        Objects.requireNonNull(anEntry, "Given entry is null.");
        return List.of(aScale.formatValue(anEntry.resolution()), anEntry.numberOfClusters(), anEntry.numberOfSingletons(),
                anEntry.largestClusterSize(), CsvTableWriter.formatPercentage(100.0 * anEntry.largestClusterShare()), anEntry.numberOfUnclusteredRows(),
                anEntry.numberOfEpochs(), ParameterScan.formatFlag(anEntry.isConverged()),
                ParameterScan.formatFlag(anEntry.isClusterLimitReached()));
    }
    //
    /**
     * Returns the rows of the given entries in the CSV export of {@link #getCsvHeader}, see {@link #getCsvRow}.
     *
     * @param aScale resolution scale of the scanned run
     * @param anEntryList scan entries in the order of the rows
     * @return unmodifiable list of rows
     * @throws NullPointerException if a parameter or an entry is null
     */
    public static List<List<Object>> getCsvRows(ResolutionScale aScale, List<ScanEntry> anEntryList) throws NullPointerException {
        Objects.requireNonNull(anEntryList, "Given entry list is null.");
        List<List<Object>> tmpRows = new ArrayList<>(anEntryList.size());
        for (ScanEntry tmpEntry : anEntryList) {
            tmpRows.add(ParameterScan.getCsvRow(aScale, tmpEntry));
        }
        return List.copyOf(tmpRows);
    }
    //
    /**
     * Returns the text of a flag of a scan entry as the table and the CSV export show it, "yes" or "no".
     *
     * @param aFlag flag
     * @return text
     */
    public static String formatFlag(boolean aFlag) {
        return Message.get(aFlag ? "ParameterScanView.yes" : "ParameterScanView.no");
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private static methods" defaultstate="collapsed">
    /**
     * Checks the values of a range scan.
     *
     * @param aScale resolution scale
     * @param aValueList values
     * @return unmodifiable copy of the values
     * @throws NullPointerException if the list or a value is null
     * @throws IllegalArgumentException if no value is given or a value is not valid for the scale
     */
    static List<Double> checkValues(ResolutionScale aScale, List<Double> aValueList) throws NullPointerException, IllegalArgumentException {
        List<Double> tmpValues = List.copyOf(Objects.requireNonNull(aValueList, "Given value list is null."));
        if (tmpValues.isEmpty()) {
            throw new IllegalArgumentException("No values to scan.");
        }
        for (double tmpValue : tmpValues) {
            if (!aScale.isValidValue(tmpValue)) {
                throw new IllegalArgumentException(String.format(Message.get("ParameterScan.invalidValue.text"),
                        aScale.formatValue(tmpValue), aScale.getParameterDisplayName(), ParameterScan.formatAllowedRange(aScale)));
            }
        }
        return tmpValues;
    }
    //
    /**
     * Checks the target number of clusters of a target search.
     *
     * @param aTargetNumberOfClusters wanted number of clusters
     * @throws IllegalArgumentException with a message for the user if the target is smaller than 1
     */
    static void checkTarget(int aTargetNumberOfClusters) throws IllegalArgumentException {
        if (aTargetNumberOfClusters < 1) {
            throw new IllegalArgumentException(Message.get("ParameterScan.invalidTarget.text"));
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Clusters the prepared matrix of the run with the given value unless the scan is cancelled; a result the run keeps
     * is taken, see {@link ClusteringRun#getOrCluster(double, BooleanSupplier)}.
     *
     * @param aRun clustering run
     * @param aValue value of the resolution parameter
     * @param anIsCancelledSupplier returns true if the clustering is to be cancelled
     * @return entry, or null if the clustering was cancelled before or during the clustering
     * @throws Exception if the clustering fails
     */
    private static ScanEntry clusterOrNull(ClusteringRun aRun, double aValue, BooleanSupplier anIsCancelledSupplier) throws Exception {
        if (anIsCancelledSupplier.getAsBoolean()) {
            return null;
        }
        ClusteringResult tmpResult;
        try {
            tmpResult = aRun.getOrCluster(aValue, anIsCancelledSupplier);
        } catch (CancellationException anException) {
            return null;
        }
        //the partial result of a clustering that was cancelled after an epoch is not a regular entry
        return tmpResult.isCancelled() ? null : ScanEntry.of(tmpResult);
    }
    //
    /**
     * Performs the steps of the target search on the given grid, see {@link #searchForNumberOfClusters}; a cancellation
     * is recorded in the evaluator.
     *
     * @param aCoarseToFineGrid grid points from the coarse to the fine end, at least one
     * @param aTargetNumberOfClusters wanted number of clusters
     * @param anEvaluator clusters the grid points and records their entries
     * @throws Exception if a clustering fails
     */
    private static void bisect(List<Double> aCoarseToFineGrid, int aTargetNumberOfClusters, Evaluator anEvaluator) throws Exception {
        int tmpLower = 0;
        int tmpUpper = aCoarseToFineGrid.size() - 1;
        if (tmpUpper == tmpLower) {
            anEvaluator.evaluate(aCoarseToFineGrid.get(tmpLower));
            return;
        }
        //both ends at the same time; if the target is not above the number of clusters of the coarse end or not below
        // the one of the fine end, the search ends there
        ScanEntry[] tmpEnds = anEvaluator.evaluateInParallel(List.of(aCoarseToFineGrid.get(tmpLower), aCoarseToFineGrid.get(tmpUpper)));
        if (tmpEnds[0] == null || tmpEnds[1] == null
                || tmpEnds[0].numberOfClusters() >= aTargetNumberOfClusters || tmpEnds[1].numberOfClusters() <= aTargetNumberOfClusters) {
            return;
        }
        //bisection: the lower bound has fewer, the upper bound more clusters than the target
        while (tmpUpper - tmpLower > 1) {
            int tmpMiddle = (tmpLower + tmpUpper) / 2;
            ScanEntry tmpEntry = anEvaluator.evaluate(aCoarseToFineGrid.get(tmpMiddle));
            if (tmpEntry == null || tmpEntry.numberOfClusters() == aTargetNumberOfClusters) {
                return;
            } else if (tmpEntry.numberOfClusters() < aTargetNumberOfClusters) {
                tmpLower = tmpMiddle;
            } else {
                tmpUpper = tmpMiddle;
            }
        }
    }
    //
    /**
     * Formats the allowed range of the parameter of the given scale as interval, e.g. "(0, 1)".
     *
     * @param aScale resolution scale
     * @return formatted interval
     */
    private static String formatAllowedRange(ResolutionScale aScale) {
        return (aScale.isMinimumInclusive() ? "[" : "(") + aScale.formatValue(aScale.getMinimum()) + ", "
                + aScale.formatValue(aScale.getMaximum()) + (aScale.isMaximumInclusive() ? "]" : ")");
    }
    //</editor-fold>
    //
    //<editor-fold desc="Class Evaluator" defaultstate="collapsed">
    /**
     * Clusters values of the resolution parameter for one scan or search, records the entries in a deterministic
     * order, reports them and the progress to the listeners, and records whether a value was not evaluated because of a
     * cancellation.
     */
    private static final class Evaluator {
        /**
         * Scanned run.
         */
        private final ClusteringRun run;
        /**
         * Returns true if the scan is to be cancelled.
         */
        private final BooleanSupplier isCancelledSupplier;
        /**
         * Receives every recorded entry, may be null.
         */
        private final Consumer<ScanEntry> entryListener;
        /**
         * Receives the progress, may be null.
         */
        private final DoubleConsumer progressListener;
        /**
         * Maximum number of clusterings, for the progress.
         */
        private final int maximumNumberOfClusterings;
        /**
         * Recorded entries (guarded by this).
         */
        private final List<ScanEntry> entryList;
        /**
         * Number of finished clusterings, including cancelled ones (guarded by this).
         */
        private int numberOfFinishedClusterings;
        /**
         * True if a value was not evaluated because of a cancellation (guarded by this).
         */
        private boolean isCancelled;
        //
        /**
         * Constructor, reports the progress 0.
         *
         * @param aRun scanned run
         * @param anIsCancelledSupplier returns true if the scan is to be cancelled
         * @param anEntryListener receives every recorded entry, may be null
         * @param aProgressListener receives the progress, may be null
         * @param aMaximumNumberOfClusterings maximum number of clusterings, at least 1
         */
        private Evaluator(ClusteringRun aRun, BooleanSupplier anIsCancelledSupplier, Consumer<ScanEntry> anEntryListener,
                          DoubleConsumer aProgressListener, int aMaximumNumberOfClusterings) {
            this.run = aRun;
            this.isCancelledSupplier = anIsCancelledSupplier;
            this.entryListener = anEntryListener;
            this.progressListener = aProgressListener;
            this.maximumNumberOfClusterings = Math.max(1, aMaximumNumberOfClusterings);
            this.entryList = new ArrayList<>(aMaximumNumberOfClusterings);
            this.reportProgress(0.0);
        }
        //
        /**
         * Clusters one value in the calling thread and records the entry.
         *
         * @param aValue value of the resolution parameter
         * @return entry, or null if the value was not evaluated because of a cancellation
         * @throws Exception if the clustering fails
         */
        private ScanEntry evaluate(double aValue) throws Exception {
            ScanEntry tmpEntry = ParameterScan.clusterOrNull(this.run, aValue, this.isCancelledSupplier);
            synchronized (this) {
                this.finishClustering();
                this.report(tmpEntry);
                this.record(tmpEntry);
            }
            return tmpEntry;
        }
        //
        /**
         * Clusters the given values at the same time (parallel stream): every entry is reported to the listener as soon
         * as its clustering is finished, and the entries are recorded in the order of the values, independent of the
         * order in which the clusterings finish (an entry is recorded as soon as the entries of all previous values are
         * recorded). If a clustering fails, the clusterings that have not started are skipped, the running ones are
         * cancelled, and the first exception is thrown.
         *
         * @param aValueList values of the resolution parameter
         * @return entries in the order of the values, null for values that were not evaluated because of a cancellation
         * @throws Exception if a clustering fails
         */
        private ScanEntry[] evaluateInParallel(List<Double> aValueList) throws Exception {
            int tmpNumberOfValues = aValueList.size();
            ScanEntry[] tmpEntries = new ScanEntry[tmpNumberOfValues];
            boolean[] tmpIsFinished = new boolean[tmpNumberOfValues];
            //index of the next value to record (guarded by this)
            int[] tmpNextIndex = new int[1];
            AtomicReference<Exception> tmpFailure = new AtomicReference<>();
            BooleanSupplier tmpIsStopped = () -> tmpFailure.get() != null || this.isCancelledSupplier.getAsBoolean();
            IntStream.range(0, tmpNumberOfValues).parallel().forEach(i -> {
                ScanEntry tmpEntry = null;
                try {
                    tmpEntry = ParameterScan.clusterOrNull(this.run, aValueList.get(i), tmpIsStopped);
                } catch (Exception anException) {
                    tmpFailure.compareAndSet(null, anException);
                }
                synchronized (this) {
                    this.finishClustering();
                    this.report(tmpEntry);
                    tmpEntries[i] = tmpEntry;
                    tmpIsFinished[i] = true;
                    while (tmpNextIndex[0] < tmpNumberOfValues && tmpIsFinished[tmpNextIndex[0]]) {
                        this.record(tmpEntries[tmpNextIndex[0]]);
                        tmpNextIndex[0]++;
                    }
                }
            });
            if (tmpFailure.get() != null) {
                throw tmpFailure.get();
            }
            return tmpEntries;
        }
        //
        /**
         * Returns a copy of the recorded entries in the order of recording.
         *
         * @return unmodifiable list of entries
         */
        private synchronized List<ScanEntry> getEntries() {
            return List.copyOf(this.entryList);
        }
        //
        /**
         * Returns whether a value was not evaluated because of a cancellation.
         *
         * @return true if cancelled
         */
        private synchronized boolean isCancelled() {
            return this.isCancelled;
        }
        //
        /**
         * Reports the given progress to the listener if there is one.
         *
         * @param aProgress fraction done
         */
        private synchronized void reportProgress(double aProgress) {
            if (this.progressListener != null) {
                this.progressListener.accept(aProgress);
            }
        }
        //
        /**
         * Counts a finished clustering and reports the progress; to be called while holding the lock of this
         * evaluator.
         */
        private void finishClustering() {
            this.numberOfFinishedClusterings++;
            this.reportProgress(Math.min(1.0, (double) this.numberOfFinishedClusterings / this.maximumNumberOfClusterings));
        }
        //
        /**
         * Records an entry, or the cancellation if there is no entry; to be called while holding the lock of this
         * evaluator.
         *
         * @param anEntry entry, null if the value was not evaluated because of a cancellation
         */
        private void record(ScanEntry anEntry) {
            if (anEntry == null) {
                this.isCancelled = true;
                return;
            }
            this.entryList.add(anEntry);
        }
        //
        /**
         * Reports a finished entry to the listener, if there is one and the entry is not null; to be called while
         * holding the lock of this evaluator.
         *
         * @param anEntry entry, null if the value was not evaluated because of a cancellation
         */
        private void report(ScanEntry anEntry) {
            if (anEntry != null && this.entryListener != null) {
                this.entryListener.accept(anEntry);
            }
        }
    }
    //</editor-fold>
}
