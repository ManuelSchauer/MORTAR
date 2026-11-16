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

import de.unijena.cheminf.mortar.model.clustering.algorithm.StepDirection;

import java.util.List;
import java.util.Objects;

/**
 * Result of a step "Finer" or "Coarser" of a {@link ClusteringRun}, see {@link ClusteringRun#step}.
 *
 * @param direction direction of the step
 * @param status outcome of the step
 * @param result for {@link Status#CHANGED} the result the step lands on (the coarsest step of the next plateau, see
 *               {@link ClusteringRun#step}); for {@link Status#CANCELLED} the result of the completed epochs of the
 *               interrupted clustering, or the coarsest complete result of the next plateau found before the
 *               cancellation, or null if the step was cancelled before a different number of clusters was found; null
 *               for {@link Status#NO_CHANGE}
 * @param evaluatedResults all results looked at during the step in the order of the steps, calculated or taken from
 *                         the results the run keeps (see {@link ClusteringRun}), including the skipped ones with the
 *                         current number of clusters and the result of the field {@code result}; unmodifiable
 * @param numberOfClusterings number of clusterings that were calculated during the step; the other evaluated results
 *                            were kept by the run, so stepping back to an evaluated step costs no clustering
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public record ResolutionStepResult(StepDirection direction, Status status, ClusteringResult result, List<ClusteringResult> evaluatedResults,
                                   int numberOfClusterings) {
    //<editor-fold desc="Enum Status" defaultstate="collapsed">
    /**
     * Outcome of a step.
     */
    public enum Status {
        /**
         * A resolution with a different number of clusters was found.
         */
        CHANGED,
        /**
         * The end of the scale was reached in the direction of the step without a different number of clusters (or the
         * run was already at the end); the current result stays.
         */
        NO_CHANGE,
        /**
         * The step was cancelled.
         */
        CANCELLED;
    }
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, checks the parameters and copies the list.
     *
     * @param direction direction of the step
     * @param status outcome of the step
     * @param result result of the step, see the record description
     * @param evaluatedResults all evaluated results
     * @param numberOfClusterings number of calculated clusterings
     * @throws NullPointerException if the direction, the status or the list is null, or the result is null for
     *                              {@link Status#CHANGED}
     * @throws IllegalArgumentException if a result is given for {@link Status#NO_CHANGE} or the number of clusterings is
     *                                  negative or greater than the number of evaluated results
     */
    public ResolutionStepResult {
        Objects.requireNonNull(direction, "Given direction is null.");
        Objects.requireNonNull(status, "Given status is null.");
        evaluatedResults = List.copyOf(Objects.requireNonNull(evaluatedResults, "Given list of results is null."));
        if (numberOfClusterings < 0 || numberOfClusterings > evaluatedResults.size()) {
            throw new IllegalArgumentException("Invalid number of clusterings: " + numberOfClusterings);
        }
        if (status == Status.CHANGED) {
            Objects.requireNonNull(result, "Given result is null.");
        } else if (status == Status.NO_CHANGE && result != null) {
            throw new IllegalArgumentException("A step without change has no result.");
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns whether the step found a resolution with a different number of clusters.
     *
     * @return true for {@link Status#CHANGED}
     */
    public boolean isChanged() {
        return this.status == Status.CHANGED;
    }
    //</editor-fold>
}
