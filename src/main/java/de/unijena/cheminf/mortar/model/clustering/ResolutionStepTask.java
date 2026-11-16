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

import java.util.Objects;
import java.util.concurrent.Callable;
import java.util.concurrent.CancellationException;
import java.util.concurrent.atomic.AtomicBoolean;

/**
 * Cancellable step "Finer" or "Coarser" of a {@link ClusteringRun} in a background thread, see
 * {@link ClusteringRun#step}. The run is not changed; apply a changed result with
 * {@link ClusteringRun#withResult(ClusteringResult)}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ResolutionStepTask implements Callable<ResolutionStepResult> {
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Run to step from.
     */
    private final ClusteringRun run;
    /**
     * Direction of the step.
     */
    private final StepDirection direction;
    /**
     * True after the task was cancelled.
     */
    private final AtomicBoolean isCancelled;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor.
     *
     * @param aRun run to step from
     * @param aDirection direction of the step
     * @throws NullPointerException if a parameter is null
     */
    public ResolutionStepTask(ClusteringRun aRun, StepDirection aDirection) throws NullPointerException {
        this.run = Objects.requireNonNull(aRun, "Given run is null.");
        this.direction = Objects.requireNonNull(aDirection, "Given direction is null.");
        this.isCancelled = new AtomicBoolean(false);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Performs the step.
     *
     * @return result of the step
     * @throws CancellationException if the task was cancelled before the first clustering started
     * @throws Exception if a clustering fails
     */
    @Override
    public ResolutionStepResult call() throws CancellationException, Exception {
        return this.run.step(this.direction, this::isCancelledOrInterrupted);
    }
    //
    /**
     * Cancels the step, see {@link ClusteringRun#step}.
     */
    public void cancel() {
        this.isCancelled.set(true);
    }
    //
    /**
     * Returns whether the task was cancelled via {@link #cancel()}.
     *
     * @return true if cancelled
     */
    public boolean isCancelled() {
        return this.isCancelled.get();
    }
    //
    /**
     * Returns the run to step from.
     *
     * @return run
     */
    public ClusteringRun getRun() {
        return this.run;
    }
    //
    /**
     * Returns the direction of the step.
     *
     * @return direction
     */
    public StepDirection getDirection() {
        return this.direction;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Returns whether the task was cancelled or the current thread was interrupted.
     *
     * @return true if the step is to be aborted
     */
    private boolean isCancelledOrInterrupted() {
        return this.isCancelled.get() || Thread.currentThread().isInterrupted();
    }
    //</editor-fold>
}
