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

import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Objects;
import java.util.OptionalDouble;
import java.util.Set;
import java.util.function.DoublePredicate;

/**
 * Scale of the resolution parameter of a clustering algorithm, i.e. of the parameter that controls how fine the
 * clustering is (e.g. the vigilance of ART-2A). It makes the actions "Cluster", "Finer" and "Coarser" and the default
 * range of a parameter scan independent of the algorithm: the GUI only knows a base value, steps, bounds and the display
 * name of the parameter.
 * <p>
 * The steps are equidistant decimal values from a first to a last value, calculated with {@link BigDecimal}, so that
 * every step is the double closest to its decimal value (e.g. 0.3 and not 0.30000000000000004); a step converted to
 * float is the float closest to its decimal value. "Finer" goes from a current value to the next step in the direction
 * of more clusters, "Coarser" to the next step in the other direction; the current value does not have to be a step
 * (e.g. a value taken over from a parameter scan), values that differ from a step by less than
 * {@link #VALUE_TOLERANCE} count as that step.
 * <p>
 * The scale also defines the defaults of a parameter scan: the range scan proposes the steps (scan start, scan end and
 * step size), and the search for a wanted number of clusters searches on the grid of {@link #getSearchGrid()}. The
 * search grid divides a search interval into equal intervals; the grid points that are allowed values of the parameter
 * are searched. The rule for the search interval: an algorithm whose number of clusters only changes in a part of the
 * allowed range (e.g. the Euclidean ART-2A, whose number of clusters changes mainly between 0.9 and 1) gives that part as
 * search interval, with a grid that is fine enough there; otherwise the search interval is the whole allowed range if it
 * is bounded on both sides (the range from the first to the last step if not), divided into
 * {@link #DEFAULT_NUMBER_OF_SEARCH_INTERVALS} intervals, e.g. 0.01, 0.02, ..., 0.99 for a parameter in (0,1). The values
 * typed into a range scan are only limited by the allowed range, not by the steps or the search interval.
 * <p>
 * An algorithm can restrict the allowed values further with a value check, e.g. the ART-2A kernels, which use the value
 * as float: 0.99999999 is in (0,1) as double, but 1 as float, and is therefore not an allowed value.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ResolutionScale {
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Tolerance below which a value counts as equal to a step, e.g. a step that was converted to float and back.
     */
    public static final double VALUE_TOLERANCE = 1.0e-6;
    /**
     * Number of intervals of the default search grid, see the class description.
     */
    public static final int DEFAULT_NUMBER_OF_SEARCH_INTERVALS = 100;
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Maximum number of decimals of a formatted value.
     */
    private static final int MAXIMUM_NUMBER_OF_DECIMALS = 6;
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Display name of the parameter.
     */
    private final String parameterDisplayName;
    /**
     * Tooltip text of the parameter.
     */
    private final String parameterTooltipText;
    /**
     * Steps in ascending order as decimals.
     */
    private final List<BigDecimal> stepList;
    /**
     * Distance between two steps.
     */
    private final BigDecimal stepSize;
    /**
     * Base value, one of the steps.
     */
    private final BigDecimal baseValue;
    /**
     * Smallest allowed value.
     */
    private final double minimum;
    /**
     * True if the minimum itself is allowed.
     */
    private final boolean isMinimumInclusive;
    /**
     * Largest allowed value.
     */
    private final double maximum;
    /**
     * True if the maximum itself is allowed.
     */
    private final boolean isMaximumInclusive;
    /**
     * True if higher values give finer clusterings (more clusters).
     */
    private final boolean isFinerAtHigherValues;
    /**
     * Further check of an allowed value besides the bounds.
     */
    private final DoublePredicate valueCheck;
    /**
     * Grid points of the search for a wanted number of clusters in ascending order, at least one.
     */
    private final List<Double> searchGrid;
    //</editor-fold>
    //
    //<editor-fold desc="Constructors" defaultstate="collapsed">
    /**
     * Constructor of a scale with the default search grid: the allowed range of the parameter (if bounded on both sides,
     * otherwise the range from the first to the last step) divided into {@link #DEFAULT_NUMBER_OF_SEARCH_INTERVALS}
     * intervals, see the class description.
     *
     * @param aParameterDisplayName display name of the parameter, e.g. "Vigilance"
     * @param aParameterTooltipText tooltip text of the parameter
     * @param aFirstStep smallest step, as decimal string, e.g. "0.1"
     * @param aLastStep largest step, as decimal string, e.g. "0.9"; it must be reachable from the first step with the
     *                  step size
     * @param aStepSize distance between two steps, as decimal string, e.g. "0.1"
     * @param aBaseValue base value, one of the steps, as decimal string
     * @param aMinimum smallest allowed value of the parameter
     * @param anIsMinimumInclusive true if the minimum itself is allowed
     * @param aMaximum largest allowed value of the parameter
     * @param anIsMaximumInclusive true if the maximum itself is allowed
     * @param anIsFinerAtHigherValues true if higher values give more clusters, false if lower values do
     * @throws NullPointerException if a parameter is null
     * @throws NumberFormatException if a decimal string is not a number
     * @throws IllegalArgumentException if the step size is not positive, the last step is not reachable, the base value
     *                                  is not a step or a step is outside the allowed range
     */
    public ResolutionScale(String aParameterDisplayName, String aParameterTooltipText, String aFirstStep, String aLastStep,
                           String aStepSize, String aBaseValue, double aMinimum, boolean anIsMinimumInclusive, double aMaximum,
                           boolean anIsMaximumInclusive, boolean anIsFinerAtHigherValues)
            throws NullPointerException, NumberFormatException, IllegalArgumentException {
        this(aParameterDisplayName, aParameterTooltipText, aFirstStep, aLastStep, aStepSize, aBaseValue, aMinimum, anIsMinimumInclusive,
                aMaximum, anIsMaximumInclusive, anIsFinerAtHigherValues,
                Double.isFinite(aMinimum) && Double.isFinite(aMaximum) ? BigDecimal.valueOf(aMinimum).toPlainString() : aFirstStep,
                Double.isFinite(aMinimum) && Double.isFinite(aMaximum) ? BigDecimal.valueOf(aMaximum).toPlainString() : aLastStep,
                ResolutionScale.DEFAULT_NUMBER_OF_SEARCH_INTERVALS);
    }
    //
    /**
     * Constructor of a scale with the given search grid: the interval from the search start to the search end divided
     * into the given number of equal intervals; the grid points that are allowed values are searched, see the class
     * description.
     *
     * @param aParameterDisplayName display name of the parameter, e.g. "Vigilance"
     * @param aParameterTooltipText tooltip text of the parameter
     * @param aFirstStep smallest step, as decimal string, e.g. "0.1"
     * @param aLastStep largest step, as decimal string, e.g. "0.9"; it must be reachable from the first step with the
     *                  step size
     * @param aStepSize distance between two steps, as decimal string, e.g. "0.1"
     * @param aBaseValue base value, one of the steps, as decimal string
     * @param aMinimum smallest allowed value of the parameter
     * @param anIsMinimumInclusive true if the minimum itself is allowed
     * @param aMaximum largest allowed value of the parameter
     * @param anIsMaximumInclusive true if the maximum itself is allowed
     * @param anIsFinerAtHigherValues true if higher values give more clusters, false if lower values do
     * @param aSearchStart start of the search interval, as decimal string, e.g. "0.85"
     * @param aSearchEnd end of the search interval, as decimal string, not smaller than the start, e.g. "0.995"
     * @param aNumberOfSearchIntervals number of equal intervals of the search interval, at least 1, e.g. 290 for a grid
     *                                 spacing of 0.0005 between 0.85 and 0.995
     * @throws NullPointerException if a parameter is null
     * @throws NumberFormatException if a decimal string is not a number
     * @throws IllegalArgumentException if the step size is not positive, the last step is not reachable, the base value
     *                                  is not a step, a step is outside the allowed range, the search end is smaller
     *                                  than the search start, the number of search intervals is smaller than 1 or no
     *                                  grid point is an allowed value
     */
    public ResolutionScale(String aParameterDisplayName, String aParameterTooltipText, String aFirstStep, String aLastStep,
                           String aStepSize, String aBaseValue, double aMinimum, boolean anIsMinimumInclusive, double aMaximum,
                           boolean anIsMaximumInclusive, boolean anIsFinerAtHigherValues, String aSearchStart, String aSearchEnd,
                           int aNumberOfSearchIntervals) throws NullPointerException, NumberFormatException, IllegalArgumentException {
        this(aParameterDisplayName, aParameterTooltipText, aFirstStep, aLastStep, aStepSize, aBaseValue, aMinimum, anIsMinimumInclusive,
                aMaximum, anIsMaximumInclusive, anIsFinerAtHigherValues, aSearchStart, aSearchEnd, aNumberOfSearchIntervals, aValue -> true);
    }
    //
    /**
     * Constructor of a scale with the given search grid and a further check of the allowed values besides the bounds, e.g.
     * that the value stays within the bounds after the conversion to the float the algorithm uses; the steps must pass
     * the check, and the grid points that do not pass it are not searched, see the class description.
     *
     * @param aParameterDisplayName display name of the parameter, e.g. "Vigilance"
     * @param aParameterTooltipText tooltip text of the parameter
     * @param aFirstStep smallest step, as decimal string, e.g. "0.1"
     * @param aLastStep largest step, as decimal string, e.g. "0.9"; it must be reachable from the first step with the
     *                  step size
     * @param aStepSize distance between two steps, as decimal string, e.g. "0.1"
     * @param aBaseValue base value, one of the steps, as decimal string
     * @param aMinimum smallest allowed value of the parameter
     * @param anIsMinimumInclusive true if the minimum itself is allowed
     * @param aMaximum largest allowed value of the parameter
     * @param anIsMaximumInclusive true if the maximum itself is allowed
     * @param anIsFinerAtHigherValues true if higher values give more clusters, false if lower values do
     * @param aSearchStart start of the search interval, as decimal string, e.g. "0.85"
     * @param aSearchEnd end of the search interval, as decimal string, not smaller than the start, e.g. "0.995"
     * @param aNumberOfSearchIntervals number of equal intervals of the search interval, at least 1, e.g. 290 for a grid
     *                                 spacing of 0.0005 between 0.85 and 0.995
     * @param aValueCheck returns true if a value within the bounds is an allowed value
     * @throws NullPointerException if a parameter is null
     * @throws NumberFormatException if a decimal string is not a number
     * @throws IllegalArgumentException if the step size is not positive, the last step is not reachable, the base value
     *                                  is not a step, a step is not an allowed value, the search end is smaller than the
     *                                  search start, the number of search intervals is smaller than 1 or no grid point
     *                                  is an allowed value
     */
    public ResolutionScale(String aParameterDisplayName, String aParameterTooltipText, String aFirstStep, String aLastStep,
                           String aStepSize, String aBaseValue, double aMinimum, boolean anIsMinimumInclusive, double aMaximum,
                           boolean anIsMaximumInclusive, boolean anIsFinerAtHigherValues, String aSearchStart, String aSearchEnd,
                           int aNumberOfSearchIntervals, DoublePredicate aValueCheck)
            throws NullPointerException, NumberFormatException, IllegalArgumentException {
        this.valueCheck = Objects.requireNonNull(aValueCheck, "Given value check is null.");
        this.parameterDisplayName = Objects.requireNonNull(aParameterDisplayName, "Given display name is null.");
        this.parameterTooltipText = Objects.requireNonNull(aParameterTooltipText, "Given tooltip text is null.");
        BigDecimal tmpFirst = new BigDecimal(Objects.requireNonNull(aFirstStep, "Given first step is null."));
        BigDecimal tmpLast = new BigDecimal(Objects.requireNonNull(aLastStep, "Given last step is null."));
        this.stepSize = new BigDecimal(Objects.requireNonNull(aStepSize, "Given step size is null."));
        this.baseValue = new BigDecimal(Objects.requireNonNull(aBaseValue, "Given base value is null."));
        if (this.stepSize.signum() <= 0 || tmpLast.compareTo(tmpFirst) < 0) {
            throw new IllegalArgumentException("The step size must be positive and the last step not smaller than the first.");
        }
        BigDecimal[] tmpQuotientAndRemainder = tmpLast.subtract(tmpFirst).divideAndRemainder(this.stepSize);
        if (tmpQuotientAndRemainder[1].signum() != 0) {
            throw new IllegalArgumentException("The last step cannot be reached from the first step with the step size.");
        }
        this.minimum = aMinimum;
        this.isMinimumInclusive = anIsMinimumInclusive;
        this.maximum = aMaximum;
        this.isMaximumInclusive = anIsMaximumInclusive;
        this.isFinerAtHigherValues = anIsFinerAtHigherValues;
        int tmpNumberOfSteps = tmpQuotientAndRemainder[0].intValueExact() + 1;
        List<BigDecimal> tmpSteps = new ArrayList<>(tmpNumberOfSteps);
        boolean tmpIsBaseAStep = false;
        for (int i = 0; i < tmpNumberOfSteps; i++) {
            BigDecimal tmpStep = tmpFirst.add(this.stepSize.multiply(BigDecimal.valueOf(i)));
            if (!this.isValidValue(tmpStep.doubleValue())) {
                throw new IllegalArgumentException("Step " + tmpStep.toPlainString() + " is outside the allowed range.");
            }
            tmpIsBaseAStep |= tmpStep.compareTo(this.baseValue) == 0;
            tmpSteps.add(tmpStep);
        }
        if (!tmpIsBaseAStep) {
            throw new IllegalArgumentException("The base value must be one of the steps.");
        }
        this.stepList = Collections.unmodifiableList(tmpSteps);
        this.searchGrid = this.createSearchGrid(new BigDecimal(Objects.requireNonNull(aSearchStart, "Given search start is null.")),
                new BigDecimal(Objects.requireNonNull(aSearchEnd, "Given search end is null.")), aNumberOfSearchIntervals);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the display name of the parameter, e.g. for the column header of a parameter scan.
     *
     * @return display name
     */
    public String getParameterDisplayName() {
        return this.parameterDisplayName;
    }
    //
    /**
     * Returns the tooltip text of the parameter.
     *
     * @return tooltip text
     */
    public String getParameterTooltipText() {
        return this.parameterTooltipText;
    }
    //
    /**
     * Returns the base value, with which "Cluster" clusters.
     *
     * @return base value
     */
    public double getBaseValue() {
        return this.baseValue.doubleValue();
    }
    //
    /**
     * Returns the steps in ascending order.
     *
     * @return unmodifiable list of steps
     */
    public List<Double> getSteps() {
        return this.stepList.stream().map(BigDecimal::doubleValue).toList();
    }
    //
    /**
     * Returns the distance between two steps, which is also the default step size of a parameter scan.
     *
     * @return step size
     */
    public double getStepSize() {
        return this.stepSize.doubleValue();
    }
    //
    /**
     * Returns the default start of a parameter scan, the smallest step.
     *
     * @return default scan start
     */
    public double getScanStart() {
        return this.stepList.getFirst().doubleValue();
    }
    //
    /**
     * Returns the default end of a parameter scan, the largest step.
     *
     * @return default scan end
     */
    public double getScanEnd() {
        return this.stepList.getLast().doubleValue();
    }
    //
    /**
     * Returns the grid of the search for a wanted number of clusters in ascending order, see the class description; for
     * the vigilance of the cosine ART-2A 0.01, 0.02, ..., 0.99, for the Euclidean ART-2A 0.85, 0.8505, ..., 0.995.
     *
     * @return unmodifiable list of grid points, at least one
     */
    public List<Double> getSearchGrid() {
        return this.searchGrid;
    }
    //
    /**
     * Returns the smallest allowed value of the parameter; see {@link #isMinimumInclusive()}.
     *
     * @return minimum
     */
    public double getMinimum() {
        return this.minimum;
    }
    //
    /**
     * Returns whether the minimum itself is an allowed value.
     *
     * @return true if the minimum is allowed
     */
    public boolean isMinimumInclusive() {
        return this.isMinimumInclusive;
    }
    //
    /**
     * Returns the largest allowed value of the parameter; see {@link #isMaximumInclusive()}.
     *
     * @return maximum
     */
    public double getMaximum() {
        return this.maximum;
    }
    //
    /**
     * Returns whether the maximum itself is an allowed value.
     *
     * @return true if the maximum is allowed
     */
    public boolean isMaximumInclusive() {
        return this.isMaximumInclusive;
    }
    //
    /**
     * Returns whether higher values of the parameter give finer clusterings (more clusters).
     *
     * @return true if finer at higher values
     */
    public boolean isFinerAtHigherValues() {
        return this.isFinerAtHigherValues;
    }
    //
    /**
     * Returns whether the given value is an allowed value of the parameter.
     *
     * @param aValue value
     * @return true if the value is within the bounds and passes the value check of the algorithm, see the class
     *         description
     */
    public boolean isValidValue(double aValue) {
        if (Double.isNaN(aValue)) {
            return false;
        }
        boolean tmpIsAboveMinimum = this.isMinimumInclusive ? aValue >= this.minimum : aValue > this.minimum;
        boolean tmpIsBelowMaximum = this.isMaximumInclusive ? aValue <= this.maximum : aValue < this.maximum;
        return tmpIsAboveMinimum && tmpIsBelowMaximum && this.valueCheck.test(aValue);
    }
    //
    /**
     * Returns the next step from the given value in the given direction: for "finer" the next step that gives more
     * clusters, for "coarser" the next step that gives fewer clusters. A value within {@link #VALUE_TOLERANCE} of a
     * step counts as that step.
     *
     * @param aCurrentValue current value of the parameter
     * @param aDirection direction of the step
     * @return next step, empty if the end of the scale is reached in this direction
     * @throws NullPointerException if the direction is null
     */
    public OptionalDouble getNextValue(double aCurrentValue, StepDirection aDirection) throws NullPointerException {
        Objects.requireNonNull(aDirection, "Given direction is null.");
        boolean tmpIsUpwards = (aDirection == StepDirection.FINER) == this.isFinerAtHigherValues;
        if (tmpIsUpwards) {
            for (BigDecimal tmpStep : this.stepList) {
                double tmpValue = tmpStep.doubleValue();
                if (tmpValue > aCurrentValue + ResolutionScale.VALUE_TOLERANCE) {
                    return OptionalDouble.of(tmpValue);
                }
            }
        } else {
            for (BigDecimal tmpStep : this.stepList.reversed()) {
                double tmpValue = tmpStep.doubleValue();
                if (tmpValue < aCurrentValue - ResolutionScale.VALUE_TOLERANCE) {
                    return OptionalDouble.of(tmpValue);
                }
            }
        }
        return OptionalDouble.empty();
    }
    //
    /**
     * Returns whether the given value is exactly one of the steps (as double, without tolerance), e.g. to decide
     * whether a clustering at this value is kept for the steps "Finer" and "Coarser".
     *
     * @param aValue value
     * @return true if the value is a step
     */
    public boolean isStep(double aValue) {
        for (BigDecimal tmpStep : this.stepList) {
            if (tmpStep.doubleValue() == aValue) {
                return true;
            }
        }
        return false;
    }
    //
    /**
     * Returns whether there is a next step from the given value in the given direction.
     *
     * @param aCurrentValue current value of the parameter
     * @param aDirection direction of the step
     * @return true if a step in this direction is possible
     * @throws NullPointerException if the direction is null
     */
    public boolean hasNextValue(double aCurrentValue, StepDirection aDirection) throws NullPointerException {
        return this.getNextValue(aCurrentValue, aDirection).isPresent();
    }
    //
    /**
     * Formats the given value for display: rounded to at most six decimals, without trailing zeros, e.g. "0.3" for
     * 0.30000001192092896 (the float 0.3f).
     *
     * @param aValue value
     * @return formatted value
     */
    public String formatValue(double aValue) {
        if (!Double.isFinite(aValue)) {
            return Double.toString(aValue);
        }
        BigDecimal tmpValue = new BigDecimal(aValue).setScale(ResolutionScale.MAXIMUM_NUMBER_OF_DECIMALS, RoundingMode.HALF_UP).stripTrailingZeros();
        return tmpValue.signum() == 0 ? "0" : tmpValue.toPlainString();
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Creates the search grid: the interval from the given start to the given end divided into the given number of
     * equal intervals, calculated with decimals (e.g. 0.07 and not 0.07000000000000001); the interval borders that are
     * allowed values are the grid points, a value occurring twice (interval of width 0) is kept once.
     *
     * @param aSearchStart start of the search interval
     * @param aSearchEnd end of the search interval
     * @param aNumberOfIntervals number of intervals
     * @return unmodifiable list of grid points in ascending order
     * @throws IllegalArgumentException if the end is smaller than the start, the number of intervals is smaller than 1
     *                                  or no grid point is an allowed value
     */
    private List<Double> createSearchGrid(BigDecimal aSearchStart, BigDecimal aSearchEnd, int aNumberOfIntervals)
            throws IllegalArgumentException {
        if (aSearchEnd.compareTo(aSearchStart) < 0 || aNumberOfIntervals < 1) {
            throw new IllegalArgumentException("The search end must not be smaller than the search start, and there must be at least one interval.");
        }
        BigDecimal tmpWidth = aSearchEnd.subtract(aSearchStart);
        BigDecimal tmpIntervals = BigDecimal.valueOf(aNumberOfIntervals);
        Set<Double> tmpGrid = new LinkedHashSet<>(aNumberOfIntervals + 1);
        for (int i = 0; i <= aNumberOfIntervals; i++) {
            //exact for the decimal grids of the algorithms, e.g. 7 / 100 = 0.07
            double tmpValue = aSearchStart.add(tmpWidth.multiply(BigDecimal.valueOf(i)).divide(tmpIntervals, MathContext.DECIMAL128))
                    .doubleValue();
            if (this.isValidValue(tmpValue)) {
                tmpGrid.add(tmpValue);
            }
        }
        if (tmpGrid.isEmpty()) {
            throw new IllegalArgumentException("No point of the search grid is an allowed value.");
        }
        return List.copyOf(tmpGrid);
    }
    //</editor-fold>
}
