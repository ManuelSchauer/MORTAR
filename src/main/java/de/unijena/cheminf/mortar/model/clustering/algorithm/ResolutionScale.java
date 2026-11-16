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
import java.math.RoundingMode;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Objects;
import java.util.OptionalDouble;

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
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor.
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
     * @return true if the value is within the bounds
     */
    public boolean isValidValue(double aValue) {
        if (Double.isNaN(aValue)) {
            return false;
        }
        boolean tmpIsAboveMinimum = this.isMinimumInclusive ? aValue >= this.minimum : aValue > this.minimum;
        boolean tmpIsBelowMaximum = this.isMaximumInclusive ? aValue <= this.maximum : aValue < this.maximum;
        return tmpIsAboveMinimum && tmpIsBelowMaximum;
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
}
