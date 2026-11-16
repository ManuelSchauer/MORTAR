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

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.List;
import java.util.Locale;
import java.util.OptionalDouble;

/**
 * Tests for {@link ResolutionScale}.
 *
 * @author Manuel Schauer
 */
class ResolutionScaleTest {
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    ResolutionScaleTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Tests the scale of ART-2A: base 0.1, the steps 0.1 to 0.9 without floating-point drift (each step is the double
     * and, converted, the float of its decimal value), the bounds and the default scan range.
     */
    @Test
    void testArt2aScaleHasExactSteps() {
        ResolutionScale tmpScale = new Art2aCosineClustering().getResolutionScale();
        Assertions.assertEquals(0.1, tmpScale.getBaseValue());
        List<Double> tmpSteps = tmpScale.getSteps();
        Assertions.assertEquals(9, tmpSteps.size());
        for (int i = 0; i < 9; i++) {
            String tmpDecimal = "0." + (i + 1);
            Assertions.assertEquals(Double.parseDouble(tmpDecimal), tmpSteps.get(i));
            Assertions.assertEquals(Float.parseFloat(tmpDecimal), (float) tmpSteps.get(i).doubleValue());
            Assertions.assertEquals(tmpDecimal, tmpScale.formatValue(tmpSteps.get(i)));
        }
        Assertions.assertEquals(0.1, tmpScale.getScanStart());
        Assertions.assertEquals(0.9, tmpScale.getScanEnd());
        Assertions.assertEquals(0.1, tmpScale.getStepSize());
        Assertions.assertFalse(tmpScale.isValidValue(0.0));
        Assertions.assertFalse(tmpScale.isValidValue(1.0));
        Assertions.assertFalse(tmpScale.isValidValue(Double.NaN));
        Assertions.assertTrue(tmpScale.isValidValue(0.95));
        Assertions.assertTrue(tmpScale.isFinerAtHigherValues());
        Assertions.assertEquals("Vigilance", tmpScale.getParameterDisplayName());
        Assertions.assertFalse(tmpScale.getParameterTooltipText().isBlank());
    }
    //
    /**
     * Tests the next finer and coarser values, also from values between the steps and from float values, and the ends
     * of the scale.
     */
    @Test
    void testNextValues() {
        ResolutionScale tmpScale = new Art2aCosineClustering().getResolutionScale();
        Assertions.assertEquals(OptionalDouble.of(0.2), tmpScale.getNextValue(0.1, StepDirection.FINER));
        Assertions.assertEquals(OptionalDouble.empty(), tmpScale.getNextValue(0.1, StepDirection.COARSER));
        Assertions.assertFalse(tmpScale.hasNextValue(0.1, StepDirection.COARSER));
        Assertions.assertEquals(OptionalDouble.of(0.8), tmpScale.getNextValue(0.9, StepDirection.COARSER));
        Assertions.assertEquals(OptionalDouble.empty(), tmpScale.getNextValue(0.9, StepDirection.FINER));
        //the float 0.3f is 0.30000001192092896 and counts as the step 0.3
        Assertions.assertEquals(OptionalDouble.of(0.4), tmpScale.getNextValue(0.3f, StepDirection.FINER));
        Assertions.assertEquals(OptionalDouble.of(0.2), tmpScale.getNextValue(0.3f, StepDirection.COARSER));
        //a value between two steps, e.g. taken over from a parameter scan
        Assertions.assertEquals(OptionalDouble.of(0.4), tmpScale.getNextValue(0.35, StepDirection.FINER));
        Assertions.assertEquals(OptionalDouble.of(0.3), tmpScale.getNextValue(0.35, StepDirection.COARSER));
        Assertions.assertEquals(OptionalDouble.of(0.9), tmpScale.getNextValue(0.95, StepDirection.COARSER));
        Assertions.assertEquals(OptionalDouble.of(0.1), tmpScale.getNextValue(0.05, StepDirection.FINER));
        Assertions.assertEquals("0.3", tmpScale.formatValue(0.3f));
        Assertions.assertEquals("0.35", tmpScale.formatValue(0.35));
    }
    //
    /**
     * Tests a scale on which lower values give more clusters and the checks of the constructor.
     */
    @Test
    void testReversedScaleAndChecks() {
        ResolutionScale tmpScale = new ResolutionScale("Distance", "Tooltip", "0.05", "0.5", "0.05", "0.5", 0.0, true, 1.0, true, false);
        Assertions.assertEquals(10, tmpScale.getSteps().size());
        Assertions.assertEquals(0.5, tmpScale.getBaseValue());
        Assertions.assertEquals(OptionalDouble.of(0.45), tmpScale.getNextValue(0.5, StepDirection.FINER));
        Assertions.assertEquals(OptionalDouble.empty(), tmpScale.getNextValue(0.5, StepDirection.COARSER));
        Assertions.assertEquals(OptionalDouble.of(0.1), tmpScale.getNextValue(0.05, StepDirection.COARSER));
        Assertions.assertTrue(tmpScale.isValidValue(0.0));
        //last step not reachable, base not a step, step outside the bounds, non-positive step size
        Assertions.assertThrows(IllegalArgumentException.class, () -> new ResolutionScale("P", "T", "0.1", "0.85", "0.1", "0.1", 0.0, false, 1.0, false, true));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new ResolutionScale("P", "T", "0.1", "0.9", "0.1", "0.15", 0.0, false, 1.0, false, true));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new ResolutionScale("P", "T", "0.0", "0.9", "0.1", "0.1", 0.0, false, 1.0, false, true));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new ResolutionScale("P", "T", "0.1", "0.9", "0", "0.1", 0.0, false, 1.0, false, true));
    }
    //
    /**
     * Tests the scales per kernel: the Euclid kernel has the steps 0.90 to 0.99 in steps of 0.01 with the base 0.90, the
     * default range scan 0.90 to 0.99 with the step size 0.01 and the search grid 0.85 to 0.995; the cosine kernel keeps
     * 0.1 to 0.9 with the base 0.1 and the search grid 0.01 to 0.99; both allow any value in (0,1) and know their steps.
     */
    @Test
    void testScalesPerKernel() {
        ResolutionScale tmpEuclid = new Art2aEuclidClustering().getResolutionScale();
        Assertions.assertEquals(0.9, tmpEuclid.getBaseValue());
        Assertions.assertEquals(List.of(0.9, 0.91, 0.92, 0.93, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99), tmpEuclid.getSteps());
        Assertions.assertEquals(0.9, tmpEuclid.getScanStart());
        Assertions.assertEquals(0.99, tmpEuclid.getScanEnd());
        Assertions.assertEquals(0.01, tmpEuclid.getStepSize());
        Assertions.assertEquals(OptionalDouble.of(0.91), tmpEuclid.getNextValue(0.9, StepDirection.FINER));
        Assertions.assertEquals(OptionalDouble.empty(), tmpEuclid.getNextValue(0.9, StepDirection.COARSER));
        Assertions.assertEquals(OptionalDouble.empty(), tmpEuclid.getNextValue(0.99, StepDirection.FINER));
        //a value below the scale, e.g. from a range scan: the first step is finer, there is no coarser one
        Assertions.assertEquals(OptionalDouble.of(0.9), tmpEuclid.getNextValue(0.5, StepDirection.FINER));
        Assertions.assertFalse(tmpEuclid.hasNextValue(0.5, StepDirection.COARSER));
        Assertions.assertTrue(tmpEuclid.isValidValue(0.05));
        Assertions.assertTrue(tmpEuclid.isValidValue(0.999));
        Assertions.assertEquals(0.85, tmpEuclid.getSearchGrid().getFirst());
        Assertions.assertEquals(0.995, tmpEuclid.getSearchGrid().getLast());
        Assertions.assertEquals(291, tmpEuclid.getSearchGrid().size());
        Assertions.assertEquals("0.9", tmpEuclid.formatValue(tmpEuclid.getBaseValue()));
        Assertions.assertTrue(tmpEuclid.isStep(0.93));
        Assertions.assertFalse(tmpEuclid.isStep(0.935));
        Assertions.assertFalse(tmpEuclid.isStep(0.3));
        ResolutionScale tmpCosine = new Art2aCosineClustering().getResolutionScale();
        Assertions.assertEquals(0.1, tmpCosine.getBaseValue());
        Assertions.assertEquals(List.of(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9), tmpCosine.getSteps());
        Assertions.assertEquals(99, tmpCosine.getSearchGrid().size());
        Assertions.assertEquals(0.01, tmpCosine.getSearchGrid().getFirst());
        Assertions.assertEquals(0.99, tmpCosine.getSearchGrid().getLast());
        Assertions.assertTrue(tmpCosine.isStep(0.3));
        Assertions.assertFalse(tmpCosine.isStep(0.30000001));
        //the old constructor gives the default search grid, equal to the explicit one of the cosine kernel
        Assertions.assertEquals(tmpCosine.getSearchGrid(), new ResolutionScale("P", "T", "0.1", "0.9", "0.1", "0.1", 0.0, false, 1.0, false,
                true).getSearchGrid());
        //checks of the search interval
        Assertions.assertThrows(IllegalArgumentException.class, () -> new ResolutionScale("P", "T", "0.1", "0.9", "0.1", "0.1", 0.0, false,
                1.0, false, true, "0.9", "0.8", 10));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new ResolutionScale("P", "T", "0.1", "0.9", "0.1", "0.1", 0.0, false,
                1.0, false, true, "0.1", "0.9", 0));
        Assertions.assertThrows(IllegalArgumentException.class, () -> new ResolutionScale("P", "T", "0.1", "0.9", "0.1", "0.1", 0.0, false,
                1.0, false, true, "1", "2", 4));
    }
}
