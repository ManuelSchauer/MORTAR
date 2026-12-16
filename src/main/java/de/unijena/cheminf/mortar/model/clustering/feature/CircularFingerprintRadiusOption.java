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

package de.unijena.cheminf.mortar.model.clustering.feature;

import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.util.IDisplayEnum;

/**
 * Enum for the radius of the circular fingerprint. The number in the common names (ECFP4, FCFP6, ...) is the
 * diameter, i.e. twice the radius.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public enum CircularFingerprintRadiusOption implements IDisplayEnum {
    /**
     * Radius 0 (ECFP0/FCFP0): only the atoms themselves.
     */
    RADIUS_0(0, Message.get("DescriptorSelection.CircularFingerprintRadiusOption.radius0.displayName")),
    /**
     * Radius 1 (ECFP2/FCFP2): atoms and their direct neighbours.
     */
    RADIUS_1(1, Message.get("DescriptorSelection.CircularFingerprintRadiusOption.radius1.displayName")),
    /**
     * Radius 2 (ECFP4/FCFP4): environments up to two bonds, the most common choice.
     */
    RADIUS_2(2, Message.get("DescriptorSelection.CircularFingerprintRadiusOption.radius2.displayName")),
    /**
     * Radius 3 (ECFP6/FCFP6): environments up to three bonds.
     */
    RADIUS_3(3, Message.get("DescriptorSelection.CircularFingerprintRadiusOption.radius3.displayName"));
    //
    /**
     * Radius in bonds.
     */
    private final int radius;
    /**
     * Language-specific name for display in GUI.
     */
    private final String displayName;
    //
    /**
     * Constructor.
     *
     * @param aRadius radius in bonds
     * @param aDisplayName display name
     */
    CircularFingerprintRadiusOption(int aRadius, String aDisplayName) {
        this.radius = aRadius;
        this.displayName = aDisplayName;
    }
    //
    /**
     * Returns the radius in bonds.
     *
     * @return radius
     */
    public int getRadius() {
        return this.radius;
    }
    //
    /**
     * Returns the diameter, i.e. the number in the names ECFP4, FCFP6 etc.
     *
     * @return diameter (twice the radius)
     */
    public int getDiameter() {
        return 2 * this.radius;
    }
    //
    @Override
    public String getDisplayName() {
        return this.displayName;
    }
    //
    @Override
    public String getTooltipText() {
        return Message.get("DescriptorSelection.CircularFingerprintRadiusOption.tooltip");
    }
}
