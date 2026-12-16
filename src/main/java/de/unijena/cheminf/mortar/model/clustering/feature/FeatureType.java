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

import de.unijena.cheminf.mortar.model.descriptor.DescriptorComponentType;

import java.util.Objects;

/**
 * Enumeration of the value types a feature (i.e. a column of a {@link FeatureMatrix}) can have. The type decides
 * which transformation can be applied to the feature and whether it is integer-valued.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public enum FeatureType {
    /**
     * Binary feature with values 0 or 1, e.g. a bit of a fragment bit fingerprint or of a CDK fingerprint.
     */
    BIT,
    /**
     * Non-negative integer feature, e.g. an atom count or the frequency of a fragment in a molecule.
     */
    COUNT,
    /**
     * Real-valued feature that may be negative, e.g. the molecular weight or a logP value.
     */
    CONTINUOUS;
    //
    /**
     * Returns the feature type of the given component type of the descriptor engine: BINARY gives BIT, COUNT gives
     * COUNT and CONTINUOUS gives CONTINUOUS.
     *
     * @param aComponentType component type of a descriptor
     * @return feature type
     * @throws NullPointerException if the component type is null
     */
    public static FeatureType of(DescriptorComponentType aComponentType) throws NullPointerException {
        Objects.requireNonNull(aComponentType, "Given component type is null.");
        return switch (aComponentType) {
            case BINARY -> FeatureType.BIT;
            case COUNT -> FeatureType.COUNT;
            case CONTINUOUS -> FeatureType.CONTINUOUS;
        };
    }
    //
    /**
     * Returns whether every value of a feature of this type is a whole number by definition, which holds for BIT and
     * COUNT.
     *
     * @return true for BIT and COUNT
     */
    public boolean isIntegerType() {
        return this != FeatureType.CONTINUOUS;
    }
}
