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

/**
 * Enumeration of the kinds of features, i.e. what a column of a {@link FeatureMatrix} describes. Unlike the
 * {@link FeatureType}, which tells how the values are to be interpreted, the kind tells where they come from, e.g. to
 * show only the molecular descriptor columns in a table and leave out the hundreds of fingerprint bit columns.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public enum FeatureKind {
    /**
     * Component of a molecular descriptor, e.g. the molecular weight ("MW") or the number of carbon atoms ("nC").
     */
    MOLECULAR_DESCRIPTOR,
    /**
     * Bit or count of a CDK fingerprint, e.g. a MACCS key or a bit of a circular fingerprint.
     */
    FINGERPRINT,
    /**
     * Presence or frequency of a fragment of a fragmentation (fragment fingerprint).
     */
    FRAGMENT;
}
