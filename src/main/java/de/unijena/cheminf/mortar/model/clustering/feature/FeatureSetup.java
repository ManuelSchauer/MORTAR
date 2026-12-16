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

import java.util.List;
import java.util.Objects;

/**
 * Description of the features of a descriptor calculation or a clustering, kept with its result so that an export can
 * name them (see {@link de.unijena.cheminf.mortar.model.io.ClusteringDataExport}): the feature choice as the user saw it
 * and the feature sources with which the features were calculated. The sources are snapshots of the settings at the
 * time of the calculation (see {@link de.unijena.cheminf.mortar.model.clustering.ClusteringService}), so they tell the
 * resolved content of the choice: the descriptors and fingerprints with their parameters and the fragment fingerprint
 * with its limits.
 *
 * @param featureChoiceName display name of the feature choice, e.g. the name of a descriptor preset; null if unknown
 * @param featureSources feature sources in column order; unmodifiable
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public record FeatureSetup(String featureChoiceName, List<IFeatureSource> featureSources) {
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, copies the list.
     *
     * @param featureChoiceName display name of the feature choice, null if unknown
     * @param featureSources feature sources in column order
     * @throws NullPointerException if the list or a source is null
     */
    public FeatureSetup {
        featureSources = List.copyOf(Objects.requireNonNull(featureSources, "Given feature sources are null."));
    }
    //</editor-fold>
}
