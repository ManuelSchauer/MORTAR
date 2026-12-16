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

import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import java.util.List;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;
import java.util.function.DoubleConsumer;

/**
 * Extension point for sources of features, e.g. the molecular descriptors and CDK fingerprints calculated by the
 * descriptor engine ({@link DescriptorSource}) or the fragment fingerprint of a fragmentation. A source calculates a
 * {@link FeatureMatrix} for a list of molecules; the matrices of all active sources are composed column-wise with
 * {@link FeatureMatrix#concatenate(FeatureMatrix...)}.
 * <p>
 * A source is a snapshot of the settings it was created with, so that a calculation in a background thread is not
 * affected by changes of the settings in the meantime. Its calculation may be called from any thread.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public interface IFeatureSource {
    /**
     * Returns the stable id of the source, which is stored in the columns it creates (see
     * {@link FeatureColumn#sourceId()}).
     *
     * @return id of the source
     */
    String getId();
    //
    /**
     * Returns the name of the source to show in the GUI.
     *
     * @return display name of the source
     */
    String getDisplayName();
    //
    /**
     * Calculates the features of the given molecules. The rows of the returned matrix are the given molecules in the
     * given order; values that cannot be calculated are NaN. The atom containers of the molecules are not changed.
     *
     * @param aMoleculeList molecules
     * @param anIsCancelledSupplier queried regularly during the calculation; if it returns true, the calculation is
     *                              aborted with a {@link CancellationException}
     * @param aProgressConsumer receives the progress of the calculation as fraction between 0 and 1, from the
     *                          calculating thread
     * @return feature matrix of the given molecules
     * @throws NullPointerException if a parameter is null
     * @throws CancellationException if the calculation was cancelled via the supplier or the calculating thread was
     *                               interrupted
     */
    FeatureMatrix calculate(List<MoleculeDataModel> aMoleculeList, BooleanSupplier anIsCancelledSupplier,
                            DoubleConsumer aProgressConsumer) throws NullPointerException, CancellationException;
    //
    /**
     * Calculates the features of the given molecules without progress reporting, see
     * {@link #calculate(List, BooleanSupplier, DoubleConsumer)}.
     *
     * @param aMoleculeList molecules
     * @param anIsCancelledSupplier queried regularly during the calculation; if it returns true, the calculation is
     *                              aborted with a {@link CancellationException}
     * @return feature matrix of the given molecules
     * @throws NullPointerException if a parameter is null
     * @throws CancellationException if the calculation was cancelled
     */
    default FeatureMatrix calculate(List<MoleculeDataModel> aMoleculeList, BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, CancellationException {
        return this.calculate(aMoleculeList, anIsCancelledSupplier, aProgress -> { });
    }
}
