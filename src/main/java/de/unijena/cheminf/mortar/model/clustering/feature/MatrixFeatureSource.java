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
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import java.util.List;
import java.util.Objects;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;
import java.util.function.DoubleConsumer;

/**
 * Feature source that returns the values of a given, already calculated feature matrix instead of calculating them,
 * e.g. the matrix of the tab "Descriptors": "Cluster" in that tab clusters exactly the values shown in the table, so
 * that neither a later change of the descriptor selection, of the aromaticity model or of the circular fingerprint size
 * nor the descriptor cache can change them. The rows are looked up by molecule (by identity, see
 * {@link FeatureMatrix#getRowIndex(MoleculeDataModel)}); if the requested molecules are the rows of the matrix in the
 * same order, the matrix itself is returned.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class MatrixFeatureSource implements IFeatureSource {
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Id of this source; the columns keep the ids of the sources that calculated them.
     */
    public static final String ID = "Matrix";
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Matrix whose values are returned.
     */
    private final FeatureMatrix featureMatrix;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor.
     *
     * @param aFeatureMatrix calculated matrix whose values are returned; immutable
     * @throws NullPointerException if the matrix is null
     */
    public MatrixFeatureSource(FeatureMatrix aFeatureMatrix) throws NullPointerException {
        this.featureMatrix = Objects.requireNonNull(aFeatureMatrix, "Given feature matrix is null.");
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * {@inheritDoc}
     */
    @Override
    public String getId() {
        return MatrixFeatureSource.ID;
    }
    //
    /**
     * {@inheritDoc}
     */
    @Override
    public String getDisplayName() {
        return Message.get("MatrixFeatureSource.displayName");
    }
    //
    /**
     * Returns the rows of the matrix of the given molecules in the given order: the matrix itself if the molecules are
     * its rows in the same order, otherwise a matrix with the selected rows (see {@link FeatureMatrix#selectRows(int[])}),
     * whose values are the same.
     *
     * @param aMoleculeList molecules, each a row of the matrix
     * @param anIsCancelledSupplier queried once before the rows are selected
     * @param aProgressConsumer receives the progress 1 at the end
     * @return matrix of the given molecules
     * @throws NullPointerException if a parameter or a molecule is null
     * @throws CancellationException if the supplier returns true
     * @throws IllegalArgumentException if a molecule is not a row of the matrix
     */
    @Override
    public FeatureMatrix calculate(List<MoleculeDataModel> aMoleculeList, BooleanSupplier anIsCancelledSupplier,
                                   DoubleConsumer aProgressConsumer) throws NullPointerException, CancellationException, IllegalArgumentException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        Objects.requireNonNull(aProgressConsumer, "Given progress consumer is null.");
        if (anIsCancelledSupplier.getAsBoolean()) {
            throw new CancellationException("Feature calculation cancelled.");
        }
        FeatureMatrix tmpResult;
        if (this.hasRowsInOrder(aMoleculeList)) {
            tmpResult = this.featureMatrix;
        } else {
            int[] tmpRowIndices = new int[aMoleculeList.size()];
            for (int i = 0; i < tmpRowIndices.length; i++) {
                MoleculeDataModel tmpMolecule = Objects.requireNonNull(aMoleculeList.get(i), "A given molecule is null.");
                tmpRowIndices[i] = this.featureMatrix.getRowIndex(tmpMolecule);
                if (tmpRowIndices[i] < 0) {
                    throw new IllegalArgumentException("Molecule " + tmpMolecule.getName() + " is not a row of the feature matrix.");
                }
            }
            tmpResult = this.featureMatrix.selectRows(tmpRowIndices);
        }
        aProgressConsumer.accept(1.0);
        return tmpResult;
    }
    //
    /**
     * Returns the matrix whose values are returned.
     *
     * @return feature matrix
     */
    public FeatureMatrix getFeatureMatrix() {
        return this.featureMatrix;
    }
    //</editor-fold>
    //
    //<editor-fold desc="private methods" defaultstate="collapsed">
    /**
     * Returns whether the given molecules are the rows of the matrix in the same order, compared by identity.
     *
     * @param aMoleculeList molecules
     * @return true if they are the rows of the matrix in order
     */
    private boolean hasRowsInOrder(List<MoleculeDataModel> aMoleculeList) {
        List<MoleculeDataModel> tmpRows = this.featureMatrix.getMolecules();
        if (tmpRows.size() != aMoleculeList.size()) {
            return false;
        }
        for (int i = 0; i < tmpRows.size(); i++) {
            if (tmpRows.get(i) != aMoleculeList.get(i)) {
                return false;
            }
        }
        return true;
    }
    //</editor-fold>
}
