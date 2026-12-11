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

package de.unijena.cheminf.mortar.model.scaffoldgraph;

import java.util.Objects;

/**
 * Counts of the molecules of a whole scaffold graph that are not or only partly part of it, shared by a whole graph and
 * every selection of it: the number of molecules, the molecules without scaffold (acyclic), those without a valid
 * scaffold, those left out because they have more rings than the limit of the molecules, those that contribute only
 * their scaffold tree chain to a network, and the number of left out invalid scaffolds. Instances are immutable.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
final class MoleculeCounts {
    //<editor-fold desc="private final class variables" defaultstate="collapsed">
    /**
     * Number of molecules of the graph, including those without scaffold.
     */
    private final int numberOfMolecules;
    /**
     * Indices of the molecules without scaffold (acyclic), ascending.
     */
    private final int[] acyclicMoleculeIndices;
    /**
     * Indices of the molecules whose scaffolds could not be determined or are all invalid, ascending.
     */
    private final int[] moleculeIndicesWithoutValidScaffold;
    /**
     * Indices of the molecules left out because they have more rings than the limit of the molecules, whose scaffolds
     * are not determined, ascending.
     */
    private final int[] leftOutMoleculeIndices;
    /**
     * Indices of the molecules that contribute only their scaffold tree chain to a network because they have too many
     * rings, ascending; empty for a tree.
     */
    private final int[] reducedMoleculeIndices;
    /**
     * Indices of the molecules that contribute only their scaffold tree chain to a network because their network could
     * not be enumerated, ascending; empty for a tree.
     */
    private final int[] failedMoleculeIndices;
    /**
     * Number of unique scaffolds left out because they are invalid.
     */
    private final int numberOfInvalidScaffolds;
    //</editor-fold>
    //
    //<editor-fold desc="constructor" defaultstate="collapsed">
    /**
     * Constructor; the arrays are copied.
     *
     * @param aNumberOfMolecules number of molecules of the graph
     * @param anAcyclicMoleculeIndices indices of the molecules without scaffold
     * @param aMoleculeIndicesWithoutValidScaffold indices of the molecules without valid scaffold
     * @param aLeftOutMoleculeIndices indices of the molecules left out because they have too many rings
     * @param aReducedMoleculeIndices indices of the molecules reduced to their chain because of too many rings
     * @param aFailedMoleculeIndices indices of the molecules reduced to their chain because the enumeration failed
     * @param aNumberOfInvalidScaffolds number of invalid scaffolds left out
     * @throws NullPointerException if an array is null
     */
    MoleculeCounts(int aNumberOfMolecules, int[] anAcyclicMoleculeIndices, int[] aMoleculeIndicesWithoutValidScaffold, int[] aLeftOutMoleculeIndices,
                   int[] aReducedMoleculeIndices, int[] aFailedMoleculeIndices, int aNumberOfInvalidScaffolds) throws NullPointerException {
        this.numberOfMolecules = aNumberOfMolecules;
        this.acyclicMoleculeIndices = Objects.requireNonNull(anAcyclicMoleculeIndices, "anAcyclicMoleculeIndices is null").clone();
        this.moleculeIndicesWithoutValidScaffold = Objects.requireNonNull(aMoleculeIndicesWithoutValidScaffold,
                "aMoleculeIndicesWithoutValidScaffold is null").clone();
        this.leftOutMoleculeIndices = Objects.requireNonNull(aLeftOutMoleculeIndices, "aLeftOutMoleculeIndices is null").clone();
        this.reducedMoleculeIndices = Objects.requireNonNull(aReducedMoleculeIndices, "aReducedMoleculeIndices is null").clone();
        this.failedMoleculeIndices = Objects.requireNonNull(aFailedMoleculeIndices, "aFailedMoleculeIndices is null").clone();
        this.numberOfInvalidScaffolds = aNumberOfInvalidScaffolds;
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private methods" defaultstate="collapsed">
    /**
     * Returns the number of molecules of the graph, including those without scaffold.
     *
     * @return number of molecules
     */
    int getNumberOfMolecules() {
        return this.numberOfMolecules;
    }
    //
    /**
     * Returns the indices of the molecules without scaffold (acyclic).
     *
     * @return new array of the indices in ascending order
     */
    int[] getAcyclicMoleculeIndices() {
        return this.acyclicMoleculeIndices.clone();
    }
    //
    /**
     * Returns the indices of the molecules whose scaffolds could not be determined or are all invalid.
     *
     * @return new array of the indices in ascending order
     */
    int[] getMoleculeIndicesWithoutValidScaffold() {
        return this.moleculeIndicesWithoutValidScaffold.clone();
    }
    //
    /**
     * Returns the indices of the molecules left out because they have more rings than the limit of the molecules.
     *
     * @return new array of the indices in ascending order
     */
    int[] getLeftOutMoleculeIndices() {
        return this.leftOutMoleculeIndices.clone();
    }
    //
    /**
     * Returns the indices of the molecules reduced to their scaffold tree chain because they have too many rings.
     *
     * @return new array of the indices in ascending order
     */
    int[] getReducedMoleculeIndices() {
        return this.reducedMoleculeIndices.clone();
    }
    //
    /**
     * Returns the indices of the molecules reduced to their scaffold tree chain because their network could not be
     * enumerated.
     *
     * @return new array of the indices in ascending order
     */
    int[] getFailedMoleculeIndices() {
        return this.failedMoleculeIndices.clone();
    }
    //
    /**
     * Returns the number of unique scaffolds left out because they are invalid.
     *
     * @return number of invalid scaffolds
     */
    int getNumberOfInvalidScaffolds() {
        return this.numberOfInvalidScaffolds;
    }
    //</editor-fold>
}
