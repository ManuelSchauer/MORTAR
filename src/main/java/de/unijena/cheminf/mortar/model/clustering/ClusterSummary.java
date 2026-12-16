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

package de.unijena.cheminf.mortar.model.clustering;

import java.util.Objects;

/**
 * Summary of one cluster of a {@link ClusteringResult}, e.g. for a row of the cluster table.
 *
 * @param clusterNumber number of the cluster shown to the user, starting at 1 for the largest cluster (see
 *                      {@link ClusteringResult#toClusterNumber(int)})
 * @param size number of molecules (rows) in the cluster
 * @param share size divided by the number of clustered rows (rows with a cluster), in (0,1]
 * @param representativeRow row index of the representative of the cluster, always a member
 * @param memberRows row indices of the members in ascending order; the accessor returns a copy
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public record ClusterSummary(int clusterNumber, int size, double share, int representativeRow, int[] memberRows) {
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, checks the parameters and copies the member rows.
     *
     * @param clusterNumber number of the cluster, at least 1
     * @param size number of members, at least 1 and equal to the length of the member rows
     * @param share share of the clustered rows
     * @param representativeRow row index of the representative, one of the member rows
     * @param memberRows row indices of the members
     * @throws NullPointerException if the member rows are null
     * @throws IllegalArgumentException if the number or the size is smaller than 1, the size does not match the members
     *                                  or the representative is not a member
     */
    public ClusterSummary {
        Objects.requireNonNull(memberRows, "Given member rows are null.");
        if (clusterNumber < 1 || size < 1 || size != memberRows.length) {
            throw new IllegalArgumentException("Invalid cluster number or size.");
        }
        memberRows = memberRows.clone();
        boolean tmpIsMember = false;
        for (int tmpRow : memberRows) {
            tmpIsMember |= tmpRow == representativeRow;
        }
        if (!tmpIsMember) {
            throw new IllegalArgumentException("The representative is not a member of the cluster.");
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns a copy of the row indices of the members in ascending order.
     *
     * @return member rows
     */
    @Override
    public int[] memberRows() {
        return this.memberRows.clone();
    }
    //
    /**
     * Returns the internal index of the cluster (cluster number minus 1), as used in the labels of a
     * {@link ClusteringResult}.
     *
     * @return cluster index, starting at 0
     */
    public int clusterIndex() {
        return this.clusterNumber - 1;
    }
    //</editor-fold>
}
