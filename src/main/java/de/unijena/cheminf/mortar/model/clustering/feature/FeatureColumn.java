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

import java.util.Objects;

/**
 * Description of a column of a {@link FeatureMatrix}: its name, its value type, the feature source it comes from, the
 * group of columns it belongs to, its kind and whether all its values are whole numbers.
 * <p>
 * Columns are usually created with {@link #of(String, FeatureType, String, String, FeatureKind)}, which sets the
 * integer flag according to the type. A {@link FeatureMatrix} determines the flag of its columns from their values,
 * see {@link FeatureMatrix#FeatureMatrix(java.util.List, java.util.List, float[][])}, so a column taken from a matrix
 * is integer-valued if its type is {@link FeatureType#BIT} or {@link FeatureType#COUNT} or if it has at least one
 * finite value and all its finite values are whole numbers (NaN and infinite values are not considered).
 *
 * @param name name of the column, e.g. the CDK component name of a descriptor ("MW", "nC", "ECFP4_1023") or the
 *             unique SMILES of a fragment; not unique across feature sources
 * @param type value type of the column
 * @param sourceId id of the feature source the column comes from, see {@link IFeatureSource#getId()}
 * @param groupName name of the group of columns the column belongs to, e.g. the enum constant name of the descriptor
 *                  ("TPSA", "MACCS_FINGERPRINTER") or the name of a fragmentation
 * @param kind kind of the column (molecular descriptor, fingerprint, fragment)
 * @param isIntegerValued true if all values of the column are whole numbers, see above; in a prepared matrix, type and
 *                        flag still describe the raw values of the column (a transformation such as LOG1P keeps them),
 *                        so that they are to be read from the raw matrix
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public record FeatureColumn(String name, FeatureType type, String sourceId, String groupName, FeatureKind kind,
                            boolean isIntegerValued) {
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, checks the parameters.
     *
     * @param name name of the column
     * @param type value type of the column
     * @param sourceId id of the feature source the column comes from
     * @param groupName name of the group of columns the column belongs to
     * @param kind kind of the column
     * @param isIntegerValued true if all values of the column are whole numbers; must be true for BIT and COUNT
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the column is of type BIT or COUNT but not integer-valued
     */
    public FeatureColumn {
        Objects.requireNonNull(name, "Given name is null.");
        Objects.requireNonNull(type, "Given type is null.");
        Objects.requireNonNull(sourceId, "Given source id is null.");
        Objects.requireNonNull(groupName, "Given group name is null.");
        Objects.requireNonNull(kind, "Given kind is null.");
        if (type.isIntegerType() && !isIntegerValued) {
            throw new IllegalArgumentException("A column of type " + type + " is always integer-valued.");
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns whether the column is a component of a molecular descriptor, see {@link FeatureKind#MOLECULAR_DESCRIPTOR}.
     *
     * @return true if the column is of kind molecular descriptor
     */
    public boolean isMolecularDescriptor() {
        return this.kind == FeatureKind.MOLECULAR_DESCRIPTOR;
    }
    //
    /**
     * Returns this column with the given integer flag; for a column of type BIT or COUNT, the flag stays true.
     *
     * @param anIsIntegerValued true if all values of the column are whole numbers
     * @return this column if the flag does not change, otherwise a new column
     */
    public FeatureColumn withIntegerValued(boolean anIsIntegerValued) {
        boolean tmpIsIntegerValued = anIsIntegerValued || this.type.isIntegerType();
        if (tmpIsIntegerValued == this.isIntegerValued) {
            return this;
        }
        return new FeatureColumn(this.name, this.type, this.sourceId, this.groupName, this.kind, tmpIsIntegerValued);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Creates a column whose integer flag is set according to its type: true for BIT and COUNT, false for CONTINUOUS
     * (a matrix sets it to true if all finite values of the column are whole numbers).
     *
     * @param aName name of the column
     * @param aType value type of the column
     * @param aSourceId id of the feature source the column comes from
     * @param aGroupName name of the group of columns the column belongs to
     * @param aKind kind of the column
     * @return new column
     * @throws NullPointerException if a parameter is null
     */
    public static FeatureColumn of(String aName, FeatureType aType, String aSourceId, String aGroupName, FeatureKind aKind)
            throws NullPointerException {
        Objects.requireNonNull(aType, "Given type is null.");
        return new FeatureColumn(aName, aType, aSourceId, aGroupName, aKind, aType.isIntegerType());
    }
    //</editor-fold>
}
