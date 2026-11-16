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

import java.io.IOException;
import java.io.InputStream;
import java.util.HashMap;
import java.util.Map;
import java.util.Objects;
import java.util.Properties;

/**
 * Lookup table that assigns a priority to every column group (see {@link FeatureColumn#groupName()}, e.g. the enum
 * constant name of a descriptor). The correlation filter of {@link FeatureFilter} uses it to decide which of two highly
 * correlated columns is kept: the column with the higher priority is kept, the other one is removed. Groups that are not
 * listed get {@link #DEFAULT_PRIORITY}.
 * <p>
 * The default table is read from the resource {@link #DEFAULT_TABLE_RESOURCE_NAME} next to this class; other tables can
 * be created from any {@link Properties} object (key: group name, value: integer priority).
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class DescriptorPriorityTable {
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Name of the resource of the default priority table, relative to this class.
     */
    public static final String DEFAULT_TABLE_RESOURCE_NAME = "DescriptorPriorities.properties";
    /**
     * Priority of column groups that are not listed in the table.
     */
    public static final int DEFAULT_PRIORITY = 0;
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * Map of column group name to priority.
     */
    private final Map<String, Integer> priorityMap;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor, creates the table from the given properties.
     *
     * @param aProperties properties with group names as keys and integer priorities as values
     * @throws NullPointerException if the given properties are null
     * @throws IllegalArgumentException if a value is not an integer
     */
    public DescriptorPriorityTable(Properties aProperties) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aProperties, "Given properties are null.");
        this.priorityMap = new HashMap<>(aProperties.size() * 2);
        for (String tmpKey : aProperties.stringPropertyNames()) {
            String tmpValue = aProperties.getProperty(tmpKey).trim();
            try {
                this.priorityMap.put(tmpKey.trim(), Integer.parseInt(tmpValue));
            } catch (NumberFormatException anException) {
                throw new IllegalArgumentException("Priority of " + tmpKey + " is not an integer: " + tmpValue, anException);
            }
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the priority of the given column group.
     *
     * @param aGroupName column group name, e.g. the enum constant name of a descriptor
     * @return priority; {@link #DEFAULT_PRIORITY} if the group is not listed
     */
    public int getPriority(String aGroupName) {
        Integer tmpPriority = this.priorityMap.get(aGroupName);
        return tmpPriority == null ? DescriptorPriorityTable.DEFAULT_PRIORITY : tmpPriority;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Loads the default priority table from the resource {@link #DEFAULT_TABLE_RESOURCE_NAME}.
     *
     * @return default priority table
     * @throws IOException if the resource cannot be found or read
     * @throws IllegalArgumentException if a value of the resource is not an integer
     */
    public static DescriptorPriorityTable loadDefaultTable() throws IOException, IllegalArgumentException {
        try (InputStream tmpInputStream = DescriptorPriorityTable.class.getResourceAsStream(DescriptorPriorityTable.DEFAULT_TABLE_RESOURCE_NAME)) {
            if (tmpInputStream == null) {
                throw new IOException("Default descriptor priority table not found: " + DescriptorPriorityTable.DEFAULT_TABLE_RESOURCE_NAME);
            }
            Properties tmpProperties = new Properties();
            tmpProperties.load(tmpInputStream);
            return new DescriptorPriorityTable(tmpProperties);
        }
    }
    //
    /**
     * Returns a table without entries, in which every group has the {@link #DEFAULT_PRIORITY}; the correlation filter
     * then keeps the column that comes first in the column order.
     *
     * @return empty priority table
     */
    public static DescriptorPriorityTable empty() {
        return new DescriptorPriorityTable(new Properties());
    }
    //</editor-fold>
}
