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
 * Enum for the correlation coefficient of the correlation filter, see {@link FeatureFilter}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public enum CorrelationMethodOption implements IDisplayEnum {
    /**
     * Pearson correlation.
     */
    PEARSON(FeatureFilter.CorrelationMethod.PEARSON, Message.get("ClusteringService.CorrelationMethodOption.pearson.displayName"),
            Message.get("ClusteringService.CorrelationMethodOption.pearson.tooltip")),
    /**
     * Spearman rank correlation.
     */
    SPEARMAN(FeatureFilter.CorrelationMethod.SPEARMAN, Message.get("ClusteringService.CorrelationMethodOption.spearman.displayName"),
            Message.get("ClusteringService.CorrelationMethodOption.spearman.tooltip"));
    //
    /**
     * Associated correlation method.
     */
    private final FeatureFilter.CorrelationMethod value;
    /**
     * Language-specific name for display in GUI.
     */
    private final String displayName;
    /**
     * Language-specific tooltip text for display in GUI.
     */
    private final String tooltip;
    //
    /**
     * Constructor.
     *
     * @param aValue associated correlation method
     * @param aDisplayName display name
     * @param aTooltip tooltip text
     */
    CorrelationMethodOption(FeatureFilter.CorrelationMethod aValue, String aDisplayName, String aTooltip) {
        this.value = aValue;
        this.displayName = aDisplayName;
        this.tooltip = aTooltip;
    }
    //
    /**
     * Returns the associated correlation method.
     *
     * @return correlation method
     */
    public FeatureFilter.CorrelationMethod getMethod() {
        return this.value;
    }
    //
    @Override
    public String getDisplayName() {
        return this.displayName;
    }
    //
    @Override
    public String getTooltipText() {
        return this.tooltip;
    }
}
