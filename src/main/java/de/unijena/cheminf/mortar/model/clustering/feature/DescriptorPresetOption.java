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
import de.unijena.cheminf.mortar.model.descriptor.Descriptor;
import de.unijena.cheminf.mortar.model.util.IDisplayEnum;

import java.util.Collections;
import java.util.EnumSet;
import java.util.Set;

/**
 * Enum for the built-in descriptor presets. Choosing a preset sets the check boxes of the descriptor list; changing a
 * check box afterwards switches the selection to custom, which can be saved as a user-defined preset. Fingerprints
 * are not part of the presets, they are chosen separately.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public enum DescriptorPresetOption implements IDisplayEnum {
    /**
     * No descriptors, only the selected fingerprints (and the fragment fingerprint when clustering fragments).
     */
    NONE(Message.get("DescriptorSelection.DescriptorPresetOption.none.displayName"),
            Message.get("DescriptorSelection.DescriptorPresetOption.none.tooltip")),
    /**
     * A small set of well interpretable physicochemical descriptors, see {@link #BASIC_DESCRIPTORS}.
     */
    BASIC(Message.get("DescriptorSelection.DescriptorPresetOption.basic.displayName"),
            Message.get("DescriptorSelection.DescriptorPresetOption.basic.tooltip")),
    /**
     * All fast and safe descriptors that do not need 3D coordinates.
     */
    FAST(Message.get("DescriptorSelection.DescriptorPresetOption.fast.displayName"),
            Message.get("DescriptorSelection.DescriptorPresetOption.fast.tooltip")),
    /**
     * All descriptors that do not need 3D coordinates, including slow and unsafe ones.
     */
    ALL_2D(Message.get("DescriptorSelection.DescriptorPresetOption.all2d.displayName"),
            Message.get("DescriptorSelection.DescriptorPresetOption.all2d.tooltip")),
    /**
     * All descriptors including the ones that need 3D coordinates (NaN for molecules without 3D coordinates).
     */
    ALL(Message.get("DescriptorSelection.DescriptorPresetOption.all.displayName"),
            Message.get("DescriptorSelection.DescriptorPresetOption.all.tooltip"));
    //
    /**
     * Descriptors of the BASIC preset: size, lipophilicity, polarity, hydrogen bonding, flexibility, aromaticity,
     * saturation and complexity (proposal, to be agreed on).
     */
    public static final Set<Descriptor> BASIC_DESCRIPTORS = Collections.unmodifiableSet(EnumSet.of(
            Descriptor.MOLECULAR_WEIGHT, Descriptor.ATOM_COUNT_HEAVY, Descriptor.X_LOG_P, Descriptor.TPSA,
            Descriptor.H_BOND_ACCEPTOR_COUNT, Descriptor.H_BOND_DONOR_COUNT, Descriptor.ROTATABLE_BONDS_COUNT,
            Descriptor.AROMATIC_ATOMS_COUNT, Descriptor.FRACTIONAL_CSP3, Descriptor.FRAGMENT_COMPLEXITY));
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
     * Constructor setting the display name and tooltip.
     *
     * @param aDisplayName display name
     * @param aTooltip tooltip text
     */
    DescriptorPresetOption(String aDisplayName, String aTooltip) {
        this.displayName = aDisplayName;
        this.tooltip = aTooltip;
    }
    //
    /**
     * Returns whether the given descriptor belongs to this preset. Fingerprints never belong to a preset.
     *
     * @param aDescriptor descriptor
     * @return true if the descriptor belongs to the preset
     */
    public boolean includes(Descriptor aDescriptor) {
        if (aDescriptor.isFingerprint()) {
            return false;
        }
        return switch (this) {
            case NONE -> false;
            case BASIC -> DescriptorPresetOption.BASIC_DESCRIPTORS.contains(aDescriptor);
            case FAST -> aDescriptor.isFast() && aDescriptor.isSafe() && !aDescriptor.requires3DCoordinates();
            case ALL_2D -> !aDescriptor.requires3DCoordinates();
            case ALL -> true;
        };
    }
    //
    /**
     * Returns this built-in preset as {@link DescriptorPreset}; its key is the name of the enum constant.
     *
     * @return descriptor preset
     */
    public DescriptorPreset toDescriptorPreset() {
        Set<Descriptor> tmpDescriptors = EnumSet.noneOf(Descriptor.class);
        for (Descriptor tmpDescriptor : Descriptor.getAllDescriptors()) {
            if (this.includes(tmpDescriptor)) {
                tmpDescriptors.add(tmpDescriptor);
            }
        }
        return new DescriptorPreset(this.name(), this.displayName, this.tooltip, tmpDescriptors, false);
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
