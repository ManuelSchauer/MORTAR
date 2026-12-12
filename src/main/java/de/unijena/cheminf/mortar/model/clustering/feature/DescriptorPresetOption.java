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

import java.util.Arrays;
import java.util.Collections;
import java.util.EnumSet;
import java.util.Set;

/**
 * Enum for the built-in descriptor presets: none, five curated presets that grow from four descriptors (each a
 * superset of the previous one, from {@link #CORE} to {@link #EXTENDED}) and three presets with all descriptors of a
 * kind ({@link #FAST}, {@link #ALL_2D}, {@link #ALL}). Choosing a preset sets the check boxes of the descriptor list;
 * changing a check box afterwards switches the selection to custom, which can be saved as a user-defined preset.
 * Fingerprints are not part of the presets, they are chosen separately. A persisted key of a preset that no longer
 * exists (e.g. "BASIC" of an earlier version) is replaced by the default preset, see {@link DescriptorSelection}.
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
     * Smallest curated preset, the four main property axes, see {@link #CORE_DESCRIPTORS}.
     */
    CORE(Message.get("DescriptorSelection.DescriptorPresetOption.core.displayName"),
            Message.get("DescriptorSelection.DescriptorPresetOption.core.tooltip")),
    /**
     * Second curated preset, the core properties plus flexibility, hydrogen bond donors and aromaticity, see
     * {@link #DRUG_LIKE_DESCRIPTORS}.
     */
    DRUG_LIKE(Message.get("DescriptorSelection.DescriptorPresetOption.drugLike.displayName"),
            Message.get("DescriptorSelection.DescriptorPresetOption.drugLike.tooltip")),
    /**
     * Third curated preset (the default), the drug-like properties plus the composition (nitrogen, acidic groups, ring
     * framework), see {@link #COMPOSITION_DESCRIPTORS}.
     */
    COMPOSITION(Message.get("DescriptorSelection.DescriptorPresetOption.composition.displayName"),
            Message.get("DescriptorSelection.DescriptorPresetOption.composition.tooltip")),
    /**
     * Fourth curated preset, the composition preset plus shape and chain length descriptors, see
     * {@link #SHAPE_DESCRIPTORS}.
     */
    SHAPE(Message.get("DescriptorSelection.DescriptorPresetOption.shape.displayName"),
            Message.get("DescriptorSelection.DescriptorPresetOption.shape.tooltip")),
    /**
     * Largest curated preset, see {@link #EXTENDED_DESCRIPTORS}.
     */
    EXTENDED(Message.get("DescriptorSelection.DescriptorPresetOption.extended.displayName"),
            Message.get("DescriptorSelection.DescriptorPresetOption.extended.tooltip")),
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
     * Descriptors of the {@link #CORE} preset, one per main property axis: size (molecular weight), lipophilicity
     * (XLogP), polarity (TPSA) and saturation (fraction of sp3 carbons, the counterpart of aromaticity). The curated
     * presets grow from this set, each a superset of the previous one; they consist of fast and reliable 2D
     * descriptors with one column each whose pairwise absolute Spearman correlation is at most 0.8 on the two data
     * sets of the analysis (at most 0.9 for {@link #EXTENDED}).
     */
    public static final Set<Descriptor> CORE_DESCRIPTORS = Collections.unmodifiableSet(EnumSet.of(
            Descriptor.MOLECULAR_WEIGHT, Descriptor.X_LOG_P, Descriptor.TPSA, Descriptor.FRACTIONAL_CSP3));
    /**
     * Descriptors of the {@link #DRUG_LIKE} preset: {@link #CORE_DESCRIPTORS} plus rotatable bonds (flexibility),
     * hydrogen bond donors and aromatic atoms (aromaticity).
     */
    public static final Set<Descriptor> DRUG_LIKE_DESCRIPTORS = DescriptorPresetOption.extend(DescriptorPresetOption.CORE_DESCRIPTORS,
            Descriptor.ROTATABLE_BONDS_COUNT, Descriptor.H_BOND_DONOR_COUNT, Descriptor.AROMATIC_ATOMS_COUNT);
    /**
     * Descriptors of the {@link #COMPOSITION} preset: {@link #DRUG_LIKE_DESCRIPTORS} plus nitrogen atoms, acidic
     * groups and the fraction of the heavy atoms in the Murcko framework (FMF).
     */
    public static final Set<Descriptor> COMPOSITION_DESCRIPTORS = DescriptorPresetOption.extend(DescriptorPresetOption.DRUG_LIKE_DESCRIPTORS,
            Descriptor.ATOM_COUNT_N, Descriptor.ACIDIC_GROUP_COUNT, Descriptor.FMF);
    /**
     * Descriptors of the {@link #SHAPE} preset: {@link #COMPOSITION_DESCRIPTORS} plus the Petitjean number (shape),
     * the longest aliphatic chain and the fractional polar surface area.
     */
    public static final Set<Descriptor> SHAPE_DESCRIPTORS = DescriptorPresetOption.extend(DescriptorPresetOption.COMPOSITION_DESCRIPTORS,
            Descriptor.PETITJEAN_NUMBER, Descriptor.LONGEST_ALIPHATIC_CHAIN, Descriptor.FRACTIONAL_PSA);
    /**
     * Descriptors of the {@link #EXTENDED} preset: {@link #SHAPE_DESCRIPTORS} plus the largest pi system, hydrogen
     * bond acceptors, rule-of-five violations, double bonds and hydrogen atoms.
     */
    public static final Set<Descriptor> EXTENDED_DESCRIPTORS = DescriptorPresetOption.extend(DescriptorPresetOption.SHAPE_DESCRIPTORS,
            Descriptor.LARGEST_PI_SYSTEM, Descriptor.H_BOND_ACCEPTOR_COUNT, Descriptor.RULE_OF_FIVE, Descriptor.BOND_COUNT_DOUBLE,
            Descriptor.ATOM_COUNT_H);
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
            case CORE -> DescriptorPresetOption.CORE_DESCRIPTORS.contains(aDescriptor);
            case DRUG_LIKE -> DescriptorPresetOption.DRUG_LIKE_DESCRIPTORS.contains(aDescriptor);
            case COMPOSITION -> DescriptorPresetOption.COMPOSITION_DESCRIPTORS.contains(aDescriptor);
            case SHAPE -> DescriptorPresetOption.SHAPE_DESCRIPTORS.contains(aDescriptor);
            case EXTENDED -> DescriptorPresetOption.EXTENDED_DESCRIPTORS.contains(aDescriptor);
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
    //
    /**
     * Returns an unmodifiable set of the given descriptors and the given further descriptors, to define a curated
     * preset as superset of the previous one.
     *
     * @param aDescriptorSet descriptors of the previous preset
     * @param aDescriptorArray further descriptors
     * @return unmodifiable set
     */
    private static Set<Descriptor> extend(Set<Descriptor> aDescriptorSet, Descriptor... aDescriptorArray) {
        Set<Descriptor> tmpDescriptors = EnumSet.copyOf(aDescriptorSet);
        tmpDescriptors.addAll(Arrays.asList(aDescriptorArray));
        return Collections.unmodifiableSet(tmpDescriptors);
    }
}
