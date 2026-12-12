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

import java.util.Objects;

/**
 * Choice of the features that describe the molecules of a clustering or a descriptor calculation, as offered by the
 * combo box beside "Descriptors" and "Cluster": exactly the descriptors of one preset (no fingerprint), exactly one
 * fingerprint (no descriptors; its parameters come from the settings), or the features defined in the clustering
 * settings ("as in settings": the descriptor selection, the fingerprint switches and, for a fragmentation, the switch
 * of the fragment fingerprint). The clustering service resolves a choice into feature sources, see
 * {@link de.unijena.cheminf.mortar.model.clustering.ClusteringService}.
 * <p>
 * A choice is persisted as its key: the preset key for a preset (see {@link DescriptorPreset#key()}), otherwise one of
 * the constant keys of the other kinds.
 *
 * @param kind kind of the choice
 * @param presetKey key of the descriptor preset for {@link Kind#PRESET}, null for the other kinds
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public record FeatureChoice(Kind kind, String presetKey) {
    //<editor-fold desc="Enum Kind" defaultstate="collapsed">
    /**
     * Kinds of a feature choice.
     */
    public enum Kind {
        /**
         * Exactly the descriptors of a preset, no fingerprint.
         */
        PRESET(null, null),
        /**
         * Exactly the circular fingerprint of the settings (type, radius, size), no descriptors.
         */
        CIRCULAR_FINGERPRINT("FINGERPRINT:CIRCULAR", "FeatureChoice.circularFingerprint"),
        /**
         * Exactly the MACCS keys, no descriptors.
         */
        MACCS_FINGERPRINT("FINGERPRINT:MACCS", "FeatureChoice.maccsFingerprint"),
        /**
         * Exactly the PubChem fingerprint, no descriptors.
         */
        PUBCHEM_FINGERPRINT("FINGERPRINT:PUBCHEM", "FeatureChoice.pubChemFingerprint"),
        /**
         * Exactly the fragment fingerprint of the fragmentation (with the limits of the settings), no descriptors; only
         * for a fragmentation.
         */
        FRAGMENT_FINGERPRINT("FINGERPRINT:FRAGMENT", "FeatureChoice.fragmentFingerprint"),
        /**
         * The features defined in the clustering settings.
         */
        AS_IN_SETTINGS("AS_IN_SETTINGS", "FeatureChoice.asInSettings");
        //
        /**
         * Persisted key, null for {@link #PRESET} (the preset key is used).
         */
        private final String key;
        /**
         * Beginning of the message keys of display name (".displayName") and tooltip (".tooltip"), null for
         * {@link #PRESET} (the preset has its own).
         */
        private final String messageKey;
        //
        /**
         * Constructor.
         *
         * @param aKey persisted key, null for a preset
         * @param aMessageKey beginning of the message keys, null for a preset
         */
        Kind(String aKey, String aMessageKey) {
            this.key = aKey;
            this.messageKey = aMessageKey;
        }
        //
        /**
         * Returns the language-specific display name of a kind other than {@link #PRESET}.
         *
         * @return display name
         * @throws UnsupportedOperationException for {@link #PRESET}
         */
        public String getDisplayName() throws UnsupportedOperationException {
            if (this.messageKey == null) {
                throw new UnsupportedOperationException("A preset has the display name of the preset.");
            }
            return Message.get(this.messageKey + ".displayName");
        }
        //
        /**
         * Returns the language-specific tooltip text of a kind other than {@link #PRESET}; it may contain format
         * specifiers for the current parameters.
         *
         * @return tooltip text or format
         * @throws UnsupportedOperationException for {@link #PRESET}
         */
        public String getTooltipText() throws UnsupportedOperationException {
            if (this.messageKey == null) {
                throw new UnsupportedOperationException("A preset has the tooltip of the preset.");
            }
            return Message.get(this.messageKey + ".tooltip");
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Choice of the circular fingerprint.
     */
    public static final FeatureChoice CIRCULAR_FINGERPRINT = new FeatureChoice(Kind.CIRCULAR_FINGERPRINT, null);
    /**
     * Choice of the MACCS keys.
     */
    public static final FeatureChoice MACCS_FINGERPRINT = new FeatureChoice(Kind.MACCS_FINGERPRINT, null);
    /**
     * Choice of the PubChem fingerprint.
     */
    public static final FeatureChoice PUBCHEM_FINGERPRINT = new FeatureChoice(Kind.PUBCHEM_FINGERPRINT, null);
    /**
     * Choice of the fragment fingerprint.
     */
    public static final FeatureChoice FRAGMENT_FINGERPRINT = new FeatureChoice(Kind.FRAGMENT_FINGERPRINT, null);
    /**
     * Choice of the features of the settings.
     */
    public static final FeatureChoice AS_IN_SETTINGS = new FeatureChoice(Kind.AS_IN_SETTINGS, null);
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Compact constructor that checks the parameters.
     *
     * @throws NullPointerException if the kind is null, or the preset key is null for a preset
     * @throws IllegalArgumentException if a preset key is given for another kind
     */
    public FeatureChoice {
        Objects.requireNonNull(kind, "Given kind is null.");
        if (kind == Kind.PRESET) {
            Objects.requireNonNull(presetKey, "Given preset key is null.");
        } else if (presetKey != null) {
            throw new IllegalArgumentException("A preset key is only given for the kind " + Kind.PRESET + ".");
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns the persisted key of this choice: the preset key for a preset, the key of the kind otherwise.
     *
     * @return key
     */
    public String key() {
        return this.kind == Kind.PRESET ? this.presetKey : this.kind.key;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods" defaultstate="collapsed">
    /**
     * Returns the choice of the preset with the given key.
     *
     * @param aPresetKey preset key, see {@link DescriptorPreset#key()}
     * @return choice
     * @throws NullPointerException if the key is null
     */
    public static FeatureChoice ofPreset(String aPresetKey) throws NullPointerException {
        return new FeatureChoice(Kind.PRESET, aPresetKey);
    }
    //
    /**
     * Returns the choice with the given persisted key: one of the constant keys of the kinds other than
     * {@link Kind#PRESET}, otherwise a preset choice with this key (whether the preset exists is not checked).
     *
     * @param aKey persisted key
     * @return choice, null if the key is null or blank
     */
    public static FeatureChoice fromKey(String aKey) {
        if (aKey == null || aKey.isBlank()) {
            return null;
        }
        for (Kind tmpKind : Kind.values()) {
            if (aKey.equals(tmpKind.key)) {
                return new FeatureChoice(tmpKind, null);
            }
        }
        return FeatureChoice.ofPreset(aKey);
    }
    //</editor-fold>
}
