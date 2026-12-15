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

package de.unijena.cheminf.mortar.model.fragmentation.algorithm;

import de.unijena.cheminf.mortar.gui.util.GuiUtil;
import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.io.Importer;
import de.unijena.cheminf.mortar.model.util.BasicDefinitions;
import de.unijena.cheminf.mortar.model.util.ChemUtil;
import de.unijena.cheminf.mortar.model.util.CollectionUtil;
import de.unijena.cheminf.mortar.model.util.IDisplayEnum;
import de.unijena.cheminf.mortar.model.util.SimpleIDisplayEnumConstantProperty;

import javafx.beans.property.Property;
import javafx.beans.property.SimpleBooleanProperty;
import javafx.beans.property.SimpleIntegerProperty;

import org.openscience.cdk.aromaticity.Aromaticity;
import org.openscience.cdk.aromaticity.ElectronDonation;
import org.openscience.cdk.aromaticity.Kekulization;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.graph.Cycles;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IPseudoAtom;
import org.openscience.cdk.tools.CDKHydrogenAdder;
import org.openscience.cdk.tools.manipulator.AtomContainerManipulator;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Extracts the ring substituents of a molecule following the substituent analyses of P. Ertl (see references below).
 * This class makes the CDK-only {@link ErtlSubstituentExtractor} available in MORTAR; the algorithm itself is
 * documented in detail there.
 *
 * <p><b>Algorithm.</b> Every exocyclic single bond at a ring atom is cut on its own ("1-cut" principle, all other bonds
 * stay intact), and the part of the molecule that is separated from the ring by this cut is a substituent candidate.
 * For a bond between a ring atom and a chain atom, only the chain side is a candidate (toluene gives methyl, never
 * phenyl); for a bond between two ring atoms (e.g. the biaryl bond), both sides are candidates. A candidate is accepted
 * if its heavy atom count lies within the set limits and, optionally, relates to the heavy atom count of the remaining
 * part of the molecule (the "core") as set. Since every bond is cut on its own, composite substituents stay whole (e.g.
 * 4-fluorophenyl), while their own ring substituents (e.g. fluoro) are extracted additionally by their own cuts. There
 * is no deduplication by default: mesitylene gives three methyl fragments, so the fragment frequencies keep the
 * multiplicities of the substituents in a molecule. Disconnected parts of the input, e.g. counter ions, never appear
 * in a fragment.
 *
 * <p><b>Preparation.</b> Before the extraction, a clone of the molecule is prepared: missing implicit hydrogen counts
 * are set, a Kekulé structure is assigned to bonds of unset order (e.g. the aromatic bonds of a molecule whose
 * kekulization failed on import), explicit hydrogen atoms are suppressed, rings are marked, and aromaticity is perceived
 * with the Daylight model (the existing aromaticity flags are replaced). This makes the fragment SMILES codes
 * independent of the Kekulé structure and the aromaticity flags of the input, e.g. phenyl is always written as
 * *c1ccccc1. Aromatic bonds and ring bonds are never cut. After the extraction, the aromaticity of every fragment is
 * perceived again, which only changes a fragment whose ring lost an exocyclic double bond that took part in its
 * aromaticity (only possible with the setting for cutting exocyclic double bonds, e.g. 2-pyridone).
 *
 * <p><b>Settings.</b>
 * <ul>
 *     <li>Maximum and minimum substituent heavy atom count (default 12 and 1): limits of the size of a substituent;
 *     hydrogen atoms and attachment pseudo atoms are not counted. The default of 12 corresponds to the substituents
 *     of bioactive molecules; the list of natural product substituents published with the second paper contains
 *     substituents with up to 15 heavy atoms and is only reproduced completely with a maximum of 15.</li>
 *     <li>Substituent size relation (default: no restriction): optionally, a substituent must not be larger than, or
 *     must be smaller than, the core. Without restriction, only the absolute limits apply, so e.g. biphenyl gives phenyl
 *     twice, 4-fluorobiphenyl gives fluoro, phenyl and 4-fluorophenyl, dodecylbenzene gives dodecyl, and
 *     diphenylmethane gives benzyl twice; toluene still gives only methyl because of the ring-chain rule.</li>
 *     <li>Cut ring-ring bonds (default true): whether exocyclic bonds between two ring atoms are cut.</li>
 *     <li>Cut exocyclic double bonds (default false): whether exocyclic double bonds at ring atoms (e.g. the C=O of a
 *     cyclic ketone) are cut in addition to single bonds.</li>
 *     <li>Fragment saturation (default: attachment point pseudo atom): the open valence at the cut atom is marked with
 *     a pseudo atom (written as * in SMILES) or saturated with implicit hydrogen atoms.</li>
 *     <li>Include core fragments (default false): whether the core of every cut is returned directly after its
 *     substituent. Core fragments are large and mostly unique, they are mainly useful for a (core, substituent)
 *     analysis, e.g. of matched molecular pairs. Note that MORTAR merges fragments with the same unique SMILES code,
 *     whatever their category: a core that has the same structure as a substituent is counted together with it and
 *     shown with the category of the first occurrence. This is the case for every ring-ring bond whose two sides are
 *     both accepted as substituents, e.g. biphenyl then gives phenyl with a frequency of four (two substituents and
 *     two cores) instead of two. So fragment frequencies are only substituent frequencies if the cores are not
 *     included.</li>
 *     <li>Preserve stereochemistry (default true): whether stereo elements are transferred to the fragments; a
 *     stereocentre at the attachment point keeps its configuration with the pseudo atom in place of the cut-off
 *     part.</li>
 *     <li>Deduplicate per molecule (default false): whether only the first occurrence of every fragment (by unique,
 *     stereo-aware SMILES code and fragment category) is returned per molecule. This must stay off if fragment
 *     frequencies or count fingerprints are to reflect the multiplicities of substituents. The comparison always
 *     regards the stereochemistry that the fragments carry, the fragmenter does not know the global MORTAR setting
 *     for regarding stereochemistry: if that setting is switched off while stereochemistry is preserved here,
 *     fragments that differ only in their configuration are both returned and then counted as one fragment with a
 *     frequency of two. Switch off the preservation of stereochemistry in that case.</li>
 * </ul>
 * The defaults of all settings that the {@link ErtlSubstituentExtractor} knows are taken from its
 * {@link ErtlSubstituentExtractor.Settings} constants.
 *
 * <p><b>Result.</b> The fragments are returned in the order of the cut bonds in the molecule, each substituent directly
 * followed by its core if the cores are included. Every fragment carries the property
 * {@link IMoleculeFragmenter#FRAGMENT_CATEGORY_PROPERTY_KEY} with the value {@link #FRAGMENT_CATEGORY_SUBSTITUENT_VALUE}
 * or {@link #FRAGMENT_CATEGORY_CORE_VALUE}. Molecules without ring atoms or without an accepted cut give no fragments
 * (they are not returned unchanged).
 *
 * <p><b>Deliberate limits.</b> There is no tautomer or charge standardisation (e.g. a charge-separated nitro group stays
 * as given), no special handling of metals or other inorganic atoms, and no minimum core size. Exocyclic double bonds
 * (e.g. of lactams, pyridones, and quinones) are not cut by default. Pseudo atoms of the input (e.g. attachment points of
 * a preceding fragmentation in a pipeline) are never cut off and not counted as heavy atoms. Elements of stereochemistry
 * that cannot be represented in a fragment (e.g. an atropisomeric axis on a cut bond) are dropped.
 *
 * <p><b>Thread safety.</b> A new {@link ErtlSubstituentExtractor} is created from the current settings for every
 * molecule, so the fragmentation uses no mutable shared state and an instance gives deterministic results if it is
 * used from several threads (as long as its settings are not changed meanwhile).
 *
 * <p>References:
 * <ul>
 *     <li>P. Ertl, "A Cheminformatics Analysis of Substituents in Bioactive Molecules and Their Bioisosteric
 *     Replacement Network", J. Chem. Inf. Model. 2026, 66 (22), 14597-14602,
 *     <a href="https://doi.org/10.1021/acs.jcim.6c03454">DOI: 10.1021/acs.jcim.6c03454</a></li>
 *     <li>P. Ertl, "Structural diversity and chemical space of natural product substituents across different organism
 *     groups", Bioorg. Med. Chem. 2027, 144, 118847 (published online in November 2026),
 *     <a href="https://doi.org/10.1016/j.bmc.2026.118847">DOI: 10.1016/j.bmc.2026.118847</a></li>
 * </ul>
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class ErtlSubstituentFragmenter implements IMoleculeFragmenter {
    //<editor-fold desc="Enum SizeRelationOption">
    /**
     * Enumeration of the required relations between the heavy atom counts of a substituent and its core, wrapping
     * {@link ErtlSubstituentExtractor.SizeRelation}.
     */
    public enum SizeRelationOption implements IDisplayEnum {
        /**
         * The heavy atom count of the core is not considered, only the absolute limits apply.
         */
        NO_RESTRICTION(ErtlSubstituentExtractor.SizeRelation.NONE,
                Message.get("ErtlSubstituentFragmenter.SizeRelationOption.noRestriction.displayName"),
                Message.get("ErtlSubstituentFragmenter.SizeRelationOption.noRestriction.tooltip")),
        /**
         * The substituent must not have more heavy atoms than the core.
         */
        SMALLER_OR_EQUAL_TO_CORE(ErtlSubstituentExtractor.SizeRelation.SMALLER_OR_EQUAL_TO_CORE,
                Message.get("ErtlSubstituentFragmenter.SizeRelationOption.smallerOrEqualToCore.displayName"),
                Message.get("ErtlSubstituentFragmenter.SizeRelationOption.smallerOrEqualToCore.tooltip")),
        /**
         * The substituent must have fewer heavy atoms than the core.
         */
        SMALLER_THAN_CORE(ErtlSubstituentExtractor.SizeRelation.SMALLER_THAN_CORE,
                Message.get("ErtlSubstituentFragmenter.SizeRelationOption.smallerThanCore.displayName"),
                Message.get("ErtlSubstituentFragmenter.SizeRelationOption.smallerThanCore.tooltip"));
        /**
         * The wrapped size relation of the extractor.
         */
        private final ErtlSubstituentExtractor.SizeRelation sizeRelation;
        /**
         * Language-specific name for display in GUI.
         */
        private final String displayName;
        /**
         * Language-specific tooltip text for display in GUI.
         */
        private final String tooltip;
        /**
         * Constructor.
         *
         * @param aSizeRelation wrapped size relation of the extractor
         * @param aDisplayName display name
         * @param aTooltip tooltip text
         */
        private SizeRelationOption(ErtlSubstituentExtractor.SizeRelation aSizeRelation, String aDisplayName,
                                   String aTooltip) {
            this.sizeRelation = aSizeRelation;
            this.displayName = aDisplayName;
            this.tooltip = aTooltip;
        }
        //
        /**
         * Returns the wrapped size relation of the extractor.
         *
         * @return size relation
         */
        public ErtlSubstituentExtractor.SizeRelation getSizeRelation() {
            return this.sizeRelation;
        }
        //
        /**
         * Returns the option that wraps the given size relation of the extractor.
         *
         * @param aSizeRelation size relation of the extractor
         * @return the respective option
         * @throws NullPointerException if the size relation is null
         * @throws IllegalArgumentException if no option wraps the size relation
         */
        public static SizeRelationOption fromSizeRelation(ErtlSubstituentExtractor.SizeRelation aSizeRelation)
                throws NullPointerException, IllegalArgumentException {
            Objects.requireNonNull(aSizeRelation, "Given size relation is null.");
            for (SizeRelationOption tmpOption : SizeRelationOption.values()) {
                if (tmpOption.sizeRelation == aSizeRelation) {
                    return tmpOption;
                }
            }
            throw new IllegalArgumentException("No option for size relation " + aSizeRelation + ".");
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
    //</editor-fold>
    //
    //<editor-fold desc="Enum SaturationOption">
    /**
     * Enumeration of the ways to saturate the open valence at the cut atom of a fragment, wrapping
     * {@link ErtlSubstituentExtractor.AttachmentMode}.
     */
    public enum SaturationOption implements IDisplayEnum {
        /**
         * The attachment point is marked with a pseudo atom, written as '*' in SMILES.
         */
        ATTACHMENT_POINT_PSEUDO_ATOM(ErtlSubstituentExtractor.AttachmentMode.PSEUDO_ATOM,
                Message.get("ErtlSubstituentFragmenter.SaturationOption.attachmentPointPseudoAtom.displayName"),
                Message.get("ErtlSubstituentFragmenter.SaturationOption.attachmentPointPseudoAtom.tooltip")),
        /**
         * The open valence is saturated with implicit hydrogen atoms.
         */
        HYDROGEN_SATURATION(ErtlSubstituentExtractor.AttachmentMode.HYDROGEN,
                Message.get("ErtlSubstituentFragmenter.SaturationOption.hydrogenSaturation.displayName"),
                Message.get("ErtlSubstituentFragmenter.SaturationOption.hydrogenSaturation.tooltip"));
        /**
         * The wrapped attachment mode of the extractor.
         */
        private final ErtlSubstituentExtractor.AttachmentMode attachmentMode;
        /**
         * Language-specific name for display in GUI.
         */
        private final String displayName;
        /**
         * Language-specific tooltip text for display in GUI.
         */
        private final String tooltip;
        /**
         * Constructor.
         *
         * @param anAttachmentMode wrapped attachment mode of the extractor
         * @param aDisplayName display name
         * @param aTooltip tooltip text
         */
        private SaturationOption(ErtlSubstituentExtractor.AttachmentMode anAttachmentMode, String aDisplayName,
                                 String aTooltip) {
            this.attachmentMode = anAttachmentMode;
            this.displayName = aDisplayName;
            this.tooltip = aTooltip;
        }
        //
        /**
         * Returns the wrapped attachment mode of the extractor.
         *
         * @return attachment mode
         */
        public ErtlSubstituentExtractor.AttachmentMode getAttachmentMode() {
            return this.attachmentMode;
        }
        //
        /**
         * Returns the option that wraps the given attachment mode of the extractor.
         *
         * @param anAttachmentMode attachment mode of the extractor
         * @return the respective option
         * @throws NullPointerException if the attachment mode is null
         * @throws IllegalArgumentException if no option wraps the attachment mode
         */
        public static SaturationOption fromAttachmentMode(ErtlSubstituentExtractor.AttachmentMode anAttachmentMode)
                throws NullPointerException, IllegalArgumentException {
            Objects.requireNonNull(anAttachmentMode, "Given attachment mode is null.");
            for (SaturationOption tmpOption : SaturationOption.values()) {
                if (tmpOption.attachmentMode == anAttachmentMode) {
                    return tmpOption;
                }
            }
            throw new IllegalArgumentException("No option for attachment mode " + anAttachmentMode + ".");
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
    //</editor-fold>
    //
    //<editor-fold desc="Public static final constants">
    /**
     * Name of the algorithm.
     */
    public static final String ALGORITHM_NAME = "Ertl substituent fragmenter";
    /**
     * Substituent fragments are assigned this value for the property with key
     * {@link IMoleculeFragmenter#FRAGMENT_CATEGORY_PROPERTY_KEY}.
     */
    public static final String FRAGMENT_CATEGORY_SUBSTITUENT_VALUE = "ESFragmenter.Substituent";
    /**
     * Core fragments are assigned this value for the property with key
     * {@link IMoleculeFragmenter#FRAGMENT_CATEGORY_PROPERTY_KEY}.
     */
    public static final String FRAGMENT_CATEGORY_CORE_VALUE = "ESFragmenter.Core";
    /**
     * Default maximum heavy atom count of a substituent, see
     * {@link ErtlSubstituentExtractor.Settings#MAX_SUBSTITUENT_HEAVY_ATOMS_DEFAULT}.
     */
    public static final int MAXIMUM_SUBSTITUENT_HEAVY_ATOM_COUNT_SETTING_DEFAULT
            = ErtlSubstituentExtractor.Settings.MAX_SUBSTITUENT_HEAVY_ATOMS_DEFAULT;
    /**
     * Default minimum heavy atom count of a substituent, see
     * {@link ErtlSubstituentExtractor.Settings#MIN_SUBSTITUENT_HEAVY_ATOMS_DEFAULT}.
     */
    public static final int MINIMUM_SUBSTITUENT_HEAVY_ATOM_COUNT_SETTING_DEFAULT
            = ErtlSubstituentExtractor.Settings.MIN_SUBSTITUENT_HEAVY_ATOMS_DEFAULT;
    /**
     * Default size relation between substituent and core, see
     * {@link ErtlSubstituentExtractor.Settings#SIZE_RELATION_DEFAULT}.
     */
    public static final SizeRelationOption SIZE_RELATION_SETTING_DEFAULT
            = SizeRelationOption.fromSizeRelation(ErtlSubstituentExtractor.Settings.SIZE_RELATION_DEFAULT);
    /**
     * Default setting for cutting ring-ring bonds, see
     * {@link ErtlSubstituentExtractor.Settings#CUT_RING_RING_BONDS_DEFAULT}.
     */
    public static final boolean CUT_RING_RING_BONDS_SETTING_DEFAULT
            = ErtlSubstituentExtractor.Settings.CUT_RING_RING_BONDS_DEFAULT;
    /**
     * Default setting for cutting exocyclic double bonds, see
     * {@link ErtlSubstituentExtractor.Settings#CUT_EXOCYCLIC_DOUBLE_BONDS_DEFAULT}.
     */
    public static final boolean CUT_EXOCYCLIC_DOUBLE_BONDS_SETTING_DEFAULT
            = ErtlSubstituentExtractor.Settings.CUT_EXOCYCLIC_DOUBLE_BONDS_DEFAULT;
    /**
     * Default saturation option, see {@link ErtlSubstituentExtractor.Settings#ATTACHMENT_MODE_DEFAULT}.
     */
    public static final SaturationOption SATURATION_SETTING_DEFAULT
            = SaturationOption.fromAttachmentMode(ErtlSubstituentExtractor.Settings.ATTACHMENT_MODE_DEFAULT);
    /**
     * Default setting for including the core fragments, see
     * {@link ErtlSubstituentExtractor.Settings#BUILD_CORES_DEFAULT}.
     */
    public static final boolean INCLUDE_CORES_SETTING_DEFAULT = ErtlSubstituentExtractor.Settings.BUILD_CORES_DEFAULT;
    /**
     * Default setting for preserving stereochemistry, see
     * {@link ErtlSubstituentExtractor.Settings#PRESERVE_STEREOCHEMISTRY_DEFAULT}.
     */
    public static final boolean PRESERVE_STEREOCHEMISTRY_SETTING_DEFAULT
            = ErtlSubstituentExtractor.Settings.PRESERVE_STEREOCHEMISTRY_DEFAULT;
    /**
     * Default setting for the deduplication of the fragments per molecule; false, so that the fragment frequencies keep
     * the multiplicities of the substituents in a molecule.
     */
    public static final boolean DEDUPLICATE_SETTING_DEFAULT = false;
    //</editor-fold>
    //
    //<editor-fold desc="Private static final constants">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(ErtlSubstituentFragmenter.class.getName());
    /**
     * Daylight aromaticity model used for the preparation of the molecules and the fragments; the instance holds no
     * state that is changed by its use, so it can be shared between threads.
     */
    private static final Aromaticity AROMATICITY = new Aromaticity(ElectronDonation.daylight(),
            Cycles.or(Cycles.all(), Cycles.relevant()));
    /**
     * Number of settings of this fragmenter.
     */
    private static final int NUMBER_OF_SETTINGS = 9;
    //</editor-fold>
    //
    //<editor-fold desc="Private final variables">
    //the settings are documented at their property methods (a Javadoc comment here would duplicate it for javadoc)
    //maximum heavy atom count of a substituent
    private final SimpleIntegerProperty maximumSubstituentHeavyAtomCountSetting;
    //minimum heavy atom count of a substituent
    private final SimpleIntegerProperty minimumSubstituentHeavyAtomCountSetting;
    //size relation between substituent and core
    private final SimpleIDisplayEnumConstantProperty sizeRelationSetting;
    //cutting of ring-ring bonds
    private final SimpleBooleanProperty cutRingRingBondsSetting;
    //cutting of exocyclic double bonds
    private final SimpleBooleanProperty cutExocyclicDoubleBondsSetting;
    //saturation of the open valence at the cut atom
    private final SimpleIDisplayEnumConstantProperty saturationSetting;
    //inclusion of the core fragments
    private final SimpleBooleanProperty includeCoresSetting;
    //preservation of stereochemistry
    private final SimpleBooleanProperty preserveStereochemistrySetting;
    //deduplication of the fragments per molecule
    private final SimpleBooleanProperty deduplicateSetting;
    /**
     * All settings of this fragmenter, encapsulated in JavaFX properties for binding in GUI.
     */
    private final List<Property<?>> settings;
    /**
     * Map to store pairs of {@literal <setting name, tooltip text>}.
     */
    private final HashMap<String, String> settingNameTooltipTextMap;
    /**
     * Map to store pairs of {@literal <setting name, display name>}.
     */
    private final HashMap<String, String> settingNameDisplayNameMap;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor">
    /**
     * Constructor, all settings are initialised with their default values as declared in the respective public
     * constants.
     */
    public ErtlSubstituentFragmenter() {
        int tmpInitialCapacityForSettingNameMaps = CollectionUtil.calculateInitialHashCollectionCapacity(
                ErtlSubstituentFragmenter.NUMBER_OF_SETTINGS,
                BasicDefinitions.DEFAULT_HASH_COLLECTION_LOAD_FACTOR);
        this.settingNameTooltipTextMap = new HashMap<>(tmpInitialCapacityForSettingNameMaps,
                BasicDefinitions.DEFAULT_HASH_COLLECTION_LOAD_FACTOR);
        this.settingNameDisplayNameMap = new HashMap<>(tmpInitialCapacityForSettingNameMaps,
                BasicDefinitions.DEFAULT_HASH_COLLECTION_LOAD_FACTOR);
        this.maximumSubstituentHeavyAtomCountSetting = new SimpleIntegerProperty(this,
                "Maximum substituent heavy atom count setting",
                ErtlSubstituentFragmenter.MAXIMUM_SUBSTITUENT_HEAVY_ATOM_COUNT_SETTING_DEFAULT) {
            @Override
            public void set(int newValue) throws IllegalArgumentException {
                try {
                    ErtlSubstituentFragmenter.checkSubstituentHeavyAtomCountIsPositive(newValue, "maximum");
                } catch (IllegalArgumentException anException) {
                    ErtlSubstituentFragmenter.this.showIllegalSettingValueAlert(anException);
                    //re-throws the exception to properly reset the binding
                    throw anException;
                }
                //a maximum below the minimum is not rejected but lowers the minimum, so that the two properties can be
                //set in any order, e.g. when the settings dialog resets them one after the other on cancel
                if (newValue < ErtlSubstituentFragmenter.this.minimumSubstituentHeavyAtomCountSetting.get()) {
                    ErtlSubstituentFragmenter.this.minimumSubstituentHeavyAtomCountSetting.set(newValue);
                }
                super.set(newValue);
            }
        };
        this.minimumSubstituentHeavyAtomCountSetting = new SimpleIntegerProperty(this,
                "Minimum substituent heavy atom count setting",
                ErtlSubstituentFragmenter.MINIMUM_SUBSTITUENT_HEAVY_ATOM_COUNT_SETTING_DEFAULT) {
            @Override
            public void set(int newValue) throws IllegalArgumentException {
                try {
                    ErtlSubstituentFragmenter.checkSubstituentHeavyAtomCountIsPositive(newValue, "minimum");
                } catch (IllegalArgumentException anException) {
                    ErtlSubstituentFragmenter.this.showIllegalSettingValueAlert(anException);
                    //re-throws the exception to properly reset the binding
                    throw anException;
                }
                //a minimum above the maximum is not rejected but raises the maximum, see the maximum property
                if (newValue > ErtlSubstituentFragmenter.this.maximumSubstituentHeavyAtomCountSetting.get()) {
                    ErtlSubstituentFragmenter.this.maximumSubstituentHeavyAtomCountSetting.set(newValue);
                }
                super.set(newValue);
            }
        };
        this.sizeRelationSetting = new SimpleIDisplayEnumConstantProperty(this,
                "Substituent size relation setting",
                ErtlSubstituentFragmenter.SIZE_RELATION_SETTING_DEFAULT,
                SizeRelationOption.class) {
            @Override
            public void set(IDisplayEnum newValue) throws NullPointerException, IllegalArgumentException {
                try {
                    //call to super.set() for parameter checks
                    super.set(newValue);
                } catch (NullPointerException | IllegalArgumentException anException) {
                    ErtlSubstituentFragmenter.this.showIllegalSettingValueAlert(anException);
                    //re-throws the exception to properly reset the binding
                    throw anException;
                }
            }
        };
        this.cutRingRingBondsSetting = new SimpleBooleanProperty(this,
                "Cut ring-ring bonds setting",
                ErtlSubstituentFragmenter.CUT_RING_RING_BONDS_SETTING_DEFAULT);
        this.cutExocyclicDoubleBondsSetting = new SimpleBooleanProperty(this,
                "Cut exocyclic double bonds setting",
                ErtlSubstituentFragmenter.CUT_EXOCYCLIC_DOUBLE_BONDS_SETTING_DEFAULT);
        this.saturationSetting = new SimpleIDisplayEnumConstantProperty(this,
                "Fragment saturation setting",
                ErtlSubstituentFragmenter.SATURATION_SETTING_DEFAULT,
                SaturationOption.class) {
            @Override
            public void set(IDisplayEnum newValue) throws NullPointerException, IllegalArgumentException {
                try {
                    //call to super.set() for parameter checks
                    super.set(newValue);
                } catch (NullPointerException | IllegalArgumentException anException) {
                    ErtlSubstituentFragmenter.this.showIllegalSettingValueAlert(anException);
                    //re-throws the exception to properly reset the binding
                    throw anException;
                }
            }
        };
        this.includeCoresSetting = new SimpleBooleanProperty(this,
                "Include core fragments setting",
                ErtlSubstituentFragmenter.INCLUDE_CORES_SETTING_DEFAULT);
        this.preserveStereochemistrySetting = new SimpleBooleanProperty(this,
                "Preserve stereochemistry setting",
                ErtlSubstituentFragmenter.PRESERVE_STEREOCHEMISTRY_SETTING_DEFAULT);
        this.deduplicateSetting = new SimpleBooleanProperty(this,
                "Deduplicate fragments per molecule setting",
                ErtlSubstituentFragmenter.DEDUPLICATE_SETTING_DEFAULT);
        //the properties of minimum and maximum keep the range consistent themselves, so the order of the two in this
        //list does not matter for restoring persisted settings or resetting them in the settings dialog
        this.settings = new ArrayList<>(ErtlSubstituentFragmenter.NUMBER_OF_SETTINGS);
        this.addSetting(this.maximumSubstituentHeavyAtomCountSetting, "maxSubstituentHeavyAtomCountSetting");
        this.addSetting(this.minimumSubstituentHeavyAtomCountSetting, "minSubstituentHeavyAtomCountSetting");
        this.addSetting(this.sizeRelationSetting, "sizeRelationSetting");
        this.addSetting(this.cutRingRingBondsSetting, "cutRingRingBondsSetting");
        this.addSetting(this.cutExocyclicDoubleBondsSetting, "cutExocyclicDoubleBondsSetting");
        this.addSetting(this.saturationSetting, "saturationSetting");
        this.addSetting(this.includeCoresSetting, "includeCoresSetting");
        this.addSetting(this.preserveStereochemistrySetting, "preserveStereochemistrySetting");
        this.addSetting(this.deduplicateSetting, "deduplicateSetting");
    }
    //</editor-fold>
    //
    //<editor-fold desc="Public properties get">
    /**
     * Returns the maximum heavy atom count of a substituent (inclusive); hydrogen atoms and attachment pseudo atoms
     * are not counted.
     *
     * @return maximum substituent heavy atom count
     */
    public int getMaximumSubstituentHeavyAtomCountSetting() {
        return this.maximumSubstituentHeavyAtomCountSetting.get();
    }
    //
    /**
     * Returns the property object of the maximum substituent heavy atom count setting that can be used to configure
     * this setting. Values smaller than 1 are rejected. Unlike
     * {@link #setMaximumSubstituentHeavyAtomCountSetting(int)}, the property does not reject a value smaller than the
     * current minimum but lowers the minimum to the same value, so that the properties of minimum and maximum can be
     * set in any order (as the settings dialog and the restoration of persisted settings do).
     *
     * @return property object of the maximum substituent heavy atom count setting
     */
    public SimpleIntegerProperty maximumSubstituentHeavyAtomCountSettingProperty() {
        return this.maximumSubstituentHeavyAtomCountSetting;
    }
    //
    /**
     * Returns the minimum heavy atom count of a substituent (inclusive); hydrogen atoms and attachment pseudo atoms
     * are not counted.
     *
     * @return minimum substituent heavy atom count
     */
    public int getMinimumSubstituentHeavyAtomCountSetting() {
        return this.minimumSubstituentHeavyAtomCountSetting.get();
    }
    //
    /**
     * Returns the property object of the minimum substituent heavy atom count setting that can be used to configure
     * this setting. Values smaller than 1 are rejected. Unlike
     * {@link #setMinimumSubstituentHeavyAtomCountSetting(int)}, the property does not reject a value larger than the
     * current maximum but raises the maximum to the same value, see
     * {@link #maximumSubstituentHeavyAtomCountSettingProperty()}.
     *
     * @return property object of the minimum substituent heavy atom count setting
     */
    public SimpleIntegerProperty minimumSubstituentHeavyAtomCountSettingProperty() {
        return this.minimumSubstituentHeavyAtomCountSetting;
    }
    //
    /**
     * Returns the currently set relation between the heavy atom counts of substituent and core.
     *
     * @return size relation option
     */
    public SizeRelationOption getSizeRelationSetting() {
        return (SizeRelationOption) this.sizeRelationSetting.get();
    }
    //
    /**
     * Returns the property object of the size relation setting that can be used to configure this setting.
     *
     * @return property object of the size relation setting
     */
    public SimpleIDisplayEnumConstantProperty sizeRelationSettingProperty() {
        return this.sizeRelationSetting;
    }
    //
    /**
     * Returns whether exocyclic bonds between two ring atoms (e.g. biaryl bonds) are cut.
     *
     * @return true if ring-ring bonds are cut
     */
    public boolean getCutRingRingBondsSetting() {
        return this.cutRingRingBondsSetting.get();
    }
    //
    /**
     * Returns the property object of the setting for cutting ring-ring bonds.
     *
     * @return property object of the setting
     */
    public SimpleBooleanProperty cutRingRingBondsSettingProperty() {
        return this.cutRingRingBondsSetting;
    }
    //
    /**
     * Returns whether exocyclic double bonds at ring atoms are cut in addition to single bonds.
     *
     * @return true if exocyclic double bonds are cut
     */
    public boolean getCutExocyclicDoubleBondsSetting() {
        return this.cutExocyclicDoubleBondsSetting.get();
    }
    //
    /**
     * Returns the property object of the setting for cutting exocyclic double bonds.
     *
     * @return property object of the setting
     */
    public SimpleBooleanProperty cutExocyclicDoubleBondsSettingProperty() {
        return this.cutExocyclicDoubleBondsSetting;
    }
    //
    /**
     * Returns the currently set option for the saturation of the open valence at the cut atom.
     *
     * @return saturation option
     */
    public SaturationOption getSaturationSetting() {
        return (SaturationOption) this.saturationSetting.get();
    }
    //
    /**
     * Returns the property object of the saturation setting that can be used to configure this setting.
     *
     * @return property object of the saturation setting
     */
    public SimpleIDisplayEnumConstantProperty saturationSettingProperty() {
        return this.saturationSetting;
    }
    //
    /**
     * Returns whether the core of every cut is returned directly after its substituent.
     *
     * @return true if the core fragments are included
     */
    public boolean getIncludeCoresSetting() {
        return this.includeCoresSetting.get();
    }
    //
    /**
     * Returns the property object of the setting for including the core fragments.
     *
     * @return property object of the setting
     */
    public SimpleBooleanProperty includeCoresSettingProperty() {
        return this.includeCoresSetting;
    }
    //
    /**
     * Returns whether stereo elements are transferred to the fragments.
     *
     * @return true if stereochemistry is preserved
     */
    public boolean getPreserveStereochemistrySetting() {
        return this.preserveStereochemistrySetting.get();
    }
    //
    /**
     * Returns the property object of the setting for preserving stereochemistry.
     *
     * @return property object of the setting
     */
    public SimpleBooleanProperty preserveStereochemistrySettingProperty() {
        return this.preserveStereochemistrySetting;
    }
    //
    /**
     * Returns whether only the first occurrence of every fragment (by unique SMILES code and category) is returned
     * per molecule.
     *
     * @return true if the fragments are deduplicated per molecule
     */
    public boolean getDeduplicateSetting() {
        return this.deduplicateSetting.get();
    }
    //
    /**
     * Returns the property object of the deduplication setting.
     *
     * @return property object of the setting
     */
    public SimpleBooleanProperty deduplicateSettingProperty() {
        return this.deduplicateSetting;
    }
    //</editor-fold>
    //
    //<editor-fold desc="Public properties set">
    /**
     * Sets the maximum heavy atom count of a substituent (inclusive).
     *
     * @param aCount maximum substituent heavy atom count
     * @throws IllegalArgumentException if the count is smaller than 1 or smaller than the current minimum
     */
    public void setMaximumSubstituentHeavyAtomCountSetting(int aCount) throws IllegalArgumentException {
        this.checkMaximumSubstituentHeavyAtomCount(aCount);
        this.maximumSubstituentHeavyAtomCountSetting.set(aCount);
    }
    //
    /**
     * Sets the minimum heavy atom count of a substituent (inclusive).
     *
     * @param aCount minimum substituent heavy atom count
     * @throws IllegalArgumentException if the count is smaller than 1 or larger than the current maximum
     */
    public void setMinimumSubstituentHeavyAtomCountSetting(int aCount) throws IllegalArgumentException {
        this.checkMinimumSubstituentHeavyAtomCount(aCount);
        this.minimumSubstituentHeavyAtomCountSetting.set(aCount);
    }
    //
    /**
     * Sets the minimum and the maximum heavy atom count of a substituent together, in an order that cannot fail for
     * a valid range, independent of the current values.
     *
     * @param aMinimum minimum substituent heavy atom count
     * @param aMaximum maximum substituent heavy atom count
     * @throws IllegalArgumentException if the minimum is smaller than 1 or the maximum is smaller than the minimum
     */
    public void setSubstituentHeavyAtomCountRange(int aMinimum, int aMaximum) throws IllegalArgumentException {
        if (aMinimum < 1) {
            throw new IllegalArgumentException("The minimum substituent heavy atom count must be at least 1 but is "
                    + aMinimum + ".");
        }
        if (aMaximum < aMinimum) {
            throw new IllegalArgumentException("The maximum substituent heavy atom count (" + aMaximum
                    + ") must not be smaller than the minimum (" + aMinimum + ").");
        }
        if (aMinimum > this.maximumSubstituentHeavyAtomCountSetting.get()) {
            //the new minimum is above the current maximum, so the maximum must be raised first
            this.maximumSubstituentHeavyAtomCountSetting.set(aMaximum);
            this.minimumSubstituentHeavyAtomCountSetting.set(aMinimum);
        } else {
            this.minimumSubstituentHeavyAtomCountSetting.set(aMinimum);
            this.maximumSubstituentHeavyAtomCountSetting.set(aMaximum);
        }
    }
    //
    /**
     * Sets the relation between the heavy atom counts of substituent and core.
     *
     * @param anOption size relation option
     * @throws NullPointerException if the given option is null
     */
    public void setSizeRelationSetting(SizeRelationOption anOption) throws NullPointerException {
        Objects.requireNonNull(anOption, "Given size relation option is null.");
        this.sizeRelationSetting.set(anOption);
    }
    //
    /**
     * Sets whether exocyclic bonds between two ring atoms (e.g. biaryl bonds) are cut.
     *
     * @param aBoolean true if ring-ring bonds should be cut
     */
    public void setCutRingRingBondsSetting(boolean aBoolean) {
        this.cutRingRingBondsSetting.set(aBoolean);
    }
    //
    /**
     * Sets whether exocyclic double bonds at ring atoms are cut in addition to single bonds.
     *
     * @param aBoolean true if exocyclic double bonds should be cut
     */
    public void setCutExocyclicDoubleBondsSetting(boolean aBoolean) {
        this.cutExocyclicDoubleBondsSetting.set(aBoolean);
    }
    //
    /**
     * Sets the option for the saturation of the open valence at the cut atom.
     *
     * @param anOption saturation option
     * @throws NullPointerException if the given option is null
     */
    public void setSaturationSetting(SaturationOption anOption) throws NullPointerException {
        Objects.requireNonNull(anOption, "Given saturation option is null.");
        this.saturationSetting.set(anOption);
    }
    //
    /**
     * Sets whether the core of every cut is returned directly after its substituent.
     *
     * @param aBoolean true if the core fragments should be included
     */
    public void setIncludeCoresSetting(boolean aBoolean) {
        this.includeCoresSetting.set(aBoolean);
    }
    //
    /**
     * Sets whether stereo elements are transferred to the fragments.
     *
     * @param aBoolean true if stereochemistry should be preserved
     */
    public void setPreserveStereochemistrySetting(boolean aBoolean) {
        this.preserveStereochemistrySetting.set(aBoolean);
    }
    //
    /**
     * Sets whether only the first occurrence of every fragment (by unique, stereo-aware SMILES code and category) is
     * returned per molecule. Should stay false if fragment frequencies are to reflect the multiplicities of the
     * substituents.
     *
     * @param aBoolean true if the fragments should be deduplicated per molecule
     */
    public void setDeduplicateSetting(boolean aBoolean) {
        this.deduplicateSetting.set(aBoolean);
    }
    //</editor-fold>
    //
    //<editor-fold desc="IMoleculeFragmenter methods">
    @Override
    public List<Property<?>> settingsProperties() {
        return this.settings;
    }
    //
    @Override
    public Map<String, String> getSettingNameToTooltipTextMap() {
        return this.settingNameTooltipTextMap;
    }
    //
    @Override
    public Map<String, String> getSettingNameToDisplayNameMap() {
        return this.settingNameDisplayNameMap;
    }
    //
    @Override
    public String getFragmentationAlgorithmName() {
        return ErtlSubstituentFragmenter.ALGORITHM_NAME;
    }
    //
    @Override
    public String getFragmentationAlgorithmDisplayName() {
        return Message.get("ErtlSubstituentFragmenter.displayName");
    }
    //
    @Override
    public IMoleculeFragmenter copy() {
        ErtlSubstituentFragmenter tmpCopy = new ErtlSubstituentFragmenter();
        tmpCopy.setSubstituentHeavyAtomCountRange(this.getMinimumSubstituentHeavyAtomCountSetting(),
                this.getMaximumSubstituentHeavyAtomCountSetting());
        tmpCopy.setSizeRelationSetting(this.getSizeRelationSetting());
        tmpCopy.setCutRingRingBondsSetting(this.getCutRingRingBondsSetting());
        tmpCopy.setCutExocyclicDoubleBondsSetting(this.getCutExocyclicDoubleBondsSetting());
        tmpCopy.setSaturationSetting(this.getSaturationSetting());
        tmpCopy.setIncludeCoresSetting(this.getIncludeCoresSetting());
        tmpCopy.setPreserveStereochemistrySetting(this.getPreserveStereochemistrySetting());
        tmpCopy.setDeduplicateSetting(this.getDeduplicateSetting());
        return tmpCopy;
    }
    //
    @Override
    public void restoreDefaultSettings() {
        this.setSubstituentHeavyAtomCountRange(ErtlSubstituentFragmenter.MINIMUM_SUBSTITUENT_HEAVY_ATOM_COUNT_SETTING_DEFAULT,
                ErtlSubstituentFragmenter.MAXIMUM_SUBSTITUENT_HEAVY_ATOM_COUNT_SETTING_DEFAULT);
        this.sizeRelationSetting.set(ErtlSubstituentFragmenter.SIZE_RELATION_SETTING_DEFAULT);
        this.cutRingRingBondsSetting.set(ErtlSubstituentFragmenter.CUT_RING_RING_BONDS_SETTING_DEFAULT);
        this.cutExocyclicDoubleBondsSetting.set(ErtlSubstituentFragmenter.CUT_EXOCYCLIC_DOUBLE_BONDS_SETTING_DEFAULT);
        this.saturationSetting.set(ErtlSubstituentFragmenter.SATURATION_SETTING_DEFAULT);
        this.includeCoresSetting.set(ErtlSubstituentFragmenter.INCLUDE_CORES_SETTING_DEFAULT);
        this.preserveStereochemistrySetting.set(ErtlSubstituentFragmenter.PRESERVE_STEREOCHEMISTRY_SETTING_DEFAULT);
        this.deduplicateSetting.set(ErtlSubstituentFragmenter.DEDUPLICATE_SETTING_DEFAULT);
    }
    //
    /**
     * {@inheritDoc}
     *
     * <p>The fragments are the ring substituents of a prepared clone of the given molecule in the order of the cut
     * bonds, each directly followed by its core if the core fragments are included (see the class documentation). A
     * molecule without ring atoms or without an accepted cut gives an empty list.</p>
     */
    @Override
    public List<IAtomContainer> fragmentMolecule(IAtomContainer aMolecule)
            throws NullPointerException, IllegalArgumentException, CloneNotSupportedException {
        //<editor-fold desc="Parameter tests">
        Objects.requireNonNull(aMolecule, "Given molecule is null.");
        if (!this.canBeFragmented(aMolecule)) {
            throw new IllegalArgumentException("Given molecule cannot be fragmented but should be filtered or preprocessed first.");
        }
        //</editor-fold>
        //snapshot of the settings, so that the whole molecule is fragmented with the same settings
        ErtlSubstituentExtractor.Settings tmpSettings = this.createExtractorSettings();
        boolean tmpIsDeduplicated = this.deduplicateSetting.get();
        IAtomContainer tmpMolecule = aMolecule.clone();
        try {
            this.prepareMolecule(tmpMolecule);
            List<ErtlSubstituentExtractor.SubstituentCut> tmpCuts = new ErtlSubstituentExtractor(tmpSettings)
                    .extract(tmpMolecule);
            List<IAtomContainer> tmpFragments = new ArrayList<>(tmpSettings.buildCores() ? 2 * tmpCuts.size()
                    : tmpCuts.size());
            Set<String> tmpKnownFragments = tmpIsDeduplicated ? new HashSet<>() : null;
            for (ErtlSubstituentExtractor.SubstituentCut tmpCut : tmpCuts) {
                this.addFragment(tmpFragments, tmpKnownFragments, tmpCut.substituent(),
                        ErtlSubstituentFragmenter.FRAGMENT_CATEGORY_SUBSTITUENT_VALUE);
                if (tmpCut.core() != null) {
                    this.addFragment(tmpFragments, tmpKnownFragments, tmpCut.core(),
                            ErtlSubstituentFragmenter.FRAGMENT_CATEGORY_CORE_VALUE);
                }
            }
            return tmpFragments;
        } catch (CDKException | RuntimeException anException) {
            throw new IllegalArgumentException(String.format("An error occurred during fragmentation: %s Molecule Name: %s",
                    anException, aMolecule.getProperty(Importer.MOLECULE_NAME_PROPERTY_KEY)), anException);
        }
    }
    //
    /**
     * {@inheritDoc}
     *
     * <p>Molecules are filtered if they are null or empty, or if the order of a bond is unset and cannot be determined
     * by kekulization (see {@link #prepareMolecule(IAtomContainer)}), e.g. the aromatic remnants of opened rings in
     * fragments of a preceding fragmentation, which MORTAR parses without kekulization because their kekulization
     * fails. The given molecule is not altered.</p>
     */
    @Override
    public boolean shouldBeFiltered(IAtomContainer aMolecule) {
        return Objects.isNull(aMolecule) || aMolecule.isEmpty() || this.hasUnresolvableBondOrders(aMolecule);
    }
    //
    @Override
    public boolean shouldBePreprocessed(IAtomContainer aMolecule) throws NullPointerException {
        Objects.requireNonNull(aMolecule, "Given molecule is null.");
        return false;
    }
    //
    @Override
    public boolean canBeFragmented(IAtomContainer aMolecule) throws NullPointerException {
        Objects.requireNonNull(aMolecule, "Given molecule is null.");
        boolean tmpShouldBeFiltered = this.shouldBeFiltered(aMolecule);
        boolean tmpShouldBePreprocessed = this.shouldBePreprocessed(aMolecule);
        return !(tmpShouldBeFiltered || tmpShouldBePreprocessed);
    }
    //
    @Override
    public IAtomContainer applyPreprocessing(IAtomContainer aMolecule)
            throws NullPointerException, IllegalArgumentException, CloneNotSupportedException {
        Objects.requireNonNull(aMolecule, "Given molecule is null.");
        if (this.shouldBeFiltered(aMolecule)) {
            throw new IllegalArgumentException("The given molecule cannot be preprocessed but should be filtered.");
        }
        return aMolecule.clone();
    }
    //</editor-fold>
    //
    //<editor-fold desc="Package-private methods">
    /**
     * Prepares the given molecule (in place) for the extraction: missing implicit hydrogen counts are set, a Kekulé
     * structure is assigned if the order of a bond is unset (e.g. the aromatic bonds of a molecule parsed without
     * kekulization or whose kekulization failed on import), explicit hydrogen atoms are suppressed, ring atoms and
     * bonds are marked, and aromaticity is perceived with the Daylight model (existing aromaticity flags are
     * replaced). The Kekulé structure is needed because the aromaticity perception determines the aromaticity from
     * the bond orders.
     *
     * @param aMolecule the molecule to prepare, it is altered
     * @throws CDKException if implicit hydrogen counts are missing and cannot be determined, if the order of a bond is
     *                      unset and no Kekulé structure can be assigned, or if the aromaticity perception fails
     */
    void prepareMolecule(IAtomContainer aMolecule) throws CDKException {
        boolean tmpIsHydrogenCountMissing = false;
        for (IAtom tmpAtom : aMolecule.atoms()) {
            if (Objects.isNull(tmpAtom.getImplicitHydrogenCount())) {
                if (tmpAtom instanceof IPseudoAtom) {
                    tmpAtom.setImplicitHydrogenCount(0);
                } else {
                    tmpIsHydrogenCountMissing = true;
                }
            }
        }
        if (tmpIsHydrogenCountMissing) {
            AtomContainerManipulator.percieveAtomTypesAndConfigureAtoms(aMolecule);
            CDKHydrogenAdder.getInstance(aMolecule.getBuilder()).addImplicitHydrogens(aMolecule);
        }
        boolean tmpIsBondOrderUnset = false;
        for (IBond tmpBond : aMolecule.bonds()) {
            if (Objects.isNull(tmpBond.getOrder()) || tmpBond.getOrder() == IBond.Order.UNSET) {
                //the kekulization expects UNSET instead of null
                tmpBond.setOrder(IBond.Order.UNSET);
                tmpIsBondOrderUnset = true;
            }
        }
        if (tmpIsBondOrderUnset) {
            //assigns single and double bonds to the bonds of the aromatic atoms, throws a CDKException if not possible
            Kekulization.kekulize(aMolecule);
            for (IBond tmpBond : aMolecule.bonds()) {
                //the kekulization leaves bonds unset that are not flagged as aromatic and receive no double bond
                if (tmpBond.getOrder() == IBond.Order.UNSET) {
                    throw new CDKException(String.format("The order of the bond between the atoms %d and %d is unset "
                            + "and cannot be determined by kekulization.", aMolecule.indexOf(tmpBond.getBegin()),
                            aMolecule.indexOf(tmpBond.getEnd())));
                }
            }
        }
        AtomContainerManipulator.suppressHydrogens(aMolecule);
        Cycles.markRingAtomsAndBonds(aMolecule);
        ErtlSubstituentFragmenter.AROMATICITY.apply(aMolecule);
    }
    //</editor-fold>
    //
    //<editor-fold desc="Private methods">
    /**
     * Adds a setting to the settings list and its tooltip text and display name to the respective maps.
     *
     * @param aSetting the setting property
     * @param aMessageKeyInfix infix of the message keys of the setting, i.e. the key is
     *                         "ErtlSubstituentFragmenter.[infix].tooltip" or ".displayName"
     */
    private void addSetting(Property<?> aSetting, String aMessageKeyInfix) {
        this.settings.add(aSetting);
        this.settingNameTooltipTextMap.put(aSetting.getName(),
                Message.get("ErtlSubstituentFragmenter." + aMessageKeyInfix + ".tooltip"));
        this.settingNameDisplayNameMap.put(aSetting.getName(),
                Message.get("ErtlSubstituentFragmenter." + aMessageKeyInfix + ".displayName"));
    }
    //
    /**
     * Checks a new value of the maximum substituent heavy atom count against the current minimum.
     *
     * @param aCount new maximum
     * @throws IllegalArgumentException if the value is smaller than 1 or smaller than the current minimum
     */
    private void checkMaximumSubstituentHeavyAtomCount(int aCount) throws IllegalArgumentException {
        ErtlSubstituentFragmenter.checkSubstituentHeavyAtomCountIsPositive(aCount, "maximum");
        int tmpMinimum = this.minimumSubstituentHeavyAtomCountSetting.get();
        if (aCount < tmpMinimum) {
            throw new IllegalArgumentException("The maximum substituent heavy atom count (" + aCount
                    + ") must not be smaller than the minimum (" + tmpMinimum + ").");
        }
    }
    //
    /**
     * Checks a new value of the minimum substituent heavy atom count against the current maximum.
     *
     * @param aCount new minimum
     * @throws IllegalArgumentException if the value is smaller than 1 or larger than the current maximum
     */
    private void checkMinimumSubstituentHeavyAtomCount(int aCount) throws IllegalArgumentException {
        ErtlSubstituentFragmenter.checkSubstituentHeavyAtomCountIsPositive(aCount, "minimum");
        int tmpMaximum = this.maximumSubstituentHeavyAtomCountSetting.get();
        if (aCount > tmpMaximum) {
            throw new IllegalArgumentException("The minimum substituent heavy atom count (" + aCount
                    + ") must not be larger than the maximum (" + tmpMaximum + ").");
        }
    }
    //
    /**
     * Checks that a new value of the minimum or maximum substituent heavy atom count is at least 1.
     *
     * @param aCount new value
     * @param aLimitName "minimum" or "maximum", for the exception message
     * @throws IllegalArgumentException if the value is smaller than 1
     */
    private static void checkSubstituentHeavyAtomCountIsPositive(int aCount, String aLimitName)
            throws IllegalArgumentException {
        if (aCount < 1) {
            throw new IllegalArgumentException("The " + aLimitName + " substituent heavy atom count must be at least 1 but is "
                    + aCount + ".");
        }
    }
    //
    /**
     * Logs the given exception and shows it in an alert, as all fragmenters do for illegal setting values.
     *
     * @param anException the exception caused by an illegal setting value
     */
    private void showIllegalSettingValueAlert(RuntimeException anException) {
        ErtlSubstituentFragmenter.LOGGER.log(Level.WARNING, anException.toString(), anException);
        GuiUtil.guiExceptionAlert(Message.get("Fragmenter.IllegalSettingValue.Title"),
                Message.get("Fragmenter.IllegalSettingValue.Header"),
                anException.toString(),
                anException);
    }
    //
    /**
     * Creates the settings of the extractor from the current settings of this fragmenter.
     *
     * @return extractor settings
     */
    private ErtlSubstituentExtractor.Settings createExtractorSettings() {
        return new ErtlSubstituentExtractor.Settings(
                this.minimumSubstituentHeavyAtomCountSetting.get(),
                this.maximumSubstituentHeavyAtomCountSetting.get(),
                ((SizeRelationOption) this.sizeRelationSetting.get()).getSizeRelation(),
                this.cutRingRingBondsSetting.get(),
                this.cutExocyclicDoubleBondsSetting.get(),
                ((SaturationOption) this.saturationSetting.get()).getAttachmentMode(),
                this.preserveStereochemistrySetting.get(),
                this.includeCoresSetting.get());
    }
    //
    /**
     * Perceives the aromaticity of the fragment anew, sets its category and adds it to the result list unless it is a
     * duplicate (only if deduplication is switched on).
     *
     * @param aFragmentList result list
     * @param aKnownFragmentSet keys (category and unique SMILES code) of the fragments added so far, null if the
     *                          fragments are not deduplicated
     * @param aFragment the fragment
     * @param aCategory the fragment category value
     */
    private void addFragment(List<IAtomContainer> aFragmentList, Set<String> aKnownFragmentSet, IAtomContainer aFragment,
                             String aCategory) {
        try {
            //only changes rings that lost an exocyclic double bond that took part in their aromaticity
            ErtlSubstituentFragmenter.AROMATICITY.apply(aFragment);
        } catch (CDKException anException) {
            //the copied aromaticity flags of the molecule are kept
            ErtlSubstituentFragmenter.LOGGER.log(Level.FINE, anException.toString(), anException);
        }
        aFragment.setProperty(IMoleculeFragmenter.FRAGMENT_CATEGORY_PROPERTY_KEY, aCategory);
        if (aKnownFragmentSet != null) {
            String tmpSmiles = ChemUtil.createUniqueSmiles(aFragment, true);
            //a fragment whose SMILES code cannot be created is kept, it cannot be compared
            if (tmpSmiles != null && !aKnownFragmentSet.add(aCategory + " " + tmpSmiles)) {
                return;
            }
        }
        aFragmentList.add(aFragment);
    }
    //
    /**
     * Checks whether the order of a bond of the given molecule is unset and cannot be determined by kekulization in the
     * preparation of the molecule, see {@link #prepareMolecule(IAtomContainer)}. Molecules without bonds of unset
     * order are not cloned; otherwise, a clone of the molecule is prepared, so that the check and the fragmentation
     * cannot deviate.
     *
     * @param aMolecule the molecule to check, it is not altered
     * @return true if the order of a bond is unset (or null) and the preparation of a clone fails, e.g. because no
     *         Kekulé structure can be assigned, or if the molecule cannot be cloned
     */
    private boolean hasUnresolvableBondOrders(IAtomContainer aMolecule) {
        boolean tmpIsBondOrderUnset = false;
        for (IBond tmpBond : aMolecule.bonds()) {
            if (Objects.isNull(tmpBond.getOrder()) || tmpBond.getOrder() == IBond.Order.UNSET) {
                tmpIsBondOrderUnset = true;
                break;
            }
        }
        if (!tmpIsBondOrderUnset) {
            return false;
        }
        try {
            this.prepareMolecule(aMolecule.clone());
            return false;
        } catch (CDKException | CloneNotSupportedException anException) {
            return true;
        }
    }
    //</editor-fold>
}
