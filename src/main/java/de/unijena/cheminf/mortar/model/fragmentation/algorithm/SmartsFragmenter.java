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
import de.unijena.cheminf.mortar.model.util.CollectionUtil;
import de.unijena.cheminf.mortar.model.util.IDisplayEnum;
import de.unijena.cheminf.mortar.model.util.SimpleIDisplayEnumConstantProperty;
import de.unijena.cheminf.mortar.model.util.SimpleSmartsPatternListProperty;

import javafx.beans.property.Property;
import javafx.beans.property.SimpleBooleanProperty;

import org.openscience.cdk.aromaticity.Kekulization;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.graph.GraphUtil;
import org.openscience.cdk.graph.Matching;
import org.openscience.cdk.graph.invariant.Canon;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IChemObjectBuilder;
import org.openscience.cdk.interfaces.IDoubleBondStereochemistry;
import org.openscience.cdk.interfaces.IElement;
import org.openscience.cdk.interfaces.IStereoElement;
import org.openscience.cdk.interfaces.ITetrahedralChirality;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smarts.SmartsPattern;
import org.openscience.cdk.smiles.SmiFlavor;
import org.openscience.cdk.smiles.SmilesGenerator;
import org.openscience.cdk.stereo.Stereocenters;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.Comparator;
import java.util.Deque;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Fragmenter that extracts substructures defined by user-supplied SMARTS patterns. Every match of a pattern becomes a
 * fragment that consists of the matched atoms and all bonds between them. Optionally, the remainder of the molecule,
 * i.e. the connected parts of the atoms that are not part of any returned match, is returned as well, so that the
 * molecule is partitioned like by the Ertl fragmenter.
 * <br>
 * <br><b>Patterns</b>: The patterns are given as text with one entry per line, a SMARTS pattern optionally followed by
 * whitespace and a name (see {@link SimpleSmartsPatternListProperty}). Every match fragment is annotated with the name
 * of its pattern, or with the SMARTS pattern itself if the pattern is unnamed, as category (see
 * {@link IMoleculeFragmenter#FRAGMENT_CATEGORY_PROPERTY_KEY}); remainder fragments get the category
 * {@link #FRAGMENT_CATEGORY_REMAINDER_VALUE}. The patterns are matched with the CDK SMARTS implementation
 * ({@link SmartsPattern}). Prior to matching, ring atoms and bonds are marked and the Daylight aromaticity model is
 * applied to a copy of the input molecule (see {@link SmartsPattern#prepare(IAtomContainer)}), which is what the
 * SMARTS semantics assume; existing aromaticity flags of the input are not used. Recursive SMARTS and component-level
 * grouping are supported. A pattern whose components are separated by "." matches atoms that do not have to be
 * connected; such a match is returned as one fragment, i.e. it can consist of several unconnected parts, because the
 * pattern defines these parts as one unit.
 * <br>
 * <br><b>Overlapping matches</b>: If the overlap filter is turned on (default), the matches are accepted greedily and
 * no atom is part of more than one returned match. The order of the patterns in the list is their priority, i.e. a
 * match is only accepted if none of its atoms is part of an accepted match of the same or an earlier pattern. The
 * matches of one pattern are processed in the lexicographic order of the sorted canonical ranks of their atoms, so
 * that the result does not depend on the input atom order. If the filter is turned off, all unique matches (unique
 * sets of matched atoms) are returned, and they may overlap. A pattern may have at most
 * {@link #MAXIMUM_NUMBER_OF_MAPPINGS_PER_PATTERN} mappings onto one molecule, otherwise the fragmentation of this
 * molecule fails with an exception; this protects against unspecific patterns whose number of mappings grows
 * combinatorially with the size of the molecule.
 * <br>
 * <br><b>Fragment construction</b>: Every fragment is built by copying the respective atoms and the bonds between
 * them into a new atom container, without removing bonds from a molecule, so the input molecule is not altered. Free
 * valences resulting from bonds to atoms outside the fragment are saturated with implicit hydrogen atoms; a cut bond
 * of an aromatic system counts as a single bond, whatever its order in the Kekulé structure of the input is. Bond
 * orders are assigned to the aromatic part of this saturated fragment, and aromaticity is detected again (Daylight
 * model), so that completely contained aromatic rings stay aromatic, e.g. the pyrrole ring of indole, while the rest
 * of a partially contained aromatic system gets a Kekulé structure. If the aromatic part of a fragment has no Kekulé
 * structure on its own, e.g. three atoms of a benzene ring, as many double bonds as possible are assigned and every
 * atom left without one gets one more hydrogen atom instead (propene in the example); which atoms these are is
 * decided by fixed rules, preferably carbon atoms at a cut aromatic bond. The bond orders of a fragment therefore
 * depend neither on the Kekulé structure nor on the atom order of the input, and matches that are equivalent by
 * symmetry yield the same fragment. If no saturation is set, the added hydrogen atoms are removed again afterwards,
 * so that both saturation options agree in bond orders and aromaticity.
 * <br>
 * <br><b>Stereochemistry</b>: Stereo elements of the input molecule whose atoms and bonds are all part of a fragment
 * are transferred to it. With hydrogen saturation, the configuration at the border of a fragment is kept as well,
 * with the hydrogen atom that replaces the cut bond at the position of the cut neighbour: a stereocentre that had no
 * hydrogen atom and lost one neighbour keeps its spatial arrangement, and a stereo double bond whose referenced
 * substituent was cut refers to the other substituent on this end, with the inverted cis/trans configuration.
 * Stereocentres with two or more cut neighbours or with a hydrogen atom before the cut, and double bond ends that
 * carry only hydrogen atoms after the cut, lose their configuration. Without saturation, the atoms at cut bonds have
 * open valences, which cannot carry a valid configuration, so all stereo elements at the border are dropped. Other
 * element types, e.g. allenes and atropisomers, are only transferred if they are completely part of the fragment.
 * Tetrahedral and double bond elements that do not describe a stereogenic unit of the finished fragment are dropped,
 * e.g. if the cut made two ligands of a centre identical, so that the two enantiomers of a molecule yield the same
 * achiral fragment with the same SMILES code.
 * <br>
 * <br><b>Input restrictions</b>: Molecules with unset bond orders that cannot be resolved by assigning a Kekulé
 * structure are filtered, because SMARTS bond primitives cannot be evaluated on them. If the pattern list is empty,
 * no molecule is filtered: every molecule is returned as remainder, split into its unconnected parts, or no fragments
 * are returned if only the matched substructures are requested.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class SmartsFragmenter implements IMoleculeFragmenter {
    //<editor-fold desc="Enum SmartsFragmenterReturnedFragmentsOption">
    /**
     * Enum for defining which fragments are returned, only the matched substructures or additionally the remainder of
     * the molecule.
     */
    public enum SmartsFragmenterReturnedFragmentsOption implements IDisplayEnum {
        /**
         * Return only the substructures matched by the SMARTS patterns.
         */
        MATCHED_SUBSTRUCTURES(
                Message.get("SmartsFragmenter.ReturnedFragmentsOption.MatchedSubstructures.displayName"),
                Message.get("SmartsFragmenter.ReturnedFragmentsOption.MatchedSubstructures.tooltip")),
        /**
         * Return the matched substructures and the connected parts of the atoms in no returned match.
         */
        MATCHED_SUBSTRUCTURES_AND_REMAINDER(
                Message.get("SmartsFragmenter.ReturnedFragmentsOption.MatchedSubstructuresAndRemainder.displayName"),
                Message.get("SmartsFragmenter.ReturnedFragmentsOption.MatchedSubstructuresAndRemainder.tooltip"));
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
         * @param aDisplayName display name
         * @param aTooltip tooltip text
         */
        private SmartsFragmenterReturnedFragmentsOption(String aDisplayName, String aTooltip) {
            this.displayName = aDisplayName;
            this.tooltip = aTooltip;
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
    //<editor-fold desc="Record CompiledPattern">
    /**
     * A compiled SMARTS pattern together with the category assigned to its match fragments.
     *
     * @param pattern the compiled SMARTS pattern, automatic preparation of the target molecule is disabled
     * @param category name of the pattern or, if it is unnamed, the SMARTS pattern
     */
    private record CompiledPattern(SmartsPattern pattern, String category) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="Public static final constants">
    /**
     * Name of the algorithm used in this fragmenter.
     */
    public static final String ALGORITHM_NAME = "Custom SMARTS Fragmenter";

    /**
     * Default pattern list, empty.
     */
    public static final String PATTERNS_SETTING_DEFAULT = "";

    /**
     * Default returned fragments option, the matched substructures and the remainder.
     */
    public static final SmartsFragmenterReturnedFragmentsOption RETURNED_FRAGMENTS_OPTION_DEFAULT =
            SmartsFragmenterReturnedFragmentsOption.MATCHED_SUBSTRUCTURES_AND_REMAINDER;

    /**
     * Default value of the filter overlapping matches setting.
     */
    public static final boolean FILTER_OVERLAPPING_MATCHES_SETTING_DEFAULT = true;

    /**
     * Remainder fragments, i.e. the connected parts of the atoms in no returned match, are assigned this value for
     * the property with key {@link IMoleculeFragmenter#FRAGMENT_CATEGORY_PROPERTY_KEY}.
     */
    public static final String FRAGMENT_CATEGORY_REMAINDER_VALUE = "SmartsFragmenter.Remainder";

    /**
     * Maximum number of mappings of one pattern onto one molecule, counted before mappings onto the same atoms are
     * merged to one match. Unspecific patterns, e.g. long chains of wildcard atoms, can have a number of mappings that
     * grows combinatorially with the size of the molecule; if this limit is exceeded, the fragmentation of the molecule
     * fails with an exception instead of running out of time or memory.
     */
    public static final int MAXIMUM_NUMBER_OF_MAPPINGS_PER_PATTERN = 100_000;
    //</editor-fold>
    //
    //<editor-fold desc="Private static final constants">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(SmartsFragmenter.class.getName());
    //</editor-fold>
    //
    //<editor-fold desc="Private final variables">
    //note: since Java 21, the javadoc build complains about "double comments" when there is a comment
    // for the get() method of the property and the private property itself as well
    private final SimpleSmartsPatternListProperty patternsSetting;

    private final SimpleIDisplayEnumConstantProperty returnedFragmentsSetting;

    private final SimpleBooleanProperty filterOverlappingMatchesSetting;

    private final SimpleIDisplayEnumConstantProperty fragmentSaturationSetting;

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
    //<editor-fold desc="Private variables">
    /**
     * Compiled SMARTS patterns of the pattern list text stored in {@link #compiledPatternsText}; compiled lazily when
     * the patterns are needed for the first time after the pattern list has changed.
     */
    private List<CompiledPattern> compiledPatterns;

    /**
     * Pattern list text that the compiled patterns were created from, null if no patterns were compiled yet.
     */
    private String compiledPatternsText;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor">
    /**
     * Constructor, all settings are initialised with their default values as declared in the respective public constants.
     */
    public SmartsFragmenter() {
        int tmpNumberOfSettings = 4;
        int tmpInitialCapacityForSettingMaps = CollectionUtil.calculateInitialHashCollectionCapacity(
                tmpNumberOfSettings,
                BasicDefinitions.DEFAULT_HASH_COLLECTION_LOAD_FACTOR);
        this.settingNameTooltipTextMap = new HashMap<>(tmpInitialCapacityForSettingMaps, BasicDefinitions.DEFAULT_HASH_COLLECTION_LOAD_FACTOR);
        this.settingNameDisplayNameMap = new HashMap<>(tmpInitialCapacityForSettingMaps, BasicDefinitions.DEFAULT_HASH_COLLECTION_LOAD_FACTOR);
        //these names are for internal use, the language-specific display names for the GUI are stored in the map
        this.patternsSetting = new SimpleSmartsPatternListProperty(this, "SMARTS patterns setting",
                SmartsFragmenter.PATTERNS_SETTING_DEFAULT) {
            @Override
            public void set(String newValue) throws NullPointerException, IllegalArgumentException {
                try {
                    //call to super.set() for parameter checks
                    super.set(newValue);
                } catch (NullPointerException | IllegalArgumentException anException) {
                    SmartsFragmenter.LOGGER.log(Level.WARNING, anException.toString(), anException);
                    GuiUtil.guiExceptionAlert(Message.get("Fragmenter.IllegalSettingValue.Title"),
                            Message.get("Fragmenter.IllegalSettingValue.Header"),
                            anException.toString(),
                            anException);
                    //re-throws the exception to properly reset the binding
                    throw anException;
                }
            }
        };
        this.settingNameTooltipTextMap.put(this.patternsSetting.getName(),
                Message.get("SmartsFragmenter.patternsSetting.tooltip"));
        this.settingNameDisplayNameMap.put(this.patternsSetting.getName(),
                Message.get("SmartsFragmenter.patternsSetting.displayName"));
        this.returnedFragmentsSetting = this.createEnumSetting("Returned fragments setting",
                SmartsFragmenter.RETURNED_FRAGMENTS_OPTION_DEFAULT, SmartsFragmenterReturnedFragmentsOption.class);
        this.settingNameTooltipTextMap.put(this.returnedFragmentsSetting.getName(),
                Message.get("SmartsFragmenter.returnedFragmentsSetting.tooltip"));
        this.settingNameDisplayNameMap.put(this.returnedFragmentsSetting.getName(),
                Message.get("SmartsFragmenter.returnedFragmentsSetting.displayName"));
        this.filterOverlappingMatchesSetting = new SimpleBooleanProperty(this, "Filter overlapping matches setting",
                SmartsFragmenter.FILTER_OVERLAPPING_MATCHES_SETTING_DEFAULT);
        this.settingNameTooltipTextMap.put(this.filterOverlappingMatchesSetting.getName(),
                Message.get("SmartsFragmenter.filterOverlappingMatchesSetting.tooltip"));
        this.settingNameDisplayNameMap.put(this.filterOverlappingMatchesSetting.getName(),
                Message.get("SmartsFragmenter.filterOverlappingMatchesSetting.displayName"));
        this.fragmentSaturationSetting = this.createEnumSetting("Fragment saturation setting",
                IMoleculeFragmenter.FRAGMENT_SATURATION_OPTION_DEFAULT, IMoleculeFragmenter.FragmentSaturationOption.class);
        this.settingNameTooltipTextMap.put(this.fragmentSaturationSetting.getName(),
                Message.get("SmartsFragmenter.fragmentSaturationSetting.tooltip"));
        this.settingNameDisplayNameMap.put(this.fragmentSaturationSetting.getName(),
                Message.get("SmartsFragmenter.fragmentSaturationSetting.displayName"));
        this.settings = new ArrayList<>(tmpNumberOfSettings);
        this.settings.add(this.patternsSetting);
        this.settings.add(this.returnedFragmentsSetting);
        this.settings.add(this.filterOverlappingMatchesSetting);
        this.settings.add(this.fragmentSaturationSetting);
    }
    //</editor-fold>
    //
    //<editor-fold desc="Public properties get">
    /**
     * Returns the pattern list text, one SMARTS pattern per line, optionally followed by whitespace and a name (see
     * {@link SimpleSmartsPatternListProperty}).
     *
     * @return pattern list text
     */
    public String getPatternsSetting() {
        return this.patternsSetting.get();
    }

    /**
     * Returns the property object of the patterns setting that can be used to configure this setting.
     *
     * @return property object of the patterns setting
     */
    public SimpleSmartsPatternListProperty patternsSettingProperty() {
        return this.patternsSetting;
    }

    /**
     * Returns the currently set option for the returned fragments setting.
     *
     * @return enum constant of the set option
     */
    public SmartsFragmenterReturnedFragmentsOption getReturnedFragmentsSetting() {
        return (SmartsFragmenterReturnedFragmentsOption) this.returnedFragmentsSetting.get();
    }

    /**
     * Returns the property object of the returned fragments setting that can be used to configure this setting.
     *
     * @return property object of the returned fragments setting
     */
    public SimpleIDisplayEnumConstantProperty returnedFragmentsSettingProperty() {
        return this.returnedFragmentsSetting;
    }

    /**
     * Returns the current state of the filter overlapping matches setting.
     *
     * @return true if overlapping matches are filtered
     */
    public boolean getFilterOverlappingMatchesSetting() {
        return this.filterOverlappingMatchesSetting.get();
    }

    /**
     * Returns the property object of the filter overlapping matches setting that can be used to configure this setting.
     *
     * @return property object of the filter overlapping matches setting
     */
    public SimpleBooleanProperty filterOverlappingMatchesSettingProperty() {
        return this.filterOverlappingMatchesSetting;
    }

    /**
     * Returns the currently set option for saturating free valences on returned fragment molecules.
     *
     * @return the set option
     */
    public IMoleculeFragmenter.FragmentSaturationOption getFragmentSaturationSetting() {
        return (IMoleculeFragmenter.FragmentSaturationOption) this.fragmentSaturationSetting.get();
    }

    /**
     * Returns the property representing the setting for fragment saturation.
     *
     * @return setting property for fragment saturation
     */
    public SimpleIDisplayEnumConstantProperty fragmentSaturationSettingProperty() {
        return this.fragmentSaturationSetting;
    }
    //</editor-fold>
    //
    //<editor-fold desc="Public properties set">
    /**
     * Sets the pattern list text, one SMARTS pattern per line, optionally followed by whitespace and a name; blank
     * lines and lines starting with "#" are ignored (see {@link SimpleSmartsPatternListProperty}). The order of the
     * patterns is their priority if overlapping matches are filtered.
     *
     * @param aPatternListText the pattern list text
     * @throws NullPointerException if the given text is null
     * @throws IllegalArgumentException if a line of the given text holds an invalid SMARTS pattern
     */
    public void setPatternsSetting(String aPatternListText) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aPatternListText, "Given pattern list text is null.");
        List<SimpleSmartsPatternListProperty.ParsedLine> tmpInvalidLines = SimpleSmartsPatternListProperty.validate(aPatternListText);
        if (!tmpInvalidLines.isEmpty()) {
            //checked here to not trigger the GUI alert of the property
            throw new IllegalArgumentException("The given SMARTS pattern list contains invalid lines:"
                    + SimpleSmartsPatternListProperty.LINE_SEPARATOR
                    + SimpleSmartsPatternListProperty.describeInvalidLines(tmpInvalidLines));
        }
        this.patternsSetting.set(aPatternListText);
    }

    /**
     * Sets the returned fragments setting, defining whether only the matched substructures or additionally the
     * remainder of the molecule are returned.
     *
     * @param anOption a constant from the {@link SmartsFragmenterReturnedFragmentsOption} enum
     * @throws NullPointerException if the given option is null
     */
    public void setReturnedFragmentsSetting(SmartsFragmenterReturnedFragmentsOption anOption) throws NullPointerException {
        Objects.requireNonNull(anOption, "Given option is null.");
        this.returnedFragmentsSetting.set(anOption);
    }

    /**
     * Sets the filter overlapping matches setting. If true, no atom is part of more than one returned match, and the
     * order of the patterns is their priority.
     *
     * @param aBoolean true if overlapping matches should be filtered
     */
    public void setFilterOverlappingMatchesSetting(boolean aBoolean) {
        this.filterOverlappingMatchesSetting.set(aBoolean);
    }

    /**
     * Sets the option for saturating free valences on returned fragment molecules.
     *
     * @param anOption the saturation option to use
     * @throws NullPointerException if the given option is null
     */
    public void setFragmentSaturationSetting(IMoleculeFragmenter.FragmentSaturationOption anOption) throws NullPointerException {
        Objects.requireNonNull(anOption, "Given saturation option is null.");
        this.fragmentSaturationSetting.set(anOption);
    }
    //</editor-fold>
    //
    //<editor-fold desc="IMoleculeFragmenter methods">
    //without the empty line, the code folding does not work properly here...

    @Override
    public List<Property<?>> settingsProperties() {
        return this.settings;
    }

    @Override
    public Map<String, String> getSettingNameToTooltipTextMap() {
        return this.settingNameTooltipTextMap;
    }

    @Override
    public Map<String, String> getSettingNameToDisplayNameMap() {
        return this.settingNameDisplayNameMap;
    }

    @Override
    public String getFragmentationAlgorithmName() {
        return SmartsFragmenter.ALGORITHM_NAME;
    }

    @Override
    public String getFragmentationAlgorithmDisplayName() {
        return Message.get("SmartsFragmenter.displayName");
    }

    @Override
    public IMoleculeFragmenter copy() {
        //the copy compiles its own patterns when it needs them
        SmartsFragmenter tmpCopy = new SmartsFragmenter();
        tmpCopy.setPatternsSetting(this.patternsSetting.get());
        tmpCopy.setReturnedFragmentsSetting((SmartsFragmenterReturnedFragmentsOption) this.returnedFragmentsSetting.get());
        tmpCopy.setFilterOverlappingMatchesSetting(this.filterOverlappingMatchesSetting.get());
        tmpCopy.setFragmentSaturationSetting((IMoleculeFragmenter.FragmentSaturationOption) this.fragmentSaturationSetting.get());
        return tmpCopy;
    }

    @Override
    public void restoreDefaultSettings() {
        this.patternsSetting.set(SmartsFragmenter.PATTERNS_SETTING_DEFAULT);
        this.returnedFragmentsSetting.set(SmartsFragmenter.RETURNED_FRAGMENTS_OPTION_DEFAULT);
        this.filterOverlappingMatchesSetting.set(SmartsFragmenter.FILTER_OVERLAPPING_MATCHES_SETTING_DEFAULT);
        this.fragmentSaturationSetting.set(IMoleculeFragmenter.FRAGMENT_SATURATION_OPTION_DEFAULT);
    }

    @Override
    public List<IAtomContainer> fragmentMolecule(IAtomContainer aMolecule)
            throws NullPointerException, IllegalArgumentException, CloneNotSupportedException {
        //<editor-fold desc="Parameter tests">
        Objects.requireNonNull(aMolecule, "Given molecule is null.");
        boolean tmpCanBeFragmented = this.canBeFragmented(aMolecule);
        if (!tmpCanBeFragmented) {
            throw new IllegalArgumentException("Given molecule cannot be fragmented but should be filtered or preprocessed first.");
        }
        //</editor-fold>
        boolean tmpIsSaturated = this.fragmentSaturationSetting.get().equals(FragmentSaturationOption.HYDROGEN_SATURATION);
        boolean tmpIsOverlapFiltered = this.filterOverlappingMatchesSetting.get();
        List<IAtomContainer> tmpFragments = new ArrayList<>();
        try {
            List<CompiledPattern> tmpPatterns = this.getCompiledPatterns();
            IAtomContainer tmpPreparedMolecule = SmartsFragmenter.prepareMolecule(aMolecule);
            int[] tmpCanonicalRanks = SmartsFragmenter.getCanonicalRanks(tmpPreparedMolecule);
            //atoms that are part of a returned match
            boolean[] tmpIsAtomMatched = new boolean[tmpPreparedMolecule.getAtomCount()];
            for (CompiledPattern tmpPattern : tmpPatterns) {
                int[][] tmpMatches = SmartsFragmenter.getUniqueMatches(tmpPattern, tmpPreparedMolecule);
                for (int[] tmpMatch : SmartsFragmenter.sortByCanonicalRanks(tmpMatches, tmpCanonicalRanks)) {
                    if (tmpIsOverlapFiltered && SmartsFragmenter.isAnyAtomFlagged(tmpMatch, tmpIsAtomMatched)) {
                        continue;
                    }
                    for (int tmpAtomIndex : tmpMatch) {
                        tmpIsAtomMatched[tmpAtomIndex] = true;
                    }
                    IAtomContainer tmpFragment = SmartsFragmenter.createFragment(tmpPreparedMolecule, tmpMatch, tmpIsSaturated);
                    tmpFragment.setProperty(IMoleculeFragmenter.FRAGMENT_CATEGORY_PROPERTY_KEY, tmpPattern.category());
                    tmpFragments.add(tmpFragment);
                }
            }
            if (this.returnedFragmentsSetting.get().equals(SmartsFragmenterReturnedFragmentsOption.MATCHED_SUBSTRUCTURES_AND_REMAINDER)) {
                for (int[] tmpComponent : SmartsFragmenter.getRemainderComponents(tmpPreparedMolecule, tmpIsAtomMatched, tmpCanonicalRanks)) {
                    IAtomContainer tmpFragment = SmartsFragmenter.createFragment(tmpPreparedMolecule, tmpComponent, tmpIsSaturated);
                    tmpFragment.setProperty(IMoleculeFragmenter.FRAGMENT_CATEGORY_PROPERTY_KEY,
                            SmartsFragmenter.FRAGMENT_CATEGORY_REMAINDER_VALUE);
                    tmpFragments.add(tmpFragment);
                }
            }
        } catch (Exception anException) {
            throw new IllegalArgumentException("An error occurred during fragmentation: " + anException.toString()
                    + " Molecule Name: " + aMolecule.getProperty(Importer.MOLECULE_NAME_PROPERTY_KEY), anException);
        }
        return tmpFragments;
    }

    @Override
    public boolean shouldBeFiltered(IAtomContainer aMolecule) {
        if (Objects.isNull(aMolecule) || aMolecule.isEmpty()) {
            return true;
        }
        if (!SmartsFragmenter.hasUnsetBondOrders(aMolecule)) {
            return false;
        }
        //unset bond orders of aromatic systems are resolved by kekulization, see prepareMolecule()
        try {
            IAtomContainer tmpMoleculeClone = aMolecule.clone();
            SmartsFragmenter.setUnsetImplicitHydrogenCountsToZero(tmpMoleculeClone);
            Kekulization.kekulize(tmpMoleculeClone);
            return SmartsFragmenter.hasUnsetBondOrders(tmpMoleculeClone);
        } catch (CDKException | CloneNotSupportedException | RuntimeException anException) {
            return true;
        }
    }

    @Override
    public boolean shouldBePreprocessed(IAtomContainer aMolecule) throws NullPointerException {
        Objects.requireNonNull(aMolecule, "Given molecule is null.");
        return false;
    }

    @Override
    public boolean canBeFragmented(IAtomContainer aMolecule) throws NullPointerException {
        Objects.requireNonNull(aMolecule, "Given molecule is null.");
        boolean tmpShouldBeFiltered = this.shouldBeFiltered(aMolecule);
        boolean tmpShouldBePreprocessed = this.shouldBePreprocessed(aMolecule);
        return !(tmpShouldBeFiltered || tmpShouldBePreprocessed);
    }

    @Override
    public IAtomContainer applyPreprocessing(IAtomContainer aMolecule)
            throws NullPointerException, IllegalArgumentException, CloneNotSupportedException {
        Objects.requireNonNull(aMolecule, "Given molecule is null.");
        boolean tmpShouldBeFiltered = this.shouldBeFiltered(aMolecule);
        if (tmpShouldBeFiltered) {
            throw new IllegalArgumentException("The given molecule cannot be preprocessed but should be filtered.");
        }
        return aMolecule.clone();
    }
    //</editor-fold>
    //
    //<editor-fold desc="Private methods">
    /**
     * Creates a setting property for the constants of the given enum class whose setter shows an alert in the GUI and
     * re-throws the exception if an illegal value is given, which properly resets the binding.
     *
     * @param aName name of the setting
     * @param aDefaultOption default option of the setting
     * @param anEnumClass the enum class of the options
     * @return the setting property
     */
    private SimpleIDisplayEnumConstantProperty createEnumSetting(String aName, IDisplayEnum aDefaultOption,
                                                                 Class<? extends IDisplayEnum> anEnumClass) {
        return new SimpleIDisplayEnumConstantProperty(this, aName, aDefaultOption, anEnumClass) {
            @Override
            public void set(IDisplayEnum newValue) throws NullPointerException, IllegalArgumentException {
                try {
                    //call to super.set() for parameter checks
                    super.set(newValue);
                } catch (NullPointerException | IllegalArgumentException anException) {
                    SmartsFragmenter.LOGGER.log(Level.WARNING, anException.toString(), anException);
                    GuiUtil.guiExceptionAlert(Message.get("Fragmenter.IllegalSettingValue.Title"),
                            Message.get("Fragmenter.IllegalSettingValue.Header"),
                            anException.toString(),
                            anException);
                    //re-throws the exception to properly reset the binding
                    throw anException;
                }
            }
        };
    }

    /**
     * Returns the compiled SMARTS patterns of the current pattern list, in their order. The patterns are compiled
     * again if the pattern list has changed since the last call. Automatic preparation of the target molecule is
     * disabled because the molecule is prepared once for all patterns.
     *
     * @return compiled patterns
     */
    private List<CompiledPattern> getCompiledPatterns() {
        String tmpPatternListText = this.patternsSetting.get();
        if (Objects.isNull(this.compiledPatterns) || !tmpPatternListText.equals(this.compiledPatternsText)) {
            List<SimpleSmartsPatternListProperty.SmartsPatternEntry> tmpEntries =
                    SimpleSmartsPatternListProperty.parseEntries(tmpPatternListText);
            List<CompiledPattern> tmpCompiledPatterns = new ArrayList<>(tmpEntries.size());
            for (SimpleSmartsPatternListProperty.SmartsPatternEntry tmpEntry : tmpEntries) {
                SmartsPattern tmpPattern = SmartsPattern.create(tmpEntry.smarts(), SilentChemObjectBuilder.getInstance())
                        .setPrepare(false);
                tmpCompiledPatterns.add(new CompiledPattern(tmpPattern, tmpEntry.getLabel()));
            }
            this.compiledPatterns = tmpCompiledPatterns;
            this.compiledPatternsText = tmpPatternListText;
        }
        return this.compiledPatterns;
    }
    //</editor-fold>
    //
    //<editor-fold desc="Private static methods">
    /**
     * Returns the unique matches of the given pattern in the given molecule, i.e. one mapping for every set of matched
     * atoms. The mappings are counted while they are enumerated, before mappings onto the same atoms are merged.
     *
     * @param aPattern the compiled pattern
     * @param aMolecule the prepared molecule
     * @return atom indices of every unique match
     * @throws IllegalArgumentException if the pattern has more than {@link #MAXIMUM_NUMBER_OF_MAPPINGS_PER_PATTERN}
     * mappings onto the molecule
     */
    private static int[][] getUniqueMatches(CompiledPattern aPattern, IAtomContainer aMolecule) throws IllegalArgumentException {
        int[] tmpMappingCount = new int[1];
        //the mappings are enumerated lazily, so the enumeration stops as soon as the limit is exceeded
        return aPattern.pattern().matchAll(aMolecule)
                .filter(aMapping -> {
                    if (++tmpMappingCount[0] > SmartsFragmenter.MAXIMUM_NUMBER_OF_MAPPINGS_PER_PATTERN) {
                        throw new IllegalArgumentException(String.format(
                                "The SMARTS pattern \"%s\" has more than %d mappings onto the molecule; it is too unspecific"
                                        + " for this molecule.",
                                aPattern.category(), SmartsFragmenter.MAXIMUM_NUMBER_OF_MAPPINGS_PER_PATTERN));
                    }
                    return true;
                })
                .uniqueAtoms()
                .toArray();
    }

    /**
     * Creates a fragment that consists of the given atoms and all bonds between them, see the class documentation.
     *
     * @param aMolecule the prepared molecule, see {@link #prepareMolecule(IAtomContainer)}
     * @param anAtomIndices indices of the atoms of the fragment
     * @param isSaturated whether free valences resulting from cut bonds are saturated with implicit hydrogen atoms
     * @return new atom container of the fragment
     * @throws CloneNotSupportedException if an atom cannot be cloned
     */
    private static IAtomContainer createFragment(IAtomContainer aMolecule, int[] anAtomIndices, boolean isSaturated)
            throws CloneNotSupportedException {
        int[] tmpAddedHydrogenCounts = new int[anAtomIndices.length];
        boolean[] tmpHasCutAromaticBond = new boolean[anAtomIndices.length];
        IAtomContainer tmpFragment = SmartsFragmenter.copyAtomsAndBonds(aMolecule, anAtomIndices, tmpAddedHydrogenCounts,
                tmpHasCutAromaticBond);
        SmartsFragmenter.assignAromaticBondOrders(aMolecule, anAtomIndices, tmpFragment, tmpAddedHydrogenCounts,
                tmpHasCutAromaticBond);
        //ring perception and Daylight aromaticity detection, as for the molecule prior to SMARTS matching
        SmartsPattern.prepare(tmpFragment);
        if (!isSaturated) {
            //bond orders and aromaticity were determined for the saturated fragment, so that both options agree in them
            for (int i = 0; i < anAtomIndices.length; i++) {
                IAtom tmpAtom = tmpFragment.getAtom(i);
                tmpAtom.setImplicitHydrogenCount(tmpAtom.getImplicitHydrogenCount() - tmpAddedHydrogenCounts[i]);
            }
        }
        SmartsFragmenter.addStereoElements(aMolecule, anAtomIndices, tmpFragment, isSaturated);
        return tmpFragment;
    }

    /**
     * Returns a clone of the given molecule that is prepared for matching all SMARTS patterns: unset implicit hydrogen
     * counts are set to zero, unset bond orders of aromatic systems are resolved by kekulization, and ring atoms and
     * bonds are marked and the Daylight aromaticity model is applied (see {@link SmartsPattern#prepare(IAtomContainer)}).
     *
     * @param aMolecule the molecule to fragment, it is not altered
     * @return prepared clone of the given molecule
     * @throws CloneNotSupportedException if the molecule cannot be cloned
     * @throws CDKException if unset bond orders cannot be resolved; such molecules should have been filtered
     */
    private static IAtomContainer prepareMolecule(IAtomContainer aMolecule) throws CloneNotSupportedException, CDKException {
        IAtomContainer tmpMoleculeClone = aMolecule.clone();
        SmartsFragmenter.setUnsetImplicitHydrogenCountsToZero(tmpMoleculeClone);
        if (SmartsFragmenter.hasUnsetBondOrders(tmpMoleculeClone)) {
            Kekulization.kekulize(tmpMoleculeClone);
        }
        SmartsPattern.prepare(tmpMoleculeClone);
        return tmpMoleculeClone;
    }

    /**
     * Sets the implicit hydrogen counts of all atoms of the given molecule that have none to zero, as the importer does.
     *
     * @param aMolecule the molecule to alter
     */
    private static void setUnsetImplicitHydrogenCountsToZero(IAtomContainer aMolecule) {
        for (IAtom tmpAtom : aMolecule.atoms()) {
            if (Objects.isNull(tmpAtom.getImplicitHydrogenCount())) {
                tmpAtom.setImplicitHydrogenCount(0);
            }
        }
    }

    /**
     * Checks whether the given molecule has bonds with unset bond order.
     *
     * @param aMolecule the molecule to check
     * @return true if at least one bond order is null or unset
     */
    private static boolean hasUnsetBondOrders(IAtomContainer aMolecule) {
        for (IBond tmpBond : aMolecule.bonds()) {
            if (Objects.isNull(tmpBond.getOrder()) || tmpBond.getOrder() == IBond.Order.UNSET) {
                return true;
            }
        }
        return false;
    }

    /**
     * Computes the canonical rank of every atom as its position in the unique SMILES code of the molecule. This
     * numbering does not depend on the input atom order, and neighbouring atoms get close ranks because the SMILES code
     * is written by a depth-first traversal. Should the SMILES code not be creatable, the ranks of the CDK canonical
     * labelling are used instead, which do not depend on the input atom order either.
     *
     * @param aMolecule the molecule
     * @return canonical rank of every atom, indexed by atom index
     */
    private static int[] getCanonicalRanks(IAtomContainer aMolecule) {
        int[] tmpSmilesOrder = new int[aMolecule.getAtomCount()];
        try {
            new SmilesGenerator(SmiFlavor.Unique).create(aMolecule, tmpSmilesOrder);
            return tmpSmilesOrder;
        } catch (CDKException anException) {
            SmartsFragmenter.LOGGER.log(Level.FINE, "Unique SMILES order not available, canonical labels are used instead.", anException);
        }
        return SmartsFragmenter.getRanksOfLabels(Canon.label(aMolecule, GraphUtil.toAdjList(aMolecule)));
    }

    /**
     * Turns canonical labels into ranks from zero to the number of atoms minus one, in the order of the labels.
     *
     * @param aLabels canonical label of every atom, indexed by atom index
     * @return rank of every atom, indexed by atom index
     */
    private static int[] getRanksOfLabels(long[] aLabels) {
        Integer[] tmpIndices = new Integer[aLabels.length];
        for (int i = 0; i < aLabels.length; i++) {
            tmpIndices[i] = i;
        }
        Arrays.sort(tmpIndices, Comparator.comparingLong((Integer i) -> aLabels[i]).thenComparingInt(i -> i));
        int[] tmpRanks = new int[tmpIndices.length];
        for (int tmpRank = 0; tmpRank < tmpIndices.length; tmpRank++) {
            tmpRanks[tmpIndices[tmpRank]] = tmpRank;
        }
        return tmpRanks;
    }

    /**
     * Sorts the given matches in the lexicographic order of the sorted canonical ranks of their atoms, so that the
     * matches are processed independently of the input atom order. The atom indices of the matches are not altered.
     *
     * @param aMatches matches, each given as atom indices
     * @param aCanonicalRanks canonical rank of every atom, indexed by atom index
     * @return the matches in canonical order
     */
    private static List<int[]> sortByCanonicalRanks(int[][] aMatches, int[] aCanonicalRanks) {
        int[][] tmpSortedRanks = new int[aMatches.length][];
        Integer[] tmpOrder = new Integer[aMatches.length];
        for (int i = 0; i < aMatches.length; i++) {
            int[] tmpRanks = new int[aMatches[i].length];
            for (int j = 0; j < aMatches[i].length; j++) {
                tmpRanks[j] = aCanonicalRanks[aMatches[i][j]];
            }
            Arrays.sort(tmpRanks);
            tmpSortedRanks[i] = tmpRanks;
            tmpOrder[i] = i;
        }
        Arrays.sort(tmpOrder, (a, b) -> Arrays.compare(tmpSortedRanks[a], tmpSortedRanks[b]));
        List<int[]> tmpSortedMatches = new ArrayList<>(aMatches.length);
        for (int tmpIndex : tmpOrder) {
            tmpSortedMatches.add(aMatches[tmpIndex]);
        }
        return tmpSortedMatches;
    }

    /**
     * Checks whether any atom of the given match is flagged.
     *
     * @param aMatch atom indices of the match
     * @param anAtomFlagArray flags, indexed by atom index
     * @return true if at least one atom of the match is flagged
     */
    private static boolean isAnyAtomFlagged(int[] aMatch, boolean[] anAtomFlagArray) {
        for (int tmpAtomIndex : aMatch) {
            if (anAtomFlagArray[tmpAtomIndex]) {
                return true;
            }
        }
        return false;
    }

    /**
     * Returns the connected components of the atoms that are not part of any returned match, considering only the
     * bonds between these atoms. The components are ordered by the smallest canonical rank of their atoms.
     *
     * @param aMolecule the prepared molecule
     * @param anIsAtomMatchedArray flags of the atoms that are part of a returned match, indexed by atom index
     * @param aCanonicalRanks canonical rank of every atom, indexed by atom index
     * @return atom indices of every remainder component
     */
    private static List<int[]> getRemainderComponents(IAtomContainer aMolecule, boolean[] anIsAtomMatchedArray,
                                                      int[] aCanonicalRanks) {
        int[][] tmpAdjacencyList = GraphUtil.toAdjList(aMolecule);
        boolean[] tmpIsVisited = new boolean[tmpAdjacencyList.length];
        //start atoms in canonical order, so that the components are ordered by their smallest canonical rank
        Integer[] tmpStartAtoms = new Integer[tmpAdjacencyList.length];
        for (int i = 0; i < tmpStartAtoms.length; i++) {
            tmpStartAtoms[i] = i;
        }
        Arrays.sort(tmpStartAtoms, Comparator.comparingInt((Integer i) -> aCanonicalRanks[i]));
        List<int[]> tmpComponents = new ArrayList<>();
        for (int tmpStartAtom : tmpStartAtoms) {
            if (anIsAtomMatchedArray[tmpStartAtom] || tmpIsVisited[tmpStartAtom]) {
                continue;
            }
            List<Integer> tmpComponent = new ArrayList<>();
            Deque<Integer> tmpQueue = new ArrayDeque<>();
            tmpQueue.add(tmpStartAtom);
            tmpIsVisited[tmpStartAtom] = true;
            while (!tmpQueue.isEmpty()) {
                int tmpAtom = tmpQueue.poll();
                tmpComponent.add(tmpAtom);
                for (int tmpNeighbour : tmpAdjacencyList[tmpAtom]) {
                    if (!anIsAtomMatchedArray[tmpNeighbour] && !tmpIsVisited[tmpNeighbour]) {
                        tmpIsVisited[tmpNeighbour] = true;
                        tmpQueue.add(tmpNeighbour);
                    }
                }
            }
            tmpComponents.add(tmpComponent.stream().mapToInt(Integer::intValue).toArray());
        }
        return tmpComponents;
    }

    /**
     * Copies the given atoms and all bonds between them into a new atom container and saturates the free valences
     * resulting from bonds to other atoms with implicit hydrogen atoms. The number of hydrogen atoms added to every
     * atom is stored in the given array, so that they can be removed again. The aromatic flags of the atoms and bonds
     * are copied, the orders of the aromatic bonds are left unset so that they can be assigned afterwards (see
     * {@link #assignAromaticBondOrders(IAtomContainer, int[], IAtomContainer, int[], boolean[])}), and every cut aromatic
     * bond counts as a single bond, whatever its order in the Kekulé structure of the given molecule is.
     *
     * @param aMolecule the prepared molecule
     * @param anAtomIndices indices of the atoms to copy; the i-th atom of the new container is a copy of the atom with
     *                      the i-th index
     * @param anAddedHydrogenCountArray array of the same length as the atom indices that is filled with the number of
     *                                  implicit hydrogen atoms added to each atom
     * @param aHasCutAromaticBondArray array of the same length as the atom indices that is filled with whether an
     *                                 aromatic bond of the respective atom was cut
     * @return new atom container of the given atoms and the bonds between them
     * @throws CloneNotSupportedException if an atom cannot be cloned
     */
    private static IAtomContainer copyAtomsAndBonds(IAtomContainer aMolecule, int[] anAtomIndices,
                                                    int[] anAddedHydrogenCountArray, boolean[] aHasCutAromaticBondArray)
            throws CloneNotSupportedException {
        IChemObjectBuilder tmpBuilder = aMolecule.getBuilder();
        IAtomContainer tmpFragment = tmpBuilder.newAtomContainer();
        int[] tmpFragmentIndexOfAtom = new int[aMolecule.getAtomCount()];
        Arrays.fill(tmpFragmentIndexOfAtom, -1);
        for (int i = 0; i < anAtomIndices.length; i++) {
            IAtom tmpOriginalAtom = aMolecule.getAtom(anAtomIndices[i]);
            IAtom tmpFragmentAtom = tmpOriginalAtom.clone();
            tmpFragmentAtom.setImplicitHydrogenCount(tmpOriginalAtom.getImplicitHydrogenCount());
            tmpFragmentAtom.setIsAromatic(tmpOriginalAtom.isAromatic());
            tmpFragmentAtom.setIsInRing(false);
            tmpFragment.addAtom(tmpFragmentAtom);
            tmpFragmentIndexOfAtom[anAtomIndices[i]] = i;
            anAddedHydrogenCountArray[i] = 0;
            aHasCutAromaticBondArray[i] = false;
        }
        for (IBond tmpBond : aMolecule.bonds()) {
            int tmpBegin = tmpFragmentIndexOfAtom[aMolecule.indexOf(tmpBond.getBegin())];
            int tmpEnd = tmpFragmentIndexOfAtom[aMolecule.indexOf(tmpBond.getEnd())];
            boolean tmpIsAromaticBond = tmpBond.isAromatic();
            if (tmpBegin >= 0 && tmpEnd >= 0) {
                IBond tmpFragmentBond = tmpBuilder.newInstance(IBond.class, tmpFragment.getAtom(tmpBegin),
                        tmpFragment.getAtom(tmpEnd), tmpIsAromaticBond ? IBond.Order.UNSET : tmpBond.getOrder());
                tmpFragmentBond.setIsAromatic(tmpIsAromaticBond);
                tmpFragment.addBond(tmpFragmentBond);
            } else if (tmpBegin >= 0 || tmpEnd >= 0) {
                //bond to an atom outside the fragment is cut, saturate the free valence with hydrogen atoms
                int tmpFragmentAtomIndex = tmpBegin >= 0 ? tmpBegin : tmpEnd;
                int tmpHydrogenCount = tmpIsAromaticBond ? 1 : tmpBond.getOrder().numeric();
                IAtom tmpAtom = tmpFragment.getAtom(tmpFragmentAtomIndex);
                tmpAtom.setImplicitHydrogenCount(tmpAtom.getImplicitHydrogenCount() + tmpHydrogenCount);
                anAddedHydrogenCountArray[tmpFragmentAtomIndex] += tmpHydrogenCount;
                aHasCutAromaticBondArray[tmpFragmentAtomIndex] = aHasCutAromaticBondArray[tmpFragmentAtomIndex] || tmpIsAromaticBond;
            }
        }
        return tmpFragment;
    }

    /**
     * Assigns orders to the aromatic bonds of the given fragment, which were left unset by
     * {@link #copyAtomsAndBonds(IAtomContainer, int[], int[], boolean[])}, in a way that depends neither on the Kekulé
     * structure of the molecule nor on its atom order. The atoms that carry a double bond of an aromatic system in the
     * molecule are the same in all of its Kekulé structures; in the fragment, as many of them as possible get a double
     * bond to one another along the aromatic bonds of the fragment (maximum matching). If this is possible for all of
     * them, the aromatic part of the fragment gets a Kekulé structure. Otherwise, e.g. for three atoms of a benzene
     * ring, every atom that is left without a double bond gets one more hydrogen atom instead, which is counted in the
     * given array like the hydrogen atoms that saturate cut bonds. Since several assignments with the same number of
     * double bonds can exist, which are different compounds (tautomers), the atoms left without a double bond are
     * chosen by fixed rules: preferably atoms at a cut aromatic bond, because their double bond partner can be
     * outside the fragment, among these preferably carbon atoms, so that double bonds stay at heteroatoms, and then by
     * the canonical numbering of the fragment. All other aromatic bonds become single bonds.
     *
     * @param aMolecule the prepared molecule, with a Kekulé structure and aromatic flags
     * @param anAtomIndices indices of the atoms of the fragment; the i-th atom of the fragment is a copy of the atom
     *                      with the i-th index
     * @param aFragment the fragment whose aromatic bonds have unset orders
     * @param anAddedHydrogenCountArray number of implicit hydrogen atoms added to each atom of the fragment, updated
     *                                  for the atoms left without a double bond
     * @param aHasCutAromaticBondArray whether an aromatic bond of the respective atom of the fragment was cut
     */
    private static void assignAromaticBondOrders(IAtomContainer aMolecule, int[] anAtomIndices, IAtomContainer aFragment,
                                                 int[] anAddedHydrogenCountArray, boolean[] aHasCutAromaticBondArray) {
        int tmpAtomCount = anAtomIndices.length;
        boolean[] tmpNeedsDoubleBond = new boolean[tmpAtomCount];
        boolean tmpIsAnyDoubleBondNeeded = false;
        for (int i = 0; i < tmpAtomCount; i++) {
            for (IBond tmpBond : aMolecule.getConnectedBondsList(aMolecule.getAtom(anAtomIndices[i]))) {
                if (tmpBond.isAromatic() && tmpBond.getOrder() == IBond.Order.DOUBLE) {
                    tmpNeedsDoubleBond[i] = true;
                    tmpIsAnyDoubleBondNeeded = true;
                    break;
                }
            }
        }
        if (tmpIsAnyDoubleBondNeeded) {
            //canonical numbering of the fragment that distinguishes the roles of the atoms in the assignment
            int[][] tmpAdjacencyList = GraphUtil.toAdjList(aFragment);
            long[] tmpInvariants = Canon.basicInvariants(aFragment, tmpAdjacencyList);
            for (int i = 0; i < tmpAtomCount; i++) {
                IAtom tmpAtom = aFragment.getAtom(i);
                int tmpBondOrderSum = 0;
                for (IBond tmpBond : aFragment.getConnectedBondsList(tmpAtom)) {
                    //aromatic bonds have no order yet
                    tmpBondOrderSum += tmpBond.isAromatic() ? 0 : tmpBond.getOrder().numeric();
                }
                //the number of added hydrogen atoms distinguishes atoms that differ only if no saturation is set
                tmpInvariants[i] = (tmpInvariants[i] << 11)
                        | ((anAddedHydrogenCountArray[i] & 0xf) << 7)
                        | ((tmpBondOrderSum & 0xf) << 3)
                        | (tmpAtom.isAromatic() ? 4 : 0)
                        | (tmpNeedsDoubleBond[i] ? 2 : 0)
                        | (aHasCutAromaticBondArray[i] ? 1 : 0);
            }
            int[] tmpRanks = SmartsFragmenter.getRanksOfLabels(Canon.label(aFragment, tmpAdjacencyList, tmpInvariants));
            int[] tmpAtomOfRank = new int[tmpAtomCount];
            for (int i = 0; i < tmpAtomCount; i++) {
                tmpAtomOfRank[tmpRanks[i]] = i;
            }
            //graph of the aromatic bonds between the atoms that need a double bond, in canonical numbering; the
            // additional last vertex has no edges, see getMaximumMatching()
            List<List<Integer>> tmpNeighbourLists = new ArrayList<>(tmpAtomCount + 1);
            for (int i = 0; i <= tmpAtomCount; i++) {
                tmpNeighbourLists.add(new ArrayList<>(3));
            }
            for (IBond tmpBond : aFragment.bonds()) {
                int tmpBegin = aFragment.indexOf(tmpBond.getBegin());
                int tmpEnd = aFragment.indexOf(tmpBond.getEnd());
                if (tmpBond.isAromatic() && tmpNeedsDoubleBond[tmpBegin] && tmpNeedsDoubleBond[tmpEnd]) {
                    tmpNeighbourLists.get(tmpRanks[tmpBegin]).add(tmpRanks[tmpEnd]);
                    tmpNeighbourLists.get(tmpRanks[tmpEnd]).add(tmpRanks[tmpBegin]);
                }
            }
            int[][] tmpGraph = new int[tmpAtomCount + 1][];
            for (int i = 0; i <= tmpAtomCount; i++) {
                tmpGraph[i] = tmpNeighbourLists.get(i).stream().mapToInt(Integer::intValue).sorted().toArray();
            }
            BitSet tmpVertices = new BitSet(tmpAtomCount + 1);
            for (int i = 0; i < tmpAtomCount; i++) {
                if (tmpNeedsDoubleBond[i]) {
                    tmpVertices.set(tmpRanks[i]);
                }
            }
            Matching tmpMatching = SmartsFragmenter.getMaximumMatching(tmpGraph, tmpVertices);
            int tmpMatchedCount = SmartsFragmenter.countMatchedVertices(tmpMatching, tmpVertices);
            if (tmpMatchedCount < tmpVertices.cardinality()) {
                //not all atoms can get a double bond; choose the atoms that are left without one by priority: removing
                // an atom is accepted if as many double bonds as before can still be assigned
                Integer[] tmpCandidates = tmpVertices.stream().boxed().toArray(Integer[]::new);
                Arrays.sort(tmpCandidates, Comparator
                        .comparing((Integer aRank) -> !aHasCutAromaticBondArray[tmpAtomOfRank[aRank]])
                        .thenComparing(aRank -> !Objects.equals(aFragment.getAtom(tmpAtomOfRank[aRank]).getAtomicNumber(), IElement.C))
                        .thenComparingInt(aRank -> aRank));
                for (int tmpCandidate : tmpCandidates) {
                    if (tmpMatchedCount == tmpVertices.cardinality()) {
                        break;
                    }
                    tmpVertices.clear(tmpCandidate);
                    Matching tmpMatchingWithoutCandidate = SmartsFragmenter.getMaximumMatching(tmpGraph, tmpVertices);
                    if (SmartsFragmenter.countMatchedVertices(tmpMatchingWithoutCandidate, tmpVertices) == tmpMatchedCount) {
                        tmpMatching = tmpMatchingWithoutCandidate;
                    } else {
                        tmpVertices.set(tmpCandidate);
                    }
                }
            }
            for (int i = 0; i < tmpAtomCount; i++) {
                if (!tmpNeedsDoubleBond[i]) {
                    continue;
                }
                int tmpRank = tmpRanks[i];
                if (tmpVertices.get(tmpRank) && tmpMatching.matched(tmpRank)) {
                    int tmpPartner = tmpAtomOfRank[tmpMatching.other(tmpRank)];
                    aFragment.getBond(aFragment.getAtom(i), aFragment.getAtom(tmpPartner)).setOrder(IBond.Order.DOUBLE);
                } else {
                    IAtom tmpAtom = aFragment.getAtom(i);
                    tmpAtom.setImplicitHydrogenCount(tmpAtom.getImplicitHydrogenCount() + 1);
                    anAddedHydrogenCountArray[i]++;
                }
            }
        }
        for (IBond tmpBond : aFragment.bonds()) {
            if (tmpBond.getOrder() == IBond.Order.UNSET) {
                tmpBond.setOrder(IBond.Order.SINGLE);
            }
        }
    }

    /**
     * Computes a maximum matching of the given vertices in the given graph, i.e. a largest possible set of edges
     * between these vertices that do not share a vertex.
     *
     * @param aGraph adjacency list of the graph; its last vertex must have no edges and must not be one of the given
     *               vertices, it is used to make the number of vertices even because {@link Matching#perfect(int[][], BitSet)}
     *               does not search for a matching of an odd number of vertices
     * @param aVertexSet the vertices to match, it is not altered
     * @return maximum matching of the given vertices
     */
    private static Matching getMaximumMatching(int[][] aGraph, BitSet aVertexSet) {
        Matching tmpMatching = Matching.withCapacity(aGraph.length);
        BitSet tmpVertices = (BitSet) aVertexSet.clone();
        if (tmpVertices.cardinality() % 2 == 1) {
            tmpVertices.set(aGraph.length - 1);
        }
        //if no perfect matching exists, the matching is maximised nevertheless
        tmpMatching.perfect(aGraph, tmpVertices);
        return tmpMatching;
    }

    /**
     * Counts the vertices of the given set that are matched in the given matching.
     *
     * @param aMatching the matching
     * @param aVertexSet the vertices to count
     * @return number of matched vertices
     */
    private static int countMatchedVertices(Matching aMatching, BitSet aVertexSet) {
        int tmpCount = 0;
        for (int tmpVertex = aVertexSet.nextSetBit(0); tmpVertex >= 0; tmpVertex = aVertexSet.nextSetBit(tmpVertex + 1)) {
            if (aMatching.matched(tmpVertex)) {
                tmpCount++;
            }
        }
        return tmpCount;
    }

    /**
     * Adds the stereo elements of the given molecule to the fragment that can be transferred and still describe a
     * stereogenic unit in the fragment. Elements whose atoms and bonds are all part of the fragment are transferred
     * as they are. If the fragment is saturated with hydrogen atoms, elements at the border of the fragment are
     * transferred as well where the cut bond is replaced by a hydrogen atom at the same position:
     * <ul>
     *   <li>A tetrahedral centre whose only cut neighbour is replaced by an implicit hydrogen atom is kept if it did not
     *   carry a hydrogen atom before; the central atom takes the place of the cut neighbour in the carriers, which is
     *   how the CDK encodes an implicit hydrogen atom, so the spatial arrangement is unchanged. Centres with more than
     *   one cut neighbour or with a hydrogen atom before end up with at least two hydrogen atoms and are dropped.</li>
     *   <li>A stereo double bond whose referenced substituent on one end was cut refers to the other substituent on
     *   this end instead, with the inverted configuration (cis/trans); if there is no other substituent on this end,
     *   i.e. it carries two hydrogen atoms now, the element is dropped.</li>
     * </ul>
     * Without saturation, the atoms at a cut bond have an open valence instead of a hydrogen atom, which is no valid
     * stereocentre or stereo double bond end, so these border elements are dropped. Other element types, e.g. extended
     * tetrahedral (allenes) or atropisomeric ones, are only transferred if they are completely part of the fragment.
     * Finally, tetrahedral and double bond elements are dropped if they do not describe a stereogenic unit of the
     * finished fragment (see {@link #getStereogenicElements(IAtomContainer, List)}), e.g. if a cut made two ligands of a
     * centre identical; otherwise, the two enantiomers of the input would yield two different SMILES codes for one and
     * the same achiral fragment.
     *
     * @param aMolecule the prepared molecule
     * @param anAtomIndices indices of the atoms of the fragment; the i-th atom of the fragment is a copy of the atom
     *                      with the i-th index
     * @param aFragment the finished fragment, saturated or not
     * @param isSaturated whether the free valences resulting from cut bonds were saturated with implicit hydrogen atoms
     */
    @SuppressWarnings({"rawtypes", "unchecked"})
    private static void addStereoElements(IAtomContainer aMolecule, int[] anAtomIndices, IAtomContainer aFragment,
                                          boolean isSaturated) {
        if (!aMolecule.stereoElements().iterator().hasNext()) {
            return;
        }
        Map<IAtom, IAtom> tmpAtomMap = new HashMap<>(CollectionUtil.calculateInitialHashCollectionCapacity(anAtomIndices.length));
        for (int i = 0; i < anAtomIndices.length; i++) {
            tmpAtomMap.put(aMolecule.getAtom(anAtomIndices[i]), aFragment.getAtom(i));
        }
        Map<IBond, IBond> tmpBondMap = new HashMap<>(CollectionUtil.calculateInitialHashCollectionCapacity(aFragment.getBondCount()));
        for (IBond tmpBond : aMolecule.bonds()) {
            IAtom tmpBegin = tmpAtomMap.get(tmpBond.getBegin());
            IAtom tmpEnd = tmpAtomMap.get(tmpBond.getEnd());
            if (!Objects.isNull(tmpBegin) && !Objects.isNull(tmpEnd)) {
                tmpBondMap.put(tmpBond, aFragment.getBond(tmpBegin, tmpEnd));
            }
        }
        List<IStereoElement> tmpCandidates = new ArrayList<>();
        for (IStereoElement tmpStereoElement : aMolecule.stereoElements()) {
            IStereoElement tmpMappedElement;
            if (tmpStereoElement instanceof ITetrahedralChirality tmpTetrahedralElement) {
                tmpMappedElement = SmartsFragmenter.mapTetrahedralElement(aMolecule, tmpTetrahedralElement,
                        tmpAtomMap, tmpBondMap, isSaturated);
            } else if (tmpStereoElement instanceof IDoubleBondStereochemistry tmpDoubleBondElement) {
                tmpMappedElement = SmartsFragmenter.mapDoubleBondElement(aMolecule, tmpDoubleBondElement,
                        tmpAtomMap, tmpBondMap, isSaturated);
            } else {
                boolean tmpIsContained = SmartsFragmenter.isMapped(tmpStereoElement.getFocus(), tmpAtomMap, tmpBondMap);
                for (Object tmpCarrier : tmpStereoElement.getCarriers()) {
                    tmpIsContained = tmpIsContained && SmartsFragmenter.isMapped(tmpCarrier, tmpAtomMap, tmpBondMap);
                }
                tmpMappedElement = tmpIsContained ? tmpStereoElement.map(tmpAtomMap, tmpBondMap) : null;
            }
            if (!Objects.isNull(tmpMappedElement)) {
                tmpCandidates.add(tmpMappedElement);
            }
        }
        if (tmpCandidates.isEmpty()) {
            //nothing to transfer, the stereocentre perception of the fragment is not needed
            return;
        }
        for (IStereoElement tmpStereoElement : SmartsFragmenter.getStereogenicElements(aFragment, tmpCandidates)) {
            aFragment.addStereoElement(tmpStereoElement);
        }
    }

    /**
     * Maps a tetrahedral stereo element of the molecule onto the fragment, see
     * {@link #addStereoElements(IAtomContainer, int[], IAtomContainer, boolean)}.
     *
     * @param aMolecule the prepared molecule
     * @param anElement the tetrahedral element of the molecule
     * @param anAtomMap map of the molecule atoms to the fragment atoms
     * @param aBondMap map of the molecule bonds to the fragment bonds
     * @param isSaturated whether cut bonds were saturated with implicit hydrogen atoms
     * @return the element for the fragment or null if it cannot be transferred
     */
    @SuppressWarnings({"rawtypes", "unchecked"})
    private static IStereoElement mapTetrahedralElement(IAtomContainer aMolecule, ITetrahedralChirality anElement,
                                                        Map<IAtom, IAtom> anAtomMap, Map<IBond, IBond> aBondMap,
                                                        boolean isSaturated) {
        IAtom tmpFocus = anElement.getFocus();
        if (!anAtomMap.containsKey(tmpFocus)) {
            return null;
        }
        List<IAtom> tmpCutCarriers = new ArrayList<>(1);
        boolean tmpHasHydrogen = false;
        for (IAtom tmpCarrier : anElement.getCarriers()) {
            //the CDK gives the central atom itself as carrier for an implicit hydrogen atom
            if (tmpCarrier.equals(tmpFocus) || Objects.equals(tmpCarrier.getAtomicNumber(), IElement.H)) {
                tmpHasHydrogen = true;
            }
            if (!anAtomMap.containsKey(tmpCarrier)) {
                tmpCutCarriers.add(tmpCarrier);
            }
        }
        if (tmpCutCarriers.isEmpty()) {
            return anElement.map(anAtomMap, aBondMap);
        }
        if (!isSaturated || tmpCutCarriers.size() > 1 || tmpHasHydrogen
                || !Objects.equals(tmpFocus.getImplicitHydrogenCount(), 0)) {
            return null;
        }
        IBond tmpCutBond = aMolecule.getBond(tmpFocus, tmpCutCarriers.getFirst());
        if (Objects.isNull(tmpCutBond) || tmpCutBond.getOrder() != IBond.Order.SINGLE) {
            return null;
        }
        //the cut neighbour became the only (implicit) hydrogen atom of the centre, which takes its place
        Map<IAtom, IAtom> tmpAtomMap = new HashMap<>(anAtomMap);
        tmpAtomMap.put(tmpCutCarriers.getFirst(), anAtomMap.get(tmpFocus));
        return anElement.map(tmpAtomMap, aBondMap);
    }

    /**
     * Maps a double bond stereo element of the molecule onto the fragment, see
     * {@link #addStereoElements(IAtomContainer, int[], IAtomContainer, boolean)}.
     *
     * @param aMolecule the prepared molecule
     * @param anElement the double bond element of the molecule
     * @param anAtomMap map of the molecule atoms to the fragment atoms
     * @param aBondMap map of the molecule bonds to the fragment bonds
     * @param isSaturated whether cut bonds were saturated with implicit hydrogen atoms
     * @return the element for the fragment or null if it cannot be transferred
     */
    @SuppressWarnings({"rawtypes", "unchecked"})
    private static IStereoElement mapDoubleBondElement(IAtomContainer aMolecule, IDoubleBondStereochemistry anElement,
                                                       Map<IAtom, IAtom> anAtomMap, Map<IBond, IBond> aBondMap,
                                                       boolean isSaturated) {
        IBond tmpDoubleBond = anElement.getStereoBond();
        if (!aBondMap.containsKey(tmpDoubleBond)) {
            return null;
        }
        Map<IBond, IBond> tmpBondMap = aBondMap;
        boolean tmpIsInverted = false;
        for (IBond tmpCarrier : anElement.getBonds()) {
            if (aBondMap.containsKey(tmpCarrier)) {
                continue;
            }
            if (!isSaturated) {
                return null;
            }
            //the referenced substituent was cut, refer to the other substituent on this end instead
            IAtom tmpEndAtom = tmpCarrier.contains(tmpDoubleBond.getBegin()) ? tmpDoubleBond.getBegin() : tmpDoubleBond.getEnd();
            IBond tmpOtherCarrier = null;
            for (IBond tmpBond : aMolecule.getConnectedBondsList(tmpEndAtom)) {
                if (!tmpBond.equals(tmpDoubleBond) && !tmpBond.equals(tmpCarrier) && aBondMap.containsKey(tmpBond)) {
                    tmpOtherCarrier = tmpBond;
                }
            }
            if (Objects.isNull(tmpOtherCarrier)) {
                //only hydrogen atoms are left on this end
                return null;
            }
            if (tmpBondMap == aBondMap) {
                tmpBondMap = new HashMap<>(aBondMap);
            }
            tmpBondMap.put(tmpCarrier, aBondMap.get(tmpOtherCarrier));
            tmpIsInverted = !tmpIsInverted;
        }
        IStereoElement tmpMappedElement = anElement.map(anAtomMap, tmpBondMap);
        if (tmpIsInverted) {
            //the other substituent lies on the opposite side
            tmpMappedElement.setConfigOrder(tmpMappedElement.getConfigOrder() == IStereoElement.TOGETHER
                    ? IStereoElement.OPPOSITE : IStereoElement.TOGETHER);
        }
        return tmpMappedElement;
    }

    /**
     * Returns those of the given stereo elements of the fragment that describe a stereogenic unit of the fragment.
     * Tetrahedral and double bond elements are checked with the stereocentre perception of the CDK
     * ({@link Stereocenters}), which works on the constitution: an element is dropped if its central atom or one of its
     * double bond atoms is no stereocentre, e.g. because it carries two hydrogen atoms or two constitutionally
     * equivalent terminal ligands, or because it has an open valence. If an atom has constitutionally equivalent
     * ligands with further atoms (potential or para stereocentre), it is only stereogenic if these ligands differ in
     * their configuration; the element is then kept only if another stereo element of the fragment that is kept itself
     * lies in these ligands (e.g. the pseudo-asymmetric middle carbon atom of ribitol and xylitol), and dropped otherwise
     * (e.g. 3-methylpentan-3-ol). Whether ligands with the same constitution and the same configuration make a unit
     * non-stereogenic is not checked here. Elements of other types are returned unchanged.
     *
     * @param aFragment the fragment, without stereo elements
     * @param anElementList stereo elements mapped onto the fragment
     * @return stereo elements to keep, in the given order
     */
    @SuppressWarnings("rawtypes")
    private static List<IStereoElement> getStereogenicElements(IAtomContainer aFragment, List<IStereoElement> anElementList) {
        Stereocenters tmpStereocenters = Stereocenters.of(aFragment);
        int[][] tmpAdjacencyList = GraphUtil.toAdjList(aFragment);
        long[] tmpSymmetryClasses = Canon.symmetry(aFragment, tmpAdjacencyList);
        //central atoms and double bond atoms of the elements, null for other element types
        List<int[]> tmpStereoAtomsOfElements = new ArrayList<>(anElementList.size());
        for (IStereoElement tmpElement : anElementList) {
            if (tmpElement instanceof ITetrahedralChirality tmpTetrahedralElement) {
                tmpStereoAtomsOfElements.add(new int[] {aFragment.indexOf(tmpTetrahedralElement.getFocus())});
            } else if (tmpElement instanceof IDoubleBondStereochemistry tmpDoubleBondElement) {
                tmpStereoAtomsOfElements.add(new int[] {aFragment.indexOf(tmpDoubleBondElement.getStereoBond().getBegin()),
                        aFragment.indexOf(tmpDoubleBondElement.getStereoBond().getEnd())});
            } else {
                tmpStereoAtomsOfElements.add(null);
            }
        }
        //elements with an atom that is no stereocentre are dropped right away
        boolean[] tmpIsKept = new boolean[anElementList.size()];
        for (int i = 0; i < anElementList.size(); i++) {
            tmpIsKept[i] = true;
            if (!Objects.isNull(tmpStereoAtomsOfElements.get(i))) {
                for (int tmpAtomIndex : tmpStereoAtomsOfElements.get(i)) {
                    if (tmpStereocenters.stereocenterType(tmpAtomIndex) == Stereocenters.Stereocenter.Non) {
                        tmpIsKept[i] = false;
                    }
                }
            }
        }
        //elements with equivalent ligands need another kept element in these ligands; dropping an element can take
        // this support from another one, so this is repeated until nothing changes anymore
        boolean tmpHasChanged;
        do {
            tmpHasChanged = false;
            for (int i = 0; i < anElementList.size(); i++) {
                int[] tmpStereoAtoms = tmpStereoAtomsOfElements.get(i);
                if (!tmpIsKept[i] || Objects.isNull(tmpStereoAtoms)) {
                    continue;
                }
                //atoms of the other kept elements, which can make a unit with equivalent ligands stereogenic
                boolean[] tmpIsAtomOfOtherElement = new boolean[aFragment.getAtomCount()];
                for (int j = 0; j < tmpStereoAtomsOfElements.size(); j++) {
                    if (j != i && tmpIsKept[j] && !Objects.isNull(tmpStereoAtomsOfElements.get(j))) {
                        for (int tmpAtomIndex : tmpStereoAtomsOfElements.get(j)) {
                            tmpIsAtomOfOtherElement[tmpAtomIndex] = true;
                        }
                    }
                }
                for (int tmpAtomIndex : tmpStereoAtoms) {
                    if (tmpStereocenters.stereocenterType(tmpAtomIndex) != Stereocenters.Stereocenter.True
                            && !SmartsFragmenter.hasStereoInEquivalentLigands(tmpAtomIndex, tmpStereoAtoms, tmpAdjacencyList,
                                    tmpSymmetryClasses, tmpIsAtomOfOtherElement)) {
                        tmpIsKept[i] = false;
                        tmpHasChanged = true;
                        break;
                    }
                }
            }
        } while (tmpHasChanged);
        List<IStereoElement> tmpStereogenicElements = new ArrayList<>(anElementList.size());
        for (int i = 0; i < anElementList.size(); i++) {
            if (tmpIsKept[i]) {
                tmpStereogenicElements.add(anElementList.get(i));
            }
        }
        return tmpStereogenicElements;
    }

    /**
     * Checks whether the constitutionally equivalent ligands of the given atom contain an atom of another stereo
     * element. The ligands are followed through the fragment without passing the atoms of the element itself.
     *
     * @param anAtomIndex index of the central atom or double bond atom
     * @param anElementAtoms indices of the central atom or both double bond atoms of the element
     * @param anAdjacencyList adjacency list of the fragment
     * @param aSymmetryClasses constitutional symmetry classes of the atoms of the fragment
     * @param anIsAtomOfOtherElementArray flags of the atoms of the other stereo elements, indexed by atom index
     * @return true if an atom of another element lies in the equivalent ligands, or if there are no equivalent ligands
     */
    private static boolean hasStereoInEquivalentLigands(int anAtomIndex, int[] anElementAtoms, int[][] anAdjacencyList,
                                                        long[] aSymmetryClasses, boolean[] anIsAtomOfOtherElementArray) {
        boolean[] tmpIsVisited = new boolean[anAdjacencyList.length];
        for (int tmpElementAtom : anElementAtoms) {
            tmpIsVisited[tmpElementAtom] = true;
        }
        Deque<Integer> tmpQueue = new ArrayDeque<>();
        for (int tmpLigand : anAdjacencyList[anAtomIndex]) {
            if (tmpIsVisited[tmpLigand]) {
                continue;
            }
            for (int tmpOtherLigand : anAdjacencyList[anAtomIndex]) {
                if (tmpOtherLigand != tmpLigand && !tmpIsVisited[tmpOtherLigand]
                        && aSymmetryClasses[tmpOtherLigand] == aSymmetryClasses[tmpLigand]) {
                    tmpQueue.add(tmpLigand);
                    break;
                }
            }
        }
        if (tmpQueue.isEmpty()) {
            //the stereocentre perception has another reason, keep the element
            return true;
        }
        for (int tmpLigand : tmpQueue) {
            tmpIsVisited[tmpLigand] = true;
        }
        while (!tmpQueue.isEmpty()) {
            int tmpAtom = tmpQueue.poll();
            if (anIsAtomOfOtherElementArray[tmpAtom]) {
                return true;
            }
            for (int tmpNeighbour : anAdjacencyList[tmpAtom]) {
                if (!tmpIsVisited[tmpNeighbour]) {
                    tmpIsVisited[tmpNeighbour] = true;
                    tmpQueue.add(tmpNeighbour);
                }
            }
        }
        return false;
    }

    /**
     * Checks whether the given focus or carrier of a stereo element is an atom or bond that is part of the fragment.
     *
     * @param anObject focus or carrier of a stereo element
     * @param anAtomMap map of the molecule atoms to the fragment atoms
     * @param aBondMap map of the molecule bonds to the fragment bonds
     * @return true if the object is a mapped atom or bond
     */
    private static boolean isMapped(Object anObject, Map<IAtom, IAtom> anAtomMap, Map<IBond, IBond> aBondMap) {
        if (anObject instanceof IAtom tmpAtom) {
            return anAtomMap.containsKey(tmpAtom);
        }
        if (anObject instanceof IBond tmpBond) {
            return aBondMap.containsKey(tmpBond);
        }
        return false;
    }
    //</editor-fold>
}
