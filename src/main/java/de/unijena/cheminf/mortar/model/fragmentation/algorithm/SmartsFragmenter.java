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

import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.io.Importer;
import de.unijena.cheminf.mortar.model.util.IDisplayEnum;
import de.unijena.cheminf.mortar.model.util.PatternListSyntax;
import de.unijena.cheminf.mortar.model.util.SimpleIDisplayEnumConstantProperty;
import de.unijena.cheminf.mortar.model.util.SimplePatternListProperty;

import javafx.beans.property.SimpleBooleanProperty;

import org.openscience.cdk.graph.GraphUtil;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smarts.SmartsPattern;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Objects;

/**
 * Fragmenter that extracts substructures defined by user-supplied SMARTS patterns. Every match of a pattern becomes a
 * fragment that consists of the matched atoms and all bonds between them. Optionally, the remainder of the molecule,
 * i.e. the connected parts of the atoms that are not part of any returned match, is returned as well, so that the
 * molecule is partitioned like by the Ertl fragmenter.
 * <br>
 * <br><b>Patterns</b>: The patterns are given as text with one entry per line, a SMARTS pattern optionally followed by
 * whitespace and a name (see {@link SimplePatternListProperty}). Every match fragment is annotated with the name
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
 * <br><b>Explicit hydrogen atoms</b>: An explicit hydrogen atom, i.e. an atom with atomic number one (any isotope)
 * that has exactly one neighbour, which is no hydrogen atom, belongs to the fragment of its neighbour unless it is
 * matched itself: a match takes along the explicit hydrogen atoms of its atoms that are not part of the match, and
 * these hydrogen atoms count as part of the match, so they are not part of the remainder. Explicit hydrogen atoms
 * are also left out of the canonical order of the atoms. Molecules with explicit hydrogen atoms therefore yield the
 * same fragments as with implicit ones, apart from the representation of the hydrogen atoms, as long as the patterns
 * match both representations alike (unlike, e.g., the degree primitive D, which counts bonds to explicit hydrogen
 * atoms). A hydrogen atom that a pattern matches explicitly, e.g. {@code [2H]} or {@code [#1]}, is part of this
 * match like any other atom. If overlapping matches are filtered, a hydrogen atom that is already part of a returned
 * match is not taken along by a later match of its neighbour; otherwise, every match that contains the neighbour takes
 * it along. The hydrogen atoms of molecular hydrogen and hydrogen atoms with more than one neighbour are treated like
 * all other atoms.
 * <br>
 * <br><b>Fragment construction</b>: Every fragment is built by copying the respective atoms and the bonds between
 * them into a new atom container, without removing bonds from a molecule, so the input molecule is not altered. Free
 * valences resulting from bonds to atoms outside the fragment are saturated with implicit hydrogen atoms; a cut bond
 * of an aromatic system counts as a single bond, whatever its order in the Kekulé structure of the input is. Pseudo
 * atoms (atomic number zero), e.g. dummy atoms that mark attachment points, never get hydrogen atoms and keep their
 * open valences. Bond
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
public class SmartsFragmenter extends AbstractCustomPatternFragmenter {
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
     * Empty array of atom indices, for atoms without explicit hydrogen atoms.
     */
    private static final int[] NO_ATOMS = new int[0];
    //</editor-fold>
    //
    //<editor-fold desc="Private final variables">
    //note: since Java 21, the javadoc build complains about "double comments" when there is a comment
    // for the get() method of the property and the private property itself as well
    private final SimplePatternListProperty patternsSetting;

    private final SimpleIDisplayEnumConstantProperty returnedFragmentsSetting;

    private final SimpleBooleanProperty filterOverlappingMatchesSetting;

    private final SimpleIDisplayEnumConstantProperty fragmentSaturationSetting;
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
        super(4);
        //these names are for internal use, the language-specific display names for the GUI are stored in the maps
        this.patternsSetting = this.createPatternListSetting("SMARTS patterns setting",
                SmartsFragmenter.PATTERNS_SETTING_DEFAULT, PatternListSyntax.SMARTS);
        this.addSetting(this.patternsSetting,
                Message.get("SmartsFragmenter.patternsSetting.displayName"),
                Message.get("SmartsFragmenter.patternsSetting.tooltip"));
        this.returnedFragmentsSetting = this.createEnumSetting("Returned fragments setting",
                SmartsFragmenter.RETURNED_FRAGMENTS_OPTION_DEFAULT, SmartsFragmenterReturnedFragmentsOption.class);
        this.addSetting(this.returnedFragmentsSetting,
                Message.get("SmartsFragmenter.returnedFragmentsSetting.displayName"),
                Message.get("SmartsFragmenter.returnedFragmentsSetting.tooltip"));
        this.filterOverlappingMatchesSetting = new SimpleBooleanProperty(this, "Filter overlapping matches setting",
                SmartsFragmenter.FILTER_OVERLAPPING_MATCHES_SETTING_DEFAULT);
        this.addSetting(this.filterOverlappingMatchesSetting,
                Message.get("SmartsFragmenter.filterOverlappingMatchesSetting.displayName"),
                Message.get("SmartsFragmenter.filterOverlappingMatchesSetting.tooltip"));
        this.fragmentSaturationSetting = this.createEnumSetting("Fragment saturation setting",
                IMoleculeFragmenter.FRAGMENT_SATURATION_OPTION_DEFAULT, IMoleculeFragmenter.FragmentSaturationOption.class);
        this.addSetting(this.fragmentSaturationSetting,
                Message.get("SmartsFragmenter.fragmentSaturationSetting.displayName"),
                Message.get("SmartsFragmenter.fragmentSaturationSetting.tooltip"));
    }
    //</editor-fold>
    //
    //<editor-fold desc="Public properties get">
    /**
     * Returns the pattern list text, one SMARTS pattern per line, optionally followed by whitespace and a name (see
     * {@link SimplePatternListProperty}).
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
    public SimplePatternListProperty patternsSettingProperty() {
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
     * lines and lines starting with "#" are ignored (see {@link SimplePatternListProperty}). The order of the
     * patterns is their priority if overlapping matches are filtered.
     *
     * @param aPatternListText the pattern list text
     * @throws NullPointerException if the given text is null
     * @throws IllegalArgumentException if a line of the given text holds an invalid SMARTS pattern
     */
    public void setPatternsSetting(String aPatternListText) throws NullPointerException, IllegalArgumentException {
        Objects.requireNonNull(aPatternListText, "Given pattern list text is null.");
        //checked here to not trigger the GUI alert of the property
        SimplePatternListProperty.checkText(aPatternListText, PatternListSyntax.SMARTS);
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
            IAtomContainer tmpPreparedMolecule = PatternFragmentationUtil.prepareMolecule(aMolecule);
            int[] tmpCanonicalRanks = PatternFragmentationUtil.getCanonicalRanks(tmpPreparedMolecule);
            int[][] tmpExplicitHydrogenAtoms = SmartsFragmenter.getExplicitHydrogenAtoms(tmpPreparedMolecule);
            //atoms that are part of a returned match, including the explicit hydrogen atoms that it takes along
            boolean[] tmpIsAtomMatched = new boolean[tmpPreparedMolecule.getAtomCount()];
            for (CompiledPattern tmpPattern : tmpPatterns) {
                int[][] tmpMatches = SmartsFragmenter.getUniqueMatches(tmpPattern, tmpPreparedMolecule);
                for (int[] tmpMatch : PatternFragmentationUtil.sortByCanonicalRanks(tmpMatches, tmpCanonicalRanks)) {
                    if (tmpIsOverlapFiltered && PatternFragmentationUtil.isAnyAtomFlagged(tmpMatch, tmpIsAtomMatched)) {
                        continue;
                    }
                    int[] tmpFragmentAtoms = SmartsFragmenter.addExplicitHydrogenAtoms(tmpMatch, tmpExplicitHydrogenAtoms,
                            tmpIsAtomMatched, tmpIsOverlapFiltered);
                    for (int tmpAtomIndex : tmpFragmentAtoms) {
                        tmpIsAtomMatched[tmpAtomIndex] = true;
                    }
                    IAtomContainer tmpFragment = PatternFragmentationUtil.createFragment(tmpPreparedMolecule, tmpFragmentAtoms, tmpIsSaturated);
                    tmpFragment.setProperty(IMoleculeFragmenter.FRAGMENT_CATEGORY_PROPERTY_KEY, tmpPattern.category());
                    tmpFragments.add(tmpFragment);
                }
            }
            if (this.returnedFragmentsSetting.get().equals(SmartsFragmenterReturnedFragmentsOption.MATCHED_SUBSTRUCTURES_AND_REMAINDER)) {
                for (int[] tmpComponent : PatternFragmentationUtil.getConnectedComponents(tmpPreparedMolecule, tmpIsAtomMatched, tmpCanonicalRanks)) {
                    IAtomContainer tmpFragment = PatternFragmentationUtil.createFragment(tmpPreparedMolecule, tmpComponent, tmpIsSaturated);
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
    //</editor-fold>
    //
    //<editor-fold desc="Private methods">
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
            List<SimplePatternListProperty.PatternEntry> tmpEntries =
                    SimplePatternListProperty.parseEntries(tmpPatternListText, PatternListSyntax.SMARTS);
            List<CompiledPattern> tmpCompiledPatterns = new ArrayList<>(tmpEntries.size());
            for (SimplePatternListProperty.PatternEntry tmpEntry : tmpEntries) {
                SmartsPattern tmpPattern = SmartsPattern.create(tmpEntry.pattern(), SilentChemObjectBuilder.getInstance())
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
        return PatternFragmentationUtil.limitNumberOfMappings(aPattern.pattern().matchAll(aMolecule),
                        SmartsFragmenter.MAXIMUM_NUMBER_OF_MAPPINGS_PER_PATTERN,
                        String.format("The SMARTS pattern \"%s\" has more than %d mappings onto the molecule; it is too"
                                + " unspecific for this molecule.",
                                aPattern.category(), SmartsFragmenter.MAXIMUM_NUMBER_OF_MAPPINGS_PER_PATTERN))
                .uniqueAtoms()
                .toArray();
    }

    /**
     * Returns the explicit hydrogen atoms of every atom of the given molecule, see
     * {@link PatternFragmentationUtil#getExplicitHydrogenAtomFlags(IAtomContainer, int[][])}. The hydrogen atoms of
     * molecular hydrogen and hydrogen atoms with more than one neighbour are therefore not included.
     *
     * @param aMolecule the prepared molecule
     * @return indices of the explicit hydrogen atoms of every atom, indexed by atom index
     */
    private static int[][] getExplicitHydrogenAtoms(IAtomContainer aMolecule) {
        int[][] tmpAdjacencyList = GraphUtil.toAdjList(aMolecule);
        boolean[] tmpIsExplicitHydrogen = PatternFragmentationUtil.getExplicitHydrogenAtomFlags(aMolecule, tmpAdjacencyList);
        int[][] tmpExplicitHydrogenAtoms = new int[tmpAdjacencyList.length][];
        for (int i = 0; i < tmpAdjacencyList.length; i++) {
            tmpExplicitHydrogenAtoms[i] = SmartsFragmenter.NO_ATOMS;
        }
        for (int i = 0; i < tmpAdjacencyList.length; i++) {
            if (!tmpIsExplicitHydrogen[i]) {
                continue;
            }
            int tmpNeighbour = tmpAdjacencyList[i][0];
            int[] tmpHydrogenAtoms = Arrays.copyOf(tmpExplicitHydrogenAtoms[tmpNeighbour], tmpExplicitHydrogenAtoms[tmpNeighbour].length + 1);
            tmpHydrogenAtoms[tmpHydrogenAtoms.length - 1] = i;
            tmpExplicitHydrogenAtoms[tmpNeighbour] = tmpHydrogenAtoms;
        }
        return tmpExplicitHydrogenAtoms;
    }

    /**
     * Returns the atoms of the given match followed by the explicit hydrogen atoms of these atoms that the match takes
     * along, see the class documentation: an explicit hydrogen atom that is not part of the match itself belongs to the
     * fragment of its neighbour. If overlapping matches are filtered, hydrogen atoms that are already part of a
     * returned match, i.e. that an earlier pattern matched explicitly, are not taken again.
     *
     * @param aMatch atom indices of the match
     * @param anExplicitHydrogenAtomsArray indices of the explicit hydrogen atoms of every atom, indexed by atom index,
     *                                     see {@link #getExplicitHydrogenAtoms(IAtomContainer)}
     * @param anIsAtomMatchedArray flags of the atoms that are part of a returned match, indexed by atom index
     * @param isOverlapFiltered whether overlapping matches are filtered
     * @return atom indices of the fragment, the atoms of the match first and in their order
     */
    private static int[] addExplicitHydrogenAtoms(int[] aMatch, int[][] anExplicitHydrogenAtomsArray,
                                                  boolean[] anIsAtomMatchedArray, boolean isOverlapFiltered) {
        List<Integer> tmpHydrogenAtoms = new ArrayList<>(0);
        for (int tmpAtomIndex : aMatch) {
            for (int tmpHydrogenAtom : anExplicitHydrogenAtomsArray[tmpAtomIndex]) {
                if (isOverlapFiltered && anIsAtomMatchedArray[tmpHydrogenAtom]) {
                    continue;
                }
                boolean tmpIsPartOfMatch = false;
                for (int tmpMatchedAtomIndex : aMatch) {
                    tmpIsPartOfMatch = tmpIsPartOfMatch || tmpMatchedAtomIndex == tmpHydrogenAtom;
                }
                if (!tmpIsPartOfMatch) {
                    tmpHydrogenAtoms.add(tmpHydrogenAtom);
                }
            }
        }
        if (tmpHydrogenAtoms.isEmpty()) {
            return aMatch;
        }
        int[] tmpFragmentAtoms = Arrays.copyOf(aMatch, aMatch.length + tmpHydrogenAtoms.size());
        for (int i = 0; i < tmpHydrogenAtoms.size(); i++) {
            tmpFragmentAtoms[aMatch.length + i] = tmpHydrogenAtoms.get(i);
        }
        return tmpFragmentAtoms;
    }
    //</editor-fold>
}
