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
import de.unijena.cheminf.mortar.model.util.PatternListSyntax;
import de.unijena.cheminf.mortar.model.util.SimpleIDisplayEnumConstantProperty;
import de.unijena.cheminf.mortar.model.util.SimplePatternListProperty;

import javafx.beans.property.SimpleBooleanProperty;

import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.graph.GraphUtil;
import org.openscience.cdk.graph.invariant.Canon;
import org.openscience.cdk.graph.invariant.CanonOpts;
import org.openscience.cdk.graph.invariant.InChINumbersTools;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IChemObject;
import org.openscience.cdk.interfaces.IChemObjectBuilder;
import org.openscience.cdk.interfaces.IDoubleBondStereochemistry;
import org.openscience.cdk.interfaces.IElement;
import org.openscience.cdk.interfaces.IStereoElement;
import org.openscience.cdk.interfaces.ITetrahedralChirality;
import org.openscience.cdk.isomorphism.Mappings;
import org.openscience.cdk.isomorphism.Pattern;
import org.openscience.cdk.isomorphism.Transform;
import org.openscience.cdk.isomorphism.TransformOp;
import org.openscience.cdk.smarts.SmartsPattern;
import org.openscience.cdk.smirks.Smirks;
import org.openscience.cdk.stereo.TetrahedralChirality;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.Deque;
import java.util.HashMap;
import java.util.HashSet;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Fragmenter that transforms molecules with user-supplied SMIRKS rules and returns the connected parts of the result
 * as fragments. A rule usually cleaves a bond, e.g. {@code [C:1](=O)-!@[N:2]>>[C:1](=O).[N:2]} cleaves acyclic amide
 * bonds, and it can attach atoms at the cleavage sites, e.g. dummy atoms as attachment points
 * ({@code [C:1](=O)-!@[N:2]>>[C:1](=O)*.*[N:2]}). The rules are applied with the SMIRKS implementation of the CDK
 * ({@link Smirks}, {@link Transform}).
 * <br>
 * <br><b>Rules</b>: The rules are given as text with one entry per line, a SMIRKS rule optionally followed by
 * whitespace and a name (see {@link SimplePatternListProperty} and {@link PatternListSyntax#SMIRKS}); the name is only
 * used in messages. The rules are applied to a copy of the molecule one after the other in the order of the list, each
 * at all of its sites that do not share atoms. If the rules are applied repeatedly (default), the whole list is applied
 * again until no rule changes the molecule anymore. The fragments are the connected parts of the transformed
 * molecule; a molecule that no rule changes is returned as it is, split into its unconnected parts, and so is every
 * molecule if the rule list is empty. Prior to every application of a rule, ring atoms and bonds are marked and the
 * Daylight aromaticity model is applied, as the SMARTS semantics of the left side of a rule assume (see
 * {@link SmartsPattern#prepare(IAtomContainer)}).
 * <br>
 * <br><b>Overlapping sites</b>: If sites of a rule share atoms, they are accepted greedily in the lexicographic order
 * of the sorted indices of their atoms in the transformed molecule, whose atoms are in a canonical order (see below),
 * and a site is only accepted if none of its atoms is part of an accepted site; sites with the same atoms (mappings of
 * a symmetric left side) are accepted in the order in which the CDK finds them, which only depends on the atom order.
 * A rule may have at most {@link #MAXIMUM_NUMBER_OF_MAPPINGS_PER_RULE} mappings onto the molecule in one application,
 * the list may be applied at most {@link #MAXIMUM_NUMBER_OF_PASSES} times, and the transformed molecule may have at
 * most {@link #MAXIMUM_ATOM_COUNT_FACTOR} times as many atoms as the input molecule plus
 * {@link #MAXIMUM_ATOM_COUNT_OFFSET}; otherwise, the fragmentation of the molecule fails with an exception that names
 * the rule, e.g. for unspecific rules or for rule sets that undo each other or add atoms endlessly.
 * <br>
 * <br><b>Determinism</b>: The rules are applied to a copy of the molecule whose atoms and bonds are in a canonical
 * order and whose aromatic systems have a Kekulé structure that is assigned in this order, so that the fragments
 * depend neither on the atom order nor on the Kekulé structure of the input. The canonical order is taken from the
 * InChI numbering if the molecule has stereo elements, which distinguishes constitutionally equivalent atoms with
 * different configurations, and from the canonical labelling of the CDK otherwise. If the InChI numbering is not
 * available, e.g. for molecules with pseudo atoms, the canonical labelling of the CDK is used for them as well; then,
 * the choice between overlapping sites that differ only in their configuration, e.g. the two halves of a meso
 * compound, can depend on the input atom order.
 * <br>
 * <br><b>Hydrogen atoms and saturation</b>: The CDK applies a rule as written: it changes implicit hydrogen counts only
 * where the rule specifies them, e.g. by explicit hydrogen atoms or hydrogen counts on the right side, and leaves open
 * valences where a rule removes a bond or lowers its order; no option that recomputes hydrogen counts is used. After
 * every application of a rule, every atom whose valence (bond orders plus hydrogen atoms, an aromatic bond counting
 * one; for broken aromatic systems, see below) was lowered by the rule gets as many implicit hydrogen atoms as needed
 * to restore it, unless the rule changed
 * its formal charge or it is a pseudo atom (atomic number zero), e.g. a dummy atom that marks an attachment point,
 * which never gets hydrogen atoms; where the rule attaches something in place of a removed bond, e.g. a dummy atom or
 * an explicit hydrogen atom, the valence is unchanged and nothing is added. The following rules therefore always see
 * saturated molecules, so that both saturation options yield fragments with the same atoms, bonds, and aromaticity. If no
 * saturation is set, the added hydrogen atoms are removed from the returned fragments again, which leaves the open
 * valences.
 * <br>
 * <br><b>Aromatic systems</b>: If a rule removes an aromatic bond, the remaining bonds of the aromatic system get bond
 * orders like in the custom SMARTS fragmenter (see {@link SmartsFragmenter}): the removed aromatic bond counts as a
 * single bond, as many double bonds as possible are assigned among the atoms that had one, and every atom left without
 * one gets an implicit hydrogen atom instead, preferably carbon atoms at a removed bond. A rule that sets the order of
 * an aromatic bond, i.e. makes it a non-aromatic bond, e.g. {@code [c:1]:[c:2]>>[C:1]-[C:2]}, breaks the aromatic
 * system as well: the bond keeps the order that the rule sets, the atoms of the bond keep the bonds that the rule gives
 * them, and the remaining aromatic bonds of the system get bond orders by the same assignment among the other atoms.
 * An atom of such a bond whose valence, counted with the bond orders of the Kekulé structure, is lower than before,
 * e.g. because it had an aromatic double bond and is left without any double bond, gets the missing implicit hydrogen
 * atoms, unless the rule changed its formal charge; so the single bond rule above turns benzene into cyclohexane, and
 * {@code [c:1]:[c:2]>>[C:1]=[C:2]} gives no atom a second double bond. An aromatic bond whose order a rule changes
 * without making it non-aromatic gets its order in this assignment as well. Other bonds whose order a rule sets keep
 * it. All these hydrogen atoms count as added hydrogen atoms, which are removed again if no saturation is set.
 * Aromaticity is detected again before the next rule and in every fragment.
 * <br>
 * <br><b>Stereochemistry</b>: The CDK keeps stereo elements that a rule does not touch and those whose lost ligand the
 * rule replaces by another atom, and it adds the configurations that the right side of a rule specifies; it drops
 * elements whose ligand is removed without replacement. In addition, as in the custom SMARTS fragmenter, a stereocentre
 * that had no hydrogen atom and lost exactly one neighbour keeps its spatial arrangement with the new hydrogen atom at
 * the position of the lost neighbour, and a stereo double bond whose referenced substituent was removed refers to the
 * other substituent on this end, with the inverted cis/trans configuration. Stereo elements that do not describe a
 * stereogenic unit of a returned fragment are dropped, e.g. if a cleavage made two ligands of a centre identical, so
 * that the two enantiomers of a molecule yield the same achiral fragment. Without saturation, the elements at atoms with
 * open valences are dropped.
 * <br>
 * <br><b>Input restrictions</b>: Molecules with unset bond orders that cannot be resolved by assigning a Kekulé
 * structure are filtered, because SMARTS bond primitives cannot be evaluated on them.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class SmirksFragmenter extends AbstractCustomPatternFragmenter {
    //<editor-fold desc="Record CompiledRule">
    /**
     * A compiled SMIRKS rule: the pattern of its left side and the operations that carry out the transformation, as
     * created by the CDK SMIRKS parser.
     *
     * @param label name of the rule or, if it is unnamed, the SMIRKS rule, for messages
     * @param pattern pattern of the left side of the rule
     * @param operations operations of the transformation, the atoms are numbered from one in the order of the left side,
     *                   followed by the new atoms
     * @param numberOfNewAtoms number of atoms that one application of the rule at one site adds at most
     */
    private record CompiledRule(String label, Pattern pattern, List<TransformOp> operations, int numberOfNewAtoms) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="Class CapturingTransform">
    /**
     * Transform that keeps the pattern and the operations that the CDK SMIRKS parser initialises it with, so that the
     * mappings of the pattern can be counted and the sites can be chosen before the operations are applied.
     */
    private static final class CapturingTransform extends Transform {
        /**
         * Pattern of the left side of the rule, null if the transform was not initialised.
         */
        private Pattern capturedPattern;
        /**
         * Operations of the transformation, null if the transform was not initialised.
         */
        private List<TransformOp> capturedOperations;
        //
        @Override
        public void init(Pattern aPattern, List<TransformOp> anOperationList, String aWarning) {
            super.init(aPattern, anOperationList, aWarning);
            this.capturedPattern = aPattern;
            this.capturedOperations = List.copyOf(anOperationList);
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="Class SelectedSitesPattern">
    /**
     * Pattern that finds only the given mappings of another pattern, so that a transform applies its operations
     * exactly at the chosen sites.
     */
    private static final class SelectedSitesPattern extends Pattern {
        /**
         * The pattern whose mappings are filtered.
         */
        private final Pattern pattern;
        /**
         * The mappings to keep, as created by {@link Arrays#toString(int[])}.
         */
        private final Set<String> selectedMappings;
        //
        /**
         * Constructor.
         *
         * @param aPattern the pattern whose mappings are filtered
         * @param aSelectedMappingList the mappings to keep
         */
        private SelectedSitesPattern(Pattern aPattern, List<int[]> aSelectedMappingList) {
            this.pattern = aPattern;
            this.selectedMappings = new HashSet<>(aSelectedMappingList.size() * 2);
            for (int[] tmpMapping : aSelectedMappingList) {
                this.selectedMappings.add(Arrays.toString(tmpMapping));
            }
        }
        //
        @Override
        public int[] match(IAtomContainer aTarget) {
            return this.matchAll(aTarget).first();
        }
        //
        @Override
        public Mappings matchAll(IAtomContainer aTarget) {
            return this.pattern.matchAll(aTarget).filter(aMapping -> this.selectedMappings.contains(Arrays.toString(aMapping)));
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="Record AtomState">
    /**
     * State of an atom of the transformed molecule before a rule is applied.
     *
     * @param valence sum of the bond orders and the implicit hydrogen count, an aromatic bond counts one
     * @param formalCharge formal charge, may be null
     * @param implicitHydrogenCount implicit hydrogen count
     * @param needsDoubleBond whether the atom has an aromatic double bond in the Kekulé structure
     * @param bonds the bonds of the atom
     */
    private record AtomState(int valence, Integer formalCharge, int implicitHydrogenCount, boolean needsDoubleBond,
                             List<IBond> bonds) {
    }
    //</editor-fold>
    //
    //<editor-fold desc="Public static final constants">
    /**
     * Name of the algorithm used in this fragmenter.
     */
    public static final String ALGORITHM_NAME = "Custom SMIRKS Fragmenter";

    /**
     * Default rule list, empty.
     */
    public static final String RULES_SETTING_DEFAULT = "";

    /**
     * Default value of the apply rules repeatedly setting.
     */
    public static final boolean APPLY_RULES_REPEATEDLY_SETTING_DEFAULT = true;

    /**
     * Maximum number of mappings of the left side of one rule onto the molecule in one application of the rule.
     * Unspecific rules, e.g. long chains of wildcard atoms, can have a number of mappings that grows combinatorially with
     * the size of the molecule; if this limit is exceeded, the fragmentation of the molecule fails with an exception
     * instead of running out of time or memory.
     */
    public static final int MAXIMUM_NUMBER_OF_MAPPINGS_PER_RULE = 100_000;

    /**
     * Maximum number of applications of the whole rule list to one molecule if the rules are applied repeatedly. If the
     * rules still change the molecule in the last application, e.g. because two rules undo each other, the
     * fragmentation of the molecule fails with an exception.
     */
    public static final int MAXIMUM_NUMBER_OF_PASSES = 100;

    /**
     * Factor of the maximum number of atoms of the transformed molecule, see {@link #MAXIMUM_ATOM_COUNT_OFFSET}.
     */
    public static final int MAXIMUM_ATOM_COUNT_FACTOR = 10;

    /**
     * The transformed molecule may have at most {@link #MAXIMUM_ATOM_COUNT_FACTOR} times the number of atoms of the
     * input molecule plus this number of atoms. If an application of a rule could exceed this, e.g. for a rule that
     * attaches new atoms to every atom, the fragmentation of the molecule fails with an exception.
     */
    public static final int MAXIMUM_ATOM_COUNT_OFFSET = 1_000;
    //</editor-fold>
    //
    //<editor-fold desc="Private static final constants">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(SmirksFragmenter.class.getName());

    /**
     * Flags that the CDK transform sets on atoms while it applies a rule.
     */
    private static final int TRANSFORM_FLAGS = IChemObject.MAPPED | IChemObject.PLACED | IChemObject.REACTIVE_CENTER;
    //</editor-fold>
    //
    //<editor-fold desc="Private final variables">
    //note: since Java 21, the javadoc build complains about "double comments" when there is a comment
    // for the get() method of the property and the private property itself as well
    private final SimplePatternListProperty rulesSetting;

    private final SimpleBooleanProperty applyRulesRepeatedlySetting;

    private final SimpleIDisplayEnumConstantProperty fragmentSaturationSetting;
    //</editor-fold>
    //
    //<editor-fold desc="Private variables">
    /**
     * Compiled rules of the rule list text stored in {@link #compiledRulesText}; compiled lazily when the rules are
     * needed for the first time after the rule list has changed.
     */
    private List<CompiledRule> compiledRules;

    /**
     * Rule list text that the compiled rules were created from, null if no rules were compiled yet.
     */
    private String compiledRulesText;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor">
    /**
     * Constructor, all settings are initialised with their default values as declared in the respective public constants.
     */
    public SmirksFragmenter() {
        super(3);
        //these names are for internal use, the language-specific display names for the GUI are stored in the maps
        this.rulesSetting = this.createPatternListSetting("SMIRKS rules setting",
                SmirksFragmenter.RULES_SETTING_DEFAULT, PatternListSyntax.SMIRKS);
        this.addSetting(this.rulesSetting,
                Message.get("SmirksFragmenter.rulesSetting.displayName"),
                Message.get("SmirksFragmenter.rulesSetting.tooltip"));
        this.applyRulesRepeatedlySetting = new SimpleBooleanProperty(this, "Apply rules repeatedly setting",
                SmirksFragmenter.APPLY_RULES_REPEATEDLY_SETTING_DEFAULT);
        this.addSetting(this.applyRulesRepeatedlySetting,
                Message.get("SmirksFragmenter.applyRulesRepeatedlySetting.displayName"),
                Message.get("SmirksFragmenter.applyRulesRepeatedlySetting.tooltip"));
        this.fragmentSaturationSetting = this.createEnumSetting("Fragment saturation setting",
                IMoleculeFragmenter.FRAGMENT_SATURATION_OPTION_DEFAULT, IMoleculeFragmenter.FragmentSaturationOption.class);
        this.addSetting(this.fragmentSaturationSetting,
                Message.get("SmirksFragmenter.fragmentSaturationSetting.displayName"),
                Message.get("SmirksFragmenter.fragmentSaturationSetting.tooltip"));
    }
    //</editor-fold>
    //
    //<editor-fold desc="Public properties get">
    /**
     * Returns the rule list text, one SMIRKS rule per line, optionally followed by whitespace and a name (see
     * {@link SimplePatternListProperty}).
     *
     * @return rule list text
     */
    public String getRulesSetting() {
        return this.rulesSetting.get();
    }

    /**
     * Returns the property object of the rules setting that can be used to configure this setting.
     *
     * @return property object of the rules setting
     */
    public SimplePatternListProperty rulesSettingProperty() {
        return this.rulesSetting;
    }

    /**
     * Returns the current state of the apply rules repeatedly setting.
     *
     * @return true if the rule list is applied repeatedly until no rule changes the molecule anymore
     */
    public boolean getApplyRulesRepeatedlySetting() {
        return this.applyRulesRepeatedlySetting.get();
    }

    /**
     * Returns the property object of the apply rules repeatedly setting that can be used to configure this setting.
     *
     * @return property object of the apply rules repeatedly setting
     */
    public SimpleBooleanProperty applyRulesRepeatedlySettingProperty() {
        return this.applyRulesRepeatedlySetting;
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
     * Sets the rule list text, one SMIRKS rule per line, optionally followed by whitespace and a name; blank lines and
     * lines starting with "#" are ignored (see {@link SimplePatternListProperty}). The rules are applied in this order.
     *
     * @param aRuleListText the rule list text
     * @throws NullPointerException if the given text is null
     * @throws IllegalArgumentException if a line of the given text holds an invalid SMIRKS rule
     */
    public void setRulesSetting(String aRuleListText) throws NullPointerException, IllegalArgumentException {
        //checked here to not trigger the GUI alert of the property
        SimplePatternListProperty.checkText(aRuleListText, PatternListSyntax.SMIRKS);
        this.rulesSetting.set(aRuleListText);
    }

    /**
     * Sets the apply rules repeatedly setting. If true, the rule list is applied again until no rule changes the
     * molecule anymore; otherwise, every rule is applied once.
     *
     * @param aBoolean true if the rules should be applied repeatedly
     */
    public void setApplyRulesRepeatedlySetting(boolean aBoolean) {
        this.applyRulesRepeatedlySetting.set(aBoolean);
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
        return SmirksFragmenter.ALGORITHM_NAME;
    }

    @Override
    public String getFragmentationAlgorithmDisplayName() {
        return Message.get("SmirksFragmenter.displayName");
    }

    @Override
    public IMoleculeFragmenter copy() {
        //the copy compiles its own rules when it needs them
        SmirksFragmenter tmpCopy = new SmirksFragmenter();
        tmpCopy.setRulesSetting(this.rulesSetting.get());
        tmpCopy.setApplyRulesRepeatedlySetting(this.applyRulesRepeatedlySetting.get());
        tmpCopy.setFragmentSaturationSetting((IMoleculeFragmenter.FragmentSaturationOption) this.fragmentSaturationSetting.get());
        return tmpCopy;
    }

    @Override
    public void restoreDefaultSettings() {
        this.rulesSetting.set(SmirksFragmenter.RULES_SETTING_DEFAULT);
        this.applyRulesRepeatedlySetting.set(SmirksFragmenter.APPLY_RULES_REPEATEDLY_SETTING_DEFAULT);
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
        boolean tmpIsRepeated = this.applyRulesRepeatedlySetting.get();
        List<IAtomContainer> tmpFragments = new ArrayList<>();
        try {
            List<CompiledRule> tmpRules = this.getCompiledRules();
            IAtomContainer tmpPreparedMolecule = PatternFragmentationUtil.prepareMolecule(aMolecule);
            if (tmpRules.isEmpty()) {
                int[] tmpCanonicalRanks = PatternFragmentationUtil.getCanonicalRanks(tmpPreparedMolecule);
                for (int[] tmpComponent : PatternFragmentationUtil.getConnectedComponents(tmpPreparedMolecule,
                        new boolean[tmpPreparedMolecule.getAtomCount()], tmpCanonicalRanks)) {
                    tmpFragments.add(PatternFragmentationUtil.createFragment(tmpPreparedMolecule, tmpComponent, tmpIsSaturated));
                }
                return tmpFragments;
            }
            IAtomContainer tmpMolecule = SmirksFragmenter.createCanonicalCopy(tmpPreparedMolecule);
            int tmpMaximumAtomCount = SmirksFragmenter.MAXIMUM_ATOM_COUNT_FACTOR * aMolecule.getAtomCount()
                    + SmirksFragmenter.MAXIMUM_ATOM_COUNT_OFFSET;
            //number of implicit hydrogen atoms added to the atoms where rules opened valences
            Map<IAtom, Integer> tmpAddedHydrogenCounts = new IdentityHashMap<>();
            int tmpPassCount = 0;
            //labels of the rules that changed the molecule in the current application of the rule list
            List<String> tmpChangingRules = new ArrayList<>(tmpRules.size());
            do {
                tmpChangingRules.clear();
                for (CompiledRule tmpRule : tmpRules) {
                    if (SmirksFragmenter.applyRule(tmpRule, tmpMolecule, tmpAddedHydrogenCounts, tmpMaximumAtomCount)) {
                        tmpChangingRules.add("\"" + tmpRule.label() + "\"");
                    }
                }
                tmpPassCount++;
                if (tmpIsRepeated && !tmpChangingRules.isEmpty() && tmpPassCount >= SmirksFragmenter.MAXIMUM_NUMBER_OF_PASSES) {
                    throw new IllegalArgumentException(String.format("The SMIRKS rule(s) %s still change the molecule after"
                            + " %d applications of the rule list; the rule list does not seem to terminate, e.g. because"
                            + " rules undo each other or add atoms endlessly.", String.join(", ", tmpChangingRules),
                            SmirksFragmenter.MAXIMUM_NUMBER_OF_PASSES));
                }
            } while (tmpIsRepeated && !tmpChangingRules.isEmpty());
            SmartsPattern.prepare(tmpMolecule);
            for (IAtom tmpAtom : tmpMolecule.atoms()) {
                tmpAtom.clear(SmirksFragmenter.TRANSFORM_FLAGS);
            }
            int[] tmpRanks = new int[tmpMolecule.getAtomCount()];
            for (int i = 0; i < tmpRanks.length; i++) {
                tmpRanks[i] = i;
            }
            for (int[] tmpComponent : PatternFragmentationUtil.getConnectedComponents(tmpMolecule,
                    new boolean[tmpMolecule.getAtomCount()], tmpRanks)) {
                //bond orders, aromaticity, and stereo elements are determined for the saturated fragment
                IAtomContainer tmpFragment = PatternFragmentationUtil.createFragment(tmpMolecule, tmpComponent, true);
                if (!tmpIsSaturated) {
                    SmirksFragmenter.removeAddedHydrogenAtoms(tmpFragment, tmpMolecule, tmpComponent, tmpAddedHydrogenCounts);
                }
                tmpFragments.add(tmpFragment);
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
     * Returns the compiled rules of the current rule list, in their order. The rules are compiled again if the rule
     * list has changed since the last call.
     *
     * @return compiled rules
     * @throws IllegalArgumentException if a rule cannot be compiled, which the validation of the setting prevents
     */
    private List<CompiledRule> getCompiledRules() throws IllegalArgumentException {
        String tmpRuleListText = this.rulesSetting.get();
        if (Objects.isNull(this.compiledRules) || !tmpRuleListText.equals(this.compiledRulesText)) {
            List<SimplePatternListProperty.PatternEntry> tmpEntries =
                    SimplePatternListProperty.parseEntries(tmpRuleListText, PatternListSyntax.SMIRKS);
            List<CompiledRule> tmpCompiledRules = new ArrayList<>(tmpEntries.size());
            for (SimplePatternListProperty.PatternEntry tmpEntry : tmpEntries) {
                CapturingTransform tmpTransform = new CapturingTransform();
                //no options: hydrogen counts are only changed where the rule specifies them, see the class documentation
                if (!Smirks.parse(tmpTransform, tmpEntry.pattern()) || Objects.isNull(tmpTransform.capturedPattern)) {
                    throw new IllegalArgumentException(String.format("The SMIRKS rule \"%s\" cannot be compiled: %s",
                            tmpEntry.getLabel(), tmpTransform.message()));
                }
                int tmpNumberOfNewAtoms = 0;
                for (TransformOp tmpOperation : tmpTransform.capturedOperations) {
                    if (tmpOperation.type() == TransformOp.Type.NewAtom || tmpOperation.type() == TransformOp.Type.PromoteH) {
                        tmpNumberOfNewAtoms++;
                    }
                }
                tmpCompiledRules.add(new CompiledRule(tmpEntry.getLabel(), tmpTransform.capturedPattern,
                        tmpTransform.capturedOperations, tmpNumberOfNewAtoms));
            }
            this.compiledRules = tmpCompiledRules;
            this.compiledRulesText = tmpRuleListText;
        }
        return this.compiledRules;
    }
    //</editor-fold>
    //
    //<editor-fold desc="Private static methods">
    /**
     * Applies the given rule once to the given molecule, at all of its sites that do not share atoms, and saturates
     * the valences that it opened, see the class documentation.
     *
     * @param aRule the rule
     * @param aMolecule the transformed molecule, altered in place
     * @param anAddedHydrogenCountMap number of hydrogen atoms added to the atoms, updated
     * @param aMaximumAtomCount maximum number of atoms of the transformed molecule
     * @return true if the rule changed the molecule
     * @throws IllegalArgumentException if a limit is exceeded
     */
    private static boolean applyRule(CompiledRule aRule, IAtomContainer aMolecule, Map<IAtom, Integer> anAddedHydrogenCountMap,
                                     int aMaximumAtomCount) throws IllegalArgumentException {
        //ring perception and Daylight aromaticity detection for the SMARTS semantics of the left side
        SmartsPattern.prepare(aMolecule);
        int[][] tmpMappings = PatternFragmentationUtil.limitNumberOfMappings(aRule.pattern().matchAll(aMolecule),
                        SmirksFragmenter.MAXIMUM_NUMBER_OF_MAPPINGS_PER_RULE,
                        String.format("The SMIRKS rule \"%s\" has more than %d mappings onto the molecule; it is too unspecific"
                                + " for this molecule.", aRule.label(), SmirksFragmenter.MAXIMUM_NUMBER_OF_MAPPINGS_PER_RULE))
                .toArray();
        if (tmpMappings.length == 0) {
            return false;
        }
        //sites that do not share atoms, chosen greedily in the order of the atom indices
        int[] tmpRanks = new int[aMolecule.getAtomCount()];
        for (int i = 0; i < tmpRanks.length; i++) {
            tmpRanks[i] = i;
        }
        boolean[] tmpIsAtomOfSite = new boolean[aMolecule.getAtomCount()];
        List<int[]> tmpSites = new ArrayList<>();
        for (int[] tmpMapping : PatternFragmentationUtil.sortByCanonicalRanks(tmpMappings, tmpRanks)) {
            if (PatternFragmentationUtil.isAnyAtomFlagged(tmpMapping, tmpIsAtomOfSite)) {
                continue;
            }
            for (int tmpAtomIndex : tmpMapping) {
                tmpIsAtomOfSite[tmpAtomIndex] = true;
            }
            tmpSites.add(tmpMapping);
        }
        if ((long) aMolecule.getAtomCount() + (long) tmpSites.size() * aRule.numberOfNewAtoms() > aMaximumAtomCount) {
            throw new IllegalArgumentException(String.format("The SMIRKS rule \"%s\" would make the transformed molecule"
                    + " larger than %d atoms, %d times the size of the input molecule plus %d; it adds too many atoms.",
                    aRule.label(), aMaximumAtomCount, SmirksFragmenter.MAXIMUM_ATOM_COUNT_FACTOR,
                    SmirksFragmenter.MAXIMUM_ATOM_COUNT_OFFSET));
        }
        //state before the transformation
        String tmpSignatureBefore = SmirksFragmenter.createSignature(aMolecule);
        IAtom[] tmpAtomsBefore = new IAtom[aMolecule.getAtomCount()];
        Map<IAtom, AtomState> tmpAtomStates = new IdentityHashMap<>(aMolecule.getAtomCount());
        for (int i = 0; i < tmpAtomsBefore.length; i++) {
            IAtom tmpAtom = aMolecule.getAtom(i);
            tmpAtomsBefore[i] = tmpAtom;
            tmpAtomStates.put(tmpAtom, SmirksFragmenter.createAtomState(aMolecule, tmpAtom));
        }
        Map<IBond, IBond.Order> tmpBondOrdersBefore = new IdentityHashMap<>(aMolecule.getBondCount());
        Map<IBond, Boolean> tmpIsBondAromaticBefore = new IdentityHashMap<>(aMolecule.getBondCount());
        for (IBond tmpBond : aMolecule.bonds()) {
            tmpBondOrdersBefore.put(tmpBond, tmpBond.getOrder());
            tmpIsBondAromaticBefore.put(tmpBond, tmpBond.isAromatic());
        }
        List<IStereoElement> tmpStereoElementsBefore = new ArrayList<>();
        aMolecule.stereoElements().forEach(tmpStereoElementsBefore::add);
        //the transformation at the chosen sites
        Transform tmpTransform = new Transform();
        tmpTransform.init(new SelectedSitesPattern(aRule.pattern(), tmpSites), aRule.operations());
        if (!tmpTransform.apply(aMolecule)) {
            //no site could be transformed, the CDK has undone all changes
            return false;
        }
        Set<IAtom> tmpAtomsAfter = Collections.newSetFromMap(new IdentityHashMap<>(aMolecule.getAtomCount()));
        aMolecule.atoms().forEach(tmpAtomsAfter::add);
        Set<IBond> tmpBondsAfter = Collections.newSetFromMap(new IdentityHashMap<>(aMolecule.getBondCount()));
        aMolecule.bonds().forEach(tmpBondsAfter::add);
        SmirksFragmenter.saturateOpenValences(aMolecule, tmpAtomsBefore, tmpAtomStates, tmpAtomsAfter,
                tmpBondsAfter, tmpIsBondAromaticBefore, anAddedHydrogenCountMap);
        SmirksFragmenter.assignOrdersOfBrokenAromaticSystems(aMolecule, tmpAtomsBefore, tmpAtomStates, tmpAtomsAfter,
                tmpBondsAfter, tmpBondOrdersBefore, tmpIsBondAromaticBefore, anAddedHydrogenCountMap);
        SmirksFragmenter.updateStereoElements(aMolecule, aRule, tmpSites, tmpAtomsBefore, tmpAtomStates,
                tmpBondOrdersBefore, tmpStereoElementsBefore, tmpAtomsAfter, tmpBondsAfter);
        return !tmpSignatureBefore.equals(SmirksFragmenter.createSignature(aMolecule));
    }

    /**
     * Gives every atom whose valence the transformation lowered as many implicit hydrogen atoms as needed to restore
     * it, unless the transformation changed its formal charge or it is a pseudo atom (see
     * {@link PatternFragmentationUtil#isPseudoAtom(IAtom)}), and counts them as added hydrogen atoms.
     *
     * @param aMolecule the transformed molecule
     * @param anAtomsBeforeArray the atoms before the transformation, in their order
     * @param anAtomStateMap states of the atoms before the transformation
     * @param anAtomsAfterSet the atoms after the transformation
     * @param aBondsAfterSet the bonds after the transformation
     * @param anIsBondAromaticBeforeMap aromatic flags of the bonds before the transformation
     * @param anAddedHydrogenCountMap number of hydrogen atoms added to the atoms, updated
     */
    private static void saturateOpenValences(IAtomContainer aMolecule, IAtom[] anAtomsBeforeArray,
                                             Map<IAtom, AtomState> anAtomStateMap, Set<IAtom> anAtomsAfterSet,
                                             Set<IBond> aBondsAfterSet, Map<IBond, Boolean> anIsBondAromaticBeforeMap,
                                             Map<IAtom, Integer> anAddedHydrogenCountMap) {
        for (IAtom tmpAtom : anAtomsBeforeArray) {
            if (!anAtomsAfterSet.contains(tmpAtom) || PatternFragmentationUtil.isPseudoAtom(tmpAtom)) {
                continue;
            }
            AtomState tmpState = anAtomStateMap.get(tmpAtom);
            int tmpOpenValence = tmpState.valence() - SmirksFragmenter.calculateValence(aMolecule, tmpAtom);
            if (tmpOpenValence <= 0 || !Objects.equals(tmpState.formalCharge(), tmpAtom.getFormalCharge())) {
                continue;
            }
            tmpAtom.setImplicitHydrogenCount(tmpAtom.getImplicitHydrogenCount() + tmpOpenValence);
            anAddedHydrogenCountMap.merge(tmpAtom, tmpOpenValence, Integer::sum);
        }
    }

    /**
     * Assigns new bond orders to the aromatic systems that the transformation broke, see the class documentation, i.e.
     * from which it removed aromatic bonds, in which it made aromatic bonds non-aromatic, e.g. by setting their order,
     * or in which it changed the order of an aromatic bond. The aromatic bonds of these systems that are still aromatic
     * get double bonds by a maximum matching among the atoms that had an aromatic double bond, and the atoms left
     * without one get an implicit hydrogen atom, which is counted as added hydrogen atom
     * (see {@link PatternFragmentationUtil#assignAromaticBondOrders(IAtomContainer, boolean[], int[], boolean[])}).
     * The atoms of an aromatic bond that the transformation made non-aromatic keep the bonds that the rule gave them
     * and take no part in the matching: if their valence, counted with the bond orders of the Kekulé structure, is
     * lower than before, e.g. because their aromatic double bond became a single bond, they get the missing implicit
     * hydrogen atoms, which are counted as added hydrogen atoms, unless the transformation changed their formal charge
     * or they are pseudo atoms.
     *
     * @param aMolecule the transformed molecule
     * @param anAtomsBeforeArray the atoms before the transformation, in their order
     * @param anAtomStateMap states of the atoms before the transformation
     * @param anAtomsAfterSet the atoms after the transformation
     * @param aBondsAfterSet the bonds after the transformation
     * @param aBondOrderBeforeMap orders of the bonds before the transformation
     * @param anIsBondAromaticBeforeMap aromatic flags of the bonds before the transformation
     * @param anAddedHydrogenCountMap number of hydrogen atoms added to the atoms, updated
     */
    private static void assignOrdersOfBrokenAromaticSystems(IAtomContainer aMolecule, IAtom[] anAtomsBeforeArray,
                                                            Map<IAtom, AtomState> anAtomStateMap, Set<IAtom> anAtomsAfterSet,
                                                            Set<IBond> aBondsAfterSet, Map<IBond, IBond.Order> aBondOrderBeforeMap,
                                                            Map<IBond, Boolean> anIsBondAromaticBeforeMap,
                                                            Map<IAtom, Integer> anAddedHydrogenCountMap) {
        //atoms that lost an aromatic bond, atoms of aromatic bonds that are not aromatic anymore, and atoms of aromatic
        // bonds whose order was changed
        Set<IAtom> tmpAtomsWithRemovedBond = Collections.newSetFromMap(new IdentityHashMap<>());
        Set<IAtom> tmpAtomsWithNonAromaticBond = Collections.newSetFromMap(new IdentityHashMap<>());
        Set<IAtom> tmpSystemAtoms = Collections.newSetFromMap(new IdentityHashMap<>());
        Deque<IAtom> tmpQueue = new ArrayDeque<>();
        for (IAtom tmpAtom : anAtomsBeforeArray) {
            if (!anAtomsAfterSet.contains(tmpAtom)) {
                continue;
            }
            for (IBond tmpBond : anAtomStateMap.get(tmpAtom).bonds()) {
                if (!anIsBondAromaticBeforeMap.get(tmpBond)) {
                    continue;
                }
                if (!aBondsAfterSet.contains(tmpBond)) {
                    tmpAtomsWithRemovedBond.add(tmpAtom);
                } else if (!tmpBond.isAromatic()) {
                    tmpAtomsWithNonAromaticBond.add(tmpAtom);
                } else if (aBondOrderBeforeMap.get(tmpBond) == tmpBond.getOrder()) {
                    continue;
                }
                if (tmpSystemAtoms.add(tmpAtom)) {
                    tmpQueue.add(tmpAtom);
                }
            }
        }
        if (tmpSystemAtoms.isEmpty()) {
            return;
        }
        //the rest of their aromatic systems, along the bonds that are still aromatic; bonds that the transformation
        // made non-aromatic keep the order that the rule gave them
        List<IBond> tmpSystemBonds = new ArrayList<>();
        Set<IBond> tmpVisitedBonds = Collections.newSetFromMap(new IdentityHashMap<>());
        while (!tmpQueue.isEmpty()) {
            IAtom tmpAtom = tmpQueue.poll();
            for (IBond tmpBond : aMolecule.getConnectedBondsList(tmpAtom)) {
                if (!tmpBond.isAromatic() || !aBondOrderBeforeMap.containsKey(tmpBond) || !tmpVisitedBonds.add(tmpBond)) {
                    continue;
                }
                tmpSystemBonds.add(tmpBond);
                IAtom tmpNeighbour = tmpBond.getOther(tmpAtom);
                if (anAtomStateMap.containsKey(tmpNeighbour) && tmpSystemAtoms.add(tmpNeighbour)) {
                    tmpQueue.add(tmpNeighbour);
                }
            }
        }
        for (IBond tmpBond : tmpSystemBonds) {
            tmpBond.setOrder(IBond.Order.UNSET);
        }
        int tmpAtomCount = aMolecule.getAtomCount();
        boolean[] tmpNeedsDoubleBond = new boolean[tmpAtomCount];
        boolean[] tmpHasRemovedAromaticBond = new boolean[tmpAtomCount];
        int[] tmpAddedHydrogenCounts = new int[tmpAtomCount];
        for (int i = 0; i < tmpAtomCount; i++) {
            IAtom tmpAtom = aMolecule.getAtom(i);
            tmpAddedHydrogenCounts[i] = anAddedHydrogenCountMap.getOrDefault(tmpAtom, 0);
            if (!tmpSystemAtoms.contains(tmpAtom)) {
                continue;
            }
            tmpHasRemovedAromaticBond[i] = tmpAtomsWithRemovedBond.contains(tmpAtom);
            boolean tmpHasDoubleBond = false;
            for (IBond tmpBond : aMolecule.getConnectedBondsList(tmpAtom)) {
                if (tmpBond.getOrder() != IBond.Order.UNSET && tmpBond.getOrder().numeric() >= 2) {
                    tmpHasDoubleBond = true;
                }
            }
            //an atom that got a double bond by the rule does not need another one, and the atoms of bonds that the rule
            // made non-aromatic keep the bonds that it gave them
            tmpNeedsDoubleBond[i] = anAtomStateMap.get(tmpAtom).needsDoubleBond() && !tmpHasDoubleBond
                    && !tmpAtomsWithNonAromaticBond.contains(tmpAtom);
        }
        PatternFragmentationUtil.assignAromaticBondOrders(aMolecule, tmpNeedsDoubleBond, tmpAddedHydrogenCounts,
                tmpHasRemovedAromaticBond);
        //the atoms of bonds that the rule made non-aromatic get the hydrogen atoms that they lack now, e.g. for the
        // double bond of the Kekulé structure that became a single bond
        for (IAtom tmpAtom : tmpAtomsWithNonAromaticBond) {
            AtomState tmpState = anAtomStateMap.get(tmpAtom);
            if (PatternFragmentationUtil.isPseudoAtom(tmpAtom) || !Objects.equals(tmpState.formalCharge(), tmpAtom.getFormalCharge())) {
                continue;
            }
            int tmpValenceBefore = tmpState.implicitHydrogenCount();
            for (IBond tmpBond : tmpState.bonds()) {
                tmpValenceBefore += aBondOrderBeforeMap.get(tmpBond).numeric();
            }
            int tmpValenceAfter = tmpAtom.getImplicitHydrogenCount();
            for (IBond tmpBond : aMolecule.getConnectedBondsList(tmpAtom)) {
                tmpValenceAfter += tmpBond.getOrder().numeric();
            }
            if (tmpValenceAfter < tmpValenceBefore) {
                tmpAtom.setImplicitHydrogenCount(tmpAtom.getImplicitHydrogenCount() + tmpValenceBefore - tmpValenceAfter);
                tmpAddedHydrogenCounts[aMolecule.indexOf(tmpAtom)] += tmpValenceBefore - tmpValenceAfter;
            }
        }
        for (int i = 0; i < tmpAtomCount; i++) {
            if (tmpAddedHydrogenCounts[i] != 0) {
                anAddedHydrogenCountMap.put(aMolecule.getAtom(i), tmpAddedHydrogenCounts[i]);
            }
        }
    }

    /**
     * Replaces the stereo elements of the transformed molecule: the elements that the rule defines at its sites are
     * taken from the CDK, all other elements of the molecule before the transformation are mapped onto the transformed
     * molecule, see {@link #mapTetrahedralElement(IAtomContainer, ITetrahedralChirality, Map, Set)},
     * {@link #mapDoubleBondElement(IAtomContainer, IDoubleBondStereochemistry, Map, Set)}, and
     * {@link #mapOtherElement(IAtomContainer, IStereoElement, Map, Map, Set, Set)}.
     *
     * @param aMolecule the transformed molecule
     * @param aRule the applied rule
     * @param aSiteList the sites the rule was applied at, as atom indices before the transformation
     * @param anAtomsBeforeArray the atoms before the transformation, in their order
     * @param anAtomStateMap states of the atoms before the transformation
     * @param aBondOrderBeforeMap orders of the bonds before the transformation
     * @param aStereoElementBeforeList stereo elements before the transformation
     * @param anAtomsAfterSet the atoms after the transformation
     * @param aBondsAfterSet the bonds after the transformation
     */
    @SuppressWarnings({"rawtypes", "unchecked"})
    private static void updateStereoElements(IAtomContainer aMolecule, CompiledRule aRule, List<int[]> aSiteList,
                                             IAtom[] anAtomsBeforeArray, Map<IAtom, AtomState> anAtomStateMap,
                                             Map<IBond, IBond.Order> aBondOrderBeforeMap,
                                             List<IStereoElement> aStereoElementBeforeList, Set<IAtom> anAtomsAfterSet,
                                             Set<IBond> aBondsAfterSet) {
        //centres and double bonds whose configuration the right side of the rule sets
        Set<Object> tmpFociSetByRule = Collections.newSetFromMap(new IdentityHashMap<>());
        for (int[] tmpSite : aSiteList) {
            for (TransformOp tmpOperation : aRule.operations()) {
                if (tmpOperation.type() == TransformOp.Type.Tetrahedral && tmpOperation.argA() <= tmpSite.length) {
                    tmpFociSetByRule.add(anAtomsBeforeArray[tmpSite[tmpOperation.argA() - 1]]);
                } else if ((tmpOperation.type() == TransformOp.Type.DbTogether || tmpOperation.type() == TransformOp.Type.DbOpposite)
                        && tmpOperation.argA() <= tmpSite.length && tmpOperation.argB() <= tmpSite.length) {
                    IAtom tmpBegin = anAtomsBeforeArray[tmpSite[tmpOperation.argA() - 1]];
                    IAtom tmpEnd = anAtomsBeforeArray[tmpSite[tmpOperation.argB() - 1]];
                    if (anAtomsAfterSet.contains(tmpBegin) && anAtomsAfterSet.contains(tmpEnd)) {
                        IBond tmpBond = aMolecule.getBond(tmpBegin, tmpEnd);
                        if (!Objects.isNull(tmpBond)) {
                            tmpFociSetByRule.add(tmpBond);
                        }
                    }
                }
            }
        }
        List<IStereoElement> tmpStereoElements = new ArrayList<>();
        //elements set by the rule, at atoms of a site or at new atoms
        for (IStereoElement tmpElement : aMolecule.stereoElements()) {
            Object tmpFocus = tmpElement.getFocus();
            boolean tmpIsNewFocus = tmpFocus instanceof IAtom tmpAtom ? !anAtomStateMap.containsKey(tmpAtom)
                    : !aBondOrderBeforeMap.containsKey((IBond) tmpFocus);
            if ((tmpIsNewFocus || tmpFociSetByRule.contains(tmpFocus))
                    && SmirksFragmenter.isContained(tmpElement, anAtomsAfterSet, aBondsAfterSet)) {
                tmpStereoElements.add(tmpElement);
            }
        }
        //all other elements of the molecule before the transformation
        for (IStereoElement tmpElement : aStereoElementBeforeList) {
            if (tmpFociSetByRule.contains(tmpElement.getFocus())) {
                continue;
            }
            IStereoElement tmpMappedElement;
            if (tmpElement instanceof ITetrahedralChirality tmpTetrahedralElement) {
                tmpMappedElement = SmirksFragmenter.mapTetrahedralElement(aMolecule, tmpTetrahedralElement,
                        anAtomStateMap, anAtomsAfterSet);
            } else if (tmpElement instanceof IDoubleBondStereochemistry tmpDoubleBondElement) {
                tmpMappedElement = SmirksFragmenter.mapDoubleBondElement(aMolecule, tmpDoubleBondElement,
                        anAtomStateMap, aBondsAfterSet);
            } else {
                tmpMappedElement = SmirksFragmenter.mapOtherElement(aMolecule, tmpElement, anAtomStateMap,
                        aBondOrderBeforeMap, anAtomsAfterSet, aBondsAfterSet);
            }
            if (!Objects.isNull(tmpMappedElement)) {
                tmpStereoElements.add(tmpMappedElement);
            }
        }
        aMolecule.setStereoElements(tmpStereoElements);
    }

    /**
     * Maps a tetrahedral stereo element of the molecule before the transformation onto the transformed molecule. The
     * element is kept as it is if the central atom kept all its neighbours. If one neighbour was replaced by exactly one
     * new neighbour, or the implicit hydrogen atom of the centre by a new neighbour, the new neighbour takes its place,
     * as the CDK does it. If the centre had no hydrogen atom and lost exactly one neighbour of a single bond without a
     * replacement, so that it got one hydrogen atom by the saturation, the hydrogen atom takes the place of the lost
     * neighbour, i.e. the central atom itself, which is how the CDK encodes an implicit hydrogen atom. In all other
     * cases, the element is dropped.
     *
     * @param aMolecule the transformed molecule
     * @param anElement the element before the transformation
     * @param anAtomStateMap states of the atoms before the transformation
     * @param anAtomsAfterSet the atoms after the transformation
     * @return the element for the transformed molecule or null if it is dropped
     */
    @SuppressWarnings({"rawtypes", "unchecked"})
    private static IStereoElement mapTetrahedralElement(IAtomContainer aMolecule, ITetrahedralChirality anElement,
                                                        Map<IAtom, AtomState> anAtomStateMap, Set<IAtom> anAtomsAfterSet) {
        IAtom tmpFocus = anElement.getFocus();
        if (!anAtomsAfterSet.contains(tmpFocus)) {
            return null;
        }
        Set<IAtom> tmpNeighbours = Collections.newSetFromMap(new IdentityHashMap<>());
        tmpNeighbours.addAll(aMolecule.getConnectedAtomsList(tmpFocus));
        List<IAtom> tmpCarriers = anElement.getCarriers();
        Set<IAtom> tmpCarrierSet = Collections.newSetFromMap(new IdentityHashMap<>());
        tmpCarrierSet.addAll(tmpCarriers);
        //carriers that are not bonded to the centre anymore; the centre itself stands for its implicit hydrogen atom
        List<IAtom> tmpLostCarriers = new ArrayList<>(1);
        boolean tmpHasHydrogen = false;
        for (IAtom tmpCarrier : tmpCarriers) {
            if (tmpCarrier == tmpFocus) {
                tmpHasHydrogen = true;
                if (tmpFocus.getImplicitHydrogenCount() == 0) {
                    tmpLostCarriers.add(tmpCarrier);
                }
            } else {
                tmpHasHydrogen = tmpHasHydrogen || Objects.equals(tmpCarrier.getAtomicNumber(), IElement.H);
                if (!tmpNeighbours.contains(tmpCarrier)) {
                    tmpLostCarriers.add(tmpCarrier);
                }
            }
        }
        List<IAtom> tmpNewNeighbours = new ArrayList<>(1);
        for (IAtom tmpNeighbour : tmpNeighbours) {
            if (!tmpCarrierSet.contains(tmpNeighbour)) {
                tmpNewNeighbours.add(tmpNeighbour);
            }
        }
        if (tmpLostCarriers.isEmpty() && tmpNewNeighbours.isEmpty()) {
            return anElement;
        }
        if (tmpLostCarriers.size() == 1 && tmpNewNeighbours.size() == 1) {
            return SmirksFragmenter.replaceCarrier(anElement, tmpLostCarriers.getFirst(), tmpNewNeighbours.getFirst());
        }
        AtomState tmpFocusState = anAtomStateMap.get(tmpFocus);
        if (tmpLostCarriers.size() == 1 && tmpNewNeighbours.isEmpty() && !tmpHasHydrogen
                && tmpFocusState.implicitHydrogenCount() == 0 && tmpFocus.getImplicitHydrogenCount() == 1) {
            IAtom tmpLostCarrier = tmpLostCarriers.getFirst();
            for (IBond tmpBond : tmpFocusState.bonds()) {
                if (tmpBond.getOther(tmpFocus) == tmpLostCarrier && tmpBond.getOrder() == IBond.Order.SINGLE) {
                    return SmirksFragmenter.replaceCarrier(anElement, tmpLostCarrier, tmpFocus);
                }
            }
        }
        return null;
    }

    /**
     * Creates a tetrahedral stereo element with the same central atom and configuration as the given one, in which
     * one carrier is replaced by another atom at the same position. The element is created anew instead of being
     * mapped, because the replaced carrier can be the central atom itself, which stands for its implicit hydrogen atom,
     * and mapping it would move the centre as well.
     *
     * @param anElement the element
     * @param aCarrier the carrier to replace
     * @param aReplacement the atom at the position of the replaced carrier
     * @return the new element
     */
    private static ITetrahedralChirality replaceCarrier(ITetrahedralChirality anElement, IAtom aCarrier, IAtom aReplacement) {
        IAtom[] tmpCarriers = anElement.getCarriers().toArray(new IAtom[0]);
        for (int i = 0; i < tmpCarriers.length; i++) {
            if (tmpCarriers[i] == aCarrier) {
                tmpCarriers[i] = aReplacement;
            }
        }
        ITetrahedralChirality tmpElement = new TetrahedralChirality(anElement.getFocus(), tmpCarriers, anElement.getStereo());
        tmpElement.setGroupInfo(anElement.getGroupInfo());
        return tmpElement;
    }

    /**
     * Maps a double bond stereo element of the molecule before the transformation onto the transformed molecule. The
     * double bond must still exist as double bond. A referenced substituent bond that still exists is kept. If it was
     * removed and exactly one new substituent took its place on this end, the new one is referenced, as the CDK does
     * it; if no new substituent was added, the other remaining substituent on this end is referenced with the inverted
     * configuration. Otherwise, e.g. if only hydrogen atoms are left on this end, the element is dropped.
     *
     * @param aMolecule the transformed molecule
     * @param anElement the element before the transformation
     * @param anAtomStateMap states of the atoms before the transformation
     * @param aBondsAfterSet the bonds after the transformation
     * @return the element for the transformed molecule or null if it is dropped
     */
    @SuppressWarnings({"rawtypes", "unchecked"})
    private static IStereoElement mapDoubleBondElement(IAtomContainer aMolecule, IDoubleBondStereochemistry anElement,
                                                       Map<IAtom, AtomState> anAtomStateMap, Set<IBond> aBondsAfterSet) {
        IBond tmpDoubleBond = anElement.getStereoBond();
        if (!aBondsAfterSet.contains(tmpDoubleBond) || tmpDoubleBond.getOrder() != IBond.Order.DOUBLE) {
            return null;
        }
        Map<IBond, IBond> tmpBondMap = new HashMap<>(2);
        boolean tmpIsInverted = false;
        for (IBond tmpCarrier : anElement.getBonds()) {
            if (aBondsAfterSet.contains(tmpCarrier)) {
                continue;
            }
            IAtom tmpEndAtom = tmpCarrier.contains(tmpDoubleBond.getBegin()) ? tmpDoubleBond.getBegin() : tmpDoubleBond.getEnd();
            Set<IBond> tmpBondsBefore = Collections.newSetFromMap(new IdentityHashMap<>());
            tmpBondsBefore.addAll(anAtomStateMap.get(tmpEndAtom).bonds());
            List<IBond> tmpNewSubstituents = new ArrayList<>(1);
            List<IBond> tmpRemainingSubstituents = new ArrayList<>(1);
            for (IBond tmpBond : aMolecule.getConnectedBondsList(tmpEndAtom)) {
                if (tmpBond == tmpDoubleBond) {
                    continue;
                }
                if (tmpBondsBefore.contains(tmpBond)) {
                    tmpRemainingSubstituents.add(tmpBond);
                } else {
                    tmpNewSubstituents.add(tmpBond);
                }
            }
            if (tmpNewSubstituents.size() == 1) {
                tmpBondMap.put(tmpCarrier, tmpNewSubstituents.getFirst());
            } else if (tmpNewSubstituents.isEmpty() && tmpRemainingSubstituents.size() == 1) {
                //the other substituent lies on the opposite side
                tmpBondMap.put(tmpCarrier, tmpRemainingSubstituents.getFirst());
                tmpIsInverted = !tmpIsInverted;
            } else {
                return null;
            }
        }
        if (tmpBondMap.isEmpty()) {
            return anElement;
        }
        IStereoElement tmpMappedElement = anElement.map(Map.of(), tmpBondMap);
        if (tmpIsInverted) {
            tmpMappedElement.setConfigOrder(tmpMappedElement.getConfigOrder() == IStereoElement.TOGETHER
                    ? IStereoElement.OPPOSITE : IStereoElement.TOGETHER);
        }
        return tmpMappedElement;
    }

    /**
     * Keeps a stereo element of another type, e.g. an extended tetrahedral (allene) or atropisomeric one, if its atoms
     * and bonds still exist and the transformation changed no bond of its atoms.
     *
     * @param aMolecule the transformed molecule
     * @param anElement the element before the transformation
     * @param anAtomStateMap states of the atoms before the transformation
     * @param aBondOrderBeforeMap orders of the bonds before the transformation
     * @param anAtomsAfterSet the atoms after the transformation
     * @param aBondsAfterSet the bonds after the transformation
     * @return the element or null if it is dropped
     */
    @SuppressWarnings("rawtypes")
    private static IStereoElement mapOtherElement(IAtomContainer aMolecule, IStereoElement anElement,
                                                  Map<IAtom, AtomState> anAtomStateMap,
                                                  Map<IBond, IBond.Order> aBondOrderBeforeMap, Set<IAtom> anAtomsAfterSet,
                                                  Set<IBond> aBondsAfterSet) {
        if (!SmirksFragmenter.isContained(anElement, anAtomsAfterSet, aBondsAfterSet)) {
            return null;
        }
        for (IAtom tmpAtom : SmirksFragmenter.getAtomsOfElement(anElement)) {
            List<IBond> tmpBondsBefore = anAtomStateMap.get(tmpAtom).bonds();
            List<IBond> tmpBondsAfter = aMolecule.getConnectedBondsList(tmpAtom);
            if (tmpBondsBefore.size() != tmpBondsAfter.size()) {
                return null;
            }
            for (IBond tmpBond : tmpBondsAfter) {
                if (aBondOrderBeforeMap.get(tmpBond) != tmpBond.getOrder()) {
                    return null;
                }
            }
        }
        return anElement;
    }

    /**
     * Removes the implicit hydrogen atoms that were added to the atoms of the given fragment where rules opened
     * valences, and drops the stereo elements at these atoms, which cannot carry a configuration with an open valence.
     * The remaining stereo elements are checked for stereogenicity again.
     *
     * @param aFragment the saturated fragment
     * @param aMolecule the transformed molecule the fragment was created from
     * @param aComponent indices of the atoms of the fragment in the transformed molecule; the i-th atom of the fragment
     *                   is a copy of the atom with the i-th index
     * @param anAddedHydrogenCountMap number of hydrogen atoms added to the atoms of the transformed molecule
     */
    @SuppressWarnings("rawtypes")
    private static void removeAddedHydrogenAtoms(IAtomContainer aFragment, IAtomContainer aMolecule, int[] aComponent,
                                                 Map<IAtom, Integer> anAddedHydrogenCountMap) {
        Set<IAtom> tmpAtomsWithOpenValence = Collections.newSetFromMap(new IdentityHashMap<>());
        for (int i = 0; i < aComponent.length; i++) {
            int tmpAddedHydrogenCount = anAddedHydrogenCountMap.getOrDefault(aMolecule.getAtom(aComponent[i]), 0);
            if (tmpAddedHydrogenCount > 0) {
                IAtom tmpAtom = aFragment.getAtom(i);
                tmpAtom.setImplicitHydrogenCount(Math.max(0, tmpAtom.getImplicitHydrogenCount() - tmpAddedHydrogenCount));
                tmpAtomsWithOpenValence.add(tmpAtom);
            }
        }
        if (tmpAtomsWithOpenValence.isEmpty() || !aFragment.stereoElements().iterator().hasNext()) {
            return;
        }
        List<IStereoElement> tmpRemainingElements = new ArrayList<>();
        for (IStereoElement tmpElement : aFragment.stereoElements()) {
            List<IAtom> tmpStereoAtoms;
            if (tmpElement instanceof ITetrahedralChirality tmpTetrahedralElement) {
                tmpStereoAtoms = List.of(tmpTetrahedralElement.getFocus());
            } else if (tmpElement instanceof IDoubleBondStereochemistry tmpDoubleBondElement) {
                tmpStereoAtoms = List.of(tmpDoubleBondElement.getStereoBond().getBegin(), tmpDoubleBondElement.getStereoBond().getEnd());
            } else {
                tmpStereoAtoms = SmirksFragmenter.getAtomsOfElement(tmpElement);
            }
            boolean tmpHasOpenValence = false;
            for (IAtom tmpAtom : tmpStereoAtoms) {
                tmpHasOpenValence = tmpHasOpenValence || tmpAtomsWithOpenValence.contains(tmpAtom);
            }
            if (!tmpHasOpenValence) {
                tmpRemainingElements.add(tmpElement);
            }
        }
        aFragment.setStereoElements(new ArrayList<>(0));
        if (!tmpRemainingElements.isEmpty()) {
            for (IStereoElement tmpElement : PatternFragmentationUtil.getStereogenicElements(aFragment, tmpRemainingElements)) {
                aFragment.addStereoElement(tmpElement);
            }
        }
    }

    /**
     * Creates a copy of the given prepared molecule whose atoms and bonds are in a canonical order and whose aromatic
     * systems have a Kekulé structure that is assigned in this order, so that the transformation depends neither on the
     * atom order nor on the Kekulé structure of the input, see the class documentation. Ring atoms and bonds are marked
     * and aromaticity is detected in the copy.
     *
     * @param aMolecule the prepared molecule, see {@link PatternFragmentationUtil#prepareMolecule(IAtomContainer)}
     * @return the canonical copy
     * @throws CloneNotSupportedException if an atom cannot be cloned
     * @throws IllegalStateException if no Kekulé structure can be assigned, which does not happen for a prepared molecule
     */
    @SuppressWarnings({"rawtypes", "unchecked"})
    private static IAtomContainer createCanonicalCopy(IAtomContainer aMolecule) throws CloneNotSupportedException {
        int tmpAtomCount = aMolecule.getAtomCount();
        int[] tmpRanks = SmirksFragmenter.getStereoAwareCanonicalRanks(aMolecule);
        int[] tmpAtomOfRank = new int[tmpAtomCount];
        for (int i = 0; i < tmpAtomCount; i++) {
            tmpAtomOfRank[tmpRanks[i]] = i;
        }
        IChemObjectBuilder tmpBuilder = aMolecule.getBuilder();
        IAtomContainer tmpCopy = tmpBuilder.newAtomContainer();
        Map<IAtom, IAtom> tmpAtomMap = new HashMap<>(tmpAtomCount * 2);
        boolean[] tmpNeedsDoubleBond = new boolean[tmpAtomCount];
        for (int tmpRank = 0; tmpRank < tmpAtomCount; tmpRank++) {
            IAtom tmpAtom = aMolecule.getAtom(tmpAtomOfRank[tmpRank]);
            IAtom tmpCopiedAtom = tmpAtom.clone();
            tmpCopiedAtom.setImplicitHydrogenCount(tmpAtom.getImplicitHydrogenCount());
            tmpCopiedAtom.setIsAromatic(tmpAtom.isAromatic());
            tmpCopy.addAtom(tmpCopiedAtom);
            tmpAtomMap.put(tmpAtom, tmpCopy.getAtom(tmpRank));
            for (IBond tmpBond : aMolecule.getConnectedBondsList(tmpAtom)) {
                if (tmpBond.isAromatic() && tmpBond.getOrder() == IBond.Order.DOUBLE) {
                    tmpNeedsDoubleBond[tmpRank] = true;
                }
            }
        }
        List<IBond> tmpBonds = new ArrayList<>(aMolecule.getBondCount());
        aMolecule.bonds().forEach(tmpBonds::add);
        tmpBonds.sort(Comparator
                .comparingInt((IBond aBond) -> Math.min(tmpRanks[aMolecule.indexOf(aBond.getBegin())], tmpRanks[aMolecule.indexOf(aBond.getEnd())]))
                .thenComparingInt(aBond -> Math.max(tmpRanks[aMolecule.indexOf(aBond.getBegin())], tmpRanks[aMolecule.indexOf(aBond.getEnd())])));
        Map<IBond, IBond> tmpBondMap = new HashMap<>(tmpBonds.size() * 2);
        for (IBond tmpBond : tmpBonds) {
            IAtom tmpBegin = tmpAtomMap.get(tmpBond.getBegin());
            IAtom tmpEnd = tmpAtomMap.get(tmpBond.getEnd());
            //the lower ranked atom is the begin atom, so that the bond does not depend on the input either
            if (tmpCopy.indexOf(tmpBegin) > tmpCopy.indexOf(tmpEnd)) {
                IAtom tmpSwap = tmpBegin;
                tmpBegin = tmpEnd;
                tmpEnd = tmpSwap;
            }
            IBond tmpCopiedBond = tmpBuilder.newInstance(IBond.class, tmpBegin, tmpEnd,
                    tmpBond.isAromatic() ? IBond.Order.UNSET : tmpBond.getOrder());
            tmpCopiedBond.setIsAromatic(tmpBond.isAromatic());
            tmpCopy.addBond(tmpCopiedBond);
            tmpBondMap.put(tmpBond, tmpCopy.getBond(tmpCopy.getBondCount() - 1));
        }
        int[] tmpAddedHydrogenCounts = new int[tmpAtomCount];
        PatternFragmentationUtil.assignAromaticBondOrders(tmpCopy, tmpNeedsDoubleBond, tmpAddedHydrogenCounts,
                new boolean[tmpAtomCount]);
        for (int tmpCount : tmpAddedHydrogenCounts) {
            if (tmpCount != 0) {
                throw new IllegalStateException("No Kekulé structure could be assigned to the canonical copy of the molecule.");
            }
        }
        for (IStereoElement tmpElement : aMolecule.stereoElements()) {
            tmpCopy.addStereoElement(tmpElement.map(tmpAtomMap, tmpBondMap));
        }
        SmartsPattern.prepare(tmpCopy);
        return tmpCopy;
    }

    /**
     * Computes canonical ranks of the atoms of the given molecule. If the molecule has stereo elements, the InChI
     * numbering is used, which distinguishes constitutionally equivalent atoms with different configurations. Otherwise,
     * or if the InChI numbering cannot be created, e.g. for pseudo atoms, the canonical labelling of the CDK is used,
     * with atom invariants that additionally distinguish isotopes, aromatic atoms, and the numbers of double and triple
     * bonds.
     *
     * @param aMolecule the prepared molecule
     * @return canonical rank of every atom, indexed by atom index
     */
    private static int[] getStereoAwareCanonicalRanks(IAtomContainer aMolecule) {
        if (aMolecule.stereoElements().iterator().hasNext()) {
            try {
                return PatternFragmentationUtil.getRanksOfLabels(InChINumbersTools.getUSmilesNumbers(aMolecule));
            } catch (CDKException | RuntimeException anException) {
                SmirksFragmenter.LOGGER.log(Level.FINE, "InChI numbering not available, canonical labels are used instead.", anException);
            }
        }
        int[][] tmpAdjacencyList = GraphUtil.toAdjList(aMolecule);
        long[] tmpInvariants = Canon.basicInvariants(aMolecule, tmpAdjacencyList, CanonOpts.AtomicMass);
        for (int i = 0; i < tmpInvariants.length; i++) {
            int tmpDoubleBondCount = 0;
            int tmpTripleBondCount = 0;
            for (IBond tmpBond : aMolecule.getConnectedBondsList(aMolecule.getAtom(i))) {
                if (tmpBond.isAromatic()) {
                    continue;
                }
                if (tmpBond.getOrder() == IBond.Order.DOUBLE) {
                    tmpDoubleBondCount++;
                } else if (tmpBond.getOrder() == IBond.Order.TRIPLE) {
                    tmpTripleBondCount++;
                }
            }
            tmpInvariants[i] = (tmpInvariants[i] << 6)
                    | (aMolecule.getAtom(i).isAromatic() ? 32 : 0)
                    | (Math.min(tmpDoubleBondCount, 7) << 2)
                    | Math.min(tmpTripleBondCount, 3);
        }
        return PatternFragmentationUtil.getRanksOfLabels(Canon.label(aMolecule, tmpAdjacencyList, tmpInvariants));
    }

    /**
     * Creates the state of the given atom before a transformation.
     *
     * @param aMolecule the transformed molecule
     * @param anAtom the atom
     * @return the state of the atom
     */
    private static AtomState createAtomState(IAtomContainer aMolecule, IAtom anAtom) {
        List<IBond> tmpBonds = aMolecule.getConnectedBondsList(anAtom);
        boolean tmpNeedsDoubleBond = false;
        for (IBond tmpBond : tmpBonds) {
            tmpNeedsDoubleBond = tmpNeedsDoubleBond || tmpBond.isAromatic() && tmpBond.getOrder() == IBond.Order.DOUBLE;
        }
        return new AtomState(SmirksFragmenter.calculateValence(aMolecule, anAtom), anAtom.getFormalCharge(),
                anAtom.getImplicitHydrogenCount(), tmpNeedsDoubleBond, List.copyOf(tmpBonds));
    }

    /**
     * Calculates the valence of the given atom as the sum of its bond orders and its implicit hydrogen count, where an
     * aromatic bond counts one, so that the valence does not depend on the Kekulé structure.
     *
     * @param aMolecule the transformed molecule
     * @param anAtom the atom
     * @return the valence
     */
    private static int calculateValence(IAtomContainer aMolecule, IAtom anAtom) {
        int tmpValence = Objects.requireNonNullElse(anAtom.getImplicitHydrogenCount(), 0);
        for (IBond tmpBond : aMolecule.getConnectedBondsList(anAtom)) {
            tmpValence += tmpBond.isAromatic() ? 1 : tmpBond.getOrder().numeric();
        }
        return tmpValence;
    }

    /**
     * Creates a text that describes the constitution and the stereo elements of the given molecule in its atom order,
     * to detect whether a transformation changed the molecule.
     *
     * @param aMolecule the molecule
     * @return the description
     */
    @SuppressWarnings("rawtypes")
    private static String createSignature(IAtomContainer aMolecule) {
        StringBuilder tmpBuilder = new StringBuilder(aMolecule.getAtomCount() * 16);
        for (IAtom tmpAtom : aMolecule.atoms()) {
            tmpBuilder.append(tmpAtom.getAtomicNumber()).append(',').append(tmpAtom.getFormalCharge()).append(',')
                    .append(tmpAtom.getImplicitHydrogenCount()).append(',').append(tmpAtom.getMassNumber()).append(';');
        }
        for (IBond tmpBond : aMolecule.bonds()) {
            tmpBuilder.append(tmpBond.getBegin().getIndex()).append('-').append(tmpBond.getEnd().getIndex()).append(',')
                    .append(tmpBond.getOrder()).append(';');
        }
        for (IStereoElement tmpElement : aMolecule.stereoElements()) {
            tmpBuilder.append(tmpElement.getConfigClass()).append(',').append(tmpElement.getConfig()).append(',')
                    .append(SmirksFragmenter.describeChemObject(tmpElement.getFocus()));
            for (Object tmpCarrier : tmpElement.getCarriers()) {
                tmpBuilder.append(',').append(SmirksFragmenter.describeChemObject(tmpCarrier));
            }
            tmpBuilder.append(';');
        }
        return tmpBuilder.toString();
    }

    /**
     * Describes an atom or bond by its atom indices, for {@link #createSignature(IAtomContainer)}.
     *
     * @param anObject an atom or bond
     * @return the index of the atom or the indices of the bond atoms
     */
    private static String describeChemObject(Object anObject) {
        if (anObject instanceof IAtom tmpAtom) {
            return Integer.toString(tmpAtom.getIndex());
        }
        if (anObject instanceof IBond tmpBond) {
            return tmpBond.getBegin().getIndex() + "-" + tmpBond.getEnd().getIndex();
        }
        return String.valueOf(anObject);
    }

    /**
     * Checks whether the focus and all carriers of the given stereo element are atoms and bonds of the molecule.
     *
     * @param anElement the stereo element
     * @param anAtomSet the atoms of the molecule
     * @param aBondSet the bonds of the molecule
     * @return true if all atoms and bonds of the element are contained
     */
    @SuppressWarnings("rawtypes")
    private static boolean isContained(IStereoElement anElement, Set<IAtom> anAtomSet, Set<IBond> aBondSet) {
        List<Object> tmpObjects = new ArrayList<>(anElement.getCarriers());
        tmpObjects.add(anElement.getFocus());
        for (Object tmpObject : tmpObjects) {
            if (tmpObject instanceof IAtom tmpAtom && !anAtomSet.contains(tmpAtom)
                    || tmpObject instanceof IBond tmpBond && !aBondSet.contains(tmpBond)) {
                return false;
            }
        }
        return true;
    }

    /**
     * Returns the atoms of the given stereo element, i.e. its focus and carriers if they are atoms and their atoms if
     * they are bonds.
     *
     * @param anElement the stereo element
     * @return the atoms, possibly with duplicates
     */
    @SuppressWarnings("rawtypes")
    private static List<IAtom> getAtomsOfElement(IStereoElement anElement) {
        List<Object> tmpObjects = new ArrayList<>(anElement.getCarriers());
        tmpObjects.add(anElement.getFocus());
        List<IAtom> tmpAtoms = new ArrayList<>(tmpObjects.size() * 2);
        for (Object tmpObject : tmpObjects) {
            if (tmpObject instanceof IAtom tmpAtom) {
                tmpAtoms.add(tmpAtom);
            } else if (tmpObject instanceof IBond tmpBond) {
                tmpAtoms.add(tmpBond.getBegin());
                tmpAtoms.add(tmpBond.getEnd());
            }
        }
        return tmpAtoms;
    }
    //</editor-fold>
}
