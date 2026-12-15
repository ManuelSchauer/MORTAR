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
import de.unijena.cheminf.mortar.model.util.BasicDefinitions;
import de.unijena.cheminf.mortar.model.util.CollectionUtil;
import de.unijena.cheminf.mortar.model.util.IDisplayEnum;
import de.unijena.cheminf.mortar.model.util.PatternListSyntax;
import de.unijena.cheminf.mortar.model.util.SimpleIDisplayEnumConstantProperty;
import de.unijena.cheminf.mortar.model.util.SimplePatternListProperty;

import javafx.beans.property.Property;

import org.openscience.cdk.interfaces.IAtomContainer;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Base class of the fragmenters that work with a user-defined list of patterns, i.e. the custom SMARTS fragmenter
 * ({@link SmartsFragmenter}) and the custom SMIRKS fragmenter ({@link SmirksFragmenter}). It holds the settings and
 * their language-specific names and tooltips, creates setting properties that report illegal values in the GUI, and
 * implements the filter and preprocessing checks, which are the same for both fragmenters: a molecule is filtered if
 * it is empty or if it has unset bond orders that cannot be resolved by assigning a Kekulé structure, because the
 * SMARTS semantics of the patterns need the bond orders; no preprocessing is needed. The chemistry shared by the
 * fragmenters is in {@link PatternFragmentationUtil}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public abstract class AbstractCustomPatternFragmenter implements IMoleculeFragmenter {
    //<editor-fold desc="Private static final constants">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(AbstractCustomPatternFragmenter.class.getName());
    //</editor-fold>
    //
    //<editor-fold desc="Private final variables">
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
     * Constructor, the subclass adds its settings with {@link #addSetting(Property, String, String)}.
     *
     * @param aNumberOfSettings number of settings of the fragmenter, used as initial capacity
     */
    protected AbstractCustomPatternFragmenter(int aNumberOfSettings) {
        int tmpInitialCapacityForSettingMaps = CollectionUtil.calculateInitialHashCollectionCapacity(
                aNumberOfSettings,
                BasicDefinitions.DEFAULT_HASH_COLLECTION_LOAD_FACTOR);
        this.settingNameTooltipTextMap = new HashMap<>(tmpInitialCapacityForSettingMaps, BasicDefinitions.DEFAULT_HASH_COLLECTION_LOAD_FACTOR);
        this.settingNameDisplayNameMap = new HashMap<>(tmpInitialCapacityForSettingMaps, BasicDefinitions.DEFAULT_HASH_COLLECTION_LOAD_FACTOR);
        this.settings = new ArrayList<>(aNumberOfSettings);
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
    public boolean shouldBeFiltered(IAtomContainer aMolecule) {
        if (Objects.isNull(aMolecule) || aMolecule.isEmpty()) {
            return true;
        }
        return !PatternFragmentationUtil.hasResolvableBondOrders(aMolecule);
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
    //<editor-fold desc="Protected methods">
    /**
     * Adds a setting to the settings of this fragmenter, with its language-specific display name and tooltip. The
     * settings are shown in the order in which they are added.
     *
     * @param aSetting the setting property, its name is used as key of the display name and tooltip
     * @param aDisplayName language-specific display name of the setting
     * @param aTooltip language-specific tooltip text of the setting
     */
    protected final void addSetting(Property<?> aSetting, String aDisplayName, String aTooltip) {
        this.settings.add(aSetting);
        this.settingNameDisplayNameMap.put(aSetting.getName(), aDisplayName);
        this.settingNameTooltipTextMap.put(aSetting.getName(), aTooltip);
    }

    /**
     * Creates a pattern list setting property whose setter shows an alert in the GUI and re-throws the exception if an
     * illegal value is given, which properly resets the binding.
     *
     * @param aName name of the setting
     * @param aDefaultValue default pattern list text of the setting
     * @param aSyntax syntax of the patterns
     * @return the setting property
     */
    protected final SimplePatternListProperty createPatternListSetting(String aName, String aDefaultValue,
                                                                       PatternListSyntax aSyntax) {
        return new SimplePatternListProperty(this, aName, aDefaultValue, aSyntax) {
            @Override
            public void set(String newValue) throws NullPointerException, IllegalArgumentException {
                try {
                    //call to super.set() for parameter checks
                    super.set(newValue);
                } catch (NullPointerException | IllegalArgumentException anException) {
                    AbstractCustomPatternFragmenter.reportIllegalSettingValue(anException);
                    //re-throws the exception to properly reset the binding
                    throw anException;
                }
            }
        };
    }

    /**
     * Creates a setting property for the constants of the given enum class whose setter shows an alert in the GUI and
     * re-throws the exception if an illegal value is given, which properly resets the binding.
     *
     * @param aName name of the setting
     * @param aDefaultOption default option of the setting
     * @param anEnumClass the enum class of the options
     * @return the setting property
     */
    protected final SimpleIDisplayEnumConstantProperty createEnumSetting(String aName, IDisplayEnum aDefaultOption,
                                                                         Class<? extends IDisplayEnum> anEnumClass) {
        return new SimpleIDisplayEnumConstantProperty(this, aName, aDefaultOption, anEnumClass) {
            @Override
            public void set(IDisplayEnum newValue) throws NullPointerException, IllegalArgumentException {
                try {
                    //call to super.set() for parameter checks
                    super.set(newValue);
                } catch (NullPointerException | IllegalArgumentException anException) {
                    AbstractCustomPatternFragmenter.reportIllegalSettingValue(anException);
                    //re-throws the exception to properly reset the binding
                    throw anException;
                }
            }
        };
    }
    //</editor-fold>
    //
    //<editor-fold desc="Private static methods">
    /**
     * Logs the given exception of a setter and shows it in an alert in the GUI.
     *
     * @param anException exception thrown because of an illegal setting value
     */
    private static void reportIllegalSettingValue(RuntimeException anException) {
        AbstractCustomPatternFragmenter.LOGGER.log(Level.WARNING, anException.toString(), anException);
        GuiUtil.guiExceptionAlert(Message.get("Fragmenter.IllegalSettingValue.Title"),
                Message.get("Fragmenter.IllegalSettingValue.Header"),
                anException.toString(),
                anException);
    }
    //</editor-fold>
}
