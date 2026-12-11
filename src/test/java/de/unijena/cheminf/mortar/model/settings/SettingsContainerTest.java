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

package de.unijena.cheminf.mortar.model.settings;

import de.unijena.cheminf.mortar.configuration.Configuration;
import de.unijena.cheminf.mortar.model.io.Exporter;
import de.unijena.cheminf.mortar.model.scaffoldgraph.ScaffoldGraphState;

import javafx.beans.property.Property;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.List;
import java.util.Locale;

/**
 * Test class for testing and demonstrating the usage of SettingsContainer class.
 *
 * @author Jonas Schaub
 * @version 1.0.0.0
 */
public class SettingsContainerTest {
    /**
     * Constructor to initialize locale and configuration.
     */
    public SettingsContainerTest() throws Exception {
        Locale.setDefault(Locale.of("en", "GB"));
        Configuration.getInstance();
    }
    /**
     * Tests the basic functionalities of SettingsContainer. These are instantiation, restoring default settings,
     * getting the settings, changing the settings, persisting the settings, and reloading them.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void testSettingsContainerBasics() throws Exception {
        Exporter.CSVSeparator tmpCsvExportSeparatorTest = Exporter.CSVSeparator.COMMA;
        //if there is a persisted settings container file already on the machine, it is loaded into the new SettingsContainer object
        SettingsContainer tmpSettingsContainer = new SettingsContainer();
        //restoring to default because a previous settings file with altered settings may have been imported (see below)
        tmpSettingsContainer.restoreDefaultSettings();
        List<Property<?>> tmpPropertiesList = tmpSettingsContainer.settingsProperties();
        for (Property<?> tmpProp : tmpPropertiesList) {
            Assertions.assertNotNull(tmpProp.getName());
            Assertions.assertNotNull(tmpProp.getValue());
        }
        Assertions.assertNotNull(tmpSettingsContainer.recentDirectoryPathSettingProperty().getName());
        Assertions.assertNotNull(tmpSettingsContainer.recentDirectoryPathSettingProperty().getValue());
        Assertions.assertEquals(SettingsContainer.ROWS_PER_PAGE_SETTING_DEFAULT, tmpSettingsContainer.getRowsPerPageSetting());
        Assertions.assertEquals(SettingsContainer.ADD_IMPLICIT_HYDROGENS_AT_IMPORT_SETTING_DEFAULT, tmpSettingsContainer.getAddImplicitHydrogensAtImportSetting());
        Assertions.assertEquals(tmpSettingsContainer.getNumberOfTasksForFragmentationSettingDefault(), tmpSettingsContainer.getNumberOfTasksForFragmentationSetting());
        Assertions.assertEquals(SettingsContainer.RECENT_DIRECTORY_PATH_SETTING_DEFAULT, tmpSettingsContainer.getRecentDirectoryPathSetting());
        //Assertions.assertEquals(SettingsContainer.KEEP_ATOM_CONTAINER_IN_DATA_MODEL_SETTING_DEFAULT, tmpSettingsContainer.getKeepAtomContainerInDataModelSetting());
        Assertions.assertEquals(SettingsContainer.ALWAYS_MDLV3000_FORMAT_AT_EXPORT_SETTING_DEFAULT, tmpSettingsContainer.getAlwaysMDLV3000FormatAtExportSetting());
        Assertions.assertEquals(SettingsContainer.CSV_EXPORT_SEPARATOR_SETTING_DEFAULT, tmpSettingsContainer.getCsvExportSeparatorSetting());
        tmpSettingsContainer.setRowsPerPageSetting(SettingsContainer.ROWS_PER_PAGE_SETTING_DEFAULT + 5);
        tmpSettingsContainer.setAddImplicitHydrogensAtImportSetting(!SettingsContainer.ADD_IMPLICIT_HYDROGENS_AT_IMPORT_SETTING_DEFAULT);
        //tmpSettingsContainer.setNumberOfTasksForFragmentationSetting(tmpSettingsContainer.getNumberOfTasksForFragmentationSettingDefault() - 1);
        //tmpSettingsContainer.setKeepAtomContainerInDataModelSetting(!SettingsContainer.KEEP_ATOM_CONTAINER_IN_DATA_MODEL_SETTING_DEFAULT);
        tmpSettingsContainer.setAlwaysMDLV3000FormatAtExportSetting(!SettingsContainer.ALWAYS_MDLV3000_FORMAT_AT_EXPORT_SETTING_DEFAULT);
        tmpSettingsContainer.setCsvExportSeparatorSetting(tmpCsvExportSeparatorTest);
        //persisting the settings container
        tmpSettingsContainer.preserveSettings();
        //reload persisted container
        SettingsContainer tmpSecondContainer = new SettingsContainer();
        tmpSecondContainer.reloadGlobalSettings();
        Assertions.assertEquals(SettingsContainer.ROWS_PER_PAGE_SETTING_DEFAULT + 5, tmpSecondContainer.getRowsPerPageSetting());
        Assertions.assertEquals(!SettingsContainer.ADD_IMPLICIT_HYDROGENS_AT_IMPORT_SETTING_DEFAULT, tmpSecondContainer.getAddImplicitHydrogensAtImportSetting());
        //Assertions.assertEquals(tmpSettingsContainer.getNumberOfTasksForFragmentationSettingDefault() - 1, tmpSecondContainer.getNumberOfTasksForFragmentationSetting());
        //Assertions.assertEquals(!SettingsContainer.KEEP_ATOM_CONTAINER_IN_DATA_MODEL_SETTING_DEFAULT, tmpSettingsContainer.getKeepAtomContainerInDataModelSetting());
        Assertions.assertEquals(!SettingsContainer.ALWAYS_MDLV3000_FORMAT_AT_EXPORT_SETTING_DEFAULT, tmpSettingsContainer.getAlwaysMDLV3000FormatAtExportSetting());
        Assertions.assertEquals(tmpCsvExportSeparatorTest, tmpSecondContainer.getCsvExportSeparatorSetting());
        tmpSecondContainer.restoreDefaultSettings();
        tmpSecondContainer.preserveSettings();
    }
    //
    /**
     * Tests the maximum number of scaffolds in the scaffold graph: default, bounds, restoring the default, persisting
     * and reloading.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void testScaffoldGraphNodeLimitSetting() throws Exception {
        SettingsContainer tmpSettingsContainer = new SettingsContainer();
        tmpSettingsContainer.restoreDefaultSettings();
        Assertions.assertEquals(ScaffoldGraphState.NODE_LIMIT, SettingsContainer.SCAFFOLD_GRAPH_NODE_LIMIT_SETTING_DEFAULT);
        Assertions.assertEquals(SettingsContainer.SCAFFOLD_GRAPH_NODE_LIMIT_SETTING_DEFAULT, tmpSettingsContainer.getScaffoldGraphNodeLimitSetting());
        Assertions.assertTrue(tmpSettingsContainer.settingsProperties().contains(tmpSettingsContainer.scaffoldGraphNodeLimitSettingProperty()));
        Assertions.assertNotNull(tmpSettingsContainer.getSettingNameToDisplayNameMap().get(tmpSettingsContainer.scaffoldGraphNodeLimitSettingProperty().getName()));
        Assertions.assertNotNull(tmpSettingsContainer.getSettingNameToTooltipTextMap().get(tmpSettingsContainer.scaffoldGraphNodeLimitSettingProperty().getName()));
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> tmpSettingsContainer.setScaffoldGraphNodeLimitSetting(ScaffoldGraphState.MINIMUM_NODE_LIMIT - 1));
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> tmpSettingsContainer.setScaffoldGraphNodeLimitSetting(ScaffoldGraphState.MAXIMUM_NODE_LIMIT + 1));
        Assertions.assertEquals(SettingsContainer.SCAFFOLD_GRAPH_NODE_LIMIT_SETTING_DEFAULT, tmpSettingsContainer.getScaffoldGraphNodeLimitSetting());
        tmpSettingsContainer.setScaffoldGraphNodeLimitSetting(ScaffoldGraphState.MINIMUM_NODE_LIMIT);
        Assertions.assertEquals(ScaffoldGraphState.MINIMUM_NODE_LIMIT, tmpSettingsContainer.getScaffoldGraphNodeLimitSetting());
        tmpSettingsContainer.setScaffoldGraphNodeLimitSetting(ScaffoldGraphState.MAXIMUM_NODE_LIMIT);
        tmpSettingsContainer.preserveSettings();
        SettingsContainer tmpSecondContainer = new SettingsContainer();
        tmpSecondContainer.reloadGlobalSettings();
        Assertions.assertEquals(ScaffoldGraphState.MAXIMUM_NODE_LIMIT, tmpSecondContainer.getScaffoldGraphNodeLimitSetting());
        tmpSecondContainer.restoreDefaultSettings();
        Assertions.assertEquals(SettingsContainer.SCAFFOLD_GRAPH_NODE_LIMIT_SETTING_DEFAULT, tmpSecondContainer.getScaffoldGraphNodeLimitSetting());
        tmpSecondContainer.preserveSettings();
    }
    //
    /**
     * Tests the maximum number of rings of a molecule in the scaffold graph: default, bounds, restoring the default,
     * persisting and reloading.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    public void testScaffoldGraphMoleculeRingLimitSetting() throws Exception {
        SettingsContainer tmpSettingsContainer = new SettingsContainer();
        tmpSettingsContainer.restoreDefaultSettings();
        Assertions.assertEquals(ScaffoldGraphState.MOLECULE_RING_LIMIT, SettingsContainer.SCAFFOLD_GRAPH_MOLECULE_RING_LIMIT_SETTING_DEFAULT);
        Assertions.assertEquals(SettingsContainer.SCAFFOLD_GRAPH_MOLECULE_RING_LIMIT_SETTING_DEFAULT, tmpSettingsContainer.getScaffoldGraphMoleculeRingLimitSetting());
        Assertions.assertTrue(tmpSettingsContainer.settingsProperties().contains(tmpSettingsContainer.scaffoldGraphMoleculeRingLimitSettingProperty()));
        Assertions.assertNotNull(tmpSettingsContainer.getSettingNameToDisplayNameMap().get(tmpSettingsContainer.scaffoldGraphMoleculeRingLimitSettingProperty().getName()));
        Assertions.assertNotNull(tmpSettingsContainer.getSettingNameToTooltipTextMap().get(tmpSettingsContainer.scaffoldGraphMoleculeRingLimitSettingProperty().getName()));
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> tmpSettingsContainer.setScaffoldGraphMoleculeRingLimitSetting(ScaffoldGraphState.MINIMUM_MOLECULE_RING_LIMIT - 1));
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> tmpSettingsContainer.setScaffoldGraphMoleculeRingLimitSetting(ScaffoldGraphState.MAXIMUM_MOLECULE_RING_LIMIT + 1));
        Assertions.assertEquals(SettingsContainer.SCAFFOLD_GRAPH_MOLECULE_RING_LIMIT_SETTING_DEFAULT, tmpSettingsContainer.getScaffoldGraphMoleculeRingLimitSetting());
        tmpSettingsContainer.setScaffoldGraphMoleculeRingLimitSetting(ScaffoldGraphState.MINIMUM_MOLECULE_RING_LIMIT);
        Assertions.assertEquals(ScaffoldGraphState.MINIMUM_MOLECULE_RING_LIMIT, tmpSettingsContainer.getScaffoldGraphMoleculeRingLimitSetting());
        tmpSettingsContainer.setScaffoldGraphMoleculeRingLimitSetting(ScaffoldGraphState.MAXIMUM_MOLECULE_RING_LIMIT);
        tmpSettingsContainer.preserveSettings();
        SettingsContainer tmpSecondContainer = new SettingsContainer();
        tmpSecondContainer.reloadGlobalSettings();
        Assertions.assertEquals(ScaffoldGraphState.MAXIMUM_MOLECULE_RING_LIMIT, tmpSecondContainer.getScaffoldGraphMoleculeRingLimitSetting());
        tmpSecondContainer.restoreDefaultSettings();
        Assertions.assertEquals(SettingsContainer.SCAFFOLD_GRAPH_MOLECULE_RING_LIMIT_SETTING_DEFAULT, tmpSecondContainer.getScaffoldGraphMoleculeRingLimitSetting());
        tmpSecondContainer.preserveSettings();
    }
}
