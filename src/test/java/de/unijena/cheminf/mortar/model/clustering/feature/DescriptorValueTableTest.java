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

import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.descriptor.Descriptor;
import de.unijena.cheminf.mortar.model.fragmentation.algorithm.IMoleculeFragmenter;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;

/**
 * Value table of all 2D molecular descriptors (all descriptors without fingerprints and without those that need 3D
 * coordinates) for a handful of molecules, compared with tolerance, so that a changed value of a new CDK version or a
 * changed descriptor is named: caffeine, ibuprofen, a chlorinated sulfonamide, cyclooctanone (8-membered ring) and
 * cyclononanol (9-membered ring), which the ring count descriptors of CDK 2.14 count differently than those of CDK 2.13.
 * Values agree if they differ by at most {@value #ABSOLUTE_TOLERANCE} plus {@value #RELATIVE_TOLERANCE} times the
 * expected value; NaN agrees with NaN.
 * <p>
 * To regenerate the expected values after an intended change, run
 * {@code MORTAR_REGENERATE_DESCRIPTOR_VALUE_TABLE=true bash gradlew test --tests '*DescriptorValueTableTest' --rerun-tasks}
 * and review the changes of the resource file.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
class DescriptorValueTableTest {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Names and SMILES of the molecules.
     */
    private static final String[][] MOLECULES = {
            {"caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"},
            {"ibuprofen", "CC(C)Cc1ccc(cc1)C(C)C(=O)O"},
            {"sulfonamide", "Nc1ccc(cc1)S(=O)(=O)Nc1ccc(Cl)cc1"},
            {"cyclooctanone", "O=C1CCCCCCC1"},
            {"cyclononanol", "OC1CCCCCCCC1"}
    };
    /**
     * Name of the resource with the expected values.
     */
    private static final String RESOURCE_NAME = "DescriptorValueTable.txt";
    /**
     * Path of the resource in the source tree, for the regeneration.
     */
    private static final String SOURCE_PATH = "src/test/resources/de/unijena/cheminf/mortar/model/clustering/feature/DescriptorValueTable.txt";
    /**
     * Environment variable that regenerates the expected values if set to "true".
     */
    private static final String REGENERATION_VARIABLE = "MORTAR_REGENERATE_DESCRIPTOR_VALUE_TABLE";
    /**
     * Absolute tolerance.
     */
    private static final double ABSOLUTE_TOLERANCE = 1.0e-6;
    /**
     * Relative tolerance.
     */
    private static final double RELATIVE_TOLERANCE = 1.0e-4;
    //</editor-fold>
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    DescriptorValueTableTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Tests every value of the table.
     *
     * @throws Exception if the resource cannot be read or written
     */
    @Test
    void testDescriptorValues() throws Exception {
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>();
        for (String[] tmpMolecule : DescriptorValueTableTest.MOLECULES) {
            tmpMolecules.add(new MoleculeDataModel(tmpMolecule[1], tmpMolecule[0], new HashMap<>()));
        }
        Descriptor[] tmpDescriptors = Arrays.stream(Descriptor.values()).filter(aDescriptor -> !aDescriptor.isFingerprint()
                && !aDescriptor.requires3DCoordinates()).toArray(Descriptor[]::new);
        FeatureMatrix tmpMatrix = DescriptorSource.buildDescriptorMatrix(tmpMolecules, tmpDescriptors, DescriptorSource.createAromaticityModel(
                IMoleculeFragmenter.ElectronDonationModelOption.DAYLIGHT, IMoleculeFragmenter.CycleFinderOption.CDK_AROMATIC_SET),
                DescriptorSource.getDescriptorCalculator(1024), false, () -> false, aProgress -> { });
        List<String> tmpLines = new ArrayList<>();
        tmpLines.add("# Expected values of DescriptorValueTableTest, see its class description. Generated, do not edit by hand.");
        tmpLines.add("# column\\t" + String.join("\\t", Arrays.stream(DescriptorValueTableTest.MOLECULES).map(aMolecule -> aMolecule[0]).toList()));
        for (int j = 0; j < tmpMatrix.getColumnCount(); j++) {
            StringBuilder tmpLine = new StringBuilder(tmpMatrix.getColumn(j).name());
            for (int i = 0; i < tmpMatrix.getRowCount(); i++) {
                tmpLine.append('\t').append(String.format(Locale.ROOT, "%.9g", tmpMatrix.getValue(i, j)));
            }
            tmpLines.add(tmpLine.toString());
        }
        if ("true".equals(System.getenv(DescriptorValueTableTest.REGENERATION_VARIABLE))) {
            Files.write(Paths.get(DescriptorValueTableTest.SOURCE_PATH), tmpLines, StandardCharsets.UTF_8);
            Assertions.fail("Expected values regenerated in " + DescriptorValueTableTest.SOURCE_PATH + "; review them and run the test again.");
        }
        List<String> tmpExpectedLines = DescriptorValueTableTest.readResource();
        Assertions.assertNotNull(tmpExpectedLines, "Expected values not found; regenerate them, see the class description.");
        List<String> tmpExpected = tmpExpectedLines.stream().filter(aLine -> !aLine.startsWith("#")).toList();
        Assertions.assertEquals(tmpExpected.size(), tmpMatrix.getColumnCount(), "Number of columns");
        List<String> tmpDifferences = new ArrayList<>();
        for (int j = 0; j < tmpMatrix.getColumnCount(); j++) {
            String[] tmpParts = tmpExpected.get(j).split("\t");
            Assertions.assertEquals(tmpParts[0], tmpMatrix.getColumn(j).name(), "Name of column " + j);
            for (int i = 0; i < tmpMatrix.getRowCount(); i++) {
                double tmpExpectedValue = Double.parseDouble(tmpParts[i + 1]);
                double tmpActual = tmpMatrix.getValue(i, j);
                boolean tmpIsEqual = Double.isNaN(tmpExpectedValue) ? Double.isNaN(tmpActual)
                        : Math.abs(tmpActual - tmpExpectedValue) <= DescriptorValueTableTest.ABSOLUTE_TOLERANCE
                        + DescriptorValueTableTest.RELATIVE_TOLERANCE * Math.abs(tmpExpectedValue);
                if (!tmpIsEqual) {
                    tmpDifferences.add(tmpParts[0] + " of " + DescriptorValueTableTest.MOLECULES[i][0] + ": expected " + tmpExpectedValue
                            + ", but was " + tmpActual);
                }
            }
        }
        Assertions.assertTrue(tmpDifferences.isEmpty(), String.join("\n", tmpDifferences));
    }
    //
    /**
     * Reads the lines of the resource with the expected values.
     *
     * @return lines, null if the resource is missing
     * @throws IOException if the resource cannot be read
     */
    private static List<String> readResource() throws IOException {
        try (InputStream tmpStream = DescriptorValueTableTest.class.getResourceAsStream(DescriptorValueTableTest.RESOURCE_NAME)) {
            if (tmpStream == null) {
                return null;
            }
            try (BufferedReader tmpReader = new BufferedReader(new InputStreamReader(tmpStream, StandardCharsets.UTF_8))) {
                return tmpReader.lines().toList();
            }
        }
    }
}
