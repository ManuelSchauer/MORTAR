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

package de.unijena.cheminf.mortar.model.scaffoldgraph;

import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.openscience.cdk.tools.scaffold.ScaffoldGenerator;

import java.util.ArrayList;
import java.util.BitSet;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;

/**
 * Tests the scaffold modes of the scaffold graph: the scaffolds of the calculator per mode, the separation of its caches
 * by mode with at most {@link ScaffoldGraphCalculator#NUMBER_OF_CACHED_MODES} kept modes, and the keys of the state,
 * which separate the chosen minima by mode.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
class ScaffoldModeTest {
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * 2-Benzoylpyridine: a ketone linker between benzene and pyridine.
     */
    private static final String BENZOYLPYRIDINE = "O=C(c1ccccc1)c1ccccn1";
    /**
     * Cyclohexanone: one ring with an exocyclic double bond.
     */
    private static final String CYCLOHEXANONE = "O=C1CCCCC1";
    /**
     * Hetero rings whose hetero atoms become carbon atoms in the basic framework: flavone, 4-phenylpyrrole and
     * 2-phenylfuran.
     */
    private static final String[] HETERO_RINGS = {"O=c1cc(-c2ccccc2)oc2ccccc12", "c1ccc(-c2cc[nH]c2)cc1", "c1ccc(-c2ccco2)cc1"};
    //</editor-fold>
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    ScaffoldModeTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Tests the scaffold tree chains of the calculator in every mode: the scaffold keeps the exocyclic double bonds, the
     * Murcko framework not, the basic wire frame has only carbon atoms and single bonds, the elemental wire frame keeps
     * the elements with single bonds, the basic framework keeps the bond orders with carbon atoms only.
     */
    @Test
    void testChainsPerMode() {
        List<MoleculeDataModel> tmpMolecules = ScaffoldModeTest.createMolecules(ScaffoldModeTest.BENZOYLPYRIDINE, ScaffoldModeTest.CYCLOHEXANONE);
        ScaffoldGraphCalculator tmpCalculator = new ScaffoldGraphCalculator();
        String[][] tmpScaffold = tmpCalculator.getScaffoldTreeChains(tmpMolecules, ScaffoldGenerator.ScaffoldModeOption.SCAFFOLD, false);
        Assertions.assertArrayEquals(tmpCalculator.getScaffoldTreeChains(tmpMolecules, false), tmpScaffold);
        Assertions.assertArrayEquals(new String[] {"O=C1CCCCC1"}, tmpScaffold[1]);
        Assertions.assertTrue(tmpScaffold[0][0].contains("O"), tmpScaffold[0][0]);
        String[][] tmpMurcko = tmpCalculator.getScaffoldTreeChains(tmpMolecules, ScaffoldGenerator.ScaffoldModeOption.MURCKO_FRAMEWORK, false);
        Assertions.assertArrayEquals(new String[] {"C1CCCCC1"}, tmpMurcko[1]);
        Assertions.assertFalse(tmpMurcko[0][0].contains("O"), tmpMurcko[0][0]);
        Assertions.assertTrue(tmpMurcko[0][0].contains("n"), tmpMurcko[0][0]);
        String[][] tmpBasicWireFrame = tmpCalculator.getScaffoldTreeChains(tmpMolecules, ScaffoldGenerator.ScaffoldModeOption.BASIC_WIRE_FRAME, false);
        Assertions.assertEquals(2, tmpBasicWireFrame[0].length);
        Assertions.assertTrue(tmpBasicWireFrame[0][0].matches("[C0-9()]+"), tmpBasicWireFrame[0][0]);
        Assertions.assertEquals("C1CCCCC1", tmpBasicWireFrame[0][1]);
        String[][] tmpElementalWireFrame = tmpCalculator.getScaffoldTreeChains(tmpMolecules, ScaffoldGenerator.ScaffoldModeOption.ELEMENTAL_WIRE_FRAME,
                false);
        Assertions.assertTrue(tmpElementalWireFrame[0][0].contains("N"), tmpElementalWireFrame[0][0]);
        Assertions.assertFalse(tmpElementalWireFrame[0][0].matches(".*[a-z=].*"), tmpElementalWireFrame[0][0]);
        String[][] tmpBasicFramework = tmpCalculator.getScaffoldTreeChains(tmpMolecules, ScaffoldGenerator.ScaffoldModeOption.BASIC_FRAMEWORK, false);
        Assertions.assertFalse(tmpBasicFramework[0][0].matches(".*[NnOo].*"), tmpBasicFramework[0][0]);
        Assertions.assertTrue(tmpBasicFramework[0][0].contains("c"), tmpBasicFramework[0][0]);
        //every chain ends with a single ring and is valid, also for hetero rings and in the networks
        List<MoleculeDataModel> tmpHeteroMolecules = ScaffoldModeTest.createMolecules(ScaffoldModeTest.HETERO_RINGS);
        for (ScaffoldGenerator.ScaffoldModeOption tmpMode : ScaffoldGenerator.ScaffoldModeOption.values()) {
            for (List<MoleculeDataModel> tmpList : List.of(tmpMolecules, tmpHeteroMolecules)) {
                for (String[] tmpChain : tmpCalculator.getScaffoldTreeChains(tmpList, tmpMode, false)) {
                    Assertions.assertEquals(1, ScaffoldNetworkBuilder.countRings(tmpChain[tmpChain.length - 1]), tmpMode.name());
                    for (String tmpSmiles : tmpChain) {
                        Assertions.assertTrue(ScaffoldValidity.isValid(tmpSmiles), tmpMode.name() + " " + tmpSmiles);
                    }
                }
                for (ScaffoldNetworkBuilder.MoleculeNetwork tmpNetwork : tmpCalculator.getScaffoldNetworks(tmpList, ScaffoldGraphState.NETWORK_RING_LIMIT,
                        tmpMode, false)) {
                    Assertions.assertEquals(ScaffoldNetworkBuilder.Reduction.NONE, tmpNetwork.reduction(), tmpMode.name());
                    for (String tmpSmiles : tmpNetwork.scaffolds()) {
                        Assertions.assertTrue(ScaffoldValidity.isValid(tmpSmiles), tmpMode.name() + " " + tmpSmiles);
                    }
                }
            }
        }
    }
    //
    /**
     * Tests that the caches of the calculator are separated by mode: the networks of a mode equal those of a new
     * calculator, also after other modes were calculated in between, and at most
     * {@link ScaffoldGraphCalculator#NUMBER_OF_CACHED_MODES} modes are kept, the most recently used ones.
     */
    @Test
    void testCacheSeparation() {
        List<MoleculeDataModel> tmpMolecules = ScaffoldModeTest.createMolecules(ScaffoldModeTest.BENZOYLPYRIDINE, ScaffoldModeTest.CYCLOHEXANONE);
        ScaffoldGraphCalculator tmpCalculator = new ScaffoldGraphCalculator();
        ScaffoldGenerator.ScaffoldModeOption[] tmpModes = ScaffoldGenerator.ScaffoldModeOption.values();
        for (ScaffoldGenerator.ScaffoldModeOption tmpMode : tmpModes) {
            ScaffoldNetworkBuilder.MoleculeNetwork[] tmpNetworks = tmpCalculator.getScaffoldNetworks(tmpMolecules, ScaffoldGraphState.NETWORK_RING_LIMIT,
                    tmpMode, false);
            ScaffoldNetworkBuilder.MoleculeNetwork[] tmpFresh = new ScaffoldGraphCalculator().getScaffoldNetworks(tmpMolecules,
                    ScaffoldGraphState.NETWORK_RING_LIMIT, tmpMode, false);
            for (int i = 0; i < tmpNetworks.length; i++) {
                Assertions.assertArrayEquals(tmpFresh[i].scaffolds(), tmpNetworks[i].scaffolds(), tmpMode.name());
                Assertions.assertArrayEquals(tmpFresh[i].parentIndices(), tmpNetworks[i].parentIndices(), tmpMode.name());
            }
        }
        Assertions.assertEquals(List.of(tmpModes[tmpModes.length - 3], tmpModes[tmpModes.length - 2], tmpModes[tmpModes.length - 1]),
                tmpCalculator.getCachedModes());
        //the first mode is calculated again and becomes the most recently used one; its chains are those of the start
        String[][] tmpChains = tmpCalculator.getScaffoldTreeChains(tmpMolecules, tmpModes[0], false);
        Assertions.assertArrayEquals(new ScaffoldGraphCalculator().getScaffoldTreeChains(tmpMolecules, tmpModes[0], false), tmpChains);
        Assertions.assertEquals(List.of(tmpModes[tmpModes.length - 2], tmpModes[tmpModes.length - 1], tmpModes[0]), tmpCalculator.getCachedModes());
        //the chains of different modes differ, so that a mixed cache would be detected
        Assertions.assertFalse(tmpCalculator.getScaffoldTreeChains(tmpMolecules, ScaffoldGenerator.ScaffoldModeOption.BASIC_WIRE_FRAME, false)[0][0]
                .equals(tmpChains[0][0]));
        tmpCalculator.clear();
        Assertions.assertTrue(tmpCalculator.getCachedModes().isEmpty());
    }
    //
    /**
     * Tests the keys of the state: the default mode, keys that differ only in the mode are different, and the minimum
     * chosen for one mode is not used for another.
     */
    @Test
    void testStateKeys() {
        BitSet tmpRows = new BitSet();
        tmpRows.set(0, 2);
        ScaffoldGraphState.GraphKey tmpDefaultKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE, tmpRows);
        Assertions.assertEquals(ScaffoldGenerator.ScaffoldModeOption.SCAFFOLD, ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE);
        Assertions.assertEquals(ScaffoldGraphState.DEFAULT_SCAFFOLD_MODE, tmpDefaultKey.scaffoldMode());
        Assertions.assertEquals(new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE, ScaffoldGenerator.ScaffoldModeOption.SCAFFOLD, tmpRows),
                tmpDefaultKey);
        ScaffoldGraphState.GraphKey tmpMurckoKey = new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE,
                ScaffoldGenerator.ScaffoldModeOption.MURCKO_FRAMEWORK, tmpRows);
        Assertions.assertNotEquals(tmpDefaultKey, tmpMurckoKey);
        Assertions.assertThrows(NullPointerException.class, () -> new ScaffoldGraphState.GraphKey(ScaffoldGraphState.GraphType.TREE, null, tmpRows));
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(new String[][] {{"S1", "R"}, {"S2", "R"}}, aSmiles -> true);
        ScaffoldGraphState tmpState = new ScaffoldGraphState();
        tmpState.chooseMinimum(tmpMurckoKey, 2, 2);
        Assertions.assertEquals(2, tmpState.getMinimum(tmpMurckoKey, tmpTree, null));
        Assertions.assertEquals(ScaffoldGraphState.getDefaultMinimum(tmpTree, null), tmpState.getMinimum(tmpDefaultKey, tmpTree, null));
        Assertions.assertEquals(2, tmpState.copy().getMinimum(tmpMurckoKey, tmpTree, null));
    }
    //
    //<editor-fold desc="private static methods" defaultstate="collapsed">
    /**
     * Creates molecule data models of the given SMILES.
     *
     * @param aSmilesArray SMILES
     * @return molecules
     */
    private static List<MoleculeDataModel> createMolecules(String... aSmilesArray) {
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>(aSmilesArray.length);
        for (int i = 0; i < aSmilesArray.length; i++) {
            tmpMolecules.add(new MoleculeDataModel(aSmilesArray[i], "m" + i, new HashMap<>()));
        }
        return tmpMolecules;
    }
    //</editor-fold>
}
