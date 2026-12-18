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
import de.unijena.cheminf.mortar.model.util.ChemUtil;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.tools.scaffold.NetworkNode;
import org.openscience.cdk.tools.scaffold.ScaffoldGenerator;
import org.openscience.cdk.tools.scaffold.ScaffoldNetwork;
import org.openscience.cdk.tools.scaffold.TreeNode;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.TreeSet;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.TimeUnit;

/**
 * Compares the merged scaffold tree and network of MORTAR (see {@link ScaffoldTreeBuilder} and
 * {@link ScaffoldNetworkBuilder}) with the merged forest and network of cdk-scaffold itself for molecules of the tutorial
 * data set in every scaffold mode, and tests special structures: a molecule of two components, a charged scaffold, a molecule whose network
 * cannot be enumerated, and that the calculator can be cleared while a calculation holds its lock.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
class ScaffoldGraphLibraryComparisonTest {
    //<editor-fold desc="package-private static final class constants" defaultstate="collapsed">
    /**
     * Molecules of the tutorial data set "biofacquim-06-2025.sdf" (rows 74, 111, 148, 185, 222, 259, 296, 333, 370, 407,
     * 444, 481, 518 and 555 of the import, as unique SMILES), including stereochemistry and one acyclic molecule; also used by
     * {@link ScaffoldGraphStateTest}.
     */
    static final String[] TUTORIAL_SMILES = {
            "C1=C(/C=C/C(=O)O[C@@H]2CC(C[C@H](C2O)OC(=O)/C=C/C3=CC=C(C(=C3)O)O)(C(=O)O)O)C=C(C(=C1)O)O",
            "C1=C(C=CC(=C1)O)C2=CC(=O)C3=C(C=C(C=C3O2)O[C@H]4[C@@H]([C@H]([C@@H]([C@@H](CO)O4)O)O)O)O",
            "CC1=CCCC(=C)[C@H]2CC(C)(C)[C@@H]2CC1",
            "CC(=CCC[C@@H](C)C1=CC=C(C)C(=C1)O)C",
            "O=C1OCC2=C(O)C=CC=C2C=C1",
            "C=C1CCC2C(=C)C(=O)O[C@@H]2[C@H]3C(=C)CC[C@@H]13",
            "CCCCCCCCCCCCCCCCCCCC[C@H]1CCC(=O)O1",
            "O=C(OC)CC1OC(CCCCCCCCCCC2=CC=CC=C2)CCC1",
            "COC1=CC=C([C@H]2CC3=CC=C(C=C3OC2)O)C(=C1O)OC",
            "O=C1C2=C(O)C=CC(O)=C2C3(OC4=CC=CC5=CC=CC(O3)=C45)CC1",
            "C[C@H]/1CC[C@@H]([C@](C)(CC[C@@H](C(C)(C)/C=C1)O)O)O",
            "O=C(OCCCC)CCCCCCCCCCCCCCC"
    };
    //</editor-fold>
    //
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    ScaffoldGraphLibraryComparisonTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Tests for every scaffold mode that the merged scaffold tree has the same scaffolds with the same parents as the
     * Schuffenhauer forest that cdk-scaffold builds of the same molecules with the same generator.
     *
     * @throws Exception if a structure cannot be processed
     */
    @Test
    void testTreeEqualsLibraryForest() throws Exception {
        for (ScaffoldGenerator.ScaffoldModeOption tmpMode : ScaffoldGenerator.ScaffoldModeOption.values()) {
            ScaffoldGraphLibraryComparisonTest.assertTreeEqualsLibraryForest(tmpMode);
        }
    }
    //
    /**
     * Asserts for the given scaffold mode that the merged scaffold tree equals the Schuffenhauer forest of cdk-scaffold.
     *
     * @param aMode scaffold mode
     * @throws Exception if a structure cannot be processed
     */
    private static void assertTreeEqualsLibraryForest(ScaffoldGenerator.ScaffoldModeOption aMode) throws Exception {
        List<MoleculeDataModel> tmpMolecules = ScaffoldGraphLibraryComparisonTest.createMolecules(ScaffoldGraphLibraryComparisonTest.TUTORIAL_SMILES);
        ScaffoldTree tmpTree = ScaffoldTreeBuilder.build(new ScaffoldGraphCalculator().getScaffoldTreeChains(tmpMolecules, aMode, false),
                ScaffoldValidity::isValid);
        Map<String, String> tmpParentOfScaffold = new TreeMap<>();
        for (ScaffoldTree.Node tmpNode : tmpTree.getNodes()) {
            tmpParentOfScaffold.put(tmpNode.smiles(), tmpNode.isRoot() ? "" : tmpTree.getNodes().get(tmpNode.parentIndex()).smiles());
        }
        Map<String, String> tmpLibraryParentOfScaffold = new TreeMap<>();
        for (org.openscience.cdk.tools.scaffold.ScaffoldTree tmpLibraryTree
                : new CorrectedScaffoldGenerator(aMode).generateSchuffenhauerForest(ScaffoldGraphLibraryComparisonTest.getAtomContainers(tmpMolecules))) {
            for (Object tmpObject : tmpLibraryTree.getAllNodes()) {
                TreeNode<?> tmpNode = (TreeNode<?>) tmpObject;
                String tmpSmiles = ScaffoldGraphLibraryComparisonTest.getSmiles(tmpNode.getMolecule());
                if (!tmpSmiles.isEmpty()) {
                    tmpLibraryParentOfScaffold.put(tmpSmiles, tmpNode.getParent() == null ? "" : ScaffoldGraphLibraryComparisonTest.getSmiles(
                            tmpNode.getParent().getMolecule()));
                }
            }
        }
        Assertions.assertFalse(tmpParentOfScaffold.isEmpty(), aMode.name());
        Assertions.assertEquals(tmpLibraryParentOfScaffold, tmpParentOfScaffold, aMode.name());
        Assertions.assertArrayEquals(new int[] {ScaffoldGraphLibraryComparisonTest.TUTORIAL_SMILES.length - 1}, tmpTree.getAcyclicMoleculeIndices(),
                aMode.name());
        Assertions.assertEquals(0, tmpTree.getNumberOfInvalidScaffolds(), aMode.name());
    }
    //
    /**
     * Tests for every scaffold mode that the merged scaffold network has the same scaffolds with the same parents as the
     * scaffold network that cdk-scaffold builds of the same molecules with the same generator.
     *
     * @throws Exception if a structure cannot be processed
     */
    @Test
    void testNetworkEqualsLibraryNetwork() throws Exception {
        for (ScaffoldGenerator.ScaffoldModeOption tmpMode : ScaffoldGenerator.ScaffoldModeOption.values()) {
            ScaffoldGraphLibraryComparisonTest.assertNetworkEqualsLibraryNetwork(tmpMode);
        }
    }
    //
    /**
     * Asserts for the given scaffold mode that the merged scaffold network equals the scaffold network of cdk-scaffold.
     *
     * @param aMode scaffold mode
     * @throws Exception if a structure cannot be processed
     */
    private static void assertNetworkEqualsLibraryNetwork(ScaffoldGenerator.ScaffoldModeOption aMode) throws Exception {
        List<MoleculeDataModel> tmpMolecules = ScaffoldGraphLibraryComparisonTest.createMolecules(ScaffoldGraphLibraryComparisonTest.TUTORIAL_SMILES);
        de.unijena.cheminf.mortar.model.scaffoldgraph.ScaffoldNetwork tmpNetwork = ScaffoldNetworkBuilder.build(
                new ScaffoldGraphCalculator().getScaffoldNetworks(tmpMolecules, ScaffoldGraphState.NETWORK_RING_LIMIT, aMode, false),
                ScaffoldValidity::isValid);
        Map<String, Set<String>> tmpParentsOfScaffold = new TreeMap<>();
        for (de.unijena.cheminf.mortar.model.scaffoldgraph.ScaffoldNetwork.Node tmpNode : tmpNetwork.getNodes()) {
            Set<String> tmpParents = new TreeSet<>();
            for (int tmpParent : tmpNode.parentIndices()) {
                tmpParents.add(tmpNetwork.getNodes().get(tmpParent).smiles());
            }
            tmpParentsOfScaffold.put(tmpNode.smiles(), tmpParents);
        }
        ScaffoldNetwork tmpLibraryNetwork = new CorrectedScaffoldGenerator(aMode).generateScaffoldNetwork(
                ScaffoldGraphLibraryComparisonTest.getAtomContainers(tmpMolecules));
        Map<String, Set<String>> tmpLibraryParentsOfScaffold = new TreeMap<>();
        for (Object tmpObject : tmpLibraryNetwork.getAllNodes()) {
            NetworkNode<?> tmpNode = (NetworkNode<?>) tmpObject;
            String tmpSmiles = ScaffoldGraphLibraryComparisonTest.getSmiles(tmpNode.getMolecule());
            if (tmpSmiles.isEmpty()) {
                continue;
            }
            Set<String> tmpParents = tmpLibraryParentsOfScaffold.computeIfAbsent(tmpSmiles, aKey -> new TreeSet<>());
            for (NetworkNode<?> tmpParent : tmpNode.getParents()) {
                tmpParents.add(ScaffoldGraphLibraryComparisonTest.getSmiles(tmpParent.getMolecule()));
            }
        }
        Assertions.assertFalse(tmpParentsOfScaffold.isEmpty(), aMode.name());
        Assertions.assertEquals(tmpLibraryParentsOfScaffold, tmpParentsOfScaffold, aMode.name());
        Assertions.assertEquals(0, tmpNetwork.getNumberOfInvalidScaffolds(), aMode.name());
    }
    //
    /**
     * Tests a molecule of two components, which gives one scaffold of two parts with the single rings as parents, as in
     * cdk-scaffold, and a charged scaffold, which keeps its charge and is valid.
     *
     * @throws Exception if a structure cannot be processed
     */
    @Test
    void testComponentsAndCharge() throws Exception {
        List<MoleculeDataModel> tmpMolecules = ScaffoldGraphLibraryComparisonTest.createMolecules(new String[] {"c1ccccc1.C1CCCCC1",
                "CC[n+]1ccccc1"});
        String[][] tmpChains = new ScaffoldGraphCalculator().getScaffoldTreeChains(tmpMolecules, false);
        Assertions.assertEquals(2, tmpChains[0].length);
        Assertions.assertTrue(tmpChains[0][0].contains("."), tmpChains[0][0]);
        Assertions.assertEquals(2, ScaffoldNetworkBuilder.countRings(tmpChains[0][0]));
        Assertions.assertEquals(1, tmpChains[1].length);
        Assertions.assertTrue(tmpChains[1][0].contains("+"), tmpChains[1][0]);
        Assertions.assertTrue(ScaffoldValidity.isValid(tmpChains[1][0]), tmpChains[1][0]);
        de.unijena.cheminf.mortar.model.scaffoldgraph.ScaffoldNetwork tmpNetwork = ScaffoldNetworkBuilder.build(
                new ScaffoldGraphCalculator().getScaffoldNetworks(tmpMolecules, ScaffoldGraphState.NETWORK_RING_LIMIT, false), ScaffoldValidity::isValid);
        int tmpIndex = tmpNetwork.indexOf(tmpChains[0][0]);
        Assertions.assertTrue(tmpIndex >= 0);
        Assertions.assertEquals(2, tmpNetwork.getNodes().get(tmpIndex).parentIndices().length);
        Assertions.assertEquals(0, tmpNetwork.getNumberOfInvalidScaffolds());
    }
    //
    /**
     * Tests a molecule whose network cannot be enumerated: it contributes its scaffold tree chain, marked as failed and
     * not as reduced by the ring limit, and the built network reports it as such.
     */
    @Test
    void testFailedNetworkEnumeration() {
        MoleculeDataModel tmpMolecule = new MoleculeDataModel("O=c1cc(-c2ccccc2)oc2ccccc12", "flavone", new HashMap<>());
        String[] tmpChain = ScaffoldGraphCalculator.determineScaffoldTreeChain(tmpMolecule, new CorrectedScaffoldGenerator());
        ScaffoldGenerator tmpFailingGenerator = new ScaffoldGenerator() {
            @Override
            public ScaffoldNetwork generateScaffoldNetwork(IAtomContainer aMolecule) throws CDKException {
                throw new CDKException("enumeration fails");
            }
        };
        ScaffoldNetworkBuilder.MoleculeNetwork tmpNetwork = ScaffoldGraphCalculator.determineScaffoldNetwork(tmpMolecule, tmpChain,
                ScaffoldGraphState.NETWORK_RING_LIMIT, tmpFailingGenerator);
        Assertions.assertEquals(ScaffoldNetworkBuilder.Reduction.ENUMERATION_FAILED, tmpNetwork.reduction());
        Assertions.assertArrayEquals(tmpChain, tmpNetwork.scaffolds());
        de.unijena.cheminf.mortar.model.scaffoldgraph.ScaffoldNetwork tmpBuilt = ScaffoldNetworkBuilder.build(
                new ScaffoldNetworkBuilder.MoleculeNetwork[] {tmpNetwork}, ScaffoldValidity::isValid);
        Assertions.assertArrayEquals(new int[] {0}, tmpBuilt.getFailedMoleculeIndices());
        Assertions.assertEquals(0, tmpBuilt.getReducedMoleculeIndices().length);
        Assertions.assertEquals(tmpChain.length, tmpBuilt.getNodes().size());
    }
    //
    /**
     * Tests that the calculator can be cleared while another thread holds its lock, e.g. during a long batch, so that
     * clearing it on the JavaFX application thread never waits for a running calculation (review suspicion U1).
     *
     * @throws Exception if the threads are interrupted
     */
    @Test
    void testClearDoesNotWaitForCalculation() throws Exception {
        ScaffoldGraphCalculator tmpCalculator = new ScaffoldGraphCalculator();
        CountDownLatch tmpLocked = new CountDownLatch(1);
        CountDownLatch tmpRelease = new CountDownLatch(1);
        Thread tmpHolder = new Thread(() -> {
            synchronized (tmpCalculator) {
                tmpLocked.countDown();
                try {
                    tmpRelease.await(10, TimeUnit.SECONDS);
                } catch (InterruptedException anException) {
                    Thread.currentThread().interrupt();
                }
            }
        });
        tmpHolder.start();
        Assertions.assertTrue(tmpLocked.await(5, TimeUnit.SECONDS));
        long tmpStart = System.nanoTime();
        tmpCalculator.clear();
        long tmpMilliseconds = (System.nanoTime() - tmpStart) / 1_000_000L;
        tmpRelease.countDown();
        tmpHolder.join();
        Assertions.assertTrue(tmpMilliseconds < 1000L, "clear() waited " + tmpMilliseconds + " ms");
    }
    //
    /**
     * Creates molecule data models of the given SMILES.
     *
     * @param aSmilesArray SMILES
     * @return molecules
     */
    private static List<MoleculeDataModel> createMolecules(String[] aSmilesArray) {
        List<MoleculeDataModel> tmpMolecules = new ArrayList<>(aSmilesArray.length);
        for (int i = 0; i < aSmilesArray.length; i++) {
            tmpMolecules.add(new MoleculeDataModel(aSmilesArray[i], "m" + i, new HashMap<>()));
        }
        return tmpMolecules;
    }
    //
    /**
     * Returns copies of the atom containers of the given molecules.
     *
     * @param aMolecules molecules
     * @return atom containers
     * @throws Exception if a structure cannot be parsed
     */
    private static List<IAtomContainer> getAtomContainers(List<MoleculeDataModel> aMolecules) throws Exception {
        List<IAtomContainer> tmpContainers = new ArrayList<>(aMolecules.size());
        for (MoleculeDataModel tmpMolecule : aMolecules) {
            tmpContainers.add(tmpMolecule.getAtomContainer().clone());
        }
        return tmpContainers;
    }
    //
    /**
     * Returns the unique SMILES without stereochemistry of a scaffold of cdk-scaffold.
     *
     * @param aMolecule scaffold, an atom container
     * @return unique SMILES, empty for an empty scaffold
     */
    private static String getSmiles(Object aMolecule) {
        IAtomContainer tmpScaffold = (IAtomContainer) aMolecule;
        return tmpScaffold.isEmpty() ? "" : ChemUtil.createUniqueSmiles(tmpScaffold, false);
    }
}
