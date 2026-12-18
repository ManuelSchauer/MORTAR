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

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.List;
import java.util.Locale;

/**
 * Tests the validity check of the scaffolds of the scaffold graph (see {@link ScaffoldValidity}).
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
class ScaffoldValidityTest {
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    ScaffoldValidityTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Tests valid scaffolds: aromatic and aliphatic rings, an implicit aromatic bond between two rings, a charged ring,
     * a scaffold with an exocyclic double bond and one of two components.
     */
    @Test
    void testValidScaffolds() {
        for (String tmpSmiles : List.of("c1ccccc1", "N1CCCCC1", "c1ccc(cc1)-c2ccccc2", "c1ccccc1c1ccccc1", "c1cc[nH+]cc1", "O=c1ccc2ccccc2o1",
                "c1ccccc1.C1CCCCC1", "[nH]1cccc1")) {
            Assertions.assertTrue(ScaffoldValidity.isValid(tmpSmiles), tmpSmiles);
        }
    }
    //
    /**
     * Tests invalid scaffolds: the nitrogen without hydrogen of the cdk-scaffold defect (see
     * {@link CorrectedScaffoldGenerator}), a radical, an aromatic ring that cannot be kekulized, and a SMILES that cannot
     * be parsed.
     */
    @Test
    void testInvalidScaffolds() {
        for (String tmpSmiles : List.of("[N]1CCCCC1", "O=C(N1CCCCC1)C2CC[N]CC2", "[CH]1CCCCC1", "c1cccc1", "C1CC(")) {
            Assertions.assertFalse(ScaffoldValidity.isValid(tmpSmiles), tmpSmiles);
        }
    }
}
