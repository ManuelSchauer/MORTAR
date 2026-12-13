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

package de.unijena.cheminf.mortar.model.clustering;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.Locale;

/**
 * Tests for {@link ClusteringResultSummary}: the line of the example, singular and plural forms, zero values, the name
 * of the resolution and the cancelled result.
 *
 * @author Manuel Schauer
 */
class ClusteringResultSummaryTest {
    /**
     * Constructor that sets the default locale to British English, which is needed for the MORTAR message bundle.
     */
    ClusteringResultSummaryTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Tests the plural forms with the numbers of the example.
     */
    @Test
    void testPlural() {
        Assertions.assertEquals("583 molecules, 7 clusters, 2 singletons, 3 not clustered, 10 of 12 features used, ART-2A (cosine), vigilance 0.1",
                ClusteringResultSummary.createText(583, 7, 2, 3, 10, 12, "ART-2A (cosine)", "Vigilance", "0.1",
                        ClusteringResultSummary.NOT_CANCELLED));
    }
    //
    /**
     * Tests the singular forms and zero values.
     */
    @Test
    void testSingularAndZero() {
        Assertions.assertEquals("1 molecule, 1 cluster, 1 singleton, 0 not clustered, 1 of 1 feature used, ART-2A (Euclid), vigilance 0.5",
                ClusteringResultSummary.createText(1, 1, 1, 0, 1, 1, "ART-2A (Euclid)", "Vigilance", "0.5", ClusteringResultSummary.NOT_CANCELLED));
        Assertions.assertEquals("0 molecules, 0 clusters, 0 singletons, 0 not clustered, 0 of 0 features used, A, vigilance 0",
                ClusteringResultSummary.createText(0, 0, 0, 0, 0, 0, "A", "Vigilance", "0", ClusteringResultSummary.NOT_CANCELLED));
        //a name that starts with an abbreviation keeps its case
        Assertions.assertTrue(ClusteringResultSummary.createText(5, 2, 0, 0, 1, 2, "A", "DBSCAN epsilon", "0.2",
                ClusteringResultSummary.NOT_CANCELLED).endsWith(", 1 of 2 features used, A, DBSCAN epsilon 0.2"));
    }
    //
    /**
     * Tests the hint of a cancelled partial result at the end.
     */
    @Test
    void testCancelled() {
        Assertions.assertEquals("583 molecules, 4 clusters, 0 singletons, 0 not clustered, 10 of 12 features used, ART-2A (cosine), vigilance 0.1"
                        + " - Canceled after 3 epoch(s), result of the completed epochs",
                ClusteringResultSummary.createText(583, 4, 0, 0, 10, 12, "ART-2A (cosine)", "Vigilance", "0.1", 3));
        Assertions.assertTrue(ClusteringResultSummary.createText(583, 4, 0, 0, 10, 12, "A", "Vigilance", "0.1", 0)
                .endsWith(" - Canceled after 0 epoch(s), result of the completed epochs"));
    }
}
