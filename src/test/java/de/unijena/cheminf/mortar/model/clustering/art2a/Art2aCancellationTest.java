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

package de.unijena.cheminf.mortar.model.clustering.art2a;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.Arrays;
import java.util.concurrent.CancellationException;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.function.BooleanSupplier;

/**
 * Tests the cancellation after every epoch of the ART-2a and ART-2a-Euclid kernels (the overloads of
 * getClusterResult() and getClusterResults() with a BooleanSupplier). Every test runs with both kernels.
 *
 * @author Manuel Schauer
 */
class Art2aCancellationTest {
    /**
     * Maximum number of epochs of the non-converging configuration.
     */
    private static final int MAXIMUM_NUMBER_OF_EPOCHS = 50;

    /**
     * Epoch of a late cancellation in the non-converging configuration.
     */
    private static final int LATE_EPOCH = 37;

    /**
     * Vigilance parameter of the single clusterings.
     */
    private static final float VIGILANCE = 0.5f;

    /**
     * Kernel parameters of a test configuration.
     *
     * @param matrixType type of the generated data matrix (see Art2aGoldenValuesTest.createMatrix())
     * @param rows number of data vectors
     * @param maximumNumberOfClusters maximum number of clusters
     * @param maximumNumberOfEpochs maximum number of epochs
     * @param cosineConvergenceThreshold convergence threshold of the cosine kernel
     * @param euclidConvergenceThreshold convergence threshold of the Euclid kernel
     * @param learningParameter learning parameter
     */
    private record Configuration(
            String matrixType,
            int rows,
            int maximumNumberOfClusters,
            int maximumNumberOfEpochs,
            float cosineConvergenceThreshold,
            float euclidConvergenceThreshold,
            float learningParameter) {
    }

    /**
     * Configuration that does not converge within the maximum number of epochs (strict convergence threshold, high
     * learning parameter).
     */
    private static final Configuration NON_CONVERGING =
            new Configuration("DENSE", 100, 1000, Art2aCancellationTest.MAXIMUM_NUMBER_OF_EPOCHS, 0.99999f, 0.001f, 0.3f);

    /**
     * Non-converging configuration with all-zero data vectors.
     */
    private static final Configuration NON_CONVERGING_WITH_ZERO_ROWS =
            new Configuration("ZEROROWS", 100, 1000, Art2aCancellationTest.MAXIMUM_NUMBER_OF_EPOCHS, 0.99999f, 0.001f, 0.3f);

    /**
     * Non-converging configuration with a cluster overflow (at most 5 clusters).
     */
    private static final Configuration NON_CONVERGING_WITH_OVERFLOW =
            new Configuration("DENSE", 100, 5, Art2aCancellationTest.MAXIMUM_NUMBER_OF_EPOCHS, 0.99999f, 0.001f, 0.3f);

    /**
     * Configuration with the default parameters of the kernels that converges after a few epochs (cosine after 2,
     * Euclid after 4).
     */
    private static final Configuration CONVERGING = new Configuration("DENSE", 300, 1000, 10, 0.99f, 0.1f, 0.01f);

    /**
     * Cancellation at the end of epoch 1, 2 and a late epoch: the result has the completed epochs, is flagged as
     * cancelled, is not converged, is valid, is deterministic and is identical to the regular result of a run with the
     * number of completed epochs as maximum (the final steps after the training are the regular ones).
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    void testCancellationAfterEpochK() throws Exception {
        for (boolean tmpIsEuclid : new boolean[] {false, true}) {
            for (Configuration tmpConfiguration : new Configuration[] {Art2aCancellationTest.NON_CONVERGING,
                    Art2aCancellationTest.NON_CONVERGING_WITH_ZERO_ROWS, Art2aCancellationTest.NON_CONVERGING_WITH_OVERFLOW}) {
                for (boolean tmpIsPreprocessing : new boolean[] {false, true}) {
                    Object tmpKernel = this.createKernel(tmpIsEuclid, tmpConfiguration, tmpConfiguration.maximumNumberOfEpochs(), tmpIsPreprocessing);
                    Object tmpRegularResult = this.getClusterResult(tmpKernel, Art2aCancellationTest.VIGILANCE, false, null);
                    Assertions.assertEquals(tmpConfiguration.maximumNumberOfEpochs(), this.getNumberOfEpochs(tmpRegularResult),
                            "precondition: the configuration must not converge");
                    for (int tmpEpoch : new int[] {1, 2, Art2aCancellationTest.LATE_EPOCH}) {
                        String tmpContext = (tmpIsEuclid ? "Euclid " : "cosine ") + tmpConfiguration.matrixType() + " max clusters "
                                + tmpConfiguration.maximumNumberOfClusters() + " preprocessing " + tmpIsPreprocessing + " epoch " + tmpEpoch;
                        AtomicInteger tmpCalls = new AtomicInteger();
                        Object tmpCancelledResult = this.getClusterResult(tmpKernel, Art2aCancellationTest.VIGILANCE, false,
                                this.getSupplierTrueFromCall(tmpEpoch + 1, tmpCalls));
                        // one query before the start and one at the end of each completed epoch
                        Assertions.assertEquals(tmpEpoch + 1, tmpCalls.get(), tmpContext);
                        Assertions.assertTrue(this.isCancelled(tmpCancelledResult), tmpContext);
                        Assertions.assertEquals(tmpEpoch, this.getNumberOfEpochs(tmpCancelledResult), tmpContext);
                        Assertions.assertFalse(this.isConverged(tmpCancelledResult), tmpContext);
                        this.assertValidResult(tmpCancelledResult, tmpConfiguration.rows(), tmpContext);
                        if (tmpConfiguration == Art2aCancellationTest.NON_CONVERGING_WITH_OVERFLOW) {
                            Assertions.assertTrue(this.isClusterOverflow(tmpCancelledResult), tmpContext);
                        }
                        if (tmpConfiguration == Art2aCancellationTest.NON_CONVERGING_WITH_ZERO_ROWS) {
                            Assertions.assertTrue(this.getZeroLengthDataVectorIndices(tmpCancelledResult).length > 0, tmpContext);
                        }
                        // deterministic
                        Object tmpCancelledAgain = this.getClusterResult(tmpKernel, Art2aCancellationTest.VIGILANCE, false,
                                this.getSupplierTrueFromCall(tmpEpoch + 1, new AtomicInteger()));
                        Assertions.assertEquals(this.getDigest(tmpCancelledResult), this.getDigest(tmpCancelledAgain), tmpContext);
                        // identical to the regular result of a run with tmpEpoch as maximum number of epochs
                        Object tmpShortKernel = this.createKernel(tmpIsEuclid, tmpConfiguration, tmpEpoch, tmpIsPreprocessing);
                        Object tmpShortResult = this.getClusterResult(tmpShortKernel, Art2aCancellationTest.VIGILANCE, false, null);
                        Assertions.assertFalse(this.isCancelled(tmpShortResult), tmpContext);
                        Assertions.assertEquals(this.getDigest(tmpShortResult), this.getDigest(tmpCancelledResult), tmpContext);
                        // parallel Rho winner calculation gives the same cancelled result
                        Object tmpParallelRhoResult = this.getClusterResult(tmpKernel, Art2aCancellationTest.VIGILANCE, true,
                                this.getSupplierTrueFromCall(tmpEpoch + 1, new AtomicInteger()));
                        Assertions.assertEquals(this.getDigest(tmpCancelledResult), this.getDigest(tmpParallelRhoResult), tmpContext);
                    }
                }
            }
        }
    }

    /**
     * A supplier that never returns true gives results identical to the overload without supplier; it is queried
     * before the start and at the end of every epoch except the last one.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    void testSupplierNeverTrue() throws Exception {
        for (boolean tmpIsEuclid : new boolean[] {false, true}) {
            for (Configuration tmpConfiguration : new Configuration[] {Art2aCancellationTest.NON_CONVERGING,
                    Art2aCancellationTest.NON_CONVERGING_WITH_ZERO_ROWS, Art2aCancellationTest.NON_CONVERGING_WITH_OVERFLOW,
                    Art2aCancellationTest.CONVERGING}) {
                for (boolean tmpIsParallelRhoWinnerCalculation : new boolean[] {false, true}) {
                    String tmpContext = (tmpIsEuclid ? "Euclid " : "cosine ") + tmpConfiguration;
                    Object tmpKernel = this.createKernel(tmpIsEuclid, tmpConfiguration, tmpConfiguration.maximumNumberOfEpochs(), false);
                    Object tmpRegularResult = this.getClusterResult(tmpKernel, Art2aCancellationTest.VIGILANCE, tmpIsParallelRhoWinnerCalculation, null);
                    AtomicInteger tmpCalls = new AtomicInteger();
                    Object tmpResult = this.getClusterResult(tmpKernel, Art2aCancellationTest.VIGILANCE, tmpIsParallelRhoWinnerCalculation,
                            () -> {
                                tmpCalls.incrementAndGet();
                                return false;
                            });
                    Assertions.assertFalse(this.isCancelled(tmpResult), tmpContext);
                    Assertions.assertEquals(this.getDigest(tmpRegularResult), this.getDigest(tmpResult), tmpContext);
                    Assertions.assertEquals(this.isConverged(tmpRegularResult), this.isConverged(tmpResult), tmpContext);
                    // 1 query before the start + 1 query after each epoch that is followed by another epoch (not after a
                    // converged epoch, not after the last epoch), i.e., as many queries as epochs
                    Assertions.assertEquals(this.getNumberOfEpochs(tmpRegularResult), tmpCalls.get(), tmpContext);
                }
            }
        }
    }

    /**
     * A supplier that is true from the start causes a CancellationException (no result) for the single and the
     * multiple clustering; a null supplier causes an IllegalArgumentException.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    void testCancelledBeforeStart() throws Exception {
        for (boolean tmpIsEuclid : new boolean[] {false, true}) {
            Object tmpKernel = this.createKernel(tmpIsEuclid, Art2aCancellationTest.NON_CONVERGING,
                    Art2aCancellationTest.MAXIMUM_NUMBER_OF_EPOCHS, false);
            AtomicInteger tmpCalls = new AtomicInteger();
            BooleanSupplier tmpAlwaysTrue = () -> {
                tmpCalls.incrementAndGet();
                return true;
            };
            Assertions.assertThrows(CancellationException.class,
                    () -> this.getClusterResult(tmpKernel, Art2aCancellationTest.VIGILANCE, false, tmpAlwaysTrue));
            Assertions.assertEquals(1, tmpCalls.get());
            for (boolean tmpIsParallelCalculation : new boolean[] {false, true}) {
                tmpCalls.set(0);
                Assertions.assertThrows(CancellationException.class,
                        () -> this.getClusterResults(tmpKernel, new float[] {0.3f, 0.6f}, tmpIsParallelCalculation, tmpAlwaysTrue));
                Assertions.assertEquals(1, tmpCalls.get());
            }
            if (tmpIsEuclid) {
                Art2aEuclidKernel tmpEuclidKernel = (Art2aEuclidKernel) tmpKernel;
                Assertions.assertThrows(IllegalArgumentException.class, () -> tmpEuclidKernel.getClusterResult(0.5f, false, null));
                Assertions.assertThrows(IllegalArgumentException.class, () -> tmpEuclidKernel.getClusterResults(new float[] {0.5f}, false, null));
            } else {
                Art2aKernel tmpCosineKernel = (Art2aKernel) tmpKernel;
                Assertions.assertThrows(IllegalArgumentException.class, () -> tmpCosineKernel.getClusterResult(0.5f, false, null));
                Assertions.assertThrows(IllegalArgumentException.class, () -> tmpCosineKernel.getClusterResults(new float[] {0.5f}, false, null));
            }
        }
    }

    /**
     * A cancellation requested at the end of the epoch in which the clustering converges gives the regular converged
     * result, not flagged as cancelled (the supplier is not queried after a converged epoch).
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    void testCancellationInConvergingEpoch() throws Exception {
        for (boolean tmpIsEuclid : new boolean[] {false, true}) {
            Configuration tmpConfiguration = Art2aCancellationTest.CONVERGING;
            Object tmpKernel = this.createKernel(tmpIsEuclid, tmpConfiguration, tmpConfiguration.maximumNumberOfEpochs(), false);
            Object tmpRegularResult = this.getClusterResult(tmpKernel, Art2aCancellationTest.VIGILANCE, false, null);
            Assertions.assertTrue(this.isConverged(tmpRegularResult), "precondition: the configuration must converge");
            int tmpConvergedEpoch = this.getNumberOfEpochs(tmpRegularResult);
            Assertions.assertTrue(tmpConvergedEpoch < tmpConfiguration.maximumNumberOfEpochs());
            // the supplier returns true from the query at the end of the converging epoch on
            AtomicInteger tmpCalls = new AtomicInteger();
            Object tmpResult = this.getClusterResult(tmpKernel, Art2aCancellationTest.VIGILANCE, false,
                    this.getSupplierTrueFromCall(tmpConvergedEpoch + 1, tmpCalls));
            Assertions.assertFalse(this.isCancelled(tmpResult));
            Assertions.assertTrue(this.isConverged(tmpResult));
            Assertions.assertEquals(tmpConvergedEpoch, this.getNumberOfEpochs(tmpResult));
            Assertions.assertEquals(this.getDigest(tmpRegularResult), this.getDigest(tmpResult));
            Assertions.assertEquals(tmpConvergedEpoch, tmpCalls.get());
            // one epoch earlier: cancelled and not converged
            if (tmpConvergedEpoch > 1) {
                Object tmpEarlierResult = this.getClusterResult(tmpKernel, Art2aCancellationTest.VIGILANCE, false,
                        this.getSupplierTrueFromCall(tmpConvergedEpoch, new AtomicInteger()));
                Assertions.assertTrue(this.isCancelled(tmpEarlierResult));
                Assertions.assertFalse(this.isConverged(tmpEarlierResult));
                Assertions.assertEquals(tmpConvergedEpoch - 1, this.getNumberOfEpochs(tmpEarlierResult));
                this.assertValidResult(tmpEarlierResult, tmpConfiguration.rows(), "earlier");
            }
        }
    }

    /**
     * Multiple vigilance parameters: without cancellation identical to the overload without supplier; with a
     * sequential calculation, the running clustering stops after its current epoch and the clusterings not yet started
     * perform one epoch; with a parallel calculation, every clustering returns a valid result, none is lost.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    void testMultipleVigilanceParameters() throws Exception {
        float[] tmpVigilances = new float[] {0.1f, 0.3f, 0.5f, 0.7f};
        Configuration tmpConfiguration = Art2aCancellationTest.NON_CONVERGING;
        int tmpMaximumNumberOfEpochs = tmpConfiguration.maximumNumberOfEpochs();
        for (boolean tmpIsEuclid : new boolean[] {false, true}) {
            Object tmpKernel = this.createKernel(tmpIsEuclid, tmpConfiguration, tmpMaximumNumberOfEpochs, true);
            for (boolean tmpIsParallelCalculation : new boolean[] {false, true}) {
                Object[] tmpRegularResults = this.getClusterResults(tmpKernel, tmpVigilances, tmpIsParallelCalculation, null);
                Object[] tmpNeverCancelledResults = this.getClusterResults(tmpKernel, tmpVigilances, tmpIsParallelCalculation, () -> false);
                Assertions.assertEquals(tmpVigilances.length, tmpNeverCancelledResults.length);
                for (int i = 0; i < tmpVigilances.length; i++) {
                    Assertions.assertEquals(tmpMaximumNumberOfEpochs, this.getNumberOfEpochs(tmpRegularResults[i]),
                            "precondition: the configuration must not converge");
                    Assertions.assertFalse(this.isCancelled(tmpNeverCancelledResults[i]));
                    Assertions.assertEquals(this.getDigest(tmpRegularResults[i]), this.getDigest(tmpNeverCancelledResults[i]));
                }
            }
            // sequential: 1 query before the start, 49 queries of the first clustering, then 10 epochs of the second one
            AtomicInteger tmpCalls = new AtomicInteger();
            int tmpCancellationCall = 1 + (tmpMaximumNumberOfEpochs - 1) + 10;
            Object[] tmpSequentialResults = this.getClusterResults(tmpKernel, tmpVigilances, false,
                    this.getSupplierTrueFromCall(tmpCancellationCall, tmpCalls));
            Assertions.assertEquals(tmpVigilances.length, tmpSequentialResults.length);
            Assertions.assertFalse(this.isCancelled(tmpSequentialResults[0]));
            Assertions.assertEquals(tmpMaximumNumberOfEpochs, this.getNumberOfEpochs(tmpSequentialResults[0]));
            Assertions.assertTrue(this.isCancelled(tmpSequentialResults[1]));
            Assertions.assertEquals(10, this.getNumberOfEpochs(tmpSequentialResults[1]));
            for (int i = 2; i < tmpVigilances.length; i++) {
                Assertions.assertTrue(this.isCancelled(tmpSequentialResults[i]));
                Assertions.assertEquals(1, this.getNumberOfEpochs(tmpSequentialResults[i]));
            }
            for (int i = 0; i < tmpVigilances.length; i++) {
                this.assertValidResult(tmpSequentialResults[i], tmpConfiguration.rows(), "sequential " + i);
                this.assertEqualsSingleCancelledClustering(tmpKernel, tmpVigilances[i], tmpSequentialResults[i]);
            }
            // parallel: cancellation after 20 queries in total, distributed over the threads of the common pool
            AtomicInteger tmpParallelCalls = new AtomicInteger();
            Object[] tmpParallelResults = this.getClusterResults(tmpKernel, tmpVigilances, true,
                    this.getSupplierTrueFromCall(20, tmpParallelCalls));
            Assertions.assertNotNull(tmpParallelResults);
            Assertions.assertEquals(tmpVigilances.length, tmpParallelResults.length);
            int tmpNumberOfCancelledResults = 0;
            for (int i = 0; i < tmpVigilances.length; i++) {
                Assertions.assertNotNull(tmpParallelResults[i]);
                this.assertValidResult(tmpParallelResults[i], tmpConfiguration.rows(), "parallel " + i);
                this.assertEqualsSingleCancelledClustering(tmpKernel, tmpVigilances[i], tmpParallelResults[i]);
                if (this.isCancelled(tmpParallelResults[i])) {
                    tmpNumberOfCancelledResults++;
                    Assertions.assertTrue(this.getNumberOfEpochs(tmpParallelResults[i]) < tmpMaximumNumberOfEpochs);
                }
            }
            // 20 queries cannot cover 4 x 49 epoch ends: every clustering is cancelled
            Assertions.assertEquals(tmpVigilances.length, tmpNumberOfCancelledResults);
        }
    }

    //<editor-fold desc="Private methods">
    /**
     * Asserts that the given result of a multiple clustering equals the result of a single clustering with the same
     * vigilance that is cancelled after the same number of epochs (or not cancelled, if the result is regular).
     *
     * @param aKernel kernel
     * @param aVigilance vigilance parameter
     * @param aResult result of the multiple clustering
     * @throws Exception if anything goes wrong
     */
    private void assertEqualsSingleCancelledClustering(Object aKernel, float aVigilance, Object aResult) throws Exception {
        Object tmpSingleResult;
        if (this.isCancelled(aResult)) {
            tmpSingleResult = this.getClusterResult(aKernel, aVigilance, false,
                    this.getSupplierTrueFromCall(this.getNumberOfEpochs(aResult) + 1, new AtomicInteger()));
        } else {
            tmpSingleResult = this.getClusterResult(aKernel, aVigilance, false, null);
        }
        Assertions.assertEquals(this.isCancelled(aResult), this.isCancelled(tmpSingleResult));
        Assertions.assertEquals(this.getDigest(tmpSingleResult), this.getDigest(aResult));
    }

    /**
     * Returns a thread-safe supplier that counts its calls and returns true from the given call on (call 1 is the
     * query before the start, call k + 1 the query at the end of epoch k).
     *
     * @param aCall first call that returns true
     * @param aCounter counter of the calls
     * @return supplier
     */
    private BooleanSupplier getSupplierTrueFromCall(int aCall, AtomicInteger aCounter) {
        return () -> aCounter.incrementAndGet() >= aCall;
    }

    /**
     * Creates a kernel for the given configuration (data matrix generated with seed 5, 20 columns, offset for contrast
     * enhancement 1.0, random seed 1).
     *
     * @param anIsEuclid true: Euclid kernel, false: cosine kernel
     * @param aConfiguration configuration
     * @param aMaximumNumberOfEpochs maximum number of epochs
     * @param anIsPreprocessing true: data preprocessing
     * @return kernel
     */
    private Object createKernel(boolean anIsEuclid, Configuration aConfiguration, int aMaximumNumberOfEpochs, boolean anIsPreprocessing) {
        float[][] tmpDataMatrix = Art2aGoldenValuesTest.createMatrix(aConfiguration.matrixType(), aConfiguration.rows(), 20, 5L);
        if (anIsEuclid) {
            return new Art2aEuclidKernel(tmpDataMatrix, aConfiguration.maximumNumberOfClusters(), aMaximumNumberOfEpochs,
                    aConfiguration.euclidConvergenceThreshold(), aConfiguration.learningParameter(), 1.0f, 1L, anIsPreprocessing);
        } else {
            return new Art2aKernel(tmpDataMatrix, aConfiguration.maximumNumberOfClusters(), aMaximumNumberOfEpochs,
                    aConfiguration.cosineConvergenceThreshold(), aConfiguration.learningParameter(), 1.0f, 1L, anIsPreprocessing);
        }
    }

    /**
     * Clusters with the given kernel.
     *
     * @param aKernel Art2aKernel or Art2aEuclidKernel
     * @param aVigilance vigilance parameter
     * @param anIsParallelRhoWinnerCalculation parallel Rho winner calculation
     * @param anIsCancelledSupplier supplier for the cancellable overload, null: overload without supplier
     * @return result
     * @throws Exception if the clustering fails
     */
    private Object getClusterResult(Object aKernel, float aVigilance, boolean anIsParallelRhoWinnerCalculation,
                                    BooleanSupplier anIsCancelledSupplier) throws Exception {
        if (aKernel instanceof Art2aEuclidKernel tmpEuclidKernel) {
            return anIsCancelledSupplier == null
                    ? tmpEuclidKernel.getClusterResult(aVigilance, anIsParallelRhoWinnerCalculation)
                    : tmpEuclidKernel.getClusterResult(aVigilance, anIsParallelRhoWinnerCalculation, anIsCancelledSupplier);
        }
        Art2aKernel tmpCosineKernel = (Art2aKernel) aKernel;
        return anIsCancelledSupplier == null
                ? tmpCosineKernel.getClusterResult(aVigilance, anIsParallelRhoWinnerCalculation)
                : tmpCosineKernel.getClusterResult(aVigilance, anIsParallelRhoWinnerCalculation, anIsCancelledSupplier);
    }

    /**
     * Clusters with several vigilance parameters with the given kernel.
     *
     * @param aKernel Art2aKernel or Art2aEuclidKernel
     * @param aVigilances vigilance parameters
     * @param anIsParallelCalculation parallel calculation
     * @param anIsCancelledSupplier supplier for the cancellable overload, null: overload without supplier
     * @return results
     */
    private Object[] getClusterResults(Object aKernel, float[] aVigilances, boolean anIsParallelCalculation,
                                       BooleanSupplier anIsCancelledSupplier) {
        if (aKernel instanceof Art2aEuclidKernel tmpEuclidKernel) {
            return anIsCancelledSupplier == null
                    ? tmpEuclidKernel.getClusterResults(aVigilances, anIsParallelCalculation)
                    : tmpEuclidKernel.getClusterResults(aVigilances, anIsParallelCalculation, anIsCancelledSupplier);
        }
        Art2aKernel tmpCosineKernel = (Art2aKernel) aKernel;
        return anIsCancelledSupplier == null
                ? tmpCosineKernel.getClusterResults(aVigilances, anIsParallelCalculation)
                : tmpCosineKernel.getClusterResults(aVigilances, anIsParallelCalculation, anIsCancelledSupplier);
    }

    /**
     * Returns the digest over all getters of the given result (see Art2aGoldenValuesTest), excluding the cancelled
     * flag.
     *
     * @param aResult Art2aResult or Art2aEuclidResult
     * @return digest
     * @throws Exception if the digest cannot be calculated
     */
    private String getDigest(Object aResult) throws Exception {
        if (aResult instanceof Art2aEuclidResult tmpEuclidResult) {
            return Art2aGoldenValuesTest.getDigest(aSink -> Art2aGoldenValuesTest.dump(tmpEuclidResult, aSink));
        }
        Art2aResult tmpCosineResult = (Art2aResult) aResult;
        return Art2aGoldenValuesTest.getDigest(aSink -> Art2aGoldenValuesTest.dump(tmpCosineResult, aSink));
    }

    /**
     * Returns the cancelled flag of the given result.
     *
     * @param aResult Art2aResult or Art2aEuclidResult
     * @return cancelled flag
     */
    private boolean isCancelled(Object aResult) {
        return aResult instanceof Art2aEuclidResult tmpEuclidResult ? tmpEuclidResult.isCancelled() : ((Art2aResult) aResult).isCancelled();
    }

    /**
     * Returns the convergence flag of the given result.
     *
     * @param aResult Art2aResult or Art2aEuclidResult
     * @return convergence flag
     */
    private boolean isConverged(Object aResult) {
        return aResult instanceof Art2aEuclidResult tmpEuclidResult ? tmpEuclidResult.isConverged() : ((Art2aResult) aResult).isConverged();
    }

    /**
     * Returns the cluster overflow flag of the given result.
     *
     * @param aResult Art2aResult or Art2aEuclidResult
     * @return cluster overflow flag
     */
    private boolean isClusterOverflow(Object aResult) {
        return aResult instanceof Art2aEuclidResult tmpEuclidResult ? tmpEuclidResult.isClusterOverflow() : ((Art2aResult) aResult).isClusterOverflow();
    }

    /**
     * Returns the number of epochs of the given result.
     *
     * @param aResult Art2aResult or Art2aEuclidResult
     * @return number of epochs
     */
    private int getNumberOfEpochs(Object aResult) {
        return aResult instanceof Art2aEuclidResult tmpEuclidResult ? tmpEuclidResult.getNumberOfEpochs() : ((Art2aResult) aResult).getNumberOfEpochs();
    }

    /**
     * Returns the indices of the data vectors with a length of zero of the given result.
     *
     * @param aResult Art2aResult or Art2aEuclidResult
     * @return indices
     */
    private int[] getZeroLengthDataVectorIndices(Object aResult) {
        return aResult instanceof Art2aEuclidResult tmpEuclidResult
                ? tmpEuclidResult.getZeroLengthDataVectorIndices()
                : ((Art2aResult) aResult).getZeroLengthDataVectorIndices();
    }

    /**
     * Asserts that the given result is a valid clustering: at least one cluster, no empty cluster, every data vector
     * either in exactly one cluster or among the zero-length data vectors, cluster sizes consistent, representatives
     * are members of their cluster, cluster vectors finite, and all getters work.
     *
     * @param aResult Art2aResult or Art2aEuclidResult
     * @param aRows number of data vectors
     * @param aContext context for the assertion messages
     */
    private void assertValidResult(Object aResult, int aRows, String aContext) {
        boolean tmpIsEuclid = aResult instanceof Art2aEuclidResult;
        Art2aEuclidResult tmpEuclidResult = tmpIsEuclid ? (Art2aEuclidResult) aResult : null;
        Art2aResult tmpCosineResult = tmpIsEuclid ? null : (Art2aResult) aResult;
        int tmpNumberOfClusters = tmpIsEuclid ? tmpEuclidResult.getNumberOfDetectedClusters() : tmpCosineResult.getNumberOfDetectedClusters();
        Assertions.assertTrue(tmpNumberOfClusters >= 1, aContext);
        boolean[] tmpIsCovered = new boolean[aRows];
        int tmpNumberOfCoveredRows = 0;
        for (int tmpIndex : this.getZeroLengthDataVectorIndices(aResult)) {
            Assertions.assertFalse(tmpIsCovered[tmpIndex], aContext);
            tmpIsCovered[tmpIndex] = true;
            tmpNumberOfCoveredRows++;
        }
        for (int i = 0; i < tmpNumberOfClusters; i++) {
            int[] tmpMembers = tmpIsEuclid ? tmpEuclidResult.getDataVectorIndicesOfCluster(i) : tmpCosineResult.getDataVectorIndicesOfCluster(i);
            int tmpSize = tmpIsEuclid ? tmpEuclidResult.getClusterSize(i) : tmpCosineResult.getClusterSize(i);
            Assertions.assertTrue(tmpMembers.length > 0, aContext + ": empty cluster " + i);
            Assertions.assertEquals(tmpMembers.length, tmpSize, aContext);
            for (int tmpMember : tmpMembers) {
                Assertions.assertFalse(tmpIsCovered[tmpMember], aContext + ": data vector in two clusters or zero-length");
                tmpIsCovered[tmpMember] = true;
                tmpNumberOfCoveredRows++;
            }
            int tmpRepresentative = tmpIsEuclid ? tmpEuclidResult.getClusterRepresentativeIndex(i) : tmpCosineResult.getClusterRepresentativeIndex(i);
            Assertions.assertTrue(Arrays.stream(tmpMembers).anyMatch(aMember -> aMember == tmpRepresentative), aContext);
            int[] tmpRepresentatives = tmpIsEuclid ? tmpEuclidResult.getClusterRepresentativeIndices(i) : tmpCosineResult.getClusterRepresentativeIndices(i);
            int[] tmpSortedRepresentatives = tmpRepresentatives.clone();
            Arrays.sort(tmpSortedRepresentatives);
            int[] tmpSortedMembers = tmpMembers.clone();
            Arrays.sort(tmpSortedMembers);
            Assertions.assertArrayEquals(tmpSortedMembers, tmpSortedRepresentatives, aContext);
            float[] tmpClusterVector = tmpIsEuclid ? tmpEuclidResult.getClusterVector(i) : tmpCosineResult.getClusterVector(i);
            float[] tmpScaledClusterVector = tmpIsEuclid ? tmpEuclidResult.getScaledClusterVector(i) : tmpCosineResult.getScaledClusterVector(i);
            for (int j = 0; j < tmpClusterVector.length; j++) {
                Assertions.assertTrue(Float.isFinite(tmpClusterVector[j]), aContext);
                Assertions.assertTrue(Float.isFinite(tmpScaledClusterVector[j]), aContext);
            }
            for (int j = 0; j < tmpNumberOfClusters; j++) {
                if (tmpIsEuclid) {
                    tmpEuclidResult.getDistanceBetweenClusters(i, j);
                } else {
                    tmpCosineResult.getAngleBetweenClusters(i, j);
                }
            }
        }
        Assertions.assertEquals(aRows, tmpNumberOfCoveredRows, aContext);
        int[] tmpRepresentativesOfClusters = tmpIsEuclid ? tmpEuclidResult.getRepresentativeIndicesOfClusters() : tmpCosineResult.getRepresentativeIndicesOfClusters();
        Assertions.assertEquals(tmpNumberOfClusters, tmpRepresentativesOfClusters.length, aContext);
        if (!tmpIsEuclid) {
            int[][] tmpTrainingAndTestIndices = tmpCosineResult.getTrainingAndTestIndices(0.7f);
            int tmpNumberOfTrainingAndTestIndices = tmpTrainingAndTestIndices[0].length
                    + (tmpTrainingAndTestIndices[1] == null ? 0 : tmpTrainingAndTestIndices[1].length);
            Assertions.assertEquals(aRows - this.getZeroLengthDataVectorIndices(aResult).length, tmpNumberOfTrainingAndTestIndices, aContext);
        }
        Assertions.assertTrue((tmpIsEuclid ? tmpEuclidResult.getVigilance() : tmpCosineResult.getVigilance()) > 0.0f, aContext);
    }
    //</editor-fold>
}
