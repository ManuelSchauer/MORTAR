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

import java.io.BufferedReader;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;
import java.util.function.Consumer;

/**
 * Checks the ART-2a and ART-2a-Euclid kernels of this package against golden values that were calculated with the
 * released jar of ART2a-Clustering-for-Java 2.0.0 (the origin of the copied kernels). Every line of the resource file
 * Art2aGoldenValues.txt describes one clustering (kernel, generated data matrix, vigilance, kernel parameters) and
 * holds the number of clusters, the number of epochs, the convergence and overflow flags, the cluster label of every
 * data vector, and a SHA-256 digest over the values of all getters of the result (cluster vectors bit for bit, scaled
 * cluster vectors, member indices, sizes, representatives, angles or distances between all clusters, training and test
 * indices). The data matrices are generated with java.util.Random from fixed seeds, so the test needs no data files
 * and no library jar. Both the plain clustering method and the cancellable overload with a supplier that never
 * requests a cancellation are checked.
 *
 * @author Manuel Schauer
 */
class Art2aGoldenValuesTest {
    /**
     * Name of the resource file with the golden values (next to this class).
     */
    private static final String GOLDEN_VALUES_FILE_NAME = "Art2aGoldenValues.txt";

    /**
     * Training fractions for the training and test indices of the cosine results (as in the harness that created
     * the golden values).
     */
    private static final float[] TRAINING_FRACTIONS = new float[] {0.5f, 0.7f, 1.0f};

    /**
     * Clusters every configuration of the golden values file with the copied kernels and compares the results with
     * the golden values.
     *
     * @throws Exception if anything goes wrong
     */
    @Test
    void testCopiedKernelsReproduceRelease200() throws Exception {
        List<String> tmpLines = this.readGoldenValueLines();
        Assertions.assertTrue(tmpLines.size() >= 100, "Too few golden value lines: " + tmpLines.size());
        int tmpNumberOfCosineLines = 0;
        int tmpNumberOfEuclidLines = 0;
        for (String tmpLine : tmpLines) {
            String[] tmpParts = tmpLine.split("\\|");
            Assertions.assertEquals(7, tmpParts.length, tmpLine);
            String[] tmpConfig = tmpParts[0].split(";");
            Assertions.assertEquals(14, tmpConfig.length, tmpLine);
            boolean tmpIsEuclid = tmpConfig[0].equals("EUCLID");
            String tmpType = tmpConfig[1];
            int tmpRows = Integer.parseInt(tmpConfig[2]);
            int tmpColumns = Integer.parseInt(tmpConfig[3]);
            long tmpDataSeed = Long.parseLong(tmpConfig[4]);
            float tmpVigilance = Float.parseFloat(tmpConfig[5]);
            int tmpMaximumNumberOfClusters = Integer.parseInt(tmpConfig[6]);
            int tmpMaximumNumberOfEpochs = Integer.parseInt(tmpConfig[7]);
            float tmpConvergenceThreshold = Float.parseFloat(tmpConfig[8]);
            float tmpLearningParameter = Float.parseFloat(tmpConfig[9]);
            float tmpOffsetForContrastEnhancement = Float.parseFloat(tmpConfig[10]);
            long tmpRandomSeed = Long.parseLong(tmpConfig[11]);
            int tmpPreprocessingMode = Integer.parseInt(tmpConfig[12]);
            boolean tmpIsParallelRhoWinnerCalculation = Boolean.parseBoolean(tmpConfig[13]);
            float[][] tmpDataMatrix = Art2aGoldenValuesTest.createMatrix(tmpType, tmpRows, tmpColumns, tmpDataSeed);
            List<Object> tmpResults = new ArrayList<>(2);
            if (tmpIsEuclid) {
                tmpNumberOfEuclidLines++;
                Art2aEuclidKernel tmpKernel;
                if (tmpPreprocessingMode == 2) {
                    tmpKernel = new Art2aEuclidKernel(
                            Art2aEuclidKernel.getPreprocessedArt2aEuclidData(tmpDataMatrix, tmpOffsetForContrastEnhancement),
                            tmpMaximumNumberOfClusters,
                            tmpMaximumNumberOfEpochs,
                            tmpConvergenceThreshold,
                            tmpLearningParameter,
                            tmpRandomSeed);
                } else {
                    tmpKernel = new Art2aEuclidKernel(
                            tmpDataMatrix,
                            tmpMaximumNumberOfClusters,
                            tmpMaximumNumberOfEpochs,
                            tmpConvergenceThreshold,
                            tmpLearningParameter,
                            tmpOffsetForContrastEnhancement,
                            tmpRandomSeed,
                            tmpPreprocessingMode == 1);
                }
                tmpResults.add(tmpKernel.getClusterResult(tmpVigilance, tmpIsParallelRhoWinnerCalculation));
                tmpResults.add(tmpKernel.getClusterResult(tmpVigilance, tmpIsParallelRhoWinnerCalculation, () -> false));
            } else {
                tmpNumberOfCosineLines++;
                Art2aKernel tmpKernel;
                if (tmpPreprocessingMode == 2) {
                    tmpKernel = new Art2aKernel(
                            Art2aKernel.getPreprocessedArt2aData(tmpDataMatrix, tmpOffsetForContrastEnhancement),
                            tmpMaximumNumberOfClusters,
                            tmpMaximumNumberOfEpochs,
                            tmpConvergenceThreshold,
                            tmpLearningParameter,
                            tmpRandomSeed);
                } else {
                    tmpKernel = new Art2aKernel(
                            tmpDataMatrix,
                            tmpMaximumNumberOfClusters,
                            tmpMaximumNumberOfEpochs,
                            tmpConvergenceThreshold,
                            tmpLearningParameter,
                            tmpOffsetForContrastEnhancement,
                            tmpRandomSeed,
                            tmpPreprocessingMode == 1);
                }
                tmpResults.add(tmpKernel.getClusterResult(tmpVigilance, tmpIsParallelRhoWinnerCalculation));
                tmpResults.add(tmpKernel.getClusterResult(tmpVigilance, tmpIsParallelRhoWinnerCalculation, () -> false));
            }
            for (Object tmpResult : tmpResults) {
                String tmpActualSummary;
                String tmpActualDigest;
                if (tmpResult instanceof Art2aEuclidResult tmpEuclidResult) {
                    Assertions.assertFalse(tmpEuclidResult.isCancelled(), tmpLine);
                    tmpActualSummary = tmpEuclidResult.getNumberOfDetectedClusters() + "|" + tmpEuclidResult.getNumberOfEpochs()
                            + "|" + tmpEuclidResult.isConverged() + "|" + tmpEuclidResult.isClusterOverflow() + "|"
                            + Arrays.toString(Art2aGoldenValuesTest.getLabels(tmpEuclidResult, tmpRows)).replace(" ", "");
                    tmpActualDigest = Art2aGoldenValuesTest.getDigest(aSink -> Art2aGoldenValuesTest.dump(tmpEuclidResult, aSink));
                } else {
                    Art2aResult tmpCosineResult = (Art2aResult) tmpResult;
                    Assertions.assertFalse(tmpCosineResult.isCancelled(), tmpLine);
                    tmpActualSummary = tmpCosineResult.getNumberOfDetectedClusters() + "|" + tmpCosineResult.getNumberOfEpochs()
                            + "|" + tmpCosineResult.isConverged() + "|" + tmpCosineResult.isClusterOverflow() + "|"
                            + Arrays.toString(Art2aGoldenValuesTest.getLabels(tmpCosineResult, tmpRows)).replace(" ", "");
                    tmpActualDigest = Art2aGoldenValuesTest.getDigest(aSink -> Art2aGoldenValuesTest.dump(tmpCosineResult, aSink));
                }
                String tmpExpectedSummary = String.join("|", tmpParts[1], tmpParts[2], tmpParts[3], tmpParts[4], tmpParts[5]);
                Assertions.assertEquals(tmpExpectedSummary, tmpActualSummary, tmpParts[0]);
                Assertions.assertEquals(tmpParts[6], tmpActualDigest, tmpParts[0]);
            }
        }
        Assertions.assertTrue(tmpNumberOfCosineLines > 0);
        Assertions.assertTrue(tmpNumberOfEuclidLines > 0);
    }

    /**
     * Reads the golden value lines from the resource file, skipping comment lines (starting with '#') and empty
     * lines.
     *
     * @return golden value lines
     * @throws Exception if the file cannot be read
     */
    private List<String> readGoldenValueLines() throws Exception {
        List<String> tmpLines = new ArrayList<>(200);
        try (InputStream tmpStream = Art2aGoldenValuesTest.class.getResourceAsStream(Art2aGoldenValuesTest.GOLDEN_VALUES_FILE_NAME)) {
            Assertions.assertNotNull(tmpStream, "Missing resource " + Art2aGoldenValuesTest.GOLDEN_VALUES_FILE_NAME);
            BufferedReader tmpReader = new BufferedReader(new InputStreamReader(tmpStream, StandardCharsets.UTF_8));
            String tmpLine;
            while ((tmpLine = tmpReader.readLine()) != null) {
                if (!tmpLine.isBlank() && !tmpLine.startsWith("#")) {
                    tmpLines.add(tmpLine);
                }
            }
        }
        return tmpLines;
    }

    /**
     * Creates a data matrix of the given type from a seeded java.util.Random. Must stay identical to the generator
     * of the harness that created the golden values.
     *
     * @param aType DENSE, SPARSE01, CONSTCOLS, ZEROROWS, GAUSS or COUNTS
     * @param aRows number of rows
     * @param aColumns number of columns
     * @param aSeed seed of the random number generator
     * @return data matrix
     */
    static float[][] createMatrix(String aType, int aRows, int aColumns, long aSeed) {
        Random tmpRandom = new Random(aSeed);
        float[][] tmpMatrix = new float[aRows][aColumns];
        switch (aType) {
            case "DENSE":
                for (int i = 0; i < aRows; i++) {
                    for (int j = 0; j < aColumns; j++) {
                        tmpMatrix[i][j] = tmpRandom.nextFloat();
                    }
                }
                break;
            case "SPARSE01":
                for (int i = 0; i < aRows; i++) {
                    for (int j = 0; j < aColumns; j++) {
                        tmpMatrix[i][j] = tmpRandom.nextFloat() < 0.05f ? 1.0f : 0.0f;
                    }
                }
                break;
            case "CONSTCOLS":
                for (int i = 0; i < aRows; i++) {
                    for (int j = 0; j < aColumns; j++) {
                        tmpMatrix[i][j] = j % 3 == 0 ? 0.5f : tmpRandom.nextFloat();
                    }
                }
                break;
            case "ZEROROWS":
                for (int i = 0; i < aRows; i++) {
                    boolean tmpIsZeroRow = i % 7 == 3 || tmpRandom.nextFloat() < 0.05f;
                    for (int j = 0; j < aColumns; j++) {
                        tmpMatrix[i][j] = tmpIsZeroRow ? 0.0f : 0.01f + tmpRandom.nextFloat();
                    }
                }
                break;
            case "GAUSS":
                float[][] tmpCenters = new float[5][aColumns];
                for (int k = 0; k < 5; k++) {
                    for (int j = 0; j < aColumns; j++) {
                        tmpCenters[k][j] = tmpRandom.nextFloat();
                    }
                }
                for (int i = 0; i < aRows; i++) {
                    for (int j = 0; j < aColumns; j++) {
                        tmpMatrix[i][j] = tmpCenters[i % 5][j] + 0.05f * (float) tmpRandom.nextGaussian();
                    }
                }
                break;
            case "COUNTS":
                for (int i = 0; i < aRows; i++) {
                    for (int j = 0; j < aColumns; j++) {
                        int tmpCount = (int) (tmpRandom.nextFloat() * tmpRandom.nextFloat() * 10.0f);
                        tmpMatrix[i][j] = (float) Math.log1p(tmpCount);
                    }
                }
                break;
            default:
                throw new IllegalArgumentException("Unknown matrix type " + aType);
        }
        return tmpMatrix;
    }

    /**
     * Returns the SHA-256 digest (lower-case hex) over the lines that the given dump writes, each line followed by a
     * line feed.
     *
     * @param aDump writes the lines to the given consumer
     * @return digest
     * @throws Exception if the digest algorithm is not available
     */
    static String getDigest(Consumer<Consumer<String>> aDump) throws Exception {
        MessageDigest tmpDigest = MessageDigest.getInstance("SHA-256");
        aDump.accept(aLine -> {
            tmpDigest.update(aLine.getBytes(StandardCharsets.UTF_8));
            tmpDigest.update((byte) '\n');
        });
        StringBuilder tmpBuilder = new StringBuilder(64);
        for (byte tmpByte : tmpDigest.digest()) {
            tmpBuilder.append(String.format("%02x", tmpByte));
        }
        return tmpBuilder.toString();
    }

    /**
     * Returns the raw bits of the given vector as comma-terminated hex values.
     *
     * @param aVector vector
     * @return hex string
     */
    static String getBits(float[] aVector) {
        StringBuilder tmpBuilder = new StringBuilder(aVector.length * 9);
        for (float tmpValue : aVector) {
            tmpBuilder.append(Integer.toHexString(Float.floatToRawIntBits(tmpValue))).append(',');
        }
        return tmpBuilder.toString();
    }

    /**
     * Writes the values of all getters of a cosine result to the given sink, in the format of the harness.
     *
     * @param aResult result
     * @param aSink sink for the lines
     */
    static void dump(Art2aResult aResult, Consumer<String> aSink) {
        int tmpNumberOfClusters = aResult.getNumberOfDetectedClusters();
        aSink.accept("clusters=" + tmpNumberOfClusters);
        aSink.accept("epochs=" + aResult.getNumberOfEpochs());
        aSink.accept("converged=" + aResult.isConverged());
        aSink.accept("overflow=" + aResult.isClusterOverflow());
        aSink.accept("vigilance=" + Integer.toHexString(Float.floatToRawIntBits(aResult.getVigilance())));
        aSink.accept("zeroLength=" + Arrays.toString(aResult.getZeroLengthDataVectorIndices()));
        for (int i = 0; i < tmpNumberOfClusters; i++) {
            aSink.accept("c" + i + ".vector=" + Art2aGoldenValuesTest.getBits(aResult.getClusterVector(i)));
            aSink.accept("c" + i + ".scaled=" + Art2aGoldenValuesTest.getBits(aResult.getScaledClusterVector(i)));
            aSink.accept("c" + i + ".indices=" + Arrays.toString(aResult.getDataVectorIndicesOfCluster(i)));
            aSink.accept("c" + i + ".size=" + aResult.getClusterSize(i));
            aSink.accept("c" + i + ".rep=" + aResult.getClusterRepresentativeIndex(i));
            aSink.accept("c" + i + ".reps=" + Arrays.toString(aResult.getClusterRepresentativeIndices(i)));
        }
        StringBuilder tmpBuilder = new StringBuilder();
        for (int i = 0; i < tmpNumberOfClusters; i++) {
            tmpBuilder.setLength(0);
            for (int j = 0; j < tmpNumberOfClusters; j++) {
                tmpBuilder.append(Integer.toHexString(Float.floatToRawIntBits(aResult.getAngleBetweenClusters(i, j)))).append(',');
            }
            aSink.accept("pair" + i + "=" + tmpBuilder);
        }
        aSink.accept("repsOfClusters=" + Arrays.toString(aResult.getRepresentativeIndicesOfClusters()));
        for (float tmpFraction : Art2aGoldenValuesTest.TRAINING_FRACTIONS) {
            int[][] tmpTrainingAndTestIndices = aResult.getTrainingAndTestIndices(tmpFraction);
            aSink.accept("tt" + tmpFraction + "=" + Arrays.toString(tmpTrainingAndTestIndices[0]) + "|"
                    + (tmpTrainingAndTestIndices[1] == null ? "null" : Arrays.toString(tmpTrainingAndTestIndices[1])));
        }
    }

    /**
     * Writes the values of all getters of a Euclid result to the given sink, in the format of the harness.
     *
     * @param aResult result
     * @param aSink sink for the lines
     */
    static void dump(Art2aEuclidResult aResult, Consumer<String> aSink) {
        int tmpNumberOfClusters = aResult.getNumberOfDetectedClusters();
        aSink.accept("clusters=" + tmpNumberOfClusters);
        aSink.accept("epochs=" + aResult.getNumberOfEpochs());
        aSink.accept("converged=" + aResult.isConverged());
        aSink.accept("overflow=" + aResult.isClusterOverflow());
        aSink.accept("vigilance=" + Integer.toHexString(Float.floatToRawIntBits(aResult.getVigilance())));
        aSink.accept("zeroLength=" + Arrays.toString(aResult.getZeroLengthDataVectorIndices()));
        for (int i = 0; i < tmpNumberOfClusters; i++) {
            aSink.accept("c" + i + ".vector=" + Art2aGoldenValuesTest.getBits(aResult.getClusterVector(i)));
            aSink.accept("c" + i + ".scaled=" + Art2aGoldenValuesTest.getBits(aResult.getScaledClusterVector(i)));
            aSink.accept("c" + i + ".indices=" + Arrays.toString(aResult.getDataVectorIndicesOfCluster(i)));
            aSink.accept("c" + i + ".size=" + aResult.getClusterSize(i));
            aSink.accept("c" + i + ".rep=" + aResult.getClusterRepresentativeIndex(i));
            aSink.accept("c" + i + ".reps=" + Arrays.toString(aResult.getClusterRepresentativeIndices(i)));
        }
        StringBuilder tmpBuilder = new StringBuilder();
        for (int i = 0; i < tmpNumberOfClusters; i++) {
            tmpBuilder.setLength(0);
            for (int j = 0; j < tmpNumberOfClusters; j++) {
                tmpBuilder.append(Integer.toHexString(Float.floatToRawIntBits(aResult.getDistanceBetweenClusters(i, j)))).append(',');
            }
            aSink.accept("pair" + i + "=" + tmpBuilder);
        }
        aSink.accept("repsOfClusters=" + Arrays.toString(aResult.getRepresentativeIndicesOfClusters()));
    }

    /**
     * Returns the cluster index of every data vector (-1 for data vectors without cluster, i.e., with a length of
     * zero).
     *
     * @param aResult cosine result
     * @param aRows number of data vectors
     * @return cluster labels
     */
    static int[] getLabels(Art2aResult aResult, int aRows) {
        int[] tmpLabels = new int[aRows];
        Arrays.fill(tmpLabels, -1);
        for (int i = 0; i < aResult.getNumberOfDetectedClusters(); i++) {
            for (int tmpIndex : aResult.getDataVectorIndicesOfCluster(i)) {
                tmpLabels[tmpIndex] = i;
            }
        }
        return tmpLabels;
    }

    /**
     * Returns the cluster index of every data vector (-1 for data vectors without cluster, i.e., with a length of
     * zero).
     *
     * @param aResult Euclid result
     * @param aRows number of data vectors
     * @return cluster labels
     */
    static int[] getLabels(Art2aEuclidResult aResult, int aRows) {
        int[] tmpLabels = new int[aRows];
        Arrays.fill(tmpLabels, -1);
        for (int i = 0; i < aResult.getNumberOfDetectedClusters(); i++) {
            for (int tmpIndex : aResult.getDataVectorIndicesOfCluster(i)) {
                tmpLabels[tmpIndex] = i;
            }
        }
        return tmpLabels;
    }
}
