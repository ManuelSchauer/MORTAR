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

package de.unijena.cheminf.mortar.model.io;

import de.unijena.cheminf.mortar.message.Message;
import de.unijena.cheminf.mortar.model.clustering.ClusterProfile;
import de.unijena.cheminf.mortar.model.clustering.ClusteringResult;
import de.unijena.cheminf.mortar.model.clustering.ClusteringRun;
import de.unijena.cheminf.mortar.model.clustering.DescriptorHistogram;
import de.unijena.cheminf.mortar.model.clustering.ParameterScan;
import de.unijena.cheminf.mortar.model.clustering.algorithm.IClusteringAlgorithm;
import de.unijena.cheminf.mortar.model.clustering.algorithm.ResolutionScale;
import de.unijena.cheminf.mortar.model.clustering.feature.DescriptorSource;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureColumn;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureMatrix;
import de.unijena.cheminf.mortar.model.clustering.feature.FeaturePreprocessing;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureSetup;
import de.unijena.cheminf.mortar.model.clustering.feature.FeatureTransformation;
import de.unijena.cheminf.mortar.model.clustering.feature.FragmentFingerprintSource;
import de.unijena.cheminf.mortar.model.clustering.feature.IFeatureSource;
import de.unijena.cheminf.mortar.model.clustering.feature.RemovedFeature;
import de.unijena.cheminf.mortar.model.data.FragmentDataModel;
import de.unijena.cheminf.mortar.model.data.MoleculeDataModel;
import de.unijena.cheminf.mortar.model.descriptor.Descriptor;
import de.unijena.cheminf.mortar.model.util.BasicDefinitions;
import de.unijena.cheminf.mortar.model.util.ChemUtil;
import de.unijena.cheminf.mortar.model.util.FileUtil;
import de.unijena.cheminf.mortar.model.util.IDisplayEnum;

import javafx.beans.property.Property;

import org.openscience.cdk.CDKConstants;
import org.openscience.cdk.aromaticity.Kekulization;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.io.MDLV2000Writer;
import org.openscience.cdk.io.SDFWriter;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.time.LocalDateTime;
import java.time.format.DateTimeFormatter;
import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.Comparator;
import java.util.EnumSet;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import java.util.TreeSet;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;
import java.util.function.IntFunction;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.stream.Stream;

/**
 * Export of clustering data into one new folder, without GUI: the contents of {@link ClusteringExportContent} for a
 * clustering run or for the feature matrix of the descriptors tab, see {@link Data}. Every content is built here as a
 * table (header and rows for the {@link CsvTableWriter}), as SD file or as text, so that it can be tested without GUI.
 * <p>
 * <b>Folder:</b> the export creates the folder {@value #FOLDER_NAME_PREFIX}&lt;data name&gt;_&lt;date and time&gt; in the
 * chosen folder (see {@link #createFolderName(String, LocalDateTime)}); if it exists, a counter is appended (see
 * {@link #getNonExistingFolder(Path, String)}). All files are written into a hidden temporary folder beside it, which is
 * renamed to the folder only when all files are complete; a cancelled or failed export deletes the temporary folder, so
 * it leaves nothing behind.
 * <p>
 * <b>Selected clusters:</b> the data of a run can be restricted to some of its clusters (see
 * {@link Data#withExportedClusters(Collection)}): the cluster summary and the profiles then have only the rows of these
 * clusters, and the tables of the molecules (feature values, cluster assignment, assignment at all resolutions, SD file)
 * only the molecules of these clusters, in the order of the rows; molecules that could not be clustered are left out.
 * The profiles still compare with all molecules of the clustering, the feature list and the table of the resolutions
 * still describe all molecules, and the settings file names the exported clusters.
 * <p>
 * <b>Rules of the CSV files:</b> as in the other CSV exports of the clustering (separator of the CSV separator setting,
 * numbers independent of the locale, values with all digits, shares in percent with two decimals, see
 * {@link CsvTableWriter}).
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public final class ClusteringDataExport {
    //<editor-fold desc="Record Table" defaultstate="collapsed">
    /**
     * A table of the export.
     *
     * @param header header row
     * @param rows rows of cells, may be created lazily while the table is written
     */
    public record Table(List<String> header, Iterable<? extends List<?>> rows) {
        /**
         * Constructor, checks the parameters.
         *
         * @param header header row
         * @param rows rows of cells
         * @throws NullPointerException if a parameter is null
         */
        public Table {
            Objects.requireNonNull(header, "Given header is null.");
            Objects.requireNonNull(rows, "Given rows are null.");
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="Record Data" defaultstate="collapsed">
    /**
     * The data of an export, a snapshot taken when the export is started, see {@link #ofRun} and {@link #ofDescriptors}.
     *
     * @param dataName name of the data as the export dialog shows it, e.g. the title of the clustering tab
     * @param sourceName name of the source of the data, e.g. "Molecules" or the name of a fragmentation
     * @param moleculeList molecules in the order of the rows of the feature tables; for a run the rows of the run
     * @param rawMatrix calculated feature values
     * @param preprocessing preprocessing of the run, or the current preprocessing settings for the descriptors tab
     * @param run clustering run, null for the descriptors tab
     * @param featureSetup description of the features, null if unknown
     * @param profileFragmentationName fragmentation of the fragment profiles, null if none
     * @param fragmentKeyList fragment keys (unique SMILES) per row of the run of the profile fragmentation, null for a
     *                        molecule that did not undergo it; null if there is no profile fragmentation
     * @param exportedClusterNumbers numbers (1 to n) of the clusters of the run that are exported, in ascending order;
     *                               empty for all clusters
     */
    public record Data(String dataName, String sourceName, List<MoleculeDataModel> moleculeList, FeatureMatrix rawMatrix,
                       FeaturePreprocessing preprocessing, ClusteringRun run, FeatureSetup featureSetup, String profileFragmentationName,
                       List<List<String>> fragmentKeyList, List<Integer> exportedClusterNumbers) {
        /**
         * Constructor, checks the parameters and copies the lists.
         *
         * @param dataName name of the data
         * @param sourceName name of the source
         * @param moleculeList molecules in the order of the rows of the feature tables
         * @param rawMatrix calculated feature values
         * @param preprocessing preprocessing
         * @param run clustering run, null for the descriptors tab
         * @param featureSetup description of the features, null if unknown
         * @param profileFragmentationName fragmentation of the fragment profiles, null if none
         * @param fragmentKeyList fragment keys per row of the run, null if there is no profile fragmentation
         * @param exportedClusterNumbers numbers of the exported clusters; empty for all clusters; sorted and copied
         * @throws NullPointerException if a required parameter is null
         * @throws IllegalArgumentException if the fragment keys do not have one entry per row of the run, or clusters are
         *                                  given without run or outside 1 to the number of clusters of the run
         */
        public Data {
            Objects.requireNonNull(dataName, "Given data name is null.");
            Objects.requireNonNull(sourceName, "Given source name is null.");
            moleculeList = List.copyOf(Objects.requireNonNull(moleculeList, "Given molecule list is null."));
            Objects.requireNonNull(rawMatrix, "Given raw matrix is null.");
            Objects.requireNonNull(preprocessing, "Given preprocessing is null.");
            if (fragmentKeyList != null) {
                if (run == null || fragmentKeyList.size() != run.getMolecules().size()) {
                    throw new IllegalArgumentException("The fragment keys need one entry per row of the run.");
                }
                //null entries are kept, so no List.copyOf()
                fragmentKeyList = Collections.unmodifiableList(new ArrayList<>(fragmentKeyList));
            }
            Objects.requireNonNull(exportedClusterNumbers, "Given cluster numbers are null.");
            TreeSet<Integer> tmpNumbers = new TreeSet<>(exportedClusterNumbers);
            if (!tmpNumbers.isEmpty()) {
                if (run == null) {
                    throw new IllegalArgumentException("Clusters can only be exported from a clustering.");
                }
                if (tmpNumbers.first() < 1 || tmpNumbers.last() > run.getResult().getNumberOfClusters()) {
                    throw new IllegalArgumentException("A cluster number is not a cluster of the run: " + tmpNumbers);
                }
            }
            exportedClusterNumbers = List.copyOf(tmpNumbers);
        }
        //
        /**
         * Returns a copy of this data restricted to the given clusters of the run, see the class description.
         *
         * @param aClusterNumberCollection numbers (1 to n) of the clusters to export; empty for all clusters
         * @return new data
         * @throws NullPointerException if the collection or a number is null
         * @throws IllegalArgumentException if this data has no run or a number is not a cluster of the run
         */
        public Data withExportedClusters(Collection<Integer> aClusterNumberCollection) throws NullPointerException, IllegalArgumentException {
            return new Data(this.dataName, this.sourceName, this.moleculeList, this.rawMatrix, this.preprocessing, this.run, this.featureSetup,
                    this.profileFragmentationName, this.fragmentKeyList, List.copyOf(aClusterNumberCollection));
        }
        //
        /**
         * Returns whether only some clusters of the run are exported.
         *
         * @return true if the export is restricted to the clusters of {@link #exportedClusterNumbers()}
         */
        public boolean isRestrictedToClusters() {
            return !this.exportedClusterNumbers.isEmpty();
        }
        //
        /**
         * Creates the data of a clustering run: the molecules, the raw matrix and the preprocessing of the run and, if a
         * fragmentation is given, the fragment keys of the molecules of the run for the fragment profiles (read now, so
         * that the export can run in the background).
         *
         * @param aDataName name of the data, e.g. the title of the clustering tab
         * @param aSourceName name of the source of the clustering
         * @param aRun clustering run
         * @param aFeatureSetup description of the features, null if unknown
         * @param aProfileFragmentationName fragmentation of the fragment profiles, null for none
         * @return data
         * @throws NullPointerException if a name or the run is null
         */
        public static Data ofRun(String aDataName, String aSourceName, ClusteringRun aRun, FeatureSetup aFeatureSetup,
                                 String aProfileFragmentationName) throws NullPointerException {
            Objects.requireNonNull(aRun, "Given run is null.");
            return new Data(aDataName, aSourceName, aRun.getMolecules(), aRun.getRawMatrix(), aRun.getPreprocessing(), aRun, aFeatureSetup,
                    aProfileFragmentationName, aProfileFragmentationName == null ? null
                    : ClusteringDataExport.collectFragmentKeys(aRun.getMolecules(), aProfileFragmentationName), List.of());
        }
        //
        /**
         * Creates the data of the descriptors tab: its matrix, its molecules in the order of the table and the current
         * preprocessing settings, which give the transformed values.
         *
         * @param aDataName name of the data
         * @param aFeatureMatrix matrix of the descriptors tab
         * @param aMoleculeList molecules in the order of the table, every one a row of the matrix
         * @param aPreprocessing current preprocessing settings
         * @param aFeatureSetup description of the features, null if unknown
         * @return data
         * @throws NullPointerException if a parameter other than the feature setup is null
         */
        public static Data ofDescriptors(String aDataName, FeatureMatrix aFeatureMatrix, List<MoleculeDataModel> aMoleculeList,
                                         FeaturePreprocessing aPreprocessing, FeatureSetup aFeatureSetup) throws NullPointerException {
            return new Data(aDataName, aDataName, aMoleculeList, aFeatureMatrix, aPreprocessing, null, aFeatureSetup, null, null, List.of());
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="Record Result" defaultstate="collapsed">
    /**
     * Result of an export.
     *
     * @param folder created folder
     * @param fileNames names of the written files in the order of writing
     * @param numberOfSkippedMolecules number of molecules that could not be written to the SD file
     */
    public record Result(Path folder, List<String> fileNames, int numberOfSkippedMolecules) {
        /**
         * Constructor, copies the list.
         *
         * @param folder created folder
         * @param fileNames names of the written files
         * @param numberOfSkippedMolecules number of skipped molecules
         * @throws NullPointerException if the folder or the list is null
         */
        public Result {
            Objects.requireNonNull(folder, "Given folder is null.");
            fileNames = List.copyOf(fileNames);
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="Record WrittenFolder and interface FolderWriter" defaultstate="collapsed">
    /**
     * Folder written by {@link #writeIntoNewFolder(Path, String, String, FolderWriter, BooleanSupplier)}.
     *
     * @param folder created export folder
     * @param value value returned by the writer of the files
     * @param <T> type of the value
     */
    record WrittenFolder<T>(Path folder, T value) {
    }
    //
    /**
     * Writes the files of an export into a folder, see
     * {@link #writeIntoNewFolder(Path, String, String, FolderWriter, BooleanSupplier)}.
     *
     * @param <T> type of the returned value
     */
    @FunctionalInterface
    interface FolderWriter<T> {
        /**
         * Writes the files into the given (temporary) folder.
         *
         * @param aFolder folder to write into
         * @return value of the export, e.g. the names of the written files
         * @throws IOException if a file cannot be written
         * @throws CancellationException if the export was cancelled
         */
        T write(Path aFolder) throws IOException, CancellationException;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Start of the name of the export folder.
     */
    public static final String FOLDER_NAME_PREFIX = "MORTAR_Clustering_Export_";
    //</editor-fold>
    //
    //<editor-fold desc="private static final class constants" defaultstate="collapsed">
    /**
     * Logger of this class.
     */
    private static final Logger LOGGER = Logger.getLogger(ClusteringDataExport.class.getName());
    /**
     * Format of the date in the settings file.
     */
    private static final DateTimeFormatter SETTINGS_DATE_FORMATTER = DateTimeFormatter.ofPattern("uuuu-MM-dd HH:mm:ss");
    //</editor-fold>
    //
    //<editor-fold desc="Private constructor" defaultstate="collapsed">
    /**
     * Private constructor, this class only has static methods.
     */
    private ClusteringDataExport() {
        //not instantiated
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods: folder" defaultstate="collapsed">
    /**
     * Returns the name of the export folder: {@value #FOLDER_NAME_PREFIX}, the data name and the date and time in the
     * format of MORTAR's file names (see {@link BasicDefinitions#FILENAME_TIMESTAMP_FORMAT}), separated by "_". In the
     * data name, the characters that are illegal in file names are replaced by "_", as in the other exports of MORTAR
     * (see {@link FileUtil#replaceIllegalFileNameCharacters(String, String)}), and so are runs of white space.
     *
     * @param aDataName name of the data, e.g. "Clustering - Molecules (12)"
     * @param aDateTime date and time of the export
     * @return folder name, e.g. "MORTAR_Clustering_Export_Clustering_-_Molecules_(12)_2026_12_12_14_30"
     * @throws NullPointerException if a parameter is null
     */
    public static String createFolderName(String aDataName, LocalDateTime aDateTime) throws NullPointerException {
        return ClusteringDataExport.createFolderName(ClusteringDataExport.FOLDER_NAME_PREFIX, aDataName, aDateTime);
    }
    //
    /**
     * Returns the name of an export folder with the given start, the data name and the date and time, see
     * {@link #createFolderName(String, LocalDateTime)}; used by the exports of the diverse subset and the training/test
     * split with their own starts (see {@link ClusteringSubsetExport}).
     *
     * @param aPrefix start of the folder name, e.g. {@value #FOLDER_NAME_PREFIX}
     * @param aDataName name of the data, e.g. "Clustering - Molecules (12)"
     * @param aDateTime date and time of the export
     * @return folder name
     * @throws NullPointerException if a parameter is null
     */
    public static String createFolderName(String aPrefix, String aDataName, LocalDateTime aDateTime) throws NullPointerException {
        Objects.requireNonNull(aPrefix, "Given prefix is null.");
        Objects.requireNonNull(aDataName, "Given data name is null.");
        Objects.requireNonNull(aDateTime, "Given date and time are null.");
        return aPrefix + ClusteringDataExport.toFolderNamePart(aDataName) + "_"
                + aDateTime.format(DateTimeFormatter.ofPattern(BasicDefinitions.FILENAME_TIMESTAMP_FORMAT));
    }
    //
    /**
     * Returns the folder with the given name in the given folder, or, if it exists, the name with the first counter that
     * does not exist, e.g. "name(1)", as for the other files of MORTAR (see
     * {@link FileUtil#getNonExistingFilePath(String, String)}).
     *
     * @param aParentFolder folder in which the folder is created
     * @param aFolderName name of the folder
     * @return path of a folder that does not exist
     * @throws NullPointerException if a parameter is null
     */
    public static Path getNonExistingFolder(Path aParentFolder, String aFolderName) throws NullPointerException {
        Objects.requireNonNull(aParentFolder, "Given parent folder is null.");
        Objects.requireNonNull(aFolderName, "Given folder name is null.");
        return Path.of(FileUtil.getNonExistingFilePath(aParentFolder.resolve(aFolderName).toString(), null));
    }
    //
    /**
     * Returns the given data name as part of the name of the export folder, see
     * {@link #createFolderName(String, LocalDateTime)}: the characters that are illegal in file names and runs of white
     * space replaced by "_".
     *
     * @param aDataName data name
     * @return folder name part, "_" for an empty or blank name
     * @throws NullPointerException if the name is null
     */
    public static String toFolderNamePart(String aDataName) throws NullPointerException {
        String tmpName = Objects.requireNonNull(aDataName, "Given data name is null.").strip().replaceAll("\\s+", "_");
        if (tmpName.isEmpty()) {
            return "_";
        }
        return FileUtil.replaceIllegalFileNameCharacters(tmpName, "_");
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods: availability" defaultstate="collapsed">
    /**
     * Returns why the given content cannot be delivered, e.g. as tooltip of its disabled check box.
     *
     * @param aContent content
     * @param aHasRun true if the data is a clustering run
     * @param aHasDescriptorColumns true if the raw matrix has a molecular descriptor column
     * @param aHasFragmentation true if a molecule of the run underwent a fragmentation
     * @return reason, null if the content can be delivered
     * @throws NullPointerException if the content is null
     */
    public static String getUnavailabilityReason(ClusteringExportContent aContent, boolean aHasRun, boolean aHasDescriptorColumns,
                                                 boolean aHasFragmentation) throws NullPointerException {
        Objects.requireNonNull(aContent, "Given content is null.");
        if (aContent.isClusteringContent() && !aHasRun) {
            return Message.get("ClusteringDataExport.unavailable.noClustering");
        }
        if (aContent == ClusteringExportContent.CLUSTER_PROFILES_DESCRIPTORS && !aHasDescriptorColumns) {
            return Message.get("ClusteringDataExport.unavailable.noDescriptors");
        }
        if (aContent == ClusteringExportContent.CLUSTER_PROFILES_FRAGMENTS && !aHasFragmentation) {
            return Message.get("ClusteringDataExport.unavailable.noFragmentation");
        }
        return null;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods: fragmentations" defaultstate="collapsed">
    /**
     * Returns the fragmentations of the given names that at least one of the given molecules underwent, in the given
     * order, as the profile of the histogram window offers them.
     *
     * @param aFragmentationNameList fragmentation names in the order in which they were done
     * @param aMoleculeList molecules, e.g. of a run
     * @return new list of fragmentation names
     * @throws NullPointerException if a parameter is null
     */
    public static List<String> getFragmentationNames(List<String> aFragmentationNameList, List<MoleculeDataModel> aMoleculeList)
            throws NullPointerException {
        Objects.requireNonNull(aFragmentationNameList, "Given fragmentation names are null.");
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        List<String> tmpNames = new ArrayList<>(aFragmentationNameList.size());
        for (String tmpName : aFragmentationNameList) {
            for (MoleculeDataModel tmpMolecule : aMoleculeList) {
                if (tmpMolecule.hasMoleculeUndergoneSpecificFragmentation(tmpName)) {
                    tmpNames.add(tmpName);
                    break;
                }
            }
        }
        return tmpNames;
    }
    //
    /**
     * Returns the fragmentation that is preselected for the fragment profiles, with the rule of the histogram window: the
     * fragmentation of the source of the clustering tab, otherwise the one of the fragment fingerprint of the run,
     * otherwise the most recent one; each only if it is available.
     *
     * @param anAvailableNameList available fragmentation names, the most recent one last
     * @param aSourceFragmentationName fragmentation of the source of the clustering tab, null for none
     * @param aFingerprintFragmentationName fragmentation of the fragment fingerprint of the run, null for none
     * @return fragmentation name, null if none is available
     * @throws NullPointerException if the list is null
     */
    public static String getPreselectedFragmentationName(List<String> anAvailableNameList, String aSourceFragmentationName,
                                                         String aFingerprintFragmentationName) throws NullPointerException {
        Objects.requireNonNull(anAvailableNameList, "Given fragmentation names are null.");
        if (anAvailableNameList.isEmpty()) {
            return null;
        }
        if (aSourceFragmentationName != null && anAvailableNameList.contains(aSourceFragmentationName)) {
            return aSourceFragmentationName;
        }
        if (aFingerprintFragmentationName != null && anAvailableNameList.contains(aFingerprintFragmentationName)) {
            return aFingerprintFragmentationName;
        }
        return anAvailableNameList.getLast();
    }
    //
    /**
     * Returns the unique SMILES of the fragments of every given molecule from the given fragmentation.
     *
     * @param aMoleculeList molecules
     * @param aFragmentationName fragmentation name
     * @return new list with one entry per molecule, null for a molecule that did not undergo the fragmentation
     * @throws NullPointerException if a parameter is null
     */
    public static List<List<String>> collectFragmentKeys(List<MoleculeDataModel> aMoleculeList, String aFragmentationName)
            throws NullPointerException {
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        Objects.requireNonNull(aFragmentationName, "Given fragmentation name is null.");
        List<List<String>> tmpKeyList = new ArrayList<>(aMoleculeList.size());
        for (MoleculeDataModel tmpMolecule : aMoleculeList) {
            List<FragmentDataModel> tmpFragments = tmpMolecule.hasMoleculeUndergoneSpecificFragmentation(aFragmentationName)
                    ? tmpMolecule.getFragmentsOfSpecificFragmentation(aFragmentationName) : null;
            if (tmpFragments == null) {
                tmpKeyList.add(null);
                continue;
            }
            List<String> tmpKeys = new ArrayList<>(tmpFragments.size());
            for (FragmentDataModel tmpFragment : List.copyOf(tmpFragments)) {
                tmpKeys.add(tmpFragment.getUniqueSmiles());
            }
            tmpKeyList.add(tmpKeys);
        }
        return tmpKeyList;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods: tables" defaultstate="collapsed">
    /**
     * Returns the table of the values of the given matrix, one row per molecule with its name and SMILES, as the CSV
     * export of the descriptors tab writes it (see {@link FeatureMatrixCsvTable}).
     *
     * @param aFeatureMatrix matrix
     * @param aMoleculeList molecules in the order of the rows, every one a row of the matrix
     * @return table
     * @throws NullPointerException if a parameter is null
     */
    public static Table createFeatureValuesTable(FeatureMatrix aFeatureMatrix, List<MoleculeDataModel> aMoleculeList)
            throws NullPointerException {
        FeatureMatrixCsvTable tmpTable = new FeatureMatrixCsvTable(aFeatureMatrix, aMoleculeList);
        return new Table(tmpTable.getHeader(), tmpTable.getRows());
    }
    //
    /**
     * Returns the feature list: one row per column of the raw matrix with its name, group (descriptor, fingerprint or
     * fragmentation), kind and type, the number of missing (NaN or infinite) values, the minimum, maximum, mean and
     * sample standard deviation of its finite raw values, the transformation applied to it, whether it was used or
     * removed, the reason of a removal, and for a correlated column the kept partner column and the correlation
     * coefficient. A COUNT column left untransformed because of negative values gets the transformation
     * {@link FeatureTransformation#NONE} with a note.
     *
     * @param aRawMatrix raw matrix
     * @param aPreprocessing preprocessing with the transformations
     * @param aPreparedFeatures prepared matrix, removed columns and untransformed columns of the preprocessing
     * @return table
     * @throws NullPointerException if a parameter is null
     */
    public static Table createFeatureListTable(FeatureMatrix aRawMatrix, FeaturePreprocessing aPreprocessing,
                                               FeaturePreprocessing.Result aPreparedFeatures) throws NullPointerException {
        Objects.requireNonNull(aRawMatrix, "Given raw matrix is null.");
        Objects.requireNonNull(aPreprocessing, "Given preprocessing is null.");
        Objects.requireNonNull(aPreparedFeatures, "Given prepared features are null.");
        Map<List<Object>, RemovedFeature> tmpRemovedMap = new HashMap<>();
        for (RemovedFeature tmpRemoved : aPreparedFeatures.removedFeatures()) {
            tmpRemovedMap.putIfAbsent(ClusteringDataExport.getColumnKey(tmpRemoved.column()), tmpRemoved);
        }
        Set<List<Object>> tmpUntransformedKeys = new HashSet<>();
        for (FeatureColumn tmpColumn : aPreparedFeatures.untransformedColumns()) {
            tmpUntransformedKeys.add(ClusteringDataExport.getColumnKey(tmpColumn));
        }
        Set<List<Object>> tmpUsedKeys = new HashSet<>();
        for (FeatureColumn tmpColumn : aPreparedFeatures.filteredMatrix().getColumns()) {
            tmpUsedKeys.add(ClusteringDataExport.getColumnKey(tmpColumn));
        }
        String tmpUsed = Message.get("ClusteringDataExport.featureList.used");
        String tmpRemovedText = Message.get("ClusteringDataExport.featureList.removed");
        List<List<Object>> tmpRows = new ArrayList<>(aRawMatrix.getColumnCount());
        for (int j = 0; j < aRawMatrix.getColumnCount(); j++) {
            FeatureColumn tmpColumn = aRawMatrix.getColumn(j);
            List<Object> tmpKey = ClusteringDataExport.getColumnKey(tmpColumn);
            int tmpMissingCount = 0;
            int tmpCount = 0;
            float tmpMinimum = Float.POSITIVE_INFINITY;
            float tmpMaximum = Float.NEGATIVE_INFINITY;
            double tmpSum = 0.0;
            float[] tmpValues = aRawMatrix.getColumnValues(j);
            for (float tmpValue : tmpValues) {
                if (!Float.isFinite(tmpValue)) {
                    tmpMissingCount++;
                    continue;
                }
                tmpCount++;
                tmpMinimum = Math.min(tmpMinimum, tmpValue);
                tmpMaximum = Math.max(tmpMaximum, tmpValue);
                tmpSum += tmpValue;
            }
            double tmpMean = tmpCount > 0 ? tmpSum / tmpCount : Double.NaN;
            double tmpStandardDeviation = Double.NaN;
            if (tmpCount > 1) {
                double tmpSquareSum = 0.0;
                for (float tmpValue : tmpValues) {
                    if (Float.isFinite(tmpValue)) {
                        double tmpDeviation = tmpValue - tmpMean;
                        tmpSquareSum += tmpDeviation * tmpDeviation;
                    }
                }
                tmpStandardDeviation = Math.sqrt(tmpSquareSum / (tmpCount - 1));
            }
            String tmpTransformation = ClusteringDataExport.getTransformation(tmpColumn, aPreprocessing).name();
            if (tmpUntransformedKeys.contains(tmpKey)) {
                tmpTransformation = String.format(Message.get("ClusteringDataExport.featureList.untransformed"), FeatureTransformation.NONE.name());
            }
            RemovedFeature tmpRemoved = tmpRemovedMap.get(tmpKey);
            boolean tmpIsUsed = tmpRemoved == null && tmpUsedKeys.contains(tmpKey);
            List<Object> tmpRow = new ArrayList<>(14);
            tmpRow.add(tmpColumn.name());
            tmpRow.add(tmpColumn.groupName());
            tmpRow.add(tmpColumn.kind().name());
            tmpRow.add(tmpColumn.type().name());
            tmpRow.add(tmpMissingCount);
            tmpRow.add(tmpCount > 0 ? tmpMinimum : null);
            tmpRow.add(tmpCount > 0 ? tmpMaximum : null);
            tmpRow.add(tmpMean);
            tmpRow.add(tmpStandardDeviation);
            tmpRow.add(tmpTransformation);
            tmpRow.add(tmpIsUsed ? tmpUsed : tmpRemovedText);
            tmpRow.add(tmpRemoved == null ? null : Message.get("ClusteringDataExport.removalReason." + tmpRemoved.reason().name()));
            tmpRow.add(tmpRemoved == null || tmpRemoved.partnerColumn() == null ? null : tmpRemoved.partnerColumn().name());
            tmpRow.add(tmpRemoved == null ? null : tmpRemoved.correlation());
            tmpRows.add(tmpRow);
        }
        List<String> tmpHeader = List.of(Message.get("ClusteringDataExport.featureList.feature"), Message.get("ClusteringDataExport.featureList.group"),
                Message.get("ClusteringDataExport.featureList.kind"), Message.get("ClusteringDataExport.featureList.type"),
                Message.get("ClusteringDataExport.featureList.missingValues"), Message.get("ClusteringDataExport.featureList.minimum"),
                Message.get("ClusteringDataExport.featureList.maximum"), Message.get("ClusteringDataExport.featureList.mean"),
                Message.get("ClusteringDataExport.featureList.standardDeviation"), Message.get("ClusteringDataExport.featureList.transformation"),
                Message.get("ClusteringDataExport.featureList.status"), Message.get("ClusteringDataExport.featureList.reason"),
                Message.get("ClusteringDataExport.featureList.correlatedWith"), Message.get("ClusteringDataExport.featureList.correlation"));
        return new Table(tmpHeader, tmpRows);
    }
    //
    /**
     * Returns the cluster assignment of the current result of the given run: the molecule table of the CSV export of the
     * clustering tab (see {@link ClusteringCsvTables}).
     *
     * @param aRun clustering run
     * @return table
     * @throws NullPointerException if the run is null
     */
    public static Table createClusterAssignmentTable(ClusteringRun aRun) throws NullPointerException {
        return ClusteringDataExport.createClusterAssignmentTable(aRun, List.of());
    }
    //
    /**
     * Returns the cluster assignment of the current result of the given run for the molecules of the given clusters, in
     * the order of the rows, see {@link #createClusterAssignmentTable(ClusteringRun)}.
     *
     * @param aRun clustering run
     * @param aClusterNumberCollection numbers of the clusters (1 to n); empty for all molecules
     * @return table
     * @throws NullPointerException if a parameter is null
     */
    public static Table createClusterAssignmentTable(ClusteringRun aRun, Collection<Integer> aClusterNumberCollection) throws NullPointerException {
        ClusteringCsvTables tmpTables = new ClusteringCsvTables(Objects.requireNonNull(aRun, "Given run is null.").getMolecules(), aRun.getResult());
        List<List<Object>> tmpRows = new ArrayList<>();
        for (int tmpRow : ClusteringDataExport.getExportedRows(aRun.getResult(), aClusterNumberCollection)) {
            tmpRows.add(tmpTables.getMoleculeRows().get(tmpRow));
        }
        return new Table(tmpTables.getMoleculeHeader(), tmpRows);
    }
    //
    /**
     * Returns the cluster summary of the current result of the given run: the cluster table of the CSV export of the
     * clustering tab (see {@link ClusteringCsvTables}).
     *
     * @param aRun clustering run
     * @return table
     * @throws NullPointerException if the run is null
     */
    public static Table createClusterSummaryTable(ClusteringRun aRun) throws NullPointerException {
        return ClusteringDataExport.createClusterSummaryTable(aRun, List.of());
    }
    //
    /**
     * Returns the cluster summary of the given clusters of the current result of the given run, see
     * {@link #createClusterSummaryTable(ClusteringRun)}.
     *
     * @param aRun clustering run
     * @param aClusterNumberCollection numbers of the clusters (1 to n); empty for all clusters
     * @return table
     * @throws NullPointerException if a parameter is null
     */
    public static Table createClusterSummaryTable(ClusteringRun aRun, Collection<Integer> aClusterNumberCollection) throws NullPointerException {
        ClusteringCsvTables tmpTables = new ClusteringCsvTables(Objects.requireNonNull(aRun, "Given run is null.").getMolecules(), aRun.getResult());
        List<List<Object>> tmpRows = new ArrayList<>();
        for (int tmpClusterIndex : ClusteringDataExport.getExportedClusterIndices(aRun.getResult(), aClusterNumberCollection)) {
            tmpRows.add(tmpTables.getClusterRows().get(tmpClusterIndex));
        }
        return new Table(tmpTables.getClusterHeader(), tmpRows);
    }
    //
    /**
     * Returns the descriptor profiles of all clusters of the current result of the given run in one table: for every
     * cluster in the order of the clusters, the rows of its descriptor profile as the histogram window shows them (see
     * {@link ClusterProfile#compareDescriptors(List, int[])}, molecular descriptor columns of the raw matrix, largest
     * absolute difference first), each preceded by the cluster number.
     *
     * @param aRun clustering run
     * @param anIsCancelledSupplier returns true if the export is to be cancelled; queried before every cluster
     * @return table
     * @throws NullPointerException if a parameter is null
     * @throws CancellationException if the export was cancelled
     */
    public static Table createDescriptorProfileTable(ClusteringRun aRun, BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, CancellationException {
        return ClusteringDataExport.createDescriptorProfileTable(aRun, List.of(), anIsCancelledSupplier);
    }
    //
    /**
     * Returns the descriptor profiles of the given clusters of the current result of the given run, each compared with
     * all molecules of the run, see {@link #createDescriptorProfileTable(ClusteringRun, BooleanSupplier)}.
     *
     * @param aRun clustering run
     * @param aClusterNumberCollection numbers of the clusters (1 to n); empty for all clusters
     * @param anIsCancelledSupplier returns true if the export is to be cancelled; queried before every cluster
     * @return table
     * @throws NullPointerException if a parameter is null
     * @throws CancellationException if the export was cancelled
     */
    public static Table createDescriptorProfileTable(ClusteringRun aRun, Collection<Integer> aClusterNumberCollection,
                                                     BooleanSupplier anIsCancelledSupplier) throws NullPointerException, CancellationException {
        Objects.requireNonNull(aRun, "Given run is null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        FeatureMatrix tmpMatrix = aRun.getRawMatrix();
        int[] tmpColumnIndices = DescriptorHistogram.getSelectableColumnIndices(tmpMatrix);
        List<float[]> tmpColumnValues = new ArrayList<>(tmpColumnIndices.length);
        List<String> tmpColumnNames = new ArrayList<>(tmpColumnIndices.length);
        for (int tmpIndex : tmpColumnIndices) {
            tmpColumnValues.add(tmpMatrix.getColumnValues(tmpIndex));
            tmpColumnNames.add(tmpMatrix.getColumn(tmpIndex).name());
        }
        ClusteringResult tmpResult = aRun.getResult();
        List<List<Object>> tmpRows = new ArrayList<>();
        for (int k : ClusteringDataExport.getExportedClusterIndices(tmpResult, aClusterNumberCollection)) {
            ClusteringDataExport.checkCancellation(anIsCancelledSupplier);
            List<ClusterProfile.DescriptorDifference> tmpDifferences = ClusterProfile.compareDescriptors(tmpColumnValues,
                    tmpResult.getMemberRows(k));
            for (List<Object> tmpProfileRow : ClusterProfile.getDescriptorTableRows(tmpDifferences, tmpColumnNames)) {
                tmpRows.add(ClusteringDataExport.prependCluster(k, tmpProfileRow));
            }
        }
        return new Table(ClusteringDataExport.prependClusterHeader(ClusterProfile.getDescriptorTableHeader()), tmpRows);
    }
    //
    /**
     * Returns the fragment profiles of all clusters of the current result of the given run in one table: for every
     * cluster in the order of the clusters, the rows of its fragment profile as the histogram window shows them (see
     * {@link ClusterProfile#compareFragments(List, int[])}), each preceded by the cluster number.
     *
     * @param aRun clustering run
     * @param aFragmentKeyList fragment keys per row of the run, null for a molecule that did not undergo the fragmentation
     * @param anIsCancelledSupplier returns true if the export is to be cancelled; queried before every cluster
     * @return table
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the fragment keys do not have one entry per row of the run
     * @throws CancellationException if the export was cancelled
     */
    public static Table createFragmentProfileTable(ClusteringRun aRun, List<? extends Collection<String>> aFragmentKeyList,
                                                   BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, IllegalArgumentException, CancellationException {
        return ClusteringDataExport.createFragmentProfileTable(aRun, aFragmentKeyList, List.of(), anIsCancelledSupplier);
    }
    //
    /**
     * Returns the fragment profiles of the given clusters of the current result of the given run, each compared with all
     * molecules of the run, see {@link #createFragmentProfileTable(ClusteringRun, List, BooleanSupplier)}.
     *
     * @param aRun clustering run
     * @param aFragmentKeyList fragment keys per row of the run, null for a molecule that did not undergo the fragmentation
     * @param aClusterNumberCollection numbers of the clusters (1 to n); empty for all clusters
     * @param anIsCancelledSupplier returns true if the export is to be cancelled; queried before every cluster
     * @return table
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the fragment keys do not have one entry per row of the run
     * @throws CancellationException if the export was cancelled
     */
    public static Table createFragmentProfileTable(ClusteringRun aRun, List<? extends Collection<String>> aFragmentKeyList,
                                                   Collection<Integer> aClusterNumberCollection, BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, IllegalArgumentException, CancellationException {
        Objects.requireNonNull(aRun, "Given run is null.");
        Objects.requireNonNull(aFragmentKeyList, "Given fragment key list is null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        if (aFragmentKeyList.size() != aRun.getMolecules().size()) {
            throw new IllegalArgumentException("The fragment keys need one entry per row of the run.");
        }
        ClusteringResult tmpResult = aRun.getResult();
        List<List<Object>> tmpRows = new ArrayList<>();
        for (int k : ClusteringDataExport.getExportedClusterIndices(tmpResult, aClusterNumberCollection)) {
            ClusteringDataExport.checkCancellation(anIsCancelledSupplier);
            ClusterProfile.FragmentComparison tmpComparison = ClusterProfile.compareFragments(aFragmentKeyList, tmpResult.getMemberRows(k));
            for (List<Object> tmpProfileRow : ClusterProfile.getFragmentTableRows(tmpComparison.differences())) {
                tmpRows.add(ClusteringDataExport.prependCluster(k, tmpProfileRow));
            }
        }
        return new Table(ClusteringDataExport.prependClusterHeader(ClusterProfile.getFragmentTableHeader()), tmpRows);
    }
    //
    /**
     * Returns the table of all resolutions the given run has a result for (see
     * {@link ClusteringRun#getCalculatedResults()}), in ascending order: the columns of the CSV export of the parameter
     * scan (see {@link ParameterScan#getCsvHeader(ResolutionScale)}), whether the clustering was cancelled after an epoch,
     * and whether it is the result shown in the clustering tab.
     *
     * @param aRun clustering run
     * @return table
     * @throws NullPointerException if the run is null
     */
    public static Table createResolutionsTable(ClusteringRun aRun) throws NullPointerException {
        Objects.requireNonNull(aRun, "Given run is null.");
        return ClusteringDataExport.createResolutionsTable(aRun, aRun.getCalculatedResults());
    }
    //
    /**
     * Returns the cluster of every molecule of the given run at all resolutions the run has a result for: one row per
     * molecule with its name and SMILES and one column per resolution in ascending order, headed by the parameter name
     * and the resolution (e.g. "Vigilance 0.1"), with the cluster number; an empty cell for a molecule that was not
     * clustered.
     *
     * @param aRun clustering run
     * @return table
     * @throws NullPointerException if the run is null
     */
    public static Table createAllResolutionsAssignmentTable(ClusteringRun aRun) throws NullPointerException {
        return ClusteringDataExport.createAllResolutionsAssignmentTable(aRun, List.of());
    }
    //
    /**
     * Returns the cluster at all resolutions of the molecules of the given clusters of the current result of the given
     * run, in the order of the rows, see {@link #createAllResolutionsAssignmentTable(ClusteringRun)}.
     *
     * @param aRun clustering run
     * @param aClusterNumberCollection numbers of the clusters (1 to n) of the current result; empty for all molecules
     * @return table
     * @throws NullPointerException if a parameter is null
     */
    public static Table createAllResolutionsAssignmentTable(ClusteringRun aRun, Collection<Integer> aClusterNumberCollection)
            throws NullPointerException {
        Objects.requireNonNull(aRun, "Given run is null.");
        return ClusteringDataExport.createAllResolutionsAssignmentTable(aRun, aRun.getCalculatedResults(),
                ClusteringDataExport.getExportedRows(aRun.getResult(), aClusterNumberCollection));
    }
    //
    /**
     * Returns the rows of the given result whose molecules are exported: all rows if no cluster is given, otherwise the
     * rows of the molecules of the given clusters (molecules that could not be clustered are left out).
     *
     * @param aResult clustering result
     * @param aClusterNumberCollection numbers of the clusters (1 to n); empty for all rows
     * @return row indices in ascending order
     * @throws NullPointerException if a parameter is null
     */
    public static int[] getExportedRows(ClusteringResult aResult, Collection<Integer> aClusterNumberCollection) throws NullPointerException {
        Objects.requireNonNull(aResult, "Given result is null.");
        Objects.requireNonNull(aClusterNumberCollection, "Given cluster numbers are null.");
        Set<Integer> tmpNumbers = new HashSet<>(aClusterNumberCollection);
        List<Integer> tmpRows = new ArrayList<>(aResult.getRowCount());
        for (int i = 0; i < aResult.getRowCount(); i++) {
            int tmpLabel = aResult.getLabel(i);
            if (tmpNumbers.isEmpty() || tmpLabel >= 0 && tmpNumbers.contains(ClusteringResult.toClusterNumber(tmpLabel))) {
                tmpRows.add(i);
            }
        }
        return tmpRows.stream().mapToInt(Integer::intValue).toArray();
    }
    //
    /**
     * Returns the indices of the exported clusters of the given result: all clusters if none is given.
     *
     * @param aResult clustering result
     * @param aClusterNumberCollection numbers of the clusters (1 to n); empty for all clusters; other numbers are ignored
     * @return cluster indices (0 to n-1) in ascending order
     * @throws NullPointerException if a parameter is null
     */
    public static int[] getExportedClusterIndices(ClusteringResult aResult, Collection<Integer> aClusterNumberCollection)
            throws NullPointerException {
        Objects.requireNonNull(aResult, "Given result is null.");
        Objects.requireNonNull(aClusterNumberCollection, "Given cluster numbers are null.");
        Set<Integer> tmpNumbers = new HashSet<>(aClusterNumberCollection);
        List<Integer> tmpIndices = new ArrayList<>(aResult.getNumberOfClusters());
        for (int k = 0; k < aResult.getNumberOfClusters(); k++) {
            if (tmpNumbers.isEmpty() || tmpNumbers.contains(ClusteringResult.toClusterNumber(k))) {
                tmpIndices.add(k);
            }
        }
        return tmpIndices.stream().mapToInt(Integer::intValue).toArray();
    }
    //
    /**
     * Returns the lines of the settings file, each "key: value": MORTAR version, date, data, source and number of
     * molecules, the features (choice, descriptors, fingerprints with their parameters, aromaticity model, fragment
     * fingerprint with its limits), the feature columns used and removed (if known), the preprocessing (transformations,
     * missing-value limit, correlation filter) and, for a run, the algorithm with all its settings, the resolution, the
     * number of clusters and the further numbers of the result.
     *
     * @param aData data of the export
     * @param aPreparedFeatures prepared features (for the numbers of used and removed columns), null if not known
     * @param aDateTime date and time of the export
     * @return new list of lines
     * @throws NullPointerException if the data or the date is null
     */
    public static List<String> createSettingsLines(Data aData, FeaturePreprocessing.Result aPreparedFeatures, LocalDateTime aDateTime)
            throws NullPointerException {
        Objects.requireNonNull(aData, "Given data is null.");
        Objects.requireNonNull(aDateTime, "Given date and time are null.");
        List<String> tmpLines = new ArrayList<>(48);
        ClusteringDataExport.addLine(tmpLines, "version", BasicDefinitions.MORTAR_VERSION);
        ClusteringDataExport.addLine(tmpLines, "date", aDateTime.format(ClusteringDataExport.SETTINGS_DATE_FORMATTER));
        ClusteringDataExport.addLine(tmpLines, "data", aData.dataName());
        ClusteringDataExport.addLine(tmpLines, "source", aData.sourceName());
        ClusteringDataExport.addLine(tmpLines, "molecules", aData.moleculeList().size());
        //features
        FeatureSetup tmpSetup = aData.featureSetup();
        ClusteringDataExport.addLine(tmpLines, "featureChoice", tmpSetup == null || tmpSetup.featureChoiceName() == null
                ? Message.get("ClusteringDataExport.settings.unknown") : tmpSetup.featureChoiceName());
        if (tmpSetup != null) {
            for (IFeatureSource tmpSource : tmpSetup.featureSources()) {
                ClusteringDataExport.addFeatureSourceLines(tmpLines, tmpSource);
            }
        }
        if (aData.run() != null && aData.run().getFragmentDictionaryStatistics() != null) {
            FragmentFingerprintSource.DictionaryStatistics tmpStatistics = aData.run().getFragmentDictionaryStatistics();
            ClusteringDataExport.addLine(tmpLines, "fragmentDictionary", String.format(Message.get("ClusteringDataExport.settings.fragmentDictionary.value"),
                    tmpStatistics.numberOfColumns(), tmpStatistics.numberOfFragments(), tmpStatistics.numberOfFragmentedMolecules()));
        }
        ClusteringDataExport.addLine(tmpLines, "rawColumns", aData.rawMatrix().getColumnCount());
        if (aPreparedFeatures != null) {
            ClusteringDataExport.addLine(tmpLines, "usedColumns", aPreparedFeatures.filteredMatrix().getColumnCount());
            ClusteringDataExport.addLine(tmpLines, "removedColumns", aPreparedFeatures.removedFeatures().size());
            ClusteringDataExport.addLine(tmpLines, "untransformedColumns", aPreparedFeatures.untransformedColumns().isEmpty()
                    ? Message.get("ClusteringDataExport.settings.none")
                    : String.join(", ", aPreparedFeatures.untransformedColumns().stream().map(FeatureColumn::name).toList()));
        }
        //preprocessing
        FeaturePreprocessing tmpPreprocessing = aData.preprocessing();
        ClusteringDataExport.addLine(tmpLines, "countTransformation", tmpPreprocessing.countTransformation().name());
        ClusteringDataExport.addLine(tmpLines, "continuousTransformation", tmpPreprocessing.continuousTransformation().name());
        ClusteringDataExport.addLine(tmpLines, "maximumNaNFraction", CsvTableWriter.formatNumber(tmpPreprocessing.maximumNaNFraction()));
        ClusteringDataExport.addLine(tmpLines, "correlationFilter", ParameterScan.formatFlag(tmpPreprocessing.isCorrelationFilterEnabled()));
        if (tmpPreprocessing.isCorrelationFilterEnabled()) {
            ClusteringDataExport.addLine(tmpLines, "correlationThreshold", CsvTableWriter.formatNumber(tmpPreprocessing.correlationThreshold()));
            ClusteringDataExport.addLine(tmpLines, "correlationMethod", tmpPreprocessing.correlationMethod().name());
        }
        //clustering
        ClusteringRun tmpRun = aData.run();
        if (tmpRun != null) {
            IClusteringAlgorithm tmpAlgorithm = tmpRun.getAlgorithm();
            ClusteringDataExport.addLine(tmpLines, "algorithm", tmpAlgorithm.getDisplayName());
            Map<String, String> tmpDisplayNames = tmpAlgorithm.getSettingNameToDisplayNameMap();
            for (Property<?> tmpSetting : tmpAlgorithm.settingsProperties()) {
                String tmpName = tmpDisplayNames.getOrDefault(tmpSetting.getName(), tmpSetting.getName());
                tmpLines.add(tmpName + ": " + ClusteringDataExport.formatSettingValue(tmpSetting.getValue()));
            }
            ResolutionScale tmpScale = tmpRun.getResolutionScale();
            ClusteringResult tmpResult = tmpRun.getResult();
            ClusteringDataExport.addLine(tmpLines, "resolutionParameter", tmpScale.getParameterDisplayName());
            ClusteringDataExport.addLine(tmpLines, "resolution", tmpScale.formatValue(tmpResult.getResolution()));
            ClusteringDataExport.addLine(tmpLines, "clusters", tmpResult.getNumberOfClusters());
            ClusteringDataExport.addLine(tmpLines, "unclustered", tmpResult.getNumberOfUnclusteredRows());
            ClusteringDataExport.addLine(tmpLines, "epochs", tmpResult.getNumberOfEpochs());
            ClusteringDataExport.addLine(tmpLines, "converged", ParameterScan.formatFlag(tmpResult.isConverged()));
            ClusteringDataExport.addLine(tmpLines, "cancelled", ParameterScan.formatFlag(tmpResult.isCancelled()));
            ClusteringDataExport.addLine(tmpLines, "clusterLimitReached", ParameterScan.formatFlag(tmpResult.isClusterLimitReached()));
            ClusteringDataExport.addLine(tmpLines, "exportedClusters", aData.isRestrictedToClusters()
                    ? String.format(Message.get("ClusteringDataExport.settings.exportedClusters.selected"),
                            String.join(", ", aData.exportedClusterNumbers().stream().map(String::valueOf).toList()),
                            aData.exportedClusterNumbers().size(), tmpResult.getNumberOfClusters(),
                            ClusteringDataExport.getExportedRows(tmpResult, aData.exportedClusterNumbers()).length)
                    : String.format(Message.get("ClusteringDataExport.settings.exportedClusters.all"), tmpResult.getNumberOfClusters()));
            if (aData.profileFragmentationName() != null) {
                ClusteringDataExport.addLine(tmpLines, "profileFragmentation", aData.profileFragmentationName());
            }
        }
        return tmpLines;
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods: files" defaultstate="collapsed">
    /**
     * Writes the molecules of the given result to the given SD file, as the SD file exports of MORTAR write structures:
     * 3D coordinates if the molecule has them, otherwise its 2D coordinates or generated 2D coordinates as 3D
     * coordinates with z = 0 (all coordinates 0 if the generation fails), aromatic bond types, the MDL V3000 format if
     * the setting says so, and a second attempt with a kekulized structure if the first fails. Every record has the name
     * as title and the properties name, cluster number (none for a molecule that was not clustered) and representative
     * ("yes" or "no"); the other properties of the molecule are not written. A molecule that cannot be written is
     * skipped and counted; an I/O error aborts the writing.
     *
     * @param aPath file to write; created or truncated
     * @param aMoleculeList molecules in the order of the rows of the result
     * @param aResult clustering result
     * @param anIsAlwaysV3000 true: always the MDL V3000 format
     * @param anIsCancelledSupplier returns true if the writing is to be cancelled; queried before every molecule
     * @return number of skipped molecules
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the result has another number of rows than molecules are given
     * @throws IOException if the file cannot be written
     * @throws CancellationException if the writing was cancelled; the file is incomplete then
     */
    public static int writeSdFile(Path aPath, List<MoleculeDataModel> aMoleculeList, ClusteringResult aResult, boolean anIsAlwaysV3000,
                                  BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, IllegalArgumentException, IOException, CancellationException {
        return ClusteringDataExport.writeSdFile(aPath, aMoleculeList, aResult, List.of(), anIsAlwaysV3000, anIsCancelledSupplier);
    }
    //
    /**
     * Writes the molecules of the given clusters of the given result to the given SD file, in the order of the rows,
     * see {@link #writeSdFile(Path, List, ClusteringResult, boolean, BooleanSupplier)}.
     *
     * @param aPath file to write; created or truncated
     * @param aMoleculeList molecules in the order of the rows of the result
     * @param aResult clustering result
     * @param aClusterNumberCollection numbers of the clusters (1 to n); empty for all molecules
     * @param anIsAlwaysV3000 true: always the MDL V3000 format
     * @param anIsCancelledSupplier returns true if the writing is to be cancelled; queried before every molecule
     * @return number of skipped molecules
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if the result has another number of rows than molecules are given
     * @throws IOException if the file cannot be written
     * @throws CancellationException if the writing was cancelled; the file is incomplete then
     */
    public static int writeSdFile(Path aPath, List<MoleculeDataModel> aMoleculeList, ClusteringResult aResult,
                                  Collection<Integer> aClusterNumberCollection, boolean anIsAlwaysV3000, BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, IllegalArgumentException, IOException, CancellationException {
        Objects.requireNonNull(aResult, "Given result is null.");
        return ClusteringDataExport.writeSdFile(aPath, aMoleculeList, aResult, ClusteringDataExport.getExportedRows(aResult, aClusterNumberCollection),
                null, anIsAlwaysV3000, anIsCancelledSupplier);
    }
    //</editor-fold>
    //
    //<editor-fold desc="package-private static methods" defaultstate="collapsed">
    /**
     * Writes the molecules of the given rows of the given result to the given SD file, in the given order, see
     * {@link #writeSdFile(Path, List, ClusteringResult, boolean, BooleanSupplier)}; every record gets the further
     * properties of the given function after the properties name, cluster and representative (e.g. the rank of a molecule
     * in the diverse subset).
     *
     * @param aPath file to write; created or truncated
     * @param aMoleculeList molecules in the order of the rows of the result
     * @param aResult clustering result
     * @param aRows rows to write
     * @param aFurtherPropertiesFunction returns the further properties (key and value in the order of writing) of a row;
     *                                   null for none
     * @param anIsAlwaysV3000 true: always the MDL V3000 format
     * @param anIsCancelledSupplier returns true if the writing is to be cancelled; queried before every molecule
     * @return number of skipped molecules
     * @throws NullPointerException if a parameter other than the function is null
     * @throws IllegalArgumentException if the result has another number of rows than molecules are given
     * @throws IOException if the file cannot be written
     * @throws CancellationException if the writing was cancelled; the file is incomplete then
     */
    static int writeSdFile(Path aPath, List<MoleculeDataModel> aMoleculeList, ClusteringResult aResult, int[] aRows,
                           IntFunction<Map<String, String>> aFurtherPropertiesFunction, boolean anIsAlwaysV3000,
                           BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, IllegalArgumentException, IOException, CancellationException {
        Objects.requireNonNull(aPath, "Given path is null.");
        Objects.requireNonNull(aMoleculeList, "Given molecule list is null.");
        Objects.requireNonNull(aResult, "Given result is null.");
        Objects.requireNonNull(aRows, "Given rows are null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        if (aMoleculeList.size() != aResult.getRowCount()) {
            throw new IllegalArgumentException("The result has " + aResult.getRowCount() + " rows, but " + aMoleculeList.size()
                    + " molecules are given.");
        }
        String tmpNameKey = Message.get("ClusteringCsvTables.header.name");
        String tmpClusterKey = Message.get("ClusteringCsvTables.header.cluster");
        String tmpRepresentativeKey = Message.get("ClusteringCsvTables.header.representative");
        String tmpYes = Message.get("ClusteringCsvTables.representative.yes");
        String tmpNo = Message.get("ClusteringCsvTables.representative.no");
        int tmpSkippedCount = 0;
        //note: no PrintWriter in between, it would swallow IOExceptions (e.g. disk full), as in the Exporter
        try (BufferedWriter tmpBufferedWriter = new BufferedWriter(new OutputStreamWriter(Files.newOutputStream(aPath), StandardCharsets.UTF_8));
             SDFWriter tmpSdfWriter = new SDFWriter(tmpBufferedWriter)) {
            tmpSdfWriter.setAlwaysV3000(anIsAlwaysV3000);
            try {
                tmpSdfWriter.getSetting(MDLV2000Writer.OptWriteAromaticBondTypes).setSetting("true");
            } catch (CDKException anException) {
                ClusteringDataExport.LOGGER.log(Level.WARNING, "Writing aromatic bond types not possible", anException);
            }
            for (int i : aRows) {
                ClusteringDataExport.checkCancellation(anIsCancelledSupplier);
                MoleculeDataModel tmpMolecule = Objects.requireNonNull(aMoleculeList.get(i), "A molecule is null.");
                int tmpLabel = aResult.getLabel(i);
                try {
                    IAtomContainer tmpStructure = ClusteringDataExport.createStructureForSdFile(tmpMolecule);
                    for (Object tmpKey : new ArrayList<>(tmpStructure.getProperties().keySet())) {
                        tmpStructure.removeProperty(tmpKey);
                    }
                    tmpStructure.setProperty(CDKConstants.TITLE, tmpMolecule.getName());
                    tmpStructure.setProperty(tmpNameKey, tmpMolecule.getName());
                    if (tmpLabel >= 0) {
                        tmpStructure.setProperty(tmpClusterKey, String.valueOf(ClusteringResult.toClusterNumber(tmpLabel)));
                    }
                    tmpStructure.setProperty(tmpRepresentativeKey, tmpLabel >= 0 && aResult.getRepresentativeRow(tmpLabel) == i ? tmpYes : tmpNo);
                    if (aFurtherPropertiesFunction != null) {
                        aFurtherPropertiesFunction.apply(i).forEach(tmpStructure::setProperty);
                    }
                    try {
                        tmpSdfWriter.write(tmpStructure);
                    } catch (CDKException anException) {
                        //an I/O error is not a problem of the structure, so retrying makes no sense
                        ClusteringDataExport.rethrowIfCausedByIOException(anException);
                        Kekulization.kekulize(tmpStructure);
                        tmpSdfWriter.write(tmpStructure);
                    }
                } catch (CDKException | CloneNotSupportedException | IllegalArgumentException anException) {
                    ClusteringDataExport.rethrowIfCausedByIOException(anException);
                    ClusteringDataExport.LOGGER.log(Level.WARNING, String.format("%s molecule name: %s", anException, tmpMolecule.getName()),
                            anException);
                    tmpSkippedCount++;
                }
            }
        }
        return tmpSkippedCount;
    }
    //
    /**
     * Writes the files of an export into a hidden temporary folder beside the export folder, which is renamed to the
     * export folder only when the given writer has finished (with a counter if a folder of the name exists); a cancelled
     * or failed export deletes the temporary folder, so it leaves nothing behind, see the class description.
     *
     * @param aParentFolder existing folder in which the export folder is created
     * @param aFolderName name of the export folder
     * @param aTemporaryFolderPrefix start of the name of the temporary folder
     * @param aWriter writes the files into the temporary folder and returns its value
     * @param anIsCancelledSupplier returns true if the export is to be cancelled; queried before and after the writer
     * @param <T> type of the value of the writer
     * @return created folder and the value of the writer
     * @throws NullPointerException if a parameter is null
     * @throws IOException if the folder does not exist or a file cannot be written; nothing is left behind
     * @throws CancellationException if the export was cancelled; nothing is left behind
     */
    static <T> WrittenFolder<T> writeIntoNewFolder(Path aParentFolder, String aFolderName, String aTemporaryFolderPrefix,
                                                   FolderWriter<T> aWriter, BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, IOException, CancellationException {
        Objects.requireNonNull(aParentFolder, "Given parent folder is null.");
        Objects.requireNonNull(aFolderName, "Given folder name is null.");
        Objects.requireNonNull(aTemporaryFolderPrefix, "Given prefix is null.");
        Objects.requireNonNull(aWriter, "Given writer is null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        if (!Files.isDirectory(aParentFolder)) {
            throw new NoSuchFileException(aParentFolder.toString(), null, "The folder does not exist.");
        }
        ClusteringDataExport.checkCancellation(anIsCancelledSupplier);
        Path tmpTemporaryFolder = CsvTableWriter.createTemporaryFolder(aParentFolder, "." + aTemporaryFolderPrefix);
        boolean tmpIsComplete = false;
        try {
            T tmpValue = aWriter.write(tmpTemporaryFolder);
            ClusteringDataExport.checkCancellation(anIsCancelledSupplier);
            Path tmpFolder = ClusteringDataExport.moveFolderIntoPlace(tmpTemporaryFolder, aParentFolder, aFolderName);
            tmpIsComplete = true;
            return new WrittenFolder<>(tmpFolder, tmpValue);
        } finally {
            if (!tmpIsComplete) {
                ClusteringDataExport.deleteFolder(tmpTemporaryFolder);
            }
        }
    }
    //</editor-fold>
    //
    //<editor-fold desc="public static methods: export" defaultstate="collapsed">
    /**
     * Exports the given contents of the given data into a new folder in the given folder, see the class description.
     *
     * @param aParentFolder existing folder in which the export folder is created
     * @param aFolderName name of the export folder, e.g. of {@link #createFolderName(String, LocalDateTime)}; a counter is
     *                    appended if it exists
     * @param aContentSet contents to export, at least one
     * @param aData data of the export
     * @param aSeparatorChar separator character of the CSV files
     * @param anIsAlwaysV3000 true: the SD file always in the MDL V3000 format
     * @param aDateTime date and time of the export, for the settings file
     * @param anIsCancelledSupplier returns true if the export is to be cancelled; queried before every content, every row
     *                              of a table, every cluster of a profile and every molecule of the SD file
     * @return created folder, written files and the number of molecules skipped in the SD file
     * @throws NullPointerException if a parameter is null
     * @throws IllegalArgumentException if no content is given, or a clustering content is given for data without run
     * @throws IOException if the folder does not exist or a file cannot be written; nothing is left behind
     * @throws CancellationException if the export was cancelled; nothing is left behind
     */
    public static Result export(Path aParentFolder, String aFolderName, Set<ClusteringExportContent> aContentSet, Data aData, char aSeparatorChar,
                                boolean anIsAlwaysV3000, LocalDateTime aDateTime, BooleanSupplier anIsCancelledSupplier)
            throws NullPointerException, IllegalArgumentException, IOException, CancellationException {
        Objects.requireNonNull(aParentFolder, "Given parent folder is null.");
        Objects.requireNonNull(aFolderName, "Given folder name is null.");
        Objects.requireNonNull(aContentSet, "Given contents are null.");
        Objects.requireNonNull(aData, "Given data is null.");
        Objects.requireNonNull(aDateTime, "Given date and time are null.");
        Objects.requireNonNull(anIsCancelledSupplier, "Given cancellation supplier is null.");
        if (aContentSet.isEmpty()) {
            throw new IllegalArgumentException("No content given.");
        }
        Set<ClusteringExportContent> tmpContents = EnumSet.copyOf(aContentSet);
        ClusteringRun tmpRun = aData.run();
        List<Integer> tmpClusters = aData.exportedClusterNumbers();
        for (ClusteringExportContent tmpContent : tmpContents) {
            if (tmpContent.isClusteringContent() && tmpRun == null) {
                throw new IllegalArgumentException("The content " + tmpContent + " needs a clustering.");
            }
        }
        if (tmpContents.contains(ClusteringExportContent.CLUSTER_PROFILES_FRAGMENTS) && aData.fragmentKeyList() == null) {
            throw new IllegalArgumentException("The fragment profiles need a fragmentation.");
        }
        WrittenFolder<Result> tmpWritten = ClusteringDataExport.writeIntoNewFolder(aParentFolder, aFolderName,
                ClusteringDataExport.FOLDER_NAME_PREFIX, aTemporaryFolder -> {
                    CsvTableWriter tmpWriter = new CsvTableWriter(aSeparatorChar);
                    List<String> tmpFileNames = new ArrayList<>();
                    int tmpSkippedCount = 0;
                    FeaturePreprocessing.Result tmpPreparedFeatures = null;
                    if (tmpRun != null) {
                        tmpPreparedFeatures = new FeaturePreprocessing.Result(tmpRun.getPreparedMatrix(), tmpRun.getRemovedFeatures(),
                                tmpRun.getUntransformedColumns());
                    } else if (tmpContents.contains(ClusteringExportContent.FEATURES_TRANSFORMED) || tmpContents.contains(ClusteringExportContent.FEATURE_LIST)
                            || tmpContents.contains(ClusteringExportContent.SETTINGS)) {
                        tmpPreparedFeatures = aData.preprocessing().apply(aData.rawMatrix(), anIsCancelledSupplier);
                    }
                    //the molecules of the feature tables: all, or those of the exported clusters
                    List<MoleculeDataModel> tmpFeatureMolecules = aData.moleculeList();
                    if (aData.isRestrictedToClusters()) {
                        tmpFeatureMolecules = new ArrayList<>();
                        for (int tmpRow : ClusteringDataExport.getExportedRows(tmpRun.getResult(), tmpClusters)) {
                            tmpFeatureMolecules.add(tmpRun.getMolecules().get(tmpRow));
                        }
                    }
                    for (ClusteringExportContent tmpContent : tmpContents) {
                        ClusteringDataExport.checkCancellation(anIsCancelledSupplier);
                        Path tmpFile = aTemporaryFolder.resolve(tmpContent.getFileNames().getFirst());
                        switch (tmpContent) {
                            case FEATURES_RAW -> ClusteringDataExport.writeTable(tmpWriter, tmpFile,
                                    ClusteringDataExport.createFeatureValuesTable(aData.rawMatrix(), tmpFeatureMolecules), anIsCancelledSupplier);
                            case FEATURES_TRANSFORMED -> ClusteringDataExport.writeTable(tmpWriter, tmpFile,
                                    ClusteringDataExport.createFeatureValuesTable(tmpPreparedFeatures.filteredMatrix(), tmpFeatureMolecules),
                                    anIsCancelledSupplier);
                            case FEATURE_LIST -> ClusteringDataExport.writeTable(tmpWriter, tmpFile,
                                    ClusteringDataExport.createFeatureListTable(aData.rawMatrix(), aData.preprocessing(), tmpPreparedFeatures),
                                    anIsCancelledSupplier);
                            case CLUSTER_ASSIGNMENT -> ClusteringDataExport.writeTable(tmpWriter, tmpFile,
                                    ClusteringDataExport.createClusterAssignmentTable(tmpRun, tmpClusters), anIsCancelledSupplier);
                            case CLUSTER_SUMMARY -> ClusteringDataExport.writeTable(tmpWriter, tmpFile,
                                    ClusteringDataExport.createClusterSummaryTable(tmpRun, tmpClusters), anIsCancelledSupplier);
                            case CLUSTER_PROFILES_DESCRIPTORS -> ClusteringDataExport.writeTable(tmpWriter, tmpFile,
                                    ClusteringDataExport.createDescriptorProfileTable(tmpRun, tmpClusters, anIsCancelledSupplier), anIsCancelledSupplier);
                            case CLUSTER_PROFILES_FRAGMENTS -> ClusteringDataExport.writeTable(tmpWriter, tmpFile,
                                    ClusteringDataExport.createFragmentProfileTable(tmpRun, aData.fragmentKeyList(), tmpClusters, anIsCancelledSupplier),
                                    anIsCancelledSupplier);
                            case RESOLUTIONS -> {
                                //one snapshot for both files, since a parameter scan may add results in the meantime
                                List<ClusteringResult> tmpResults = tmpRun.getCalculatedResults();
                                ClusteringDataExport.writeTable(tmpWriter, tmpFile, ClusteringDataExport.createResolutionsTable(tmpRun, tmpResults),
                                        anIsCancelledSupplier);
                                ClusteringDataExport.writeTable(tmpWriter, aTemporaryFolder.resolve(tmpContent.getFileNames().get(1)),
                                        ClusteringDataExport.createAllResolutionsAssignmentTable(tmpRun, tmpResults,
                                                ClusteringDataExport.getExportedRows(tmpRun.getResult(), tmpClusters)), anIsCancelledSupplier);
                            }
                            case MOLECULES_SDF -> tmpSkippedCount = ClusteringDataExport.writeSdFile(tmpFile, tmpRun.getMolecules(), tmpRun.getResult(),
                                    tmpClusters, anIsAlwaysV3000, anIsCancelledSupplier);
                            case SETTINGS -> ClusteringDataExport.writeLines(tmpFile,
                                    ClusteringDataExport.createSettingsLines(aData, tmpPreparedFeatures, aDateTime));
                            default -> throw new IllegalStateException("Unknown content " + tmpContent);
                        }
                        tmpFileNames.addAll(tmpContent.getFileNames());
                    }
                    return new Result(aParentFolder, tmpFileNames, tmpSkippedCount);
                }, anIsCancelledSupplier);
        return new Result(tmpWritten.folder(), tmpWritten.value().fileNames(), tmpWritten.value().numberOfSkippedMolecules());
    }
    //</editor-fold>
    //
    //<editor-fold desc="private and package-private static methods" defaultstate="collapsed">
    /**
     * Returns the table of the given results of the given run, see {@link #createResolutionsTable(ClusteringRun)}.
     *
     * @param aRun clustering run
     * @param aResultList results of the run in ascending order of the resolution
     * @return table
     */
    private static Table createResolutionsTable(ClusteringRun aRun, List<ClusteringResult> aResultList) {
        ResolutionScale tmpScale = aRun.getResolutionScale();
        List<String> tmpHeader = new ArrayList<>(ParameterScan.getCsvHeader(tmpScale));
        tmpHeader.add(Message.get("ClusteringDataExport.resolutions.cancelled"));
        tmpHeader.add(Message.get("ClusteringDataExport.resolutions.current"));
        List<List<Object>> tmpRows = new ArrayList<>();
        for (ClusteringResult tmpResult : aResultList) {
            List<Object> tmpRow = new ArrayList<>(ParameterScan.getCsvRow(tmpScale, ParameterScan.ScanEntry.of(tmpResult)));
            tmpRow.add(ParameterScan.formatFlag(tmpResult.isCancelled()));
            tmpRow.add(ParameterScan.formatFlag(tmpResult == aRun.getResult()));
            tmpRows.add(tmpRow);
        }
        return new Table(tmpHeader, tmpRows);
    }
    //
    /**
     * Returns the assignment of the given run at the given results, see
     * {@link #createAllResolutionsAssignmentTable(ClusteringRun)}.
     *
     * @param aRun clustering run
     * @param aResultList results of the run in ascending order of the resolution
     * @param aRows rows of the molecules to include, in ascending order
     * @return table
     */
    private static Table createAllResolutionsAssignmentTable(ClusteringRun aRun, List<ClusteringResult> aResultList, int[] aRows) {
        ResolutionScale tmpScale = aRun.getResolutionScale();
        List<ClusteringResult> tmpResults = aResultList;
        List<String> tmpHeader = new ArrayList<>(tmpResults.size() + 2);
        tmpHeader.add(Message.get("ClusteringCsvTables.header.name"));
        tmpHeader.add(Message.get("ClusteringCsvTables.header.smiles"));
        for (ClusteringResult tmpResult : tmpResults) {
            tmpHeader.add(tmpScale.getParameterDisplayName() + " " + tmpScale.formatValue(tmpResult.getResolution()));
        }
        List<MoleculeDataModel> tmpMolecules = aRun.getMolecules();
        List<List<Object>> tmpRows = new ArrayList<>(aRows.length);
        for (int i : aRows) {
            List<Object> tmpRow = new ArrayList<>(tmpResults.size() + 2);
            tmpRow.add(tmpMolecules.get(i).getName());
            tmpRow.add(tmpMolecules.get(i).getUniqueSmiles());
            for (ClusteringResult tmpResult : tmpResults) {
                int tmpLabel = tmpResult.getLabel(i);
                tmpRow.add(tmpLabel < 0 ? null : ClusteringResult.toClusterNumber(tmpLabel));
            }
            tmpRows.add(tmpRow);
        }
        return new Table(tmpHeader, tmpRows);
    }
    //
    /**
     * Returns the key of a column that identifies it in the raw and the prepared matrix: all components except the
     * integer flag, which the prepared matrix determines anew from its values.
     *
     * @param aColumn column
     * @return key
     */
    private static List<Object> getColumnKey(FeatureColumn aColumn) {
        return List.of(aColumn.name(), aColumn.type(), aColumn.sourceId(), aColumn.groupName(), aColumn.kind());
    }
    //
    /**
     * Returns the transformation of the preprocessing for a column of the type of the given column: none for BIT
     * columns.
     *
     * @param aColumn column
     * @param aPreprocessing preprocessing
     * @return transformation
     */
    private static FeatureTransformation getTransformation(FeatureColumn aColumn, FeaturePreprocessing aPreprocessing) {
        return switch (aColumn.type()) {
            case BIT -> FeatureTransformation.NONE;
            case COUNT -> aPreprocessing.countTransformation();
            case CONTINUOUS -> aPreprocessing.continuousTransformation();
        };
    }
    //
    /**
     * Returns the given row of a profile table with the cluster number in front.
     *
     * @param aClusterIndex cluster index
     * @param aRow row of the profile
     * @return new row
     */
    private static List<Object> prependCluster(int aClusterIndex, List<Object> aRow) {
        List<Object> tmpRow = new ArrayList<>(aRow.size() + 1);
        tmpRow.add(ClusteringResult.toClusterNumber(aClusterIndex));
        tmpRow.addAll(aRow);
        return tmpRow;
    }
    //
    /**
     * Returns the given header of a profile table with the cluster column in front.
     *
     * @param aHeader header of the profile table
     * @return new header
     */
    private static List<String> prependClusterHeader(List<String> aHeader) {
        List<String> tmpHeader = new ArrayList<>(aHeader.size() + 1);
        tmpHeader.add(Message.get("ClusteringCsvTables.header.cluster"));
        tmpHeader.addAll(aHeader);
        return tmpHeader;
    }
    //
    /**
     * Adds the lines that describe the given feature source to the settings lines.
     *
     * @param aLineList lines (IS CHANGED)
     * @param aSource feature source
     */
    private static void addFeatureSourceLines(List<String> aLineList, IFeatureSource aSource) {
        switch (aSource) {
            case DescriptorSource tmpDescriptorSource -> {
                List<String> tmpDescriptors = new ArrayList<>();
                List<String> tmpFingerprints = new ArrayList<>();
                boolean tmpHasCircularFingerprint = false;
                for (Descriptor tmpDescriptor : tmpDescriptorSource.getDescriptors()) {
                    if (tmpDescriptor.isFingerprint()) {
                        tmpFingerprints.add(tmpDescriptor.getName());
                        tmpHasCircularFingerprint |= tmpDescriptor.name().startsWith("CIRCULAR_FINGERPRINTER");
                    } else {
                        tmpDescriptors.add(tmpDescriptor.getName());
                    }
                }
                String tmpNone = Message.get("ClusteringDataExport.settings.none");
                ClusteringDataExport.addLine(aLineList, "descriptors", tmpDescriptors.isEmpty() ? tmpNone
                        : tmpDescriptors.size() + " (" + String.join(", ", tmpDescriptors) + ")");
                ClusteringDataExport.addLine(aLineList, "fingerprints", tmpFingerprints.isEmpty() ? tmpNone : String.join(", ", tmpFingerprints));
                if (tmpHasCircularFingerprint) {
                    ClusteringDataExport.addLine(aLineList, "circularFingerprintSize", tmpDescriptorSource.getCircularFingerprintSize());
                }
                ClusteringDataExport.addLine(aLineList, "electronDonationModel", tmpDescriptorSource.getElectronDonationModelOption().getDisplayName());
                ClusteringDataExport.addLine(aLineList, "cycleFinder", tmpDescriptorSource.getCycleFinderOption().getDisplayName());
            }
            case FragmentFingerprintSource tmpFragmentSource -> {
                FragmentFingerprintSource.Limits tmpLimits = tmpFragmentSource.getLimits();
                ClusteringDataExport.addLine(aLineList, "fragmentFingerprint", tmpFragmentSource.getFragmentationName());
                ClusteringDataExport.addLine(aLineList, "fragmentFingerprintType", tmpFragmentSource.getFeatureType().name());
                ClusteringDataExport.addLine(aLineList, "fragmentMinimumFrequency", FragmentFingerprintSource.MINIMUM_MOLECULE_FREQUENCY);
                ClusteringDataExport.addLine(aLineList, "fragmentMinimumShare", CsvTableWriter.formatNumber(tmpLimits.minimumMoleculeShare()));
                ClusteringDataExport.addLine(aLineList, "fragmentMaximumShare", CsvTableWriter.formatNumber(tmpLimits.maximumMoleculeShare()));
                ClusteringDataExport.addLine(aLineList, "fragmentMaximumNumber", tmpLimits.maximumNumberOfFragments());
                ClusteringDataExport.addLine(aLineList, "fragmentMinimumHeavyAtoms", tmpLimits.minimumNumberOfHeavyAtoms());
            }
            default -> ClusteringDataExport.addLine(aLineList, "featureSource", aSource.getDisplayName());
        }
    }
    //
    /**
     * Adds the line "key: value" with the key of the given message key suffix to the settings lines.
     *
     * @param aLineList lines (IS CHANGED)
     * @param aKeySuffix suffix of the message key "ClusteringDataExport.settings.&lt;suffix&gt;"
     * @param aValue value
     */
    private static void addLine(List<String> aLineList, String aKeySuffix, Object aValue) {
        aLineList.add(Message.get("ClusteringDataExport.settings." + aKeySuffix) + ": " + aValue);
    }
    //
    /**
     * Returns the text of the value of an algorithm setting: the display name of an option, a number with all digits,
     * otherwise the text of the value.
     *
     * @param aValue value, may be null
     * @return text
     */
    private static String formatSettingValue(Object aValue) {
        return switch (aValue) {
            case null -> "";
            case IDisplayEnum tmpOption -> tmpOption.getDisplayName();
            case Number tmpNumber -> CsvTableWriter.formatNumber(tmpNumber);
            default -> aValue.toString();
        };
    }
    //
    /**
     * Writes the given table to the given file.
     *
     * @param aWriter CSV table writer
     * @param aPath file
     * @param aTable table
     * @param anIsCancelledSupplier returns true if the writing is to be cancelled
     * @throws IOException if the file cannot be written
     * @throws CancellationException if the writing was cancelled
     */
    static void writeTable(CsvTableWriter aWriter, Path aPath, Table aTable, BooleanSupplier anIsCancelledSupplier)
            throws IOException, CancellationException {
        aWriter.write(aPath, aTable.header(), aTable.rows(), anIsCancelledSupplier);
    }
    //
    /**
     * Writes the given lines to the given file in UTF-8, each followed by the line separator of the platform.
     *
     * @param aPath file
     * @param aLineList lines
     * @throws IOException if the file cannot be written
     */
    static void writeLines(Path aPath, List<String> aLineList) throws IOException {
        try (BufferedWriter tmpWriter = new BufferedWriter(new OutputStreamWriter(Files.newOutputStream(aPath), StandardCharsets.UTF_8))) {
            for (String tmpLine : aLineList) {
                tmpWriter.write(tmpLine);
                tmpWriter.write(System.lineSeparator());
            }
        }
    }
    //
    /**
     * Returns a copy of the structure of the given molecule with coordinates for the SD file, see
     * {@link #writeSdFile(Path, List, ClusteringResult, boolean, BooleanSupplier)}.
     *
     * @param aMolecule molecule
     * @return new atom container
     * @throws CDKException if the structure cannot be created
     * @throws CloneNotSupportedException if the structure cannot be copied
     */
    private static IAtomContainer createStructureForSdFile(MoleculeDataModel aMolecule) throws CDKException, CloneNotSupportedException {
        IAtomContainer tmpStructure = aMolecule.getAtomContainer().clone();
        boolean tmpHas3DCoordinates = true;
        boolean tmpHas2DCoordinates = true;
        for (IAtom tmpAtom : tmpStructure.atoms()) {
            tmpHas3DCoordinates &= tmpAtom.getPoint3d() != null;
            tmpHas2DCoordinates &= tmpAtom.getPoint2d() != null;
        }
        if (tmpHas3DCoordinates) {
            return tmpStructure;
        }
        if (!tmpHas2DCoordinates) {
            try {
                ChemUtil.generate2DCoordinates(tmpStructure);
                tmpHas2DCoordinates = true;
            } catch (CDKException anException) {
                ClusteringDataExport.LOGGER.log(Level.WARNING, String.format("%s molecule name: %s", anException, aMolecule.getName()), anException);
            }
        }
        if (tmpHas2DCoordinates) {
            ChemUtil.generatePseudo3Dfrom2DCoordinates(tmpStructure);
        } else {
            ChemUtil.generateZero3DCoordinates(tmpStructure);
        }
        return tmpStructure;
    }
    //
    /**
     * Throws the IOException in the cause chain of the given exception, if there is one, as in the Exporter: CDK writers
     * wrap I/O errors of the underlying writer into CDKExceptions, which must abort the export.
     *
     * @param anException exception to inspect
     * @throws IOException the IOException that caused the given exception, if any
     */
    private static void rethrowIfCausedByIOException(Throwable anException) throws IOException {
        Throwable tmpCause = anException.getCause();
        while (tmpCause != null && tmpCause != anException) {
            if (tmpCause instanceof IOException tmpIOException) {
                throw tmpIOException;
            }
            tmpCause = tmpCause.getCause();
        }
    }
    //
    /**
     * Throws a {@link CancellationException} if the given supplier returns true.
     *
     * @param anIsCancelledSupplier cancellation supplier
     * @throws CancellationException if cancelled
     */
    static void checkCancellation(BooleanSupplier anIsCancelledSupplier) throws CancellationException {
        if (anIsCancelledSupplier.getAsBoolean()) {
            throw new CancellationException("Export of the clustering data cancelled.");
        }
    }
    //
    /**
     * Renames the given complete temporary folder to the given name in the given folder, with a counter if a folder of
     * this name exists (also if it was created in the meantime).
     *
     * @param aTemporaryFolder complete temporary folder
     * @param aParentFolder folder that contains it
     * @param aFolderName name of the export folder
     * @return export folder
     * @throws IOException if the folder cannot be renamed
     */
    private static Path moveFolderIntoPlace(Path aTemporaryFolder, Path aParentFolder, String aFolderName) throws IOException {
        //a few attempts in case another folder of the name is created between the check and the move
        for (int tmpAttempt = 0; ; tmpAttempt++) {
            Path tmpFolder = ClusteringDataExport.getNonExistingFolder(aParentFolder, aFolderName);
            try {
                //without REPLACE_EXISTING, the move fails if the folder exists
                return Files.move(aTemporaryFolder, tmpFolder);
            } catch (FileAlreadyExistsException anException) {
                if (tmpAttempt >= 10) {
                    throw anException;
                }
            }
        }
    }
    //
    /**
     * Deletes the given folder with its files; failures are logged, since the folder is only deleted after a cancelled
     * or failed export, whose exception is to be reported.
     *
     * @param aFolder folder
     */
    private static void deleteFolder(Path aFolder) {
        if (!Files.exists(aFolder)) {
            return;
        }
        try (Stream<Path> tmpPaths = Files.walk(aFolder)) {
            for (Path tmpPath : tmpPaths.sorted(Comparator.reverseOrder()).toList()) {
                Files.deleteIfExists(tmpPath);
            }
        } catch (IOException anException) {
            ClusteringDataExport.LOGGER.log(Level.WARNING, "Temporary folder " + aFolder + " could not be deleted.", anException);
        }
    }
    //</editor-fold>
}
