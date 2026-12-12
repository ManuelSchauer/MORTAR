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

import java.util.EnumSet;
import java.util.List;
import java.util.Set;

/**
 * Contents of the export of clustering data (see {@link ClusteringDataExport}), each with the names of the files it
 * writes into the export folder. The feature contents can be delivered for the descriptors tab and for a clustering,
 * the clustering contents only for a clustering; the settings for both.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public enum ClusteringExportContent {
    //<editor-fold desc="Enum constants" defaultstate="collapsed">
    /**
     * Feature values as calculated, one row per molecule.
     */
    FEATURES_RAW(false, "features_raw.csv"),
    /**
     * Feature values after transformation, filter and imputation, with the columns that remained.
     */
    FEATURES_TRANSFORMED(false, "features_transformed.csv"),
    /**
     * One row per feature column of the raw values: statistics, transformation and whether it was used.
     */
    FEATURE_LIST(false, "feature_list.csv"),
    /**
     * One row per molecule with its cluster.
     */
    CLUSTER_ASSIGNMENT(true, "cluster_assignment.csv"),
    /**
     * One row per cluster.
     */
    CLUSTER_SUMMARY(true, "cluster_summary.csv"),
    /**
     * Descriptor profile of every cluster.
     */
    CLUSTER_PROFILES_DESCRIPTORS(true, "cluster_profiles_descriptors.csv"),
    /**
     * Fragment profile of every cluster for one fragmentation.
     */
    CLUSTER_PROFILES_FRAGMENTS(true, "cluster_profiles_fragments.csv"),
    /**
     * All resolutions the run has a result for, and the cluster of every molecule at each of them.
     */
    RESOLUTIONS(true, "resolutions.csv", "cluster_assignment_all_resolutions.csv"),
    /**
     * The molecules of the clustering as SD file.
     */
    MOLECULES_SDF(true, "molecules.sdf"),
    /**
     * Readable list of everything needed to repeat the result.
     */
    SETTINGS(false, "settings.txt");
    //</editor-fold>
    //
    //<editor-fold desc="public static final class constants" defaultstate="collapsed">
    /**
     * Contents ticked when the export dialog is opened for the first time in a session.
     */
    public static final Set<ClusteringExportContent> DEFAULT_CONTENTS = Set.copyOf(EnumSet.of(ClusteringExportContent.FEATURES_RAW,
            ClusteringExportContent.CLUSTER_ASSIGNMENT, ClusteringExportContent.CLUSTER_SUMMARY, ClusteringExportContent.SETTINGS));
    //</editor-fold>
    //
    //<editor-fold desc="private final variables" defaultstate="collapsed">
    /**
     * True if the content needs a clustering.
     */
    private final boolean isClusteringContent;
    /**
     * Names of the files the content writes.
     */
    private final List<String> fileNames;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor" defaultstate="collapsed">
    /**
     * Constructor.
     *
     * @param anIsClusteringContent true if the content needs a clustering
     * @param aFileNames names of the files the content writes
     */
    ClusteringExportContent(boolean anIsClusteringContent, String... aFileNames) {
        this.isClusteringContent = anIsClusteringContent;
        this.fileNames = List.of(aFileNames);
    }
    //</editor-fold>
    //
    //<editor-fold desc="public methods" defaultstate="collapsed">
    /**
     * Returns whether the content needs a clustering, i.e. cannot be delivered for the descriptors tab.
     *
     * @return true for the clustering contents
     */
    public boolean isClusteringContent() {
        return this.isClusteringContent;
    }
    //
    /**
     * Returns the names of the files the content writes into the export folder.
     *
     * @return unmodifiable list of file names, at least one
     */
    public List<String> getFileNames() {
        return this.fileNames;
    }
    //
    /**
     * Returns the name of the content to show beside its check box.
     *
     * @return display name
     */
    public String getDisplayName() {
        return Message.get("ClusteringExportContent." + this.name() + ".displayName");
    }
    //
    /**
     * Returns the tooltip of the check box of the content.
     *
     * @return tooltip text
     */
    public String getTooltipText() {
        return Message.get("ClusteringExportContent." + this.name() + ".tooltip");
    }
    //</editor-fold>
}
