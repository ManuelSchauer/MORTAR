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

package de.unijena.cheminf.mortar.model.util;

import de.unijena.cheminf.mortar.message.Message;

import org.openscience.cdk.CDKConstants;
import org.openscience.cdk.ReactionRole;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.isomorphism.Transform;
import org.openscience.cdk.isomorphism.matchers.QueryAtomContainer;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smarts.Smarts;
import org.openscience.cdk.smarts.SmartsPattern;
import org.openscience.cdk.smarts.SmartsResult;
import org.openscience.cdk.smirks.Smirks;

import java.util.ArrayList;
import java.util.List;
import java.util.Objects;

/**
 * Syntax of the patterns of a {@link SimplePatternListProperty}, i.e. SMARTS patterns or SMIRKS rules. A syntax defines how a single
 * pattern is validated, the language-specific texts that describe the patterns, e.g. in the error messages of the
 * validation and in the editor of a pattern list, and the file name patterns of the text files that a pattern list
 * can be imported from and exported to. The line format of a pattern list, i.e. one pattern per line, optionally
 * followed by whitespace and a name, is the same for all syntaxes.
 * <br>The texts are stored in the message properties under the keys that start with the message key prefix of the
 * syntax, see {@link #getText(String)}.
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public enum PatternListSyntax {
    /**
     * SMARTS patterns, validated with the CDK SMARTS parser. Reaction SMARTS are rejected.
     */
    SMARTS("PatternListSyntax.Smarts", List.of("*.txt", "*.smarts", "*.sma")) {
        @Override
        protected String validateSyntax(String aPattern) {
            if (aPattern.indexOf('>') >= 0) {
                //the parser accepts reaction SMARTS, whose role-specific atoms do not match molecules as expected
                return this.getText("Error.reactionSmarts");
            }
            SmartsResult tmpResult;
            try {
                //thread-safe variant of Smarts.parse(), whose error message is stored in a static variable
                tmpResult = Smarts.parseToResult(new QueryAtomContainer(SilentChemObjectBuilder.getInstance()), aPattern);
            } catch (RuntimeException anException) {
                //the parser throws instead of reporting an error for some incomplete patterns, e.g. "["
                return String.format(this.getText("Error.parserException"), anException.toString());
            }
            if (!tmpResult.ok()) {
                return String.format(this.getText("Error.invalid"), tmpResult.getPosition(), tmpResult.getMessage());
            }
            try {
                //the fragmenter compiles the patterns like this, so make sure that it works
                SmartsPattern.create(aPattern, SilentChemObjectBuilder.getInstance());
            } catch (RuntimeException anException) {
                return String.format(this.getText("Error.notCompilable"), anException.getMessage());
            }
            return null;
        }
    },
    /**
     * SMIRKS rules, i.e. reaction SMARTS with atom maps that define a transformation, validated with the CDK SMIRKS
     * parser. A rule must be a reaction with at least one reactant atom, so that it can match a molecule.
     */
    SMIRKS("PatternListSyntax.Smirks", List.of("*.txt", "*.smirks")) {
        @Override
        protected String validateSyntax(String aPattern) {
            QueryAtomContainer tmpQuery = new QueryAtomContainer(SilentChemObjectBuilder.getInstance());
            SmartsResult tmpResult;
            try {
                //the SMIRKS parser reads the rule like this, but reports no position for syntax errors
                tmpResult = Smarts.parseToResult(tmpQuery, aPattern, Smarts.FLAVOR_LOOSE);
            } catch (RuntimeException anException) {
                //the parser throws instead of reporting an error for some incomplete rules, e.g. "[C:1]>>["
                return String.format(this.getText("Error.parserException"), anException.toString());
            }
            if (!tmpResult.ok()) {
                return String.format(this.getText("Error.invalid"), tmpResult.getPosition(), tmpResult.getMessage());
            }
            Transform tmpTransform = new Transform();
            try {
                if (!Smirks.parse(tmpTransform, aPattern)) {
                    return String.format(this.getText("Error.notCompilable"),
                            PatternListSyntax.toSingleLine(tmpTransform.message(), aPattern));
                }
            } catch (RuntimeException anException) {
                //the SMIRKS parser throws for some rules, e.g. with explicit hydrogen atoms at stereocentres
                return String.format(this.getText("Error.notCompilable"), anException.toString());
            }
            for (IAtom tmpAtom : tmpQuery.atoms()) {
                if (tmpAtom.getProperty(CDKConstants.REACTION_ROLE) == ReactionRole.Reactant) {
                    return null;
                }
            }
            return this.getText("Error.noReactantAtoms");
        }
    };
    //
    //<editor-fold desc="Private final variables">
    /**
     * Prefix of the keys of the language-specific texts of this syntax in the message properties.
     */
    private final String messageKeyPrefix;

    /**
     * File name patterns of the text files offered for import and export, e.g. "*.txt".
     */
    private final List<String> fileNamePatterns;
    //</editor-fold>
    //
    //<editor-fold desc="Constructor">
    /**
     * Constructor.
     *
     * @param aMessageKeyPrefix prefix of the message keys of the texts of this syntax, without trailing "."
     * @param aFileNamePatternList file name patterns of the text files offered for import and export
     */
    PatternListSyntax(String aMessageKeyPrefix, List<String> aFileNamePatternList) {
        this.messageKeyPrefix = aMessageKeyPrefix;
        this.fileNamePatterns = aFileNamePatternList;
    }
    //</editor-fold>
    //
    //<editor-fold desc="Public methods">
    /**
     * Validates a single pattern of this syntax. The pattern must not be empty and must not contain whitespace,
     * because whitespace separates the pattern from its name in the line format of a pattern list.
     *
     * @param aPattern the pattern
     * @return null if the pattern is valid, otherwise a language-specific description of the problem, including the
     * message of the respective CDK parser if it rejects the pattern
     * @throws NullPointerException if the given pattern is null
     */
    public String validatePattern(String aPattern) throws NullPointerException {
        Objects.requireNonNull(aPattern, "Given pattern is null.");
        if (aPattern.isEmpty()) {
            return this.getText("Error.missing");
        }
        for (int i = 0; i < aPattern.length(); i++) {
            if (Character.isWhitespace(aPattern.charAt(i))) {
                return this.getText("Error.whitespace");
            }
        }
        return this.validateSyntax(aPattern);
    }

    /**
     * Returns the language-specific text of this syntax that is stored under the message key prefix of this syntax,
     * followed by "." and the given key, e.g. "Editor.title".
     *
     * @param aKey the key without the prefix of this syntax
     * @return the text
     * @throws NullPointerException if the given key is null
     */
    public String getText(String aKey) throws NullPointerException {
        Objects.requireNonNull(aKey, "Given key is null.");
        return Message.get(this.messageKeyPrefix + "." + aKey);
    }

    /**
     * Returns the file name patterns of the text files that pattern lists of this syntax are usually stored in, for
     * file choosers, e.g. "*.txt".
     *
     * @return unmodifiable list of file name patterns
     */
    public List<String> getFileNamePatterns() {
        return this.fileNamePatterns;
    }
    //</editor-fold>
    //
    //<editor-fold desc="Private static methods">
    /**
     * Turns a message of the CDK SMIRKS parser into a single line. The parser appends the rule and a line with markers
     * below the faulty part to some messages; these lines are dropped, and the remaining lines are joined.
     *
     * @param aMessage the message, may be null
     * @param aPattern the parsed rule
     * @return the message in one line, an empty string if no message is given
     */
    private static String toSingleLine(String aMessage, String aPattern) {
        if (Objects.isNull(aMessage)) {
            return "";
        }
        List<String> tmpLines = new ArrayList<>(2);
        for (String tmpLine : aMessage.split("\\R")) {
            String tmpStrippedLine = tmpLine.strip();
            if (!tmpStrippedLine.isEmpty() && !tmpStrippedLine.equals(aPattern) && !tmpStrippedLine.matches("\\^+")) {
                tmpLines.add(tmpStrippedLine);
            }
        }
        return String.join("; ", tmpLines);
    }
    //</editor-fold>
    //
    //<editor-fold desc="Protected methods">
    /**
     * Validates the syntax of a single pattern that is not empty and contains no whitespace.
     *
     * @param aPattern the pattern, not empty and without whitespace
     * @return null if the pattern is valid, otherwise a language-specific description of the problem
     */
    protected abstract String validateSyntax(String aPattern);
    //</editor-fold>
}
