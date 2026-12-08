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

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;

import java.util.List;
import java.util.Locale;

/**
 * Test class for the {@link SimplePatternListProperty} and its line format, with the SMARTS and the SMIRKS syntax
 * (see {@link PatternListSyntax}).
 *
 * @author Manuel Schauer
 * @version 1.0.0.0
 */
public class SimplePatternListPropertyTest {
    /**
     * Constructor setting the default locale, which is needed for the language-specific error messages.
     */
    public SimplePatternListPropertyTest() {
        Locale.setDefault(Locale.of("en", "GB"));
    }
    //
    /**
     * Tests that comments, blank lines, and surrounding whitespace are ignored and that the name is the rest of the
     * line after the first whitespace, including inner whitespace.
     */
    @Test
    public void parseEntriesTest() {
        String tmpText = String.join("\n",
                "# comment line with a SMARTS-like C(=O)O",
                "",
                "   ",
                "C(=O)[OH] carboxylic acid",
                "  [#7;!$(N=O)]   amine nitrogen   ",
                "\t# indented comment",
                "c1ccccc1",
                "[OX2H]\thydroxyl\tgroup",
                "C#N nitrile # not a comment");
        List<SimplePatternListProperty.PatternEntry> tmpEntries = SimplePatternListProperty.parseEntries(tmpText, PatternListSyntax.SMARTS);
        Assertions.assertEquals(List.of(
                new SimplePatternListProperty.PatternEntry("C(=O)[OH]", "carboxylic acid"),
                new SimplePatternListProperty.PatternEntry("[#7;!$(N=O)]", "amine nitrogen"),
                new SimplePatternListProperty.PatternEntry("c1ccccc1", ""),
                new SimplePatternListProperty.PatternEntry("[OX2H]", "hydroxyl\tgroup"),
                new SimplePatternListProperty.PatternEntry("C#N", "nitrile # not a comment")),
                tmpEntries);
        Assertions.assertEquals("carboxylic acid", tmpEntries.get(0).getLabel());
        Assertions.assertFalse(tmpEntries.get(2).hasName());
        Assertions.assertEquals("c1ccccc1", tmpEntries.get(2).getLabel());
        Assertions.assertTrue(SimplePatternListProperty.validate(tmpText, PatternListSyntax.SMARTS).isEmpty());
        Assertions.assertEquals(5, SimplePatternListProperty.countEntries(tmpText));
        //line numbers refer to the given text, starting at 1
        List<SimplePatternListProperty.ParsedLine> tmpParsedLines = SimplePatternListProperty.parseLines(tmpText, PatternListSyntax.SMARTS);
        Assertions.assertEquals(List.of(4, 5, 7, 8, 9), tmpParsedLines.stream().map(SimplePatternListProperty.ParsedLine::lineNumber).toList());
        Assertions.assertEquals("[#7;!$(N=O)]   amine nitrogen", tmpParsedLines.get(1).line());
    }
    //
    /**
     * Tests that Windows and old Mac line breaks and a UTF-8 byte order mark at the beginning are handled.
     */
    @Test
    public void lineBreaksAndByteOrderMarkTest() {
        List<SimplePatternListProperty.PatternEntry> tmpExpected = List.of(
                new SimplePatternListProperty.PatternEntry("[OH]", "hydroxyl"),
                new SimplePatternListProperty.PatternEntry("C=O", ""),
                new SimplePatternListProperty.PatternEntry("[NH2]", "amino"));
        Assertions.assertEquals(tmpExpected, SimplePatternListProperty.parseEntries("[OH] hydroxyl\r\nC=O\r\n\r\n[NH2] amino\r\n", PatternListSyntax.SMARTS));
        Assertions.assertEquals(tmpExpected, SimplePatternListProperty.parseEntries("[OH] hydroxyl\rC=O\r[NH2] amino", PatternListSyntax.SMARTS));
        Assertions.assertEquals(tmpExpected, SimplePatternListProperty.parseEntries("\uFEFF[OH] hydroxyl\nC=O\n[NH2] amino\n", PatternListSyntax.SMARTS));
        Assertions.assertEquals(3, SimplePatternListProperty.countEntries("\uFEFF[OH] hydroxyl\r\nC=O\r\n\r\n[NH2] amino\r\n"));
        //line numbers count empty lines, also with Windows line breaks
        List<SimplePatternListProperty.ParsedLine> tmpInvalidLines =
                SimplePatternListProperty.validate("C\r\n\r\nC(C broken\r\nO", PatternListSyntax.SMARTS);
        Assertions.assertEquals(1, tmpInvalidLines.size());
        Assertions.assertEquals(3, tmpInvalidLines.getFirst().lineNumber());
    }
    //
    /**
     * Tests that invalid lines are reported with line number, content, and the message of the CDK SMARTS parser, while
     * the valid lines are still parsed.
     */
    @Test
    public void invalidLinesTest() {
        String tmpText = String.join("\n",
                "C(=O)O acid",
                "C(C unclosed branch",
                "# comment",
                "[C;H2 unclosed bracket",
                "c1ccc ring not closed",
                "[OH] hydroxyl");
        List<SimplePatternListProperty.ParsedLine> tmpInvalidLines = SimplePatternListProperty.validate(tmpText, PatternListSyntax.SMARTS);
        Assertions.assertEquals(List.of(2, 4, 5), tmpInvalidLines.stream().map(SimplePatternListProperty.ParsedLine::lineNumber).toList());
        for (SimplePatternListProperty.ParsedLine tmpInvalidLine : tmpInvalidLines) {
            Assertions.assertFalse(tmpInvalidLine.isValid());
            Assertions.assertNull(tmpInvalidLine.entry());
            Assertions.assertTrue(tmpInvalidLine.errorMessage().startsWith("Invalid SMARTS pattern (CDK SMARTS parser, position"),
                    tmpInvalidLine.errorMessage());
        }
        Assertions.assertEquals("C(C unclosed branch", tmpInvalidLines.getFirst().line());
        Assertions.assertEquals(List.of(
                new SimplePatternListProperty.PatternEntry("C(=O)O", "acid"),
                new SimplePatternListProperty.PatternEntry("[OH]", "hydroxyl")),
                SimplePatternListProperty.parseEntries(tmpText, PatternListSyntax.SMARTS));
        String tmpDescription = SimplePatternListProperty.describeInvalidLines(tmpInvalidLines);
        Assertions.assertTrue(tmpDescription.startsWith("Line 2 (C(C unclosed branch): Invalid SMARTS pattern"), tmpDescription);
        Assertions.assertEquals(3, tmpDescription.lines().count());
    }
    //
    /**
     * Tests the validation of single SMARTS patterns and names.
     */
    @Test
    public void validateSmartsAndNameTest() {
        Assertions.assertNull(PatternListSyntax.SMARTS.validatePattern("[$(C(=O)[OH]),$(C(=O)[O-])]"));
        Assertions.assertNull(PatternListSyntax.SMARTS.validatePattern("[OH].[OH]"));
        Assertions.assertNull(PatternListSyntax.SMARTS.validatePattern("([OH].[OH])"));
        Assertions.assertNull(PatternListSyntax.SMARTS.validatePattern("C/C=C/C"));
        Assertions.assertEquals("SMARTS pattern is missing", PatternListSyntax.SMARTS.validatePattern(""));
        Assertions.assertEquals("SMARTS pattern must not contain whitespace", PatternListSyntax.SMARTS.validatePattern("C C"));
        Assertions.assertEquals("SMARTS pattern must not contain whitespace", PatternListSyntax.SMARTS.validatePattern("C\tC"));
        Assertions.assertNotNull(PatternListSyntax.SMARTS.validatePattern("C)"));
        Assertions.assertNotNull(PatternListSyntax.SMARTS.validatePattern("[C"));
        Assertions.assertNotNull(PatternListSyntax.SMARTS.validatePattern("[$(C]"));
        Assertions.assertEquals("Reaction SMARTS patterns ('>') are not supported",
                PatternListSyntax.SMARTS.validatePattern("[C:1][OH]>>[C:1]=O"));
        Assertions.assertNull(SimplePatternListProperty.validateName(""));
        Assertions.assertNull(SimplePatternListProperty.validateName("name with spaces, \u00e4\u00f6\u00fc and #"));
        Assertions.assertEquals("Name must not contain line breaks", SimplePatternListProperty.validateName("two\nlines"));
        Assertions.assertEquals("Name must not contain line breaks", SimplePatternListProperty.validateName("two\rlines"));
    }
    //
    /**
     * Tests that the validation does not throw for any incomplete SMARTS pattern, as it occurs while typing in the GUI;
     * the CDK SMARTS parser throws exceptions for some of them, e.g. "[".
     */
    @Test
    public void incompleteSmartsTest() {
        String[] tmpSmartsPatterns = new String[] {
                "[$([NX3H2,NX4H3+]),$([NX3H](C)(C))][CX4H]([*])[CX3](=[OX1])[OX2H,OX1-,N]",
                "[#6;R1]~1~[#6;R1]~[#6;R1]~[#6;R1]~[#6;R1]~[#6;R1]~1-&!@[C@@H](O)/C=C/[13CH3]",
                "c%10ccccc%10.([OH]).([OH])",
                "[C;!$(C=O)]-[OX2H1]>>[C:1][O:2]",
                "[NX3;H2,H1;!$(NC=O)]-[CX4@@H](-[CH3])C(=O)[O;H1,-1]"};
        Assertions.assertNotNull(PatternListSyntax.SMARTS.validatePattern("["));
        for (String tmpSmarts : tmpSmartsPatterns) {
            for (int i = 1; i <= tmpSmarts.length(); i++) {
                String tmpPrefix = tmpSmarts.substring(0, i);
                Assertions.assertDoesNotThrow(() -> PatternListSyntax.SMARTS.validatePattern(tmpPrefix), tmpPrefix);
            }
        }
        Assertions.assertTrue(SimplePatternListProperty.validate("[\n[C@\n[$(", PatternListSyntax.SMARTS).size() == 3);
    }
    //
    /**
     * Tests that the property only accepts valid text and keeps its value otherwise, and that the text created from
     * entries is parsed to the same entries.
     */
    @Test
    public void propertyTest() {
        SimplePatternListProperty tmpProperty = new SimplePatternListProperty(this, "Test property", PatternListSyntax.SMARTS);
        Assertions.assertEquals("", tmpProperty.get());
        Assertions.assertTrue(tmpProperty.getEntries().isEmpty());
        String tmpValidText = "# my patterns\nC(=O)O acid\n\n[OH]";
        tmpProperty.set(tmpValidText);
        Assertions.assertEquals(tmpValidText, tmpProperty.get());
        Assertions.assertEquals(2, tmpProperty.getEntries().size());
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpProperty.set("C(=O)O acid\nC(C"));
        Assertions.assertThrows(IllegalArgumentException.class, () -> tmpProperty.setValue("[C"));
        Assertions.assertThrows(NullPointerException.class, () -> tmpProperty.set(null));
        Assertions.assertEquals(tmpValidText, tmpProperty.get());
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> new SimplePatternListProperty(this, "Test property", "C(C", PatternListSyntax.SMARTS));
        //text created from entries
        List<SimplePatternListProperty.PatternEntry> tmpEntries = List.of(
                new SimplePatternListProperty.PatternEntry("[#6]~[#8]", "carbon oxygen pair"),
                new SimplePatternListProperty.PatternEntry("c1ccccc1", ""));
        String tmpText = SimplePatternListProperty.toText(tmpEntries);
        Assertions.assertEquals("[#6]~[#8] carbon oxygen pair\nc1ccccc1", tmpText);
        Assertions.assertEquals(tmpEntries, SimplePatternListProperty.parseEntries(tmpText, PatternListSyntax.SMARTS));
        Assertions.assertEquals("", SimplePatternListProperty.toText(List.of()));
    }
    //
    /**
     * Tests the validation of single SMIRKS rules: valid rules, and invalid ones with the reason, including the
     * messages of the CDK parsers.
     */
    @Test
    public void validateSmirksTest() {
        String[] tmpValidRules = new String[] {
                "[C;$(C=O);!$(C(~[#7])~[#7]):1]-!@[#7;+0:2]>>[*:1]-[1*].[*:2]-[1*]",
                "[C:1][O:2]>>[C:1].[O:2]",
                "[C:1][O:2]>>[C:1][H].[O:2][H]",
                "[C:1]-[Br:2]>>[C:1]",
                "[C:1]>>[C:1]C",
                "([OH:1]).([OH:2])>>[O:1][O:2]",
                "[CH3:1][CH:2]=[CH:3][CH3:4]>>[CH3:1]/[CH:2]=[CH:3]/[CH3:4]",
                "[C:1]>[O]>[C:1]"};
        for (String tmpRule : tmpValidRules) {
            Assertions.assertNull(PatternListSyntax.SMIRKS.validatePattern(tmpRule), tmpRule);
        }
        Assertions.assertEquals("SMIRKS rule is missing", PatternListSyntax.SMIRKS.validatePattern(""));
        Assertions.assertEquals("SMIRKS rule must not contain whitespace", PatternListSyntax.SMIRKS.validatePattern("[C:1] >>[C:1]"));
        Assertions.assertEquals("Invalid SMIRKS rule (CDK SMIRKS parser): SMIRKS was not a reaction!",
                PatternListSyntax.SMIRKS.validatePattern("C(=O)O"));
        Assertions.assertEquals("Invalid SMIRKS rule (CDK SMIRKS parser): Duplicate atom map [C:1] and [C:1]",
                PatternListSyntax.SMIRKS.validatePattern("[C:1][C:1]>>[C:1]"));
        Assertions.assertEquals("SMIRKS rule has no atoms on its left side, so it cannot match a molecule",
                PatternListSyntax.SMIRKS.validatePattern(">>C"));
        Assertions.assertTrue(PatternListSyntax.SMIRKS.validatePattern("[C:1]>>[C:1").startsWith(
                "Invalid SMIRKS rule (CDK SMARTS parser, position"), PatternListSyntax.SMIRKS.validatePattern("[C:1]>>[C:1"));
        Assertions.assertTrue(PatternListSyntax.SMIRKS.validatePattern("C>CO").startsWith("Invalid SMIRKS rule"));
        //the SMARTS parser throws for "[", the SMIRKS parser for some rules with hydrogen atoms at stereocentres
        Assertions.assertTrue(PatternListSyntax.SMIRKS.validatePattern("[").startsWith("Invalid SMIRKS rule (CDK SMARTS parser failed:"),
                PatternListSyntax.SMIRKS.validatePattern("["));
        Assertions.assertTrue(PatternListSyntax.SMIRKS.validatePattern("[C@:1]([H])(F)(Cl)Br>>[C@@:1]([H])(F)(Cl)Br")
                .startsWith("Invalid SMIRKS rule (CDK SMIRKS parser): java.lang."));
        //rules are no valid SMARTS patterns and plain SMARTS patterns are no valid rules
        Assertions.assertNotNull(PatternListSyntax.SMARTS.validatePattern("[C:1][O:2]>>[C:1].[O:2]"));
        Assertions.assertNotNull(PatternListSyntax.SMIRKS.validatePattern("[C:1][O:2]"));
    }
    //
    /**
     * Tests that the validation does not throw for any incomplete SMIRKS rule, as it occurs while typing in the GUI;
     * the CDK SMARTS and SMIRKS parsers throw exceptions for some of them.
     */
    @Test
    public void incompleteSmirksTest() {
        String[] tmpRules = new String[] {
                "[C;$(C=O);!$(C(~[#7])~[#7]):1]-!@[#7;+0:2]>>[*:1]-[1*].[*:2]-[1*] amide",
                "[$([C;!$(C([#7])[#7])](=!@[O])):1]-!@[#7;+0;!D1:2]>>*[*:1].[*:2]*",
                "[C;X4:1]-!@[N;+0;X3;!$(N[#6]=,#[#7,#8,#16]);!$(N[#7,#8,#15,#16]):2]>>[*:1]-[3*].[*:2]-[3*]",
                "[C@:1]([H])(F)(Cl)Br>>[C@@:1]([H])(F)(Cl)Br",
                "[C:1]/[C:2]=[C:3]/[C:4]>>[C:1]/[C:2]=[C:3]\\[C:4]",
                "([OH:1]).([OH:2])>>[O:1][O:2]",
                "[c:1]1[c:2][c:3][c:4][c:5][c:6]1>>[C:1]1=[C:2][C:3]=[C:4][C:5]=[C:6]1",
                "[C:1](=[O:2])[OH:3]>[Na+]>[C:1](=[O:2])[O-:3]"};
        for (String tmpRule : tmpRules) {
            for (int i = 1; i <= tmpRule.length(); i++) {
                String tmpPrefix = tmpRule.substring(0, i);
                Assertions.assertDoesNotThrow(() -> SimplePatternListProperty.validate(tmpPrefix, PatternListSyntax.SMIRKS), tmpPrefix);
            }
        }
        //every line of the description of invalid lines is one line of the text, also for messages of the CDK
        List<SimplePatternListProperty.ParsedLine> tmpInvalidLines = SimplePatternListProperty.validate(
                "[\n>>C\n[C:1]>>[C:1\nCO\n[C:1][C:1]>>[C:1]\n[C@:1]([H])(F)(Cl)Br>>[C@@:1]([H])(F)(Cl)Br", PatternListSyntax.SMIRKS);
        Assertions.assertEquals(6, tmpInvalidLines.size());
        Assertions.assertEquals(6, SimplePatternListProperty.describeInvalidLines(tmpInvalidLines).lines().count());
    }
    //
    /**
     * Tests a property with the SMIRKS syntax: the line format with names and comments, and that only valid rules are
     * accepted.
     */
    @Test
    public void smirksPropertyTest() {
        SimplePatternListProperty tmpProperty = new SimplePatternListProperty(this, "Test property", PatternListSyntax.SMIRKS);
        Assertions.assertEquals(PatternListSyntax.SMIRKS, tmpProperty.getSyntax());
        String tmpText = "# RECAP amide and ester\n[C;$(C=O):1]-!@[#7;+0:2]>>[*:1].[*:2] amide bond\n\n"
                + "[C;$(C=O):1]-!@[O;D2:2]>>[*:1]-[2*].[*:2]-[2*]\tester";
        tmpProperty.set(tmpText);
        Assertions.assertEquals(List.of(
                new SimplePatternListProperty.PatternEntry("[C;$(C=O):1]-!@[#7;+0:2]>>[*:1].[*:2]", "amide bond"),
                new SimplePatternListProperty.PatternEntry("[C;$(C=O):1]-!@[O;D2:2]>>[*:1]-[2*].[*:2]-[2*]", "ester")),
                tmpProperty.getEntries());
        Assertions.assertEquals("amide bond", tmpProperty.getEntries().getFirst().getLabel());
        IllegalArgumentException tmpException = Assertions.assertThrows(IllegalArgumentException.class,
                () -> tmpProperty.set("[C:1][O:2]>>[C:1].[O:2]\nC(=O)O acid"));
        Assertions.assertTrue(tmpException.getMessage().contains("SMIRKS"), tmpException.getMessage());
        Assertions.assertTrue(tmpException.getMessage().contains("Line 2 (C(=O)O acid)"), tmpException.getMessage());
        Assertions.assertThrows(IllegalArgumentException.class,
                () -> new SimplePatternListProperty(this, "Test property", "C(=O)O", PatternListSyntax.SMIRKS));
        Assertions.assertThrows(NullPointerException.class, () -> new SimplePatternListProperty(this, "Test property", null));
        Assertions.assertEquals(tmpText, tmpProperty.get());
        Assertions.assertEquals(List.of("*.txt", "*.smirks"), PatternListSyntax.SMIRKS.getFileNamePatterns());
        Assertions.assertEquals(List.of("*.txt", "*.smarts", "*.sma"), PatternListSyntax.SMARTS.getFileNamePatterns());
    }
}
