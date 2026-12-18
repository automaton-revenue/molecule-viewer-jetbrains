package lab.molecules.core;

import org.junit.Test;

import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.Random;
import java.util.zip.GZIPOutputStream;

import static org.junit.Assert.*;

public class MolParserTest {
    private static Structure read(String name, String text) throws IOException { return read(name, text.getBytes(StandardCharsets.UTF_8), 1000); }
    private static Structure read(String name, byte[] b, int max) throws IOException { return MolParser.parse(new ByteArrayInputStream(b), MolFormat.byName(name), max, 100, () -> false); }

    private static final String N = "ATOM      1  N   GLY A   1       1.000   2.000   3.000  1.00 20.00           N\n";
    private static final String PDB = "TITLE     A SMALL TEST\n" + N
        + "ATOM      2  CA  GLY A   1       2.450   2.000   3.000  0.50 30.00           C\n"
        + "HETATM    3 CA    CA A 101      10.000  10.000  10.000  1.00  5.00\n"
        + "HETATM    4  O   HOH A 201      20.000  10.000  10.000  1.00  5.00           O1-\n";

    @Test public void pdb() throws IOException {
        Structure s = read("a.pdb", PDB);
        assertEquals("A SMALL TEST", s.title);
        assertEquals(0, s.problemCount);
        Frame f = s.frames.get(0);
        assertEquals(4, f.atoms.size());
        assertEquals("C", f.atoms.get(1).element);
        assertEquals("Ca", f.atoms.get(2).element);
        assertEquals(-1, f.atoms.get(3).charge);
        assertEquals(1, Bonds.of(f).size());
        assertTrue(Describe.all(s, f, new Chains(s, f)).contains("Water molecules: 1"));
    }

    @Test public void pdbModelsAndFaults() throws IOException {
        Structure s = read("a.pdb", "MODEL 1\n" + N + "ENDMDL\nMODEL 2\n" + N + "ATOM      2  CA  GLY A   1       2.45\nENDMDL\n");
        assertEquals(2, s.frames.size());
        assertEquals("Model 2", s.frames.get(1).name);
        assertEquals("line 6: the line ends before the coordinates are complete", s.problems.get(0));
    }

    private static final String CIF = "data_1ABC\n_struct.title\n;A title\nin two lines\n;\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n_atom_site.auth_atom_id\n"
        + "_atom_site.auth_comp_id\n_atom_site.auth_asym_id\n_atom_site.auth_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.pdbx_PDB_model_num\n"
        + "ATOM 1 C \"C4'\" A B -5 1.0 2.0 3.0 1\nATOM 2 O 'O5' X' A B -5 1.0 2.0 4.0 1\nATOM 3 C \"C4'\" A B -5 1.0 2.0 3.5 2\n";

    @Test public void mmcif() throws IOException {
        Structure s = read("a.cif", CIF.replace("'O5' X'", "\"O5' X\""));
        assertEquals("A title in two lines", s.title);
        assertEquals(2, s.frames.size());
        Atom a = s.frames.get(0).atoms.get(0);
        assertEquals("C4'", a.name);
        assertEquals("A -5", a.residue());
        assertEquals("O5' X", s.frames.get(0).atoms.get(1).name);
    }

    @Test public void mmcifUnderThePdbName() throws IOException { assertEquals(2, read("a.pdb", CIF.replace("'O5' X'", "O5")).frames.size()); }

    @Test public void crystalWithFractionsAndUncertainty() throws IOException {
        Structure s = read("a.cif", "data_x\n_cell_length_a 10.0(1)\n_cell_length_b 10\n_cell_length_c 20\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 120\n"
            + "loop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nCl1 0.5 0.0 0.25(3)\nBr1 0 0.5 0\n");
        Atom a = s.frames.get(0).atoms.get(0), b = s.frames.get(0).atoms.get(1);
        assertEquals("Cl", a.element);
        assertEquals("Br", b.element);
        assertEquals(5, a.x, 1e-4);
        assertEquals(5, a.z, 1e-4);
        assertEquals(-2.5, b.x, 1e-4);
        assertEquals(4.3301, b.y, 1e-3);
    }

    @Test public void molAndSdfFaults() throws IOException {
        Structure s = read("a.sdf", "\n\n\n  2  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0\n    1.2000    0.0000    0.0000 O   0  5\n  1  9  2  0\nM  CHG  1   1   1\nM  END\n>  <id>  (1)\n7\n8\n\n$$$$\n");
        assertEquals(1, s.frames.size());
        assertEquals("7\n8", s.frames.get(0).props.get("id"));
        assertEquals("line 7: a bond names an atom that is not there", s.problems.get(0));
        assertEquals(1, s.frames.get(0).atoms.get(0).charge);
        assertEquals("M  CHG replaces all charges of the atom lines", 0, s.frames.get(0).atoms.get(1).charge);
    }

    @Test public void v3000() throws IOException {
        Structure s = read("a.mol", "x\n\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 10 \"NOT [N,O]\" 0 0 0 0\nM  V30 20 N 1 -\nM  V30 0 0 0 CHG=1\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 2 10 20\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n");
        Frame f = s.frames.get(0);
        assertEquals(2, f.atoms.size());
        assertEquals(1, f.atoms.get(1).charge);
        assertEquals(new Frame.Bond(0, 1, 2), f.bonds.get(0));
        assertEquals(0, s.problemCount);
    }

    @Test public void groInNanometresWithAnyPrecision() throws IOException {
        Structure s = read("a.gro", "t\n    2\n    1WATER  OW1    1   0.126   1.624   1.679  0.1227 -0.0580  0.0434\n    1WATER  HW2    2   0.190   1.661   1.747\n   1.8 1.8 1.8\n");
        assertEquals(1.26, s.frames.get(0).atoms.get(0).x, 1e-4);
        assertEquals(17.47, s.frames.get(0).atoms.get(1).z, 1e-4);
        assertEquals("H", s.frames.get(0).atoms.get(1).element);
        s = read("b.gro", "t\n    1\n    1GLY      N    1   0.12600   1.62400   1.67900\n   1.8 1.8 1.8\n");
        assertEquals(16.79, s.frames.get(0).atoms.get(0).z, 1e-4);
    }

    @Test public void compressedCutOffAndLimit() throws IOException {
        ByteArrayOutputStream o = new ByteArrayOutputStream();
        StringBuilder t = new StringBuilder();
        Random r = new Random(1);
        for (int i = 0; i < 900; i++) t.append(String.format(Locale.ROOT, "ATOM  %5d  CA  GLY A%4d    %8.3f%8.3f%8.3f  1.00 20.00           C\n", i, i, r.nextFloat() * 90, r.nextFloat() * 90, r.nextFloat() * 90));
        try (GZIPOutputStream z = new GZIPOutputStream(o)) { z.write(t.toString().getBytes(StandardCharsets.US_ASCII)); }
        assertEquals(900, read("a.pdb.gz", o.toByteArray(), 1000).atomCount());
        Structure cut = read("a.pdb.gz", Arrays.copyOf(o.toByteArray(), o.size() / 2), 1000);
        assertTrue(cut.problems.toString(), cut.problems.get(cut.problems.size() - 1).contains("cut off"));
        Structure few = read("a.pdb.gz", o.toByteArray(), 10);
        assertTrue(few.truncated && few.atomCount() == 10);
    }

    private static Painter draw(String xyz) throws IOException {
        Structure s = read("a.xyz", xyz);
        Scene c = new Scene(s, s.frames.get(0), List.of(), new Chains(s, s.frames.get(0)), Scene.Style.SPHERES, Scene.Paint.ELEMENT, false);
        Painter p = new Painter(100, 100, 0);
        p.draw(c, new float[]{1, 0, 0, 0, 1, 0, 0, 0, 1}, new float[]{0, 0, 0}, 4, 50, 50, -1);
        return p;
    }

    /** x to the right, y up, z to the viewer; anything else would turn left-handed molecules into right-handed ones. */
    @Test public void pictureIsNotMirrored() throws IOException {
        Painter p = draw("3\n\nC 0 0 0\nN 10 0 0\nO 0 10 0\n");
        assertEquals(0, p.atom[50 * 100 + 50]);
        assertEquals(1, p.atom[50 * 100 + 90]);
        assertEquals(2, p.atom[10 * 100 + 50]);
        assertEquals("the atom with the larger z is in front", 1, draw("2\n\nC 0 0 -5\nO 0 0 5\n").atom[50 * 100 + 50]);
    }

    private static Scene scene(String xyz) throws IOException {
        Structure s = read("a.xyz", xyz);
        return new Scene(s, s.frames.get(0), List.of(), new Chains(s, s.frames.get(0)), Scene.Style.SPHERES, Scene.Paint.ELEMENT, false);
    }

    @Test public void firstViewHasTheLongSideAcross() throws IOException {
        Random r = new Random(3);
        for (int t = 0; t < 50; t++) {
            // a box of 30 x 12 x 4 in a random direction
            double a = r.nextDouble() * 6, b = r.nextDouble() * 6;
            double[] u = {Math.cos(a) * Math.cos(b), Math.sin(a) * Math.cos(b), Math.sin(b)}, v = {-Math.sin(a), Math.cos(a), 0},
                w = {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]};
            StringBuilder x = new StringBuilder("300\n\n");
            for (int i = 0; i < 300; i++) {
                double p = r.nextDouble() * 30, q = r.nextDouble() * 12, k = r.nextDouble() * 4;
                x.append(String.format(Locale.ROOT, "C %.4f %.4f %.4f\n", 50 + p * u[0] + q * v[0] + k * w[0], p * u[1] + q * v[1] + k * w[1], p * u[2] + q * v[2] + k * w[2]));
            }
            Scene s = scene(x.toString());
            float[] m = s.axes;
            assertEquals("a turn, not a mirror", 1, m[0] * (m[4] * m[8] - m[5] * m[7]) - m[1] * (m[3] * m[8] - m[5] * m[6]) + m[2] * (m[3] * m[7] - m[4] * m[6]), 1e-4);
            assertEquals(1, Math.abs(m[0] * u[0] + m[1] * u[1] + m[2] * u[2]), 0.02);
            assertTrue(s.wide > 15 && s.wide < 18.5 && s.high > 6.5 && s.high < 10);
        }
        assertArrayEquals("flat drawings keep their direction", new float[]{1, 0, 0, 0, 1, 0, 0, 0, 1}, scene("3\n\nC 0 0 0\nN 0 9 0\nO 1 4 0\n").axes, 0);
    }

    private static String atom(boolean het, String name, String alt, String res, int seq, double x, double y, double z) {
        return String.format(Locale.ROOT, "%-6s%5d %-4s%1s%3s A%4d    %8.3f%8.3f%8.3f  1.00 20.00           %s\n", het ? "HETATM" : "ATOM", seq, name.length() < 4 ? " " + name : name, alt, res, seq, x, y, z, name.charAt(0));
    }
    private static String amino(boolean het, String alt, String res, int seq, double x) {
        return atom(het, "N", alt, res, seq, x, 0, 0) + atom(het, "CA", alt, res, seq, x + 1.2, 0.8, 0) + atom(het, "C", alt, res, seq, x + 2.4, 0, 0);
    }
    private static String overview(Structure s) { Frame f = s.frames.get(0); return Describe.all(s, f, new Chains(s, f)); }

    /** A changed residue belongs to the sequence, a free amino acid does not, and missing numbers are named. */
    @Test public void sequenceWithChangedResiduesGapsAndLigands() throws IOException {
        Structure s = read("a.pdb", "MODRES 1ABC ZZZ A    2  LYS  CHANGED\n" + amino(false, "", "GLY", 1, 0) + amino(true, "", "ZZZ", 2, 3.7) + amino(false, "", "TRP", 3, 7.4)
            + amino(false, "", "ALA", 9, 30) + amino(true, "", "GLU", 50, 60));
        String t = overview(s);
        assertTrue(t, t.contains("Chain A, 4 residues with atoms\nGKWA\n"));
        assertTrue(t, t.contains("The chain is interrupted between 3 and 9\n"));
        assertTrue(t, t.contains("Changed residues: ZZZ 2 (K)\n"));
        assertTrue(t, t.contains("Other groups: GLU"));
    }

    /** Both versions of residue 2 and 3 are written one after the other; some atoms have no second version. */
    @Test public void alternateLocationsCountOnce() throws IOException {
        Structure s = read("a.pdb", amino(false, "", "GLY", 1, 0) + atom(false, "N", "", "SER", 2, 3.7, 0, 0) + amino(false, "A", "SER", 2, 3.7) + amino(false, "A", "TRP", 3, 7.4)
            + amino(false, "B", "THR", 2, 3.7) + amino(false, "B", "TRP", 3, 7.4) + amino(false, "", "ALA", 4, 11.1));
        String t = overview(s);
        assertTrue(t, t.contains("Chain A, 4 residues with atoms\nGSWA"));
        Chains c = new Chains(s, s.frames.get(0));
        assertEquals(1, c.runs.size());
        assertEquals(4, c.runs.get(0).residues().size());
    }

    @Test public void basePairNeedsBothBonds() throws IOException {
        String g = atom(false, "C4'", "", "  G", 1, -5, 0, 0) + atom(false, "N9", "", "  G", 1, -3, 0, 0) + atom(false, "N1", "", "  G", 1, 0, 0, 0) + atom(false, "O6", "", "  G", 1, 0, 2.3, 0);
        String c = atom(false, "C4'", "", "  C", 9, 8, 0, 0) + atom(false, "N3", "", "  C", 9, 2.9, 0, 0) + atom(false, "N4", "", "  C", 9, 2.9, 2.3, 0);
        Structure s = read("a.pdb", g + c);
        assertEquals(List.of(new Chains.Pair(2, 5)), new Chains(s, s.frames.get(0)).pairs);
        s = read("a.pdb", g + c.replace("   2.900   2.300", "   2.900  -2.300"));
        assertEquals(List.of(), new Chains(s, s.frames.get(0)).pairs);
    }

    /** "Starting model: AlphaFold" in a measured structure does not turn B values into confidence. */
    @Test public void measuredStructureThatNamesAlphaFold() throws IOException {
        String r = "REMARK 200 STARTING MODEL: ALPHAFOLD\n";
        assertFalse(read("a.pdb", "EXPDTA    X-RAY DIFFRACTION\n" + r + N).predicted);
        assertTrue(read("a.pdb", "TITLE     ALPHAFOLD MONOMER V2.0 PREDICTION\n" + N).predicted);
    }

    @Test public void problemsStandAtTheTop() throws IOException {
        String bad = "ATOM      2  CA  GLY A   1       2.45\n";
        String t = overview(read("a.pdb", "TITLE     X\n" + N + bad));
        assertTrue(t, t.startsWith("1 problem in this file\nline 3: "));
        t = overview(read("a.pdb", "TITLE     X\n" + N + bad.repeat(130)));
        assertTrue(t, t.startsWith("130 problems in this file\nline 3: ") && t.indexOf("X\n") < 400 && t.endsWith("and 30 more"));
    }

    private static String atom(String serial, String name, String res, String chain, String seq, double x, String element) {
        return String.format(Locale.ROOT, "ATOM  %5s %-4s %3s %1s%4s    %8.3f%8.3f%8.3f  1.00  0.50          %2s\n", serial, " " + name, res, chain, seq, x, 0.0, 0.0, element);
    }
    private static String say(Structure s) { Frame f = s.frames.get(0); return Describe.all(s, f, new Chains(s, f)); }

    /** Programs start the numbers again when the columns are full; every molecule still counts. */
    @Test public void waterWithNumbersUsedTwice() throws IOException {
        String w = atom("1", "O", "HOH", "W", "1", 0, "O") + atom("2", "O", "HOH", "W", "2", 5, "O") + atom("3", "O", "HOH", "W", "1", 10, "O");
        assertTrue(say(read("a.pdb", w)).contains("Water molecules: 3"));
        String alt = w.replace("O   HOH W   2", "O  AHOH W   2") + atom("4", "O", "HOH", "W", "2", 5.5, "O").replace("O   HOH", "O  BHOH");
        assertTrue(say(read("a.pdb", alt)).contains("Water molecules: 3"));
        assertTrue(say(read("a.gro", "no oxygen\n2\n    1SOL      A    1   0.230   0.628   0.113\n    2SOL      A    2   0.225   0.275   0.996\n 1 1 1\n")).contains("Water molecules: 2"));
    }

    /** Two copies of a chain without names and with the same numbers, as simulation programs write them. */
    @Test public void secondCopyOfAChainIsNotLost() throws IOException {
        String gly = atom("1", "N", "GLY", " ", "1", 0, "N") + atom("2", "CA", "GLY", " ", "1", 1.4, "C") + atom("3", "C", "GLY", " ", "1", 2.8, "C");
        String ala = atom("4", "N", "ALA", " ", "2", 4.1, "N") + atom("5", "CA", "ALA", " ", "2", 5.5, "C") + atom("6", "C", "ALA", " ", "2", 6.9, "C");
        String t = say(read("a.pdb", gly + ala + (gly + ala).replace("   0.000   0.000  1.00", "  50.000   0.000  1.00")));
        assertTrue(t, t.contains("4 residues with atoms\nGAGA") && t.contains("interrupted between 2 and 1"));
        // hydrogens at the end of the file belong to the residues before
        t = say(read("a.pdb", gly + ala + atom("7", "H", "GLY", " ", "1", 0.5, "H") + atom("8", "H", "ALA", " ", "2", 4.5, "H")));
        assertTrue(t, t.contains("2 residues with atoms\nGA") && !t.contains("interrupted"));
    }

    @Test public void numbersOfBigFiles() throws IOException {
        assertEquals(9999, MolParser.residueNumber("9999"));
        assertEquals(10000, MolParser.residueNumber("A000"));
        assertEquals(10035, MolParser.residueNumber("A00Z"));
        assertEquals(1223055, MolParser.residueNumber("ZZZZ"));
        assertEquals(1223056, MolParser.residueNumber("a000"));
        assertEquals(Integer.MIN_VALUE, MolParser.residueNumber("Ab00"));
        String p = "ATOM      1  N   GLY    14A      1.0 2.0 3.0 -0.3 1.5\nATOM      2  N   GLY    14B      9.0 2.0 3.0 -0.3 1.5\n";
        assertTrue(say(read("a.pqr", p)).contains("2 residues with atoms"));
    }

    /** A number that several atoms have does not say which one is bound. */
    @Test public void connectWithUnclearNumbers() throws IOException {
        String a = atom("1", "C1", "LIG", "A", "1", 0, "C") + atom("2", "C2", "LIG", "A", "1", 3, "C");
        assertEquals(1, Bonds.of(read("a.pdb", a + "CONECT    1    2\n").frames.get(0)).size());
        Structure s = read("a.pdb", a + atom("2", "C3", "LIG", "A", "1", 90, "C") + "CONECT    1    2\n");
        assertEquals(0, Bonds.of(s.frames.get(0)).size());
        assertTrue(say(s).contains("Some atom numbers occur more than once"));
        assertFalse(say(read("a.pdb", a + "CONECT    1    2\n")).contains("more than once"));
    }

    @Test public void cutTextSaysSo() throws IOException {
        String big = "word\n".repeat(6000);
        Structure s = read("a.sdf", "m\n\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0\nM  END\n>  <long>\n" + big + "\n$$$$\n");
        assertTrue(s.frames.get(0).props.get("long").endsWith("(the rest of this text is not shown)"));
        assertTrue(read("a.cif", CIF.replace("A title\n", big)).title.endsWith("(the rest of this text is not shown)"));
        assertFalse(read("a.cif", CIF).title.contains("not shown"));
    }

    /** U = 0.05 is B = 3.95: the table calls the column B. */
    @Test public void crystalUBecomesB() throws IOException {
        String c = CIF.replace("_atom_site.group_PDB", "_atom_site.U_iso_or_equiv").replace("ATOM ", "0.05 ");
        assertEquals(3.948f, read("a.cif", c).frames.get(0).atoms.get(0).b, 0.001f);
    }

    private static String refusal(String name, String text) { return assertThrows(IOException.class, () -> read(name, text)).getMessage(); }

    @Test public void saysWhatElseAFileIs() {
        for (String e : "pdb cif sdf mol mol2 gro xyz pqr".split(" ")) {
            assertTrue(refusal("a." + e, "version https://git-lfs.github.com/spec/v1\noid sha256:00\nsize 1\n").contains("git lfs pull"));
            assertTrue(refusal("a." + e, "<html>").contains("web page"));
        }
        for (String t : new String[]{"120 30 4 255 0 0\n121 31 4 1 2 3\n", "1.5 2 3\n", "1.5;2;3\r\n1;2;3\r\n", "//X Y Z R G B\n1 2 3 4 5 6\n", "x,y,z\n1,2,3\n"}) assertTrue(t, refusal("a.xyz", t).contains("points"));
        assertTrue(refusal("a.cif", "( cell );\nDS 1 100 1;\n9 inv;\nL CWP;\nDF;\nE\n").contains("chip"));
        assertTrue(refusal("a.sdf", "20 20 20\n-0.5 -0.5 -0.5\n0.05\n0.43\n0.41\n").contains("grid"));
        assertTrue(refusal("a.sdf", "// x\n(DELAYFILE\n)\n").contains("delays"));
    }

    @Test public void powerShellOutput() throws IOException {
        for (String mark : new String[]{"\uFEFF", ""}) {
            Structure s = read("a.pdb", (mark + PDB).getBytes(StandardCharsets.UTF_16LE), 1000);
            assertEquals(read("a.pdb", PDB).atomCount(), s.atomCount());
            assertEquals(0, s.problemCount);
            assertTrue(s.info.get(0).contains("UTF-16"));
        }
    }

    @Test public void tinker() throws IOException {
        String atoms = "     1  O      0.000000    0.000000    0.000000     1     2     3\n     2  H      0.960000    0.000000    0.000000     2     1\n     3  H     -0.240000    0.930000    0.000000     2     1\n";
        for (String box : new String[]{"", "   20.0 20.0 20.0 90.0 90.0 90.0\n"}) {
            Structure s = read("a.xyz", ("     3  Water\n" + box + atoms).repeat(2));
            assertEquals(0, s.problemCount);
            assertEquals(2, s.frames.size());
            assertEquals("Water", s.frames.get(1).name);
            assertEquals("O", s.frames.get(1).atoms.get(0).element);
            assertEquals(0.93f, s.frames.get(1).atoms.get(2).y, 1e-6);
            assertEquals(2, s.frames.get(1).bonds.size());
        }
        assertEquals(1, read("a.xyz", "     3  Water\n" + atoms.substring(0, atoms.indexOf("     3"  + "  H"))).problemCount);
    }

    @Test public void columnsOfExtendedXyz() throws IOException {
        Structure s = read("a.xyz", "1\nProperties=id:I:1:species:S:1:pos:R:3\n7 C 1 2 3\n1\nProperties=species:S:1:pos:R:3:forces:R:3\nO 4 5 6 0 0 0\n");
        assertEquals(0, s.problemCount);
        assertEquals("C", s.frames.get(0).atoms.get(0).element);
        assertEquals(3f, s.frames.get(0).atoms.get(0).z, 0);
        assertEquals(6f, s.frames.get(1).atoms.get(0).z, 0);
        assertTrue(read("a.xyz", "1\nAtoms. Timestep: 0\n1 0 0 0\n").info.get(0).contains("atom types"));
    }

    private static String pdbAtom(int serial, String name, String res, int seq, double x, String element) {
        return String.format(java.util.Locale.ROOT, "ATOM  %5d  %-3s %3s A%4d    %8.3f%8.3f%8.3f  1.00 10.00          %2s\n", serial, name, res, seq, x, 0.0, 0.0, element);
    }

    private static int bonds(String text) throws IOException { return Bonds.of(read("a.pdb", text).frames.get(0)).size(); }

    /** 4HHB (1984): CG-CD of a lysine is 2.27 long, NE-CZ of an arginine 2.97, and in a histidine CD2 and CE1 are 1.97 apart without a bond. */
    @Test public void namesDecideInsideUsualResidues() throws IOException {
        assertEquals(1, bonds(pdbAtom(1, "CG", "LYS", 8, 0, "C") + pdbAtom(2, "CD", "LYS", 8, 2.27, "C")));
        assertEquals(1, bonds(pdbAtom(1, "NE", "ARG", 8, 0, "N") + pdbAtom(2, "CZ", "ARG", 8, 2.97, "C")));
        assertEquals(0, bonds(pdbAtom(1, "CD2", "HIS", 8, 0, "C") + pdbAtom(2, "CE1", "HIS", 8, 1.9, "C")));
        assertEquals("a molecule cut at the edge of the box", 0, bonds(pdbAtom(1, "CG", "LYS", 8, 0, "C") + pdbAtom(2, "CD", "LYS", 8, 79, "C")));
        assertEquals("names we do not know: by distance", 1, bonds(pdbAtom(1, "C", "LYS", 8, 0, "C") + pdbAtom(2, "OT1", "LYS", 8, 1.25, "O")));
        assertEquals("a ligand: by distance", 0, bonds(pdbAtom(1, "CG", "XYZ", 8, 0, "C") + pdbAtom(2, "CD", "XYZ", 8, 2.27, "C")));
    }

    @Test public void neighboursInTheChain() throws IOException {
        assertEquals(1, bonds(pdbAtom(1, "C", "LYS", 8, 0, "C") + pdbAtom(2, "N", "GLY", 9, 2.2, "N")));
        assertEquals(0, bonds(pdbAtom(1, "C", "LYS", 8, 0, "C") + pdbAtom(2, "CA", "GLY", 9, 1.7, "C")));
        assertEquals(0, bonds(pdbAtom(1, "O", "LYS", 8, 0, "O") + pdbAtom(2, "CD", "ARG", 48, 1.4, "C")));
        assertEquals("cross-link between side chains stays", 1, bonds(pdbAtom(1, "NZ", "LYS", 8, 0, "N") + pdbAtom(2, "CG", "ASN", 48, 1.35, "C")));
    }

    @Test public void phosphatesAreNotBoundToEachOther() throws IOException {
        assertEquals(0, bonds(pdbAtom(1, "PA", "ATP", 1, 0, "P") + pdbAtom(2, "PB", "ATP", 1, 2.58, "P")));
        assertEquals(1, bonds(pdbAtom(1, "P1", "XYZ", 1, 0, "P") + pdbAtom(2, "P2", "XYZ", 1, 2.2, "P")));
    }
}
