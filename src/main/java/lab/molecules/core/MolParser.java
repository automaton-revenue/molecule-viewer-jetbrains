package lab.molecules.core;

import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.EOFException;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.Charset;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.function.BooleanSupplier;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;
import java.util.zip.ZipException;

/** Reads structure files. Faults are noted with their line and reading goes on; only a file of another kind ends with an exception. */
public final class MolParser {
    private final Structure s;
    private final BufferedReader in;
    private final int maxAtoms, maxFrames;
    private final BooleanSupplier stop;
    private long line;
    private int atoms;
    private String pushedBack;

    private MolParser(Structure s, BufferedReader in, int maxAtoms, int maxFrames, BooleanSupplier stop) {
        this.s = s; this.in = in; this.maxAtoms = maxAtoms; this.maxFrames = maxFrames; this.stop = stop;
    }

    public static Structure parse(InputStream raw, MolFormat format, int maxAtoms, int maxFrames, BooleanSupplier stop) throws IOException {
        BufferedInputStream b = new BufferedInputStream(raw, 1 << 16);
        b.mark(4);
        int m1 = b.read(), m2 = b.read();
        b.reset();
        BufferedInputStream head = m1 == 0x1f && m2 == 0x8b ? new BufferedInputStream(new GZIPInputStream(b, 1 << 16), 1 << 16) : b;
        Structure s = new Structure(format);
        byte[] first = Kind.peek(head);
        String other = Kind.refuse(first, format);
        if (other != null) throw new IOException(other);
        Charset charset = Kind.charset(first);
        if (charset != StandardCharsets.UTF_8) s.info.add("This file is written in UTF-16, as \"program > file\" does in Windows PowerShell; most programs for molecules cannot read it. Save it as UTF-8");
        BufferedReader r = new BufferedReader(new InputStreamReader(head, charset), 1 << 16);
        MolParser p = new MolParser(s, r, maxAtoms, maxFrames, stop);
        try {
            r.mark(1);
            if (r.read() != 0xfeff) r.reset(); // the mark some Windows programs put at the start
            switch (format) {
                // some programs save mmCIF under the name .pdb or .ent
                case PDB, PQR -> { if (Kind.text(first).startsWith("data_")) new CifReader(s, p).read(); else p.pdb(); }
                case CIF -> new CifReader(s, p).read();
                case SDF -> p.sdf();
                case MOL2 -> p.mol2();
                case GRO -> p.gro();
                case XYZ -> p.xyz();
            }
        } catch (EOFException | ZipException e) {
            s.problem(p.line, "the compressed file is cut off or damaged");
        }
        s.frames.removeIf(f -> f.atoms.isEmpty() && f.props.isEmpty() && f.name.isEmpty());
        return s;
    }

    String next() throws IOException {
        if (pushedBack != null) { String l = pushedBack; pushedBack = null; line++; return l; }
        if ((line & 1023) == 0 && stop.getAsBoolean()) return null;
        String l = in.readLine();
        if (l != null) line++;
        return l;
    }

    private void back(String l) { pushedBack = l; line--; }
    long line() { return line; }

    /** False when the limit is reached; the rest of the file is then left out. */
    boolean add(Frame f, Atom a) {
        if (atoms >= maxAtoms) { s.truncated = true; return false; }
        atoms++;
        f.atoms.add(a);
        return true;
    }

    private boolean full() {
        if (s.frames.size() >= maxFrames || atoms >= maxAtoms) { s.truncated = true; return true; }
        return false;
    }

    private static String cut(String l, int from, int to) {
        return from >= l.length() ? "" : l.substring(from, Math.min(to, l.length())).trim();
    }

    static float number(String t) throws NumberFormatException {
        float f = Float.parseFloat(t);
        if (Float.isNaN(f) || Float.isInfinite(f)) throw new NumberFormatException(t);
        return f;
    }

    private static float number(String t, float otherwise) {
        try { return t.isEmpty() ? otherwise : number(t); } catch (NumberFormatException e) { return otherwise; }
    }

    private static int whole(String t, int otherwise) {
        try { return Integer.parseInt(t); } catch (NumberFormatException e) { return otherwise; }
    }

    // ---------------------------------------------------------------- PDB, PDBQT, PQR

    private void pdb() throws IOException {
        Frame f = new Frame();
        s.frames.add(f);
        StringBuilder title = new StringBuilder();
        Map<String, Integer> serials = new HashMap<>();
        Set<String> twice = new HashSet<>();
        List<String[]> connect = new ArrayList<>();
        boolean any = false, named = false, measured = false;
        for (String l; (l = next()) != null; ) {
            if (l.startsWith("ATOM  ") || l.startsWith("HETATM")) {
                any = true;
                Atom a = s.format == MolFormat.PQR ? pqrAtom(l) : pdbAtom(l);
                if (a == null) continue;
                if (!add(f, a)) break;
                if (s.frames.size() == 1 && serials.putIfAbsent(a.serial, f.atoms.size() - 1) != null) twice.add(a.serial);
            } else if (l.startsWith("MODEL")) {
                any = true;
                if (!f.atoms.isEmpty()) {
                    if (full()) break;
                    s.frames.add(f = new Frame());
                }
                f.name = "Model " + cut(l, 5, 80);
            } else if (l.startsWith("TITLE")) {
                any = true;
                if (!title.isEmpty()) title.append(' ');
                title.append(cut(l, 10, 80));
            } else if (l.startsWith("HEADER")) {
                any = true;
                if (!cut(l, 62, 66).isEmpty()) s.info.add("PDB entry: " + cut(l, 62, 66));
                if (!cut(l, 10, 50).isEmpty()) s.info.add("Class: " + cut(l, 10, 50));
            } else if (l.startsWith("EXPDTA")) {
                s.info.add("Method: " + cut(l, 10, 79));
                if (!l.contains("THEORETICAL")) measured = true;
            } else if (l.startsWith("MODRES")) {
                if (!cut(l, 24, 27).isEmpty()) s.parent(cut(l, 12, 15), cut(l, 24, 27));
            } else if (l.startsWith("REMARK   2 RESOLUTION.")) {
                if (!l.contains("NOT APPLICABLE")) s.info.add("Resolution: " + cut(l, 22, 70));
            } else if (l.startsWith("CRYST1")) {
                // 1 x 1 x 1 stands for "not a crystal"
                if (!cut(l, 6, 33).matches("1\\.0+\\s+1\\.0+\\s+1\\.0+")) s.info.add("Unit cell: " + cut(l, 6, 54).replaceAll("\\s+", " ") + (cut(l, 55, 66).isEmpty() ? "" : "; space group " + cut(l, 55, 66)));
            } else if (l.startsWith("HELIX ")) {
                span('H', cut(l, 19, 20), cut(l, 21, 25), cut(l, 33, 37));
            } else if (l.startsWith("SHEET ")) {
                span('E', cut(l, 21, 22), cut(l, 22, 26), cut(l, 33, 37));
            } else if (l.startsWith("CONECT")) {
                connect.add(new String[]{cut(l, 6, 11), cut(l, 11, 16), cut(l, 16, 21), cut(l, 21, 26), cut(l, 26, 31)});
            }
            if (!named && !l.startsWith("ATOM") && (l.contains("ALPHAFOLD") || l.contains("ESMFOLD"))) named = true;
        }
        if (!any && line > 0) throw new IOException("no ATOM or HETATM line found, so this does not look like a molecule");
        s.title = title.toString();
        // many measured structures name AlphaFold too, as the model they started from
        s.predicted = named && !measured;
        // "*****" and numbers that start again after 99,999 do not say which atom is meant
        boolean unclear = false;
        for (String[] c : connect) for (String n : c) unclear |= twice.contains(n);
        if (unclear) s.info.add("Some atom numbers occur more than once; CONECT lines that name them are not used");
        serials.keySet().removeAll(twice);
        // CONECT lines count for every model that has the same atoms
        for (Frame g : s.frames) {
            if (g.atoms.size() != s.frames.get(0).atoms.size()) continue;
            for (String[] c : connect) {
                Integer from = serials.get(c[0]);
                if (from == null) continue;
                for (int i = 1; i < c.length; i++) {
                    Integer to = serials.get(c[i]);
                    if (to != null && !to.equals(from)) g.bonds.add(new Frame.Bond(Math.min(from, to), Math.max(from, to), 1));
                }
            }
        }
    }

    private void span(char kind, String chain, String from, String to) {
        int a = whole(from, Integer.MIN_VALUE), b = whole(to, Integer.MIN_VALUE);
        if (a != Integer.MIN_VALUE && b != Integer.MIN_VALUE) s.spans.add(new Structure.Span(kind, chain, a, b));
    }

    private Atom pdbAtom(String l) {
        Atom a = new Atom();
        a.het = l.startsWith("H");
        try {
            a.x = number(cut(l, 30, 38)); a.y = number(cut(l, 38, 46)); a.z = number(cut(l, 46, 54));
        } catch (NumberFormatException e) {
            s.problem(line, l.length() < 47 ? "the line ends before the coordinates are complete" : "columns 31-54 do not hold three coordinates");
            return null;
        }
        a.serial = cut(l, 6, 11);
        a.name = cut(l, 12, 16);
        a.alt = cut(l, 16, 17);
        a.res = cut(l, 17, 21);
        a.chain = cut(l, 21, 22);
        a.seq = residueNumber(cut(l, 22, 26));
        a.hasSeq = a.seq != Integer.MIN_VALUE;
        if (!a.hasSeq) a.seq = 0;
        a.ins = cut(l, 26, 27);
        a.occupancy = number(cut(l, 54, 60), 1);
        a.b = number(cut(l, 60, 66), 0);
        a.element = Elements.symbol(cut(l, 76, 78));
        if (a.element.isEmpty()) {
            // the symbol stands in columns 13-14, so " CA " is a carbon and "CA  " is calcium
            if (l.charAt(12) == ' ') a.element = Elements.symbol(cut(l, 13, 14));
            if (a.element.isEmpty()) a.element = Elements.guess(a.name, a.res);
        }
        String q = cut(l, 78, 80);
        if (q.length() == 2 && Character.isDigit(q.charAt(0))) a.charge = (q.charAt(0) - '0') * (q.charAt(1) == '-' ? -1 : 1);
        return a;
    }

    /** After 9999 some programs go on with letters: A000 is 10000, ZZZZ is followed by a000 ("hybrid-36"). */
    static int residueNumber(String t) {
        if (t.length() == 4 && Character.isLetter(t.charAt(0))) {
            boolean small = t.equals(t.toLowerCase(Locale.ROOT));
            if (!small && !t.equals(t.toUpperCase(Locale.ROOT))) return Integer.MIN_VALUE;
            try { return Integer.parseInt(t, 36) - 10 * 46656 + 10000 + (small ? 26 * 46656 : 0); } catch (NumberFormatException e) { return Integer.MIN_VALUE; }
        }
        return whole(t, Integer.MIN_VALUE);
    }

    /** Fields separated by spaces: ATOM serial name residue [chain] number x y z charge radius. */
    private Atom pqrAtom(String l) {
        String[] t = l.substring(6).trim().split("\\s+");
        int c = t.length >= 10 ? 1 : 0;
        Atom a = new Atom();
        a.het = l.startsWith("H");
        try {
            a.serial = t[0]; a.name = t[1]; a.res = t[2];
            if (c == 1) a.chain = t[3];
            String n = t[3 + c].replaceAll("[A-Za-z]+$", "");
            a.seq = whole(n, 0);
            a.ins = t[3 + c].substring(n.length()); // 14A, 14B ... are residues of their own
            a.hasSeq = true;
            a.x = number(t[4 + c]); a.y = number(t[5 + c]); a.z = number(t[6 + c]);
        } catch (RuntimeException e) {
            s.problem(line, "not readable as serial, name, residue, number, x, y, z, charge, radius");
            return null;
        }
        a.b = t.length > 7 + c ? number(t[7 + c], 0) : 0;
        a.element = Elements.guess(a.name, a.res);
        return a;
    }

    // ---------------------------------------------------------------- MOL, SDF

    private void sdf() throws IOException {
        while (true) {
            // up to four lines; a molecule without a name starts with an empty one
            String[] h = new String[4];
            long start = line + 1;
            for (int i = 0; i < 4; i++) h[i] = next();
            if (h[3] == null) {
                if (s.frames.isEmpty()) throw new IOException("too short for a molecule");
                for (String x : h) if (x != null && !x.isBlank()) { s.problem(start, "text behind the last molecule"); break; }
                return;
            }
            if (full()) return;
            Frame f = new Frame();
            f.name = h[0].trim();
            f.bondsFromFile = true;
            s.frames.add(f);
            if (h[3].contains("V3000")) v3000(f); else v2000(f, h[3]);
            if (s.truncated || !properties(f)) return;
        }
    }

    private void v2000(Frame f, String counts) throws IOException {
        int na = whole(cut(counts, 0, 3), -1), nb = whole(cut(counts, 3, 6), -1);
        if (na < 0 || nb < 0) {
            if (s.frames.size() == 1) throw new IOException("line 4 gives no number of atoms and bonds, so this does not look like a molecule");
            s.problem(line, "no number of atoms and bonds");
            return;
        }
        for (int i = 0; i < na; i++) {
            String l = next();
            if (ends(l)) { s.problem(line, "only " + i + " of " + na + " atoms are there"); return; }
            Atom a = new Atom();
            try {
                a.x = number(cut(l, 0, 10)); a.y = number(cut(l, 10, 20)); a.z = number(cut(l, 20, 30));
            } catch (NumberFormatException e) { s.problem(line, "columns 1-30 do not hold three coordinates"); }
            a.name = cut(l, 31, 34);
            int q = whole(cut(l, 36, 39), 0);
            a.charge = q >= 1 && q <= 7 && q != 4 ? 4 - q : 0;
            a.serial = String.valueOf(i + 1);
            a.element = Elements.symbol(a.name);
            if (!add(f, a)) return;
        }
        for (int i = 0; i < nb; i++) {
            String l = next();
            if (ends(l)) { s.problem(line, "only " + i + " of " + nb + " bonds are there"); return; }
            bond(f, whole(cut(l, 0, 3), 0), whole(cut(l, 3, 6), 0), whole(cut(l, 6, 9), 1));
        }
    }

    private boolean ends(String l) {
        if (l == null) return true;
        if (!l.startsWith("M  ") && !l.startsWith("$$$$")) return false;
        back(l);
        return true;
    }

    private void bond(Frame f, int a, int b, int order) {
        if (a < 1 || b < 1 || a > f.atoms.size() || b > f.atoms.size()) { s.problem(line, "a bond names an atom that is not there"); return; }
        if (a == b) { s.problem(line, "a bond joins an atom to itself"); return; }
        f.bonds.add(new Frame.Bond(a - 1, b - 1, order < 1 || order > 4 ? 1 : order));
    }

    private void v3000(Frame f) throws IOException {
        Map<String, Integer> index = new HashMap<>();
        String part = "";
        for (String l; (l = next()) != null; ) {
            if (l.startsWith("M  END")) return;
            if (l.startsWith("$$$$")) { back(l); break; }
            if (!l.startsWith("M  V30 ")) continue;
            StringBuilder t = new StringBuilder(l.substring(7).stripTrailing());
            while (t.length() > 0 && t.charAt(t.length() - 1) == '-') {
                String more = next();
                if (more == null) break;
                t.setLength(t.length() - 1);
                t.append(more.startsWith("M  V30 ") ? more.substring(7).stripTrailing() : more);
            }
            String v = t.toString().trim();
            if (v.startsWith("BEGIN ")) { part = v.substring(6).trim(); continue; }
            if (v.startsWith("END ")) { part = ""; continue; }
            String[] p = fields(v);
            try {
                if (part.equals("ATOM")) {
                    Atom a = new Atom();
                    a.serial = p[0]; a.name = p[1];
                    a.x = number(p[2]); a.y = number(p[3]); a.z = number(p[4]);
                    for (String k : p) if (k.startsWith("CHG=")) a.charge = whole(k.substring(4), 0);
                    a.element = Elements.symbol(a.name);
                    if (!add(f, a)) return;
                    index.put(p[0], f.atoms.size());
                } else if (part.equals("BOND")) {
                    bond(f, index.getOrDefault(p[2], 0), index.getOrDefault(p[3], 0), whole(p[1], 1));
                }
            } catch (RuntimeException e) { s.problem(line, "not readable as " + (part.equals("ATOM") ? "an atom" : "a bond")); }
        }
        s.problem(line, "\"M  END\" is missing");
    }

    /** Splits at spaces, but not inside quotes, as in "NOT [N,O]". */
    private static String[] fields(String v) {
        if (v.indexOf('"') < 0) return v.split("\\s+");
        List<String> out = new ArrayList<>();
        Matcher m = FIELD.matcher(v);
        while (m.find()) out.add(m.group().replace("\"", ""));
        return out.toArray(new String[0]);
    }
    private static final Pattern FIELD = Pattern.compile("(\"[^\"]*\"|[^\\s\"])+");

    /** Reads up to $$$$. False at the end of the file. */
    private boolean properties(Frame f) throws IOException {
        String key = null;
        StringBuilder value = new StringBuilder();
        boolean charged = false;
        for (String l; (l = next()) != null; ) {
            if (l.startsWith("$$$$")) { put(f, key, value); return true; }
            if (key == null && l.startsWith("M  CHG")) {
                if (!charged) for (Atom a : f.atoms) a.charge = 0;
                charged = true;
                String[] p = l.substring(6).trim().split("\\s+");
                for (int i = 1; i + 1 < p.length; i += 2) {
                    int n = whole(p[i], 0);
                    if (n >= 1 && n <= f.atoms.size()) f.atoms.get(n - 1).charge = whole(p[i + 1], 0);
                }
            } else if (l.startsWith(">") && l.indexOf('<') > 0 && l.lastIndexOf('>') > l.indexOf('<')) {
                put(f, key, value);
                key = l.substring(l.indexOf('<') + 1, l.lastIndexOf('>'));
                value.setLength(0);
            } else if (key != null && value.length() < 20_000) { if (value.append(l).append('\n').length() >= 20_000) value.append("(the rest of this text is not shown)\n"); }
        }
        put(f, key, value);
        return false;
    }

    private static void put(Frame f, String key, StringBuilder value) { if (key != null) f.props.put(key, value.toString().trim()); }

    // ---------------------------------------------------------------- MOL2

    private void mol2() throws IOException {
        Frame f = null;
        String part = "";
        int row = 0, expected = -1;
        Map<String, Integer> index = new HashMap<>();
        for (String l; (l = next()) != null; ) {
            if (l.startsWith("#")) continue;
            if (l.startsWith("@<TRIPOS>")) {
                part = l.substring(9).trim();
                row = 0;
                if (part.equals("MOLECULE")) {
                    count(f, expected);
                    if (full()) return;
                    s.frames.add(f = new Frame());
                    f.bondsFromFile = true;
                    index.clear();
                    expected = -1;
                }
                continue;
            }
            if (f == null) continue;
            row++;
            if (part.equals("MOLECULE")) {
                if (row == 1) f.name = l.trim();
                if (row == 2) expected = whole(l.trim().split("\\s+")[0], -1);
                continue;
            }
            if (l.isBlank()) continue;
            String[] p = l.trim().split("\\s+");
            try {
                if (part.equals("ATOM")) {
                    Atom a = new Atom();
                    a.serial = p[0]; a.name = p[1];
                    a.x = number(p[2]); a.y = number(p[3]); a.z = number(p[4]);
                    a.element = Elements.symbol(p[5].split("\\.")[0]);
                    if (p.length > 7) {
                        a.res = p[7].replaceAll("\\d+$", "");
                        if (a.res.isEmpty()) a.res = p[7];
                        a.seq = whole(p[6], 0);
                        a.hasSeq = true;
                    }
                    if (p.length > 8) a.b = number(p[8], 0);
                    if (!add(f, a)) return;
                    index.put(p[0], f.atoms.size());
                } else if (part.equals("BOND")) {
                    bond(f, index.getOrDefault(p[1], 0), index.getOrDefault(p[2], 0), p[3].equals("ar") ? 4 : whole(p[3], 1));
                }
            } catch (RuntimeException e) { s.problem(line, "not readable as " + (part.equals("ATOM") ? "an atom" : "a bond")); }
        }
        if (f == null) throw new IOException("no @<TRIPOS>MOLECULE line found, so this does not look like a MOL2 file");
        count(f, expected);
    }

    private void count(Frame f, int expected) {
        if (f != null && expected >= 0 && expected != f.atoms.size()) s.problem(line, "\"" + f.name + "\" announces " + expected + " atoms and has " + f.atoms.size());
    }

    // ---------------------------------------------------------------- GRO, XYZ

    private void gro() throws IOException {
        while (true) {
            String title = next();
            if (title == null || title.isBlank() && !s.frames.isEmpty()) return;
            String count = next();
            int n = count == null ? -1 : whole(count.trim(), -1);
            if (n < 0) {
                if (s.frames.isEmpty()) throw new IOException("line 2 is not the number of atoms, so this does not look like a GRO file");
                s.problem(line, "the number of atoms is missing");
                return;
            }
            if (full()) return;
            Frame f = new Frame();
            f.name = title.trim();
            s.frames.add(f);
            for (int i = 0; i < n; i++) {
                String l = next();
                if (l == null) { s.problem(line, "only " + i + " of " + n + " atoms are there"); return; }
                Atom a = new Atom();
                try {
                    // the distance between the decimal points tells the width of a number
                    int p1 = l.indexOf('.', 20), p2 = l.indexOf('.', p1 + 1), w = p2 - p1;
                    if (p1 < 0 || p2 < 0) throw new NumberFormatException();
                    a.x = 10 * number(cut(l, 20, 20 + w)); a.y = 10 * number(cut(l, 20 + w, 20 + 2 * w)); a.z = 10 * number(cut(l, 20 + 2 * w, 20 + 3 * w));
                } catch (NumberFormatException e) { s.problem(line, "no three coordinates behind column 20"); continue; }
                a.seq = whole(cut(l, 0, 5), 0);
                a.hasSeq = true;
                a.res = cut(l, 5, 10);
                a.name = cut(l, 10, 15);
                a.serial = cut(l, 15, 20);
                a.element = Elements.guess(a.name, a.res);
                if (!add(f, a)) return;
            }
            String box = next();
            if (box == null) { s.problem(line, "the last line with the size of the box is missing"); return; }
            if (s.frames.size() == 1) { s.title = f.name; s.info.add("Box (nm): " + box.trim().replaceAll("\\s+", " ")); }
        }
    }

    private void xyz() throws IOException {
        while (true) {
            String count = next();
            if (count == null) return;
            if (count.isBlank()) continue;
            int n = whole(count.trim().split("\\s+")[0], -1);
            if (n < 0) {
                if (s.frames.isEmpty()) throw new IOException("line 1 is not the number of atoms; maybe these are points of a scan, not atoms");
                s.problem(line, "the number of atoms is expected here");
                return;
            }
            if (full()) return;
            Frame f = new Frame();
            String comment = next();
            s.frames.add(f);
            String[] second = comment == null ? new String[0] : comment.trim().split("\\s+");
            if (second.length == 6 && numbers(second) && comment.indexOf('.') > 0) {
                // Tinker may put the box here; in a usual file this is a comment
                String l = next();
                if (l != null && tinkerAtom(l.trim().split("\\s+"))) { f.name = count.trim().replaceFirst("^\\d+\\s*", ""); if (!tinker(f, n, l)) return; continue; }
                if (l != null) back(l);
            } else if (tinkerAtom(second)) { f.name = count.trim().replaceFirst("^\\d+\\s*", ""); if (!tinker(f, n, comment)) return; continue; }
            f.name = comment == null ? "" : comment.trim();
            int[] at = columns(f.name);
            int plain = 0;
            for (int i = 0; i < n; i++) {
                String l = next();
                if (l == null) { s.problem(line, "only " + i + " of " + n + " atoms are there"); return; }
                String[] p = l.trim().split("\\s+");
                Atom a = new Atom();
                try {
                    a.x = number(p[at[1]]); a.y = number(p[at[1] + 1]); a.z = number(p[at[1] + 2]);
                } catch (RuntimeException e) { s.problem(line, "not readable as element, x, y, z"); continue; }
                a.name = p[at[0]];
                a.serial = String.valueOf(i + 1);
                a.element = Elements.symbol(a.name);
                if (whole(a.name, -1) >= 0) plain++;
                if (!add(f, a)) return;
            }
            if (plain > 0 && s.frames.size() == 1) s.info.add("The file gives numbers instead of element symbols. They can be atomic numbers or the atom types of a simulation, so the elements are left open");
        }
    }

    private static final Pattern PROPERTIES = Pattern.compile("(?:^|\\s)Properties=\"?([A-Za-z0-9_:]+)");

    /** Where the element and x stand: first and second, unless the comment ("extended XYZ") names other columns. */
    private static int[] columns(String comment) {
        Matcher m = PROPERTIES.matcher(comment);
        int element = -1, x = -1, at = 0;
        if (m.find()) {
            String[] p = m.group(1).split(":");
            for (int i = 0; i + 2 < p.length; i += 3) {
                if (p[i].equals("species") || p[i].equals("element") && element < 0) element = at;
                if (p[i].equals("pos")) x = at;
                at += Math.max(0, whole(p[i + 2], 0));
            }
        }
        return element < 0 || x < 0 ? new int[]{0, 1} : new int[]{element, x};
    }

    private static boolean numbers(String[] t) {
        try { for (String x : t) number(x); return t.length > 0; } catch (NumberFormatException e) { return false; }
    }

    // Tinker: number, name, x, y, z, atom type, numbers of the atoms it is bound to; no comment line

    private static boolean tinkerAtom(String[] p) {
        return p.length >= 6 && p[0].equals("1") && !p[1].isEmpty() && Character.isLetter(p[1].charAt(0)) && p[2].indexOf('.') >= 0
                && numbers(new String[]{p[2], p[3], p[4]}) && whole(p[5], -1) >= 0;
    }

    /** False at the limit or at the end of the file. */
    private boolean tinker(Frame f, int n, String l) throws IOException {
        f.bondsFromFile = true;
        List<int[]> bonds = new ArrayList<>();
        Map<Integer, Integer> index = new HashMap<>();
        for (int i = 0; i < n; i++) {
            if (i > 0) l = next();
            if (l == null) { s.problem(line, "only " + i + " of " + n + " atoms are there"); break; }
            String[] p = l.trim().split("\\s+");
            Atom a = new Atom();
            try {
                a.x = number(p[2]); a.y = number(p[3]); a.z = number(p[4]);
            } catch (RuntimeException e) { s.problem(line, "not readable as number, name, x, y, z, type"); continue; }
            a.serial = p[0]; a.name = p[1];
            a.element = Elements.guess(a.name, "");
            if (!add(f, a)) break;
            index.put(whole(p[0], -1), f.atoms.size() - 1);
            for (int k = 6; k < p.length; k++) bonds.add(new int[]{f.atoms.size() - 1, whole(p[k], -1)});
        }
        for (int[] b : bonds) { Integer to = index.get(b[1]); if (to != null && to > b[0]) f.bonds.add(new Frame.Bond(b[0], to, 1)); }
        if (s.frames.size() == 1) s.info.add("Tinker file: the elements are guessed from the atom names");
        return !s.truncated && f.atoms.size() >= n;
    }
}
