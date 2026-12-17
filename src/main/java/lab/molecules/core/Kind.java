package lab.molecules.core;

import java.io.BufferedInputStream;
import java.io.EOFException;
import java.io.IOException;
import java.nio.charset.Charset;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;
import java.util.Locale;
import java.util.regex.Pattern;
import java.util.zip.ZipException;

/** Looks at the first bytes: most of our file endings are also used for things that are not molecules. */
public final class Kind {
    public static final int BYTES = 2048;
    private static final String N = "[-+]?(?:\\d+\\.?\\d*|\\.\\d+)(?:[eE][-+]?\\d+)?", GAP = "[ \\t]*[ \\t,;][ \\t]*";
    /** Points of a scan: the first line already is a point, or names the columns. */
    private static final Pattern POINTS = Pattern.compile("(?:" + N + "(?:" + GAP + N + "){2,}|(?://|#)?[ \\t]*\"?[xX]\"?" + GAP + "\"?[yY]\"?" + GAP + "\"?[zZ]\\b.*)[ \\t,;]*(?:\\R|$)");
    /** Layout of a chip, "Caltech Intermediate Form": DS 1 100 1; */
    private static final Pattern CHIP = Pattern.compile("(?:^|;)\\s*DS\\s*\\d+[\\s\\d]*;");
    /** Distances to a surface on a grid: size, corner, step, then the values. */
    private static final Pattern GRID = Pattern.compile("\\d+[ \\t]+\\d+[ \\t]+\\d+[ \\t]*\\R[ \\t]*" + N + "[ \\t]+" + N + "[ \\t]+" + N + "[ \\t]*\\R[ \\t]*" + N + "[ \\t]*\\R");
    private static final Pattern ENTRY = Pattern.compile("^(?:data_|(?:HEADER|OBSLTE|TITLE |COMPND|REMARK|CRYST1|MODEL |ATOM  |HETATM))");
    private static final Pattern TABLE = Pattern.compile("^(?:[^\\r\\n]*\\R){3}[^\\r\\n]*V[23]000");

    private Kind() {}

    /** The first bytes, without taking them away. */
    static byte[] peek(BufferedInputStream in) throws IOException {
        byte[] b = new byte[BYTES];
        int n = 0;
        in.mark(BYTES + 1);
        try {
            for (int k; n < BYTES && (k = in.read(b, n, BYTES - n)) > 0; ) n += k;
        } catch (EOFException | ZipException e) { /* damaged; the reader comes to that place again and reports it */ }
        in.reset();
        return Arrays.copyOf(b, n);
    }

    /** UTF-16 is what "program > file" writes in Windows PowerShell. The IDE takes the mark at the start away, so look at the bytes behind it too. */
    static Charset charset(byte[] b) {
        int from = b.length > 1 && ((b[0] & 0xff) == 0xff && (b[1] & 0xff) == 0xfe || (b[0] & 0xff) == 0xfe && (b[1] & 0xff) == 0xff) ? 2 : 0;
        int n = Math.min(b.length - from, 40) / 2, low = 0, high = 0;
        if (n < 4) return StandardCharsets.UTF_8;
        for (int i = 0; i < n; i++) {
            int x = b[from + 2 * i], y = b[from + 2 * i + 1];
            if (x > 0 && y == 0) low++;
            if (x == 0 && y > 0) high++;
        }
        return low == n ? StandardCharsets.UTF_16LE : high == n ? StandardCharsets.UTF_16BE : StandardCharsets.UTF_8;
    }

    private static String raw(byte[] b) {
        Charset c = charset(b);
        String t = new String(b, c == StandardCharsets.UTF_8 ? StandardCharsets.ISO_8859_1 : c);
        return t.startsWith("\uFEFF") ? t.substring(1) : t.startsWith("\u00ef\u00bb\u00bf") ? t.substring(3) : t;
    }

    static String text(byte[] b) { return raw(b).stripLeading(); }

    /** A text file of another kind that the normal editor shows better than we do. */
    public static boolean elsewhere(byte[] first, String file) {
        String raw = raw(first), name = file.toLowerCase(Locale.ROOT);
        if (raw.indexOf('\0') >= 0) return false;
        if (name.endsWith(".ent")) return !ENTRY.matcher(raw.stripLeading()).find();
        if (name.endsWith(".sd")) return !TABLE.matcher(raw).find();
        return other(raw.stripLeading(), MolFormat.byName(file)) != null;
    }

    /** What else a text file is, or null. */
    private static String other(String t, MolFormat f) {
        if (f == MolFormat.SDF) {
            if (t.startsWith("<?xml") || t.startsWith("<sdf")) return "this .sdf describes a robot or a simulated world (XML), not molecules";
            if (t.toUpperCase(Locale.ROOT).contains("(DELAYFILE")) return "this .sdf holds delays of an electronic circuit, not molecules";
            if (GRID.matcher(t).lookingAt()) return "this .sdf holds distances to a surface on a grid, not molecules";
        }
        if (f == MolFormat.CIF && !t.contains("data_") && CHIP.matcher(t).find()) return "this .cif holds the layout of a chip, not a molecule";
        if (f == MolFormat.XYZ && POINTS.matcher(t).lookingAt()) return "these are points, for example of a scan, and not atoms";
        return null;
    }

    /** Why this file cannot be shown, or null. */
    static String refuse(byte[] b, MolFormat f) {
        String t = text(b), low = t.substring(0, Math.min(t.length(), 20)).toLowerCase(Locale.ROOT);
        if (t.startsWith("version https://git-lfs.github.com/spec/"))
            return "this is only a Git LFS pointer, the file itself has not been downloaded. \"git lfs pull\" in the project fetches it";
        if ((low.startsWith("<!doctype html") || low.startsWith("<html")) && !TABLE.matcher(raw(b)).find()) return "this is a web page, perhaps the answer of a server instead of the file that was asked for";
        if (t.startsWith("Microsoft C") || t.startsWith("BSJB")) return "this .pdb holds debug symbols of a program, not a molecule";
        if (charset(b) == StandardCharsets.UTF_8 && t.indexOf('\0') >= 0) return "this is a binary file, not a text file with atoms";
        return other(t, f);
    }
}
