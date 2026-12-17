package lab.molecules.core;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/** What was read from a file. */
public final class Structure {
    /** Helix (H) or strand (E) as given in the file. */
    public record Span(char kind, String chain, int from, int to) {}

    public final MolFormat format;
    public String title = "";
    public final List<String> info = new ArrayList<>();
    public final List<Frame> frames = new ArrayList<>();
    public final List<Span> spans = new ArrayList<>();
    public final List<String> problems = new ArrayList<>();
    public int problemCount;
    public boolean truncated;
    /** The B column holds the confidence of a predicted structure (pLDDT, 0-100). */
    public boolean predicted;
    /** For changed residues: the residue they were made from, as the file says. */
    public final Map<String, String> parents = new HashMap<>();

    public Structure(MolFormat format) { this.format = format; }

    /** A residue made from several different ones has no letter of its own. */
    void parent(String res, String of) { String old = parents.putIfAbsent(res, of); if (old != null && !old.equals(of)) parents.put(res, ""); }

    void problem(long line, String text) {
        problemCount++;
        if (problems.size() < 100) problems.add("line " + line + ": " + text);
    }

    public int atomCount() { int n = 0; for (Frame f : frames) n += f.atoms.size(); return n; }
}
