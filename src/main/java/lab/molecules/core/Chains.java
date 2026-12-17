package lab.molecules.core;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** The backbone of proteins and nucleic acids, with helices and strands. */
public final class Chains {
    public static final class Residue {
        public int anchor = -1, toward = -1, baseFrom = -1, baseTo = -1;
        /** Where it is joined to its neighbours, and the atoms that hold a base pair together. */
        private int n = -1, c = -1, p = -1, o3 = -1, n1 = -1, n3 = -1, n9 = -1, o2 = -1, o4 = -1, n4 = -1, o6 = -1, n6 = -1;
        /** The atoms from the first to the last one. */
        private int from, to;
        private boolean joined;
        /** H helix, E strand, C neither */
        public char kind = 'C';
        public boolean nucleic;
        public Atom first;
    }

    /** Residues joined without a gap. */
    public record Run(String chain, List<Residue> residues) {}

    /** Two bases held together as in a double helix (A-U, A-T, G-C) or as G-U: indices of the atoms where their sticks end. */
    public record Pair(int a, int b) {}
    /** Residue numbers on both sides of a place where the numbers jump and the chain is not joined. */
    public record Gap(String chain, String from, String to) {}

    public final List<Run> runs = new ArrayList<>();
    public final List<Pair> pairs = new ArrayList<>();
    public final List<Gap> gaps = new ArrayList<>();
    /** The residues that make up the chains, in the order of the file; a free amino acid is not one of them. */
    public final List<Residue> members = new ArrayList<>();
    /** Everything else that is not water: ligands, ions, free amino acids. */
    public final List<Residue> others = new ArrayList<>();
    public int water;
    /** True when helices and strands come from the shape, because the file names none. */
    public final boolean estimated;

    public Chains(Structure s, Frame f) {
        List<Residue> all = new ArrayList<>();
        Residue r = null;
        Map<String, Residue> versions = new HashMap<>();
        Set<String> waters = new HashSet<>();
        for (int i = 0; i < f.atoms.size(); i++) {
            Atom a = f.atoms.get(i);
            if (a.water() || a.res.isEmpty()) {
                r = null;
                // by the oxygen and not by the number: in big files the numbers start again after 9,999 or 99,999
                if (a.water() && a.element.equals("O") && (a.alt.isEmpty() || waters.add(a.chain + '/' + a.seq + '/' + a.ins))) water++;
                continue;
            }
            // two versions of a residue (alternate locations) count as one
            if (r == null || r.first.seq != a.seq || !r.first.ins.equals(a.ins) || !r.first.chain.equals(a.chain) || !r.first.res.equals(a.res) && a.alt.isEmpty()) {
                // the second version may stand after the next residue: it is not one more residue of the chain
                String place = a.chain + '/' + a.seq + '/' + a.ins;
                r = versions.get(place);
                // without a letter for the version: more atoms of the same residue (hydrogens at the end of the file),
                // or, when the atom is there already, another residue with a number used before
                if (r != null && a.alt.isEmpty() && (!r.first.res.equals(a.res) || has(f, r, a.name))) r = null;
                if (r == null) {
                    all.add(r = new Residue());
                    r.first = a;
                    r.from = i;
                    versions.put(place, r);
                }
            }
            if (r == all.get(all.size() - 1)) r.to = i;
            switch (a.name) {
                case "CA" -> { if (r.anchor < 0 && !a.element.equals("Ca")) r.anchor = i; }
                case "O", "OT1", "O1" -> { if (r.toward < 0) r.toward = i; }
                case "C4'", "C4*" -> { if (r.baseFrom < 0) r.baseFrom = i; }
                case "P" -> { if (r.p < 0) r.p = i; }
                case "O3'", "O3*" -> { if (r.o3 < 0) r.o3 = i; }
                case "N" -> { if (r.n < 0) r.n = i; }
                case "C" -> { if (r.c < 0) r.c = i; }
                case "N1" -> { if (r.n1 < 0) r.n1 = i; }
                case "N3" -> { if (r.n3 < 0) r.n3 = i; }
                case "N9" -> { if (r.n9 < 0) r.n9 = i; }
                case "O2" -> { if (r.o2 < 0) r.o2 = i; }
                case "O4" -> { if (r.o4 < 0) r.o4 = i; }
                case "N4" -> { if (r.n4 < 0) r.n4 = i; }
                case "O6" -> { if (r.o6 < 0) r.o6 = i; }
                case "N6" -> { if (r.n6 < 0) r.n6 = i; }
                default -> { }
            }
        }
        // water given without oxygens, as by hydrogens only or under names of its own: then the numbers must do
        if (water == 0) for (Atom a : f.atoms) if (a.water() && waters.add(a.chain + '/' + a.seq + '/' + a.ins)) water++;
        for (int i = 1; i < all.size(); i++) if (joined(f, all.get(i - 1), all.get(i))) all.get(i - 1).joined = all.get(i).joined = true;
        Residue previous = null;
        for (Residue x : all) {
            boolean known = Polymer.isPolymer(x.first.res);
            // the name does not matter for a changed residue, its place in the chain does; a free amino acid or nucleotide is a ligand
            if (!(x.joined || known && (!x.first.het || Polymer.rare(x.first.res)))) { others.add(x); continue; }
            members.add(x);
            if (x.baseFrom >= 0 || x.p >= 0 && x.anchor < 0) {
                x.nucleic = true;
                x.anchor = x.p >= 0 ? x.p : x.baseFrom;
                x.baseTo = x.n9 >= 0 ? x.n1 : x.n3;
            }
            if (previous != null && previous.first.chain.equals(x.first.chain) && (x.first.seq - previous.first.seq > 1 || x.first.seq < previous.first.seq) && !joined(f, previous, x))
                gaps.add(new Gap(x.first.chain, previous.first.seq + previous.first.ins, x.first.seq + x.first.ins));
            previous = x;
        }
        pair(f);
        List<Residue> run = new ArrayList<>();
        for (Residue x : all) {
            if (x.anchor < 0) continue;
            if (!run.isEmpty()) {
                Residue last = run.get(run.size() - 1);
                float d = f.atoms.get(last.anchor).distance(f.atoms.get(x.anchor));
                if (last.nucleic != x.nucleic || !last.first.chain.equals(x.first.chain) || d > (x.nucleic ? 8.5f : 4.3f)) { close(run); run = new ArrayList<>(); }
            }
            run.add(x);
        }
        close(run);
        estimated = s.spans.isEmpty();
        for (Run q : runs) {
            if (q.residues.get(0).nucleic) continue;
            if (estimated) { guess(f, q.residues); continue; }
            for (Residue x : q.residues) for (Structure.Span p : s.spans)
                if (p.chain().equals(x.first.chain) && x.first.seq >= p.from() && x.first.seq <= p.to()) { x.kind = p.kind(); break; }
        }
    }

    private static boolean has(Frame f, Residue r, String name) {
        for (int i = r.from; i <= r.to; i++) if (f.atoms.get(i).name.equals(name)) return true;
        return false;
    }

    /** Joined as amino acids (C to N), as nucleotides (O3' to P) or, where only one atom of each residue is given, by the distance of these. */
    private static boolean joined(Frame f, Residue a, Residue b) {
        if (!a.first.chain.equals(b.first.chain)) return false;
        if (a.c >= 0 && b.n >= 0) return near(f, a.c, b.n, 2);
        // a residue made of several others, like the chromophore of GFP, has names of its own
        if (a.c >= 0 && a.n >= 0 && !Polymer.isPolymer(b.first.res)) { for (int i = b.from; i <= b.to; i++) if (f.atoms.get(i).element.equals("N") && near(f, a.c, i, 1.6f)) return true; }
        if (b.c >= 0 && b.n >= 0 && !Polymer.isPolymer(a.first.res)) { for (int i = a.from; i <= a.to; i++) if (f.atoms.get(i).element.equals("C") && near(f, i, b.n, 1.6f)) return true; }
        if (a.o3 >= 0 && b.p >= 0) return near(f, a.o3, b.p, 2.3f);
        boolean known = Polymer.isPolymer(a.first.res) && Polymer.isPolymer(b.first.res);
        return known && a.c < 0 && b.n < 0 && a.anchor >= 0 && b.anchor >= 0 && near(f, a.anchor, b.anchor, 4.3f);
    }

    private static boolean near(Frame f, int a, int b, float d) { return a >= 0 && b >= 0 && f.atoms.get(a).distance(f.atoms.get(b)) < d; }

    private record Cell(int x, int y, int z) {}

    /** Looks for the two or three hydrogen bonds of a pair: N1 of a purine to N3 of a pyrimidine and the atoms beside them. */
    private void pair(Frame f) {
        final float size = 3.6f;
        Map<Cell, List<Residue>> grid = new HashMap<>();
        for (Residue x : members) if (x.nucleic && x.n9 < 0 && x.n3 >= 0) grid.computeIfAbsent(cell(f.atoms.get(x.n3), size), k -> new ArrayList<>(2)).add(x);
        if (grid.isEmpty()) return;
        Set<Residue> taken = new HashSet<>();
        for (Residue x : members) if (x.nucleic && x.n9 >= 0 && x.n1 >= 0) {
            Cell c = cell(f.atoms.get(x.n1), size);
            Residue best = null;
            float closest = Float.MAX_VALUE;
            for (int i = -1; i <= 1; i++) for (int j = -1; j <= 1; j++) for (int k = -1; k <= 1; k++)
                for (Residue y : grid.getOrDefault(new Cell(c.x + i, c.y + j, c.z + k), List.of())) {
                    boolean fits = x.o6 < 0 ? near(f, x.n1, y.n3, 3.5f) && near(f, x.n6, y.o4, 3.6f)
                        : near(f, x.n1, y.n3, 3.5f) && near(f, x.o6, y.n4, 3.6f) || near(f, x.n1, y.o2, 3.5f) && near(f, x.o6, y.n3, 3.5f) && y.n4 < 0;
                    float d = f.atoms.get(x.n1).distance(f.atoms.get(y.n3));
                    if (fits && d < closest && !taken.contains(y)) { best = y; closest = d; }
                }
            if (best != null) { taken.add(best); pairs.add(new Pair(x.n1, best.n3)); }
        }
    }

    private static Cell cell(Atom a, float size) { return new Cell((int) Math.floor(a.x / size), (int) Math.floor(a.y / size), (int) Math.floor(a.z / size)); }

    private void close(List<Residue> run) { if (run.size() >= 2) runs.add(new Run(run.get(0).first.chain, run)); }

    /** Distances between C-alpha atoms two and three residues apart (the idea of P-SEA, Labesse et al. 1997). */
    private static void guess(Frame f, List<Residue> r) {
        int n = r.size();
        for (char kind : new char[]{'E', 'H'}) {
            boolean[] fits = new boolean[n];
            for (int i = 0; i + 3 < n; i++) {
                Atom a = f.atoms.get(r.get(i).anchor);
                float two = a.distance(f.atoms.get(r.get(i + 2).anchor)), three = a.distance(f.atoms.get(r.get(i + 3).anchor));
                fits[i] = kind == 'H' ? Math.abs(two - 5.5f) < 0.6f && Math.abs(three - 5.2f) < 0.8f : Math.abs(two - 6.6f) < 0.6f && Math.abs(three - 9.9f) < 0.9f;
            }
            for (int i = 0; i < n; ) {
                int e = i;
                while (e < n && fits[e]) e++;
                if (e - i >= 2) for (int k = i; k < Math.min(n, e + 3); k++) r.get(k).kind = kind;
                i = e + 1;
            }
        }
    }
}
