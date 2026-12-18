package lab.molecules.core;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Bonds from distances: two atoms are bound when they are closer than their covalent radii plus a margin. Inside the usual residues the atom names decide. */
public final class Bonds {
    private static final Set<String> LOOSE = Set.of("Li", "Na", "K", "Rb", "Cs", "Ca", "Sr", "Ba");
    private static final double SIZE = 3.6;
    /** Longest bond that names alone can make; real entries such as 4HHB have 2.97. Simulations cut molecules at the box edge, those ends stay apart. */
    private static final float LONG = 3.2f, LONG_LINK = 2.5f;

    private Bonds() {}

    private record Cell(int x, int y, int z) {}

    public static List<Frame.Bond> of(Frame f) {
        if (f.bondsFromFile) return f.bonds;
        List<Frame.Bond> out = new ArrayList<>();
        Set<Long> seen = new HashSet<>();
        for (Frame.Bond b : f.bonds) if (seen.add((long) b.a() << 32 | b.b())) out.add(b);
        Map<Cell, List<Integer>> grid = new HashMap<>();
        for (int i = 0; i < f.atoms.size(); i++) {
            Atom a = f.atoms.get(i);
            int cx = (int) Math.floor(a.x / SIZE), cy = (int) Math.floor(a.y / SIZE), cz = (int) Math.floor(a.z / SIZE);
            // only atoms that came before, so every pair is looked at once
            for (int x = -1; x <= 1; x++) for (int y = -1; y <= 1; y++) for (int z = -1; z <= 1; z++) {
                List<Integer> l = grid.get(new Cell(cx + x, cy + y, cz + z));
                if (l != null) for (int j : l) if (bound(f.atoms.get(j), a) && seen.add((long) j << 32 | i)) out.add(new Frame.Bond(j, i, 1));
            }
            grid.computeIfAbsent(new Cell(cx, cy, cz), k -> new ArrayList<>(8)).add(i);
        }
        return out;
    }

    static boolean bound(Atom a, Atom b) {
        if (!a.alt.isEmpty() && !b.alt.isEmpty() && !a.alt.equals(b.alt)) return false;
        boolean h = a.hydrogen() || b.hydrogen();
        if (a.hydrogen() && b.hydrogen() || LOOSE.contains(a.element) || LOOSE.contains(b.element) || a.element.isEmpty() || b.element.isEmpty()) return false;
        if (a.water() != b.water() || a.water() && !a.residue().equals(b.residue())) return false;
        float d = a.distance(b);
        // without residue numbers nobody knows which atoms belong together, then only the distance counts
        if (!h && a.hasSeq && b.hasSeq) {
            if (a.seq == b.seq && a.res.equals(b.res) && a.ins.equals(b.ins) && a.chain.equals(b.chain)) {
                Boolean known = Known.bound(a, b);
                if (known != null) return known && d < LONG;
            } else {
                if (Known.never(a, b)) return false;
                if (d < LONG_LINK && Known.peptide(a, b)) return true;
            }
        }
        if (d <= 0.4f) return false;
        // phosphorus atoms of a triphosphate come as near as 2.6, a real bond between two is 2.2
        if (a.element.equals("P") && b.element.equals("P")) return d < 2.4f;
        return d < Elements.radius(a.element) + Elements.radius(b.element) + (h ? 0.3f : 0.45f);
    }
}
