package lab.molecules.core;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Bonds from distances: two atoms are bound when they are closer than their covalent radii plus a margin. */
public final class Bonds {
    private static final Set<String> LOOSE = Set.of("Li", "Na", "K", "Rb", "Cs", "Ca", "Sr", "Ba");
    private static final double SIZE = 3.6;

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
        return d > 0.4f && d < Elements.radius(a.element) + Elements.radius(b.element) + (h ? 0.3f : 0.45f);
    }
}
