package lab.molecules.core;

import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

/** Says in words what is in the file. */
public final class Describe {
    private Describe() {}

    public static String all(Structure s, Frame f, Chains chains) {
        StringBuilder b = new StringBuilder();
        // what is wrong comes first: below a long chain nobody would see it
        int top = s.problems.size() <= 4 ? s.problems.size() : 3;
        if (top > 0) {
            b.append(s.problemCount == 1 ? "1 problem" : s.problemCount + " problems").append(" in this file\n").append(String.join("\n", s.problems.subList(0, top))).append('\n');
            if (top < s.problems.size()) b.append("More of them at the end of this text\n");
            b.append('\n');
        }
        if (!s.title.isEmpty()) b.append(s.title).append("\n\n");
        for (String i : new LinkedHashSet<>(s.info)) b.append(i).append('\n');
        if (s.predicted) b.append("Predicted structure: the B column holds the confidence (pLDDT, " + (f.atoms.stream().allMatch(a -> a.b <= 1) ? "here from 0 to 1" : "0-100") + ")\n");
        if (!s.info.isEmpty() || s.predicted) b.append('\n');
        if (s.frames.size() > 1 && !f.name.isEmpty()) b.append(f.name).append('\n');
        b.append(f.atoms.size()).append(" atoms");
        String formula = formula(f);
        if (f.atoms.size() <= 500 && !formula.isEmpty()) b.append(", ").append(formula).append(f.atoms.stream().anyMatch(a -> a.element.equals("H") || a.element.equals("D")) ? "" : " (no hydrogens in the file)");
        b.append('\n');
        for (Map.Entry<String, String> p : f.props.entrySet()) b.append(p.getKey()).append(": ").append(p.getValue()).append('\n');
        parts(s, f, chains, b);
        if (chains.estimated && chains.runs.stream().anyMatch(r -> !r.residues().get(0).nucleic)) b.append("\nThe file names no helices and strands; they are estimated from the shape.\n");
        if (top < s.problems.size()) {
            b.append("\nProblems\n").append(String.join("\n", s.problems)).append('\n');
            if (s.problemCount > s.problems.size()) b.append("and ").append(s.problemCount - s.problems.size()).append(" more\n");
        }
        return b.toString().stripTrailing();
    }

    private static void parts(Structure s, Frame f, Chains chains, StringBuilder b) {
        Map<String, Set<String>> changed = new LinkedHashMap<>();
        Map<String, StringBuilder> sequence = new LinkedHashMap<>();
        Map<String, Integer> others = new TreeMap<>();
        for (Chains.Residue r : chains.members) {
            Atom a = r.first;
            char letter = Polymer.letter(a.res, s.parents);
            sequence.computeIfAbsent(a.chain, k -> new StringBuilder()).append(letter);
            if (!Polymer.isPolymer(a.res) || Polymer.rare(a.res)) changed.computeIfAbsent(a.chain, k -> new LinkedHashSet<>()).add(a.residue() + (letter == 'X' ? "" : " (" + letter + ")"));
        }
        for (Chains.Residue r : chains.others) others.merge(r.first.res, 1, Integer::sum);
        for (Map.Entry<String, StringBuilder> e : sequence.entrySet()) {
            b.append("\nChain ").append(e.getKey().isEmpty() ? "without a name" : e.getKey()).append(", ").append(e.getValue().length()).append(e.getValue().length() == 1 ? " residue with atoms\n" : " residues with atoms\n").append(e.getValue()).append('\n');
            List<String> gaps = new ArrayList<>();
            for (Chains.Gap g : chains.gaps) if (g.chain().equals(e.getKey())) gaps.add(g.from() + " and " + g.to());
            if (!gaps.isEmpty()) b.append("The chain is interrupted between ").append(some(gaps)).append('\n');
            if (changed.containsKey(e.getKey())) b.append("Changed residues: ").append(some(new ArrayList<>(changed.get(e.getKey())))).append('\n');
        }
        if (!chains.pairs.isEmpty()) b.append("\nBase pairs (A-U, A-T, G-C, G-U): ").append(chains.pairs.size()).append('\n');
        if (!others.isEmpty()) {
            List<String> l = new ArrayList<>();
            others.forEach((k, v) -> l.add(v == 1 ? k : k + " x" + v));
            b.append("\nOther groups: ").append(String.join(", ", l)).append('\n');
        }
        if (chains.water > 0) b.append("Water molecules: ").append(chains.water).append('\n');
    }

    private static String some(List<String> l) { return String.join(", ", l.subList(0, Math.min(40, l.size()))) + (l.size() > 40 ? " and " + (l.size() - 40) + " more" : ""); }

    /** Carbon, hydrogen, then the rest by letter. Only the atoms in the file count, so missing hydrogens are missing here too. */
    static String formula(Frame f) {
        Map<String, Integer> n = new TreeMap<>();
        for (Atom a : f.atoms) { if (a.element.isEmpty()) return ""; n.merge(a.element, 1, Integer::sum); }
        StringBuilder b = new StringBuilder();
        for (String e : new String[]{"C", "H"}) if (n.containsKey("C") && n.containsKey(e)) b.append(e).append(n.get(e) == 1 ? "" : n.get(e));
        n.forEach((e, k) -> { if (!n.containsKey("C") || !e.equals("C") && !e.equals("H")) b.append(e).append(k == 1 ? "" : k); });
        return b.toString();
    }

    public static String atom(Structure s, Frame f, List<Frame.Bond> bonds, int i, int before) {
        Atom a = f.atoms.get(i);
        StringBuilder b = new StringBuilder("Atom ").append(label(a));
        b.append("\nElement: ").append(a.element.isEmpty() ? "unknown" : a.element);
        if (a.charge != 0) b.append(", charge ").append(a.charge > 0 ? "+" : "").append(a.charge);
        b.append(String.format(Locale.ROOT, "\nPosition: %.3f %.3f %.3f angstrom", a.x, a.y, a.z));
        if (s.format == MolFormat.PDB || s.format == MolFormat.CIF) {
            b.append(String.format(Locale.ROOT, "\nOccupancy: %.2f\n%s: %.2f", a.occupancy, s.predicted ? "Confidence (pLDDT)" : "B value", a.b));
            if (!a.alt.isEmpty()) b.append("\nAlternate location: ").append(a.alt);
        } else if (s.format == MolFormat.PQR || s.format == MolFormat.MOL2) b.append(String.format(Locale.ROOT, "\nPartial charge: %.4f", a.b));
        List<String> to = new ArrayList<>();
        for (Frame.Bond x : bonds) if (x.a() == i || x.b() == i) {
            Atom o = f.atoms.get(x.a() == i ? x.b() : x.a());
            to.add(String.format(Locale.ROOT, "  %s%s, %.2f angstrom", label(o), x.order() == 2 ? ", double" : x.order() == 3 ? ", triple" : x.order() == 4 ? ", aromatic" : "", a.distance(o)));
        }
        if (!to.isEmpty()) b.append(f.bondsFromFile ? "\nBonds in the file:\n" : "\nBonds (by distance, usual residue or CONECT):\n").append(String.join("\n", to));
        if (before >= 0 && before != i && before < f.atoms.size())
            b.append(String.format(Locale.ROOT, "\n\nDistance to the atom picked before (%s): %.3f angstrom", label(f.atoms.get(before)), a.distance(f.atoms.get(before))));
        return b.toString();
    }

    static String label(Atom a) {
        return (a.name.isEmpty() ? a.element : a.name) + (a.serial.isEmpty() || a.serial.equals(a.name) ? "" : " #" + a.serial) + (a.res.isEmpty() ? "" : ", " + a.residue()) + (a.chain.isEmpty() ? "" : ", chain " + a.chain);
    }
}
