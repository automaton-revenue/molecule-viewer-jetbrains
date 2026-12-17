package lab.molecules.core;

import java.io.IOException;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

/** mmCIF of the Protein Data Bank, CIF of crystallography and the files of single components (ligands). */
final class CifReader {
    private static final Set<String> WANTED = Set.of("_atom_site", "_struct_conf", "_struct_sheet_range", "_chem_comp_atom", "_chem_comp_bond", "_pdbx_struct_mod_residue");
    private final Structure s;
    private final MolParser p;
    private String text;
    private int at;
    private String pending;
    private boolean quoted, pendingQuoted;

    private final Map<String, Frame> models = new HashMap<>();
    private final Map<String, String> single = new HashMap<>();
    private final Map<String, Integer> byName = new HashMap<>();
    private Frame component;
    private boolean any, full;
    private double[][] cell;
    private String block = "";

    CifReader(Structure s, MolParser p) { this.s = s; this.p = p; }

    /** Next word of the file; null at its end. "quoted" tells values from keywords. */
    private String word() throws IOException {
        if (pending != null) { String w = pending; pending = null; quoted = pendingQuoted; return w; }
        while (true) {
            if (text == null) {
                text = p.next();
                at = 0;
                if (text == null) return null;
                if (text.startsWith(";")) {
                    StringBuilder b = new StringBuilder(text.substring(1));
                    long from = p.line();
                    while (true) {
                        text = p.next();
                        if (text == null) { s.problem(from, "the text that starts here with \";\" has no end"); break; }
                        if (text.startsWith(";")) { at = 1; break; }
                        if (b.length() < 5000 && b.append('\n').append(text).length() >= 5000) b.append("\n(the rest of this text is not shown)");
                    }
                    quoted = true;
                    return b.toString().trim();
                }
            }
            int n = text.length();
            while (at < n && text.charAt(at) <= ' ') at++;
            if (at >= n || text.charAt(at) == '#') { text = null; continue; }
            char c = text.charAt(at);
            if (c == '\'' || c == '"') {
                int e = at + 1;
                while (e < n && !(text.charAt(e) == c && (e + 1 == n || text.charAt(e + 1) <= ' '))) e++;
                if (e >= n) s.problem(p.line(), "a quote is not closed");
                String w = text.substring(at + 1, Math.min(e, n));
                at = Math.min(e + 1, n);
                quoted = true;
                return w;
            }
            int e = at;
            while (e < n && text.charAt(e) > ' ') e++;
            String w = text.substring(at, e);
            at = e;
            quoted = false;
            return w;
        }
    }

    private void unread(String w) { pending = w; pendingQuoted = quoted; }

    private static boolean starts(String w, String k) { return w.regionMatches(true, 0, k, 0, k.length()); }
    private boolean keyword(String w) { return !quoted && (w.startsWith("_") || starts(w, "loop_") || starts(w, "data_") || starts(w, "save_")); }
    private String value(String w) { return !quoted && (w.equals("?") || w.equals(".")) ? "" : w; }

    void read() throws IOException {
        for (String w; !full && (w = word()) != null; ) {
            if (quoted) continue;
            if (starts(w, "data_")) { endBlock(); any = true; block = w.substring(5); }
            else if (starts(w, "loop_")) loop();
            else if (w.startsWith("_")) {
                String v = word();
                if (v == null) break;
                if (keyword(v)) { s.problem(p.line(), w + " has no value"); unread(v); continue; }
                single.put(w.toLowerCase(Locale.ROOT), value(v));
            }
        }
        endBlock();
        if (!any) throw new IOException("no data_ line found, so this does not look like a CIF file");
    }

    /** The older dictionary writes _atom_site_label, the newer one _atom_site.label. */
    private static String category(String name) {
        int dot = name.indexOf('.');
        if (dot > 0) return name.substring(0, dot);
        return name.startsWith("_atom_site_") && !name.startsWith("_atom_site_aniso") ? "_atom_site" : "";
    }

    private void loop() throws IOException {
        List<String> names = new ArrayList<>();
        String w;
        while ((w = word()) != null && !quoted && w.startsWith("_")) names.add(w.toLowerCase(Locale.ROOT));
        if (w == null) return;
        unread(w);
        int n = names.size();
        if (n == 0) return;
        String category = category(names.get(0));
        if (category.startsWith("_ma_qa_metric")) s.predicted = true;
        boolean wanted = WANTED.contains(category);
        Map<String, Integer> col = new HashMap<>();
        if (wanted) {
            for (int i = 0; i < n; i++) if (names.get(i).length() > category.length()) col.put(names.get(i).substring(category.length() + 1), i);
            if (category.equals("_atom_site") && !col.containsKey("cartn_x") && col.containsKey("fract_x")) makeCell();
        }
        String[] row = new String[n];
        int filled = 0;
        while ((w = word()) != null) {
            if (keyword(w)) { unread(w); break; }
            row[filled++] = value(w);
            if (filled == n) {
                filled = 0;
                if (wanted) row(category, col, row);
                if (full) return;
            }
        }
        if (filled != 0) s.problem(p.line(), "the last row of the table " + names.get(0) + " has " + filled + " of " + n + " values");
    }

    private void endBlock() {
        // a table with a single row is written without loop_
        for (String category : new String[]{"_atom_site", "_chem_comp_atom", "_chem_comp_bond", "_struct_conf", "_struct_sheet_range", "_pdbx_struct_mod_residue"}) {
            Map<String, Integer> col = new HashMap<>();
            List<String> row = new ArrayList<>();
            for (Map.Entry<String, String> e : single.entrySet()) if (e.getKey().startsWith(category + ".")) { col.put(e.getKey().substring(category.length() + 1), row.size()); row.add(e.getValue()); }
            if (!row.isEmpty() && !full) row(category, col, row.toArray(new String[0]));
        }
        for (String k : single.keySet()) if (k.startsWith("_ma_qa_metric")) s.predicted = true;
        if (s.title.isEmpty()) s.title = first("_struct.title", "_chemical_name_common", "_chemical_name_systematic", "_chem_comp.name").replace('\n', ' ');
        info("PDB entry", "_entry.id");
        info("Method", "_exptl.method");
        info("Resolution (angstrom)", "_refine.ls_d_res_high", "_em_3d_reconstruction.resolution");
        info("Formula", "_chemical_formula_sum", "_chem_comp.formula");
        info("Space group", "_symmetry.space_group_name_h-m", "_space_group_name_h-m_alt", "_symmetry_space_group_name_h-m");
        if (!cell("length_a").isEmpty()) s.info.add("Unit cell: " + String.join(" ", cell("length_a"), cell("length_b"), cell("length_c"), cell("angle_alpha"), cell("angle_beta"), cell("angle_gamma")));
        if (cell != null) s.info.add("Only the atoms listed in the file are shown, without their symmetry copies");
        single.clear(); models.clear(); byName.clear(); cell = null; component = null;
    }

    private String cell(String key) { return first("_cell." + key, "_cell_" + key); }

    private void info(String label, String... keys) {
        String v = first(keys);
        if (!v.isEmpty() && s.info.size() < 40) s.info.add(label + ": " + v.replace('\n', ' '));
    }

    private String first(String... keys) {
        for (String k : keys) { String v = single.get(k); if (v != null && !v.isEmpty()) return v; }
        return "";
    }

    private static String get(Map<String, Integer> col, String[] row, String... names) {
        for (String n : names) { Integer i = col.get(n); if (i != null && !row[i].isEmpty()) return row[i]; }
        return "";
    }

    /** 1.234(5) means 1.234 with an uncertainty. */
    private static float num(String t) {
        int i = t.indexOf('(');
        return MolParser.number(i > 0 ? t.substring(0, i) : t);
    }

    private static int whole(String t) { try { return Integer.parseInt(t); } catch (NumberFormatException e) { return Integer.MIN_VALUE; } }

    private void makeCell() {
        try {
            double a = num(cell("length_a")), b = num(cell("length_b")), c = num(cell("length_c"));
            double al = Math.toRadians(num(cell("angle_alpha"))), be = Math.toRadians(num(cell("angle_beta"))), ga = Math.toRadians(num(cell("angle_gamma")));
            double cx = c * Math.cos(be), cy = c * (Math.cos(al) - Math.cos(be) * Math.cos(ga)) / Math.sin(ga);
            cell = new double[][]{{a, b * Math.cos(ga), cx}, {0, b * Math.sin(ga), cy}, {0, 0, Math.sqrt(Math.max(0, c * c - cx * cx - cy * cy))}};
        } catch (NumberFormatException e) { s.problem(p.line(), "the atoms are fractions of the unit cell, but the cell is missing or comes later in the file"); }
    }

    private void row(String category, Map<String, Integer> col, String[] r) {
        switch (category) {
            case "_atom_site" -> atom(col, r);
            case "_chem_comp_atom" -> component(col, r);
            case "_chem_comp_bond" -> {
                Integer a = byName.get(get(col, r, "atom_id_1")), b = byName.get(get(col, r, "atom_id_2"));
                if (component == null || a == null || b == null || a.equals(b)) return;
                String o = get(col, r, "value_order", "type").toUpperCase(Locale.ROOT);
                component.bonds.add(new Frame.Bond(a, b, o.startsWith("DOUB") ? 2 : o.startsWith("TRIP") ? 3 : o.startsWith("AROM") ? 4 : 1));
                component.bondsFromFile = true;
            }
            case "_pdbx_struct_mod_residue" -> {
                String of = get(col, r, "parent_comp_id");
                if (!of.isEmpty()) s.parent(get(col, r, "auth_comp_id", "label_comp_id"), of);
            }
            case "_struct_conf" -> { if (get(col, r, "conf_type_id").startsWith("HELX")) span('H', col, r); }
            default -> span('E', col, r);
        }
    }

    private void span(char kind, Map<String, Integer> col, String[] r) {
        int a = whole(get(col, r, "beg_auth_seq_id", "beg_label_seq_id")), b = whole(get(col, r, "end_auth_seq_id", "end_label_seq_id"));
        if (a != Integer.MIN_VALUE && b != Integer.MIN_VALUE) s.spans.add(new Structure.Span(kind, get(col, r, "beg_auth_asym_id", "beg_label_asym_id"), a, b));
    }

    private void component(Map<String, Integer> col, String[] r) {
        // measured position, position of a monomer library, or ideal position; without any there is nothing to draw
        String k = !get(col, r, "model_cartn_x").isEmpty() ? "model_cartn_" : !get(col, r, "x").isEmpty() ? "" : "pdbx_model_cartn_";
        String end = k.startsWith("pdbx") ? "_ideal" : "";
        if (get(col, r, k + "x" + end).isEmpty()) return;
        Atom a = new Atom();
        try { a.x = num(get(col, r, k + "x" + end)); a.y = num(get(col, r, k + "y" + end)); a.z = num(get(col, r, k + "z" + end)); }
        catch (NumberFormatException e) { s.problem(p.line(), "the position of an atom is not three numbers"); return; }
        a.name = get(col, r, "atom_id"); a.res = get(col, r, "comp_id"); a.element = Elements.symbol(get(col, r, "type_symbol")); a.het = true;
        if (component == null) { s.frames.add(component = new Frame()); component.name = a.res.isEmpty() ? block : a.res; }
        a.serial = String.valueOf(component.atoms.size() + 1);
        if (!p.add(component, a)) { full = true; return; }
        byName.put(a.name, component.atoms.size() - 1);
    }

    private void atom(Map<String, Integer> col, String[] r) {
        Atom a = new Atom();
        boolean cartesian = col.containsKey("cartn_x");
        try {
            if (cartesian) { a.x = num(get(col, r, "cartn_x")); a.y = num(get(col, r, "cartn_y")); a.z = num(get(col, r, "cartn_z")); }
            else {
                // some crystals list atoms without a position, for example hydrogens that were not found
                if (cell == null || get(col, r, "fract_x").isEmpty()) return;
                double u = num(get(col, r, "fract_x")), v = num(get(col, r, "fract_y")), w = num(get(col, r, "fract_z"));
                a.x = (float) (cell[0][0] * u + cell[0][1] * v + cell[0][2] * w);
                a.y = (float) (cell[1][1] * v + cell[1][2] * w);
                a.z = (float) (cell[2][2] * w);
            }
        } catch (NumberFormatException e) { s.problem(p.line(), "the position of an atom is not three numbers"); return; }
        a.het = get(col, r, "group_pdb").equals("HETATM");
        a.serial = get(col, r, "id");
        a.name = get(col, r, "auth_atom_id", "label_atom_id", "label");
        a.res = get(col, r, "auth_comp_id", "label_comp_id");
        a.chain = get(col, r, "auth_asym_id", "label_asym_id");
        a.seq = whole(get(col, r, "auth_seq_id", "label_seq_id"));
        a.hasSeq = a.seq != Integer.MIN_VALUE;
        if (!a.hasSeq) a.seq = 0;
        a.ins = get(col, r, "pdbx_pdb_ins_code");
        a.alt = get(col, r, "label_alt_id");
        a.element = Elements.symbol(get(col, r, "type_symbol"));
        if (a.element.isEmpty()) a.element = Elements.guess(a.name, a.res);
        try {
            String o = get(col, r, "occupancy"), b = get(col, r, "b_iso_or_equiv", "u_iso_or_equiv"), q = get(col, r, "pdbx_formal_charge");
            if (!o.isEmpty()) a.occupancy = num(o);
            if (!b.isEmpty()) a.b = num(b);
            // crystals of small molecules give U; B is 8 pi^2 times as much
            if (!b.isEmpty() && get(col, r, "b_iso_or_equiv").isEmpty()) a.b *= (float) (8 * Math.PI * Math.PI);
            if (!q.isEmpty()) a.charge = Math.round(num(q));
        } catch (NumberFormatException x) { s.problem(p.line(), "occupancy, B or charge is not a number"); }
        String m = get(col, r, "pdbx_pdb_model_num");
        Frame f = models.get(m);
        if (f == null) {
            s.frames.add(f = new Frame());
            f.name = m.isEmpty() ? block : "Model " + m;
            models.put(m, f);
        }
        if (!p.add(f, a)) full = true;
    }
}
