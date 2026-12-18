package lab.molecules.core;

import java.util.HashMap;
import java.util.Map;
import java.util.Set;

/** Names of amino acids and nucleotides. */
public final class Polymer {
    private static final Map<String, Character> AMINO = new HashMap<>(), BASE = new HashMap<>(), CHANGED = new HashMap<>();
    static {
        fill(AMINO, "ALA A ARG R ASN N ASP D CYS C GLN Q GLU E GLY G HIS H ILE I LEU L LYS K MET M PHE F PRO P SER S THR T TRP W TYR Y VAL V MSE M SEC U PYL O "
            + "HID H HIE H HIP H HSD H HSE H HSP H CYX C CYM C ASH D GLH E LYN K");
        fill(BASE, "A A C C G G U U I I T T DA A DC C DG G DT T DU U DI I RA A RC C RG G RU U ADE A CYT C GUA G URA U THY T");
        // the usual changed residues, for files that do not say from what they were made
        fill(CHANGED, "SEP S TPO T PTR Y HYP P CSO C CME C MLY K M3L K ALY K KCX K LLP K PCA E "
            + "PSU U H2U U 5MU U OMU U 4SU U 5MC C OMC C 2MG G M2G G 7MG G OMG G YG G YYG G 1MA A 6MA A 5CM C");
    }

    private Polymer() {}

    private static void fill(Map<String, Character> m, String t) { String[] p = t.split(" "); for (int i = 0; i < p.length; i += 2) m.put(p[i], p[i + 1].charAt(0)); }

    /** Simulation programs mark the ends of a chain: NALA, CALA, DA5, U3. */
    private static Character find(String res) {
        Character c = amino(res);
        return c != null ? c : base(res);
    }

    static Character amino(String res) {
        Character c = AMINO.get(res);
        return c == null && res.length() == 4 && (res.charAt(0) == 'N' || res.charAt(0) == 'C') ? AMINO.get(res.substring(1)) : c;
    }

    static Character base(String res) {
        Character c = BASE.get(res);
        return c == null && res.length() > 1 && (res.endsWith("5") || res.endsWith("3")) ? BASE.get(res.substring(0, res.length() - 1)) : c;
    }

    public static boolean isPolymer(String res) { return find(res) != null; }
    static boolean rare(String res) { return res.equals("MSE") || res.equals("SEC") || res.equals("PYL"); }

    /** One letter; for a changed residue that of the residue it was made from, X when that is unknown. */
    public static char letter(String res, Map<String, String> parents) {
        Character c = find(res);
        if (c == null && parents.containsKey(res)) c = find(parents.get(res));
        if (c == null) c = CHANGED.get(res);
        return c != null ? c : 'X';
    }
}
