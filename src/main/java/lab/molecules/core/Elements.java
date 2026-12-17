package lab.molecules.core;

import java.util.HashMap;
import java.util.Locale;
import java.util.Map;

/** Covalent radii in angstrom (rounded, after Cordero et al. 2008) and display colours. */
public final class Elements {
    private static final Map<String, Float> RADIUS = new HashMap<>();
    private static final Map<String, Integer> COLOR = new HashMap<>();
    static {
        String r = "H .31 D .31 He .28 Li 1.28 Be .96 B .84 C .76 N .71 O .66 F .57 Ne .58 Na 1.66 Mg 1.41 Al 1.21 Si 1.11 P 1.07 S 1.05 Cl 1.02 Ar 1.06 K 2.03 Ca 1.76 "
            + "Sc 1.7 Ti 1.6 V 1.53 Cr 1.39 Mn 1.39 Fe 1.32 Co 1.26 Ni 1.24 Cu 1.32 Zn 1.22 Ga 1.22 Ge 1.2 As 1.19 Se 1.2 Br 1.2 Kr 1.16 Rb 2.2 Sr 1.95 Y 1.9 Zr 1.75 Nb 1.64 Mo 1.54 "
            + "Tc 1.47 Ru 1.46 Rh 1.42 Pd 1.39 Ag 1.45 Cd 1.44 In 1.42 Sn 1.39 Sb 1.39 Te 1.38 I 1.39 Xe 1.4 Cs 2.44 Ba 2.15 La 2.07 Ce 2.04 Pr 2.03 Nd 2.01 Pm 1.99 Sm 1.98 Eu 1.98 "
            + "Gd 1.96 Tb 1.94 Dy 1.92 Ho 1.92 Er 1.89 Tm 1.9 Yb 1.87 Lu 1.87 Hf 1.75 Ta 1.7 W 1.62 Re 1.51 Os 1.44 Ir 1.41 Pt 1.36 Au 1.36 Hg 1.32 Tl 1.45 Pb 1.46 Bi 1.48 Po 1.4 "
            + "At 1.5 Rn 1.5 Fr 2.6 Ra 2.21 Ac 2.15 Th 2.06 Pa 2 U 1.96 Np 1.9 Pu 1.87 Am 1.8 Cm 1.69";
        String[] p = r.split(" ");
        for (int i = 0; i < p.length; i += 2) RADIUS.put(p[i], Float.valueOf(p[i + 1]));
        Object[] c = {"H", 0xe6e6e6, "D", 0xe6e6e6, "C", 0x8f9399, "N", 0x3f62e0, "O", 0xe0402f, "F", 0x7fd14a, "P", 0xf08a24, "S", 0xe3c12f, "Cl", 0x35c43a, "Br", 0xa5402f, "I", 0x8f35a8,
            "Na", 0xa066e8, "K", 0x8f4fd0, "Mg", 0x5fb82e, "Ca", 0x4fae4a, "Fe", 0xdb6a35, "Zn", 0x7d80b0, "Cu", 0xc8803a, "Mn", 0x9c7ac7, "Co", 0xe08fa0, "Ni", 0x50b050, "Se", 0xe09a20,
            "B", 0xf0b0a8, "Si", 0xd8bd96, "Au", 0xe8c030, "Ag", 0xb8b8c0, "Pt", 0xc0c0d0};
        for (int i = 0; i < c.length; i += 2) COLOR.put((String) c[i], (Integer) c[i + 1]);
    }

    private Elements() {}

    public static float radius(String e) { return RADIUS.getOrDefault(e, 1.0f); }
    public static int color(String e) { return COLOR.getOrDefault(e, 0xd070b0); }
    /** Radius of the ball in the space filling picture, close to the van der Waals radius. */
    public static float ball(String e) { return e.equals("H") || e.equals("D") ? 1.15f : Math.min(2.3f, 0.95f + radius(e)); }

    /** "CL" and "Cl-" become "Cl"; what follows the letters is dropped. Unknown symbols give "". */
    public static String symbol(String s) {
        int n = 0;
        while (n < s.length() && Character.isLetter(s.charAt(n))) n++;
        if (n == 0) return "";
        String e = s.substring(0, 1).toUpperCase(Locale.ROOT) + s.substring(1, n).toLowerCase(Locale.ROOT);
        return RADIUS.containsKey(e) ? e : "";
    }

    /** Element from an atom name: "CA" is a carbon inside a residue and calcium only when the residue is calcium. */
    static String guess(String atomName, String residue) {
        int i = 0;
        while (i < atomName.length() && !Character.isLetter(atomName.charAt(i))) i++;
        int j = i;
        while (j < atomName.length() && Character.isLetter(atomName.charAt(j))) j++;
        String letters = atomName.substring(i, j), res = residue.toUpperCase(Locale.ROOT);
        if (letters.isEmpty()) return "";
        String two = symbol(letters.substring(0, Math.min(2, letters.length())));
        if (two.length() == 2 && (two.equals("Cl") || two.equals("Br") || res.startsWith(two.toUpperCase(Locale.ROOT)) && res.length() <= 3 && !Polymer.isPolymer(res))) return two;
        return symbol(letters.substring(0, 1));
    }
}
