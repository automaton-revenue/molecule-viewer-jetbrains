package lab.molecules.core;

import java.util.HashMap;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;

/** Which atoms of the usual amino acids and nucleotides, and of heme, are bound, by their names. Old or coarse structures are too distorted to tell it from distances. */
final class Known {
    private record Residue(Set<String> atoms, Set<String> bonds) {}

    private static final Map<Character, Residue> AMINO = new HashMap<>(), BASE = new HashMap<>();
    /** Heme, as the component dictionary of the PDB lists it. */
    private static final Residue HEME = residue("CHA-C1A CHA-C4D CHB-C4A CHB-C1B CHC-C4B CHC-C1C CHD-C4C CHD-C1D C1A-C2A C1A-NA C2A-C3A C2A-CAA C3A-C4A C3A-CMA C4A-NA CAA-CBA CBA-CGA CGA-O1A "
        + "CGA-O2A C1B-C2B C1B-NB C2B-C3B C2B-CMB C3B-C4B C3B-CAB C4B-NB CAB-CBB C1C-C2C C1C-NC C2C-C3C C2C-CMC C3C-C4C C3C-CAC C4C-NC CAC-CBC C1D-C2D "
        + "C1D-ND C2D-C3D C2D-CMD C3D-C4D C3D-CAD C4D-ND CAD-CBD CBD-CGD CGD-O1D CGD-O2D FE-NA FE-NB FE-NC FE-ND");
    static {
        String main = "N-CA CA-C C-O C-OXT ", ring = "CA-CB CB-CG CG-CD1 CG-CD2 CD1-CE1 CD2-CE2 CE1-CZ CE2-CZ";
        put(AMINO, "G", main);
        put(AMINO, "A", main + "CA-CB");
        put(AMINO, "S", main + "CA-CB CB-OG");
        put(AMINO, "C", main + "CA-CB CB-SG");
        put(AMINO, "T", main + "CA-CB CB-OG1 CB-CG2");
        put(AMINO, "V", main + "CA-CB CB-CG1 CB-CG2");
        put(AMINO, "L", main + "CA-CB CB-CG CG-CD1 CG-CD2");
        put(AMINO, "I", main + "CA-CB CB-CG1 CB-CG2 CG1-CD1 CG1-CD");
        put(AMINO, "M", main + "CA-CB CB-CG CG-SD SD-CE CG-SE SE-CE");
        put(AMINO, "P", main + "CA-CB CB-CG CG-CD CD-N");
        put(AMINO, "F", main + ring);
        put(AMINO, "Y", main + ring + " CZ-OH");
        put(AMINO, "W", main + "CA-CB CB-CG CG-CD1 CG-CD2 CD1-NE1 NE1-CE2 CD2-CE2 CD2-CE3 CE3-CZ3 CZ3-CH2 CH2-CZ2 CZ2-CE2");
        put(AMINO, "H", main + "CA-CB CB-CG CG-ND1 CG-CD2 ND1-CE1 CE1-NE2 NE2-CD2");
        put(AMINO, "D", main + "CA-CB CB-CG CG-OD1 CG-OD2");
        put(AMINO, "N", main + "CA-CB CB-CG CG-OD1 CG-ND2");
        put(AMINO, "E", main + "CA-CB CB-CG CG-CD CD-OE1 CD-OE2");
        put(AMINO, "Q", main + "CA-CB CB-CG CG-CD CD-OE1 CD-NE2");
        put(AMINO, "K", main + "CA-CB CB-CG CG-CD CD-CE CE-NZ");
        put(AMINO, "R", main + "CA-CB CB-CG CG-CD CD-NE NE-CZ CZ-NH1 CZ-NH2");
        put(AMINO, "U", main + "CA-CB CB-SE");
        String sugar = "P-OP1 P-OP2 P-OP3 P-O1P P-O2P P-O3P P-O5' O5'-C5' C5'-C4' C4'-O4' C4'-C3' C3'-O3' C3'-C2' C2'-C1' C1'-O4' C2'-O2' ";
        put(BASE, "AG", sugar + "N9-C8 C8-N7 N7-C5 C5-C6 C6-N1 N1-C2 C2-N3 N3-C4 C4-C5 C4-N9 C1'-N9 C6-N6 C6-O6 C2-N2");
        put(BASE, "CTU", sugar + "N1-C2 C2-O2 C2-N3 N3-C4 C4-C5 C5-C6 C6-N1 C1'-N1 C4-N4 C4-O4 C5-C7 C5-C5M");
    }

    private Known() {}

    private static void put(Map<Character, Residue> m, String letters, String bonds) {
        Residue r = residue(bonds);
        for (char c : letters.toCharArray()) m.put(c, r);
    }

    private static Residue residue(String bonds) {
        Residue r = new Residue(new HashSet<>(), new HashSet<>());
        for (String b : bonds.trim().split(" ")) {
            int i = b.indexOf('-');
            String x = b.substring(0, i), y = b.substring(i + 1);
            r.atoms.add(x); r.atoms.add(y); r.bonds.add(b); r.bonds.add(y + "-" + x);
        }
        return r;
    }

    /** For two atoms of one residue: true or false when the names say it, null when only the distance can. */
    static Boolean bound(Atom a, Atom b) {
        Character c = Polymer.amino(a.res);
        Residue r = a.res.equals("HEM") ? HEME : c != null ? AMINO.get(c) : (c = Polymer.base(a.res)) != null ? BASE.get(c) : null;
        if (r == null) return null;
        String x = a.name.replace('*', '\''), y = b.name.replace('*', '\'');
        return r.atoms.contains(x) && r.atoms.contains(y) ? r.bonds.contains(x + "-" + y) : null;
    }

    /** For two atoms of different residues: the carbonyl oxygen of an amino acid is never bound to another one, and C goes to N, not to CA. */
    static boolean never(Atom a, Atom b) {
        if (!(a.name.equals("O") || b.name.equals("O") || a.name.equals("C") && b.name.equals("CA") || a.name.equals("CA") && b.name.equals("C"))) return false;
        return Polymer.amino(a.res) != null && Polymer.amino(b.res) != null;
    }

    /** The bond that links two neighbours in a protein chain. */
    static boolean peptide(Atom a, Atom b) {
        if (a.name.equals("N") && b.name.equals("C")) return peptide(b, a);
        return a.name.equals("C") && b.name.equals("N") && a.hasSeq && b.hasSeq && b.seq == a.seq + 1 && a.chain.equals(b.chain) && Polymer.amino(a.res) != null && Polymer.amino(b.res) != null;
    }
}
