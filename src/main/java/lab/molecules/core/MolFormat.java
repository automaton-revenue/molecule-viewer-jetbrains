package lab.molecules.core;

import java.util.Locale;

public enum MolFormat {
    PDB("pdb", "ent", "pdbqt"), PQR("pqr"), CIF("cif", "mmcif", "mcif"), SDF("sdf", "mol", "sd"), MOL2("mol2"), GRO("gro"), XYZ("xyz");

    private final String[] extensions;
    MolFormat(String... e) { extensions = e; }

    public static MolFormat byName(String file) {
        String n = file.toLowerCase(Locale.ROOT);
        if (n.endsWith(".gz")) n = n.substring(0, n.length() - 3);
        String e = n.substring(n.lastIndexOf('.') + 1);
        for (MolFormat f : values()) for (String x : f.extensions) if (x.equals(e)) return f;
        return null;
    }
}
