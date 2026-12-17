package lab.molecules.core;

import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** One model of a structure, one step of a trajectory or one molecule of a collection. */
public final class Frame {
    /** order: 1, 2, 3, 4 = aromatic */
    public record Bond(int a, int b, int order) {}

    public String name = "";
    public final List<Atom> atoms = new ArrayList<>();
    public final List<Bond> bonds = new ArrayList<>();
    /** True when the file lists all bonds itself; otherwise they follow from distances. */
    public boolean bondsFromFile;
    public final Map<String, String> props = new LinkedHashMap<>();
}
