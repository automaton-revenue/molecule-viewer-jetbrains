package lab.molecules.core;

/** One atom; positions in angstrom. */
public final class Atom {
    public String serial = "", name = "", element = "", res = "", chain = "", ins = "", alt = "";
    public int seq, charge;
    public boolean hasSeq, het;
    public float x, y, z, occupancy = 1, b;

    public String residue() { return res + (hasSeq ? " " + seq + ins : ""); }
    public boolean hydrogen() { return element.equals("H") || element.equals("D"); }
    public boolean water() { return res.equals("HOH") || res.equals("WAT") || res.equals("SOL") || res.equals("DOD") || res.startsWith("TIP"); }
    public float distance(Atom o) { float a = x - o.x, c = y - o.y, d = z - o.z; return (float) Math.sqrt(a * a + c * c + d * d); }
}
