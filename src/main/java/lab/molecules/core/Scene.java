package lab.molecules.core;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** The balls, sticks and ribbons that make up one picture of one frame. */
public final class Scene {
    public enum Style { CARTOON("Cartoon"), BALLS("Ball and stick"), STICKS("Sticks"), SPHERES("Spheres");
        private final String label; Style(String l) { label = l; } @Override public String toString() { return label; } }
    public enum Paint { CHAIN("Chain"), ELEMENT("Element"), KIND("Helix and strand"), B("B value"), POSITION("Position in chain");
        private final String label; Paint(String l) { label = l; } @Override public String toString() { return label; } }

    private static final int[] CHAIN = {0x4c8fd6, 0xe08a3c, 0x57ab5a, 0xc9576b, 0x9a6fd0, 0x3fb0ac, 0xd0a92f, 0x8a6d5b, 0xd977b5, 0x7f9c3a, 0x5f7bd9, 0xb06a3a};
    static final int HELIX = 0xd9566b, STRAND = 0xe0b03a, COIL = 0x9aa5b1, NUCLEIC = 0x6f8fd8, PAIR = 0x9aa5b1;

    /** x, y, z, radius */
    float[] balls = new float[64];
    int[] ballColor = new int[16], ballAtom = new int[16];
    int ballCount;
    /** ax, ay, az, bx, by, bz, radius */
    float[] sticks = new float[112];
    int[] stickColor = new int[16], stickAtom = new int[16];
    int stickCount;
    /** Corner: x, y, z, nx, ny, nz */
    float[] corners = new float[600];
    int cornerCount;
    int[] triangles = new int[300], triangleColor = new int[100], triangleAtom = new int[100];
    int triangleCount;

    public final float[] center = new float[3];
    public float size = 1;
    /** The first view: the longest direction across, the shortest towards the eye. Flat drawings stay as they were drawn. */
    public float[] axes = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    /** Half the width and half the height in that view. */
    public float wide = 1, high = 1;
    private final Frame f;
    private final int[] color;

    public Scene(Structure s, Frame f, List<Frame.Bond> bonds, Chains chains, Style style, Paint paint, boolean water) { this(s, f, bonds, chains, style, paint, water, true); }

    public Scene(Structure s, Frame f, List<Frame.Bond> bonds, Chains chains, Style style, Paint paint, boolean water, boolean hydrogens) {
        this.f = f;
        int n = f.atoms.size();
        color = colors(s, f, chains, paint);
        boolean[] shown = new boolean[n], polymer = new boolean[n];
        Arrays.fill(shown, true);
        if (!water) for (int i = 0; i < n; i++) if (f.atoms.get(i).water()) shown[i] = false;
        if (!hydrogens) for (int i = 0; i < n; i++) if (f.atoms.get(i).hydrogen()) shown[i] = false;
        // a file with nothing but water shows its water
        boolean none = true;
        for (boolean b : shown) if (b) { none = false; break; }
        if (none) Arrays.fill(shown, true);
        frameOf(shown);
        if (style == Style.CARTOON) {
            Map<String, Boolean> inRun = new HashMap<>();
            for (Chains.Run r : chains.runs) { for (Chains.Residue x : r.residues()) inRun.put(key(x.first), x.nucleic); ribbon(r); }
            // the two halves of a base pair, joined by a thinner stick
            for (Chains.Pair p : chains.pairs) {
                Atom a = f.atoms.get(p.a()), b = f.atoms.get(p.b());
                if (inRun.containsKey(key(a)) && inRun.containsKey(key(b))) stick(a.x, a.y, a.z, b.x, b.y, b.z, 0.1f, PAIR, p.a());
            }
            for (int i = 0; i < n; i++) if (inRun.containsKey(key(f.atoms.get(i)))) { polymer[i] = true; shown[i] = false; }
        }
        float stick = style == Style.STICKS ? 0.2f : 0.13f;
        Set<Integer> bound = new HashSet<>();
        // two neighbours of each atom are enough to find the plane of a double bond
        int[][] near = new int[2][n];
        Arrays.fill(near[0], -1); Arrays.fill(near[1], -1);
        for (Frame.Bond b : bonds) { neighbour(near, b.a(), b.b()); neighbour(near, b.b(), b.a()); }
        if (style != Style.SPHERES) for (Frame.Bond b : bonds) {
            if (!shown[b.a()] || !shown[b.b()]) {
                // a ligand or sugar bound to the chain keeps its last bond
                if (style == Style.CARTOON && shown[b.a()] != shown[b.b()] && (polymer[b.a()] || polymer[b.b()])) bond(b, 1, stick, near);
                continue;
            }
            bound.add(b.a()); bound.add(b.b());
            bond(b, b.order(), stick, near);
        }
        for (int i = 0; i < n; i++) {
            if (!shown[i]) continue;
            Atom a = f.atoms.get(i);
            float r = style == Style.SPHERES ? Elements.ball(a.element) : !bound.contains(i) ? a.water() ? 0.3f : 0.55f : style == Style.STICKS ? stick : a.hydrogen() ? 0.2f : 0.32f;
            ball(a.x, a.y, a.z, r, color[i], i);
        }
    }

    private static void neighbour(int[][] near, int a, int b) { if (near[0][a] < 0) near[0][a] = b; else if (near[1][a] < 0) near[1][a] = b; }
    private static int third(int[][] near, int a, int not) { return near[0][a] != not && near[0][a] >= 0 ? near[0][a] : near[1][a]; }

    private static String key(Atom a) { return a.chain + '/' + a.seq + '/' + a.ins + '/' + a.res; }

    /** Direction, center and size of what is shown. */
    private void frameOf(boolean[] shown) {
        double[] mean = new double[3];
        double[][] m = new double[3][3];
        float low = Float.MAX_VALUE, top = -Float.MAX_VALUE;
        int n = 0;
        for (int i = 0; i < shown.length; i++) if (shown[i]) {
            Atom a = f.atoms.get(i);
            mean[0] += a.x; mean[1] += a.y; mean[2] += a.z;
            low = Math.min(low, a.z); top = Math.max(top, a.z);
            n++;
        }
        if (n == 0) return;
        for (int k = 0; k < 3; k++) mean[k] /= n;
        if (top - low > 0.01f) {
            for (int i = 0; i < shown.length; i++) if (shown[i]) {
                Atom a = f.atoms.get(i);
                double[] p = {a.x - mean[0], a.y - mean[1], a.z - mean[2]};
                for (int r = 0; r < 3; r++) for (int c = 0; c < 3; c++) m[r][c] += p[r] * p[c];
            }
            axes = mainAxes(m);
        }
        float[] lo = {Float.MAX_VALUE, Float.MAX_VALUE, Float.MAX_VALUE}, hi = {-Float.MAX_VALUE, -Float.MAX_VALUE, -Float.MAX_VALUE};
        for (int i = 0; i < shown.length; i++) if (shown[i]) {
            Atom a = f.atoms.get(i);
            for (int k = 0; k < 3; k++) { float p = axes[3 * k] * a.x + axes[3 * k + 1] * a.y + axes[3 * k + 2] * a.z; lo[k] = Math.min(lo[k], p); hi[k] = Math.max(hi[k], p); }
        }
        for (int k = 0; k < 3; k++) center[k] = (axes[k] * (lo[0] + hi[0]) + axes[3 + k] * (lo[1] + hi[1]) + axes[6 + k] * (lo[2] + hi[2])) / 2;
        wide = (hi[0] - lo[0]) / 2 + 1.5f;
        high = (hi[1] - lo[1]) / 2 + 1.5f;
        float far = 0;
        for (int i = 0; i < shown.length; i++) if (shown[i]) {
            Atom a = f.atoms.get(i);
            float x = a.x - center[0], y = a.y - center[1], z = a.z - center[2];
            far = Math.max(far, x * x + y * y + z * z);
        }
        size = (float) Math.sqrt(far) + 1.5f;
    }

    /** Rows: the directions of largest, middle and smallest spread, always a turn and never a mirror (Jacobi's method). */
    static float[] mainAxes(double[][] m) {
        double[][] v = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        for (int round = 0; round < 30; round++) for (int p = 0; p < 2; p++) for (int q = p + 1; q < 3; q++) {
            if (Math.abs(m[p][q]) <= 1e-12 * (Math.abs(m[p][p]) + Math.abs(m[q][q]))) continue;
            double a = 0.5 * Math.atan2(2 * m[p][q], m[q][q] - m[p][p]), c = Math.cos(a), s = Math.sin(a);
            for (int k = 0; k < 3; k++) { double x = m[k][p], y = m[k][q]; m[k][p] = c * x - s * y; m[k][q] = s * x + c * y; }
            for (int k = 0; k < 3; k++) { double x = m[p][k], y = m[q][k]; m[p][k] = c * x - s * y; m[q][k] = s * x + c * y; }
            for (int k = 0; k < 3; k++) { double x = v[k][p], y = v[k][q]; v[k][p] = c * x - s * y; v[k][q] = s * x + c * y; }
        }
        int one = 0, two = 1, three = 2, t;
        if (m[two][two] > m[one][one]) { t = one; one = two; two = t; }
        if (m[three][three] > m[one][one]) { t = one; one = three; three = t; }
        if (m[three][three] > m[two][two]) two = three;
        float[] o = new float[9];
        // of the two ways to point, take the one nearer to the file's own x and y
        double sx = v[0][one] < 0 ? -1 : 1, sy = v[1][two] < 0 ? -1 : 1;
        for (int k = 0; k < 3; k++) { o[k] = (float) (sx * v[k][one]); o[3 + k] = (float) (sy * v[k][two]); }
        o[6] = o[1] * o[5] - o[2] * o[4]; o[7] = o[2] * o[3] - o[0] * o[5]; o[8] = o[0] * o[4] - o[1] * o[3];
        return o;
    }

    // ---------------------------------------------------------------- colours

    private static int[] colors(Structure s, Frame f, Chains chains, Paint paint) {
        int n = f.atoms.size();
        int[] c = new int[n];
        if (paint == Paint.ELEMENT) { for (int i = 0; i < n; i++) c[i] = Elements.color(f.atoms.get(i).element); return c; }
        if (paint == Paint.B) {
            float lo = Float.MAX_VALUE, hi = -Float.MAX_VALUE;
            for (Atom a : f.atoms) { lo = Math.min(lo, a.b); hi = Math.max(hi, a.b); }
            for (int i = 0; i < n; i++) c[i] = s.predicted ? confidence(f.atoms.get(i).b * (hi <= 1 ? 100 : 1)) : blueWhiteRed(hi - lo < 1e-6 ? 0.5f : (f.atoms.get(i).b - lo) / (hi - lo));
            return c;
        }
        Map<String, Integer> chainColor = new HashMap<>();
        Map<String, Character> kind = new HashMap<>();
        Map<String, Float> place = new HashMap<>();
        for (Atom a : f.atoms) chainColor.computeIfAbsent(a.chain, k -> CHAIN[chainColor.size() % CHAIN.length]);
        for (Chains.Run r : chains.runs) for (Chains.Residue x : r.residues()) kind.put(key(x.first), x.nucleic ? 'N' : x.kind);
        if (paint == Paint.POSITION) {
            Map<String, List<String>> order = new HashMap<>();
            for (Chains.Run r : chains.runs) for (Chains.Residue x : r.residues()) order.computeIfAbsent(r.chain(), k -> new ArrayList<>()).add(key(x.first));
            for (List<String> l : order.values()) for (int i = 0; i < l.size(); i++) place.put(l.get(i), l.size() < 2 ? 0 : i / (l.size() - 1f));
        }
        for (int i = 0; i < n; i++) {
            Atom a = f.atoms.get(i);
            Character k = kind.get(key(a));
            Float p = place.get(key(a));
            boolean tint = a.element.equals("C") && !a.chain.isEmpty() || k != null;
            c[i] = !tint ? Elements.color(a.element)
                : paint == Paint.CHAIN ? a.chain.isEmpty() && !a.element.equals("C") ? Elements.color(a.element) : k != null && !a.element.equals("C") && !a.name.equals("P") ? Elements.color(a.element) : chainColor.get(a.chain)
                : paint == Paint.KIND ? k == null ? Elements.color(a.element) : k == 'H' ? HELIX : k == 'E' ? STRAND : k == 'N' ? NUCLEIC : COIL
                : p == null ? Elements.color(a.element) : rainbow(p);
        }
        return c;
    }

    /** The four bands of the AlphaFold database: above 90, 70, 50, and below. */
    static int confidence(float b) { return b > 90 ? 0x2f62d9 : b > 70 ? 0x65cbf3 : b > 50 ? 0xf2cf2c : 0xf07d45; }

    private static int blueWhiteRed(float t) {
        t = Math.max(0, Math.min(1, t));
        return t < 0.5f ? mix(0x3f62e0, 0xd8dbe0, t * 2) : mix(0xd8dbe0, 0xd8402f, t * 2 - 1);
    }

    private static int rainbow(float t) { return java.awt.Color.HSBtoRGB(0.66f * (1 - t), 0.7f, 0.88f) & 0xffffff; }

    static int mix(int a, int b, float t) {
        int r = 0;
        for (int s = 0; s <= 16; s += 8) r |= Math.round((a >> s & 255) + ((b >> s & 255) - (a >> s & 255)) * t) << s;
        return r;
    }

    // ---------------------------------------------------------------- balls and sticks

    void ball(float x, float y, float z, float r, int rgb, int atom) {
        int i = ballCount++;
        if (i == ballColor.length) { balls = Arrays.copyOf(balls, balls.length * 2); ballColor = Arrays.copyOf(ballColor, i * 2); ballAtom = Arrays.copyOf(ballAtom, i * 2); }
        balls[4 * i] = x; balls[4 * i + 1] = y; balls[4 * i + 2] = z; balls[4 * i + 3] = r;
        ballColor[i] = rgb; ballAtom[i] = atom;
    }

    void stick(float ax, float ay, float az, float bx, float by, float bz, float r, int rgb, int atom) {
        int i = stickCount++;
        if (i == stickColor.length) { sticks = Arrays.copyOf(sticks, sticks.length * 2); stickColor = Arrays.copyOf(stickColor, i * 2); stickAtom = Arrays.copyOf(stickAtom, i * 2); }
        float[] v = {ax, ay, az, bx, by, bz, r};
        System.arraycopy(v, 0, sticks, 7 * i, 7);
        stickColor[i] = rgb; stickAtom[i] = atom;
    }

    /** Two halves, each in the colour of its atom; double and triple bonds as parallel sticks. */
    private void bond(Frame.Bond b, int order, float r, int[][] near) {
        Atom p = f.atoms.get(b.a()), q = f.atoms.get(b.b());
        int lines = order == 4 ? 2 : order;
        float[] side = {0, 0, 0};
        if (lines > 1) {
            float[] d = {q.x - p.x, q.y - p.y, q.z - p.z}, to = {0, 0, 1};
            int third = third(near, b.a(), b.b());
            if (third < 0) third = third(near, b.b(), b.a());
            if (third >= 0) { Atom t = f.atoms.get(third); to = new float[]{t.x - p.x, t.y - p.y, t.z - p.z}; }
            side = across(d, to);
        }
        float gap = lines == 2 ? 0.17f : 0.24f, thin = lines == 1 ? r : r * 0.6f;
        for (int k = 0; k < lines; k++) {
            float o = (k - (lines - 1) / 2f) * gap * (lines == 2 ? 1.3f : 1);
            float w = order == 4 && k == 1 ? thin * 0.6f : thin;
            float ax = p.x + side[0] * o, ay = p.y + side[1] * o, az = p.z + side[2] * o, bx = q.x + side[0] * o, by = q.y + side[1] * o, bz = q.z + side[2] * o;
            float mx = (ax + bx) / 2, my = (ay + by) / 2, mz = (az + bz) / 2;
            stick(ax, ay, az, mx, my, mz, w, color[b.a()], b.a());
            stick(bx, by, bz, mx, my, mz, w, color[b.b()], b.b());
        }
    }

    /** Unit vector at a right angle to d, as close to "to" as possible. */
    private static float[] across(float[] d, float[] to) {
        float dd = dot(d, d);
        float[] v = minus(to, d, dd == 0 ? 0 : dot(to, d) / dd);
        if (dot(v, v) < 1e-4f) {
            float[] t = Math.abs(d[0]) < Math.abs(d[1]) ? new float[]{1, 0, 0} : new float[]{0, 1, 0};
            v = minus(t, d, dd == 0 ? 0 : dot(t, d) / dd);
        }
        return unit(v);
    }

    static float dot(float[] a, float[] b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
    private static float[] minus(float[] a, float[] b, float k) { return new float[]{a[0] - k * b[0], a[1] - k * b[1], a[2] - k * b[2]}; }
    private static float[] cross(float[] a, float[] b) { return new float[]{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
    private static float[] unit(float[] v) { float l = (float) Math.sqrt(dot(v, v)); return l < 1e-6f ? new float[]{0, 0, 1} : new float[]{v[0] / l, v[1] / l, v[2] / l}; }

    // ---------------------------------------------------------------- ribbons

    private float[] at(int atom) { Atom a = f.atoms.get(atom); return new float[]{a.x, a.y, a.z}; }

    private static float width(char kind, boolean nucleic) { return nucleic ? 0.5f : kind == 'H' ? 1.35f : kind == 'E' ? 1.1f : 0.28f; }
    private static float height(char kind, boolean nucleic) { return nucleic ? 0.5f : kind == 'C' ? 0.28f : 0.2f; }

    private void ribbon(Chains.Run run) {
        List<Chains.Residue> r = run.residues();
        int n = r.size(), steps = n > 4000 ? 3 : 7, around = n > 4000 ? 6 : 10;
        float[][] p = new float[n][], side = new float[n][];
        for (int i = 0; i < n; i++) p[i] = at(r.get(i).anchor);
        float[][] raw = p.clone();
        // strands zigzag from residue to residue; their ribbon runs through the middle
        for (int i = 1; i + 1 < n; i++) if (r.get(i).kind == 'E') for (int k = 0; k < 3; k++) { if (k == 0) p[i] = new float[3]; p[i][k] = (raw[i - 1][k] + 2 * raw[i][k] + raw[i + 1][k]) / 4; }
        for (int i = 0; i < n; i++) {
            float[] along = minus(p[Math.min(n - 1, i + 1)], p[Math.max(0, i - 1)], 1), to;
            Chains.Residue x = r.get(i);
            if (x.nucleic && x.baseFrom >= 0 && x.baseTo >= 0) to = minus(at(x.baseTo), at(x.baseFrom), 1);
            else if (!x.nucleic && x.toward >= 0) to = minus(at(x.toward), raw[i], 1);
            else if (i > 0 && i + 1 < n) to = cross(minus(raw[i], raw[i - 1], 1), minus(raw[i + 1], raw[i], 1));
            else to = new float[]{0.3f, 0.5f, 0.8f};
            side[i] = across(along, to);
            if (i > 0 && dot(side[i], side[i - 1]) < 0) for (int k = 0; k < 3; k++) side[i][k] = -side[i][k];
        }
        int before = -1;
        for (int i = 0; i + 1 < n; i++) {
            Chains.Residue a = r.get(i), b = r.get(i + 1);
            boolean arrow = a.kind == 'E' && b.kind == 'E' && (i + 2 == n || r.get(i + 2).kind != 'E');
            float[] p0 = p[Math.max(0, i - 1)], p1 = p[i], p2 = p[i + 1], p3 = p[Math.min(n - 1, i + 2)];
            for (int k = arrow || i == 0 ? 0 : 1; k <= steps; k++) {
                float t = k / (float) steps, u = t * t * (3 - 2 * t);
                float[] c = new float[3], d = new float[3], w = new float[3];
                for (int q = 0; q < 3; q++) {
                    float m1 = (p2[q] - p0[q]) / 2, m2 = (p3[q] - p1[q]) / 2, e = p2[q] - p1[q];
                    c[q] = p1[q] + t * (m1 + t * (3 * e - 2 * m1 - m2 + t * (m1 + m2 - 2 * e)));
                    d[q] = m1 + t * (2 * (3 * e - 2 * m1 - m2) + 3 * t * (m1 + m2 - 2 * e));
                    w[q] = side[i][q] + (side[i + 1][q] - side[i][q]) * t;
                }
                float[] wide = across(d, w), up = unit(cross(d, wide));
                float half = arrow ? 1.75f + (0.2f - 1.75f) * t : width(a.kind, a.nucleic) + (width(b.kind, b.nucleic) - width(a.kind, a.nucleic)) * u;
                float high = height(a.kind, a.nucleic) + (height(b.kind, b.nucleic) - height(a.kind, a.nucleic)) * u;
                int ring = ring(c, wide, up, half, high, around);
                if (before >= 0) {
                    int atom = t <= 0.5f ? a.anchor : b.anchor;
                    tube(before, ring, around, color[atom], atom);
                } else cap(ring, around, color[a.anchor], a.anchor);
                before = ring;
            }
        }
        cap(before, around, color[r.get(n - 1).anchor], r.get(n - 1).anchor);
        for (Chains.Residue x : r) if (x.nucleic && x.baseFrom >= 0 && x.baseTo >= 0) {
            float[] a = at(x.anchor), c = at(x.baseFrom), b = at(x.baseTo);
            stick(a[0], a[1], a[2], c[0], c[1], c[2], 0.25f, color[x.anchor], x.anchor);
            stick(c[0], c[1], c[2], b[0], b[1], b[2], 0.25f, color[x.anchor], x.anchor);
            // sticks are open tubes: close the bend and the end
            ball(c[0], c[1], c[2], 0.25f, color[x.anchor], x.anchor);
            ball(b[0], b[1], b[2], 0.25f, color[x.anchor], x.anchor);
        }
    }

    private int ring(float[] c, float[] wide, float[] up, float half, float high, int around) {
        int start = cornerCount;
        for (int j = 0; j < around; j++) {
            double g = 2 * Math.PI * j / around;
            float x = (float) Math.cos(g), y = (float) Math.sin(g), nx = x / half, ny = y / high, l = (float) Math.sqrt(nx * nx + ny * ny);
            if ((cornerCount + 1) * 6 > corners.length) corners = Arrays.copyOf(corners, corners.length * 2);
            for (int k = 0; k < 3; k++) {
                corners[cornerCount * 6 + k] = c[k] + wide[k] * x * half + up[k] * y * high;
                corners[cornerCount * 6 + 3 + k] = (wide[k] * nx + up[k] * ny) / l;
            }
            cornerCount++;
        }
        return start;
    }

    private void tube(int a, int b, int around, int rgb, int atom) {
        for (int j = 0; j < around; j++) {
            int k = (j + 1) % around;
            triangle(a + j, a + k, b + j, rgb, atom);
            triangle(b + j, a + k, b + k, rgb, atom);
        }
    }

    private void cap(int ring, int around, int rgb, int atom) { for (int j = 1; j + 1 < around; j++) triangle(ring, ring + j, ring + j + 1, rgb, atom); }

    private void triangle(int a, int b, int c, int rgb, int atom) {
        int i = triangleCount++;
        if (i == triangleColor.length) { triangles = Arrays.copyOf(triangles, i * 6); triangleColor = Arrays.copyOf(triangleColor, i * 2); triangleAtom = Arrays.copyOf(triangleAtom, i * 2); }
        triangles[3 * i] = a; triangles[3 * i + 1] = b; triangles[3 * i + 2] = c;
        triangleColor[i] = rgb; triangleAtom[i] = atom;
    }
}
