package lab.molecules.core;

import java.util.Arrays;

/** Draws a scene into an array of pixels with a depth buffer; needs no graphics card. The viewer looks along the z axis from above. */
public final class Painter {
    public final int width, height;
    public final int[] rgb;
    /** Atom under each pixel, or -1. */
    public final int[] atom;
    private final float[] depth;
    private final int background;
    private float near, far;

    public Painter(int width, int height, int background) {
        this.width = width; this.height = height; this.background = background & 0xffffff;
        rgb = new int[width * height]; atom = new int[width * height]; depth = new float[width * height];
        Arrays.fill(rgb, this.background); Arrays.fill(atom, -1); Arrays.fill(depth, -Float.MAX_VALUE);
    }

    /** m: rotation, three rows of three; scale: pixels per angstrom; the point "focus" of the model stands at cx, cy. */
    public void draw(Scene s, float[] m, float[] focus, float scale, float cx, float cy, int marked) {
        near = s.size * scale; far = -near;
        float[] c = new float[s.cornerCount * 6];
        for (int i = 0; i < s.cornerCount; i++) {
            turn(m, s.corners[6 * i] - focus[0], s.corners[6 * i + 1] - focus[1], s.corners[6 * i + 2] - focus[2], c, 6 * i);
            c[6 * i] = cx + c[6 * i] * scale; c[6 * i + 1] = cy - c[6 * i + 1] * scale; c[6 * i + 2] *= scale;
            turn(m, s.corners[6 * i + 3], s.corners[6 * i + 4], s.corners[6 * i + 5], c, 6 * i + 3);
        }
        for (int i = 0; i < s.triangleCount; i++) triangle(c, 6 * s.triangles[3 * i], 6 * s.triangles[3 * i + 1], 6 * s.triangles[3 * i + 2], s.triangleColor[i], s.triangleAtom[i], marked);
        float[] p = new float[6];
        for (int i = 0; i < s.stickCount; i++) {
            float[] v = s.sticks;
            int o = 7 * i;
            turn(m, v[o] - focus[0], v[o + 1] - focus[1], v[o + 2] - focus[2], p, 0);
            turn(m, v[o + 3] - focus[0], v[o + 4] - focus[1], v[o + 5] - focus[2], p, 3);
            stick(cx + p[0] * scale, cy - p[1] * scale, p[2] * scale, cx + p[3] * scale, cy - p[4] * scale, p[5] * scale, Math.max(0.5f, v[o + 6] * scale), s.stickColor[i], s.stickAtom[i]);
        }
        for (int i = 0; i < s.ballCount; i++) {
            float[] v = s.balls;
            turn(m, v[4 * i] - focus[0], v[4 * i + 1] - focus[1], v[4 * i + 2] - focus[2], p, 0);
            ball(cx + p[0] * scale, cy - p[1] * scale, p[2] * scale, Math.max(0.7f, v[4 * i + 3] * scale), s.ballColor[i], s.ballAtom[i]);
        }
    }

    static void turn(float[] m, float x, float y, float z, float[] out, int at) {
        out[at] = m[0] * x + m[1] * y + m[2] * z;
        out[at + 1] = m[3] * x + m[4] * y + m[5] * z;
        out[at + 2] = m[6] * x + m[7] * y + m[8] * z;
    }

    /** One pixel with its surface direction (y up, z to the viewer). Light comes from the upper left; far things fade a little. */
    private void pixel(int i, float z, float nx, float ny, float nz, int color, int a) {
        depth[i] = z;
        atom[i] = a;
        float light = 0.42f + 0.62f * Math.max(0, -0.35f * nx + 0.5f * ny + 0.79f * nz);
        float shine = Math.max(0, -0.18f * nx + 0.26f * ny + 0.95f * nz);
        shine *= shine; shine *= shine; shine *= shine; shine *= shine;
        shine = 46 * shine * shine;
        float fog = 0.5f * Math.max(0, Math.min(1, (near - z) / (near - far)));
        fog = fog * fog * 2;
        int r = channel(color >> 16 & 255, background >> 16 & 255, light, shine, fog), g = channel(color >> 8 & 255, background >> 8 & 255, light, shine, fog), b = channel(color & 255, background & 255, light, shine, fog);
        rgb[i] = r << 16 | g << 8 | b;
    }

    private static int channel(int c, int back, float light, float shine, float fog) {
        float v = Math.min(255, c * light + shine);
        return Math.round(v + (back - v) * fog);
    }

    private void ball(float x, float y, float z, float r, int color, int a) {
        int x0 = Math.max(0, (int) Math.ceil(x - r)), x1 = Math.min(width - 1, (int) Math.floor(x + r)), y0 = Math.max(0, (int) Math.ceil(y - r)), y1 = Math.min(height - 1, (int) Math.floor(y + r));
        for (int py = y0; py <= y1; py++) for (int px = x0; px <= x1; px++) {
            float dx = px - x, dy = py - y, q = r * r - dx * dx - dy * dy;
            if (q < 0) continue;
            float dz = (float) Math.sqrt(q);
            int i = py * width + px;
            if (z + dz > depth[i]) pixel(i, z + dz, dx / r, -dy / r, dz / r, color, a);
        }
    }

    /** A round stick without ends: for each pixel the line of sight is cut with the cylinder. */
    private void stick(float ax, float ay, float az, float bx, float by, float bz, float r, int color, int a) {
        float dx = bx - ax, dy = by - ay, dz = bz - az, len = (float) Math.sqrt(dx * dx + dy * dy + dz * dz);
        if (len < 1e-3f) return;
        dx /= len; dy /= len; dz /= len;
        float A = 1 - dz * dz;
        if (A < 1e-4f) return; // seen from its end; the ball hides it
        int x0 = Math.max(0, (int) Math.ceil(Math.min(ax, bx) - r)), x1 = Math.min(width - 1, (int) Math.floor(Math.max(ax, bx) + r));
        int y0 = Math.max(0, (int) Math.ceil(Math.min(ay, by) - r)), y1 = Math.min(height - 1, (int) Math.floor(Math.max(ay, by) + r));
        for (int py = y0; py <= y1; py++) for (int px = x0; px <= x1; px++) {
            float mx = px - ax, my = py - ay, md = mx * dx + my * dy;
            float B = -md * dz, C = mx * mx + my * my - md * md - r * r, D = B * B - A * C;
            if (D < 0) continue;
            float t = (-B + (float) Math.sqrt(D)) / A, along = md + t * dz;
            if (along < 0 || along > len) continue;
            int i = py * width + px;
            if (az + t > depth[i]) pixel(i, az + t, (mx - along * dx) / r, -(my - along * dy) / r, (t - along * dz) / r, color, a);
        }
    }

    private void triangle(float[] c, int p, int q, int r, int color, int a, int marked) {
        float x0 = c[p], y0 = c[p + 1], x1 = c[q], y1 = c[q + 1], x2 = c[r], y2 = c[r + 1];
        float area = (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0);
        if (Math.abs(area) < 1e-6f) return;
        int left = Math.max(0, (int) Math.ceil(Math.min(x0, Math.min(x1, x2)))), right = Math.min(width - 1, (int) Math.floor(Math.max(x0, Math.max(x1, x2))));
        int top = Math.max(0, (int) Math.ceil(Math.min(y0, Math.min(y1, y2)))), bottom = Math.min(height - 1, (int) Math.floor(Math.max(y0, Math.max(y1, y2))));
        if (a == marked) color = 0xffe14d;
        for (int py = top; py <= bottom; py++) for (int px = left; px <= right; px++) {
            float u = ((x1 - px) * (y2 - py) - (x2 - px) * (y1 - py)) / area, v = ((x2 - px) * (y0 - py) - (x0 - px) * (y2 - py)) / area, w = 1 - u - v;
            if (u < -1e-4f || v < -1e-4f || w < -1e-4f) continue;
            float z = u * c[p + 2] + v * c[q + 2] + w * c[r + 2];
            int i = py * width + px;
            if (z <= depth[i]) continue;
            float nx = u * c[p + 3] + v * c[q + 3] + w * c[r + 3], ny = u * c[p + 4] + v * c[q + 4] + w * c[r + 4], nz = u * c[p + 5] + v * c[q + 5] + w * c[r + 5];
            float l = (float) Math.sqrt(nx * nx + ny * ny + nz * nz);
            if (l < 1e-6f) l = 1;
            if (nz < 0) l = -l;
            pixel(i, z, nx / l, ny / l, nz / l, color, a);
        }
    }

    /** A ring around an atom, drawn on top of everything. */
    public void mark(float x, float y, float r) {
        int x0 = Math.max(0, (int) (x - r - 2)), x1 = Math.min(width - 1, (int) (x + r + 2)), y0 = Math.max(0, (int) (y - r - 2)), y1 = Math.min(height - 1, (int) (y + r + 2));
        for (int py = y0; py <= y1; py++) for (int px = x0; px <= x1; px++) {
            double d = Math.abs(Math.hypot(px - x, py - y) - r);
            if (d < Math.max(1.2, r * 0.12)) rgb[py * width + px] = 0xffc400;
        }
    }
}
