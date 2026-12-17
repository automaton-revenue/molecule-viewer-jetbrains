package lab.molecules.ide;

import com.intellij.ui.JBColor;
import com.intellij.ui.scale.JBUIScale;
import com.intellij.util.ui.UIUtil;
import lab.molecules.core.Atom;
import lab.molecules.core.Frame;
import lab.molecules.core.Painter;
import lab.molecules.core.Scene;

import javax.swing.JComponent;
import javax.swing.SwingUtilities;
import javax.swing.Timer;
import java.awt.Color;
import java.awt.Cursor;
import java.awt.Dimension;
import java.awt.Graphics;
import java.awt.Graphics2D;
import java.awt.Point;
import java.awt.RenderingHints;
import java.awt.event.MouseAdapter;
import java.awt.event.MouseEvent;
import java.awt.event.MouseWheelEvent;
import java.awt.image.BufferedImage;
import java.awt.image.DataBufferInt;
import java.util.function.IntConsumer;

/** The picture: drag turns, Shift or the right button moves, the wheel zooms, a click picks an atom. */
final class MolView extends JComponent {
    static final Color BACK = new JBColor(new Color(0xffffff), new Color(0x1e1f22));
    private Scene scene;
    private Frame frame;
    private float[] turn = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    private float[] focus = {0, 0, 0};
    private float zoom = 1, size = 1, moveX, moveY;
    /** Until the user turns, moves or zooms, the first view fills the space. */
    private boolean fit = true;
    private int marked = -1;
    private Painter last;
    private double lastScale = 1;
    private boolean moving;
    private long cost;
    private final Timer calm = new Timer(180, e -> { moving = false; repaint(); });

    MolView(IntConsumer picked) {
        setPreferredSize(new Dimension(JBUIScale.scale(500), JBUIScale.scale(400)));
        setCursor(Cursor.getPredefinedCursor(Cursor.HAND_CURSOR));
        calm.setRepeats(false);
        MouseAdapter m = new MouseAdapter() {
            private Point from;
            @Override public void mousePressed(MouseEvent e) { from = e.getPoint(); requestFocusInWindow(); }
            @Override public void mouseDragged(MouseEvent e) {
                if (from == null) return;
                int dx = e.getX() - from.x, dy = e.getY() - from.y;
                from = e.getPoint();
                if (SwingUtilities.isLeftMouseButton(e) && !e.isShiftDown()) rotate(dx * 0.01f, dy * 0.01f);
                else { fit = false; moveX += dx; moveY += dy; }
                quick();
            }
            @Override public void mouseClicked(MouseEvent e) {
                if (e.getClickCount() == 2) { reset(); return; }
                if (SwingUtilities.isLeftMouseButton(e)) picked.accept(atomAt(e.getX(), e.getY()));
            }
            @Override public void mouseWheelMoved(MouseWheelEvent e) { zoomBy((float) Math.pow(1.12, -e.getPreciseWheelRotation())); }
        };
        addMouseListener(m);
        addMouseMotionListener(m);
        addMouseWheelListener(m);
    }

    private void quick() { moving = true; calm.restart(); repaint(); }

    void zoomBy(float f) {
        fit = false;
        zoom = Math.max(0.2f, Math.min(60, zoom * f));
        quick();
    }

    void rotate(float aroundY, float aroundX) {
        fit = false;
        float a = (float) Math.cos(aroundY), b = (float) Math.sin(aroundY), c = (float) Math.cos(aroundX), d = (float) Math.sin(aroundX);
        float[] r = {a, 0, b, d * b, c, -d * a, -c * b, d, c * a}, o = new float[9];
        for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) o[3 * i + j] += r[3 * i + k] * turn[3 * k + j];
        // keep the rows at right angles in spite of rounding
        float l = (float) Math.sqrt(o[0] * o[0] + o[1] * o[1] + o[2] * o[2]);
        for (int i = 0; i < 3; i++) o[i] /= l;
        float p = o[0] * o[3] + o[1] * o[4] + o[2] * o[5];
        for (int i = 0; i < 3; i++) o[3 + i] -= p * o[i];
        l = (float) Math.sqrt(o[3] * o[3] + o[4] * o[4] + o[5] * o[5]);
        for (int i = 3; i < 6; i++) o[i] /= l;
        o[6] = o[1] * o[5] - o[2] * o[4]; o[7] = o[2] * o[3] - o[0] * o[5]; o[8] = o[0] * o[4] - o[1] * o[3];
        turn = o;
    }

    void reset() {
        if (scene != null) start();
        repaint();
    }

    private void start() {
        fit = true;
        moveX = moveY = 0;
        turn = scene.axes.clone();
        focus = scene.center.clone();
        size = scene.size;
    }

    void show(Scene s, Frame f, boolean keepPlace) {
        scene = s; frame = f;
        if (!keepPlace) start();
        marked = -1;
        repaint();
    }

    void mark(int atom) { marked = atom; repaint(); }

    private int atomAt(int x, int y) {
        if (last == null) return -1;
        int px = (int) (x * lastScale), py = (int) (y * lastScale);
        return px < 0 || py < 0 || px >= last.width || py >= last.height ? -1 : last.atom[py * last.width + px];
    }

    @Override protected void paintComponent(Graphics g) {
        Graphics2D g2 = (Graphics2D) g;
        int w = getWidth(), h = getHeight();
        g2.setColor(BACK);
        g2.fillRect(0, 0, w, h);
        if (scene == null || w < 10 || h < 10) return;
        if (fit) zoom = Math.min(w / scene.wide, h / scene.high) / Math.min(w, h) * size * 0.95f;
        // twice as many pixels when nothing moves gives smooth edges; fewer while turning a very large structure
        double screen = g2.getTransform().getScaleX(), k = moving ? cost > 90 ? 0.5 : 1 : Math.max(2, Math.min(3, screen * 1.5));
        long t = System.nanoTime();
        Painter p = new Painter((int) (w * k), (int) (h * k), BACK.getRGB());
        float scale = (float) (Math.min(w, h) / 2.0 / size * zoom * k), cx = (float) ((w / 2.0 + moveX) * k), cy = (float) ((h / 2.0 + moveY) * k);
        p.draw(scene, turn, focus, scale, cx, cy, marked);
        if (marked >= 0 && marked < frame.atoms.size()) {
            Atom a = frame.atoms.get(marked);
            float x = a.x - focus[0], y = a.y - focus[1], z = a.z - focus[2];
            p.mark(cx + (turn[0] * x + turn[1] * y + turn[2] * z) * scale, cy - (turn[3] * x + turn[4] * y + turn[5] * z) * scale, Math.max((float) (6 * k), 0.75f * scale));
        }
        if (moving) cost = (long) ((System.nanoTime() - t) / 1e6 / (k * k)); else if (k > 1) cost = (long) ((System.nanoTime() - t) / 1e6 / 2);
        last = p; lastScale = k;
        BufferedImage im = new BufferedImage(p.width, p.height, BufferedImage.TYPE_INT_RGB);
        System.arraycopy(p.rgb, 0, ((DataBufferInt) im.getRaster().getDataBuffer()).getData(), 0, p.rgb.length);
        g2.setRenderingHint(RenderingHints.KEY_INTERPOLATION, RenderingHints.VALUE_INTERPOLATION_BILINEAR);
        g2.drawImage(im, 0, 0, w, h, null);
        g2.setFont(UIUtil.getLabelFont(UIUtil.FontSize.SMALL));
        g2.setColor(JBColor.GRAY);
        g2.drawString("Drag: turn   Shift+drag: move   Wheel: zoom   Click: pick an atom, or the background for the overview", JBUIScale.scale(8), h - JBUIScale.scale(8));
    }

    void clear() { scene = null; frame = null; last = null; marked = -1; repaint(); }

    void stop() { calm.stop(); }
}
