package lab.molecules.ide;

import com.intellij.ide.ui.laf.UiThemeProviderListManager;
import com.intellij.ide.ui.laf.darcula.DarculaLaf;
import com.intellij.openapi.application.ApplicationManager;
import com.intellij.openapi.util.Disposer;
import com.intellij.openapi.vfs.LocalFileSystem;
import com.intellij.openapi.vfs.VirtualFile;
import com.intellij.openapi.vfs.newvfs.impl.VfsRootAccess;
import com.intellij.testFramework.PlatformTestUtil;
import com.intellij.testFramework.fixtures.BasePlatformTestCase;
import com.intellij.ui.JBColor;

import javax.imageio.ImageIO;
import javax.swing.JComponent;
import javax.swing.LookAndFeel;
import javax.swing.UIManager;
import java.awt.Component;
import java.awt.Container;
import java.awt.Graphics2D;
import java.awt.image.BufferedImage;
import java.io.File;

/** Draws the editor into build/shots, so that a person (or the AI) can look at it. Does nothing unless GV_SHOTS names a folder of files. */
public class ShotTest extends BasePlatformTestCase {
    public void testDraw() throws Exception {
        String dir = System.getenv("GV_SHOTS");
        if (dir == null) return;
        VfsRootAccess.allowRootAccess(getTestRootDisposable(), new File(dir).getCanonicalPath());
        File out = new File(System.getenv().getOrDefault("GV_OUT", "build/shots"));
        out.mkdirs();
        LookAndFeel before = UIManager.getLookAndFeel();
        try {
            for (String laf : new String[]{"ExperimentalLight", "ExperimentalDark"}) {
                // a headless IDE has no themes of its own, so put the ones of the current IDE on top of the base look
                UIManager.setLookAndFeel(new DarculaLaf());
                ApplicationManager.getApplication().getService(UiThemeProviderListManager.class).findThemeById(laf).installTheme(UIManager.getLookAndFeelDefaults());
                JBColor.setDark(laf.contains("Dark"));
                for (File f : new File(dir).listFiles()) if (f.isFile()) draw(f, new File(out, f.getName() + (laf.contains("Dark") ? ".dark" : ".light") + ".png"));
            }
        } finally { UIManager.setLookAndFeel(before); }
    }

    private void draw(File f, File png) throws Exception {
        VirtualFile v = LocalFileSystem.getInstance().refreshAndFindFileByIoFile(f);
        MolEditor e = new MolEditor(v);
        Disposer.register(getTestRootDisposable(), e);
        long end = System.currentTimeMillis() + 20_000;
        while (e.status.getText().equals("Reading...") && System.currentTimeMillis() < end) PlatformTestUtil.dispatchAllEventsInIdeEventQueue();
        settle(400);
        boolean plain = System.getenv("GV_PLAIN") != null;
        if (!plain) e.view.rotate(0.5f, 0.35f);
        if (e.table.getRowCount() > 3 && (!plain || e.data.frames.size() > 1)) e.table.setRowSelectionInterval(3, 3);
        settle(600);
        JComponent c = e.getComponent();
        int w = Integer.parseInt(System.getenv().getOrDefault("GV_WIDTH", "1280"));
        c.setSize(w, 800);
        c.addNotify(); // this is when a table puts its column names into the scroll pane
        for (int i = 0; i < 3; i++) { layout(c); PlatformTestUtil.dispatchAllEventsInIdeEventQueue(); }
        BufferedImage im = new BufferedImage(w, 800, BufferedImage.TYPE_INT_RGB);
        Graphics2D g = im.createGraphics();
        javax.swing.RepaintManager.currentManager(c).setDoubleBufferingEnabled(false);
        c.paint(g); // printing would leave out the selected row
        g.dispose();
        ImageIO.write(im, "png", png);
    }

    /** The shapes come from a background thread. */
    private static void settle(long ms) throws Exception {
        for (long end = System.currentTimeMillis() + ms; System.currentTimeMillis() < end; Thread.sleep(10)) PlatformTestUtil.dispatchAllEventsInIdeEventQueue();
    }

    private static void layout(Component c) {
        c.doLayout();
        if (c instanceof Container k) for (Component x : k.getComponents()) layout(x);
    }
}
