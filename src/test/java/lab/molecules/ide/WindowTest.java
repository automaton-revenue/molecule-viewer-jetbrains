package lab.molecules.ide;

import com.intellij.ide.IdeEventQueue;
import com.intellij.openapi.fileEditor.FileEditor;
import com.intellij.openapi.fileEditor.FileEditorManager;
import com.intellij.openapi.util.Disposer;
import com.intellij.openapi.vfs.LocalFileSystem;
import com.intellij.openapi.vfs.VirtualFile;
import com.intellij.openapi.vfs.newvfs.impl.VfsRootAccess;
import com.intellij.testFramework.FileEditorManagerTestCase;
import com.intellij.testFramework.PlatformTestUtil;

import javax.swing.JTextArea;
import javax.swing.KeyStroke;
import java.awt.Component;
import java.awt.DefaultKeyboardFocusManager;
import java.awt.KeyboardFocusManager;
import java.awt.event.InputEvent;
import java.awt.event.KeyEvent;
import java.io.File;

/** The picture and the table inside the real tabs and the real key handling of the IDE; the other tests replace those by simple ones. */
public class WindowTest extends FileEditorManagerTestCase {
    private static void await(MolEditor e, long ms) {
        long end = System.currentTimeMillis() + ms;
        while (e.status.getText().equals("Reading...") && System.currentTimeMillis() < end) PlatformTestUtil.dispatchAllInvocationEventsInIdeEventQueue();
    }

    private MolEditor shown(VirtualFile f) {
        FileEditorManager m = FileEditorManager.getInstance(getProject());
        assertTrue(m.getClass().getName(), m instanceof com.intellij.openapi.fileEditor.impl.FileEditorManagerImpl);
        FileEditor[] all = m.openFile(f, true);
        assertTrue("first tab is " + all[0].getName(), all[0] instanceof MolEditor);
        assertSame(all[0], m.getSelectedEditor(f));
        MolEditor e = (MolEditor) all[0];
        await(e, 60_000);
        return e;
    }

    /** One key press the way the IDE handles it: its own shortcuts first, then the component. */
    private static boolean press(Component c, int key, int mod) {
        KeyboardFocusManager before = KeyboardFocusManager.getCurrentKeyboardFocusManager();
        KeyboardFocusManager.setCurrentKeyboardFocusManager(new DefaultKeyboardFocusManager() {
            @Override public Component getFocusOwner() { return c; }
            @Override public Component getPermanentFocusOwner() { return c; }
        });
        try {
            KeyEvent e = new KeyEvent(c, KeyEvent.KEY_PRESSED, System.currentTimeMillis(), mod, key, KeyEvent.CHAR_UNDEFINED);
            boolean taken = IdeEventQueue.getInstance().getKeyEventDispatcher().dispatchKeyEvent(e);
            if (!taken) {
                Object name = ((javax.swing.JComponent) c).getInputMap(javax.swing.JComponent.WHEN_FOCUSED).get(KeyStroke.getKeyStrokeForEvent(e));
                if (name == null) name = ((javax.swing.JComponent) c).getInputMap(javax.swing.JComponent.WHEN_ANCESTOR_OF_FOCUSED_COMPONENT).get(KeyStroke.getKeyStrokeForEvent(e));
                System.out.println("KEY " + KeyStroke.getKeyStrokeForEvent(e) + " not taken by the IDE, component does: " + name);
                javax.swing.Action a = name == null ? null : ((javax.swing.JComponent) c).getActionMap().get(name);
                if (a != null) a.actionPerformed(new java.awt.event.ActionEvent(c, 1001, String.valueOf(name)));
            } else System.out.println("KEY " + KeyStroke.getKeyStrokeForEvent(e) + " taken by an IDE action");
            return taken;
        } finally { KeyboardFocusManager.setCurrentKeyboardFocusManager(before); }
    }

    private static final String PDB = "HETATM    1  O   HOH A   1       0.000   0.000   0.000  1.00  0.00           O\nHETATM    2  C   LIG A   2       5.000   0.000   0.000  1.00  0.00           C\nEND\n";

    public void testCtrlCAndKeysInTheRealTabs() {
        assertTrue("would overwrite the real clipboard", java.awt.GraphicsEnvironment.isHeadless());
        MolEditor e = shown(myFixture.addFileToProject("a.pdb", PDB).getVirtualFile());
        e.table.setRowSelectionInterval(0, 0);
        press(e.table, KeyEvent.VK_DOWN, 0);
        assertEquals(1, e.table.getSelectedRow());
        assertTrue(e.details.getText(), e.details.getText().contains("LIG"));
        press(e.table, KeyEvent.VK_C, InputEvent.CTRL_DOWN_MASK);
        JTextArea t = new JTextArea();
        t.paste(); // headless: Swing keeps a clipboard of its own, the real one is not touched
        assertEquals("2\tC\tC\tLIG\t2\tA\t5.000\t0.000\t0.000\t0.00", t.getText());
    }

    public void testTextTabAndClosing() {
        VirtualFile f = myFixture.addFileToProject("c.pdb", PDB).getVirtualFile();
        MolEditor e = shown(f);
        FileEditorManager m = FileEditorManager.getInstance(getProject());
        assertEquals(2, m.getEditors(f).length);
        m.setSelectedEditor(f, "text-editor");
        assertEquals("Text", m.getSelectedEditor(f).getName());
        m.setSelectedEditor(f, "molecule-view");
        assertSame(e, m.getSelectedEditor(f));
        m.closeFile(f);
        assertFalse(m.isFileOpen(f));
        assertTrue(Disposer.isDisposed(e));
    }

    private static void write(File f, String text) throws Exception {
        java.nio.file.Files.writeString(f.toPath(), text);
        // what the IDE does when its window is activated again
        LocalFileSystem.getInstance().refreshIoFiles(java.util.List.of(f), false, false, null);
    }

    private static void until(java.util.function.BooleanSupplier done) {
        long end = System.currentTimeMillis() + 10_000;
        while (!done.getAsBoolean() && System.currentTimeMillis() < end) PlatformTestUtil.dispatchAllInvocationEventsInIdeEventQueue();
    }

    public void testFileWrittenAgainByAScript() throws Exception {
        File f = new File(com.intellij.openapi.util.io.FileUtil.createTempDirectory("gv", null), "run.xyz");
        write(f, "1\na\nC 0 0 0\n1\nb\nC 1 0 0\n");
        MolEditor e = shown(LocalFileSystem.getInstance().refreshAndFindFileByIoFile(f));
        e.model.setValue(2);
        e.style.setSelectedItem(lab.molecules.core.Scene.Style.SPHERES);
        write(f, "1\na\nC 0 0 0\n2\nb\nC 1 0 0\nO 2 0 0\n1\nc\nC 2 0 0\n");
        until(() -> e.data.frames.size() == 3);
        assertEquals("the model is kept", 2, e.model.getValue());
        assertEquals(2, e.frame.atoms.size());
        assertEquals(lab.molecules.core.Scene.Style.SPHERES, e.style.getSelectedItem());
        write(f, "1\na\nN 0 0 0\n");
        until(() -> e.data.frames.size() == 1);
        assertEquals("N", e.frame.atoms.get(0).element);
        assertFalse(e.model.getParent().isVisible());
        e.select(0);
        assertTrue(e.overview.isVisible());
        write(f, "");
        until(() -> e.data == null);
        assertNull(e.frame);
        assertFalse(e.overview.isVisible());
        assertEquals(e.status.getText(), 0, e.table.getRowCount());
        write(f, "1\na\nO 0 0 0\n");
        until(() -> e.data != null);
        assertEquals("O", e.frame.atoms.get(0).element);
    }

    public void testEveryFileTypeHasItsOwnName() {
        // other plugins have doubles among themselves (SARIF), so look at each of ours against all
        com.intellij.openapi.fileTypes.FileType[] all = com.intellij.openapi.fileTypes.FileTypeManager.getInstance().getRegisteredFileTypes();
        int ours = 0;
        for (com.intellij.openapi.fileTypes.FileType a : all) if (a.getName().startsWith("Molecular")) {
            ours++;
            for (com.intellij.openapi.fileTypes.FileType b : all) if (a != b) assertFalse(a.getName() + " = " + b.getName(), a.getDisplayName().equals(b.getDisplayName()));
        }
        assertEquals(2, ours);
    }

    /** GV_WINDOW names a folder of real files: opens each in a tab, says how long it took, then closes it. */
    public void testRealFiles() throws Exception {
        String dir = System.getenv("GV_WINDOW");
        if (dir == null) return;
        VfsRootAccess.allowRootAccess(getTestRootDisposable(), new File(dir).getCanonicalPath());
        for (File f : new File(dir).listFiles()) {
            if (!f.isFile()) continue;
            VirtualFile v = LocalFileSystem.getInstance().refreshAndFindFileByIoFile(f);
            long t = System.nanoTime();
            MolEditor e = shown(v);
            System.out.printf("OPEN %s %d MB in %d ms: %s | tabs %d%n", f.getName(), f.length() >> 20, (System.nanoTime() - t) / 1_000_000, e.status.getText(), FileEditorManager.getInstance(getProject()).getEditors(v).length);
            // a person needs longer than this to close a tab; closing in the same moment makes the IDE itself report an error
            for (long end = System.currentTimeMillis() + 300; System.currentTimeMillis() < end; ) PlatformTestUtil.dispatchAllInvocationEventsInIdeEventQueue();
            FileEditorManager.getInstance(getProject()).closeFile(v);
        }
    }
}
