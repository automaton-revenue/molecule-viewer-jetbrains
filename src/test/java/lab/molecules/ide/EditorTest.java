package lab.molecules.ide;

import com.intellij.openapi.fileEditor.FileEditorProvider;
import com.intellij.openapi.fileEditor.ex.FileEditorProviderManager;
import com.intellij.openapi.fileTypes.FileTypeManager;
import com.intellij.openapi.util.Disposer;
import com.intellij.openapi.vfs.VirtualFile;
import com.intellij.testFramework.PlatformTestUtil;
import com.intellij.testFramework.fixtures.BasePlatformTestCase;
import lab.molecules.core.Scene;

import java.awt.event.MouseEvent;
import java.awt.event.MouseWheelEvent;
import java.util.List;

/** Runs inside a real (headless) IntelliJ platform with the plugin loaded. */
public class EditorTest extends BasePlatformTestCase {
    private static String mol(String name, String value) {
        return name + "\n\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n"
            + "    0.0000    0.0000    0.0000 O   0  0\n    0.9600    0.0000    0.0000 H   0  0\n   -0.2400    0.9300    0.0000 H   0  0\n"
            + "  1  2  1  0\n  1  3  1  0\nM  END\n> <weight>\n" + value + "\n\n$$$$\n";
    }

    private MolEditor open(String name, String text) {
        VirtualFile f = myFixture.addFileToProject(name, text).getVirtualFile();
        for (FileEditorProvider p : FileEditorProviderManager.getInstance().getProviderList(getProject(), f)) if (p instanceof MolEditorProvider) {
            MolEditor b = (MolEditor) p.createEditor(getProject(), f);
            Disposer.register(getTestRootDisposable(), b);
            long end = System.currentTimeMillis() + 10_000;
            while (b.status.getText().equals("Reading...") && System.currentTimeMillis() < end) PlatformTestUtil.dispatchAllInvocationEventsInIdeEventQueue();
            return b;
        }
        fail("no editor for " + name);
        return null;
    }

    public void testFileTypesAreRegistered() {
        FileTypeManager m = FileTypeManager.getInstance();
        for (String n : "a.pdb a.cif a.sdf a.mol a.mol2 a.gro a.xyz a.pqr a.pdbqt a.pdb.gz a.cif.gz".split(" "))
            assertTrue(n + " is " + m.getFileTypeByFileName(n).getName(), m.getFileTypeByFileName(n).getName().startsWith("Molecular"));
        assertFalse(m.getFileTypeByFileName("a.gz").getName().startsWith("Molecular"));
        assertEquals("DTD", m.getFileTypeByFileName("a.ent").getName());
    }

    public void testTextEditorStaysAvailable() {
        java.util.List<String> ids = new java.util.ArrayList<>();
        for (FileEditorProvider p : FileEditorProviderManager.getInstance().getProviderList(getProject(), myFixture.addFileToProject("t.pdb", "x").getVirtualFile())) ids.add(p.getEditorTypeId());
        assertEquals(java.util.List.of("molecule-view", "text-editor"), ids);
    }

    public void testTooManyPropertiesSaySo() {
        StringBuilder more = new StringBuilder("1\n\n");
        for (int i = 0; i < 250; i++) more.append("> <p").append(i).append(">\n").append(i).append("\n\n");
        MolEditor e = open("wide.sdf", mol("a", more.toString()) + mol("b", "2"));
        assertEquals("2 molecules; the table has the first 200 of 251 properties, the text has all", e.status.getText());
        assertEquals(203, e.table.getColumnCount());
        assertTrue(e.details.getText().contains("p249: 249"));
    }

    public void testCollectionIsATableOfMolecules() {
        MolEditor e = open("two.sdf", mol("water", "1.5") + mol("second", "12"));
        assertEquals("2 molecules", e.status.getText());
        assertEquals(Scene.Style.BALLS, e.style.getSelectedItem());
        assertEquals("weight", e.table.getColumnName(3));
        e.table.getRowSorter().toggleSortOrder(3);
        e.table.getRowSorter().toggleSortOrder(3);
        assertEquals("12", e.table.getValueAt(0, 3));
        // the first molecule stayed selected, so the second row is the one that changes nothing
        e.table.setRowSelectionInterval(0, 0);
        assertEquals("second", e.frame.name);
        assertEquals(2, e.model.getValue());
        e.model.setValue(1);
        assertEquals("water", e.frame.name);
        assertEquals(1, e.table.getSelectedRow());
        e.search.setText("second");
        assertEquals(1, e.table.getRowCount());
    }

    public void testDistanceBetweenPickedAtoms() {
        MolEditor e = open("one.xyz", "2\nhello\nC 0 0 0\nO 3 4 0\n");
        e.select(0);
        e.select(1);
        assertTrue(e.details.getText(), e.details.getText().contains("5.000 angstrom"));
    }

    private static int bright(java.awt.image.BufferedImage im) {
        int n = 0, back = MolView.BACK.getRGB();
        for (int y = 0; y < 360; y++) for (int x = 0; x < 400; x++) if (im.getRGB(x, y) != back) n++;
        return n;
    }

    private static java.awt.image.BufferedImage paint(MolView v) {
        java.awt.image.BufferedImage im = new java.awt.image.BufferedImage(400, 400, java.awt.image.BufferedImage.TYPE_INT_RGB);
        v.paint(im.createGraphics());
        return im;
    }

    private static void mouse(MolView v, int id, int x, int y, int clicks) {
        int held = id == MouseEvent.MOUSE_CLICKED ? 0 : MouseEvent.BUTTON1_DOWN_MASK;
        v.dispatchEvent(new MouseEvent(v, id, 0, held, x, y, clicks, false, id == MouseEvent.MOUSE_DRAGGED ? 0 : MouseEvent.BUTTON1));
    }

    /** Real mouse events on the picture: click picks, wheel zooms, dragging turns, double click goes back. */
    public void testMouse() throws Exception {
        MolEditor e = open("mouse.xyz", "2\nx\nC 0 0 0\nO 0 0 9\n");
        for (long end = System.currentTimeMillis() + 1500; System.currentTimeMillis() < end; Thread.sleep(10)) PlatformTestUtil.dispatchAllInvocationEventsInIdeEventQueue();
        MolView v = e.view;
        v.setSize(400, 400);
        int first = bright(paint(v));
        assertTrue("something is drawn", first > 50);
        // the long side lies across, so one atom is on the left and one on the right
        java.util.Set<String> seen = new java.util.HashSet<>();
        for (int x = 5; x < 400; x += 5) { mouse(v, MouseEvent.MOUSE_CLICKED, x, 200, 1); String t = e.details.getText(); if (t.startsWith("Atom")) seen.add(t.substring(0, 6)); }
        assertEquals(java.util.Set.of("Atom C", "Atom O"), seen);
        mouse(v, MouseEvent.MOUSE_CLICKED, 200, 20, 1);
        assertFalse("a click on the background shows the overview", e.details.getText().startsWith("Atom"));
        v.dispatchEvent(new MouseWheelEvent(v, MouseEvent.MOUSE_WHEEL, 0, 0, 200, 200, 0, false, MouseWheelEvent.WHEEL_UNIT_SCROLL, 3, 6));
        assertTrue("wheel towards the user makes it smaller", bright(paint(v)) < first * 0.6);
        mouse(v, MouseEvent.MOUSE_CLICKED, 200, 20, 2);
        assertEquals(first, bright(paint(v)), first * 0.1);
        mouse(v, MouseEvent.MOUSE_PRESSED, 100, 200, 1);
        mouse(v, MouseEvent.MOUSE_DRAGGED, 100 + 157, 200, 0);
        assertTrue("a quarter turn puts one atom behind the other", bright(paint(v)) < first * 0.75);
    }

    public void testOnlyOffersWhatTheFileHas() {
        MolEditor e = open("h.sdf", mol("water", "1"));
        assertTrue(e.hydrogens.isVisible());
        assertFalse(open("none.xyz", "2\nx\nC 0 0 0\nO 1.2 0 0\n").hydrogens.isVisible());
        for (String n : new String[]{"molecule", "molecule_dark"}) assertNotNull(n, MolFileType.class.getResource("/icons/" + n + ".svg"));
    }

    public void testDebugSymbols() {
        assertTrue(open("x.pdb", "Microsoft C/C++ MSF 7.00").status.getText().contains("debug symbols"));
    }

    private static void layout(java.awt.Component c) {
        c.doLayout();
        if (c instanceof java.awt.Container k) for (java.awt.Component x : k.getComponents()) layout(x);
    }

    /** Names and values of a file that look like a web page stay text. */
    public void testTextOfTheFileIsNeverHtml() {
        String bad = "<html><b>x</b>";
        MolEditor e = open("html.sdf", mol(bad, bad).replace("<weight>", "<" + bad + ">") + mol("b", "2"));
        for (int c = 0; c < e.table.getColumnCount(); c++) {
            assertNull("cell " + c, ((javax.swing.JComponent) e.table.prepareRenderer(e.table.getCellRenderer(0, c), 0, c)).getClientProperty("html"));
            assertFalse("name " + c, javax.swing.plaf.basic.BasicHTML.isHTMLString(e.table.getColumnName(c)));
        }
        assertTrue(e.table.getValueAt(0, 1).toString().contains(bad));
    }

    /** Going through the models of a structure keeps what the user did to the table. */
    public void testTableStaysAsTheUserLeftIt() {
        MolEditor e = open("steps.xyz", "2\na\nC 0 0 0\nO 3 4 0\n2\nb\nC 1 0 0\nO 9 4 0\n");
        e.table.getRowSorter().toggleSortOrder(6);
        e.table.getRowSorter().toggleSortOrder(6);
        assertEquals("O", e.table.getValueAt(0, 2));
        e.table.getColumnModel().getColumn(1).setWidth(177);
        e.table.moveColumn(6, 0);
        e.model.setValue(2);
        assertEquals("9.000", e.table.getValueAt(0, 0));
        assertEquals(177, e.table.getColumnModel().getColumn(2).getWidth());
    }

    /** In a narrow tab everything above the picture is still there, the list of faults included. */
    public void testNarrowTab() {
        MolEditor e = open("narrow.pdb", "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 10.00           C\nATOM      2  CA  ALA A   2       x.000   0.000   0.000  1.00 10.00           C\nHETATM    3  O   HOH A   3       5.000   0.000   0.000  1.00 10.00           O\n");
        java.awt.Container root = e.getComponent();
        root.addNotify();
        for (int w : new int[]{1280, 900, 700, 500}) {
            root.setSize(w, 800);
            for (int i = 0; i < 4; i++) { layout(root); PlatformTestUtil.dispatchAllInvocationEventsInIdeEventQueue(); }
            see(root, e.status, w);
            see(root, e.reset, w);
            see(root, e.paint, w);
        }
        assertTrue(e.status.getText(), e.status.getText().contains("1 problem, first"));
        e.table.setRowSelectionInterval(0, 0);
        assertFalse(e.details.getText().contains("problem"));
        e.overview.doClick();
        assertTrue(e.details.getText(), e.details.getText().startsWith("1 problem in this file\nline 2"));
        assertFalse(e.overview.isVisible());
        e.table.setRowSelectionInterval(0, 0); // the same atom once more
        assertTrue(e.details.getText(), e.details.getText().startsWith("Atom"));
    }

    private static void see(java.awt.Container root, java.awt.Component c, int w) {
        java.awt.Point at = javax.swing.SwingUtilities.convertPoint(c, c.getWidth() - 3, c.getHeight() - 2, root);
        java.awt.Component top = javax.swing.SwingUtilities.getDeepestComponentAt(root, at.x, at.y);
        assertTrue(c.getClass().getSimpleName() + " cannot be seen at " + w + ", there is " + top, top != null && javax.swing.SwingUtilities.isDescendingFrom(top, c));
    }

    private List<String> editorsOnDisk(String name, byte[] content) throws Exception {
        java.io.File f = new java.io.File(com.intellij.openapi.util.io.FileUtil.createTempDirectory("kind", null), name);
        java.nio.file.Files.write(f.toPath(), content);
        VirtualFile v = com.intellij.openapi.vfs.LocalFileSystem.getInstance().refreshAndFindFileByIoFile(f);
        List<String> ids = new java.util.ArrayList<>();
        for (FileEditorProvider p : FileEditorProviderManager.getInstance().getProviderList(getProject(), v)) ids.add(p.getEditorTypeId());
        return ids;
    }

    public void testFilesOfOtherKindsOpenAsIfWeWereNotThere() throws Exception {
        List<String> ours = List.of("molecule-view", "text-editor"), not = List.of("text-editor");
        String atom = "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 10.00           C\n";
        assertEquals(not, editorsOnDisk("iso.ent", "<!ENTITY nbsp \"&#160;\">\n".getBytes()));
        assertEquals(ours, editorsOnDisk("pdb1abc.ent", atom.getBytes()));
        assertFalse(editorsOnDisk("music.sd", "schema music {\n  document music {\n  }\n}\n".getBytes()).contains("molecule-view"));
        assertTrue(editorsOnDisk("set.sd", mol("a", "1").getBytes()).contains("molecule-view"));
        assertEquals(not, editorsOnDisk("scan.xyz", "120 30 4\n121 30 4\n".getBytes()));
        assertEquals(ours, editorsOnDisk("a.xyz", "1\n\nC 0 0 0\n".getBytes()));
        assertEquals(not, editorsOnDisk("robot.sdf", "<?xml version=\"1.0\"?><sdf/>".getBytes()));
        assertTrue(editorsOnDisk("program.pdb", "Microsoft C/C++ MSF 7.00\r\n\32DS\0\0".getBytes()).contains("molecule-view"));
    }
}
