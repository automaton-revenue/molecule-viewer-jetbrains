package lab.molecules.ide;

import com.intellij.openapi.application.ApplicationManager;
import com.intellij.openapi.application.ModalityState;
import com.intellij.openapi.editor.colors.EditorFontType;
import com.intellij.openapi.fileEditor.FileEditor;
import com.intellij.openapi.fileEditor.FileEditorState;
import com.intellij.openapi.ui.ComboBox;
import com.intellij.openapi.util.UserDataHolderBase;
import com.intellij.openapi.vfs.VirtualFile;
import com.intellij.openapi.vfs.VirtualFileManager;
import com.intellij.openapi.vfs.newvfs.BulkFileListener;
import com.intellij.openapi.vfs.newvfs.events.VFileContentChangeEvent;
import com.intellij.openapi.vfs.newvfs.events.VFileEvent;
import com.intellij.ui.DocumentAdapter;
import com.intellij.ui.JBSplitter;
import com.intellij.ui.SearchTextField;
import com.intellij.ui.components.ActionLink;
import com.intellij.ui.components.JBCheckBox;
import com.intellij.ui.components.JBLabel;
import com.intellij.ui.components.JBScrollPane;
import com.intellij.ui.components.JBTextArea;
import com.intellij.ui.table.JBTable;
import com.intellij.util.ui.JBUI;
import com.intellij.util.ui.WrapLayout;
import lab.molecules.core.Atom;
import lab.molecules.core.Bonds;
import lab.molecules.core.Chains;
import lab.molecules.core.Describe;
import lab.molecules.core.Frame;
import lab.molecules.core.MolFormat;
import lab.molecules.core.MolParser;
import lab.molecules.core.Scene;
import lab.molecules.core.Structure;
import org.jetbrains.annotations.NotNull;
import org.jetbrains.annotations.Nullable;

import javax.swing.JButton;
import javax.swing.JComponent;
import javax.swing.JPanel;
import javax.swing.JSpinner;
import javax.swing.JTable;
import javax.swing.RowFilter;
import javax.swing.RowSorter;
import javax.swing.SpinnerNumberModel;
import javax.swing.event.DocumentEvent;
import javax.swing.table.AbstractTableModel;
import javax.swing.table.DefaultTableModel;
import javax.swing.table.TableRowSorter;
import java.awt.BorderLayout;
import java.awt.FlowLayout;
import java.awt.event.ComponentAdapter;
import java.awt.event.ComponentEvent;
import java.beans.PropertyChangeListener;
import java.io.InputStream;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Locale;
import java.util.Set;
import java.util.function.Predicate;

/** The picture on the left; the atoms, or the molecules of a collection, and an explanation on the right. */
public final class MolEditor extends UserDataHolderBase implements FileEditor {
    static final int MAX_ATOMS = 300_000, MAX_FRAMES = 20_000, MAX_COLUMNS = 200;
    private final VirtualFile file;
    private final JPanel panel = new JPanel(new BorderLayout());
    final JBLabel status = new JBLabel("Reading...");
    final ComboBox<Scene.Style> style = new ComboBox<>(Scene.Style.values());
    final ComboBox<Scene.Paint> paint = new ComboBox<>(Scene.Paint.values());
    private final JBCheckBox water = new JBCheckBox("Water");
    final JBCheckBox hydrogens = new JBCheckBox("Hydrogens", true);
    final JSpinner model = new JSpinner(new SpinnerNumberModel(1, 1, 1, 1));
    private final JBLabel modelLabel = new JBLabel(), modelCount = new JBLabel();
    /** Number box with its words, which stay together on one line. */
    private final JPanel models = new JPanel(new FlowLayout(FlowLayout.LEFT, JBUI.scale(4), 0));
    final JBTable table = new JBTable();
    final JBTextArea details = new JBTextArea();
    final SearchTextField search = new SearchTextField(false);
    final MolView view = new MolView(this::picked);
    final ActionLink overview = new ActionLink("Overview", e -> { picked(-1); });
    final JButton reset = new JButton("Reset view");
    private volatile boolean disposed;
    /** Counts the readings: only the newest one is shown. */
    private volatile int reading;
    private int order, atom = -1;
    private boolean quiet;
    Structure data;
    Frame frame;
    private List<Frame.Bond> bonds = List.of();
    private Chains chains;

    MolEditor(VirtualFile file) {
        this.file = file;
        JPanel bar = new JPanel(new WrapLayout(FlowLayout.LEFT, JBUI.scale(6), JBUI.scale(3)));
        bar.add(new JBLabel("Show:"));
        style.setMinimumAndPreferredWidth(JBUI.scale(150));
        paint.setMinimumAndPreferredWidth(JBUI.scale(160));
        bar.add(style);
        bar.add(new JBLabel("Colour:"));
        bar.add(paint);
        bar.add(water);
        bar.add(hydrogens);
        water.setVisible(false);
        hydrogens.setVisible(false);
        search.getTextEditor().getEmptyText().setText("Find in the table");
        reset.addActionListener(e -> view.reset());
        bar.add(reset);
        models.add(modelLabel);
        models.add(model);
        models.add(modelCount);
        bar.add(models);
        bar.add(overview);
        // in a narrow tab the controls take a second line, and the status always has its own
        bar.addComponentListener(new ComponentAdapter() {
            @Override public void componentResized(ComponentEvent e) { bar.revalidate(); }
        });
        overview.setVisible(false);
        overview.setToolTipText("Shows what the file says about the structure and the list of problems again");
        status.setBorder(JBUI.Borders.empty(0, 8, 4, 8));
        JPanel top = new JPanel(new BorderLayout());
        top.add(bar, BorderLayout.CENTER);
        top.add(status, BorderLayout.SOUTH);
        models.setVisible(false);
        table.setAutoResizeMode(JTable.AUTO_RESIZE_OFF);
        details.setEditable(false);
        details.setLineWrap(true);
        details.setWrapStyleWord(true);
        details.setFont(EditorFontType.getGlobalPlainFont());
        details.setBorder(JBUI.Borders.empty(6));
        JPanel list = new JPanel(new BorderLayout());
        list.add(search, BorderLayout.NORTH);
        list.add(new JBScrollPane(table), BorderLayout.CENTER);
        JBSplitter right = new JBSplitter(true, 0.5f), all = new JBSplitter(false, 0.62f);
        right.setFirstComponent(new JBScrollPane(details));
        right.setSecondComponent(list);
        all.setFirstComponent(view);
        all.setSecondComponent(right);
        panel.add(top, BorderLayout.NORTH);
        panel.add(all, BorderLayout.CENTER);
        style.addActionListener(e -> { if (!quiet) build(true); });
        paint.addActionListener(e -> { if (!quiet) build(true); });
        water.addActionListener(e -> build(true));
        hydrogens.addActionListener(e -> build(true));
        model.addChangeListener(e -> { if (!quiet) frame((Integer) model.getValue() - 1); });
        search.addDocumentListener(new DocumentAdapter() {
            @Override protected void textChanged(@NotNull DocumentEvent e) { filter(); }
        });
        table.getSelectionModel().addListSelectionListener(e -> {
            int r = table.getSelectedRow();
            if (quiet || e.getValueIsAdjusting() || r < 0) return;
            r = table.convertRowIndexToModel(r);
            if (collection()) model.setValue(r + 1); else select(r);
        });
        // a script that writes the file again must not leave old data on the screen
        ApplicationManager.getApplication().getMessageBus().connect(this).subscribe(VirtualFileManager.VFS_CHANGES, new BulkFileListener() {
            @Override public void after(@NotNull List<? extends VFileEvent> events) {
                for (VFileEvent e : events) if (e instanceof VFileContentChangeEvent && file.equals(e.getFile())) { load(); return; }
            }
        });
        load();
    }

    /** A file of many molecules gets a table of molecules; models of one structure get a table of atoms. */
    private boolean collection() { return data != null && data.frames.size() > 1 && (data.format == MolFormat.SDF || data.format == MolFormat.MOL2); }

    private void load() {
        int mine = ++reading;
        ApplicationManager.getApplication().executeOnPooledThread(() -> {
            Structure s = null;
            String error = null;
            try (InputStream in = file.getInputStream()) {
                s = MolParser.parse(in, MolFormat.byName(file.getName()), MAX_ATOMS, MAX_FRAMES, () -> disposed || mine != reading);
            } catch (Exception e) { error = e.getMessage() == null ? e.getClass().getSimpleName() : e.getMessage(); }
            Structure done = s;
            String failed = error;
            ApplicationManager.getApplication().invokeLater(() -> { if (!disposed && mine == reading) show(done, failed); }, ModalityState.any());
        });
    }

    private void show(@Nullable Structure s, @Nullable String error) {
        if (s == null || s.frames.isEmpty()) {
            status.setText(s == null ? "Cannot show this file: " + error : "No atoms with a position in this file");
            details.setText(s == null ? "" : String.join("\n", s.info) + "\n" + String.join("\n", s.problems));
            // nothing of an earlier reading may stay
            order++;
            data = null;
            frame = null;
            table.setRowSorter(null);
            table.setModel(new DefaultTableModel());
            overview.setVisible(false);
            models.setVisible(false);
            view.clear();
            return;
        }
        // read again: keep the model, the style and the place the user chose
        int at = frame == null ? 0 : Math.min((Integer) model.getValue(), s.frames.size()) - 1;
        data = s;
        quiet = true;
        if (frame == null) paint.setSelectedItem(s.predicted ? Scene.Paint.B : Scene.Paint.CHAIN);
        model.setModel(new SpinnerNumberModel(at + 1, 1, s.frames.size(), 1));
        models.setVisible(s.frames.size() > 1);
        if (s.frames.size() > 1) {
            modelLabel.setText(collection() ? "Molecule:" : "Model:");
            modelCount.setText(String.format(Locale.ROOT, "of %,d", s.frames.size()));
        }
        quiet = false;
        // only offer what the file has
        water.setVisible(any(s, Atom::water));
        hydrogens.setVisible(any(s, Atom::hydrogen));
        String t = s.frames.size() > 1 ? String.format(Locale.ROOT, "%,d %s", s.frames.size(), collection() ? "molecules" : "models") : String.format(Locale.ROOT, "%,d atoms", s.atomCount());
        if (s.truncated) t += "; the file has more, which is not shown";
        Molecules list = collection() ? new Molecules(s) : null;
        if (list != null && list.all > MAX_COLUMNS) t += String.format(Locale.ROOT, "; the table has the first %,d of %,d properties, the text has all", MAX_COLUMNS, list.all);
        if (s.problemCount > 0) t += String.format(Locale.ROOT, "; %,d problem%s, first: %s", s.problemCount, s.problemCount == 1 ? "" : "s", s.problems.get(0));
        status.setText(t);
        status.setToolTipText(t);
        if (list != null) tableOf(list);
        frame(at);
    }

    private static boolean any(Structure s, Predicate<Atom> what) {
        for (Frame f : s.frames) for (Atom a : f.atoms) if (what.test(a)) return true;
        return false;
    }

    private void tableOf(AbstractTableModel m) {
        quiet = true;
        // the next model of a structure has the same columns: they keep their order, width and place
        boolean same = table.getRowSorter() != null && table.getModel().getColumnCount() == m.getColumnCount();
        for (int i = 0; same && i < m.getColumnCount(); i++) same = m.getColumnName(i).equals(table.getModel().getColumnName(i));
        List<? extends RowSorter.SortKey> keys = same ? table.getRowSorter().getSortKeys() : List.of();
        table.setAutoCreateColumnsFromModel(!same);
        table.setRowSorter(null);
        table.setModel(m);
        TableRowSorter<AbstractTableModel> sorter = new TableRowSorter<>(m);
        for (int i = 0; i < m.getColumnCount(); i++) sorter.setComparator(i, NUMBERS_FIRST);
        table.setRowSorter(sorter);
        sorter.setSortKeys(keys);
        for (int i = 0; !same && i < m.getColumnCount(); i++) {
            int chars = m.getColumnName(i).length();
            for (int r = 0; r < Math.min(50, m.getRowCount()); r++) chars = Math.max(chars, m.getValueAt(r, i).toString().length());
            table.getColumnModel().getColumn(i).setPreferredWidth(JBUI.scale(22 + 8 * Math.min(chars, 30)));
        }
        quiet = false;
        filter();
    }

    private void frame(int i) {
        boolean first = frame == null;
        frame = data.frames.get(i);
        chains = new Chains(data, frame);
        if (first) {
            quiet = true;
            style.setSelectedItem(chains.runs.isEmpty() ? Scene.Style.BALLS : Scene.Style.CARTOON);
            if (chains.runs.isEmpty() && !data.predicted) paint.setSelectedItem(Scene.Paint.ELEMENT);
            quiet = false;
        }
        if (collection()) {
            int row = table.convertRowIndexToView(i);
            quiet = true;
            if (row >= 0) { table.setRowSelectionInterval(row, row); table.scrollRectToVisible(table.getCellRect(row, 0, true)); } else table.clearSelection();
            quiet = false;
        } else tableOf(new Atoms(data, frame));
        overview();
        bonds = null;
        // steps of a trajectory and models of one structure keep the view; every molecule of a collection is centred
        build(!first && !collection());
    }

    /** Bonds and shapes are worked out in the background; only the newest request is shown. */
    private void build(boolean keepPlace) {
        if (frame == null) return;
        int mine = ++order;
        Structure d = data;
        Frame f = frame;
        Chains c = chains;
        List<Frame.Bond> known = bonds;
        Scene.Style st = (Scene.Style) style.getSelectedItem();
        Scene.Paint pa = (Scene.Paint) paint.getSelectedItem();
        boolean w = water.isSelected(), h = hydrogens.isSelected();
        ApplicationManager.getApplication().executeOnPooledThread(() -> {
            List<Frame.Bond> b = known == null ? Bonds.of(f) : known;
            Scene s = new Scene(d, f, b, c, st, pa, w, h);
            ApplicationManager.getApplication().invokeLater(() -> {
                if (disposed || mine != order) return;
                bonds = b;
                view.show(s, f, keepPlace);
                view.mark(atom);
            }, ModalityState.any());
        });
    }

    private void picked(int i) {
        // the picture may still show the model before this one
        if (frame == null || i >= frame.atoms.size()) return;
        if (i < 0) {
            view.mark(-1);
            if (!collection()) table.clearSelection(); // so that a click on the same row shows the atom again
            overview();
            return;
        }
        select(i);
        if (collection()) return;
        int row = table.convertRowIndexToView(i);
        if (row < 0) return;
        quiet = true;
        table.setRowSelectionInterval(row, row);
        table.scrollRectToVisible(table.getCellRect(row, 0, true));
        quiet = false;
    }

    private void overview() {
        atom = -1;
        overview.setVisible(false);
        details.setText(Describe.all(data, frame, chains));
        details.setCaretPosition(0);
    }

    void select(int i) {
        overview.setVisible(true);
        details.setText(Describe.atom(data, frame, bonds == null ? List.of() : bonds, i, atom));
        details.setCaretPosition(0);
        atom = i;
        view.mark(i);
    }

    private void filter() {
        if (!(table.getRowSorter() instanceof TableRowSorter<?> sorter)) return;
        String q = search.getText().trim().toLowerCase(Locale.ROOT);
        sorter.setRowFilter(q.isEmpty() ? null : new RowFilter<Object, Object>() {
            @Override public boolean include(Entry<?, ?> e) {
                for (int i = 0; i < e.getValueCount(); i++) if (e.getStringValue(i).toLowerCase(Locale.ROOT).contains(q)) return true;
                return false;
            }
        });
    }

    /** Numbers by value, then everything else by its letters. */
    private static final Comparator<String> NUMBERS_FIRST = (a, b) -> {
        Double x = number(a), y = number(b);
        if (x != null && y != null) return x.compareTo(y);
        if (x != null) return -1;
        return y != null ? 1 : a.compareToIgnoreCase(b);
    };

    /** Swing shows a text that starts with an html tag as a web page, pictures from the net included; text of a file must stay text. */
    private static String plain(String s) { return s.regionMatches(true, 0, "<html>", 0, 6) ? " " + s : s; }

    private static Double number(String s) {
        if (s.isEmpty() || s.length() > 25 || "-+.0123456789".indexOf(s.charAt(0)) < 0) return null;
        try { return Double.valueOf(s); } catch (NumberFormatException e) { return null; }
    }

    private static final class Atoms extends AbstractTableModel {
        private final Frame f;
        private final String[] names;
        Atoms(Structure s, Frame f) {
            this.f = f;
            String b = s.format == MolFormat.PQR || s.format == MolFormat.MOL2 ? "Charge" : s.predicted ? "pLDDT" : "B";
            names = new String[]{"Atom", "Name", "Element", "Residue", "Number", "Chain", "x", "y", "z", b};
        }
        @Override public int getRowCount() { return f.atoms.size(); }
        @Override public int getColumnCount() { return names.length; }
        @Override public String getColumnName(int c) { return names[c]; }
        @Override public Class<?> getColumnClass(int c) { return String.class; }
        @Override public Object getValueAt(int r, int c) {
            Atom a = f.atoms.get(r);
            return switch (c) {
                case 0 -> plain(a.serial); case 1 -> plain(a.name); case 2 -> plain(a.element); case 3 -> plain(a.res); case 4 -> a.hasSeq ? a.seq + a.ins : ""; case 5 -> plain(a.chain);
                default -> String.format(Locale.ROOT, c == 9 ? "%.2f" : "%.3f", c == 6 ? a.x : c == 7 ? a.y : c == 8 ? a.z : a.b);
            };
        }
    }

    private static final class Molecules extends AbstractTableModel {
        private final Structure s;
        private final List<String> keys;
        final int all;
        Molecules(Structure s) {
            this.s = s;
            Set<String> k = new LinkedHashSet<>();
            for (Frame f : s.frames) k.addAll(f.props.keySet());
            all = k.size();
            keys = new ArrayList<>(k).subList(0, Math.min(MAX_COLUMNS, all));
        }
        @Override public int getRowCount() { return s.frames.size(); }
        @Override public int getColumnCount() { return 3 + keys.size(); }
        @Override public String getColumnName(int c) { return c == 0 ? "No." : c == 1 ? "Name" : c == 2 ? "Atoms" : plain(keys.get(c - 3)); }
        @Override public Class<?> getColumnClass(int c) { return String.class; }
        @Override public Object getValueAt(int r, int c) {
            Frame f = s.frames.get(r);
            return c == 0 ? String.valueOf(r + 1) : c == 1 ? plain(f.name) : c == 2 ? String.valueOf(f.atoms.size()) : plain(f.props.getOrDefault(keys.get(c - 3), "").replaceAll("\\s+", " "));
        }
    }

    @Override public @NotNull JComponent getComponent() { return panel; }
    @Override public @Nullable JComponent getPreferredFocusedComponent() { return view; }
    @Override public @NotNull String getName() { return "Structure"; }
    @Override public void setState(@NotNull FileEditorState state) {}
    @Override public boolean isModified() { return false; }
    @Override public boolean isValid() { return file.isValid(); }
    @Override public @NotNull VirtualFile getFile() { return file; }
    @Override public void addPropertyChangeListener(@NotNull PropertyChangeListener l) {}
    @Override public void removePropertyChangeListener(@NotNull PropertyChangeListener l) {}
    @Override public void dispose() { disposed = true; view.stop(); }
}
