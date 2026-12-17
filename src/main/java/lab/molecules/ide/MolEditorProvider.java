package lab.molecules.ide;

import com.intellij.openapi.fileEditor.FileEditor;
import com.intellij.openapi.fileEditor.FileEditorPolicy;
import com.intellij.openapi.fileEditor.FileEditorProvider;
import com.intellij.openapi.project.DumbAware;
import com.intellij.openapi.project.Project;
import com.intellij.openapi.vfs.VirtualFile;
import lab.molecules.core.MolFormat;
import lab.molecules.core.Kind;
import org.jetbrains.annotations.NotNull;

import java.io.IOException;
import java.io.InputStream;

public final class MolEditorProvider implements FileEditorProvider, DumbAware {
    @Override public boolean accept(@NotNull Project project, @NotNull VirtualFile file) {
        return !file.isDirectory() && MolFormat.byName(file.getName()) != null && !elsewhere(file);
    }

    /** A text file of another kind opens as if this plugin were not there. */
    private static boolean elsewhere(VirtualFile file) {
        if (file.getLength() == 0 || file.getFileType().isBinary()) return false;
        try (InputStream in = file.getInputStream()) { return Kind.elsewhere(in.readNBytes(Kind.BYTES), file.getName()); } catch (IOException e) { return false; }
    }

    @Override public @NotNull FileEditor createEditor(@NotNull Project project, @NotNull VirtualFile file) { return new MolEditor(file); }
    @Override public @NotNull String getEditorTypeId() { return "molecule-view"; }
    @Override public @NotNull FileEditorPolicy getPolicy() { return FileEditorPolicy.PLACE_BEFORE_DEFAULT_EDITOR; }
}
