package lab.molecules.ide;

import com.intellij.icons.AllIcons;
import com.intellij.openapi.fileTypes.FileType;
import org.jetbrains.annotations.NotNull;

import javax.swing.Icon;

/** Files such as 1abc.pdb.gz, read without unpacking them to disk. */
public final class CompressedFileType implements FileType {
    public static final CompressedFileType INSTANCE = new CompressedFileType();

    private CompressedFileType() {}

    @Override public @NotNull String getName() { return "Molecular structure, compressed"; }
    @Override public @NotNull String getDescription() { return "Compressed molecular structure"; }
    @Override public @NotNull String getDefaultExtension() { return "pdb.gz"; }
    @Override public Icon getIcon() { return AllIcons.FileTypes.Archive; }
    @Override public boolean isBinary() { return true; }
}
