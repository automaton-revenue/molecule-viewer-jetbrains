package lab.molecules.ide;

import com.intellij.openapi.fileTypes.LanguageFileType;
import com.intellij.openapi.fileTypes.PlainTextLanguage;
import com.intellij.openapi.util.IconLoader;
import org.jetbrains.annotations.NotNull;

import javax.swing.Icon;

/** Text files with atoms: the normal editor stays available next to the picture. */
public final class MolFileType extends LanguageFileType {
    public static final MolFileType INSTANCE = new MolFileType();

    private static final Icon ICON = IconLoader.getIcon("/icons/molecule.svg", MolFileType.class);

    private MolFileType() { super(PlainTextLanguage.INSTANCE, true); }

    @Override public @NotNull String getName() { return "Molecular structure"; }
    /** Without this the type would be called "Plain text", and the IDE reports that as a fault of the plugin. */
    @Override public @NotNull String getDisplayName() { return getName(); }
    @Override public @NotNull String getDescription() { return "Molecular structure (PDB, mmCIF, SDF, MOL2, GRO, XYZ)"; }
    @Override public @NotNull String getDefaultExtension() { return "pdb"; }
    @Override public Icon getIcon() { return ICON; }
}
