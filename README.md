# Molecule viewer for PyCharm and other JetBrains IDEs

Opens PDB, mmCIF, SDF and MOL2 files in 3D, in a normal editor tab. Free, MIT licence.

![Haemoglobin as a cartoon, coloured by chain, with its sequences and a table of atoms](store/pictures/1_hemoglobin_4HHB.png)

## Install

1. Download `molecule-viewer-0.1.1.zip` from [Releases](https://github.com/automaton-revenue/molecule-viewer-jetbrains/releases). Do not unpack it.
2. In the IDE: **Settings > Plugins > gear icon > Install Plugin from Disk...** and choose the zip.
3. Open a `.pdb`, `.cif` or `.sdf` file.

Needs version 2025.2 or newer. The plugin is not in the JetBrains Marketplace and not signed, so the IDE may warn you and will not update it by itself.

## What it shows

- **Proteins, DNA and RNA as cartoons**, ligands as ball and stick; sticks and spheres too. Colour by chain, element, helix and strand, B value or position.
- **The sequence of every chain** as text to copy, with changed residues and the places where the chain is interrupted.
- **Predicted structures** open in the confidence colours (pLDDT).
- **SDF and MOL2 collections as a table**: sort, search and click through the molecules and their properties.
- **One atom**: click it for its residue, position, B value and bonds, and the distance to the atom picked before.
- **Models and trajectories**: step through NMR models and the frames of GRO and XYZ files.
- **Faults with their line number**: missing atoms, unreadable coordinates, bonds to atoms that are not there.

When a script writes the file again, the view follows.

![Ten molecules of an SDF file in a table, one of them drawn](store/pictures/3_molecules.png)

Formats: `.pdb .pdbqt .pqr .cif .mmcif .mcif .sdf .mol .mol2 .gro .xyz`, and `.gz` of the common ones.

## Limits

- The first 300,000 atoms are loaded, and the view says so.
- Bonds in PDB, mmCIF, GRO and XYZ follow from CONECT lines, the atom names of the usual amino acids, nucleotides and heme, and distances. LINK lines are not read. In a coarse model two side chains that lie too close can look bound. Helices and strands are estimated when the file names none.
- No binary formats (BinaryCIF, MMTF, XTC, DCD) and no symmetry copies.
- Not for Rider, where `.pdb` means debug symbols.
- A viewing aid, not a medical device.

## Privacy

Read-only: your files are never changed. No network use, no account, no tracking.

## Made by an AI

The code and this text were written by an AI (Claude) for the owner of this repository.

What was checked: the automatic tests, run against IntelliJ 2025.2 on Windows without a visible window, and the JetBrains plugin verifier against PyCharm 2026.2, which checks the code and does not run it. Nobody has used the plugin by hand in a running IDE yet, and it was not tried on a Mac or Linux. If something is wrong, please open an issue, if possible with the file or its PDB code.

## Build

JDK 21 and Gradle 9: `gradle test buildPlugin`. The zip lands in `build/distributions`.

The pictures show entries of the [PDB archive](https://www.wwpdb.org/about/usage-policies) (CC0 1.0). Not connected with JetBrains.
