# Structures

Structure and trajectory files analysed in the paper. All of them can be loaded into BondX Studio; the case studies in `TUTORIAL.md` (section 5) give the steps.

| Folder | Content | Page of BondX Studio |
|---|---|---|
| `HAL59/` | The 59 HAL59 dimers of GMTKN55 (XYZ) and `hal59.csv` with the CCSD(T)/CBS reference binding energies (kcal/mol) and the indices of the halogen (X), its bonded atom (A), and the acceptor (Y) | Materials |
| `scans/` | Rigid scans: 12 dimers at 0.90–1.50 times the equilibrium X···Y distance (`_d090` … `_d150`) and 6 dimers at C–X···Y angles of 180°–120° (`_a180` … `_a120`); `scans.csv` lists the files | Materials |
| `protein_test_set/` | The 56 protein files of the test set: 55 PLIP test files (`PLIP_LICENSE.txt`) and 1US0 with its ligand IDD594 from the PDB2PQR test data | T0, T1, T3a, Batch PDB |
| `forcefield_reference/` | 1AFS, 1AJJ, 1BX8, and 1A1P with the PDB2PQR reference PQR files (AMBER; CHARMM for 1AFS, 1AJJ, and 1BX8) used for the comparison of force-field charges | T0, T3a |
| `hIYD/` | 108 umbrella-sampling windows of iodotyrosine release from human iodotyrosine deiodinase (Karmakar and Mishra, *J. Chem. Inf. Model.* 2026, 66, 11191): topology (`.pdb`) and trajectory (`.dcd`) of each window, 11 361 frames in all. Folders C1, C2, and C3 hold pathways A, B, and C. Each file keeps the residues within 15 Å of the iodotyrosine, without water and ions. `windows.csv` gives the number of frames and the time between saved frames of each window; `published_screen/` holds the geometric screen of the earlier study (`C1_halo.out` … `C3_halo.out`) | T2 |
| `demo/` | The demo complex and a short demo trajectory | T0, T2 |

The hIYD files number the protein residues 1–440 (residues 1–220 are chain A, PDB residues 71–290; residues 221–440 are chain B, PDB residues 71*–290*). Residues 442 and 444 are the two iodotyrosines; the iodine carries an extra-point (EP) site, which BondX Studio removes when it reads the file.
