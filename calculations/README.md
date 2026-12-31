# Calculations

This folder holds the input and output files of every quantum-chemical calculation reported in the paper. BondX Studio wrote all input files of sets A–J. Set K holds the published hIYD inputs with an added acetyl cap. `hIYD_published/` holds the 56 archived QM outputs of the earlier hIYD study (Karmakar and Mishra, *J. Chem. Inf. Model.* 2026, 66, 11191), which BondX Studio read in the case study.

Each set folder contains `inputs/` and `outputs/`. An output has the same name as its input, with `.log` (Gaussian) or `.out` (ORCA, Q-Chem).

| Folder | Content |
|---|---|
| `inputs/gaussian/`, `outputs/gaussian/` | Gaussian 16 NBO jobs (`.gjf`, `.log`) |
| `inputs/gaussian_cp/`, `outputs/gaussian_cp/` | Gaussian 16 counterpoise jobs (`counterpoise=2`) |
| `inputs/orca/` | ORCA NBO inputs (not run; they need the licensed NBO 7 program) |
| `inputs/orca_cp/`, `outputs/orca_cp/` | ORCA single points for the counterpoise energy: dimer (`_cp_AB`) and each fragment with the ghost basis of the other (`_cp_A`, `_cp_B`) |
| `inputs/qchem/`, `outputs/qchem/` | Q-Chem NBO jobs (no second-order table was printed; see below) |
| `inputs/qchem_eda/`, `outputs/qchem_eda/` | Q-Chem ALMO-EDA jobs |
| `inputs/manifests/` | BondX manifest of each model (every QM atom in input order, with its source atom, fragment, and charge). Set K and `hIYD_published/` have *reading manifests*, built from the geometry of each output because their inputs were not written by BondX Studio: fragments from covalent bonds (1.25 × sum of covalent radii), fragment 1 = the molecule holding the iodine, and every N, O, and S atom and five- or six-membered ring of fragment 2 as a candidate |
| `inputs/xyz/` | Cartesian coordinates of each model |
| `inputs/mm_charges/` | MM point charges of the QM/MM models (set F) |

## Job sets

| Set | Content | Input files | Outputs |
|---|---|---|---|
| A_HAL59 | 59 HAL59 dimers (GMTKN55) at their reference geometries | 177 NBO (59 Gaussian, 59 ORCA, 59 Q-Chem), 59 EDA, 236 CP (59 Gaussian, 177 ORCA) | 59 Gaussian NBO, 59 Q-Chem NBO, 59 EDA, 59 Gaussian CP, 177 ORCA |
| B_scan_distance | 12 dimers × 8 X···Y distances (0.90–1.50 *d*<sub>eq</sub>), rigid | 288 NBO, 96 EDA, 384 CP | 96, 96, 96, 96, 288 |
| C_scan_angle | 6 dimers × 7 C–X···Y angles (180°–120°), rigid | 126 NBO, 42 EDA, 168 CP | 42, 42, 42, 42, 126 |
| D_method_basis | 12 dimers × 8 levels | 276 NBO (84 Gaussian, 96 ORCA, 96 Q-Chem) | 84 Gaussian NBO, 96 Q-Chem NBO |
| E_eda_settings | 12 dimers × 3 EDA settings (def2-SVPD; def2-QZVP; def2-TZVPD without BSSE correction) | 36 EDA | 36 |
| F_protein | 89 protein models of 1US0, 2W0S, 1P5E, 4AGL, 4GQL, and 4DST | 267 NBO, 9 EDA, 36 CP | 89 Gaussian NBO, 89 Q-Chem NBO, 9 EDA, 9 Gaussian CP, 27 ORCA |
| G_poor_lewis_bases | 17 hIYD frames: 12 contacts with poor Lewis bases and 5 Lewis-base controls, default BondX options | 17 Gaussian NBO | 17 |
| J_4dst_amide | 4DST Cl···N Gly75 with the intact amide (gas cluster, PCM cluster, QM/MM) | 3 Gaussian NBO | 3 |
| K_hiyd_amide | 18 published hIYD backbone-N poses with an acetyl cap | 18 Gaussian NBO | 18 |
| hIYD_published | 56 archived QM-cluster jobs of the earlier hIYD study, folders C1–C3 = pathways A–C; reading manifests in `manifests/` | 56 (`.com`) | 56 (`.log`) |

Total of sets A–K: 2238 input files (1172 NBO, 242 EDA, 824 CP) and 1856 output files.

## Levels of theory and programs

| Job | Level | Program |
|---|---|---|
| NBO (sets A–C, F, G, J; set D reference level) | ωB97X-D/def2-TZVP | Gaussian 16 Rev. B.01, NBO 3.1 (`pop=nbo`) |
| NBO, set D | HF, B3LYP-D3(BJ), PBE0-D3(BJ), M06-2X, and ωB97X-D with def2-TZVP; ωB97X-D with def2-SVP and def2-QZVP | Gaussian 16; the def2-TZVPD inputs exist for ORCA and Q-Chem only |
| NBO, set K | B3LYP-D3/6-311++G(d,p) with LANL2DZdp on I, CPCM ε = 4 (published level) | Gaussian 16 |
| ALMO-EDA | ωB97X-V/def2-TZVPD, EDA2, counterpoise-corrected CT, gas phase | Q-Chem 6.2.2 |
| Counterpoise energy | ωB97X-D/def2-TZVP (`counterpoise=2`) | Gaussian 16 |
| Counterpoise energy | ωB97X-V/def2-TZVPD, RIJCOSX, def2/J (three single points) | ORCA 5.0.1 |

Iodine uses the def2 effective core potential. Protein cluster models with PCM use CPCM with ε = 4; the protein EDA and counterpoise jobs are gas phase. QM/MM models carry the MM point charges in the input.

## Outcome of every job

| Jobs | Outcome |
|---|---|
| Gaussian NBO, sets A–F (370) and G, J (20) | All terminated normally; all matched their manifests atom by atom |
| Gaussian NBO, set K (18) | 17 terminated normally; 1 (`hiyd_pub_C3_ALA279_amide`, pathway C) stopped in the NBO step after the complete NBO analysis had been printed. Read with reading manifests |
| ORCA NBO (382) | Not run |
| Q-Chem NBO (382) | No second-order perturbation table, so no NBO value comes from Q-Chem. 343 jobs ran with NBO 1 but without the `$nbo E2PERT` block (the input files here are as run); 12 def2-QZVP jobs of set D stopped because the NBO 5 of Q-Chem does not support pure g functions; the 27 PCM-cluster jobs of set F stopped at the input check, because the run used the keyword `SolventDielectric` in the `$solvent` section (the files here are the inputs as BondX Studio writes them) |
| Q-Chem ALMO-EDA (242) | 239 finished; 3 of set F (2W0S chain A, 1P5E chain A, 4GQL) stopped during the fragment calculations without a result |
| Gaussian counterpoise (206) | All terminated normally |
| ORCA single points (618) | 615 terminated normally; the 3 of the 4GQL cluster stopped during the SCF without a result |

Every output in this folder was compared with its input: the Gaussian outputs by the echoed charge, multiplicity, and coordinates, and the ORCA and Q-Chem outputs by the echoed input file. All agree, except the 27 Q-Chem PCM jobs above, which stopped before echoing their input.

## Checking the results with the web tool

Every NBO value of the paper (sets A–D, F, G, J, K, and the 56 archived hIYD outputs) can be reproduced in BondX Studio without any other program: open **T3b NBO screen**, load the manifest (`inputs/manifests/<name>_manifest.json`), and drop the Gaussian output (`outputs/gaussian/<name>.log`). The ALMO-EDA terms follow on **T4 ALMO-EDA** by dropping `outputs/qchem_eda/<name>_eda.out` for the same model. The tutorial gives the steps in detail. The counterpoise energies are not read by the application. Gaussian prints them directly (`complexation energy = … kcal/mole (corrected)`); for ORCA, the interaction energy is E(AB) − E(A) − E(B) from the line `FINAL SINGLE POINT ENERGY` of the three outputs `_cp_AB`, `_cp_A`, and `_cp_B` (1 hartree = 627.5095 kcal/mol).
