# BondX Studio tutorial

This tutorial is the manual of BondX Studio. It explains how to use the application and, as case studies, how to reproduce the calculations of the paper with the web tool. A shorter form opens with the **Tutorial** button in the top bar of the application.

**Contents**

1. [Open the application](#1-open-the-application)
2. [The pages](#2-the-pages)
3. [A first run with the demo complex](#3-a-first-run-with-the-demo-complex)
4. [Your own structure, step by step](#4-your-own-structure-step-by-step)
5. [Case studies: the calculations of the paper](#5-case-studies-the-calculations-of-the-paper)
6. [What BondX Studio writes](#6-what-bondx-studio-writes)
7. [What BondX Studio does not do](#7-what-bondx-studio-does-not-do)

---

## 1. Open the application

- Online: <https://compchemsk.github.io/BondX-Studio/>
- Offline: download `index.html` from this repository and open it in a current web browser (Chrome, Firefox, Edge, or Safari).

Nothing has to be installed and no account is needed. Files are read on your computer and are not uploaded. The application makes network requests only to download a PDB entry from RCSB when you ask for one and to load the 3Dmol.js viewer; the hosted site also counts anonymous page views. A copy opened from disk does not contact the counter.

---

## 2. The pages

The sidebar lists the pages in the order of the workflow. Each tier adds one kind of evidence, and you can stop after any tier.

| Page | Tier | What it does | Result |
|---|---|---|---|
| Load structure | T0 | Reads a PDB or PQR file or fetches a PDB entry; removes virtual sites (EP, LP, XX) | Clean structure with chains, hydrogens, and charges |
| Find halogen contacts | T1 | Tests every C–X bond (X = Cl, Br, I) against N, O, and S atoms and aromatic rings | Contacts with distance *d*, angles θ<sub>1</sub> and θ<sub>2</sub>, and geometric score *G* (0–1); flags for poor Lewis bases and short contacts |
| Dynamics | T2 | Repeats the T1 test in every frame of a trajectory | Occupancy *f*, residence time τ (ps), persistence score *D*, best frame |
| QM model & charges | T3a | Cuts a QM cluster or QM/MM model with force-field protonation and charges | Gaussian, ORCA, and Q-Chem inputs with a manifest |
| NBO screen | T3b | Reads the NBO second-order table and sums the valence donation from the acceptor into σ*(C–X) | Orbital-supported (ΣE(2) ≥ 0.8 kcal/mol), inconclusive (0.3–0.8), or not supported (< 0.3) |
| ALMO-EDA | T4 | Reads the frozen (FRZ), polarization (POL), and charge-transfer (CT) energies | χ<sub>CT</sub> = CT/(POL + CT) |
| Rank & report | T5 | Ranks by the NBO decision, then by the index BXQI (0–100) | Ranking, HTML report, CSV tables, JSON run record |
| Batch PDB | tool | Runs T0–T1 on many PDB files or IDs | One table of contacts |
| Materials | tool | Reads a CIF (with symmetry operators) or an XYZ cluster and finds C–X···Y contacts | Contacts and two-molecule QM models |
| Tutorial, All parameters, Method | reference | Tutorial; every parameter with its default; equations and data | — |

Every page shows its assumptions and settings. A changed setting is marked and written to the report. **All parameters** lists all settings; **Export parameters (JSON)** and **Import…** save and restore them.

---

## 3. A first run with the demo complex

1. Open **T0 Load structure** and press **Load built-in demo complex**.
2. Open **T1 Find halogen contacts** and press **Run detection**. The table lists each contact with *d*, θ<sub>1</sub>, θ<sub>2</sub>, *G*, and flags. Click a row to see the contact in the 3D viewer. Tick the contacts you want and press **Send selected to registry →**.
3. (Optional) Open **T2 Dynamics**, press **Generate demo trajectory (synthetic)**, and then **Analyse trajectory**.
4. Open **T3a QM model & charges**, select a contact, and press **Build QM model for selected**. Press **Download job bundle (.zip)** to get the input files and the manifest.
5. To try **T3b** and **T4** without running a QM job, use the **Testing aid** on these pages, which writes a *synthetic* output for the selected model. Synthetic outputs are for practice only.
6. Open **T5 Rank & report** and press **Report (HTML)**, **Scores (CSV)**, or **Run record (JSON)**.

---

## 4. Your own structure, step by step

### T0 · Load structure

- Type a four-letter PDB ID and press **Fetch from RCSB**, or drop a `.pdb`, `.ent`, or `.pqr` file.
- A PQR file brings its own partial charges (for example, from PDB2PQR with PROPKA). A PDB file uses the force-field charges of BondX Studio (AMBER ff14SB or ff19SB, or CHARMM36).
- Residue names in the file (HID, HIE, HIP, ASH, GLH, LYN, CYX) and hydrogens in the file override the default protonation at pH 7. Every His near a halogen is listed with a warning.
- Ligand charges come from a `.mol2` or `.pqr` file. Without one, BondX Studio builds the ligand hydrogens and charge from one Kekulé structure and checks the hydrogen count against the formula in the PDB file. Basic amines, tetrazoles, and acyl sulfonamides are flagged, because their state at pH 7 is often charged.
- Choose the chains to keep and check the composition table.

### T1 · Find halogen contacts

- A contact passes T1 when *d* is at most the cut-off for the halogen–acceptor pair and θ<sub>1</sub> lies between 140° and 180° (defaults; see **All parameters**).
- Poor Lewis bases are flagged: N atoms with a delocalized lone pair (backbone amide N, Asn ND2, Gln NE2, Trp NE1) and protonated N atoms (Lys NZ, Arg). Such a contact can also be an N–H···X hydrogen bond.
- Contacts with *d* below 0.80 of the van der Waals sum are flagged as short.
- Fluorine is off by default; it can be switched on but has no tested result.

### T2 · Dynamics

- Choose **Current structure** or **Upload topology PDB** (the atom order must match the trajectory), and drop a `.dcd`, multi-model `.pdb`, or multi-frame `.xyz` trajectory. Convert GROMACS `.xtc` or AMBER `.nc` files once with `gmx trjconv` or `cpptraj`.
- Set **Time between saved frames** (ps) and, if needed, the **Frame stride**. The residence time τ and the scale τ<sub>0</sub> = 100 ps are in ps, so *D* does not depend on how often frames were saved. When frames are τ<sub>0</sub> or more apart, *D* is practically the occupancy.
- Frames of biased runs (umbrella windows) are counted without reweighting.
- Press **Analyse trajectory**, and then **Send best frames to registry →** to model the best frame of a contact.

### T3a · QM model and charges

- Choose a **cluster** model (gas phase or PCM) or a **QM/MM** model with point charges, the QM shell, the force field, and the boundary scheme (RC, RCD, Z1, Z2, or Z3).
- Cut bonds are capped with hydrogen atoms. A backbone acceptor keeps its amide. Residues with an N–H or O–H group within 3.6 Å of the halogen are added, so that a competing hydrogen bond is inside the model.
- Gaussian 16 with its built-in NBO (`pop=nbo`) is the tested NBO route. ORCA and Q-Chem NBO inputs are untested and hidden unless **Allow untested routes** is ticked.
- **Download job bundle (.zip)** gives the input files, the manifest (every QM atom with its source atom, fragment, and charge), the XYZ file, and, for QM/MM, the MM charges. Each input carries the manifest ID in its title line.
- Run the jobs on your own computer or cluster.

### T3b · NBO screen

- Select the model (or load its `manifest.json`), and drop the Gaussian output.
- BondX Studio first checks the output against the manifest atom by atom; an output that does not match is refused.
- ΣE(2) is the sum of the valence terms LP(Y) → σ*(C–X) (or of the ring π bonds for a ring acceptor). Rydberg terms LP(Y) → RY*(X) are shown beside it but are not part of the decision. Intramolecular terms are excluded.
- Donation from the halogen into N–H or O–H antibonds of the acceptor side is shown; when it exceeds ΣE(2), the contact is flagged as a competing hydrogen bond.
- ΣE(2) is not a binding energy. It stays high for bent and compressed contacts, so the T1 limits remain part of the decision.

### T4 · ALMO-EDA

- Press **Generate EDA input** for the selected model and run it with Q-Chem.
- Drop the Q-Chem output. BondX Studio reads FRZ, POL, CT, and the total energy (kcal/mol) and reports χ<sub>CT</sub>. In a protein cluster the EDA covers every contact between the two fragments, not only the halogen bond.

### T5 · Rank and report

- The ranking follows the NBO decision first and BXQI second. BXQI is a weighted geometric mean of the tiers that could be evaluated; it ranks candidates and has no grades.
- **Report (HTML)** writes one file with every input, parameter, assumption, and result. **Run record (JSON)** holds the same information for reuse. **Save session** (top bar) stores the whole session so that it can be reloaded.

---

## 5. Case studies: the calculations of the paper

The folders `calculations/` and `structures/` hold everything needed. The numbers to compare with are in the tables of the Supporting Information of the paper.

### 5.1 NBO decision of any job in sets A–J

1. Open **T3b NBO screen**.
2. Load the manifest, for example `calculations/A_HAL59/inputs/manifests/NH3_PhBr_manifest.json`.
3. Drop the matching Gaussian output, `calculations/A_HAL59/outputs/gaussian/NH3_PhBr.log`.
4. The page shows the atom-by-atom check, the valence ΣE(2), the Rydberg part, the competing-hydrogen-bond donation, and the decision.

The same steps work for every job with a manifest: sets A (HAL59), B (distance scans), C (angle scans), D (levels of theory), F (protein models), G (poor Lewis bases and controls), and J (4DST with the intact amide).

### 5.2 ALMO-EDA

Load the manifest of the model on **T3b NBO screen** as in 5.1, open **T4 ALMO-EDA**, select the same model, and drop `outputs/qchem_eda/<name>_eda.out` of the same set (sets A, B, C, E, and F).

### 5.3 Halogen contacts of the protein test set

1. Open **T0 Load structure** and drop a file from `structures/protein_test_set/`, for example `2w0s.pdb`.
2. Open **T1 Find halogen contacts** and press **Run detection** with the default settings.
3. **Batch PDB** runs the same test on several files at once.

### 5.4 Protein QM models

Load a protein of set F (`1us0_idd594.pdb`, `2w0s.pdb`, `1p5e.pdb`, `4agl.pdb`, `4gql.pdb`, or `4dst.pdb`), find its contact on T1, and build a model on T3a. Each model of `calculations/F_protein/` has a manifest that lists the model type, QM shell, level, assumptions, and every atom with its source atom and charge, so a model built in the application can be compared with it. The models of sets G and J use the default options of BondX Studio; the 89 models of set F used four non-default options, which are listed in the Supporting Information.

### 5.5 Force-field charges

`structures/forcefield_reference/` holds four proteins (1AFS, 1AJJ, 1BX8, 1A1P) with the PDB2PQR reference files (AMBER, and CHARMM for three of them). Load the PDB file and choose a force field on **T0 Load structure**, find a contact, and build a QM/MM model on **T3a** with the whole structure as embedding (**Embedding radius** 0, the default). The MM charge file of the job bundle then lists the force-field charge of every atom outside the QM region and the manifest those of the QM atoms; both can be compared atom by atom with the PDB2PQR file.

### 5.6 Geometry of the HAL59 dimers and the scans

Open **Materials**, drop an XYZ file from `structures/HAL59/` or `structures/scans/`, and press **Find halogen bonds**. The table gives *d*, θ<sub>1</sub>, and *G* for atom acceptors; ring acceptors are not listed on this page. For the two S-acceptor dimers 25_benBr-mSH and 26_benI-mSH, the page gives *G* = 0.657 and 0.743 (see the Supporting Information, HAL59 table). `HAL59/hal59.csv` and `scans/scans.csv` give the reference binding energies and the indices of the halogen, its carbon, and the acceptor in each file.

### 5.7 Persistence in the hIYD release windows

1. Open **T2 Dynamics**, choose **Upload topology PDB**, and drop a topology from `structures/hIYD/`, for example `C1/C1_US-10.8.pdb`.
2. Drop the matching trajectory, `C1/C1_US-10.8.dcd`.
3. Set **Time between saved frames** (ps) to the value given for this window in `structures/hIYD/windows.csv` (100–240 ps), and press **Analyse trajectory**.

Folders C1, C2, and C3 are the release pathways A, B, and C. The EP site on the iodine is removed when the file is read.

### 5.8 Set K and the published hIYD outputs

Their inputs were not written by BondX Studio, so each output has a *reading manifest* built from its own geometry (`calculations/K_hiyd_amide/inputs/manifests/` and `calculations/hIYD_published/manifests/`). Load the manifest on **T3b NBO screen** and drop the matching output, as in 5.1. The page lists every N, O, and S atom and ring of the partner fragment with *d*, θ<sub>1</sub>, and ΣE(2); the published acceptor of each pose is the candidate with the distance and angle given in the Supporting Information. For backbone-N acceptors, the decision of the paper comes from set K.

`structures/hIYD/published_screen/` holds the geometric screen of the earlier study for comparison with T2. Its residue indices start at 0 (add 1), and its frame numbers count the full trajectories (20 ps apart); the files in `structures/hIYD/` keep every *n*-th frame, with *n* = (time between saved frames)/20 ps from `windows.csv`.

### 5.9 What needs a calculator

- **Counterpoise energies:** Gaussian prints the corrected complexation energy; for ORCA, subtract the fragment energies from the dimer energy (see `calculations/README.md`).
- **Statistics:** Spearman coefficients, mean absolute errors, and bootstrap intervals are computed from the values the application shows or writes to its CSV files.
- **Timings** depend on the computer.

---

## 6. What BondX Studio writes

| File | Content |
|---|---|
| Job bundle (`.zip`) | Gaussian, ORCA, and Q-Chem inputs, manifest (`.json`), XYZ file, MM charges (QM/MM) |
| Report (`.html`) | Every input, parameter, assumption, change, and result in one file |
| Scores (`.csv`) | One row per contact with all tier values |
| Run record (`.json`) | Machine-readable record of the run |
| Session (`.json`) | The full session, which can be reloaded |

---

## 7. What BondX Studio does not do

- It does not run quantum-chemical jobs.
- It does not compute binding energies, and ΣE(2) is not a binding energy. The NBO screen shows orbital support; it does not prove that a contact is attractive.
- It does not predict p*K*<sub>a</sub> values; load a PROPKA, Epik, or similar result as a PQR or MOL2 file.
- It does not read GROMACS `.xtc` or AMBER `.nc` files directly.
- It gives no tested result for fluorine.
- It does not reweight biased (umbrella) trajectories.
- It does not replace a free-energy study of binding.
