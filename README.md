# BondX Studio

BondX Studio is a web application that screens geometric halogen contacts (C–X···Y, X = Cl, Br, I) in protein structures and molecular dynamics trajectories. It builds force-field-consistent QM cluster and QM/MM models of each contact, writes the Gaussian, ORCA, and Q-Chem input files with an atom-by-atom manifest, reads the NBO and ALMO-EDA outputs back onto the original atoms, and reports for each contact whether it is orbital-supported, inconclusive, or not supported at the stated level of theory.

- **Open the application:** <https://compchemsk.github.io/BondX-Studio/> (no registration, no installation)
- **Offline use:** download `index.html` and open it in a web browser
- **Archived release:** Zenodo, doi:[10.5281/zenodo.24853631](https://doi.org/10.5281/zenodo.24853631)
- **License:** MIT (see `LICENSE`)
- **Manual and case studies:** [`TUTORIAL.md`](TUTORIAL.md); a shorter form opens with the **Tutorial** button inside the application

BondX Studio runs entirely in the browser. Structures, trajectories, and output files are read on the user's computer and are not uploaded. The application does not run quantum-chemical jobs; the user runs the input files it writes.

## Repository contents

| Path | Content |
|---|---|
| `index.html` | The complete application (one file) |
| `TUTORIAL.md` | Manual: step-by-step use of every page, and case studies that reproduce the calculations of the paper with the web tool (HAL59 benchmark, protein test set, protein QM models, force-field charges, and hIYD release trajectories) |
| `calculations/` | Input and output files of all quantum-chemical calculations reported in the paper (job sets A–K) and the 56 archived hIYD QM outputs read in the case study; see [`calculations/README.md`](calculations/README.md) |
| `structures/` | Structure and trajectory files analysed in the paper, ready to load into the web tool; see [`structures/README.md`](structures/README.md) |
| `LICENSE`, `CITATION.cff`, `.zenodo.json` | License and citation metadata |

## Requirements

- Tiers T0–T3a (loading, geometry, persistence, and QM model building) and the reading of all outputs need only a current web browser.
- The tested NBO route needs Gaussian 16 (with its built-in NBO 3.1); the ALMO-EDA needs Q-Chem. Both are run by the user outside the application.

## FAIR data and long-term availability

- **Findable:** archived at Zenodo with a DOI; public GitHub repository.
- **Accessible:** hosted web application and a single HTML file that runs in any current browser without a server.
- **Interoperable:** standard formats in (PDB, PQR, CIF, MOL2, DCD, XYZ) and out (CSV, JSON, HTML, and Gaussian, ORCA, and Q-Chem input files).
- **Reusable:** MIT license; every parameter, assumption, and change is shown in the application and written to the HTML report and the JSON run record.

The authors maintain the hosted site and this repository. Problems can be reported through the issue tracker of this repository. Because the application needs no server, the downloaded file, this repository, and the Zenodo archive keep it usable independently of the hosted site.

## Citation

Karmakar, S.; Mishra, S. BondX Studio: Screening Geometric Halogen Contacts with Force-Field-Consistent QM Models, NBO Analysis, and ALMO-EDA. *J. Chem. Inf. Model.* (submitted).

Karmakar, S.; Mishra, S. BondX Studio. Zenodo, 2026. https://doi.org/10.5281/zenodo.24853631

## Contact

Soumyajit Karmakar and Sabyashachi Mishra, Department of Chemistry, Indian Institute of Technology Kharagpur, India.
soumyajitkarmakar9991@kgpian.iitkgp.ac.in · mishra@chem.iitkgp.ac.in
