# Molecular Dynamics of HIV-1 Protease in Complex with the MK1 Inhibitor

> All-atom GROMACS molecular dynamics simulation (CHARMM36m / OPC water) of the
> HIV-1 protease + MK1 small-molecule inhibitor complex, with full conformational
> and thermodynamic analysis (RMSD, RMSF, Rg, SASA, H-bond timeline,
> Free Energy Landscape, hierarchical clustering).

**Course:** Conociverso Certificate in Computational Biology & Molecular Modeling — Module 6 (Molecular Dynamics of Small Molecules)
**Author:** Jordan Dautelle
**Repository content:** real outputs from the project (centered trajectory derivatives,
analysis plots, FEL minima, representative cluster structures, GROMACS input decks,
reproducibility notes).

---

## TL;DR results

| Metric                                  | Value                       |
|-----------------------------------------|-----------------------------|
| Starting structure                      | **PDB 1HSG** (HIV-1 protease + MK1) |
| Force field (protein)                   | **CHARMM36m**               |
| Force field (ligand)                    | CGenFF (CHARMM-GUI)         |
| Water model                             | **OPC** (4-point)           |
| Ionic conditions                        | 0.15 M K⁺ / Cl⁻             |
| Box / boundary conditions               | Rectangular, PBC xyz        |
| Reference temperature / pressure        | 298.15 K / 1.0 bar          |
| Production length                       | **50 ns** (dt = 4 fs)       |
| Trajectory frames analyzed              | 1 001 (every 10 ps)         |
| Backbone clusters identified (TTClust)  | **4**                       |
| Free Energy Landscape minima            | **4** (ΔG ≤ 1.72 kJ/mol)    |

The ligand stays inside the catalytic cleft for the full 50 ns, the backbone
RMSD plateaus quickly, and the FEL collapses to four well-defined basins —
consistent with a stably bound protease/inhibitor complex.

---

## Why HIV-1 protease × MK1?

HIV-1 protease is the aspartyl protease that cleaves the *gag* and *gag-pol*
polyproteins during HIV maturation; blocking it produces non-infectious viral
particles, which is why it has been one of the most successful antiviral drug
targets of the last three decades (saquinavir, indinavir, ritonavir,
darunavir, etc.). The enzyme is a homodimer with a catalytic Asp25/Asp25'
dyad buried under two highly flexible "flap" loops that have to open for
substrate binding and close around the bound inhibitor. Reproducing that
flap dynamics — and showing that the inhibitor stays in place — is exactly
what an MD simulation is supposed to demonstrate.

The starting structure for this project is **PDB 1HSG**, the crystal complex
of HIV-1 protease bound to the inhibitor referred to here as **MK1** (the
ligand record in 1HSG). The goal of the project was to **set up, run and
analyze an all-atom MD simulation of this complex from scratch** using a
modern CHARMM36m / OPC water force field, and to characterize the
conformational ensemble it explores at 298.15 K and 1 atm.

---

## Pipeline

```
   PDB 1HSG (HIV-1 protease + MK1)
        │
        ▼  remove crystallographic waters
   1HSG_clean.pdb
        │
        ▼  PDB2PQR @ pH 6.0  +  OpenBabel  (extract MK1, add H, → mol2)
   protonated receptor + MK1.mol2
        │
        ▼  CHARMM-GUI Solution Builder
            • rectangular box
            • OPC water
            • 0.15 M K+ / Cl-
            • CHARMM36m (protein) + CGenFF (ligand)
   GROMACS-ready system (step3_input.gro, topol.top, toppar/)
        │
        ▼  gmx mdrun (em_minimization.mdp)
   energy-minimized system
        │
        ▼  gmx mdrun (nvt_equilibration.mdp)  — V-rescale @ 298.15 K
   NVT-equilibrated system
        │
        ▼  gmx mdrun (npt_equilibration.mdp)  — Parrinello-Rahman @ 1 bar
   NPT-equilibrated system
        │
        ▼  gmx mdrun (md_production.mdp)      — 50 ns production
   md.xtc
        │
        ▼  gmx trjconv -pbc nojump  +  -center
   center.xtc / center.pdb
        │
        ▼  RMSD · RMSF · Rg · SASA · COM-dist · H-bonds
        ▼  PCA → gmx sham → Free Energy Landscape
        ▼  TTClust (ward linkage, 4 clusters)
   final analysis figures + representative PDBs
```

---

## Repository layout

```
M06-HIV1-Protease-MK1-MD-Pipeline/
├── README.md                                  this file
├── LICENSE
├── .gitignore
├── figures/
│   ├── md_analysis_timeline.png               RMSD / RMSF / Rg / SASA / COM-dist timeline
│   ├── md_top20_interactions.png              top-20 protein-MK1 H-bond contacts
│   ├── free_energy_landscape.png              FEL on PC1 / PC2
│   ├── free_energy_landscape_minima.png       FEL with the 4 minima annotated
│   ├── clustering_dendrogram.png              ward-linkage dendrogram
│   ├── clustering_distance.png                inter-cluster distance plot
│   ├── clustering_distance_matrix.png         frame-to-frame RMSD distance matrix
│   ├── clustering_histogram.png               cluster size histogram
│   └── clustering_timeline.png                cluster assignment over time
├── data/
│   ├── reference/
│   │   ├── 1HSG_HIV1_protease_MK1_complex.pdb   experimental starting structure
│   │   ├── fel_minimum_1.pdb                    representative structure of the global FEL minimum
│   │   ├── fel_minima_energy_frames.csv         frame index + free energy of each FEL minimum
│   │   └── rmsd_between_clusters.csv            pairwise RMSD between cluster centroids
│   ├── gromacs_inputs/
│   │   ├── em_minimization.mdp                  steepest-descent minimization
│   │   ├── nvt_equilibration.mdp                NVT equilibration
│   │   ├── npt_equilibration.mdp                NPT equilibration
│   │   └── md_production.mdp                    50 ns production
│   └── ligand/
│       ├── MK1_ligand.mol2                      MK1 inhibitor (Tripos mol2 for CHARMM-GUI)
│       └── MK1_ligand.pdb                       MK1 inhibitor (PDB)
└── scripts/
    ├── prepare_system.md                        PDB cleanup → PDB2PQR → OpenBabel → CHARMM-GUI
    └── run_md_pipeline.md                       EM → NVT → NPT → production → trjconv → analyses
```

Large binary GROMACS outputs (`*.xtc`, `*.trr`, `*.cpt`, `*.tpr`, `*.edr`) are
excluded by `.gitignore` — the project ships the post-processed plots, the FEL
minima, the cluster centroids, and the input decks needed to reproduce the run.

---

## Analyses performed

- **RMSD** of the protein backbone vs. the starting frame — measures **global
  stability**. A flat plateau indicates the simulation has equilibrated and
  the fold is preserved.
- **RMSF** per residue — measures **local flexibility**. Peaks pick out the
  mobile loops (notably the catalytic flaps of HIV-1 protease); valleys mark
  the rigid β-sheet core.
- **Radius of gyration (Rg)** — overall **compactness** of the protein; a
  stable Rg confirms the homodimer did not partially unfold.
- **SASA** (solvent-accessible surface area) — **solvent exposure**; useful
  to detect opening/closing of the flap loops over the trajectory.
- **Center-of-mass distance** between the protease and MK1 — confirms the
  ligand **remains bound** for the full 50 ns.
- **Hydrogen-bond timeline** — number and identity of protein–MK1 H-bonds per
  frame; the top-20 occupancy bar plot (`figures/md_top20_interactions.png`)
  ranks the **key interaction hot-spots**.
- **Free Energy Landscape (FEL)** — `gmx sham` on the first two PCA
  eigenvectors converts the population density into a 2-D ΔG surface; local
  minima correspond to **thermodynamically stable conformational basins**.
  Four minima were identified (ΔG ≤ 1.72 kJ/mol relative to the global one,
  see `data/reference/fel_minima_energy_frames.csv`).
- **Hierarchical clustering** (TTClust, ward linkage on backbone RMSD) — the
  trajectory partitions into **4 conformational states**; representative
  structures and inter-cluster RMSDs are included.

---

## Tools used

| Stage                                         | Tool                                  |
|-----------------------------------------------|---------------------------------------|
| Source structure                              | RCSB PDB · entry **1HSG**             |
| pH-corrected protonation                      | **PDB2PQR** (PROPKA back-end)         |
| Ligand extraction / hydrogen addition / mol2  | **OpenBabel**                         |
| Box building, solvation, parameterization     | **CHARMM-GUI** Solution Builder       |
| Protein force field                           | **CHARMM36m**                         |
| Water model                                   | **OPC**                               |
| Minimization · NVT · NPT · production         | **GROMACS** (`gmx grompp`, `gmx mdrun`) |
| PBC unwrap & centering                        | **`gmx trjconv -pbc nojump -center`** |
| RMSD / RMSF / Rg / SASA / H-bond              | `gmx rms`, `gmx rmsf`, `gmx gyrate`, `gmx sasa`, `gmx hbond` |
| PCA + Free Energy Landscape                   | `gmx covar`, `gmx anaeig`, `gmx sham` |
| Conformational clustering                     | **TTClust 4.10** (ward linkage)       |
| Trajectory analysis / visualization           | MDAnalysis · PyMOL · UCSF ChimeraX    |

---

## Reference

- Abraham, M. J. *et al.* **GROMACS: high performance molecular simulations
  through multi-level parallelism from laptops to supercomputers.**
  *SoftwareX* **1–2**, 19–25 (2015).
- Huang, J. *et al.* **CHARMM36m: an improved force field for folded and
  intrinsically disordered proteins.** *Nat. Methods* **14**, 71–73 (2017).
- Izadi, S., Anandakrishnan, R. & Onufriev, A. V. **Building water models:
  a different approach (OPC).** *J. Phys. Chem. Lett.* **5**, 3863–3871 (2014).
- Chen, Z. *et al.* **Crystal structure at 1.9 Å resolution of human
  immunodeficiency virus (HIV) II protease complexed with L-735,524, an
  orally bioavailable inhibitor of the HIV proteases.** *J. Biol. Chem.*
  **269**, 26344–26348 (1994). PDB ID: **1HSG**.

---

## License

MIT — see `LICENSE`.
