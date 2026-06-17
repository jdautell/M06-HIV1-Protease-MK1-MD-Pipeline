# GROMACS MD pipeline — minimization, equilibration, production, analysis

All `.mdp` files used here are committed under `data/gromacs_inputs/`. The
trajectory itself (`md.xtc`) is excluded from the repository because of its
size; the post-processed centered trajectory `center.xtc` is what feeds every
downstream analysis below.

---

## 1. Energy minimization

Steepest-descent minimization with position restraints on the protein
backbone, performed with CHARMM36m + OPC water on the CHARMM-GUI-built box.

```bash
gmx grompp -f em_minimization.mdp -c step3_input.gro -p topol.top -o em.tpr
gmx mdrun  -v -deffnm em
```

Key settings (`em_minimization.mdp`):
- integrator = steep
- emtol = 1000 kJ/mol/nm
- vdw-modifier = Force-switch (CHARMM36m recommendation)
- coulombtype = PME, rcoulomb = 1.2 nm, rvdw = 1.2 nm

---

## 2. NVT equilibration (temperature)

Constant-volume / constant-temperature stage. Velocities are generated from a
Maxwell-Boltzmann distribution at 298.15 K. Backbone position restraints are
kept on.

```bash
gmx grompp -f nvt_equilibration.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr
gmx mdrun  -v -deffnm nvt
```

- integrator = md (leap-frog), dt = 1 fs, 125 000 steps (125 ps)
- thermostat: V-rescale (modified Berendsen) on two groups (SOLU / SOLV)
- gen-vel = yes, gen-temp = 298.15 K

---

## 3. NPT equilibration (pressure)

Constant-pressure / constant-temperature stage to reach physiological density
(1 atm). Velocities continue from NVT; the barostat is Parrinello-Rahman.

```bash
gmx grompp -f npt_equilibration.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr
gmx mdrun  -v -deffnm npt
```

- pcoupl = Parrinello-Rahman, ref_p = 1.0 bar
- tcoupl = V-rescale, ref_t = 298.15 K
- 50 000 steps at 2 fs = 100 ps

---

## 4. Production run (50 ns)

Position restraints removed. Trajectory written every 10 ps (5 000 frames
expected over 50 ns).

```bash
gmx grompp -f md_production.mdp -c npt.gro -t npt.cpt -p topol.top -o md.tpr
gmx mdrun  -v -deffnm md
```

- nsteps = 125 000 000, dt = 4 fs ⇒ **50 ns** total simulated time
- nstxout-compressed = 50 000 (write every 10 ps → ~5 000 frames)
- thermostat: V-rescale, barostat: C-rescale

---

## 5. Post-processing — center & unwrap PBC

Before any analysis the trajectory is unwrapped across periodic boundaries
and re-centered on the protein so the ligand stays inside the box for the
whole run.

```bash
# remove PBC jumps, then center on the protein
gmx trjconv -s md.tpr -f md.xtc -o nojump.xtc  -pbc nojump
gmx trjconv -s md.tpr -f nojump.xtc -o center.xtc -center -pbc mol -ur compact
# matching reference structure with the same centering
gmx trjconv -s md.tpr -f md.gro -o center.pdb -center -pbc mol -ur compact
```

The resulting `center.xtc` + `center.pdb` are the inputs for every analysis
that follows.

---

## 6. Analyses

| Analysis                                | GROMACS / Python command                              | Output                            |
|-----------------------------------------|-------------------------------------------------------|-----------------------------------|
| Backbone RMSD vs. starting frame        | `gmx rms -s md.tpr -f center.xtc -tu ns`              | `rmsd.xvg`                        |
| Per-residue RMSF                        | `gmx rmsf -s md.tpr -f center.xtc -res`               | `rmsf.xvg`                        |
| Radius of gyration                      | `gmx gyrate -s md.tpr -f center.xtc`                  | `gyrate.xvg`                      |
| SASA (solvent-accessible surface area)  | `gmx sasa -s md.tpr -f center.xtc -surface 'Protein'` | `sasa.xvg`                        |
| Protein–ligand center-of-mass distance  | `gmx pairdist -s md.tpr -f center.xtc -ref Protein -sel MK1` | `comdist.xvg`              |
| Hydrogen-bond timeline                  | `gmx hbond -s md.tpr -f center.xtc -num`              | `hbnum.xvg`, `hbond.ndx`          |
| PCA (essential dynamics)                | `gmx covar` → `gmx anaeig` (2 first eigenvectors)     | `eigenval_PL.xvg`, `2dproj.xvg`   |
| Free Energy Landscape (FEL)             | `gmx sham -f 2dproj.xvg -ngrid 100 100 -tsham 298.15` | FEL grid + minima                 |
| Conformational clustering               | `ttclust -f center.xtc -t center.pdb -ng 4`           | 4 representative cluster PDBs     |

### Biophysical interpretation of each metric

- **RMSD** — global stability of the protein backbone over time. A flat
  plateau indicates the simulation has equilibrated.
- **RMSF** — flexibility per residue. Peaks identify mobile loops; valleys
  identify rigid secondary-structure elements (here the central β-sheet of
  the protease).
- **Radius of gyration (Rg)** — overall compactness of the protein. A stable
  Rg means the fold did not unfold during the run.
- **SASA** — how exposed the protein is to solvent. Useful to detect
  conformational opening/closing of the catalytic flaps.
- **COM distance** — distance between the centers of mass of the receptor and
  MK1; tracks whether the ligand stays bound throughout the simulation.
- **Hydrogen-bond timeline** — number and identity of protein–ligand H-bonds
  per frame, used to rank the key interactions (see
  `figures/md_top20_interactions.png`).
- **PCA / FEL** — the two largest principal components of the backbone
  motion define a 2-D reaction-coordinate space; `gmx sham` converts the
  population density on that plane into a free-energy surface. Local minima
  represent thermodynamically stable conformational states.
- **Clustering** — ward-linkage hierarchical clustering of the backbone
  trajectory (TTClust) yields representative structures of the conformational
  states sampled.

---

## 7. Outputs included in this repository

- `figures/md_analysis_timeline.png` — combined timeline of RMSD, RMSF, Rg,
  SASA and protein–ligand COM distance.
- `figures/md_top20_interactions.png` — top-20 protein–MK1 hydrogen-bond
  contacts ranked by occupancy.
- `figures/free_energy_landscape.png` — full FEL on PC1 / PC2.
- `figures/free_energy_landscape_minima.png` — FEL with the four identified
  minima annotated.
- `figures/clustering_*.png` — dendrogram, distance matrix, histogram and
  linear timeline of the four backbone clusters.
- `data/reference/fel_minima_energy_frames.csv` — frame index and free
  energy of each FEL minimum.
- `data/reference/fel_minimum_1.pdb` — representative structure of the
  global free-energy minimum.
- `data/reference/rmsd_between_clusters.csv` — pairwise RMSD between the
  four cluster centroids.
