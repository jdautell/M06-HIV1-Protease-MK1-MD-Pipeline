# System preparation: HIV-1 protease + MK1 ligand

This document records the exact preparation pipeline used before the MD
simulation. The starting structure is **PDB 1HSG** (HIV-1 protease in complex
with the inhibitor known here as **MK1**, the cocrystallized ligand of 1HSG).

---

## 1. Clean the experimental complex

Remove crystallographic waters and any heteroatoms not relevant to the
biological complex (keeping only chains A and B of the protease plus the MK1
ligand).

```bash
# strip waters and unwanted hetero records
grep -v "HOH" 1HSG.pdb > 1HSG_clean.pdb
```

---

## 2. Protonate the receptor at pH 6.0

The pH-corrected protonation states of histidines and titratable side chains
were assigned with **PDB2PQR** (PROPKA back-end).

```bash
pdb2pqr30 \
    --ff=CHARMM \
    --with-ph=6.0 \
    --titration-state-method=propka \
    1HSG_clean.pdb 1HSG.pqr
```

This produces `1HSG.pqr` with appropriate Hδ / Hε tautomers on histidines and
correct protonation of the catalytic aspartate dyad (Asp25 / Asp25').

---

## 3. Extract and prepare the MK1 ligand

The cocrystallized inhibitor MK1 was extracted as a separate file and
converted to `.mol2` (Tripos format) with hydrogens added by **OpenBabel** so
that it can be uploaded to the CHARMM-GUI ligand reader for force-field
parameterization.

```bash
# pull the ligand record from the cleaned PDB
grep "MK1" 1HSG_clean.pdb > MK1.pdb

# add hydrogens and convert to mol2
obabel MK1.pdb -O MK1.mol2 -h
```

The output `MK1.mol2` is provided in `data/ligand/MK1_ligand.mol2`.

---

## 4. Build the simulation box (CHARMM-GUI Solution Builder)

The protonated receptor (`1HSG.pqr`) and the parameterized ligand (`MK1.mol2`)
were uploaded to the **CHARMM-GUI Solution Builder** with the following
choices:

| Setting              | Value                                |
|----------------------|--------------------------------------|
| Box shape            | Rectangular                          |
| Water model          | **OPC** (4-point optimal-point-charge) |
| Ions                 | K⁺ / Cl⁻ neutralizing, 0.15 M        |
| Force field (protein)| **CHARMM36m**                        |
| Force field (ligand) | CGenFF (auto-assigned by CHARMM-GUI) |
| Output               | GROMACS-ready (`step3_input.gro`, `topol.top`, `toppar/`) |

CHARMM-GUI returned a tarball containing the topology, initial coordinates,
position-restraint files, and the four-step MD protocol (minimization, two
equilibration stages, production). The starting coordinates were renamed
`step3_input.gro` and `step3_input.pdb`.

---

## 5. Sanity checks before launching MD

- Visual inspection of the box in **VMD / PyMOL** to confirm the ligand sits
  inside the catalytic cleft.
- Check that `topol.top` includes the ligand `[ moleculetype ]` block and the
  generated `toppar/` parameters.
- Confirm system neutrality and ionic concentration in the GROMACS log.

The system is now ready for the GROMACS pipeline described in
`run_md_pipeline.md`.
