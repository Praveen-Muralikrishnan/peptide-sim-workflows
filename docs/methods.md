# Methods and limitations

## Molecular scope

The input is a linear standard L-peptide sequence. Free charged termini are explicit in the AMBER residue names (`N...`, `C...`) and use GROMACS' charged-terminal defaults in the CHARMM path. Lys/Arg are positive, Asp/Glu negative, Cys/Tyr neutral. One configuration-wide histidine choice is used: HID (delta), HIE (epsilon) or HIP (both, positively charged). This is a user-specified chemical model, not a pKa prediction. Per-residue overrides and disulfides require future implementation.

The CHARMM builder generates PDB/PSF with pygen-structures. GROMACS then assigns parameters from the explicitly selected CHARMM36m directory. The generated histidine hydrogens and peptide net charge are checked; candidate disulfide links are declined. No exploratory concatenated SMILES are used. Initial structure embedding is not guaranteed deterministic by the simulation seed; retain the generated coordinates and their hashes.

AMBER preparation uses `tleap` with ff19SB and OPC. A first solvated pass determines charge and box volume. A second pass rebuilds the solvated system and adds Na/Cl before writing final prmtop/inpcrd. Salt pairs are rounded from concentration × box volume × Avogadro conversion, with extra counterions to neutralize the peptide. Zero-count LEaP ion commands are omitted because zero has a special neutralization meaning. This is a nominal initial-box salt concentration, not an imposed chemical potential.

ParmEd reads topology and coordinates together and exports `.top` and `.gro`; `pdb2gmx` is not run on this converted system. OPC virtual sites and ff19SB CMAP require a compatible ParmEd/GROMACS combination. The adapter fails if required conversion invariants are lost. Energy/force equivalence remains an integration validation requirement.

## Dynamics presets

Both routes use PME, periodic boundaries, hydrogen-bond constraints during dynamics and an at-most-2-fs time step. Minimization is unrestrained steepest descent with an explicit maximum-force threshold. All equilibration is currently unrestrained; no positional-restraint macro is activated.

CHARMM36m uses the documented GROMACS force-switch scheme, 1.0–1.2 nm switching interval, 1.2 nm electrostatic cutoff and no dispersion correction. AMBER uses a 1.0 nm cutoff with potential shifting and energy/pressure dispersion correction. These settings must be checked against the chosen parameter distribution and intended application; they are not interchangeable force-field defaults. [GROMACS force-field guidance](https://manual.gromacs.org/2025.0/user-guide/force-fields.html).

NVT initializes velocities once at the requested temperature with a per-peptide seed (base seed + input index). NPT and production receive the preceding checkpoint through `grompp -t` and do not regenerate velocities. V-rescale controls temperature; C-rescale controls pressure during NPT and production. A single System coupling group is used. The same temperature is retained across stages; heating schedules are not implemented.

The requested stage duration must be an exact number of integration steps. An early walltime stop is not marked complete: checkpoint step count must reach the requested duration. Resume appends using the original TPR/checkpoint pair. GROMACS checks consistency of appendable trajectory/energy outputs; keep all stage outputs together.

## Reproducibility scope

The manifest records resolved settings, sequence/source hashes, Python version, discovered executables and ParmEd version. Commands, tool logs and processed GROMACS topologies are retained. CHARMM force-field files are snapshotted locally and hashed. AMBER parameter identity is retained in the generated topology and tool logs; a full AmberTools installation lock is not yet provided. Neither identical seeds nor file hashes imply bitwise-identical trajectories across hardware and engine versions.

Completion checks are operational, not scientific: inspect density, temperature, pressure, energy, constraint warnings, molecular geometry and adequate sampling before interpreting simulations.
