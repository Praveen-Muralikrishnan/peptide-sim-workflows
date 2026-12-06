# Peptide simulation workflows

Prepare linear peptides from a sequence text file using **CHARMM36m** or **AMBER ff19SB**, then run minimization, NVT equilibration, NPT equilibration and production with GROMACS.

This repository contributes configurable preparation and execution workflows, input validation, run provenance and checkpoint handling. It builds on AmberTools, ParmEd, pygen-structures and GROMACS; it does not implement a new force field or molecular-dynamics engine.

**Status:** initial implementation. Configuration, protocol generation and runner behavior have automated tests. Full CHARMM36m and ff19SB simulations, conversion energy parity and cluster execution must be validated before a scientifically validated release. See [validation](docs/validation.md).

## Workflow

```text
sequences.txt + configuration
    â”œâ”€â”€ CHARMM36m: pygen-structures â†’ pdb2gmx â†’ box â†’ water â†’ ions
    â””â”€â”€ AMBER ff19SB: tleap + OPC â†’ water/ions â†’ ParmEd â†’ GROMACS files
                                   â†“
                   minimization â†’ NVT â†’ NPT â†’ production
```

The first release supports standard L-peptides of 2â€“50 residues, charged termini, neutral cysteine and explicit uniform histidine choice (`HID`, `HIE`, `HIP`). Caps, disulfides, nonstandard residues and automatic pH-dependent protonation are outside this implementation. Fifty residues is an input limit, not a guarantee of successful structure embedding.

## Install

Planning and software tests require only Python 3.11 or newer:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e .
python -m unittest discover -s tests -v
```

On Windows, activate `.venv\Scripts\Activate.ps1`. The module commands below also avoid generated executable restrictions on managed Windows machines.

For simulations, use a Linux workstation or HPC environment with GROMACS (target 2025.x or newer) and, for AMBER, a complete AmberTools installation providing ff19SB and OPC. Then install the Python adapters:

```bash
python -m pip install -e '.[simulation,charmm]'
```

Set the executable paths in `[tools]`. For CHARMM, install a GROMACS-format CHARMM36m distribution and set `charmm_ff_directory` to its `.ff` directory. The example expects `forcefields/charmm36-jul2022.ff`. Parameter distributions are not bundled or relicensed. See [dependencies](docs/dependencies.md) for upstream links and compatibility limits.

## Configure

Put one uppercase sequence on each line:

```text
AAA
RK
HEY
GPG
```

Blank lines and `#` comments are allowed; duplicate or invalid sequences are rejected. The example configurations are [CHARMM36m](configs/charmm36m.toml) and [AMBER ff19SB](configs/amber_ff19sb.toml). Paths are relative to the configuration file. They specify:

- Charged termini and epsilon-protonated neutral histidine (`HIE`).
- CHARMM-modified TIP3P for CHARMM36m; OPC for ff19SB, with the matching ion parameters from each preparation path.
- 1.2 nm solvent padding, nominal 0.15 M added NaCl and neutralizing counterions.
- 300 K, 1 bar, 2 fs timestep; 100 ps NVT, 100 ps NPT and 1 ns production.

These durations are starting examples, not evidence of equilibration or adequate sampling. Protocol settings and assumptions are explained in [methods](docs/methods.md).

## Plan, check, run

```bash
# No simulations, subprocesses or output files:
python -m peptide_sim.cli plan configs/amber_ff19sb.toml
python -m peptide_sim.cli plan configs/charmm36m.toml

# Check prerequisites before running:
python -m peptide_sim.cli doctor configs/amber_ff19sb.toml

# Start with one peptide on a suitable simulation machine:
python -m peptide_sim.cli run configs/amber_ff19sb.toml --sequence AAA
python -m peptide_sim.cli run configs/charmm36m.toml --sequence AAA

# Continue the batch, reusing completed stages:
python -m peptide_sim.cli run configs/amber_ff19sb.toml --resume
```

Existing output directories are protected. Resume requires unchanged configuration, sequence inputs and package source, and checks completed artifacts. Interrupted dynamics can continue from their own checkpoint using the original TPR. Preparation is not partially resumable: preserve diagnostics and use a new output directory if preparation fails. A process lock prevents concurrent batch writers; after an ungraceful machine/process termination, remove a stale `.running.lock` only after verifying no runner is active.

For initial engine checks, use `configs/smoke_charmm36m.toml` or `configs/smoke_amber_ff19sb.toml` with `--sequence AAA`. They use 1 ps NVT, 1 ps NPT and 2 ps production; these are execution checks, not equilibration protocols.

For SLURM, customize [templates/slurm.sh](templates/slurm.sh), activate the required environment and submit from the repository root:

```bash
sbatch templates/slurm.sh configs/amber_ff19sb.toml --sequence AAA
```

Submission is explicit; Python never calls `sbatch`. The template uses one process with four threads and a sequential peptide batch. Align `tools.threads` with the scheduler allocation. Multi-node MPI, arrays and automatic resubmission are not implemented.

## Outputs

Each ignored `runs/<configuration>/` directory contains a resolved manifest and one directory per peptide. A peptide directory retains generated inputs, preparation files, GROMACS topology/coordinates, command logs, stage status, checkpoints, energies and trajectories. Stage completion requires a force-threshold check for minimization or a final checkpoint step-count check for dynamics. Numerical completion does not imply physical equilibration.

For ff19SB, conversion checks cover atom count/order, charge, mass, coordinates, periodic box and bond/angle/CMAP counts. These checks do not replace a comparison of energies and forces between engines.

## Layout

```text
src/peptide_sim/  Configuration, preparation adapters and shared runner
configs/         CHARMM36m and ff19SB example settings
examples/        Small sequence verification set
templates/       Site-adaptable SLURM script
tests/           Input, protocol and execution-state tests
docs/            Methods, dependencies and validation/release record
```

## Attribution and license

Workflow code: Praveen Muralikrishnan. Software is provided under the [MIT License](LICENSE). Force fields, engines and dependencies retain their own terms. Cite the software and scientific methods actually used; see [references](docs/references.md). No simulation results are claimed by this initial code release.
