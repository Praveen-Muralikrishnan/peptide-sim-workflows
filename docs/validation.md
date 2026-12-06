# Validation and publication steps

Record date: 2026-12-06.

## Local software checks

- All 12 software tests passed in the isolated Python environment. The distributable wheel built successfully and was inspected for unintended molecular files.
- The package installed into a fresh Windows Python 3.12 environment. The CHARMM Python extra installed with pygen-structures 0.2.2, RDKit 2024.9.4 and NumPy 1.26.4. `pip check` reported no broken installed requirements.
- Protocol and execution-state tests cover sequence validation, force-field presets, histidine/terminal mapping, salt counts, time-step conversion, checkpoint transfer, stopping on failure, resume, modified-output rejection and completion thresholds.
- Conversion guard tests use in-memory structures to verify detection of missing CMAPs and altered charge/connectivity/box. These are not AMBER-to-GROMACS molecular conversion tests.
- Both CLI plans generate four peptide entries and four dynamics stages without launching external tools.
- The SLURM template passes Bash syntax checking. No cluster jobs were submitted.
- The public checkout contains no force-field distributions, transferred notebooks, cluster logs or simulation outputs. All 147 transferred research-file hashes still match the pre-edit inventory outside the checkout. A pattern-based credential/path scan and Markdown link check passed; this is not an exhaustive security audit.

## Execution limits found locally

GROMACS, `tleap` and a functioning WSL distribution are unavailable on the current machine. ParmEd 4.3.0 installation from source requires Microsoft C++ build tools, absent here. Attempts to generate structures with the installed builder stopped at a Windows application-control block on the RDKit force-field DLL; no structure-generation success is claimed from those attempts.

The newer pygen-structures 0.2.5 package declares Python <3.8 and cannot be installed into the current Python environment. The initial extra therefore pins 0.2.2, matching the version recorded in the original research structures. Its full runtime compatibility still requires checking on Linux. These findings are environment/compatibility gaps, not evidence of validated dynamics.

GitHub Actions is configured for software tests and planning on Python 3.11/3.12. It has not run remotely before publication.

## Before a validated release

1. Install a complete Linux simulation environment; record engine, library and force-field versions. Run `doctor` for both configurations.
2. Run `AAA` through both preparation paths. Inspect residues, termini, histidine policy where applicable, peptide/system charge, water/ion parameters, coordinates and periodic box.
3. For ff19SB/OPC, verify retained CMAPs and virtual sites and compare single-point energies/forces using matched nonbonded conventions. The current structural conversion guards alone are insufficient.
4. Run short minimization/NVT/NPT/production tests for `AAA`, `RK`, `HEY` and `GPG`. Add an N-terminal-proline case and a cysteine-containing no-disulfide case. Inspect constraint warnings and thermodynamic/geometry diagnostics.
5. Interrupt and resume one real dynamics run; verify continuation, expected final time and valid trajectory/energy files.
6. Adapt and test the SLURM template at the target site. Record successful versions and any restrictions here.
7. Review staged files, create the public GitHub repository, commit and push when explicitly requested. Until engine checks pass, describe the release as an initial implementation with integration validation pending.

The existing historical logs show earlier GROMACS execution, but do not validate this new implementation or its AMBER conversion path. No new simulation results are included.
