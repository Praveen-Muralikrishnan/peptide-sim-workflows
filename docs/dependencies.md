# Dependencies

Planning and unit tests use Python 3.11+ and the standard library. External tools are only required by `doctor` and `run`.

| Component | Role | Version scope |
|---|---|---|
| GROMACS | Preparation and all dynamics | Target 2025.x or newer; native Linux build recommended; not yet integration-tested |
| AmberTools | ff19SB/OPC libraries and `tleap` | Complete installation with these libraries; copied parameter fragments are insufficient |
| ParmEd | AMBER conversion and topology checks | Python extra pins 4.3.0; ff19SB/OPC energy parity remains to be tested |
| pygen-structures | CHARMM peptide coordinates | Python extra pins 0.2.2 |
| RDKit | Structure builder's molecular operations | Python extra pins 2024.9.4 |
| NumPy | ParmEd/structure operations | Python simulation/CHARMM extras pin 1.26.4 |
| SLURM | Optional batch scheduling | User's cluster; template must be adapted to site resources |

Upstream installation and method information:

- [GROMACS installation](https://manual.gromacs.org/current/install-guide/index.html)
- [AmberTools](https://ambermd.org/AmberTools.php) and [force-field libraries](https://ambermd.org/AmberModels.php)
- [ParmEd conversion](https://parmed.github.io/ParmEd/html/readwrite.html)
- [pygen-structures](https://github.com/thesketh/pygen-structures)
- [CHARMM parameter distribution](https://mackerell.umaryland.edu/charmm_ff.shtml)

Install the engines through your cluster's supported modules or a dedicated Linux environment. This repository does not change system installations. `doctor` checks discoverability and Python imports; it cannot establish the correctness of force-field files or guarantee a successful simulation. The executable fields take one executable name/path, not shell snippets or `mpirun` prefixes.

Parameter files and third-party implementation code are not vendored. The MIT software license does not cover those dependencies. The local force-field directory and simulation outputs are ignored by Git.
