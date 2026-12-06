"""Input generation: force-field presets and shared GROMACS stages."""
from .config import AA, steps


def leap_input(sequence, cfg, prefix="solvated", ions=None):
    names = [cfg["histidine"] if aa == "H" else AA[aa] for aa in sequence]
    names[0], names[-1] = "N" + names[0], "C" + names[-1]
    lines = ["source leaprc.protein.ff19SB", "source leaprc.water.opc",
             "peptide = sequence { " + " ".join(names) + " }",
             "check peptide", f"solvateBox peptide OPCBOX {cfg['solvent']['box_padding_nm']*10:g}"]
    if ions is not None:
        # A zero count means neutralize in LEaP; omit it when no ions are needed.
        for name, count in zip(("Na+", "Cl-"), ions):
            if count:
                lines.append(f"addIons peptide {name} {count}")
    lines += ["check peptide", f"saveAmberParm peptide {prefix}.prmtop {prefix}.inpcrd",
              f"savePdb peptide {prefix}.pdb", "quit"]
    return "\n".join(lines) + "\n"


def ion_counts(volume_nm3, charge, concentration):
    import math
    if not all(math.isfinite(v) for v in (volume_nm3, charge, concentration)) or volume_nm3 <= 0 or concentration < 0:
        raise ValueError("Invalid box volume, charge or salt concentration")
    if abs(charge-round(charge)) > 1e-3:
        raise ValueError("Expected integer peptide charge")
    pairs = math.floor(concentration * volume_nm3 * 0.602214076 + 0.5)
    return pairs + max(0, -round(charge)), pairs + max(0, round(charge))


def mdp(stage, cfg, seed):
    s = cfg["simulation"]
    d = {"integrator": "steep" if stage == "em" else "md",
         "cutoff-scheme": "Verlet", "coulombtype": "PME", "pbc": "xyz",
         "constraints": "none" if stage == "em" else "h-bonds",
         "constraint-algorithm": "lincs", "lincs-order": 4,
         "rcoulomb": 1.2 if cfg["forcefield"] == "charmm36m" else 1.0,
         "rvdw": 1.2 if cfg["forcefield"] == "charmm36m" else 1.0,
         "DispCorr": "no" if cfg["forcefield"] == "charmm36m" else "EnerPres"}
    if cfg["forcefield"] == "charmm36m":
        d.update({"vdw-modifier": "force-switch", "rvdw-switch": 1.0})
    else:
        d["vdw-modifier"] = "Potential-shift"
    if stage == "em":
        d.update(nsteps=s["minimization_steps"], emtol=s["emtol"], emstep=0.01)
    else:
        duration = {"nvt": s["nvt_ps"], "npt": s["npt_ps"], "production": s["production_ns"]*1000}[stage]
        interval = steps(s["output_interval_ps"], s["timestep_fs"])
        d.update(dt=s["timestep_fs"]/1000, nsteps=steps(duration, s["timestep_fs"]),
                 continuation="no" if stage == "nvt" else "yes", nstenergy=interval, nstlog=interval)
        d.update({"nstxout-compressed": interval, "tcoupl": "v-rescale", "tc-grps": "System",
                  "tau-t": 1.0, "ref-t": s["temperature_K"], "gen-vel": "yes" if stage == "nvt" else "no",
                  "ld-seed": seed})
        if stage == "nvt":
            d.update({"gen-temp": s["temperature_K"], "gen-seed": seed, "pcoupl": "no"})
        else:
            d.update({"pcoupl": "C-rescale", "pcoupltype": "isotropic", "tau-p": 5.0,
                      "ref-p": s["pressure_bar"], "compressibility": 4.5e-5})
    return "\n".join(f"{k} = {v}" for k, v in d.items()) + "\n"


def stage_commands(stage, cfg):
    gmx = cfg["tools"]["gromacs"]
    previous = {"em": "system", "nvt": "em", "npt": "nvt", "production": "npt"}[stage]
    command = [gmx, "grompp", "-f", stage+".mdp", "-c", previous+".gro", "-p", "system.top",
               "-o", stage+".tpr", "-po", stage+"-processed.mdp", "-pp", stage+"-processed.top"]
    if stage in ("npt", "production"):
        command += ["-t", previous+".cpt"]
    return command, [gmx, "mdrun", "-deffnm", stage, "-ntomp", str(cfg["tools"]["threads"])]


def describe(cfg):
    return {"forcefield": cfg["forcefield"], "water_model": cfg["solvent"]["water_model"],
            "termini": cfg["termini"], "histidine": cfg["histidine"],
            "sequences": cfg["sequence_list"], "output": cfg["output_directory"],
            "preparation": ("pygen-structures → pdb2gmx → box/solvent/ions" if cfg["forcefield"] == "charmm36m"
                            else "tleap ff19SB/OPC → salt/neutralization → ParmEd conversion with CMAP checks"),
            "stages": {stage: stage_commands(stage, cfg) for stage in ("em", "nvt", "npt", "production")},
            "note": "Planning only; no external commands or file writes."}
