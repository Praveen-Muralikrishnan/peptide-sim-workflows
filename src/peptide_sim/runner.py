"""External-tool execution with manifests, fail-fast checks and checkpoint resume."""
from pathlib import Path
from datetime import datetime, timezone
from importlib.metadata import version
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys

from .config import expected_charge, sha256, steps
from .protocol import ion_counts, leap_input, mdp, stage_commands


def write_json(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)


def source_hashes():
    return {p.name: sha256(p) for p in Path(__file__).parent.glob("*.py")}


def fingerprint(cfg):
    value = {"config": cfg, "source": source_hashes()}
    if cfg["forcefield"] == "charmm36m":
        ff = Path(cfg["tools"]["charmm_ff_directory"])
        value["forcefield_sha256"] = {str(p.relative_to(ff)): sha256(p) for p in ff.rglob("*") if p.is_file()}
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def require_files(folder, names):
    for name in names:
        p = folder / name
        if not p.is_file() or p.stat().st_size == 0:
            raise RuntimeError(f"Required nonempty output missing: {p}")


def completed_outputs(folder, names):
    require_files(folder, names)
    return {name: sha256(folder/name) for name in names}


def verify_outputs(folder, hashes):
    for name, digest in hashes.items():
        if not (folder/name).is_file() or sha256(folder/name) != digest:
            raise RuntimeError(f"Completed stage artifact changed or missing: {folder/name}")


def doctor(cfg):
    needed = [cfg["tools"]["gromacs"]]
    needed.append(cfg["tools"]["tleap"] if cfg["forcefield"] == "amber_ff19sb" else cfg["tools"]["pygen"])
    missing = [name for name in needed if shutil.which(name) is None]
    try:
        import parmed  # noqa: F401
    except ImportError:
        missing.append("Python package ParmEd (install the simulation extra)")
    if cfg["forcefield"] == "charmm36m":
        ff = Path(cfg["tools"]["charmm_ff_directory"])
        if not ff.name.endswith(".ff") or not (ff/"forcefield.itp").is_file():
            missing.append("complete local CHARMM36m .ff directory")
    if missing:
        raise RuntimeError("Missing prerequisites: " + "; ".join(missing))
    return {"executables": {name: shutil.which(name) for name in needed}, "parmed": version("ParmEd")}


class Commands:
    def __init__(self, folder, cfg):
        self.folder, self.cfg = Path(folder), cfg

    def call(self, args, label, stdin=""):
        log = self.folder / (label + ".log")
        env = os.environ.copy()
        env.update(OMP_NUM_THREADS=str(self.cfg["tools"]["threads"]), GMX_MAXBACKUP="-1")
        entry = {"utc": datetime.now(timezone.utc).isoformat(), "argv": args, "stdin": stdin,
                 "log": log.name}
        with (self.folder/"commands.jsonl").open("a", encoding="utf-8") as stream:
            stream.write(json.dumps(entry) + "\n")
        with log.open("w", encoding="utf-8") as stream:
            result = subprocess.run(args, cwd=self.folder, input=stdin, text=True,
                                    stdout=stream, stderr=subprocess.STDOUT, env=env,
                                    timeout=self.cfg["tools"]["command_timeout_seconds"], check=False)
        if result.returncode:
            raise RuntimeError(f"Command failed ({result.returncode}); see {log}")
        return log.read_text(encoding="utf-8", errors="replace")


def _load(topology, coordinates):
    import parmed as pmd
    return pmd.load_file(str(topology), xyz=str(coordinates))


def audit_conversion(original, converted):
    """Necessary structural checks, not a substitute for cross-engine energy tests."""
    import numpy as np
    for field in ("atoms", "bonds", "angles", "cmaps"):
        if len(getattr(original, field)) != len(getattr(converted, field)):
            raise RuntimeError(f"Conversion changed {field} count")
    for field in ("bonds", "angles", "cmaps"):
        size = {"bonds": 2, "angles": 3, "cmaps": 5}[field]
        def indices(structure):
            return sorted(tuple(getattr(term, f"atom{i}").idx for i in range(1, size+1))
                          for term in getattr(structure, field))
        if indices(original) != indices(converted):
            raise RuntimeError(f"Conversion changed {field} connectivity")
    for field in ("charge", "mass", "atomic_number"):
        if not np.allclose([getattr(a, field) for a in original.atoms],
                           [getattr(a, field) for a in converted.atoms], rtol=1e-6, atol=1e-5):
            raise RuntimeError(f"Conversion changed atom order or {field}")
    if [a.name for a in original.atoms] != [a.name for a in converted.atoms]:
        raise RuntimeError("Conversion changed atom names/order")
    if not np.allclose(original.coordinates, converted.coordinates, atol=0.002, rtol=0):
        raise RuntimeError("Conversion changed coordinates beyond GRO precision")
    if not np.allclose(original.box, converted.box, atol=0.002, rtol=0):
        raise RuntimeError("Conversion changed periodic box")
    return {"atoms": len(original.atoms), "cmaps": len(original.cmaps),
            "virtual_sites": sum(a.atomic_number == 0 for a in original.atoms),
            "total_charge": sum(a.charge for a in original.atoms),
            "scope": "atom/order/charge/mass/coordinate/box and connectivity-count checks; energy parity not established"}


def prepare_amber(sequence, cfg, commands):
    folder = commands.folder
    (folder/"solvate.leap").write_text(leap_input(sequence, cfg), encoding="utf-8")
    commands.call([cfg["tools"]["tleap"], "-f", "solvate.leap"], "tleap-solvate")
    require_files(folder, ["solvated.prmtop", "solvated.inpcrd"])
    initial = _load(folder/"solvated.prmtop", folder/"solvated.inpcrd")
    charge = sum(a.charge for a in initial.atoms)
    if abs(charge-expected_charge(sequence, cfg["histidine"])) > 1e-3:
        raise RuntimeError("AMBER peptide charge disagrees with configured protonation/termini")
    if initial.box is None or any(abs(v-90) > 1e-5 for v in initial.box[3:]):
        raise RuntimeError("Expected an orthorhombic solvated box")
    volume = math.prod(initial.box[:3])/1000  # Angstrom cubed to nm cubed
    ions = ion_counts(volume, charge, cfg["solvent"]["salt_molar"])
    (folder/"prepare.leap").write_text(leap_input(sequence, cfg, "system", ions), encoding="utf-8")
    commands.call([cfg["tools"]["tleap"], "-f", "prepare.leap"], "tleap-prepare")
    require_files(folder, ["system.prmtop", "system.inpcrd"])
    system = _load(folder/"system.prmtop", folder/"system.inpcrd")
    if abs(sum(a.charge for a in system.atoms)) > 1e-3:
        raise RuntimeError("AMBER solvated system is not neutral")
    if len(sequence) >= 3 and not system.cmaps:
        raise RuntimeError("ff19SB CMAP terms absent: check AmberTools/ParmEd support")
    system.save(str(folder/"system.top"), overwrite=False)
    system.save(str(folder/"system.gro"), precision=5, overwrite=False)
    converted = _load(folder/"system.top", folder/"system.gro")
    audit = audit_conversion(system, converted)
    audit.update(positive_ions=ions[0], negative_ions=ions[1], initial_box_volume_nm3=volume)
    write_json(folder/"preparation.json", audit)


def prepare_charmm(sequence, cfg, commands, seed):
    folder, gmx = commands.folder, cfg["tools"]["gromacs"]
    ff = Path(cfg["tools"]["charmm_ff_directory"])
    # Local snapshot preserves the exact distribution without editing the source.
    shutil.copytree(ff, folder/ff.name)
    write_json(folder/"forcefield-sha256.json", {str(p.relative_to(ff)): sha256(p)
                                                for p in ff.rglob("*") if p.is_file()})
    histidine = {"HID": "HSD", "HIE": "HSE", "HIP": "HSP"}[cfg["histidine"]]
    commands.call([cfg["tools"]["pygen"], sequence, "-o", "peptide", "--histidine", histidine], "build")
    # Explicit residue names retain histidine choice. Default GROMACS termini are charged.
    # Reject automatic disulfide links by answering no to all candidate Cys pairs.
    commands.call([gmx, "pdb2gmx", "-f", "peptide.pdb", "-o", "peptide.gro", "-p", "system.top",
                   "-i", "posre.itp", "-ff", ff.stem, "-water", "tip3p", "-ss", "-rtpres"],
                  "pdb2gmx", "n\n" * (sequence.count("C")**2))
    peptide = _load(folder/"system.top", folder/"peptide.gro")
    charge = sum(a.charge for a in peptide.atoms)
    if abs(charge-expected_charge(sequence, cfg["histidine"])) > 1e-3:
        raise RuntimeError("CHARMM peptide charge disagrees with configured protonation/termini")
    residues = list(peptide.residues)
    if len(residues) != len(sequence):
        raise RuntimeError("Unexpected peptide residue count")
    for aa, residue in zip(sequence, residues):
        if aa == "H":
            names = {a.name for a in residue.atoms}
            expected = {"HID": (True, False), "HIE": (False, True), "HIP": (True, True)}[cfg["histidine"]]
            if ("HD1" in names, "HE2" in names) != expected:
                raise RuntimeError("Histidine hydrogens disagree with explicit protonation")
    commands.call([gmx, "editconf", "-f", "peptide.gro", "-o", "boxed.gro", "-c", "-bt", "cubic",
                   "-d", str(cfg["solvent"]["box_padding_nm"])], "box")
    commands.call([gmx, "solvate", "-cp", "boxed.gro", "-cs", "spc216.gro", "-o", "solvated.gro",
                   "-p", "system.top"], "solvate")
    # Ion replacement only needs a topology-bearing TPR, not a PME simulation.
    (folder/"ions.mdp").write_text(mdp("em", cfg, seed).replace("coulombtype = PME", "coulombtype = Cut-off"), encoding="utf-8")
    commands.call([gmx, "grompp", "-f", "ions.mdp", "-c", "solvated.gro", "-p", "system.top", "-o", "ions.tpr"], "ions-grompp")
    commands.call([gmx, "genion", "-s", "ions.tpr", "-o", "system.gro", "-p", "system.top",
                   "-pname", "NA", "-nname", "CL", "-neutral", "-conc", str(cfg["solvent"]["salt_molar"]),
                   "-seed", str(seed)], "ions", "SOL\n")
    solvated = _load(folder/"system.top", folder/"system.gro")
    if abs(sum(a.charge for a in solvated.atoms)) > 1e-3:
        raise RuntimeError("CHARMM solvated system is not neutral")
    write_json(folder/"preparation.json", {"peptide_charge": charge, "atoms": len(solvated.atoms),
               "forcefield": ff.name, "histidine": histidine, "termini": "charged"})


def check_stage(stage, cfg, commands):
    folder = commands.folder
    require_files(folder, [stage+".gro", stage+".log"])
    if stage == "em":
        text = (folder/"em.log").read_text(errors="replace")
        matches = re.findall(r"Maximum force\s*=\s*([\d.eE+\-]+)", text)
        if not matches or not math.isfinite(float(matches[-1])) or float(matches[-1]) > cfg["simulation"]["emtol"]:
            raise RuntimeError("Minimization did not establish the requested maximum-force threshold; inspect em.log")
    else:
        require_files(folder, [stage+".cpt"])
        text = commands.call([cfg["tools"]["gromacs"], "dump", "-cp", stage+".cpt"], stage+"-checkpoint")
        match = re.search(r"\bstep\s*=\s*(\d+)", text)
        s = cfg["simulation"]
        duration = {"nvt": s["nvt_ps"], "npt": s["npt_ps"], "production": s["production_ns"]*1000}[stage]
        if match is None or int(match[1]) < steps(duration, s["timestep_fs"]):
            raise RuntimeError(f"{stage}: checkpoint has not reached the requested step count; resume this run")


def run(cfg, resume=False, only=None):
    if only is not None and only not in cfg["sequence_list"]:
        raise ValueError("Requested sequence is not in the input file")
    prerequisites = doctor(cfg)
    root = Path(cfg["output_directory"])
    identity = fingerprint(cfg)
    if root.exists():
        if not resume:
            raise FileExistsError("Output directory exists; use --resume or select a new output directory")
        manifest = json.loads((root/"manifest.json").read_text())
        if manifest["fingerprint"] != identity:
            raise RuntimeError("Configuration, sequences or source changed; use a new output directory")
    else:
        root.mkdir(parents=True)
        write_json(root/"manifest.json", {"fingerprint": identity, "config": cfg, "source_sha256": source_hashes(),
                   "prerequisites": prerequisites, "python": sys.version,
                   "created_utc": datetime.now(timezone.utc).isoformat()})
    # One batch writer; no concurrent processes may mutate a shared output tree.
    lock = root/".running.lock"
    with lock.open("x", encoding="utf-8") as stream:
        stream.write(str(os.getpid()))
    try:
        for index, sequence in enumerate(cfg["sequence_list"]):
            if only and sequence != only:
                continue
            folder = root/sequence
            folder.mkdir(exist_ok=True)
            state_file = folder/"state.json"
            state = json.loads(state_file.read_text()) if state_file.exists() else {"completed": {}, "compiled": {}}
            commands = Commands(folder, cfg)
            seed = cfg["simulation"]["seed"] + index
            try:
                if "prepare" not in state["completed"]:
                    if state.get("preparation_started"):
                        raise RuntimeError("Preparation was interrupted; preserve diagnostics and use a new output directory")
                    state["preparation_started"] = True
                    write_json(state_file, state)
                    commands.call([cfg["tools"]["gromacs"], "--version"], "gromacs-version")
                    for stage in ("em", "nvt", "npt", "production"):
                        (folder/(stage+".mdp")).write_text(mdp(stage, cfg, seed), encoding="utf-8")
                    if cfg["forcefield"] == "amber_ff19sb":
                        prepare_amber(sequence, cfg, commands)
                    else:
                        prepare_charmm(sequence, cfg, commands, seed)
                    names = ["system.gro", "system.top", "preparation.json"]
                    names += [str(p.relative_to(folder)) for p in folder.rglob("*.itp")]
                    names += [s+".mdp" for s in ("em", "nvt", "npt", "production")]
                    state["completed"]["prepare"] = completed_outputs(folder, names)
                    write_json(state_file, state)
                verify_outputs(folder, state["completed"]["prepare"])
                for stage in ("em", "nvt", "npt", "production"):
                    if stage in state["completed"]:
                        verify_outputs(folder, state["completed"][stage])
                        continue
                    compile_cmd, md_cmd = stage_commands(stage, cfg)
                    if stage not in state["compiled"]:
                        commands.call(compile_cmd, stage+"-grompp")
                        state["compiled"][stage] = completed_outputs(folder, [stage+".tpr"])
                        write_json(state_file, state)
                    else:
                        verify_outputs(folder, state["compiled"][stage])
                        if stage != "em" and (folder/(stage+".cpt")).exists():
                            md_cmd += ["-cpi", stage+".cpt", "-append"]
                    state.update(status="running", active_stage=stage)
                    write_json(state_file, state)
                    commands.call(md_cmd, stage+"-mdrun")
                    check_stage(stage, cfg, commands)
                    names = [stage+".gro", stage+".tpr", stage+".log", stage+"-processed.top"]
                    if stage != "em":
                        names += [stage+".cpt"]
                    state["completed"][stage] = completed_outputs(folder, names)
                    write_json(state_file, state)
                state.update(status="complete", active_stage=None)
                state.pop("error", None)
                write_json(state_file, state)
            except Exception as exc:
                state.update(status="failed", error=f"{type(exc).__name__}: {exc}")
                write_json(state_file, state)
                raise
    finally:
        lock.unlink()
    return root
