"""Strict configuration and sequence contracts; no simulation dependencies."""
from pathlib import Path
import hashlib
import math
import tomllib

AA = dict(zip("ARNDCQEGHILKMFPSTWYV", (
    "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())))
FIELDS = {
    "": {"sequences", "output_directory", "forcefield", "termini", "histidine", "solvent", "simulation", "tools"},
    "solvent": {"water_model", "box_padding_nm", "salt_molar"},
    "simulation": {"temperature_K", "pressure_bar", "timestep_fs", "minimization_steps", "emtol",
                   "nvt_ps", "npt_ps", "production_ns", "seed", "output_interval_ps"},
    "tools": {"gromacs", "tleap", "pygen", "threads", "charmm_ff_directory", "command_timeout_seconds"},
}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def sequences(path):
    result = []
    for number, line in enumerate(Path(path).read_text(encoding="utf-8-sig").splitlines(), 1):
        value = line.split("#", 1)[0].strip()
        if not value:
            continue
        if not 2 <= len(value) <= 50 or any(aa not in AA for aa in value):
            raise ValueError(f"Line {number}: expected 2–50 uppercase standard amino-acid letters")
        if value in result:
            raise ValueError(f"Line {number}: duplicate sequence {value}")
        result.append(value)
    if not result:
        raise ValueError("Sequence file contains no peptides")
    return result


def steps(duration_ps, timestep_fs):
    value = duration_ps * 1000 / timestep_fs
    if not math.isclose(value, round(value), rel_tol=0, abs_tol=1e-6) or value < 1:
        raise ValueError("Duration must be a positive integer number of time steps")
    return round(value)


def load_config(path):
    path = Path(path).resolve()
    cfg = tomllib.loads(path.read_text(encoding="utf-8"))
    for section, allowed in FIELDS.items():
        data = cfg if not section else cfg.get(section, {})
        if not isinstance(data, dict):
            raise ValueError(f"Expected configuration table: {section}")
        unknown, missing = set(data) - allowed, allowed - set(data)
        optional = {"charmm_ff_directory"} if section == "tools" else set()
        if unknown or missing - optional:
            raise ValueError(f"Invalid {section or 'root'} fields: unknown={sorted(unknown)}, missing={sorted(missing-optional)}")
    if cfg["forcefield"] not in ("charmm36m", "amber_ff19sb"):
        raise ValueError("Supported forcefields: charmm36m, amber_ff19sb")
    if cfg["termini"] != "charged" or cfg["histidine"] not in ("HID", "HIE", "HIP"):
        raise ValueError("Use charged termini and histidine HID, HIE or HIP")
    expected_water = "charmm_tip3p" if cfg["forcefield"] == "charmm36m" else "opc"
    if cfg["solvent"]["water_model"] != expected_water:
        raise ValueError(f"This force-field preset requires {expected_water}")
    for section in ("solvent", "simulation"):
        for key, value in cfg[section].items():
            if key == "water_model":
                continue
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
                raise ValueError(f"{section}.{key} must be a finite number")
            if value < 0 or (value == 0 and key != "salt_molar"):
                raise ValueError(f"Invalid non-positive value: {section}.{key}")
    sim, tool = cfg["simulation"], cfg["tools"]
    for key in ("seed", "minimization_steps"):
        if not isinstance(sim[key], int):
            raise ValueError(f"{key} must be an integer")
    if sim["seed"] >= 2**31-100 or sim["timestep_fs"] > 2:
        raise ValueError("Use a positive 31-bit seed and a time step at most 2 fs")
    if cfg["solvent"]["box_padding_nm"] < 1.2:
        raise ValueError("Box padding must be at least 1.2 nm for these presets")
    for key in ("threads", "command_timeout_seconds"):
        if type(tool[key]) is not int or tool[key] < 1:
            raise ValueError(f"tools.{key} must be a positive integer")
    for key in ("gromacs", "tleap", "pygen"):
        if not isinstance(tool[key], str) or not tool[key].strip():
            raise ValueError(f"tools.{key} must name one executable, not a shell command")
    for duration in (sim["nvt_ps"], sim["npt_ps"], sim["production_ns"]*1000, sim["output_interval_ps"]):
        steps(duration, sim["timestep_fs"])
    for key in ("sequences", "output_directory"):
        cfg[key] = str((path.parent / cfg[key]).resolve())
    if cfg["forcefield"] == "charmm36m":
        if not tool.get("charmm_ff_directory"):
            raise ValueError("CHARMM requires tools.charmm_ff_directory")
        tool["charmm_ff_directory"] = str((path.parent / tool["charmm_ff_directory"]).resolve())
    cfg["sequence_list"] = sequences(cfg["sequences"])
    if sim["seed"] + len(cfg["sequence_list"]) >= 2**31:
        raise ValueError("Per-peptide seeds would overflow the positive 31-bit range")
    cfg["sequence_sha256"] = sha256(cfg["sequences"])
    return cfg


def expected_charge(sequence, histidine):
    # Charged termini cancel; Cys/Tyr neutral, Asp/Glu negative, Lys/Arg positive.
    return sum(sequence.count(a) for a in "KR") - sum(sequence.count(a) for a in "DE") + (
        sequence.count("H") if histidine == "HIP" else 0)
