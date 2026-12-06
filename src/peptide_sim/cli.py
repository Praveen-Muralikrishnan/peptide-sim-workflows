"""Plan and run sequence-driven GROMACS simulations."""
import argparse
import json
from .config import load_config
from .protocol import describe
from .runner import doctor, run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("plan", "doctor", "run"):
        sub = commands.add_parser(name)
        sub.add_argument("config")
        if name == "run":
            sub.add_argument("--resume", action="store_true")
            sub.add_argument("--sequence", help="Run one sequence already listed in the configuration")
    args = parser.parse_args()
    try:
        cfg = load_config(args.config)
        if args.command == "plan":
            print(json.dumps(describe(cfg), indent=2))
        elif args.command == "doctor":
            print(json.dumps(doctor(cfg), indent=2))
        else:
            print(run(cfg, args.resume, args.sequence))
    except (ValueError, OSError, RuntimeError) as exc:
        parser.exit(1, f"Error: {exc}\n")


if __name__ == "__main__":
    main()
