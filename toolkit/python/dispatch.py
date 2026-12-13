"""Route public entry points to unmodified analysis CLIs and their own environments."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys


def guided(base, routes, argv):
    parser = argparse.ArgumentParser(description="Calculate and review Seurat QC. Stop before filtering.")
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--execute", action="store_true")
    args = parser.parse_args(argv)
    plan = json.loads(args.config.read_text())
    if set(plan) != {"calculate", "review"}:
        parser.error("Use only calculate and review config paths. Filtering requires its own approval.")
    configs = [(args.config.parent / plan[k]).resolve() for k in ("calculate", "review")]
    calc, review = [json.loads(path.read_text()) for path in configs]
    parent = calc.get("input", {}).get("object")
    if not parent or calc["input"].get("type", "seurat") != "seurat":
        parser.error("Guided QC requires Seurat input. Use calculate for STARsolo.")
    if not review.get("input", {}).get("object") or Path(parent).resolve() != Path(review["input"]["object"]).resolve():
        parser.error("QC configs must share the same parent")
    if not calc.get("metadata", {}).get("sample") or calc["metadata"]["sample"] != review.get("metadata", {}).get("sample"):
        parser.error("QC sample fields must match")
    if not all(x.get("output_dir") for x in (calc, review)):
        parser.error("Supply both output directories")
    first, second = [Path(c["output_dir"]).resolve() for c in (calc, review)]
    if first == second or first in second.parents or second in first.parents:
        parser.error("Use separate non-nested output directories")
    if Path(review["input"].get("qc_metadata") or ".").resolve() != first / "metadata.tsv.gz":
        parser.error("Review input.qc_metadata must point to the calculate metadata.tsv.gz")
    if args.execute and any(p.exists() and (not p.is_dir() or any(p.iterdir())) for p in (first, second)):
        parser.error("Guided execution needs fresh outputs. Resume a completed calculation with --stage review.")
    commands = [[sys.executable, str(base / routes[k] / "scripts/run.py"), "--config", str(p)]
                for k, p in zip(("calculate", "review"), configs)]
    for run in ([False, True] if args.execute else [False]):
        for command in commands:
            code = subprocess.call(command + (["--execute"] if run else []))
            if code:
                return code
    if args.execute:
        print("QC review complete. No filtering performed.")
    return 0


def main(script):
    entry = Path(script).resolve().parents[1]
    routes = json.loads((entry / "routes.json").read_text())
    base = entry / "modules"
    if not base.exists():
        base = entry.parents[1] / "modules"
    tool = Path(script).name
    choices = list(routes)
    if tool == "run.py" and "calculate" in routes:
        choices.append("guided")
    parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False,
        description="Select an analysis stage. All other arguments are forwarded to its existing CLI.")
    parser.add_argument("--stage", choices=choices, default=choices[0] if len(choices)==1 else None)
    args, rest = parser.parse_known_args()
    if not args.stage:
        if rest == ["--help"] or rest == ["-h"]:
            parser.print_help()
            return 0
        parser.error("Choose --stage explicitly")
    if args.stage == "guided":
        return guided(base, routes, rest)
    module = base / routes[args.stage]
    if tool == "check_dependencies.py" and not (module / "scripts" / tool).exists():
        target = entry.parents[1] / "toolkit/python" / tool
        rest = ["--skill", module.name] + rest
    else:
        target = module / "scripts" / tool
    if not target.is_file():
        parser.error("Missing module " + str(target))
    os.execv(sys.executable, [sys.executable, str(target), *rest])
