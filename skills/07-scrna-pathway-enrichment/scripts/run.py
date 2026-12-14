#!/usr/bin/env python3
"""Run enrichment through the existing CLI or review a previously tested table."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys

if not Path(__file__).with_name("dispatch.py").is_file():
    sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "toolkit/python"))
from dispatch import main


def run():
    parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    parser.add_argument("--config")
    parser.add_argument("--stage", default="enrich")
    parser.add_argument("--execute", action="store_true")
    args, rest = parser.parse_known_args()
    if args.stage == "compact" and not args.config:
        parser.print_help()
        return 0 if "--help" in rest else 2
    if not args.config or args.stage not in ("compact", "enrich"):
        return main(__file__)
    cfg = json.loads(Path(args.config).read_text())
    options = cfg.get("compact", {})
    if args.stage == "enrich":
        if options.get("enabled", True) is False:
            return main(__file__)
        if options.get("table"):
            parser.error("Use --stage compact for a previously completed table.")
        if not args.execute:
            return main(__file__)
        # The dispatcher execs the routed process. Keep this parent for review.
        command = [sys.executable, __file__, *sys.argv[1:]]
        code = subprocess.call(command, env=dict(os.environ, SCRNA_COMPACT_REVIEW="1"))
        if code:
            return code
        table = Path(cfg["output_dir"]) / "enrichment_all_comparisons.tsv"
        if not table.exists():
            print("No terms returned. See task_status.tsv.")
            return 0
        with table.open() as handle:
            populations = {row["population"] for row in csv.DictReader(handle, delimiter="\t")
                           if row["method"] == "GSEA"}
        if not populations:
            print("No ranked results. ORA tables retained.")
            return 0
        if not options.get("population") and len(populations) > 1:
            print("Tests complete. Set compact.population and use --stage compact to select a population.")
            return 0
    elif rest:
        parser.error("Unexpected review arguments " + str(rest))
    env = Path(os.getenv("SCRNA_PIXI_ROOT", "~/projects/scrna_envs")).expanduser()
    python = Path(options.get("python", env / "05-pathway_program/.pixi/envs/cnmf/bin/python")).expanduser()
    command = [str(python) if python.is_file() else sys.executable,
               str(Path(__file__).with_name("compact.py")), "--config", args.config]
    return subprocess.call(command + (["--execute"] if args.execute else []))


if __name__ == "__main__":
    if os.environ.get("SCRNA_COMPACT_REVIEW") == "1":
        sys.exit(main(__file__))
    sys.exit(run())
