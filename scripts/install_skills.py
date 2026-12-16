#!/usr/bin/env python3
"""Build and install released skills from canonical toolkit sources."""
import argparse
import json
import shutil
import tempfile
import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
MANIFEST = REPO / "release" / "runtime-manifest.json"

def load_manifest():
    return json.loads(MANIFEST.read_text(encoding="utf-8"))["skills"]

ENTRIES = load_manifest()
SKILLS = tuple(ENTRIES)
MODULES = json.loads(MANIFEST.read_text())["modules"]
ALIASES = {old: Path(new) / "modules" / old
           for new, stages in ENTRIES.items() for old in stages.values() if old != new}
LEGACY_SKILLS = {"03.1-scrna-apply-qc-filter": "04-scrna-apply-qc-filter"}

def build_module(name, destination):
    spec = MODULES[name]
    source = REPO / ("skills" if name in ENTRIES else "modules") / name
    ignore = ["__pycache__", "*.pyc", "*.pyo"]
    if name not in ENTRIES:
        ignore.append("agents")
    shutil.copytree(source, destination, ignore=shutil.ignore_patterns(*ignore))
    scripts = destination / "scripts"
    scripts.mkdir(exist_ok=True)
    for filename in spec.get("python", []):
        shutil.copy2(REPO / "toolkit" / "python" / filename, scripts / filename)
    for filename in spec.get("r", []):
        shutil.copy2(REPO / "toolkit" / "R" / filename, scripts / filename)
    references = destination / "references"
    references.mkdir(exist_ok=True)
    for filename in spec.get("references", []):
        shutil.copy2(REPO / "toolkit" / "references" / filename, references / filename)

def build_skill(name, destination):
    if name in MODULES:
        return build_module(name, destination)
    shutil.copytree(REPO / "skills" / name, destination,
                    ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "*.pyo"))
    guide = destination / "SKILL.md"
    guide.write_text(guide.read_text(encoding="utf-8").replace("](../../modules/", "](modules/"), encoding="utf-8")
    shutil.copy2(REPO / "toolkit/python/dispatch.py", destination / "scripts")
    if name in ("06-scrna-differential-expression", "07-scrna-pathway-enrichment"):
        shutil.copy2(REPO / "toolkit/python/figure_index.py", destination / "scripts")
    for module in ENTRIES[name].values():
        build_module(module, destination / "modules" / module)


def install_skills(target, force=False):
    target = Path(target).expanduser().resolve()
    if target == REPO or any(target == REPO / key or REPO / key in target.parents for key in ("skills", "modules")):
        raise SystemExit("Refusing to install generated runtimes into canonical skills source")
    target.mkdir(parents=True, exist_ok=True)
    aliases = {key: val for key, val in ALIASES.items() if val.parts[0] in SKILLS}
    publish = [*SKILLS, *aliases]
    existing = [name for name in publish if (target / name).exists() or (target / name).is_symlink()]
    if existing and not force:
        raise SystemExit(f"Already exists: {target / existing[0]}; rerun with --force to replace")
    legacy = [name for name in LEGACY_SKILLS if (target / name).exists()]
    backup = None
    moved = []
    published = []
    # 先构建全部 skill，再迁出旧目录；失败时恢复原安装。
    with tempfile.TemporaryDirectory(prefix=".scrna-install-", dir=target.parent) as temporary:
        staged = Path(temporary)
        for name in SKILLS:
            build_skill(name, staged / name)
        for old, relative in aliases.items():
            # Only CLI paths, with no extra SKILL.md or second copy of the runtime.
            compat = staged / old
            compat.mkdir()
            for key in ("scripts", "references"):
                (compat / key).symlink_to(Path("..") / relative / key, target_is_directory=True)
        if existing or legacy:
            backup_root = target.parent / ("." + target.name + "-backups")
            backup_root.mkdir(exist_ok=True)
            backup = Path(tempfile.mkdtemp(prefix=datetime.datetime.now().strftime("%Y%m%dT%H%M%S-") , dir=backup_root))
        try:
            for name in existing + legacy:
                (target / name).rename(backup / name)
                moved.append(name)
            for name in publish:
                (staged / name).rename(target / name)
                published.append(name)
        except BaseException:
            for name in published:
                (target / name).rename(staged / name)
            for name in reversed(moved):
                (backup / name).rename(target / name)
            raise
    for name in SKILLS:
        print(f"installed {name} -> {target / name}")
    if backup:
        print(f"Previous installation preserved outside discovery: {backup}")
    return backup


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target",type=Path,default=Path.home()/".codex"/"skills")
    parser.add_argument("--force",action="store_true")
    args=parser.parse_args()
    install_skills(args.target, args.force)
if __name__=="__main__": main()
