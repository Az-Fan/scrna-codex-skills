#!/usr/bin/env python3
from pathlib import Path
import sys

if not Path(__file__).with_name("dispatch.py").is_file():
    sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "toolkit/python"))
from dispatch import main

if __name__ == "__main__":
    raise SystemExit(main(__file__))
