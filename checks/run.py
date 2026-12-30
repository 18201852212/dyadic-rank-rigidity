"""Rebuild and compare every line with the tracked reference outputs."""
from pathlib import Path
import argparse
import difflib
import os
import subprocess
import sys
import tempfile

base = Path(__file__).resolve().parent
PYTHON_TARGETS = ["smith", "transfer", "transfer_audit", "reduction", "reduction_audit"]
TARGETS = ["smith", "lower", "equality", "transfer", "transfer_audit", "reduction", "reduction_audit"]


def compare(name, command):
    actual = subprocess.check_output(command, cwd=base, text=True).splitlines()
    expected = (base / "expected" / (name + ".txt")).read_text(encoding="utf-8").splitlines()
    if actual != expected:
        diff = difflib.unified_diff(expected, actual, "reference", name, lineterm="")
        raise SystemExit("\n".join(diff))
    print(name, "PASS", len(actual), "lines matched", flush=True)


def main():
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "").strip("0"):
        raise SystemExit("Run without Python optimization so that assertions remain active.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=TARGETS)
    args = parser.parse_args()
    targets = [args.only] if args.only else TARGETS
    with tempfile.TemporaryDirectory() as work:
        for name in targets:
            if name in PYTHON_TARGETS:
                compare(name, [sys.executable, str(base / (name + ".py"))])
            else:
                exe = Path(work) / (name + (".exe" if os.name == "nt" else ""))
                subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17",
                                "-O3", str(base / (name+".cpp")), "-o", str(exe)], check=True)
                compare(name, [str(exe)])


if __name__ == "__main__":
    main()
