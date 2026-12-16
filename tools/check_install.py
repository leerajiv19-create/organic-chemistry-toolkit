"""Run from a checkout even if organic_chemistry_toolkit cannot be imported."""

import argparse
from pathlib import Path
import runpy


def main():
    parser = argparse.ArgumentParser(description="Show a read-only Python and toolkit installation report.")
    parser.add_argument(
        "--probe-fmcs", action="store_true",
        help="Try importing RDKit's rdFMCS extension in a separate process (may trigger Windows policy).",
    )
    args = parser.parse_args()
    source = Path(__file__).resolve().parents[1] / "src" / "organic_chemistry_toolkit" / "_diagnostics.py"
    diagnose = runpy.run_path(str(source))["_diagnose"]
    print(diagnose(probe_fmcs=args.probe_fmcs))


if __name__ == "__main__":
    main()
