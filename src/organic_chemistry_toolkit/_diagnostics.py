"""Read-only installation report. Also loaded by file path when toolkit startup fails."""

import os
import subprocess
import sys
from importlib import metadata, util


def _probe_fmcs() -> str:
    """Keep native import errors and crashes out of the notebook process."""
    flags = ["-B", "-P"]
    if sys.flags.isolated:
        flags.append("-I")
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.no_user_site:
        flags.append("-s")
    if sys.flags.ignore_environment:
        flags.append("-E")
    try:
        result = subprocess.run(
            [sys.executable, *flags, "-c", "import rdkit.Chem.rdFMCS"],
            capture_output=True,
            text=True,
            errors="replace",
            timeout=20,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        return f"rdFMCS probe could not finish: {exc}"
    if result.returncode == 0:
        return "rdFMCS imported in a fresh Python process."
    error = result.stderr.strip().splitlines()
    detail = error[-1] if error else f"process exit code {result.returncode}"
    return (
        f"rdFMCS import failed in a fresh Python process: {detail}\n"
        "If Windows reports an application control policy block, ask your administrator "
        "to review the Code Integrity event for rdFMCS.pyd."
    )


def _diagnose(probe_fmcs=False) -> str:
    """Describe the running interpreter without importing the toolkit or its dependencies."""
    lines = [
        f"Python {sys.version.split()[0]} ({sys.platform}, {64 if sys.maxsize > 2**32 else 32}-bit)",
        f"sys.executable: {sys.executable}",
        f"sys.prefix: {sys.prefix}",
    ]
    if sys.version_info < (3, 11):
        lines.append("Select a Python 3.11 or newer kernel for this toolkit.")
    for key in ("VIRTUAL_ENV", "CONDA_PREFIX"):
        value = os.environ.get(key)
        if value and os.path.normcase(value) != os.path.normcase(sys.prefix):
            lines.append(f"{key}: {value} differs from sys.prefix; check the selected environment.")

    lines.append("Installed versions (metadata only; imports not verified):")
    packages = (
        "organic-chemistry-toolkit", "rdkit", "numpy", "scipy", "ipykernel", "ipywidgets", "anywidget",
    )
    for name in packages:
        try:
            version = metadata.version(name)
        except metadata.PackageNotFoundError:
            version = "metadata not found"
        except Exception as exc:
            version = f"metadata unreadable: {exc}"
        lines.append(f"  {name}: {version}")
        module = name.replace("-", "_")
        if module not in ("organic_chemistry_toolkit", "rdkit"):
            continue
        # Looking up a dotted name here would import its parent.
        try:
            spec = util.find_spec(module)
            origin = spec.origin if spec else None
        except Exception as exc:
            origin = f"lookup failed: {exc}"
        lines.append(f"    Module location: {origin or 'not found'}")
        loaded = sys.modules.get(module)
        running = vars(loaded).get("__version__") if loaded is not None else None
        if running and running != version:
            lines.append(f"    Loaded version {running} differs from metadata. Restart the kernel.")

    lines.extend([
        "In Jupyter, run `import sys; print(sys.executable)` and compare with the path above.",
        "If paths differ, select the intended kernel. Run `%pip check` there for dependency issues.",
        "For missing dashboard packages or an rdFMCS startup error before toolkit 1.8.1, run",
        '  %pip install --upgrade "organic-chemistry-toolkit[dashboard]>=1.8.1"',
        "in the intended notebook, then restart the kernel.",
        "From 1.8.1, only common_structure and structure_difference require rdFMCS.",
        _probe_fmcs() if probe_fmcs else "rdFMCS not probed (opt in with --probe-fmcs).",
    ])
    return "\n".join(lines)
