"""Run customer-install checks in a clean environment outside the checkout."""

import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time
import tomllib
import venv


ROOT = Path(__file__).resolve().parents[1]
PROJECT = "organic-chemistry-toolkit"


def check(args):
    version = tomllib.loads((ROOT / "pyproject.toml").read_text("utf8"))["project"]["version"]
    pattern = "*.whl" if args.package == "wheel" else "*.tar.gz"
    artifact, = args.dist.resolve().glob(pattern)
    with tempfile.TemporaryDirectory() as folder:
        home = Path(folder)
        envdir = home / "venv"
        venv.create(envdir, with_pip=True)
        python = envdir / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
        env = dict(os.environ, HOME=folder, USERPROFILE=folder, PYTHONNOUSERSITE="1",
                   MPLBACKEND="Agg", PYTHONUTF8="1", PIP_DISABLE_PIP_VERSION_CHECK="1",
                   PATH=str(python.parent) + os.pathsep + os.environ["PATH"])
        for key in ("PYTHONPATH", "PYTHONHOME", "JUPYTER_PATH", "IPYTHONDIR", "VIRTUAL_ENV"):
            env.pop(key, None)

        def run(*command):
            subprocess.run([python, "-I", *command], env=env, cwd=home, check=True)

        source = artifact
        if args.pypi:
            # Allow time for the new version to reach the simple index.
            for attempt in range(6):
                try:
                    run("-m", "pip", "download", "--no-cache-dir", "--no-deps",
                        "--index-url", "https://pypi.org/simple",
                        "--only-binary=:all:" if args.package == "wheel" else "--no-binary=" + PROJECT,
                        f"{PROJECT}=={version}")
                    break
                except subprocess.CalledProcessError:
                    if attempt == 5:
                        raise
                    time.sleep(15)
            source = home / artifact.name
            if hashlib.sha256(source.read_bytes()).digest() != hashlib.sha256(artifact.read_bytes()).digest():
                raise RuntimeError("PyPI file differs from the tested release artifact.")
        run("-m", "pip", "install", "--quiet", f"{PROJECT}[dashboard] @ {source.as_uri()}")
        run("-m", "pip", "check")
        run("-c", "import organic_chemistry_toolkit as kit, sys; from pathlib import Path; "
            "assert Path(kit.__file__).is_relative_to(sys.prefix), kit.__file__; "
            f"assert kit.__version__ == {version!r}; print(kit.__version__, kit.__file__)")
        run("-m", "pip", "install", "--quiet", "pytest")
        run("-c", "from organic_chemistry_toolkit.chmc42 import course_checks; "
            "checks = course_checks(); assert checks.passed.all(), checks[~checks.passed]; "
            "print('CHMC42 checks:', len(checks))")
        tests = ["dashboard_install", "editor", "dashboard_shell", "practice_library",
                 "reaction_view", "answer_key", "problem_intake", "spectra_lab",
                 "worked_reaction", "polar_replay", "dihalide_flow", "carbonyl_flow",
                 "mercury_flow", "surface_flow", "workup_replay", "chair_reasoning",
                 "resonance_reasoning", "exam_structures", "exam_questions", "paper_scan", "choice_rows",
                 "tosylate_geometry", "bromide_geometry", "worked_evidence",
                 "general_fischer", "protection_replay", "v112_chemistry", "v112_workspace",
                 "phase89", "phase1011", "shift_refinement", "shift_v2", "overlay", "phase14", "whiteboard",
                 "ei_tutor", "exam_redesign", "arrow_editor", "stereo_studio",
                 "reaction_audit", "blind_chemistry", "blind_studio", "exam_stereo_variants",
                  "sequence_engine", "reactivity_engine", "reagent_interpreter", "followup_reactions", "cyclic_aldol",
                   "selective_reduction", "fetizon", "allylic_competition", "carbonyl_routes", "enolate_routes",
                   "reagent_scope", "acyl_exchange", "enone_addition",
                   "cleavage_workups", "alkyne_addition",
                   "conjugated_capture", "diene_extent", "tertiary_capture", "textbook_extensions",
                   "alcohol_shift", "stereo_spectra", "spin_lab",
                 "stereo_analysis", "elucidation", "independent_review", "stock_couplings",
                  "stereotopic_signals", "electronic_lab", "discovery", "approach", "reasoning_integration",
                  "polar_prediction", "route_bridges", "experimental_rank", "reaction_extent"]
        if args.browser:
            tests.append("dashboard")
        run("-m", "pytest", "-q", "--tb=short", "--basetemp", home / "pytest",
            *(ROOT / "tests" / f"test_{name}.py" for name in tests))
        if args.browser:
            run("-m", "pip", "install", "--quiet", "jupyterlab>=4,<5", "playwright")
            # Playwright creates its own disposable browser profile. Keep the
            # native OS profile paths for Chrome; the Jupyter process gets
            # another empty home from check_dashboard_browser.py.
            for key in ("HOME", "USERPROFILE"):
                if key in os.environ:
                    env[key] = os.environ[key]
                else:
                    env.pop(key, None)
            env["PLAYWRIGHT_BROWSERS_PATH"] = str(home / "browsers")
            if not env.get("OCTK_BROWSER_CHANNEL"):
                run("-m", "playwright", "install", "chromium")
            run(ROOT / "tools/check_dashboard_browser.py")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package", choices=["wheel", "sdist"])
    parser.add_argument("--dist", type=Path, default=ROOT / "dist")
    parser.add_argument("--pypi", action="store_true")
    parser.add_argument("--browser", action="store_true")
    check(parser.parse_args())
