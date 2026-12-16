"""Exercise the checkout checker without requiring the toolkit to import."""

import os
from pathlib import Path
import runpy
import subprocess
import sys
from types import ModuleType
import unittest
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]
CHECKER = ROOT / "tools" / "check_install.py"
_diagnose = runpy.run_path(str(ROOT / "src" / "organic_chemistry_toolkit" / "_diagnostics.py"))["_diagnose"]


class InstallDiagnosticsTests(unittest.TestCase):
    def test_checkout_without_site_packages_or_imports(self):
        code = """
import runpy, sys
def guard(event, args):
    if event == 'import' and args[0].split('.')[0] in {'organic_chemistry_toolkit', 'rdkit'}:
        raise SystemExit('unexpected import: ' + args[0])
    if event in {'subprocess.Popen', 'socket.connect'}:
        raise SystemExit(event)
sys.addaudithook(guard)
sys.argv = sys.argv[1:]
runpy.run_path(sys.argv[0], run_name='__main__')
"""
        result = subprocess.run(
            [sys.executable, "-I", "-S", "-B", "-c", code, str(CHECKER)],
            cwd=ROOT / "tools", capture_output=True, text=True, check=True, timeout=20,
        )
        self.assertIn(sys.version.split()[0], result.stdout)
        self.assertIn(sys.executable, result.stdout)
        self.assertIn("organic-chemistry-toolkit: metadata not found", result.stdout)
        self.assertIn("rdFMCS not probed", result.stdout)

    def test_stale_kernel_and_missing_spec(self):
        toolkit = ModuleType("organic_chemistry_toolkit")
        toolkit.__version__ = "1.8.0"
        with (
            patch.dict(sys.modules, {toolkit.__name__: toolkit}),
            patch.dict(os.environ, VIRTUAL_ENV="another-environment"),
            patch("importlib.metadata.version", return_value="1.8.1"),
        ):
            report = _diagnose()
        self.assertIn("Loaded version 1.8.0 differs", report)
        self.assertIn("Restart the kernel", report)
        self.assertIn("lookup failed", report)
        self.assertIn("another-environment differs", report)

    def test_probe_respects_disabled_site_packages(self):
        result = subprocess.run(
            [sys.executable, "-I", "-S", "-B", str(CHECKER), "--probe-fmcs"],
            capture_output=True, text=True, check=True, timeout=30,
        )
        self.assertIn("rdFMCS import failed", result.stdout)
        self.assertIn("No module named 'rdkit'", result.stdout)

    def test_explicit_probe_policy_failure(self):
        failure = subprocess.CompletedProcess([], 1, stderr="Traceback:\nImportError: blocked by policy")
        with patch("subprocess.run", return_value=failure) as run:
            report = _diagnose(probe_fmcs=True)
        self.assertIn("import rdkit.Chem.rdFMCS", run.call_args.args[0])
        self.assertIn("blocked by policy", report)
        self.assertIn("administrator", report)
        self.assertIn("common_structure and structure_difference", report)

    def test_native_crash_and_timeout(self):
        with patch("subprocess.run", return_value=subprocess.CompletedProcess([], -11, stderr="")):
            self.assertIn("exit code -11", _diagnose(True))
        with patch("subprocess.run", side_effect=subprocess.TimeoutExpired("python", 20)):
            self.assertIn("could not finish", _diagnose(True))
