import subprocess
import sys


def test_blocked_fmcs_does_not_prevent_dashboard_startup():
    subprocess.run([sys.executable, "-c", """
import sys

class BlockFMCS:
    attempts = 0

    def find_spec(self, fullname, path=None, target=None):
        if fullname == "rdkit.Chem.rdFMCS":
            self.attempts += 1
            raise ImportError("An Application Control policy has blocked this file.")

block = BlockFMCS()
sys.meta_path.insert(0, block)
import organic_chemistry_toolkit as kit
kit.dashboard("Spectroscopy")
assert kit.predict_h_nmr("CCO").H.sum() == 6
assert block.attempts == 0
for compare in (kit.common_structure, kit.structure_difference):
    try:
        compare("CCO", "CC=O")
    except ImportError as exc:
        assert "rdFMCS" in str(exc) and "Application Control" in str(exc)
    else:
        raise AssertionError("Comparison should require rdFMCS")
"""], check=True)
