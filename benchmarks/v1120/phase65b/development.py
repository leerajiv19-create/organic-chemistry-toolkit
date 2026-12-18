"""Post-key comparison and generated atom-order checks. No change to frozen inputs."""
import random
import runpy
import sys
from pathlib import Path

from rdkit import Chem
from score import EXPECTED, score

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "src"))
from organic_chemistry_toolkit import predict_reaction


def main():
    runpy.run_path(str(HERE / "score.py"), run_name="__main__")
    requests = runpy.run_path(str(HERE / "freeze.py"))["base"].REQUESTS
    rng = random.Random(69)
    results = {}
    checks = 0
    for question in EXPECTED:
        start, spec = requests[question]
        reagent, medium = (spec, "") if isinstance(spec, str) else spec
        mol = Chem.MolFromSmiles(start)
        order = list(range(mol.GetNumAtoms()))
        for trial in range(12):
            drawing = start if not trial else Chem.MolToSmiles(Chem.RenumberAtoms(mol, order), canonical=False)
            r = predict_reaction(drawing, reagent, solvent=medium, enumerate_faces=True)
            groups = {"candidates": sorted(r["candidates"].products), "favored": sorted(r["favored_groups"])}
            assert results.setdefault(question, groups) == groups, (question, drawing, groups)
            for row, check in zip(r["candidates"].itertuples(), r["audit"]["independent"], strict=True):
                if "net_inputs" not in row.changes:
                    continue
                assert all(check[field] == "pass" for field in
                           ("atoms", "charge", "isotopes", "mechanism", "skeleton", "net_balance"))
                assert check["status"] != "fail", (drawing, check)
                checks += 1
            rng.shuffle(order)
    print("Post-key source, 48 requests;", checks, "net balances including reordered inputs:")
    score(results)


if __name__ == "__main__":
    main()
