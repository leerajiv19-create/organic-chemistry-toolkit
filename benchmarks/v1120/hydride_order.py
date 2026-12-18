"""Generated atom-order stress panel, not independent assessment coverage."""

import random
from pathlib import Path
import sys

from rdkit import Chem
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from organic_chemistry_toolkit import generate_mechanism


def main():
    rng = random.Random(65)
    requests = paths = 0
    for start, endpoint in (
        ("O=C1CCC(CC=O)CC1", "OC1CCC(CCO)CC1"),
        ("COC(=O)C1CCC(=O)CC1", "COC(=O)C1CCC(O)CC1"),
        ("O=C1CCC(=O)CC1", "OC1CCC(O)CC1"),
        ("O=CC[C@H](C)CC(C)=O", "OCC[C@H](C)CC(C)O"),
        ("CC(=O)CC(C)=O", "CC(O)CC(C)O"),
        ("COC(=O)CCC(=O)CCC=O", "COC(=O)CCC(O)CCCO"),
        ("CC(=O)C(=O)CCC=O", "CC(O)C(O)CCCO"),
        ("CC(=O)C(C)(C)C=O", "CC(O)C(C)(C)CO"),
        ("O=C1CCC(CC(C)=O)CC1", "OC1CCC(CC(C)O)CC1"),
    ):
        mol = Chem.MolFromSmiles(start)
        expected = {(Chem.MolToSmiles(m),) for m in EnumerateStereoisomers(Chem.MolFromSmiles(endpoint))}
        order = list(range(mol.GetNumAtoms()))
        for key in ("NaBH4", "NaBH4 (excess)"):
            for trial in range(6):
                drawing = Chem.MolToSmiles(Chem.RenumberAtoms(mol, order), canonical=False)
                result = generate_mechanism(drawing, key, show=False, enumerate_faces=True)
                rows, steps = result["candidates"], result["steps"]
                groups = set(zip(rows.products, rows["rank"]))
                if not trial:
                    reference = groups
                assert groups == reference, (start, drawing, key, reference, groups)
                if key == "NaBH4 (excess)":
                    assert set(rows.products) == expected, (drawing, expected, groups)
                assert not steps.empty and steps.path.nunique() == len(rows), (drawing, key)
                assert steps.independent_electrons.eq("pass").all(), (drawing, key)
                requests += 1
                paths += steps.path.nunique()
                rng.shuffle(order)
    print(f"{requests} requests; {paths} replayed paths")


if __name__ == "__main__":
    main()
