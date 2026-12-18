"""Post-review atom-order robustness checks, not additional textbook questions."""

from random import Random

from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction


def replay(start, reagent, alignment=None):
    rng = Random(74)
    mol = Chem.MolFromSmiles(start)
    order = list(range(mol.GetNumAtoms()))
    reference = predict_reaction(start, reagent)["candidates"].iloc[0]
    for _ in range(20):
        rng.shuffle(order)
        drawing = Chem.MolToSmiles(Chem.RenumberAtoms(mol, order), canonical=False)
        report = predict_reaction(drawing, reagent)
        row, = report["candidates"].itertuples()
        evidence, = report["audit"]["independent"]
        assert row.products == reference.products, drawing
        assert sorted(row.changes["coproducts"]) == sorted(reference.changes["coproducts"]), drawing
        assert row.changes.get("alignment") == alignment, drawing
        assert evidence["net_balance"] == evidence["mechanism"] == "pass", drawing
        assert evidence["status"] != "fail", drawing
        steps = generate_mechanism(drawing, reagent, show=False)["steps"]
        assert set(steps.independent_electrons) == {"pass"}, drawing
    return 20


if __name__ == "__main__":
    acyl = [
        ("CCC(=O)Cl", "H3O+"), ("CCC(=O)OC", "H3O+"), ("CCC(=O)N", "H3O+"),
        ("CCC(=O)Cl", "NaOAc"), ("CCC(=O)OC", "aniline"),
        ("C[C@H](CC)CC(=O)OC", "H3O+"), ("CC(=O)[18O]CC", "H3O+"),
        ("CC(=O)N1CCCCC1", "H3O+"),
    ]
    vinyl = [
        ("CC/C=C/Cl", "syn"), ("c1ccccc1/C(Br)=C/C", "anti"), (r"Cl/C=C\C", "anti"),
        ("ClC=C", "anti available"), ("CC(Br)=CC", "unspecified"),
    ]
    print("Acyl:", sum(replay(*case) for case in acyl))
    print("Vinyl:", sum(replay(start, "NaNH2 then H3O+", geometry) for start, geometry in vinyl))
