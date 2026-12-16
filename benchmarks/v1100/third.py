"""Read-only Chemistry Steps problem 3 diagnostic; no benchmark rescoring."""

import csv
from pathlib import Path

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

import organic_chemistry_toolkit as octk


HERE = Path(__file__).resolve().parents[1] / "chemistry_steps"


def key(s):
    return Chem.MolToSmiles(Chem.MolFromSmiles(s))


def replay(inputs, reaction, expected):
    result = octk.reaction_outcomes(inputs[0], reaction, *inputs[1:])
    assert not (result["blocked"] or result["invalid_outcomes"] or result["hit_match_cap"])
    assert any(key(expected) in group for group in result["outcomes"]), reaction


def main():
    with (HERE / "junction-review.csv").open(encoding="utf8") as file:
        rows = {row["case"]: row for row in csv.DictReader(file)}
    endpoint = rows["3-endpoint"]
    stock = endpoint["inputs"].split(",")
    diene, amine = stock[2:]
    acid1 = "O=C(O)c1cccc2ccccc12"
    acid2 = "O=C(O)c1ccc2ccccc2c1"
    search = dict(max_nodes=500, stock_only=True, show=False)
    prefix = octk.plan_retrosynthesis(acid1, stock, max_steps=5, **search)
    assert prefix["found"]
    available = set(map(key, stock))
    for step in prefix["steps"].query("route == 1").itertuples():
        assert set(step.inputs) <= available
        replay(step.inputs, step.reaction, step.product)
        available.add(step.product)
        print(step.reaction, step.product)
    assert key(acid1) in available

    frozen = next(line.split("|") for line in (HERE / "cases.txt").read_text(
        encoding="utf8").splitlines() if line.startswith("0|3-tail|"))
    assert key(endpoint["expected"]) != key(endpoint["frozen_target"])
    for field, acid, precursor in (
        ("frozen_target", frozen[3], acid2),
        ("expected", rows["3-tail"]["inputs"], acid1),
    ):
        target = endpoint[field]
        mol = Chem.MolFromSmiles(target)
        assert CalcMolFormula(mol) == "C20H23N"
        for structure in (acid, target):
            graph = Chem.MolFromSmiles(structure)
            junction, = [a for a in graph.GetAtoms() if a.GetDegree() == 4]
            assert any(a.GetIsAromatic() for a in junction.GetNeighbors()) == (field == "expected")
        cut, = [c for c in octk.retrosynthesis(acid, return_details=True)
                if c["forward_reaction"] == "Diels-Alder"]
        assert set(cut["precursors"]) == {key(diene), key(precursor)}
        assert cut["forward_status"] == "connectivity_mismatch"
        result = octk.reaction_outcomes(diene, "Diels-Alder", precursor)
        assert not result["outcomes"] and not result["hit_match_cap"]
        print(field, cut["precursors"], cut["forward_status"])

        alcohol, aldehyde = rows["3-G"][field], rows["3-H"][field]
        replay([acid], "carboxylic acid reduction", alcohol)
        replay([alcohol], "PCC primary alcohol oxidation", aldehyde)
        replay([aldehyde, amine], "imine formation", target)
        print("Supplied tail replayed:", key(target))
        plan = octk.plan_retrosynthesis(target, stock, max_steps=8, **search)
        print(plan["status"], "expanded", plan["expanded"], "limited", plan["limited"])


if __name__ == "__main__":
    main()
