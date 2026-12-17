"""Supplied-input checks only. Never replace printed answers or award recognition credit."""

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from alternative_audit import indexed
from organic_chemistry_toolkit import predict_reaction


def products(record, reagent, solvent="", partner=None):
    report = predict_reaction(record.get("input") or record["substrate"], reagent,
                              solvent, second=partner)
    return {Chem.CanonSmiles(s) for s, in report["candidates"].products}


def printed(record):
    return {Chem.CanonSmiles(s) for s in record["products"].split(";")}


def check():
    fall = indexed("f16_key.csv")
    extended = indexed("exam_extended_key.csv")
    cage = fall["3e"]
    assert products(cage, "NaOtBu", "tBuOH") == printed(cage)
    aqueous = indexed("exam_key.csv")["13b"]
    assert products(aqueous, "HCl", "water") == {"ClC1CCCCC1", "OC1CCCCC1"}
    assert products(aqueous, "HCl").isdisjoint(printed(aqueous))
    assert products(aqueous, "Cl2", "water") == printed(aqueous)
    for record, reagent, solvent, partner, formula, count in (
        (fall["3a"], "NaN3", "DMSO", None, "C5H11N3", 1),
        (extended["9e"], "Furan [4+2]", "", r"N#C/C=C(\C#N)C", "C9H8N2O", 4),
        (extended["10d"], "PBr3 then Mg then carbonyl", "ether", "O=Cc1ccccc1", "C11H16O", 2),
        (indexed("f13_key.csv")["3-4D"], "MsCl/base", "pyridine", None, "C7H16O3S", 1),
    ):
        actual = products(record, reagent, solvent, partner)
        assert len(actual) == count and actual.isdisjoint(printed(record))
        assert {CalcMolFormula(Chem.MolFromSmiles(s)) for s in actual} == {formula}
        if reagent == "Furan [4+2]":
            # Independently transcribed oxygen-bridge pair from exam_extended_notes.md.
            assert {Chem.CanonSmiles(s) for s in (
                "C[C@@]1(C#N)[C@@H]2C=C[C@@H](O2)[C@@H]1C#N",
                "C[C@]1(C#N)[C@H]2C=C[C@H](O2)[C@H]1C#N",
            )} <= actual
    print("Six supplied-input checks passed; five disputed keys retained; no score changes.")


if __name__ == "__main__":
    check()
