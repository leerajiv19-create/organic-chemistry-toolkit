from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _ketal_workup as workup
from organic_chemistry_toolkit import _reagent_interpreter as labels
from organic_chemistry_toolkit._independent_review import _inventory


_RING = "CC(=O)C1CC2(OCCO2)CC1"


def _resolve(m, text):
    stages = labels._stages(labels._ion_pair(labels._ordered(labels._text(text))))
    return workup._resolve(m, stages, labels._DONORS)


@pytest.mark.parametrize("substrate,text,intact,hydrolyzed", [
    (_RING, "1. PhMgBr 2. H3O+", "CC(O)(c1ccccc1)C1CC2(OCCO2)CC1",
     "CC(O)(c1ccccc1)C1CC(=O)CC1"),
    ("CC(=O)C[C@H](C)CC1(C)OCCO1", "EtMgCl, dry THF; H3O+",
     "CC(O)(CC)C[C@H](C)CC1(C)OCCO1", "CC(O)(CC)C[C@H](C)CC(C)=O"),
    ("O=C1CCC2(OCCO2)CC1", "ether, MeMgI; H3O+",
     "OC1(C)CCC2(OCCO2)CC1", "OC1(C)CCC(=O)CC1"),
])
def test_workup_alternatives(substrate, text, intact, hydrolyzed):
    m = Chem.MolFromSmiles(substrate)
    key, smiles, medium = _resolve(m, text)
    assert key == workup._KEY
    p = Chem.MolFromSmiles(smiles)
    for reverse in (False, True):
        if reverse:
            m, p = (Chem.RenumberAtoms(g, list(reversed(range(g.GetNumAtoms())))) for g in (m, p))
        notes = []
        rows = workup._predict(m, p, medium.replace(" ", ""), None, notes)
        assert "neither outcome is ranked" in " ".join(notes)
        assert len(rows) == 2
        assert {r["changes"]["ketal_workup"]: r["products"] for r in rows} == {
            "retained": (Chem.CanonSmiles(intact),), "hydrolyzed": (Chem.CanonSmiles(hydrolyzed),)}
        for row in rows:
            assert not row["within"] and not row["priority"]
            edits = row["changes"]
            assert edits["coproducts"].count("OCCO") == int(edits["ketal_workup"] == "hydrolyzed")
            before = [m, p, Chem.MolFromSmiles(edits["net_inputs"])]
            after = [Chem.MolFromSmiles(s) for s in (*row["products"], *edits["coproducts"])]
            assert _inventory(before) == _inventory(after)
            graph, _, _ = workup._endpoint(m, p, SimpleNamespace(**row))
            assert (Chem.MolToSmiles(graph),) == row["products"]
            for bad in ({"sites": {**row["sites"], 1: row["sites"][3]}},
                        {"changes": {**edits, "net_inputs": "O"}},
                        {"changes": {**edits, "coproducts": (*edits["coproducts"], "OCCO")}},
                        {"changes": {**edits, "ketal_workup": "unknown"}}):
                assert workup._endpoint(m, p, SimpleNamespace(**{**row, **bad}))[0] is None


@pytest.mark.parametrize("text", [
    "H3O+; PhMgBr", "PhMgBr", "PhMgBr, H3O+", "PhMgBr; H2O", "PhMgBr; D2O",
    "PhLi; H3O+", "MeMgBr, MeOH; H3O+", "PhMgBr, MeMgBr; H3O+", "PhMgBr; H3O+; heat",
])
def test_require_ordered_dry_addition_then_acid(text):
    assert _resolve(Chem.MolFromSmiles(_RING), text) is None


@pytest.mark.parametrize("substrate", [
    "CC(=O)CCCC", "CC(=O)C1(C)OCCO1", "CC(=O)CCC1OCCO1", "CC(=O)CCC1(C)OCCCO1",
    "CC(=O)CCC1(C)OC(C)CO1", "CC(=O)CC(O)C1(C)OCCO1", "O=CCCC1(C)OCCO1",
    "CC(=O)C=CCC1(C)OCCO1", "CC(=O)CC(=O)CCC1(C)OCCO1", "CC(C)=O.CC1(C)OCCO1",
])
def test_reject_wrong_sites(substrate):
    assert _resolve(Chem.MolFromSmiles(substrate), "PhMgBr; H3O+") is None


@pytest.mark.parametrize("partner,medium", [
    ("C[Mg]Br", "water"), ("C[Li]", ""), ("OCC[Mg]Cl", ""), ("C[Mg]Br.C", ""), (None, ""),
])
def test_explicit_partner_and_medium(partner, medium):
    p = Chem.MolFromSmiles(partner) if partner else None
    assert not workup._predict(Chem.MolFromSmiles(_RING), p, medium, None, [])
