"""Generalization checks for partner recognition, extent and competition."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit import _acyl_exchange, _dual_hydrolysis


def test_exhaustive_acetylation_counts_sites_not_protons():
    start = "OC[C@H](O)CN"
    result = generate_mechanism(start, "pyridine, excess acetic anhydride", show=False)
    row, = result["candidates"].itertuples()
    assert row.products == (Chem.CanonSmiles("CC(=O)OC[C@H](OC(C)=O)CNC(C)=O"),)
    assert row.changes["coproducts"] == ("CC(=O)O",) * 3
    assert len(result["steps"]) == 9
    assert result["steps"].independent_electrons.eq("pass").all()
    missing = row._replace(changes={**row.changes, "coproducts": ("CC(=O)O",)})
    with pytest.raises(ValueError, match="proton balance"):
        _acyl_exchange._path(Chem.MolFromSmiles(start), missing, None)


@pytest.mark.parametrize("substrate", ["CCN(C)CCO", "CC(C)(C)O", "CC(=O)NCCO"])
def test_excess_anhydride_scope(substrate):
    assert predict_reaction(substrate, "Ac2O (excess)/pyridine")["candidates"].empty


def test_excess_anhydride_conflicting_medium():
    with pytest.raises(ValueError, match="Conflicting solvent"):
        predict_reaction("NCCO", "Ac2O (excess)/pyridine", solvent="water")


def test_mixed_hydrolysis_retains_both_amines():
    start = "CCNC(=O)CCC=C(C)NC"
    flow = generate_mechanism(start, "H2O/H+", show=False)
    row, = flow["candidates"].itertuples()
    assert sorted(row.products) == sorted(["CC(=O)CCCC(=O)O", "CCN", "CN"])
    assert len(flow["steps"]) == 12
    assert flow["steps"].independent_electrons.eq("pass").all()
    with pytest.raises(ValueError, match="detached"):
        _dual_hydrolysis._path(Chem.MolFromSmiles(start), row._replace(products=row.products[:-1]))
    cold = predict_reaction(start, "H2O/H+", temperature=20)
    assert not any("dual_hydrolysis" in change for change in cold["candidates"].changes)


def test_alkyne_partner_orientations_and_residual_pi_bond():
    expected = {(Chem.CanonSmiles(s),) for s in ("CCC1=C(C)CC=C(C)C1", "CCC1=C(C)CC(C)=CC1")}
    for label, partner in [("pent-2-yne", None), ("2-pentyne", None), ("Diels-Alder", "CC#CCC")]:
        flow = generate_mechanism("C=C(C)C=C", label, second=partner, show=False)
        assert set(flow["candidates"].products) == expected
        assert len(flow["steps"]) == 2
        assert flow["steps"].independent_electrons.eq("pass").all()
        assert flow["status"] == "unranked"


def test_cold_ester_preference_requires_temperature_and_no_competing_ketone():
    assert predict_reaction("CCOC(=O)CC", "1. DIBAL-H -78 °C 2. H2O")["favored_groups"] == [("CCC=O",)]
    for substrate, temp in [("CCOC(=O)CC", None), ("CCOC(=O)CC", 20), ("CCOC(=O)CC(C)=O", -78)]:
        assert not predict_reaction(substrate, "DIBAL-H", temperature=temp)["favored_groups"]


def test_isolated_alkene_site_competition_retains_other_additions():
    result = predict_reaction("CC(C)=CCCC=C", "1 equivalent HBr")
    assert result["favored_groups"] == [("C=CCCCC(C)(C)Br",)]
    assert ("CC(C)=CCCC(C)Br",) in set(result["candidates"].products)
