"""Competing sites give alternative pathways, not coproducts or assumed preferences."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._acyl_exchange import _chloride_endpoint, _path
from organic_chemistry_toolkit._arrow_editor import _ledger_mol
from organic_chemistry_toolkit._carbonyl_flow import _carbonyl_path
from organic_chemistry_toolkit._independent_review import _verify


ENAMINE = "secondary amine/H+"
ACYL = "acyl chloride + nucleophile"


@pytest.mark.parametrize("substrate,amine,expected", [
    ("CCC(C)=O", "CNC", {"C=C(CC)N(C)C", "C/C=C(/C)N(C)C", r"C/C=C(\C)N(C)C"}),
    ("CC(=O)CC", "CNC", {"C=C(CC)N(C)C", "C/C=C(/C)N(C)C", r"C/C=C(\C)N(C)C"}),
    ("CCC(=O)CCC", "CNC", {"C/C=C(/CCC)N(C)C", r"C/C=C(\CCC)N(C)C",
                           "CC/C=C(/CC)N(C)C", r"CC/C=C(\CC)N(C)C"}),
    ("CC(C)(C)C(=O)CC", "CNC", {"C/C=C(/N(C)C)C(C)(C)C", r"C/C=C(\N(C)C)C(C)(C)C"}),
    ("O=C1CCCCC1", "N1CCOCC1", {"C1=C(N2CCOCC2)CCCC1"}),
    ("O=C1CCCC1", "CNC", {"CN(C)C1=CCCC1"}),
    ("O=C1CCCCCC1", "CNC", {"CN(C)C1=CCCCCC1"}),
    ("CCC(=O)CC", "CNC", {"C/C=C(/CC)N(C)C", r"C/C=C(\CC)N(C)C"}),
    ("O=C1C(C)CCCC1", "CNC", {"CC1=C(N(C)C)CCCC1", "CC1CCCC=C1N(C)C"}),
])
def test_ketone_sites_and_geometry(substrate, amine, expected):
    report = octk.generate_mechanism(substrate, ENAMINE, second=amine, show=False)
    rows = report["candidates"]
    assert {s for s, in rows.products} == set(map(Chem.CanonSmiles, expected))
    assert len(rows) == len(expected) and rows["rank"].eq("unranked").all()
    for n, path in report["steps"].groupby("path"):
        assert len(path) == 6 and path.independent_electrons.eq("pass").all()
        row = rows.iloc[n-1]
        alpha, carbon = (row.sites[i][1] for i in (1, 2))
        last = path.iloc[-1]
        assert last.transfers[1][0][0] == alpha
        assert last.transfers[1][1] == (alpha, carbon)
        assert Chem.CanonSmiles(last.after) == Chem.CanonSmiles(row.products[0] + ".O.[OH3+]")
    assert len(report["steps"]) == 6*len(expected)


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_alpha_center_survives_only_on_other_branch(tag):
    start = Chem.MolFromSmiles(f"CC[C{tag}H](C)C(=O)C")
    result = octk.generate_mechanism(start, ENAMINE, second="CNC", show=False)
    assert len(result["steps"]) == 18
    for n, path in result["steps"].groupby("path"):
        chosen = result["candidates"].iloc[n-1].sites[1][1]
        last = path.iloc[-1]
        original = start.GetAtomWithIdx(2).GetChiralTag()
        assert _ledger_mol(last.mapped_before).GetAtomWithIdx(2).GetChiralTag() == original
        final = _ledger_mol(last.mapped_after).GetAtomWithIdx(2).GetChiralTag()
        assert final == (Chem.ChiralType.CHI_UNSPECIFIED if chosen == 2 else original)


def test_wrong_enamine_branch_and_missing_acid_rejected():
    m, partner = map(Chem.MolFromSmiles, ("CC(=O)CC", "CNC"))
    rows = list(octk.predict_reaction(m, ENAMINE, second=partner)["candidates"].itertuples())
    terminal = next(row for row in rows if row.sites[1][1] == 0)
    internal = next(row for row in rows if row.sites[1][1] != 0)
    with pytest.raises(ValueError, match="stereoisomer"):
        _carbonyl_path(m, ENAMINE, terminal._replace(products=internal.products), partner)
    with pytest.raises(ValueError, match="acid"):
        _carbonyl_path(m, ENAMINE, internal._replace(changes={}), partner)
    with pytest.raises(ValueError, match="acid"):
        _carbonyl_path(m, ENAMINE, internal._replace(
            changes=dict(internal.changes, coproducts=("O", "[OH3+]", "O"))), partner)


def test_enamine_review_requires_geometry_and_retained_remote_center():
    inputs = list(map(Chem.MolFromSmiles, ("CC[C@H](C)CC(=O)CC", "CNC")))
    report = octk.predict_reaction(inputs[0], ENAMINE, second=inputs[1])
    assert [c["stereo"] for c in report["audit"]["independent"]] == ["pass"] * 4
    rows = report["candidates"]
    row = next(rows.itertuples())
    product, = row.products
    for wrong in (product.replace("/", "").replace("\\", ""),
                  product.replace("@@", "#").replace("@", "@@").replace("#", "@")):
        rows.at[row.Index, "products"] = (wrong,)
        assert _verify(report, inputs)[0]["stereo"] == "fail"
        with pytest.raises(ValueError, match="E or Z|stereoisomer"):
            _carbonyl_path(inputs[0], ENAMINE, row._replace(products=(wrong,)), inputs[1])


@pytest.mark.parametrize("partner,amide,ester", [
    ("NCCO", "CC(=O)NCCO", "CC(=O)OCCN"),
    ("OCCN", "CC(=O)NCCO", "CC(=O)OCCN"),
    ("CNCCO", "CC(=O)N(C)CCO", "CNCCOC(C)=O"),
    ("NC[C@H](O)C", "CC(=O)NC[C@H](O)C", "NC[C@H](OC(C)=O)C"),
    ("[15NH2]CCO", "CC(=O)[15NH]CCO", "CC(=O)OCC[15NH2]"),
])
def test_competing_donors_share_the_same_base(partner, amide, ester):
    source = "CC(=O)Cl"
    prediction = octk.predict_reaction(source, ACYL, second=partner)
    assert not prediction["favored_groups"]
    assert all(r["net_balance"] == r["mechanism"] == "pass" for r in prediction["audit"]["independent"])
    flow = octk.generate_mechanism(source, ACYL, second=partner, show=False)
    assert {p for p, in flow["candidates"].products} == set(map(Chem.CanonSmiles, (amide, ester)))
    assert len(flow["steps"]) == 6
    for n, path in flow["steps"].groupby("path"):
        row = flow["candidates"].iloc[n-1]
        assert row.changes["net_inputs"] == "CCN(CC)CC"
        assert path.independent_electrons.eq("pass").all()
        assert path.iloc[0].transfers[0][0] == 4 + row.sites[2][1]
        assert Chem.CanonSmiles(path.iloc[-1].after) == Chem.CanonSmiles(
            row.products[0] + ".CC[NH+](CC)CC.[Cl-]")


def test_mislabeled_capture_and_extra_competition_rejected():
    m, p = map(Chem.MolFromSmiles, ("CC(=O)Cl", "NCCO"))
    a, b = octk.predict_reaction(m, ACYL, second=p)["candidates"].itertuples()
    wrong = a._replace(sites=b.sites)
    assert _chloride_endpoint((m, p), wrong)[0] is None
    with pytest.raises(ValueError, match="capture"):
        _path(m, wrong, p)
    for partner in ("NCCN", "NC(O)C", "NCC(O)CO", "CC(=O)NCCO", "[NH3+]CCO"):
        assert octk.predict_reaction(m, ACYL, second=partner)["candidates"].empty
    assert octk.predict_reaction(m, ACYL, second=p, solvent="water")["candidates"].empty


@pytest.mark.parametrize("key,end", [("PCC", "CC=O"), ("Jones", "CC(=O)O")])
def test_mixed_diol_events_do_not_authorize_selective_synthesis(key, end):
    start = "C[C@H](O)CCO"
    report = octk.predict_reaction(start, key)
    assert not report["favored_groups"]
    assert set(report["candidates"].products) == {("C[C@H](O)" + end,), ("CC(=O)CCO",)}
    assert all(change["conditional_site"] for change in report["candidates"].changes)
    assert all(check["mechanism"] == "pass" for check in report["audit"]["independent"])
    assert octk.reaction_outcomes(start, key + " secondary alcohol oxidation")["blocked"]
    assert octk.generate_mechanism(start, key, show=False)["steps"].empty


def test_excess_oxidant_is_a_distinct_endpoint():
    result = octk.predict_reaction("OCCC(O)C", "PCC (excess)")
    assert result["candidates"].products.tolist() == [("CC(=O)CC=O",)]
    check, = result["audit"]["independent"]
    assert check["mechanism"] == "pass" and check["expected_atom_delta"] == {"H": -4}
    assert octk.predict_reaction("OCCC(O)C", "PCC", solvent="water")["candidates"].empty
