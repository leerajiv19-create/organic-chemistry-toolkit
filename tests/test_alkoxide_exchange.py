"""Public reactions: one explicit alcohol portion and competing atom assignments."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._independent_review import _verify


@pytest.mark.parametrize("salt,medium", [
    ("sodium methoxide", "ethanol"), ("[K+].C[O-]", "EtOH"),
    ("sodium ethoxide", "methanol"), ("[O-]CC.[Na+]", "MeOH"),
])
def test_crossed_alcohol_exposes_both_histories_without_ranking(salt, medium):
    r = octk.predict_reaction("CCBr", salt, medium)
    assert r["status"] == "unranked" and not r["favored_groups"] and not r["minor_groups"]
    assert not r["discovered_paths"]
    assert sorted(r["candidates"].products) == [("C=C",), ("C=C",), ("CCOC",), ("CCOCC",)]
    for check in r["audit"]["independent"]:
        assert check["net_balance"] == check["mechanism"] == "pass"
    filtered = octk.predict_reaction("CCBr", salt, medium, product_formula="C4H10O")
    assert filtered["candidates"].products.tolist() == [("CCOCC",)]
    assert filtered["status"] == "unranked" and filtered["favored"] is None


def test_identical_ethers_have_distinct_mapped_origins():
    r = octk.predict_reaction("CCBr", "alkoxide or thiolate", "ethanol", second="[O-]CC")
    direct, exchanged = r["candidates"].query("mechanism == 'SN2'").itertuples()
    assert direct.products == exchanged.products == ("CCOCC",)
    for row, source in ((direct, 1), (exchanged, 2)):
        assert {s for s, i in row.changes["product_origins"]} == {0, source}
        assert {s for s, i in row.changes["coproduct_origins"][1]} == {3-source}
    exchanged.changes["product_origins"] = direct.changes["product_origins"]
    exchanged.changes["coproduct_origins"] = direct.changes["coproduct_origins"]
    check = _verify(r, [Chem.MolFromSmiles(s) for s in ("CCBr", "[O-]CC")])[exchanged.Index]
    assert check["net_balance"] == "pass" and check["status"] == "fail"


@pytest.mark.parametrize("s", ["C[C@H]([81Br])CC", "CC[C@@H]([81Br])C"])
def test_tracer_inverts_and_replays_in_one_namespace(s):
    salt = "[13CH3][18O-].[K+]"
    report = octk.predict_reaction(s, salt, "methanol", enumerate_faces=True)
    ethers = report["candidates"].query("mechanism == 'SN2'")
    assert set(ethers.products) == {(Chem.CanonSmiles(f"C[C@@H]({group})CC"),)
                                   for group in ("[18O][13CH3]", "OC")}
    assert {p for p, in report["candidates"].query("mechanism == 'E2'").products} == {
        "C=CCC", "C/C=C/C", "C/C=C\\C"}
    for row in ethers.itertuples():
        path = row.Index + 1
        steps = octk.generate_mechanism(s, salt, "methanol", enumerate_faces=True,
                                        path_number=path, show=False)["steps"]
        assert set(steps.path) == {path} and set(steps.independent_electrons) == {"pass"}
        if row.changes["alcohol_exchange"]:
            transfer, attack = steps.itertuples()
            assert transfer.mapped_after == attack.mapped_before
            assert transfer.transfers[1][1] == attack.transfers[0][0]
            assert "[13CH3][18OH]" in row.changes["coproducts"]
        else:
            assert len(steps) == 1
        assert "[81Br-]" in steps.iloc[-1].after


def test_beta_methine_has_one_anti_geometry_and_two_base_histories():
    r = octk.generate_mechanism("C[C@H](Br)[C@@H](C)CC", "NaOEt", "MeOH",
                                enumerate_faces=True, show=False)
    assert len(r["steps"]) == 9 and r["steps"].verified.all()
    assert set(r["steps"].independent_electrons) == {"pass"}
    assert r["candidates"].products.tolist().count(("C/C=C(\\C)CC",)) == 2
    assert ("C/C=C(/C)CC",) not in r["candidates"].products.tolist()


@pytest.mark.parametrize("salt,medium,temp", [
    ("[13CH3][O-]", "water", 25), ("[13CH3][O-]", "methanol", 80),
    ("CCC[18O-]", "ethanol", 25), ("CC[34S-]", "methanol", 25),
])
def test_no_implicit_extension_to_other_equilibria(salt, medium, temp):
    assert octk.predict_reaction("CCBr", salt, medium, temp)["candidates"].empty
