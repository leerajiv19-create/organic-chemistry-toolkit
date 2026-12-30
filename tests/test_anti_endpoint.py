"""Challenge the independent endpoint with atom-balanced but impossible E2 products."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import electron_flow
from organic_chemistry_toolkit._independent_review import _verify


@pytest.mark.parametrize("left,right,mark", [
    ("@", "@", "/"), ("@@", "@@", "/"), ("@", "@@", "\\"), ("@@", "@", "\\"),
])
@pytest.mark.parametrize("leaving", ["Cl", "OS(=O)(=O)C"])
def test_fixed_geometry_and_mirrors_survive_reordering(left, right, mark, leaving):
    start = Chem.MolFromSmiles(f"C[C{left}H]({leaving})[C{right}H](C)CC")
    for root in (0, 2, start.GetNumAtoms() - 1):
        text = Chem.MolToSmiles(start, rootedAtAtom=root, canonical=False)
        report = octk.predict_reaction(text, "NaOEt", enumerate_faces=True)
        rows = report["candidates"]
        i, = rows.index[rows.products == (f"C/C=C({mark}C)CC",)]
        check = report["audit"]["independent"][i]
        assert check["stereo"] == "pass"
        assert any("fixed anti" in note for note in check["notes"])
        opposite = "/" if mark == "\\" else "\\"
        for bad in (f"C/C=C({opposite}C)CC", "CC=C(C)CC"):
            rows.at[i, "products"] = (bad,)
            evidence = _verify(report, [Chem.MolFromSmiles(text)])[i]
            assert evidence["mechanism"] == "pass"
            assert evidence["stereo"] == evidence["status"] == "fail"


def test_both_exchange_histories_require_geometry_and_remote_retention():
    substrate = "C[C@H](Br)[C@H](C)C[C@H](C)CCC"
    report = octk.predict_reaction(substrate, "[K+].[13CH3][O-]", "methanol")
    inputs = [Chem.MolFromSmiles(s) for s in (substrate, report["resolved_partner"])]
    rows = report["candidates"]
    paths = rows.index[rows.products == ("C/C=C(/C)C[C@H](C)CCC",)]
    assert len(paths) == 2
    for i in paths:
        assert report["audit"]["independent"][i]["stereo"] == "pass"
        for bad in ("C/C=C(\\C)C[C@H](C)CCC", "C/C=C(/C)C[C@@H](C)CCC"):
            rows.at[i, "products"] = (bad,)
            check = _verify(report, inputs)[i]
            assert check["net_balance"] == check["mechanism"] == "pass"
            assert check["stereo"] == check["status"] == "fail"


def test_replay_rejects_wrong_tetrasubstituted_alkene_despite_stale_audit(monkeypatch):
    substrate = "CC[C@](Br)(C)[C@H](C)CCC"
    report = octk.predict_reaction(substrate, "NaOEt")
    rows = report["candidates"]
    i, = rows.index[rows.products == ("CCC/C(C)=C(\\C)CC",)]
    assert report["audit"]["independent"][i]["stereo"] == "pass"
    rows.at[i, "products"] = ("CCC/C(C)=C(/C)CC",)
    monkeypatch.setattr(electron_flow, "predict_reaction", lambda *a, **kw: report)
    flow = octk.generate_mechanism(substrate, "NaOEt", path_number=i+1, show=False)
    assert flow["steps"].empty and any("fixed anti" in note for note in flow["notes"])


@pytest.mark.parametrize("substrate", ["CC(Br)[C@H](C)CC", "C[C@H](Br)C(C)CC", "C[C@@H](Br)CC"])
def test_no_fixed_geometry_from_partial_information(substrate):
    report = octk.predict_reaction(substrate, "NaOEt", enumerate_faces=True)
    alkenes = [check for row, check in zip(report["candidates"].itertuples(), report["audit"]["independent"])
               if row.mechanism == "E2" and not row.products[0].startswith("C=")]
    assert alkenes and all(check["stereo"] == "unknown" for check in alkenes)
