import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._independent_review import _electron_check
from organic_chemistry_toolkit._radical_capture import _endpoint, _path


@pytest.mark.parametrize("remote", ["@", "@@"])
def test_alkane_propagation_preserves_remote_center(remote):
    start = f"CC[C{remote}]1(C)C[C@H](C)CCC1"
    expected = {Chem.CanonSmiles(f"CC[C{remote}]1(C)C[C{face}](C)(Br)CCC1") for face in ("@", "@@")}
    result = predict_reaction(start, "Br₂ hν", enumerate_faces=True)
    assert {p for p, in result["favored_groups"]} == expected
    steps = generate_mechanism(start, "Br₂ hν", enumerate_faces=True, show=False)["steps"]
    assert len(steps) == 2 * len(result["candidates"])
    assert steps.independent_electrons.eq("pass").all()


@pytest.mark.parametrize("start,products", [
    ("C=CC", ["C=CCBr"]),
    ("CCc1ccccc1", ["C[C@H](Br)c1ccccc1", "C[C@@H](Br)c1ccccc1"]),
    ("C=C[C@H](C)CC", ["C=C[C@](C)(Br)CC", "C=C[C@@](C)(Br)CC", "CC/C(C)=C/CBr", r"CC/C(C)=C\CBr"]),
    ("C=C[C@@H](C)CC", ["C=C[C@](C)(Br)CC", "C=C[C@@](C)(Br)CC", "CC/C(C)=C/CBr", r"CC/C(C)=C\CBr"]),
    ("C=C(C)CC", ["C=C(CBr)CC", "C=C(C)[C@H](Br)C", "C=C(C)[C@@H](Br)C",
                  "C/C=C(/C)CBr", r"C/C=C(\C)CBr"]),
    ("C=C(C)C(C)(C)C[C@H](C)CC", ["C=C(CBr)C(C)(C)C[C@H](C)CC"]),
])
def test_propagation_without_assumed_retention(start, products):
    report = predict_reaction(start, "NBS/hv", enumerate_faces=True)
    assert not report["excluded"]
    assert {p for p, in report["candidates"].products} == set(map(Chem.CanonSmiles, products))
    assert all(a["net_balance"] == a["mechanism"] == "pass" for a in report["audit"]["independent"])
    steps = generate_mechanism(start, "NBS/hv", enumerate_faces=True, show=False)["steps"]
    assert steps.path.nunique() == len(products)
    assert steps.independent_electrons.eq("pass").all()
    assert steps.electrons_per_arrow.eq(1).all()
    for path, pair in steps.groupby("path"):
        shifted = "allylic_resonance" in report["candidates"].iloc[path - 1].changes
        assert pair.mapped_after.tolist()[:-1] == pair.mapped_before.tolist()[1:]
        if shifted:
            assert "Resonance" in pair.action.iloc[1] and "not a kinetic step" in pair.action.iloc[1]
        for state, element in zip(pair.after, ("C", "C", "Br") if shifted else ("C", "Br"), strict=True):
            radicals = [a.GetSymbol() for a in Chem.MolFromSmiles(state).GetAtoms() if a.GetNumRadicalElectrons()]
            assert radicals == [element]


def test_wrong_radical_site_or_missing_chain_carrier():
    start = "C=CC"
    mol = Chem.MolFromSmiles(start)
    row, = predict_reaction(start, "NBS/hv")["candidates"].itertuples()
    assert _endpoint(mol, row._replace(products=("CC=CBr",)))[0] is None
    assert _endpoint(mol, row._replace(changes={**row.changes, "coproducts": ("Br",)}))[0] is None


@pytest.mark.parametrize("remote", ["@", "@@"])
def test_exocyclic_geometry_and_remote_stereo(remote):
    start = f"C[C{remote}H]1CC(C=C)CC1"
    direct = {Chem.CanonSmiles(f"C[C{remote}H]1C[C{face}](Br)(C=C)CC1") for face in ("@", "@@")}
    shifted = {Chem.CanonSmiles(f"C[C{remote}H]1C/C(=C{side}CBr)CC1") for side in ("/", "\\")}
    mol = Chem.MolFromSmiles(start)
    reverse = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    for source in (start, Chem.MolToSmiles(reverse, canonical=False)):
        report = predict_reaction(source, "NBS heat", enumerate_faces=True)
        assert not report["favored_groups"] and not report["minor_groups"]
        rows = report["candidates"]
        assert {p for p, in rows[rows.selectivity.str.startswith("Direct")].products} == direct
        assert {p for p, in rows[rows.selectivity.str.startswith("Shifted")].products} == shifted
        assert all(a["mechanism"] == a["net_balance"] == "pass" for a in report["audit"]["independent"])
        steps = generate_mechanism(source, "NBS heat", enumerate_faces=True, show=False)["steps"]
        assert len(steps) == 10 and steps.independent_electrons.eq("pass").all()


def test_ring_capture_competing_faces_and_wrong_endpoint():
    start = "CC1(C)C(C(C)(C)C)=CCCC1"
    mol = Chem.MolFromSmiles(start)
    direct = {Chem.CanonSmiles(f"CC1(C)C(C(C)(C)C)=C[C{face}H](Br)CC1") for face in ("@", "@@")}
    shifted = {Chem.CanonSmiles(f"CC1(C)[C{face}](Br)(C(C)(C)C)C=CCC1") for face in ("@", "@@")}
    report = predict_reaction(start, "NBS heat", enumerate_faces=True)
    assert {s for s, in report["favored_groups"]} == direct
    assert {s for s, in report["minor_groups"]} == shifted
    rows = report["candidates"]
    assert {p for p, in rows.products} == direct | shifted
    for row in rows.itertuples():
        assert _endpoint(mol, row)[0] is not None
        if row.products[0] in shifted:
            changes = dict(row.changes)
            del changes["allylic_resonance"]
            assert _endpoint(mol, row._replace(changes=changes))[0] is None
            assert _endpoint(mol, row._replace(products=(next(iter(direct)),)))[0] is None
    steps = generate_mechanism(start, "NBS heat", enumerate_faces=True, show=False)["steps"]
    assert len(steps) == 10 and steps.independent_electrons.eq("pass").all()


def test_terminal_alkene_with_one_branched_allylic_site():
    r = predict_reaction("C=CC(CCC)CCC", "NBS heat", enumerate_faces=True)
    assert r["favored_groups"] == [(Chem.CanonSmiles("BrCC=C(CCC)CCC"),)]
    assert r["minor_groups"] == [(Chem.CanonSmiles("C=CC(Br)(CCC)CCC"),)]
    assert not predict_reaction("C=CCCC", "NBS heat")["favored_groups"]
    assert not predict_reaction("CC=CC(CCC)CCC", "NBS heat")["favored_groups"]


@pytest.mark.parametrize("start", ["C=CC(CC)CC", "C1CCCCC1/C=C/C"])
def test_atom_maps_do_not_create_alkene_geometry(start):
    steps = generate_mechanism(start, "NBS heat", enumerate_faces=True, show=False)["steps"]
    intermediates = steps[steps.action.str.startswith("Resonance")].mapped_after
    assert len(intermediates)
    assert all("/" not in text and "\\" not in text for text in intermediates)


def test_allylic_and_benzylic_competition_no_implicit_stereo():
    report = predict_reaction("C=CCCc1ccccc1", "NBS/hv")
    assert not report["favored_groups"] and not report["minor_groups"]
    assert {p for p, in report["candidates"].products} == set(map(Chem.CanonSmiles, [
        "C=CC(Br)Cc1ccccc1", "BrCC=CCc1ccccc1", "C=CCC(Br)c1ccccc1"]))


def test_remote_alkene_retained_and_missing_fishhook_rejected():
    start = "C=CCC/C=C/CC"
    rows = predict_reaction(start, "NBS/hv", enumerate_faces=True)["candidates"]
    shifted = [r for r in rows.itertuples() if "allylic_resonance" in r.changes
               and r.changes["radical_capture"][0][0] == 0]
    assert {r.products[0] for r in shifted} == {
        Chem.CanonSmiles(f"BrC{side}C=C/C/C=C/CC") for side in ("/", "\\")}
    for row in shifted:
        _, before, moves, after = _path(Chem.MolFromSmiles(start), row)[1]
        assert _electron_check(before, moves, after, 1) == "pass"
        assert _electron_check(before, moves[:-1], after, 1) == "fail"
