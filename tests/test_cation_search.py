"""Compare bounded migration, mapped replay and independent endpoint checks."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._polar_prediction import _shift_path


@pytest.mark.parametrize("start,products", [
    ("[CH2+]C(C)(C)C", ["CC[C+](C)C"]),
    ("CCC[CH+]CC=C", ["CCCC[CH+]C=C"]),
    ("CC1CC[CH+]C(C)C1", ["CC1CCC[C+](C)C1"]),
    ("CC1(C)[CH+]C(CC)CCC1", ["CC1(C)C[C+](CC)CCC1", "C[C+]1C(C)C(CC)CCC1"]),
])
def test_one_shift_keeps_the_cation(start, products):
    for smiles in (start, Chem.CanonSmiles(start)):
        result = kit.predict_reaction(smiles, "")
        assert {p for p, in result["candidates"].products} == set(map(Chem.CanonSmiles, products))
        assert len(result["discovered_paths"]) == len(products)
        assert not result["favored_groups"]
        assert all(v["mechanism"] == v["net_balance"] == "pass" for v in result["audit"]["independent"])
        steps = kit.generate_mechanism(smiles, "", show=False)["steps"]
        assert steps.independent_electrons.tolist() == ["pass"] * len(products)
        row = next(result["candidates"].itertuples())
        with pytest.raises(ValueError):
            _shift_path(Chem.MolFromSmiles(smiles), row._replace(products=(smiles,)))


@pytest.mark.parametrize("s", ["CC[CH+]CC", "C=C[CH+]C(C)C", "CC[CH+]C.[Br-]", "CCC", "C1[CH+]C1C"])
def test_no_improving_local_shift(s):
    assert kit.predict_reaction(s, "carbocation rearrangement")["candidates"].empty


@pytest.mark.parametrize("ring", ["1CCCC1", "1CCCCC1"])
def test_ring_ch_donates_hydride_without_moving_ring_bonds(ring):
    start = "CC[CH+]C" + ring
    result = kit.predict_reaction(start, "")
    assert result["candidates"].products.tolist() == [(Chem.CanonSmiles("CCC[C+]" + ring),)]
    assert kit.generate_mechanism(start, "", show=False)["steps"].independent_electrons.tolist() == ["pass"]
    assert kit.predict_reaction("CC[CH+]C1CCC1", "")["candidates"].empty


@pytest.mark.parametrize("s,kind,rearranged", [
    ("C=CC(C)CC", "hydride shift", "CCC(C)(CC)OC"),
    ("C=CC(C)(C)C", "alkyl shift", "COC(C)(C)C(C)C"),
])
def test_discovered_capture_and_rearrangement_both_replay(s, kind, rearranged):
    result = kit.predict_reaction(s, "sulfuric acid, methanol", enumerate_faces=True)
    assert not result["favored_groups"] and not result["minor_groups"]
    assert len(result["candidates"]) == 3
    assert (Chem.CanonSmiles(rearranged),) in result["candidates"].products.tolist()
    assert {path["moves"] for path in result["discovered_paths"].values()} == {
        "alkene protonation → cation capture → proton transfer",
        f"alkene protonation → {kind} → cation capture → proton transfer"}
    assert all(v["mechanism"] == v["net_balance"] == "pass" for v in result["audit"]["independent"])
    flow = kit.generate_mechanism(s, "MeOH/H+", enumerate_faces=True, show=False)
    assert flow["steps"].independent_electrons.tolist() == ["pass"] * 10
    assert kit.predict_reaction(s, "MeOH/H+", solvent="water")["candidates"].empty


def test_ethanol_capture_preserves_remote_configuration():
    s = "C=CC[C@H](C)CC"
    result = kit.predict_reaction(s, "EtOH/H+", enumerate_faces=True)
    assert {p for p, in result["candidates"].products} == {
        Chem.CanonSmiles(f"C[C{face}H](OCC)C[C@H](C)CC") for face in ("@", "@@")}


def test_migration_cannot_be_replayed_as_proton_transfer():
    from organic_chemistry_toolkit._discovery import _replay

    result = kit.predict_reaction("C=CC(C)C", "MeOH/H+")
    assert not any("hemiacetal" in note for note in result["notes"])
    history = next(p for p in result["discovered_paths"].values() if "hydride shift" in p["moves"])
    history["steps"][1]["kind"] = "proton transfer"
    with pytest.raises(ValueError, match="accepting lone pair"):
        _replay(history["input"], history["steps"])


def test_capture_rejects_swapped_face_and_primary_cation():
    from organic_chemistry_toolkit._independent_review import _verify
    from organic_chemistry_toolkit._polar_prediction import _ether_path

    result = kit.predict_reaction("C=CCC", "MeOH/H+", enumerate_faces=True)
    first, opposite = result["candidates"].itertuples()
    with pytest.raises(ValueError, match="face"):
        _ether_path(Chem.MolFromSmiles("C=CCC"), "MeOH/H+", first._replace(changes=opposite.changes))
    altered = kit.predict_reaction("C=CC", "MeOH/H+")
    altered["candidates"].at[0, "sites"] = {1: (0, 1), 2: (0, 0)}
    altered["candidates"].at[0, "products"] = ("CCCOC",)
    assert _verify(altered, [Chem.MolFromSmiles("C=CC")])[0]["mechanism"] == "fail"
