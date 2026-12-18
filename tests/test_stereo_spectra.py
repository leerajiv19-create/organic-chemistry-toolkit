import pytest
from rdkit import Chem

import organic_chemistry_toolkit as k


def test_mirror_pairs_respect_fixed_centres_and_alkene_geometry():
    data = k.stereoisomers("CC(O)C(O)C", max_display=1, return_details=True)
    assert len(data["smiles"]) == 3
    assert len(data["enantiomer_pairs"]) == len(data["self_mirrors"]) == 1
    fixed = k.stereoisomers("C[C@H](Cl)C=CC", include_assigned=False, return_details=True)
    assert len(fixed["unpaired"]) == 2 and not fixed["enantiomer_pairs"]
    assert k.chirality("CC(Cl)CC", return_details=True)["centres"] == [(1, "?")]


def test_equal_j_is_opt_in_and_excludes_vinyl_coupling():
    def middle(s, **kwargs):
        return next(r.splitting for r in k.predict_h_nmr(s, **kwargs).itertuples() if 1 in r.atoms)

    assert middle("CCCO") == "m"
    assert middle("CCCO", equal_j=True) == "sext"
    assert middle("CCC=C", equal_j=True) == "m"


def test_distinct_vinyl_couplings_do_not_merge_with_alkyl_coupling():
    def splits(s):
        return {r.atoms: r.splitting for r in k.predict_h_nmr(s, equal_j=True).itertuples()
                if r.environment.startswith("vinyl")}

    assert splits("C/C=C\\C(C)C") == {(1,): "dq", (2,): "dd"}
    assert splits("CC=C") == {(1,): "m", (2,): "m"}
    assert splits("CCC=CC")[2,] == "m"


def test_signed_polarimetry():
    assert k.optical_rotation(-100, 2, 0.1) == -20
    assert k.optical_rotation(200, 2, 1) == 400
    for args in [(1, 0, 1), (1, 1, -1), (float("nan"), 1, 1)]:
        with pytest.raises(ValueError):
            k.optical_rotation(*args)


def test_arylhydrazone_alpha_shift_preserves_remote_stereo():
    start = "C/C=C/C[C@H](F)CC=NNc1ccccc1"
    products = k.tautomers(start, return_details=True)["smiles"]
    assert Chem.CanonSmiles("C/C=C/C[C@H](F)C=CNNc1ccccc1") in products
    assert Chem.CanonSmiles("C/C=C/C[C@H](F)/C=C/NNc1ccccc1") not in products
    assert all(k.verify_smiles(s)["formula"] == k.verify_smiles(start)["formula"] for s in products)


def test_retention_is_explicit_and_does_not_assign_new_centres():
    s = "OC[C@H](O)[C@H]1OC(=O)C(O)=C1O"
    target = Chem.CanonSmiles("OC[C@H](O)[C@H]1OC(=O)C(=O)C1O")
    assert target not in k.tautomers(s, return_details=True)["smiles"]
    assert target in k.tautomers(s, return_details=True, retain_stereo=True)["smiles"]


def test_alpha_haloether_solvent_capture():
    row, = k.predict_reaction("Cl[C@H]1OCCC1", "EtOH")["candidates"].itertuples()
    assert row.products == ("CCOC1CCCO1",)
    for s in ["ClC1CCOCC1", "ClC1OC(=O)CC1", "ClC1OCC1"]:
        assert k.predict_reaction(s, "MeOH")["candidates"].empty
