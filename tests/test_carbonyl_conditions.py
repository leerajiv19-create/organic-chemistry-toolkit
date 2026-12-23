import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._mechanism_cdxml import _cdxml
from organic_chemistry_toolkit._problem import _parse_problem
from organic_chemistry_toolkit._worked_reaction import _worked_reaction


@pytest.mark.parametrize("arm,major,minor", [
    ("CC", "CCC/C=C\\CC", "CCC/C=C/CC"),
    ("CC(=O)", "CCC/C=C/C(C)=O", "CCC/C=C\\C(C)=O"),
])
def test_drawn_ylide_named_aldehyde_and_electron_destinations(arm, major, minor):
    donor = arm + "[CH-][P+](c1ccccc1)(c1ccccc1)c1ccccc1"
    r = predict_reaction(donor, "butanal")
    assert r["favored_groups"] == [(Chem.CanonSmiles(major),)]
    assert r["minor_groups"] == [(Chem.CanonSmiles(minor),)]
    assert all(a["mechanism"] == a["net_balance"] == a["stereo"] == "pass"
               for a in r["audit"]["independent"])
    unranked = predict_reaction(donor, "butanal", temperature=40)
    assert len(unranked["candidates"]) == 2
    assert not unranked["favored_groups"] and not unranked["minor_groups"]
    flow = generate_mechanism(donor, "butanal", show=False)
    for path, steps in flow["steps"].groupby("path"):
        source, target, _ = steps.iloc[0].drawing_arrows[0]
        assert source != target and {source, target} == set(steps.iloc[0].transfers[0][1])
        assert Chem.MolsFromCDXML(_cdxml(flow, int(path)), removeHs=False)


@pytest.mark.parametrize("reagent", ["NH2-NH2 HO⁻", "hydrazine, NaOH, heat", "KOH/NH2NH2"])
def test_deoxygenation_net_inventory_and_temperature(reagent):
    start = "CC[C@H](C)CCC=O"
    r = predict_reaction(start, reagent)
    assert r["favored_groups"] == [(Chem.CanonSmiles("CC[C@H](C)CCC"),)]
    check, = r["audit"]["independent"]
    assert check["mechanism"] == check["net_balance"] == check["stereo"] == "pass"
    assert predict_reaction(start, reagent, temperature=20)["candidates"].empty


def test_catalytic_acid_with_named_or_drawn_alcohol():
    s = "C[C@H](CC)C(=O)O"
    for label in ("1-butanol H2SO4 (catalytic)", "butan-1-ol, catalytic acid"):
        assert predict_reaction(s, label)["favored_groups"] == [(Chem.CanonSmiles("C[C@H](CC)C(=O)OCCCC"),)]
    r = predict_reaction(s, "primary alcohol/H+", second="CC[18OH]")
    assert r["favored_groups"] == [(Chem.CanonSmiles("C[C@H](CC)C(=O)[18O]CC"),)]
    assert r["audit"]["independent"][0]["isotopes"] == "pass"
    for bad in ("CC(C)O", "OCCO", "CC=O", "CCO.O"):
        assert predict_reaction(s, "primary alcohol/H+", second=bad)["candidates"].empty


def test_amide_first_protonation_and_alkene_compatibility():
    _, problem = _parse_problem("Substrate: CCC(=O)NCC\nReagent: H3O+\nRequest: first step")
    r, _, _ = _worked_reaction(problem)
    assert r["candidates"].products.tolist() == [(Chem.CanonSmiles("CCC(=[OH+])NCC"), "O")]
    assert r["steps"].independent_electrons.tolist() == ["pass"]
    assert predict_reaction("O=C1CC=CCN1", "LiAlH4")["favored_groups"] == [("C1=CCNCC1",)]
    assert not predict_reaction("O=C1C=CCCN1", "LiAlH4")["favored_groups"]
    assert not predict_reaction("CCOC(=O)C=C", "LiAlH4")["favored_groups"]


def test_cyclic_vinyl_transfer_is_not_an_allylic_displacement():
    donor = "[Li+].CC[Cu-]CC"
    label = "1-iodocyclohept-1-ene"
    r = predict_reaction(donor, label)
    assert r["favored_groups"] == [("CCC1=CCCCCC1",)]
    assert r["audit"]["independent"][0]["net_balance"] == "pass"
    assert generate_mechanism(donor, label, show=False)["steps"].independent_electrons.tolist() == ["pass"]
    # Terminal vinyl bromide has no E/Z choice; its ethyl coupling gives 1-butene.
    terminal = predict_reaction("BrC=C", "alkyl metal then aqueous workup", second=donor)
    assert terminal["favored_groups"] == [("C=CCC",)]
    assert terminal["audit"]["independent"][0]["net_balance"] == "pass"
    for bad in ("BrC1CC=CCC1", "BrC1=CC=CCC1", "BrC=CC", "ClC1=CCCCC1"):
        assert predict_reaction(bad, "alkyl metal then aqueous workup", second=donor)["candidates"].empty


def test_cuprate_transfer_preserves_two_equivalents_and_checks_identity():
    r = predict_reaction("CCC[Li]", "2 equivalents n-propyllithium, CuI")
    (salt,), = r["favored_groups"]
    assert r["audit"]["independent"][0]["net_balance"] == "pass"
    assert predict_reaction(salt, "1-bromocyclohexene")["favored_groups"] == [("CCCC1=CCCCC1",)]
    for bad in ("2 n-butyllithium, CuI", "1 equivalent n-propyllithium, CuI"):
        with pytest.raises(ValueError):
            predict_reaction("CCC[Li]", bad)


def test_imidic_acid_geometry_is_consumed_and_amide_does_not_auto_react():
    for s in ("CC/C(O)=N/CC", "CC/C(O)=N\\CC"):
        _, data = _parse_problem(f"Substrate: {s}\nReagent:")
        report, _, _ = _worked_reaction(data)
        assert report["favored_groups"] == [("CCNC(=O)CC",)]
        assert report["steps"].independent_electrons.tolist() == ["pass", "pass"]
    with pytest.raises(ValueError):
        _parse_problem("Substrate: CCNC(=O)CC\nReagent:")


def test_acetylide_face_pair_and_reversible_cyanohydrin():
    r = predict_reaction("[C-]#CCC", "ethyl methyl ketone then aqueous workup", enumerate_faces=True)
    assert len(r["favored_groups"]) == 2
    assert all(a["net_balance"] == a["stereo"] == "pass" for a in r["audit"]["independent"])
    chiral = predict_reaction("C[C@H](CC)C(C)=O", "acetylide then aqueous workup",
                              second="[C-]#CCC", enumerate_faces=True)
    assert len(chiral["candidates"]) == 2 and not chiral["favored_groups"]
    reversible = predict_reaction("CCC(C)=O", "HCN", enumerate_faces=True)
    assert len(reversible["candidates"]) == 2 and not reversible["favored_groups"]


def test_buffered_ketimine_replays_both_geometries_and_rejects_wrong_ph():
    r = generate_mechanism("CCC(C)=O", "ethylamine pH = 5", show=False)
    assert len(r["candidates"]) == 2
    assert r["steps"].independent_electrons.tolist() == ["pass"] * 12
    with pytest.raises(ValueError):
        predict_reaction("CCC(C)=O", "ethylamine pH = 1")
