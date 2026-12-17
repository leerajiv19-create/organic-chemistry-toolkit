import organic_chemistry_toolkit as k


def test_peterson_geometry_depends_on_relative_configuration():
    for substrate, basic, acidic in (
        ("C[C@@H]([Si](C)(C)C)[C@@H](O)C", "C/C=C\\C", "C/C=C/C"),
        ("C[C@H](O)[C@H]([Si](C)(C)C)C", "C/C=C\\C", "C/C=C/C"),
        ("C[C@H]([Si](C)(C)C)[C@@H](O)C", "C/C=C/C", "C/C=C\\C"),
        ("CC([Si](C)(C)C)[C@@H](O)C", "CC=CC", "CC=CC"),
    ):
        for medium, product in (("basic", basic), ("acidic", acidic)):
            assert k.reaction_outcomes(substrate, f"{medium} Peterson elimination")["outcomes"] == [(product,)]


def test_heteroaromatic_substitution_limits():
    for s in ("Fc1cccnc1", "Fc1ccccc1"):
        assert not k.reaction_outcomes(s, "SNAr methoxylation")["outcomes"]
    assert k.reaction_outcomes("Fc1ccccn1", "SNAr methoxylation")["outcomes"] == [("COc1ccccn1",)]
    assert not k.reaction_outcomes("c1ccncc1", "pyrrole bromination")["outcomes"]


def test_enone_paths_replay_without_ranking():
    report = k.generate_mechanism("O=C1C=CCC1", "NaBH4", show=False)
    assert report["status"] == "unranked"
    assert set(report["candidates"].products) == {("OC1C=CCC1",), ("O=C1CCCC1",)}
    steps = report["steps"]
    assert steps.path.nunique() == 2 and steps.verified.all()
    assert not k.predict_reaction("OC1C=CCC1", "NaBH4")["candidates"].shape[0]


def test_activated_aromatic_substitution_scope():
    for s in ("Clc1cccnc1", "Clc1ccccc1", "Clc1ccc([N+](=O)[O-])cc1"):
        assert not k.reaction_outcomes(s, "SNAr amination")["outcomes"]
    assert k.reaction_outcomes("Clc1ccncc1", "SNAr amination")["outcomes"] == [("Nc1ccncc1",)]
    for s in ("Brc1ccccc1", "Brc1cccc([N+](=O)[O-])c1"):
        assert k.predict_reaction(s, "NaCN")["candidates"].empty
    assert k.predict_reaction("Brc1ccc([N+](=O)[O-])cc1", "NaCN")["candidates"].mechanism.tolist() == ["SNAr"]


def test_birch_donor_and_endo_closure():
    assert k.predict_reaction("COc1ccccc1", "Na/NH3")["candidates"].products.tolist() == [("COC1=CCC=CC1",)]
    for s in ("Cc1ccccc1", "COc1ccc([N+](=O)[O-])cc1"):
        assert k.predict_reaction(s, "Na/NH3")["candidates"].empty
    report = k.generate_mechanism("CC(C)=CCCC(C)O", "Br2", show=False)
    assert report["steps"].groupby("path").size().tolist() == [2, 2, 3]
    assert report["steps"].verified.all() and report["status"] == "unranked"
