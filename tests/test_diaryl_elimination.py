from rdkit import Chem

import organic_chemistry_toolkit as kit


def test_diaryl_dehydration_tracks_remote_stereo_and_bounds():
    alcohol = "C[C@H](F)c1ccc(CC(O)c2ccccc2)cc1"
    result = kit.reaction_outcomes(alcohol, "alcohol dehydration", explain=True)
    assert not result["major_outcomes"] and not result["invalid_outcomes"]
    expected = {"E": "C[C@H](F)c1ccc(/C=C/c2ccccc2)cc1",
                "Z": r"C[C@H](F)c1ccc(/C=C\c2ccccc2)cc1"}
    assert len(result["outcomes"]) == 2
    for row in result["ranked_outcomes"]:
        assert row["products"] == (Chem.CanonSmiles(expected[row["elimination_geometry"]]),)
        assert not row["geometry_options"]
        origins, = row["why"]["changes"]["product_origins"]
        assert all(ref and ref[0] == 0 for ref in origins)
    assert kit.reaction_outcomes(alcohol, "alcohol dehydration", max_outcomes=1)["hit_match_cap"]


def test_diaryl_e2_ties_geometries_and_replays_both_paths():
    halide = "O=[N+]([O-])c1ccc(CC(Br)c2ccccc2)cc1"
    result = kit.predict_reaction(halide, "NaOEt", temperature=80)
    expected = {Chem.CanonSmiles(s) for s in (
        "O=[N+]([O-])c1ccc(/C=C/c2ccccc2)cc1", r"O=[N+]([O-])c1ccc(/C=C\c2ccccc2)cc1")}
    assert result["favored"] is None
    assert {s for s, in result["favored_groups"]} == expected
    steps = kit.generate_mechanism(halide, "NaOEt", temperature=80, show=False)["steps"]
    eliminations = steps.query("mechanism == 'E2'")
    assert len(eliminations) == 2 and eliminations.verified.all()
    assert "SN2" in set(steps.mechanism)
    assert {Chem.CanonSmiles(p) for after in eliminations.after
            for p in after.split(".") if "c" in p} == expected


def test_ring_and_spectator_aryl_groups_do_not_trigger_enumeration():
    for alcohol in ("OC1Cc2ccccc2-c2ccccc21", "CC(O)CCc1ccc(/C=C/c2ccccc2)cc1"):
        result = kit.reaction_outcomes(alcohol, "alcohol dehydration")
        assert result["outcomes"]
        assert all("elimination_geometry" not in row for row in result["ranked_outcomes"])
