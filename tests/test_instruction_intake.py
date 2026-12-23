"""Question language must not change chemical context, extent or selectivity."""

import pytest

from organic_chemistry_toolkit import generate_mechanism, predict_reaction


def test_major_request_does_not_break_a_tie():
    result = predict_reaction("CC=CCC", "Which major product results from adding HBr?")
    assert not result["favored_groups"]
    assert len(result["candidates"]) >= 2


def test_reaction_subject_and_ambient_temperature():
    label = "React this primary chloride with sodium cyanide in DMF at room temperature."
    result = predict_reaction("CCCCCl", label)
    assert ("CCCCC#N",) in set(result["candidates"].products)
    assert result["resolved_temperature"] is None
    with pytest.raises(ValueError, match="substrate description"):
        predict_reaction("CC(Cl)C", label)
    with pytest.raises(ValueError, match="Conflicting temperature"):
        predict_reaction("CCCCCl", label, temperature=75)


def test_oxidation_workup_qualifier_must_match_reagent():
    start = "CCCC=C"
    sentence = "Treat the alkene with ozone, then use dimethyl sulfide for a reductive workup."
    result = predict_reaction(start, sentence)
    group, = result["candidates"].products
    assert sorted(group) == sorted(["CCCC=O", "C=O"])
    with pytest.raises(ValueError, match="Conflicting workup"):
        predict_reaction(start, sentence.replace("reductive", "oxidative"))


@pytest.mark.parametrize("extra", [
    " then an unknown workup", " and a radical initiator", ", 90 C, rt", " plus a second reagent"])
def test_unconsumed_chemical_clauses_block_dispatch(extra):
    with pytest.raises(ValueError, match="Unsupported|Conflicting"):
        predict_reaction("CCCBr", "Predict the product with sodium cyanide in DMF" + extra + ".")


def test_mild_reduction_and_base_opening_are_condition_dependent():
    substrate = "CCOC(=O)c1cc(Cl)ccc1C=O"
    mild = predict_reaction(substrate, "NaBH4, EtOH, 0 C, short reaction")
    assert mild["favored_groups"] == [("CCOC(=O)c1cc(Cl)ccc1CO",)]
    assert not predict_reaction(substrate, "NaBH4, EtOH", temperature=80)["favored_groups"]
    assert predict_reaction("CCC1CO1", "NaOMe, MeOH")["favored_groups"] == [("CCC(O)COC",)]


@pytest.mark.parametrize("substrate,label,partner,expected", [
    ("C=CC=C", "diethyl but-2-ynedioate, heat", None, "CCOC(=O)C1=C(C(=O)OCC)CC=CC1"),
    ("C=CC=C", "heat", "CCOC(=O)C#CC(=O)OCC", "CCOC(=O)C1=C(C(=O)OCC)CC=CC1"),
    ("CCC(=O)Cl", "excess diethylamine, dry ether", None, "CCC(=O)N(CC)CC"),
])
def test_named_and_drawn_transfer(substrate, label, partner, expected):
    flow = generate_mechanism(substrate, label, second=partner, show=False)
    assert flow["candidates"].products.tolist() == [(expected,)]
    assert not flow["steps"].empty and flow["steps"].independent_electrons.eq("pass").all()


@pytest.mark.parametrize("substrate,product", [("COC(OC)CC", "CCC=O"), ("COC(C)(OC)CC", "CCC(C)=O")])
def test_acetal_hydrolysis_counts_each_alcohol(substrate, product):
    label = "Treat the acetal with dilute hydrochloric acid in excess water."
    result = predict_reaction(substrate, label)
    assert result["candidates"].products.tolist() == [(product, "CO", "CO")]
    audit, = result["audit"]["independent"]
    assert audit["mechanism"] == audit["net_balance"] == "pass"
    steps = generate_mechanism(substrate, label, show=False)["steps"]
    assert len(steps) == 7 and steps.independent_electrons.eq("pass").all()
    default = predict_reaction(substrate, "H2O/H+")
    row, = default["candidates"].itertuples()
    assert row.products == (product,) and row.changes["coproducts"].count("CO") == 2
    assert default["audit"]["independent"][0]["net_balance"] == "pass"


def test_passive_opening_tracks_terminal_attack_and_workup():
    label = ("Draw the product when this epoxide is treated with sodium methoxide in methanol "
             "and the mixture is quenched with water.")
    for start in ("CC[C@H]1CO1", "C1O[C@H]1CC"):
        result = predict_reaction(start, label)
        assert result["favored_groups"] == [("CC[C@H](O)COC",)]
        assert result["audit"]["independent"][0]["mechanism"] == "pass"
        steps = generate_mechanism(start, label, show=False)["steps"]
        assert len(steps) == 2 and steps.independent_electrons.eq("pass").all()


def test_halide_spectator_is_not_a_second_displacement_site():
    key = "NaOH/H2O then H3O+"
    result = predict_reaction("COC(=O)CCc1ccc(Br)cc1", key)
    group, = result["candidates"].products
    assert set(group) == {"CO", "O=C(O)CCc1ccc(Br)cc1"}
    assert result["audit"]["independent"][0]["mechanism"] == "pass"
    for substrate in ("COC(=O)CCBr", "COC(=O)c1ccc(F)cc1"):
        assert predict_reaction(substrate, key)["candidates"].empty
