import pytest
from rdkit import Chem

from organic_chemistry_toolkit import reaction_outcomes, retrosynthesis
from organic_chemistry_toolkit._disconnections import _inverses
from organic_chemistry_toolkit._families import _families


@pytest.mark.parametrize("hand", ["@", "@@"])
def test_inverse_alkyne_hydroboration_removes_bracket_h(hand):
    target = f"CC[C{hand}H](F)[13CH2][13CH]=O"
    precursor = Chem.CanonSmiles(f"CC[C{hand}H](F)[13C]#[13CH]")
    cuts = [(row["precursors"],row["forward_status"])
            for row in retrosynthesis(target, return_details=True)
            if row["forward_reaction"] == "terminal alkyne hydroboration"]
    assert cuts == [((precursor,), "exact_match")]


@pytest.mark.parametrize("reaction,group", [
    ("terminal alkene hydroboration", "O"),
    ("anti-Markovnikov HBr addition", "Br"),
])
def test_alkene_addition_adjusts_bracket_h_but_preserves_isotope_and_remote_stereo(reaction, group):
    import organic_chemistry_toolkit as octk

    def cuts(target):
        return [(r["precursors"], r["forward_status"]) for r in retrosynthesis(target, return_details=True)
                if r["forward_reaction"] == reaction]

    labelled = "CC[13CH2]C" + group
    assert reaction_outcomes("C=[13CH]CC", reaction)["outcomes"] == [(labelled,)]
    assert cuts(labelled) == [(("C=[13CH]CC",), "exact_match")]
    assert reaction_outcomes("C=C([2H])CC", reaction)["outcomes"] == [
        (Chem.CanonSmiles("[2H]C(CC)C" + group),)]
    for hand in ("@", "@@"):
        product = group + f"C[C{hand}H]1CC[C@@H](N)CO1"
        precursor = Chem.CanonSmiles("C=C1CC[C@@H](N)CO1")
        assert cuts(product) == [((precursor,), "stereochemistry_unspecified")]
        result = octk.plan_retrosynthesis(product, [precursor], final_reaction=reaction,
                                          stock_only=True, max_steps=1, show=False)
        assert not result["found"]


@pytest.mark.parametrize("reaction", [
    "terminal alkyne hydration", "terminal alkyne hydroboration", "terminal acetylide formation",
    "terminal alkyne hydrobromination", "terminal alkyne hydrochlorination",
    "terminal alkyne oxidative cleavage", "HCl addition", "terminal alkyne deuteration",
    "terminal alkyne double HBr addition",
])
def test_explicit_deuterium_excludes_only_the_labelled_alkyne_end(reaction):
    labelled = reaction_outcomes("[2H]C#CC(C)C", reaction)
    assert not labelled["invalid_outcomes"] and not labelled["outcomes"]
    other_end = reaction_outcomes("[2H]C#CCC#C", reaction)
    assert not other_end["invalid_outcomes"]
    products, = other_end["outcomes"]
    assert any(Chem.MolFromSmiles(p).HasSubstructMatch(Chem.MolFromSmarts("[2H]C#C")) for p in products)


def test_sonogashira_consumes_only_the_unlabelled_end():
    report = reaction_outcomes("Ic1ccccc1", "Sonogashira coupling", "[2H]C#CCC#C")
    assert report["outcomes"] == [(Chem.CanonSmiles("[2H]C#CCC#Cc1ccccc1"),)]
    assert not report["invalid_outcomes"]


@pytest.mark.parametrize("name,rule,inverse,scope,inputs,expected", list(_families()),
                         ids=[row[0] for row in _families()])
def test_family_products_and_reverse(name, rule, inverse, scope, inputs, expected):
    def keys(group):
        return tuple(sorted(Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in group))

    report = reaction_outcomes(inputs[0], name, *inputs[1:], explain=True)
    assert not report["invalid_outcomes"]
    assert keys(expected) in report["outcomes"]
    if inverse:
        assert any(
            item["forward_reaction"] == name and item["forward_status"] == "exact_match"
            and item["precursors"] == keys(inputs)
            for item in retrosynthesis(expected[0], return_details=True)
        )


def test_snar_needs_activation_at_the_reacting_site():
    for s in ["Fc1ccccc1", "Fc1cccc([N+](=O)[O-])c1"]:
        assert not reaction_outcomes(s, "SNAr amination")["outcomes"]
    assert reaction_outcomes("Fc1ccccc1[N+](=O)[O-]", "SNAr amination")["outcomes"]


@pytest.mark.parametrize("name, product", [
    (name, product) for rows in _inverses.values() for name, _, product in rows
])
def test_inverse_has_exact_forward_witness(name, product):
    assert any(
        option["forward_reaction"] == name and option["forward_status"] == "exact_match"
        for option in retrosynthesis(product, return_details=True)
    )


@pytest.mark.parametrize("name, inputs, product", [
    ("Friedel-Crafts propionylation", ["c1ccccc1"], "CCC(=O)c1ccccc1"),
    ("Friedel-Crafts acryloylation", ["c1ccccc1"], "C=CC(=O)c1ccccc1"),
    ("Friedel-Crafts isobutyrylation", ["c1ccccc1"], "CC(C)C(=O)c1ccccc1"),
    ("Friedel-Crafts butyrylation", ["c1ccccc1"], "CCCC(=O)c1ccccc1"),
    ("Friedel-Crafts benzoylation", ["c1ccccc1"], "O=C(c1ccccc1)c1ccccc1"),
    ("Gattermann-Koch formylation", ["c1ccccc1"], "O=Cc1ccccc1"),
    ("aromatic iodination", ["c1ccccc1"], "Ic1ccccc1"),
    ("aryl halide cyanation", ["Brc1ccccc1"], "N#Cc1ccccc1"),
    ("phenol Williamson synthesis", ["Oc1ccccc1", "CCBr"], "CCOc1ccccc1"),
    ("phenol acetylation", ["Oc1ccccc1"], "CC(=O)Oc1ccccc1"),
    ("aryl acetate hydrolysis", ["CC(=O)Oc1ccccc1"], "Oc1ccccc1"),
    ("six-membered ketal protection", ["CC(C)=O"], "CC1(C)OCCCO1"),
    ("Weinreb amide formation", ["CC(=O)Cl"], "CC(=O)N(C)OC"),
    ("Weinreb Grignard addition", ["CC(=O)N(C)OC", "CC[Mg]Br"], "CCC(C)=O"),
    ("Weinreb amide reduction", ["CC(=O)N(C)OC"], "CC=O"),
    ("gamma lactonization", ["OCCCC(=O)O"], "O=C1OCCC1"),
    ("terminal alkyne deuteration", ["CC#C"], "CC#C[2H]"),
    ("alkyl bromide iodide exchange", ["CCBr"], "CCI"),
    ("PBr3 alcohol substitution", ["C[C@H](O)CC"], "C[C@@H](Br)CC"),
    ("primary alcohol to azide", ["CCO"], "CCN=[N+]=[N-]"),
    ("oxime dehydration", ["CC=NO"], "CC#N"),
    ("benzyl alcohol oxidation", ["OCc1ccccc1"], "O=Cc1ccccc1"),
    ("benzyl alcohol oxidation", ["[2H][13CH]([18OH])c1ccccc1"], "[2H][13C](=[18O])c1ccccc1"),
    ("allylic alcohol oxidation", ["C=CC(O)C"], "C=CC(C)=O"),
    ("allylic alcohol oxidation", ["C=C[13CH2][18OH]"], "C=C[13CH]=[18O]"),
    ("allylic alcohol oxidation", ["C=C[13CH]([18OH])C"], "C=C[13C](=[18O])C"),
    ("Luche reduction", ["C=C[13C](=[18O])C"], "C=C[13CH]([18OH])C"),
])
def test_new_pair_reproduces_inputs(name, inputs, product):
    def key(s):
        return Chem.MolToSmiles(Chem.MolFromSmiles(s))

    report = reaction_outcomes(inputs[0], name, *inputs[1:], explain=True)
    assert (key(product),) in report["outcomes"]
    assert any(
        option["forward_reaction"] == name and option["forward_status"] == "exact_match"
        and sorted(option["precursors"]) == sorted(map(key, inputs))
        for option in retrosynthesis(product, return_details=True)
    )


@pytest.mark.parametrize("site", ["@", "@@"])
def test_allylic_oxidation_only_erases_carbinol_configuration(site):
    source = Chem.MolFromSmiles(f"C/C=C/[C{site}H]([18OH])C[C@H](F)C")
    expected = Chem.CanonSmiles("C/C=C/C(=[18O])C[C@H](F)C")
    for root in (0, source.GetNumAtoms()-1):
        text = Chem.MolToSmiles(source, rootedAtAtom=root)
        result = reaction_outcomes(text, "allylic alcohol oxidation")
        assert not result["invalid_outcomes"]
        assert result["outcomes"] == [(expected,)]


def test_allylic_oxidation_does_not_silently_remove_deuterium():
    for text in ("C=CCO[2H]", "C=CC([2H])(O)C", "C=CC([2H])O"):
        result = reaction_outcomes(text, "allylic alcohol oxidation")
        assert not result["invalid_outcomes"]
        assert result["outcomes"] == ([("[2H]C(=O)C=C",)] if text == "C=CC([2H])O" else [])


def test_no_organometallic_shortcuts():
    for substrate in ("Clc1ccc([N+](=O)[O-])cc1", "OCCBr", "BrCCC#N", "BrCCC(=O)OC"):
        assert reaction_outcomes(substrate, "Grignard formation")["blocked"]
    assert reaction_outcomes("N#Cc1ccccc1", "Friedel-Crafts propionylation")["blocked"]
    assert not reaction_outcomes("CC(C)Br", "alkyl bromide iodide exchange")["outcomes"]
