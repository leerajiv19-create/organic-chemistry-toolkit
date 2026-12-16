import pytest
from rdkit import Chem

from organic_chemistry_toolkit import reaction_outcomes, retrosynthesis
from organic_chemistry_toolkit._disconnections import _inverses
from organic_chemistry_toolkit._families import _families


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
    ("allylic alcohol oxidation", ["C=CC(O)C"], "C=CC(C)=O"),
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


def test_no_organometallic_shortcuts():
    for substrate in ("Clc1ccc([N+](=O)[O-])cc1", "OCCBr", "BrCCC#N", "BrCCC(=O)OC"):
        assert reaction_outcomes(substrate, "Grignard formation")["blocked"]
    assert reaction_outcomes("N#Cc1ccccc1", "Friedel-Crafts propionylation")["blocked"]
    assert not reaction_outcomes("CC(C)Br", "alkyl bromide iodide exchange")["outcomes"]
