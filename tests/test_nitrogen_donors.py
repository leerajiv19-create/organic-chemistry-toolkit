"""Explicit donor atoms, workup order and competing sites."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._nitrogen_donors import _CYANO, _DIAZO

CSI = "O=C=NS(=O)(=O)Cl"
INDOLE = "c1ccc2[nH]ccc2c1"


def plan(target, stock, depth=0):
    return octk.plan_retrosynthesis(target, stock, max_steps=2, forward_depth=depth,
                                    stock_only=True, carbon_stock=True, first_match=True, show=False)


@pytest.mark.parametrize("name,feeds,products", [
    (_DIAZO, ("Nc1ccccc1", "O=[15N]O"), ("[15N]#[N+]c1ccccc1", "O", "O")),
    (_DIAZO, ("[15NH2]c1ccccc1", "O=N[18OH]"), ("N#[15N+]c1ccccc1", "[18OH2]", "O")),
    (_CYANO, (INDOLE, "O=[13C]=[15N]S(=O)(=O)Cl"),
     ("[15N]#[13C]c1c[nH]c2ccccc12", "Cl", "OS(=O)(=O)O")),
])
def test_isotope_positions_and_coproduct_multiplicity(name, feeds, products):
    result = octk.reaction_outcomes(feeds[0], name, feeds[1], explain=True)
    assert result["outcomes"] == [tuple(sorted(map(Chem.CanonSmiles, products)))]
    assert not result["major_outcomes"]


@pytest.mark.parametrize("target,stock,wrong", [
    ("[15N]#[N+]c1ccccc1", ["Nc1ccccc1", "O=[15N]O"], ["[15NH2]c1ccccc1", "O=NO"]),
    ("[15N]#[13C]c1c[nH]c2ccccc12", [INDOLE, "O=[13C]=[15N]S(=O)(=O)Cl"],
     [INDOLE, "O=[13C]=NS(=O)(=O)Cl"]),
])
def test_reverse_search_requires_correct_label_source(target, stock, wrong):
    assert plan(target, stock)["found"]
    assert not plan(target, wrong)["found"]


@pytest.mark.parametrize("ring,competes", [("c1ccccc1", True), ("c1ccc(cc1)", False)])
def test_ortho_carboxyl_warning_is_local(ring, competes):
    acid = ring + "C(=O)O"
    first = plan("O" + acid, ["N" + acid, "O=NO"])["steps"].iloc[0]
    assert ("benzyne" in str(first.cautions)) == competes


@pytest.mark.parametrize("depth", [0, 1])
def test_prefer_supplied_nitrous_acid(depth):
    stock = ["Nc1ccc(F)cc1", "O=NO"]
    target = "Oc1ccc(F)cc1"
    ion, phenol = plan(target, stock, depth)["steps"].itertuples()
    assert ion.reaction == _DIAZO and ion.inputs == tuple(stock)
    assert ion.coproducts == ("O", "O")
    assert phenol.reaction == "diazonium hydrolysis" and phenol.inputs == (ion.product,)
    implicit = plan(target, stock[:1], depth)["steps"].iloc[0]
    assert implicit.reaction == "aniline diazotization" and implicit.inputs == (stock[0],)


@pytest.mark.parametrize("prefix", ["F", "Br", "CCO", "C[C@H](F)"])
def test_exact_c3_transfer(prefix):
    stock = [prefix + INDOLE, CSI]
    target = prefix + "c1ccc2[nH]cc(C#N)c2c1"
    step, = plan(target, stock)["steps"].itertuples()
    assert step.reaction == _CYANO and "DMF" in str(step.cautions)
    assert Counter(v[1] for v in step.route_origins.values())[CSI] == 1
    assert not plan(target, [stock[0], "N#C"])["found"]


@pytest.mark.parametrize("feed", ["Nc1ccc(N)cc1", "Nc1ccc(O)cc1", "NCC", "Nc1ccc(NC)cc1",
                                  "Nc1ccc(C(=O)Cl)cc1", "Nc1ccc(OC(C)(C)C)cc1"])
def test_exclude_other_nitrosation_and_hydrolysis_sites(feed):
    assert not octk.reaction_outcomes(feed, _DIAZO, "O=NO")["outcomes"]


@pytest.mark.parametrize("feed", ["Cn1ccc2ccccc21", "c1cc[nH]c1", "Cc1c[nH]c2ccccc12",
                                  "O" + INDOLE, "N" + INDOLE, "C=CC" + INDOLE])
def test_c3_scope(feed):
    assert not octk.reaction_outcomes(feed, _CYANO, CSI)["outcomes"]


def test_phenolic_alkylation_warns_of_n_competition():
    step, = plan("CCO" + INDOLE, ["O" + INDOLE, "CCI"])["steps"].itertuples()
    assert "N-alkylation" in str(step.cautions)


@pytest.mark.parametrize("name,feeds,medium,charge", [
    (_DIAZO, ("Nc1ccc(Cl)cc1", "O=NO"), {"H": 1}, 1),
    (_CYANO, (INDOLE, CSI), {"H": 2, "O": 1}, 0),
    ("Fischer indole synthesis", ("NNc1cccc(F)c1", "CCC(=O)C"), {}, 0),
    ("N-alkylpyrrole C-acylation with an aromatic acyl chloride",
     ("CCn1cccc1C(=O)O", "O=C(Cl)c1ccc(F)cc1"), {}, 0),
])
def test_each_site_conserves_all_feed_atoms_including_leaving_groups(name, feeds, medium, charge):
    inputs = list(map(Chem.MolFromSmiles, feeds))
    atoms = {(i, a.GetIdx()): a.GetSymbol() for i, m in enumerate(inputs) for a in m.GetAtoms()}
    expected = Counter(a.GetSymbol() for m in inputs for a in Chem.AddHs(m).GetAtoms())
    expected.update(medium)
    rows = octk.reaction_outcomes(feeds[0], name, feeds[1], explain=True)["ranked_outcomes"]
    assert rows
    for row in rows:
        products = list(map(Chem.MolFromSmiles, row["products"]))
        assert sum(map(Chem.GetFormalCharge, products)) == charge
        assert Counter(a.GetSymbol() for m in products for a in Chem.AddHs(m).GetAtoms()) == expected
        origins = row["why"]["changes"]["product_origins"]
        seen = []
        for mol, refs in zip(products, origins, strict=True):
            for atom, ref in zip(mol.GetAtoms(), refs, strict=True):
                if ref is None:
                    assert name == _CYANO and atom.GetSymbol() == "O"
                else:
                    assert atoms[ref] == atom.GetSymbol()
                    seen.append(ref)
        assert sorted(seen) == sorted(atoms)
