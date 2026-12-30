"""Cyclic carbamate donor identity, local stereochemistry and scope."""

from collections import Counter

import pytest
from rdkit import Chem
from rdkit.Chem import rdChemReactions

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _cyclic488 as rules


CDI = "O=C(n1ccnc1)n1ccnc1"
IM = "c1cnc[nH]1"
RING = "O=C1NCCO1"
FAMILIES = {name: (forward, reverse) for name, forward, reverse, *_ in rules._families()}


def _run(smarts, inputs):
    mols = tuple(map(Chem.MolFromSmiles, inputs))
    results = set()
    for group in rdChemReactions.ReactionFromSmarts(smarts).RunReactants(mols):
        for mol in group:
            Chem.SanitizeMol(mol)
        results.add(tuple(sorted(map(Chem.MolToSmiles, group))))
    return results


def _forward(name, inputs):
    for feed in inputs:
        mol = Chem.MolFromSmiles(feed)
        if any(mol.HasSubstructMatch(Chem.MolFromSmarts(query))
               for query in rules._restrictions()[name].values()):
            return set()
    return _run(FAMILIES[name][0], inputs)


def _atoms(group):
    return Counter((atom.GetAtomicNum(), atom.GetIsotope()) for smiles in group
                   for atom in Chem.AddHs(Chem.MolFromSmiles(smiles)).GetAtoms())


@pytest.mark.parametrize("name,inputs,products", [
    *((name, feeds, products) for name, _, _, _, feeds, products in rules._families()),
    (rules._ACYL, ("O=[13C](Cl)c1ccccc1", "O=C1[15NH][C@@H](CC)CO1"),
     ("O=[13C](c1ccccc1)[15N]1[C@@H](CC)COC1=O", "Cl")),
    (rules._CLOSE[5, "primary"], ("[15NH2][C@H](C)[C@@H](CC)[18OH]", CDI),
     ("[15NH]1[C@H](C)[C@@H](CC)[18O]C1=O", IM, IM)),
    (rules._CLOSE[5, "secondary"], ("CN[C@@H]([2H])CO", CDI),
     ("CN1[C@@H]([2H])COC1=O", IM, IM)),
    (rules._CLOSE[6, "secondary"], ("O[C@H](C)C[C@@H](C)NCc1ccccc1", "[18O]=[13C](n1ccnc1)n1ccnc1"),
     ("O1[C@H](C)C[C@@H](C)N(Cc2ccccc2)[13C]1=[18O]", IM, IM)),
])
def test_exact_round_trip(name, inputs, products):
    assert _forward(name, inputs) == {tuple(sorted(map(Chem.CanonSmiles, products)))}
    assert _atoms(inputs) == _atoms(products)
    assert _run(FAMILIES[name][1], products[:1]) == {tuple(sorted(map(Chem.CanonSmiles, inputs)))}


@pytest.mark.parametrize("donor,acceptor", [
    ("CC(=O)Br", RING), ("COC(=O)Cl", RING), ("ClC(=O)Cl", RING),
    ("NCC(=O)Cl", RING), ("ClC(=O)CCC(=O)Cl", RING),
    ("CC(=O)Cl", "O=C1NCCCO1"), ("CC(=O)Cl", "O=C1NCCN1"),
    ("CC(=O)Cl", "O=C1N(C)CCO1"), ("CC(=O)Cl", "O=C1NC(CO)CO1"),
    ("CC(=O)Cl", "O=C1NC=CO1"), ("CC(=O)Cl", "CCOC(=O)N"),
])
def test_wrong_acyl_partners(donor, acceptor):
    assert not _forward(rules._ACYL, (donor, acceptor))


@pytest.mark.parametrize("feed", [
    "NCO", "NCCCCO", "NCCOC", "CN(C)CCO", "NCC(O)CO", "NCC(N)CO",
    "NCC(C)(C)O", "NC1CCCC1O", "NCC(O)Cl", "OCCNS(=O)(=O)C",
    "OCCNC(=O)C", "[NH3+]CCO", "OCCNc1ccccc1", "NCCO[2H]",
])
def test_unsupported_tether_or_competing_site(feed):
    for name in rules._CLOSE.values():
        assert not _forward(name, (feed, CDI))


@pytest.mark.parametrize("donor", [
    "O=C(Cl)Cl", "O=C(Cl)n1ccnc1", "O=C(n1ccnc1)n1ccnc1C", "O=C(n1ccnc1)n1cc[nH+]c1",
])
def test_requires_cdi(donor):
    assert not _forward(rules._CLOSE[5, "primary"], ("NCCO", donor))


def test_two_independent_carbonyl_sources_then_acylation():
    amino = "N[C@H](C)CO"
    labelled = "O=[13C](n1ccnc1)n1ccnc1"
    acid = "CCC(=O)O"
    stock = [amino, labelled, acid, "O=C(Cl)C(=O)Cl"]

    def plan(inputs, depth=3):
        return octk.plan_retrosynthesis(
            "CCC(=O)N1[C@H](C)CO[13C]1=O", inputs, final_reaction=rules._ACYL,
            stock_only=True, carbon_stock=True, strict_stereo=True, review_competition=True,
            first_match=True, max_steps=depth, max_nodes=30, forward_depth=1, show=False)

    steps = plan(stock)["steps"]
    assert set(steps.reaction) == {rules._CLOSE[5, "primary"], rules._ACYL,
                                   "carboxylic acid activation with oxalyl chloride"}
    last = steps.iloc[-1]
    assert set(last.depends_on) == {1, 2}
    assert Counter(feed for _, feed, _ in last.route_origins.values()) == {
        Chem.CanonSmiles(amino): 3, Chem.CanonSmiles(labelled): 1, Chem.CanonSmiles(acid): 3}
    assert not plan(stock, 2)["found"]
    assert not plan([amino, CDI, *stock[2:]])["found"]
    assert not plan([amino.replace("@", "@@"), *stock[1:]])["found"]
