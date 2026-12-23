"""Net N-arylation endpoints, competing sites and exact inverse replay."""

import pytest
from rdkit import Chem
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _azole_substitution as routes


def _canonical(*inputs):
    return tuple(Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in inputs)


def _run(rule, *inputs):
    reaction = ReactionFromSmarts(rule)
    assert reaction.Validate() == (0, 0)
    for row in reaction.RunReactants(tuple(map(Chem.MolFromSmiles, inputs))):
        for mol in row:
            Chem.SanitizeMol(mol)
            assert not any(a.GetNumRadicalElectrons() for a in mol.GetAtoms())
        yield tuple(map(Chem.MolToSmiles, row))


def _products(*inputs):
    mols = tuple(map(Chem.MolFromSmiles, inputs))
    blocked = routes._restrictions()
    return {row for name, forward, *_ in routes._families()
            if not any(m.HasSubstructMatch(Chem.MolFromSmarts(pattern))
                       for pattern in blocked[name].values() for m in mols)
            for row in _run(forward, *inputs)}


def _reverse(target):
    return {pair for _, _, rule, *_ in routes._families() for pair in _run(rule, target)}


def test_examples_replay_in_both_directions():
    assert tuple(row[0] for row in routes._families()) == routes._STEPS
    assert set(routes._restrictions()) == set(routes._STEPS)
    for _, forward, reverse, _, inputs, expected in routes._families():
        assert set(_run(forward, *inputs)) == {_canonical(*expected)}
        assert set(_run(reverse, expected[0])) == {_canonical(*inputs)}
        assert _products(*inputs) == {_canonical(*expected)}


def test_pyrrole_retains_remote_stereo_and_halide_isotope_goes_to_hx():
    donor = "C[C@H](F)c1ccc[15nH]1"
    target = "C[C@H](F)c1ccc[15n]1-[13c]1ncccn1"
    assert _products("[81Br][13c]1ncccn1", donor) == {_canonical(target, "[81BrH]")}
    assert _reverse(target) == {
        _canonical(x + "[13c]1ncccn1", donor) for x in ("F", "Cl", "Br")}


@pytest.mark.parametrize("donor,residues", [
    ("[15nH]1nc(C)cc1", ("[15n]2nc(C)cc2", "n2[15n]ccc2C")),
    ("[15nH]1cnc(C)c1", ("[15n]2cnc(C)c2", "n2c[15n]cc2C")),
    ("[15nH]1nnc(C)c1", ("[15n]2nnc(C)c2", "n2[15n]cc(C)n2", "n2n[15n]cc2C")),
])
def test_all_n_orientations_keep_original_labels_and_recover_drawn_nh(donor, residues):
    inputs = ("N#Cc1ccc(F)cc1", donor)
    products = _products(*inputs)
    assert products == {_canonical(f"N#Cc1ccc(-{ring})cc1", "F") for ring in residues}
    for target, _ in products:
        assert _canonical(*inputs) in _reverse(target)
        for pair in _reverse(target):
            assert target in {row[0] for row in _products(*pair)}


def test_competing_ipso_sites_and_meta_azine_with_direct_nitro_activation():
    donor = "c1cc[nH]c1"
    assert _products("Clc1cc(Br)ccn1", donor) == {
        _canonical("n1(-c2cc(Br)ccn2)cccc1", "Cl"),
        _canonical("Clc1cc(-n2cccc2)ccn1", "Br"),
    }
    assert _products("Fc1cnc([N+](=O)[O-])cc1", donor) == {
        _canonical("n1(-c2cnc([N+](=O)[O-])cc2)cccc1", "F")}
    assert _products("Brc1ccc(Cl)nc1", donor) == {
        _canonical("Brc1ccc(-n2cccc2)nc1", "Cl")}


def test_two_chlorides_cross_two_n_sites_with_complete_input_provenance():
    inputs = ("Clc1cc(Cl)ccn1", "[15nH]1nc(C)cc1")
    assert _products(*inputs) == {
        _canonical(pattern.format(ring), "Cl")
        for pattern in ("Clc1cc(-{})ccn1", "n1c(-{})cc(Cl)cc1")
        for ring in ("[15n]2nc(C)cc2", "n2[15n]ccc2C")}
    mols = tuple(map(Chem.MolFromSmiles, inputs))
    origins = sorted((i, a.GetIdx()) for i, mol in enumerate(mols) for a in mol.GetAtoms())
    for _, forward, *_ in routes._families():
        for row in ReactionFromSmarts(forward).RunReactants(mols):
            assert sorted((a.GetIntProp("react_idx"), a.GetIntProp("react_atom_idx"))
                          for mol in row for a in mol.GetAtoms()) == origins


@pytest.mark.parametrize("substrate", [
    "Fc1ccccc1", "Clc1cccnc1", "Brc1cc(C#N)ccc1", "Fc1ccc(CC#N)cc1",
    "Fc1ccc(-c2ccc(C#N)cc2)cc1", "Brc1cc[nH]c1", "Clc1ccnc(C(=O)Cl)c1",
    "Clc1ccnc(CBr)c1", "Clc1ccnc(S)c1",
])
def test_unactivated_or_competing_electrophile(substrate):
    assert not _products(substrate, "c1cc[nH]c1")


@pytest.mark.parametrize("donor", [
    "Cn1cccc1", "c1ccncc1", "c1cc[n-]c1", "c1ccoc1", "c1ccc2[nH]ccc2c1",
    "Nc1cc[nH]c1", "Oc1cc[nH]c1", "c1cc[nH]c1-c1cc[nH]c1", "BrCCc1cc[nH]c1",
    "C[n+]1cc[nH]c1", "Fc1ccnc(-c2cc[nH]c2)c1",
])
def test_unsupported_or_competing_donor(donor):
    assert not _products("Clc1ccncc1", donor)


@pytest.mark.parametrize("name,_,inverse,conditions,feeds,products", list(routes._families()),
                         ids=routes._STEPS)
def test_autonomous_reverse_only_exact_stock(name, _, inverse, conditions, feeds, products):
    result = octk.plan_retrosynthesis(products[0], feeds, forward_depth=0, max_steps=1,
                                      stock_only=True, carbon_stock=True, final_reaction=name,
                                      first_match=True, show=False)
    step, = result["steps"].itertuples()
    assert step.check == "exact_match" and step.coproducts == (products[1],)
    assert {v[1] for v in step.route_origins.values()} == set(_canonical(*feeds))


def test_inverse_requires_activation_and_exocyclic_n_link():
    for target in ("c1ccc(-n2cccc2)cc1", "n1ccc(-c2cc[nH]c2)cc1", "n1ccc(NC)cc1"):
        assert not _reverse(target)
