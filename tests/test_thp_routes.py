"""Exact DHP identity, atom provenance and stereo in the THP route rules."""

import pytest
from rdkit import Chem
from rdkit.Chem import rdChemReactions
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers

from organic_chemistry_toolkit._thp_routes import _families, _restrictions, _STEPS
from organic_chemistry_toolkit.planning import _local_configurations


PROTECT, RELEASE = _STEPS
RULES = {name: (forward, reverse) for name, forward, reverse, *_ in _families()}
DHP = "O1C=CCCC1"


def run(name, *inputs, reverse=False):
    mols = tuple(Chem.MolFromSmiles(s) for s in inputs)
    if not reverse and any(m.HasSubstructMatch(Chem.MolFromSmarts(query))
                           for m in mols for query in _restrictions()[name].values()):
        return ()
    reaction = rdChemReactions.ReactionFromSmarts(RULES[name][int(reverse)])
    groups = reaction.RunReactants(mols)
    for group in groups:
        for mol in group:
            Chem.SanitizeMol(mol)
            Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return groups


def strings(group):
    return tuple(Chem.MolToSmiles(m) for m in group)


def test_thp_traces_both_feeds_and_hydrolysis_fragments():
    feeds = ("[13CH3]C[18OH]", "[17O]1[13CH]=CCCC1")
    ((ether,),) = run(PROTECT, *feeds)
    assert Chem.MolToSmiles(ether) == Chem.CanonSmiles("[13CH3]C[18O][13CH]1CCCC[17O]1")
    assert sorted((a.GetIntProp("react_idx"), a.GetIntProp("react_atom_idx"))
                  for a in ether.GetAtoms()) == [
        (i, j) for i, s in enumerate(feeds) for j in range(Chem.MolFromSmiles(s).GetNumAtoms())
    ]
    product = Chem.MolToSmiles(ether)
    (cut,) = run(PROTECT, product, reverse=True)
    assert strings(cut) == tuple(map(Chem.CanonSmiles, feeds))
    (fragments,) = run(RELEASE, product)
    assert strings(fragments) == (Chem.CanonSmiles(feeds[0]), Chem.CanonSmiles("O=[13CH]CCCC[17OH]"))
    assert sorted(a.GetIntProp("react_atom_idx") for m in fragments for a in m.GetAtoms()
                  if a.GetAtomicNum() == 6) == [
        a.GetIdx() for a in Chem.MolFromSmiles(product).GetAtoms() if a.GetAtomicNum() == 6
    ]


@pytest.mark.parametrize("start", [
    "C[C@H](O)C[C@@H](F)Cl", "C[C@@H](O)C[C@H](F)Cl",
    "OC1CCCCC1", "OCC/C=C/Cl", "OCc1ccccc1", "OCC#C", "CO",
])
def test_thp_retention_and_unranked_acetal(start):
    expected = Chem.CanonSmiles(start.replace("O", "O(C2CCCCO2)"))
    reversed_order = Chem.MolToSmiles(Chem.MolFromSmiles(start), canonical=False,
                                     rootedAtAtom=Chem.MolFromSmiles(start).GetNumAtoms() - 1)
    for alcohol in (start, reversed_order):
        ((ether,),) = run(PROTECT, alcohol, "C1=COCCC1")
        assert Chem.MolToSmiles(ether) == expected
        (proposal,) = run(RELEASE, alcohol, reverse=True)
        assert strings(proposal) == (expected,)
        faces = {Chem.MolToSmiles(m) for m in EnumerateStereoisomers(ether)}
        assert faces == {Chem.CanonSmiles(start.replace("O", f"O([C{tag}H]2CCCCO2)"))
                         for tag in ("@", "@@")}
        for face in faces:
            (group,) = run(RELEASE, face)
            assert strings(group) == (Chem.CanonSmiles(start), "O=CCCCCO")


def test_unspecified_alcohol_stays_unspecified():
    ((ether,),) = run(PROTECT, "CC(O)CC", DHP)
    assert Chem.MolToSmiles(ether) == Chem.CanonSmiles("CC(OC1CCCCO1)CC")
    variants = [m for m, in _local_configurations(ether)]
    assert {Chem.MolToSmiles(m) for m in variants if not m.HasProp("_localWitness")} == {
        Chem.CanonSmiles(f"CC(O[C{tag}H]1CCCCO1)CC") for tag in ("@", "@@")
    }
    assert [m for m in variants if m.HasProp("_localWitness")] == [ether]


@pytest.mark.parametrize("donor", [
    "O1CCCCC1", "O1CC=CCC1", "O1C=CCC1", "O1C=CC(C)CC1", "O1C(C)=CCCC1", "CCOC=C",
])
def test_only_unsubstituted_six_membered_enol_ether(donor):
    assert not run(PROTECT, "CCO", donor)


@pytest.mark.parametrize("substrate", [
    "Oc1ccccc1", "CC(=O)O", "C=CO", "CC(C)(C)O", "COC(O)C", "CC[O-]", "CCO[2H]",
    "OCCO", "NCCO", "SCCO", "OCC1CO1", "OCCOC1CCCCO1", "OCCO[Si](C)(C)C", "OCCOC=C",
])
def test_thp_competition_and_non_alcohol_controls(substrate):
    assert not run(PROTECT, substrate, DHP)


@pytest.mark.parametrize("substrate", [
    "CCOC1CCCO1", "CCOC1CCCCC1", "CCOC1CCOCC1", "CCOC1CCC(C)CO1",
    "CCOC1(C)CCCCO1", "CCOC1C=CCCO1", "CCOC1CCCC[NH]1", "COC(OC)CCOC1CCCCO1",
    "O1CCCCC1OCCOC2CCCCO2", "C=COCCOC1CCCCO1", "CC(=O)OC1CCCCO1",
])
def test_thp_cleavage_requires_one_matching_ether(substrate):
    assert not run(RELEASE, substrate)
