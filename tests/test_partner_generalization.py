"""Transfer named partners beyond the structures used to develop the profiles."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._exam_names import _from_name


@pytest.mark.parametrize("name,structure", [
    ("3-methylbutanal", "CC(C)CC=O"),
    ("2,2-dimethylpropanal", "CC(C)(C)C=O"),
    ("(2R)-2-methylbutanal", "O=C[C@H](C)CC"),
    ("(2S)-2-methylbutanal", "O=C[C@@H](C)CC"),
    ("4-methylpentan-2-one", "CC(=O)CC(C)C"),
    ("3-methyl-2-butanone", "CC(=O)C(C)C"),
    ("3-phenylpropanal", "O=CCCc1ccccc1"),
])
def test_locants_shared_by_drawing_and_carbon_transfer(name, structure):
    assert _from_name(name)[0] == Chem.CanonSmiles(structure)
    for donor in ("CC[Mg]Cl", "CC[Li]"):
        r = kit.generate_mechanism(donor, name + " then water", show=False, enumerate_faces=True)
        assert len(r["steps"]) == 4 and r["steps"].independent_electrons.eq("pass").all()


@pytest.mark.parametrize("name", ["1-methylpropanal", "2-methylbutan-2-one", "(R)-3-methylbutanal",
                                  "3-ethylpentanone", "2,2,2-trimethylpropanal", "3-hydroxybutanal"])
def test_ambiguous_or_protic_partner(name):
    with pytest.raises(ValueError):
        kit.predict_reaction("CC[Mg]Br", name + " then water")


@pytest.mark.parametrize("ring,chain", [("O=C1OC[C@H](C)C1", "C[C@@H](CO)CC"),
                                        # Swap the ring-closure and methyl neighbors in open SMILES.
                                        ("O=C1OCCC[C@@H]1C", "OCCC[C@H](C)C")])
def test_lactone_retains_both_partners(ring, chain):
    for hand, tag in (("R", "@"), ("S", "@@")):
        label = f"({hand})-1-phenylethylamine, heat"
        r = kit.predict_reaction(ring, label)
        assert r["favored_groups"] == [(Chem.CanonSmiles(chain + f"(=O)N[C{tag}H](C)c1ccccc1"),)]
        audit, = r["audit"]["independent"]
        assert audit["stereo"] == audit["net_balance"] == "pass"
        flow = kit.generate_mechanism(ring, label, show=False)
        assert len(flow["steps"]) == 3 and flow["steps"].independent_electrons.eq("pass").all()


@pytest.mark.parametrize("ring,solvent", [
    ("O=C1OCCC1", "water"), ("O=C1OC(C=O)CC1", ""), ("O=C1OCC(C2CO2)C1", ""),
    ("O=C1OC(C(=O)OC)CC1", ""), ("O=C1OCCCCCC1", ""), ("O=C1OCC(N)C1", ""),
])
def test_lactone_competition(ring, solvent):
    assert kit.predict_reaction(ring, "amine, heat (lactone)", solvent, second="CN")["candidates"].empty


def test_named_stabilized_ylide():
    reagent = "ethyl 2-(triphenylphosphoranylidene)acetate"
    substrate = "COc1ccc(C=O)cc1"
    r = kit.predict_reaction(substrate, reagent)
    assert r["favored_groups"] == [(Chem.CanonSmiles("CCOC(=O)/C=C/c1ccc(OC)cc1"),)]
    assert len(r["candidates"]) == 2
    for other in ("O=Cc1ccc(C=O)cc1", "Oc1ccc(C=O)cc1", "CC(=O)c1ccc(C=O)cc1"):
        assert kit.predict_reaction(other, reagent)["candidates"].empty


def test_complete_acetal_hydrolysis_after_transfer():
    reagent = "butanal then H3O+ (complete hydrolysis)"
    donor = "Br[Mg]CCCCCC1OCCO1"
    r = kit.predict_reaction(donor, reagent, enumerate_faces=True)
    assert set(r["favored_groups"]) == {
        (Chem.CanonSmiles(f"CCC[C{tag}H](O)CCCCCC=O"), "OCCO") for tag in ("@", "@@")}
    assert all(a["net_balance"] == "pass" for a in r["audit"]["independent"])
    assert kit.predict_reaction(donor, reagent, "water")["candidates"].empty
    assert not kit.predict_reaction("Br[Mg]CCCC1OCCO1", reagent)["favored_groups"]
    with pytest.raises(ValueError):
        kit.predict_reaction(donor, "butanal then water (complete hydrolysis)")
