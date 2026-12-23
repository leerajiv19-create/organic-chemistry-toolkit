import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._independent_review import _verify

NAME = "internal alkyne hydrobromination"


@pytest.mark.parametrize("start,count", [("CC#CC", 1), ("CC#CCCC", 2), ("CCC#CC(C)C", 2)])
def test_opposite_h_br_both_regioisomers(start, count):
    reference = kit.reaction_outcomes(start, NAME)
    major = set(reference["major_outcomes"])
    assert len(major) == count and len(reference["outcomes"]) == 2 * count
    assert set(kit.reaction_outcomes(start, NAME, major_only=True)["outcomes"]) == major
    for drawing in Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(start), 5, randomSeed=81):
        report = kit.predict_reaction(drawing, "HBr", enumerate_faces=True)
        assert set(report["favored_groups"]) == major
        assert set(report["minor_groups"]) == set(reference["outcomes"]) - major
        for group in reference["outcomes"]:
            product = Chem.MolFromSmiles(group[0])
            bond, = [b for b in product.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE]
            assert bond.GetStereo() == (Chem.BondStereo.STEREOZ if group in major else Chem.BondStereo.STEREOE)
        assert all(a["mechanism"] == a["stereo"] == a["net_balance"] == "pass"
                   for a in report["audit"]["independent"])
    steps = kit.generate_mechanism(start, "HBr", enumerate_faces=True, show=False)["steps"]
    assert len(steps) == 4 * count and steps.independent_electrons.eq("pass").all()
    assert steps.verified.all() and steps.charge.eq(0).all()


@pytest.mark.parametrize("start", ["C[C@H](CC)CC#CC", "C[C@@H](CC)CC#CC"])
def test_remote_configuration_and_wrong_geometry(start):
    mol = Chem.MolFromSmiles(start)
    (_, hand), = Chem.FindMolChiralCenters(mol)
    report = kit.predict_reaction(start, "HBr", enumerate_faces=True)
    for group in report["candidates"].products:
        (_, actual), = Chem.FindMolChiralCenters(Chem.MolFromSmiles(group[0]))
        assert actual == hand
    first = report["candidates"].iloc[0]
    opposite, = [row.products for row in report["candidates"].itertuples()
                 if row.sites == first.sites and row.products != first.products]
    report["candidates"].at[0, "products"] = opposite
    assert _verify(report, [mol])[0]["stereo"] == "fail"


def test_no_unsupported_geometry_preference():
    assert not kit.reaction_outcomes("CC#CCCC", NAME, max_outcomes=2)["major_outcomes"]
    for start in ("CC#Cc1ccccc1", "CC#CC#CC", "CC#CCO"):
        assert not kit.reaction_outcomes(start, NAME)["major_outcomes"]
    for kwargs in ({"temperature": 70}, {"solvent": "water"}):
        assert not kit.predict_reaction("CC#CCCC", "HBr", enumerate_faces=True, **kwargs)["favored_groups"]
    default = kit.generate_mechanism("CC#CCCC", "HBr", show=False)
    assert len(default["steps"]) == 4 and default["candidates"]["rank"].eq("unranked").all()
    terminal = kit.generate_mechanism("C#CCC", "HBr", enumerate_faces=True, show=False)
    assert len(terminal["steps"]) == 2 and terminal["candidates"].products.tolist() == [("C=C(Br)CC",)]
