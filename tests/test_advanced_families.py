import pytest
from rdkit import Chem

from organic_chemistry_toolkit import reaction_outcomes, retrosynthesis


UREA = "aryl alkyl urea formation"
THIOUREA = "aryl alkyl thiourea formation"
SULFIDE = "diaryl sulfide coupling"


def check_pair(name, inputs, target):
    report = reaction_outcomes(inputs[0], name, *inputs[1:], explain=True)
    assert not report["invalid_outcomes"] and not report["major_outcomes"]
    assert report["outcomes"] == [(Chem.CanonSmiles(target),)]
    stock = tuple(sorted(map(Chem.CanonSmiles, inputs)))
    assert any(
        row["forward_reaction"] == name and row["forward_status"] == "exact_match"
        and row["precursors"] == stock
        for row in retrosynthesis(target, return_details=True)
    )
    return report["ranked_outcomes"][0]["why"]["changes"]["product_origins"][0]


@pytest.mark.parametrize("group,tail", [("Cbz", "Cc1ccccc1"), ("Fmoc", "CC1c2ccccc2-c2ccccc21")])
def test_primary_alcohol_round_trip(group, tail):
    alcohol = "C[C@H](F)CO"
    masked = alcohol + "C(=O)O" + tail
    check_pair(group + " alcohol protection", (alcohol,), masked)
    check_pair(group + " alcohol deprotection", (masked,), alcohol)


@pytest.mark.parametrize("name,inputs,target", [
    (UREA, ("O=C=Nc1ccc(F)cc1", "C[C@H](N)CC"), "C[C@H](NC(=O)Nc1ccc(F)cc1)CC"),
    (THIOUREA, ("S=C=Nc1ccccc1", "C/C=C/CN"), "C/C=C/CNC(=S)Nc1ccccc1"),
    (SULFIDE, ("C[C@H](F)c1ccc(Br)cc1", "Sc1ccc(C#N)cc1"), "C[C@H](F)c1ccc(Sc2ccc(C#N)cc2)cc1"),
])
def test_both_partners_accounted_for(name, inputs, target):
    origins = check_pair(name, inputs, target)
    atoms = [Chem.MolFromSmiles(s).GetNumAtoms() for s in inputs]
    if name == SULFIDE:
        atoms[0] -= 1  # bromide leaves
    assert all(origin is not None for origin in origins)
    assert [sum(slot == i for slot, _ in origins) for i in (0, 1)] == atoms


@pytest.mark.parametrize("name,inputs", [
    ("Cbz alcohol protection", ("CC(C)O",)),
    ("Fmoc alcohol protection", ("Oc1ccccc1",)),
    ("Cbz alcohol deprotection", ("CCOC(=O)OCc1ccc(C)cc1",)),
    ("Fmoc alcohol deprotection", ("CCNC(=O)OCC1c2ccccc2-c2ccccc21",)),
    (UREA, ("CCN=C=O", "CCN")),
    (UREA, ("O=C=Nc1ccccc1", "CC(N)=O")),
    (UREA, ("O=C=Nc1ccccc1", "CC[NH3+]")),
    (THIOUREA, ("S=C=Nc1ccccc1", "CNC")),
    (THIOUREA, ("N#CSc1ccccc1", "CCN")),
    (SULFIDE, ("BrCc1ccccc1", "Sc1ccccc1")),
    (SULFIDE, ("Brc1ccccc1", "CCS")),
])
def test_outside_local_scope(name, inputs):
    report = reaction_outcomes(inputs[0], name, *inputs[1:])
    assert not report["outcomes"] and not report["invalid_outcomes"]


@pytest.mark.parametrize("name,inputs", [
    ("Cbz alcohol protection", ("NCCO",)),
    ("Fmoc alcohol protection", ("OCCCO",)),
    ("Cbz alcohol deprotection", ("C=CCCOC(=O)OCc1ccccc1",)),
    ("Cbz alcohol deprotection", ("O=C(OCc1ccccc1)NCCOC(=O)OCc1ccccc1",)),
    ("Fmoc alcohol deprotection", ("C=CC(=O)OCCOC(=O)OCC1c2ccccc2-c2ccccc21",)),
    ("Fmoc alcohol deprotection", ("O=C(OCC1c2ccccc2-c2ccccc21)NCCOC(=O)OCC1c2ccccc2-c2ccccc21",)),
    (UREA, ("O=C=Nc1ccc(N=C=O)cc1", "CCN")),
    (THIOUREA, ("S=C=Nc1ccccc1", "NCCN")),
    (SULFIDE, ("Brc1ccc(I)cc1", "Sc1ccccc1")),
    (SULFIDE, ("Brc1ccccc1", "Sc1ccc(S)cc1")),
])
def test_incompatibility_blocks_replay(name, inputs):
    report = reaction_outcomes(inputs[0], name, *inputs[1:], explain=True)
    assert report["blocked"] and report["blocked_reasons"] and not report["outcomes"]


@pytest.mark.parametrize("name,target", [
    (UREA, "O=C1NCCN1c1ccccc1"),
    (THIOUREA, "CCNC(=S)NCC"),
    (SULFIDE, "c1ccc2c(c1)Sc1ccccc1-2"),
    ("Fmoc alcohol protection", "CCOC(=O)OCC1c2ccc(F)cc2-c2ccccc21"),
])
def test_no_unrelated_cut(name, target):
    assert all(row["forward_reaction"] != name for row in retrosynthesis(target, return_details=True))
