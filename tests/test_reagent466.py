"""Transfer across structures, complete conditions and named donor identities."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import predict_reaction


@pytest.mark.parametrize("label,partner,product,base,salt", [
    ("pyridine, benzyl alcohol", "OCc1ccccc1", "CCC(=O)OCc1ccccc1", "n1ccccc1", "c1cc[nH+]cc1"),
    ("aniline, Et3N", "Nc1ccccc1", "CCC(=O)Nc1ccccc1", "CCN(CC)CC", "CC[NH+](CC)CC"),
    ("EtSH in pyridine", "CCS", "CCC(=O)SCC", "n1ccccc1", "c1cc[nH+]cc1"),
    ("excess morpholine", "O1CCNCC1", "CCC(=O)N1CCOCC1", "O1CCNCC1", "O1CC[NH2+]CC1"),
    ("morpholine, Et3N", "O1CCNCC1", "CCC(=O)N1CCOCC1", "CCN(CC)CC", "CC[NH+](CC)CC"),
    ("isopropanol, DIPEA", "CC(O)C", "CCC(=O)OC(C)C", "CCN(C(C)C)C(C)C", "CC[NH+](C(C)C)C(C)C"),
])
def test_free_donor_and_acid_capture(label, partner, product, base, salt):
    r = predict_reaction("CCC(=O)Cl", label)
    assert Chem.CanonSmiles(r["resolved_partner"]) == Chem.CanonSmiles(partner)
    row, = r["candidates"].itertuples()
    assert row.products == (Chem.CanonSmiles(product),)
    assert Chem.CanonSmiles(row.changes["net_inputs"]) == Chem.CanonSmiles(base)
    assert set(row.changes["coproducts"]) == {Chem.CanonSmiles(salt), "[Cl-]"}
    assert not r["favored_groups"]
    assert r["reactivity"]["printed"] == label


def test_exact_partner_and_remote_stereo():
    r = predict_reaction("F[C@H](C)CCC(=O)Cl", "acyl chloride + nucleophile / pyridine",
                         second="N[C@@H](C)CC")
    assert r["candidates"].products.tolist() == [(Chem.CanonSmiles("F[C@H](C)CCC(=O)N[C@@H](C)CC"),)]
    with pytest.raises(ValueError, match="Conflicting"):
        predict_reaction("CC(=O)Cl", "methylamine, Et3N", second="[13CH3]N")
    with pytest.raises(ValueError, match="Conflicting"):
        predict_reaction("CC(=O)Cl", "MeOH in pyridine", solvent="water")


@pytest.mark.parametrize("substrate,label,product", [
    ("CC(C)CO", "PDC, dichloromethane", "CC(C)C=O"),
    ("CC(O)CCC", "NMO, TPAP", "CC(=O)CCC"),
    ("COCCC=O", "potassium borohydride in methanol", "COCCCO"),
    ("CC[13CH]=[18O]", "KBH4", "CC[13CH2][18OH]"),
    ("ICCC[C@H](F)CC", "NaSAc, DMSO", "CC(=O)SCCC[C@H](F)CC"),
    ("CCCBr", "AcSK, acetone", "CC(=O)SCCC"),
    ("CC#CCC", "Li, NH3(l)", "C/C=C/CC"),
    ("C=CCCCC", "Sia2BH, THF then alkaline peroxide", "CCCCCCO"),
    ("C=C(C)CC", "mercuric acetate, water then sodium borohydride", "CC(C)(O)CC"),
    ("C[C@H](O)CC", "mesyl chloride, triethylamine", "C[C@H](OS(C)(=O)=O)CC"),
    ("C[C@H](O)CC", "CBr4, Ph3P", "C[C@@H](Br)CC"),
    ("CC[C@H](O)C", "PPh3/CCl4", "CC[C@@H](Cl)C"),
    ("FCCC[C@@H](O)C", "SOCl2/pyridine", "FCCC[C@H](Cl)C"),
])
def test_single_event_net_endpoints(substrate, label, product):
    for s in Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(substrate), 2, randomSeed=129):
        r = predict_reaction(s, label)
        assert r["candidates"].products.tolist() == [(Chem.CanonSmiles(product),)]
        assert not r["favored_groups"] and not r["minor_groups"]


def test_faces_are_not_ranked():
    r = predict_reaction("CCC(=O)C", "KBH4", enumerate_faces=True)
    assert set(r["candidates"].products) == {("CC[C@@H](C)O",), ("CC[C@H](C)O",)}
    assert not r["favored_groups"]


@pytest.mark.parametrize("label", [
    "MeOH then pyridine", "pyridine, ethanol, methylamine", "TPAP then NMO",
    "NaBH4 then Hg(OAc)2, water", "H2O2, NaOH then disiamylborane",
    "PPh3 then CBr4", "KSAc, DMF, DMSO", "morpholine, Et3N, HCl",
])
def test_reject_incompatible_order_or_components(label):
    with pytest.raises(ValueError):
        predict_reaction("CC(=O)Cl", label)


@pytest.mark.parametrize("s,label,solvent", [
    ("CC(=O)Cl", "ethanol, Et3N", "water"), ("OCCC(=O)Cl", "MeOH, pyridine", ""),
    ("CC(=O)Cl", "morpholine", "water"), ("ClC(=O)CCC(=O)Cl", "diethylamine, Et3N", ""),
    ("CCCCC=O", "KBH4", "acetic acid"), ("CCOC(=O)C", "KBH4", ""),
    ("CC(C)(O)C", "PPh3/CBr4", ""), ("CCCO", "PDC", "DMF"), ("CCCO", "PPh3/CCl4", "water"),
    ("CC(C)(C)CBr", "KSAc", ""), ("CC#C", "Li/NH3", ""), ("CC(O)CO", "TPAP/NMO", ""),
])
def test_scope_guards(s, label, solvent):
    assert predict_reaction(s, label, solvent=solvent)["candidates"].empty
