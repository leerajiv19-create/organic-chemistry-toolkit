"""Check scope, carbon loss, stereochemistry and exact-stock routing."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit


def atoms(*structures):
    return Counter(a.GetAtomicNum() for s in structures
                   for a in Chem.AddHs(Chem.MolFromSmiles(s)).GetAtoms())


@pytest.mark.parametrize("size", [5, 6])
def test_dieckmann_balances_and_donor_hydrogens(size):
    name = f"Dieckmann {size}-membered closure"
    start = "COC(=O)" + "C" * (size-1) + "C(=O)OC"
    (group,) = kit.reaction_outcomes(start, name)["outcomes"]
    assert atoms(start) == atoms(*group)
    assert "CO" in group
    ester, = set(group) - {"CO"}
    (end,) = kit.reaction_outcomes(ester, "cyclic beta-keto ester hydrolysis and decarboxylation")["outcomes"]
    assert atoms(ester, "O") == atoms(*end)
    assert set(end) == {"CO", "O=C=O", "O=C1" + "C"*(size-1) + "1"}
    for invalid in ["C" + start, start + "C",
                    "COC(=O)C(C)" + "C"*(size-3) + "C(C)C(=O)OC"]:
        assert not kit.reaction_outcomes(invalid, name)["outcomes"]


def test_protected_diester_spatial_retention_and_coproducts():
    start = "COC(=O)C[C@H]1COC(C)(C)OC[C@H]1CC(=O)OC"
    target = "O=C1C[C@H]2COC(C)(C)OC[C@H]2C1"
    def plan(stock):
        return kit.plan_retrosynthesis(target, [stock], max_steps=2, stock_only=True,
                                       forward_depth=0, carbon_stock=True, show=False)
    report = plan(start)
    assert report["found"]
    steps = report["steps"].iloc[:2]
    assert steps.coproducts.tolist() == [("CO",), ("CO", "O=C=O")]
    assert any("ketal" in note for note in steps.iloc[-1].cautions)
    assert not plan(start.replace("@H", "@@H", 1))["found"]
    assert not plan(start.replace("[C@H]", "C"))["found"]


def test_alkene_cleavage_retains_both_acid_ends():
    start = "C1=CC[C@H]2COC(C)(C)OC[C@H]2C1"
    acid = "OC(=O)C[C@H]1COC(C)(C)OC[C@H]1CC(=O)O"
    cuts = kit.retrosynthesis(acid, return_details=True)
    assert any(c["forward_reaction"] == "oxidative alkene cleavage" and
               c["precursors"] == (Chem.CanonSmiles(start),) and c["forward_status"] == "exact_match"
               for c in cuts)


def test_reformatsky_retains_donor_ester_and_lactone_retains_short_arm():
    start = "COC(=O)CCC(C)=O"
    for tail in ("C", "CC"):
        (adduct,), = kit.reaction_outcomes(start, "Reformatsky addition", "BrCC(=O)O" + tail)["outcomes"]
        (group,) = kit.reaction_outcomes(adduct, "gamma hydroxy ester cyclization")["outcomes"]
        assert set(group) == {"CO", Chem.CanonSmiles("CC1(CC(=O)O" + tail + ")CCC(=O)O1")}
        assert atoms(adduct) == atoms(*group)


@pytest.mark.parametrize("start,name,partner", [
    ("O=C(O)CCC(C)=O", "Reformatsky addition", "BrCC(=O)OC"),
    ("CC(=O)OC", "Reformatsky addition", "BrCC(=O)OC"),
    ("CC(C)=O", "Reformatsky addition", "BrCCC(=O)OC"),
    ("O=C1OCCCC1", "HWE enone formation", "CCOP(=O)(OCC)CC(C)=O"),
    ("CC(=O)C=C1OCCC1", "Grignard copper-catalyzed vinyl addition", "C=C[Mg]Br"),
    ("CC(=O)C=C1CCCCC1", "Grignard copper-catalyzed vinyl addition", "CC[Mg]Br"),
    ("C=CC(CC=C)CC(C)=O", "terminal alkene to keto aldehyde", None),
    ("O=[N+]([O-])c1ccccc1", "arene succinylation", "O=C1CCC(=O)O1"),
    ("c1ccncc1", "arene succinylation", "O=C1CCC(=O)O1"),
])
def test_unsupported_carbonyl_routes(start, name, partner):
    assert not kit.reaction_outcomes(start, name, partner)["outcomes"]


def test_succinylation_directing_effect_is_a_filter():
    args = ("COc1ccccc1", "arene succinylation", "O=C1CCC(=O)O1")
    assert len(kit.reaction_outcomes(*args)["outcomes"]) == 3
    assert set(kit.reaction_outcomes(*args, major_only=True)["outcomes"]) == {
        ("COc1ccc(C(=O)CCC(=O)O)cc1",), ("COc1ccccc1C(=O)CCC(=O)O",)}


@pytest.mark.parametrize("donor,acceptor,reaction,product", [
    ("CC[N+](=O)[O-]", "C=CC(=O)OCC", "nitroalkane Michael addition",
     "CC([N+](=O)[O-])CCC(=O)OCC"),
    ("CCOC(=O)CC(=O)OCC", "C=C[N+](=O)[O-]", "malonate Michael addition to nitroalkene",
     "CCOC(=O)C(CC[N+](=O)[O-])C(=O)OCC"),
    ("CCOC(=O)CC(=O)OCC", "C=CC#N", "malonate Michael addition to unsaturated nitrile",
     "CCOC(=O)C(CCC#N)C(=O)OCC"),
])
def test_michael_donor_and_acceptor_roles(donor, acceptor, reaction, product):
    assert kit.reaction_outcomes(donor, reaction, acceptor)["outcomes"] == [(Chem.CanonSmiles(product),)]
    assert atoms(donor, acceptor) == atoms(product)
    assert not kit.reaction_outcomes(acceptor, reaction, donor)["outcomes"]
    assert any(c["precursors"] == tuple(sorted(map(Chem.CanonSmiles, (donor, acceptor))))
               and c["forward_status"] == "exact_match"
               for c in kit.retrosynthesis(product, return_details=True))


def test_nitronate_needs_alpha_h_and_conjugated_acceptor():
    for donor, partner in [("CC(C)(C)[N+](=O)[O-]", "C=CC(C)=O"),
                           ("C[N+](=O)[O-]", "C=CCC(C)=O"),
                           ("C[N+](=O)[O-]", "C=CC(=O)N")]:
        assert not kit.reaction_outcomes(donor, "nitroalkane Michael addition", partner)["outcomes"]


def test_michael_adduct_requires_separate_carbon_loss():
    stock = ["CC(=O)CC(=O)OCC", "C=CC(C)=O"]
    target = "CC(=O)CCCC(C)=O"
    assert (target,) not in kit.reaction_outcomes(stock[0], "Michael addition", stock[1])["outcomes"]
    plan = kit.plan_retrosynthesis(target, stock, max_steps=2, stock_only=True, carbon_stock=True,
                                   forward_depth=0, show=False)
    first, second = plan["steps"].iloc[:2].itertuples()
    assert first.reaction == "Michael addition" and first.product == "CCOC(=O)C(CCC(C)=O)C(C)=O"
    assert second.product == target and second.coproducts == ("CCO", "O=C=O")
    assert atoms(first.product, "O") == atoms(second.product, *second.coproducts)
