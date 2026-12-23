"""Independent site, extent, stereochemistry and stock checks."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._independent_review import _verify


AMMONIA = "reductive amination with ammonia"
SINGLE = "sulfide to sulfoxide"
DOUBLE = "sulfide to sulfone"
FURTHER = "sulfoxide to sulfone"
DECARBOXYLATION = "thiophene-2-carboxylic acid protodecarboxylation"


def groups(*smiles):
    return {(Chem.CanonSmiles(s),) for s in smiles}


@pytest.mark.parametrize("reagent,products", [
    ("Jones", ("CSCCC(=O)O", "CS(=O)CCCO", "CS(=O)(=O)CCCO")),
    ("PCC", ("CSCCC=O", "CS(=O)CCCO")),
    ("mCPBA", ("CS(=O)CCCO", "CS(=O)(=O)CCCO")),
])
def test_alcohol_and_sulfur_oxidation_are_competing_sites(reagent, products):
    mol = Chem.MolFromSmiles("CSCCCO")
    for substrate in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        report = octk.predict_reaction(substrate, reagent)
        assert set(report["candidates"].products) == groups(*products)
        assert not report["favored_groups"] and not report["minor_groups"]
        assert report["status"] == "unranked"
        for row, audit in zip(report["candidates"].itertuples(), _verify(report, [substrate])):
            if row.template in (SINGLE, DOUBLE):
                assert audit["mechanism"] == audit["atoms"] == audit["skeleton"] == "pass"
                assert audit["atom_delta"] == {"O": 1 if row.template == SINGLE else 2}


def test_oxygen_count_is_not_evidence_of_selective_oxidation():
    result = octk.predict_reaction("CSCC=C", "mCPBA", product_formula="C4H8OS", enumerate_faces=True)
    assert set(result["candidates"].products) == groups(
        "CSC[C@H]1CO1", "CSC[C@@H]1CO1", "C[S@](=O)CC=C", "C[S@@](=O)CC=C")
    assert not result["favored_groups"]
    only = octk.predict_reaction("CSCC=C", "mCPBA", product_formula="C4H8O2S")
    assert set(only["candidates"].products) == groups("CS(=O)(=O)CC=C")
    assert only["status"] == "unranked" and not only["favored_groups"]
    assert not octk.predict_reaction("CSCCO", "PCC", solvent="water")["candidates"].shape[0]


def test_sulfur_review_rejects_right_formula_wrong_site():
    mol = Chem.MolFromSmiles("CSCC=C")
    report = octk.predict_reaction(mol, "mCPBA")
    frame = report["candidates"]
    i, = frame.index[frame.template == SINGLE]
    frame.at[i, "products"] = ("CSCC1CO1",)
    audit = _verify(report, [mol])[i]
    assert audit["atoms"] == "pass" and audit["mechanism"] == audit["status"] == "fail"


@pytest.mark.parametrize("other", ["CC(=O)SC", "CSSC", "CS", "c1ccsc1", "CS(=O)(=O)C", "CSC.C"])
def test_sulfide_scope(other):
    for reaction in (SINGLE, DOUBLE, FURTHER):
        assert not octk.reaction_outcomes(other, reaction)["outcomes"]


def test_sulfoxide_only_varies_new_center_and_symmetry_collapses():
    for tag in ("@", "@@", ""):
        before = f"C[C{tag}H](F)SC"
        result = octk.reaction_outcomes(before, SINGLE, enumerate_faces=True)
        assert set(result["product_outcomes"]) == groups(
            f"C[C{tag}H](F)[S@](=O)C", f"C[C{tag}H](F)[S@@](=O)C")
        assert sum(row["replay_only"] for row in result["ranked_outcomes"]) == 1
    symmetric = octk.reaction_outcomes("CSC", SINGLE, enumerate_faces=True)
    assert set(symmetric["product_outcomes"]) == groups("CS(C)=O")


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_sulfoxide_oxidation_preserves_label_and_exact_feed(tag):
    stock = f"C[S{tag}](=[18O])CC"
    target = "CS(=O)(=[18O])CC"
    compared = octk.reaction_outcomes(stock, FURTHER, enumerate_faces=True)
    assert set(compared["product_outcomes"]) == groups(
        "C[S@](=O)(=[18O])CC", "C[S@@](=O)(=[18O])CC")
    result = octk.plan_retrosynthesis(target, [stock], max_steps=1, carbon_stock=True, show=False)
    step, = result["steps"].itertuples()
    assert step.inputs == (Chem.CanonSmiles(stock),) and step.reaction == FURTHER
    assert step.forward_product == Chem.CanonSmiles(target) and len(step.route_origins) == 3


def test_route_review_lists_sulfur_competition():
    plan = octk.plan_retrosynthesis("CSCCC(=O)O", ["CSCCCO"], max_steps=1, carbon_stock=True,
                                    review_competition=True, show=False)
    assert "Thioether" in " ".join(plan["steps"].iloc[0].cautions)
    review, = plan["competition"].itertuples()
    assert set(review.condition_alternatives) == groups("CS(=O)CCCO", "CS(=O)(=O)CCCO")
    assert review.condition_review == "Jones: reproduced, unranked"


@pytest.mark.parametrize("source", [
    "O=C(O)c1ccsc1", "O=C(O)c1ccccc1", "O=C(O)c1ccco1", "COC(=O)c1cccs1",
    "O=C(O)c1ccc(C(=O)O)s1", "O=C(O)Cc1cccs1", "O=C(O)c1cccs1.CC",
])
def test_thiophene_decarboxylation_does_not_remove_an_arbitrary_acid(source):
    assert not octk.reaction_outcomes(source, DECARBOXYLATION)["outcomes"]


def test_thiophene_label_leaves_in_coformed_carbon_dioxide():
    acid = "O=[13C](O)c1ccc(C)s1"
    result = octk.reaction_outcomes(acid, DECARBOXYLATION, explain=True)
    row, = result["ranked_outcomes"]
    assert set(row["products"]) == {"Cc1cccs1", "O=[13C]=O"}
    refs = row["why"]["changes"]["product_origins"]
    assert refs[row["products"].index("O=[13C]=O")][1] == (0, 1)
    assert sorted(i for product in refs for _, i in product) == list(range(9))
    plan = octk.plan_retrosynthesis("Cc1cccs1", [acid], max_steps=1, carbon_stock=True, show=False)
    step, = plan["steps"].itertuples()
    assert step.coproducts == ("O=[13C]=O",) and step.alternatives == 0
    stock = Chem.MolFromSmiles(step.inputs[0])
    assert len(step.route_origins) == 5
    assert all(not stock.GetAtomWithIdx(v[2]).GetIsotope() for v in step.route_origins.values())


def test_oxidation_distinguishes_ring_sulfur_from_side_chain():
    result = octk.predict_reaction("CCSc1cccs1", "mCPBA")
    assert set(result["candidates"].products) == groups("CCS(=O)c1cccs1", "CCS(=O)(=O)c1cccs1")
    assert not result["favored_groups"]


@pytest.mark.parametrize("source,target", [
    ("[13CH2]=O", "[13CH3][15NH2]"), ("CC[13CH]=O", "CC[13CH2][15NH2]"),
    ("CC(=O)CC", "CC([15NH2])CC"), ("O=C1CCCCC1", "[15NH2]C1CCCCC1"),
])
def test_ammonia_identity_and_replay(source, target):
    opts = dict(max_steps=1, carbon_stock=True, forward_depth=0, show=False)
    result = octk.plan_retrosynthesis(target, [source, "[15NH3]"], **opts)
    step, = result["steps"].itertuples()
    assert step.reaction == AMMONIA and step.inputs == (Chem.CanonSmiles(source), "[15NH3]")
    assert step.forward_product == Chem.CanonSmiles(target)
    assert all(v[1] == Chem.CanonSmiles(source) for v in step.route_origins.values())
    assert not octk.plan_retrosynthesis(target, [source, "N"], **opts)["found"]


@pytest.mark.parametrize("source,partner", [
    ("CC(=O)O", "N"), ("CC(=O)N", "N"), ("CC(=O)OC", "N"), ("CC=O", "CN"),
    ("CC=O", "[NH4+]"), ("CC=O", "N.C"), ("CC=O", "NN"),
])
def test_requires_ammonia_and_free_carbonyl(source, partner):
    assert not octk.reaction_outcomes(source, AMMONIA, partner)["outcomes"]


@pytest.mark.parametrize("reaction,partner,group", [
    (AMMONIA, "N", "N"), ("reductive amination", "CN", "NC"),
    ("secondary amine reductive amination", "CNC", "N(C)C"),
])
def test_reductive_amination_compares_both_configurations(reaction, partner, group):
    result = octk.reaction_outcomes("C[C@H](F)C[13C](=O)CC", reaction, partner, enumerate_faces=True)
    assert set(result["product_outcomes"]) == groups(*(
        f"C[C@H](F)C[13C{tag}H]({group})CC" for tag in ("@", "@@")))
    assert not result["major_outcomes"]
