import pytest
from rdkit import Chem

from organic_chemistry_toolkit import plan_retrosynthesis, predict_reaction, reaction_outcomes


CN_ALKYL = "alkyl halide cyanation with cyanide ion"
CN_ARYL = "aryl halide cyanation with cyanide ion"
CN_ACTIVATION = "HCN deprotonation"
IMINE = "imine formation with ammonia"
STRECKER = "Strecker addition to an NH imine"
CYANOHYDRIN = "cyanohydrin formation with HCN"


@pytest.mark.parametrize("tag", ["@", "@@", ""])
def test_hcn_source_and_two_nitrogen_origins(tag):
    chain = f"C[C{tag}H](F)C"
    aldehyde = chain + "[13CH]=[18O]"
    imine = Chem.CanonSmiles(chain + "[13CH]=[15NH]")
    formed, = reaction_outcomes(aldehyde, IMINE, "[15NH3]")["outcomes"]
    assert set(formed) == {imine, "[18OH2]"}
    for start, reaction, substituent in (
        (imine, STRECKER, "[15NH2]"), (aldehyde, CYANOHYDRIN, "[18OH]"),
    ):
        report = reaction_outcomes(start, reaction, "[13CH]#N", enumerate_faces=True, explain=True)
        assert not report["major_outcomes"]
        assert set(report["product_outcomes"]) == {
            (Chem.CanonSmiles(chain + f"[13C{face}H]({substituent})[13C]#N"),)
            for face in ("@", "@@")
        }
        for row in report["ranked_outcomes"]:
            refs, = row["why"]["changes"]["product_origins"]
            mol = Chem.MolFromSmiles(row["products"][0])
            carbon, nitrogen = mol.GetSubstructMatch(Chem.MolFromSmarts("C#N"))
            assert refs[carbon] == (1, 0) and refs[nitrogen] == (1, 1)


@pytest.mark.parametrize("reaction,start", [(CYANOHYDRIN, "CC=O"), (STRECKER, "CC=N")])
@pytest.mark.parametrize("wrong", ["CC#N", "[C-]#N", "C#N.C", "C[N+]#[C-]"])
def test_net_hcn_step_requires_explicit_neutral_donor(reaction, start, wrong):
    assert not reaction_outcomes(start, reaction, wrong)["outcomes"]


@pytest.mark.parametrize("source", ["CC(=O)C#N", "CC(=O)O", "CC(=O)N", "CC(=O)Cl"])
def test_acyl_substitution_is_not_simple_imine_formation(source):
    assert not reaction_outcomes(source, IMINE, "N")["outcomes"]
    assert not reaction_outcomes(source, CYANOHYDRIN, "C#N")["outcomes"]


def test_strecker_trace_requires_both_donors_and_two_operations():
    def plan(stock, steps=2):
        return plan_retrosynthesis("CC([15NH2])[13C]#N", stock, max_steps=steps, forward_depth=0,
                                   carbon_stock=True, stock_only=True, show=False)

    stock = ["CC=O", "[15NH3]", "[13CH]#N"]
    assert not plan(stock, 1)["found"]
    assert not plan(["CC=O", "N", "[13CH]#N"])["found"]
    assert not plan(["CC=O", "[15NH3]", "C#N"])["found"]
    first, second = plan(stock)["steps"].itertuples()
    assert first.reaction == IMINE and first.coproducts == ("O",)
    assert second.reaction == STRECKER
    assert sorted(v[1] for v in second.route_origins.values()) == ["CC=O", "CC=O", "[13CH]#N"]


@pytest.mark.parametrize("substrate,product,reaction", [
    ("CCCCl", "CCC[13C]#[15N]", CN_ALKYL),
    ("C[C@H](Br)CC", "C[C@@H]([13C]#[15N])CC", CN_ALKYL),
    ("Ic1ccc(F)cc1", "Fc1ccc([13C]#[15N])cc1", CN_ARYL),
])
def test_cyanation_requires_actual_donor_and_activation_budget(substrate, product, reaction):
    def search(donor, steps, exclude=()):
        return plan_retrosynthesis(product, [substrate, donor], max_steps=steps, forward_depth=0,
                                   max_nodes=30, exclude=list(exclude), stock_only=True,
                                   carbon_stock=True, strict_stereo=True, show=False)

    acid = "[13CH]#[15N]"
    ion = "[13C-]#[15N]"
    assert not reaction_outcomes(substrate, reaction, acid)["outcomes"]
    assert not search(acid, 1)["found"]
    assert not search(acid, 2, [CN_ACTIVATION])["found"]
    assert not search("C#[15N]", 2)["found"]
    assert not search("[13CH]#N", 2)["found"]
    for donor in (acid, ion, "[Na+]." + ion, ion + ".[K+]"):
        steps = search(donor, 2 if donor == acid else 1)["steps"]
        assert steps.reaction.tolist() == ([CN_ACTIVATION, reaction] if donor == acid else [reaction])
        last = steps.iloc[-1]
        assert last.forward_product == Chem.CanonSmiles(product)
        carbon, = [a.GetIdx() for a in Chem.MolFromSmiles(last.forward_product).GetAtoms()
                   if a.GetIsotope() == 13]
        kind, source, index = last.route_origins[carbon]
        assert (kind, source) == ("starting material", Chem.CanonSmiles(donor))
        assert Chem.MolFromSmiles(source).GetAtomWithIdx(index).GetIsotope() == 13


@pytest.mark.parametrize("bad", ["CC#N", "[C-]#N.O", "[C-]#N.[Li+]", "[Na+].[C-]#N.C", "N#CC#N"])
def test_cyanation_rejects_bound_or_mixed_donor(bad):
    assert not reaction_outcomes(bad, CN_ACTIVATION)["outcomes"]
    assert not reaction_outcomes("CCBr", CN_ALKYL, bad)["outcomes"]
    assert not reaction_outcomes("Brc1ccccc1", CN_ARYL, bad)["outcomes"]


@pytest.mark.parametrize("substrate", ["CC(C)(C)Br", "CC(C)(C)CBr", "BrC1CC1", "C=CBr", "Brc1ccccc1"])
def test_cyanide_ion_does_not_bypass_displacement_scope(substrate):
    assert not reaction_outcomes(substrate, CN_ALKYL, "[C-]#N")["outcomes"]


def test_cyanide_inverts_local_geometry_even_when_cip_label_stays_the_same():
    for before, after in (("@", "@@"), ("@@", "@"), ("", "")):
        start = Chem.MolFromSmiles(f"C[C{before}H](Br)[C@@H](F)C")
        expected = Chem.MolFromSmiles(f"C[C{after}H](C#N)[C@@H](F)C")
        assert [label for _, label in Chem.FindMolChiralCenters(start, includeUnassigned=True)] == [
            label for _, label in Chem.FindMolChiralCenters(expected, includeUnassigned=True)]
        for mol in (start, Chem.RenumberAtoms(start, list(reversed(range(start.GetNumAtoms()))))):
            report = reaction_outcomes(mol, CN_ALKYL, "[C-]#N", explain=True)
            assert report["outcomes"] == [(Chem.MolToSmiles(expected),)]
            assert not report["major_outcomes"]
    assert set(reaction_outcomes("BrCCCl", CN_ALKYL, "[C-]#N")["outcomes"]) == {
        ("N#CCCBr",), ("N#CCCCl",)}


@pytest.mark.parametrize("substrate,reaction,expected", [
    ("CC[13CH]=O", "aldehyde to nitrile", "CC[13C]#N"),
    ("CC[13C](=O)[15NH2]", "amide dehydration", "CC[13C]#[15N]"),
    ("CC[13CH]=[15N]O", "oxime dehydration", "CC[13C]#[15N]"),
])
def test_labelled_nitrile_dehydrations_clear_explicit_hydrogens(substrate, reaction, expected):
    result = reaction_outcomes(substrate, reaction)
    assert not result["invalid_outcomes"] and result["outcomes"] == [(Chem.CanonSmiles(expected),)]


@pytest.mark.parametrize("reaction,product", [
    ("nitrile hydrolysis", "CC[13C](=O)O"),
    ("nitrile partial hydrolysis", "CC[13C](=O)[15NH2]"),
    ("nitrile reduction", "CC[13CH2][15NH2]"),
    ("LiAlH4 nitrile reduction", "CC[13CH2][15NH2]"),
    ("borane nitrile reduction", "CC[13CH2][15NH2]"),
    ("DIBAL-H nitrile reduction", "CC[13CH]=O"),
])
def test_organic_nitrile_rules_distinguish_free_cyanide(reaction, product):
    for donor in ("[C-]#N", "[Na+].[C-]#N"):
        assert not reaction_outcomes(donor, reaction)["outcomes"]
    if "reduction" in reaction:
        assert not reaction_outcomes("C#N", reaction)["outcomes"]
    report = reaction_outcomes("CC[13C]#[15N]", reaction)
    assert report["outcomes"] == [(Chem.CanonSmiles(product),)]


@pytest.mark.parametrize("substrate,target,reaction", [
    ("CCC[13C]#N", "CCC[13CH]=O", "DIBAL-H nitrile reduction"),
    ("CCC[13C]#[15N]", "CCC[13CH2][15NH2]", "LiAlH4 nitrile reduction"),
    ("CCC[13C]#[15N]", "CCC[13C](=O)[15NH2]", "nitrile partial hydrolysis"),
])
def test_labelled_nitrile_reverse_search(substrate, target, reaction):
    result = plan_retrosynthesis(target, [substrate], max_steps=1,
                                forward_depth=0, carbon_stock=True, show=False)
    step, = result["steps"].itertuples()
    assert step.reaction == reaction and step.check == "exact_match"


@pytest.mark.parametrize("donor,alkyl", [("C=O", "C"), ("CC=O", "CC"), ("[13CH2]=O", "[13CH3]")])
def test_orthogonal_amine_masks_trace_real_carbonyl(donor, alkyl):
    start = "O=C(OCc1ccccc1)N1CC[C@H](NC(=O)OC(C)(C)C)C1"
    target = alkyl + "N1CC[C@H](N)C1"
    opts = dict(max_steps=3, max_nodes=40, forward_depth=1, top=1, stock_only=True,
                carbon_stock=True, strict_stereo=True, show=False)
    result = plan_retrosynthesis(target, [start, donor], **opts)
    steps = result["steps"]
    assert steps.reaction.tolist() == [
        "Cbz amine deprotection", "secondary amine reductive amination", "Boc deprotection"]
    assert steps.check.eq("exact_match").all()
    assert steps.iloc[-1].forward_product == Chem.CanonSmiles(target)
    origins = steps.iloc[-1].route_origins
    assert sorted(v[2] for v in origins.values() if v[1] == donor) == list(range(len(origins) - 4))
    assert sum(v[1] == Chem.CanonSmiles(start) for v in origins.values()) == 4
    assert not plan_retrosynthesis(target, [start, donor], protection=False, **opts)["found"]
    if donor == "[13CH2]=O":
        assert not plan_retrosynthesis(target, [start, "C=O"], **opts)["found"]
        assert not plan_retrosynthesis(target.replace("@", "@@"), [start, donor], **opts)["found"]


@pytest.mark.parametrize("source", [
    "C=CCNC(=O)OCc1ccccc1", "Brc1ccc(NC(=O)OCc2ccccc2)cc1",
    "CCNC(=O)OCc1ccc(C)cc1", "O=C(OCc1ccccc1)NCCNC(=O)OCc1ccccc1",
])
def test_cbz_release_does_not_assume_selective_hydrogenolysis(source):
    assert not reaction_outcomes(source, "Cbz amine deprotection")["outcomes"]


@pytest.mark.parametrize("depth", [0, 1, 2])
def test_explicit_carboxylation_traces_label_and_requires_real_halide(depth):
    target, gas = "CCC[13C](=O)O", "O=[13C]=O"
    opts = dict(max_steps=2, max_nodes=24, forward_depth=depth, carbon_stock=True,
                stock_only=True, reagents=["Mg/ether", "CO2/H3O+"], show=False)
    plan = plan_retrosynthesis(target, ["CCCCl", gas], review_competition=True, **opts)
    first, last = plan["steps"].itertuples()
    assert first.inputs == ("CCCCl",) and first.product == Chem.CanonSmiles("CCC[Mg]Cl")
    assert last.inputs == (first.product, gas)
    assert plan["competition"].exact_match.tolist() == [True, True]
    assert last.forward_product == Chem.CanonSmiles(target)
    product = Chem.MolFromSmiles(last.forward_product)
    label, = [a.GetIdx() for a in product.GetAtoms() if a.GetIsotope() == 13]
    assert last.route_origins[label] == ("starting material", gas, 1)
    assert set(last.new_cc_bonds[0]) == {label, label - 1}
    for wrong in (["CCCCl"], ["CCCCl", "O=C=O"], ["CCCCl", gas + ".C"], ["CCCl", gas]):
        assert not plan_retrosynthesis(target, wrong, **opts)["found"]
    for excluded in ("Grignard formation", "Grignard addition to CO2"):
        assert not plan_retrosynthesis(target, ["CCCCl", gas], exclude=excluded, **opts)["found"]


def test_carboxylation_uses_stock_once_and_keeps_workup_separate():
    metal, gas = "CC[Mg]Br", "O=C=O"
    opts = dict(max_steps=1, stock_only=True, show=False)
    plan = plan_retrosynthesis("CCC(=O)O", [metal, gas], **opts)
    assert plan["steps"].reaction.tolist() == ["Grignard addition to CO2"]
    assert plan["routes"].outside_stock.tolist() == [0]
    implicit = plan_retrosynthesis("CCC(=O)O", [metal], **opts)
    assert implicit["routes"].outside_stock.tolist() == [1]
    assert not plan_retrosynthesis("CCC(=O)O", [metal], carbon_stock=True, **opts)["found"]
    assert predict_reaction(metal, "CO2/H3O+", second=gas, solvent="water")["candidates"].empty
    assert predict_reaction(metal, "CO2/H3O+", second="CO")["candidates"].empty
    assert predict_reaction(metal, "CO2/H3O+", second=gas, solvent="dry ether")[
        "candidates"].products.tolist() == [("CCC(=O)O",)]
    assert not reaction_outcomes("OCCC[Mg]I", "Grignard addition to CO2", gas)["outcomes"]


@pytest.mark.parametrize("target,ester,reaction", [
    ("CCCC(=O)NCC", "C=CCC(=O)OCC", "ester aminolysis"),
    ("CCCC(=O)OCC", "C=CCC(=O)OC", "transesterification"),
])
def test_join_two_preparations_under_a_capped_frontier(target, ester, reaction):
    stock = ["BrCBr", "C", "C1CC1", "C1CCCC1", "C=CC", "CCBr", "COC", ester]
    settings = dict(max_nodes=24, forward_depth=1, carbon_stock=True, required_start=ester,
                    final_reaction=reaction, show=False)
    assert not plan_retrosynthesis(target, stock, max_steps=2, **settings)["found"]
    assert not plan_retrosynthesis(target, stock, exclude="alkene hydrogenation", **settings)["found"]
    assert not plan_retrosynthesis(target, [ester], **settings)["found"]
    for inventory in (stock, stock[::-1]):
        result = plan_retrosynthesis(target, inventory, **settings)
        assert result["limited"] and result["expanded"] <= 24
        assert result["status"] == "stock matched"
        path = result["steps"].query("route == 1")
        assert path.iloc[-1].depends_on == (1, 2)
        assert path.iloc[-1].reaction == reaction
        available = set(map(Chem.CanonSmiles, inventory))
        for step in path.itertuples():
            assert set(step.inputs) <= available
            replay = reaction_outcomes(step.inputs[0], step.reaction, *step.inputs[1:])
            assert (step.product,) in replay["outcomes"]
            available.add(step.product)
        # The alkoxy leaving group must not be credited for the new ethyl group.
        acyl = {(Chem.CanonSmiles(ester), i) for i in range(4)}
        assert {ref[1:] for ref in step.route_origins.values()} == acyl | {("CCBr", 0), ("CCBr", 1)}


def test_ester_lookup_preserves_stereo_and_labelled_acyl_carbon():
    target = "CC[C@H](C)[13C](=O)NCC"
    options = dict(max_steps=1, forward_depth=0, carbon_stock=True, show=False)
    for ester in ("CC[C@@H](C)[13C](=O)OC", "CC[C@H](C)C(=O)OC", "CC[C@H](C)C(=O)O[13CH3]"):
        assert not plan_retrosynthesis(target, [ester, "CCN"], **options)["found"]
    donor = "CC[C@H](C)[13C](=O)OC"
    plan = plan_retrosynthesis(target, [donor, "CCN"], **options)
    assert plan["steps"].iloc[0].forward_product == Chem.CanonSmiles(target)
    assert not plan_retrosynthesis(target, [donor, "CCN"], exclude="ester aminolysis", **options)["found"]


def test_prepared_chloride_is_not_a_free_representative_bromide():
    settings = dict(forward_depth=1, max_steps=2, carbon_stock=True, show=False,
                    exclude=["PBr3 alcohol substitution", "alcohol to bromide"])
    stock = ["C#Cc1ccccc1", "CCO"]
    plan = plan_retrosynthesis("CCC#Cc1ccccc1", stock, **settings)
    first, last = plan["steps"].query("route == 1").itertuples()
    assert first.product == "CCCl" and first.product in last.inputs
    assert last.reaction == "acetylide alkylation"
    settings["exclude"].append("alcohol to chloride")
    assert not plan_retrosynthesis("CCC#Cc1ccccc1", stock, **settings)["found"]


@pytest.mark.parametrize("partner, reaction", [
    ("C[Mg]Cl", "Kumada coupling"), ("C[Zn]Br", "Negishi coupling"),
])
def test_both_stock_handles_replayed(partner, reaction):
    stock = ["Ic1ccccc1", partner]
    result = plan_retrosynthesis("Cc1ccccc1", stock, max_steps=1, carbon_stock=True,
                                 forward_depth=0, review_competition=True, show=False)
    step, = result["steps"].itertuples()
    assert step.inputs == tuple(map(Chem.CanonSmiles, stock))
    assert step.reaction == reaction
    assert result["competition"].exact_match.tolist() == [True]


def test_boronate_route_needs_explicit_diboron():
    aryls = ["COc1ccc(I)cc1", "N#Cc1ccc(Br)cc1"]
    diboron = "CC1(C)OB(B2OC(C)(C)C(C)(C)O2)OC1(C)C"
    for stock in (aryls, [*aryls, diboron]):
        result = plan_retrosynthesis(
            "COc1ccc(-c2ccc(C#N)cc2)cc1", stock, max_steps=2, carbon_stock=True,
            forward_depth=0, show=False, review_competition=True,
        )
        review = result["competition"]
        assert ("Miyaura borylation" in set(review.reaction)) == (diboron in stock)
        assert review.exact_match.all()


def test_pinacol_suzuki_not_counted_twice():
    plan = plan_retrosynthesis("c1ccccc1-c1ccccc1",
        ["Brc1ccccc1", "CC1(C)OB(c2ccccc2)OC1(C)C"], max_steps=1, carbon_stock=True, show=False)
    assert plan["steps"].reaction.tolist() == ["aryl pinacol boronate Suzuki coupling"]


def test_selectivity_sort_changes_order_without_claiming_preference():
    def compare(prefer):
        return plan_retrosynthesis(
            "CC(C)O", ["C=CC", "C#CC"], max_steps=2, carbon_stock=True, show=False,
            prioritize_selectivity=prefer, review_competition=True,
        )

    shortest, fewer = compare(False), compare(True)
    assert shortest["found"] == fewer["found"]
    assert shortest["routes"].iloc[0].steps == 1
    assert fewer["routes"].iloc[0].competing_steps == 0
    assert fewer["competition"].query("route == 1").preference.tolist() == ["unranked", "unranked"]


def test_trace_surviving_target_bonds_through_oxidation():
    result = plan_retrosynthesis("CCC(=O)CC", ["CCC=O", "CC[Mg]Br"], stock_only=True,
                                 max_steps=2, route_priority="stock carbon", show=False)
    assert set(result["routes"].stock_carbons) == {5}
    assert (((2, 4), 1, "Grignard addition"),) in result["routes"].target_cuts.tolist()
    assert set(result["routes"].outside_stock) == {0}
