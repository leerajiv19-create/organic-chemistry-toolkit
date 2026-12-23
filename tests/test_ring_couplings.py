"""Transfer checks for net ring chemistry and its stock-aware disconnections."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


THIAZOLE = "Hantzsch 2-aminothiazole formation"
LACTAM = "lactam N-alkylation"
OXADIAZOLE = "1,3,4-oxadiazole cyclodehydration"
MONO = "N-benzyl amine deprotection"
DOUBLE = "N,N-dibenzyl amine deprotection"


def test_diketone_acylation_and_ring_closure_keep_labelled_methylene():
    acyl = "methyl ketone enolate acylation with an ester"
    ring = "pyrazole formation from a 1,3-diketone"
    first = octk.reaction_outcomes("[13CH3]C(C)=[18O]", acyl, "CCOC(C)=O")
    # Acetone has two methyl sites; the isotope makes their origins distinct.
    assert len(first["outcomes"]) == 2 and not first["major_outcomes"]
    diketone = Chem.CanonSmiles("CC(=[18O])[13CH2]C(C)=O")
    assert tuple(sorted((diketone, "CCO"))) in first["outcomes"]
    result = octk.reaction_outcomes(diketone, ring, "NN")
    assert result["outcomes"] == [tuple(sorted((Chem.CanonSmiles("Cc1[13cH]c(C)[nH]n1"), "[18OH2]", "O")))]
    for wrong in ("NN.C", "CNN", "NN(C)C"):
        assert not octk.reaction_outcomes(diketone, ring, wrong)["outcomes"]


def test_substituted_hydrazine_preserves_both_regioisomers_and_remote_stereo():
    rx = "aminopyrazole formation from an alkoxymethylenemalononitrile"
    for hand in ("@", "@@"):
        side = f"C[C{hand}H](F)C"
        result = octk.reaction_outcomes("COC=C(C#N)C#N", rx, side + "NN")
        assert not result["major_outcomes"]
        assert set(result["outcomes"]) == {tuple(sorted(("CO", Chem.CanonSmiles(side + s))))
                                           for s in ("n1ncc(C#N)c1N", "n1cc(C#N)c(N)n1")}


def test_isoindoline_formation_requires_adjacent_sites_and_keeps_amine_n():
    rx = "isoindoline formation by double benzylic substitution"
    for wrong in ("ClCc1cccc(CBr)c1", "ClCc1ccc(CBr)cc1", "ClCc1ccccc1Br"):
        assert not octk.reaction_outcomes(wrong, rx, "C[15NH2]")["outcomes"]
    result = octk.reaction_outcomes("ClCc1ccccc1CBr", rx, "C[15NH2]")
    assert result["outcomes"] == [tuple(sorted(("Cl", "Br", Chem.CanonSmiles("C[15N]1Cc2ccccc2C1"))))]


def test_imide_formation_discards_formyl_carbon_and_keeps_both_acyl_carbons():
    source = "O=[13C]1OC(=O)c2ccccc21"
    result = octk.reaction_outcomes(source, "phthalimide formation with formamide", "[15NH2][13CH]=O")
    imide = Chem.CanonSmiles("O=[13C]1[15NH]C(=O)c2ccccc21")
    assert result["outcomes"] == [tuple(sorted((imide, Chem.CanonSmiles("O[13CH]=O"))))]
    rx = "phthalimide reduction to isoindoline"
    assert octk.reaction_outcomes(imide, rx)["outcomes"] == [(Chem.CanonSmiles("[13CH2]1[15NH]Cc2ccccc21"),)]
    assert not octk.reaction_outcomes("N#Cc1ccc2c(c1)C(=O)NC2=O", rx)["outcomes"]


def plan(target, stock, steps=1, **options):
    return octk.plan_retrosynthesis(
        target, stock, carbon_stock=True, stock_only=True, strict_stereo=True,
        max_steps=steps, max_nodes=35, forward_depth=0, show=False, **options)


@pytest.mark.parametrize("source,product", [
    ("CC(=O)NNC(=O)C", "Cc1nnc(C)o1"),
    ("CCC(=O)NNC(=O)c1ccccc1", "CCc1nnc(-c2ccccc2)o1"),
    ("CC(=O)NNC(=O)C[C@@H](F)C", "Cc1nnc(C[C@@H](F)C)o1"),
    ("CC(=O)NNC(=O)C[C@H](F)C", "Cc1nnc(C[C@H](F)C)o1"),
])
def test_oxadiazole_retains_both_acyl_carbons(source, product):
    mol = Chem.MolFromSmiles(source)
    for substrate in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        report = octk.reaction_outcomes(substrate, OXADIAZOLE, explain=True)
        assert report["outcomes"] == [(Chem.CanonSmiles(product),)]
        assert not report["invalid_outcomes"] and not report["major_outcomes"]
        refs, = report["ranked_outcomes"][0]["why"]["changes"]["product_origins"]
        target = Chem.MolFromSmiles(report["outcomes"][0][0])
        ring = target.GetSubstructMatch(Chem.MolFromSmarts("c1nnco1"))
        assert all(refs[i] is not None for i in ring)
        assert {refs[ring[i]][1] for i in (0, 3)} == {
            c for c, _ in substrate.GetSubstructMatches(Chem.MolFromSmarts("C=O"))}
    step, = plan(product, [source])["steps"].itertuples()
    assert step.reaction == OXADIAZOLE and step.check == "exact_match"


def test_oxadiazole_keeps_nitrogen_order_and_both_oxygen_origins():
    source = "C[13C](=[18O])[15NH]NC(=O)CC"
    result = octk.reaction_outcomes(source, OXADIAZOLE)
    assert set(result["outcomes"]) == {(Chem.CanonSmiles(s),) for s in
        ("C[13c]1[15n]nc(CC)o1", "C[13c]1[15n]nc(CC)[18o]1")}
    assert not result["major_outcomes"]


@pytest.mark.parametrize("source", [
    "CC(=O)NN", "CC(=O)N(C)NC(=O)C", "CC(=O)NNC(=O)OC", "CC(=O)NCC(=O)C",
    "O=C1NNC(=O)CC1", "CC(=O)NNC(=O)C.CC", "CC(=O)NN=C(C)C",
])
def test_oxadiazole_requires_an_open_diacylhydrazine(source):
    assert not octk.reaction_outcomes(source, OXADIAZOLE)["outcomes"]


@pytest.mark.parametrize("source,product,reaction", [
    ("CC[15NH]Cc1ccccc1", "CC[15NH2]", MONO),
    ("CCN(C)Cc1ccccc1", "CCNC", MONO),
    ("C[C@H](F)N1CCN(Cc2ccccc2)CC1", "C[C@H](F)N1CCNCC1", MONO),
    ("C[C@@H](F)N1CCN(Cc2ccccc2)CC1", "C[C@@H](F)N1CCNCC1", MONO),
    ("CCN(Cc1ccccc1)Cc1ccccc1", "CCN", DOUBLE),
    ("C[C@H](N(Cc1ccccc1)Cc1ccccc1)C(N)=O", "C[C@H](N)C(N)=O", DOUBLE),
])
def test_debenzylation_preserves_amine_and_discards_only_mask_carbons(source, product, reaction):
    step, = plan(product, [source])["steps"].itertuples()
    assert step.reaction == reaction and step.forward_product == Chem.CanonSmiles(product)
    assert not plan(product, [source], protection=False)["found"]
    assert not octk.reaction_outcomes(source, DOUBLE if reaction == MONO else MONO)["outcomes"]
    mol = Chem.MolFromSmiles(Chem.CanonSmiles(source))
    masks = {i for group in mol.GetSubstructMatches(Chem.MolFromSmarts("N[CH2]c1ccccc1"))
             for i in group[1:]}
    assert {v[2] for v in step.route_origins.values()} == {
        a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 6} - masks


@pytest.mark.parametrize("source", [
    "C=CCNCc1ccccc1", "O=C1CCN(Cc2ccccc2)C1", "CCNCc1ccc(F)cc1",
    "CCN(Cc1ccccc1)Cc1ccc(F)cc1", "O=C(C)NCc1ccccc1", "CCNCc1ccc(Br)cc1",
    "N#CCCNCc1ccccc1", "CC(=O)CCNCc1ccccc1", "O=C(OCc1ccccc1)NCCNCc1ccccc1",
    "N(Cc1ccccc1)(Cc1ccccc1)Cc1ccccc1", "CCNCc1ccccc1.CC",
])
def test_debenzylation_does_not_assume_selective_or_partial_cleavage(source):
    for reaction in (MONO, DOUBLE):
        assert not octk.reaction_outcomes(source, reaction)["outcomes"]


@pytest.mark.parametrize("substrate,product", [
    ("CCC(=O)C(Br)C", "Nc1nc(CC)c(C)s1"),
    ("O=C(CCl)c1ccccc1", "Nc1nc(-c2ccccc2)cs1"),
    ("O=C1CCCCC1Cl", "Nc1nc2c(s1)CCCC2"),
    ("C[C@H](F)C(=O)CBr", "C[C@H](F)c1csc(N)n1"),
    ("C[C@@H](F)C(=O)CBr", "C[C@@H](F)c1csc(N)n1"),
])
def test_thiazole_positions_and_exact_halide(substrate, product):
    mol = Chem.MolFromSmiles(substrate)
    for m in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        report = octk.reaction_outcomes(m, THIAZOLE, "NC(N)=S", explain=True)
        assert report["outcomes"] == [(Chem.CanonSmiles(product),)]
        assert not report["major_outcomes"] and not report["invalid_outcomes"]
        changes = report["ranked_outcomes"][0]["why"]["changes"]
        assert len(changes["formed_bonds"]) == len(changes["broken_bonds"]) == 2
    result = plan(product, [substrate, "NC(N)=S"])
    step, = result["steps"].itertuples()
    assert step.inputs == (Chem.CanonSmiles(substrate), "NC(N)=S")
    assert step.check == "exact_match"
    assert sum(ref[1] == "NC(N)=S" for ref in step.route_origins.values()) == 1
    assert not plan(product, [substrate, "NC(N)=O"])["found"]


def test_thiazole_isotopes_and_loss_of_local_configuration():
    substrate = "CC(=O)[13CH2]Br"
    target = "N[13c]1nc(C)[13cH]s1"
    step, = plan(target, [substrate, "N[13C](N)=S"])["steps"].itertuples()
    mol = Chem.MolFromSmiles(step.forward_product)
    labelled = {a.GetTotalNumHs(): step.route_origins[a.GetIdx()][1]
                for a in mol.GetAtoms() if a.GetIsotope() == 13}
    assert labelled == {0: "N[13C](N)=S", 1: Chem.CanonSmiles(substrate)}
    assert not plan(target, [substrate, "NC(N)=S"])["found"]
    for tag in ("@", "@@"):
        result = octk.reaction_outcomes(f"CCC(=O)[C{tag}H](Br)C", THIAZOLE, "NC(N)=S")
        assert result["outcomes"] == [(Chem.CanonSmiles("Nc1nc(CC)c(C)s1"),)]


def test_thiourea_nitrogens_are_not_distinguished_by_input_order():
    expected = {(Chem.CanonSmiles(s),) for s in ("Cc1csc(N)[15n]1", "Cc1csc([15NH2])n1")}
    for donor in ("[15NH2]C(N)=S", "NC(=S)[15NH2]"):
        report = octk.reaction_outcomes("CC(=O)CBr", THIAZOLE, donor, explain=True)
        assert set(report["outcomes"]) == expected and not report["major_outcomes"]
        for row in report["ranked_outcomes"]:
            origins, = row["why"]["changes"]["product_origins"]
            product = Chem.MolFromSmiles(row["products"][0])
            label, = [a.GetIdx() for a in product.GetAtoms() if a.GetIsotope() == 15]
            slot, index = origins[label]
            assert slot == 1 and Chem.MolFromSmiles(donor).GetAtomWithIdx(index).GetIsotope() == 15


@pytest.mark.parametrize("ring,donor,target", [
    ("O=C1CCCN1", "[13CH3]I", "[13CH3]N1CCCC1=O"),
    ("O=C1CCCCN1", "CCCl", "CCN1CCCCC1=O"),
    ("O=C1CC[C@H](C)CCN1", "CCCBr", "O=C1CC[C@H](C)CCN1CCC"),
])
def test_lactam_tracks_ring_and_donor(ring, donor, target):
    step, = plan(target, [ring, donor])["steps"].itertuples()
    assert step.reaction == LACTAM and step.forward_product == Chem.CanonSmiles(target)
    assert step.selectivity == "unranked"
    supplied = sum(a.GetAtomicNum() == 6 for a in Chem.MolFromSmiles(donor).GetAtoms())
    assert sum(v[1] == Chem.CanonSmiles(donor) for v in step.route_origins.values()) == supplied
    assert not plan(target, [ring, donor], exclude=[LACTAM])["found"]


@pytest.mark.parametrize("reaction,substrate,partner", [
    (THIAZOLE, "CC(=O)C(Br)(C)C", "NC(N)=S"),
    (THIAZOLE, "BrCC(=O)OC", "NC(N)=S"),
    (THIAZOLE, "CC(=O)CCBr", "NC(N)=S"),
    (THIAZOLE, "CC(=O)CBr", "CNC(N)=S"),
    (THIAZOLE, "CC(=O)CBr", "NC(N)=S.O"),
    (THIAZOLE, "CC(=O)C(Br)C(=O)C", "NC(N)=S"),
    (THIAZOLE, "O=C1CCC1Cl", "NC(N)=S"),
    (LACTAM, "CC(=O)NC", "CI"),
    (LACTAM, "O=C1CCC(=O)N1", "CI"),
    (LACTAM, "O=C1OCCN1", "CI"),
    (LACTAM, "O=C1CCC(=O)CCN1", "CI"),
    (LACTAM, "O=C1CCCN1", "CC(Br)C"),
    (LACTAM, "O=C1CCCN1", "CC(C)(C)CBr"),
    (LACTAM, "O=C1CCCN1", "OCCBr"),
])
def test_no_unsupported_ring_coupling(reaction, substrate, partner):
    report = octk.reaction_outcomes(substrate, reaction, partner)
    assert not report["outcomes"] and not report["invalid_outcomes"]


def test_deamination_needs_both_operations_and_an_available_precursor():
    target = "Cc1ccccc1F"
    stock = ["Cc1ccc(N)cc1F"]
    result = plan(target, stock, steps=2)
    first, last = result["steps"].itertuples()
    assert (first.reaction, last.reaction) == ("aniline diazotization", "diazonium reduction")
    assert last.inputs == (first.forward_product,) and last.forward_product == Chem.CanonSmiles(target)
    assert len(last.route_origins) == 7
    assert not plan(target, stock)["found"]
    assert not plan(target, stock, steps=2, exclude=["diazonium reduction"])["found"]
    assert not plan(target, ["Cc1cc(N)cc(F)c1"], steps=2)["found"]
