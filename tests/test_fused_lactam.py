"""The amino ester precedes closure; only the alkoxy carbon(s) leave."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _fused_lactam as lactam
from organic_chemistry_toolkit import _reduction_extent


def outcomes(feed, name):
    result = octk.reaction_outcomes(feed, name, explain=True)
    assert not result["invalid_outcomes"]
    return set(result["outcomes"])


def group(*products):
    return tuple(sorted(map(Chem.CanonSmiles, products)))


@pytest.mark.parametrize("alkyl,closure", [("C", lactam._METHYL), ("CC", lactam._ETHYL)])
@pytest.mark.parametrize("aryl,product", [
    ("c1ccccc1", "O=C1NCc2ccccc21"),
    ("c1ncccc1", "O=C1NCc2cccnc21"),
    ("c1nccnc1", "O=C1NCc2nccnc21"),
    ("c1cc([C@H](C)CC)ccc1", "O=C1NCc2ccc([C@H](C)CC)cc21"),
])
def test_order_and_orientation(alkyl, closure, aryl, product):
    start = alkyl + "OC(=O)" + aryl + "C#N"
    intermediate = alkyl + "OC(=O)" + aryl + "CN"
    assert outcomes(start, lactam._REDUCE) == {group(intermediate)}
    assert not outcomes(start, closure)
    assert outcomes(intermediate, closure) == {group(product, alkyl + "O")}
    other, = set(lactam._STEPS[1:]) - {closure}
    assert not outcomes(intermediate, other)


def test_isotope_fate_and_joint_hydride_reduction():
    start = "C[13CH2][18O][13C](=[17O])c1ccccc1[13C]#[15N]"
    amine = "C[13CH2][18O][13C](=[17O])c1ccccc1[13CH2][15NH2]"
    assert outcomes(start, lactam._REDUCE) == {group(amine)}
    assert outcomes(amine, lactam._ETHYL) == {
        group("[17O]=[13C]1[15NH][13CH2]c2ccccc21", "C[13CH2][18OH]")}
    assert outcomes("COC(=O)c1ccccc1C#N", _reduction_extent._JOINT) == {
        group("OCc1ccccc1CN", "CO")}


@pytest.mark.parametrize("feed", [
    "COC(=O)c1cccc(C#N)c1", "COC(=O)c1ccccc1CC#N", "COC(=O)c1ccco1",
    "COC(=O)c1ccsc1C#N", "CCCOC(=O)c1ccccc1C#N", "OC(=O)c1ccccc1C#N",
    "COC(=O)c1ccccc1C#N.C", "COC(=O)c1ccccc1CN",
    *("COC(=O)c1cc(" + site + ")ccc1C#N" for site in
      ("C#N", "C(=O)OC", "C=O", "N", "Br", "[N+](=O)[O-]", "C=C", "C#C", "OCc2ccccc2")),
])
def test_hydrogenation_scope(feed):
    assert not outcomes(feed, lactam._REDUCE)


@pytest.mark.parametrize("feed", [
    "COC(=O)c1ccccc1CNC", "COC(=O)c1ccccc1C[NH3+]", "COC(=O)c1ccccc1CCN",
    "COC(=O)c1cccc(CN)c1", "COC(=O)c1cc(N)ccc1CN", "COC(=O)c1cc(C(=O)OC)ccc1CN",
])
def test_closure_scope(feed):
    assert not outcomes(feed, lactam._METHYL)


@pytest.mark.parametrize("site", ["NC(=O)OC(C)(C)C", "NC[C@H](F)C", "NCCNC(=O)OC(C)(C)C"])
def test_remote_carbamate_or_anilino_site(site):
    start = f"COC(=O)c1cc({site})ccc1C#N"
    intermediate = start.replace("C#N", "CN")
    assert outcomes(start, lactam._REDUCE) == {group(intermediate)}
    assert outcomes(intermediate, lactam._METHYL) == {group(f"O=C1NCc2ccc({site})cc21", "CO")}


@pytest.mark.parametrize("site", ["NCCN", "NCc2ccccc2", "NC(=O)OCc2ccccc2", "NC(=O)C"])
def test_do_not_extend_boc_exception_to_other_masks_or_amines(site):
    assert not outcomes(f"COC(=O)c1cc({site})ccc1C#N", lactam._REDUCE)


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
@pytest.mark.parametrize("alkyl,closure", [("C", lactam._METHYL), ("CC", lactam._ETHYL)])
def test_exact_stock(mode, alkyl, closure):
    feed = alkyl + "OC(=O)c1cnccc1C#N"
    target = "O=C1NCc2ccncc21"
    options = dict(search=mode, max_steps=2, max_nodes=20, stock_only=True, carbon_stock=True,
                   review_competition=True, first_match=True, show=False)
    route = octk.plan_retrosynthesis(target, [feed], **options)
    first, last = route["steps"].itertuples()
    assert (first.reaction, last.reaction) == (lactam._REDUCE, closure)
    assert "selective nitrile hydrogenation" in str(first.cautions)
    assert "nitrogen heterocycle" in str(first.cautions)
    assert last.coproducts == (alkyl + "O",)
    assert {origin[1] for origin in last.route_origins.values()} == {Chem.CanonSmiles(feed)}
    assert len(last.route_origins) == 7
    assert not octk.plan_retrosynthesis(target, [alkyl + "OC(=O)c1ncccc1C#N"], **options)["found"]
