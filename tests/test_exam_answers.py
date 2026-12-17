import pytest
from rdkit import Chem

from organic_chemistry_toolkit import predict_reaction
from organic_chemistry_toolkit._reaction_rows import _major_prompt
from organic_chemistry_toolkit._problem import _parse_problem


def test_explicit_page_request_only():
    prompt = "2) (20 pts) Give the single major product for each of the following reactions."
    assert _major_prompt(prompt)
    assert not _major_prompt(prompt + " 3) (10 pts) Give all products.")
    assert not _major_prompt("Do not select a major product.")
    _, data = _parse_problem("Substrate: CC=C\nReagent: HCl\nRequest: major product")
    assert data["request"] == "major product"
    with pytest.raises(ValueError):
        _parse_problem("Substrate: CC=C\nReagent: HCl\nRequest: guess")


@pytest.mark.parametrize("sentence", [
    "Give the structure of the major product obtained in the following reaction.",
    "Draw the single major product of this reaction.",
    "Give the major product (compound 2) for step a) in the sequence.",
    "Show the single major product (5) of the reaction of the substrate.",
])
def test_singular_request_requires_single_row(sentence):
    assert not _major_prompt(sentence)
    assert _major_prompt(sentence, single=True)
    assert not _major_prompt("Do not " + sentence, single=True)
    assert not _major_prompt(sentence + " For the next reaction draw all products.", single=True)


def test_furan_cycloaddition_keeps_oxygen_and_alkene_geometry():
    def products(s):
        report = predict_reaction("c1ccoc1", "Furan [4+2]", second=s)
        assert not report["favored_groups"] and not report["excluded"]
        assert set(report["candidates"].formula) == {("C9H8N2O",)}
        return {p for p, in report["candidates"].products}

    cis = products(r"N#C/C=C(\C#N)C")
    trans = products("N#C/C=C(/C#N)C")
    assert len(cis) == len(trans) == 4 and cis.isdisjoint(trans)
    assert {Chem.CanonSmiles(s) for s in (
        "C[C@@]1(C#N)[C@@H]2C=C[C@@H](O2)[C@@H]1C#N",
        "C[C@]1(C#N)[C@H]2C=C[C@H](O2)[C@H]1C#N",
    )} <= cis


@pytest.mark.parametrize("diene,partner", [
    ("c1ccoc1", "N#CC=C(C#N)C"), ("c1ccoc1", "C=C"), ("c1ccsc1", "C=CC#N"),
    ("c1ccoc1", "N#CC(=C)C#N"), ("c1ccoc1", "N#CC=C/C=C/C"), ("c1ccoc1", "CC(C)=CC#N"),
])
def test_furan_scope(diene, partner):
    assert predict_reaction(diene, "Furan [4+2]", second=partner)["candidates"].empty


def test_angular_methyl_estimate_and_mirror():
    for tag in ("@", "@@"):
        opposite = "@@" if tag == "@" else "@"
        start = f"C1CCC[C{tag}H]2CCC=C[C{tag}]12C"
        expected = f"C1CCC[C{tag}H]2CC[C{opposite}H]3C[C{opposite}H]3[C{tag}]12C"
        report = predict_reaction(start, "ICH2ZnI/ether", solvent="ether")
        assert len(report["candidates"]) == 2
        assert report["favored"] == (Chem.CanonSmiles(expected),)
        cis = f"C1CCC[C{tag}H]2CCC=C[C{opposite}]12C"
        assert not predict_reaction(cis, "ICH2ZnI/ether")["favored_groups"]
    assert not predict_reaction("C1CCCC2CCC=CC12C", "ICH2ZnI/ether")["favored_groups"]
