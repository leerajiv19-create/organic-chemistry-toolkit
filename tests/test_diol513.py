import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _diol513 as p


@pytest.mark.parametrize("tag", ["@", "@@", ""])
@pytest.mark.parametrize("name,x", tuple(zip(p._STEPS, ("Cl", "Br"))))
def test_ring_size_and_labels(name, x, tag):
    feed = f"O=C(C{x})NC[C{tag}H]([18OH])C[17OH]"
    six = Chem.CanonSmiles(f"O=C1NC[C{tag}H]([18O]C1)C[17OH]")
    seven = Chem.CanonSmiles(f"O=C1NC[C{tag}H]([18OH])C[17O]C1")
    report = octk.reaction_outcomes(feed, name)
    assert set(report["outcomes"]) == {tuple(sorted((goal, x))) for goal in (six, seven)}
    assert not report["major_outcomes"]
    for goal in (six, seven):
        assert any(c["forward_reaction"] == name and c["forward_status"] == "exact_match"
                   and list(c["precursors"]) == [Chem.CanonSmiles(feed)]
                   for c in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("feed", ["O=C(CCl)NCCO", "O=C(CCl)NCC(O)CCO",
                                  "O=C(CCl)NCC(O)CCl", "O=C(CCl)N(C)CC(O)CO"])
def test_wrong_tether(feed):
    assert not octk.reaction_outcomes(feed, p._STEPS[0])["outcomes"]
