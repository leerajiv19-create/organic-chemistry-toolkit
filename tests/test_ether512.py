import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _partners512 as p


@pytest.mark.parametrize("name,x", tuple(zip(p._ETHER, ("Cl", "Br"))))
@pytest.mark.parametrize("tag,inverse", [("@", "@@"), ("@@", "@"), ("", "")])
def test_alpha_amide(name, x, tag, inverse):
    first = f"C[C{tag}H]({x})[13C](=O)N1CCCO1"
    second = "[18OH]c1ccc(F)cc1"
    goal = Chem.CanonSmiles(f"C[C{inverse}H]([18O]c1ccc(F)cc1)[13C](=O)N1CCCO1")
    mol = Chem.MolFromSmiles(first)
    for feed in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        out = octk.reaction_outcomes(feed, name, second)
        assert out["outcomes"] == [tuple(sorted((goal, x)))]
        assert not out["major_outcomes"]
    assert any(c["forward_reaction"] == name and c["forward_status"] == "exact_match"
               and set(c["precursors"]) == set(map(Chem.CanonSmiles, (first, second)))
               for c in octk.retrosynthesis(goal, return_details=True))


def test_nonequivalent_phenols_are_alternatives():
    out = octk.reaction_outcomes("CC(Cl)C(=O)N(C)C", p._ETHER[0], "Cc1cc(O)ccc1O")
    assert len(out["outcomes"]) == 2 and not out["major_outcomes"]


@pytest.mark.parametrize("feed", ["CC(Cl)C(=O)Cl", "CC(Cl)C(=O)NC", "CC(Cl)C(=O)OC",
                                  "CC(Cl)C(=O)N(C)O", "CC(Cl)C(=O)N(C)CCBr"])
def test_wrong_carbonyl_or_competition(feed):
    assert not octk.reaction_outcomes(feed, p._ETHER[0], "Oc1ccccc1")["outcomes"]
