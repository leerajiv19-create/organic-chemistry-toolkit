import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._organometal_stages import _LAC, _endpoint

DOUBLE = "(i) two equivalents methyllithium, THF (ii) water"
EXTEND = "1. TBDMSCl, imidazole 2. mCPBA 3. ethylmagnesium chloride 4. aqueous workup 5. TBAF"


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_ring_opening_retains_remote_configuration_and_consumes_two_donors(tag):
    start = f"O=C1OC[C{tag}H](C)C1"
    expected = Chem.CanonSmiles(f"OC[C{tag}H](C)CC(O)(C)C")
    for s in Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(start), 4, randomSeed=91):
        r = predict_reaction(s, DOUBLE)
        assert r["favored_groups"] == [(expected,)]
        check, = r["audit"]["independent"]
        assert check["net_balance"] == check["stereo"] == check["mechanism"] == "pass"
    steps = generate_mechanism(start, DOUBLE, show=False)["steps"]
    assert steps.independent_electrons.tolist() == ["pass"] * 5
    row, = r["candidates"].itertuples()
    bad = row._replace(sites={**row.sites, 1: row.sites[3]})
    assert _endpoint(Chem.MolFromSmiles(s), Chem.MolFromSmiles("C[Li]"), bad, _LAC)[0] is None


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_protect_then_open_epoxide_at_terminal_carbon(tag):
    start = f"CC[C{tag}H](O)CCC=C"
    expected = Chem.CanonSmiles(f"CC[C{tag}H](O)CCC(O)CCC")
    for s in Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(start), 4, randomSeed=92):
        r = predict_reaction(s, EXTEND)
        assert r["favored_groups"] == [(expected,)]
        check, = r["audit"]["independent"]
        assert check["unassigned"] == 1 and check["stereo"] == "partial"
        assert check["net_balance"] == check["mechanism"] == "pass"


@pytest.mark.parametrize("s,t", [
    ("CC(=O)OC", DOUBLE), ("O=C1OCC1", DOUBLE), ("O=C1OC(O)CC1", DOUBLE),
    ("O=C1OCCC1", DOUBLE.replace("methyllithium", "isopropyllithium")),
    ("C=CC(O)C", EXTEND), ("OCCCC=CC", EXTEND), ("OCC(O)CCC=C", EXTEND),
    ("C=CCCC=C", EXTEND), ("OCCCC=C", EXTEND.replace("ethylmagnesium chloride", "allylmagnesium bromide")),
])
def test_scope_controls(s, t):
    assert predict_reaction(s, t)["candidates"].empty


def test_extent_workup_and_conflict_controls():
    for label in (DOUBLE.replace("two", "three"), DOUBLE.split("(ii)")[0],
                  EXTEND.split("5.")[0], EXTEND.replace("mCPBA", "water")):
        with pytest.raises(ValueError, match="Unsupported"):
            predict_reaction("O=C1OCCC1", label)
    with pytest.raises(ValueError, match="Conflicting solvent"):
        predict_reaction("O=C1OCCC1", DOUBLE, solvent="water")
    assert predict_reaction("OCCCC=C", EXTEND, solvent="water")["candidates"].empty
    with pytest.raises(ValueError, match="Conflicting second"):
        predict_reaction("OCCCC=C", EXTEND, second="C[Mg]Cl")
