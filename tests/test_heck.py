import pytest
from rdkit import Chem

from organic_chemistry_toolkit import predict_reaction


@pytest.mark.parametrize("source,conditions,partner,expected", [
    ("C/C=C/I", "L2Pd, (CH3CH2)3N", "C=CC#N", "C/C=C/C=C/C#N"),
    ("I/C=C/C", "Et3N, PdL2", "N#CC=C", "C/C=C/C=C/C#N"),
    (r"CC/C=C\Br", "Pd(0), triethylamine", "C=CC(=O)OC", r"CC/C=C\C=C\C(=O)OC"),
    ("Brc1ccccc1", "Pd(PPh3)4, NEt3", "CCOC(=O)C=C", "CCOC(=O)/C=C/c1ccccc1"),
])
def test_heck_linear_preference(source, conditions, partner, expected):
    r = predict_reaction(source, conditions, second=partner)
    assert r["favored_groups"] == [(Chem.CanonSmiles(expected),)]
    assert len(r["minor_groups"]) == 2
    assert len(r["candidates"]) == 3
    for audit in r["audit"]["independent"]:
        assert audit["net_balance"] == audit["mechanism"] == "pass"
        assert audit["stereo"] in {"pass", "not applicable"}


@pytest.mark.parametrize("s,p,count", [
    ("CC=CI", "C=CC#N", 3), ("Cc1ccccc1Br", "C=CC#N", 3),
    ("CCBr", "C=CC#N", 0), ("C=CI", "CC=CC#N", 0),
    ("C=CBr", "C=CC", 0), ("C=CI", "C=CC(=O)OC.C", 0),
])
def test_heck_limits(s, p, count):
    r = predict_reaction(s, "Heck reaction", second=p)
    assert len(r["candidates"]) == count
    assert not r["favored_groups"] and not r["minor_groups"]
