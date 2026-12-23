"""Ordered enamine acylation: exact products, charge ledger and scope."""

from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _enamine_acylation as acyl
from organic_chemistry_toolkit._independent_review import _inventory
from organic_chemistry_toolkit._reagent_interpreter import _ordered, _stages, _text

_SOURCE = "C1CCCN1C1=CCCCC1"
_PARTNER = "CCC(=O)Cl"


def _resolve(label):
    return acyl._resolve(_stages(_ordered(_text(label))))


@pytest.mark.parametrize("label,partner", [
    ("propanoyl chloride then H3O+", _PARTNER),
    ("3-methylbutanoyl chloride then H3O+ heat", "CC(C)CC(=O)Cl"),
    ("1) acetyl chloride in dry ether 2) H3O⁺, heat", "CC(=O)Cl"),
    ("2-methylpropanoyl chloride then H+/H2O", "CC(C)C(=O)Cl"),
    ("(i) butanoyl chloride (ii) aqueous HCl", "CCCC(=O)Cl"),
    ("pentanoyl chloride then hot aqueous acid", "CCCCC(=O)Cl"),
    ("hexanoyl chloride then H3O+, reflux", "CCCCCC(=O)Cl"),
])
def test_conditions(label, partner):
    assert _resolve(label) == partner


@pytest.mark.parametrize("label", [
    "propanoyl chloride", "H3O+ then propanoyl chloride", "propanoyl chloride, H3O+",
    "propanoyl chloride then HCl", "propanoyl chloride then H2O",
    "propanoyl chloride in water then H3O+", "propanoyl chloride then H3O+ then NaOH",
    "propanoyl chloride then H3O+, NaBH4", "propanoyl chloride then H3O+, heat, heat",
    "propanoyl chloride, acetyl chloride then H3O+", "excess propanoyl chloride then H3O+",
    "methylbutanoyl chloride then H3O+", "2-methylbutanoyl chloride then H3O+",
    "propanoyl bromide then H3O+", "3-methylbutanoyl chloride then heat",
])
def test_reject_ambiguous_or_incompatible_stages(label):
    assert _resolve(label) is None


@pytest.mark.parametrize("source,partner,ketone,salt", [
    (_SOURCE, _PARTNER, "CCC(=O)X1CCCCC1=O", "[NH2+]1CCCC1"),
    (_SOURCE, "CC(C)CC(=O)Cl", "CC(C)CC(=O)X1CCCCC1=O", "[NH2+]1CCCC1"),
    ("C1=C(N2CCCCC2)CCC1", "CC(=O)Cl", "CC(=O)X1CCCC1=O", "[NH2+]1CCCCC1"),
    ("O1CCN(C2=CCCCCC2)CC1", "CCCC(=O)Cl", "CCCC(=O)X1CCCCCC1=O", "[NH2+]1CCOCC1"),
    ("N1(CCCCCC1)C1=CCCCC1", "CC(C)C(=O)Cl", "CC(C)C(=O)X1CCCCC1=O", "[NH2+]1CCCCCC1"),
])
@pytest.mark.parametrize("faces", [False, True])
def test_products_and_independent_balance(source, partner, ketone, salt, faces):
    def reverse(m):
        return Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))

    m, p = map(Chem.MolFromSmiles, (source, partner))
    atoms = ("[C@H]", "[C@@H]") if faces else ("C",)
    expected = {(Chem.CanonSmiles(ketone.replace("X", a)), Chem.CanonSmiles(salt)) for a in atoms}
    for substrate, chloride in ((m, p), (reverse(m), reverse(p))):
        rows = acyl._predict(substrate, chloride, "drythf", 0, [], faces)
        assert len(rows) == len(expected)
        assert {r["products"] for r in rows} == expected
        for raw in rows:
            row = SimpleNamespace(**raw)
            graph, kind, reason = acyl._endpoint(substrate, chloride, row)
            assert graph is not None, reason
            assert kind == row.mechanism
            assert Chem.MolToSmiles(graph) == Chem.CanonSmiles(".".join(row.products))
            assert row.changes["coproducts"] == ("[Cl-]",)
            inputs = [substrate, chloride, Chem.MolFromSmiles(row.changes["net_inputs"])]
            outputs = [Chem.MolFromSmiles(s) for s in row.products + row.changes["coproducts"]]
            assert _inventory(inputs) == _inventory(outputs)


@pytest.mark.parametrize("source", [
    "CN(C)C1=CCCCC1", "C1CCCN1C=CC", "C1CCCN1C1=CC(C)CCC1",
    "C1CCCN1C1=C(C)CCCC1", "C1CCCN1C1=CCC=C1", "C1C=CCN1C1=CCCCC1",
    "C1CCCN1C1=CCC1", "C1CCCN1C1=[13CH]CCCC1", "C1CCCN1C1=[CH:1]CCCC1",
    _SOURCE + ".O", "C1CCCN1C1CCCCC1", "C1C[C@H](C)CN1C1=CCCCC1",
])
def test_substrate_limits(source):
    m = Chem.MolFromSmiles(source)
    assert m is not None
    assert not acyl._predict(m, Chem.MolFromSmiles(_PARTNER), "", None, [], True)


@pytest.mark.parametrize("partner", [
    "CCC(=O)Br", "CCC(=O)O", "O=C(Cl)c1ccccc1", "C=CC(=O)Cl", "CC[C@H](C)C(=O)Cl",
    "CCC(C)C(=O)Cl", "ClC(=O)CCC(=O)Cl", "[13CH3]CC(=O)Cl", _PARTNER + ".Cl",
])
def test_partner_limits(partner):
    p = Chem.MolFromSmiles(partner)
    assert p is not None
    assert not acyl._predict(Chem.MolFromSmiles(_SOURCE), p, "", None, [], False)


def test_conditions_and_corrupt_endpoint():
    m, p = map(Chem.MolFromSmiles, (_SOURCE, _PARTNER))
    assert not acyl._predict(m, p, "meoh", None, [], False)
    assert not acyl._predict(m, p, "thf", 100, [], False)
    first, mirror = acyl._predict(m, p, "", None, [], True)
    ketone, salt = first["products"]
    for update in ({"sites": {}}, {"products": (ketone,)}, {"products": (ketone, "C1CCNC1")},
                   {"products": ("CCC(=O)C1CCCC(=O)C1", salt)}, {"products": mirror["products"]}):
        assert acyl._endpoint(m, p, SimpleNamespace(**{**first, **update}))[0] is None
    for change in ({"coproducts": ("Cl",)}, {"net_inputs": "[OH3+]"}, {"enamine_acylation": ()}):
        row = SimpleNamespace(**{**first, "changes": {**first["changes"], **change}})
        assert acyl._endpoint(m, p, row)[0] is None
