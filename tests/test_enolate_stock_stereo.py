"""A reverse enolate cut is not evidence for a particular donor configuration."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


def plan(target, donor, partner, **kwargs):
    return octk.plan_retrosynthesis(target, [donor, partner], max_steps=1, max_nodes=30,
                                    forward_depth=0, carbon_stock=True, stock_only=True,
                                    first_match=True, show=False, **kwargs)


@pytest.mark.parametrize("partner,arm,reaction", [
    ("CCI", "CC", "enolate alkylation"),
    ("O=Cc1ccccc1", "C(O)c1ccccc1", "aldol addition"),
])
def test_replay_both_alpha_configurations_but_keep_remote_center(partner, arm, reaction):
    target = f"CC[C@H](C)CC(=[18O])C(C)({arm})C(=O)CCC"
    for tag in ("@", "@@"):
        donor = f"CC[C@H](C)CC(=[18O])[C{tag}H](C)C(=O)CCC"
        redraw = Chem.MolToSmiles(Chem.MolFromSmiles(donor), rootedAtAtom=7, canonical=False)
        result = plan(target, redraw, partner)
        assert result["found"]
        step, = result["steps"].itertuples()
        assert step.reaction == reaction and step.forward_product == Chem.CanonSmiles(target)
        assert set(step.inputs) == {Chem.CanonSmiles(donor), Chem.CanonSmiles(partner)}
        assert {v[1] for v in step.route_origins.values()} == set(step.inputs)
    assert not plan(target, donor.replace("[C@H]", "[C@@H]"), partner)["found"]
    assert not plan(target, donor.replace("[18O]", "O"), partner)["found"]
    assert not plan(target, donor, partner, exclude=[reaction])["found"]
