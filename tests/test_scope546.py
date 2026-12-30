import pytest
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit.route_planner import _step


@pytest.mark.parametrize("feed", ["c1ccoc1", "c1ccc(-c2ccco2)cc1", "CCc1ccoc1"])
def test_no_lewis_acid_route_for_furans(feed):
    assert octk.predict_reaction(feed, "Br2/FeBr3")["candidates"].empty
    for product, in octk.reaction_outcomes(feed, "aromatic bromination")["outcomes"]:
        assert not _step((feed,), "aromatic bromination", product, "site comparison")


def test_ketal_identity():
    name = "cyclic ketal deprotection"
    assert _step(("CC1(C)OCCO1",), name, "CC(C)=O", "plain")
    assert not _step(("CC1(C)OC(C)CO1",), name, "CC(C)=O", "substituted")
