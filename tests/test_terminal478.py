"""Terminal alcoholysis: distinguish the two sites and trace the solvent shuttle."""
from xml.etree import ElementTree

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _acid_epoxide, generate_mechanism, predict_reaction
from organic_chemistry_toolkit._answer_key import _arrow_panel
from organic_chemistry_toolkit._mechanism_cdxml import _cdxml


@pytest.mark.parametrize("key,alkyl", [("MeOH/H+", "C"), ("EtOH/H+", "CC")])
@pytest.mark.parametrize("tag,inverse", [("@", "@@"), ("@@", "@")])
@pytest.mark.parametrize("hydrogen,methyl", [("H", ""), ("", "(C)")])
def test_both_sites(key, alkyl, tag, inverse, hydrogen, methyl):
    head = f"C[C{tag}H](CC)C"
    source = f"{head}[C{tag}{hydrogen}]1{methyl}C[18O]1"
    # The ring digit and incoming branch occupy the same neighbor slot.
    substituted = Chem.CanonSmiles(f"{head}[C{inverse}{hydrogen}](O{alkyl}){methyl}C[18OH]")
    terminal = Chem.CanonSmiles(f"{head}[C{tag}{hydrogen}]([18OH]){methyl}CO{alkyl}")
    mol = Chem.MolFromSmiles(source)
    incoming = mol.GetNumAtoms()
    acid = incoming + 1 + len(alkyl)
    reverse = Chem.RenumberAtoms(mol, list(reversed(range(incoming))))
    for text in (source, Chem.MolToSmiles(reverse, canonical=False)):
        report = predict_reaction(text, key)
        assert report["favored"] == ((substituted,) if methyl else None)
        assert not report["minor_groups"]
        for check in report["audit"]["independent"]:
            assert check["net_balance"] == check["mechanism"] == check["stereo"] == "pass"
            assert check["isotope_positions"] == "pass"
        flow = generate_mechanism(text, key, show=False)
        assert set(flow["candidates"].products) == {(substituted,), (terminal,)}
        steps = flow["steps"]
        assert steps.groupby("path").size().tolist() == [3, 3]
        assert steps.verified.all() and set(steps.independent_electrons) == {"pass"}
        assert set(steps.charge) == {1}
        for number, group in steps.groupby("path"):
            row = flow["candidates"].iloc[number - 1]
            attack, _, oxygen = row.changes["acid_epoxide"]
            assert group.mapped_before.tolist()[1:] == group.mapped_after.tolist()[:-1]
            activate, opening, return_acid = group.transfers
            h1, h2 = activate[0][1][1], return_acid[0][1][1]
            assert h1 != h2
            assert activate == [(oxygen, (oxygen, h1)), ((acid, h1), acid)]
            assert opening == [(incoming, (incoming, attack)), ((attack, oxygen), oxygen)]
            assert return_acid == [(acid, (acid, h2)), ((incoming, h2), incoming)]
            assert sorted(map(Chem.CanonSmiles, group.iloc[-1].after.split("."))) == sorted(
                [row.products[0], Chem.CanonSmiles(f"{alkyl}[OH2+]")])


@pytest.mark.parametrize("source,count", [("C1CO1", 1), ("CC1CO1", 2)])
def test_no_invented_face_or_duplicate_path(source, count):
    flow = generate_mechanism(source, "EtOH/H+", show=False)
    assert flow["steps"].groupby("path").size().tolist() == [3] * count
    assert all("@" not in product for product, in flow["candidates"].products)


def test_reject_site_solvent_and_retention():
    source = "C[C@H]1CO1"
    mol = Chem.MolFromSmiles(source)
    row = next(r for r in predict_reaction(source, "MeOH/H+")["candidates"].itertuples()
               if r.changes["acid_epoxide"][0] == 1)
    with pytest.raises(ValueError, match="site"):
        _acid_epoxide._path(mol, "MeOH/H+", row._replace(sites={**row.sites, 1: row.sites[2]}))
    with pytest.raises(ValueError, match="solvent"):
        _acid_epoxide._path(mol, "EtOH/H+", row)
    with pytest.raises(ValueError, match="anti product"):
        _acid_epoxide._path(mol, "MeOH/H+", row._replace(products=(Chem.CanonSmiles("C[C@H](OC)CO"),)))


@pytest.mark.parametrize("key", ["MeOH/H+", "EtOH/H+"])
def test_paired_tracks_and_cdxml(key):
    flow = generate_mechanism("CC[C@]1(C)CO1", key, show=False)
    assert flow["steps"].groupby("path").size().tolist() == [3, 3]
    for number, group in flow["steps"].groupby("path"):
        doc = ElementTree.fromstring(_cdxml(flow, number))
        assert [c.get("CurveType") for c in doc.iter("curve")] == ["8"] * 6
        for item, step in zip(doc.iter("step"), group.itertuples(), strict=True):
            assert item.get("ReactionStepAtomMap")
            for after in (False, True):
                scene = {}
                _arrow_panel(step, full=True, after=after, animation=scene)
                assert scene["image"] and not scene["single"]
                assert len(scene["tracks"]) == (0 if after else 2)
                for track in scene["tracks"]:
                    assert track["start"] != track["end"]
                    for x, y in (track["start"], track["end"]):
                        assert 0 <= x <= scene["width"] and 0 <= y <= scene["height"]
