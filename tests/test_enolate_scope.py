from collections import Counter

from rdkit import Chem
import pytest

import organic_chemistry_toolkit as k


def test_aldol_erases_only_reacting_donor_configuration():
    by_site = {5: [], 12: []}
    for tag in ("@", "@@"):
        substrate = f"C[Si](C)(C)O[C{tag}H](C(C)(C)C)C(=O)CC"
        rows = k.reaction_outcomes(substrate, "aldol addition", "CC=O", explain=True)["ranked_outcomes"]
        for site, sets in by_site.items():
            subset = [r for r in rows if r["why"]["changes"]["template_sites"][1] == (0, site)]
            sets.append({r["products"][0] for r in subset})
            if site == 12:
                assert Counter(r["aldol_relative"] for r in subset) == {"syn": 2, "anti": 2, None: 1}
            else:
                assert len(subset) == 1 and "@" not in subset[0]["products"][0]
    assert by_site[5][0] == by_site[5][1]
    assert by_site[12][0].isdisjoint(by_site[12][1])


def test_chiral_aldol_relationship_not_inferred_from_identical_cip_letters():
    donor = "CCC(=O)C(C)(C)O[Si](C)(C)C"
    partner = "C1CCCCC1[C@H](C)C=O"
    target = "C1CCCCC1[C@H](C)[C@H](O)[C@@H](C)C(=O)C(C)(C)O[Si](C)(C)C"
    report = k.explain_product(donor, "aldol addition", partner, product=target, return_details=True)
    assert report["ranked_outcomes"][0]["aldol_relative"] == "syn"
    assert not report["major_outcomes"]


def test_explicit_enolate_faces_do_not_depend_on_starting_alpha_tag():
    groups = []
    for tag in ("@", "@@"):
        start = f"O=C1[C{tag}H](c2ccccc2)O[C@H](C(C)(C)C)O1"
        result = k.reaction_outcomes(start, "enolate alkylation", "CCCBr", enumerate_faces=True)
        groups.append(result["outcomes"])
        assert not result["major_outcomes"]
    assert groups[0] == groups[1] and len(groups[0]) == 3
    assert (Chem.CanonSmiles("O=C1[C@@](c2ccccc2)(CCC)O[C@H](C(C)(C)C)O1"),) in groups[0]


def test_trisubstituted_enal_and_existing_geometry():
    r = k.reaction_outcomes("O=CC(C(C)C)C(O)CC(C)C", "aldol dehydration", explain=True)
    assert not r["major_outcomes"]
    assert {row.get("aldol_geometry"): row["products"][0] for row in r["ranked_outcomes"]} == {
        None: "CC(C)CC=C(C=O)C(C)C",
        "Z": Chem.CanonSmiles(r"O=C/C(C(C)C)=C\CC(C)C"),
        "E": Chem.CanonSmiles("O=C/C(C(C)C)=C/CC(C)C"),
    }
    r = k.reaction_outcomes("CC(=O)CC(O)C/C=C/C", "aldol dehydration")
    assert {g[0] for g in r["outcomes"]} == {
        Chem.CanonSmiles(f"CC(=O){d}C=C{d}C/C=C/C") for d in ("", "/")
    } | {Chem.CanonSmiles(r"CC(=O)/C=C\C/C=C/C")}


@pytest.mark.parametrize("start", ["CC(=O)CCO", "CC(=O)CC(O)(C)C", "O=C1CC(O)CCC1"])
def test_no_spurious_geometry(start):
    result = k.reaction_outcomes(start, "aldol dehydration")
    assert len(result["outcomes"]) == 1
    assert "/" not in result["outcomes"][0][0]
