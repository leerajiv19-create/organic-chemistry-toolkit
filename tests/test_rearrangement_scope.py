import organic_chemistry_toolkit as k
from rdkit import Chem


BV = "Baeyer-Villiger oxidation"


def _products(report):
    assert not report["invalid_outcomes"]
    return {p for p, in report["outcomes"]}


def test_aryl_aldehyde_includes_both_migrations_without_hydrolysis_or_ranking():
    report = k.reaction_outcomes("O=Cc1ccc(Cl)cc1", BV, major_only=True)
    assert _products(report) == {"O=COc1ccc(Cl)cc1", "O=C(O)c1ccc(Cl)cc1"}
    assert not report["major_outcomes"]
    assert all(row["label"] == "unranked" for row in report["ranked_outcomes"])
    for control in ("CC=O", "O=COc1ccccc1", "O=C(O)c1ccccc1", "O=Cc1ccncc1"):
        assert not _products(k.reaction_outcomes(control, BV))


def test_aryl_aldehyde_does_not_displace_ketone_paths_or_inherit_their_ranking():
    report = k.reaction_outcomes("O=Cc1ccc(C(C)=O)cc1", BV)
    assert _products(report) == {
        "CC(=O)Oc1ccc(C=O)cc1", "COC(=O)c1ccc(C=O)cc1",
        "CC(=O)c1ccc(C(=O)O)cc1", "CC(=O)c1ccc(OC=O)cc1",
    }
    assert not report["major_outcomes"]
    ketone = k.reaction_outcomes("O=C1CC[C@H]2C(=O)C[C@H]2O1", BV)
    assert len(_products(ketone)) == 2
    assert ketone["major_outcomes"] == [(Chem.CanonSmiles("O=C1CC[C@H]2OC(=O)C[C@H]2O1"),)]


def test_ketoxime_geometry_controls_which_ring_bond_expands():
    report = k.reaction_outcomes("O=C1C(c2ccc(C)cc2)CCCC1", "oxime formation")
    anti = "O/N=C1/C(c2ccc(C)cc2)CCCC1"
    syn = r"O/N=C1\C(c2ccc(C)cc2)CCCC1"
    replay = "ON=C1C(c2ccc(C)cc2)CCCC1"
    assert _products(report) == {Chem.CanonSmiles(s) for s in (anti, syn, replay)}
    assert not report["major_outcomes"]
    for oxime, lactam in ((anti, "O=C1NC(c2ccc(C)cc2)CCCC1"), (syn, "O=C1NCCCCC1c1ccc(C)cc1")):
        assert _products(k.reaction_outcomes(Chem.CanonSmiles(oxime), "Beckmann rearrangement")) == {
            Chem.CanonSmiles(lactam)
        }


def test_oxime_geometry_is_local_and_requires_distinguishable_groups():
    assert _products(k.reaction_outcomes("CC(C)=O", "oxime formation")) == {"CC(C)=NO"}
    report = k.reaction_outcomes("C/C=C/C(=O)CC", "oxime formation")
    assert _products(report) == {Chem.CanonSmiles("C/C=C/C(CC)=N" + tail)
                                 for tail in ("O", "/O", "\\O")}


def test_disubstituted_ketene_oxygen_transfer_stops_at_alpha_lactone():
    op = "epoxidation"
    report = k.reaction_outcomes("CC(C)(C)C(=C=O)C(C)(C)C", op)
    assert _products(report) == {"CC(C)(C)C1(C(C)(C)C)OC1=O"}
    assert _products(k.reaction_outcomes("CC(C)=C=O", op)) == {"CC1(C)OC1=O"}
    for control in ("C=C=O", "CC=C=O", "CC(C)=C=C", "CCN=C=O"):
        assert not _products(k.reaction_outcomes(control, op))
