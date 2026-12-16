import organic_chemistry_toolkit as k


def test_acetal_group_boundaries(capsys):
    k.functional_groups("COC1OCCC1CO")
    output = capsys.readouterr().out
    assert "Acetal: 1" in output and "Alcohol: 1" in output and "Ether:" not in output
    k.functional_groups("OC1OCCC1")
    assert capsys.readouterr().out.strip() == "Hemiacetal: 1"
    for s in ("COC(OC)OC", "O1CCOCC1", "COCOC(C)=O"):
        k.functional_groups(s)
        assert "acetal" not in capsys.readouterr().out.lower()


def test_hybridization_detail_charge_and_bond_order():
    rows = k.hybridization("[NH3+]CC(=O)[O-]", return_details=True)["atoms"]
    assert [r["lone_pairs"] for r in rows] == [0, 0, 0, 2, 3]
    assert rows[2]["hetero_bond_order"] == 3
    assert rows[2]["orbital_geometry"] == "trigonal planar"
    assert k.hybridization("CC").size == (500, 400)


def test_vinyl_doublet_requires_one_distinct_vicinal_proton():
    def vinyl(s):
        return k.predict_h_nmr(s).query("environment == 'vinyl'").splitting.tolist()
    assert vinyl("ClC=CBr") == ["d", "d"]
    for s in ("ClC=CCl", "C=CCl", "CC=CC"):
        assert "d" not in vinyl(s)


def test_donor_and_acceptor_boundaries(capsys):
    k.reactive_sites("CP(C)C")
    assert "Trivalent phosphorus 1" in capsys.readouterr().out
    for s in ("CP(C)(C)=O", "C[P+](C)(C)C", "CC(=O)SC", "CS(=O)C"):
        k.reactive_sites(s)
        labels = capsys.readouterr().out
        assert "Trivalent phosphorus" not in labels and "Thioether" not in labels
    k.reactive_sites("CC(=[NH2+])C")
    assert "Iminium carbon 1" in capsys.readouterr().out
