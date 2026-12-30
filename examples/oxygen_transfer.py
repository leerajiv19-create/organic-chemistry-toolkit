"""Follow labelled oxygens and compare two routes to an isoxazoline."""
import organic_chemistry_toolkit as octk


if __name__ == "__main__":
    first = octk.reaction_outcomes(
        "CCSC", "sulfide to sulfoxide with a peroxyacid", "CC(=O)O[18OH]")
    assert first["outcomes"] == [("CC(=O)O", "CCS(C)=[18O]")]
    print("First portion:", first["outcomes"])
    second = octk.reaction_outcomes(
        "CCS(C)=[18O]", "sulfoxide to sulfone with a peroxyacid", "CC(=O)OO")
    assert second["outcomes"] == [("CC(=O)O", "CCS(C)(=O)=[18O]")]
    print("Second portion:", second["outcomes"])

    rings = set()
    for position in (4, 5):
        name = ("aldoxime oxidative cycloaddition with a terminal alkene "
                f"(substitution at isoxazoline C{position})")
        (ring,), = octk.reaction_outcomes("CC=NO", name, "C=CC")["outcomes"]
        print(f"Methyl at C{position}:", ring)
        rings.add(ring)
    assert len(rings) == 2
    result = octk.reaction_outcomes(
        "CC(=[18O])C=CC", "enone cyclocondensation with hydroxylamine to an isoxazoline", "NO")
    (ring, water), = result["outcomes"]
    assert ring in rings and water == "[18OH2]"
    print("Enone route:", ring, water)
