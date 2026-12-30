"""Trace two labelled oxygens and compare two drawings of a hydrazine adduct."""

import organic_chemistry_toolkit as octk


oxazole = octk.reaction_outcomes(
    "CC(=[17O])CBr", "oxazole formation from an alpha-bromo ketone and primary amide",
    "CCC(=[18O])N",
)
products, = oxazole["outcomes"]
assert "[17OH2]" in products and any("[18o]" in p for p in products)
print("Ketone oxygen in water; amide oxygen in the ring:", products)

for name in ("amidrazone formation from a nitrile and hydrazine",
             "hydrazine addition to a nitrile (imino tautomer)"):
    report = octk.reaction_outcomes("CC#[15N]", name, "NN", explain=True)
    assert not report["major_outcomes"]
    print(name, report["outcomes"])
