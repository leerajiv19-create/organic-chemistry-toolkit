"""Trace a ring opening and compare two ways to close an isoxazole."""
import organic_chemistry_toolkit as octk


opening = octk.reaction_outcomes(
    "C[C@H]1C[18O]1", "terminal epoxide opening with a secondary dialkylamine", "C[15NH]C")
assert opening["outcomes"] == [("C[C@H]([18OH])C[15N](C)C",)]
print("The epoxide oxygen becomes the alcohol oxygen:", opening["outcomes"])

closure = octk.reaction_outcomes(
    "CCC(=O)CC(C)=O", "isoxazole from a 1,3-diketone and hydroxylamine", "[15NH2][18OH]")
assert len(closure["outcomes"]) == 2 and not closure["major_outcomes"]
for ring, water, second_water in closure["outcomes"]:
    assert water == second_water == "O"
    print("Find the ethyl group relative to nitrogen-15:", ring)

coupling = octk.reaction_outcomes(
    "FC(F)(F)S(=O)(=O)Oc1ccccc1", "Sonogashira coupling with an aryl triflate", "C#CCO")
assert coupling["outcomes"] == [("O=S(=O)(O)C(F)(F)F", "OCC#Cc1ccccc1")]
print("The CF3 carbon leaves with the triflate:", coupling["outcomes"])
