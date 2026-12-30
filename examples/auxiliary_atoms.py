"""Track the incoming alcohol oxygen and recover the chiral auxiliary."""
import organic_chemistry_toolkit as octk


feed = "CC[C@H](C)C(=O)N1C(=O)OC[C@@H]1Cc1ccccc1"
report = octk.reaction_outcomes(feed, "N-acyl oxazolidinone methanolysis", "C[18OH]")
products, = report["outcomes"]
ester, = [p for p in products if "[18O]" in p]
auxiliary, = [p for p in products if "N" in p]
assert "[18O]" not in auxiliary
print("Ester with the alcohol oxygen:", ester)
print("Recovered auxiliary:", auxiliary)
