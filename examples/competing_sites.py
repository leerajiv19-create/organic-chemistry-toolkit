"""Compare alternative capture sites without assuming a major product."""
import organic_chemistry_toolkit as octk


for substrate, template, partner in (
    ("Fc1ccc(I)cc1", "aryl iodide coupling at sulfur or nitrogen of an aminothiophenol",
     "[15NH2]c1cccc([34SH])c1"),
    ("NCCC1CCNC1", "mono-Boc protection of a secondary alkylamine and a primary amine",
     "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"),
):
    report = octk.reaction_outcomes(substrate, template, partner, explain=True)
    assert len(report["outcomes"]) == 2 and not report["major_outcomes"]
    print(template)
    for products in report["outcomes"]:
        print("One possible outcome:", products)
