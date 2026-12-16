"""Reagent, ranking and arrow checks. Shift probes are alternatives, not preferred targets."""

from rdkit import Chem
import organic_chemistry_toolkit as k
from phase3_snapshot import snapshot


CASES = [
    ("B498 inferred", "CCC(C)O", "HBr", "CCC(C)Br", "Protonate the alcohol"),
    ("S189 direct", "CC(C)C=C", "HCl", "CC(C)C(Cl)C", "Chloride captures"),
    ("C998 peroxide", "C=C(C)C", "HBr/ROOR", "CC(C)CBr", "abstracts H"),
    ("supplemental hydride", "CC(C)C=C", "HCl", "CCC(C)(C)Cl", "hydride shift"),
    ("supplemental methyl", "CC(C)(C)C=C", "HBr", "CC(C)C(C)(C)Br", "methyl shift"),
    ("CHMB41 7", "CC(C)C(Br)CC", "H2O", "CC(C)(O)CCC", "hydride shift"),
    ("CHMB41 13", "C=C1C=CCCC1", "HCl (thermodynamic)", "CC1=CC(Cl)CCC1", "Remote halide"),
    ("CHMB41 27a", "CCC(c1ccccc1)C(Cl)C", "MeOH", "CCC(OC)(CC)c1ccccc1", "hydride shift"),
]


def run():
    for ref, substrate, reagent, answer, action in CASES:
        expected = Chem.CanonSmiles(answer)
        result = k.predict_reaction(substrate, reagent)
        replay = False
        try:
            steps = k.generate_mechanism(substrate, reagent, show=False)["steps"]
        except ValueError as exc:
            if not str(exc).startswith("Supported reagents:"):
                raise
        else:
            if not steps.empty:
                for _, path in steps.groupby("path"):
                    if (expected in Chem.CanonSmiles(path.iloc[-1].after).split(".")
                            and any(action in title for title in path.action)
                            and path.verified.all() and path.electrons.nunique() == 1
                            and path.after.tolist()[:-1] == path.before.tolist()[1:]):
                        replay = True
        yield (ref, substrate, reagent, expected, action,
               (expected,) in result["candidates"].products.tolist(),
               result["favored"] == (expected,), replay)


if __name__ == "__main__":
    snapshot(__file__, run(), ["reference", "substrate", "reagent", "expected", "action"],
             ["candidate", "unique_favored", "verified_path"])
