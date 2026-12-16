"""Separate prediction, ranking and electron replay for Clayden 32.9 (PDF 360)."""

from rdkit import Chem
import organic_chemistry_toolkit as k
from phase3_snapshot import snapshot


def run():
    core = "C[C@@]12CCCC[C@H]1CC"
    for end, product in (("[C@@H]3[C@H]2O3", "[C@@H](O)[C@@H]2C#N"),
                         ("[C@H]3[C@@H]2O3", "[C@@H](C#N)[C@@H]2O")):
        start = core + end
        expected = Chem.CanonSmiles(core + product)
        report = k.predict_reaction(start, "NaCN")
        mechanism = k.generate_mechanism(start, "NaCN", show=False)
        paths = set()
        if not mechanism["steps"].empty:
            for _, steps in mechanism["steps"].groupby("path"):
                if len(steps) == 2 and steps.verified.all():
                    paths.update(Chem.CanonSmiles(s) for s in steps.iloc[-1].after.split("."))
        yield (start, expected, (expected,) in report["candidates"].products.tolist(),
               report["favored"] == (expected,), expected in paths)


if __name__ == "__main__":
    snapshot(__file__, run(), ["substrate", "expected"],
             ["exact_candidate", "unique_favored", "verified_endpoint"])
