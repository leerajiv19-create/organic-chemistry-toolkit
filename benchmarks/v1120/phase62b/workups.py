"""Separate post-key route checks with added acidification, separation and drying."""

import sys

from rdkit import Chem

from freeze import ROOT, REQUESTS
from score import KEY, grade, groups

sys.path.insert(0, str(ROOT / "src"))
from organic_chemistry_toolkit import predict_reaction


def check(item):
    start, steps, (last, solvent, partner) = REQUESTS[item]
    base, activation = steps.split("|")
    hydrolysis = predict_reaction(start, base + " then HCl", "water")
    fragments, = hydrolysis["candidates"].products
    acid_group = Chem.MolFromSmarts("C(=O)[OH]")
    acid, = [s for s in fragments if Chem.MolFromSmiles(s).HasSubstructMatch(acid_group)]
    # Isolate and dry the acid. Do not feed the complete aqueous mixture to SOCl2.
    (chloride,), = predict_reaction(acid, activation)["candidates"].products
    result = predict_reaction(chloride, last, solvent, second=partner)
    if groups(result["candidates"].products, True) != groups([(KEY[item],)], True):
        raise ValueError(f"Unexpected endpoint for {item}")
    print(item, fragments, "-> isolated dry acid", acid, "->", chloride, "->", KEY[item])


if __name__ == "__main__":
    list(grade())  # Verify the original lock.
    for item in ("88i", "94b"):
        check(item)
