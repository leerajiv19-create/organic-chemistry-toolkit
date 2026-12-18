"""Replay the worked ch. 28 targets with the original inventory and budget."""

import json
import sys

from rdkit import Chem, rdBase

from replay import HERE, ROOT, OPTIONS, STOCK, TARGETS, digest
from score import EXPECTED

sys.path.insert(0, str(ROOT / "src"))
from organic_chemistry_toolkit import plan_retrosynthesis, reaction_outcomes


def main():
    assert digest("lock.json") == "1891e0e3eaf4be778076f6cb6980f1b10c9a9979354c5c554125ec145da6b4de"
    for name, value in json.loads((HERE / "lock.json").read_text())["frozen"].items():
        assert digest(name) == value
    for number, (target, _) in TARGETS.items():
        with rdBase.BlockLogs():
            result = plan_retrosynthesis(target, STOCK, **OPTIONS)
        ranks = [i for i, cut in enumerate(result["disconnections"].itertuples(), 1)
                 if cut.check == "exact_match" and Chem.CanonSmiles(cut.forward_product) == Chem.CanonSmiles(target)
                 and Chem.CanonSmiles(EXPECTED[number]) in map(Chem.CanonSmiles, cut.inputs)]
        print(number, "first intermediate ranks:", ranks, "routes:", result["found"],
              "expanded:", result["expanded"], "limited:", result["limited"])
        assert ranks
        for _, route in result["steps"].groupby("route") if result["found"] else []:
            available = set(map(Chem.CanonSmiles, STOCK))
            for row in route.itertuples():
                assert all(Chem.CanonSmiles(x) in available for x in row.inputs)
                outcomes = reaction_outcomes(row.inputs[0], row.reaction, *row.inputs[1:])["outcomes"]
                assert (row.product,) in outcomes and row.check == "exact_match"
                available.add(row.product)
            assert Chem.CanonSmiles(target) == row.product
    # Book order for 1: alkylation before conjugate addition, then ring closure.
    precursor = Chem.CanonSmiles("CC(=O)C(CC(=O)OCC)C(=O)OCC")
    for start, template, partner, product in [
        ("CCOC(=O)CC(C)=O", "acetoacetic ester alkylation", "BrCC(=O)OCC", precursor),
        (precursor, "Michael addition", "C=CC(C)=O", EXPECTED["1"]),
        (EXPECTED["1"], "intramolecular aldol condensation", None, TARGETS["1"][0]),
    ]:
        assert (Chem.CanonSmiles(product),) in reaction_outcomes(start, template, partner)["outcomes"]
    print("Target 1 guided book order: three exact graph replays.")


if __name__ == "__main__":
    main()
