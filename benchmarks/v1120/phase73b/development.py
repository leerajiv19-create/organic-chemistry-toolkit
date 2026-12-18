"""Post-freeze structural replay. No keyed solution was available."""

import json
import sys

from rdkit import Chem, rdBase
from check import DIAGRAMS, canonical
from replay import CASES, EXTRA, HERE, OPTIONS, ROOT, digest

sys.path.insert(0, str(ROOT / "src"))
from organic_chemistry_toolkit import plan_retrosynthesis, reaction_outcomes


def main():
    assert digest("lock.json") == "0b282305e256d80ff4cd336db105150a4384d9b07654af5ff534891be0f5e0bd"
    for name, expected in json.loads((HERE / "lock.json").read_text())["frozen"].items():
        assert digest(name) == expected
    for key, (start, target, _) in CASES.items():
        stock = [start, *EXTRA]
        with rdBase.BlockLogs():
            report = plan_retrosynthesis(target, stock, **OPTIONS)
        assert report["found"], key
        validated = []
        for _, route in report["steps"].groupby("route"):
            pool = set(map(canonical, stock))
            for step in route.itertuples():
                assert set(step.inputs) <= pool and step.product == step.forward_product
                outcomes = reaction_outcomes(step.inputs[0], step.reaction, *step.inputs[1:])
                assert not outcomes["hit_match_cap"] and not outcomes["invalid_outcomes"]
                assert tuple(sorted((step.product, *step.coproducts))) in outcomes["outcomes"]
                pool.add(step.product)
            assert step.product == canonical(DIAGRAMS[key])
            assert set(step.route_origins) == {a.GetIdx() for a in Chem.MolFromSmiles(step.product).GetAtoms()
                                               if a.GetAtomicNum() == 6}
            assert all(ref[0] == "starting material" and ref[1] in set(map(canonical, stock))
                       for ref in step.route_origins.values())
            if canonical(start) in {ref[1] for ref in step.route_origins.values()}:
                validated.append(tuple(route.reaction))
        assert validated, key
        if key == "69b":
            assert ("cyclic ketone alpha acylation",) in validated
            assert any("aldol addition" in path and "PCC secondary alcohol oxidation" in path
                       for path in validated)
        print(key, "validated displayed routes:", len(validated), "limited:", report["limited"],
              "first:", " > ".join(validated[0]))


if __name__ == "__main__":
    main()
