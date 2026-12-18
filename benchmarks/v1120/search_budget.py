"""Compare guided search effort on worked examples with a fixed node cap."""

from hashlib import sha256
from pathlib import Path
import sys

from rdkit import Chem, rdBase

ROOT = Path(__file__).resolve().parents[2]
if "--baseline" in sys.argv:
    wheel, = (ROOT / "build/phase72-final-dist").glob("*.whl")
    assert sha256(wheel.read_bytes()).hexdigest() == "8a682067dfbd3c976bce252fbb790d988b353b7fbd6b34c15b5f483ead43eb86"
    sys.path.insert(0, str(wheel))
else:
    sys.path.insert(0, str(ROOT / "src"))
from organic_chemistry_toolkit import plan_retrosynthesis, reaction_outcomes
from phase71b.replay import TARGETS, OPTIONS


def main():
    cases = [
        ("14", ["COc1ccc(OC)cc1", "O=C1CCC(=O)O1", "CO", "BrCC(=O)OC"], 4),
        ("24", ["C1=CC[C@H]2COC(C)(C)OC[C@H]2C1", "CO"], 5),
        ("34", ["O=C1CCC(OCc2ccccc2)CC1", "CCOP(=O)(OCC)CC(C)=O", "C=C[Mg]Br"], 4),
    ]
    for case, stock, steps in cases:
        target = TARGETS[case][0]
        for budget in (25, 50):
            options = dict(OPTIONS, search="guided", max_steps=steps, max_nodes=budget)
            with rdBase.BlockLogs():
                report = plan_retrosynthesis(target, stock, **options)
            print(case, budget, report["found"], report["expanded"], report["limited"])
            if not report["found"]:
                continue
            for _, route in report["steps"].groupby("route"):
                available = set(map(Chem.CanonSmiles, stock))
                for step in route.itertuples():
                    assert set(step.inputs) <= available
                    group = tuple(sorted((step.product, *step.coproducts)))
                    assert group in reaction_outcomes(step.inputs[0], step.reaction, *step.inputs[1:])["outcomes"]
                    available.add(step.product)
                assert step.product == Chem.CanonSmiles(target)
                assert all(ref[0] == "starting material" and ref[1] in set(map(Chem.CanonSmiles, stock))
                           for ref in step.route_origins.values())


if __name__ == "__main__":
    main()
