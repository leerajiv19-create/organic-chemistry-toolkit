"""Warren & Wyatt ch. 21 worked-example probes. No new blind coverage.

Run with --wheel path/to/wheel.whl for a previous version or without for source.
"""
import argparse
import sys
from pathlib import Path

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

parser = argparse.ArgumentParser()
parser.add_argument("--wheel", type=Path)
args = parser.parse_args()
sys.path.insert(0, str(args.wheel or Path(__file__).resolve().parents[2] / "src"))

from organic_chemistry_toolkit import generate_mechanism, plan_retrosynthesis, reaction_outcomes

DRY = "intramolecular aldol condensation"
CASES = (
    ("simple methyl", "CC(C)=O", "C=CC(C)=O", "CC(=O)CCCC(C)=O", "CC1=CC(=O)CCC1"),
    ("simple ethyl", "CC(C)=O", "C=CC(=O)CC", "CCC(=O)CCCC(C)=O", "CCC1=CC(=O)CCC1"),
    ("73", "CC1C(=O)CCCC1=O", "C=CC(C)=O", "CC(=O)CCC1(C)C(=O)CCCC1=O",
     "CC12CCC(=O)C=C1CCCC2=O"),
    ("82", "CCOC(=O)CC(C)=O", "O=C(C=Cc1ccccc1)c1ccccc1",
     "CCOC(=O)C(C(C)=O)C(CC(=O)c1ccccc1)c1ccccc1", "CCOC(=O)C1C(=O)C=C(c2ccccc2)CC1c1ccccc1"),
)


def main():
    for label, donor, acceptor, intermediate, target in CASES:
        stock = tuple(map(Chem.CanonSmiles, (donor, acceptor)))
        intermediate, target = map(Chem.CanonSmiles, (intermediate, target))
        assert len({CalcMolFormula(Chem.MolFromSmiles(s)) for s in (
            ".".join(stock), intermediate, target + ".O")}) == 1
        assert (intermediate,) in reaction_outcomes(stock[0], "Michael addition", stock[1])["outcomes"]
        routes = plan_retrosynthesis(target, stock, max_steps=2, carbon_stock=True, stock_only=True,
                                     forward_depth=0, show=False)
        exact = False
        if routes["found"]:
            for _, group in routes["steps"].groupby("route"):
                if group.reaction.tolist() == ["Michael addition", DRY]:
                    exact |= (group.check.eq("exact_match").all()
                              and group.forward_product.tolist() == [intermediate, target]
                              and group.inputs.tolist() == [stock, (intermediate,)])
        flow = generate_mechanism(intermediate, DRY, show=False)
        paths = [r.Index + 1 for r in flow["candidates"].itertuples() if r.products == (target,)]
        for path in paths:
            steps = flow["steps"][flow["steps"].path == path]
            assert len(steps) == 5 and steps.independent_electrons.eq("pass").all()
        print(label, "guided closure:", bool(paths), "two-step reverse search:", exact,
              "limit:", routes["limited"])


if __name__ == "__main__":
    main()
