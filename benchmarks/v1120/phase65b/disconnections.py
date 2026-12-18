"""Warren & Wyatt ch. 18: instantiated teaching examples, not blind questions."""
import sys
from pathlib import Path

from rdkit import Chem

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "src"))
from organic_chemistry_toolkit import plan_retrosynthesis


if __name__ == "__main__":
    for target, partner, operation in (
        ("CC(=O)CC(O)C", "CC=O", "aldol addition"),
        ("CC(=O)CCCC(C)=O", "C=CC(C)=O", "Michael addition"),
    ):
        stock = ("CC(C)=O", partner)
        result = plan_retrosynthesis(target, stock, max_steps=1, stock_only=True, show=False)
        assert any(row.inputs == stock and row.reaction == operation and row.check == "exact_match"
                   and Chem.CanonSmiles(row.forward_product) == Chem.CanonSmiles(target)
                   for row in result["steps"].itertuples()), target
        print(operation, "exact stock and forward replay")
