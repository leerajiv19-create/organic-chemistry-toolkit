"""Worked chapter 28 syntheses. Separate inventories, no blind credit."""
import sys

from rdkit import Chem, rdBase
from replay import OPTIONS, ROOT, TARGETS

if "--baseline" in sys.argv:
    import hashlib
    wheel, = (ROOT / "build/phase71-final-dist").glob("*.whl")
    assert hashlib.sha256(wheel.read_bytes()).hexdigest() == "57930700ee60fb188d55b3d9fca3ff319e42fc24662c41abee955ff8c800dbee"
    sys.path.insert(0, str(wheel))
else:
    sys.path.insert(0, str(ROOT / "src"))

from organic_chemistry_toolkit import plan_retrosynthesis, reaction_outcomes


def check(number, stock, intermediates, **budget):
    target = TARGETS[number][0]
    with rdBase.BlockLogs():
        result = plan_retrosynthesis(target, stock, **{**OPTIONS, **budget})
    print(number, "stock:", stock, "found:", result["found"], "expanded:",
          result["expanded"], "limited:", result["limited"])
    if "--baseline" in sys.argv:
        return
    assert result["found"]
    matched = False
    for _, route in result["steps"].groupby("route"):
        available = set(map(Chem.CanonSmiles, stock))
        for step in route.itertuples():
            assert set(step.inputs) <= available and step.check == "exact_match"
            products = reaction_outcomes(step.inputs[0], step.reaction, *step.inputs[1:])["outcomes"]
            assert tuple(sorted((step.product, *step.coproducts))) in products
            available.add(step.product)
        assert step.product == Chem.CanonSmiles(target)
        if set(map(Chem.CanonSmiles, intermediates)) <= available:
            matched = True
    assert matched


if __name__ == "__main__":
    check("14", ["COc1ccc(OC)cc1", "O=C1CCC(=O)O1", "CO", "BrCC(=O)OC"],
          ["COc1ccc(OC)c(C(=O)CCC(=O)O)c1", "COc1ccc(OC)c(C(=O)CCC(=O)OC)c1",
           "COc1ccc(OC)c(C(O)(CC(=O)OC)CCC(=O)OC)c1"])
    diester = "COC(=O)C[C@H]1COC(C)(C)OC[C@H]1CC(=O)OC"
    cyclic = "O=C1C(C(=O)OC)[C@H]2COC(C)(C)OC[C@H]2C1"
    check("24", [diester], [cyclic])
    check("34", ["O=C1CCC(OCc2ccccc2)CC1", "CCOP(=O)(OCC)CC(C)=O", "C=C[Mg]Br"],
          ["CC(=O)C=C1CCC(OCc2ccccc2)CC1", "C=CC1(CC(C)=O)CCC(OCc2ccccc2)CC1",
           "O=CC1(CC(C)=O)CCC(OCc2ccccc2)CC1"])
    check("24", ["C1=CC[C@H]2COC(C)(C)OC[C@H]2C1", "CO"], [diester, cyclic],
          max_steps=5, max_nodes=300)
