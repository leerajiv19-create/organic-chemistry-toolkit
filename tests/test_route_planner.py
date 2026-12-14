import pytest
from rdkit import Chem

from organic_chemistry_toolkit import plan_retrosynthesis, reaction_outcomes


def stock(target, inventory, **kwargs):
    return plan_retrosynthesis(target, inventory, stock_only=True, show=False, **kwargs)


def test_two_branches_and_budget():
    inventory = ["CCBr", "CC#N"]
    assert not stock("CCOC(C)=O", inventory, max_steps=2)["found"]
    assert not stock("CCOC(C)=O", ["CCBr"])["found"]
    result = stock("CCOC(C)=O", inventory)
    assert result["status"] == "stock matched"
    steps = result["steps"]
    assert set(steps.reaction) == {"halide to alcohol", "nitrile hydrolysis", "esterification"}
    available = set(inventory)
    for row in steps.itertuples():
        assert set(row.inputs) <= available
        replay = reaction_outcomes(row.inputs[0], row.reaction, *row.inputs[1:])
        assert any(row.product in group for group in replay["outcomes"])
        available.add(row.product)
    assert steps.iloc[-1]["product"] == result["target"]
    limited = stock("CCOC(C)=O", inventory, max_nodes=1)
    assert limited["limited"] and limited["expanded"] == 1 and not limited["found"]


def test_ranking_and_suggestions():
    r = stock("CCOC(C)=O", ["CCO", "CC(=O)O", "CCC(C)=O"], max_steps=1)
    assert r["steps"].reaction.tolist() == ["esterification", "Baeyer-Villiger oxidation"]
    assert r["routes"].penalty.tolist() == [1, 2]
    r = plan_retrosynthesis("CCOC(C)=O", ["CCO"], top=1, max_steps=1, show=False)
    assert r["status"] == "materials needed"
    assert r["routes"].missing[0] == ("CC(=O)O",)
    assert r["found"] == 2
    assert stock("OCC", ["CCO"])["status"] == "already in stock"


@pytest.mark.parametrize(
    "target,rx", [(r"C/C=C\C", "Lindlar reduction"), ("C/C=C/C", "dissolving metal reduction")]
)
def test_geometry(target, rx):
    r = stock(target, ["CC#CC"], max_steps=1)
    assert r["steps"].reaction.tolist() == [rx]
    assert r["steps"].forward_product[0] == target


def test_single_mask_does_not_resolve_two_aldehydes():
    assert not stock("O=CCC(O)CC=O", ["O=CCC(=O)CC=O"])["found"]


def test_unresolved_and_inversion():
    target = "C[C@H](O)CC"
    assert not stock(target, ["CCC(C)=O"], max_steps=1)["found"]
    review = stock(target, ["CCC(C)=O"], max_steps=1, strict_stereo=False)
    assert review["status"] == "review stereo"
    assert review["steps"].forward_product[0] == "CCC(C)O"
    assert not stock(target, ["C[C@H](Br)CC"], max_steps=1)["found"]
    assert stock(target, ["C[C@@H](Br)CC"], max_steps=1)["status"] == "stock matched"


@pytest.mark.parametrize("target,base", [("C=CCC", "KOtBu"), ("CC=CC", "NaOEt")])
def test_elimination_conditions(target, base):
    row = stock(target, ["CC(Br)CC"], max_steps=1)["steps"].iloc[0]
    assert row.conditions.startswith(base) and row.selectivity == "favored"


@pytest.mark.parametrize(
    "target,inventory,sequence",
    [
        (
            "CC(O)CCO",
            ["O=CCCO", "C[Mg]Br"],
            ["TBS alcohol protection", "Grignard addition", "TBS deprotection"],
        ),
        (
            "CC(O)CC=O",
            ["CC(=O)CC=O"],
            ["cyclic acetal protection", "NaBH4 ketone reduction", "cyclic acetal deprotection"],
        ),
    ],
)
def test_masked_routes(target, inventory, sequence):
    assert not stock(target, inventory, max_steps=1)["found"]
    r = stock(target, inventory)
    steps = r["steps"].query("route == 1")
    assert steps.reaction.tolist() == sequence
    assert steps.check.eq("exact_match").all()
    assert steps.forward_product.iloc[-1] == Chem.MolToSmiles(Chem.MolFromSmiles(target))
    assert (
        sequence[0] not in stock(target, inventory, protection=False)["steps"].get("reaction", []).values
    )


@pytest.mark.parametrize(
    "args",
    [{"max_steps": 0}, {"max_nodes": False}, {"inventory": "CCO"}, {"top": 0}, {"protection": "False"}],
)
def test_input_limits(args):
    with pytest.raises(ValueError):
        plan_retrosynthesis("CCO", show=False, **args)
