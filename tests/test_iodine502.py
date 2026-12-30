"""Keep C2 of imidazole distinct from its electrophilic C4 and C5 sites."""
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _donors479 as d


def test_iodination_uses_succinimide_and_compares_two_sites():
    feed = "Cn1cncc1"
    reagent = "O=C1CC[13C](=O)N1I"
    residue = Chem.CanonSmiles("O=C1CC[13C](=O)N1")
    goals = [Chem.CanonSmiles(s) for s in ("Cn1cnc(I)c1", "Cn1cncc1I")]
    report = octk.reaction_outcomes(feed, d._IODO, reagent, explain=True)
    assert not report["major_outcomes"]
    assert set(report["outcomes"]) == {tuple(sorted((goal, residue))) for goal in goals}
    route = octk.plan_retrosynthesis(goals[0], [feed, reagent], max_steps=1, forward_depth=0,
        strict_stereo=True, first_match=True, stock_only=True, carbon_stock=True,
        review_competition=True, final_reaction=d._IODO, show=False)
    step, = route["steps"].itertuples()
    assert step.coproducts == (residue,) and len(step.other_products) == 1
    assert not octk.reaction_outcomes(feed, d._IODO, "II")["outcomes"]
    assert not octk.reaction_outcomes("c1ccncc1", d._IODO, reagent)["outcomes"]
