"""Run only in the isolated AiZynthFinder interpreter."""

import json
import sys
from pathlib import Path


def _steps(node):
    for reaction in node.get("children", []):
        inputs = reaction["children"]
        for precursor in inputs:
            yield from _steps(precursor)
        yield [node["smiles"], [item["smiles"] for item in inputs]]


if __name__ == "__main__":
    from aizynthfinder.aizynthfinder import AiZynthFinder

    config = Path.home() / ".octk/aizynthfinder/config.yml"
    finder = AiZynthFinder(configfile=str(config))
    finder.expansion_policy.select(["uspto", "ringbreaker"])
    finder.filter_policy.select("uspto")
    finder.stock.select("zinc")
    finder.config.search.iteration_limit = 8
    finder.config.search.time_limit = 15
    finder.target_smiles = json.load(sys.stdin)
    finder.tree_search()
    finder.build_routes()
    routes = [
        list(_steps(tree.to_dict()))
        for tree in finder.routes.reaction_trees
        if tree.is_solved
    ]
    print(json.dumps(routes))
