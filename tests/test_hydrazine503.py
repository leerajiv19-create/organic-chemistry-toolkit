"""Synthetic controls for hydrazine capture and vicinal azine closure."""

import unittest

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from organic_chemistry_toolkit import _hydrazine503 as family
from organic_chemistry_toolkit.route_planner import plan_retrosynthesis, reaction_outcomes


def _canonical(smiles):
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def _reverse(name, target):
    inverse = next(row[2] for row in family._families() if row[0] == name)
    rxn = rdChemReactions.ReactionFromSmarts(inverse)
    proposals = set()
    for feeds in rxn.RunReactants((Chem.MolFromSmiles(target),)):
        for mol in feeds:
            Chem.SanitizeMol(mol)
        proposals.add(tuple(map(Chem.MolToSmiles, feeds)))
    return proposals


class HydrazineTests(unittest.TestCase):
    def check(self, name, feeds, *groups):
        result = reaction_outcomes(feeds[0], name, *feeds[1:], explain=True)
        self.assertEqual(set(result["outcomes"]),
                         {tuple(sorted(map(_canonical, group))) for group in groups})
        self.assertFalse(result["major_outcomes"])
        for item in result["ranked_outcomes"]:
            self.assertEqual(item["label"], "unranked")
            changes = item["why"]["changes"]
            self.assertEqual((changes["new_atoms"], changes["omitted_atoms"]), ([], []))
        for group in groups:
            # Reverse from the heterocycle alone cannot infer a lost oxygen label.
            restored = tuple(_canonical(s.replace("[18O]", "O")) for s in feeds)
            self.assertEqual(_reverse(name, group[0]), {restored})

    def test_examples_and_stock_replay(self):
        for name, _, _, _, feeds, group in family._families():
            with self.subTest(name=name):
                self.check(name, feeds, group)
                plan = plan_retrosynthesis(group[0], feeds, max_steps=1, max_nodes=15,
                                           stock_only=True, carbon_stock=True,
                                           first_match=True, show=False)
                self.assertEqual(plan["found"], 1)
                step, = plan["steps"].to_dict("records")
                self.assertEqual(step["reaction"], name)
                self.assertEqual(step["inputs"], tuple(map(_canonical, feeds)))
                self.assertEqual(step["check"], "exact_match")
                self.assertEqual(step["selectivity"], "unranked")
                self.assertFalse(plan["routes"].iloc[0]["outside_stock"])

    def test_nitrile_and_both_hydrazine_ends(self):
        feeds = ("C[C@H](F)[13C]#[15N]", "[15NH2]N")
        self.check(family._ADDITION, feeds, ("C[C@H](F)[13C]([15NH2])=[15N]N",),
                   ("C[C@H](F)[13C]([15NH2])=N[15NH2]",))
        self.check(family._IMINO, feeds, ("C[C@H](F)[13C](=[15NH])[15NH]N",),
                   ("C[C@H](F)[13C](=[15NH])N[15NH2]",))

    def test_non_equivalent_sites(self):
        self.check(family._ADDITION, ("N#CC(C)CCC#N", "NN"),
                   ("NN=C(N)C(C)CCC#N",),
                   ("N#CC(C)CCC(N)=NN",))
        self.check(family._CLOSURE, ("CC(=O)NNc1nc(C)ccn1",),
                   ("Cc1ccn2c(C)nnc2n1", "O"), ("Cc1ccnc2nnc(C)n12", "O"))

    def test_strict_replay_rejects_unsupported_geometry_or_wrong_stock(self):
        for target, feeds in (
            ("C/C(N)=N/N", ("CC#N", "NN")),
            ("C/C(N)=N\\N", ("CC#N", "NN")),
            ("CC([15NH2])=NN", ("CC#N", "[15NH2]N")),
            ("C[C@@H](F)c1nnc2ccccn12", ("C[C@H](F)C(=O)NNc1ccccn1",)),
        ):
            with self.subTest(target=target):
                plan = plan_retrosynthesis(target, feeds, max_steps=1, max_nodes=15,
                                           stock_only=True, carbon_stock=True,
                                           first_match=True, show=False)
                self.assertFalse(plan["found"])

    def test_oxygen_and_ring_destinations(self):
        self.check(family._CLOSURE, ("C[C@H](F)[13C](=[18O])[15NH]N[13c]1cccc[15n]1",),
                   ("C[C@H](F)[13c]1[15n]n[13c]2cccc[15n]12", "[18OH2]"))
        self.check(family._CLOSURE, ("O=CNNc1ccccn1",), ("c1ccn2cnnc2c1", "O"))
        self.check(family._CLOSURE, ("O=C(c1ccccc1)N[15NH]c1ccc2ccccc2n1",),
                   ("c1ccccc1-c1n[15n]c2ccc3ccccc3n12", "O"))

    def test_single_protected_dialkylamine(self):
        mask = "CC(C)(C)OC(=O)N1CC[C@@H]("
        self.check(family._IMINO, (mask + "C#N)C1", "NN"), (mask + "C(=N)NN)C1",))
        for feed in ("COC(=O)N1CCC(C#N)C1", "CC(C)(C)OC(=O)N1CCC(C#N)C1=O",
                     "CC(C)(C)OC(=O)CCC#N"):
            self.check(family._IMINO, (feed, "NN"))

    def test_scope(self):
        for name in (family._ADDITION, family._IMINO):
            for partner in ("CNN", "NO", "N", "[NH3+]N", "NNC(=O)C"):
                self.check(name, ("CC#N", partner))
            for feed in ("NC#N", "OC#N", "C=CC#N", "CC(=O)CC#N", "COC(=O)CC#N",
                         "N#Cc1ccccc1F", "N#Cc1ncccc1Cl", "N#CCCBr"):
                self.check(name, (feed, "NN"))
        for feed in ("CC(=O)NNc1cccnc1", "CC(=O)NNc1ccncc1", "CC(=O)NNc1ccccc1",
                     "CC(=O)NNc1nccs1", "CC(=O)N(N)c1ccccn1", "CC(=O)NNCc1ccccn1",
                     "CC(=O)N(C)Nc1ccccn1", "COC(=O)NNc1ccccn1", "NC(=O)NNc1ccccn1",
                     "CC(=O)NNc1cc(C=O)ccn1", "CC(=O)NNc1cc(C#N)ccn1"):
            self.check(family._CLOSURE, (feed,))
        self.assertFalse(_reverse(family._CLOSURE, "Cc1nnc[nH]1"))
