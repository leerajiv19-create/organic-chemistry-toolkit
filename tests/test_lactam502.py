"""Focused synthetic controls for the two conditional N-substituted lactam steps."""

import unittest

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from organic_chemistry_toolkit import _lactam502 as family
from organic_chemistry_toolkit.route_planner import plan_retrosynthesis, reaction_outcomes


def _canonical(smiles):
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


class LactamTests(unittest.TestCase):
    def check_products(self, name, inputs, products):
        result = reaction_outcomes(inputs[0], name, next(iter(inputs[1:]), None), explain=True)
        self.assertEqual(result["outcomes"], [tuple(sorted(map(_canonical, products)))])
        self.assertFalse(result["major_outcomes"])
        self.assertEqual(result["ranked_outcomes"][0]["label"], "unranked")
        changes = result["ranked_outcomes"][0]["why"]["changes"]
        self.assertEqual((changes["new_atoms"], changes["omitted_atoms"]), ([], []))

    def test_examples(self):
        for name, _, inverse, _, inputs, products in family._families():
            with self.subTest(name=name):
                self.check_products(name, inputs, products)
                reverse = rdChemReactions.ReactionFromSmarts(inverse)
                proposals = reverse.RunReactants((Chem.MolFromSmiles(products[0]),))
                self.assertEqual({tuple(map(Chem.MolToSmiles, pair)) for pair in proposals},
                                 {tuple(map(_canonical, inputs))})

    def test_retained_configuration_and_isotopes(self):
        feed = "[13CH3][18O][13C](=[17O])c1ccccc1[13CH2][37Cl]"
        amine = "C[C@H]([15NH2])c1ccccc1"
        opened = "C[C@H]([15NH][13CH2]c1ccccc1[13C](=[17O])[18O][13CH3])c1ccccc1"
        closed = "C[C@H]([15N]1[13CH2]c2ccccc2[13C]1=[17O])c1ccccc1"
        self.check_products(family._SUBSTITUTIONS[0], (feed, amine), (opened, "[37ClH]"))
        self.check_products(family._CLOSURES[0], (opened,), (closed, "[13CH3][18OH]"))

    def test_aryl_amine(self):
        opened = "COC(=O)c1ccccc1CNc1ccccc1"
        self.check_products(family._SUBSTITUTIONS[1], ("COC(=O)c1ccccc1CBr", "Nc1ccccc1"),
                            (opened, "Br"))
        self.check_products(family._CLOSURES[0], (opened,), ("O=C1N(c2ccccc2)Cc2ccccc21", "CO"))

    def test_competition_and_scope(self):
        feed = "COC(=O)c1ccccc1CBr"
        for donor in ("N", "CNC", "NCCN", "NCCO", "CC(=O)N", "C[NH3+]", "NCCBr"):
            with self.subTest(donor=donor):
                self.assertFalse(reaction_outcomes(feed, family._SUBSTITUTIONS[1], donor,
                                                   explain=True)["outcomes"])
        for substrate in (
            "COC(=O)c1cccc(CBr)c1", "COC(=O)c1ccccc1C(C)Br", "CCCOC(=O)c1ccccc1CBr",
            "COC(=O)c1cc(CBr)ccc1CBr", "COC(=O)c1cc(C(=O)OC)ccc1CBr",
            "COC(=O)c1cnc(Cl)cc1CBr", "COC(=O)c1ccc(F)cc1CBr", "COC(=O)c1ccccc1CCl",
            "COC(=O)c1ccccc1-c1ccccc1CBr", "COC(=O)c1ccoc1CBr",
        ):
            with self.subTest(substrate=substrate):
                self.assertFalse(reaction_outcomes(substrate, family._SUBSTITUTIONS[1], "CN",
                                                   explain=True)["outcomes"])
        for substrate in ("CCOC(=O)c1ccccc1CNC", "COC(=O)c1ccccc1CN",
                          "COC(=O)c1ccccc1CN(C)C", "COC(=O)c1ccccc1CNCCN"):
            with self.subTest(opened=substrate):
                self.assertFalse(reaction_outcomes(substrate, family._CLOSURES[0],
                                                   explain=True)["outcomes"])

    def test_masked_second_nitrogen(self):
        feed = "COC(=O)c1ccccc1CBr"
        donor = "CC(C)(C)OC(=O)NCCN"
        opened = "CC(C)(C)OC(=O)NCCNCc1ccccc1C(=O)OC"
        closed = "CC(C)(C)OC(=O)NCCN1Cc2ccccc2C1=O"
        self.check_products(family._SUBSTITUTIONS[1], (feed, donor), (opened, "Br"))
        self.check_products(family._CLOSURES[0], (opened,), (closed, "CO"))
        for other in ("NCCN", "COC(=O)NCCN", "CC(C)(C)OC(=O)NCC(N)CN"):
            self.assertFalse(reaction_outcomes(feed, family._SUBSTITUTIONS[1], other)["outcomes"])

    def test_stock_route_replays_actual_ethyl_ester(self):
        feed = "C[13CH2][18O]C(=O)c1ccncc1C[81Br]"
        result = plan_retrosynthesis("CCN1Cc2cnccc2C1=O", (feed, "CCN"), max_steps=2,
                                     max_nodes=15, stock_only=True, carbon_stock=True,
                                     first_match=True, show=False)
        self.assertEqual(result["found"], 1)
        first, second = result["steps"].to_dict("records")
        self.assertEqual(first["inputs"], (_canonical(feed), "CCN"))
        self.assertEqual(first["reaction"], family._SUBSTITUTIONS[1])
        self.assertEqual(first["coproducts"], ("[81BrH]",))
        self.assertEqual(second["inputs"], (first["product"],))
        self.assertEqual(second["reaction"], family._CLOSURES[1])
        self.assertEqual(second["coproducts"], (_canonical("C[13CH2][18OH]"),))
        for step in (first, second):
            self.assertEqual(step["check"], "exact_match")
            self.assertEqual(step["selectivity"], "unranked")
        self.assertFalse(result["routes"].iloc[0]["outside_stock"])
