"""Mapped graph checks and independent planner replay for 1,2,4-oxadiazoles."""
import unittest

from rdkit import Chem
from rdkit.Chem import rdChemReactions


import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._amidoxime import _families

_addition, _closure = _families()


def _canonical(*smiles):
    return tuple(map(Chem.CanonSmiles, smiles))


def _run(family, *smiles, reverse=False):
    mols = tuple(map(Chem.MolFromSmiles, smiles))
    if not reverse:
        observed = octk.reaction_outcomes(smiles[0], family[0], smiles[1])
        if not observed["outcomes"]:
            return []
    rxn = rdChemReactions.ReactionFromSmarts(family[2 if reverse else 1])
    results = []
    for products in rxn.RunReactants(mols):
        for product in products:
            Chem.SanitizeMol(product)
        results.append(tuple(map(Chem.MolToSmiles, products)))
    if not reverse:
        assert set(observed["outcomes"]) == {tuple(sorted(group)) for group in results}
    return results


class OxadiazoleTests(unittest.TestCase):
    def test_registry_examples(self):
        for family in (_addition, _closure):
            for rule in family[1:3]:
                self.assertEqual(rdChemReactions.ReactionFromSmarts(rule).Validate(), (0, 0))
            self.assertEqual(_run(family, *family[4]), [_canonical(*family[5])])
            self.assertEqual(_run(family, family[5][0], reverse=True), [_canonical(*family[4])])

    def test_precursors_and_independent_replay(self):
        for nitrile, intermediate, chloride, target in (
            ("N#CCc1ccccc1", "ON=C(N)Cc1ccccc1", "O=C(Cl)C(Cl)(Cl)Cl",
             "ClC(Cl)(Cl)c1nc(Cc2ccccc2)no1"),
            ("N#Cc1ccncc1", "ON=C(N)c1ccncc1", "O=C(Cl)c1ccccc1",
             "c1ccc(-c2nc(-c3ccncc3)no2)cc1"),
            ("C[C@H](F)CC#N", "C[C@H](F)CC(N)=NO", "CCC(=O)Cl",
             "C[C@H](F)Cc1noc(CC)n1"),
        ):
            with self.subTest(target=target):
                self.assertEqual(_run(_closure, target, reverse=True),
                                 [_canonical(intermediate, chloride)])
                self.assertEqual(_run(_addition, intermediate, reverse=True),
                                 [_canonical(nitrile, "NO")])
                [(actual,)] = _run(_addition, nitrile, "NO")
                self.assertEqual(actual, Chem.CanonSmiles(intermediate))
                self.assertEqual(_run(_closure, actual, chloride), [_canonical(target, "O", "Cl")])
                route = octk.plan_retrosynthesis(target, [chloride, "NO", nitrile],
                    carbon_stock=True, max_steps=2, max_nodes=30, first_match=True, show=False)
                self.assertEqual(route["steps"].reaction.tolist(), [_addition[0], _closure[0]])
                self.assertEqual(route["steps"].iloc[0]["product"], actual)

    def test_tautomer_and_ring_origins(self):
        [(amidoxime,)] = _run(_addition, "C[13C]#[15N]", "[14NH2][18OH]")
        self.assertEqual(amidoxime, Chem.CanonSmiles("C[13C]([15NH2])=[14N][18OH]"))
        self.assertNotEqual(amidoxime, Chem.CanonSmiles("C[13C](=[15NH])[14NH][18OH]"))
        [products] = _run(_closure, amidoxime, "CC[12C](=[17O])[37Cl]")
        ring = "C[13c]1[14n][18o][12c](CC)[15n]1"
        self.assertEqual(products, _canonical(ring, "[17OH2]", "[37ClH]"))
        self.assertNotEqual(products[0], Chem.CanonSmiles("C[13c]1[18o][14n][12c](CC)[15n]1"))
        # Reverse only has evidence for atoms retained by the ring.
        self.assertEqual(_run(_closure, ring, reverse=True), [_canonical(amidoxime, "CC[12C](=O)Cl")])
        self.assertEqual(_run(_addition, amidoxime, reverse=True),
                         [_canonical("C[13C]#[15N]", "[14NH2][18OH]")])

    def test_scope(self):
        for feed in ("N#CCC#N", "CC(=O)CC#N", "COC(=O)CC#N", "C=CC#N", "NC#N", "C#N"):
            self.assertFalse(_run(_addition, feed, "NO"), feed)
        for donor in ("CNO", "NOC", "[NH3+]O"):
            self.assertFalse(_run(_addition, "CC#N", donor), donor)
        for feed in ("CC(=N)NO", "CC(N)=NOC", "CC(NC)=NO", "NCCC(N)=NO",
                     "OCCC(N)=NO", "ON=C(N)CC(N)=NO", "ClC(=O)CC(N)=NO"):
            self.assertFalse(_run(_closure, feed, "CC(=O)Cl"), feed)
        for chloride in ("CC(=O)O", "COC(=O)Cl", "NC(=O)Cl", "ClC(=O)CC(=O)Cl",
                         "OCCC(=O)Cl", "NCCC(=O)Cl", "ClCC(=O)Cl"):
            self.assertFalse(_run(_closure, "CC(N)=NO", chloride), chloride)
        for ring in ("Cc1nnc(C)o1", "Cc1ncon1", "Nc1noc(C)n1", "Cc1noc(OC)n1"):
            self.assertFalse(_run(_closure, ring, reverse=True), ring)
