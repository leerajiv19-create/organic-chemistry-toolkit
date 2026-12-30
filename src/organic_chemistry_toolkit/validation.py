from rdkit import Chem
from . import __version__
import numpy as np
import networkx as nx
from .reactions import (
    _RETRO_TEMPLATES,
    _stereo_check,
    aromatic_directing,
    elimination_products,
    reaction_products,
    reaction_yield,
    retrosynthesis,
)
from .planning import _syn_key, explain_product, multistep_synthesis, plan_synthesis, reaction_outcomes
from .stereochemistry import assign_ez, chair_analysis, conformer_population, meso_check
from .registry import compatibility_report, reaction_registry, validate_chemistry
from .spectroscopy import (
    cosy,
    dept_spectrum,
    formula_from_mass,
    hmbc,
    hsqc,
    isotope_pattern,
    predict_c_nmr,
    predict_h_nmr,
)
from .laboratory import dilution, extraction_efficiency, overall_yield, uncertainty
from .practice import (
    functional_group_quiz,
    mechanism_quiz,
    spectroscopy_quiz,
    stereochemistry_quiz,
    synthesis_quiz,
)
from .core import molecule
from .acidity import protonation_states, titration_curve
from .routes import retrosynthesis_tree


def synthesis_regression_tests():
    """Offline checks for the toolkit's substitution, bromination, and ranking rules."""

    def products(smiles, reaction, **kwargs):
        return {group[0] for group in reaction_outcomes(smiles, reaction, **kwargs)["outcomes"]}

    def cip_signatures(output):
        return {
            tuple(sorted(label for _, label in Chem.FindMolChiralCenters(Chem.MolFromSmiles(s))))
            for s in output
        }

    # SN2: primary reacts, tertiary and vinylic sites do not. A defined
    # secondary stereocenter inverts; an undefined one stays unspecified.
    assert products("CCBr", "halide to alcohol") == {"CCO"}
    assert not products("CC(C)(C)Br", "halide to alcohol")
    assert not products("C=CBr", "halide to alcohol")
    assert not products("CC(C)(C)I", "halide to nitrile")
    assert products("C[C@H](Br)CC", "halide to alcohol") == {_syn_key(molecule("C[C@@H](O)CC"))}
    assert products("C[C@H](Br)CC", "halide to nitrile") == {_syn_key(molecule("C[C@@H](C#N)CC"))}
    assert products("CC(Br)CC", "halide to alcohol") == {"CCC(C)O"}
    assert not products("CC(C)(C)OS(C)(=O)=O", "sulfonate to bromide")
    assert products("C[C@H](OS(C)(=O)=O)CC", "sulfonate to bromide") == {
        _syn_key(molecule("C[C@@H](Br)CC"))
    }
    assert products("CCO", "Williamson ether synthesis", second="[2H][C@H](Br)C") == {
        _syn_key(molecule("[2H][C@@H](OCC)C"))
    }

    # Anti and syn stereospecific alkene additions:
    # - anti (bromination, alkene chlorination): trans -> meso, cis -> enantiomers
    # - syn (dihydroxylation, epoxidation): cis -> meso, trans -> enantiomers
    trans = products("C/C=C/C", "bromination")
    cis = products("C/C=C\\C", "bromination")
    assert len(trans) == 1 and cip_signatures(trans) == {("R", "S")}
    assert len(cis) == 2 and cip_signatures(cis) == {("R", "R"), ("S", "S")}
    assert products("CC=CC", "bromination") == {"CC(Br)C(C)Br"}
    assert cip_signatures(products("CC=C", "bromination")) == {("R",), ("S",)}
    assert products("C=C", "bromination") == {"BrCCBr"}
    assert cip_signatures(products("C1=CCCCC1", "bromination")) == {("R", "R"), ("S", "S")}
    assert not products("CCC", "bromination")
    assert reaction_products("C/C=C/C", "alkene bromination", return_details=True)["outcomes"] == [
        (next(iter(trans)),)
    ]

    assert len(products("C/C=C/C", "alkene chlorination")) == 1
    assert cip_signatures(products("C/C=C/C", "alkene chlorination")) == {("R", "S")}
    assert cip_signatures(products("C/C=C\\C", "alkene chlorination")) == {("R", "R"), ("S", "S")}

    assert cip_signatures(products("C/C=C\\C", "dihydroxylation")) == {("R", "S")}
    assert cip_signatures(products("C/C=C/C", "dihydroxylation")) == {("R", "R"), ("S", "S")}
    assert cip_signatures(products("C1=CCCCC1", "dihydroxylation")) == {("R", "S")}

    assert cip_signatures(products("C/C=C\\C", "epoxidation")) == {("R", "S")}
    assert cip_signatures(products("C/C=C/C", "epoxidation")) == {("R", "R"), ("S", "S")}
    assert cip_signatures(products("C1=CCCCC1", "epoxidation")) == {("R", "S")}
    assert reaction_products("C/C=C\\C", "alkene epoxidation", return_details=True)["outcomes"] == [
        (next(iter(products("C/C=C\\C", "epoxidation"))),)
    ]

    # HBr leaves both openings unranked; hydride prefers the less substituted carbon.
    bromide = reaction_outcomes("CC1CO1", "epoxide bromide opening", major_only=True)
    assert not bromide["major_outcomes"]
    assert set(bromide["outcomes"]) == {("CC(Br)CO",), ("CC(O)CBr",)}
    assert reaction_outcomes("CC1CO1", "epoxide reduction", major_only=True)["outcomes"] == [
        (_syn_key(molecule("CC(O)C")),)
    ]

    # Check which carbon inverts, not just which carbon gets bromine.
    # The opposite enantiomer must give the opposite chiral products.
    for epoxide, inverted, retained in (
        ("C[C@H]1CO1", "C[C@@H](Br)CO", "C[C@H](O)CBr"),
        ("C[C@@H]1CO1", "C[C@H](Br)CO", "C[C@@H](O)CBr"),
    ):
        report = reaction_outcomes(epoxide, "epoxide bromide opening")
        assert not report["major_outcomes"]
        assert {group[0] for group in report["outcomes"]} == {
            _syn_key(molecule(inverted)),
            _syn_key(molecule(retained)),
        }
    # An unspecified starting configuration must not become a single enantiomer.
    assert products("CC1CO1", "epoxide bromide opening") == {"CC(Br)CO", "CC(O)CBr"}

    # Retrosynthesis forward check and Friedel-Crafts deactivation guard
    assert reaction_outcomes("O=[N+]([O-])c1ccccc1", "Friedel-Crafts acetylation")["blocked"] is True
    retro_cl = retrosynthesis("CCCl", return_details=True)
    assert any(
        c["forward_reaction"] == "alcohol to chloride" and c["forward_compatible"] is True
        for c in retro_cl
    )

    # Unranked is not a tie for major. major_only must not silently remove
    # all products when the model has no evidence for a preference.
    unranked = reaction_outcomes("C/C=C\\C", "bromination", major_only=True)
    assert len(unranked["outcomes"]) == 2 and unranked["major_outcomes"] == []
    assert all(
        row["label"] == "unranked" and row["score"] is None for row in unranked["ranked_outcomes"]
    )
    ranked = reaction_outcomes("CC=C", "alkene hydration")
    assert ranked["major_outcomes"] == [("CC(C)O",)]
    assert {row["label"] for row in ranked["ranked_outcomes"]} == {"major", "minor"}
    assert (
        reaction_outcomes("CC=C", "alkene hydration", major_only=True)["outcomes"]
        == ranked["major_outcomes"]
    )
    print(
        "Synthesis regression tests passed (SN2, anti/syn alkene additions, epoxide selectivity, and ranking)."
    )


def synthesis_explanation_tests():
    """Check general atom tracing, per-product ranking, and failure explanations."""
    report = explain_product("C[C@H]1CO1", "epoxide bromide opening", return_details=True)
    assert all(row["label"] == "unranked" for row in report["ranked_outcomes"])
    why = next(row["why"] for row in report["ranked_outcomes"]
               if row["products"] == (_syn_key(molecule("C[C@@H](Br)CO")),))
    assert "opens the epoxide at C[1]" in why["site_explanation"]
    assert "has 2 carbon neighbor(s)" in why["site_explanation"]
    assert 1 in why["changes"]["input_atom_highlights"][0]
    assert any("new Br" in " ".join(b["atoms"]) for b in why["changes"]["formed_bonds"])
    assert any("O[" in " ".join(b["atoms"]) for b in why["changes"]["broken_bonds"])
    assert any(code.startswith("R ") for code in why["encoded_stereochemistry"][0]["tetrahedral"])

    # Product-specific explanations can still show a minor result.
    hydration = explain_product(
        "CC=C", "alkene hydration", product="CCCO", major_only=True, return_details=True
    )
    assert hydration["outcomes"] == [("CCCO",)]
    assert hydration["ranked_outcomes"][0]["label"] == "minor"
    assert hydration["ranked_outcomes"][0]["why"]["changes"]["changed_bonds"]

    # A connected product can originate in two separate reactants.
    ester = explain_product("CC(=O)O", "esterification", second="CCO", return_details=True)
    trace = ester["ranked_outcomes"][0]["why"]["changes"]
    assert trace["available"] and all(trace["input_atom_highlights"])
    assert any({"input 1", "input 2"} == {a[-7:] for a in b["atoms"]} for b in trace["formed_bonds"])

    hydrolysis = explain_product("CCOC(C)=O", "ester hydrolysis", product="CCO", return_details=True)
    assert hydrolysis["outcomes"] == [("CC(=O)O", "CCO")]
    assert "Only one changed product set" in hydrolysis["ranked_outcomes"][0]["why"]["ranking"]
    no_ranking = explain_product("C/C=C\\C", "alkene bromination", return_details=True)
    assert not no_ranking["major_outcomes"]
    assert all("does not distinguish" in row["why"]["ranking"] for row in no_ranking["ranked_outcomes"])
    assert explain_product("O=[N+]([O-])c1ccccc1", "Friedel-Crafts acetylation", return_details=True)[
        "blocked_reasons"
    ]
    assert not explain_product("CCC", "bromination", return_details=True)["outcomes"]
    assert not explain_product("CC=C", "alkene hydration", product="CCO", return_details=True)[
        "outcomes"
    ]
    assert reaction_outcomes("CCO", "primary alcohol to aldehyde", explain=True)["ranked_outcomes"][0][
        "why"
    ]["changes"]["available"]
    assert "why" not in reaction_outcomes("CCO", "primary alcohol to aldehyde")["ranked_outcomes"][0]
    stereo = explain_product("CC#CC", "Lindlar reduction", return_details=True)
    assert stereo["ranked_outcomes"][0]["why"]["encoded_stereochemistry"][0]["double_bonds"][
        0
    ].startswith("Z ")
    print("Product explanation tests passed.")


def synthesis_improvement_tests():
    """Verify chiral oxidation fix, coupling planning, multistep couplings, and expanded retro/elimination."""
    # 1. Chiral secondary alcohol oxidation & retrosynthesis (no explicit valence 5 error)
    assert reaction_outcomes("C[C@H](O)CC", "secondary alcohol to ketone")["outcomes"] == [("CCC(C)=O",)]
    assert reaction_outcomes("C[C@H](O)CC", "PCC secondary alcohol oxidation")["outcomes"] == [
        ("CCC(C)=O",)
    ]
    retro_chiral = retrosynthesis("C[C@H](O)CC", compatible_only=True, return_details=True)
    assert any(
        c["forward_reaction"] == "NaBH4 ketone reduction" and c["precursors"] == ("CCC(C)=O",)
        for c in retro_chiral
    )

    # 2. plan_synthesis with reactions=None and reagents=[...] activates coupling_library
    suzuki_graph = plan_synthesis(
        "Brc1ccccc1", "c1ccc(-c2ccccc2)cc1", max_steps=1, reagents=["OB(O)c1ccccc1"], show=False
    )
    assert suzuki_graph.graph["path"] == ["Brc1ccccc1", "c1ccc(-c2ccccc2)cc1"]

    # 3. multistep_synthesis with coupling tuple and auto_major
    ms_coupling = multistep_synthesis(
        "CCO",
        ["primary alcohol to aldehyde", ("Grignard addition", "C[Mg]Br")],
        return_details=True,
    )
    assert ms_coupling["status"] == "complete"
    assert ms_coupling["final_smiles"] == "CC(C)O"

    ms_auto = multistep_synthesis(
        "CC=C",
        ["alkene hydration", "secondary alcohol to ketone"],
        auto_major=True,
        return_details=True,
    )
    assert ms_auto["status"] == "complete"
    assert ms_auto["final_smiles"] == "CC(C)=O"

    # 4. Expanded retrosynthesis coverage with forward verification
    assert any(
        c["forward_reaction"] == "Williamson ether synthesis"
        for c in retrosynthesis("CCOC", compatible_only=True, return_details=True)
    )
    assert any(
        c["forward_reaction"] == "Wittig reaction"
        for c in retrosynthesis("CC=CC", compatible_only=True, return_details=True)
    )
    assert any(
        c["forward_reaction"] == "Friedel-Crafts acetylation"
        for c in retrosynthesis("CC(=O)c1ccccc1", compatible_only=True, return_details=True)
    )

    # 5. elimination_products Zaitsev vs Hofmann + epoxide methanol opening selectivity
    zaitsev = elimination_products("CC(Br)CC", return_details=True)
    hofmann = elimination_products("CC(Br)CC", bulky_base=True, return_details=True)
    assert zaitsev[0]["smiles"] == "CC=CC" and hofmann[0]["smiles"] == "C=CCC"
    assert reaction_outcomes("CC1CO1", "epoxide methanol opening", major_only=True)["outcomes"] == [
        ("COC(C)CO",)
    ]

    # 6. reaction_products consistency & reaction_yield/aromatic_directing return_details
    assert reaction_products("CC1CO1", "epoxide bromide opening", return_details=True)["selectivity"]
    y = reaction_yield([("CCO", 4.6, 1)], "CC=O", return_details=True)
    assert y["limiting_reagent"] == "CCO" and y["theoretical_yield_g"] > 4.0
    ad = aromatic_directing("c1ccccc1-c2ccccc2", return_details=True)
    assert any(grp == "Aryl" for grp, _, _ in ad["directors"])
    print("Synthesis improvement tests passed.")


def toolkit_tests():
    """Run chemistry checks and cross-check route, spectroscopy, conformation, speciation and lab calculations."""
    audit = validate_chemistry()
    checks = audit["checks"]
    assert checks.Passed.all(), checks[~checks.Passed]
    assert not any(audit["template_validation"])
    assert not audit["missing_conditions"]
    assert _stereo_check("CCC(C)O", "CC[C@H](C)O") == "stereochemistry_unspecified"
    assert _stereo_check("CC[C@@H](C)O", "CC[C@H](C)O") == "stereochemistry_mismatch"
    assert plan_synthesis("CC=C", "CCCO", max_nodes=2, reactions=["alkene hydration"], show=False).graph[
        "path"
    ] == ["C=CC", "CCCO"]
    routes = plan_synthesis(
        "CCO",
        "CC=O",
        reactions=["primary alcohol to aldehyde", "PCC primary alcohol oxidation"],
        top_n=2,
        strategy="balanced",
        show=False,
    ).graph["routes"]
    assert len(routes) == 2 and routes[0]["steps"] != routes[1]["steps"]
    tree = retrosynthesis_tree("CCOC(C)=O", depth=1, inventory=["CCO"], show=False)
    assert nx.is_directed_acyclic_graph(tree) and tree.nodes["CCO"]["in_stock"]
    assert compatibility_report("OCCO", "primary alcohol to aldehyde")["sites"][0]["competing"]
    ester = "CCOC(C)=O"
    assert predict_h_nmr(ester).H.sum() == 8 and len(predict_c_nmr(ester)) == 4
    assert sorted(dept_spectrum(ester, show=False).phase) == [-1, 0, 1, 1]
    assert (
        len(cosy(ester, show=False)) == 2
        and len(hsqc(ester, show=False)) == 3
        and len(hmbc(ester, show=False)) > 0
    )
    assert formula_from_mass(88.05243).iloc[0].formula == "C4H8O2"
    assert 0.23 < isotope_pattern("CCl", show=False).iloc[2].probability < 0.25
    assert meso_check("C[C@H](O)[C@H](O)C") and not meso_check("C[C@H](O)[C@@H](O)C")
    assert assign_ez("C/C=C/C").iloc[0].configuration == "E"
    chair = chair_analysis("CC1CCCCC1")
    methyl = chair[chair.element == "C"]
    assert set(methyl.position) == {"axial", "equatorial"} and methyl.face.nunique() == 1
    assert np.isclose(conformer_population("CCCC", n=10).population_pct.sum(), 100)
    assert np.isclose(protonation_states("CC(=O)O", 4).iloc[0].percent, 50, atol=0.01)
    assert abs(titration_curve(4.76, show=False).iloc[50].pH - 4.76) < 0.01
    assert np.isclose(overall_yield([85, 92, 76, 88], show=False), 52.30016)
    assert np.isclose(extraction_efficiency(1, 100, 100, 2), 100 * (1 - 4 / 9))
    assert np.isclose(uncertainty(lambda x, y: x + y, [1, 2], [3, 4])["standard_uncertainty"], 5)
    assert dilution(1, 0.1, 100)["stock_mL"] == 10
    for quiz in [
        synthesis_quiz,
        spectroscopy_quiz,
        stereochemistry_quiz,
        mechanism_quiz,
        functional_group_quiz,
    ]:
        assert all(row.answer in row.choices for row in quiz(interactive=False, seed=4).itertuples())
    print(
        f"V{__version__} checks passed · {len(checks)} chemistry cases · {len(reaction_registry)} forward templates · {len(_RETRO_TEMPLATES)} reverse templates"
    )
