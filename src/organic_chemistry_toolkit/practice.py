from rdkit import Chem
from rdkit.Chem import Draw
from IPython.display import display
import inspect
import pandas as pd
import random
from .registry import _cases, _category, reaction_registry
from .core import _group_patterns, _require_fmcs, molecule
from .planning import _syn_size, reaction_outcomes
from .stereochemistry import assign_ez, assign_rs
from .mechanisms import mechanism_library
from .spectroscopy import predict_c_nmr


def structure_difference(first, second, *, show=True):
    """Highlight atoms and bonds outside one maximum common substructure. Symmetric mappings need not be unique."""
    ms = [molecule(x) for x in (first, second)]
    rdFMCS = _require_fmcs()
    result = rdFMCS.FindMCS(ms, timeout=5, bondCompare=rdFMCS.BondCompare.CompareOrderExact)
    if result.canceled:
        raise TimeoutError("Common substructure search timed out")
    query = Chem.MolFromSmarts(result.smartsString)
    atoms = []
    bonds = []
    for m in ms:
        match = m.GetSubstructMatch(query)
        shared = {
            m.GetBondBetweenAtoms(match[b.GetBeginAtomIdx()], match[b.GetEndAtomIdx()]).GetIdx()
            for b in query.GetBonds()
        }
        bonds.append(sorted(set(range(m.GetNumBonds())) - shared))
        atoms.append(sorted(set(range(m.GetNumAtoms())) - set(match)))
    if show:
        display(
            Draw.MolsToGridImage(ms, molsPerRow=2, highlightAtomLists=atoms, highlightBondLists=bonds)
        )
    return dict(common=result.smartsString, atoms=atoms, bonds=bonds)


def reaction_class(name, reaction, second=None):
    """Summarize bond edits for each template outcome alongside its registry category."""
    r = reaction_outcomes(name, reaction, second, explain=True)
    rows = []
    for item in r["ranked_outcomes"]:
        change = item["why"]["changes"]
        if not change["available"]:
            kind = "unknown"
        else:
            formed, broken, changed = [
                bool(change[x]) for x in ("formed_bonds", "broken_bonds", "changed_bonds")
            ]
            if formed and broken:
                kind = "bond exchange"
            elif changed and formed:
                kind = "addition / order change"
            elif changed and broken:
                kind = "cleavage / order change"
            elif changed:
                kind = "bond order change"
            elif formed:
                kind = "bond formation"
            elif broken:
                kind = "cleavage"
            else:
                kind = "atom or stereo edit"
        rows.append((item["products"], _category(r["reaction"]), kind, change))
    return pd.DataFrame(rows, columns=["products", "category", "edit_class", "changes"])


def reaction_flashcards(category=None):
    """Return revision cards with reaction names, category, conditions, selectivity and mechanism links."""
    return _Catalogue(
        [
            dict(
                front=n,
                category=d["category"],
                conditions=d["conditions"],
                selectivity=d["selectivity"],
                stereo=d["stereochemistry"],
                mechanism=d["mechanism"],
                template=d["smarts"],
            )
            for n, d in reaction_registry.items()
            if not category or d["category"] == category
        ]
    )


def _quiz(cards, n, interactive, seed):
    rng = random.Random(seed)
    records = []
    for i in range(_syn_size(n, "n", 1)):
        if i % len(cards) == 0:
            rng.shuffle(cards)
        question, choices, answer, reason, *image = cards[i % len(cards)]
        options = list(choices)
        rng.shuffle(options)
        result = None
        if interactive:
            if image:
                display(Draw.MolToImage(image[0], highlightAtoms=list(image[1])))
            print(question)
            for j, option in enumerate(options, 1):
                print(j, option)
            result = input("Option number: ").strip() == str(options.index(answer) + 1)
            print("Correct." if result else "Answer: " + answer, reason)
        records.append((question, options, answer, reason, result))
    t = pd.DataFrame(records, columns=["question", "choices", "answer", "explanation", "correct"])
    if interactive:
        print(f"Score: {t.correct.sum()}/{n}")
    return t


def synthesis_quiz(n=3, *, interactive=True, seed=None):
    """Practise product prediction and selecting a matching transformation."""
    cards = []
    for s, r, answers in _cases:
        if len(answers) != 1:
            continue
        answer = reaction_outcomes(s, r)["outcomes"][0][0]
        cards.append((f"{s} · {r}: which product?", [answer, s, "No match"], answer, _category(r)))
    cards.append(
        (
            "CCO → CC=O: select a template",
            ["primary alcohol to aldehyde", "ester hydrolysis", "alkene hydration"],
            "primary alcohol to aldehyde",
            "Primary alcohol oxidation",
        )
    )
    return _quiz(cards, n, interactive, seed)


def spectroscopy_quiz(n=3, *, interactive=True, seed=None):
    """Identify a structure from illustrative NMR and IR clues."""
    options = ["CCO", "CC(=O)C", "CCOC(C)=O", "c1ccccc1"]
    clues = [
        "Broad OH, CH3 triplet and CH2 quartet",
        "Ketone C=O and a 6H singlet",
        "Ester C=O, 3H singlet, 3H triplet and 2H quartet",
        "Aromatic 6H singlet",
    ]
    return _quiz(
        [
            (q, options, a, f"{len(predict_c_nmr(a))} carbon environments")
            for q, a in zip(clues, options)
        ],
        n,
        interactive,
        seed,
    )


def stereochemistry_quiz(n=3, *, interactive=True, seed=None):
    """Assign configuration from isomeric SMILES."""
    cards = []
    for s in ["C[C@H](O)CC", "C[C@@H](Br)CC", "C/C=C/C", "C/C=C\\C"]:
        answer = (
            next(iter(assign_rs(s).values()))["configuration"]
            if "@" in s
            else assign_ez(s).iloc[0].configuration
        )
        cards.append((s, list("RSEZ"), answer, "Inspect with assign_rs or assign_ez."))
    return _quiz(cards, n, interactive, seed)


def mechanism_quiz(n=3, *, interactive=True, seed=None):
    """Restore the missing first curved arrow from numbered atom or bond endpoints in a mechanism panel."""
    cards = []
    for nme, steps in mechanism_library.items():
        panel = steps[0]
        if not panel["arrows"]:
            continue
        a, b, _ = panel["arrows"][0]
        label = lambda x, y: f"{x} → {y}"
        options = [label(a, b), label(b, a), "No electron movement"]
        cards.append(
            (
                nme
                + ": "
                + panel["smiles"]
                + " · first listed arrow (zero-based, explicit H retained)?",
                options,
                options[0],
                panel["title"],
            )
        )
    return _quiz(cards, n, interactive, seed)


def functional_group_quiz(n=3, *, interactive=True, seed=None):
    """Identify the group containing the indicated atom; highlight it on the structure during interactive practice."""
    cards = []
    for s, g in [
        ("CCO", "Alcohol"),
        ("CC#N", "Nitrile"),
        ("CC(=O)N", "Amide"),
        ("CC=O", "Aldehyde"),
        ("CC(=O)C", "Ketone"),
    ]:
        m = molecule(s)
        ids = m.GetSubstructMatch(Chem.MolFromSmarts(_group_patterns[g]))
        cards.append(
            (
                f"{s} · group at atoms {ids}?",
                ["Alcohol", "Nitrile", "Amide", "Aldehyde", "Ketone"],
                g,
                _group_patterns[g],
                m,
                ids,
            )
        )
    return _quiz(cards, n, interactive, seed)


_tool_examples = {
    "structure_name": ("Molecules", 'structure_name("CC(=O)Oc1ccccc1C(=O)O")'),
    "solve_synthesis_puzzle": (
        "Synthesis",
        'solve_synthesis_puzzle(["CCBr", "?", "CCC(=O)O"], ["?", "nitrile hydrolysis"], choices=["NaCN", "NaOH"])',
    ),
    "plan_retrosynthesis": ("Synthesis", 'plan_retrosynthesis("CCOC(C)=O", ["CC=O", "CCO"], max_steps=2)'),
    "generate_mechanism": ("Mechanisms", 'generate_mechanism("CC(Br)CC", "NaOEt", temperature=80)'),
    "solve_spectra": ("Spectroscopy", 'solve_spectra("C4H8O2", [(1.25,"t",3),(2.05,"s",3),(4.12,"q",2)], [14,21,60,171], [1740], show=True)'),
    "predict_reaction": ("Prediction", 'predict_reaction("CC(Br)CC", "KOtBu", show=True)'),
    "reagent_reference": ("Prediction", 'reagent_reference("hydride")'),
    "stereochemical_pathway": (
        "Prediction",
        'stereochemical_pathway("C[C@H](Br)CC", ["halide to alcohol", "alcohol tosylation", "sulfonate to bromide"])',
    ),
    "degrees_of_unsaturation": ("Composition", 'degrees_of_unsaturation("C8H8O2")'),
    "formula_analysis": ("Composition", 'formula_analysis("C6H12O6")'),
    "combustion_analysis": ("Composition", "combustion_analysis(0.46069, 0.8802, 0.54045, 46.07)"),
    "verify_smiles": ("Composition", 'verify_smiles("CC(Br)CC", formula="C4H9Br", heavy_atoms=5)'),
    "check_balance": ("Composition", 'check_balance(["C=C", "[2H][2H]"], ["[2H]CC[2H]"], isotope_aware=True)'),
    "balance_reaction": ("Composition", 'balance_reaction(["CCO", "O=O"], ["O=C=O", "O"])'),
    "acid_base": ("Acid-base", "acid_base([-3, 1.99], pH=2)"),
    "acidic_sites": ("Acid-base", 'acidic_sites("NCC(=O)O")'),
    "all_synthesis_paths": (
        "Synthesis",
        'rx = ["primary alcohol to aldehyde", "aldehyde to carboxylic acid"]\n'
        'G = plan_synthesis("CCO", "CC(=O)O", reactions=rx, show=False)\n'
        'all_synthesis_paths(G, "CCO", "CC(=O)O")',
    ),
    "alpha_beta_carbons": ("Synthesis", 'alpha_beta_carbons("CCOC(C)=O")'),
    "aromatic_directing": ("Synthesis", 'aromatic_directing("Oc1ccccc1")'),
    "aromaticity": ("Structure", 'aromaticity("C1=CC=C1", return_details=True)'),
    "arrhenius": ("Kinetics & energy", "arrhenius(55)"),
    "assign_ez": ("Stereo & conformations", 'assign_ez("C/C=C/C")'),
    "assign_rs": ("Stereo & conformations", 'assign_rs("C[C@H](O)CC")'),
    "atom_economy": ("Lab", 'atom_economy([("CCO",1),("CC(=O)O",1)], "CCOC(C)=O")'),
    "atom_indices": ("Structure", 'atom_indices("CCOC(C)=O")'),
    "axial_equatorial": ("Stereo & conformations", 'axial_equatorial("CC1CCCCC1")'),
    "basic_sites": ("Acid-base", 'basic_sites("NCC(=O)O")'),
    "boltzmann": ("Stereo & conformations", "boltzmann([0, 0.9, 2.4])"),
    "build_registry": ("Synthesis", "build_registry()"),
    "calibration_curve": ("Lab", "calibration_curve([0,1,2,3], [0.01,0.21,0.40,0.63])"),
    "carbohydrate": ("Carbohydrates", 'carbohydrate("D-Glucose")'),
    "carbon_nmr": ("Spectroscopy", 'carbon_nmr("CCOC(C)=O")'),
    "carbon_types": ("Structure", 'carbon_types("CCOC(C)=O")'),
    "chair_analysis": ("Stereo & conformations", 'chair_analysis("CC1CCCCC1")'),
    "chair_flip": ("Stereo & conformations", 'chair_flip("CC1CCCCC1")'),
    "chemical_reactivity": ("Quantum chemistry", 'chemical_reactivity("O")'),
    "chirality": ("Stereo & conformations", 'chirality("N[C@@H](CS)C(=O)O", return_details=True)'),
    "chromatography_resolution": ("Lab", "chromatography_resolution(3.2, 4.5, 0.5, 0.6)"),
    "cip_priority": ("Stereo & conformations", 'cip_priority("C[C@H](O)CC", 1)'),
    "clear_cache": ("Utilities", "clear_cache()"),
    "common_structure": ("Structure", 'common_structure("CCO", "CC=O")'),
    "compare_acidity": ("Acid-base", 'compare_acidity(["CCO","CC(=O)O","Oc1ccccc1"])'),
    "compare_anomers": ("Carbohydrates", 'compare_anomers("D-Glucose")'),
    "compare_isomers": ("Stereo & conformations", 'compare_isomers("C[C@H](O)CC", "C[C@@H](O)CC")'),
    "compare_reactions": (
        "Synthesis",
        'compare_reactions("CC(O)CC", ["alcohol dehydration","secondary alcohol to ketone"])',
    ),
    "compare_sugars": ("Carbohydrates", 'compare_sugars("D-Glucose", "D-Mannose")'),
    "compatibility_report": ("Synthesis", 'compatibility_report("OCCO", "primary alcohol to aldehyde")'),
    "competing_reactions": ("Kinetics & energy", "competing_reactions(60, 70, -15, -25)"),
    "compound_data": ("PubChem", 'compound_data("Ethanol")'),
    "conformations": ("Stereo & conformations", 'conformations("CCCC")'),
    "conformer_population": ("Stereo & conformations", 'conformer_population("CCCC")'),
    "conjugation": ("Structure", 'conjugation("C=CC=CCCC=CC=O", return_details=True)'),
    "cosy": ("Spectroscopy", 'cosy("CCOC(C)=O")'),
    "coupling": ("Synthesis", 'coupling("CC(=O)O", "CCO", "esterification")'),
    "dept_spectrum": ("Spectroscopy", 'dept_spectrum("CCOC(C)=O")'),
    "dilution": ("Lab", "dilution(1, 0.1, 100)"),
    "optical_rotation": ("Lab", "optical_rotation(-60.0, 2.0, 0.1)"),
    "dipole_moment": ("Structure", 'dipole_moment("CCOC(C)=O")'),
    "draw_mechanism": (
        "Mechanisms",
        'draw_mechanism("[OH-].CCBr", [(0,2,-0.4),((2,3),3,0.5)], title="Substitution")',
    ),
    "draw_reaction_network": (
        "Synthesis",
        'rx = ["primary alcohol to aldehyde", "aldehyde to carboxylic acid"]\n'
        'G = plan_synthesis("CCO", "CC(=O)O", reactions=rx, show=False)\n'
        "draw_reaction_network(G)",
    ),
    "electrostatic_surface": ("Quantum chemistry", 'electrostatic_surface("O")'),
    "elimination_products": ("Synthesis", 'elimination_products("CC(Br)CC", bulky_base=True)'),
    "enolate_sites": ("Synthesis", 'enolate_sites("CCOC(C)=O")'),
    "explain_product": ("Synthesis", 'explain_product("CC=C", "alkene hydration")'),
    "export_selected_cells": (
        "Utilities",
        'export_selected_cells("Toolkit_Starter.ipynb", tags="export-synthesis")',
    ),
    "extraction_efficiency": ("Lab", "extraction_efficiency(2, 100, 60, n=3)"),
    "find_synthesis": (
        "Synthesis",
        'rx = ["primary alcohol to aldehyde", "aldehyde to carboxylic acid"]\n'
        'G = plan_synthesis("CCO", "CC(=O)O", reactions=rx, show=False)\n'
        'find_synthesis(G, "CCO", "CC(=O)O")',
    ),
    "fischer_projection": ("Carbohydrates", 'fischer_projection("D-Glucose")'),
    "formula_from_mass": ("Spectroscopy", "formula_from_mass(88.05243, ppm=5)"),
    "fukui": ("Quantum chemistry", 'fukui("O")'),
    "functional_group_quiz": ("Practice", "functional_group_quiz(2, interactive=False, seed=42)"),
    "functional_groups": ("Structure", 'functional_groups("CCOC(C)=O")'),
    "green_chemistry": (
        "Lab",
        'green_chemistry([("CCO",4.6,1),("CC(=O)O",9,1)], "CCOC(C)=O", 6.2, auxiliary_g=12)',
    ),
    "halogen_pattern": ("Spectroscopy", 'halogen_pattern("CCBr")'),
    "haworth_projection": ("Carbohydrates", 'haworth_projection("D-Glucose")'),
    "hmbc": ("Spectroscopy", 'hmbc("CCOC(C)=O")'),
    "hsqc": ("Spectroscopy", 'hsqc("CCOC(C)=O")'),
    "huckel": ("Quantum chemistry", 'huckel("Oc1ccccc1")'),
    "hybridization": ("Structure", 'hybridization("CCOC(C)=O")'),
    "hydrogen_nmr": ("Spectroscopy", 'hydrogen_nmr("CCOC(C)=O")'),
    "hydrogen_replacement": ("Stereo & conformations", 'hydrogen_replacement("CC(O)CC", 3)'),
    "ir_compare": ("Spectroscopy", 'ir_compare([1741,1240], "CCOC(C)=O")'),
    "ir_spectrum": ("Spectroscopy", 'ir_spectrum("CCOC(C)=O")'),
    "isoelectric_point": ("Acid-base", "isoelectric_point([2.34,9.6])"),
    "isotope_pattern": ("Spectroscopy", 'isotope_pattern("CCOC(C)=O")'),
    "list_libraries": ("Utilities", 'list_libraries("coupling")'),
    "list_reactions": ("Synthesis", 'list_reactions("ester")'),
    "mass_spec": ("Spectroscopy", 'mass_spec("COCCCC", fragments=True)'),
    "mechanism": ("Mechanisms", 'mechanism("SN2", step=1)'),
    "mechanism_quiz": ("Practice", "mechanism_quiz(2, interactive=False, seed=42)"),
    "mechanism_step": (
        "Mechanisms",
        'mechanism_step("[OH-].CCBr", [(0,2,-0.4),((2,3),3,0.5)], title="Substitution")',
    ),
    "meso_check": ("Stereo & conformations", 'meso_check("C[C@H](O)[C@H](O)C")'),
    "mirror_image": ("Stereo & conformations", 'mirror_image("C[C@H](O)CC")'),
    "molecular_orbitals": ("Quantum chemistry", 'molecular_orbitals("O")'),
    "molecule": ("Structure", 'molecule("CCOC(C)=O")'),
    "multistep_synthesis": (
        "Synthesis",
        'multistep_synthesis("CC=C", ["alkene hydration","secondary alcohol to '
        'ketone"], auto_major=True)',
    ),
    "network_compounds": (
        "Synthesis",
        'rx = ["primary alcohol to aldehyde", "aldehyde to carboxylic acid"]\n'
        'G = plan_synthesis("CCO", "CC(=O)O", reactions=rx, show=False)\n'
        "network_compounds(G)",
    ),
    "newman_projection": ("Stereo & conformations", 'newman_projection("CCCC", 0, 1, 2, 3)'),
    "nmr_report": (
        "Spectroscopy",
        'nmr_report([{"ppm":1.26,"multiplicity":"t","integration":3,"j":7.1}])',
    ),
    "nmr_spectrum": ("Spectroscopy", "nmr_spectrum([(1.26, 3, 2, 7.1), (4.12, 2, 3, 7.1)])"),
    "orbital_diagram": ("Quantum chemistry", 'orbital_diagram("O")'),
    "organic": ("Structure", 'organic("CCOC(C)=O")'),
    "organic_quiz": ("Practice", "organic_quiz(3)"),
    "overall_yield": ("Lab", "overall_yield([85,92,76,88])"),
    "partial_charges": ("Structure", 'partial_charges("CCOC(C)=O")'),
    "physical_properties": ("PubChem", 'physical_properties("Ethanol")'),
    "physical_properties_table": ("PubChem", 'physical_properties_table(["Ethanol", "Acetone"])'),
    "pka_estimate": ("Acid-base", 'pka_estimate("NCC(=O)O")'),
    "plan_synthesis": (
        "Synthesis",
        'rx = ["primary alcohol to aldehyde", "aldehyde to carboxylic acid"]\n'
        'plan_synthesis("CCO", "CC(=O)O", reactions=rx, strategy="balanced", top_n=3)',
    ),
    "possible_reactions": ("Synthesis", 'possible_reactions("CC(O)CC", category="oxidation")'),
    "predict_c_nmr": ("Spectroscopy", 'predict_c_nmr("CCOC(C)=O")'),
    "predict_h_nmr": ("Spectroscopy", 'predict_h_nmr("CCCC[N+](=O)[O-]", equal_j=True)'),
    "properties": ("Structure", 'properties("CCOC(C)=O")'),
    "protonation_states": ("Acid-base", 'protonation_states("NCC(=O)O")'),
    "pubchem_section": ("PubChem", 'pubchem_section(compound_data("Ethanol")[1], "Boiling Point")'),
    "purity_correction": ("Lab", "purity_correction(5, 95)"),
    "quantum_molecule": ("Quantum chemistry", 'quantum_molecule("O")'),
    "reaction_allowed": ("Synthesis", 'reaction_allowed("CCO", "Grignard formation")'),
    "reaction_class": ("Synthesis", 'reaction_class("CC=C", "alkene hydration")'),
    "reaction_enthalpy": ("Kinetics & energy", "reaction_enthalpy([436, 243], [431, 431])"),
    "reaction_flashcards": ("Practice", 'reaction_flashcards("oxidation")'),
    "reaction_info": ("Synthesis", 'reaction_info("ester hydrolysis")'),
    "reaction_network": (
        "Synthesis",
        'rx = ["primary alcohol to aldehyde", "aldehyde to carboxylic acid"]\n'
        'reaction_network("CCO", reactions=rx, depth=2, show=False)',
    ),
    "reaction_outcomes": (
        "Synthesis",
        'reaction_outcomes("O=C1OCCC1", "ester hydrolysis", explain=True)',
    ),
    "reaction_products": ("Synthesis", 'reaction_products("CCO", "primary alcohol oxidation")'),
    "reaction_profile": ("Kinetics & energy", 'reaction_profile([0, 65, -20], ["A","TS","B"])'),
    "reaction_table": (
        "Lab",
        'reaction_table([("CCO",4.6,1),("CC(=O)O",9,1)], "CCOC(C)=O", actual_mass=6.2)',
    ),
    "reaction_yield": (
        "Lab",
        'reaction_yield([("CCO",4.6,1),("CC(=O)O",9,1)], "CCOC(C)=O", actual_mass=6.2)',
    ),
    "reactive_sites": ("Synthesis", 'reactive_sites("CCOC(C)=O")'),
    "recovery": ("Lab", "recovery(5, 4.2)"),
    "resonance": ("Structure", 'resonance("Oc1ccccc1")'),
    "retrosynthesis": (
        "Synthesis",
        'retrosynthesis("CCOC(C)=O", compatible_only=True, return_details=True)',
    ),
    "retrosynthesis_tree": ("Synthesis", 'retrosynthesis_tree("CCOC(C)=O", depth=2, inventory=["CCO"])'),
    "ring_strain": ("Stereo & conformations", 'ring_strain("C1CC1", reference="C1CCCCC1")'),
    "rotatable_bonds": ("Structure", 'rotatable_bonds("CCOC(C)=O")'),
    "safety_table": ("PubChem", 'safety_table("Ethanol")'),
    "sds": ("PubChem", 'sds("Ethanol")'),
    "similarity_matrix": ("Structure", 'similarity_matrix(["CCO","CC=O","CC(=O)O"])'),
    "solution_calculator": ("Lab", 'solution_calculator("CCO", volume_mL=100, molarity=0.1)'),
    "solvent_energy": ("Quantum chemistry", 'solvent_energy("O")'),
    "spectral_consistency": (
        "Spectroscopy",
        'spectral_consistency("CCOC(C)=O", mass=88.05243, h_ppm=[1.26,2.05,4.12])',
    ),
    "spectroscopy_quiz": ("Practice", "spectroscopy_quiz(2, interactive=False, seed=42)"),
    "stereochemistry_quiz": ("Practice", "stereochemistry_quiz(2, interactive=False, seed=42)"),
    "stereoisomers": ("Stereo & conformations", 'stereoisomers("CC(O)C(O)C", return_details=True)'),
    "steric_interactions": ("Stereo & conformations", 'steric_interactions("CCCC")'),
    "structure_difference": ("Structure", 'structure_difference("CCO", "CC=O")'),
    "sugar_configuration": ("Carbohydrates", 'sugar_configuration("D-Glucose")'),
    "synthesis": ("Synthesis", 'synthesis("CC=C", "alkene hydration")'),
    "synthesis_explanation_tests": ("Tests", "synthesis_explanation_tests()"),
    "synthesis_improvement_tests": ("Tests", "synthesis_improvement_tests()"),
    "synthesis_quiz": ("Practice", "synthesis_quiz(2, interactive=False, seed=42)"),
    "synthesis_regression_tests": ("Tests", "synthesis_regression_tests()"),
    "synthesis_route_table": (
        "Synthesis",
        'rx = ["primary alcohol to aldehyde", "aldehyde to carboxylic acid"]\n'
        'G = plan_synthesis("CCO", "CC(=O)O", reactions=rx, show=False)\n'
        'path = G.graph["path"]\n'
        "synthesis_route_table(G, path)",
    ),
    "tautomers": ("Structure", 'tautomers("O=c1cccc[nH]1", return_details=True)'),
    "titration_curve": ("Acid-base", "titration_curve(4.76)"),
    "tlc_plate": ("Lab", 'tlc_plate({"Start":[1.2],"Sample":[1.2,3.4]}, 5)'),
    "tool_index": ("Utilities", 'tool_index("nmr", examples=True)'),
    "toolkit_tests": ("Tests", "toolkit_tests()"),
    "torsional_energy": ("Stereo & conformations", 'torsional_energy("CCCC", 0, 1, 2, 3)'),
    "uncertainty": ("Lab", "uncertainty(lambda x,y: x/y, [10,2], [0.1,0.02])"),
    "unsaturation": ("Structure", 'unsaturation("CCOC(C)=O")'),
    "validate_chemistry": ("Synthesis", "validate_chemistry()"),
    "validate_mechanisms": ("Mechanisms", "validate_mechanisms()"),
    "validate_reactions": ("Synthesis", "validate_reactions()"),
    "vibrational_frequencies": ("Quantum chemistry", 'vibrational_frequencies("O")'),
    "view3D": ("Structure", 'view3D("O")'),
}


class _Catalogue(pd.DataFrame):
    """Keep long catalogues readable without changing global pandas settings."""

    def __repr__(self):
        return self.to_string(index=False, max_rows=None, max_cols=None, max_colwidth=None)

    __str__ = __repr__

    def _repr_html_(self):
        from html import escape

        def cell(value):
            return escape(str(value)) if value is not None else "—"

        header = "".join(
            f'<th style="position:sticky;top:0;background:#125753;color:white;'
            f'text-align:left;padding:9px;z-index:1">{cell(label)}</th>'
            for label in self.columns
        )
        body = []
        for row in self.itertuples(index=False, name=None):
            cells = []
            for key, value in zip(self.columns, row):
                mono = key in ("function", "parameters", "example", "template")
                style = "font-family:monospace;" if mono else ""
                cells.append(
                    f'<td style="{style}vertical-align:top;text-align:left;padding:8px;'
                    f'white-space:pre-wrap;overflow-wrap:anywhere;min-width:12em">{cell(value)}</td>'
                )
            body.append("<tr>" + "".join(cells) + "</tr>")
        summary = f"{len(self)} result" + ("" if len(self) == 1 else "s")
        if self.empty:
            return "<p>No matches. Try a shorter search or remove the category filter.</p>"
        return (
            f"<p><strong>{summary}</strong></p>"
            '<div tabindex="0" role="region" aria-label="Catalogue" '
            'style="max-height:60vh;overflow:auto;border:1px solid #8ba5a755">'
            '<table class="dataframe" style="width:100%;border-collapse:separate;border-spacing:0">'
            f'<thead><tr>{header}</tr></thead><tbody>{"".join(body)}</tbody></table></div>'
        )


def tool_index(search="", *, category=None, examples=False):
    """Browse all loaded tools. Filter by keywords or category; examples=True adds copyable calls."""
    import organic_chemistry_toolkit as api

    terms = search.casefold().split()
    rows = []
    for name, (topic, example) in _tool_examples.items():
        f = getattr(api, name, None)
        if not inspect.isfunction(f):
            continue
        if category and category.casefold() not in topic.casefold():
            continue
        summary = (inspect.getdoc(f) or "").split("\n")[0]
        signature = str(inspect.signature(f))
        text = f"{name} {topic} {summary} {signature}".casefold()
        if all(term in text for term in terms):
            rows.append([name, topic, signature, summary] + ([example] if examples else []))
    columns = ["function", "category", "parameters", "description"]
    return _Catalogue(rows, columns=columns + (["example"] if examples else []))
