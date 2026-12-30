"""Organic synthesis, spectroscopy, laboratory calculations and Jupyter tools."""

from importlib.metadata import version as _version

__version__ = _version("organic-chemistry-toolkit")
from .core import (
    clear_cache,
    molecule,
    view3D,
    resonance,
    tautomers,
    stereoisomers,
    chirality,
    functional_groups,
    properties,
    hybridization,
    aromaticity,
    partial_charges,
    carbon_nmr,
    organic,
    unsaturation,
    compare_isomers,
    mirror_image,
    carbon_types,
    hydrogen_nmr,
)
from .visualization import newman_projection, chair_flip, nmr_spectrum, ir_spectrum
from .quantum import quantum_molecule, molecular_orbitals, electrostatic_surface
from .reactions import (
    reaction_profile,
    reaction_products,
    retrosynthesis,
    synthesis_library,
    elimination_products,
    alpha_beta_carbons,
    enolate_sites,
    coupling_library,
    reactive_sites,
    protection_library,
    aromatic_directing,
    reaction_yield,
)
from .analysis import (
    vibrational_frequencies,
    organic_quiz,
    arrhenius,
    reaction_enthalpy,
    common_structure,
    rotatable_bonds,
    dipole_moment,
    boltzmann,
    halogen_pattern,
    mass_spec,
    conjugation,
    atom_indices,
    torsional_energy,
    conformations,
    fukui,
    chemical_reactivity,
    huckel,
    ring_strain,
    hydrogen_replacement,
    competing_reactions,
    acid_base,
    solvent_energy,
    orbital_diagram,
    similarity_matrix,
    atom_economy,
)
from .carbohydrates import (
    sugar_library,
    sugar_configuration,
    fischer_projection,
    haworth_projection,
    compare_anomers,
    carbohydrate,
    compare_sugars,
)
from .networks import draw_reaction_network, network_compounds
from .mechanisms import draw_mechanism, mechanism, mechanism_step, mechanism_library, validate_mechanisms
from .templates import (
    reaction_conditions,
    reaction_restrictions,
    reaction_stereochemistry,
    reaction_selectivity_notes,
)
from .lookup import (
    validate_reactions,
    reaction_info,
    reaction_allowed,
    list_reactions,
    compound_data,
    pubchem_section,
    physical_properties,
    sds,
    safety_table,
    physical_properties_table,
    list_libraries,
)
from .planning import (
    reaction_outcomes,
    explain_product,
    synthesis,
    coupling,
    multistep_synthesis,
    reaction_network,
    synthesis_route_table,
    find_synthesis,
    all_synthesis_paths,
    plan_synthesis,
)
from .registry import (
    build_registry,
    reaction_registry,
    compatibility_report,
    possible_reactions,
    compare_reactions,
    validate_chemistry,
)
from .routes import retrosynthesis_tree
from .export import export_selected_cells
from .laboratory import (
    nmr_report,
    tlc_plate,
    ir_compare,
    reaction_table,
    overall_yield,
    purity_correction,
    solution_calculator,
    dilution,
    optical_rotation,
    recovery,
    extraction_efficiency,
    chromatography_resolution,
    calibration_curve,
    green_chemistry,
    uncertainty,
)
from .spectroscopy import (
    predict_h_nmr,
    predict_c_nmr,
    dept_spectrum,
    cosy,
    hsqc,
    hmbc,
    isotope_pattern,
    formula_from_mass,
    spectral_consistency,
)
from .stereochemistry import (
    cip_priority,
    assign_rs,
    assign_ez,
    meso_check,
    conformer_population,
    steric_interactions,
    chair_analysis,
    axial_equatorial,
)
from .acidity import (
    pka_estimate,
    acidic_sites,
    basic_sites,
    compare_acidity,
    protonation_states,
    titration_curve,
    isoelectric_point,
)
from .practice import (
    structure_difference,
    reaction_class,
    reaction_flashcards,
    synthesis_quiz,
    spectroscopy_quiz,
    stereochemistry_quiz,
    mechanism_quiz,
    functional_group_quiz,
    tool_index,
)
from .validation import (
    synthesis_regression_tests,
    synthesis_explanation_tests,
    synthesis_improvement_tests,
    toolkit_tests,
)
from .chmc42 import (
    pericyclic_rules,
    frontier_phases,
    diels_alder,
    radical_sites,
    trans_diaxial,
    chair_reduction,
    carbonyl_faces,
    acyclic_addition,
    aldol_geometry,
    protection_review,
    sequence_review,
    metal_cycle,
    mechanism_arrows,
    gc_analysis,
    melting_range,
    lab_schedule,
    rescale_procedure,
    lab_review,
    course_map,
    course_reaction,
    course_quiz,
    course_checks,
)
from .composition import (
    balance_reaction,
    check_balance,
    combustion_analysis,
    degrees_of_unsaturation,
    formula_analysis,
    verify_smiles,
)
from .pathway import stereochemical_pathway
from .prediction import predict_reaction, reagent_reference
from .electron_flow import generate_mechanism
from .structure_search import solve_spectra
from .route_planner import plan_retrosynthesis
from .puzzles import solve_synthesis_puzzle
from .naming import structure_name
from .dashboard_ui import dashboard


def _after_hours(password=""):
    """Knock on the stockroom door after the last lab of the day."""
    key = password.strip()
    if key.casefold() in ("benzene", "c6h6") or key in ("c1ccccc1", "C1=CC=CC=C1"):
        print(r"""
        THE PI CLUB
       ______________
          /\_/\
         ( o.o )    "Table for six?"
          > ^ <
            __
           /  \
           \__/

    Six pi electrons walk into a ring.
    The host asks, "Where will you be sitting?"
    "Everywhere."
""".strip("\n"))
    elif key.casefold() == "cyclohexane" or key == "C1CCCCC1":
        print("Wrong door. The chair convention is next door.")
        print("Next door: octk._chair_convention()")
    elif key.casefold() == "pyridine" or key == "n1ccccc1":
        print("You're on the guest list, but your lone pair has to wait outside.")
    else:
        print("A cat in safety goggles slides open a tiny window.")
        print('"Six carbons, six hydrogens, one aromatic ring. Name the guest."')
        print('Try octk._after_hours("your answer")')


def _chair_convention(seat=""):
    """Visit the room next door to the Pi Club."""
    key = " ".join(seat.casefold().replace("-", " ").split())
    if key == "chair":
        print(r"""
       /\_/\
      ( -.- )   "Lowest energy seat in the house."
      /|___|__
       |     |
       |     |

    Your badge says AXIAL UP.
    Someone taped a button marked 'flip' under your seat.
""".strip("\n"))
    elif key == "flip":
        print("Your badge now says EQUATORIAL UP.")
        print('The cat sighs. "I said flip the chair, not the stereochemistry."')
    elif key == "boat":
        print("Two flagpole hydrogens are leaning into your personal space.")
        print('The captain whispers, "Give it a little twist."')
    elif key in ("twist", "twist boat"):
        print("The flagpole hydrogens back off. The boat starts a conga line.")
        print("Achievement unlocked: Less strain, more groove.")
    elif key == "half chair":
        print("You found the transition state! By the time you sit down, it's gone.")
    elif key == "benzene":
        print('The cat points next door. "Your table is still everywhere."')
    else:
        print("Welcome to the Cyclohexane Chair Convention!")
        print('"Your ticket says C6H12. Which conformation would you like to sit in?"')
        print('Try octk._chair_convention("your answer")')


__all__ = [
    "structure_name",
    "solve_synthesis_puzzle",
    "plan_retrosynthesis",
    "generate_mechanism",
    "solve_spectra",
    "balance_reaction",
    "check_balance",
    "combustion_analysis",
    "degrees_of_unsaturation",
    "formula_analysis",
    "predict_reaction",
    "reagent_reference",
    "stereochemical_pathway",
    "verify_smiles",
    "acid_base",
    "acidic_sites",
    "acyclic_addition",
    "aldol_geometry",
    "all_synthesis_paths",
    "alpha_beta_carbons",
    "aromatic_directing",
    "aromaticity",
    "arrhenius",
    "assign_ez",
    "assign_rs",
    "atom_economy",
    "atom_indices",
    "axial_equatorial",
    "basic_sites",
    "boltzmann",
    "build_registry",
    "calibration_curve",
    "carbohydrate",
    "carbon_nmr",
    "carbon_types",
    "carbonyl_faces",
    "chair_analysis",
    "chair_flip",
    "chair_reduction",
    "chemical_reactivity",
    "chirality",
    "chromatography_resolution",
    "cip_priority",
    "clear_cache",
    "common_structure",
    "compare_acidity",
    "compare_anomers",
    "compare_isomers",
    "compare_reactions",
    "compare_sugars",
    "compatibility_report",
    "competing_reactions",
    "compound_data",
    "conformations",
    "conformer_population",
    "conjugation",
    "cosy",
    "coupling",
    "coupling_library",
    "course_checks",
    "course_map",
    "course_quiz",
    "course_reaction",
    "dashboard",
    "dept_spectrum",
    "diels_alder",
    "dilution",
    "optical_rotation",
    "dipole_moment",
    "draw_mechanism",
    "draw_reaction_network",
    "electrostatic_surface",
    "elimination_products",
    "enolate_sites",
    "explain_product",
    "export_selected_cells",
    "extraction_efficiency",
    "find_synthesis",
    "fischer_projection",
    "formula_from_mass",
    "frontier_phases",
    "fukui",
    "functional_group_quiz",
    "functional_groups",
    "gc_analysis",
    "green_chemistry",
    "halogen_pattern",
    "haworth_projection",
    "hmbc",
    "hsqc",
    "huckel",
    "hybridization",
    "hydrogen_nmr",
    "hydrogen_replacement",
    "ir_compare",
    "ir_spectrum",
    "isoelectric_point",
    "isotope_pattern",
    "lab_review",
    "lab_schedule",
    "list_libraries",
    "list_reactions",
    "mass_spec",
    "mechanism",
    "mechanism_arrows",
    "mechanism_library",
    "mechanism_quiz",
    "mechanism_step",
    "melting_range",
    "meso_check",
    "metal_cycle",
    "mirror_image",
    "molecular_orbitals",
    "molecule",
    "multistep_synthesis",
    "network_compounds",
    "newman_projection",
    "nmr_report",
    "nmr_spectrum",
    "orbital_diagram",
    "organic",
    "organic_quiz",
    "overall_yield",
    "partial_charges",
    "pericyclic_rules",
    "physical_properties",
    "physical_properties_table",
    "pka_estimate",
    "plan_synthesis",
    "possible_reactions",
    "predict_c_nmr",
    "predict_h_nmr",
    "properties",
    "protection_library",
    "protection_review",
    "protonation_states",
    "pubchem_section",
    "purity_correction",
    "quantum_molecule",
    "radical_sites",
    "reaction_allowed",
    "reaction_class",
    "reaction_conditions",
    "reaction_enthalpy",
    "reaction_flashcards",
    "reaction_info",
    "reaction_network",
    "reaction_outcomes",
    "reaction_products",
    "reaction_profile",
    "reaction_registry",
    "reaction_restrictions",
    "reaction_selectivity_notes",
    "reaction_stereochemistry",
    "reaction_table",
    "reaction_yield",
    "reactive_sites",
    "recovery",
    "rescale_procedure",
    "resonance",
    "retrosynthesis",
    "retrosynthesis_tree",
    "ring_strain",
    "rotatable_bonds",
    "safety_table",
    "sds",
    "sequence_review",
    "similarity_matrix",
    "solution_calculator",
    "solvent_energy",
    "spectral_consistency",
    "spectroscopy_quiz",
    "stereochemistry_quiz",
    "stereoisomers",
    "steric_interactions",
    "structure_difference",
    "sugar_configuration",
    "sugar_library",
    "synthesis",
    "synthesis_explanation_tests",
    "synthesis_improvement_tests",
    "synthesis_library",
    "synthesis_quiz",
    "synthesis_regression_tests",
    "synthesis_route_table",
    "tautomers",
    "titration_curve",
    "tlc_plate",
    "tool_index",
    "toolkit_tests",
    "torsional_energy",
    "trans_diaxial",
    "uncertainty",
    "unsaturation",
    "validate_chemistry",
    "validate_mechanisms",
    "validate_reactions",
    "vibrational_frequencies",
    "view3D",
]
