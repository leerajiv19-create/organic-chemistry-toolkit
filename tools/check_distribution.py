"""Run customer-install checks in a clean environment outside the checkout."""

import argparse
import hashlib
import os
import subprocess
import tempfile
import time
import tomllib
import venv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PROJECT = "organic-chemistry-toolkit"


def check_inputs(artifact):
    """Identify the artifact and live test sources used by this installation."""
    paths = [artifact, ROOT / "pyproject.toml", ROOT / "tools/check_dashboard_browser.py",
             ROOT / "examples/Toolkit_Starter.ipynb", *sorted((ROOT / "tests").rglob("*.py"))]
    return {path: hashlib.sha256(path.read_bytes()).hexdigest() for path in paths}


def check(args):
    version = tomllib.loads((ROOT / "pyproject.toml").read_text("utf8"))["project"]["version"]
    pattern = "*.whl" if args.package == "wheel" else "*.tar.gz"
    artifact, = args.dist.resolve().glob(pattern)
    initial = check_inputs(artifact)

    def verify_inputs():
        current = check_inputs(artifact)
        changed = [p.name for p in initial.keys() | current.keys() if initial.get(p) != current.get(p)]
        if changed:
            raise RuntimeError(f"Installation inputs changed during validation; rebuild and rerun: {sorted(changed)}")

    print("Testing", artifact.name, initial[artifact], flush=True)
    with tempfile.TemporaryDirectory() as folder:
        home = Path(folder)
        envdir = home / "venv"
        venv.create(envdir, with_pip=True)
        python = envdir / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
        env = dict(os.environ, HOME=folder, USERPROFILE=folder, PYTHONNOUSERSITE="1",
                   MPLBACKEND="Agg", PYTHONUTF8="1", PIP_DISABLE_PIP_VERSION_CHECK="1",
                   PATH=str(python.parent) + os.pathsep + os.environ["PATH"])
        for key in ("PYTHONPATH", "PYTHONHOME", "JUPYTER_PATH", "IPYTHONDIR", "VIRTUAL_ENV"):
            env.pop(key, None)

        def run(*command):
            subprocess.run([python, "-I", *command], env=env, cwd=home, check=True)

        source = artifact
        if args.pypi:
            # Allow time for the new version to reach the simple index.
            for attempt in range(6):
                try:
                    run("-m", "pip", "download", "--no-cache-dir", "--no-deps",
                        "--index-url", "https://pypi.org/simple",
                        "--only-binary=:all:" if args.package == "wheel" else "--no-binary=" + PROJECT,
                        f"{PROJECT}=={version}")
                    break
                except subprocess.CalledProcessError:
                    if attempt == 5:
                        raise
                    time.sleep(15)
            source = home / artifact.name
            if hashlib.sha256(source.read_bytes()).digest() != hashlib.sha256(artifact.read_bytes()).digest():
                raise RuntimeError("PyPI file differs from the tested release artifact.")
        run("-m", "pip", "install", "--quiet", f"{PROJECT}[dashboard] @ {source.as_uri()}")
        run("-m", "pip", "check")
        run("-c", "import organic_chemistry_toolkit as octk, sys; from pathlib import Path; "
            "assert Path(octk.__file__).is_relative_to(sys.prefix), octk.__file__; "
            f"assert octk.__version__ == {version!r}; print(octk.__version__, octk.__file__)")
        run("-m", "pip", "install", "--quiet", "pytest>=8.2")
        run("-c", "from organic_chemistry_toolkit.chmc42 import course_checks; "
            "checks = course_checks(); assert checks.passed.all(), checks[~checks.passed]; "
            "print('CHMC42 checks:', len(checks))")
        tests = ["dashboard_install", "dashboard_edits", "synthesis_outputs", "grignard_context", "origin_options460",
                 "bidirectional", "portion_joins", "redox_transfer", "route_playback",
                 "mixed_prediction1204", "lecture_vis1204", "resonance_vis1204", "acyl_competition",
                 "mixed_capture_routes", "prepared_enol_ether", "enol_ether_planner",
                 "editor", "dashboard_shell", "practice_library", "transfer470", "lecture470",
                 "autonomous_phase5", "ring_extensions", "reagent466",
                 "step_animation", "terminal478", "donors479", "prepared_thiourea", "thiourea480",
                 "aminoalcohol480", "transfer480", "sulfur481", "azine481", "donors481", "exchange485",
                 "azole487", "sulfonyl487", "nitrogen487",
                 "phenoxy488", "cyclic488", "transfer488",
                 "peracid489", "isoxazoline489", "sulfonyl489",
                 "halides490",
                 "sulfonyl491",
                 "inverse492",
                 "transfer493",
                 "amines494",
                 "fluoride495",
                 "formyl496",
                 "ketone497",
                 "ordering498",
                 "thiazole499",
                 "aryl500",
                 "coverage501",
                 "protection501",
                 "hetero501",
                 "dihalide502", "haloamide502", "halogen502", "iodine502",
                 "lactam502", "release502", "secondary502",
                 "benzyl503", "capture503", "hydrazine503", "spectators503",
                 "aldol504fix", "auxiliary504", "hydroxy504", "nitrogen504", "reacylation504",
                 "aryl_sulfur505", "haloester505", "sites505",
                 "formyl505fix", "spectators506", "partners506",
                 "alkoxide507", "alkoxyamine507", "ester_order507", "hydrazide507", "phenol507", "reductions507",
                 "acrylate508", "pyrimidinone508", "ring_sites508", "vinyl508",
                 "acid_oxime509", "annulation509", "azole509", "fischer509", "redox509",
                 "meet510", "partners510", "aziridinium511", "partners511", "thiolate511",
                 "ether512", "quinolone512", "urea512", "diol513", "methyl513", "prepared513",
                 "amic514", "benzofuran514", "carbonyl514", "arene515", "heterohalogen515",
                 "azine516", "capture516", "mask517", "oxygen517", "ethers518", "unmask519",
                 "donors520", "claisen521", "meet522", "acetyl523", "amino523", "dealkylation524",
                 "reaction_view", "mechanism_player", "lecture_mechanisms", "lecture_products", "endpoint_transfer", "acetal_transfer",
                 "mechanism_cdxml", "saponification_replay",
                 "fischer_replay", "self_aldol", "acid_epoxy", "metal_amount", "condition_composition",
                 "ionic_endpoints", "role_engine", "site_reasoning", "condition_roles",
                 "thermal_roles", "carbonyl_roles", "site_transfer", "ketal_workup", "anion_closure",
                 "dehydration_sites", "epoxy_sequence", "role_transfer", "ionic_event", "radical_capture",
                 "tethered_acylation", "tethered_discovery", "reasoned_routes",
                 "acyl_discovery", "azole_substitution", "retained_esters", "strategy",
                 "ester_release", "diol_masks", "acylation_plan", "competition312", "competition313",
                 "vinyl_migration", "rearrangement_scope", "conjugate314",
                 "carbonyl_masks315", "amine_masks315",
                 "transfer316", "oxadiazole316", "phenoxide316",
                 "diester317", "morpholinone317", "thiocarbonyl317",
                 "diene_exchange", "substitution_sites",
                 "answer_key", "problem_intake", "spectra_lab",
                 "worked_reaction", "polar_replay", "dihalide_flow", "carbonyl_flow",
                 "mercury_flow", "surface_flow", "reaction_scope", "workup_replay", "chair_reasoning",
                 "resonance_reasoning", "exam_structures", "exam_questions", "paper_scan", "choice_rows",
                 "tosylate_geometry", "bromide_geometry", "worked_evidence",
                 "general_fischer", "ketohexoses", "monosaccharides", "disaccharides",
                 "protection_replay", "v112_chemistry", "v112_workspace",
                 "phase89", "phase1011", "shift_refinement", "shift_v2", "overlay", "phase14", "whiteboard",
                 "ei_tutor", "exam_redesign", "arrow_editor", "stereo_studio",
                 "reaction_audit", "blind_chemistry", "blind_studio", "exam_stereo_variants",
                  "sequence_engine", "protected_sequence", "reactivity_engine", "reagent_interpreter",
                  "followup_reactions", "cyclic_aldol",
                   "selective_reduction", "fetizon", "allylic_competition", "carbonyl_routes", "enolate_routes",
                   "reagent_scope", "acyl_exchange", "enone_addition",
                   "cleavage_workups", "alkyne_addition",
                   "conjugated_capture", "diene_extent", "tertiary_capture", "textbook_extensions",
                   "alcohol_shift", "stereo_spectra", "spin_lab",
                 "stereo_analysis", "elucidation", "independent_review", "stock_couplings", "ring_couplings",
                 "oxidation_competition", "imide_routes", "acid_base", "azine_condensation", "sulfonyl_routes",
                 "sulfonate_displacement", "aromatic_sites", "auxiliary_routes", "sulfide_routes",
                 "benzylic_hydrogenolysis", "heterocycle_routes", "acyl_partners", "route_ranker",
                  "stereotopic_signals", "electronic_lab", "discovery", "approach", "reasoning_integration",
                   "polar_prediction", "route_bridges", "experimental_rank", "reaction_extent",
                   "wittig_replay", "aromatic_preference", "haloform", "metathesis",
                    "phase79_couplings", "phase79_routes", "carbonate_alkylation", "vinyl_bromide", "halohydrin",
                    "printed_conditions", "condition_stages", "chromic_oxidation", "onium_elimination",
                    "diol_migration", "cope_elimination", "acid_endpoints", "carbon_substitution",
                    "condition_transfer", "proton_sites", "nitrogen_stages", "internal_capture",
                    "stage_transfer", "cyanide_stages", "aryne", "ionic_carbon",
                    "iminium_closure", "diol_trap", "printed_workups", "base_equilibria",
                    "dipolar_capture", "heck", "pericyclic_selectivity", "exhaustive_hydride",
                     "named_stage_transfer", "printed_intake", "stage_notation", "organometal_stages",
                     "engine_context", "carbonyl_transfer_context", "net_carbon_events",
                     "enamine_acylation", "carbonyl_donors", "carbon_transfer",
                     "partner_generalization", "cuprate_partners", "static_arrow_validation", "ylide_transfer",
                     "transfer_extent", "ordered_olefination", "carbonyl_conditions",
                     "carbonyl_tautomers", "cation_search", "puzzles", "condition_annotations",
                     "workup_wording", "acidified_saponification",
                     "fused_acid_opening", "multisite_transfer", "instruction_intake", "question_clauses"]
        if args.browser:
            tests.append("dashboard")
        verify_inputs()
        # Hundreds of absolute paths can exceed the Windows command-line limit.
        selection = home / "installed-tests.txt"
        paths = (ROOT / "tests" / f"test_{name}.py" for name in tests)
        selection.write_text("".join(f"{path}\n" for path in paths), encoding="utf8")
        run("-m", "pytest", "-q", "--tb=short", "--basetemp", home / "pytest", f"@{selection}")
        if args.browser:
            run("-m", "pip", "install", "--quiet", "jupyterlab>=4,<5", "playwright")
            # Playwright creates its own disposable browser profile. Keep the
            # native OS profile paths for Chrome; the Jupyter process gets
            # another empty home from check_dashboard_browser.py.
            for key in ("HOME", "USERPROFILE"):
                if key in os.environ:
                    env[key] = os.environ[key]
                else:
                    env.pop(key, None)
            env["PLAYWRIGHT_BROWSERS_PATH"] = str(home / "browsers")
            if not env.get("OCTK_BROWSER_CHANNEL"):
                run("-m", "playwright", "install", "chromium")
            run(ROOT / "tools/check_dashboard_browser.py")
        verify_inputs()
    print("Installed checks passed:", artifact.name, "browser:", args.browser, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package", choices=["wheel", "sdist"])
    parser.add_argument("--dist", type=Path, default=ROOT / "dist")
    parser.add_argument("--pypi", action="store_true")
    parser.add_argument("--browser", action="store_true")
    check(parser.parse_args())
