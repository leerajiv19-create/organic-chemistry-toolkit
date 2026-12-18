"""MIT 5.12 S03 practice papers. No key input. Run from the repository root."""
import importlib.util
import json
import sys
from pathlib import Path

from rdkit import rdBase

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
COPY = ROOT / "build/phase60b-screen"
SPEC = importlib.util.spec_from_file_location("screen53b", HERE.parent / "phase53b/freeze.py")
base = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(base)
base.HERE = HERE
digest = base.digest
EXAMS = {
    "3": "e79533b6da6487a7a85b039055b0bd728d15d7c74bd1ae43266832e0af8b202c",
    "4": "94f7c920a669fb1a509833f27851def3479ed5cb373c6ac644f97750cb3fa4d3",
    "prob_10": "e9e0fb3b3aa95a43f8dc2559662754398807cb4c65a75aac744b56b1f149ce3b",
}
# Screen one substrate per item. III.13 row-major: both conditions together.
# Score major products as connectivity (III.3 relative stereo), separately
# inclusion and favored. III.13 substitution products only; abstention never NR.
REQUESTS = {
    "III.3": ("C/C=C/CC", "Br2"),
    "III.4": ("BrC1CC2CCC1CC2", "KOtBu"),
    "IV.4": ("CCOC(=O)C1CCCC1", "Grignard", "C[Mg]Br"),
    "F.1b": ("O=C(O)CCCCC=O", "Grignard", "C[Mg]Br"),
    "F.1c": ("CCOC(=O)c1ccccc1", "Grignard", "Br[Mg]c1ccccc1"),
    "F.1d": ("Brc1c([N+](=O)[O-])cc([N+](=O)[O-])cc1", "alkylamine/SNAr", "NCc1ccccc1"),
    "F.1f": ("CC(C)(C)C(=O)CC(C)C", "LDA then 1-bromopropane then water"),
    "F.1h": ("O=C1CCCCCC1", "EtOH/H+"),
    "F.1i": ("O=C1CCCCC1", "primary amine/H+", "CC(C)(C)N"),
    "F.1j": ("C#CC1CCCC1", "NaNH2 then 2,2-dimethyloxirane then water"),
}
for letter, substrate in zip("abcdefgh", [
    "IC12CCC(CC1)C2", "CC(C)(C)OS(=O)(=O)C(F)(F)F", "C=CCBr", "COCCl",
    "CC(C)(C)CCOS(=O)(=O)C", "BrCc1ccccc1", "COC1CCCCC1", "C=CCCBr",
]):
    REQUESTS["III.13" + letter] = (substrate,)
base.REQUESTS = REQUESTS


def predict(folder):
    sys.path.insert(0, str(folder))
    import organic_chemistry_toolkit as kit

    if Path(kit.__file__).resolve().parent.parent != folder.resolve():
        raise RuntimeError("Unexpected package")

    def run(substrate, reagent, partner=None, solvent=""):
        try:
            result = kit.predict_reaction(substrate, reagent, solvent, second=partner, enumerate_faces=True)
        except ValueError as error:
            if not str(error).startswith("Unsupported reagent"):
                raise
            return dict(status="unsupported reagent", candidates=[], favored=[])
        return dict(status=result["status"], candidates=list(result["candidates"].products),
                    favored=result["favored_groups"])

    answers = {}
    for item, args in REQUESTS.items():
        if len(args) == 1:
            answers[item] = [run(*args, "EtOH"), run(*args, "KI", solvent="acetone")]
        else:
            answers[item] = [run(*args)]
    return json.loads(json.dumps(answers))


if __name__ == "__main__":
    if sys.argv[1:] == ["freeze"]:
        source = {p.name: digest(p) for p in sorted((COPY / "organic_chemistry_toolkit").glob("*.py"))}
        screen = base.screen()
        answers = predict(COPY)
        base.save("screen.json", screen)
        base.save("first.json", answers)
        base.save("lock.json", dict(source=source, rdkit=rdBase.rdkitVersion,
                                    frozen={p: digest(HERE / p) for p in (
                                        "freeze.py", "../phase53b/freeze.py", "screen.json", "first.json")}))
    else:
        answers = base.verify()
        latest = predict(COPY if "--copy" in sys.argv else ROOT / "src")
        print("Lock:", digest(HERE / "lock.json"))
        print("Changed:", [k for k in answers if answers[k] != latest[k]])
