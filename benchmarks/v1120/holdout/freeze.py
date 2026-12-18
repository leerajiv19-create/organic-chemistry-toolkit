"""Record Phase 21 requests and first predictions. Never overwrite a run."""
import hashlib
import json
from pathlib import Path
import sys

from rdkit import Chem, rdBase

HERE = Path(__file__).resolve().parent
SRC = HERE.parents[2] / "src"
sys.path.insert(0, str(SRC))
import organic_chemistry_toolkit as kit


def panel(prefix, substrates, reagent, **options):
    return [dict(case=prefix + letter, substrate=s, reagent=reagent, **options)
            for letter, s in zip("abcdef"[:len(substrates)], substrates, strict=True)]


ene = "C/C=C(/c1ccccc1)C"
cis = "C[C@H]1[C@@H](Br)CCCC1"
cases = [
    *panel("B9.22", ["CC(C)(I)CC", "CC(C)C(Br)C", "CCC(C)(C)C(Br)C"], "NaOH"),
    *panel("B9.23", ["CC(Cl)CC", "CC(C)C(Cl)CC", "CC(Cl)CC=C", "CC(F)CC",
                     "C1=CCC(Br)CC1", "CC(C)C(F)CC"], "NaOH"),
    *panel("B10.31", ["CC(C)=CCC", "C=C1CCCCC1"], "OsO4"),
    dict(case="B15.23a", substrate="CCOC(=O)c1ccccc1", reagent="ester hydrolysis"),
    dict(case="B15.23c", substrate="O=C1OCCCC1", reagent="lactone hydrolysis"),
    dict(case="B15.25a", substrate="CCOC(=O)c1ccccc1", reagent="transesterification", second="CC(C)O"),
    dict(case="B15.25b", substrate="CC(=O)Oc1ccccc1", reagent="transesterification", second="CCO"),
    *panel("B16.5", ["CCC=O", "CCCC(C)=O", "O=C1CCCCC1"], "Grignard", second="C[Mg]Br"),
    *panel("B16.20", ["CC(C)C=O", "O=C1CCCCC1", "O=C1CCC(C(C)(C)C)CC1", "CC(=O)c1ccccc1"], "NaBH4"),
    dict(case="S15.1a", substrate=ene, reagent="H2O/H+"),
    dict(case="S15.1b", substrate=ene, reagent="D2/Pd-C"),
    dict(case="S15.1c", substrate="C1CCC2=C(C1)CCC=C2", reagent="O3/Me2S"),
    dict(case="S15.1d", substrate=ene, reagent="Hg(OAc)2 then NaBH4", solvent="THF"),
    dict(case="S15.1e", substrate=ene, reagent="BH3"),
    *panel("F17.2", ["CC(O)C(C)(C)CCCI", "CC(I)C(C)(C)CCCO"], "NaNH2", product_formula="C8H16O"),
    dict(case="F17.6a", substrate=cis, reagent="MeOH"),
    dict(case="F17.6b", substrate="CC1(C)[C@@H](Br)CCCC1", reagent="NaOPr", solvent="DMF"),
    dict(case="F17.6c", substrate=cis, reagent="NaCl", solvent="MeOH"),
    dict(case="F17.6d", substrate=cis, reagent="NaOtBu", solvent="THF"),
    dict(case="F17.6e", substrate=cis, reagent="NaOPr", solvent="DMSO"),
]


def predict(request):
    args = request.copy()
    args.pop("case")
    for key in ("substrate", "second"):
        if key in args and Chem.MolFromSmiles(args[key]) is None:
            raise ValueError(request)
    if args["reagent"] in kit.reaction_registry:
        r = kit.reaction_outcomes(args["substrate"], args["reagent"], args.get("second"))
        return dict(request, status="template", candidates=r["outcomes"], favored=r["major_outcomes"])
    try:
        r = kit.predict_reaction(**args, enumerate_faces=True)
    except ValueError as exc:
        return dict(request, status=str(exc), candidates=[], favored=[])
    return dict(request, status=r["status"], candidates=list(r["candidates"].products),
                favored=r["favored_groups"])


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


if __name__ == "__main__":
    out = HERE / "predictions.json"
    manifest = HERE / "sha256.json"
    if out.exists() or manifest.exists():
        sys.exit("Frozen files already present.")
    rows = [predict(c) for c in cases]
    with out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(rows, f, indent=2)
    source = SRC / "organic_chemistry_toolkit"
    records = dict(rdkit=rdBase.rdkitVersion, python=sys.version,
                   files={p.name: digest(p) for p in (Path(__file__), out)},
                   source={s: digest(source / s) for s in ("prediction.py", "reactions.py", "templates.py")})
    with manifest.open("x", encoding="utf8", newline="\n") as f:
        json.dump(records, f, indent=2)
    print(len(rows), records)
