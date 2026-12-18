"""Development-only discovery stress test on already inspected Chemistry Steps rows."""

from collections import Counter
import json
from pathlib import Path

from rdkit import Chem

from organic_chemistry_toolkit import reagent_reference
from organic_chemistry_toolkit._electronic import _electronic_map
from organic_chemistry_toolkit._elucidation import _compare_candidates
from organic_chemistry_toolkit._elucidation_view import _EXAMPLES, _LABELS, _parse_fields
from organic_chemistry_toolkit._energetics import _transfer_ranges
from organic_chemistry_toolkit._path_review import _review_search, _key


# Explicit active partners. No counterions, solvent or temperature modeled.
PARTNERS = dict(NaOEt="CC[O-]", NaOH="[OH-]", KOtBu="CC(C)(C)[O-]", NaCN="[C-]#N",
                NaOMe="C[O-]", NaOAc="CC(=O)[O-]", NaSH="[SH-]", NaN3="[N-]=[N+]=[N-]", HBr="Br")


def cases():
    source = Path(__file__).resolve().parents[1] / "chemistry_steps" / "cases.txt"
    for line in source.read_text(encoding="utf8").splitlines():
        if not line or line.startswith("#"):
            continue
        page, name, origin, start, operation, end = line.split("|")
        partner = PARTNERS.get(operation[1:].split(":")[0]) if operation.startswith("@") else None
        if partner and ";" not in operation:
            yield f"{page}:{name}", origin, start, start + "." + partner, end


def maps():
    counts = Counter()
    for row in reagent_reference().itertuples():
        mol = Chem.MolFromSmiles(".".join(s for s in (row.substrate, row.second) if s))
        data = _electronic_map(mol)
        data["acid_base"] = _transfer_ranges(mol)
        json.dumps(data, allow_nan=False)
        for form in data["forms"]:
            assert sum(form["charges"].values()) == Chem.GetFormalCharge(mol)
            drawn = Chem.MolFromSmiles(form["mapped"])
            assert sorted(a.GetAtomMapNum() for a in drawn.GetAtoms()) == list(range(1, mol.GetNumAtoms()+1))
            for a in drawn.GetAtoms():
                original = mol.GetAtomWithIdx(a.GetAtomMapNum()-1)
                assert a.GetAtomicNum() == original.GetAtomicNum()
                assert a.GetIsotope() == original.GetIsotope()
        counts.update(examples=1, contributors=len(data["forms"]), truncated=int(data["limited"]),
                      atoms=len(data["atoms"]), missing_charge=sum(a["partial"] is None for a in data["atoms"]))
    print("Electronic maps:", dict(counts))


def generation():
    # Remove the supplied shortlist. A complete independent 1D assignment gives
    # a lower bound because the 2D link penalties are all nonnegative.
    example = _EXAMPLES["Distinguish two esters"]
    fields = {k: example.get(k, "") for k in _LABELS}
    args = _parse_fields(dict(fields, candidates="", partial=True))
    joint = _compare_candidates(**args)
    relaxed = _compare_candidates(**dict(args, correlations=[]))
    assert len(relaxed["candidates"]) == 96 and not relaxed["limited"]
    assert joint["leaders"] == relaxed["leaders"] == ["CCOC(C)=O"]
    assert joint["candidates"][0]["penalty"] == 0 < relaxed["candidates"][1]["penalty"]
    assert joint["leaders"][0] not in joint["limited"]
    print("Ester eligibility:", len(joint["candidates"]), "limited assignments:", len(joint["limited"]),
          "next lower bound:", relaxed["candidates"][1]["penalty"])


def evaluate():
    records = []
    training = set()
    for label, origin, substrate, mixture, target in cases():
        result = _review_search(mixture, 3, 60, expected=target)
        paths = result["paths"]
        connectivity = _key(Chem.MolFromSmiles(substrate), False)
        records.append((label, origin, connectivity, mixture, target, result))
        # Positive analogues only. A missing product in a teaching key is not a negative.
        for p in paths:
            if p["key"] == "exact" and len(p["steps"]) == 1:
                if sum(r["moves"] == p["moves"] for r in paths) == 1:
                    training.add((connectivity, f"{mixture} | {p['moves']} | +"))
    counts = Counter()
    for label, origin, connectivity, mixture, target, result in records:
        examples = "\n".join(sorted(row for key, row in training if key != connectivity))
        ranked = _review_search(mixture, 3, 60, examples, target)
        paths = ranked["paths"]
        assert {p["smiles"] for p in paths} == {p["smiles"] for p in result["paths"]}
        exact = [p for p in paths if p["key"] == "exact"]
        matched = any(p["key"] != "absent" for p in paths)
        stereo_request = any(c in target for c in "@/\\")
        counts.update(rows=1, paths=len(paths), rejected=len(result["rejected"]),
                      truncated=int(result["truncated"]), included=int(matched),
                      literal=int(bool(exact)), stereo_requests=int(stereo_request))
        if paths and any(p["vote"] > 0 for p in paths):
            best = [p for p in paths if p["vote"] == paths[0]["vote"]]
            counts.update(voted=1, voted_literal=int(bool(exact)),
                          breadth_first_literal=int(result["paths"][0]["key"] == "exact"),
                          top_tied_or_single=int(any(p in exact for p in best)),
                          top_single=int(len(best) == 1 and best[0] in exact))
        print(label, origin, len(paths), "literal" if exact else "connectivity" if matched else "absent",
              [p["moves"] for p in exact])
    print("Training pool before substrate exclusions:", len(training))
    print(dict(counts))


if __name__ == "__main__":
    maps()
    generation()
    evaluate()
