"""Solve linear synthesis clues by following complete forward predictions."""

from rdkit import Chem

from ._puzzle_inference import _infer
from ._reaction_audit import _resolve_reagent
from .planning import _syn_key, _syn_size, reaction_outcomes
from .prediction import _alias_index, _normalize, _partners, _profiles, predict_reaction
from .reactions import coupling_library
from .registry import reaction_registry


def _structure(value):
    if isinstance(value, str) and value.strip() and not any(c.isspace() for c in value):
        mol = Chem.MolFromSmiles(value)
        if mol is not None:
            return _syn_key(mol)
    raise ValueError(f"Use a SMILES string for each structure, got {value!r}.")


def _operation(value):
    if isinstance(value, str) and _normalize(value):
        if name := _alias_index.get(_normalize(value)):
            return name
        if value in reaction_registry:
            return value
        raw, partner, medium, _ = _resolve_reagent(value, None, "")
        if name := _alias_index.get(_normalize(raw)):
            # Preserve the exact formula/graph if it supplies part of the operation.
            return value if partner is not None or medium else name
    raise ValueError(
        f"Unknown reagent or reaction template: {value!r}. See reagent_reference()."
    )


def _is_profile(operation):
    return operation in _profiles or operation not in reaction_registry


def _predict(substrate, operation, partner, *, solvent="", temperature=None, enumerate_faces=False, alkoxide=None):
    if alkoxide is not None:
        from . import _enol_ether
        if operation not in _enol_ether._MODES or not partner or solvent or temperature is not None:
            raise ValueError("Ordered capture needs the ketone, halide and alkoxide in dry THF.")
        paths = tuple(_enol_ether._replay(Chem.MolFromSmiles(substrate), Chem.MolFromSmiles(partner), alkoxide))
        net = reaction_outcomes(substrate, operation, partner)
        mode = _enol_ether._MODES[operation]
        rival = "C" if mode == "O" else "O"
        competitors = sorted({p["product"] for p in paths if p["mode"] == rival})
        reason = f"1. {alkoxide} in dry THF; 2. {partner}. Competing {rival} capture: " + "; ".join(competitors)
        return [((p,), operation, "unranked", reason) for p, in net["outcomes"]
                if any(row["mode"] == mode and row["product"] == p for row in paths)], bool(
                    net["hit_match_cap"] or net["invalid_outcomes"])
    if _is_profile(operation):
        report = predict_reaction(substrate, operation, second=partner, solvent=solvent,
                                  temperature=temperature, enumerate_faces=enumerate_faces)
        rows = [
            (r.products, r.template, r.rank, report["reasoning"])
            for r in report["candidates"].itertuples()
        ]
        return rows, report["status"] == "incomplete"
    report = reaction_outcomes(substrate, operation, partner)
    rows = [
        (
            r["products"],
            operation,
            r["label"],
            reaction_registry[operation]["conditions"],
        )
        for r in report["ranked_outcomes"]
    ]
    return rows, bool(report["hit_match_cap"] or report["invalid_outcomes"])


def solve_synthesis_puzzle(
    structures, reagents, *, choices=(), partners=(), starts=(), max_checks=500, top=10
):
    """Fill '?' gaps in a chain of SMILES and reagents using forward predictions.

    Supply one more structure than arrow. Use '?' or 'formula:C2H4O' for
    an unknown product. Give starts for a missing first structure. Choices
    restrict unknown arrows; by default try all compatible reagent profiles.
    Named templates are also accepted. For couplings give partners in arrow
    order, with None for single-input steps. Inspect answers and steps together.
    The inferences table lists candidates per gap using one-based positions.
    A limited search cannot establish uniqueness.
    """
    for label, values in (
        ("structures", structures),
        ("reagents", reagents),
        ("choices", choices),
        ("partners", partners),
        ("starts", starts),
    ):
        if not isinstance(values, (list, tuple)):
            raise TypeError(f"{label} must be a list or tuple.")
    n = len(reagents)
    if not 1 <= n <= 20 or len(structures) != n + 1:
        raise ValueError("Use 1–20 arrows and one more structure than arrows.")
    if partners and len(partners) != n:
        raise ValueError("Use one partner per arrow, with None where not needed.")
    if _syn_size(max_checks, "max_checks", 1) > 5000 or _syn_size(top, "top", 1) > 100:
        raise ValueError("Use at most 5000 checks and 100 displayed answers.")
    partners = tuple(
        _structure(p) if p is not None else None for p in (partners or [None] * n)
    )
    clues = []
    for s in structures:
        if s == "?" or (isinstance(s, str) and s.startswith("formula:") and s[8:]):
            clues.append(s)
        else:
            clues.append(_structure(s))

    if clues[0] == "?" or clues[0].startswith("formula:"):
        if not starts:
            raise ValueError("Give candidate starts for an unknown starting structure.")
        seeds = dict.fromkeys(_structure(s) for s in starts)
    else:
        if starts:
            raise ValueError("Use starts only with a missing starting structure.")
        seeds = [clues[0]]
    pool = tuple(dict.fromkeys(map(_operation, choices))) or tuple(_profiles)
    arrows = []
    for i, name in enumerate(reagents):
        options = pool if name == "?" else [_operation(name)]
        valid = [
            op
            for op in options
            if (partners[i] is not None)
            == (op in (_partners if op in _profiles else coupling_library))
        ]
        if not valid:
            raise ValueError(
                f"Check the partner for arrow {i + 1} and the allowed reactions."
            )
        arrows.append(valid)

    return _infer(clues, reagents, arrows, partners, seeds, max_checks, top, _predict)
