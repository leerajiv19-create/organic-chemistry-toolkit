"""Translate individual role operations into a continuous pair-transfer ledger."""

from rdkit import Chem

from . import _role_engine
from ._carbon_substitution import _invert
from ._carbonyl_flow import _Replay
from ._cyanide_stages import _CHAINS


def _available(report):
    key = report["reagent"]
    return key in _CHAINS or key == _role_engine._KEY


def _addition(path, donor, carbon, acceptor, title):
    path.step(title, (donor, (donor, carbon), .35), ((carbon, acceptor), acceptor, -.35))


def _collapse(path, oxygen, carbon, leaving, title):
    path.step(title, (oxygen, (oxygen, carbon), .35), ((carbon, leaving), leaving, -.35))


def _hydrolysis(path, carbon, nitrogen, hydroxide, water):
    _addition(path, hydroxide, carbon, nitrogen, "Attack the nitrile carbon with hydroxide")
    path.proton("Protonate imidate nitrogen with water", water, nitrogen)
    path.proton("Base removes the imidic OH proton", hydroxide, water)
    _collapse(path, hydroxide, carbon, nitrogen, "Show the nitrogen-centered amidate contributor")
    path.proton("Protonate nitrogen to give the amide", water, nitrogen)
    _addition(path, water, carbon, hydroxide, "Add hydroxide to the amide carbonyl")
    path.proton("Formal proton relay to nitrogen before ammonia departure", water, nitrogen)
    _collapse(path, hydroxide, carbon, nitrogen, "Collapse to carboxylate and ammonia")


def _replay(path, stage, n):
    """All positions use the same mixture, including reserved later feeds."""
    first, second, *rest = (i-1 for i in stage["site"])
    role = stage["template"]
    if role == "activate alcohol":
        base = next(i for i in range(n, path.state.GetNumAtoms())
                    if path.state.GetAtomWithIdx(i).GetAtomicNum() == 7)
        path.step("Alcohol attacks sulfur as chloride leaves",
                  (second, (second, n+1), .35), ((n+1, n), n, -.35))
        path.proton("Triethylamine accepts the oxygen proton", second, base)
    elif role == "displace":
        before = path.state
        path.step("Backside displacement inverts the attacked carbon",
                  (n, (n, first), .35), ((first, second), second, -.35))
        _invert(before, path.state, first, second)
    elif role == "reduce aldehyde":
        _addition(path, n, first, second, "Transfer hydride to carbonyl carbon")
        path.proton("Protonate the alkoxide", n+1, second)
    elif role == "reduce nitrogen" and stage["kind"] == "azide":
        # The handle begins at the alkyl carbon; its C–N bond stays intact.
        middle, terminal = rest
        _addition(path, n, second, middle, "Formal hydride addition at the attached N; show a triazenide equivalent")
        path.step("Form N₂ as the N–N bond pair returns to the attached nitrogen",
                  (terminal, (middle, terminal), .35), ((second, middle), second, -.35))
        path.proton("Workup gives the isolated primary amine", n+1, second)
    elif role == "reduce nitrogen" and stage["kind"] == "nitrile":
        _addition(path, n, first, second, "First hydride gives a metal-bound imine equivalent")
        _addition(path, n+1, first, second, "Second hydride; formal charges omit aluminum coordination")
        path.proton("Workup: protonate nitrogen", n+2, second)
        path.proton("Workup: second proton gives the isolated free amine", n+3, second)
    elif role == "hydrolyze" and stage["kind"] in _role_engine._ESTERS:
        carbon, oxygen, _ = rest
        salt = "acetate" if stage["kind"] == "acetate" else "carboxylate"
        _addition(path, n, carbon, oxygen, "Add hydroxide to the ester carbonyl")
        _collapse(path, oxygen, carbon, second, "Release the alkoxide without breaking the alkyl C–O bond")
        path.proton(f"Proton transfer gives the alcohol and {salt}", n, second)
    elif role == "hydrolyze" and stage["kind"] == "nitrile":
        _hydrolysis(path, first, second, n, n+1)
    elif role == "protonate":
        path.proton("Acid workup protonates the carboxylate", n, rest[0])
    else:
        raise ValueError("No independent arrow model for this operation.")


def _path(m, key, row):
    if key in _CHAINS:
        rows = _role_engine._predict(m, key, "", None, [])
        if len(rows) != 1 or [s["product"] for s in rows[0]["changes"]["steps"]] != [
                s["product"] for s in row.changes["steps"]]:
            raise ValueError("Independent operation sequence disagrees with the named sequence.")
        changes = rows[0]["changes"]
    else:
        from ._role_review import _endpoint
        if _endpoint(m, row)[0] is None:
            raise ValueError("The reagent sequence does not match the recorded stages.")
        changes = row.changes
    parser = Chem.SmilesParserParams()
    parser.removeHs = False
    mix = Chem.CombineMols(m, Chem.MolFromSmiles(changes["net_inputs"], parser))
    path = _Replay(mix, [a.GetIdx() for a in mix.GetAtoms() if a.GetAtomicNum() == 8])
    n, extras = m.GetNumAtoms(), []
    for stage in changes["steps"]:
        _replay(path, stage, n)
        n += Chem.MolFromSmiles(stage["feed"], parser).GetNumAtoms()
        extras.extend(stage["coproducts"])
        # Check the full isolated organic drawing, including spatial configuration.
        indices = [a.GetAtomMapNum()-1 for a in Chem.MolFromSmiles(stage["mapped_after"]).GetAtoms()]
        pieces = []
        fragments = Chem.GetMolFrags(path.state, asMols=True, fragsMolAtomMapping=pieces)
        actual, ids = next((f, ids) for f, ids in zip(fragments, pieces) if indices[0] in ids)
        for atom, idx in zip(actual.GetAtoms(), ids):
            if atom.GetAtomicNum() != 1:
                atom.SetAtomMapNum(idx + 1)
        if Chem.MolToSmiles(Chem.RemoveHs(actual)) != stage["mapped_after"]:
            raise ValueError("Electron transfers did not reproduce an isolated intermediate.")
    if not path.matches(row.products[0], extras):
        raise ValueError("Final product or other fragments differ from the isolated sequence.")
    return path.steps
