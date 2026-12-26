"""Grignard route intermediates and protected carbonyl spectators."""

from rdkit import Chem

from ._carbonyl_flow import _grignard


_ESTER = "ester Grignard acyl substitution"
_ADDITION = "Grignard addition"
_TBS = Chem.MolFromSmarts("[CX4]-[OX2]-[SiX4]([CH3])([CH3])-[CX4]([CH3])([CH3])[CH3]")


def _protected_path(m, row, partner):
    """Permit intact alcohol TBS ethers only, never arbitrary Si functionality."""
    if partner is None or any(
        len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope() or a.GetAtomMapNum()
            for a in mol.GetAtoms())
        for mol in (m, partner)
    ):
        raise ValueError("Expected neutral, connected, unlabeled reactants.")
    carbonyls = m.GetSubstructMatches(Chem.MolFromSmarts("[CX3]=O"))
    if len(carbonyls) != 1 or m.HasSubstructMatch(Chem.MolFromSmarts("[CH]#C")):
        raise ValueError("Requires one carbonyl and no acidic alkyne H.")
    (c, o), = carbonyls
    allowed = {o}
    for _, ether, silicon, *_ in m.GetSubstructMatches(_TBS):
        allowed.update((ether, silicon))
    if row.template == _ESTER:
        ester = m.GetSubstructMatch(Chem.MolFromSmarts("[#6]-[CX3](=O)!@[OX2]-[CX4]"))
        if not ester or ester[1:3] != (c, o):
            raise ValueError("Expected an acyclic ester.")
        allowed.add(ester[3])
    elif row.template != _ADDITION or any(
        a.GetIdx() != o and a.GetAtomicNum() != 6 for a in m.GetAtomWithIdx(c).GetNeighbors()
    ):
        raise ValueError("Expected an aldehyde or ketone.")
    if any(a.GetAtomicNum() != 6 and a.GetIdx() not in allowed for a in m.GetAtoms()):
        raise ValueError("Unsupported spectator for protected Grignard replay.")
    path, extras = _grignard(m, row, partner, c, o)
    if len(row.products) != 1 or not path.matches(row.products[0], extras):
        raise ValueError("Protected Grignard products or coproducts differ.")
    return path.steps


def _intermediate(step):
    """Select the verified prefix of a double addition, never its alcohol endpoint."""
    from ._arrow_editor import _ledger_mol
    from ._route_reagents import _inputs
    from .electron_flow import _fragments, generate_mechanism

    try:
        flow = generate_mechanism(**_inputs(step, "Grignard"), show=False)
    except ValueError:
        return
    ketone = step["forward_product"]
    for path, row in enumerate(flow["candidates"].itertuples(), 1):
        if row.template != _ESTER or row.changes.get("ketone") != ketone:
            continue
        frames = flow["steps"]
        if frames.empty:
            return
        frames = frames[frames.path == path]
        if len(frames) != 5 or not frames.verified.all():
            continue
        collapse = frames.iloc[1]
        if ketone not in _fragments(_ledger_mol(collapse.mapped_after)):
            continue
        return frames.iloc[:2]
