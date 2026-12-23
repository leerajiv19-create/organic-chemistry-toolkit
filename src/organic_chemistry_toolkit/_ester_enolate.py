"""One equivalent of LDA on an alkyl ester, before trapping or quenching."""

from rdkit import Chem

from ._exam_workups import _row

_KEY = "LDA (1 equiv)"
_KIND = "ester enolate formation"
_ESTER = Chem.MolFromSmarts("[CX4;!H0]-[CX3](=[OX1])-[OX2]-[CX4]")
_INPUTS = "[N-](C(C)C)C(C)C.[Li+]"
_EXTRAS = ("CC(C)NC(C)C", "[Li+]")
_LIMIT = ("Require one simple open-chain alkyl ester with an alpha C-H site and "
          "one equivalent of LDA in cold, dry THF or ether, without a trap or workup.")


def _register(add):
    add(_KEY + "|1 equiv LDA|1 equivalent lithium diisopropylamide", "acid-base",
        "Diisopropylamide removes an ester alpha proton, forming the resonance-stabilized "
        "enolate and diisopropylamine.", _LIMIT, "CCOC(=O)CCc1ccccc1", _KEY)


def _site(m):
    if (m is None or len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetFormalCharge() or a.GetIsotope() or a.GetAtomMapNum()
                   or a.GetNumRadicalElectrons() or (a.IsInRing() and not a.GetIsAromatic())
                   for a in m.GetAtoms())
            or [a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6] != [8, 8]):
        return None
    # The ester accounts for both oxygens and the only non-aromatic multiple bond.
    site = m.GetSubstructMatch(_ESTER)
    if site and sum(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                    for b in m.GetBonds()) == 1:
        return site
    return None


def _flow(m, alpha):
    from ._carbonyl_flow import _Replay

    path = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(_INPUTS)), [alpha])
    path.proton("Diisopropylamide takes the alpha H; the C-H pair stays on carbon",
                alpha, m.GetNumAtoms())
    path.state.GetAtomWithIdx(alpha).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    return path


def _predict(m, medium, temperature, notes):
    site = _site(m)
    if (not site or medium not in {"", "thf", "drythf", "ether", "dryether", "diethylether"}
            or (temperature is not None and not -100 <= temperature <= 0)):
        notes.append(_LIMIT)
        return []
    notes.append("Assume cold, dry THF or ether before workup. Diisopropylamine and formal "
                 "[Li+] are included in the ledger; lithium coordination and aggregation are omitted.")
    alpha = site[0]
    path = _flow(m, alpha)
    parts = Chem.MolToSmiles(Chem.RemoveHs(path.state)).split(".")
    for extra in _EXTRAS:
        parts.remove(extra)
    product, = parts
    changes = {"proton_site": alpha, "broken_bonds": [(alpha, "H")], "charge_change": -1,
               "net_inputs": _INPUTS, "coproducts": _EXTRAS}
    row = _row(product, _KIND, _KEY,
               f"C[{alpha}] is the only ester alpha C-H site. The C-anion shown and the "
               "oxygen-centered resonance contributor describe one delocalized enolate.",
               "Alpha configuration is lost. No enolate E/Z preference is assigned.", changes)
    row["sites"] = {n: (0, i) for n, i in enumerate(site, 1)}
    return [row]


def _endpoint(m, row):
    """Check the localized contributor directly against the starting ester."""
    invalid = None, _KIND, "Incorrect ester site, enolate graph or LDA inventory."
    site = _site(m)
    if (not site or row.template != _KEY or row.mechanism != _KIND
            or row.sites != {n: (0, i) for n, i in enumerate(site, 1)}
            or row.changes.get("proton_site") != site[0]
            or row.changes.get("broken_bonds") != [(site[0], "H")]
            or row.changes.get("charge_change") != -1
            or row.changes.get("net_inputs") != _INPUTS
            or row.changes.get("coproducts") != _EXTRAS):
        return invalid
    expected = Chem.Mol(m)
    alpha = expected.GetAtomWithIdx(site[0])
    alpha.SetNumExplicitHs(alpha.GetTotalNumHs() - 1)
    alpha.SetNoImplicit(True)
    alpha.SetFormalCharge(-1)
    alpha.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    Chem.SanitizeMol(expected)
    if row.products != (Chem.MolToSmiles(expected),):
        return invalid
    return expected, _KIND, "Verified alpha proton loss, charge, remote stereo and LDA ledger."


def _path(m, row):
    target, _, note = _endpoint(m, row)
    if target is None:
        raise ValueError(note)
    path = _flow(m, row.changes["proton_site"])
    if not path.matches(row.products[0], _EXTRAS):
        raise ValueError("Transfer did not recover the enolate, lithium and diisopropylamine.")
    return path.steps
