"""Complete saponification of simple esters with optional acid workup."""

from rdkit import Chem
from ._reactivity import _acyl_spectators


# Formates, saturated acyl groups and aroyl groups; methyl, primary or
# secondary alkoxy groups. Exclude acylals (two oxygens on the same carbon).
_ESTER = Chem.MolFromSmarts(
    "[CX3;H1,$(C-[CX4,c])](=[O;D1])-[O;D2]-[CX4;!H0;!$(C(-O)-O)]"
)


def _sites(mol: Chem.Mol):
    """Require a single substrate with only supported ester functionality."""
    if mol is None or len(Chem.GetMolFrags(mol)) != 1:
        return ()
    sites = mol.GetSubstructMatches(_ESTER)
    if not sites:
        return ()

    # Permit unactivated aryl halides. Exclude aroyl activation, which
    # could introduce aromatic substitution under heated basic conditions.
    allowed = {idx for _, oxo, alkoxy, _ in sites for idx in (oxo, alkoxy)} | _acyl_spectators(mol)
    for atom in mol.GetAtoms():
        if atom.GetFormalCharge() or atom.GetNumRadicalElectrons():
            return ()
        if atom.GetAtomicNum() not in (1, 6) and atom.GetIdx() not in allowed:
            return ()

    return sites


def _saponify(mol: Chem.Mol, *, acidified=False) -> tuple[str, ...]:
    """Return all fragments with multiplicity, or abstain on unsupported substrates."""
    sites = _sites(mol)
    if not sites:
        return ()
    products = Chem.RWMol(mol)
    for acyl, _, alkoxy, _ in sites:
        products.RemoveBond(acyl, alkoxy)
        products.GetAtomWithIdx(alkoxy).SetNumExplicitHs(1)
        oxygen = Chem.Atom(8)
        oxygen.SetFormalCharge(0 if acidified else -1)
        products.AddBond(acyl, products.AddAtom(oxygen), Chem.BondType.SINGLE)
        if not acidified:
            sodium = Chem.Atom(11)
            sodium.SetFormalCharge(1)
            products.AddAtom(sodium)

    Chem.SanitizeMol(products)
    Chem.AssignStereochemistry(products, cleanIt=True, force=True)
    return tuple(sorted(Chem.MolToSmiles(products, isomericSmiles=True).split(".")))


def _path(m, row):
    """Reserve workup hydronium until every carboxylate has formed."""
    from ._carbonyl_flow import _Replay

    sites = _sites(m)
    acidified = row.template == "acidified ester saponification"
    if (not sites or (not acidified and row.template != "complete ester saponification")
            or row.changes.get("broken_bonds") != [(c, o) for c, _, o, _ in sites]
            or row.changes.get("formed_bonds") != [(c, "hydroxide oxygen") for c, _, _, _ in sites]):
        raise ValueError("Expected acyl–oxygen cleavage and hydroxide addition at every ester.")

    pair = "[OH-].[OH3+]" if acidified else "[OH-].[Na+]"
    inputs = ".".join([pair] * len(sites))
    waters = ("O",) * len(sites) if acidified else ()
    if acidified and (row.changes.get("net_inputs") != inputs or row.changes.get("coproducts") != waters):
        raise ValueError("Expected one hydroxide, workup hydronium and water per ester.")
    reagents = Chem.MolFromSmiles(inputs)
    state = Chem.CombineMols(m, reagents)
    hydroxides = list(range(m.GetNumAtoms(), state.GetNumAtoms(), 2))
    acids = [oh + 1 for oh in hydroxides] if acidified else []
    path = _Replay(state, hydroxides + acids)
    for i, ((c, oxo, alkoxy, _), oh) in enumerate(zip(sites, hydroxides), 1):
        prefix = f"Ester {i} (illustrative order): " if len(sites) > 1 else ""
        path.step(prefix + "Hydroxide adds to the carbonyl, forming a tetrahedral intermediate",
                  (oh, (oh, c), .35), ((c, oxo), oxo, -.35))
        path.step("Collapse restores C=O and releases the alkoxide",
                  (oxo, (oxo, c), .35), ((c, alkoxy), alkoxy, -.35))
        path.proton("The alkoxide takes the acid proton, leaving alcohol and carboxylate",
                    oh, alkoxy)
    for acid, oh in zip(acids, hydroxides):
        path.proton("Acid workup: carboxylate takes a proton from hydronium, giving acid and water",
                    acid, oh)
    if not row.products or not path.matches(row.products[0], (*row.products[1:], *waters)):
        raise ValueError("Saponification replay differs from the complete product group.")
    return path.steps
