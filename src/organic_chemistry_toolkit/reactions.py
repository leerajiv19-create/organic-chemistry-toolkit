from functools import lru_cache
from itertools import product as _cartesian_product
from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem import Draw
from scipy.interpolate import PchipInterpolator
from IPython.display import display
import numpy as np
from ._aromatic_preference import _refine_eas_scores
from ._plots import _show, _subplots
from rdkit.Chem import rdChemReactions
from .core import _mol_label, _safe_gasteiger, molecule


def reaction_profile(energies, labels=None):
    """Plot a smooth PCHIP reaction coordinate energy diagram."""
    energies = np.asarray(energies, dtype=float)
    if energies.ndim != 1 or len(energies) < 2 or not np.all(np.isfinite(energies)):
        raise ValueError("Supply at least two finite energies.")
    if labels is not None and len(labels) != len(energies):
        raise ValueError("Supply one label per energy.")

    x = np.arange(len(energies))
    curve = PchipInterpolator(x, energies)
    xx = np.linspace(0, len(energies) - 1, 500)

    fig, ax = _subplots(figsize=(9, 5))
    ax.plot(xx, curve(xx))
    ax.scatter(x, energies)

    if labels is None:
        labels = [f"State {i + 1}" for i in range(len(energies))]

    for i, energy in enumerate(energies):
        ax.annotate(
            labels[i],
            (x[i], energy),
            xytext=(0, 12),
            textcoords="offset points",
            ha="center",
        )

    ax.set(xlabel="Reaction coordinate", ylabel="Relative energy (kJ/mol)", xticks=[])
    ax.margins(y=0.2)
    _show(fig)

    print("Overall energy change:", energies[-1] - energies[0], "kJ/mol")


_SYNTHESIS_ALIASES = {
    "alkene bromination": "bromination",
    "alkene epoxidation": "epoxidation",
    "alkyl halide substitution": "halide to alcohol",
    "aldehyde oxidation": "aldehyde to carboxylic acid",
    "secondary alcohol oxidation": "secondary alcohol to ketone",
    "primary alcohol oxidation": "primary alcohol to aldehyde",
}


def reaction_products(
    name, reaction, *, return_details=False, major_only=False, max_outcomes=1000, max_display=12
):
    """Apply a reaction template (including common aliases) via synthesis()."""
    from .planning import synthesis

    canonical = _SYNTHESIS_ALIASES.get(reaction, reaction)
    result = synthesis(
        name,
        canonical,
        return_details=return_details,
        max_outcomes=max_outcomes,
        max_display=max_display,
        major_only=major_only,
    )
    if return_details and isinstance(result, dict):
        result["reaction"] = reaction
    return result


def _stereo_check(smiles, target):
    from .planning import _syn_key

    if smiles == target:
        return "exact_match"
    a, b = map(Chem.MolFromSmiles, (smiles, target))
    # Symmetric ring traversal can reverse both local @ tags without
    # changing relative configuration. Compare isomeric keys before
    # deciding that a stereocenter was left unspecified.
    if _syn_key(a) == _syn_key(b):
        return "exact_match"
    stripped = [Chem.Mol(m) for m in (a, b)]
    for m in stripped:
        Chem.RemoveStereochemistry(m)
    if _syn_key(stripped[0]) != _syn_key(stripped[1]):
        return "connectivity_mismatch"
    # Compare partially assigned molecules in both directions.
    if a.HasSubstructMatch(b, useChirality=True) or b.HasSubstructMatch(a, useChirality=True):
        return "stereochemistry_unspecified"
    return "stereochemistry_mismatch"


def _retro_forward_check(precursors, reaction, target_key):
    """Replay a forward template; an incomplete search is not a failed match."""
    from .planning import _syn_key, reaction_outcomes

    if any(mol is None for mol in precursors):
        return "error", ["Precursor could not be sanitized."]
    if len(precursors) == 1 and reaction in synthesis_library:
        orders = (tuple(precursors),)
    elif len(precursors) == 2 and reaction in coupling_library:
        ordered = tuple(precursors)
        orders = (ordered,) if _syn_key(ordered[0]) == _syn_key(ordered[1]) else (ordered, ordered[::-1])
    else:
        return "unavailable", [f"No forward template with the required inputs for {reaction}."]

    errors = []
    comparisons = set()
    capped = False
    for order in orders:
        try:
            result = reaction_outcomes(order[0], reaction, second=order[1] if len(order) == 2 else None)
        except Exception as exc:
            errors.append(f"{type(exc).__name__}: {exc}")
            continue
        if result["blocked"]:
            return "blocked", [f"Forward {reaction} was blocked by a functional-group restriction."]
        if any(target_key in group for group in result["outcomes"]):
            return "exact_match", []
        comparisons.update(_stereo_check(s, target_key) for group in result["outcomes"] for s in group)
        capped = capped or result["hit_match_cap"]

    if "stereochemistry_unspecified" in comparisons:
        return "stereochemistry_unspecified", [
            "Connectivity matches but the stereo detail differs. Compare specified configurations in the forward product and target."
        ]
    if errors:
        return "error", [f"Could not complete forward {reaction}: {'; '.join(dict.fromkeys(errors))}"]
    if capped:
        return "inconclusive", [f"Forward {reaction} hit the match cap before confirming the target."]
    if "stereochemistry_mismatch" in comparisons:
        return "stereochemistry_mismatch", ["Different specified configuration."]
    return "connectivity_mismatch", [f"Forward {reaction} did not regenerate the target."]


_RETRO_TEMPLATES = [
    # (disconnection label, reverse SMARTS, forward reaction name, category)
    (
        "Ketone from secondary alcohol",
        "[#6:1][C:2](=[O:3])[#6:4]>>[#6:1][CH:2]([OH:3])[#6:4]",
        "PCC secondary alcohol oxidation",
        "Oxidation",
    ),
    (
        "Aldehyde from primary alcohol",
        "[#6:1][CH:2]=[O:3]>>[#6:1][CH2:2][OH:3]",
        "PCC primary alcohol oxidation",
        "Oxidation",
    ),
    (
        "Secondary alcohol from ketone",
        "[#6:1][CX4;H1:2]([OH:3])[#6:4]>>[#6:1][C;H0:2](=[OH0:3])[#6:4]",
        "NaBH4 ketone reduction",
        "Reduction",
    ),
    (
        "Primary alcohol from aldehyde",
        "[#6:1][CX4;H2:2][OH:3]>>[#6:1][CH:2]=[OH0:3]",
        "NaBH4 aldehyde reduction",
        "Reduction",
    ),
    (
        "Ester from acid and alcohol",
        "[CX3;!$(C(=O)[N,S]);!$(C(=O)(O)O):1](=[O:2])!@[OX2:3][#6;!$(C=O):4]>>[C:1](=[O:2])O.[OH:3][#6:4]",
        "esterification",
        "C-O disconnection",
    ),
    (
        "Amide from acid and amine",
        "[CX3;!$(C(=O)[O,S]);!$(C(=O)(N)N):1](=[O:2])!@[NX3;+0:3]>>[C:1](=[O:2])O.[N:3]",
        "amide formation",
        "C-N disconnection",
    ),
    ("Alcohol from alkyl halide", "[C@;X4;!H0;+0:1][OH]>>[C@@:1]Br", "halide to alcohol", "FGI"),
    (
        "Carboxylic acid from aldehyde",
        "[C:1](=[O:2])[OH]>>[CH:1]=[O:2]",
        "aldehyde to carboxylic acid",
        "Oxidation",
    ),
    ("Carboxylic acid from nitrile", "[C:1](=O)[OH]>>[C:1]#N", "nitrile hydrolysis", "FGI"),
    (
        "Nitrile from alkyl halide",
        "[C@;X4;!H0;+0:1]C#N>>[C@@:1]Br",
        "halide to nitrile",
        "C-C disconnection",
    ),
    (
        "Alkene from alcohol dehydration",
        "[C:1]=[C:2]>>[C:1](O)[C:2]",
        "alcohol dehydration",
        "Elimination",
    ),
    (
        "Alkene from alkyl halide (E2)",
        "[C:1]=[C:2]>>[C:1](Br)[C:2]",
        "dehydrohalogenation",
        "Elimination",
    ),
    (
        "Imine from carbonyl and primary amine",
        "[CX3;+0;!$(C-[!#6]):1]=!@[NX2;+0:2]-[CX4,c:3]>>[C:1]=O.[NH2:2]-[*:3]",
        "imine formation",
        "C-N disconnection",
    ),
    (
        "Biaryl from Suzuki coupling",
        "[c:1]-[c:2]>>[c:1]Br.[c:2]B(O)O",
        "Suzuki coupling",
        "C-C disconnection",
    ),
    (
        "Cyclohexene from Diels-Alder",
        "[C:1]1[C:2]=[C:3][C:4][C:5][C:6]1>>[C:1]=[C:2][C:3]=[C:4].[C:5]=[C:6]",
        "Diels-Alder",
        "Cycloaddition",
    ),
    # C-C couplings & carbonyl additions
    (
        "Secondary alcohol from aldehyde + Grignard",
        "[#6:1][CX4;H1:2]([OH:3])[#6:4]>>[#6:1][CH:2]=[OH0:3].[#6:4][Mg]Br",
        "Grignard addition",
        "C-C disconnection",
    ),
    (
        "Tertiary alcohol from ketone + Grignard",
        "[#6:1][CX4;H0:2]([OH:3])([#6:4])[#6:5]>>[#6:1][C;H0:2](=[OH0:3])[#6:4].[#6:5][Mg]Br",
        "Grignard addition",
        "C-C disconnection",
    ),
    (
        "Primary alcohol from epoxide + Grignard",
        "[#6:1][CX4:2][CX4:3][OH:4]>>[#6:1][Mg]Br.[C:2]1[C:3][O:4]1",
        "Grignard epoxide opening",
        "C-C disconnection",
    ),
    (
        "Carboxylic acid from an explicit carbon dioxide partner",
        "[#6:1][C:2](=[O:3])[OH:4]>>[#6:1][Mg]Br.[O:3]=[C:2]=[OH0:4]",
        "Grignard addition to CO2",
        "C-C disconnection",
    ),
    (
        "Carboxylic acid from Grignard carboxylation",
        "[#6:1]C(=O)[OH]>>[#6:1][Mg]Br",
        "Grignard carboxylation",
        "C-C disconnection",
    ),
    (
        "Alkene from Wittig reaction",
        "[C:1]=[C:2]>>[C:1]=O.[P+](c1ccccc1)(c1ccccc1)(c1ccccc1)[C-:2]",
        "Wittig reaction",
        "C-C disconnection",
    ),
    (
        "Terminal alkyne from ethyne and a primary or methyl bromide",
        "[CH;D1:1]#[C:2]-!@[CX4;H2,H3:3]>>[CH:1]#[CH:2].[C:3]Br",
        "acetylide alkylation",
        "C-C disconnection",
    ),
    (
        "Internal alkyne from acetylide alkylation",
        "[#6:1][C:2]#[C:3][CX4;H2,H3:4]>>[#6:1][C:2]#[CH:3].[C:4]Br",
        "acetylide alkylation",
        "C-C disconnection",
    ),
    (
        "Open a cyclic aldol at its alpha–beta bond",
        "[CX4;r5,r6:1]([C:2]=[O:3])@[CX4:4][OH:5]>>([C:1][C:2]=[O:3].[C:4]=[O:5])",
        "intramolecular aldol addition",
        "C-C disconnection",
    ),
    (
        "Open a conjugated ring and restore the second carbonyl",
        "[C;r5,r6:1]([C:2]=[O:3])=&@[C:4]>>([C:1][C:2]=[O:3].[C:4]=O)",
        "intramolecular aldol condensation",
        "C-C disconnection",
    ),
    (
        "Beta-hydroxy carbonyl from aldol addition",
        "[CX4;!H0:1]([C:2]=[O:3])[CX4;H1:4][OH:5]>>[C:1][C:2]=[O:3].[CH:4]=[O:5]",
        "aldol addition",
        "C-C disconnection",
    ),
    (
        "Beta-hydroxy carbonyl from ketone aldol addition",
        "[CX4;!H0:1]([C:2]=[O:3])[CX4;H0:4]([#6:6])[OH:5]>>[C:1][C:2]=[O:3].[C;H0:4]([#6:6])=[O:5]",
        "aldol addition",
        "C-C disconnection",
    ),
    (
        "Alpha,beta-unsaturated carbonyl from aldol dehydration",
        "[C:1](=[O:2])[C:3]=[C:4]>>[C:1](=[O:2])[C:3][C:4]O",
        "aldol dehydration",
        "Elimination",
    ),
    (
        "1,5-Dicarbonyl from Michael addition",
        "[CX4:1]([C:2]=[O:3])[CX4:4][CX4;!H0:5][C:6]=[O:7]>>[C:1][C:2]=[O:3].[C:4]=[C:5][C:6]=[O:7]",
        "Michael addition",
        "C-C disconnection",
    ),
    (
        "Beta-keto ester from Claisen condensation",
        "[#6:5][C:6](=[O:7])[CX4:1][C:2](=[O:3])O[#6:4]>>[C:1][C:2](=[O:3])O[#6:4].[#6:5][C:6](=[O:7])OC",
        "Claisen condensation",
        "C-C disconnection",
    ),
    # Ethers & amines
    (
        "Beta-amino ester from alkyl acrylate and secondary amine",
        "[OX2;$(O[CX4]):5][C:3](=[O:4])[CH2:2][CH2:1]!@[NX3;H0;+0:6]>>[O:5][C:3](=[O:4])[CH:2]=[CH2:1].[NH:6]",
        "aza-Michael addition",
        "C-N disconnection",
    ),
    (
        "Beta-amino ketone from enone and amine",
        "[#6:5][C:3](=[O:4])[CX4;!H0:2][CX4:1]!@[NX3;+0;H0,H1:6]>>[#6:5][C:3](=[O:4])[C:2]=[C:1].[N:6]",
        "aza-Michael addition",
        "C-N disconnection",
    ),
    (
        "Ether from Williamson synthesis",
        "[CX4:1][O:2][CX4;H2,H3:3]>>[C:1][OH:2].[C:3]Br",
        "Williamson ether synthesis",
        "C-O disconnection",
    ),
    (
        "Amine from amide reduction",
        "[CX4;H2:1][NX3;+0;!$(NC=O):2]>>[C:1](=O)[N:2]",
        "LiAlH4 amide reduction",
        "Reduction",
    ),
    (
        "Primary amine from nitrile reduction",
        "[CX4;H2;$([C][#6]):1][NH2:2]>>[CH0:1]#[NH0:2]",
        "LiAlH4 nitrile reduction",
        "Reduction",
    ),
    (
        "Secondary amine from aldehyde reductive amination",
        "[CX4;H2:1]!@[NH;D2;+0:3]-[CX4,c:4]>>[CH:1]=O.[NH2:3]-[*:4]",
        "reductive amination",
        "C-N disconnection",
    ),
    (
        "Secondary amine from ketone reductive amination",
        "[CX4;H1:1]([#6:2])!@[NH;D2;+0:3]-[CX4,c:4]>>[C;H0:1]([#6:2])=O.[NH2:3]-[*:4]",
        "reductive amination",
        "C-N disconnection",
    ),
    # Carboxylic acid derivatives & oxidations
    (
        "Acid chloride from carboxylic acid",
        "[C:1](=[O:2])Cl>>[C:1](=[O:2])O",
        "acid chloride formation",
        "FGI",
    ),
    ("Amide from acid chloride", "[C:1](=[O:2])[NH2]>>[C:1](=[O:2])Cl", "acid chloride to amide", "FGI"),
    (
        "Ester from Baeyer-Villiger oxidation",
        "[#6:1][C:2](=[O:3])O[#6:4]>>[#6:1][C:2](=[O:3])[#6:4]",
        "Baeyer-Villiger oxidation",
        "Oxidation",
    ),
    # Alkene / alkyne FGI
    ("Epoxide from alkene", "[C:1]1[C:2]O1>>[C:1]=[C:2]", "epoxidation", "Oxidation"),
    ("1,2-Diol from alkene", "[C:1]([OH])[C:2][OH]>>[C:1]=[C:2]", "dihydroxylation", "Oxidation"),
    ("1,2-Dibromide from alkene", "[C:1](Br)[C:2]Br>>[C:1]=[C:2]", "bromination", "Addition"),
    (
        "(Z)-Alkene from alkyne (Lindlar)",
        "[#6:1]/[CH;!r3;!r4;!r5;!r6;!r7:2]=[CH:3]\\[#6:4]>>[#6:1][C:2]#[C:3][#6:4]",
        "Lindlar reduction",
        "Reduction",
    ),
    (
        "(E)-Alkene from alkyne (dissolving metal)",
        "[#6:1]/[CH;!r3;!r4;!r5;!r6;!r7:2]=[CH:3]/[#6:4]>>[#6:1][C:2]#[C:3][#6:4]",
        "dissolving metal reduction",
        "Reduction",
    ),
    # Aromatic chemistry
    (
        "Nitroarene from aromatic nitration",
        "[c:1][N+](=O)[O-]>>[cH:1]",
        "aromatic nitration",
        "Aromatic",
    ),
    ("Bromoarene from aromatic bromination", "[c:1]Br>>[cH:1]", "aromatic bromination", "Aromatic"),
    ("Chloroarene from aromatic chlorination", "[c:1]Cl>>[cH:1]", "aromatic chlorination", "Aromatic"),
    (
        "Aryl ketone from Friedel-Crafts acylation",
        "[c:1]C(=O)C>>[cH:1]",
        "Friedel-Crafts acetylation",
        "Aromatic",
    ),
    (
        "Aniline from nitroarene reduction",
        "[c:1][NH2;+0:2]>>[c:1][NH0+:2](=O)[O-]",
        "aromatic nitro reduction",
        "Aromatic",
    ),
    ("Diazonium ion from aniline", "[c:1][N+]#N>>[c:1]N", "aniline diazotization", "Aromatic"),
    *[
        (f"{group} from an aryl diazonium ion", f"[c:1]{pattern}>>[c:1][N+]#N", name, "Aromatic")
        for group, pattern, name in (
            ("Phenol", "[OH]", "diazonium hydrolysis"),
            ("Fluoroarene", "F", "Balz-Schiemann reaction"),
            ("Iodoarene", "I", "diazonium iodination"),
            ("Bromoarene", "Br", "Sandmeyer bromination"),
            ("Chloroarene", "Cl", "Sandmeyer chlorination"),
            ("Aryl nitrile", "C#N", "Sandmeyer cyanation"),
        )
    ],
    *[
        (f"Arene before {name}", f"[c:1]{pattern}>>[cH:1]", name, "Aromatic")
        for pattern, name in (
            ("[CH3]", "Friedel-Crafts methylation"),
            ("[CH2][CH3]", "Friedel-Crafts ethylation"),
            ("[CH]([CH3])[CH3]", "Friedel-Crafts isopropylation"),
            ("[CH]([CH3])[CH2][CH3]", "Friedel-Crafts sec-butylation"),
            ("[CH]1[CH2][CH2][CH2][CH2]1", "Friedel-Crafts cyclopentylation"),
            ("[CH]1[CH2][CH2][CH2][CH2][CH2]1", "Friedel-Crafts cyclohexylation"),
            ("S(=O)(=O)[OH]", "aromatic sulfonation"),
        )
    ],
    ("Aryl acid from a methyl group", "[c:1]C(=O)[OH]>>[c:1]C", "benzylic oxidation", "Oxidation"),
    ("Aryl ether from phenol", "[c:1][O:2][CH3]>>[c:1][OH:2]", "phenol methylation", "Aromatic"),
    (
        "Aryl ketone from an arene and acyl chloride",
        "[c:1]!@[C:2](=[O:3])[#6:4]>>[cH:1].[C:2](=[O:3])([#6:4])Cl",
        "Friedel-Crafts acylation",
        "C-C disconnection",
    ),
    # Alkyl halides from alcohols
    ("Alkyl halide from alcohol", "[C@;X4;!H0;+0:1]Cl>>[C@@:1]O", "alcohol to chloride", "FGI"),
    ("Alkyl halide from alcohol", "[C@;X4;!H0;+0:1]Br>>[C@@:1]O", "alcohol to bromide", "FGI"),
    ("Alkyl halide from alcohol", "[CX4:1][I]>>[C:1]O", "alcohol to iodide", "FGI"),
]


@lru_cache(maxsize=512)
def _reverse_rule(smarts):
    return rdChemReactions.ReactionFromSmarts(smarts)


def _precursor_geometries(target, mol):
    """Vary only reconstructed pi bonds whose product centres are configured."""
    atoms = {a.GetIntProp("old_mapno"): a for a in mol.GetAtoms() if a.HasProp("old_mapno")}
    pairs = ((1, 2), (3, 4)) if 1 in atoms else ((5, 6),)
    ends = (1, 4) if 1 in atoms else (5, 6)
    if not all(i in atoms and target.GetAtomWithIdx(atoms[i].GetIntProp("react_atom_idx"))
               .GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for i in ends):
        return
    bonds = []
    for i, j in pairs:
        bond = mol.GetBondBetweenAtoms(atoms[i].GetIdx(), atoms[j].GetIdx())
        if bond.IsInRing() or bond.GetBondType() != Chem.BondType.DOUBLE:
            continue
        a, b = bond.GetBeginAtom(), bond.GetEndAtom()
        if min(a.GetDegree(), b.GetDegree()) < 2:
            return
        refs = [next(n.GetIdx() for n in x.GetNeighbors() if n.GetIdx() != y.GetIdx())
                for x, y in ((a, b), (b, a))]
        bonds.append((bond.GetIdx(), refs))
    if not bonds:
        return
    for choices in _cartesian_product((Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ),
                                      repeat=len(bonds)):
        variant = Chem.Mol(mol)
        for (idx, refs), geometry in zip(bonds, choices):
            alkene = variant.GetBondWithIdx(idx)
            alkene.SetStereoAtoms(*refs)
            alkene.SetStereo(geometry)
        Chem.SetDoubleBondNeighborDirections(variant)
        yield Chem.MolToSmiles(variant)


def retrosynthesis(name, *, check_forward=True, compatible_only=False, return_details=False):
    """Show one-step precursor sets from curated reverse templates.

    When check_forward=True, each precursor set is also checked against
    its forward template and functional-group restrictions. A match means the
    template regenerated the target structure, not that the route is practical.
    Set compatible_only=True (requires check_forward=True) to keep only
    exact and stereo-unresolved matches. Filter forward_status for exact_match to require stereo.
    In detailed results, forward_compatible is True for a match, False for a
    failed or blocked check, and None when no conclusive check was made.
    """
    return _retrosynthesis(name, check_forward=check_forward, compatible_only=compatible_only,
                           return_details=return_details)


def _retrosynthesis(name, *, check_forward=True, compatible_only=False, return_details=False,
                    ketone_index=None):
    from ._disconnections import _ALKYL_KETONE, _DEOXYGENATIONS
    from .templates import reaction_conditions
    from .planning import _syn_groups, _syn_key

    if compatible_only and not check_forward:
        raise ValueError("compatible_only requires check_forward")
    mol = molecule(name)
    target_key = _syn_key(mol)
    cond_map = reaction_conditions

    candidates = []
    seen = set()
    for order_idx, (description, smarts, forward_name, category) in enumerate(_RETRO_TEMPLATES):
        if smarts == _ALKYL_KETONE and ketone_index == {}:
            continue
        rxn = _reverse_rule(smarts)
        if rxn is None:
            continue
        groups, _, capped = _syn_groups(rxn, [mol], reverse_of=forward_name)
        keys = set(groups)
        if ketone_index is not None and forward_name in _DEOXYGENATIONS:
            # For long chains, only expand new aliphatic cuts meeting
            # inventory. Preserve the older deeper benzylic disconnections.
            actual = {(feed,) for key in keys for feed in ketone_index.get(key[0], ())}
            keys = actual if smarts == _ALKYL_KETONE else keys | actual
        if forward_name in ("Diels-Alder", "alkene chloromethoxylation", "alkene bromomethoxylation") and check_forward:
            for key, precursors in groups.items():
                options = [{s, *_precursor_geometries(mol, p)} for s, p in zip(key, precursors)]
                keys.update(tuple(sorted(pair)) for pair in _cartesian_product(*options))
        for key in sorted(keys):
            dedup_key = (description, forward_name, key)
            if dedup_key in seen:
                continue
            seen.add(dedup_key)
            status, warnings = "not_checked", []
            if check_forward:
                status, warnings = _retro_forward_check(
                    [Chem.MolFromSmiles(s) for s in key], forward_name, target_key
                )
                if forward_name == "Diels-Alder" and status == "connectivity_mismatch" and any(
                    a.GetIsAromatic() and a.HasProp("old_mapno")
                    for p in groups.get(key, ()) for a in p.GetAtoms()
                ):
                    warnings.append("This cut restores aromaticity. The ordinary Diels-Alder model "
                                    "does not treat an aromatic bond as an isolated alkene.")
            forward_ok = {
                "exact_match": True,
                "blocked": False,
                "connectivity_mismatch": False,
                "stereochemistry_mismatch": False,
            }.get(status)
            if compatible_only and status not in ("exact_match", "stereochemistry_unspecified"):
                continue

            candidates.append(
                {
                    "disconnection": description,
                    "category": category,
                    "precursors": key,
                    "forward_reaction": forward_name,
                    "conditions": cond_map.get(forward_name, ""),
                    "forward_compatible": forward_ok,
                    "forward_status": status,
                    "warnings": warnings,
                    "hit_match_cap": capped,
                    "_order": order_idx,
                }
            )

    if check_forward:
        tier = {True: 0, None: 1, False: 2}
        candidates.sort(
            key=lambda c: (tier.get(c["forward_compatible"], 1), c["_order"], c["precursors"])
        )
    for c in candidates:
        c.pop("_order", None)

    if return_details:
        return candidates

    display(Draw.MolToImage(mol))
    if not candidates:
        print("No matching retrosynthetic templates.")
    for candidate in candidates:
        print(f"{candidate['disconnection']} [{candidate['category']}]")
        if candidate["conditions"]:
            print("  Conditions:", candidate["conditions"])
        if check_forward:
            print("  Forward check:", candidate["forward_status"].replace("_", " "))
        if candidate["warnings"]:
            print("  Caution:", "; ".join(dict.fromkeys(candidate["warnings"])))
        if candidate["hit_match_cap"]:
            print("Reached the match cap; additional precursor sets may exist.")
        display(
            Draw.MolsToGridImage(
                [Chem.MolFromSmiles(smiles) for smiles in candidate["precursors"]],
                legends=[f"Precursor {i}" for i in range(1, len(candidate["precursors"]) + 1)],
                subImgSize=(250, 250),
            )
        )


synthesis_library = {
    "lactone hydrolysis": "[CX3;!$(C(=O)[N,S]);!$(C(=O)(O)O):1](=[O:2])@[OX2:3][#6;!$(C=O):4]>>([C:1](=[O:2])O.[OH:3][#6:4])",
    "lactam hydrolysis": "[CX3;!$(C(=O)[O,S]);!$(C(=O)(N)N):1](=[O:2])@[NX3;+0:3]>>([C:1](=[O:2])O.[N:3])",
    # Oxidation
    "primary alcohol to aldehyde": "[CX4;H2:1][OH:2]>>[CH:1]=[OH0:2]",
    "secondary alcohol to ketone": "[CX4;H1:1][OH:2]>>[C;H0:1]=[OH0:2]",
    "aldehyde to carboxylic acid": "[CH;$(C(=O)[#6]):1]=[O:2]>>[C:1](=[O:2])O",
    # Reduction
    "carbonyl reduction": "[CX3;!$(C(=O)[!#6;!#1]):1]=[O:2]>>[C:1][OH:2]",
    "alkene hydrogenation": "[C:1]=[C:2]>>[C:1][C:2]",
    "nitrile reduction": "[C;+0;$([C][#6]):1]#[N;+0:2]>>[CH2:1][NH2:2]",
    # Alkene reactions
    "epoxidation": "[CX3:1]=[CX3:2]>>[C:1]1O[C:2]1",
    "dihydroxylation": "[CX3:1]=[CX3:2]>>[C:1](O)[C:2]O",
    "bromination": "[CX3:1]=[CX3:2]>>[C:1](Br)[C:2]Br",
    # Substitution
    "halide to alcohol": "[C@;X4;!H0;+0:1][Cl,Br,I]>>[C@@:1]O",
    "halide to nitrile": "[C@;X4;!H0;+0:1][Cl,Br,I]>>[C@@:1]C#N",
    "alcohol to bromide": "[C@;X4;!H0;+0:1][OH]>>[C@@:1]Br",
    # Elimination (sp3 beta-C required to avoid allenes)
    "dehydrohalogenation": "[CX4;!H0:1][CX4:2][Cl,Br,I]>>[C:1]=[C:2]",
    "alcohol dehydration": "[CX4;!H0:1][CX4:2][OH]>>[C:1]=[C:2]",
    # Carboxylic acid derivatives
    "ester hydrolysis": "[CX3;!$(C(=O)[N,S]);!$(C(=O)(O)O):1](=[O:2])!@[OX2:3][#6;!$(C=O):4]>>[C:1](=[O:2])O.[OH:3][#6:4]",
    "acid chloride formation": "[C:1](=[O:2])[OH]>>[C:1](=[O:2])Cl",
    "amide hydrolysis": "[CX3;!$(C(=O)[O,S]);!$(C(=O)(N)N):1](=[O:2])!@[NX3;+0:3]>>[C:1](=[O:2])O.[N:3]",
}


def _elimination_hydrogen(product):
    """Remove the beta hydrogen RDKit inherits from bracketed atoms such as [C@H]."""
    for atom in product.GetAtoms():
        if atom.HasProp("old_mapno") and atom.GetIntProp("old_mapno") == 1:
            if atom.GetNumExplicitHs():
                atom.SetNumExplicitHs(atom.GetNumExplicitHs() - 1)
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            break


def elimination_products(name, *, leaving_group="halide", bulky_base=False, return_details=False):
    """Predict alkene regioisomers from elimination, ranked by Zaitsev or Hofmann selectivity."""
    from .planning import _syn_key

    templates = {
        "halide": "[CX4;!H0:1][CX4:2][Cl,Br,I]>>[C:1]=[C:2]",
        "alcohol": "[CX4;!H0:1][CX4:2][OH]>>[C:1]=[C:2]",
        "tosylate": "[CX4;!H0:1][CX4:2]OS(=O)(=O)c1ccc(C)cc1>>[C:1]=[C:2]",
        "mesylate": "[CX4;!H0:1][CX4:2]OS(=O)(=O)C>>[C:1]=[C:2]",
    }
    if leaving_group == "all":
        selected = list(templates.items())
    elif leaving_group in templates:
        selected = [(leaving_group, templates[leaving_group])]
    else:
        raise ValueError("leaving_group must be 'halide', 'alcohol', 'tosylate', 'mesylate', or 'all'.")

    mol = molecule(name)
    products = {}
    for lg_name, smarts in selected:
        rxn = rdChemReactions.ReactionFromSmarts(smarts)
        for group in rxn.RunReactants((mol,)):
            product = group[0]
            _elimination_hydrogen(product)
            try:
                Chem.SanitizeMol(product)
            except Exception:
                continue

            score = 0
            for bond in product.GetBonds():
                if bond.GetBondType() == Chem.BondType.DOUBLE:
                    a = bond.GetBeginAtom()
                    b = bond.GetEndAtom()
                    if a.GetSymbol() == b.GetSymbol() == "C":
                        score += sum(n.GetSymbol() == "C" for n in a.GetNeighbors()) - 1
                        score += sum(n.GetSymbol() == "C" for n in b.GetNeighbors()) - 1

            key = _syn_key(product)
            if key not in products:
                products[key] = (Chem.MolFromSmiles(key), score, lg_name)

    rule = "Hofmann" if bulky_base else "Zaitsev"
    ranked = sorted(
        products.items(),
        key=lambda item: (item[1][1] if bulky_base else -item[1][1], item[0]),
    )
    if return_details:
        return [
            {"smiles": smi, "substitution_score": score, "rule": rule, "leaving_group": lg_name}
            for smi, (_, score, lg_name) in ranked
        ]
    if not ranked:
        print("No elimination products found.")
        return

    return Draw.MolsToGridImage(
        [data[0] for _, data in ranked],
        legends=[f"{rule} rank #{i} (sub={data[1]})" for i, (_, data) in enumerate(ranked, 1)],
        subImgSize=(300, 300),
    )


def alpha_beta_carbons(name):
    """Highlight alpha (blue) and beta (orange) carbons relative to carbonyl groups."""
    mol = molecule(name)
    pattern = Chem.MolFromSmarts("[CX3]=[OX1]")
    matches = mol.GetSubstructMatches(pattern)

    alpha = set()
    beta = set()

    for c, _ in matches:
        for a in mol.GetAtomWithIdx(c).GetNeighbors():
            if a.GetSymbol() != "C":
                continue
            alpha.add(a.GetIdx())
            for b in a.GetNeighbors():
                if b.GetSymbol() == "C" and b.GetIdx() != c:
                    beta.add(b.GetIdx())

    for i in alpha:
        mol.GetAtomWithIdx(i).SetProp("atomNote", "alpha")
    for i in beta:
        mol.GetAtomWithIdx(i).SetProp("atomNote", "beta")

    colours = {}
    for i in beta:
        colours[i] = (1.0, 0.5, 0.2)
    for i in alpha:
        colours[i] = (0.3, 0.6, 1.0)

    return Draw.MolToImage(
        mol,
        highlightAtoms=list(alpha | beta),
        highlightAtomColors=colours,
        size=(500, 400),
    )


def enolate_sites(name):
    """Identify sp³ alpha-carbons bearing acidic alpha-hydrogens."""
    mol = molecule(name)
    pattern = Chem.MolFromSmarts("[C;!H0:1]-[CX3:2]=[OX1:3]")
    matches = mol.GetSubstructMatches(pattern)

    sites = set()
    for alpha, _, _ in matches:
        atom = mol.GetAtomWithIdx(alpha)
        if atom.GetHybridization() != Chem.HybridizationType.SP3:
            continue
        if alpha in sites:
            continue
        sites.add(alpha)

        h_count = atom.GetTotalNumHs()
        substitution = sum(n.GetSymbol() == "C" for n in atom.GetNeighbors())
        print(f"Alpha carbon: {alpha}")
        print(f"Alpha hydrogens: {h_count}")
        print(f"Carbon neighbours: {substitution}\n")
        atom.SetProp("atomNote", f"{h_count} alpha-H")

    if not sites:
        print("No sp3 enolizable alpha-CH sites found.")

    return Draw.MolToImage(mol, highlightAtoms=list(sites), size=(500, 400))


coupling_library = {
    "Grignard addition": "[CX3;!$(C(=O)[!#6;!#1]):1]=[O:2].[#6:3][Mg]>>[C:1]([OH:2])[#6:3]",
    # A free acid first consumes base; forming its dianion needs a
    # separate protocol. An ester enolate can donate, not accept.
    "aldol addition": (
        "[CX4;!H0:1][CX3;!$(C(=O)[OH,O-]):2]=[O:3]."
        "[CX3;!$(C(=O)[!#6;!#1]):4]=[O:5]>>[C:2](=[O:3])[C:1][C:4][OH:5]"
    ),
    "Suzuki coupling": "[c:1][Br,I].[c:2]B(O)O>>[c:1]-[c:2]",
    "Michael addition": "[CX4;!H0:1][C:2]=[O:3].[C:4]=[C:5][C:6]=[O:7]>>[C:2](=[O:3])[C:1][C:4][C:5][C:6]=[O:7]",
    "Diels-Alder": "[C:1]=[C:2][C:3]=[C:4].[C:5]=[C:6]>>[C:1]1[C:2]=[C:3][C:4][C:5][C:6]1",
    "esterification": "[C:1](=[O:2])[OH].[OH:3][CX4:4]>>[C:1](=[O:2])[O:3][C:4]",
    "amide formation": "[C:1](=[O:2])[OH].[NX3;+0;!H0;!$(NC=O):3]>>[C:1](=[O:2])[N:3]",
}


def reactive_sites(name):
    """Highlight potential electrophilic (blue) and nucleophilic (red) atoms with charges."""
    mol = molecule(name)
    charges = _safe_gasteiger(mol)

    electrophiles = {
        "Carbocation": "[C+;X3]",
        "Iminium carbon": "[CX3]=[NX3+]",
        "Sulfenyl halide sulfur": "[SX2;+0]([#6])[Cl,Br]",
        "Carbonyl carbon": "[CX3](=O)",
        "Ketene or isocyanate carbon": "[CX2](=O)=[C,N]",
        "Carbodiimide carbon": "[CX2](=N)=N",
        "Conjugated beta carbon": "[CX3]=[CX3]-[CX3]=O",
        "Alkyl halide carbon": "[CX4][Cl,Br,I]",
        "Nitrile carbon": "C#N",
    }
    nucleophiles = {
        "Thioether sulfur": "[SX2;+0;!$(SC=O)]([#6])[#6]",
        "Trivalent phosphorus": "[PX3;+0;!$(P=*)]",
        "Alcohol oxygen": "[OX2H][CX4]",
        "Amine nitrogen": "[NX3;+0;!$(NC=O);!$([N+](=O)[O-])]",
        "Ether oxygen": "[OX2]([#6])[#6]",
        "Negative atom": "[-1]",
    }

    colours = {}
    for group, smarts in electrophiles.items():
        for match in mol.GetSubstructMatches(Chem.MolFromSmarts(smarts)):
            i = match[0]
            colours[i] = (0.3, 0.5, 1.0)
            print("Potential electrophile:", group, i)

    for group, smarts in nucleophiles.items():
        for match in mol.GetSubstructMatches(Chem.MolFromSmarts(smarts)):
            i = match[0]
            colours[i] = (1.0, 0.3, 0.3)
            print("Potential nucleophile:", group, i)

    for i in colours:
        mol.GetAtomWithIdx(i).SetProp("atomNote", f"{charges[i]:+.2f}")

    return Draw.MolToImage(
        mol,
        highlightAtoms=list(colours),
        highlightAtomColors=colours,
        size=(500, 400),
    )


protection_library = {
    "TBS alcohol protection": "[OX2H:1][CX4:2]>>[C:2][O:1][Si](C)(C)C(C)(C)C",
    "TBS deprotection": "[CX4:1][O:2][Si](C)(C)C(C)(C)C>>[C:1][OH:2]",
    "benzyl alcohol protection": "[OX2H:1][CX4:2]>>[C:2][O:1]Cc1ccccc1",
    "benzyl deprotection": "[CX4:1][O:2]Cc1ccccc1>>[C:1][OH:2]",
    "Boc amine protection": "[N;H1,H2;!$(NC=O):1]>>[N:1]C(=O)OC(C)(C)C",
    "Boc deprotection": "[N:1]C(=O)OC(C)(C)C>>[N:1]",
}

synthesis_library.update(protection_library)

_EAS_DIRECTORS = [
    ("Hydroxyl", "[c:1][OH]", "ortho/para", "activating", 3.0),
    ("Alkoxy", "[c:1]O[#6]", "ortho/para", "activating", 2.5),
    ("Amino", "[c:1][NX3;+0;!$(NC=O)]", "ortho/para", "activating", 3.0),
    ("Acylamino", "[c:1][NH]C(=O)[#6]", "ortho/para", "activating", 2.0),
    ("Aryl", "[c:1]c2ccccc2", "ortho/para", "activating", 1.8),
    ("Alkenyl", "[c:1][CX3]=[CX3]", "ortho/para", "activating", 1.5),
    ("Trihalomethyl", "[c:1][CX4]([F,Cl,Br])([F,Cl,Br])[F,Cl,Br]", "meta", "deactivating", -2.0),
    ("Alkyl", "[c:1][CX4;!$(C([F,Cl,Br])([F,Cl,Br])[F,Cl,Br])]", "ortho/para", "activating", 1.5),
    ("Halogen", "[c:1][F,Cl,Br,I]", "ortho/para", "deactivating", 0.75),
    ("Ammonium", "[c:1][NX4+]", "meta", "deactivating", -2.5),
    ("Nitro", "[c:1][N+](=O)[O-]", "meta", "deactivating", -2.5),
    ("Sulfonic acid", "[c:1]S(=O)(=O)[OH]", "meta", "deactivating", -2.0),
    ("Carboxyl", "[c:1]C(=O)[OH]", "meta", "deactivating", -2.0),
    ("Carbonyl", "[c:1][CX3;!$(C(=O)[OH])](=O)", "meta", "deactivating", -2.0),
    ("Cyano", "[c:1]C#N", "meta", "deactivating", -2.2),
]


def _eas_site_scores(mol):
    """Score unsubstituted 6-membered aromatic ring carbons for EAS regioselectivity."""
    scores = {}
    directors = []
    rings = [
        ring
        for ring in mol.GetRingInfo().AtomRings()
        if len(ring) == 6 and all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring)
    ]
    if not rings:
        return scores, directors

    # In conflicting systems a donating group can outweigh a deactivator's
    # meta preference. Penalize sites crowded between two ipso positions.
    donating = {
        ring
        for group, smarts, direction, effect, strength in _EAS_DIRECTORS
        if effect == "activating" and strength >= 2
        for match in mol.GetSubstructMatches(Chem.MolFromSmarts(smarts))
        for ring in rings
        if match[0] in ring
    }
    for group, smarts, direction, effect, strength in _EAS_DIRECTORS:
        for match in mol.GetSubstructMatches(Chem.MolFromSmarts(smarts)):
            ipso = match[0]
            directors.append((group, direction, effect))
            for ring in rings:
                if ipso not in ring:
                    continue
                start = ring.index(ipso)
                if direction == "ortho/para":
                    # Para slightly favored sterically over ortho; meta disfavored
                    delta_map = {
                        1: strength,
                        5: strength,
                        3: strength + 0.4,
                        2: -abs(strength) * 0.5,
                        4: -abs(strength) * 0.5,
                    }
                else:
                    delta_map = {
                        2: abs(strength),
                        4: abs(strength),
                        1: -abs(strength),
                        3: -abs(strength),
                        5: -abs(strength),
                    }
                for offset, delta in delta_map.items():
                    idx = ring[(start + offset) % 6]
                    if direction == "meta" and ring in donating:
                        delta *= 0.4
                    if mol.GetAtomWithIdx(idx).GetTotalNumHs() > 0:
                        scores[idx] = scores.get(idx, 0.0) + delta
    for ring in donating:
        for i, idx in enumerate(ring):
            if idx not in scores:
                continue
            if all(not mol.GetAtomWithIdx(n).GetTotalNumHs() for n in (ring[i - 1], ring[(i + 1) % 6])):
                scores[idx] -= 1.5
    return _refine_eas_scores(mol, scores), directors


def aromatic_directing(name, *, return_details=False):
    """Identify aromatic EAS directing substituents and highlight activated/meta ring carbons."""
    mol = molecule(name)
    scores, directors = _eas_site_scores(mol)

    if return_details:
        return {"directors": directors, "site_scores": scores}

    if not directors:
        print("No directing substituents detected (all unsubstituted positions are equivalent).")
    for group, direction, effect in directors:
        print(f"{group}: {direction} director ({effect})")

    site_colors = {}
    for group, smarts, direction, effect, _ in _EAS_DIRECTORS:
        for match in mol.GetSubstructMatches(Chem.MolFromSmarts(smarts)):
            ipso = match[0]
            color = (
                (0.25, 0.75, 0.45)
                if direction == "ortho/para" and effect == "activating"
                else (0.35, 0.65, 0.95) if direction == "ortho/para" else (0.95, 0.6, 0.25)
            )
            for ring in mol.GetRingInfo().AtomRings():
                if len(ring) != 6 or ipso not in ring:
                    continue
                if not all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
                    continue
                start = ring.index(ipso)
                offsets = [1, 3, 5] if direction == "ortho/para" else [2, 4]
                for offset in offsets:
                    i = ring[(start + offset) % 6]
                    if mol.GetAtomWithIdx(i).GetTotalNumHs() > 0:
                        site_colors[i] = color

    return Draw.MolToImage(
        mol,
        highlightAtoms=list(site_colors),
        highlightAtomColors=site_colors,
        size=(500, 400),
    )


def reaction_yield(reactants, product, product_coefficient=1, actual_mass=None, *, return_details=False):
    """Calculate limiting reagent, theoretical yield (g), and optional percent yield."""
    if not np.isfinite(product_coefficient) or product_coefficient <= 0:
        raise ValueError("Product coefficient must be positive.")
    if actual_mass is not None and (not np.isfinite(actual_mass) or actual_mass < 0):
        raise ValueError("Actual product mass must be nonnegative.")

    amounts = []
    moles_map = {}
    for name, mass, coefficient in reactants:
        if not np.isfinite(coefficient) or coefficient <= 0:
            raise ValueError("Reactant coefficients must be positive.")
        if not np.isfinite(mass) or mass < 0:
            raise ValueError("Reactant masses must be nonnegative.")
        mw = Descriptors.MolWt(molecule(name))
        moles = mass / mw
        extent = moles / coefficient
        amounts.append((name, extent))
        moles_map[_mol_label(name)] = moles
        if not return_details:
            print(f"{_mol_label(name)}: {moles:.5f} mol")

    if not amounts:
        raise ValueError("Supply at least one reactant.")

    limiting, extent = min(amounts, key=lambda x: x[1])
    product_moles = extent * product_coefficient
    product_mw = Descriptors.MolWt(molecule(product))
    theoretical = product_moles * product_mw

    percentage = None
    if actual_mass is not None and theoretical > 0:
        percentage = actual_mass / theoretical * 100

    if return_details:
        return {
            "moles": moles_map,
            "limiting_reagent": _mol_label(limiting),
            "product_moles": product_moles,
            "theoretical_yield_g": theoretical,
            "percent_yield": percentage,
        }

    print("Limiting reagent:", _mol_label(limiting))
    print(f"Theoretical yield: {theoretical:.4f} g")

    if actual_mass is not None:
        if theoretical == 0:
            print("Percentage yield is undefined when the theoretical yield is zero.")
            return
        print(f"Percentage yield: {percentage:.2f}%")
