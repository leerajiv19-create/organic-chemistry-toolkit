import json
from rdkit import Chem
from rdkit.Chem import Draw
from numbers import Integral
from collections.abc import Mapping
from IPython.display import display
from itertools import chain, islice, product as cartesian_product
import pandas as pd
from rdkit.Chem import rdChemReactions
from ._ring_extensions import _STEPS as _RING_EXTENSIONS, _PYRIDINES, _AMINOTHIAZOLE, _BROMINATE
from ._thp_routes import _STEPS as _THP_STEPS, _PROTECT as _DHP
from ._explicit_transfers import _PEROXY, _FLUORIDE_CN, _BOC_TRANSFER
from . import _peracid489, _donors481, _primary_transfer, _amines494, _fluoride495
from . import _aryl_sulfur505
from ._diol_masks import _PROTECT as _DIOL_PROTECTION
from . import _acyl_discovery, _ester_release, _site_closures
from ._isoxazole_routes import _STEPS as _ISOXAZOLE_STEPS
from . import _phosphoramidate457
from . import _benzylic479, _transfer480
from ._advanced_families import (
    _DISCOVERY_STEPS, _OXIME_REDUCTION, _PROPIOLATE,
    _EXPLICIT_PARTNERS, _AMINE_ANHYDRIDE, _KETONE_ACYL, _PYRAZOLE_CLOSURES, _ISOINDOLINE_STEPS, _ALKYNE_RELEASE,
    _SULFAMATE_STEPS, _DMP_STEPS, _PYRAZOLE_CHLORINATION, _SCN_ACTIVATION, _BENZOTHIAZOLE,
    _thiocyanate_fragment, _THIOETHER_STEPS, _NBS_METHYL, _URACIL_STEPS, _RING_DONORS, _HANTZSCH,
    _AMMONIA, _ARYL_OBZ, _ARYL_ALCOHOL, _AZA_STEPS, _DOEBNER, _CAPTURE_STEPS,
    _HCN_ADDITION, _HCN_STEPS, _STRECKER, _SULFONYL_STEPS,
    _CN_ACTIVATION, _CN_ALKYL, _CN_COUPLINGS, _CN_SULFONATE, _O_SULFONYL, _VINYL_ETHER,
    _LACTAM, _NBZ, _NBZ2, _NBH, _AUX_RELEASE, _OXADIAZOLE, _SULFIDE_ROUTE, _BENZYLIC_HYDROGENOLYSIS,
    _FURTHER_OXIDATION, _IMIDE_STEPS, _S_OXYGENS, _SULFOXIDE, _THIAZOLE, _THIENOIC, _cyanide_fragment,
)
from .reactions import (
    _SYNTHESIS_ALIASES,
    _eas_site_scores,
    _elimination_hydrogen,
    coupling_library,
    protection_library,
    synthesis_library,
)
from .templates import (
    _cleavage_products,
    _cycle_variants,
    reaction_conditions,
    reaction_selectivity_notes,
    reaction_stereochemistry,
)
from .core import _mol_label, _require_module, molecule
from .networks import draw_reaction_network
from . import _benzyl503
from .lookup import _input_allowed, _input_restrictions, reaction_allowed
from ._rearrangement_scope import _EXTRA_REACTIONS, _has_aryl_aldehyde, _oxime_products
from ._vinyl_migration import _VINYL_KETONE, _run_bv
from ._advanced_cuts import _aromatized_product
from ._stock_condensations import _OXAZOLE, _PICOLINE
from . import _vinyl508
from . import _pyrimidinone508
from . import _methyl513
from . import _arene515
from . import _amic514
from ._epoxide_transfer import _YLIDES
from ._sulfur_donors import _FAMSO
from ._allyl_phenols import _CLOSURE as _ALLYL_CLOSURE
from ._nitrogen_assembly import _ENAMINONE
from ._stock_extensions import _HYDROXYMETHYL
from ._pericyclic_selectivity import _claisen_tendency, _da_polar_score, _pericyclic_extras

_CONDENSATIONS = (_DOEBNER, _FAMSO, _ENAMINONE)
_EAS_SELECTIVE_REACTIONS = {
    "arene succinylation",
    "aromatic nitration",
    "aromatic nitration with explicit nitric acid",
    "aromatic bromination",
    "aromatic chlorination",
    "aromatic sulfonation",
    "Friedel-Crafts methylation",
    "Friedel-Crafts ethylation",
    "Friedel-Crafts acetylation",
    "Friedel-Crafts isopropylation",
    "Friedel-Crafts sec-butylation",
    "Friedel-Crafts cyclopentylation",
    "Friedel-Crafts cyclohexylation",
    "Friedel-Crafts acylation",
    "Friedel-Crafts propionylation",
    "Friedel-Crafts acryloylation",
    "Friedel-Crafts butyrylation",
    "Friedel-Crafts isobutyrylation",
    "Friedel-Crafts benzoylation",
    "aromatic iodination",
    "Gattermann-Koch formylation",
    "Gattermann-Koch formylation with CO",
}
_LESS_SUBSTITUTED = {"anti-Markovnikov HBr addition", "internal alkene hydroboration"}
_MARKOVNIKOV_REACTIONS = {
    "HCl addition",
    "HI addition",
    "alkene chlorohydrin formation",
    "alkene bromohydrin formation",
    "alkene chloromethoxylation",
    "alkene bromomethoxylation",
    "alkene hydration",
    "alkene ethoxy addition",
    "alkene bromothiolation",
    "alkene hydrohalogenation",
}
_ZAITSEV_REACTIONS = {"dehydrohalogenation", "alcohol dehydration", "sulfonate elimination"}
_SIGNED_SELECTIVITY_REACTIONS = (
    _EAS_SELECTIVE_REACTIONS
    | _MARKOVNIKOV_REACTIONS
    | _LESS_SUBSTITUTED
    | {
        "Baeyer-Villiger oxidation",
        "epoxide methanol opening",
        "epoxide reduction",
    }
)
_ALKENE_STEREO_ADDITIONS = {
    "bromination": (35, True),
    "alkene chlorohydrin formation": ((8, 17), True),
    "alkene bromohydrin formation": ((8, 35), True),
    "alkene bromothiolation": ((16, 35), True),
    "alkene chloromethoxylation": ((8, 17), True),
    "alkene bromomethoxylation": ((8, 35), True),
    "internal alkene hydroboration": ((8, 1), False),
    "alkene chlorination": (17, True),
    "dihydroxylation": (8, False),
    "epoxidation": (8, False),
}


def _syn_key(mol):
    """Canonical isomeric SMILES, without drawing or atom-map labels."""
    clean = Chem.Mol(mol)
    for atom in clean.GetAtoms():
        atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(clean, isomericSmiles=True)


def _syn_reaction(name, library, arity):
    name = _SYNTHESIS_ALIASES.get(name, name)
    if name not in library:
        raise ValueError(f"Unknown reaction {name!r}. Run list_reactions() for available names.")
    try:
        rxn = rdChemReactions.ReactionFromSmarts(library[name])
    except (ValueError, RuntimeError) as exc:
        raise ValueError(f"The template for {name!r} could not be read.") from exc
    if rxn is None:
        raise ValueError(f"The template for {name!r} could not be read.")
    if rxn.GetNumReactantTemplates() != arity:
        raise ValueError(
            f"{name!r} needs {rxn.GetNumReactantTemplates()} reactant inputs; "
            f"this function supplies {arity}. Use coupling() for supported pairs."
        )
    return rxn


def _bv_migratory_rank(mol, idx):
    """Approximate Baeyer-Villiger migratory aptitude rank for carbon atom idx."""
    atom = mol.GetAtomWithIdx(idx)
    if atom.GetIsAromatic():
        return 3.0
    c_substituents = sum(n.GetSymbol() == "C" for n in atom.GetNeighbors()) - 1
    return {0: 1.0, 1: 2.0, 2: 3.0, 3: 5.0}.get(c_substituents, 2.0)


def _alkene_substitution_score(product):
    """Sum C=C double-bond carbon substitution degrees (Zaitsev metric)."""
    score = 0.0
    for bond in product.GetBonds():
        if bond.GetBondType() == Chem.BondType.DOUBLE:
            a = bond.GetBeginAtom()
            b = bond.GetEndAtom()
            if a.GetSymbol() == b.GetSymbol() == "C":
                score += sum(n.GetSymbol() == "C" for n in a.GetNeighbors()) - 1
                score += sum(n.GetSymbol() == "C" for n in b.GetNeighbors()) - 1
    return score


def _benzylic_preference(mol, reaction, i, j):
    """Break a secondary/secondary tie for simple Ph–CH=CH–alkyl substrates."""
    if reaction not in {"HCl addition", "alkene hydrohalogenation", "alkene hydration"}:
        return 0
    if any(a.GetAtomicNum() != 6 for a in mol.GetAtoms()) or mol.GetRingInfo().NumRings() != 1:
        return 0
    if sum(a.GetIsAromatic() for a in mol.GetAtoms()) != 6:
        return 0
    for aryl, alkyl in mol.GetSubstructMatches(Chem.MolFromSmarts("[CH;$(Cc)]=[CH;$(C[CX4])]")):
        if {i, j} == {aryl, alkyl}:
            return 1 if i == aryl else -1
    return 0


def _score_reaction_outcome(reaction_name, mols, products, map_to_react_idx, eas_scores):
    """Return a heuristic regioselectivity score for one matched product set."""
    if reaction_name in _EAS_SELECTIVE_REACTIONS:
        return float(eas_scores.get(map_to_react_idx.get(1), 0.0))
    if reaction_name in {"enolate alkylation", "ketone alpha methylation", "Michael addition"}:
        from ._enolate_routes import _activated_site
        return float(map_to_react_idx[1] == _activated_site(mols[0]))
    if reaction_name == "Grignard epoxide opening" and len(mols) == 2:
        return float(
            mols[1].GetAtomWithIdx(map_to_react_idx[3]).GetDegree()
            - mols[1].GetAtomWithIdx(map_to_react_idx[2]).GetDegree()
        )
    if reaction_name == "Diels-Alder":
        return _da_polar_score(mols, map_to_react_idx)
    if not reaction_name or len(mols) != 1:
        return 0.0
    mol = mols[0]

    if reaction_name == "internal alkyne hydrobromination":
        from ._alkyne_addition import _hbr_geometry, _sites

        # In a dialkyl-derived vinyl bromide Br outranks C and C outranks H.
        # Opposite incoming H and Br therefore give Z, not E.
        return float(bool(_sites(mol, "HBr")) and _hbr_geometry(_syn_key(products[0])) == "Z")

    if reaction_name in {"halide to methyl sulfide", "halide to phenyl sulfide"}:
        site = mol.GetAtomWithIdx(map_to_react_idx[1])
        return float(site.GetTotalNumHs())

    if reaction_name in _MARKOVNIKOV_REACTIONS | _LESS_SUBSTITUTED:
        i1 = map_to_react_idx.get(1)
        i2 = map_to_react_idx.get(2)
        if i1 is not None and i2 is not None:
            deg1 = sum(n.GetSymbol() == "C" for n in mol.GetAtomWithIdx(i1).GetNeighbors())
            deg2 = sum(n.GetSymbol() == "C" for n in mol.GetAtomWithIdx(i2).GetNeighbors())
            if deg1 == deg2 == 2:
                return float(_benzylic_preference(mol, reaction_name, i1, i2))
            return float(deg2 - deg1 if reaction_name in _LESS_SUBSTITUTED else deg1 - deg2)
        return 0.0

    if reaction_name in _ZAITSEV_REACTIONS:
        return _alkene_substitution_score(products[0])

    if reaction_name == "Baeyer-Villiger oxidation":
        # The alkyl substitution scale does not describe a vinyl migration.
        if _has_aryl_aldehyde(mol) or mol.HasSubstructMatch(_VINYL_KETONE):
            return 0.0
        i1 = map_to_react_idx.get(1)
        i4 = map_to_react_idx.get(4)
        if i1 is not None and i4 is not None:
            return float(_bv_migratory_rank(mol, i4) - _bv_migratory_rank(mol, i1))
        return 0.0

    if reaction_name == "ketone alpha bromination":
        i1 = map_to_react_idx.get(1)
        if i1 is not None:
            return float(sum(n.GetSymbol() == "C" for n in mol.GetAtomWithIdx(i1).GetNeighbors()))
        return 0.0

    if reaction_name in (
        "epoxide methyl opening",
        "epoxide methanol opening",
        "epoxide reduction",
    ):
        i1 = map_to_react_idx.get(1)
        i2 = map_to_react_idx.get(2)
        if i1 is not None and i2 is not None:
            deg1 = sum(n.GetSymbol() == "C" for n in mol.GetAtomWithIdx(i1).GetNeighbors())
            deg2 = sum(n.GetSymbol() == "C" for n in mol.GetAtomWithIdx(i2).GetNeighbors())
            return (
                float(deg2 - deg1)
                if reaction_name in ("epoxide reduction", "epoxide methyl opening")
                else float(deg1 - deg2)
            )
        return 0.0

    return 0.0


def _stereospecific_alkene_addition(reactant, product, *, atomic_num, anti=True):
    """Encode anti or syn addition stereochemistry on defined alkenes."""
    Chem.SanitizeMol(product)
    ends = {}
    origin = {}
    for atom in product.GetAtoms():
        if atom.HasProp("react_atom_idx"):
            origin[atom.GetIdx()] = atom.GetIntProp("react_atom_idx")
            map_no = atom.GetIntProp("old_mapno") if atom.HasProp("old_mapno") else 0
            if map_no in (1, 2):
                ends[origin[atom.GetIdx()]] = atom.GetIdx()
    if len(ends) != 2:
        return (product,)
    left, right = ends
    bond = reactant.GetBondBetweenAtoms(left, right)
    if bond is None or bond.GetBondType() != Chem.BondType.DOUBLE:
        return (product,)
    # Bond stereo references are ordered begin/end, not by SMARTS match order.
    left, right = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
    refs = tuple(bond.GetStereoAtoms())
    stereo = bond.GetStereo()
    if len(refs) == 2 and stereo in (Chem.BondStereo.STEREOZ, Chem.BondStereo.STEREOCIS):
        right_side = 1
    elif len(refs) == 2 and stereo in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOTRANS):
        right_side = -1
    else:
        # A simple small ring encodes cis ring paths even without slash bonds.
        rings = [ring for ring in reactant.GetRingInfo().AtomRings() if left in ring and right in ring]
        ring_refs = []
        if len(rings) == 1 and 3 <= len(rings[0]) <= 7:
            ring = rings[0]
            for i, j in ((left, right), (right, left)):
                k = ring.index(i)
                adjacent = (ring[(k - 1) % len(ring)], ring[(k + 1) % len(ring)])
                if j in adjacent:
                    ring_refs.append(next(a for a in adjacent if a != j))
        if len(ring_refs) == 2:
            refs, right_side = tuple(ring_refs), 1
        else:
            potential = {
                info.centeredOn
                for info in Chem.FindPotentialStereo(product)
                if info.type == Chem.StereoType.Atom_Tetrahedral
            } & set(ends.values())
            # With two new stereocenters, don't invent a relative configuration
            # when the starting alkene geometry is unknown.
            if len(potential) != 1:
                return (product,)
            refs = tuple(
                next(
                    (a.GetIdx() for a in reactant.GetAtomWithIdx(i).GetNeighbors() if a.GetIdx() != j),
                    None,
                )
                for i, j in ((left, right), (right, left))
            )
            right_side = 1  # only one stereocenter: both faces exhaust its possibilities

    mode_sign = 1 if anti else -1
    results = []
    for face in (1, -1):
        variant = Chem.Mol(product)
        for i, j, ref, sign in (
            (left, right, refs[0], face),
            (right, left, refs[1], face * right_side * mode_sign),
        ):
            atom = variant.GetAtomWithIdx(ends[i])
            neighbor_order = [a.GetIdx() for a in atom.GetNeighbors()]
            across = ends[j]
            element = (
                atomic_num[atom.GetIntProp("old_mapno") - 1]
                if isinstance(atomic_num, tuple)
                else atomic_num
            )
            added = [
                k
                for k in neighbor_order
                if k not in origin and variant.GetAtomWithIdx(k).GetAtomicNum() == element
            ]
            if element == 1 and atom.GetTotalNumHs() == 1:
                neighbor_order.append(None)
                added = [None]
            if len(added) != 1:
                continue
            new_atom = added[0]
            ligands = [k for k in neighbor_order if k not in (across, new_atom)]
            first = next((k for k in ligands if origin.get(k) == ref), None)
            if first is None or len(ligands) not in (1, 2):
                continue
            other = next((k for k in ligands if k != first), None)
            if other is None:
                neighbor_order.append(None)  # implicit H comes last in RDKit's ordering
            # Reference order: across the old double bond, same-side reference,
            # remaining ligand, added atom.
            reference = [across, first, other, new_atom]
            permutation = [reference.index(k) for k in neighbor_order]
            parity = sum(a > b for k, a in enumerate(permutation) for b in permutation[k + 1 :])
            atom.SetChiralTag(
                Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                if sign * (-1) ** parity > 0
                else Chem.ChiralType.CHI_TETRAHEDRAL_CW
            )
        Chem.AssignStereochemistry(variant, cleanIt=True, force=True)
        results.append(variant)
    return tuple(results)


def _anti_bromination_products(reactant, product):
    """Backward-compatible helper for anti bromination stereochemistry."""
    return _stereospecific_alkene_addition(reactant, product, atomic_num=35, anti=True)


def _cis_halohydrin(mol, sites):
    """Check the actual reacting pair, not unrelated substituents elsewhere in the molecule."""
    from .chmc42 import _ring_face

    oxygen, a, b = (sites[i] for i in (1, 2, 3))
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) not in (5, 6) or a not in ring or b not in ring:
            continue
        halogen = next(
            n.GetIdx() for n in mol.GetAtomWithIdx(b).GetNeighbors() if n.GetAtomicNum() in (17, 35, 53)
        )
        face = _ring_face(mol, ring, a, oxygen)
        if face is not None and face == _ring_face(mol, ring, b, halogen):
            return True
    return False


def _alkane_weights(mol, reaction_name):
    """Illustrative rates per hydrogen times the number of symmetry-equivalent H atoms."""
    from .chmc42 import _RADICAL_RATES
    from collections import Counter

    if any(
        a.GetAtomicNum() != 6
        or a.GetHybridization() != Chem.HybridizationType.SP3
        or a.GetFormalCharge()
        for a in mol.GetAtoms()
    ):
        return {}
    rates = _RADICAL_RATES["Br" if reaction_name == "radical bromination" else "Cl"]
    ranks = Chem.CanonicalRankAtoms(mol, breakTies=False)
    counts = Counter(ranks)
    return {
        a.GetIdx(): counts[ranks[a.GetIdx()]] * a.GetTotalNumHs() * rates[a.GetDegree() - 1]
        for a in mol.GetAtoms()
        if 1 <= a.GetDegree() <= 3
    }


_RELATED_TRANSFORMATIONS = {
    "Stille coupling": ("acyl Stille coupling",),
    "gamma lactonization": ("phthalide formation",),
    "transesterification": ("lactone alcoholysis",),
    "enamine formation": ("beta-diketone enamine formation",),
    "photochemical 2+2": ("photochemical alkyne 2+2",),
    "azide epoxide opening": ("internal azide epoxide opening",),
    "primary amine epoxide opening": ("internal primary amine epoxide opening",),
    "ester hydrolysis": ("lactone hydrolysis",),
    "amide hydrolysis": ("lactam hydrolysis",),
    "cyclic ketal deprotection": (
        "mixed cyclic ketal hydrolysis",
        "spiroketal hydrolysis",
        "six-membered ketal deprotection",
    ),
    "HCl addition": ("terminal alkyne hydrochlorination",),
}


def _da_variants(mols):
    """Extra [4+2] bond patterns. Preserve the six ring map numbers for stereo transfer."""
    if mols[1].HasSubstructMatch(Chem.MolFromSmarts("[C]#[C]")):
        yield "[C:1]=[C:2][C:3]=[C:4].[C:5]#[C:6]>>[C:1]1[C:2]=[C:3][C:4][C:5]=[C:6]1"
    if mols[0].HasSubstructMatch(Chem.MolFromSmarts("o1cccc1")):
        for before, after in (("=", "-"), ("#", "=")):
            yield (
                "[o:7]1[c;R1:1][c;R1:2][c;R1:3][c;R1:4]1."
                f"[C:5]{before}[C:6]>>[O:7]1[C:1]2[C:2]=[C:3][C:4]1[C:5]{after}[C:6]2"
            )


def _diaryl_elimination(substrate, beta, alpha):
    """Recognize the reacting Ar-CH2-CH(X)-Ar segment, not a spectator alkene."""
    for site, hydrogens in ((beta, 2), (alpha, 1)):
        atom = substrate.GetAtomWithIdx(site)
        if (atom.IsInRing() or atom.GetTotalNumHs() != hydrogens
                or atom.GetDegree() != 4 - hydrogens or atom.GetFormalCharge()
                or not any(n.GetAtomicNum() == 6 and n.GetIsAromatic() for n in atom.GetNeighbors())):
            return False
    return True


def _alkene_geometries(product, sites, *, carbon_only=True):
    """Draw both geometries of one new acyclic RCH=CHR bond, leaving other sites alone."""
    ends = [a for a in product.GetAtoms() if a.HasProp("old_mapno") and a.GetIntProp("old_mapno") in sites]
    if len(ends) != 2 or any(a.GetDegree() != 2 for a in ends):
        return
    bond = product.GetBondBetweenAtoms(*(a.GetIdx() for a in ends))
    if (not bond or bond.GetBondType() != Chem.BondType.DOUBLE or bond.IsInRing()
            or bond.GetStereo() != Chem.BondStereo.STEREONONE):
        return
    a, b = bond.GetBeginAtom(), bond.GetEndAtom()
    refs = [next(n for n in x.GetNeighbors() if n.GetIdx() != y.GetIdx()) for x, y in ((a, b), (b, a))]
    if carbon_only and any(n.GetAtomicNum() != 6 for n in refs):
        return
    yield from _bond_geometries(product, bond, [n.GetIdx() for n in refs])


def _bond_geometries(product, bond, refs):
    """Set only this bond, using reference indices in begin/end order."""
    for geometry in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
        variant = Chem.Mol(product)
        alkene = variant.GetBondWithIdx(bond.GetIdx())
        alkene.SetStereoAtoms(*refs)
        alkene.SetStereo(geometry)
        Chem.SetDoubleBondNeighborDirections(variant)
        yield variant


def _new_alkene_products(product):
    """Enumerate geometry only at the new bond, retaining unrelated stereochemistry."""
    Chem.SanitizeMol(product)
    center = next(a for a in product.GetAtoms() if a.HasProp("old_mapno") and a.GetIntProp("old_mapno") == 1)
    bond = next(b for b in center.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE)
    ends = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
    if bond.IsInRing() or not any(s.type == Chem.StereoType.Bond_Double
                                  and s.centeredOn == bond.GetIdx() for s in Chem.FindPotentialStereo(product)):
        yield product
        return
    refs = [next(n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() not in ends)
            for atom in (bond.GetBeginAtom(), bond.GetEndAtom())]
    yield from _bond_geometries(product, bond, refs)


def _ring_diols(reactant, product):
    """An unspecified simple small-ring epoxide still constrains the OH pair to trans."""
    Chem.SanitizeMol(product)
    ends = [a for a in product.GetAtoms() if a.HasProp("old_mapno") and a.GetIntProp("old_mapno") in (1, 2)]
    bond = product.GetBondBetweenAtoms(*(a.GetIdx() for a in ends))
    if (not any(bond.IsInRingSize(n) for n in range(4, 8))
            or any(a.GetTotalNumHs() != 1 or reactant.GetAtomWithIdx(
                a.GetIntProp("react_atom_idx")).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in ends)):
        return (product,)
    # Looking from either carbon toward the other reverses the viewing direction.
    # Equal parity in (across, ring continuation, OH, H) puts the OH groups trans.
    variant = Chem.Mol(product)
    for atom, other in (ends, ends[::-1]):
        neighbors = list(atom.GetNeighbors())
        order = [0 if n.GetIdx() == other.GetIdx() else 2 if n.GetAtomicNum() == 8 else 1 for n in neighbors]
        if sorted(order) != [0, 1, 2]:
            return (product,)
        odd = sum(x > y for i, x in enumerate(order) for y in order[i+1:]) % 2
        variant.GetAtomWithIdx(atom.GetIdx()).SetChiralTag(
            Chem.ChiralType.CHI_TETRAHEDRAL_CW if odd else Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    opposite = Chem.Mol(variant)
    for atom in ends:
        opposite.GetAtomWithIdx(atom.GetIdx()).InvertChirality()
    return variant, opposite


def _aldol_dehydration_products(product):
    """Enumerate only the newly formed, stereogenic, non-ring alpha,beta bond."""
    if Chem.SanitizeMol(product, catchErrors=True):
        yield product  # Let the common validator count invalid outcomes.
        return
    yield product
    sites = {a.GetIntProp("old_mapno"): a.GetIdx() for a in product.GetAtoms() if a.HasProp("old_mapno")}
    bond = product.GetBondBetweenAtoms(sites[3], sites[4])
    if bond.IsInRing() or not any(
        info.type == Chem.StereoType.Bond_Double and info.centeredOn == bond.GetIdx()
        for info in Chem.FindPotentialStereo(product)
    ):
        return
    # The reference neighbours need not have highest CIP priority. Generate
    # both orientations, then read E/Z from the actual stereochemical product.
    refs = [next(n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() not in (sites[3], sites[4]))
            for atom in (bond.GetBeginAtom(), bond.GetEndAtom())]
    for variant in _bond_geometries(product, bond, refs):
        probe = Chem.Mol(variant)
        Chem.AssignCIPLabels(probe)
        new_bond = probe.GetBondWithIdx(bond.GetIdx())
        if new_bond.HasProp("_CIPCode"):
            variant.SetProp("_aldolGeometry", new_bond.GetProp("_CIPCode"))
        yield variant


def _aldol_relationship(product):
    """Compare alpha substituent and beta OH in a carbonyl-to-tail zigzag."""
    sites = {a.GetIntProp("old_mapno"): a for a in product.GetAtoms() if a.HasProp("old_mapno")}
    alpha, beta = sites[1], sites[4]
    if any(a.GetDegree() != 3 or a.GetTotalNumHs() != 1 or not a.GetChiralTag() or a.IsInRing()
           for a in (alpha, beta)):
        return None

    def sense(atom, first, second):
        # Cyclic permutations of three heavy neighbours leave parity unchanged.
        neighbours = [n.GetIdx() for n in atom.GetNeighbors()]
        forward = neighbours[(neighbours.index(first.GetIdx()) + 1) % 3] == second.GetIdx()
        return forward == (atom.GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CW)

    # [carbonyl, beta, substituent, H] versus [alpha, OH, tail, H].
    # Swapping OH and tail compensates for the alternating zigzag.
    return "syn" if sense(alpha, sites[2], beta) == sense(beta, alpha, sites[5]) else "anti"


def _enolate_products(substrate, product, reaction, enumerate_faces):
    """A planar donor loses its tag. Never enumerate unrelated stereocentres."""
    sites = {a.GetIntProp("old_mapno"): a for a in product.GetAtoms() if a.HasProp("old_mapno")}
    donor = sites[1]
    was_configured = bool(substrate.GetAtomWithIdx(donor.GetIntProp("react_atom_idx")).GetChiralTag())
    donor.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    donor.SetNumExplicitHs(0)
    donor.SetNoImplicit(False)
    donor.ClearProp("_CIPCode")
    if Chem.SanitizeMol(product, catchErrors=True):
        yield product
        return
    if reaction == "ester enolate acylation":
        yield product
        return
    centres = {donor.GetIdx()}
    if reaction == "aldol addition":
        centres.add(sites[4].GetIdx())
    if not enumerate_faces:
        # No automatic replacement of a lost configuration by a guessed
        # one. Only compare new diastereomers against a supplied remote tag.
        if was_configured or not any(a.GetChiralTag() and a.GetIdx() not in centres
                                     for a in product.GetAtoms()):
            yield product
            return
    targets = [s.centeredOn for s in Chem.FindPotentialStereo(product)
               if s.type == Chem.StereoType.Atom_Tetrahedral and s.centeredOn in centres]
    if not targets:
        yield product
        return
    if reaction == "enolate alkylation":
        product.SetBoolProp("_localWitness", True)
    yield product
    tags = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    for configuration in cartesian_product(tags, repeat=len(targets)):
        variant = Chem.Mol(product)
        variant.ClearProp("_localWitness")
        for i, tag in zip(targets, configuration):
            variant.GetAtomWithIdx(i).SetChiralTag(tag)
        yield variant


_KETONE_REDUCTIONS = {"carbonyl reduction", "NaBH4 ketone reduction", "LiAlH4 ketone reduction"}


def _hydride_face(mol, carbon):
    """Infer the attack face only for ketone + H: incoming H is priority four."""
    probe = Chem.Mol(mol)
    Chem.AssignStereochemistry(probe, cleanIt=True, force=True)
    atom = probe.GetAtomWithIdx(carbon)
    if not atom.GetChiralTag() or atom.GetTotalNumHs(includeNeighbors=True) != 1:
        return None
    atom.ClearProp("_CIPCode")
    Chem.AssignCIPLabels(probe, atomsToLabel=[carbon])
    if atom.HasProp("_CIPCode"):
        # Looking from the incoming H, the lowest priority ligand points
        # toward the viewer. Clockwise 1-2-3 (Re) therefore gives S.
        return {"S": "Re", "R": "Si"}.get(atom.GetProp("_CIPCode"))


_AMINATIONS = {_AMMONIA, "secondary amine reductive amination", "reductive amination"}
_NEW_CENTERS = _AMINATIONS | {*_DIOL_PROTECTION, _SULFOXIDE, _FURTHER_OXIDATION, *_peracid489._STEPS, _donors481._ALPHA,
                              _HCN_ADDITION, _STRECKER,
                              *_PYRIDINES, _DHP, _BROMINATE, _PEROXY, _PICOLINE, *_YLIDES, _ALLYL_CLOSURE,
                              _PROPIOLATE, _HYDROXYMETHYL}


def _local_configurations(product):
    """Vary only the new center, never a remote unspecified stereocenter."""
    atom = next(a for a in product.GetAtoms() if a.HasProp("old_mapno") and a.GetIntProp("old_mapno") == 1)
    if not Chem.SanitizeMol(product, catchErrors=True) and any(
            site.type == Chem.StereoType.Atom_Tetrahedral and site.centeredOn == atom.GetIdx()
            for site in Chem.FindPotentialStereo(product)):
        for tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            variant = Chem.Mol(product)
            variant.GetAtomWithIdx(atom.GetIdx()).SetChiralTag(tag)
            yield (variant,)
        product.SetBoolProp("_localWitness", True)
    yield (product,)


def _ketone_products(product, site, enumerate_faces):
    """Vary only the new alcohol centre. Keep an unspecified replay target."""
    atom = next(a for a in product.GetAtoms()
                if a.HasProp("old_mapno") and a.GetIntProp("old_mapno") == site)
    carbon = atom.GetIdx()
    if atom.GetDegree() != 3 or Chem.SanitizeMol(product, catchErrors=True):
        yield product
        return
    if not enumerate_faces:
        fragment = next(f for f in Chem.GetMolFrags(product) if carbon in f)
        if not any(product.GetAtomWithIdx(i).GetChiralTag() in (
            Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW
        ) for i in fragment if i != carbon):
            yield product
            return
    variants = {}
    for tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
        variant = Chem.Mol(product)
        variant.GetAtomWithIdx(carbon).SetChiralTag(tag)
        face = _hydride_face(variant, carbon)
        if face:
            variant.SetProp("_hydrideFace", face)
            variants[face] = variant
    if len(variants) != 2:
        yield product
        return
    product.SetProp("_hydrideFace", "unspecified")
    yield product
    yield from variants.values()


def _wittig_products(mols, product):
    """Keep the unspecified target and resolve only the newly formed C=C."""
    substrate, partner = mols
    aldehydes = substrate.GetSubstructMatches(Chem.MolFromSmarts("[CH](=O)[#6]"))
    sites = {a.GetIntProp("old_mapno"): a for a in product.GetAtoms() if a.HasProp("old_mapno")}
    if len(aldehydes) != 1 or sites[1].GetIntProp("react_atom_idx") != aldehydes[0][0]:
        yield product
        return
    ylide = sites[4].GetIntProp("react_atom_idx")
    # Match the reacting carbon, not a stabilizing group elsewhere in the partner.
    for pattern, tendency in (
        ("[P+][CH-][CH,$(C(=O)[#6,O])]=O", "E"),
        ("[P+][CH-]C#N", "E"),
        ("[P+][CH-][CX4]", "Z"),
        ("[P+][C-]([CH3])[CH]=O", ""),
    ):
        if any(hit[1] == ylide for hit in partner.GetSubstructMatches(Chem.MolFromSmarts(pattern))):
            break
    else:
        yield product
        return

    if Chem.SanitizeMol(product, catchErrors=True):
        yield product  # Let the common validation path count invalid outcomes.
        return
    if tendency:
        variants = list(_alkene_geometries(product, (1, 4)))
    else:
        # Formyl outranks methyl. Specify the geometry relative to CHO even
        # when RDKit traverses the methyl branch first.
        carbon, donor = sites[1].GetIdx(), sites[4].GetIdx()
        bond = product.GetBondBetweenAtoms(carbon, donor)
        chain = next(n.GetIdx() for n in sites[1].GetNeighbors() if n.GetIdx() != donor)
        formyl = next(n.GetIdx() for n in sites[4].GetNeighbors()
                      if n.GetIdx() != carbon and n.GetTotalNumHs() == 1)
        refs = (chain, formyl) if bond.GetBeginAtomIdx() == carbon else (formyl, chain)
        variants = list(_bond_geometries(product, bond, refs))
    if variants:
        product.SetProp("_wittigGeometry", "unspecified")
    yield product
    for label, variant in zip(("E", "Z"), variants):
        variant.SetProp("_wittigGeometry", label)
        variant.SetProp("_wittigTendency", tendency)
        yield variant


def _thermal_dienes(substrate, product):
    """Conrotatory opening of a simple 3,4-disubstituted cyclobutene."""
    origin = {a.GetIntProp("old_mapno"): a.GetIntProp("react_atom_idx")
              for a in product.GetAtoms() if a.HasProp("old_mapno")}
    faces = []
    for index, previous, following in ((1, 4, 2), (4, 3, 1)):
        centre = substrate.GetAtomWithIdx(origin[index])
        tag = centre.GetChiralTag()
        if (tag not in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
                or centre.GetTotalNumHs() != 1 or centre.GetDegree() != 3):
            return [product]
        neighbors = [n.GetIdx() for n in centre.GetNeighbors()]
        clockwise = (neighbors.index(origin[previous]) - neighbors.index(origin[following])) % 3 == 1
        faces.append(clockwise ^ (tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW))
    if any(substrate.GetAtomWithIdx(origin[i]).GetTotalNumHs() != 1
           or substrate.GetRingInfo().NumAtomRings(origin[i]) != 1 for i in origin):
        return [product]
    Chem.SanitizeMol(product)
    # cis gives E,Z / Z,E; trans gives E,E / Z,Z. Both senses are unranked.
    products = []
    for i, first in enumerate(_alkene_geometries(product, (1, 2), carbon_only=False)):
        second = list(_alkene_geometries(first, (3, 4), carbon_only=False))
        if second:
            products.append(second[1 - i if faces[0] == faces[1] else i])
    return products or [product]


def _retain_vinyl_geometry(partner, product, slot=1, leaving="[Sn]"):
    """Replace a departing reference by the incoming atom without comparing CIP priorities."""
    origins = {a.GetIntProp("react_atom_idx"): a.GetIdx() for a in product.GetAtoms()
               if a.HasProp("react_idx") and a.GetIntProp("react_idx") == slot}
    for old, vinyl, distal in partner.GetSubstructMatches(Chem.MolFromSmarts(leaving + "[CX3]=[CX3]")):
        if vinyl not in origins or distal not in origins or old in origins:
            continue
        source = partner.GetBondBetweenAtoms(vinyl, distal)
        refs = list(source.GetStereoAtoms())
        if len(refs) != 2:
            continue
        carbon = product.GetAtomWithIdx(origins[vinyl])
        incoming = [n.GetIdx() for n in carbon.GetNeighbors() if n.GetIdx() not in origins.values()]
        if len(incoming) != 1:
            continue
        target = product.GetBondBetweenAtoms(origins[vinyl], origins[distal])
        if origins[source.GetBeginAtomIdx()] != target.GetBeginAtomIdx():
            refs.reverse()
        target.SetStereoAtoms(*(incoming[0] if i == old else origins[i] for i in refs))
        target.SetStereo(source.GetStereo())
        Chem.SetDoubleBondNeighborDirections(product)


def _beckmann_migration_allowed(substrate, sites):
    """The oxime N has one O substituent; compare it with the migrating carbon."""
    bond = substrate.GetBondBetweenAtoms(sites[2], sites[3])
    stereo = bond.GetStereo()
    refs = bond.GetStereoAtoms()
    if len(refs) != 2 or stereo in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY):
        return True
    # Reference atoms are stored in bond begin/end order, independent of SMARTS.
    carbon_ref = refs[0] if bond.GetBeginAtomIdx() == sites[2] else refs[1]
    opposite = stereo in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOTRANS)
    return (carbon_ref == sites[1]) == opposite


def _peterson_product(substrate, product, basic):
    """Compare local parity in backbone order, independent of SMILES order and CIP labels."""
    Chem.SanitizeMol(product)
    origin = {a.GetIntProp("old_mapno"): a.GetIntProp("react_atom_idx")
              for a in product.GetAtoms() if a.HasProp("old_mapno")}
    signs = []
    for i in (2, 3):
        centre = substrate.GetAtomWithIdx(origin[i])
        tag = centre.GetChiralTag()
        if tag not in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            return product
        neighbors = [n.GetIdx() for n in centre.GetNeighbors()]
        left, right = neighbors.index(origin[i-1]), neighbors.index(origin[i+1])
        # Reference order: preceding carbon, departing group, following carbon, implicit H.
        signs.append((tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW) ^ ((left - right) % 3 != 1))
    want_z = (signs[0] == signs[1]) == basic
    e, z = _alkene_geometries(product, (2, 3))
    return z if want_z else e


_ARYL_GILMAN = rdChemReactions.ReactionFromSmarts(
    "[c;$(c1ccccc1):1][Br,I].[CX4;H2,H3:2][Cu-][CX4;H2,H3]>>[c:1]-[C:2]"
)


def _symmetric_dialkylcuprate(mol):
    copper = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 29]
    if len(copper) != 1 or copper[0].GetDegree() != 2 or len(Chem.GetMolFrags(mol)) != 1:
        return False
    if any(a.GetAtomicNum() != 6 or a.GetHybridization() != Chem.HybridizationType.SP3
           for a in mol.GetAtoms() if a.GetAtomicNum() != 29):
        return False
    ranks = Chem.CanonicalRankAtoms(mol, breakTies=False, includeAtomMaps=False)
    return len({ranks[n.GetIdx()] for n in copper[0].GetNeighbors()}) == 1


def _branched_alkylbenzene(mol):
    """Single saturated, alpha-branched alkyl substituent with an open para site."""
    return (mol.GetRingInfo().NumRings() == 1 and len(Chem.GetMolFrags(mol)) == 1
            and all(a.GetAtomicNum() == 6 and (a.GetIsAromatic() or
                    a.GetHybridization() == Chem.HybridizationType.SP3) for a in mol.GetAtoms())
            and mol.HasSubstructMatch(Chem.MolFromSmarts("[CX4;H0,H1]c1[cH][cH][cH][cH][cH]1")))


def _trace_benzylic_carbon(substrate, product):
    """The side chain is truncated, but its benzylic carbon becomes the acid carbon."""
    for ipso in product.GetAtoms():
        if not ipso.HasProp("old_mapno") or ipso.GetIntProp("old_mapno") != 1:
            continue
        site = substrate.GetAtomWithIdx(ipso.GetIntProp("react_atom_idx"))
        source = [n for n in site.GetNeighbors() if n.GetAtomicNum() == 6 and not n.GetIsAromatic()]
        acid = [n for n in ipso.GetNeighbors() if n.GetAtomicNum() == 6 and not n.HasProp("react_atom_idx")]
        if len(source) == len(acid) == 1:
            acid[0].SetIntProp("react_idx", 0)
            acid[0].SetIntProp("react_atom_idx", source[0].GetIdx())
            acid[0].SetIsotope(source[0].GetIsotope())


_AZINE_EAS = {"aromatic bromination", "aromatic chlorination", "aromatic iodination",
              "aromatic nitration", "aromatic sulfonation"}


def _excluded_azine_sites(mol):
    """Withhold isolated electron-poor azine sites from the ordinary EAS model."""
    held = set()
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) != 6:
            continue
        atoms = [mol.GetAtomWithIdx(i) for i in ring]
        if not all(a.GetIsAromatic() and a.GetAtomicNum() in (6, 7)
                   and mol.GetRingInfo().NumAtomRings(a.GetIdx()) == 1 for a in atoms):
            continue
        if not any(a.GetAtomicNum() == 7 and not a.GetTotalNumHs() and not a.GetFormalCharge()
                   for a in atoms):
            continue
        # A directly conjugated donor can activate positions ortho/para
        # to itself. An alkyl group or halogen is not enough here.
        donors = {i for i, a in enumerate(atoms) if a.GetAtomicNum() == 6 and any(
            n.GetIdx() not in ring and n.GetAtomicNum() in (7, 8, 16)
            and n.GetFormalCharge() <= 0 and n.GetTotalValence() <= 3
            for n in a.GetNeighbors())}
        held.update(a.GetIdx() for i, a in enumerate(atoms)
                    if a.GetAtomicNum() == 6 and a.GetTotalNumHs()
                    and not any((i - donor) % 2 for donor in donors))
    return held


def _syn_groups_scored(rxn, mols, max_outcomes=1000, *, reaction_name=None, reverse_of=None, traces=None,
                       enumerate_faces=False, apply_anti=True, single_event_profile=False):
    """Run template and return (groups, scores, invalid_count, hit_match_cap)."""
    from . import _salt_joins
    if reaction_name in _salt_joins._RULES and not _salt_joins._compatible(*mols):
        return {}, {}, 0, False
    if reaction_name in _AZINE_EAS and (held := _excluded_azine_sites(mols[0])):
        substrate = Chem.Mol(mols[0])
        for idx in held:
            substrate.GetAtomWithIdx(idx).SetBoolProp("_protected", True)
        mols = (substrate,)
    if reaction_name == "Grignard addition to CO2" and (
            mols[1].GetNumAtoms() != 3 or len(Chem.GetMolFrags(mols[0])) != 1):
        # Do not discard extra fragments and credit a mixture as pure stock.
        return {}, {}, 0, False
    if (reaction_name in (_NBZ, _NBZ2, _NBH, _AUX_RELEASE, _OXADIAZOLE, _AMMONIA, _THIENOIC, _ARYL_OBZ, *_AZA_STEPS,
                          _ARYL_ALCOHOL, *_CAPTURE_STEPS, *_RING_EXTENSIONS, *_THP_STEPS, *_ISOXAZOLE_STEPS,
                          "LiAlH4 diacid reduction",
                          _DOEBNER, _O_SULFONYL, _VINYL_ETHER, _ALKYNE_RELEASE, *_SULFIDE_ROUTE,
                          _BENZYLIC_HYDROGENOLYSIS, *_SULFAMATE_STEPS, *_DMP_STEPS, _PYRAZOLE_CHLORINATION,
                          _SCN_ACTIVATION, *_THIOETHER_STEPS, _NBS_METHYL, *_URACIL_STEPS, *_RING_DONORS,
                          *_EXPLICIT_PARTNERS, _KETONE_ACYL, *_PYRAZOLE_CLOSURES, *_ISOINDOLINE_STEPS,
                          *_HCN_STEPS, *_SULFONYL_STEPS, *_IMIDE_STEPS, "Gattermann-Koch formylation with CO")
            or reaction_name in _S_OXYGENS or (reaction_name in _DISCOVERY_STEPS
                                              and reaction_name != _FLUORIDE_CN)) and (
            any(len(Chem.GetMolFrags(m)) != 1 for m in mols)):
        return {}, {}, 0, False
    if reaction_name in _primary_transfer._BY_SITE and (
            mols[0].HasSubstructMatch(Chem.MolFromSmarts("[#6]C(=O)[#6]"))
            and mols[1].HasSubstructMatch(Chem.MolFromSmarts("[$([CH]=O),NH2,OH]"))):
        # Do not combine a halo ketone with a formyl, amino or phenolic
        # competitor: carbonyl capture or a second cyclization can follow.
        return {}, {}, 0, False
    if reaction_name in _ester_release._MEDIA and not _ester_release._compatible(mols[0], reaction_name):
        return {}, {}, 0, False
    if reaction_name == _transfer480._THP and not mols[0].HasSubstructMatch(Chem.MolFromSmarts(_transfer480._BOC)):
        return {}, {}, 0, False
    if reaction_name in (_benzylic479._CHLORIDE, *_benzylic479._CAPTURE) and any(
            mols[0].GetAtomWithIdx(i).GetChiralTag()
            for i, in mols[0].GetSubstructMatches(_benzylic479._REACTIVE_CENTER)):
        # Ionization can erase configuration; do not carry a resolved tag through.
        return {}, {}, 0, False
    if reaction_name in _phosphoramidate457._STEPS and any(
            a.GetAtomicNum() == 15 and a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
            for a in mols[0].GetAtoms()):
        # Substitution at a resolved phosphorus cannot assume retention or inversion.
        return {}, {}, 0, False
    if reaction_name == _CN_ACTIVATION and mols[0].GetNumAtoms() != 2:
        return {}, {}, 0, False
    if reaction_name == _BENZOTHIAZOLE and (
            _thiocyanate_fragment(mols[1]) is None or len(Chem.GetMolFrags(mols[0])) != 1):
        return {}, {}, 0, False
    if reaction_name in _CN_COUPLINGS and (
            _cyanide_fragment(mols[1]) is None or len(Chem.GetMolFrags(mols[0])) != 1):
        return {}, {}, 0, False
    if reaction_name and (reaction_name in (_CN_ALKYL, _CN_SULFONATE)
                          or reaction_name.startswith(("halide to ", "sulfonate to "))):
        # Protect only constrained attack sites; a remote primary halide
        # can still undergo substitution on the same molecule.
        from ._site_reasoning import _displacement_site
        centers = [a.GetIdx() for a in mols[0].GetAtoms() if a.GetAtomicNum() == 6
                   and any(n.GetAtomicNum() in (8, 17, 35, 53) for n in a.GetNeighbors())
                   and _displacement_site(a)[3]]
        if centers:
            substrate = Chem.Mol(mols[0])
            for idx in centers:
                substrate.GetAtomWithIdx(idx).SetBoolProp("_protected", True)
            mols = (substrate, *mols[1:])
    if reaction_name in {"HCl addition with hydride shift", "HBr addition with hydride shift"}:
        substrate = mols[0]
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("[CH]=[CH]")) and (
                substrate.GetRingInfo().NumRings() or len(Chem.GetMolFrags(substrate)) != 1
                or any(a.GetAtomicNum() != 6 or a.GetFormalCharge() or a.GetIsotope()
                       or a.GetNumRadicalElectrons() for a in substrate.GetAtoms())
                or sum(b.GetBondType() != Chem.BondType.SINGLE for b in substrate.GetBonds()) != 1):
            return {}, {}, 0, False
    if reaction_name == "aza-Michael addition":
        from ._enone_addition import _acceptor, _acrylate, _donor
        if not _donor(mols[1], False) or not (_acceptor(mols[0]) or _acrylate(*mols)):
            return {}, {}, 0, False
    if reaction_name == "terminal epoxide Gilman opening" and not _symmetric_dialkylcuprate(mols[1]):
        return {}, {}, 0, False
    if reaction_name in ("Wittig methylenation", "Wittig reaction") and mols[0].HasSubstructMatch(
        Chem.MolFromSmarts("[CH](=O)[#6]")
    ):
        # RDKit skips matches containing protected atoms. Mask only the ketone
        # carbons on a copy so atom indices and the original input are preserved.
        substrate = Chem.Mol(mols[0])
        for _, idx, _, _ in substrate.GetSubstructMatches(Chem.MolFromSmarts("[#6][C](=O)[#6]")):
            substrate.GetAtomWithIdx(idx).SetBoolProp("_protected", True)
        mols = (substrate, *mols[1:])
    aldol_sites = None
    if reaction_name in ("intramolecular aldol addition", "intramolecular aldol condensation"):
        from ._cyclic_aldol import _sites
        aldol_sites = {sites[:4] for sites, size, h in _sites(mols[0])
                       if size in (5, 6) and h > int(reaction_name.endswith("condensation"))}
        if not aldol_sites:
            return {}, {}, 0, False
    if (reaction_name or reverse_of) == "Baeyer-Villiger oxidation":
        raw = _run_bv(rxn, mols[0], max_outcomes + 1)
    else:
        raw = rxn.RunReactants(tuple(mols), maxProducts=max_outcomes + 1)
    if reaction_name == "Diels-Alder":
        extra = (rdChemReactions.ReactionFromSmarts(rule) for rule in _da_variants(mols))
    elif reaction_name in ("thermal 6pi closure", "photochemical 4pi closure", "Cope rearrangement"):
        extra = _pericyclic_extras(reaction_name, mols[0])
    else:
        extra = (
            _syn_reaction(name, synthesis_library if len(mols) == 1 else coupling_library, len(mols))
            for name in _RELATED_TRANSFORMATIONS.get(reaction_name, ())
        )
    if reaction_name == "Gilman substitution" and _symmetric_dialkylcuprate(mols[1]):
        extra = chain(extra, (_ARYL_GILMAN,))
    for variant in chain(extra, _EXTRA_REACTIONS.get(reaction_name, ())):
        if len(raw) > max_outcomes:
            break
        raw += variant.RunReactants(tuple(mols), maxProducts=max_outcomes + 1 - len(raw))
    complete = ()
    if not single_event_profile and reaction_name in {"reductive ozonolysis", "dihydroxylation"}:
        from ._diene_extent import _complete
        complete = _complete(mols[0], reaction_name)
        if complete and reaction_name == "reductive ozonolysis":
            raw = ()
    truncated = len(raw) > max_outcomes
    raw = raw[:max_outcomes]
    # Only admit a mapped ring edit when the tether can close by a checked
    # electron pathway on this substrate. Reverse cuts remain proposals.
    verified = None
    if raw and reaction_name == _acyl_discovery._AMMONOLYSIS:
        verified = _acyl_discovery._verified_ammonolysis(".".join(map(_syn_key, mols)))
    elif raw and reaction_name in _site_closures._ACYL:
        verified = {tuple(sorted((s, "Cl"))) for s in _site_closures._verified(mols[0])}
    elif raw and reaction_name in _site_closures._DISPLACEMENTS:
        verified = _site_closures._displacement_products(_syn_key(mols[0]))
        if not verified:
            raw = ()
    groups = {}
    scores = {}
    invalid = 0
    eas_scores = _eas_site_scores(mols[0])[0] if reaction_name in _EAS_SELECTIVE_REACTIONS else {}
    if reaction_name in ("Friedel-Crafts acylation", "Friedel-Crafts acetylation") and eas_scores:
        from ._aromatic_preference import _five_ring_sites
        if any(_five_ring_sites(mols[0])):
            # Zero is not evidence against a site the six-ring model never scored.
            eas_scores = {}
    bromination_votes = None
    if reaction_name == "aromatic bromination":
        from ._aromatic_preference import _five_ring_bromination
        bromination_votes = _five_ring_bromination(mols[0])
        if bromination_votes is not None:
            eas_scores = bromination_votes
    if reaction_name == "aromatic nitration" and eas_scores:
        from ._aromatic_preference import _aryl_ester_para
        para = _aryl_ester_para(mols[0])
        if para in eas_scores:
            eas_scores = {i: float(i == para) for i in eas_scores}
    if reaction_name == "Friedel-Crafts acetylation" and eas_scores and _branched_alkylbenzene(mols[0]):
        # The general directing model gives both ortho and para positive
        # scores. Only the least crowded site should be marked major here.
        best = max(eas_scores.values())
        eas_scores = {i: value if value == best else min(value, 0.0) for i, value in eas_scores.items()}
    stereo_spec = _ALKENE_STEREO_ADDITIONS.get(reaction_name)
    flexible_dehydration = (
        reaction_name == "alcohol dehydration" and not single_event_profile
        and not mols[0].GetRingInfo().NumRings() and len(Chem.GetMolFrags(mols[0])) == 1
        and sum(a.GetAtomicNum() == 8 for a in mols[0].GetAtoms()) == 1
        and all(a.GetAtomicNum() in (6, 8) and not a.GetFormalCharge()
                and not a.GetNumRadicalElectrons() for a in mols[0].GetAtoms())
        and all(b.GetBondType() == Chem.BondType.SINGLE for b in mols[0].GetBonds())
    )
    if reaction_name == "alkene hydrogenation" and enumerate_faces and not single_event_profile:
        # Reagent profiles expand faces separately after mapping the atom origins.
        stereo_spec = (1, False)
    weights = (
        _alkane_weights(mols[0], reaction_name)
        if raw and reaction_name in {"radical bromination", "radical chlorination"}
        else {}
    )

    from . import _enol_ether
    ether_sites = _enol_ether._sites(*mols) if reaction_name == _enol_ether._NAME else ()

    def outcomes():
        for outcome in raw:
            name = reaction_name or reverse_of
            if name in ("allylic alcohol oxidation", "benzyl alcohol oxidation"):
                # Bracketed carbon (isotope or stereo) otherwise keeps its
                # old H count across C–O ↔ C=O. Keep explicit isotope atoms.
                center_map = 3 if name == "allylic alcohol oxidation" else 2
                for atom in outcome[0].GetAtoms():
                    if atom.HasProp("old_mapno") and atom.GetIntProp("old_mapno") == center_map:
                        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                        atom.SetNumExplicitHs(0)
                        atom.SetNoImplicit(False)
            if reaction_name == _enol_ether._NAME:
                mapped = {a.GetIntProp("old_mapno"): a for a in outcome[0].GetAtoms() if a.HasProp("old_mapno")}
                if tuple(mapped[i].GetIntProp("react_atom_idx") for i in (1,2,3)) not in ether_sites:
                    continue
                mapped[1].SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                mapped[1].SetNumExplicitHs(0)
                mapped[1].SetNoImplicit(False)
            if name == _amic514._OPEN:
                # Either secondary or primary nitrogen can be map 8.
                for atom in outcome[1 if reverse_of else 0].GetAtoms():
                    if atom.HasProp("old_mapno") and atom.GetIntProp("old_mapno") == 8:
                        atom.SetNumExplicitHs(0)
                        atom.SetNoImplicit(False)
            if name in (*_methyl513._STEPS, *_arene515._CAPTURE):
                # Map 1 can be phenolic O, thiol S or aniline N. Recompute
                # only its hydrogen count, including bracketed isotope labels.
                fragment = 1 if reverse_of in _arene515._CAPTURE else 0
                for atom in outcome[fragment].GetAtoms():
                    if atom.HasProp("old_mapno") and atom.GetIntProp("old_mapno") == 1:
                        atom.SetNumExplicitHs(0)
                        atom.SetNoImplicit(False)
            if reaction_name in _pyrimidinone508._STEPS:
                # The ester alpha carbon becomes planar C5. Bracketed isotopes
                # and stereocenters otherwise keep one excess hydrogen.
                alpha = next(a for a in outcome[0].GetAtoms()
                             if a.HasProp("old_mapno") and a.GetIntProp("old_mapno") == 7)
                alpha.SetNumExplicitHs(3 - alpha.GetDegree())
                alpha.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            if reaction_name == "imine reduction":
                # Bracketed 13C and 15N retain their original H counts unless
                # valence is recomputed after reducing the double bond.
                for atom in outcome[0].GetAtoms():
                    if (atom.HasProp("old_mapno") and atom.GetIntProp("old_mapno") in (1, 2)
                            and atom.GetFormalCharge() == 0):
                        atom.SetNumExplicitHs(0)
                        atom.SetNoImplicit(False)
            if reaction_name == "enamine formation":
                # Only the secondary-amine branch has map 1 on the new C=C.
                # The related enaminone rule uses map 1 for a spectator.
                sites = {a.GetIntProp("old_mapno"): a for a in outcome[0].GetAtoms()
                         if a.HasProp("old_mapno")}
                if sites[4].GetAtomicNum() == 7:
                    for index in (1, 4):
                        sites[index].SetNumExplicitHs(0)
                        sites[index].SetNoImplicit(False)
                    sites[1].SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            if name == _OXAZOLE:
                # C4 gains or loses one H. Recompute it even on bracketed
                # isotopes, and never reconstruct a particular precursor hand.
                center = next(a for a in outcome[0].GetAtoms()
                              if a.HasProp("old_mapno") and a.GetIntProp("old_mapno") == 4)
                center.SetNumExplicitHs(0)
                center.SetNoImplicit(False)
                center.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            if name in ("aldol dehydration", "aza-Michael addition"):
                # Alpha H is lost on dehydration and gained on addition.
                # RDKit can inherit a bracketed H on isotope/stereo input.
                # Reset only the changing H counts; leave labelled atoms intact.
                aldol = name == "aldol dehydration"
                for fragment in outcome:
                    for atom in fragment.GetAtoms():
                        if not atom.HasProp("old_mapno"):
                            continue
                        site = atom.GetIntProp("old_mapno")
                        if site in ((3,) if aldol else (2, 6)):
                            atom.SetNumExplicitHs(0)
                            atom.SetNoImplicit(False)
                        if site in ((3, 4) if aldol else (1, 2)):
                            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            # Addition changes the H count on carbon 2; reversing it removes
            # the same H. Recalculate bracketed H without touching mapped D.
            ylide = reaction_name == "Wittig ylide formation"
            if name in ("malonic acid derivative decarboxylation", _fluoride495._LOSS):
                # Protonation does not define the face. Recompute even
                # bracketed 13C hydrogens and leave remote centers intact.
                alpha = 5 if name == _fluoride495._LOSS else 4
                center = next(a for p in outcome for a in p.GetAtoms()
                              if a.HasProp("old_mapno") and a.GetIntProp("old_mapno") == alpha)
                center.SetNumExplicitHs(0)
                center.SetNoImplicit(False)
                center.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            reset_second = name in _LESS_SUBSTITUTED or name in (
                "terminal alkene hydroboration", _BENZYLIC_HYDROGENOLYSIS)
            if reset_second or ylide or name in _AMINATIONS or name in (
                    *_HANTZSCH, _AMINOTHIAZOLE, _NBZ, _NBH, _FURTHER_OXIDATION, _peracid489._SECOND, _AMINE_ANHYDRIDE,
                    _OXIME_REDUCTION, _BOC_TRANSFER, _amines494._MIXED, _amines494._SECONDARY,
                    _aryl_sulfur505._MIXED, _HYDROXYMETHYL, _donors481._ALPHA):
                # Bracketed atoms inherit explicit H counts. Recalculate
                # only at the mapped reaction center before varying faces.
                atom = next(a for p in outcome for a in p.GetAtoms()
                             if a.HasProp("old_mapno") and a.GetIntProp("old_mapno") == (2 if reset_second else 1))
                if name not in (_FURTHER_OXIDATION, _peracid489._SECOND):
                    atom.SetNumExplicitHs(0)
                    atom.SetNoImplicit(False)
                if (reset_second or ylide or name == _donors481._ALPHA or reaction_name in (*_HANTZSCH, _AMINOTHIAZOLE)
                        or name in (_FURTHER_OXIDATION, _peracid489._SECOND, _OXIME_REDUCTION, _HYDROXYMETHYL)):
                    # Do not inherit configuration on an alkene, ylide or
                    # hydrogenolysis site with isotope-distinct fluorines,
                    # or the deprotonated alpha carbon of a nitrile.
                    # With isotope-distinct oxygens a sulfone can still be
                    # stereogenic. Do not assume retention from a net edit.
                    atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            if aldol_sites is not None:
                mapped = {a.GetIntProp("old_mapno"): a for a in outcome[0].GetAtoms() if a.HasProp("old_mapno")}
                if tuple(mapped[i].GetIntProp("react_atom_idx") for i in range(1, 5)) in aldol_sites:
                    mapped[1].SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                    yield outcome
            elif reaction_name in ("enolate alkylation", "ester enolate acylation", "aldol addition"):
                for adduct in _enolate_products(mols[0], outcome[0], reaction_name, enumerate_faces):
                    yield (adduct,)
            elif reaction_name == "tetralin aromatization":
                yield (_aromatized_product(outcome[0]),)
            elif reaction_name == "aldol dehydration":
                for enone in _aldol_dehydration_products(outcome[0]):
                    yield (enone,)
            elif reaction_name == "oxime formation":
                yield from ((m,) for m in _oxime_products(outcome[0], _bond_geometries))
            elif reaction_name == "Claisen rearrangement" and enumerate_faces:
                yield outcome
                yield from ((v,) for v in _alkene_geometries(outcome[0], (4, 5)))
            elif reaction_name in _NEW_CENTERS and enumerate_faces:
                for variant, in _local_configurations(outcome[0]):
                    yield (variant, *outcome[1:])
            elif reaction_name in _KETONE_REDUCTIONS:
                site = 1 if reaction_name == "carbonyl reduction" else 2
                for alcohol in _ketone_products(outcome[0], site, enumerate_faces):
                    yield (alcohol,)
            elif reaction_name == "cyclic ethyl beta-keto ester hydrolysis and decarboxylation":
                # Decarboxylation passes through a planar enol. A stereotag
                # inherited from the ester cannot assign the new C-H face.
                for atom in outcome[0].GetAtoms():
                    if atom.HasProp("old_mapno") and atom.GetIntProp("old_mapno") == 4:
                        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                yield outcome
            elif reaction_name in _CONDENSATIONS:
                product, *extras = outcome
                if not Chem.SanitizeMol(product, catchErrors=True):
                    if reaction_name == _FAMSO:
                        variants = list(_new_alkene_products(product))
                    elif reaction_name == _ENAMINONE:
                        variants = list(_alkene_geometries(product, (2, 3), carbon_only=False))
                    else:
                        variants = list(_alkene_geometries(product, (1, 3)))
                    if len(variants) == 2:
                        for variant in variants:
                            yield (variant, *extras)
                        product.SetBoolProp("_localWitness", True)
                yield outcome
            elif reaction_name == "epoxide hydrolysis":
                yield from ((m,) for m in _ring_diols(mols[0], outcome[0]))
            elif reaction_name == "Wittig ethylidenation" or (
                    reaction_name == "internal alkyne hydrobromination"
                    and (not single_event_profile or enumerate_faces)):
                variants = list(_new_alkene_products(outcome[0]))
                if reaction_name == "Wittig ethylidenation" and len(variants) == 2:
                    # Tag only the original, not its geometry-resolved copies.
                    outcome[0].SetProp("_wittigGeometry", "unspecified")
                    yield outcome
                yield from ((m,) for m in variants)
            elif reaction_name == "Wittig reaction":
                for alkene in _wittig_products(mols, outcome[0]):
                    yield (alkene, outcome[1])
            elif reaction_name == "4pi ring opening":
                yield from ((diene,) for diene in _thermal_dienes(mols[0], outcome[0]))
            elif name in _vinyl508._STEPS:
                leaving = "[Br,I]" if reaction_name else "[C;$(C#C)]"
                _retain_vinyl_geometry(mols[0], outcome[0], 0, leaving)
                yield outcome
            elif reaction_name in ("Stille coupling", "acyl Stille coupling"):
                _retain_vinyl_geometry(mols[1], outcome[0])
                yield outcome
            elif reaction_name in ("reductive ozonolysis", "oxidative alkene cleavage"):
                yield _cleavage_products(
                    outcome[0], mols[0], reaction_name == "oxidative alkene cleavage"
                )
            elif reaction_name in ("basic Peterson elimination", "acidic Peterson elimination"):
                yield (_peterson_product(mols[0], outcome[0], reaction_name.startswith("basic")),)
            elif flexible_dehydration:
                # Remove a bracketed beta H before testing potential geometry.
                product = outcome[0]
                _elimination_hydrogen(product)
                if Chem.SanitizeMol(product, catchErrors=True):
                    yield outcome
                    continue
                variants = list(_new_alkene_products(product))
                yield from ((variant,) for variant in variants)
                if len(variants) == 2:
                    product.SetBoolProp("_dehydrationWitness", True)
                    yield outcome
            elif reaction_name in _ZAITSEV_REACTIONS:
                sites = {a.GetIntProp("old_mapno"): a.GetIntProp("react_atom_idx")
                         for a in outcome[0].GetAtoms() if a.HasProp("old_mapno") and a.HasProp("react_atom_idx")}
                if not _diaryl_elimination(mols[0], sites[1], sites[2]):
                    yield outcome
                    continue
                # A rotatable CH2–CH(X) bond permits either beta H to be anti
                # to X. Dehydration via a benzylic cation also permits rotation.
                # Only the resulting CH=CH bond is assigned, never a remote site.
                for label, variant in zip(("E", "Z"), _alkene_geometries(outcome[0], (1, 2))):
                    variant.SetProp("_eliminationGeometry", label)
                    yield (variant,)
            elif reaction_name == "terminal alkene isomerization":
                Chem.SanitizeMol(outcome[0])
                for variant in _alkene_geometries(outcome[0], (2, 3)):
                    yield (variant,)
            elif reaction_name == "Diels-Alder" or (reaction_name or "").endswith("pi closure"):
                yield from _cycle_variants(reaction_name, mols, outcome[0])
            elif stereo_spec is not None and len(outcome) == 1 and len(mols) == 1:
                atomic_num, anti = stereo_spec
                try:
                    variants = _stereospecific_alkene_addition(
                        mols[0], outcome[0], atomic_num=atomic_num, anti=anti
                    )
                except (ValueError, RuntimeError):
                    variants = outcome
                yield from ((product,) for product in variants)
            else:
                yield outcome

    product_cap = False
    for outcome in chain(outcomes(), complete):
        if reaction_name == "benzylic oxidation":
            _trace_benzylic_carbon(mols[0], outcome[0])
        by_key = []
        map_to_react_idx = {}
        origins = [
            (a.GetIntProp("react_idx"), a.GetIntProp("react_atom_idx"))
            for p in outcome
            for a in p.GetAtoms()
            if a.HasProp("react_idx") and a.HasProp("react_atom_idx")
        ]
        if len(set(origins)) != len(origins):
            invalid += 1
            continue
        for product in outcome:
            if not flexible_dehydration and reaction_name in _ZAITSEV_REACTIONS | {
                "radical bromination",
                "radical chlorination",
                "beta methoxy elimination",
            }:
                _elimination_hydrogen(product)
            try:
                Chem.SanitizeMol(product)
            except (ValueError, RuntimeError):
                invalid += 1
                break
            for atom in product.GetAtoms():
                map_num = atom.GetAtomMapNum() or (
                    atom.GetIntProp("old_mapno") if atom.HasProp("old_mapno") else 0
                )
                if map_num and atom.HasProp("react_atom_idx"):
                    map_to_react_idx[map_num] = atom.GetIntProp("react_atom_idx")
                atom.SetAtomMapNum(0)
            if apply_anti and reaction_name in {"dehydrohalogenation", "sulfonate elimination"}:
                from ._exam_stereo import _template_e2

                if not _template_e2(mols[0], product, map_to_react_idx):
                    break
            by_key.append((_syn_key(product), product))
        else:
            if not by_key:
                continue
            by_key.sort(key=lambda pair: pair[0])
            key = tuple(smi for smi, _ in by_key)
            if verified is not None and key not in verified:
                continue
            prods = tuple(product for _, product in by_key)
            if reaction_name == "bridged epoxide bromide rearrangement" and any(
                mols[0].GetAtomWithIdx(map_to_react_idx[i]).GetChiralTag() for i in (1, 3, 5, 7, 8)
            ):
                continue
            if reaction_name == "halohydrin closure" and _cis_halohydrin(mols[0], map_to_react_idx):
                continue
            if reaction_name == "1,4-diol acetonide formation":
                from .chmc42 import _ring_face
                left, a, b, right = (map_to_react_idx[i] for i in (2, 3, 4, 5))
                rings = [ring for ring in mols[0].GetRingInfo().AtomRings() if a in ring and b in ring]
                if rings:
                    if len(rings) != 1 or len(rings[0]) not in (5, 6):
                        continue
                    face = _ring_face(mols[0], rings[0], a, left)
                    if face is None or face != _ring_face(mols[0], rings[0], b, right):
                        continue
            if reaction_name == "Beckmann rearrangement" and not _beckmann_migration_allowed(
                mols[0], map_to_react_idx
            ):
                continue
            score = _score_reaction_outcome(reaction_name, mols, prods, map_to_react_idx, eas_scores)
            if weights:
                score = weights[map_to_react_idx[1]]
            preferred = key not in groups or score > scores[key]
            if key not in groups:
                if len(groups) >= max_outcomes:
                    product_cap = True
                    break
                groups[key] = prods
            if preferred:
                scores[key] = score
            if traces is not None:
                _record_trace(traces, key, _syn_outcome_trace(mols, prods), preferred)
    if bromination_votes is not None and (product_cap or truncated or invalid):
        scores = {}
    return groups, scores, invalid, product_cap or truncated


def _syn_groups(rxn, mols, max_outcomes=1000, *, reverse_of=None):
    """Return unique complete outcomes; never combine products across matches."""
    groups, _, invalid, capped = _syn_groups_scored(rxn, mols, max_outcomes=max_outcomes, reverse_of=reverse_of)
    return groups, invalid, capped


def _rank_outcomes(reaction_name, groups, scores, *, major_only=False):
    """Rank outcome keys by selectivity score and return (keys, major_keys, labels, details)."""
    keys = sorted(groups)
    if not keys:
        return [], [], {}, []

    vals = [scores.get(k, 0.0) for k in keys]
    max_score = max(vals)
    min_score = min(vals)
    has_preference = (max_score - min_score) > 1e-9

    if not has_preference:
        labels = {k: "unranked" for k in keys}
        details = [{"products": k, "score": None, "label": "unranked"} for k in keys]
        return keys, [], labels, details

    ranked_keys = sorted(keys, key=lambda k: (-scores.get(k, 0.0), k))
    if reaction_name in _SIGNED_SELECTIVITY_REACTIONS and max_score > 0:
        is_major = lambda s: s > 0
    else:
        is_major = lambda s: s >= max_score - 1e-9

    labels = {k: ("major" if is_major(scores.get(k, 0.0)) else "minor") for k in ranked_keys}
    major_keys = [k for k in ranked_keys if labels[k] == "major"]
    if major_only and major_keys:
        ranked_keys = major_keys

    details = [{"products": k, "score": scores.get(k, 0.0), "label": labels[k]} for k in ranked_keys]
    return ranked_keys, major_keys, labels, details


def _syn_size(value, label, minimum):
    if isinstance(value, bool) or not isinstance(value, Integral) or value < minimum:
        raise ValueError(f"{label} must be an integer at least {minimum}.")
    return int(value)


def _template_scope(reaction, mols, matched):
    """Explain near misses without substituting another operation or its products."""
    if not matched and reaction == _BENZOTHIAZOLE:
        return ("Use thiocyanate (N#C[S-]) with a para-blocked primary aniline and an open ortho site. "
                "A free para site can undergo noncyclizing thiocyanation. Deprotonate HSCN separately.")
    if not matched and reaction in _SULFAMATE_STEPS:
        return ("Use a single alcohol or phenol with H2NSO2Cl. For transfer to a primary or secondary "
                "alcohol use a pentafluorophenyl or pentachlorophenyl sulfamate; plain phenyl "
                "sulfamate is outside this activated-donor model.")
    if reaction in _AZINE_EAS and _excluded_azine_sites(mols[0]):
        return ("Ordinary electrophilic substitution excludes electron-poor sites on isolated azines "
                "without an ortho or para donor. Directed metalation requires a separate model.")
    if reaction == "halide to nitrile" and matched and mols[0].HasSubstructMatch(Chem.MolFromSmarts("C(=O)[OH]")):
        return ("Net conversion assumes prior neutralization to a carboxylate and later acid workup. "
                "Free carboxylic acid would protonate cyanide.")
    if not matched and reaction in _IMIDE_STEPS:
        if len(mols) == 2:
            return ("Supply a primary alcohol and the specified neutral imide as separate inputs. "
                    "Neopentyl sites and competing free hydroxyls are outside this model.")
        return "Use an N-alkyl or N-alkoxyphthalimide. The N–O bond of an alkoxyamine survives workup."
    if not matched and reaction in _CN_COUPLINGS:
        substrate = "alkyl sulfonate" if reaction == _CN_SULFONATE else "halide"
        return (f"Use a single {substrate} substrate and [C-]#N, optionally with one Na+ or K+ counterion. "
                "Neutral HCN (C#N) requires a separate deprotonation step.")
    if reaction in (*_HANTZSCH, _LACTAM):
        if any(len(Chem.GetMolFrags(m)) != 1 for m in mols):
            return "Supply a single connected molecule in each reactant slot."
        if reaction == _THIAZOLE:
            return ("An alpha-chloro or alpha-bromo ketone supplies C4 (carbonyl) and C5. "
                    "Unsubstituted thiourea supplies C2, S and both nitrogens. "
                    "Neutral product after workup; net transformation only.")
        if reaction in _HANTZSCH:
            return ("A primary thioamide supplies S, C2 and N3. The alpha-halo ketone supplies "
                    "C4 and C5. The C2 substituent stays attached to the thioamide carbon.")
        return ("Use a five- to seven-membered N-H lactam and a methyl or primary alkyl halide. "
                "This net N-alkylation does not establish selectivity over O- or C-alkylation.")
    if reaction == "carboxylic acid to anhydride" and matched:
        return ("This template supplies acetate. For a symmetric anhydride, use "
                "'anhydride condensation' with the same acid in both slots.")
    if reaction == "cyclic acetal protection" and matched:
        return ("Ethylene glycol makes a five-membered ring. For a six-membered ring, "
                "use 'aldehyde protection with 1,3-propanediol' with that diol as partner.")
    if not matched:
        if reaction in ("Grignard addition", "organolithium addition") and mols[0].HasSubstructMatch(
                Chem.MolFromSmarts("[#6]C#N")):
            return (f"For a nitrile, check '{reaction.split()[0]} nitrile addition'. "
                    "Hydrolysis of the imine salt gives a ketone.")
        if reaction == "dehydrohalogenation" and mols[0].HasSubstructMatch(
                Chem.MolFromSmarts("[CX4]OS(=O)(=O)[#6]")):
            return "The leaving group is a sulfonate. Check 'sulfonate elimination' and anti geometry."
        if reaction == "acetylide alkylation" and mols[1].HasSubstructMatch(
                Chem.MolFromSmarts("[CX4;H1,H0][Cl,Br,I]")):
            return ("Secondary or tertiary halides risk E2 with this strong base. "
                    "Try the opposite disconnection with a methyl or unhindered primary halide.")


def reaction_outcomes(
    name, reaction, second=None, *, max_outcomes=1000, major_only=False, explain=False, bulky_base=False,
    enumerate_faces=False
):
    """Show candidate product sets for one existing template, ranked by selectivity.

    Each item in 'outcomes' is a tuple of products from the same match, in
    canonical SMILES. With 'second', use a two-reactant coupling template.
    Set major_only=True to keep only the predicted major regioisomer(s) when
    the model distinguishes them. Otherwise all candidates remain unranked
    and major_outcomes is empty.
    Pass explain=True to attach the model's bond changes and reasoning to each returned outcome.
    In changes, product_origins lists (input slot, atom index) for each product atom
    in SMILES order, both zero-based. None denotes a template-supplied atom.
    When matches converge, alternative_product_origins holds other distinct
    assignments for the complete product tuple, including symmetry equivalents.
    Bond edits describe the representative match. Match caps can hide assignments.
    For halide and sulfonate elimination, bulky_base=True favors less substituted alkenes.
    Fully specified acyclic E2 pairs with a single beta H transfer anti
    geometry. For unresolved eliminations, geometry_options shows unranked E/Z
    possibilities separately from the predicted products. For acyclic
    Ar-CH2-CH(X)-Ar and dehydration of simple saturated open-chain alcohols,
    distinguishable E and Z are explicit candidates without an E/Z preference.
    Use product_outcomes to exclude geometry-unspecified dehydration replay drawings.
    Supported Wittig pairs include E and Z plus a geometry-unspecified
    representation for replay. For Wittig and ketone reductions use
    product_outcomes to omit replay-only drawings, or outcomes for the
    full route-matching list. Use predict_reaction to compare preferences.
    Ketone reductions with an existing tetrahedral configuration include
    both distinguishable faces. Set enumerate_faces=True to see both even
    without a supplied stereocentre. This does not predict enantioselectivity.
    For aldol addition and enolate alkylation, enumerate_faces=True compares
    configurations at the reacting sites even when the donor loses a tag.
    For alkene hydrogenation it resolves syn addition from both faces,
    including centers made distinct by existing deuterium labels.
    Use predict_reaction for competing pathways and cyclohexane geometry.
    The output is a structural teaching model, not a prediction of yield.
    """
    return _reaction_outcomes(name, reaction, second, max_outcomes=max_outcomes, major_only=major_only,
                              explain=explain, bulky_base=bulky_base, enumerate_faces=enumerate_faces)


def _mixed_diol_event(mol, reaction):
    """A possible single-site edit, never a selective preparative operation."""
    if reaction not in {"PCC secondary alcohol oxidation", "Jones secondary alcohol oxidation"}:
        return False
    if (len(Chem.GetMolFrags(mol)) != 1 or mol.GetRingInfo().NumRings() or mol.GetStereoGroups()
            or any(a.GetAtomicNum() not in (6, 8) or a.GetFormalCharge() or a.GetNumRadicalElectrons()
                   or a.GetAtomMapNum() or a.GetIsotope() for a in mol.GetAtoms())
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds())
            or sum(a.GetAtomicNum() == 8 for a in mol.GetAtoms()) != 2):
        return False
    return (mol.HasSubstructMatch(Chem.MolFromSmarts("[CH2;X4][OH].[CH;X4][OH]"))
            and not any(mol.HasSubstructMatch(Chem.MolFromSmarts(pattern))
                        for group, pattern in _input_restrictions(reaction, 0).items()
                        if not group.startswith("competing primary alcohol")))


def _reaction_outcomes(name, reaction, second=None, *, max_outcomes=1000, major_only=False,
                       explain=False, bulky_base=False, enumerate_faces=False, apply_anti=True,
                       single_event_profile=False):
    limit = _syn_size(max_outcomes, "max_outcomes", 1)
    reaction = _SYNTHESIS_ALIASES.get(reaction, reaction)
    if bulky_base and reaction not in {"dehydrohalogenation", "sulfonate elimination"}:
        raise ValueError("bulky_base requires a halide or sulfonate elimination.")
    a = molecule(name)
    mols = (a,) if second is None else (a, molecule(second))
    if second is None and reaction not in synthesis_library and reaction in coupling_library:
        raise ValueError(
            f"{reaction!r} needs two reactant inputs; use coupling() "
            "or give the second reactant to reaction_outcomes()."
        )
    library = synthesis_library if second is None else coupling_library
    if second is None and reaction not in library and reaction in protection_library:
        library = protection_library
    rxn = _syn_reaction(reaction, library, len(mols))
    traces = {} if explain else None
    blocked = any(not _input_allowed(m, reaction, slot) for slot, m in enumerate(mols))
    conditional = blocked and single_event_profile and second is None and _mixed_diol_event(a, reaction)
    conditional = conditional or (blocked and _benzyl503._conditional(reaction, mols))
    if conditional:
        blocked = False
    if blocked or (reaction in (_LACTAM, *_HANTZSCH) and any(len(Chem.GetMolFrags(m)) != 1 for m in mols)):
        grouped, scores, invalid, capped = {}, {}, 0, False
    else:
        grouped, scores, invalid, capped = _syn_groups_scored(
            rxn, mols, limit, reaction_name=reaction, traces=traces, enumerate_faces=enumerate_faces,
            apply_anti=apply_anti, single_event_profile=single_event_profile
        )
    original = tuple(sorted(_syn_key(m) for m in mols))
    grouped.pop(original, None)
    scores.pop(original, None)
    if bulky_base:
        scores = {key: -value for key, value in scores.items()}

    if reaction in {"internal alkyne hydrobromination", "alcohol dehydration"} and (capped or invalid):
        scores = {}
    ranked_keys, major_keys, _, ranked_details = _rank_outcomes(
        reaction, grouped, scores, major_only=major_only
    )
    if reaction == "Claisen rearrangement":
        for row in ranked_details:
            product = grouped[row["products"]][0]
            row["geometry_options"] = tuple(_syn_key(m) for m in _alkene_geometries(product, (4, 5)))
            if tendency := _claisen_tendency(product):
                row["claisen_tendency"] = tendency
    if reaction in _ZAITSEV_REACTIONS:
        for row in ranked_details:
            product = grouped[row["products"]][0]
            if product.HasProp("_dehydrationWitness"):
                row["geometry_options"] = ()
                row["replay_only"] = True
            elif product.HasProp("_antiAssigned"):
                row["geometry_options"] = ()
            elif product.HasProp("_eliminationGeometry"):
                row["elimination_geometry"] = product.GetProp("_eliminationGeometry")
                row["geometry_options"] = ()
            else:
                row["geometry_options"] = tuple(_syn_key(m) for m in _alkene_geometries(product, (1, 2)))
    if reaction == "aldol addition":
        for row in ranked_details:
            row["aldol_relative"] = _aldol_relationship(grouped[row["products"]][0])
    if reaction == "aldol dehydration":
        for row in ranked_details:
            product = grouped[row["products"]][0]
            if product.HasProp("_aldolGeometry"):
                row["aldol_geometry"] = product.GetProp("_aldolGeometry")
    if reaction in _KETONE_REDUCTIONS:
        for row in ranked_details:
            product = grouped[row["products"]][0]
            if product.HasProp("_hydrideFace"):
                row["hydride_face"] = product.GetProp("_hydrideFace")
    if reaction in {"Wittig reaction", "Wittig ethylidenation"}:
        for row in ranked_details:
            for product in grouped[row["products"]]:
                if product.HasProp("_wittigGeometry"):
                    row["wittig_geometry"] = product.GetProp("_wittigGeometry")
                    if product.HasProp("_wittigTendency"):
                        row["wittig_tendency"] = product.GetProp("_wittigTendency")
    report = {
        "reaction": reaction,
        "outcomes": ranked_keys,
        "major_outcomes": major_keys,
        "ranked_outcomes": ranked_details,
        "selectivity": (
            "Hofmann tendency: a bulky base can remove the more accessible beta H."
            if bulky_base
            else reaction_selectivity_notes.get(reaction, "")
        ),
        "stereochemistry": reaction_stereochemistry.get(reaction, ""),
        "blocked": blocked,
        "invalid_outcomes": invalid,
        "hit_match_cap": capped,
    }
    if reaction in ("Friedel-Crafts acylation", "Friedel-Crafts acetylation"):
        from ._aromatic_preference import _five_ring_sites
        if any(_five_ring_sites(a)):
            report["selectivity"] = (
                "Six-membered ring directors alone cannot rank competing five-membered "
                "heteroaromatic sites. Check Lewis acid coordination and ring sensitivity.")
    if reaction == "aromatic bromination":
        from ._aromatic_preference import _five_ring_bromination
        if _five_ring_bromination(a) is not None:
            report["selectivity"] = (
                "For neutral ring monobromination, amino donation favors aminopyrazole C4; "
                "simple pyrroles, furans and thiophenes favor alpha attack. "
                "Coordination and further bromination are not modeled."
                if major_keys else
                "Six-membered ring directing effects alone cannot rank competing five-membered "
                "heteroaromatic sites. No overall preference assigned.")
    if reaction == "internal alkyne hydrobromination" and major_keys:
        report["stereochemistry"] = (
            "Course tendency for one equivalent of HBr: incoming H and Br are usually opposite. "
            "Br outranks carbon and carbon outranks H, giving Z. E remains possible. "
            "This does not choose a regioisomer.")
    if reaction == "alcohol dehydration" and any(r.get("replay_only") for r in ranked_details):
        report["product_outcomes"] = [r["products"] for r in ranked_details if not r.get("replay_only")]
        report["major_outcomes"] = [k for k in major_keys if k in report["product_outcomes"]]
        report["stereochemistry"] = (
            "E and Z are possible direct dehydration products. Substitution scores compare alkene "
            "positions, not geometry. An unspecified drawing is for replay only. Rearrangement "
            "and double-bond migration can compete.")
    if reaction in ("Diels-Alder", *_CONDENSATIONS, "enolate alkylation") or (reaction in _NEW_CENTERS and enumerate_faces):
        witness = "_daWitness" if reaction == "Diels-Alder" else "_localWitness"
        for row in ranked_details:
            row["replay_only"] = not capped and not invalid and bool(
                any(p.HasProp(witness) for p in grouped[row["products"]]))
        report["product_outcomes"] = [r["products"] for r in ranked_details if not r["replay_only"]]
        if reaction in _CONDENSATIONS:
            report["stereochemistry"] = "E and Z are possible; the unspecified drawing is for replay only."
        if reaction == "enolate alkylation" and any(r["replay_only"] for r in ranked_details):
            report["major_outcomes"] = [k for k in major_keys if k in report["product_outcomes"]]
            report["stereochemistry"] = ("Both faces of the planar enolate are candidates. "
                                         "Site preference does not establish facial selectivity.")
        if reaction in _NEW_CENTERS and any(r["replay_only"] for r in ranked_details):
            report["stereochemistry"] = "Both configurations are possible at the new center. No preference assigned."
    if reaction in {"Wittig reaction", "Wittig ethylidenation"} | _KETONE_REDUCTIONS:
        for row in ranked_details:
            row["replay_only"] = not capped and not invalid and (
                row.get("wittig_geometry") == "unspecified" or row.get("hydride_face") == "unspecified"
            )
        report["product_outcomes"] = [r["products"] for r in ranked_details if not r["replay_only"]]
        if any(r.get("replay_only") and "wittig_geometry" in r for r in ranked_details):
            report["stereochemistry"] = (
                "E and Z describe the new double bond. The drawing without geometry is for "
                "route matching, not a third isomer."
            )
    if reaction in {"reductive ozonolysis", "dihydroxylation"} and any(
            atom.HasProp("old_mapno") and atom.GetIntProp("old_mapno") == 4
            for group in grouped.values() for product in group for atom in product.GetAtoms()):
        report["selectivity"] = (
            "Completed ozonolysis cleaves both double bonds. Both fragments form together."
            if reaction == "reductive ozonolysis" else
            "Compare single-site addition and excess oxidant. The tetrol requires syn addition at both sites; "
            "neither face nor extent is ranked.")
    if not blocked and (scope := _template_scope(reaction, mols, bool(grouped))):
        report["template_scope"] = scope
    if any(grouped[row["products"]][0].HasProp("_antiAssigned") for row in ranked_details):
        report["stereochemistry"] = (
            "Specified acyclic E2 geometry follows anti alignment of the single beta H "
            "and leaving group, not a general preference for E over Z."
        )
    if any("elimination_geometry" in r for r in ranked_details):
        report["stereochemistry"] = (
            "The acyclic diaryl elimination allows E and Z. No geometry preference is assigned."
        )
    if any("hydride_face" in r for r in ranked_details):
        report["stereochemistry"] = (
            "Re and Si denote possible hydride approaches, not a preference. "
            "The unspecified drawing is for connectivity replay, not a third alcohol."
        )
    if explain:
        report["candidate_count"] = len(grouped)
        if conditional:
            report["conditional_site"] = True
        report["blocked_reasons"] = []
        if blocked:
            for i, mol in enumerate(mols, start=1):
                for group, smarts in _input_restrictions(reaction, i - 1).items():
                    pattern = Chem.MolFromSmarts(smarts)
                    if pattern is not None and mol.HasSubstructMatch(pattern):
                        report["blocked_reasons"].append(f"Input {i} contains {group}.")
        for row in ranked_details:
            row["why"] = _syn_describe_candidate(
                mols,
                reaction,
                row,
                traces.get(row["products"], {"available": False}),
                len(grouped),
                capped,
            )
    return report


def _record_trace(traces, key, candidate, preferred):
    """Keep the original score winner and never mix origins across coproducts."""
    if key not in traces:
        traces[key] = candidate
        return
    previous = traces[key]
    winner, other = (candidate, previous) if preferred else (previous, candidate)
    if preferred:
        traces[key] = winner
        if "alternative_product_origins" in previous:
            winner["alternative_product_origins"] = [
                refs for refs in previous["alternative_product_origins"]
                if refs != winner.get("product_origins")
            ]
    refs = other.get("product_origins")
    if refs is not None and refs != winner.get("product_origins"):
        alternatives = winner.setdefault("alternative_product_origins", [])
        if refs not in alternatives:
            alternatives.append(refs)


def _syn_outcome_trace(mols, products):
    """Compare input and output graphs through RDKit's atom provenance."""
    labels, before, after, prior_atoms, product_atoms, template_sites = {}, {}, {}, {}, {}, {}

    def atom_data(atom):
        return atom.GetSymbol(), atom.GetFormalCharge(), atom.GetTotalNumHs(includeNeighbors=False)

    for input_idx, mol in enumerate(mols):
        for atom in mol.GetAtoms():
            key = (0, input_idx, atom.GetIdx())
            labels[key] = f"{atom.GetSymbol()}[{atom.GetIdx()}] in input {input_idx + 1}"
            prior_atoms[key] = atom_data(atom)
        for bond in mol.GetBonds():
            ends = tuple(
                sorted((0, input_idx, i) for i in (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
            )
            before[ends] = str(bond.GetBondType()).lower()

    lineage = []
    for product_idx, mol in enumerate(products):
        refs = {}
        for atom in mol.GetAtoms():
            i = atom.GetIdx()
            if atom.HasProp("react_atom_idx"):
                if atom.HasProp("react_idx"):
                    input_idx = atom.GetIntProp("react_idx")
                elif len(mols) == 1:
                    input_idx = 0
                else:
                    return {"available": False}
                key = (0, input_idx, atom.GetIntProp("react_atom_idx"))
                if key not in prior_atoms or key in product_atoms:
                    return {"available": False}
                if atom.HasProp("old_mapno"):
                    template_sites[atom.GetIntProp("old_mapno")] = (input_idx, key[2])
            else:
                key = (1, product_idx, i)
                labels[key] = f"new {atom.GetSymbol()} #{i + 1} in product {product_idx + 1}"
            refs[i] = key
            product_atoms[key] = atom_data(atom)
        # Atom indices change when canonical SMILES is read back at the next step.
        Chem.MolToSmiles(mol, isomericSmiles=True)
        order = json.loads(mol.GetProp("_smilesAtomOutputOrder"))
        lineage.append([refs[i][1:] if refs[i][0] == 0 else None for i in order])
        for bond in mol.GetBonds():
            ends = tuple(sorted((refs[bond.GetBeginAtomIdx()], refs[bond.GetEndAtomIdx()])))
            after[ends] = str(bond.GetBondType()).lower()

    formed, broken, changed, atom_changes = [], [], [], []
    highlights = [set() for _ in mols]

    def flag(*refs):
        for kind, slot, index in refs:
            if kind == 0:
                highlights[slot].add(index)

    for bond in sorted(before.keys() | after.keys()):
        old, new = before.get(bond), after.get(bond)
        if old == new or (new is None and all(k not in product_atoms for k in bond)):
            continue  # don't describe internal bonds of an omitted fragment as broken
        row = {"atoms": tuple(labels[k] for k in bond), "before": old, "after": new}
        (formed if old is None else broken if new is None else changed).append(row)
        flag(*bond)
    for key in sorted(prior_atoms.keys() & product_atoms.keys()):
        old, new = prior_atoms[key], product_atoms[key]
        for idx, prop in enumerate(("element", "formal charge", "attached H count")):
            if old[idx] != new[idx]:
                atom_changes.append(
                    {"atom": labels[key], "property": prop, "before": old[idx], "after": new[idx]}
                )
                flag(key)
    return {
        "available": True,
        "formed_bonds": formed,
        "broken_bonds": broken,
        "changed_bonds": changed,
        "atom_changes": atom_changes,
        "new_atoms": [labels[k] for k in sorted(product_atoms.keys() - prior_atoms.keys())],
        "omitted_atoms": [labels[k] for k in sorted(prior_atoms.keys() - product_atoms.keys())],
        "input_atom_highlights": [sorted(indices) for indices in highlights],
        "template_sites": template_sites,
        "product_origins": lineage,
    }


def _syn_describe_candidate(mols, reaction, row, trace, number_of_candidates, capped):
    """Explain a template match separately from its selectivity and stereo claims."""
    if row["label"] == "unranked":
        if capped:
            ranking = "Not ranked among the returned matches; the match limit may hide other candidates."
        elif number_of_candidates == 1:
            ranking = "Only one changed product set was returned. That is a template match, not a prediction that it dominates."
        else:
            ranking = "The model does not distinguish a major product among these matches."
    else:
        ranking = f"Predicted {row['label']} among the returned matches (heuristic score {row['score']:g}, not yield or probability)."
        if capped:
            ranking += " The match limit may hide other candidates."
    site_explanation = ""
    if trace.get("available"):
        sites = trace["template_sites"]
        if reaction in {"enolate alkylation", "ketone alpha methylation", "Michael addition"} and row["label"] != "unranked":
            from ._enolate_routes import _activated_site
            center = _activated_site(mols[0])
            event = "Conjugate addition" if reaction == "Michael addition" else "Alkylation"
            site_explanation = (
                f"{event} at C[{sites[1][1]}]. Removing H from C[{center}] gives an enolate "
                "stabilized by both carbonyls. This comparison assumes ordinary single deprotonation "
                "and carbon attack; it does not rank faces or exclude oxygen attack.")
        relevant = reaction in _MARKOVNIKOV_REACTIONS | _LESS_SUBSTITUTED | {
            "epoxide methyl opening",
            "epoxide bromide opening",
            "epoxide methanol opening",
            "epoxide reduction",
            "alkene hydration",
            "alkene hydrohalogenation",
        }
        if relevant and 1 in sites and 2 in sites:
            i, j = sites[1][1], sites[2][1]
            a, b = [
                sum(n.GetAtomicNum() == 6 for n in mols[0].GetAtomWithIdx(k).GetNeighbors())
                for k in (i, j)
            ]
            if reaction.startswith("epoxide "):
                step = f"The template opens the epoxide at C[{i}] in input 1."
            else:
                step = f"The template attaches the new group to C[{i}] in input 1."
            site_explanation = (
                f"{step} That carbon has {a} carbon neighbor(s); the other site, C[{j}], has {b}."
            )
            if a == b == 2 and _benzylic_preference(mols[0], reaction, i, j):
                site_explanation += " Resonance favors capture at the benzylic carbon despite equal substitution."
    if alternatives := trace.get("alternative_product_origins"):
        site_explanation = (site_explanation + f" {len(alternatives)} additional atom-origin "
                            "assignment(s) give this same product set. The displayed edits "
                            "describe one match; symmetry can give equivalent assignments.").strip()
    stereo_outputs = []
    for smiles in row["products"]:
        product = Chem.MolFromSmiles(smiles)
        stereo_names = {
            Chem.BondStereo.STEREOE: "E",
            Chem.BondStereo.STEREOZ: "Z",
            Chem.BondStereo.STEREOCIS: "cis",
            Chem.BondStereo.STEREOTRANS: "trans",
        }
        double_bonds = [
            f"{stereo_names[b.GetStereo()]} at atoms {b.GetBeginAtomIdx()}–{b.GetEndAtomIdx()}"
            for b in product.GetBonds()
            if b.GetStereo() in stereo_names
        ]
        tetrahedral = Chem.FindMolChiralCenters(
            product, includeUnassigned=True, useLegacyImplementation=False
        )
        if tetrahedral or double_bonds:
            labels = [
                f"{code} at atom {idx}" if code != "?" else f"unspecified at atom {idx}"
                for idx, code in tetrahedral
            ]
            stereo_outputs.append(
                {"product": smiles, "tetrahedral": labels, "double_bonds": double_bonds}
            )
    return {
        "changes": trace,
        "ranking": ranking,
        "site_explanation": site_explanation,
        "encoded_stereochemistry": stereo_outputs,
    }


def explain_product(
    name,
    reaction,
    second=None,
    *,
    product=None,
    major_only=False,
    show=True,
    max_display=3,
    max_outcomes=1000,
    return_details=False,
    bulky_base=False,
    enumerate_faces=False,
):
    """Show why a named template returns its products. Optionally select one by SMILES.

    For a coupling, pass the other reactant as 'second' in template order.
    Set return_details=True for the data without printing or drawing. Atom numbers
    in the explanation are zero-based; input slots are one-based. This explains
    the model, not a complete mechanism, experimental feasibility, or yield.
    """
    shown = _syn_size(max_display, "max_display", 1)
    mols = (molecule(name),) if second is None else (molecule(name), molecule(second))
    report = reaction_outcomes(
        mols[0],
        _SYNTHESIS_ALIASES.get(reaction, reaction),
        second=mols[1] if len(mols) == 2 else None,
        explain=True,
        max_outcomes=max_outcomes,
        major_only=major_only if product is None else False,
        bulky_base=bulky_base,
        enumerate_faces=enumerate_faces,
    )
    report["requested_reaction"] = reaction
    report["requested_product"] = None if product is None else _syn_key(molecule(product))
    if product is not None:
        wanted = report["requested_product"]
        report["ranked_outcomes"] = [
            row for row in report["ranked_outcomes"] if wanted in row["products"]
        ]
        report["outcomes"] = [row["products"] for row in report["ranked_outcomes"]]
        report["major_outcomes"] = [group for group in report["major_outcomes"] if wanted in group]
        if "product_outcomes" in report:
            report["product_outcomes"] = [group for group in report["product_outcomes"] if wanted in group]
    if return_details:
        return report

    _display_explanation(report, mols, shown, show)


def _display_explanation(report, mols, shown, show):
    print(report["reaction"])
    if not report["ranked_outcomes"]:
        if report["blocked_reasons"]:
            for reason in report["blocked_reasons"]:
                print("Blocked:", reason)
        elif report["requested_product"] is not None and report["candidate_count"]:
            print("The requested product is not among the returned matches (including stereochemistry).")
        else:
            print("No valid changed product matched this template. For couplings, check input order.")
        if report["hit_match_cap"]:
            print("The match limit was reached.")
        return

    for row in report["ranked_outcomes"][:shown]:
        why, group = row["why"], row["products"]
        trace = why["changes"]
        print("\nReplay only:" if row.get("replay_only") else "\nProduct set:", " + ".join(group))
        if row.get("replay_only"):
            print("This representation supports replay. It is not an additional ranked product.")
        else:
            print(why["ranking"])
        if row.get("aldol_relative"):
            print("Alpha substituent and beta OH:", row["aldol_relative"])
        if row.get("aldol_geometry"):
            print("New alkene geometry:", row["aldol_geometry"])
        if report["selectivity"]:
            print("Selectivity rule:", report["selectivity"])
        if why["site_explanation"]:
            print(why["site_explanation"])
        if trace.get("available"):
            for field, term in (
                ("formed_bonds", "Formed"),
                ("broken_bonds", "Removed from shown products"),
                ("changed_bonds", "Changed bond order"),
            ):
                for change in trace[field]:
                    print(
                        f"  {term}: {' to '.join(change['atoms'])} ({change['before'] or 'no bond'} → {change['after'] or 'no bond'})"
                    )
            if trace["omitted_atoms"]:
                print("  Input atoms not shown in the product set:", ", ".join(trace["omitted_atoms"]))
            for change in trace["atom_changes"]:
                print(f"  {change['atom']}: {change['property']} {change['before']} → {change['after']}")
            if not any(
                trace[k] for k in ("formed_bonds", "broken_bonds", "changed_bonds", "atom_changes")
            ):
                print(
                    "  No tracked bond or charge/H count changes; inspect the product stereochemistry."
                )
        else:
            print("  This match did not retain enough atom provenance to identify a specific site.")
        if report["stereochemistry"]:
            print("Stereochemistry note for the reaction:", report["stereochemistry"])
        for stereo in why["encoded_stereochemistry"]:
            if stereo["tetrahedral"]:
                print("  Product stereocenters:", stereo["product"], ", ".join(stereo["tetrahedral"]))
            if stereo["double_bonds"]:
                print(
                    "  Product double-bond geometry:",
                    stereo["product"],
                    ", ".join(stereo["double_bonds"]),
                )
        if show:
            products = [Chem.MolFromSmiles(smiles) for smiles in group]
            images = [Chem.Mol(mol) for mol in mols] + products
            highlight = trace.get("input_atom_highlights", [[] for _ in mols]) + [[] for _ in products]
            drawing = Draw.MolsToGridImage(
                images,
                legends=[f"Input {i+1}" for i in range(len(mols))] + list(group),
                highlightAtomLists=highlight,
                molsPerRow=3,
                subImgSize=(260, 210),
            )
            display(drawing)
    if len(report["ranked_outcomes"]) > shown:
        print(
            f"Showing {shown} of {len(report['ranked_outcomes'])} product sets; increase max_display to show more."
        )
    print("These are template results, not a full mechanism or a prediction of experimental yield.")


def _syn_image(reactants, outcome_data, *, labels=None):
    structures = list(reactants)
    legends = [
        "Reactant" if len(reactants) == 1 else f"Reactant {i}" for i in range(1, len(reactants) + 1)
    ]
    for i, group in enumerate(outcome_data, 1):
        tag = f" ({labels[i - 1]})" if labels and labels[i - 1] else ""
        for j, smiles in enumerate(group, 1):
            structures.append(Chem.MolFromSmiles(smiles))
            legends.append(f"Outcome {i}{tag}, product {j}" if len(group) > 1 else f"Outcome {i}{tag}")
    return Draw.MolsToGridImage(structures, legends=legends, molsPerRow=3, subImgSize=(300, 270))


def _outcome_labels(report, limit):
    return ["Replay only" if row.get("replay_only") else row["label"]
            for row in report["ranked_outcomes"][:limit]]


def _syn_explain(reactants, report, *, show_limit=True):
    if not isinstance(reactants, (list, tuple)):
        reactants = [reactants]
    if report["blocked"]:
        for slot, m in enumerate(reactants):
            _input_allowed(molecule(m), report["reaction"], slot, verbose=True)
    elif not report["outcomes"]:
        print("No valid changed products matched this template.")
    if report.get("template_scope"):
        print(report["template_scope"])
    if report["outcomes"] and report.get("ranked_outcomes") and not report["major_outcomes"]:
        print("Products are unranked: no major product predicted.")
    if report.get("selectivity") and report["outcomes"]:
        print("Selectivity:", report["selectivity"])
    if report.get("stereochemistry") and report["outcomes"]:
        print("Stereochemistry:", report["stereochemistry"])
    if report["invalid_outcomes"]:
        print(f"Discarded {report['invalid_outcomes']} invalid product set(s).")
    if show_limit and report["hit_match_cap"]:
        print("Reached the match cap; additional outcomes may exist.")


def synthesis(
    name, reaction, *, return_details=False, max_outcomes=1000, max_display=12, major_only=False
):
    """Apply a single-reactant template; keep co-products grouped."""
    shown = _syn_size(max_display, "max_display", 1)
    reactant = molecule(name)
    report = reaction_outcomes(reactant, reaction, max_outcomes=max_outcomes, major_only=major_only)
    if return_details:
        return report
    _syn_explain([reactant], report)
    outcomes = report["outcomes"]
    if len(outcomes) > shown:
        print(f"Showing {shown} of {len(outcomes)} outcomes. Use return_details=True for the list.")
    if outcomes:
        labels = _outcome_labels(report, shown)
        return _syn_image([reactant], outcomes[:shown], labels=labels)


def coupling(
    name1, name2, reaction, *, return_details=False, max_outcomes=1000, max_display=12, major_only=False
):
    """Apply a two-reactant template; preserve input order and product groups."""
    shown = _syn_size(max_display, "max_display", 1)
    first, second = molecule(name1), molecule(name2)
    report = reaction_outcomes(
        first, reaction, second=second, max_outcomes=max_outcomes, major_only=major_only
    )
    if return_details:
        return report
    _syn_explain([first, second], report)
    outcomes = report["outcomes"]
    if len(outcomes) > shown:
        print(f"Showing {shown} of {len(outcomes)} outcomes. Use return_details=True for the list.")
    if not outcomes:
        if not report["blocked"]:
            print("For an ordered template, check which reactant belongs in each slot.")
    else:
        labels = _outcome_labels(report, shown)
        return _syn_image([first, second], outcomes[:shown], labels=labels)


def _parse_multistep_item(item):
    """Normalize a multistep_synthesis step to (reaction_name, second_reactant_or_None)."""
    if isinstance(item, str):
        return item, None
    if isinstance(item, Mapping):
        if "reaction" not in item:
            raise ValueError("Mapping step must include a 'reaction' key.")
        return item["reaction"], item.get("second")
    if isinstance(item, (tuple, list)) and len(item) == 2:
        return item[0], item[1]
    raise ValueError(
        "Each step must be a reaction name string, a (reaction, second_reactant) pair, "
        "or {'reaction': ..., 'second': ...}."
    )


def multistep_synthesis(
    name,
    reactions,
    *,
    select=None,
    return_details=False,
    major_only=False,
    auto_major=False,
    max_outcomes=1000,
):
    """Apply steps in order. Supports couplings via (reaction, second_reactant) pairs.

    If a step branches, select a product explicitly with select={1: 'CCCCO'}, or pass
    auto_major=True / major_only=True when a unique predicted major product exists.
    """
    selection = {} if select is None else select
    if not isinstance(selection, Mapping):
        raise ValueError("select must be a dict such as {1: 'CCCCO'}.")
    if isinstance(reactions, str):
        raise ValueError("Pass a list of reaction steps, not a single string.")
    sequence = [_parse_multistep_item(item) for item in reactions]
    for step in selection:
        _syn_size(step, "Selection step", 1)
        if step > len(sequence):
            raise ValueError(f"Selection step {step} does not exist.")
    current = molecule(name)
    structures = [current]
    labels = ["Starting material"]
    steps = []
    status = "complete"
    for step, (reaction, second) in enumerate(sequence, 1):
        second_mol = None if second is None else molecule(second)
        if second_mol is None:
            report = reaction_outcomes(
                current, reaction, major_only=major_only, max_outcomes=max_outcomes
            )
            step_inputs = [current]
        else:
            report = reaction_outcomes(
                current, reaction, second=second_mol, major_only=major_only, max_outcomes=max_outcomes
            )
            step_inputs = [current, second_mol]
            if not report["outcomes"] and not report["blocked"]:
                alt_report = reaction_outcomes(
                    second_mol,
                    reaction,
                    second=current,
                    major_only=major_only,
                    max_outcomes=max_outcomes,
                )
                if alt_report["outcomes"] or alt_report["blocked"]:
                    report = alt_report
                    step_inputs = [second_mol, current]
        _syn_explain(step_inputs, report)
        previous = _syn_key(current)
        excluded = {previous} | ({_syn_key(second_mol)} if second_mol is not None else set())
        choices = sorted({smi for group in report["outcomes"] for smi in group if smi not in excluded})
        if not choices:
            choices = sorted({smi for group in report["outcomes"] for smi in group if smi != previous})
        chosen = None
        if report["blocked"]:
            status = "blocked"
        elif not choices:
            status = "no_match"
            print(f"Step {step} stopped: {reaction}.")
        elif step in selection:
            chosen = _syn_key(molecule(selection[step]))
            if chosen not in choices:
                raise ValueError(
                    f"Step {step}: selected product {chosen!r} is not available. "
                    f"Choose one of {choices}."
                )
        elif len(choices) == 1 and not report["hit_match_cap"]:
            chosen = choices[0]
        elif auto_major and len(report["major_outcomes"]) == 1 and not report["hit_match_cap"]:
            major_group = [smi for smi in report["major_outcomes"][0] if smi not in excluded]
            if len(major_group) == 1:
                chosen = major_group[0]
        if chosen is None and status == "complete":
            status = "select_product"
            choice_labels = {
                smi: row["label"]
                for row in report["ranked_outcomes"]
                for smi in row["products"]
                if smi in choices
            }
            formatted = [f"{smi} [{choice_labels.get(smi, 'unranked')}]" for smi in choices]
            print(
                f"Step {step} ({reaction}) has multiple or incomplete candidates: {', '.join(formatted)}."
            )
            print(f"Rerun with select={{{step}: 'product SMILES'}} to choose what to carry forward.")
        step_label = reaction if second is None else f"{reaction} (+ {_mol_label(second)})"
        steps.append(
            {
                "step": step,
                "reactant": previous,
                "second": None if second_mol is None else _syn_key(second_mol),
                "candidates": choices,
                "selected": chosen,
                **report,
            }
        )
        if chosen is None:
            break
        current = Chem.MolFromSmiles(chosen)
        structures.append(current)
        labels.append(f"Step {step}: {step_label}")
    if return_details:
        return {"status": status, "steps": steps, "final_smiles": _syn_key(current)}
    return Draw.MolsToGridImage(structures, legends=labels, molsPerRow=3, subImgSize=(350, 280))


def _syn_template_set(reactions, *, allow_couplings=False, exclude=None):
    requested = reactions is not None
    if not requested:
        names = list(synthesis_library) + (list(coupling_library) if allow_couplings else [])
    else:
        raw_names = [reactions] if isinstance(reactions, str) else list(reactions)
        names = [_SYNTHESIS_ALIASES.get(n, n) for n in raw_names]
    excluded = set()
    if exclude is not None:
        raw_excl = [exclude] if isinstance(exclude, str) else list(exclude)
        excluded = {_SYNTHESIS_ALIASES.get(n, n) for n in raw_excl}

    single_templates = {}
    coupling_templates = {}
    skipped = []
    for name in dict.fromkeys(names):
        if name in excluded:
            continue
        if name in synthesis_library:
            try:
                single_templates[name] = _syn_reaction(name, synthesis_library, 1)
            except ValueError:
                if requested:
                    raise
                skipped.append(name)
        elif name in coupling_library:
            if allow_couplings:
                try:
                    coupling_templates[name] = _syn_reaction(name, coupling_library, 2)
                except ValueError:
                    if requested:
                        raise
                    skipped.append(name)
            elif requested:
                raise ValueError(
                    f"{name!r} requires two reactant inputs; use coupling() or pass reagents=[...]."
                )
            else:
                skipped.append(name)
        else:
            raise ValueError(f"Unknown reaction {name!r}. Run list_reactions() for available names.")
    return single_templates, coupling_templates, skipped


def _is_minor_byproduct(after, outcome, products, target):
    """Return True if 'after' is a small cleaved leaving group alongside a larger fragment."""
    if len(outcome) <= 1 or after == target:
        return False
    sizes = {smi: prod.GetNumHeavyAtoms() for smi, prod in zip(outcome, products)}
    max_heavy = max(sizes.values())
    return sizes[after] <= 3 and max_heavy >= 4 and sizes[after] < max_heavy


def _syn_graph(
    start,
    *,
    collect=False,
    depth,
    max_nodes,
    reactions,
    target=None,
    max_matches=100,
    major_only=False,
    expand_byproducts=False,
    reagents=None,
    exclude=None,
):
    """Bounded breadth-first search over structural reaction templates."""
    nx = _require_module("networkx", "%pip install networkx")

    depth = _syn_size(depth, "Maximum depth", 0)
    max_nodes = _syn_size(max_nodes, "max_nodes", 1)
    max_matches = _syn_size(max_matches, "max_matches", 1)

    reagent_mols = []
    if reagents is not None:
        if isinstance(reagents, str):
            reagents = [reagents]
        for r in reagents:
            rmol = molecule(r)
            reagent_mols.append((rmol, _syn_key(rmol)))

    single_templates, coupling_templates, skipped = _syn_template_set(
        reactions, allow_couplings=bool(reagent_mols), exclude=exclude
    )
    key_start = _syn_key(start)
    graph = nx.DiGraph(
        start=key_start,
        target=target,
        skipped_templates=skipped,
        hit_node_cap=False,
        capped_matches=0,
        invalid_outcomes=0,
    )
    graph.add_node(key_start, mol=start, level=0)
    if key_start == target:
        return graph

    # Target similarity ordering within each BFS depth level preserves shortest-path
    # optimality while prioritizing promising intermediates when max_nodes is tight.
    fp_gen = target_fp = None
    if target is not None:
        target_mol = Chem.MolFromSmiles(target)
        if target_mol is not None:
            from rdkit import DataStructs
            from rdkit.Chem import rdFingerprintGenerator

            fp_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
            target_fp = fp_gen.GetFingerprint(target_mol)

    def _target_sim(mol):
        if fp_gen is None or target_fp is None:
            return 0.0
        return DataStructs.TanimotoSimilarity(fp_gen.GetFingerprint(mol), target_fp)

    # Never collapse stereoisomers into one graph node. A product may supply
    # more configuration than the question, but never less or the opposite.
    targets = set()
    graph.graph["matched_targets"] = targets

    def plain(mol):
        copy = Chem.Mol(mol)
        Chem.RemoveStereochemistry(copy)
        return _syn_key(copy)

    if target is not None:
        target_plain = plain(target_mol)
    from functools import lru_cache

    @lru_cache(maxsize=8192)
    def matches_goal(s):
        if target is None:
            return False
        if s == target:
            return True
        if not any(mark in s for mark in ("@", "/", "\\")):
            return False
        candidate = Chem.MolFromSmiles(s)
        return plain(candidate) == target_plain and candidate.HasSubstructMatch(
            target_mol, useChirality=True
        )

    frontier = [key_start]

    def _record_outcomes(before, data, name, label_name, grouped, scores, next_frontier):
        ranked_keys, _, outcome_labels, _ = _rank_outcomes(name, grouped, scores, major_only=major_only)
        # Prefer an exact target over extra stereochemical detail from the
        # same step, e.g. a Wittig replay with unspecified alkene geometry.
        ranked_keys.sort(key=lambda k: (target not in k, not any(matches_goal(s) for s in k)))
        for outcome in ranked_keys:
            products = grouped[outcome]
            for after in sorted(outcome, key=lambda x: not matches_goal(x)):
                if after == before:
                    continue
                if (
                    not expand_byproducts
                    and not matches_goal(after)
                    and _is_minor_byproduct(after, outcome, products, target)
                ):
                    continue
                if after not in graph:
                    if len(graph) >= max_nodes - int(
                        target is not None and not targets and not matches_goal(after)
                    ):
                        graph.graph["hit_node_cap"] = True
                        continue
                    product = Chem.MolFromSmiles(after)
                    if product is None:
                        graph.graph["invalid_outcomes"] += 1
                        continue
                    graph.add_node(after, mol=product, level=data["level"] + 1)
                    next_frontier.append(after)
                if not graph.has_edge(before, after):
                    graph.add_edge(before, after, reactions=[], outcomes=[])
                edge = graph[before][after]
                if label_name not in edge["reactions"]:
                    edge["reactions"].append(label_name)
                entry = (label_name, outcome)
                if entry not in edge["outcomes"]:
                    edge["outcomes"].append(entry)
                edge.setdefault("options", {})[entry] = {
                    "choices": len(grouped),
                    "label": outcome_labels[outcome],
                    "reaction": name,
                }
                if matches_goal(after):
                    targets.add(after)
                    if not collect:
                        return True
        return False

    for _ in range(depth):
        if not frontier:
            break
        if target_fp is not None and len(frontier) > 1:
            frontier.sort(key=lambda smi: -_target_sim(graph.nodes[smi]["mol"]))
        next_frontier = []
        for before in frontier:
            if before in targets:
                continue
            data = graph.nodes[before]
            for name, template in single_templates.items():
                if not reaction_allowed(data["mol"], name):
                    continue
                grouped, scores, invalid, capped = _syn_groups_scored(
                    template, [data["mol"]], max_matches, reaction_name=name
                )
                graph.graph["invalid_outcomes"] += invalid
                graph.graph["capped_matches"] += capped
                if _record_outcomes(before, data, name, name, grouped, scores, next_frontier):
                    return graph

            for name, template in coupling_templates.items():
                role_specific = name == "Friedel-Crafts acylation" or name in _benzyl503._STEPS
                if not role_specific and not reaction_allowed(data["mol"], name):
                    continue
                for rmol, rkey in reagent_mols:
                    if not role_specific and not reaction_allowed(rmol, name):
                        continue
                    for pair in ((data["mol"], rmol), (rmol, data["mol"])):
                        if (role_specific and not all(_input_allowed(m, name, i) for i, m in enumerate(pair))
                                and not _benzyl503._conditional(name, pair)):
                            continue
                        grouped, scores, invalid, capped = _syn_groups_scored(
                            template, list(pair), max_matches, reaction_name=name
                        )
                        graph.graph["invalid_outcomes"] += invalid
                        graph.graph["capped_matches"] += capped
                        if _record_outcomes(
                            before, data, name, f"{name} (+ {rkey})", grouped, scores, next_frontier
                        ):
                            return graph
        frontier = next_frontier

    return graph


def _syn_report_limits(graph):
    if graph.graph["hit_node_cap"]:
        print("Reached the node cap; additional routes may exist.")
    if graph.graph["capped_matches"]:
        print(f"Reached the per-template match cap {graph.graph['capped_matches']} time(s).")
    if graph.graph["invalid_outcomes"]:
        print(
            f"Skipped {graph.graph['invalid_outcomes']} invalid product set(s) during structural checks (not failed routes)."
        )
    if graph.graph["skipped_templates"]:
        print("Skipped unsupported templates:", ", ".join(graph.graph["skipped_templates"]))


def reaction_network(
    name,
    depth=2,
    max_nodes=30,
    reactions=None,
    *,
    show=True,
    max_matches=100,
    major_only=False,
    expand_byproducts=False,
    reagents=None,
    exclude=None,
):
    """Build a forward map. Assign the returned NetworkX graph with G = reaction_network(...).
    Depth is the maximum number of steps from the start. max_nodes includes the start.
    Pass reaction names in reactions, and available coupling partners in reagents.
    show=False skips the drawing. The map represents template matches, not lab procedures."""
    graph = _syn_graph(
        molecule(name),
        depth=depth,
        max_nodes=max_nodes,
        reactions=reactions,
        max_matches=max_matches,
        major_only=major_only,
        expand_byproducts=expand_byproducts,
        reagents=reagents,
        exclude=exclude,
    )
    if show:
        draw_reaction_network(graph)
    print(f"Compounds: {graph.number_of_nodes()}; connections: {graph.number_of_edges()}.")
    _syn_report_limits(graph)
    return graph


def synthesis_route_table(graph, path):
    """Pass the graph G returned by reaction_network() and an ordered SMILES path from find_synthesis(). Each row is an option, not necessarily an extra step."""
    return _route_table(graph, path)


def _route_table(graph, path, selected=None):
    pd = _require_module("pandas", "%pip install pandas")
    cond_map = reaction_conditions

    rows = []
    for step, (before, after) in enumerate(zip(path, path[1:]), 1):
        edge = graph[before][after]
        options = ([selected[step - 1]] if selected is not None else
                   edge.get("outcomes") or [(name, (after,)) for name in edge["reactions"]])
        for name, outcome in options:
            others = list(outcome)
            if after in others:
                others.remove(after)
            base_name = name.split(" (+ ", 1)[0]
            cond = cond_map.get(base_name, "")
            rows.append((step, name, before, after, " + ".join(others), cond))
    return pd.DataFrame(
        rows,
        columns=[
            "Step",
            "Reaction",
            "Starting SMILES",
            "Carried-forward SMILES",
            "Other products (SMILES)",
            "Conditions",
        ],
    )


def find_synthesis(G, starting, target, *, show=True):
    """Search G (the graph returned by reaction_network or plan_synthesis) for a shortest route. Return an ordered SMILES list, or None if the target is unreachable."""
    nx = _require_module("networkx", "%pip install networkx")

    start, goal = (_syn_key(molecule(x)) for x in (starting, target))
    if goal == G.graph.get("target") and start in G and G.graph.get("matched_targets"):
        distances = nx.single_source_shortest_path_length(G, start)
        choices = G.graph["matched_targets"].intersection(distances)
        if choices:
            goal = min(choices, key=lambda s: (distances[s], s))
    if start not in G or goal not in G or not nx.has_path(G, start, goal):
        print("No synthesis path in this network.")
        return None
    route = nx.shortest_path(G, start, goal)
    print(f"Number of reaction steps: {len(route) - 1}")
    if show and len(route) > 1:
        display(synthesis_route_table(G, route))
    if show:
        labels = ["Starting material"] + [
            f"Step {i}: " + " / ".join(G[u][v]["reactions"])
            for i, (u, v) in enumerate(zip(route, route[1:]), 1)
        ]
        display(
            Draw.MolsToGridImage(
                [G.nodes[smi]["mol"] for smi in route],
                legends=labels,
                molsPerRow=3,
                subImgSize=(350, 250),
            )
        )
    return route


def all_synthesis_paths(G, starting, target, max_steps=5, max_paths=10):
    """Search G (the graph returned by reaction_network or plan_synthesis) for distinct molecule paths. Limit their length with max_steps and number with max_paths."""
    nx = _require_module("networkx", "%pip install networkx")

    steps = _syn_size(max_steps, "max_steps", 0)
    count = _syn_size(max_paths, "max_paths", 1)
    start, end = (_syn_key(molecule(x)) for x in (starting, target))
    goals = G.graph.get("matched_targets") if end == G.graph.get("target") else None
    ends = sorted(z for z in (goals or {end}) if start in G and z in G and nx.has_path(G, start, z))
    if not ends:
        print("No synthesis path in this network.")
        return []
    paths = []
    from heapq import merge

    candidates = merge(*(nx.shortest_simple_paths(G, start, z) for z in ends), key=len)
    for path in islice(candidates, count + 1):
        if len(path) - 1 > steps:
            break
        paths.append(path)
    print(f"Number of displayed pathways: {min(len(paths), count)}")
    if len(paths) > count:
        print("More paths exist within the step limit.")
    for i, path in enumerate(paths[:count], 1):
        print(f"Pathway {i}: {len(path) - 1} step(s)")
        if len(path) > 1:
            display(synthesis_route_table(G, path))
    return paths[:count]


def plan_synthesis(
    starting,
    target,
    max_steps=6,
    max_nodes=2000,
    reactions=None,
    *,
    strategy="shortest",
    top_n=1,
    show=True,
    max_matches=100,
    major_only=False,
    expand_byproducts=False,
    reagents=None,
    exclude=None,
):
    """Assign G = plan_synthesis(...) to store the goal-directed network. G.graph['path'] is its best route or None.
    G.graph['routes'] lists up to top_n reaction-specific options. Choose shortest,
    balanced, selective, stereospecific, no_protection or teaching. Each step costs
    one plus the penalties in _weights. Ranking is heuristic, not a yield estimate."""
    from .routes import _rank_routes, _weights

    top_n = _syn_size(top_n, "top_n", 1)
    if strategy not in _weights:
        raise ValueError(list(_weights))
    initial = molecule(starting)
    goal = _syn_key(molecule(target))
    graph = _syn_graph(
        initial,
        depth=max_steps,
        collect=top_n > 1 or strategy != "shortest",
        max_nodes=max_nodes,
        reactions=reactions,
        target=goal,
        max_matches=max_matches,
        major_only=major_only,
        expand_byproducts=expand_byproducts,
        reagents=reagents,
        exclude=exclude,
    )
    routes = _rank_routes(graph, strategy, top_n, max_steps)
    outcomes = [route.pop("outcomes") for route in routes]
    graph.graph.update(routes=routes, path=routes[0]["path"] if routes else None, strategy=strategy)
    bounded = any(graph.graph[k] for k in ("hit_node_cap", "capped_matches", "route_cap"))
    graph.graph["status"] = (
        ("found_partial" if bounded else "found")
        if routes
        else ("limit_reached" if bounded else "not_found")
    )
    graph.graph["depth_reached"] = max(data["level"] for _, data in graph.nodes(data=True))
    print(
        f"Structures: {len(graph)} / {max_nodes} · deepest level: {graph.graph['depth_reached']} / {max_steps} · routes returned: {len(routes)}"
    )
    if routes and routes[0]["path"][-1] != goal:
        print(
            "The product specifies stereochemistry left open by the target. Inspect the isomer at the end of the path."
        )
    if show and routes:
        display(pd.DataFrame(routes, index=pd.RangeIndex(1, len(routes) + 1, name="Route")))
        tables = []
        for number, (route, groups) in enumerate(zip(routes, outcomes), 1):
            table = _route_table(graph, route["path"], list(zip(route["steps"], groups)))
            table.insert(0, "Route", number)
            tables.append(table)
        display(pd.concat(tables, ignore_index=True))
        display(
            Draw.MolsToGridImage(
                [graph.nodes[x]["mol"] for x in routes[0]["path"]],
                legends=["Route 1: Start"] + list(routes[0]["steps"]),
                molsPerRow=3,
            )
        )
    if not routes:
        print("No route found in the explored graph.")
        if graph.graph["hit_node_cap"]:
            print(
                "The node budget limited the search. Restrict the templates first or increase the node limit. More steps alone may not help."
            )
        if graph.graph["route_cap"]:
            print("Reduce the number of templates or route length to finish ranking.")
        if not graph.graph["hit_node_cap"] and not graph.graph["route_cap"]:
            print(
                "Check the target stereochemistry, chosen templates and available partners, or try a greater depth."
            )
    _syn_report_limits(graph)
    return graph
