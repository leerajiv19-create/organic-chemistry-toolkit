"""Bounded inventory-aware route search with forward replay of every transformation."""

from functools import lru_cache
from heapq import heappop, heappush
from html import escape
from itertools import chain as concatenate, count
from collections import Counter

import pandas as pd
from IPython.display import HTML, display
from rdkit import Chem
from rdkit.Chem import Draw
from rdkit.Chem import rdChemReactions

from ._frontier import _cost, _forward_index, _priority_function
from ._skeleton import _compare, _cuts, _skeleton, _trace_route
from .core import molecule
from .planning import _syn_key, _syn_size, reaction_outcomes
from .prediction import predict_reaction
from .reactions import _stereo_check, retrosynthesis
from .registry import reaction_registry


_DIAZONIUM = Chem.MolFromSmarts("c[N+]#N")
_TRANSIENT = (
    (_DIAZONIUM, ("Sandmeyer ", "diazonium ", "Balz-Schiemann ")),
    (Chem.MolFromSmarts("[#6][Mg]"), ("Grignard ", "Kumada ", "Weinreb Grignard ",
                                     "ester Grignard acyl substitution", "aryl boronic acid preparation")),
    (Chem.MolFromSmarts("[#6][Li]"), ("organolithium ", "Weinreb organolithium ")),
    (Chem.MolFromSmarts("[C-][P+]"), ("Wittig reaction",)),
)
_HALOARENE = Chem.MolFromSmarts("c[F,Cl,Br,I]")
_PHENOL = Chem.MolFromSmarts("c[OH]")
_FREE_AMINE = Chem.MolFromSmarts("[NX3;H1,H2;+0;!$(N[C,S,P]=[O,S])]")
_ACYL_CHLORIDE = Chem.MolFromSmarts("[#6][C](=O)Cl")


def _cautions(reaction, inputs):
    """Qualify a structural match when the simplified template omits competing chemistry."""
    substrate = Chem.MolFromSmiles(inputs[0])
    notes = []
    if reaction == "esterification" and any(Chem.MolFromSmiles(s).HasSubstructMatch(_FREE_AMINE)
                                             for s in inputs):
        notes.append("Check amine protonation and N-acylation before assuming selective esterification.")
    if reaction == "aldehyde to nitrile" and substrate.HasSubstructMatch(Chem.MolFromSmarts("[#6]C(=O)[#6]")):
        notes.append("Oxime formation can also involve the ketone. Check aldehyde selectivity.")
    if reaction == "DIBAL-H nitrile reduction" and substrate.HasSubstructMatch(Chem.MolFromSmarts("[OH]")):
        notes.append("Free O–H consumes hydride and complicates partial reduction.")
    if reaction in ("PCC primary alcohol oxidation", "benzyl alcohol oxidation") and substrate.HasSubstructMatch(
            Chem.MolFromSmarts("[CH;X4][OH]")):
        notes.append("A secondary alcohol can also oxidize; check whether the two sites can be distinguished.")
    if reaction == "NaBH4 aldehyde reduction" and substrate.HasSubstructMatch(Chem.MolFromSmarts("[#6]C(=O)[#6]")):
        notes.append("A ketone may also be reduced; verify selective aldehyde reduction.")
    if reaction.startswith("Wittig ") and not reaction.endswith("formation"):
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("[OH]")):
            notes.append("Unprotected O–H can consume a basic ylide.")
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("[#6]C(=O)[#6]")) and _has_aldehyde(inputs[0]):
            notes.append("Ketone olefination may compete. Check the choice of ylide and carbonyl protection.")
    if reaction == "TBS alcohol protection" and len(substrate.GetSubstructMatches(
            Chem.MolFromSmarts("[CX4][OH]"))) > 1:
        notes.append("Several alcohols can be silylated. Check site selectivity and overprotection.")
    if reaction == "cyclic acetal protection" and substrate.HasSubstructMatch(
            Chem.MolFromSmarts("[#6]C(=O)[#6]")):
        notes.append("Ketone protection can compete with aldehyde protection.")
    if reaction == "amine alkylation":
        notes.append("Further alkylation can compete; the template shows one substitution.")
    if reaction in ("ester enolate acylation", "malonic ester alkylation", "acetoacetic ester alkylation"):
        notes.append("Check competing enolates and repeat substitution at remaining acidic sites.")
    if reaction in ("Grignard addition", "Grignard epoxide opening") and any(Chem.MolFromSmiles(s).HasSubstructMatch(
            Chem.MolFromSmarts("[#6]1OCCO1")) for s in inputs):
        notes.append("Use a mild workup if the acetal must survive until a separate hydrolysis.")
    if reaction == "Friedel-Crafts acryloylation":
        notes.append("Acryloyl compounds can polymerize or undergo conjugate addition.")
    if reaction in ("Friedel-Crafts cyclopentylation", "Friedel-Crafts cyclohexylation"):
        notes.append("The alkylating reagent supplies the ring carbons. Check rearrangement and multiple alkylation.")
    if reaction == "dehydrohalogenation" and substrate.HasSubstructMatch(Chem.MolFromSmarts("[CX4;r5][Cl,Br,I]")):
        notes.append("Five-membered ring: verify the H–C–C–halogen geometry; no chair assignment was made.")
    if reaction == "aromatic nitration":
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("[CX4][OH]")):
            notes.append("Mixed acid can also react with the alcohol; check dehydration or nitrate ester formation.")
    if reaction in ("aromatic nitration", "aromatic sulfonation", "aromatic chlorination",
                    "aromatic bromination") and substrate.HasSubstructMatch(Chem.MolFromSmarts("C=C")):
        notes.append("Electrophilic addition to the alkene can compete with substitution on the aromatic ring.")
    if reaction == "double Friedel-Crafts annulation":
        notes.append("The two tertiary alcohols can eliminate or rearrange instead of closing the ring.")
        if Chem.MolFromSmiles(inputs[1]).HasSubstructMatch(Chem.MolFromSmarts("C=C")):
            notes.append("The alkene may also react under acidic cyclization conditions.")
    if reaction.startswith("phenol acylation with") and substrate.HasSubstructMatch(
        Chem.MolFromSmarts("[NX3;H1,H2;!$(NC=O)]")
    ):
        notes.append("An unprotected amine can compete with oxygen for acylation.")
    if reaction.startswith(("Friedel-Crafts ", "Gattermann-Koch ")):
        if substrate.HasSubstructMatch(_HALOARENE):
            notes.append("Halogen substitution deactivates the ring; check whether it reacts.")
        if substrate.HasSubstructMatch(_PHENOL):
            notes.append("Phenolic oxygen can bind Lewis acid or react instead of the ring.")
    if reaction in ("Wittig reaction", "Wittig ethylidenation", "alcohol dehydration"):
        notes.append("Check alkene geometry; this template does not select E or Z.")
    if reaction == "terminal alkene isomerization":
        notes.append("Both E and Z are candidates. Further double-bond migration or a mixture is possible.")
    if reaction == "Diels-Alder":
        partner = Chem.MolFromSmiles(inputs[1])
        if not partner.HasSubstructMatch(Chem.MolFromSmarts("C=C-[$(C=O),$(C#N),$([N+](=O)[O-])]")):
            notes.append("No directly conjugated carbonyl, nitrile or nitro group detected on the dienophile. Check activation and steric crowding.")
        if any(
            partner.GetBondBetweenAtoms(i, j).GetStereo() in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY)
            for _, i, j, _ in partner.GetSubstructMatches(Chem.MolFromSmarts("[#6][CH]=!@[CH][#6]"))
        ):
            notes.append("Dienophile geometry is unspecified; the relative configuration of its substituents is unresolved.")
        notes.append("The diene must adopt an s-cis conformation. A match does not establish endo/exo preference.")
    if reaction == "Grignard formation" and substrate.HasSubstructMatch(Chem.MolFromSmarts("cCl")):
        notes.append("Aryl chloride insertion can be difficult; check substrate activation.")
    return tuple(notes)


def _carbon_trace(inputs, product, origins):
    """Trace mapped carbons and identify new C-C connections, ignoring bond order."""
    mol = Chem.MolFromSmiles(product)
    sources = [Chem.MolFromSmiles(s) for s in inputs]
    if len(origins) != mol.GetNumAtoms():
        return {}, ()
    carbon = {
        atom.GetIdx(): origins[atom.GetIdx()]
        for atom in mol.GetAtoms() if atom.GetAtomicNum() == 6
    }
    formed = []
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if i not in carbon or j not in carbon:
            continue
        a, b = carbon[i], carbon[j]
        if a is None or b is None:
            continue
        if a[0] != b[0] or not sources[a[0]].GetBondBetweenAtoms(a[1], b[1]):
            formed.append((i, j))
    return carbon, tuple(formed)


def _step(inputs, reaction, target, reason):
    """Find a reproducing reactant order. Never turn a stereo mismatch into a match."""
    if reaction in ("NaBH4 ketone reduction", "Clemmensen reduction", "Wolff-Kishner reduction") and _has_aldehyde(inputs[0]):
        return None
    if reaction.startswith("Wittig ") and any(Chem.MolFromSmiles(s).HasSubstructMatch(
            Chem.MolFromSmarts("C(=O)[OH]")) for s in inputs):
        return None
    for s in inputs:
        mol = Chem.MolFromSmiles(s)
        if reaction == "acetylide alkylation" and mol.HasSubstructMatch(
                Chem.MolFromSmarts("[$([OH]),$([SH]),$([N;!H0]),$(C=O)]")):
            return None
        if reaction == "alcohol acylation with acid chloride" and mol.HasSubstructMatch(_FREE_AMINE):
            # The base-assisted template does not establish selective O-acylation.
            return None
        if any(mol.HasSubstructMatch(pattern) and not reaction.startswith(allowed)
               for pattern, allowed in _TRANSIENT):
            return None
        if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
            return None
    for order in dict.fromkeys((inputs, inputs[::-1])):
        second = order[1] if len(order) == 2 else None
        result = reaction_outcomes(order[0], reaction, second, explain=True)
        if result["blocked"] or result["hit_match_cap"] or result["invalid_outcomes"]:
            continue
        for status in ("exact_match", "stereochemistry_unspecified"):
            for row in result["ranked_outcomes"]:
                actual = next((s for s in row["products"] if _stereo_check(s, target) == status), None)
                if actual is None:
                    continue
                conditions = reaction_registry[reaction]["conditions"] or "Check conditions"
                selectivity = row["label"]
                alternatives = len(result["outcomes"]) - 1
                if reaction in ("dehydrohalogenation", "halide to alcohol", "halide to nitrile"):
                    # A bare template does not test chair accessibility or SN2 competition.
                    choices = []
                    bases = {
                        "dehydrohalogenation": ("NaOEt", "KOtBu"),
                        "halide to alcohol": ("NaOH",),
                        "halide to nitrile": ("NaCN",),
                    }
                    elimination = reaction == "dehydrohalogenation"
                    for base in bases[reaction]:
                        medium = "water" if base == "NaOH" else ""
                        model = predict_reaction(
                            order[0], base, solvent=medium, temperature=80 if elimination else 20
                        )
                        if model["status"] == "incomplete":
                            continue
                        for option in model["candidates"].itertuples():
                            if option.template == reaction and option.products == row["products"]:
                                choices.append(
                                    (
                                        option.rank != "favored",
                                        len(model["candidates"]) - 1,
                                        base,
                                        option.rank,
                                    )
                                )
                    if not choices:
                        continue
                    _, alternatives, base, selectivity = min(choices)
                    conditions = base + (
                        " · heated model (80 °C)"
                        if elimination
                        else " · aqueous model (20 °C)"
                        if base == "NaOH"
                        else " · SN2 model"
                    )
                elif reaction.startswith(("NaBH4 ", "PCC ")):
                    model = predict_reaction(order[0], reaction.split()[0])
                    if model["status"] == "incomplete":
                        continue
                    alternatives = max(alternatives, len(model["candidates"]) - 1)
                    for option in model["candidates"].itertuples():
                        if option.products == row["products"]:
                            selectivity = option.rank
                changes = row["why"]["changes"]
                traces = changes.get("product_origins")
                origins = traces[row["products"].index(actual)] if traces else ()
                carbon, formed = _carbon_trace(order, actual, origins)
                bonds = [
                    x["atoms"] for k in ("formed_bonds", "changed_bonds") for x in changes.get(k, [])
                ]
                return dict(
                    inputs=order,
                    reaction=reaction,
                    product=target,
                    forward_product=actual,
                    conditions=conditions,
                    check=status,
                    stereo_scope=_stereo_scope(actual, target, status),
                    selectivity=selectivity,
                    alternatives=alternatives,
                    other_products=tuple(group for group in result["outcomes"] if group != row["products"]),
                    cautions=_cautions(reaction, order),
                    rationale=reason,
                    site_reason=row["why"].get("site_explanation", ""),
                    ai_supported=False,
                    bond_sites=bonds,
                    carbon_origins=carbon,
                    new_cc_bonds=formed,
                    stereo=result["stereochemistry"],
                )


def _stereo_scope(actual, target, status):
    """Distinguish supplied extra detail from a missing target configuration."""
    if status == "exact_match":
        return "exact"
    product, requested = map(Chem.MolFromSmiles, (actual, target))
    if product.HasSubstructMatch(requested, useChirality=True):
        return "additional product stereo"
    return "missing target stereo"


def _final_stereoisomers(step):
    """Return only final replay products consistent with all supplied stereo."""
    requested = step["product"]
    candidates = [step["forward_product"], *(s for group in step["other_products"] for s in group)]
    return tuple(dict.fromkeys(s for s in candidates
                               if _stereo_check(s, requested) == "stereochemistry_unspecified"
                               and _stereo_scope(s, requested, "stereochemistry_unspecified")
                               == "additional product stereo"))


def _products(inputs, rx):
    report = reaction_outcomes(inputs[0], rx, inputs[1] if len(inputs) > 1 else None)
    if not report["hit_match_cap"] and not report["invalid_outcomes"]:
        for group in report["outcomes"]:
            if len(group) == 1:
                yield group[0]


def _protection(inputs, rx, target):
    """Mask one competing site, transform the exposed site and verify release."""
    if rx in ("NaBH4 ketone reduction", "Wittig methylenation"):
        protect, remove = "cyclic acetal protection", "cyclic acetal deprotection"
        why = "Mask the competing aldehyde before reacting at the ketone. Check acid stability."
    elif rx == "PCC secondary alcohol oxidation":
        protect, remove = "TBS alcohol protection", "TBS deprotection"
        why = "Mask the primary alcohol before oxidizing the secondary alcohol."
    else:
        protect, remove = "TBS alcohol protection", "TBS deprotection"
        why = "Mask a free alcohol to prevent quenching the carbon nucleophile. Check silyl ether stability."
    for x in inputs:
        if rx != "PCC secondary alcohol oxidation" and not Chem.MolFromSmiles(x).HasSubstructMatch(
                Chem.MolFromSmarts("[CX3]=O")):
            continue
        partners = list(inputs)
        partners.remove(x)
        for mask in _products((x,), protect):
            if protect == "cyclic acetal protection" and _has_aldehyde(mask):
                continue
            pair = (mask, *partners)
            for intermediate in _products(pair, rx):
                steps = (
                    _step((x,), protect, mask, why),
                    _step(pair, rx, intermediate, why),
                    _step(
                        (intermediate,),
                        remove,
                        target,
                        "Restore the masked group; check other sensitive sites.",
                    ),
                )
                if all(steps):
                    yield steps


def _has_aldehyde(smiles):
    return Chem.MolFromSmiles(smiles).HasSubstructMatch(Chem.MolFromSmarts("[CH](=O)[#6]"))


def _masked_ester_routes(start):
    """Build from an actual ester, so the discarded alcohol is never guessed."""
    mol = Chem.MolFromSmiles(start)
    if not mol.HasSubstructMatch(Chem.MolFromSmarts("C(=O)O[#6]")):
        return
    if _has_aldehyde(start):
        group = "acetal"
    elif mol.HasSubstructMatch(Chem.MolFromSmarts("[#6]C(=O)[#6]")):
        group = "ketal"
    else:
        return
    protect = f"cyclic {group} protection"
    reduction = "LiAlH4 ester reduction"
    release = f"cyclic {group} deprotection"
    for masked in _products((start,), protect):
        if _has_aldehyde(masked):
            continue
        report = reaction_outcomes(masked, reduction)
        if report["blocked"] or report["invalid_outcomes"] or report["hit_match_cap"]:
            continue
        for group in report["outcomes"]:
            for intermediate in group:
                for product in _products((intermediate,), release):
                    steps = (
                        _step((start,), protect, masked, "Protect the competing carbonyl before strong hydride reduction."),
                        _step((masked,), reduction, intermediate, "Retain the masked fragment after ester cleavage."),
                        _step((intermediate,), release, product, "Restore the carbonyl after reduction."),
                    )
                    if all(steps):
                        yield steps


def _ester_additions(start, reagents, protection):
    """Two additions of the same stock RMgX, never offer the ketone as an endpoint."""
    mol = Chem.MolFromSmiles(start)
    if len(mol.GetSubstructMatches(Chem.MolFromSmarts("[#6]C(=O)!@O[CX4]"))) != 1:
        return
    if mol.HasSubstructMatch(Chem.MolFromSmarts("[#6]C(=O)[#6]")) or _has_aldehyde(start):
        return
    mask, release = "TBS alcohol protection", "TBS deprotection"
    hydroxyls = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4][OH]"))
    if hydroxyls and (not protection or len(hydroxyls) != 1 or mol.HasSubstructMatch(Chem.MolFromSmarts("O[Si]"))):
        return
    substitution = "ester Grignard acyl substitution"
    for ester in (_products((start,), mask) if hydroxyls else (start,)):
        for reagent in reagents:
            pair = (ester, reagent)
            for ketone in _products(pair, substitution):
                for alcohol in _products((ketone, reagent), "Grignard addition"):
                    steps = (
                        _step(pair, substitution, ketone, "Formal ketone only; further addition is expected."),
                        _step((ketone, reagent), "Grignard addition", alcohol,
                              "Use the same Grignard partner again before workup."),
                    )
                    if not all(steps):
                        continue
                    if not hydroxyls:
                        yield steps
                        continue
                    for product in _products((alcohol,), release):
                        block = (_step((start,), mask, ester, "Mask the alcohol to avoid quenching RMgX."),
                                 *steps, _step((alcohol,), release, product, "Restore the original alcohol."))
                        if all(block):
                            yield block


def _masked_metal_routes(inputs, target, stock, reaction):
    """Protect a halo carbonyl *before* making the organometallic partner."""
    for metal, partner in (inputs, inputs[::-1]):
        if "[Mg]" not in metal:
            continue
        # Reconstruct only a halide actually present in stock. A masked
        # reagent cannot be substituted for a supplied incompatible RMgX.
        mol = Chem.MolFromSmiles(metal)
        site = mol.GetSubstructMatch(Chem.MolFromSmarts("[#6][Mg][Br,Cl,I]"))
        if not site:
            continue
        _, mg, leaving = site
        for atomic_number in (35, 17, 53):
            halide = Chem.RWMol(mol)
            halide.ReplaceAtom(mg, Chem.Atom(atomic_number))
            halide.RemoveAtom(leaving)
            Chem.SanitizeMol(halide)
            precursor = _syn_key(halide)
            if precursor not in stock:
                continue
            group = "acetal" if _has_aldehyde(precursor) else "ketal"
            protect, release = f"cyclic {group} protection", f"cyclic {group} deprotection"
            for mask in _products((precursor,), protect):
                for reagent in _products((mask,), "Grignard formation"):
                    pair = (reagent, partner) if reaction == "Grignard epoxide opening" else (partner, reagent)
                    for adduct in _products(pair, reaction):
                        steps = (
                            _step((precursor,), protect, mask, "Mask the electrophile before metal insertion."),
                            _step((mask,), "Grignard formation", reagent, "Prepare the masked nucleophile."),
                            _step(pair, reaction, adduct, "Join the carbon fragments before unmasking the carbonyl."),
                            _step((adduct,), release, target, "Restore the carbonyl after addition."),
                        )
                        if all(steps):
                            yield steps


def _malonate_esters(stock):
    """Restrict discarded ester groups to simple malonates present in stock."""
    for name, alkyl in (("methyl", "[CH3]"), ("ethyl", "[CH2][CH3]")):
        pattern = Chem.MolFromSmarts(f"[CX4](C(=O)O{alkyl})C(=O)O{alkyl}")
        if any(Chem.MolFromSmiles(s).HasSubstructMatch(pattern) for s in stock):
            yield name + " ester formation"


def _malonate_options(target, esters):
    """Restore a lost carboxyl, then undo both hydrolyses. Verify all three arrows."""
    acid = Chem.MolFromSmiles(target)
    if len(acid.GetSubstructMatches(Chem.MolFromSmarts("C(=O)[OH]"))) != 1:
        return
    restore = rdChemReactions.ReactionFromSmarts(
        "[CX4;!H0:1][C:2](=[O:3])[OH:4]>>[C:1](C(=O)O)[C:2](=[O:3])[OH:4]")
    for (product,) in restore.RunReactants((acid,)):
        Chem.SanitizeMol(product)
        diacid = _syn_key(product)
        for ester in esters:
            for mono in _products((diacid,), ester):
                for diester in _products((mono,), ester):
                    steps = (
                        _step((diester,), "ester hydrolysis", mono, "Expose the first carboxyl group."),
                        _step((mono,), "ester hydrolysis", diacid, "Complete hydrolysis of the malonate."),
                        _step((diacid,), "malonic acid derivative decarboxylation", target,
                              "Lose one carboxyl group; the other supplies the acid carbon."),
                    )
                    if all(steps):
                        yield steps


def _alcohol_acylation(inputs, stock, protection, target):
    """Use an actual acid chloride for an ester cut; mask a competing amine."""
    if not any("Cl" in s for s in stock):
        return
    for alcohol, acid in (inputs, inputs[::-1]):
        if alcohol not in stock:
            continue
        substrate = Chem.MolFromSmiles(alcohol)
        if len(substrate.GetSubstructMatches(Chem.MolFromSmarts("[CX4][OH]"))) != 1:
            continue
        mol = Chem.MolFromSmiles(acid)
        sites = mol.GetSubstructMatches(Chem.MolFromSmarts("[#6]C(=O)[OH]"))
        if len(sites) != 1:
            continue
        leaving = mol.GetAtomWithIdx(sites[0][-1])
        leaving.SetAtomicNum(17)
        leaving.SetNumExplicitHs(0)
        leaving.SetIsotope(0)
        mol.UpdatePropertyCache()
        chloride = _syn_key(mol)
        if chloride not in stock or len(mol.GetSubstructMatches(_ACYL_CHLORIDE)) != 1:
            continue
        if mol.HasSubstructMatch(Chem.MolFromSmarts("[$([OH]),$([SH]),$([NH]),$([NH2])]")):
            continue
        reaction = "alcohol acylation with acid chloride"
        amines = substrate.GetSubstructMatches(_FREE_AMINE)
        if not amines:
            step = _step((alcohol, chloride), reaction, target, "Use the stock acid chloride directly.")
            if step:
                yield (step,)
            continue
        if not protection or len(amines) != 1 or any(m.HasSubstructMatch(
                Chem.MolFromSmarts("[$([SH]),$(O-C(C)(C)C),$([CX4](-O)(-O))]")) for m in (substrate, mol)):
            continue
        protect, release = "Boc amine protection", "Boc deprotection"
        for mask in _products((alcohol,), protect):
            if Chem.MolFromSmiles(mask).HasSubstructMatch(_FREE_AMINE):
                continue
            for ester in _products((mask, chloride), reaction):
                steps = (
                    _step((alcohol,), protect, mask, "Mask the amine before O-acylation."),
                    _step((mask, chloride), reaction, ester, "Acylate the exposed alcohol."),
                    _step((ester,), release, target, "Remove Boc under acid. Check ester stability and "
                          "O-to-N acyl migration on neutralization; the target shows the free base."),
                )
                if all(steps):
                    yield steps


def _stock_handles(stock):
    """Index actual stock by the representative handles emitted by inverse rules.

    These keys generate proposals only. Never add the representative to inventory.
    """
    from collections import defaultdict
    handles = defaultdict(set)
    for smiles in sorted(stock):
        if not any(token in smiles for token in ("I", "[Zn", "[Mg")):
            continue
        mol = Chem.MolFromSmiles(smiles)
        for atom in mol.GetAtoms():
            if atom.GetDegree() != 1 or atom.GetAtomicNum() not in (17, 35, 53):
                continue
            other = atom.GetNeighbors()[0]
            if other.GetAtomicNum() == 6 and other.GetIsAromatic() and atom.GetAtomicNum() == 53:
                replacement = 35
            elif other.GetAtomicNum() in (12, 30):
                replacement = 35 if other.GetAtomicNum() == 12 else 17
            else:
                continue
            if atom.GetAtomicNum() == replacement:
                continue
            representative = Chem.Mol(mol)
            site = representative.GetAtomWithIdx(atom.GetIdx())
            site.SetAtomicNum(replacement)
            site.SetIsotope(0)
            handles[_syn_key(representative)].add(smiles)
    return {key: tuple(sorted(values)) for key, values in handles.items()}


def _stock_couplings(inputs, rx, handles):
    """Propose supported coupling partners, including changes to both handles."""
    if not handles or not any(s in handles for s in inputs):
        return
    from itertools import product
    if rx not in {"Suzuki coupling", "Sonogashira coupling", "Heck coupling",
                  "Stille coupling", "Negishi coupling", "Kumada coupling",
                  "Miyaura borylation", "aryl pinacol boronate Suzuki coupling"}:
        return
    for proposal in product(*[(s, *handles.get(s, ())) for s in inputs]):
        if proposal != inputs:
            yield proposal


def _terminal_extensions(target):
    """Work back from a terminal two-carbon unit to an alkyne; verify all changes."""
    mol = Chem.MolFromSmiles(target)
    for pattern, reaction in (
        ("[CH3;D1;+0:1][CH2;D2;+0:2][#6:3]", "alkyne complete hydrogenation"),
        ("[CH2;D1;+0:1]=[CH;D2;+0:2][#6:3]", "alkyne partial hydrogenation"),
    ):
        rule = rdChemReactions.ReactionFromSmarts(pattern + ">>[CH:1]#[C:2][#6:3]")
        seen = set()
        for precursor, in rule.RunReactants((mol,)):
            Chem.SanitizeMol(precursor)
            key = _syn_key(precursor)
            if key in seen:
                continue
            seen.add(key)
            step = _step((key,), reaction, target, "Check a terminal unsaturated precursor by forward replay.")
            if step:
                yield (step,)


def _options(target, protection, issues, incoming=(), stock=(), handles=None):
    transient = Chem.MolFromSmiles(target).HasSubstructMatch(_DIAZONIUM)
    # Forward proposals must pass exactly the same restrictions and replay
    # checks as a reverse proposal. Never infer a route from similarity alone.
    for inputs, rx in incoming:
        if transient and rx != "aniline diazotization":
            continue
        step = _step(inputs, rx, target, "Stock-side expansion meets this exact intermediate.")
        if step:
            yield (step,)
    if "C#C" in stock and not transient:
        yield from _terminal_extensions(target)
    for r in retrosynthesis(target, return_details=True):
        rx = r["forward_reaction"]
        if not protection and r["category"] == "Protection":
            continue
        if transient and rx != "aniline diazotization":
            issues.add("Form aryl diazonium ions immediately before use.")
            continue
        inputs = r["precursors"]
        if rx == "esterification" and len(inputs) == 2:
            yield from _alcohol_acylation(inputs, stock, protection, target)
        for proposal in _stock_couplings(inputs, rx, handles):
            step = _step(proposal, rx, target,
                         "Use the actual stock partner instead of the representative halide "
                         "in the inverse rule. Recheck the full reaction with that partner.")
            if step and step["check"] == "exact_match":
                yield (step,)
        status = r["forward_status"]
        if r["hit_match_cap"]:
            issues.add("Reverse match cap reached; some precursor sets were omitted.")
        if protection and inputs[0] in stock and (
            (rx == "PCC secondary alcohol oxidation" and status == "blocked")
            or (rx == "Wittig methylenation" and _has_aldehyde(inputs[0]) and _has_aldehyde(target))
        ):
            yield from _protection(inputs, rx, target)
        if status == "blocked" and rx in ("Grignard addition", "Grignard epoxide opening", "organolithium addition"):
            issues.add(f"{target}: direct {rx} blocked by a functional group; check protic sites.")
            if protection:
                if rx != "Grignard epoxide opening":
                    yield from _protection(inputs, rx, target)
                if rx.startswith("Grignard"):
                    yield from _masked_metal_routes(inputs, target, stock, rx)
            continue
        if status not in ("exact_match", "stereochemistry_unspecified"):
            if rx == "Diels-Alder" and status == "connectivity_mismatch":
                issues.update(f"{target}: {warning}" for warning in r["warnings"][1:])
            if status in ("inconclusive", "error", "unavailable"):
                issues.add(f"{target}: {rx} check {status}.")
            continue
        if rx == "NaBH4 ketone reduction" and _has_aldehyde(inputs[0]):
            issues.add(
                f"{target}: an aldehyde competes for NaBH4; direct selective ketone reduction excluded."
            )
            if protection:
                yield from _protection(inputs, rx, target)
            continue
        reason = r["disconnection"] + ". "
        if len(inputs) == 2:
            reason += "Make the linking bond after preparing both fragments independently."
        else:
            reason += "Trace the changed site back to its precursor and check which groups also react."
        step = _step(inputs, rx, target, reason)
        if step:
            yield (step,)
        else:
            issues.add(f"{target}: {rx} lacked a complete compatible forward replay.")


def _explain_routes(routes, priority):
    """Describe the actual first ranking difference rather than a predicted yield."""
    if not routes:
        return
    best = routes[0][0]
    labels = {"unresolved": "unresolved steps", "target_variants": "target variants", "missing_count": "missing materials",
              "penalty": "penalty points", "steps": "steps", "caution_count": "cautions",
              "minor_steps": "disfavored steps", "competing_steps": "steps with competing outcomes"}
    for index, (summary, chain) in enumerate(routes):
        made, levels = {}, {}
        uses = Counter(s for step in chain for s in step["inputs"])
        for i, step in enumerate(chain, 1):
            parents = tuple(sorted({made[s] for s in step["inputs"] if s in made}))
            levels[i] = 1 + max((levels[p] for p in parents), default=0)
            made[step["product"]] = i
            step.update(depends_on=parents, stage=levels[i], uses=uses[step["product"]])
        summary["longest_branch"] = max(levels.values())
        summary["shared_intermediates"] = tuple(s for s in made if uses[s] > 1)
        summary["joins"] = tuple(i for i, step in enumerate(chain, 1) if len(step["depends_on"]) > 1)
        if not index:
            reason = "First by the selected ranking." if len(routes) > 1 else "Only route shown."
        else:
            difference = next((k for k in priority if summary[k] != best[k]), None)
            reason = (f"{summary[difference]} {labels[difference]} versus {best[difference]} in route 1."
                      if difference else "Tied with route 1 on all ranking criteria.")
        flags = []
        for i, step in enumerate(chain, 1):
            if step["selectivity"] in ("minor", "alternative"):
                flags.append(f"Step {i}: the model favors another outcome.")
            if step["alternatives"]:
                flags.append(f"Step {i}: {step['alternatives']} competing product set(s).")
            flags.extend(f"Step {i}: {note}" for note in step["cautions"])
        summary["comparison"] = reason
        summary["review"] = tuple(flags)


def _draw_routes(routes):
    panels = []
    for number, (summary, steps) in enumerate(routes, 1):
        body = [f"<p>{escape(summary['comparison'])}</p>"]
        for i, step in enumerate(steps, 1):
            structures = (*step["inputs"], step["forward_product"])
            mols = [Chem.MolFromSmiles(s) for s in structures]
            palette = [(0.55, 0.83, 1.0), (1.0, 0.75, 0.45)]
            colors = [{} for mol in mols]
            for idx, source in step["carbon_origins"].items():
                if source is None:
                    colors[-1][idx] = (0.8, 0.8, 0.8)
                else:
                    slot, atom = source
                    colors[slot][atom] = colors[-1][idx] = palette[slot]
            picture = Draw.MolsToGridImage(
                mols,
                highlightAtomLists=[list(c) for c in colors],
                highlightAtomColors=colors,
                highlightBondLists=[[] for mol in mols],
                legends=[f"Input {j + 1}" for j in range(len(structures) - 1)] + ["Forward product"],
                molsPerRow=len(structures),
                subImgSize=(225, 145),
                useSVG=True,
            )
            svg = getattr(picture, "data", picture)
            body.append(
                f"<p><b>{i}. {escape(step['reaction'])}</b> · {escape(step['conditions'])}<br>"
                + (f"Requires step(s) {', '.join(map(str, step['depends_on']))}. " if step["depends_on"] else "")
                + (f"Reserve portions for {step['uses']} uses. " if step["uses"] > 1 else "")
                + f"{escape(step['rationale'])} · {escape(step['check'])}</p>"
                + (f"<p>{escape(step['site_reason'])}</p>" if step.get("site_reason") else "")
                + (f"<p>Model: {escape(step['selectivity'])} · {step['alternatives']} competing product set(s).</p>"
                   if step["alternatives"] else "")
                + ("<details><summary>Other template outcomes</summary>"
                   + "".join(f"<p>{escape(' + '.join(group))}</p>" for group in step["other_products"])
                   + "</details>" if step["other_products"] else "")
                + "".join(f"<p><i>{escape(note)}</i></p>" for note in step["cautions"])
                + ("<p>Carbon sources: blue = input 1, orange = input 2, grey = template. "
                   f"New C–C connections between traced atoms: {len(step['new_cc_bonds'])}.</p>"
                   if step["carbon_origins"] else "")
                + svg[svg.index("<svg") :]
            )
        panels.append(
            f"<details {'open' if number == 1 else ''}><summary>Route {number} · "
            f"{summary['steps']} steps · {summary['missing_count']} missing · {summary['unresolved']} unresolved"
            + (" · extra final stereochemistry" if summary["target_variants"] else "")
            + "</summary>"
            + "".join(body)
            + "</details>"
        )
    if panels:
        display(HTML("".join(panels)))


def plan_retrosynthesis(
    target,
    inventory=(),
    max_steps=3,
    max_nodes=50,
    top=5,
    *,
    strict_stereo=True,
    protection=True,
    stock_only=False,
    search="guided",
    forward_depth=1,
    carbon_stock=False,
    ai_assist=False,
    allow_target_variants=False,
    exclude=(),
    avoid_minor=False,
    prioritize_selectivity=False,
    review_competition=False,
    show=True,
):
    """Compare forward-checked routes to a target. Give inventory as a list of SMILES.

    max_steps counts all branches together; max_nodes limits structures expanded.
    Use stock_only to require all structural inputs. Disable strict_stereo only to
    review unresolved proposals. Inspect skeletons and disconnections for first-step
    ideas; carbon graph similarity never counts as a stock match. Step route_origins
    trace carbons back through exact intermediates (zero-based atom indices).
    search: 'guided' prioritizes stock and skeleton matches, 'astar' uses a
    remaining-step lower bound, 'breadth' explores by steps. forward_depth (0–2)
    expands a bounded stock frontier within max_nodes. carbon_stock requires
    stock-only routes and a traced stock source for every final carbon.
    ai_assist uses optional local AiZynthFinder proposals. Only exact forward
    replays enter search. ZINC entries are never added to your inventory.
    allow_target_variants permits extra stereochemistry only in the final
    product, preserving every specified configuration. These are not exact hits.
    For those steps target_stereoisomers lists the compatible final products.
    exclude lists forbidden template names. avoid_minor rejects steps where the
    model prefers another outcome; unranked candidates remain possible.
    prioritize_selectivity ranks fewer disfavored and competing steps ahead
    of length after stereo and inventory. review_competition replays the
    displayed routes and adds a competition table of modeled outcomes.
    """
    if not isinstance(inventory, (tuple, list, set)):
        raise ValueError("Supply inventory as a list of structures.")
    if not all(type(v) == bool for v in (strict_stereo, protection, stock_only, carbon_stock, ai_assist,
                                         allow_target_variants, avoid_minor, prioritize_selectivity,
                                         review_competition, show)):
        raise ValueError("Use True or False for planner switches.")
    if isinstance(exclude, str):
        exclude = [exclude]
    if not isinstance(exclude, (list, tuple, set)) or any(
            not isinstance(rx, str) or rx not in reaction_registry for rx in exclude):
        raise ValueError("Use exact reaction template names for exclude. See list_reactions().")
    excluded = set(exclude)
    if not protection:
        excluded.update(rx for rx, data in reaction_registry.items() if data["category"] == "protection")
    if search not in ("guided", "astar", "breadth"):
        raise ValueError("Choose guided, astar or breadth.")
    forward_depth = _syn_size(forward_depth, "forward_depth", 0)
    if forward_depth > 2:
        raise ValueError("Use 0, 1 or 2 forward levels.")
    if carbon_stock:
        stock_only = True
    max_steps = _syn_size(max_steps, "max_steps", 1)
    max_nodes = _syn_size(max_nodes, "max_nodes", 1)
    top = _syn_size(top, "top", 1)
    if max_steps > 20 or max_nodes > 500 or top > 30:
        raise ValueError("Use ≤20 steps, ≤500 nodes and ≤30 displayed routes.")
    root = _syn_key(molecule(target))
    stock = {_syn_key(molecule(s)) for s in inventory}
    handles = _stock_handles(stock)
    stock_elements = {a.GetSymbol() for s in stock for a in Chem.MolFromSmiles(s).GetAtoms()}
    issues = set()
    ai_review = pd.DataFrame()
    suggestions = {}
    if ai_assist and root not in stock:
        from ._retro_extras import _ai_routes, _audit_inventory
        from subprocess import TimeoutExpired

        try:
            ai_review = _audit_inventory(_ai_routes(root, 10), stock)
        except (OSError, ValueError, RuntimeError, TimeoutExpired) as exc:
            issues.add(f"AI assistance unavailable; used toolkit search alone. {exc}")
        for row in ai_review.itertuples():
            for rx in row.matching_templates:
                if rx in excluded:
                    continue
                suggestions.setdefault(row.product, set()).add((row.inputs, rx))
        if not ai_review.empty:
            issues.add("AI suggestions use ZINC. Only independently reproduced steps can enter the plan; inventory checks use your list.")
    expanded = set()
    incoming, forward, limited = _forward_index(
        stock, 0 if root in stock else min(max_steps, forward_depth),
        min(24, max_nodes // 4), issues, excluded, root,
    )
    # The exact forward index stays unchanged: a more specific product can
    # satisfy the final request only, never an intermediate or a stock leaf.
    variant_edges = set()
    if allow_target_variants:
        requested = Chem.MolFromSmiles(root)
        for actual, edges in incoming.items():
            if actual == root:
                continue
            mol = Chem.MolFromSmiles(actual)
            if (mol.GetNumAtoms() == requested.GetNumAtoms()
                    and mol.GetNumBonds() == requested.GetNumBonds()
                    and mol.HasSubstructMatch(requested, useChirality=True)
                    and _stereo_check(actual, root) == "stereochemistry_unspecified"):
                variant_edges.update(edges)
    protected = {}
    if max_steps >= 2:
        partners = [s for s in sorted(stock & forward) if "[Mg]" in s]
        if partners:
            for s in sorted(stock & forward):
                for block in _ester_additions(s, partners, protection and max_steps >= 4):
                    protected.setdefault(block[-1]["product"], []).append(block)
    if protection and max_steps >= 3:
        for s in sorted(stock & forward):
            for block in _masked_ester_routes(s):
                protected.setdefault(block[-1]["product"], []).append(block)
    priority_key = _priority_function(search, stock, incoming)
    esters = tuple(_malonate_esters(stock)) if max_steps >= 3 else ()

    @lru_cache(None)
    def options(s):
        nonlocal limited
        if len(expanded) + len(forward) >= max_nodes:
            limited = True
            return ()
        expanded.add(s)
        proposals = {}
        hints = suggestions.get(s, set())
        edges = (*sorted(hints), *incoming.get(s, ()))
        if s == root:
            edges += tuple(sorted(variant_edges))
        for block in concatenate(_options(s, protection, issues, edges, stock, handles), protected.get(s, ()),
                                 _malonate_options(s, esters) if esters else ()):
            if any(step["reaction"] in excluded for step in block):
                continue
            if avoid_minor and any(step["selectivity"] in ("minor", "alternative") for step in block):
                issues.add("Excluded steps for which the model favors another outcome.")
                continue
            if (block[-1]["reaction"] == "TMS deprotection" and stock_only
                    and "Si" not in stock_elements and not hints):
                continue
            if (stock_only and block[-1]["reaction"] in ("Cbz alcohol deprotection", "Fmoc alcohol deprotection")
                    and block[-1]["inputs"][0] not in stock and block[-1]["inputs"][0] not in incoming
                    and not hints):
                # Avoid growing arbitrary carbonate auxiliaries on every primary alcohol.
                continue
            if not protection and any("protection" in step["reaction"] for step in block):
                continue
            for step in block:
                if (allow_target_variants and step["product"] == root
                        and step["stereo_scope"] == "additional product stereo"):
                    step["check"] = "target_variant"
                pair = (tuple(sorted(step["inputs"])), step["reaction"])
                step["ai_supported"] = pair in suggestions.get(step["product"], ()) and step["check"] == "exact_match"
                if step["ai_supported"]:
                    step["rationale"] = "AI proposed these inputs; the toolkit reproduced the product exactly."
            key = tuple((step["reaction"], step["inputs"], step["product"]) for step in block)
            proposals[key] = block
        # The legacy Suzuki rule also accepts pinacol esters. Prefer the
        # specific template for identical inputs and products, once filtered.
        for key in tuple(proposals):
            if len(key) == 1 and key[0][0] == "aryl pinacol boronate Suzuki coupling":
                _, inputs, product = key[0]
                proposals.pop((("Suzuki coupling", inputs, product),), None)
        return tuple(proposals.values())

    # Each state contains every required leaf, including both halves of a coupling.
    # Expand shared intermediates once. Reversing the recorded order gives a
    # topological synthesis sequence; do not reintroduce a downstream product.
    serial = count()
    queue = [((), next(serial), frozenset([root]), ())]
    seen = set()
    routes = []
    discarded = 0
    extra_stereo = set()
    excluded_carbon = 0
    while queue:
        _, _, leaves, backward = heappop(queue)
        if len(backward) >= max_steps:
            continue
        made = {s["product"] for s in backward}
        for goal in sorted(leaves - stock):
            for block in options(goal):
                if len(backward) + len(block) > max_steps:
                    continue
                if strict_stereo and any(s["check"] not in ("exact_match", "target_variant") for s in block):
                    discarded += 1
                    if goal == root and block[-1]["stereo_scope"] == "additional product stereo":
                        extra_stereo.add((block[-1]["reaction"], block[-1]["forward_product"]))
                    continue
                products = {s["product"] for s in block}
                required = {x for s in block for x in s["inputs"]} - products
                if made & (required | products) or (products - {goal}) & leaves:
                    continue
                available = set(required)
                for step in block:
                    if not set(step["inputs"]) <= available:
                        break
                    available.add(step["product"])
                if len(products) != len(block) or not required or goal not in available:
                    continue
                next_leaves = (leaves - {goal}) | required
                chain = backward + block[::-1]
                missing = next_leaves - stock
                # The catalog consumes organotin and organozinc partners but
                # cannot introduce those elements from metal-free stock.
                if stock_only and any(
                    metal not in stock_elements and f"[{metal}" in item
                    for metal in ("Sn", "Zn") for item in missing
                ):
                    continue
                if stock_only and len(chain) + len(missing) > max_steps:
                    continue
                signature = tuple(sorted((s["product"], s["reaction"], s["inputs"]) for s in chain))
                if signature in seen:
                    continue
                seen.add(signature)
                if missing and len(chain) < max_steps:
                    heappush(queue, (priority_key(chain, missing), next(serial), next_leaves, chain))
                if not missing or not stock_only:
                    if carbon_stock:
                        origins = list(_trace_route(chain[::-1]))[-1]["route_origins"]
                        if len(origins) != _skeleton(root)[1] or any(
                            not ref or ref[0] != "starting material" or ref[1] not in stock
                            for ref in origins.values()
                        ):
                            excluded_carbon += 1
                            continue
                    unresolved = sum(s["check"] == "stereochemistry_unspecified" for s in chain)
                    minor = sum(s["selectivity"] in ("minor", "alternative") for s in chain)
                    competing = sum(s["alternatives"] > 0 for s in chain)
                    summary = dict(
                        starting_materials=tuple(sorted(next_leaves)),
                        missing=tuple(sorted(missing)),
                        missing_count=len(missing),
                        steps=len(chain),
                        unresolved=unresolved,
                        target_variants=sum(s["check"] == "target_variant" for s in chain),
                        minor_steps=minor,
                        competing_steps=competing,
                        caution_count=sum(len(s["cautions"]) for s in chain),
                        ai_supported_steps=sum(bool(s.get("ai_supported")) for s in chain),
                        penalty=sum(map(_cost, chain)),
                    )
                    routes.append((summary, chain[::-1]))
                if len(seen) >= max_nodes * 20:
                    limited = True
                    break
            if len(seen) >= max_nodes * 20:
                break
        if len(seen) >= max_nodes * 20:
            break
    priority = (
        ("unresolved", "missing_count", "penalty", "steps")
        if stock
        else ("unresolved", "penalty", "steps", "missing_count")
    )
    priority = ("unresolved", "target_variants", *priority[1:], "caution_count")
    if prioritize_selectivity:
        index = priority.index("penalty")
        priority = (*priority[:index], "minor_steps", "competing_steps", *priority[index:])
    routes.sort(key=lambda pair: tuple(pair[0][k] for k in priority))
    # Cached proposal steps can be shared across routes, but step numbers
    # and dependencies are local to a single forward ordering.
    selected = [(summary, tuple(step.copy() for step in chain)) for summary, chain in routes[:top]]
    _explain_routes(selected, priority)
    for _, chain in selected:
        for step in chain:
            step["target_stereoisomers"] = (
                _final_stereoisomers(step) if step["check"] == "target_variant" else ()
            )
    if show:
        _draw_routes(selected)
    if discarded:
        issues.add("Strict stereo excluded proposals with unspecified configurations.")
    if extra_stereo:
        examples = "; ".join(f"{rx}: {s}" for rx, s in sorted(extra_stereo)[:3])
        issues.add("Some final steps add stereochemistry absent from the target. "
                   "These are step proposals, not verified routes. Review with Allow extra final stereo "
                   f"(allow_target_variants=True) or specify the intended target. Examples: {examples}")
    if any(summary["target_variants"] for summary, _ in selected):
        issues.add("Target variants specify additional stereochemistry. Inspect forward_product; these are not exact matches.")
    if excluded_carbon:
        issues.add(f"Excluded {excluded_carbon} routes with untraced or reagent-supplied target carbon.")
    if any(summary["unresolved"] for summary, _ in selected):
        issues.add("Unresolved steps are conditional: later steps assume the required configuration can be obtained. Compare product and forward_product.")
    if limited:
        issues.add("Search budget reached; increase max_nodes to explore more alternatives.")
    issues.add(
        "Inventory covers structural inputs, not reagents, quantities or availability. A forward match is not a yield or proof of selectivity."
    )
    issues.add(
        "Rank by unresolved steps, then exact targets before variants, then missing materials if inventory supplied, "
        + ("then fewer disfavored steps and fewer steps with modeled alternatives, " if prioritize_selectivity else "")
        + "then penalty = steps + 4 per minor step + 1 per step with alternatives. Fewer cautions break otherwise equal ties."
    )
    result = dict(
        target=root,
        ai_review=ai_review,
        skeletons=_compare(root, stock),
        disconnections=_cuts(options(root), stock) if root in expanded else pd.DataFrame(),
        status="already in stock"
        if root in stock
        else "no route within limits"
        if not routes
        else "review stereo"
        if selected[0][0]["unresolved"]
        else "materials needed"
        if selected[0][0]["missing_count"]
        else "target variant"
        if selected[0][0]["target_variants"]
        else "stock matched",
        expanded=len(expanded) + len(forward),
        search=search,
        forward_expanded=len(forward),
        reverse_expanded=len(expanded),
        meetings=len(expanded.intersection(incoming)),
        limited=limited,
        found=len(routes),
        routes=pd.DataFrame([dict(route=i, **summary) for i, (summary, _) in enumerate(selected, 1)]),
        steps=pd.DataFrame(
            [
                dict(route=i, step=j, **s)
                for i, (_, chain) in enumerate(selected, 1)
                for j, s in enumerate(_trace_route(chain), 1)
            ]
        ),
        notes=sorted(issues),
    )
    if review_competition:
        from ._route_competition import _competition
        result["competition"] = _competition(result["steps"])
    return result
