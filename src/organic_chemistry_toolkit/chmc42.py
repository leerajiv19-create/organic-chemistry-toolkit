from rdkit import Chem
from rdkit.Chem import Draw
from IPython.display import display
import numpy as np
import pandas as pd
from ._plots import _show, _subplots
from .laboratory import _lab_number, _nonneg
from .planning import (
    _parse_multistep_item,
    _syn_key,
    _syn_reaction,
    _syn_size,
    explain_product,
    reaction_outcomes,
)
from .stereochemistry import _positive, chair_analysis, cip_priority
from .practice import _quiz, _tool_examples
from .reactions import _stereo_check, coupling_library, retrosynthesis
from .mechanisms import draw_mechanism
from .core import molecule


def _choice(value, options):
    if value not in options:
        raise ValueError("Choose one of: " + ", ".join(map(str, options)))
    return value


def pericyclic_rules(family="electrocyclic", electrons=6, mode="thermal", antarafacial=0):
    """Symmetry test for concerted electrocyclic, cycloaddition or sigmatropic reactions. Count all moving electrons, including a shifting sigma pair. Use thermal or photochemical."""
    _choice(family, ["electrocyclic", "cycloaddition", "sigmatropic"])
    _choice(mode, ["thermal", "photochemical"])
    e = _syn_size(electrons, "electrons", 2)
    if e % 2:
        raise ValueError("Use an even electron count.")
    even_anti = (e % 4 == 2) == (mode == "thermal")
    info = {"family": family, "mode": mode, "electrons": e, "class": "4n+2" if e % 4 else "4n"}
    if family == "electrocyclic":
        if e < 4 or antarafacial != 0:
            raise ValueError(
                "Use at least four electrons and leave antarafacial at zero for an electrocycle."
            )
        motion = "disrotatory" if even_anti else "conrotatory"
        info.update(
            motion=motion,
            reason=("Opposite" if even_anti else "Same")
            + " rotation senses give constructive terminal overlap. Excitation reverses the thermal rule.",
        )
    else:
        n = _syn_size(antarafacial, "antarafacial", 0)
        if n > 2:
            raise ValueError("Two-component model: use 0, 1 or 2 antarafacial components.")
        info.update(
            allowed=(n % 2 == 0) == even_anti,
            reason=f"Requires an {'even' if even_anti else 'odd'} number of antarafacial components. A short chain may not reach opposite faces. Stepwise reactions bypass this test.",
        )
    return info


def frontier_phases(centers=4, excited=False):
    """Draw the frontier orbitals of a neutral linear conjugated chain. Signs are relative phases of the upper lobes. Excitation promotes one electron without changing the orbitals."""
    n = _syn_size(centers, "centers", 2)
    if n % 2 or n > 20:
        raise ValueError("Choose an even chain length from 2 to 20.")
    j = np.arange(1, n + 1)
    fig, axes = _subplots(2, 1, figsize=(max(6, n * 0.56), 3.6), layout="constrained")
    rows = []
    for ax, k in zip(axes, (n // 2 + 1, n // 2)):
        co = np.sqrt(2 / (n + 1)) * np.sin(np.pi * k * j / (n + 1))
        occ = 1 if excited else (2 if k == n // 2 else 0)
        label = ("LUMO" if k > n // 2 else "HOMO") + " of ground state"
        for side in (1, -1):
            ax.scatter(
                j,
                np.full(n, 0.36 * side),
                s=900 * abs(co),
                c=np.where(side * co > 0, "#086e68", "#b14a38"),
            )
        ax.plot([1, n], [0, 0], color="#12364a")
        ax.set(xlim=(0, n + 1), ylim=(-0.95, 0.95), xticks=j, yticks=[])
        ax.set_title(f"ψ{k} · {label} · {occ} e⁻ · {k-1} nodes")
        rows.append(
            dict(
                orbital=k,
                occupation=occ,
                phases=" ".join("+" if x > 0 else "−" for x in co),
                ends="same" if co[0] * co[-1] > 0 else "opposite",
            )
        )
    _show(fig)
    return pd.DataFrame(rows)


def _ring_face(m, ring, i, x):
    """Sign for a substituent against a common traversal of a ring."""
    a = m.GetAtomWithIdx(i)
    if a.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED or a.GetDegree() not in (3, 4):
        return None
    k = ring.index(i)
    order = [ring[k - 1], ring[(k + 1) % len(ring)], x]
    order.extend(n.GetIdx() for n in a.GetNeighbors() if n.GetIdx() not in order)
    inds = [order.index(n.GetIdx()) for n in a.GetNeighbors()]
    parity = sum(v > u for j, v in enumerate(inds) for u in inds[j + 1 :])
    return (-1) ** parity * (1 if a.GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CW else -1)


def _bridge_relation(s):
    # Norbornene only: exo is syn to the short saturated bridge.
    p = molecule(s)
    hit = p.GetSubstructMatch(Chem.MolFromSmarts("[CH]12[CH]=[CH][CH]([CH2]1)[CX4][CX4]2"))
    if not hit:
        return "—"
    a, b, c, d, bridge, e, f = hit
    ring = [a, b, c, d, e, f]
    top = _ring_face(p, ring, a, bridge)
    rows = []
    for i in (e, f):
        for x in p.GetAtomWithIdx(i).GetNeighbors():
            if x.GetIdx() in ring:
                continue
            side = _ring_face(p, ring, i, x.GetIdx())
            label = "unresolved" if not (side and top) else "exo" if side == top else "endo"
            rows.append(f"{i}–{x.GetIdx()}: {label}")
    return ", ".join(rows) or "—"


def diels_alder(diene, dienophile, show=True):
    """Predict [4+2] adducts. Use / and backslash for defined geometry. A diene must reach s-cis. Inspect endo/exo in bridged systems; no universal endo preference is imposed."""
    m = molecule(diene)
    matches = m.GetSubstructMatches(Chem.MolFromSmarts("[C]=[C]-[C]=[C]"))
    if not matches:
        raise ValueError("Input 1 needs a conjugated carbon diene.")
    report = reaction_outcomes(diene, "Diels-Alder", dienophile)
    products = [s for group in report["outcomes"] for s in group]
    print(
        "Six electrons, thermal suprafacial overlap on both components. Cis substituents stay cis; trans stay trans."
    )
    if any(m.GetBondBetweenAtoms(i, j).IsInRing() for _, i, j, _ in matches):
        print(
            "Ring-constrained diene: check s-cis access. Endo points substituents toward the developing π bridge; exo points away. Secondary overlap can favor kinetic endo addition."
        )
    if not products:
        print("No matching dienophile. Use an alkene as input 2.")
    if show and products:
        display(
            Draw.MolsToGridImage(
                [m, molecule(dienophile)] + [molecule(x) for x in products[:12]],
                legends=["Diene", "Dienophile"]
                + [f"Adduct {i+1}" for i in range(min(12, len(products)))],
                molsPerRow=3,
            )
        )
    return pd.DataFrame(
        [
            dict(
                product=s,
                centers=Chem.FindMolChiralCenters(
                    molecule(s), includeUnassigned=True, useLegacyImplementation=False
                ),
                norbornene_bonds=_bridge_relation(s),
            )
            for s in products
        ],
        columns=["product", "centers", "norbornene_bonds"],
    )


_RADICAL_RATES = {"Br": (1, 82, 1600), "Cl": (1, 3.8, 5)}


def radical_sites(name, halogen="Br", rates=None):
    """Group equivalent C–H sites. For simple alkanes use illustrative primary:secondary:tertiary rates or supply three positive rates. Do not extrapolate percentages to resonance-stabilized sites."""
    _choice(halogen, ["Br", "Cl"])
    m = molecule(name)
    if any(a.GetAtomicNum() not in (1, 6) for a in m.GetAtoms()):
        raise ValueError("This site model covers hydrocarbons only.")
    weights = _RADICAL_RATES[halogen] if rates is None else rates
    if len(weights) != 3:
        raise ValueError("Supply three relative rates.")
    weights = list(map(_positive, weights))
    ranks = Chem.CanonicalRankAtoms(m, breakTies=False)
    sites = {}
    for a in m.GetAtoms():
        if (
            a.GetAtomicNum() != 6
            or a.GetHybridization() != Chem.HybridizationType.SP3
            or not a.GetTotalNumHs()
        ):
            continue
        neighbors = [n for n in a.GetNeighbors() if n.GetAtomicNum() == 6]
        degree = len(neighbors)
        if not degree:
            continue
        resonance = any(
            n.GetIsAromatic() or any(b.GetBondType() == Chem.BondType.DOUBLE for b in n.GetBonds())
            for n in neighbors
        )
        kind = (
            "benzylic"
            if any(n.GetIsAromatic() for n in neighbors)
            else "allylic" if resonance else f"{degree}°"
        )
        i = a.GetIdx()
        row = sites.setdefault(
            ranks[i], dict(atoms=[], site=kind, H=0, rate=None if resonance else weights[degree - 1])
        )
        row["atoms"].append(i)
        row["H"] += a.GetTotalNumHs()
    if not sites:
        raise ValueError("No primary, secondary or tertiary sp3 C–H sites.")
    t = pd.DataFrame(sites.values())
    if t.rate.isna().any() or any(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()):
        print("Resonance, addition or other competing paths: alkane ratios omitted.")
    else:
        t["weight"] = t.H * t.rate
        t["model_pct"] = 100 * t.weight / t.weight.sum()
        t = t.sort_values("model_pct", ascending=False, ignore_index=True)
    print(
        f"Initiation: {halogen}₂ → 2 {halogen}•. Propagation: X• abstracts H, then R• attacks X₂ to regenerate X•. Termination: two radicals combine."
    )
    return t


def trans_diaxial(name, n=120):
    """Find E2-accessible beta hydrogens for a cyclohexyl chloride, bromide or iodide. Specify ring stereochemistry. Energies refer to sampled chair conformers, not barriers."""
    m = molecule(name)
    if any(
        str(s.specified) == "Unspecified"
        and str(s.type) == "Atom_Tetrahedral"
        and m.GetAtomWithIdx(s.centeredOn).IsInRing()
        for s in Chem.FindPotentialStereo(m)
    ):
        raise ValueError("Specify ring stereochemistry with @ and @@ first.")
    t = chair_analysis(name, n)
    out = []
    for lg in t[t.element.isin(["Br", "Cl", "I"])].itertuples():
        adj = {a.GetIdx() for a in m.GetAtomWithIdx(lg.ring_atom).GetNeighbors() if a.IsInRing()}
        candidates = t[
            (t.id == lg.id)
            & (t.element == "H")
            & (t.position == "axial")
            & (t.face != lg.face)
            & t.ring_atom.isin(adj)
        ]
        if lg.position != "axial":
            candidates = candidates.iloc[:0]
        if candidates.empty:
            out.append(
                [
                    lg.id,
                    lg.relative_kcal_mol,
                    lg.position,
                    lg.ring_atom,
                    None,
                    None,
                    "Flip required" if lg.position != "axial" else "No anti H",
                ]
            )
        for h in candidates.itertuples():
            p = Chem.RWMol(m)
            p.GetBondBetweenAtoms(lg.ring_atom, h.ring_atom).SetBondType(Chem.BondType.DOUBLE)
            for i in (lg.ring_atom, h.ring_atom):
                a = p.GetAtomWithIdx(i)
                a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                a.SetNumExplicitHs(0)
                a.SetNoImplicit(False)
            p.RemoveAtom(lg.substituent)
            Chem.SanitizeMol(p)
            out.append(
                [
                    lg.id,
                    lg.relative_kcal_mol,
                    lg.position,
                    lg.ring_atom,
                    h.ring_atom,
                    h.substituent,
                    _syn_key(p),
                ]
            )
    if not out:
        raise ValueError("Attach Cl, Br or I directly to one isolated cyclohexane ring.")
    return pd.DataFrame(
        out,
        columns=[
            "chair",
            "relative_kcal_mol",
            "leaving_group",
            "alpha",
            "beta",
            "H_index",
            "product_or_reason",
        ],
    )


def chair_reduction(name, hydride="small"):
    """Model 4-alkylcyclohexanone reduction with an equatorial anchor. Small hydride often approaches axially; bulky hydride often approaches equatorially. This is a chair heuristic."""
    _choice(hydride, ["small", "bulky"])
    m = molecule(name)
    q = Chem.MolFromSmarts("O=[C;R1]1[CH2][CH2][CH;R1]([#6])[CH2][CH2]1")
    hits = m.GetSubstructMatches(q)
    if len(hits) != 1:
        raise ValueError("Use a single 4-substituted cyclohexanone, e.g. CC(C)(C)C1CCC(=O)CC1.")
    o, c, _, _, anchor, sub, *_ = hits[0]
    base = Chem.RWMol(m)
    base.GetBondBetweenAtoms(o, c).SetBondType(Chem.BondType.SINGLE)
    Chem.SanitizeMol(base)
    out = []
    for flip in (False, True):
        p = Chem.Mol(base)
        for i in (c, anchor):
            p.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
        if flip:
            p.GetAtomWithIdx(c).InvertChirality()
        Chem.AssignStereochemistry(p, cleanIt=True, force=True)
        # Compare substituents in a common traversal order, independent of input spelling.
        ring = [hits[0][i] for i in [1, 2, 3, 4, 6, 7]]
        cis = _ring_face(p, ring, c, o) == _ring_face(p, ring, anchor, sub)
        out.append(
            dict(
                product=_syn_key(p),
                relationship="cis" if cis else "trans",
                OH="axial" if cis else "equatorial",
                attack="equatorial" if cis else "axial",
                favored=cis == (hydride == "bulky"),
            )
        )
    print(
        "Small: axial attack can minimize torsional strain. Bulky: axial approach encounters 1,3-diaxial crowding. Product stability alone does not determine rate."
    )
    return pd.DataFrame(out).sort_values("favored", ascending=False, ignore_index=True)


def carbonyl_faces(name, center=None, show=True):
    """Label Re and Si for the displayed carbonyl drawing. Choose its zero-based carbon index if several exist. Clockwise priority 1→2→3 toward you is Re."""
    from rdkit.Chem import rdDepictor

    m = Chem.AddHs(molecule(name))
    choices = [a for a, b in m.GetSubstructMatches(Chem.MolFromSmarts("[CX3]=O"))]
    if center is None and len(choices) == 1:
        center = choices[0]
    if center not in choices:
        raise ValueError(f"Choose a carbonyl carbon from {choices}.")
    rdDepictor.Compute2DCoords(m)
    lig = cip_priority(m, center)
    if lig.priority.nunique() != 3:
        raise ValueError("Three distinguishable ligands are required for Re/Si.")
    ids = list(map(int, lig.atom))
    xy = m.GetConformer().GetPositions()[ids, :2]
    area = np.linalg.det(xy[1:] - xy[0])
    if abs(area) < 1e-7:
        raise ValueError("Degenerate projection.")
    for j, i in enumerate(ids, 1):
        m.GetAtomWithIdx(i).SetProp("atomNote", str(j))
    if show:
        display(Draw.MolToImage(m, size=(500, 330), highlightAtoms=[center]))
    print(
        "Drawing labels are priorities, not atom indices. Legacy CIP ranking: verify complex stereoligands."
    )
    return dict(
        carbon=center,
        priority_atoms=ids,
        front="Re" if area < 0 else "Si",
        back="Si" if area < 0 else "Re",
    )


def acyclic_addition(name, partner="C[Mg]Br", model="Felkin-Anh"):
    """Enumerate carbonyl addition faces for a chiral aldehyde and a Grignard partner. Compare Felkin-Anh, Cram or chelation. Candidates are not assigned a universal major product."""
    _choice(model, ["Felkin-Anh", "Cram", "chelation"])
    m = molecule(name)
    sites = m.GetSubstructMatches(Chem.MolFromSmarts("[CH](=O)[CX4]"))
    if len(sites) != 1:
        raise ValueError("Use one aldehyde next to a tetrahedral carbon.")
    c, o, alpha = sites[0]
    if m.GetAtomWithIdx(alpha).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
        raise ValueError("Specify the adjacent stereocenter with @ or @@.")
    donors = [
        a.GetIdx() for a in m.GetAtomWithIdx(alpha).GetNeighbors() if a.GetAtomicNum() in (7, 8, 16)
    ]
    if model == "chelation" and not donors:
        raise ValueError("This model requires a coordinating alpha heteroatom.")
    r = reaction_outcomes(m, "Grignard addition", partner)
    if not r["outcomes"]:
        raise ValueError("Check the Grignard partner and competing protic groups.")
    print(
        {
            "Felkin-Anh": "View C=O carbon toward Cα. Place the large group approximately perpendicular to the carbonyl plane. Approach obliquely away from it, near the small group. Polar substituents can change this ordering.",
            "Cram": "Draw the staggered conformer with the largest alpha substituent away from the carbonyl substituent. Compare approach from the small and medium sides.",
            "chelation": f"Consider a five-membered chelate between oxygen {o}, a coordinating metal and donor {donors}. Compare the exposed faces of this locked conformer; solvent and metal matter.",
        }[model]
    )
    if len(r["outcomes"]) != 1:
        raise ValueError("Use a single reactive carbonyl and one reagent site.")
    raw = _syn_reaction("Grignard addition", coupling_library, 2).RunReactants((m, molecule(partner)))[
        0
    ][0]
    Chem.SanitizeMol(raw)
    center = next(a for a in raw.GetAtoms() if a.HasProp("old_mapno") and a.GetIntProp("old_mapno") == 1)
    # Priorities before attack: O, alpha C, H. With the incoming group
    # pointing toward us, clockwise 1-2-3 is CCW in RDKit's 1-2-3-4 order.
    order = [
        1 if a.GetAtomicNum() == 8 else 4 if a.GetIntProp("react_idx") == 1 else 2
        for a in center.GetNeighbors()
    ] + [3]
    parity = sum(v > u for j, v in enumerate(order) for u in order[j + 1 :])
    candidates = []
    for face in ("Re", "Si"):
        variant = Chem.Mol(raw)
        atom = variant.GetAtomWithIdx(center.GetIdx())
        atom.SetChiralTag(
            Chem.ChiralType.CHI_TETRAHEDRAL_CCW
            if (face == "Re") != (parity % 2 == 1)
            else Chem.ChiralType.CHI_TETRAHEDRAL_CW
        )
        Chem.AssignStereochemistry(variant, force=True, cleanIt=True)
        x = _syn_key(variant)
        candidates.append(
            dict(
                attack=face,
                candidate=x,
                centers=Chem.FindMolChiralCenters(molecule(x), useLegacyImplementation=False),
                model=model,
            )
        )
    display(
        Draw.MolsToGridImage(
            [molecule(v["candidate"]) for v in candidates],
            legends=["Re attack", "Si attack"],
            molsPerRow=2,
        )
    )
    return pd.DataFrame(candidates)


def aldol_geometry(enolate="Z", transition="chair"):
    """Zimmerman–Traxler model for an aldol addition with a pseudo-equatorial aldehyde substituent. Open additions have no single E/Z rule."""
    _choice(enolate, ["E", "Z"])
    _choice(transition, ["chair", "open"])
    return dict(
        enolate=enolate,
        relative=("syn" if enolate == "Z" else "anti") if transition == "chair" else "undetermined",
        explanation=(
            "Compare the alpha substituent and beta OH. Closed six-membered chair minimizes axial crowding. No absolute face assigned."
            if transition == "chair"
            else "Open geometry lacks the cyclic constraint. Consider reagent, substrate and solvent."
        ),
    )


_protect_map = {
    "TBS ether": (
        "[O][Si](C)(C)C(C)(C)C",
        "TBS deprotection",
        "fluoride acid",
        "strong acid, fluoride; steric effects matter",
    ),
    "benzyl ether": (
        "[CX4][O]Cc1ccccc1",
        "benzyl deprotection",
        "hydrogenolysis",
        "other reducible groups",
    ),
    "Boc": ("NC(=O)OC(C)(C)C", "Boc deprotection", "acid", "acid-sensitive groups"),
    "Cbz": ("NC(=O)OCc1ccccc1", "Cbz deprotection", "hydrogenolysis", "benzyl ethers, alkenes"),
    "Fmoc": ("NC(=O)OCC1c2ccccc2-c2ccccc21", "Fmoc deprotection", "base", "other base-sensitive groups"),
    "acetal / ketal": ("[CX4]1OCCO1", "cyclic acetal or ketal deprotection", "acid", "acid and water"),
    "acetate": ("[CX4]OC(=O)C", "acetyl alcohol deprotection", "base acid", "ester hydrolysis"),
    "THP ether": ("[CX4]OC1OCCCC1", "THP alcohol deprotection", "acid", "acid-sensitive groups"),
    "benzyl ester": (
        "C(=O)OCc1ccccc1",
        "benzyl ester deprotection",
        "hydrogenolysis",
        "other reducible groups",
    ),
}


def protection_review(name, trigger="acid"):
    """Screen protected sites for possible co-removal under acid, base, fluoride or hydrogenolysis. A missing warning is not proof of stability."""
    _choice(trigger, ["acid", "base", "fluoride", "hydrogenolysis"])
    m = molecule(name)
    rows = []
    for group, (query, remove, risk, note) in _protect_map.items():
        for match in m.GetSubstructMatches(Chem.MolFromSmarts(query)):
            rows.append((group, match, trigger in risk.split(), remove, note))
    if trigger == "hydrogenolysis" and m.HasSubstructMatch(Chem.MolFromSmarts("C=C")):
        print("Review competing alkene hydrogenation.")
    if sum(r[2] for r in rows) > 1:
        print("Several sites may react together. Choose an orthogonal pair or change the order.")
    if not rows:
        print("No protected site matched this limited group panel.")
    return pd.DataFrame(rows, columns=["group", "atoms", "at_risk", "removal", "review"])


def sequence_review(structures, steps):
    """Check a proposed route step by step. Supply one more SMILES than steps. A coupling step is (reaction, partner); put the carried structure first unless the template requires reversing inputs."""
    if (
        isinstance(steps, str)
        or isinstance(structures, str)
        or len(structures) != len(steps) + 1
        or not steps
    ):
        raise ValueError("Provide a starting structure and one product per step.")
    out = []
    for i, (a, z, step) in enumerate(zip(structures, structures[1:], steps), 1):
        rx, b = _parse_multistep_item(step)
        r = reaction_outcomes(a, rx, b, explain=True)
        if b and not r["outcomes"] and not r["blocked"]:
            r = reaction_outcomes(b, rx, a, explain=True)
        goal = _syn_key(molecule(z))
        options = [
            (_stereo_check(sm, goal), item["label"])
            for item in r["ranked_outcomes"]
            for sm in item["products"]
        ]
        order = [
            "exact_match",
            "stereochemistry_unspecified",
            "stereochemistry_mismatch",
            "connectivity_mismatch",
        ]
        status, label = min(
            options,
            key=lambda x: order.index(x[0]),
            default=("blocked" if r["blocked"] else "no match", "—"),
        )
        review = (
            "; ".join(map(str, r["blocked_reasons"]))
            or r["selectivity"]
            or r["stereochemistry"]
            or "Check functional-group tolerance."
        )
        if r["hit_match_cap"] or r["invalid_outcomes"]:
            review = "Incomplete enumeration. " + review
        out.append((i, rx, status, label, len(r["outcomes"]), review))
    print(
        "Each stated input is tested independently. An exact graph match is not evidence for yield or selectivity."
    )
    return pd.DataFrame(
        out, columns=["step", "reaction", "status", "rank", "alternatives_including_match", "review"]
    )


_metal_steps = {
    "oxidative addition": (2, 2, 2, "M inserts into A–B; two M–ligand bonds replace A–B."),
    "reductive elimination": (-2, -2, -2, "Couple two cis ligands, release A–B and reduce the metal."),
    "transmetalation": (0, 0, 0, "Transfer an organic group between metals; assumes X-for-X exchange."),
    "migratory insertion": (0, -1, -2, "A coordinated alkene inserts into M–R. R and M add syn."),
    "beta-hydride elimination": (
        0,
        1,
        2,
        "A syn-coplanar beta H transfers to an open metal site; alkene stays bound.",
    ),
    "association": (0, 1, 2, "Bind a neutral two-electron ligand."),
    "dissociation": (0, -1, -2, "Lose a neutral two-electron ligand."),
}


def metal_cycle(cycle="Suzuki", oxidation=0, coordination=2, electrons=14, steps=None):
    """Track formal oxidation state, coordination number and electron count for simplified Pd cycles. Select Suzuki, Stille, Negishi, Kumada, Sonogashira, Heck or supply a list of elementary steps."""
    if steps is None:
        _choice(cycle, ["Suzuki", "Stille", "Negishi", "Kumada", "Sonogashira", "Heck"])
        steps = (
            ["oxidative addition", "transmetalation", "reductive elimination"]
            if cycle != "Heck"
            else [
                "oxidative addition",
                "dissociation",
                "association",
                "migratory insertion",
                "beta-hydride elimination",
                "dissociation",
                "reductive elimination",
                "association",
            ]
        )
    if not isinstance(steps, (list, tuple)):
        raise ValueError("Supply a list of steps.")
    if type(oxidation) != int:
        raise ValueError("Provide an integer oxidation state.")
    state = np.array(
        [oxidation, _syn_size(coordination, "coordination", 0), _syn_size(electrons, "electrons", 0)]
    )
    rows = [("start", *state, "Formal counts; ligands treated as monodentate.")]
    for s in steps:
        a, b, c, why = _metal_steps[_choice(s, _metal_steps)]
        state += np.array([a, b, c])
        if state[1] < 0 or state[2] < 0:
            raise ValueError("Negative coordination or electron count. Recheck the starting complex.")
        if state[2] > 18:
            why += " Check crowding or ligand loss (>18 e)."
        rows.append((s, *state, why))
    print(
        "Formal model only. Heck: association binds alkene, then regenerates ligand; base removes HX. Other cycles omit partner activation and ligand exchanges."
    )
    return pd.DataFrame(rows, columns=["step", "oxidation", "coordination", "electrons", "reason"])


def mechanism_arrows(smiles, process="SN2", site=1, show=True):
    """Generate the key electron shifts for a matching site, numbered from 1. Use dot-separated inputs. SN2 and carbonyl addition require a separate anionic donor. Use atom indices from this panel."""
    parse = Chem.SmilesParserParams()
    parse.removeHs = False
    m = Chem.MolFromSmiles(smiles, parse)
    if m is None:
        raise ValueError("Enter valid SMILES for all participants.")
    rules = {
        "SN2": (
            "[CX4;!H0][Br,Cl,I].[O,N,S,C,F,Cl,Br,I;-1]",
            [(2, 0), ((0, 1), 1)],
            "Backside displacement: form Nu–C as C–X breaks; invert a defined center.",
        ),
        "carbonyl addition": (
            "[CX3]=O.[O,N,S,C;-1]",
            [(2, 0), ((0, 1), 1)],
            "Attack carbonyl C and shift the pi pair to O. Protonation is a separate step.",
        ),
        "Diels-Alder": (
            "C=C-C=C.C=C",
            [((0, 1), (1, 2)), ((2, 3), (3, 4)), ((4, 5), (5, 0))],
            "Three simultaneous shifts. Verify s-cis geometry and approach face.",
        ),
        "Claisen": (
            "C=COCC=C",
            [((0, 1), (0, 5)), ((4, 5), (3, 4)), ((2, 3), (1, 2))],
            "The O–allyl bond breaks while a carbonyl and a new C–C bond form.",
        ),
        "Cope": (
            "C=CCCC=C",
            [((0, 1), (0, 5)), ((4, 5), (3, 4)), ((2, 3), (1, 2))],
            "Concerted [3,3] rearrangement; compare chair and boat conformers.",
        ),
        "radical initiation": (
            "[Br,Cl]-[Br,Cl]",
            [((0, 1), 0), ((0, 1), 1)],
            "Homolysis: one electron goes to each halogen.",
        ),
        "radical abstraction": (
            "[CX4]-[#1].[Br,Cl;X0]",
            [(2, (1, 2)), ((0, 1), (1, 2)), ((0, 1), 0)],
            "Show the abstracted H explicitly. One radical is consumed and another formed.",
        ),
    }
    query, moves, why = rules[_choice(process, rules)]
    fr = {i: j for j, frag in enumerate(Chem.GetMolFrags(m)) for i in frag}
    matches = [
        ids
        for ids in m.GetSubstructMatches(Chem.MolFromSmarts(query))
        if "." not in query or fr[ids[0]] != fr[ids[-1]]
    ]
    if not 1 <= _syn_size(site, "site", 1) <= len(matches):
        raise ValueError(f"{len(matches)} matching site(s). Check the reactants and site number.")
    ids = matches[site - 1]

    def point(v):
        return ids[v] if isinstance(v, int) else tuple(ids[j] for j in v)

    arrows = [(point(a), point(b), 0.38 if k % 2 == 0 else -0.38) for k, (a, b) in enumerate(moves)]
    radical = process.startswith("radical")
    if show:
        draw_mechanism(smiles, arrows, True, process, single_electron=radical)
    print(f"Site {site} of {len(matches)}. {why}")
    return pd.DataFrame(
        [(a, b, 1 if radical else 2) for a, b, _ in arrows],
        columns=["source", "destination", "electrons"],
    )


def gc_analysis(peaks, show=True):
    """GC rows: (label, retention_min, integrated_area, baseline_width_min, response_per_unit). Normalize area divided by response. Resolution below 1.5 flags possible overlap."""
    if not peaks:
        raise ValueError("Supply at least one peak.")
    rows = sorted(
        [(str(s), _nonneg(t), _nonneg(a), _positive(w), _positive(r)) for s, t, a, w, r in peaks],
        key=lambda x: x[1],
    )
    df = pd.DataFrame(rows, columns=["peak", "minutes", "area", "width", "response"])
    amount = df.area / df.response
    if amount.sum() <= 0:
        raise ValueError("At least one area must be positive.")
    df["normalized_pct"] = 100 * amount / amount.sum()
    df["resolution_previous"] = 2 * df.minutes.diff() / (df.width + df.width.shift())
    if (df.resolution_previous < 1.5).any():
        print("Check unresolved peaks and integration boundaries.")
    if show:
        fig, ax = _subplots(figsize=(8, 3))
        ax.bar(df.minutes, df.normalized_pct, width=df.width * 0.65, color="#00746c")
        ax.set(xlabel="Retention time / min", ylabel="Corrected area / %",
               title="Peak summary · not a raw chromatogram")
        _show(fig)
    print(
        "Only detected, integrated peaks are represented. Equal response factors give area %, not absolute purity."
    )
    return df


def melting_range(observed, reference):
    """Compare two (onset, clear point) ranges in °C. A depressed or broad range can suggest impurities; it is not a purity percentage."""

    def pair(x):
        lo, hi = (_lab_number(t, "temperature") for t in x)
        if hi < lo:
            raise ValueError("Clear point cannot precede onset.")
        return lo, hi

    a, b = pair(observed)
    c, d = pair(reference)
    return dict(
        span_C=b - a,
        onset_shift_C=a - c,
        overlap=max(a, c) <= min(b, d),
        broader=b - a > d - c,
        review="Check sample dryness, heating rate, calibration and polymorphism. Confirm identity independently.",
    )


def lab_schedule(tasks, period_minutes=240, reserve=20):
    """Plan ordered (task, minutes) blocks across lab periods with cleanup time reserved. No task is split. Mark safe stopping points with your instructor."""
    capacity = _positive(period_minutes) - _nonneg(reserve)
    out = []
    period = 1
    used = 0
    for label, duration in tasks:
        duration = _positive(duration)
        if duration > capacity:
            raise ValueError(f"{label} cannot fit. Review the plan before scheduling.")
        if used + duration > capacity:
            period += 1
            used = 0
        out.append((period, label, used, used + duration, capacity - used - duration))
        used += duration
    return pd.DataFrame(out, columns=["period", "task", "start_min", "finish_min", "available_min"])


def rescale_procedure(original_mmol, target_mmol, amounts):
    """Scale a table of (label, value, unit) by the substrate mmol ratio. Quantities only: never scale time, temperature, workup or apparatus linearly."""
    scale = _positive(target_mmol) / _positive(original_mmol)
    return pd.DataFrame(
        [
            (s, _nonneg(v), _choice(unit, ["mg", "g", "mL", "µL", "uL", "mmol", "mol", "L"]), v * scale)
            for s, v, unit in amounts
        ],
        columns=["item", "original", "unit", "scaled"],
    )


def lab_review(topic="extraction"):
    """Practice prompts for techniques, literature adaptation and written or oral reporting. Compare your answer with the checkpoint and your lab manual."""
    cards = {
        "reflux": (
            "What stays constant?",
            "Boiling solvent returns from the condenser. Check solvent identity, cooling and loss; reflux alone does not establish completion.",
        ),
        "distillation": (
            "What separates the fractions?",
            "Use volatility, head temperature and fraction data. Compare simple and fractional methods. A plateau alone cannot exclude an azeotrope.",
        ),
        "recrystallization": (
            "Why can purity increase while recovery falls?",
            "Compare hot and cold solubility, mother liquor losses and impurity solubility. Check recovery against the dry mass and melting range.",
        ),
        "extraction": (
            "Which layer contains the product?",
            "Use density and an independent layer test. Check pH versus pKa before applying a neutral partition coefficient. Track both layers.",
        ),
        "TLC": (
            "What does one spot prove?",
            "Compare lanes, a co-spot and an appropriate stain. A single spot may hide co-elution. Measure distances from the same baseline.",
        ),
        "literature": (
            "What did the publication leave unspecified?",
            "Record source, scale, concentration, equivalents and observations. Distinguish stated details from proposed changes. Review monitoring, workup, isolation and storage with the instructor.",
        ),
        "notebook": (
            "Could a colleague reconstruct the experiment?",
            "Date each entry. Record actual quantities, deviations, timed observations, sample IDs, raw file names and calculations. Separate interpretation from observations.",
        ),
        "written": (
            "How will you support the structure and purity claims?",
            "State the objective, scheme, limiting reagent, isolated yield, spectral assignments with units, comparison to cited data, anomalies and uncertainty. Document AI use as required by the syllabus.",
        ),
        "oral": (
            "How would you explain an unexpected result?",
            "Give the question and route, show the key observation, compare predictions with data, discuss one alternative explanation and propose a discriminating check.",
        ),
    }
    return pd.DataFrame(
        [(k, *cards[k]) for k in (cards if topic == "all" else [_choice(topic, cards)])],
        columns=["topic", "prompt", "checkpoint"],
    )


_course_examples = {
    "pericyclic_rules": 'family="electrocyclic", electrons=6',
    "frontier_phases": "4",
    "diels_alder": '"C=CC=C", "C/C=C/C"',
    "radical_sites": '"CCC", "Br"',
    "trans_diaxial": '"C[C@H]1CCCC[C@@H]1Br"',
    "chair_reduction": '"CC(C)(C)C1CCC(=O)CC1"',
    "carbonyl_faces": '"CCC=O"',
    "acyclic_addition": '"C[C@H](CC)C=O"',
    "aldol_geometry": '"Z"',
    "protection_review": '"CC(C)(C)OC(=O)NCCO[Si](C)(C)C(C)(C)C", "fluoride"',
    "sequence_review": '["CCO","CC=O","CC(=O)O"], ["primary alcohol to aldehyde","aldehyde to carboxylic acid"]',
    "metal_cycle": '"Heck"',
    "mechanism_arrows": '"CCBr.[OH-]", "SN2"',
    "gc_analysis": '[("A",2.1,80,0.3,2),("B",3.2,20,0.4,1)]',
    "melting_range": "[109,114], [114,115]",
    "lab_schedule": '[("Setup and reaction",140),("Isolation",65),("Purification",80),("Analysis",45)]',
    "rescale_procedure": '5, 2, [("substrate",0.5,"g"),("solvent",10,"mL")]',
    "lab_review": '"extraction"',
    "course_quiz": "5, interactive=False, seed=42",
    "course_checks": "",
    "course_map": "",
    "course_reaction": '"Sonogashira coupling"',
}
_course_topics = {
    "Start here · learning outcomes": ("course_map", "course_checks", "course_quiz"),
    "Predict · reagents and competing pathways": (
        "predict_reaction",
        "generate_mechanism",
        "reagent_reference",
        "stereochemical_pathway",
        "explain_product",
        "trans_diaxial",
    ),
    "Verify · formula, combustion and balance": (
        "formula_analysis",
        "solve_spectra",
        "degrees_of_unsaturation",
        "combustion_analysis",
        "verify_smiles",
        "check_balance",
        "balance_reaction",
    ),
    "28 · Retrosynthesis and route analysis": (
        "plan_retrosynthesis",
        "solve_synthesis_puzzle",
        "sequence_review",
        "retrosynthesis",
        "retrosynthesis_tree",
        "plan_synthesis",
        "synthesis_route_table",
        "structure_difference",
    ),
    "23 · Chemoselectivity and protection": (
        "protection_review",
        "compatibility_report",
        "compare_reactions",
        "possible_reactions",
        "course_reaction",
    ),
    "24 & 37 · Polar and radical selectivity": (
        "radical_sites",
        "explain_product",
        "aromatic_directing",
        "enolate_sites",
        "reactive_sites",
        "mechanism_arrows",
    ),
    "32 · Cyclic stereoselectivity": (
        "chair_reduction",
        "trans_diaxial",
        "chair_analysis",
        "axial_equatorial",
        "stereoisomers",
        "assign_rs",
    ),
    "33 · Acyclic stereoselectivity": (
        "acyclic_addition",
        "carbonyl_faces",
        "aldol_geometry",
        "newman_projection",
        "assign_ez",
        "cip_priority",
    ),
    "34 & 35 · Pericyclic reactions": (
        "pericyclic_rules",
        "frontier_phases",
        "diels_alder",
        "course_reaction",
        "mechanism_arrows",
        "huckel",
    ),
    "40 · Organometallic reactions": (
        "course_reaction",
        "metal_cycle",
        "coupling",
        "compatibility_report",
        "reaction_info",
    ),
    "Mechanisms · electron flow": ("mechanism_arrows", "mechanism", "draw_mechanism", "atom_indices"),
    "Lab · methods, planning and reporting": (
        "lab_review",
        "rescale_procedure",
        "lab_schedule",
        "reaction_table",
        "overall_yield",
        "tlc_plate",
        "extraction_efficiency",
        "recovery",
        "purity_correction",
    ),
    "Lab · identity and purity": (
        "gc_analysis",
        "melting_range",
        "spectral_consistency",
        "nmr_report",
        "ir_compare",
        "isotope_pattern",
        "mass_spec",
        "formula_from_mass",
        "chromatography_resolution",
    ),
    "Practice and validation": (
        "course_quiz",
        "course_checks",
        "synthesis_quiz",
        "mechanism_quiz",
        "stereochemistry_quiz",
        "spectroscopy_quiz",
    ),
}


def course_map():
    """Map the ten CHMC42 Winter 2026 learning outcomes to tools and tasks that still require independent judgment or lab work."""
    return pd.DataFrame(
        [
            (
                "Selectivity",
                "Ch 23, 24, 32, 33, 37 · compare_reactions, radical_sites, trans_diaxial, acyclic_addition",
                "Explain why the closest alternative loses. Check conformations and conditions.",
            ),
            (
                "Pericyclic and organometallic products",
                "Ch 34, 35, 40 · pericyclic_rules, diels_alder, course_reaction, metal_cycle",
                "Check geometry, substrate scope, catalyst and competing pathways.",
            ),
            (
                "Curved arrows",
                "mechanism_arrows, mechanism, draw_mechanism",
                "Account for every electron, formal charge, intermediate and workup.",
            ),
            (
                "Design syntheses",
                "Ch 28 · Retro and Synthesis tabs, sequence_review",
                "Choose available precursors and justify each stereochemical decision.",
            ),
            (
                "Literature analysis",
                "sequence_review, protection_review, compatibility_report",
                "Compare the paper’s evidence, selectivity and actual conditions.",
            ),
            (
                "Practical techniques",
                "lab_review, tlc_plate, extraction_efficiency",
                "Practise reflux, distillation, recrystallization, extraction and TLC in the lab.",
            ),
            (
                "Adapt a procedure",
                "rescale_procedure, reaction_table, lab_review",
                "Check omissions, concentrations, apparatus, monitoring and purification.",
            ),
            (
                "Characterization",
                "gc_analysis, melting_range, nmr_report, ir_compare, mass_spec",
                "Collect real data, assess uncertainty and rule out alternative structures.",
            ),
            (
                "Manage lab time",
                "lab_schedule, overall_yield",
                "Confirm stopping points, sample storage and equipment schedules.",
            ),
            (
                "Report results",
                "lab_review: written, notebook and oral; Export HTML",
                "Interpret your own data, cite sources, document AI use and practise presenting.",
            ),
        ],
        columns=["outcome", "tools", "your_task"],
        index=range(1, 11),
    )


_course_pairs = {
    "Sonogashira coupling": ("Brc1ccccc1", "C#CC"),
    "Suzuki coupling": ("Brc1ccccc1", "OB(O)c1ccccc1"),
    "Heck coupling": ("Brc1ccccc1", "C=CC(=O)OC"),
    "Negishi coupling": ("Brc1ccccc1", "CC[Zn]Cl"),
    "Kumada coupling": ("Brc1ccccc1", "CC[Mg]Br"),
    "Stille coupling": ("Brc1ccccc1", "C=C[Sn](C)(C)C"),
    "organolithium addition": ("CC=O", "C[Li]"),
    "organolithium formation": ("Brc1ccccc1", None),
    "Gilman conjugate addition": ("C=CC(C)=O", "C[Cu-]C"),
    "Gilman substitution": ("CCBr", "C[Cu-]C"),
    "Grignard addition": ("CC=O", "CC[Mg]Br"),
    "Diels-Alder": ("C=CC=C", "C/C=C/C"),
    "Cope rearrangement": ("C=CC(C)CC=C", None),
    "Claisen rearrangement": ("C=COCC=C", None),
    "thermal 4pi closure": ("C/C=C/C=C/C", None),
    "photochemical 4pi closure": ("C/C=C/C=C/C", None),
    "thermal 6pi closure": (r"C/C=C/C=C\C=C\C", None),
    "photochemical 6pi closure": (r"C/C=C/C=C\C=C\C", None),
    "4pi ring opening": ("C1C=CC1", None),
    "6pi ring opening": ("C1C=CC=CC1", None),
    "photochemical 2+2": ("C=C", "C=C"),
    "radical bromination": ("CCC", None),
    "radical chlorination": ("CCC", None),
    "Fmoc amine protection": ("CCN", None),
    "Fmoc deprotection": ("CCNC(=O)OCC1c2ccccc2-c2ccccc21", None),
}


def course_reaction(reaction="Sonogashira coupling", name=None, second=None, show=True):
    """Choose a reaction. Leave the molecule fields blank to run its example, or supply all required inputs in template order. Use covalent organometallic SMILES; omit the cuprate counterion."""
    if name is None:
        if second is not None or reaction not in _course_pairs:
            raise ValueError(
                "Enter all required reactants, or leave both fields blank for a course example."
            )
        name, second = _course_pairs[reaction]
    if show:
        print("Inputs:", name, second or "")
        explain_product(name, reaction, second)
    r = reaction_outcomes(name, reaction, second)
    if r["blocked"]:
        print(r["blocked_reasons"])
    if not r["outcomes"]:
        print("No products. Check substrate scope, partner order and functional groups.")
    return pd.DataFrame(r["ranked_outcomes"])


def course_quiz(n=5, *, interactive=True, seed=None):
    """Original CHMC42 revision prompts. Use interactive=False for a reproducible table with answers and explanations."""
    cards = [
        (
            "A proposed disconnection gives the right skeleton but undefined target chirality. Verified?",
            ["No", "Yes"],
            "No",
            "A forward connectivity match does not prove stereocontrol.",
        ),
        (
            "Which cleavage reveals a carbonyl and carbon nucleophile in a secondary alcohol?",
            ["Break the new C–C bond at the carbinol", "Break an unrelated C–H bond"],
            "Break the new C–C bond at the carbinol",
            "One fragment becomes the aldehyde; the other is a nucleophile equivalent.",
        ),
        (
            "Which carbamate is normally base labile?",
            ["Fmoc", "Cbz", "Boc"],
            "Fmoc",
            "Fmoc cleavage proceeds by base-promoted elimination.",
        ),
        (
            "Which pair risks co-removal under acid?",
            ["Boc and acetal", "Fmoc and benzyl ether"],
            "Boc and acetal",
            "Boc and acetals can both be acid labile.",
        ),
        (
            "Where does a basic nucleophile usually open an unsymmetrical aliphatic epoxide?",
            ["Less hindered end", "More hindered end"],
            "Less hindered end",
            "Backside displacement favors access and inverts the attacked site.",
        ),
        (
            "Why is bromination typically more selective than chlorination?",
            ["Later H-abstraction transition state", "No radical intermediate"],
            "Later H-abstraction transition state",
            "Endothermic H abstraction is more sensitive to radical stability.",
        ),
        (
            "Which chair can undergo a normal cyclohexyl E2?",
            ["Axial X and anti axial beta H", "Equatorial X and equatorial H"],
            "Axial X and anti axial beta H",
            "An anti-periplanar geometry aligns the reacting orbitals.",
        ),
        (
            "What happens to the up/down face in a chair flip?",
            ["Preserved", "Reversed"],
            "Preserved",
            "Axial and equatorial interchange, not configuration.",
        ),
        (
            "A closed chair aldol from a Z enolate usually favors?",
            ["syn", "anti"],
            "syn",
            "The aldehyde substituent is placed pseudo-equatorial.",
        ),
        (
            "Which observation favors considering chelation control?",
            ["An alpha donor and coordinating metal", "No available Lewis base"],
            "An alpha donor and coordinating metal",
            "Binding both oxygens can constrain rotation and change the preferred face.",
        ),
        (
            "In a drawing, 1 → 2 → 3 runs clockwise at a trigonal center. Which face is visible?",
            ["Re", "Si"],
            "Re",
            "Prioritize the three ligands first.",
        ),
        (
            "Thermal 6π closure?",
            ["disrotatory", "conrotatory"],
            "disrotatory",
            "The ground-state HOMO has matching terminal phases.",
        ),
        (
            "Photochemical 4π closure?",
            ["disrotatory", "conrotatory"],
            "disrotatory",
            "Excitation reverses the thermal selection rule.",
        ),
        (
            "Thermal suprafacial/suprafacial [2+2]?",
            ["Symmetry forbidden", "Symmetry allowed"],
            "Symmetry forbidden",
            "Four electrons require an odd antarafacial count in the concerted thermal model.",
        ),
        (
            "A cis dienophile gives what relative configuration in a concerted Diels–Alder?",
            ["cis", "trans"],
            "cis",
            "Both components react suprafacially.",
        ),
        (
            "Allyl vinyl ether rearranges by which pathway?",
            ["Claisen [3,3]", "Claisen condensation"],
            "Claisen [3,3]",
            "A concerted six-electron shift forms an unsaturated carbonyl.",
        ),
        (
            "Which pairing describes Sonogashira coupling?",
            ["Aryl halide + terminal alkyne", "Aryl halide + organozinc"],
            "Aryl halide + terminal alkyne",
            "An organozinc partner instead suggests Negishi.",
        ),
        (
            "Which step raises formal Pd oxidation state by two?",
            ["Oxidative addition", "Reductive elimination", "Ligand loss"],
            "Oxidative addition",
            "Two new X-type ligands are formed.",
        ),
        (
            "Which geometry favors beta-hydride elimination?",
            ["Syn-coplanar", "Anti-periplanar only"],
            "Syn-coplanar",
            "Metal, alpha carbon, beta carbon and H align with an open site.",
        ),
        (
            "A single TLC spot proves purity?",
            ["No", "Yes"],
            "No",
            "Two compounds can co-elute or one may be invisible.",
        ),
        (
            "Can uncorrected GC area always give mass percent?",
            ["No", "Yes"],
            "No",
            "Detector response and undetected material matter.",
        ),
        (
            "Two consecutive steps each give 80%. Overall yield?",
            ["64%", "80%", "160%"],
            "64%",
            "Multiply isolated fractions, not percentages.",
        ),
    ]
    return _quiz(cards, n, interactive, seed)


_course_references = [
    ("23", "PCC primary alcohol oxidation", "CCO", None, "CC=O"),
    ("23", "PCC secondary alcohol oxidation", "CC(O)CCO", None, None),
    ("23", "NaBH4 ketone reduction", "CC(=O)OC", None, None),
    ("23", "Fmoc deprotection", "CCNC(=O)OCC1c2ccccc2-c2ccccc21", None, "CCN"),
    ("24", "anti-Markovnikov HBr addition", "CC=C", None, "CCCBr"),
    ("24", "epoxide reduction", "CC1CO1", None, "CC(O)C"),
    ("37", "radical bromination", "CC", None, "CCBr"),
    ("37", "radical chlorination", "CC", None, "CCCl"),
    ("34", "Diels-Alder", "C=CC=C", "C/C=C/C", "C[C@H]1CC=CC[C@@H]1C"),
    ("34", "Diels-Alder", "C=CC=C", "C/C=C\\C", "C[C@H]1CC=CC[C@H]1C"),
    ("34", "photochemical 2+2", "C=C", "C=C", "C1CCC1"),
    ("35", "Claisen rearrangement", "C=COCC=C", None, "O=CCCC=C"),
    ("35", "Cope rearrangement", "C=CC(C)CC=C", None, "CC=CCCC=C"),
    ("35", "thermal 4pi closure", "C/C=C/C=C/C", None, "C[C@H]1C=C[C@@H]1C"),
    ("35", "photochemical 4pi closure", "C/C=C/C=C/C", None, "C[C@H]1C=C[C@H]1C"),
    # E,Z,E permits terminal overlap. All-E needs isomerization before closure.
    ("35", "thermal 6pi closure", r"C/C=C/C=C\C=C\C", None, "C[C@H]1C=CC=C[C@H]1C"),
    ("35", "photochemical 6pi closure", r"C/C=C/C=C\C=C\C", None, "C[C@H]1C=CC=C[C@@H]1C"),
    ("35", "thermal 6pi closure", "C/C=C/C=C/C=C/C", None, None),
    ("35", "photochemical 6pi closure", "C/C=C/C=C/C=C/C", None, None),
    ("35", "6pi ring opening", "C1C=CC=CC1", None, "C=CC=CC=C"),
    ("35", "4pi ring opening", "C1C=CC1", None, "C=CC=C"),
    ("40", "Heck coupling", "Brc1ccccc1", "C=CC(=O)OC", "COC(=O)/C=C/c1ccccc1"),
    ("40", "Sonogashira coupling", "Brc1ccccc1", "C#CC", "CC#Cc1ccccc1"),
    ("40", "Negishi coupling", "Brc1ccccc1", "CC[Zn]Cl", "CCc1ccccc1"),
    ("40", "Stille coupling", "Brc1ccccc1", "C=C[Sn](C)(C)C", "C=Cc1ccccc1"),
    ("40", "Kumada coupling", "Brc1ccccc1", "CC[Mg]Br", "CCc1ccccc1"),
    ("40", "Gilman conjugate addition", "C=CC(C)=O", "C[Cu-]C", "CCCC(C)=O"),
    ("40", "Gilman substitution", "CCBr", "C[Cu-]C", "CCC"),
    ("40", "organolithium addition", "CC=O", "C[Li]", "CC(C)O"),
    ("40", "organolithium addition", "OCCC=O", "C[Li]", None),
]


def course_checks(cases=None):
    """Run original checks, or supply rows (label, reaction, input, partner or None, expected SMILES or None). Requires exact isomer among candidates, or no match for None. Does not grade written reasoning."""
    rows = []

    def record(topic, test, ok, observed):
        rows.append((topic, test, bool(ok), str(observed)))

    for label, rx, a, b, goal in (_course_references if cases is None else cases):
        try:
            inputs = [Chem.MolFromSmiles(x) if x is not None else None for x in (a, b, goal)]
            if any(x is not None and m is None for x, m in zip((a, b, goal), inputs)):
                raise ValueError("Use SMILES.")
            result = reaction_outcomes(inputs[0], rx, inputs[1])
            hits = result["outcomes"]
            ok = not hits if goal is None else any(_syn_key(inputs[2]) in group for group in hits)
            record(
                label,
                rx + " · " + a + " → " + str(goal),
                ok and not result["invalid_outcomes"] and not result["hit_match_cap"],
                hits,
            )
        except (ValueError, TypeError, RuntimeError) as e:
            record(label, rx, False, e)
    if cases is None:
        import contextlib, io

        def expect(topic, label, actual, want):
            record(topic, label, actual == want, actual)

        with contextlib.redirect_stdout(io.StringIO()):
            expect(
                "28",
                "Forward-checked aryl alkyne disconnection",
                any(
                    r["forward_status"] == "exact_match"
                    and r["forward_reaction"] == "Sonogashira coupling"
                    for r in retrosynthesis("CC#Cc1ccccc1", return_details=True)
                ),
                True,
            )
            expect(
                "23",
                "Fluoride flags TBS only",
                int(protection_review("CC(C)(C)OC(=O)NCCO[Si](C)(C)C(C)(C)C", "fluoride").at_risk.sum()),
                1,
            )
            expect(
                "24",
                "Hydration major product",
                reaction_outcomes("CC=C", "alkene hydration")["major_outcomes"],
                [("CC(C)O",)],
            )
            expect(
                "37", "Propane primary H count", int(radical_sites("CCC").query("site=='1°'").H.sum()), 6
            )
            for reagent, face in [("small", "trans"), ("bulky", "cis")]:
                expect(
                    "32",
                    reagent + " hydride model",
                    chair_reduction("CC(C)(C)C1CCC(=O)CC1", reagent).iloc[0].relationship,
                    face,
                )
            expect(
                "32",
                "Trans-1,2 methyl blocks one beta H",
                int(trans_diaxial("C[C@H]1CCCC[C@@H]1Br").beta.notna().sum()),
                1,
            )
            for e, r in [("E", "anti"), ("Z", "syn")]:
                expect("33", e + " chair aldol", aldol_geometry(e)["relative"], r)
            expect("33", "Open aldol", aldol_geometry("Z", "open")["relative"], "undetermined")
            expect(
                "33",
                "Propanal carbonyl priorities",
                carbonyl_faces("CCC=O", show=False)["priority_atoms"][:2],
                [3, 1],
            )
            expect("34", "Thermal [2+2]", pericyclic_rules("cycloaddition", 4)["allowed"], False)
            expect("35", "Thermal [3,3]", pericyclic_rules("sigmatropic", 6)["allowed"], True)
            expect(
                "34",
                "Trans dienophile excludes cis",
                len(reaction_outcomes("C=CC=C", "Diels-Alder", "C/C=C/C")["outcomes"]),
                2,
            )
            expect("40", "Pd bookkeeping", metal_cycle("Heck").iloc[-1, 1:4].tolist(), [0, 2, 14])
            expect("Arrows", "SN2 shifts", len(mechanism_arrows("CCBr.[OH-]", show=False)), 2)
            expect(
                "Lab",
                "GC response correction",
                gc_analysis([("a", 1, 2, 0.2, 2), ("b", 2, 1, 0.2, 1)], False).normalized_pct.tolist(),
                [50.0, 50.0],
            )
            expect(
                "Lab", "Period capacity", lab_schedule([("a", 165), ("b", 65)]).period.tolist(), [1, 2]
            )
            expect(
                "Lab", "Scale factor", rescale_procedure(2, 3, [("sample", 2, "g")]).scaled.iloc[0], 3
            )
            expect("Lab", "Depressed onset", melting_range([95, 100], [100, 102])["onset_shift_C"], -5)
    return pd.DataFrame(rows, columns=["topic", "test", "passed", "observed"])


for _key, _args in _course_examples.items():
    _tool_examples[_key] = ("CHMC42", f"{_key}({_args})")
