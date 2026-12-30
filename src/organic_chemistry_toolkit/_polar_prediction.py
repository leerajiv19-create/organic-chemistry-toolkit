"""Couple named conditions to bounded graph search. Never promote an intermediate by mass."""

import json
from itertools import product
from functools import lru_cache

from rdkit import Chem

from ._acyl_exchange import _ALKYL_ESTER, _ether_oxygens
from ._electronic import _orbital_sites
from ._exam_workups import _row
from ._ionic_reagent import _anions
from ._reactivity import _acyl_spectators

_ACTIVE = {key: ion for ion, key in _anions.items()}
_ACTIVE.update({"NaNH2": "[NH2-]", "NaOtBu": "CC(C)(C)[O-]", "HBr": "Br", "HCl": "Cl"})
_ACYL = "acyl chloride + nucleophile"
_SHIFT = "carbocation rearrangement"
_SULFONATE = Chem.MolFromSmarts("[CX4]-[O;X2]-S(=O)(=O)-[#6]")
_NEW = {"NaCCH": "ethynyl", "NaI": "iodide", "NaBr": "bromide", "NaNH2": "amine"}


def _register(add, partners):
    add(_SHIFT, "rearrangement", "Move an adjacent C–H or C–C pair into the empty carbon orbital.",
        "One formal 1,2 shift of a drawn hydrocarbon cation. No capture or product ratio.",
        "C[CH+]C(C)C", "hydride shift", "alkyl shift")
    for label, substrate in [("NaI|sodium iodide", "CCCBr"), ("NaBr|sodium bromide", "CCCl"),
                             ("NaCCH|sodium acetylide|sodium ethynide|NaC#CH", "CCCBr")]:
        name = label.split("|")[0]
        add(label, "polar displacement", "The anion attacks the carbon opposite its leaving group.",
            "One simple methyl or primary halide; iodide and bromide also displace selected alkyl "
            "sulfonates. Halide exchange is reversible; "
            "acetylide requires a compatible dry medium.", substrate, "halide to " + _NEW[name])
    add(_ACYL, "acyl substitution", "N, O or S adds at the electrophilic carbonyl before elimination.",
        "Acid chloride with amine, alcohol or thiol assumes acid scavenging. Simple ester aminolysis may need heat.",
        "CCC(=O)Cl", "acylation by amine", "acylation by alcohol", "acylation by thiol")
    partners[_ACYL] = "CN"


@lru_cache(maxsize=192)
def _checked(smiles, depth):
    from ._path_review import _review_search

    return json.dumps(_review_search(smiles, depth, 32), allow_nan=False)


def _search(smiles, depth):
    # Keep the cache immutable, including arrow histories returned to notebook users.
    return json.loads(_checked(smiles, depth))


def _cation(m):
    if (m.GetNumAtoms() > 32 or len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetAtomicNum() != 6 or a.GetIsotope() or a.GetAtomMapNum()
                   or a.GetNumRadicalElectrons() for a in m.GetAtoms())):
        return False
    charged = [a for a in m.GetAtoms() if a.GetFormalCharge()]
    return (len(charged) == 1 and charged[0].GetFormalCharge() == 1
            and charged[0].GetTotalDegree() == 3 and not charged[0].GetIsAromatic())


def _rearrange(m, medium, temperature, notes):
    if not _cation(m) or medium or temperature is not None:
        return []
    raw = Chem.MolToSmiles(m)
    order = json.loads(m.GetProp("_smilesAtomOutputOrder"))
    search = _search(raw, 1)
    notes.append("Compare one adjacent migration before trapping. Increased substitution or new "
                 "resonance stabilization supports a candidate, not a kinetic preference. "
                 "Ring expansion and stereoelectronic alignment are not assessed.")
    rows = []
    for path in search["paths"]:
        kind = path["moves"]
        if kind not in {"hydride shift", "alkyl shift"}:
            continue
        transfer, = path["steps"][0]["transfers"]
        j, k = transfer["source"]
        i = transfer["target"][0]
        sites = {1: (0, order[i]), 2: (0, order[j])}
        if kind == "alkyl shift":
            sites[3] = (0, order[k])
        row = _row(path["smiles"], "rearrangement", kind,
                   f"1,2 {kind} from C[{order[j]}] to C[{order[i]}] leaves positive charge at C[{order[j]}].",
                   "The donor becomes planar. No new configuration is assigned.",
                   dict(cation_shift=True, net_inputs="", coproducts=()))
        row.update(sites=sites, _history=dict(input=raw, **path))
        rows.append(row)
    return rows


def _shift_endpoint(m, row):
    """Rebuild from heavy-atom adjacency and hydrogen counts, without search."""
    invalid = None, "rearrangement", "Check the adjacent donor, migrating group and positive charge."
    hydride = row.template == "hydride shift"
    if (not _cation(m) or row.template not in {"hydride shift", "alkyl shift"}
            or set(row.sites) != ({1, 2} if hydride else {1, 2, 3})
            or any(slot != 0 or not 0 <= i < m.GetNumAtoms() for slot, i in row.sites.values())
            or row.changes.get("net_inputs") != "" or row.changes.get("coproducts") != ()):
        return invalid
    i, j = (row.sites[n][1] for n in (1, 2))
    g = Chem.RWMol(m)
    acceptor, donor = (g.GetAtomWithIdx(a) for a in (i, j))
    if (acceptor.GetFormalCharge() != 1 or not g.GetBondBetweenAtoms(i, j)
            or donor.GetHybridization() != Chem.HybridizationType.SP3):
        return invalid
    if hydride:
        if not donor.GetTotalNumHs():
            return invalid
        acceptor.SetNumExplicitHs(acceptor.GetTotalNumHs() + 1)
        donor.SetNumExplicitHs(donor.GetTotalNumHs() - 1)
    else:
        k = row.sites[3][1]
        if k in (i, j) or not g.GetBondBetweenAtoms(j, k) or g.GetBondBetweenAtoms(i, k):
            return invalid
        g.RemoveBond(j, k)
        g.AddBond(i, k, Chem.BondType.SINGLE)
    donor.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    donor.SetFormalCharge(1)
    acceptor.SetFormalCharge(0)
    Chem.SanitizeMol(g)
    return g, "rearrangement", "Verified adjacent migration and relocation of the formal positive charge."


def _shift_path(m, row):
    from ._carbonyl_flow import _Replay

    target, mechanism, note = _shift_endpoint(m, row)
    if target is None or mechanism != row.mechanism or row.products != (Chem.MolToSmiles(target),):
        raise ValueError(note if target is None else "Migration does not reproduce the selected cation.")
    i, j = (row.sites[n][1] for n in (1, 2))
    path = _Replay(m, [j] if 3 not in row.sites else None)
    k = row.sites[3][1] if 3 in row.sites else path.hydrogen(j)
    path.step(row.selectivity, ((j, k), (i, k), .35))
    path.state.GetAtomWithIdx(j).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    if not path.matches(row.products[0], []):
        raise ValueError("Migrating bond or cation site differs from the selected endpoint.")
    return path.steps


def _single(m):
    return (len(Chem.GetMolFrags(m)) == 1 and m.GetNumAtoms() <= 32 and
            all(not (a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetAtomMapNum())
                for a in m.GetAtoms()))


def _ether_scope(m):
    return (_single(m) and not m.GetStereoGroups()
            and all(a.GetAtomicNum() == 6 and not a.GetIsotope() for a in m.GetAtoms())
            and all(a.GetIsAromatic() or not a.IsInRing() for a in m.GetAtoms())
            and [b.GetBondType() for b in m.GetBonds() if not b.GetIsAromatic()
                 and b.GetBondType() != Chem.BondType.SINGLE] == [Chem.BondType.DOUBLE])


def _alcohol_feed(key):
    chain = "C" if key == "MeOH/H+" else "CC"
    return chain + "[OH2+]." + chain + "O", (chain + "[OH2+]",)


def _ethers(m, key, medium, temperature, notes, faces):
    """Read complete alcohol capture paths out of the bounded polar search."""
    allowed = {"meoh", "methanol"} if key == "MeOH/H+" else {"etoh", "ethanol"}
    if (medium and medium not in allowed) or temperature is not None:
        notes.append("Alcohol trapping requires the matching alcohol medium and unspecified temperature.")
        return []
    feed, extras = _alcohol_feed(key)
    raw = Chem.MolToSmiles(m) + "." + feed
    order = json.loads(m.GetProp("_smilesAtomOutputOrder"))
    search = _search(raw, 4)
    notes.append("Assume excess alcohol and low water activity. Protonated alcohol carries the acid. "
                 "Compare direct capture and one improving 1,2 shift. Elimination, polymerization "
                 "and reversible ether cleavage can compete; no overall preference assigned.")
    if search["truncated"]:
        notes.append("Polar search reached its state limit; the candidate list may be incomplete.")
    rows = {}
    for path in search["paths"]:
        steps = path["steps"]
        kinds = [s["kind"] for s in steps]
        if (kinds[0] != "alkene protonation" or kinds[-2:] != ["cation capture", "proton transfer"]
                or not (len(steps) == 3 or len(steps) == 4 and kinds[1] in {"hydride shift", "alkyl shift"})):
            continue
        i, j = steps[0]["transfers"][0]["source"]
        sites = {1: (0, order[i]), 2: (0, order[j])}
        if len(steps) == 4:
            donor, group = steps[1]["transfers"][0]["source"]
            sites[3] = (0, order[donor])
            if kinds[1] == "alkyl shift":
                sites[4] = (0, order[group])
        capture = sites.get(3, sites[2])[1]
        reason = (f"Protonate C[{order[i]}]. " + (f"After a {kinds[1]}, " if len(steps) == 4 else "")
                  + f"alcohol captures C[{capture}]; proton transfer regenerates the acid.")
        base = _ether_graph(m, key, sites)
        if sorted((Chem.MolToSmiles(base), *extras)) != sorted(path["smiles"].split(".")):
            raise ValueError("Alcohol capture disagrees with the discovered mixture.")
        centers = [s.centeredOn for s in Chem.FindPotentialStereo(base)
                   if faces and s.type == Chem.StereoType.Atom_Tetrahedral
                   and s.centeredOn in {order[i], order[j], capture}
                   and s.specified == Chem.StereoSpecified.Unspecified]
        for tags in product((1, 2), repeat=len(centers)):
            variant = Chem.Mol(base)
            for center, tag in zip(centers, tags):
                variant.GetAtomWithIdx(center).SetChiralTag(Chem.ChiralType.values[tag])
            smiles = Chem.MolToSmiles(variant)
            row = _row(smiles, "polar addition", "alkene alcohol capture", reason,
                       "Planar cation; no face preference assigned.",
                       dict(ether_capture=tuple(zip(centers, tags)), net_inputs=feed, coproducts=extras))
            row.update(sites=sites, _history=dict(input=raw, **path))
            rows.setdefault(smiles, row)
    return list(rows.values())


def _ether_graph(m, key, sites):
    i, j = (sites[n][1] for n in (1, 2))
    alcohol = Chem.MolFromSmiles("OC" if key == "MeOH/H+" else "OCC")
    g = Chem.RWMol(Chem.CombineMols(m, alcohol))
    bond = g.GetBondBetweenAtoms(i, j)
    bond.SetStereo(Chem.BondStereo.STEREONONE)
    bond.SetBondType(Chem.BondType.SINGLE)
    for b in g.GetBonds():
        b.SetBondDir(Chem.BondDir.NONE)
    capture = sites.get(3, sites[2])[1]
    if 3 in sites:
        g.GetAtomWithIdx(capture).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        if 4 in sites:
            k = sites[4][1]
            g.RemoveBond(capture, k)
            g.AddBond(j, k, Chem.BondType.SINGLE)
    for idx in {i, j, capture}:
        atom = g.GetAtomWithIdx(idx)
        atom.SetNoImplicit(False)
        atom.SetNumExplicitHs(0)
    g.AddBond(capture, m.GetNumAtoms(), Chem.BondType.SINGLE)
    Chem.SanitizeMol(g)
    return g


def _ether_path(m, key, row):
    """Replay the discovered atom roles with only transferring H exposed."""
    from ._carbonyl_flow import _Replay

    sites = row.sites
    if (row.mechanism != "polar addition" or row.template != "alkene alcohol capture"
            or (row.changes.get("net_inputs"), row.changes.get("coproducts")) != _alcohol_feed(key)):
        raise ValueError("Expected alcohol addition and return of the acid carrier.")
    i, j = (sites[n][1] for n in (1, 2))
    feed, extras = _alcohol_feed(key)
    donor = sites.get(3, sites[2])[1]
    mix = Chem.CombineMols(m, Chem.MolFromSmiles(feed))
    acid, oxygen = [a.GetIdx() for a in mix.GetAtoms() if a.GetAtomicNum() == 8]
    exposed = [acid, oxygen] + ([donor] if len(sites) == 3 else [])
    path = _Replay(mix, exposed)
    h = path.hydrogen(acid)
    path.step("Protonated alcohol transfers H to the alkene", ((i, j), (i, h), .35), ((acid, h), acid, -.35))
    path.state.GetBondBetweenAtoms(i, j).SetStereo(Chem.BondStereo.STEREONONE)
    fixed = {i: 0}
    if 3 in sites:
        k = sites[4][1] if 4 in sites else path.hydrogen(donor)
        path.step("An adjacent bond migrates into the empty orbital", ((donor, k), (j, k), .35))
        path.state.GetAtomWithIdx(donor).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        fixed[j] = 1
    fixed[donor] = len(path.steps)
    path.step("Alcohol captures the cation", (oxygen, (oxygen, donor), .35))
    path.proton("Return the proton to alcohol", oxygen, acid)
    centers = [c for c, _ in row.changes["ether_capture"]]
    if not set(centers) <= fixed.keys() or len(centers) != len(set(centers)):
        raise ValueError("Unexpected alcohol capture stereocenter.")
    # Tags refer to the heavy-atom graph. Transferring explicit H in the
    # ledger can change ligand order, so verify these before translating.
    graph = _ether_graph(m, key, sites)
    for center, tag in row.changes["ether_capture"]:
        if tag not in (1, 2):
            raise ValueError("Invalid alcohol capture face.")
        graph.GetAtomWithIdx(center).SetChiralTag(Chem.ChiralType.values[tag])
    if row.products != (Chem.MolToSmiles(graph),):
        raise ValueError("Alcohol capture face disagrees with the selected ether.")
    for tags in product((1, 2), repeat=len(centers)):
        for center, tag in zip(centers, tags):
            for step in path.steps[fixed[center]:]:
                step[-1].GetAtomWithIdx(center).SetChiralTag(Chem.ChiralType.values[tag])
        if path.matches(row.products[0], extras):
            return path.steps
    raise ValueError("Alcohol capture failed to recover the selected ether and acid.")


def _acylation(m, partner, medium, notes):
    aqueous_ammonia = medium in {"water", "aqueous", "h2o"} and Chem.MolToSmiles(partner) == "N"
    if not aqueous_ammonia and medium not in {"", "dcm", "thf", "ether", "dryether", "drythf", "pyridine"}:
        notes.append("Check hydrolysis and solvent competition; outside the dry acylation model.")
        return []
    sites = m.GetSubstructMatches(Chem.MolFromSmarts("[#6][CX3](=O)Cl"))
    spectators = _acyl_spectators(m)
    if aqueous_ammonia:
        notes.append("The amide branch assumes sufficient free ammonia for attack and acid capture. "
                     "Water competes for the acid chloride. Without concentration evidence, "
                     "no overall preference over hydrolysis is assigned.")
        # A single aryl fluorine cannot leave by ordinary acyl substitution.
        # Model attack at C(O)Cl only, not prolonged aromatic substitution.
        aryl_f = m.GetSubstructMatches(Chem.MolFromSmarts("c-F"))
        if len(aryl_f) == 1:
            spectators.add(aryl_f[0][1])
    esters = m.GetSubstructMatches(_ALKYL_ESTER)
    if len(esters) == 1 and not aqueous_ammonia:
        spectators.update(esters[0])
        notes.append("Assumes controlled addition and prompt isolation. Chloride leaves more readily "
                     "than alkoxide; prolonged exposure to nucleophile can also consume the ester.")
    ethers = _ether_oxygens(partner)
    donors = [a for a in partner.GetAtoms() if a.GetAtomicNum() in (7, 8, 16) and a.GetIdx() not in ethers]
    # Compare capture at one free alkylamine and one alcohol under identical
    # conditions. Exclude other electrophiles and geminal amino alcohols.
    mixed = (len(sites) == 1 and sorted(a.GetAtomicNum() for a in donors) == [7, 8]
             and all(a.GetAtomicNum() == 6 or a.GetIdx() in sites[0] for a in m.GetAtoms())
             and all(b.GetBondType() in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                     or sites[0][2] in (b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds())
             and all(b.GetBondType() == Chem.BondType.SINGLE for b in partner.GetBonds())
             and not ethers and not partner.GetStereoGroups()
             and all(a.GetTotalNumHs() and a.GetDegree() and
                     all(n.GetAtomicNum() == 6 for n in a.GetNeighbors()) for a in donors)
             and len(Chem.GetShortestPath(partner, donors[0].GetIdx(), donors[1].GetIdx())) >= 4)
    if not (_single(m) and _single(partner) and len(sites) == 1 and (len(donors) == 1 or mixed)
            and all(a.GetAtomicNum() == 6 or a.GetIdx() in sites[0] or a.GetIdx() in spectators or (
                a.GetAtomicNum() == 8 and a.GetDegree() == 2 and not a.IsInRing()
                and all(n.GetAtomicNum() == 6 and (n.GetIsAromatic()
                        or n.GetHybridization() == Chem.HybridizationType.SP3) for n in a.GetNeighbors()))
                    for a in m.GetAtoms())
            and all(a.GetAtomicNum() in (6, 7, 8, 16) for a in partner.GetAtoms())):
        notes.append("Use a single acid chloride and a monofunctional amine, alcohol or thiol.")
        return []
    if mixed:
        notes.append("Compare initial N- and O-acylation with one acid chloride and triethylamine "
                     "as acid scavenger. The free amine can compete strongly; subsequent O-to-N "
                     "acyl transfer or further acylation is not modeled. No product ratio assigned.")
        rows = [row for donor in donors
                for row in _capture(m, partner, sites[0], donor, notes, mixed=True)]
        if len(rows) != 2:
            notes.append("Could not verify both competing capture paths.")
            return []
        return rows
    return _capture(m, partner, sites[0], donors[0], notes)


def _capture(m, partner, site, donor, notes, *, mixed=False):
    nitrogen = donor.GetAtomicNum() == 7
    sulfur = donor.GetAtomicNum() == 16
    if sulfur and (donor.GetDegree() != 1 or donor.GetTotalNumHs() != 1
                   or m.HasSubstructMatch(Chem.MolFromSmarts("C=C-C=O"))):
        return []
    ammonia = nitrogen and donor.GetTotalNumHs() == 3 and not donor.GetDegree()
    if (not donor.GetTotalNumHs() or (not donor.GetDegree() and not ammonia) or donor.GetIsAromatic()
            or any(n.GetAtomicNum() != 6 or not (n.GetHybridization() == Chem.HybridizationType.SP3
                   or ((nitrogen or sulfur) and n.GetIsAromatic())) for n in donor.GetNeighbors())):
        return []
    s = Chem.MolToSmiles(partner)
    base = s if nitrogen and not mixed else "CCN(CC)CC"
    if ammonia:
        notes.append("A second ammonia equivalent captures a proton, forming ammonium chloride.")
    elif not mixed:
        notes.append("Assumed acid scavenger: " + ("a second amine equivalent." if nitrogen else "triethylamine."))
    mixture = ".".join((Chem.MolToSmiles(m), s, base))
    data = _search(mixture, 3)
    _, carbon, _, chloride = site
    # Independent direct join. Accept only a complete replay with this exact
    # endpoint, including the starting materials' isotope and stereo labels.
    graph = Chem.RWMol(Chem.CombineMols(m, partner))
    index = m.GetNumAtoms()+donor.GetIdx()
    graph.AddBond(carbon, index, Chem.BondType.SINGLE)
    atom = graph.GetAtomWithIdx(index)
    if atom.GetNumExplicitHs():
        atom.SetNumExplicitHs(atom.GetNumExplicitHs()-1)
    graph.RemoveAtom(chloride)
    Chem.SanitizeMol(graph)
    product = Chem.MolToSmiles(graph)
    scavenger = Chem.MolFromSmiles(base)
    acceptor = next(a for a in scavenger.GetAtoms() if a.GetAtomicNum() == 7)
    acceptor.SetNumExplicitHs(acceptor.GetTotalNumHs() + 1)
    acceptor.SetFormalCharge(1)
    Chem.SanitizeMol(scavenger)
    endpoint = sorted((product, "[Cl-]", Chem.MolToSmiles(scavenger)))
    for path in data["paths"]:
        if (sorted(path["smiles"].split(".")) == endpoint
                and sorted(step["kind"] for step in path["steps"]) ==
                ["carbonyl addition", "carbonyl reformation", "proton transfer"]):
            role = {7: "amine", 8: "alcohol", 16: "thiol"}[donor.GetAtomicNum()]
            row = _row(product, "acyl substitution", "acylation by " + role,
                       "Addition and collapse verified separately from proton transfer.",
                       "No stereocenter at the final trigonal acyl carbon.",
                       {"broken_bonds": [(carbon, chloride)], "formed_bonds": [(carbon, (1, donor.GetIdx()))]})
            row.update(sites={1: (0, carbon), 2: (1, donor.GetIdx())}, _history=dict(input=mixture, **path))
            extras = path["smiles"].split(".")
            extras.remove(product)
            row["changes"].update(net_inputs=base, coproducts=tuple(extras))
            return [row]
    notes.append("No fully checked neutral acyl substitution endpoint reached.")
    return []


def _sulfonate_paths(m, key, medium, notes):
    sites = m.GetSubstructMatches(_SULFONATE)
    if not _single(m) or len(sites) != 1:
        return []
    alpha, oxygen, *_ = sites[0]
    center = m.GetAtomWithIdx(alpha)
    graph = Chem.RWMol(m)
    graph.RemoveBond(alpha, oxygen)
    graph.GetAtomWithIdx(oxygen).SetFormalCharge(-1)
    fragments = Chem.GetMolFrags(graph, asMols=True)
    if len(fragments) != 2:
        return []
    leaving, substrate = sorted(fragments, key=Chem.GetFormalCharge)
    anion = Chem.MolToSmiles(leaving)
    if anion not in {Chem.CanonSmiles(s) for s in ("CS(=O)(=O)[O-]", "FC(F)(F)S(=O)(=O)[O-]",
                                                  "Cc1ccc(S(=O)(=O)[O-])cc1")}:
        return []
    if any(a.GetAtomicNum() != 6 for a in substrate.GetAtoms()):
        return []
    exchange = key in {"NaI", "KI", "NaBr"}
    if exchange:
        if center.GetTotalNumHs() < 2 or medium not in {"", "acetone", "dmf", "dmso", "mecn", "acetonitrile"}:
            return []
        donor = "[Br-]" if key == "NaBr" else "[I-]"
        routes = {"substitution": "SN2"}
    else:
        if (center.GetDegree() != 4 or substrate.GetRingInfo().NumRings()
                or any(b.GetBondTypeAsDouble() != 1 for b in substrate.GetBonds())
                or medium not in {"", key.lower(), "methanol" if key == "MeOH" else "ethanol"}):
            return []
        alcohol = "CO" if key == "MeOH" else "CCO"
        donor = alcohol + "." + alcohol
        routes = {"ionization → cation capture → proton transfer": "SN1", "ionization → E1": "E1"}
        notes.append("Alcohol solvent doubles as a base. Ionization allows both capture and elimination; "
                     "a product ratio and stereochemical distribution are unresolved.")
    mixture = Chem.MolToSmiles(m) + "." + donor
    rows = []
    for path in _search(mixture, 1 if exchange else 3)["paths"]:
        mechanism = routes.get(path["moves"])
        parts = path["smiles"].split(".")
        if not mechanism or anion not in parts:
            continue
        parts.remove(anion)
        if not exchange:
            protonated = alcohol[:-1] + "[OH2+]"
            if protonated not in parts:
                continue
            parts.remove(protonated)
            if mechanism == "E1":
                if alcohol not in parts:
                    continue
                parts.remove(alcohol)
        if len(parts) != 1:
            continue
        row = _row(parts[0], mechanism, f"alkyl sulfonate {mechanism} ({key})",
                   "Sulfonate departure leaves a resonance-stabilized anion.",
                   "Backside displacement." if exchange else "No face preference assigned.",
                   {"broken_bonds": [(alpha, oxygen)]})
        row.update(sites={1: (0, alpha)}, _history=dict(input=mixture, **path))
        rows.append(row)
    return rows


def _from_search(m, key, medium, notes, partner, temperature):
    if key == _ACYL:
        return _acylation(m, partner, medium, notes)
    if key not in _NEW:
        return None
    sites = m.GetSubstructMatches(Chem.MolFromSmarts("[CH2,CH3;X4]-[Cl,Br,I]"))
    if (not _single(m) or len(sites) != 1 or any(a.GetAtomicNum() != 6 and
            a.GetIdx() != sites[0][1] for a in m.GetAtoms())):
        return None if key == "NaNH2" else []
    alpha, x = sites[0]
    halogen = m.GetAtomWithIdx(x).GetSymbol()
    open_site = all(a.GetAtomicNum() != 6 or a.GetDegree() <= 2
                    for a in m.GetAtomWithIdx(alpha).GetNeighbors())
    if key in {"NaNH2", "NaCCH"}:
        if medium not in {"", "nh3", "liquidammonia", "thf", "ether", "drythf", "dryether"} or any(
                b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()):
            notes.append("Use a saturated primary halide and a compatible dry medium.")
            return []
    elif (key == "NaI" and halogen == "I") or (key == "NaBr" and halogen == "Br"):
        return []
    if not any(s["role"] == "acceptor" and s["atom"] == alpha for s in _orbital_sites(m)):
        return []
    text = Chem.MolToSmiles(m, canonical=False)
    order = json.loads(m.GetProp("_smilesAtomOutputOrder"))
    mixture = text + "." + _ACTIVE[key]
    data = _search(mixture, 1)
    rows = []
    for path in data["paths"]:
        step, = path["steps"]
        transfer = step["transfers"]
        if step["kind"] not in ("substitution", "E2") or transfer[-1]["target"] != order.index(x):
            continue
        parts = path["smiles"].split(".")
        parts.remove(f"[{halogen}-]")
        elimination = step["kind"] == "E2"
        if elimination:
            parts.remove("N" if key == "NaNH2" else "C#C")
        if len(parts) != 1:
            continue
        row = _row(parts[0], "E2" if elimination else "SN2",
                   "dehydrohalogenation" if elimination else "halide to " + _NEW[key],
                   "A strong base may remove a beta H." if elimination else "Accessible C–X acceptor.",
                   "Anti alignment required." if elimination else "Backside displacement.",
                   {"broken_bonds": [(alpha, x)], "pair_transfers": transfer})
        row.update(sites={1: (0, order[transfer[1]["source"][0]]), 2: (0, alpha)} if elimination
                   else {1: (0, alpha)}, _discovered=True, _history=dict(input=mixture, **path))
        if not elimination and open_site and (temperature is None or temperature <= 30):
            if key == "NaCCH" and halogen in {"Br", "I"} and medium in {"", "drythf", "nh3", "liquidammonia"}:
                if not medium:
                    notes.append("No solvent specified: assume a dry medium compatible with acetylide. "
                                 "Water or an alcohol would protonate it.")
                row.update(priority=1, selectivity="An unhindered primary or methyl site favors acetylide "
                           "alkylation in a compatible dry medium. Heating or branching can change the competition.")
        rows.append(row)
    if rows:
        notes.append("Products from explicit electron movements with independent ledger and endpoint checks. "
                     "The spectator counterion is omitted. No conversion or product ratio inferred.")
    return rows


def _corroborate(report, mol, partner, histories):
    """Cross-check pre-existing single-step products; never turn a search miss into a rejection."""
    key = report["reagent"]
    ion = _ACTIVE.get(key)
    if key == "alkoxide or thiolate" and partner is not None:
        if any("alcohol_exchange" in changes for changes in report["candidates"].changes):
            # The two-component search omits the alcohol and cannot confirm its origin.
            return
        ion = Chem.MolToSmiles(partner)
    if (not ion or not _single(mol) or histories or report["candidates"].empty
            or not any(r.mechanism in {"SN2", "E2", "polar addition"}
                       for r in report["candidates"].itertuples())):
        return
    mixture = Chem.MolToSmiles(mol) + "." + ion
    depth = 2 if key in {"HBr", "HCl"} else 1
    try:
        data = _search(mixture, depth)
    except (ValueError, RuntimeError):
        report["notes"].append("Explicit-mixture replay outside the bounded polar model.")
        return
    kinds = {"SN2": "substitution", "E2": "E2", "polar addition": "alkene protonation → cation capture"}
    for i, row in enumerate(report["candidates"].itertuples(), 1):
        if len(row.products) != 1:
            continue
        product = Chem.CanonSmiles(row.products[0])
        for path in data["paths"]:
            if path["moves"] == kinds.get(row.mechanism) and product in path["smiles"].split("."):
                histories[i] = dict(input=mixture, **path)
                break
