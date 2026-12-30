"""Conditional O capture: ketone and alkoxide first, then one alkyl halide."""
from rdkit import Chem


_NAME = "ketone enolate O-alkylation"
_CARBON = "enolate alkylation"
_MODES = {_NAME: "O", _CARBON: "C"}
_RULE = ("[CX4;!H0:1]-[CX3;$(C(=O)([#6])[#6]):2]=[O:3].[CH2,CH3:4]-[Br,I]"
         ">>[C:1]=[C:2]-[O:3]-[C:4]")
_CONDITIONS = ("Conditional net O capture. Treat the ketone with a primary Na/K alkoxide "
               "in dry THF before adding methyl or primary alkyl bromide/iodide.")
_WARNING = ("Compare C and O capture. Ketone addition, consumption of free base by the halide "
            "and elimination may compete. No product preference or isolation assumed.")
_ETHER = Chem.MolFromSmarts("[CX3]=[CX3](-[#6])-[O;D2;+0]-[CH2,CH3]")
_KETONE = Chem.MolFromSmarts("[#6]-C(=O)-[#6]")
_HALIDE = Chem.MolFromSmarts("[CH2,CH3;!$(C-[CX4;H0])]-[Br,I]")


def _simple(mol, elements):
    return (len(Chem.GetMolFrags(mol)) == 1 and not mol.GetRingInfo().NumRings()
            and not mol.GetStereoGroups() and all(a.GetAtomicNum() in elements
            and not a.GetFormalCharge() and not a.GetNumRadicalElectrons()
            and not a.GetAtomMapNum() for a in mol.GetAtoms()))


def _sites(donor, partner):
    """One ketone or a single 1,3-diketone; use the shared acidic site in the latter."""
    if (not _simple(donor, (6, 8)) or not _simple(partner, (6, 35, 53))
            or sum(a.GetAtomicNum() != 6 for a in partner.GetAtoms()) != 1
            or not partner.HasSubstructMatch(_HALIDE)
            or any(b.GetBondTypeAsDouble() != 1 for b in partner.GetBonds())):
        return ()
    ketones = donor.GetSubstructMatches(_KETONE)
    if (len(ketones) not in (1, 2)
            or sum(a.GetAtomicNum() == 8 for a in donor.GetAtoms()) != len(ketones)
            or sum(b.GetBondTypeAsDouble() != 1 for b in donor.GetBonds()) != len(ketones)):
        return ()
    active = set.intersection(*({a,b} for a,_,_,b in ketones))
    return tuple((i,c,o) for a,c,o,b in ketones for i in (a,b)
                 if i in active and donor.GetAtomWithIdx(i).GetTotalNumHs())


def _salt(text):
    parts = text.split(".")
    if len(parts) != 2 or not set(parts).intersection(("[Na+]", "[K+]")):
        return False
    mol = Chem.MolFromSmiles(text)
    return (mol is not None and not mol.GetRingInfo().NumRings() and not Chem.GetFormalCharge(mol)
            and mol.HasSubstructMatch(Chem.MolFromSmarts("[O-;D1]-[CH2,CH3]"))
            and sum(a.GetAtomicNum() != 6 for a in mol.GetAtoms()) == 2
            and all(not a.GetNumRadicalElectrons() and not a.GetAtomMapNum()
                    and (a.GetAtomicNum() != 6 or not a.GetFormalCharge()) for a in mol.GetAtoms())
            and all(b.GetBondTypeAsDouble() == 1 for b in mol.GetBonds()))


def _replay(donor, partner, salt):
    """Independently replay both branches from each common activation."""
    from ._carbonyl_flow import _Replay
    from ._independent_review import _electron_check
    from .electron_flow import _mapped_state

    sites = _sites(donor, partner)
    if not sites or not _salt(salt):
        return
    start = Chem.CombineMols(donor, Chem.MolFromSmiles(salt))
    base, = [a.GetIdx() for a in start.GetAtoms() if a.GetFormalCharge() == -1]
    head, leaving = partner.GetSubstructMatch(_HALIDE)
    seen = set()
    for alpha, carbon, oxygen in sites:
        first = _Replay(start, [alpha])
        first.proton("Alkoxide removes the alpha hydrogen", alpha, base)
        offset = first.state.GetNumAtoms()
        c, x = offset+head, offset+leaving
        for site in (alpha, oxygen):
            if (alpha,site) in seen:
                continue
            seen.add((alpha,site))
            path = _Replay(Chem.CombineMols(first.state, partner), None)
            if site == alpha:
                path.step("Carbon capture", (alpha,(alpha,c),.35), ((c,x),x,-.35))
            else:
                path.step("Oxygen capture", (alpha,(alpha,carbon),.35),
                          ((carbon,oxygen),(oxygen,c),-.35), ((c,x),x,.35))
            ledger = []
            for title,before,moves,after in (*first.steps,*path.steps):
                if _electron_check(before,moves,after) != "pass":
                    raise ValueError("Enolate electron accounting failed.")
                drawing = []
                for source,end,bend in moves:
                    if isinstance(end,tuple) and not before.GetBondBetweenAtoms(*end):
                        end = end[1]  # New bonds here always put the incoming electrophile last.
                    drawing.append((source,end,bend))
                ledger.append(dict(title=title,before=_mapped_state(before),after=_mapped_state(after),
                                   drawing=tuple(drawing), arrows=tuple((a,b) for a,b,_ in moves)))
            ids = []
            parts = Chem.GetMolFrags(path.state, asMols=True, fragsMolAtomMapping=ids)
            main = next(i for i,indices in enumerate(ids) if alpha in indices)
            heavy = Chem.RemoveHs(parts[main])
            products = tuple(Chem.MolToSmiles(Chem.RemoveHs(m)) for m in parts)
            # Keep the replay's atom order independent of canonical template
            # output, especially for the two oxygens of a symmetric diketone.
            for atom,i in zip(heavy.GetAtoms(), (j for j in ids[main] if path.state.GetAtomWithIdx(j).GetAtomicNum()!=1),
                              strict=True):
                atom.SetAtomMapNum(1 + (i if i < offset else donor.GetNumAtoms()+i-offset))
            yield dict(mode="C" if site == alpha else "O", alpha=alpha, site=site,
                       product=products[main], coproducts=products[:main]+products[main+1:],
                       mapped_product=Chem.MolToSmiles(heavy), steps=tuple(ledger))


def _matched_maps(net, donor, hits):
    """Require agreement with the net transformation for each mapped history."""
    labels = {}
    for mapping in net["atom_origin_options"]:
        product = Chem.MolFromSmiles(net["forward_product"])
        for atom,(slot,i) in zip(product.GetAtoms(),mapping,strict=True):
            atom.SetAtomMapNum(1+i+(donor.GetNumAtoms() if slot else 0))
        labels[Chem.MolToSmiles(product)] = mapping
    return tuple(labels[p["mapped_product"]] for p in hits) if all(
        p["mapped_product"] in labels for p in hits) else ()


def _ordered(net, salt, paths):
    """Bind a checked net edit to one explicit portion and a balanced history."""
    mode = _MODES[net["reaction"]]
    ketone, arm = net["inputs"]
    target = net["forward_product"]
    hits = tuple(p for p in paths if p["mode"] == mode and p["product"] == target)
    maps = _matched_maps(net, Chem.MolFromSmiles(ketone), hits)
    if not maps:
        return None
    others = tuple(dict.fromkeys((p["product"], *p["coproducts"]) for p in paths
                                 if p["product"] != target))
    result = dict(net, inputs=(ketone, arm, salt), conditions=f"1. {salt} in dry THF; 2. {arm}",
                  selectivity="unranked", cautions=(_WARNING,), other_products=others,
                  alternatives=len(others), coproducts=hits[0]["coproducts"], enolate_paths=paths)
    if mode == "O":
        result["ether_oxygen_origins"] = tuple(
            (mapping.index((0, hit["site"])), hit["site"]) for mapping, hit in zip(maps, hits))
    else:
        result["site_reason"] = "Conditional carbon capture; oxygen capture also competes."
        result["activation_maps"] = maps
    return result


def _checked(step):
    """Rebuild the ordered ledger before displaying or grading a saved route."""
    if len(step["inputs"]) != 3:
        return ()
    ketone,halide,salt = step["inputs"]
    if step["conditions"] != f"1. {salt} in dry THF; 2. {halide}":
        return ()
    donor = Chem.MolFromSmiles(ketone)
    paths = tuple(_replay(donor,Chem.MolFromSmiles(halide),salt))
    rebuilt = _ordered(dict(step, inputs=(ketone, halide)), salt, paths)
    field = "ether_oxygen_origins" if step["reaction"] == _NAME else "activation_maps"
    if not rebuilt or any(rebuilt[k] != step.get(k) for k in
                          (field, "enolate_paths", "coproducts", "other_products", "selectivity")):
        return ()
    return paths


def _continuous(steps):
    """Check composed provenance, not just the two individually valid ledgers."""
    chain = sorted(steps, key=lambda row: row["step"])
    if not any(isinstance(row.get("stock_slots"), tuple) or
               (row["reaction"] == _CARBON and len(row["inputs"]) == 3) for row in chain):
        return True
    if len(chain) != 2:
        return False
    first, last = chain
    if (first["reaction"], last["reaction"]) != (_CARBON, _NAME):
        return False
    try:
        stock = first["portion_inventory"]
        initial = first["stock_slots"]
        final = last["stock_slots"]
        used = (*initial, *final[1:])
        if (not isinstance(stock, tuple) or stock != last["portion_inventory"]
                or len(initial) != 3 or len(final) != 3 or final[0] is not None
                or len(set(used)) != 5 or any(type(i) is not int or not 0 <= i < len(stock) for i in used)
                or tuple(stock[i] for i in used) != first["inputs"] + last["inputs"][1:]
                or last["inputs"][0] != first["product"] or last["depends_on"] != (first["step"],)
                or first["depends_on"] or first["step"] >= last["step"]):
            return False
        traced = {}
        for row in chain:
            if row["product"] != row["forward_product"] or not _checked(row):
                return False
            carbon = row["carbon_origins"]
            expected = {a.GetIdx() for a in Chem.MolFromSmiles(row["product"]).GetAtoms()
                        if a.GetAtomicNum() == 6}
            if set(carbon) != expected or not any(
                    all(mapping[i] == carbon[i] for i in expected) for mapping in row["atom_origin_options"]):
                return False
            traced = {i: traced[j] if row is last and k == 0 else (row["stock_slots"][k], j)
                      for i, (k, j) in carbon.items()}
            if (len(set(traced.values())) != len(traced) or traced != row["carbon_portions"]
                    or row["route_origins"] != {i: ("starting material", stock[k], j)
                                                for i, (k, j) in traced.items()}):
                return False
        oxygen = tuple(dict.fromkeys(
            (out, initial[0], mapping[index][1]) for out, index in last["ether_oxygen_origins"]
            for mapping in first["activation_maps"] if mapping[index][0] == 0))
        return bool(oxygen) and oxygen == last["ether_oxygen_stock"]
    except (KeyError, IndexError, TypeError, ValueError, RuntimeError):
        return False


def _stock_steps(target, stock, step):
    """Only exact stocked portions can support the terminal ordered sequence."""
    goal = Chem.MolFromSmiles(target)
    if not goal.HasSubstructMatch(_ETHER):
        return
    salts = sorted(s for s in stock if _salt(s))
    if not salts:
        return
    feeds = {s:Chem.MolFromSmiles(s) for s in sorted(stock) if "." not in s}
    partners = [s for s,m in feeds.items() if m.HasSubstructMatch(_HALIDE)]
    for text,donor in feeds.items():
        if not donor.HasSubstructMatch(_KETONE):
            continue
        for arm in partners:
            partner = feeds[arm]
            if (donor.GetNumAtoms()+partner.GetNumAtoms()-1 != goal.GetNumAtoms()
                    or not _sites(donor,partner)):
                continue
            net = step((text,arm), _NAME, target, _CONDITIONS)
            if not net or net["check"] != "exact_match":
                continue
            for salt in salts:
                paths = tuple(_replay(donor,partner,salt))
                if ordered := _ordered(net, salt, paths):
                    yield (ordered,)


def _precursors(goal):
    """Undo oxygen capture for proposals only. Retain the original oxygen isotope."""
    if not _simple(goal, (6, 8)):
        return
    for alpha, carbon, _, oxygen, head in goal.GetSubstructMatches(_ETHER):
        graph = Chem.RWMol(goal)
        graph.RemoveBond(oxygen, head)
        graph.GetBondBetweenAtoms(alpha, carbon).SetBondType(Chem.BondType.SINGLE)
        graph.GetBondBetweenAtoms(carbon, oxygen).SetBondType(Chem.BondType.DOUBLE)
        for i in (alpha, head):
            atom = graph.GetAtomWithIdx(i)
            atom.SetNumExplicitHs(0)
            atom.SetNoImplicit(False)
        ids = []
        parts = Chem.GetMolFrags(graph, asMols=True, fragsMolAtomMapping=ids)
        yield Chem.MolToSmiles(parts[int(alpha not in ids[0])])


def _prepared_steps(target, portions, step):
    """Join one exact C capture to a terminal O capture, consuming fresh portions."""
    slots = {}
    for index, text in enumerate(portions):
        slots.setdefault(text, []).append(index)
    salts = sorted(s for s in slots if _salt(s))
    if sum(len(slots[s]) for s in salts) < 2:
        return
    feeds = {s: Chem.MolFromSmiles(s) for s in sorted(slots) if "." not in s}
    arms = [s for s, mol in feeds.items() if mol.HasSubstructMatch(_HALIDE)]
    if sum(len(slots[s]) for s in arms) < 2:
        return
    for mid in sorted(set(_precursors(Chem.MolFromSmiles(target)))):
        size = Chem.MolFromSmiles(mid).GetNumAtoms()
        endings = list(_stock_steps(target, {mid, *arms, *salts}, step))
        if not endings:
            continue
        for text, donor in feeds.items():
            if not donor.HasSubstructMatch(_KETONE):
                continue
            for arm in arms:
                partner = feeds[arm]
                if donor.GetNumAtoms() + partner.GetNumAtoms() - 1 != size or not _sites(donor, partner):
                    continue
                net = step((text, arm), _CARBON, mid, "Prepare the ketone by carbon capture before O capture.")
                if not net or net["check"] != "exact_match":
                    continue
                for salt in salts:
                    first = _ordered(net, salt, tuple(_replay(donor, partner, salt)))
                    if not first:
                        continue
                    for last, in endings:
                        _, arm2, salt2 = last["inputs"]
                        if (arm == arm2 and len(slots[arm]) < 2) or (salt == salt2 and len(slots[salt]) < 2):
                            continue
                        # Identical portions are interchangeable. Allocate in
                        # inventory order without multiplying equivalent routes.
                        initial = (slots[text][0], slots[arm][0], slots[salt][0])
                        final = (None, slots[arm2][int(arm == arm2)], slots[salt2][int(salt == salt2)])
                        upstream = {i: (initial[k], j) for i, (k, j) in first["carbon_origins"].items()}
                        carbons = {i: upstream[j] if k == 0 else (final[k], j)
                                   for i, (k, j) in last["carbon_origins"].items()}
                        origins = tuple(dict.fromkeys(
                            (out, initial[0], mapping[index][1]) for out, index in last["ether_oxygen_origins"]
                            for mapping in first["activation_maps"] if mapping[index][0] == 0))
                        if origins:
                            yield (dict(first, stock_slots=initial, carbon_portions=upstream, portion_inventory=portions),
                                   dict(last, stock_slots=final, carbon_portions=carbons, portion_inventory=portions,
                                        ether_oxygen_stock=origins))
