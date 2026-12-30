"""Demand-driven intersections of reverse cuts and an exact stock-side frontier."""
from collections import Counter, defaultdict, deque
from contextvars import ContextVar
from itertools import product

from rdkit import Chem

from ._transformations import _join_rules, _step_edit


# Development-only reactant-side model. No training weights or external
# providers are required for the installed, product-side search.
_reactant_ranker = ContextVar("octk_reactant_ranker", default=None)


def _finishers(mol, hydrogen_delta):
    """Suggest one order change on a joined graph, with a single eligible site."""
    if any(a.GetFormalCharge() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        return
    def sites(rule):
        return len(mol.GetSubstructMatches(Chem.MolFromSmarts(rule), maxMatches=2))

    if hydrogen_delta in (2, 4) and sites("[C]=,#[C]") == 1:
        # No generic assurance that a second pi system or a hydrogenolysis
        # handle survives. Check reductions of neutral C/N/O frameworks only.
        if (all(a.GetAtomicNum() in (6,7,8) for a in mol.GetAtoms())
                and not sites("[$(C#N),$(C=N),$(C=O),$(c-[CH2]-[N,O]),$(N-O)]")):
            if hydrogen_delta == 2 and sites("C=C"):
                yield "alkene hydrogenation"
            if hydrogen_delta == 4 and sites("C#C"):
                yield "alkyne complete hydrogenation"
    if hydrogen_delta == 2 and sites("[CX3;!$(C(=O)[!#6])]=O") == 1:
        if not sites("[$(C=C-C=O),$(C(=O)[Cl,Br]),$(C=N),$(C(=O)[OH])]"):
            yield "NaBH4 aldehyde reduction" if sites("[CH]=O") else "NaBH4 ketone reduction"
    if hydrogen_delta == -2 and sites("[CX4][OH]") == 1 and not sites("[N,S]"):
        if sites("[CH2][OH]"):
            yield "PCC primary alcohol oxidation"
        elif sites("[CH][OH]"):
            yield "PCC secondary alcohol oxidation"


def _hydrogens(mol):
    return sum(a.GetTotalNumHs() + (a.GetAtomicNum() == 1) for a in mol.GetAtoms())


def _signature(mol, root, removed=(), cut=None):
    """A rooted heavy-atom adjacency screen, never an identity comparison."""
    blocked = set(removed)
    seen = {root}
    pending = [root]
    while pending:
        i = pending.pop()
        for atom in mol.GetAtomWithIdx(i).GetNeighbors():
            j = atom.GetIdx()
            if j in seen or j in blocked or (cut and (i, j) == cut):
                continue
            seen.add(j)
            pending.append(j)
    graph = Chem.RWMol()
    indices = {}
    for i in sorted(seen):
        original = mol.GetAtomWithIdx(i)
        atom = Chem.Atom(original.GetAtomicNum())
        atom.SetNoImplicit(True)
        atom.SetIsotope(original.GetIsotope())
        if i == root:
            atom.SetAtomMapNum(1)
        indices[i] = graph.AddAtom(atom)
    for edge in mol.GetBonds():
        i, j = edge.GetBeginAtomIdx(), edge.GetEndAtomIdx()
        if i in seen and j in seen:
            graph.AddBond(indices[i], indices[j], Chem.BondType.SINGLE)
    return Chem.MolToSmiles(graph)


def _cuts(text):
    """Rank bridges using the bundled product-side graph network."""
    from ._bond_ranker import _scores
    mol = Chem.MolFromSmiles(text)
    if len(Chem.GetMolFrags(mol)) != 1:
        return
    scores = _scores(text)
    edges = [tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx())))
             for b in mol.GetBonds() if not b.IsInRing()]
    for i, j in sorted(edges, key=lambda e: (-scores.get(e, 0), e)):
        left = _signature(mol, i, cut=(i, j))
        right = _signature(mol, j, cut=(j, i))
        yield left, right
        if left != right:
            yield right, left


class _Meet:
    """Index transferable attachment sites once per planner invocation."""

    def __init__(self, stock, incoming, excluded, budget):
        self.stock = stock
        self.excluded = excluded
        self.index = defaultdict(lambda: defaultdict(set))
        self.remaining = budget
        self.limited = False
        self.attempted = 0
        self.matched = 0
        self.ester_trials = 0
        signatures = {}
        from ._salt_joins import _RULES
        feeds = {s: Chem.MolFromSmiles(s) for s in sorted(stock | incoming.keys())}
        neutral = {s:m for s,m in feeds.items() if "." not in s}
        salts = {s:m for s,m in feeds.items() if "." in s}
        for name, arms in _join_rules():
            if name in excluded:
                continue
            sides = []
            for pattern, root, lost in arms:
                side = []
                pool = salts if name in _RULES and not sides else neutral
                for text, mol in pool.items():
                    if not mol.HasSubstructMatch(pattern):
                        continue
                    matches = mol.GetSubstructMatches(pattern, uniquify=False, maxMatches=129)
                    if len(matches) > 128:
                        self.limited = True
                    for match in matches[:128]:
                        side.append((text, match[root], tuple(sorted(match[i] for i in lost))))
                if not side:
                    break
                sides.append(side)
            if len(sides) == 2:
                for slot, side in enumerate(sides):
                    for text, root, lost in set(side):
                        key = text, root, lost
                        if key not in signatures:
                            signatures[key] = _signature(feeds[text], root, lost)
                        signature = signatures[key]
                        self.index[slot, signature][name].add(text)

    def ester_pairs(self, available, feeds):
        """Charge prepared ester/organometallic pairs to the same proposal cap."""
        if self.excluded.intersection(("ester Grignard acyl substitution", "Grignard addition")):
            return
        pattern = Chem.MolFromSmarts("[#6]C(=O)!@O[CX4]")
        metals = sorted(s for s in available if "[Mg]" in s)
        if not metals:
            return
        for ester in sorted(available):
            if "O" not in ester or "=" not in ester or not Chem.MolFromSmiles(ester).HasSubstructMatch(pattern):
                continue
            for metal in metals:
                if ester in feeds and metal in feeds:
                    continue
                if not self.remaining:
                    self.limited = True
                    return
                self.remaining -= 1
                self.ester_trials += 1
                yield ester, metal

    def proposals(self, goal, known, final=None):
        """Supply candidates for ordinary replay; never add them to inventory."""
        seen = set(known)
        for left, right in _cuts(goal):
            a = self.index.get((0, left), {})
            b = self.index.get((1, right), {})
            for name in sorted(a.keys() & b.keys()):
                if final and final != name:
                    continue
                for inputs in product(sorted(a[name]), sorted(b[name])):
                    edge = inputs, name
                    if edge in seen or goal in inputs:
                        continue
                    if not self.remaining:
                        self.limited = True
                        return
                    seen.add(edge)
                    self.remaining -= 1
                    self.attempted += 1
                    yield edge

    def verified(self, goal, known, final, step, depth):
        from .planning import reaction_outcomes
        target = Chem.MolFromSmiles(goal)
        target_h = _hydrogens(target)
        finish = depth >= 2 and final in (None, "alkene hydrogenation", "alkyne complete hydrogenation",
            "NaBH4 aldehyde reduction", "NaBH4 ketone reduction",
            "PCC primary alcohol oxidation", "PCC secondary alcohol oxidation")
        for inputs, name in self.proposals(goal, known, None if finish else final):
            report = reaction_outcomes(inputs[0], name, inputs[1])
            if report["hit_match_cap"]:
                self.limited = True
            if report["blocked"] or report["invalid_outcomes"] or report["hit_match_cap"]:
                continue
            for intermediate in dict.fromkeys(group[0] for group in report["outcomes"]):
                tail = ()
                if intermediate != goal:
                    if not finish or intermediate in inputs or intermediate in self.stock:
                        continue
                    mol = Chem.MolFromSmiles(intermediate)
                    if mol.GetNumAtoms() != target.GetNumAtoms():
                        continue
                    endings = [rx for rx in _finishers(mol,target_h-_hydrogens(mol))
                               if rx not in self.excluded and (not final or final==rx)]
                    for rx in endings:
                        last = step((intermediate,), rx, goal, "Change the oxidation state after joining the fragments.")
                        if last and last["check"]=="exact_match" and _step_edit(last):
                            tail = (last,)
                            break
                    if not tail:
                        continue
                elif final and final != name:
                    continue
                row = step(inputs, name, intermediate, "A target bond joins two matching stock-side fragments.")
                if not row or row["check"] != "exact_match" or row["inputs"] != inputs:
                    continue
                edit = _step_edit(row)
                if not edit:
                    continue
                split = edit["input_sizes"][0]
                if sum(i <= split < j and not old and new > 0 for i,j,old,new in edit["bonds"]) != 1:
                    continue
                self.matched += 1
                yield row, *tail

    def order(self, blocks):
        """Favor exact convergences; use model scores only within a tier."""
        from ._bond_ranker import _bonus
        model = _reactant_ranker.get()

        def key(block):
            required = {s for step in block for s in step["inputs"]} - {step["product"] for step in block}
            step = block[-1]
            score = _bonus(step)
            if model is not None:
                edit = _step_edit(step)
                if edit and edit["centers"]:
                    score += model(step["inputs"], edit["centers"])
            return (not required <= self.stock, len(block), -score)

        return tuple(sorted(blocks, key=key))


def _allocate(chain, portions):
    """Consume each structural input once. Do not assume a split intermediate."""
    available = defaultdict(deque)
    for i, text in enumerate(portions):
        available[text].append(i)
    made = defaultdict(deque)
    # Propagate portion demand back through the dependency graph. A
    # preparation is one operation, but every copy needs all its own inputs.
    # Stop before expanding a multiplicative tree larger than the inventory.
    needs = Counter([chain[-1]["product"]])
    copies = []
    for step in reversed(chain):
        count = needs.pop(step["product"], 0)
        if not count:
            return None
        copies.append(count)
        for text in step["inputs"]:
            needs[text] += count
        if sum(needs.values()) > len(portions):
            return None
    if needs - Counter(portions):
        return None
    rows = []
    for step, count in zip(chain, reversed(copies), strict=True):
        batches = []
        for _ in range(count):
            origins, slots = [], []
            for text in step["inputs"]:
                if made[text]:
                    origins.append(made[text].popleft())
                    slots.append(None)
                elif available[text]:
                    slot = available[text].popleft()
                    slots.append(slot)
                    origins.append({a.GetIdx(): (slot, a.GetIdx()) for a in Chem.MolFromSmiles(text).GetAtoms()
                                    if a.GetAtomicNum() == 6})
                else:
                    return None
            trace = {}
            for i, ref in step["carbon_origins"].items():
                if ref is not None:
                    k, j = ref
                    if j in origins[k]:
                        trace[i] = origins[k][j]
            if len(set(trace.values())) != len(trace):
                return None
            made[step["product"]].append(trace)
            batches.append((tuple(slots), trace))
        rows.append(tuple(batches))
    return rows


def _consistent(steps):
    """Validate saved per-portion data against the chain before display or transfer."""
    chain = tuple(steps)
    if not any("portion_batches" in s or "input_portions" in s or "stock_inventory" in s for s in chain):
        return True
    try:
        chain = sorted(chain, key=lambda s: s["step"])
        inventory = chain[0]["stock_inventory"]
        rows = _allocate(chain, inventory)
        if not rows:
            return False
        parents = {}
        for n, (step, batches) in enumerate(zip(chain, rows), 1):
            deps = tuple(sorted({parents[s] for s in step["inputs"] if s in parents}))
            if (step["step"] != n or step["depends_on"] != deps or step["stock_inventory"] != inventory
                    or step["check"] != "exact_match" or step["product"] != step["forward_product"]
                    or step["portion_batches"] != batches or step["input_portions"] != batches[0][0]
                    or step["traced_portions"] != batches[0][1] or step["mapped_edits"] != _step_edit(step)):
                return False
            for i, (slot, j) in batches[0][1].items():
                if step["route_origins"].get(i) != ("starting material", inventory[slot], j):
                    return False
            if not any(all(mapping[i] == ref for i,ref in step["carbon_origins"].items())
                       for mapping in step["atom_origin_options"]) and step["carbon_origins"]:
                return False
            parents[step["product"]] = n
    except (KeyError, IndexError, TypeError, ValueError, RuntimeError, AttributeError):
        return False
    return True
