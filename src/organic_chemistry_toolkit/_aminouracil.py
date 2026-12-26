"""N1-substituted 6-aminouracils and competing single methyl transfers."""

_CLOSURES = tuple(f"6-aminouracil from N-alkylurea and {arm} cyanoacetate"
                  for arm in ("methyl", "ethyl"))
_SITES = ("N3", "O2", "O4", "exocyclic N")
_METHYLATIONS = tuple(f"6-aminouracil {site} methylation with dimethyl sulfate" for site in _SITES)
_STEPS = (*_CLOSURES, *_METHYLATIONS)


def _ring(site=None, *, query=False):
    # Ring numbers are atom map numbers. Only N3 loses H for either
    # oxygen pathway; the new C-O bond replaces a carbonyl double bond.
    n1 = "[nH0;D3;R1;+0;$(n-[CX4]):1]" if query else "[nH0:1]"
    methyl = "[CH3;D1;+0:10]" if query else "[CH3:10]"
    n3 = "[nH:3]" if site in (None, "exocyclic N") else "[nH0:3]"
    if query and site in ("O2", "O4"):
        n3 = "[nH0;D2;+0:3]"
    if site == "N3":
        n3 += "(-" + methyl + ")"
    amino = "[NH:9]-" + methyl if site == "exocyclic N" else "[NH2:9]"
    o2 = "-[O:7]-" + methyl if site == "O2" else "=[O:7]"
    o4 = "-[O:8]-" + methyl if site == "O4" else "=[O:8]"
    return f"{n1}1:[c:2]({o2}):{n3}:[c:4]({o4}):[cH:5]:[c:6]:1-{amino}"


def _families():
    for name, arm, alkoxy in zip(_CLOSURES, ("C", "CC"), ("[CH3:12]", "[CH2:12]-[CH3:13]")):
        yield (
            name,
            "[NH;D2;+0;$(N-[CX4]):1]-[C;D3;+0:2](=[O:7])-[NH2;D1;+0:3]."
            "[N;D1;+0:9]#[C:6]-[CH2:5]-[C:4](=[O:8])-[O;D2;+0:11]-" + alkoxy
            + ">>" + _ring() + ".[OH:11]-" + alkoxy,
            _ring(query=True) + ">>[NH:1]-[C:2](=[O:7])-[NH2:3]."
            "[NH0:9]#[C:6]-[CH2:5]-[C:4](=[O:8])O" + arm,
            "Warm with matching alkoxide in the corresponding alcohol, then neutralize. "
            "Net ester substitution by the terminal urea N and closure onto the nitrile "
            "by the substituted N give the N1-alkyl product after proton transfers. "
            "The nitrile N becomes the exocyclic amino group. Check hydrolysis and incomplete closure.",
            ("CCNC(N)=O", arm + "OC(=O)CC#N"), ("CCn1c(N)cc(=O)[nH]c1=O", arm + "O"),
        )

    donor = "[CH3;D1;+0:10]-[O;D2;+0:11]-[S;D4;+0:12](=[O:13])(=[O:14])-[O;D2;+0:15]-[CH3:16]"
    sulfate = "[OH:11]-[S:12](=[O:13])(=[O:14])-[O:15]-[CH3:16]"
    for site, name, example in zip(_SITES, _METHYLATIONS, (
        "CCn1c(N)cc(=O)n(C)c1=O", "CCn1c(N)cc(=O)nc1OC",
        "CCn1c(N)cc(OC)nc1=O", "CCn1c(NC)cc(=O)[nH]c1=O",
    )):
        yield (
            name,
            _ring(query=True) + "." + donor + ">>" + _ring(site) + "." + sulfate,
            _ring(site, query=True) + ">>" + _ring() + ".[CH3:10]OS(=O)(=O)OC",
            f"Aqueous base and dimethyl sulfate. Model one SN2 methyl transfer to {site}. "
            "Compare ring N3, both O sites of the delocalized anion and exocyclic amino N. "
            "Methyl hydrogen sulfate is formal bookkeeping before neutralization. "
            "Check hydrolysis and further alkylation; no site preference assumed.",
            ("CCn1c(N)cc(=O)[nH]c1=O", "COS(=O)(=O)OC"), (example, "COS(=O)(=O)O"),
        )


def _restrictions():
    common = {
        "charged species": "[!+0]", "free OH or SH": "[OH,SH]",
        "alkyl halide or epoxide": "[$([CX4][Cl,Br,I]),$([O;r3])]",
    }
    return {
        **{name: {**common, "additional carbonyl": "C=O.C=O",
                  "additional nitrogen on urea": "NC(=O)N.[#7]"}
           for name in _CLOSURES},
        **{name: {**common, "additional nitrogen": "n1c(=O)[nH]c(=O)cc1N.[#7]",
                  "other sulfur nucleophile": "[S;X2]", "additional acyl group": "C=O"}
           for name in _METHYLATIONS},
    }


def _rivals(reaction, inputs):
    """Recompute competing groups on the same inputs, keeping coproducts together."""
    from .planning import reaction_outcomes

    groups = []
    for name in _METHYLATIONS:
        if name == reaction:
            continue
        report = reaction_outcomes(inputs[0], name, inputs[1])
        if not (report["blocked"] or report["hit_match_cap"] or report["invalid_outcomes"]):
            groups.extend(report["outcomes"])
    return tuple(dict.fromkeys(groups))
