"""Net aminoguanidine ester aminolysis and 3-amino-1,2,4-triazole closure."""

# Maps 1–5 follow ring numbering. The hydrazino terminus becomes N1;
# map 6 remains exocyclic. In the hydrazone drawing the two NH2 groups
# on C3 are equivalent before isotopic substitution.
_DONORS = (
    ("aminoguanidine", "NNC(=N)N",
     "[NH2;D1;+0:1]-[NH;D2;+0:2]-[C;D3;+0:3](=[NH;D1;+0:4])-[NH2;D1;+0:6]",
     "[NH2:1]-[NH:2]-[C:3](=[NH:4])-[NH2:6]"),
    ("aminoguanidine hydrazone tautomer", "NN=C(N)N",
     "[NH2;D1;+0:1]-[N;D2;H0;+0:2]=[C;D3;+0:3](-[NH2;D1;+0:4])-[NH2;D1;+0:6]",
     "[NH2:1]-[NH0:2]=[C:3](-[NH2:4])-[NH2:6]"),
)
_ESTERS = (("methyl", "C", "[CH3:9]"), ("ethyl", "CC", "[CH2:9]-[CH3:10]"))
_FORMS = ((1, "CCc1[nH]nc(N)n1"), (2, "CCc1n[nH]c(N)n1"), (4, "CCc1nnc(N)[nH]1"))


def _name(donor, alkyl, nh):
    return f"3-amino-1,2,4-triazole from {donor} and {alkyl} ester ({nh}H)"


_STEPS = tuple(_name(d, a, h) for d, *_ in _DONORS for a, *_ in _ESTERS for h, _ in _FORMS)


def _ring(nh, *, query):
    def nitrogen(pos):
        count = int(nh == pos)
        return f"[nH{count};D2;+0:{pos}]" if query else f"[nH{count}:{pos}]"

    c5 = "[c;R1;+0;H1,$(c-!@[#6]):5]" if query else "[c:5]"
    amino = "[c;R1;+0:3](-[NH2;D1;+0:6])" if query else "[c:3](-[NH2:6])"
    return f"{nitrogen(1)}1:{nitrogen(2)}:{amino}:{nitrogen(4)}:{c5}:1"


def _families():
    ester = "[C;X3;+0;H1,$(C-[#6]):5](=[O;D1;+0:7])-[O;D2;+0:8]-"
    for donor, feed, site, restored in _DONORS:
        for alkyl, tail, chain in _ESTERS:
            for nh, example in _FORMS:
                yield (
                    _name(donor, alkyl, nh),
                    site + "." + ester + chain + ">>" + _ring(nh, query=False)
                    + ".[OH2:7].[OH:8]-" + chain,
                    _ring(nh, query=True) + ">>" + restored + ".[C:5](=O)O" + tail,
                    "Net model: warm the free base with the ester. Terminal hydrazino N "
                    "acylation releases alcohol; guanidino N closure on the acyl carbon "
                    "and dehydration under heat release carbonyl O as water. Neutralize. "
                    "Compare stalled acylation, hydrolysis and, for conjugated esters, "
                    "competing Michael addition. No preference among 1H, 2H and 4H tautomers.",
                    (feed, "CCC(=O)O" + tail), (example, "O", "O" + tail),
                )


def _restrictions():
    return {name: {
        "extra carbonyl": "C=O.C=O",
        "free amino group on ester": "[NH,NH2,nH].C=O",
        "free hydroxy or thiol group": "[OH,SH,O-,S-]",
        "alkyl halide": "[CX4][Cl,Br,I]",
        "epoxide": "[O;r3]",
        "nitrile": "C#N",
        "sulfonyl halide": "S(=O)(=O)[F,Cl,Br,I]",
    } for name in _STEPS}
