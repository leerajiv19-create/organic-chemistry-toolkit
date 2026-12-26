"""Net mono-opening of saturated cyclic and ortho-phthalic anhydrides."""

_RINGS = ("succinic", "glutaric", "phthalic")
# Explicit H counts also handle bracketed isotope-labelled nucleophiles.
_PARTNERS = (
    ("primary amine", "NH2;D1;X3;$(N-[CX4,c])", "NH;D2;X3;$(N-[CX4,c])",
     "[NH2:8]", "[NH:8]", "CCN", "NCC"),
    ("secondary amine", "NH;D2;X3;$(N(-[CX4,c])-[CX4,c])",
     "NH0;D3;X3;$(N(-[CX4,c])-[CX4,c])", "[NH:8]", "[NH0:8]", "CNC", "N(C)C"),
    ("alcohol", "OH;D1;X2;$(O-[CX4])", "OH0;D2;X2;$(O-[CX4])",
     "[OH:8]", "[OH0:8]", "CCO", "OCC"),
)


def _name(ring, kind):
    article = "an" if kind == "alcohol" else "a"
    return f"{ring} anhydride mono-opening with {article} {kind}"


_STEPS = tuple(_name(ring, kind) for ring in _RINGS for kind, *_ in _PARTNERS)


def _families():
    # Keep both carbonyls in one connected template. Atom 7 stays on the
    # unreacted acyl group as the acid OH; atom 8 arrives with the partner.
    for ring in _RINGS:
        if ring == "phthalic":
            closed = opened = "[c;+0;$(c1ccccc1):3]:[c;+0;$(c1ccccc1):4]"
            path = "[c:3]:[c:4]"
            example = "c2ccccc2"
        else:
            sites = (3, 4) if ring == "succinic" else (3, 4, 9)
            closed = "-".join(f"[C;X4;+0;R1:{i}]" for i in sites)
            opened = closed.replace("R1", "R0")
            path = "-".join(f"[C:{i}]" for i in sites)
            example = "C" * len(sites)
        carbonyl = "[C;X3;+0:5](=[O;D1;+0:6])"
        cyclic = ("[C;X3;+0:1]1(=[O;D1;+0:2])-" + closed + "-" + carbonyl
                  + "-[O;D2;X2;+0:7]-1")
        acid = ("[C;X3;+0:1](=[O;D1;+0:2])-" + opened + "-" + carbonyl
                + "-[OH;D1;X2;+0:7]")
        for kind, free, bound, donor, attached, stock, end in _PARTNERS:
            conditions = (
                "One equivalent of alcohol, catalytic DMAP and pyridine; avoid "
                "forcing acid esterification to the diester."
                if kind == "alcohol" else
                "One equivalent of free amine; primary amine products can "
                "cyclize to imides on heating or dehydration."
            )
            yield (
                _name(ring, kind),
                cyclic + f".[{free};+0:8]>>" + attached + "-[C:1](=[O:2])-"
                + path + "-[C:5](=[O:6])-[OH:7]",
                f"[{bound};+0:8]-!@" + acid + ">>[C:1]1(=[O:2])-"
                + path + "-[C:5](=[O:6])-[OH0:7]-1." + donor,
                conditions + " Dry, mild conditions without heat or dehydrating "
                "agents, then acid workup. Net mono-opening only; compare both "
                "acyl sites without assigning a preference.",
                ("O=C1" + example + "C(=O)O1", stock),
                ("O=C(O)" + example + "C(=O)" + end,),
            )


def _restrictions():
    anhydride = "C(=O)OC(=O)"
    nh = "[NH,NH2,nH]"
    common = {
        "additional anhydride": anhydride + "." + anhydride,
        "free acid": "[C,S,P](=O)[OH,O-]",
        "thiol": "[SH,S-]",
        "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "isocyanate": "N=C=O",
        "epoxide": "C1CO1",
        "protonated amine": "[N+;!H0]",
    }
    return {
        name: {
            **common,
            "competing N-H": nh,
            "multiple hydroxyls": "[OH].[OH]",
            "hydroxyl on anhydride partner": "[OH]." + anhydride,
        } if name.endswith("alcohol") else {
            **common,
            "competing hydroxyl": "[OH,O-;!$([O-][N+](=O))]",
            "multiple N-H sites": nh + "." + nh,
            "N-H on anhydride partner": nh + "." + anhydride,
            "aldehyde or ketone": "[$([CH](=O)[#6]),$([#6]C(=O)[#6])]",
        }
        for name in _STEPS
    }
