"""Single primary substitution, preserving the exact donor and N-H tautomer."""
from ._azole_substitution import _ORIENTATIONS, _ring


_GROUPS = (
    ("bromide", "Br", "Br"), ("iodide", "I", "I"), ("chloride", "Cl", "Cl"),
    ("mesylate", "OS(=O)(=O)C", "O;$(OS(=O)(=O)[CH3])"),
    ("tosylate", "OS(=O)(=O)c1ccc(C)cc1", "O;$(OS(=O)(=O)c1[cH][cH]c([CH3])[cH][cH]1)"),
)
_N = tuple(f"pyrrole or azole N-alkylation with primary {label} ({site})"
           for label, *_ in _GROUPS for site, *_ in _ORIENTATIONS)
_RING_SITES = {
    tail: _N[i * len(_ORIENTATIONS):(i + 1) * len(_ORIENTATIONS)]
    for i, (_, tail, _) in enumerate(_GROUPS)
}
_BY_SITE = {name: sites for sites in _RING_SITES.values() for name in sites}
_PHENOL = "phenol Williamson synthesis"
_AMINO = "amine alkylation"
_S = tuple(f"arenethiol displacement of primary {label}" for label in
           ("mesylate", "tosylate", "bromide with retained chloride"))
_GABRIEL = tuple(f"phthalimide alkylation with primary {label}" for label, *_ in _GROUPS)
_HYDROXYETHYL = tuple(f"pyrrole or azole ethylene oxide opening ({site})"
                      for site, *_ in _ORIENTATIONS)
_STEPS = _N + _S + _GABRIEL + _HYDROXYETHYL
_CARBON = "[CX4;+0;H3,$([CH2]-[#6]);!$(CC([#6])([#6])[#6]):1]"


def _families():
    names = iter(_N)
    for index, (label, tail, leaving) in enumerate(_GROUPS):
        degree = 1 if index < 3 else 2
        partner = _CARBON + f"-[{leaving};D{degree};H0;+0:2]"
        conditions = (
            "Single SN2 under dry basic conditions with a primary or methyl "
            f"{label}. The protonated leaving group denotes the acid equivalent "
            "trapped by base, not isolated acid. "
        )
        imide = "N1C(=O)c2ccccc2C1=O"
        nh = "[NH;D2;+0;$(N1C(=O)c2ccccc2C1=O):3]"
        linked = "[NH0;D3;+0;$(N1C(=O)c2ccccc2C1=O):3]"
        yield (
            _GABRIEL[index],
            partner + "." + nh + ">>[C:1]-[NH0:3].[*H:2]",
            _CARBON + "-!@" + linked + ">>[C:1]" + tail + ".[NH:3]",
            conditions + "Form phthalimide anion first. Release of a primary amine "
            "requires a separate imide cleavage.",
            ("CC" + tail, imide), ("CC" + imide, tail),
        )
        for offset, (_, donor, residue) in enumerate(_ORIENTATIONS):
            def ring(attached, query):
                return _ring(offset, attached=attached, query=query, fused=True)
            if index == 0:
                oxide = "[CH2:1]1-[CH2:2]-[O:8]-1"
                alcohol = "[OH;D1;+0:8]-[CH2:2]-[CH2:1]-"
                yield (
                    _HYDROXYETHYL[offset],
                    oxide + "." + ring(False, True) + ">>[OH:8]-[C:2]-[C:1]-" + ring(True, False),
                    alcohol + ring(True, True) + ">>" + oxide + "." + ring(False, False),
                    "Preform the N anion, add limiting ethylene oxide, then aqueous workup. "
                    "Compare N orientations, C attack and further epoxide addition; no preference.",
                    ("C1CO1", donor), ("OCC" + residue,),
                )
            yield (
                next(names),
                partner + "." + ring(False, True) + ">>[C:1]-" + ring(True, False) + ".[*H:2]",
                _CARBON + "-!@" + ring(True, True) + ">>[C:1]" + tail + "." + ring(False, False),
                conditions + ("Allow sufficient base for competing phenol deprotonation. "
                              "Check phenoxide and exocyclic amino attack before isolation. "
                              if index < 3 else "") +
                "Preform the aromatic N anion. Compare all N orientations, C attack "
                "and further alkylation; no site preference. Reverse uses the indicated NH tautomer.",
                ("CC" + tail, donor), ("CC" + residue, tail),
            )
        if index in (1, 2):
            continue
        mixed = index == 0
        # Require the less reactive handle on a different primary carbon.
        carbon = _CARBON if not mixed else "[CH2;D2;$(C-[CH2]-[CH2]-Cl),$(C-[CH2]-[CH2]-[CH2]-Cl):1]"
        if mixed:
            partner = carbon + "-[Br;D1;+0:2]"
        chain = "ClCCC" if mixed else "CC"
        yield (
            _S[2 if mixed else index-3],
            "[c:3]-[SH;D1;+0:4]." + partner + ">>[c:3]-[SH0:4]-[C:1].[*H:2]",
            "[c:3]-[S;X2;+0:4]-!@" + carbon + ">>[c:3]-[SH:4].[C:1]" + tail,
            conditions + "Use carbonate and limiting arenethiol. Check disulfide formation, "
            "second displacement and possible cyclic sulfonium formation. No selectivity assigned.",
            ("Sc1ccccc1", chain + tail), (chain + "Sc1ccccc1", tail),
        )


def _restrictions(*, compare_sites=True):
    halide = "[CX4]-[Cl,Br,I]"
    sulfonate = "[CX4]-OS(=O)(=O)[#6]"
    common = {
        "other protic group": "[O,N;!H0]",
        "additional aromatic NH": "[nH].[nH]",
        "charged site other than nitro": "[$([!+0]);!$([N+](=O)[O-]);!$([O-][N+]=O)]",
        "competing amine": "[NX3;+0;!$(NC=O);!$(NS(=O)=O)]",
        "epoxide": "[O;r3]",
        "acyl or sulfonyl halide": "[C,S](=O)[Cl,Br,I]",
        "Michael acceptor": "C=C-C=O",
        "additional alkyl halide": halide + "." + halide,
        "additional sulfonate": sulfonate + "." + sulfonate,
        "mixed handles": halide + "." + sulfonate,
        "intramolecular reaction": f"[nH,SH].{halide}",
        "tethered sulfonate": f"[nH,SH].{sulfonate}",
    }
    rules = {name: {**common, "thiol": "[SH]", "terminal alkyne": "[CH]#C",
                    "aldehyde or ketone": "[CX3;H1,$(C(-[#6])-[#6])]=O"}
             for name in _N}
    for name in _S:
        rules[name] = {**common, "other aromatic NH": "[nH]", "multiple thiols": "[SH].[SH]"}
    rules[_S[-1]]["additional alkyl halide"] = ".".join([halide] * 3)
    for name in _GABRIEL:
        rules[name] = {**common, "competing site": "[OH,SH,nH,NH2]",
                       "other NH": "[NH;!$(N1C(=O)c2ccccc2C1=O)]",
                       "multiple NH": "[NH].[NH]", "tethered halide": f"[NH].{halide}",
                       "tethered ester": f"[NH].{sulfonate}"}
        del rules[name]["other protic group"]
    for name in _HYDROXYETHYL:
        rules[name] = {**rules[_N[0]], "additional epoxide": "[O;r3].[O;r3]",
                       "tethered epoxide": "[nH].[O;r3]", "alkyl halide": halide,
                       "sulfonate": sulfonate}
        del rules[name]["epoxide"]
    if not compare_sites:
        return rules
    # Only the halide protocols compare phenolic O and exocyclic amino
    # attack. Never extend that allowance to the electrophile itself.
    for tail in ("Br", "I", "Cl"):
        for name in _RING_SITES[tail]:
            # Mild carbonate conditions: allow a single alpha-haloketone
            # or an azole-bound formyl group, not generic carbonyl mixtures.
            del rules[name]["aldehyde or ketone"]
            rules[name].update({
                "other aldehyde": "[CH;!$(C-c1[nH]aaa1);!$(C-c1a[nH]aa1)]=O",
                "aldehyde on electrophile": f"[CH]=O.{halide}",
                "other ketone": "[CX3;$(C(-[#6])-[#6]);!$(C-[CH2][Br,Cl,I])]=O",
                "multiple carbonyls including aldehyde or ketone": "[CX3;H1,$(C(-[#6])-[#6])]=O.C=O",
                "protic competitor with carbonyl": "[NH2,OH].[CX3;H1,$(C(-[#6])-[#6])]=O",
                "other protic group": "[O,N;!H0;!$([OH]c1ccccc1);!$([NH2][c;r5])]",
                "competing amine": "[NX3;+0;!$(NC=O);!$(NS(=O)=O);!$([NH2][c;r5])]",
                "protic electrophile": f"[OH,NH2].{halide}",
                "multiple phenols": "[OH].[OH]",
                "phenol and amino sites": "[OH].[NH2]",
                "amino group outside NH heterocycle": "[NH2;!$(Nc1[nH]***1);!$(Nc1*[nH]**1)]",
                "additional protic site with sulfide": "[OH,NH2].[#6]-[SX2]-[#6]",
            })
            if tail == "Cl":
                # Allow a conjugated tertiary aniline only on a
                # chloroacetamide. Quaternization can still compete.
                rules[name]["competing amine"] = (
                    "[NX3;+0;!$(NC=O);!$(NS(=O)=O);!$([NH2][c;r5]);"
                    "!$([NH0](-c)(-[CX4])-[CX4])]")
                rules[name]["tertiary aniline without chloroacetamide"] = (
                    "[NH0](-c)(-[CX4])-[CX4].[Cl;!$(Cl[CH2]C(=O)N)]")
                rules[name]["tertiary aniline on azole"] = "[NH0](-c)(-[CX4])-[CX4].[nH]"
    return rules
