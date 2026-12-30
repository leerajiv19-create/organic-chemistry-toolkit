"""Amine capture of heterocumulenes and Hantzsch cyclization."""

_CAPTURES = {
    "S": "limiting isothiocyanate capture by a primary amine alongside another NH",
    "O": "limiting isocyanate capture by a primary amine alongside another NH",
}
_SECONDARY = {
    "S": "N-alkylaniline addition to an isothiocyanate",
    "O": "N-alkylaniline addition to an aryl isocyanate",
}
_CLOSURES = {
    (kind, x): f"Hantzsch {kind} formation with an alpha-{prefix} ketone"
    for kind in ("N-arylaminothiazole", "3-substituted 2-iminothiazoline", "2-organoiminothiazoline")
    for x, prefix in (("Br", "bromo"), ("Cl", "chloro"))
}
_STEPS = (*_CAPTURES.values(), *_SECONDARY.values(), *_CLOSURES.values())


def _families():
    # Keep simple monoamines in their existing families. The grouped spectator
    # must be on the amine feed; the second capture uses the same net edit.
    for atom, name in _CAPTURES.items():
        donor = f"[N;X2;+0;$(N-[c,CX4]):2]=[C;X2;+0:3]=[{atom};D1;+0:4]"
        bound = f"[C;X3;+0:3](=[{atom};D1;+0:4])-!@[NH;D2;+0;$(N-[c,CX4]):2]"
        spectator = "[NH,NH2;+0:5]"
        yield (
            name,
            f"([NH2;D1;+0;$(N-[c,CX4]):1].{spectator}).{donor}"
            f">>([NH:1]-[C:3](=[{atom}:4])-[NH:2].[*:5])",
            f"([NH;D2;+0;$(N-[c,CX4]):1]-!@{bound}.{spectator})"
            f">>([NH2:1].[*:5]).[NH0:2]=[C:3]=[{atom}:4]",
            "Add limiting donor slowly to excess free amine under dry, neutral conditions. "
            "Attack at the central carbon and proton transfer give one addition per step. "
            "Compare both diamine sites, bis-addition and ortho cyclization. Isolate the "
            "mono-adduct before a second capture; check competing N or S reaction of "
            "an existing (thio)urea. No site or extent preference.",
            ("Nc1ccc(N)cc1", f"CCN=C={atom}"), (f"CCNC(={atom})Nc1ccc(N)cc1",),
        )
        arylalkyl = "$(N(-c)-[CX4])"
        if atom == "O":  # Alkyl isocyanates are covered in _nitrogen469.
            donor = donor.replace("[c,CX4]", "c")
            bound = bound.replace("[c,CX4]", "c")
        yield (
            _SECONDARY[atom],
            f"[NH;D2;+0;{arylalkyl}:1].{donor}>>[NH0:1]-[C:3](=[{atom}:4])-[NH:2]",
            f"[NH0;D3;+0;{arylalkyl}:1]-!@{bound}>>[NH:1].[NH0:2]=[C:3]=[{atom}:4]",
            "Use the free secondary amine under dry conditions. Central carbon addition "
            "and proton transfer give a trisubstituted product. Check steric hindrance, "
            "reduced arylamine nucleophilicity and donor hydrolysis.",
            ("CNc1ccccc1", f"{atom}=C=Nc1ccccc1"), (f"CN(c1ccccc1)C(={atom})Nc1ccccc1",),
        )

    # C4 comes from the carbonyl and C5 from the halomethyl group. Separate
    # reverse rules recover the exact halide without stock substitutions.
    for (kind, x), name in _CLOSURES.items():
        nh = "NH;D2;+0;$(N-[c,CX4])"
        nh2 = "NH2;D1;+0"
        substituted_n = "[nH0;D3;+0;$(n-!@[c,CX4]):5]"
        if kind == "N-arylaminothiazole":
            ring, outside = nh2, "NH;D2;+0;$(N-c)"
            branch, n = "-[NH;D2;+0;$(N-c):6]", "[nH0;D2;+0:5]"
            feed, product = "NC(=S)Nc1ccccc1", "Cc1csc(Nc2ccccc2)n1"
        elif kind == "3-substituted 2-iminothiazoline":
            ring, outside = nh, nh2
            branch, n = "=[NH;D1;+0:6]", substituted_n
            feed, product = "NC(=S)Nc1ccccc1", "N=c1scc(C)n1-c1ccccc1"
        else:
            # Both NH queries must be identical so either N can enter the ring.
            ring, outside = nh, nh
            branch, n = "=[NH0;D2;+0;$(N-[c,CX4]):6]", substituted_n
            feed, product = "CNC(=S)NC", "CN=c1scc(C)n1C"
        thiourea = f"[S;D1;+0:3]=[C;X3;+0:4](-!@[{ring}:5])-!@[{outside}:6]"
        cycle = f"[s;D2:3]1:[c:4]({branch}):{n}:[c;D3;$(c-!@[#6]):2]:[cH;D2:1]:1"
        yield (
            name,
            f"[CH2;D2;+0:1](-[{x};D1;+0:8])-[C;X3;+0;$(C(-[#6])-[#6]):2]=[O:9]."
            f"{thiourea}>>{cycle}.[OH2:9].[{x}H:8]",
            f"{cycle}>>[CH2:1]({x})-[C:2]=O.{thiourea}",
            "Warm the alpha-halomethyl ketone and thiourea in ethanol, then neutralize. "
            "Net S-alkylation, N closure and dehydration; HX shown before neutralization. "
            "Compare closure through either nitrogen and incomplete S-alkylation. "
            "Changing the ring N substituent changes connectivity; amino/imino tautomers "
            "where possible, protonation and imine geometry are not ranked.",
            ("CC(=O)C" + x, feed), (product, "O", x),
        )


def _restrictions():
    common = {
        "charge outside nitro": "[!+0;!$([N+](=O)[O-]);!$([O-][N+]=O)]",
        "protic competitor": "[OH,SH,nH]",
        "epoxide or aziridine": "[O,N;r3]",
        # Match two distinct acyl centres in an anhydride. A recursive
        # O-C=O query alone can match the starting ester carbonyl again.
        "activated acyl group": "[$(C(=O)[F,Cl,Br,I]),$(C(=O)Oc),$(C(=O)OC=O)]",
        "sulfonyl halide": "S(=O)(=O)[F,Cl,Br]",
        "Michael acceptor": "C=C-C=O",
        "aldehyde": "[CH,CH2]=O",
    }
    capture = {
        **common, "alkyl halide": "[CX4][Cl,Br,I]", "ketone": "[#6]C(=O)[#6]",
        "multiple donors": "N=C=[O,S].N=C=[O,S]", "amino donor": "[NH,NH2].N=C=[O,S]",
        "hydrazine or hydroxylamine": "[NH,NH2]-[N,O]",
    }
    primary = {
        **capture, "secondary amine": "[NH;!$(NC=[O,S]);!$(NS(=O)=O)]",
        "third primary amine": "[NH2].[NH2].[NH2]",
    }
    closure = {
        **common, "another alkyl halide": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]",
        "another ketone": "[#6]C(=O)[#6].[#6]C(=O)[#6]",
        "free amine": "[NH,NH2;!$(NC=[O,S]);!$(NS(=O)=O)]",
        "another thiocarbonyl": "C=S.C=S", "heterocumulene": "N=C=[O,S]",
        "haloalkyl thiourea": "[CX4][Cl,Br,I].C=S",
    }
    return {
        **{name: primary.copy() for name in _CAPTURES.values()},
        **{name: {**capture, "additional NH": "[NH,NH2].[NH,NH2]"} for name in _SECONDARY.values()},
        **{name: closure.copy() for name in _CLOSURES.values()},
    }
