"""Net ring transformations with matched stock-side and product-side atom identities."""

_MITS_SECONDARY = "secondary alcohol inversion with phthalimide"
_HALO_CLOSURE = "hydroxy haloamide cyclization to morpholinone"
_BROMINATE = "1,3-diketone methylene bromination with bromine"
_AMINOTHIAZOLE = "Hantzsch cyclization with N-alkylthiourea"
_PYRIDINES = tuple(f"{n}-substituted pyridine hydrogenation" for n in (2, 3, 4))
_STEPS = (_MITS_SECONDARY, _HALO_CLOSURE, _BROMINATE, _AMINOTHIAZOLE, *_PYRIDINES)


def _families():
    from ._advanced_families import _PHTHAL_RING

    # Two explicitly ordered carbon neighbours and H define the reacting
    # tetrahedron. Invert the arrangement, not the post-reaction CIP label.
    alcohol = "[#6:14]-[C@H;X4;!r3;!r4;!$(C-[CX4;H0]):1](-[#6:15])-[OH;D1;+0]"
    imide = "[NH;D2;+0:2]" + _PHTHAL_RING
    linked = "[#6:14]-[C@@H:1](-[#6:15])-[NH0:2]" + _PHTHAL_RING
    yield (
        _MITS_SECONDARY, alcohol + "." + imide + ">>" + linked,
        linked + ">>" + alcohol + "." + imide,
        "Mitsunobu substitution with phthalimide, PPh3 and azodicarboxylate. "
        "Backside displacement inverts the alcohol center. Check elimination and steric hindrance; "
        "the original oxygen leaves with the omitted phosphine oxide.",
        ("C[C@H](O)CC", "O=C1NC(=O)c2ccccc21"), ("C[C@@H](N1C(=O)c2ccccc2C1=O)CC",),
    )
    # The primary alpha carbon is attacked by a tethered alkoxide. No
    # substitution at either stereocenter in the original amino alcohol.
    tether = "[CX4:2]-!@[CX4:3]-!@[NH;D2;+0:4]-!@[C:5](=[O:6])-[CH2:7]"
    ring = "[O;D2;+0:1]1-[CX4:2]-[CX4:3]-[NH:4]-[C:5](=[O:6])-[CH2:7]-1"
    yield (
        _HALO_CLOSURE, "[OH;D1;+0:1]-" + tether + "-[Cl,Br:8]>>" + ring + ".[*H:8]",
        ring + ">>[OH:1]-" + tether + "Br",
        "Base, dilute conditions. Intramolecular alkoxide substitution on a primary alpha haloamide; "
        "HX denotes the acid equivalent before neutralization. Intermolecular substitution can compete.",
        ("OCCNC(=O)CBr",), ("O=C1COCCN1", "Br"),
    )
    left = "[C:2](=[O:3])"
    right = "[C:4](=[O:5])"
    core = "[#6:6]-" + left + "-[CH2:1]-" + right + "-[#6:7]"
    bromo = "[#6:6]-" + left + "-[CH:1]([Br:8])-" + right + "-[#6:7]"
    yield (
        _BROMINATE, core + ".[Br;D1;+0:8]-[Br;D1;+0:9]>>" + bromo + ".[BrH:9]",
        bromo + ">>" + core + ".[Br:8]Br",
        "One equivalent Br2 under mild acidic enolization conditions. Central methylene candidate; "
        "other enols and further bromination may compete. HBr shown.",
        ("CC(=O)CC(C)=O", "BrBr"), ("CC(=O)C(Br)C(C)=O", "Br"),
    )
    # A substituted thiourea retains the alkylated N outside the ring in
    # this connectivity. The other orientation can give an imino isomer.
    thiourea = "[S;X1;+0:3]=[C:4]([NH2;D1;+0:5])-[NH;D2;+0:6]-[CX4:7]"
    thiazole = "[s:3]1:[c:4](-[NH:6]-[C:7]):[nH0:5]:[c:2]:[c:1]:1"
    yield (
        _AMINOTHIAZOLE,
        "[C;X4;H1,H2;!R,r5,r6,r7;!$([CH]([!#6])([!#6])):1]([Br,Cl:8])"
        "-[CX3;+0;$(C(=O)([#6])[#6]):2]=[O:9]." + thiourea +
        ">>" + thiazole + ".[OH2:9].[*H:8]",
        "[s;D2:3]1:[c:4](-[NH;D2;+0:6]-[CX4:7]):[n;D2;+0:5]:[c;D3;$([c]-[#6]):2]:[c:1]:1"
        ">>[C:1](Br)-[C:2]=O." + thiourea,
        "Alpha-halo ketone and mono-N-alkylthiourea, then neutral workup. Net thiazole formation "
        "with water and HX. Check alternative N closure, competing carbonyls and elimination.",
        ("CC(=O)CBr", "CNC(N)=S"), ("CNC1=NC(C)=CS1", "O", "Br"),
    )
    for position, name in enumerate(_PYRIDINES, 2):
        # Start at the sole substituted carbon. Sites 2 and 3 become
        # stereogenic; the two paths in an unlabelled 4-isomer are equivalent.
        aromatic = ["[c;D3;r6;R1:1]1"]
        saturated = ["[CH;D3;r6;R1:1]1"]
        for i in range(2, 7):
            aromatic.append(f"[n;D2;H0;+0;R1:{i}]" if i == position else f"[cH;R1:{i}]")
            saturated.append(f"[NH;D2;+0;R1:{i}]" if i == position else f"[CH2;R1:{i}]")
        a, b = ":".join(aromatic) + ":1", "-".join(saturated) + "-1"
        example = "Cc1" + "c"*(position-2) + "n" + "c"*(6-position) + "1"
        yield (
            name, a + ">>" + b, b + ">>" + a,
            "Catalytic hydrogenation of one monosubstituted pyridine under forcing conditions, "
            "then neutral workup. Three H2 equivalents implicit. Check substituent stability; no face preference.",
            (example,), (example.upper(),),
        )


def _restrictions():
    amine = "[NX3;H1,H2;+0;!$(N[C,S,P]=[O,S])]"
    return {
        _MITS_SECONDARY: {"multiple hydroxyls": "[OH].[OH]", "free amine": amine,
                          "free thiol": "[SH]", "allylic site": "C=C[CH][OH]"},
        _HALO_CLOSURE: {"multiple hydroxyls": "[OH].[OH]", "free amine": amine,
                        "free thiol": "[SH]", "another alkyl halide": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]",
                        "acyl halide": "C(=O)[Cl,Br]"},
        _BROMINATE: {"alkene or alkyne": "[$(C=C),$(C#C)]", "free amine": amine,
                     "phenol": "c[OH]", "additional carbonyl": "C=O.C=O.C=O",
                     "sulfide or thiol": "[S;X2]"},
        _AMINOTHIAZOLE: {"acyl halide": "C(=O)[Cl,Br]", "aldehyde": "[CH]=O",
                         "additional carbonyl": "C=O.C=O.C=O", "free amine": amine,
                         "multiple alkyl halides": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]",
                         "free acid": "C(=O)[OH]", "free thiol": "[SH]"},
        **{name: {"unsaturation": "[$(C=C),$(C#C),$(C#N),$(C=N)]",
                  "aldehyde or ketone": "[CX3;H1,$(C([#6])[#6])]=O",
                  "additional aromatic ring": "a1aaaaa1.a",
                  "sulfur": "[#16]", "nitro": "[N+](=O)[O-]", "halide": "[Cl,Br,I]",
                  "benzyl group": "c[CH2][O,N]"} for name in _PYRIDINES},
    }
