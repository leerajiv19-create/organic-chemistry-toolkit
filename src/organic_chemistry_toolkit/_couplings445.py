"""Scoped net couplings of explicit aromatic and alcohol partners."""

_SUZUKI = "aryl chloride Suzuki coupling with an arylboronic acid"
_AMINATIONS = tuple(
    (f"aryl {halide} N-arylation of {partner}", atom, cyclic)
    for halide, atom in (("bromide", "Br"), ("iodide", "I"))
    for partner, cyclic in (("a secondary diarylamine", False), ("carbazole", True))
)
_ETHER = "Mitsunobu ether formation with a phenol"
_CENTER = ("[C@;X4;+0;!H0;R0,R1;!$(C([!#6;!#1])[!#6;!#1]);"
           "!$(C[CX4]([#6])([#6])[#6]);!$(C-C=C):3]")
_STEPS = (_SUZUKI, *(name for name, *_ in _AMINATIONS), _ETHER)


def _families():
    aryl = "[c;+0:1]"
    yield (
        _SUZUKI,
        aryl + "-[Cl;D1;+0].[c;+0:2]-[B;D3;X3;+0](-[OH;D1;+0])-[OH;D1;+0]"
        ">>[c:1]-[c:2]",
        aryl + "-!@[c;+0:2]>>[c:1]Cl.[c:2]B(O)O",
        "Pd with a bulky electron-rich phosphine for C-Cl activation, aqueous "
        "carbonate and heat. Principal biaryl only; inorganic residues omitted. "
        "Check heteroaryl stability, protodeboronation and homocoupling.",
        ("Clc1ccccc1", "OB(O)c1ccccc1"), ("c1ccc(-c2ccccc2)cc1",),
    )

    for name, atom, cyclic in _AMINATIONS:
        # Constrain both remaining N neighbours even in the inverse. The
        # carbazole cut must leave both fused rings intact.
        if cyclic:
            nitrogen, scope = "n", "$(n1c2ccccc2c2ccccc21)"
            donor, product = "c1ccc2[nH]c3ccccc3c2c1", "c1ccc2n(-c3ccccc3)c3ccccc3c2c1"
        else:
            nitrogen, scope = "N", "$(N(-!@c)-!@c)"
            donor, product = "c1ccc(Nc2ccccc2)cc1", "c1ccc(N(c2ccccc2)c2ccccc2)cc1"
        yield (
            name,
            aryl + f"-[{atom};D1;+0:2].[{nitrogen}H;D2;+0;{scope}:3]"
            f">>[c:1]-[{nitrogen}H0:3].[*H:2]",
            aryl + f"-!@[{nitrogen}H0;D3;+0;{scope}:3]"
            f">>[c:1]{atom}.[{nitrogen}H:3]",
            "Pd/biaryl phosphine, base and heat. Net arylation of the N-H "
            "partner; HX denotes formal acid before base capture. Compare "
            "dehalogenation and competing C-arylation. No preference assigned.",
            (atom + "c1ccccc1", donor), (product, atom),
        )

    # One explicit neighbour at the reaction centre on each side: flip
    # local parity, without assuming that the CIP descriptor must change.
    center = _CENTER
    phenyl = "[c;+0;$(c1ccccc1):1]"
    yield (
        _ETHER,
        phenyl + "-[OH;D1;+0:2]." + center + "-[OH;D1;+0:4]"
        ">>[C@@:3]-[OH0:2]-[c:1].[OH2:4]",
        center + "-!@[O;X2;D2;+0:2]-!@" + phenyl + ">>[c:1]-[OH:2].[C@@:3]O",
        "Phenol and accessible alcohol, PPh3 and DIAD in THF. Backside "
        "substitution retains phenolic oxygen and inverts the alcohol centre. "
        "Water is formal dehydration bookkeeping; alcohol oxygen actually "
        "enters phosphine oxide. Check elimination, especially at secondary sites. "
        "A remote secondary amide or carbamate may survive; check N-alkylation.",
        ("Oc1ccccc1", "C[C@H](O)CC"), ("C[C@@H](Oc1ccccc1)CC", "O"),
    )


def _restrictions():
    common = {
        "thiol": "[SH,S-]",
        "free acid": "[C,S,P](=O)[OH,O-]",
        "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "alkyl halide": "[CX4][Cl,Br,I]",
        "epoxide": "C1CO1",
    }
    metal = {
        **common,
        "triflate": "OS(=O)(=O)C(F)(F)F",
        "terminal alkyne": "[CH]#C",
        "multiple halides": "[Cl,Br,I].[Cl,Br,I]",
    }
    nh = "[NH,NH2,nH]"
    amination = {
        **metal,
        "boron partner": "[#5]",
        "hydroxyl": "[OH,O-;!$([O-][N+](=O))]",
        "additional N-H": nh + "." + nh,
        "N-H on halide partner": nh + ".[Cl,Br,I]",
    }
    return {
        _SUZUKI: {
            **metal,
            "bromide or iodide": "[Br,I]",
            "multiple boron sites": "[#5].[#5]",
            "chlorinated boron partner": "[Cl].[#5]",
            "competing amination": nh,
        },
        **{name: amination.copy() for name, *_ in _AMINATIONS},
        _ETHER: {
            **common,
            "additional hydroxyl": "[OH].[OH]",
            "competing N-H": "[NH,NH2,nH;!$([NH](-[CX4])-C(=O)-[#6,O])]",
            "multiple NH sites": "[NH].[NH]",
            **{f"tethered NH ({n} carbons)": "[NH]" + "[CX4]" * n + "[OH]"
               for n in range(1, 6)},
            "azide": "N=[N+]=[N-]",
            "boron partner": "[#5]",
        },
    }
