"""Net aldehyde capture and separate exhaustive reduction of aldoxime ethers."""

_ARMS = (("methyl", "C", "[CH3;D1;+0:5]"),
         ("ethyl", "CC", "[CH2;D2;+0:5]-[CH3;D1;+0:6]"))
_CAPTURE = tuple(f"aldehyde condensation with O-{alkyl}hydroxylamine"
                 for alkyl, _, _ in _ARMS)
_REDUCE = tuple(f"LiAlH4 reduction of O-{alkyl} aldoxime ether"
                for alkyl, _, _ in _ARMS)
_STEPS = tuple(name for pair in zip(_CAPTURE, _REDUCE) for name in pair)

# The same carbon-bound CH is required on both sides of the condensation.
_CH = "[CH;D2;+0;$(C-[#6]):1]"
_AMINE = "[CH2;D2;+0;$(C-[#6]):1]-[NH2;D1;+0:2]"


def _families():
    for capture, reduce, (_, tail, arm) in zip(_CAPTURE, _REDUCE, _ARMS):
        ether = _CH + "=[N;H0;D2;+0:2]-[O;D2;+0:3]-" + arm
        intermediate = tail + "ON=Cc1ccc(CO)cc1"
        yield (
            capture,
            _CH + "=[O;D1;+0:4].[NH2;D1;+0:2]-[O;D2;+0:3]-" + arm +
            ">>[CH:1]=[NH0:2]-[O:3]-" + arm + ".[OH2:4]",
            ether + ">>[CH:1]=O.[NH2:2]-[O:3]-" + arm,
            "Free alkoxyamine in mildly acidic aqueous ethanol at room temperature, "
            "then isolate. N attacks the aldehyde carbon; proton transfers and "
            "dehydration release the carbonyl oxygen as water. Reversible net "
            "condensation; E/Z alternatives unranked, geometry unspecified.",
            ("O=Cc1ccc(CO)cc1", "NO" + tail), (intermediate, "O"),
        )
        yield (
            reduce,
            ether + ">>[CH2:1]-[NH2:2].[OH:3]-" + arm,
            _AMINE + ">>[CH:1]=[NH0:2]O" + tail,
            "Excess LiAlH4 in dry THF, warm, then aqueous workup. Allow extra "
            "hydride for free OH; workup restores the alcohol. Net C=N reduction "
            "and N-O cleavage give the primary amine and ROH from the alkoxy arm. "
            "Either E/Z precursor converges; compare incomplete N-O cleavage. "
            "Aluminium salts omitted.",
            (intermediate,), ("NCc1ccc(CO)cc1", tail + "O"),
        )


def _restrictions():
    common = {
        "charged site": "[!+0]",
        "unsupported element": "[!#6;!#7;!#8;!#9;!Cl;!Br]",
        "alkyl halide": "[CX4][Cl,Br]",
        "epoxide": "[O;r3]",
        "peroxide": "OO",
        "additional nitrogen": "[#7].[#7]",
    }
    return {
        **{name: {
            **common, "additional carbonyl": "C=O.C=O",
            "nitrogen on aldehyde substrate": "C=O.[#7]",
            "conjugated enal": "C=C-C=O",
        } for name in _CAPTURE},
        **{name: {
            **common, "competing carbonyl": "C=O",
            "conjugated aldoxime ether": "C=C-C=N",
        } for name in _REDUCE},
    }
