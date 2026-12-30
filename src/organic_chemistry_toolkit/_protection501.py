"""Single Boc transfer at competing sites and acid release of pyrrolic N."""

from . import _azole487
from ._amines494 import _DONOR

_PHENOL = "mono-Boc protection of a secondary alkylamine and phenol"
_DIAMINES = tuple(f"mono-Boc protection of two {kind} alkylamine sites"
                  for kind in ("primary", "secondary"))
_AZOLES = tuple(f"{ring} N-protection with Boc2O" for ring in ("pyrazole", "imidazole"))
_RELEASE = "pyrrole or indole N-Boc deprotection"
_STEPS = (_PHENOL, *_DIAMINES, *_AZOLES, _RELEASE)


def _families():
    # Keep the two possible arms separate for isotope-asymmetric Boc2O.
    tert = "[CX4;$(C([CH3])([CH3])[CH3])"
    arm = "(=[O:5])[O:6]" + tert + ":7]"
    donor = "[C:4]([O:11][C:12](=[O:13])[O:14]" + tert + ":15])" + arm
    retained = "[C:4](=[O:5])[O:6][C:7]"
    residues = ".[O:11]=[C:12]=[O:13].[OH:14][C:15]"
    recover = ".CC(C)(C)OC(=O)O" + retained
    secondary = "$(N(-[CX4])-[CX4])"
    for name, site, hydrogens, feed, example in (
        (_PHENOL, secondary + ",$(O-c)", 1, "CNCc1ccc(O)cc1", "N(C)Cc1ccc(O)cc1"),
        (_DIAMINES[0], "$(N-[CX4])", 2, "NCCCN", "NCCCN"),
        (_DIAMINES[1], secondary, 1, "CNCCCNC", "N(C)CCCNC"),
    ):
        # Both sites must occur on one feed. Change H only on the captured
        # site, including bracketed isotopes in both directions.
        free = f"[{site};+0;H{hydrogens}"
        masked = f"[{site};+0;H{hydrogens - 1}:1]"
        yield (
            name, f"({free}:1].{free}:2]).{donor}>>([*H{hydrogens - 1}:1]-{retained}.[*:2])" + residues,
            f"({masked}-!@[C:4]{arm}.{free}:2])>>([*H{hydrogens}:1].[*:2])" + recover,
            "Add limiting Boc2O to excess substrate under mild basic conditions. "
            + ("Compare N and O capture; phenoxide formation can increase O-acylation. "
               if name == _PHENOL else "Compare both free nitrogens. ")
            + "Check bis-protection and isolate the mono-adduct. No site ranking.",
            (feed, _DONOR), ("CC(C)(C)OC(=O)" + example, "CC(C)(C)O", "O=C=O"),
        )

    # Match the ring in either direction, independent of which N bears H.
    # In reverse the Boc arm is grouped with the ring but matched separately
    # so either N can regain H. Require exactly one N-Boc diazole below.
    for name, middle, end, feed, example in (
        (_AZOLES[0], "", ":[c:3]", "Cc1cc[nH]n1", "n1nc(C)cc1"),
        (_AZOLES[1], ":[c:3]", "", "Cc1cnc[nH]1", "n1cncc1C"),
    ):
        tail = end + ":[c:8]:[c:9]:1"
        free = "[n;D2;R1:1]1" + middle + ":[n;D2;R1:2]" + tail
        bound = "[nH0:1]1(-" + retained + ")" + middle + ":[nH0:2]" + tail
        bare = "[nH:1]1" + middle + ":[nH0:2]" + tail
        site = "n;R1;H0;D2,D3;!$([n;D3;!$(n-C(=O)OC([CH3])([CH3])[CH3])])"
        ring = f"[{site}:1]1" + middle + f":[{site}:2]" + tail
        yield (
            name, free + "." + donor + ">>" + bound + residues,
            "(" + ring + ".[C;$(C-n):4]" + arm + ")>>" + bare + recover,
            "Boc2O with mild base and catalytic DMAP. Allow ring proton exchange before "
            "N-acylation. Check both N orientations, hydrolysis and further acylation; "
            "no tautomer or site preference assigned.",
            (feed, _DONOR), ("CC(C)(C)OC(=O)" + example, "CC(C)(C)O", "O=C=O"),
        )

    # Same acid chemistry as azole release, on the disjoint all-carbon rim.
    yield (
        _RELEASE,
        "[n;D3;R1;$(n1cccc1):1]-!@[C;D3:2](=[O;D1:3])-[O;D2:4]-[C;D4:5]"
        "(-[0CH3;D1:6])(-[0CH3;D1:7])-[0CH3;D1:8]"
        ">>[nH:1].[O:3]=[C:2]=[O:4].[CH2:6]=[C:5]([CH3:7])[CH3:8]",
        "[nH;R1;$(n1cccc1):1]>>[nH0:1]-C(=O)OC(C)(C)C",
        "Brief TFA treatment then neutralization. Show isobutene and CO2; check "
        "acid-promoted oligomerization, tert-butyl capture and ring sensitivity.",
        ("CC(C)(C)OC(=O)n1ccc2ccccc21",), ("[nH]1ccc2ccccc21", "O=C=O", "C=C(C)C"),
    )


def _restrictions():
    common = {
        "charge": "[!+0]", "explicit hydrogen": "[#1]", "thiol": "[SH]",
        "alkyl halide": "[CX4][Cl,Br,I]", "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "epoxide, aziridine or peroxide": "[$([O,N;r3]),$(OO)]",
        "aldehyde or ketone": "[$([CH]=O),$([#6]C(=O)[#6])]",
        "Michael acceptor": "C=C-C=O", "heterocumulene": "N=C=[O,S]",
        "additional nucleophile": "[NH,NH2,nH,OH].[NH,NH2,nH,OH].[NH,NH2,nH,OH]",
    }
    return {
        _PHENOL: {**common, "two amines": "[NH].[NH]", "two phenols": "[OH].[OH]"},
        **{name: {**common, "aminal": "N-[CX4]-N"} for name in _DIAMINES},
        **{name: {**common, "other nucleophile": "[NH,NH2,OH]", "multiple NH": "[nH].[nH]",
                  "additional N-Boc ring": "n-C(=O)OC(C)(C)C"} for name in _AZOLES},
        _RELEASE: _azole487._restrictions()[_azole487._BOC].copy(),
    }
