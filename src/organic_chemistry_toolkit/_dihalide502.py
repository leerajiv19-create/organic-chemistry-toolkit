"""Conditional single displacement on X-(CH2)n-Y, n = 2 through 12."""

from ._azole_substitution import _ORIENTATIONS, _ring


_HALIDES = ("Cl", "Br", "I")
_KINDS = ("alkyl thiol", "lactam", *(f"azole ({label})" for label, *_ in _ORIENTATIONS))
_STEPS = tuple(f"alpha,omega-dihalide single SN2 loss of {x} with {kind}"
               for x in _HALIDES for kind in _KINDS)
_WARNING = (
    "Compare both ends, elimination, double substitution and intramolecular "
    "cyclization of the retained haloalkyl group. No site or extent preference assigned."
)
_CONDITIONS = (
    "Assume limiting nucleophile, excess dihalide and slow addition in dry polar "
    "aprotic solvent. HX represents formal loss before base capture. "
)


def _site():
    # Trace the entire tether in either direction; the remote halogen stays
    # attached, including its isotope. No disconnected spectator can qualify.
    unit = "-[CH2;D2;R0;+0]"
    paths = ",".join("$(C" + unit * n + "-[Cl,Br,I;D1;+0])" for n in range(1, 12))
    return f"[CH2;D2;R0;+0;{paths}:1]"


def _donors():
    yield (
        "[SH;D1;+0;$(S-[CX4]):3]", "[SH0;D2;+0;$(S-[CX4]):3]",
        "[SH0:3]", "[SH:3]", "CCS", "SCC",
        "Generate thiolate with base. Check further alkylation to sulfonium salts.",
    )
    lactam = ";+0;r4,r5,r6,r7,r8;$(N(@[CX4,c])@C(=O)@[#6]):3]"
    yield (
        "[NH;D2" + lactam, "[NH0;D3" + lactam, "[NH0:3]", "[NH:3]",
        "O=C1CCCN1", "N1CCCC1=O",
        "Preform the lactam anion. O-alkylation, enolization and C attack can compete.",
    )
    for offset, donor, residue in (
        (0, "Cc1cc[nH]n1", "n1ccc(C)n1"),
        (1, "Cc1cc[nH]n1", "n1nccc1C"),
        (2, "Cc1cnc[nH]1", "n1cnc(C)c1"),
    ):
        def query(attached):
            ring = _ring(offset, attached=attached, query=True, fused=True)
            if offset == 0:
                ring = ring.replace(":3]", ";$(n1:n:a:a:a:1),$(n1:a:n:a:a:1):3]")
            return ring

        yield (
            query(False), query(True), _ring(offset, attached=True, query=False),
            _ring(offset, attached=False, query=False), donor, residue,
            "Form the azolide with base. Compare all ring N regioisomers, C attack "
            "and quaternization. Reverse restores the indicated NH tautomer.",
        )


def _families():
    site = _site()
    names = iter(_STEPS)
    for x in _HALIDES:
        for donor, attached, link, free, example, residue, note in _donors():
            yield (
                next(names),
                site + f"-[{x};D1;+0:2]." + donor + ">>[CH2:1]-" + link + ".[*H:2]",
                site + "-!@" + attached + f">>[CH2:1]{x}." + free,
                _CONDITIONS + note + " " + _WARNING,
                (x + "CCCC" + x, example), (x + "CCCC" + residue, x),
            )


def _restrictions():
    common = {
        "charged partner": "[!+0]", "explicit hydrogen": "[#1]",
        "amine or additional amide": "[NH2,NH3]", "alcohol or phenol": "[OH]",
        "epoxide or aziridine": "[O,N;r3]", "activated acyl group": "C(=O)[Cl,Br,I,F]",
        "anhydride": "C(=O)OC=O", "sulfonyl halide": "S(=O)(=O)[F,Cl,Br,I]",
        "aldehyde or ketone": "[$([CH]=O),$([#6]C(=O)[#6])]",
        "haloalkyl donor": "[CX4][Cl,Br,I].[SH,NH,nH]",
    }
    return {name: {**common, "multiple acidic sites": "[SH,NH,nH].[SH,NH,nH]"}
            for name in _STEPS}
