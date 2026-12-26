"""Net SNAr by an N-H pyrrole or azole, retaining the donor's drawn tautomer."""

from ._azine_routes import _HALIDES

_ORIENTATIONS = (
    ("drawn NH", "c1cc[nH]c1", "n2cccc2"),
    ("adjacent N", "c1cc[nH]n1", "n2nccc2"),
    ("nonadjacent N", "c1cnc[nH]1", "n2cncc2"),
)
_STEPS = tuple(
    f"activated aryl or azine {x} displacement by pyrrole or azole ({label})"
    for x, _ in _HALIDES for label, *_ in _ORIENTATIONS
)


def _ring(offset, *, attached, query, fused=False):
    # Start at the attacking N (3). The original NH is 3, 4 or 5; traversing
    # the cycle in both directions also reaches positions 7 and 6. Keep the
    # other atoms in place, including substituents and isotope labels.
    atoms = []
    for i in range(5):
        if i in (0, offset):
            h = int(not attached and i == offset)
            degree = 3 if attached and not i else 2
            atom = f"nH{h}"
            if query:
                atom += f";D{degree};+0;R1;!$(n1nnnn1)"
        else:
            atom = "$([c;X3]),$([nH0;D2]);+0" + ("" if fused else ";R1") if query else "*"
        atoms.append(f"[{atom}:{3+i}]")
    return atoms[0] + "1:" + ":".join(atoms[1:]) + ":1"


def _families():
    from ._advanced_families import _AZOLE_SITE as site
    names = iter(_STEPS)
    for x, _ in _HALIDES:
        for offset, (_, donor, residue) in enumerate(_ORIENTATIONS):
            yield (
                next(names),
                site + f"-[{x};D1;+0:2]." + _ring(offset, attached=False, query=True)
                + ">>[c:1]-" + _ring(offset, attached=True, query=False) + ".[*H:2]",
                site + "-!@" + _ring(offset, attached=True, query=True)
                + f">>[c:1]{x}." + _ring(offset, attached=False, query=False),
                "Assume base sufficient for N-H deprotonation in dry polar aprotic "
                "solvent. Net single SNAr ortho or para to ring N, nitro or cyano. "
                "HX denotes proton and leaving group before base capture. Compare "
                "all activated sites and azolide N orientations; C attack and further "
                "substitution may compete. No site preference assigned.",
                (x + "c1ccncc1", donor), (f"n1ccc(-{residue})cc1", x),
            )


def _restrictions():
    from ._advanced_families import _AZOLE_SITE

    blocked = {
        "multiple aromatic NH sites": "[nH].[nH]",
        "NH on activated halide": "[nH]." + _AZOLE_SITE + "-[F,Cl,Br]",
        "other protic site": "[O,S,N;!H0]",
        "charged nitrogen": "[n+,n-,N-,N+;!$([N+](=O)[O-])]",
        "competing anion": "[O-,S-;!$([O-][N+]=O)]",
        "alkyl halide": "[CX4][Cl,Br,I]",
        "epoxide": "C1CO1",
        "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "Michael acceptor": "C=C-C=O",
    }
    return {name: blocked.copy() for name in _STEPS}
