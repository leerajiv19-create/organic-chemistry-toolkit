"""Complete saponification of two methyl or ethyl carboxylate esters."""

_ARMS = {"methyl": ("[CH3:{i}]", "C"), "ethyl": ("[CH2:{i}]-[CH3:{j}]", "CC")}
_PAIRS = (("methyl", "methyl"), ("methyl", "ethyl"), ("ethyl", "ethyl"))
_STEPS = tuple(f"complete {a}/{b} diester hydrolysis" for a, b in _PAIRS)


def _families():
    for name, (a, b) in zip(_STEPS, _PAIRS):
        left, x = _ARMS[a]
        right, y = _ARMS[b]
        left = left.format(i=4, j=5)
        right = right.format(i=9, j=10)
        first = "[CX3;$(C-[#6]);+0:1](=[O;D1:2])"
        last = "[CX3;$(C-[#6]);+0:6](=[O;D1:7])"
        yield (
            name,
            "(" + first + "-!@[O;D2:3]-" + left + "." + last + "-!@[O;D2:8]-" + right + ")"
            ">>([C:1](=[O:2])O.[C:6](=[O:7])O).[OH:3]-" + left + ".[OH:8]-" + right,
            "(" + first + "-[0OH;D1]." + last + "-[0OH;D1])"
            ">>([C:1](=[O:2])O" + x + ".[C:6](=[O:7])O" + y + ")",
            "Excess aqueous hydroxide for both esters, then separate acidification. "
            "Two water equivalents supply the net change; both alkoxy groups leave as alcohols. "
            "Oxygen placement is formal after carboxylate formation. Check epimerization and "
            "decarboxylation. This is not a selective mono-hydrolysis.",
            (x + "OC(=O)CCC(=O)O" + y,), ("O=C(O)CCC(=O)O", x + "O", y + "O"),
        )


def _restrictions():
    return {name: {
        "additional carbonyl": "C=O.C=O.C=O", "other acyl derivative": "[C,S](=O)[Cl,Br,I]",
        "malonate": "O=C[CX4]C=O", "charge": "[!+0]", "epoxide": "[O;r3]",
        "competing substitution": "[CX4][Cl,Br,I]", "nitrile": "C#N", "silyl ether": "O[Si]",
        "sulfonate": "OS(=O)=O", "carbonyl oxygen isotope": "[C]=[O;!0*]",
        "free amine": "[NX3;H1,H2]", "free alcohol": "[OH][CX4]",
    } for name in _STEPS}
