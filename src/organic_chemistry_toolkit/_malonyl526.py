"""Net double acylation of a 1,3-disubstituted urea by malonic acid."""

_CLOSE = "cyclic malonylurea formation from malonic acid and a disubstituted urea"
_STEPS = (_CLOSE,)


def _families():
    # Do not fix the orientation of the malonate. A single labeled end
    # can be distinguished beside the two different N-substituents.
    nh = "[NH;D2;+0;!R;$(N-[CX4,c])"
    n = "[N;D3;H0;+0;R1;$(N-!@[CX4,c])"
    core = "-[C:2](=[O:3])-"
    chain = "-[C:5](=[O:6])-[CH2:7]-[C:8](=[O:9])"
    yield (
        _CLOSE,
        nh + ":1]" + core + nh + ":4].[OH;D1;+0:10]" + chain + "-[OH;D1;+0:11]"
        ">>[NH0:1]1" + core + "[NH0:4]" + chain + "-1.[OH2:10].[OH2:11]",
        n + ":1]1" + core + n + ":4]" + chain + "-1"
        ">>[NH:1]" + core + "[NH:4].O" + chain + "-O",
        "Activate malonic acid under dehydrating conditions, then neutral workup. "
        "Each urea N-H is acylated once; the original urea carbonyl remains "
        "between both nitrogens. Two formal waters account for the net loss, "
        "not a claim of oxygen identity after exchange. Check incomplete acylation, "
        "decarboxylation and competing substitution at sulfonyl fluoride if present.",
        ("CCNC(=O)NC1CCCCC1", "O=C(O)CC(=O)O"),
        ("CCN1C(=O)CC(=O)N(C2CCCCC2)C1=O", "O", "O"),
    )


def _restrictions():
    return {_CLOSE: {
        "charge": "[!+0]", "explicit hydrogen": "[#1]",
        "third nitrogen": "[#7].[#7].[#7]",
        "extra carbonyl on urea": "NC(=O)N.C=O",
        "hydroxyl on urea": "NC(=O)N.[OH]",
        "thiol": "[SH]", "alkyl halide": "[CX4][Cl,Br,I]",
        "sulfonyl chloride or bromide": "S(=O)(=O)[Cl,Br]",
        "epoxide": "[O;r3]", "acid-sensitive acetal": "[CX4]([O;D2])[O;D2]",
    }}
