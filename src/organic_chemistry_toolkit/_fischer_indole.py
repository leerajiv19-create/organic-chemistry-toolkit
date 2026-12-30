"""Net Fischer indolization of phenylhydrazines and enolizable ketones."""

_FISCHER = "Fischer indole synthesis"
_STEPS = (_FISCHER,)


def _families():
    # The aryl-bound nitrogen survives. Carbonyl C becomes C2, alpha C
    # becomes C3, losing two H overall. A methine cannot aromatize this way.
    phenyl = "$(c1:[c;R1]:[c;R1]:[c;R1]:[c;R1]:c:1)"
    hydrazine = (
        f"[NH2;D1;+0:1]-[NH;D2;+0:2]-[c;R1;{phenyl}:3]:[cH;R1:4]"
    )
    ketone = (
        "[O;D1;+0:5]=[C;D3;+0;$(C(-[#6])-[#6]);!R,r5,r6,r7:6]-"
        "[CX4;+0;H3,$([CH2](-[#6])-[#6]),$([CH2]-[O;D2;+0]-c):7]"
    )
    indole = (
        f"[nH;D2;R1;+0:2]1:[c;R2;{phenyl}:3]:[c;R2:4]:"
        "[c;H1,$(c-[#6]),$(c-[O;D2;+0]-c):7]:[c;D3;$(c-[#6]):6]:1"
    )
    yield (
        _FISCHER,
        hydrazine + "." + ketone +
        ">>[nH:2]1:[c:3]:[cH0:4]:[c:7]:[c:6]:1.[NH3:1].[OH2:5]",
        indole + ">>N-[NH:2]-[c:3]:[cH:4].O=[C:6]-[C:7]",
        "Condense a phenylhydrazine with a ketone, heat under acid catalysis, "
        "then neutralize. Net hydrazone formation, enehydrazine rearrangement, "
        "cyclization and aromatization; NH3 and water are formal coproducts. "
        "Use an acyclic or 5-7 membered ketone with an alpha CH3 or "
        "carbon-flanked or aryloxy-substituted CH2 and a phenylhydrazine "
        "with a free ortho CH. For aryloxy ketones check ether cleavage "
        "and rearrangement as well as retention of the C–O bond. "
        "Consider all eligible sites without ranking. Check competing hydrazone "
        "formation, acid sensitivity and epimerization. For a remote carboxylic "
        "acid check lactamization and decarboxylation on heating.",
        ("NNc1ccccc1", "CC(=O)c1ccccc1"), ("c1ccc2[nH]c(-c3ccccc3)cc2c1", "N", "O"),
    )


def _restrictions():
    return {_FISCHER: {
        "charged site": "[!+0]",
        "additional carbonyl": "[C;!$(C(=O)[OH])]=O.[C;!$(C(=O)[OH])]=O",
        "multiple acids": "C(=O)[OH].C(=O)[OH]",
        "alpha or beta keto acid": "[$(O=C-C(=O)[OH]),$(O=C-C-C(=O)[OH])]",
        "carbonyl on hydrazine": "NN.C=O",
        "additional hydrazine": "NN.NN",
        "competing amine": "[NX3;H1,H2;!$(NN);!$(NC=O)]",
        "acid-sensitive group": "[$([O;r3]),$([CX4](-O)-O),$(OC([CH3])([CH3])[CH3])]",
        "alkene or alkyne": "C=,#[#6]",
    }}
