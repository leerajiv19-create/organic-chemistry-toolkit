"""C3 capture of a symmetric cyclic ketone and loss of water."""

_CONDENSE = "indole C3 condensation with a six-membered cyclic ketone"
_STEPS = (_CONDENSE,)


def _families():
    site = "$(c1:[c;R1]:[nH;R1]:[c;R2]2:c:c:c:c:[c;R2]:2:1)"
    # The two CH2 arms are constitutionally equivalent before condensation.
    # Match both explicitly so either side can carry a carbon isotope.
    far = "[CH2;R1:5]-[CH2,NH;R1;+0:6]-[CH2;R1:7]-[CH2;R1:8]-1"
    yield (
        _CONDENSE,
        f"[cH;D2;R1;{site}:1].[C;R1:2]1(=[O;D1:3])-[CH2;R1:4]-" + far
        + ">>[cH0:1]-[C:2]1=[CH:4]-[CH2:5]-[*:6]-[CH2:7]-[CH2:8]-1.[OH2:3]",
        f"[cH0;D3;R1;{site}:1]-!@[C;R1:2]1=[CH;R1:4]-" + far
        + ">>[cH:1].[C:2]1(=O)-[CH2:4]-[CH2:5]-[*:6]-[CH2:7]-[CH2:8]-1",
        "Limit indole relative to cyclohexanone or 4-piperidone. Under acid "
        "catalysis allow for protonation of any piperidine nitrogen. Net C3 "
        "addition and dehydration, then neutral workup. Compare double indole "
        "capture, incomplete dehydration and alkene migration. Only the "
        "monoindolyl alkene branch is modeled.",
        ("Cc1cc2ccccc2[nH]1", "O=C1CCCCC1"), ("Cc1[nH]c2ccccc2c1C1=CCCCC1", "O"),
    )


def _restrictions():
    return {_CONDENSE: {
        "charged site": "[!+0]", "multiple indoles": "[nH].[nH]",
        "carbonyl on indole": "[nH].C=O", "additional carbonyl": "C=O.C=O",
        "competing amine": "[NH2,$([NH;!R])]", "additional nitrogen": "[#7].[#7]",
        "other nucleophile": "[OH,SH]", "epoxide": "[O;r3]",
        "acid-sensitive group": "[$([CX4](O)O),$(O[Si]),$(OC([CH3])([CH3])[CH3])]",
        "other unsaturation": "C=,#C", "explicit hydrogen": "[#1]",
    }}
