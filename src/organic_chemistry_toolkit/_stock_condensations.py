"""Exact donor routes for acid protection, picolyl addition and oxazole closure."""

_OXAZOLE = "Robinson-Gabriel oxazole cyclodehydration"
_PICOLINE = "picoline addition to an aromatic aldehyde"
_ISOBUTENE = "tert-butyl ester formation with isobutene"
_DICARBONATE = "tert-butyl ester formation with di-tert-butyl dicarbonate"
_STEPS = (_OXAZOLE, _PICOLINE, _ISOBUTENE, _DICARBONATE)


def _families():
    # O1 from the amide; C2, N3, C4 and C5 in ring order. No memory of
    # tetrahedral configuration at C4 after aromatization.
    yield (
        _OXAZOLE,
        "[O;D1;+0:1]=[C;D3;!R;+0;$(C-[#6]):2]-[NH;D2;+0:3]-"
        "[CX4;!R;+0;H2,$([CH]-[#6]):4]-[C;D3;!R;+0;$(C(-[#6])-[#6]):5]=[O;D1;+0:6]"
        ">>[o:1]1:[c:2]:[nH0:3]:[c:4]:[c:5]:1.[OH2:6]",
        "[o;D2;R1;+0:1]1:[c;R1;$(c-!@[#6]):2]:[n;D2;+0:3]:"
        "[c;R1;H1,$(c-!@[#6]):4]:[c;R1;$(c-!@[#6]):5]:1"
        ">>[O:1]=[C:2]-[NH:3]-[C:4]-[C:5]=O",
        "Dehydrate an alpha-acylamino ketone with POCl3, then aqueous workup. "
        "Amide oxygen closes onto the ketone. Water is the net loss, not free "
        "water in the dehydrating medium. C4 becomes planar; the reverse cut "
        "does not assign an original configuration.",
        ("CC(=O)NCC(=O)CC",), ("Cc1ncc(CC)o1", "O"),
    )
    # Map the new alcohol center as 1 for local face enumeration.
    activated = "[$(c1ncccc1),$(c1ccncc1);+0:4]-"
    yield (
        _PICOLINE,
        activated + "[CH3;D1;+0:2].[c;+0:3]-[CH;D2;+0:1]=[O;D1;+0:5]"
        ">>[c:4]-[CH2:2]-[CH:1](-[OH:5])-[c:3]",
        activated + "[CH2;D2;+0:2]-!@[CH;D3;+0:1](-[OH;D1;+0:5])-[c;+0:3]"
        ">>[c:4]-[CH3:2].[c:3]-[CH:1]=[OH0:5]",
        "Preform the 2- or 4-picolyl anion with strong non-nucleophilic base "
        "in dry THF, add the aromatic aldehyde cold, then quench. Both faces "
        "are possible; no new hand specified. Check ring metalation and dehydration.",
        ("Cc1ccccn1", "O=Cc1ccccc1"), ("OC(Cc1ccccn1)c1ccccc1",),
    )
    acid = "[#6:1]-[C;X3;+0:2](=[O;D1;+0:3])-[OH;D1;+0:4]"
    ester = "[#6:1]-[C;X3;+0:2](=[O;D1;+0:3])-[O;D2;+0:4]-!@[C:5]([CH3:6])([CH3:7])[CH3:8]"
    cut = ester + ">>" + acid + "."
    yield (
        _ISOBUTENE,
        acid + ".[C:5](=[CH2:6])([CH3:7])[CH3:8]>>" + ester,
        cut + "[C:5](=[CH2:6])([CH3:7])[CH3:8]",
        "Excess isobutene under dry acid catalysis, then neutralize promptly. "
        "Capture at the tertiary carbon. Check polymerization, acid-sensitive "
        "groups and reversible cleavage.",
        ("CCC(=O)O", "C=C(C)C"), ("CCC(=O)OC(C)(C)C",),
    )
    yield (
        _DICARBONATE,
        acid + ".[C:5]([CH3:6])([CH3:7])([CH3:8])-[O:9]-[C:10](=[O:11])-[O:12]-"
        "[C:13](=[O:14])-[O:15]-[C:16]([CH3:17])([CH3:18])[CH3:19]>>" +
        ester + ".[O:9]=[C:10]=[O:11].[O:12]=[C:13]=[O:14].[OH:15]-[C:16]([CH3:17])([CH3:18])[CH3:19]",
        cut + "[C:5]([CH3:6])([CH3:7])([CH3:8])OC(=O)OC(=O)OC(C)(C)C",
        "Di-tert-butyl dicarbonate (Boc2O) with catalytic DMAP under dry conditions. "
        "Net transfer of one tert-butyl group; the chosen equivalent arm and oxygen "
        "origins are formal bookkeeping, not an isotope prediction. Check competing Boc protection.",
        ("CCC(=O)O", "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"),
        ("CCC(=O)OC(C)(C)C", "CC(C)(C)O", "O=C=O", "O=C=O"),
    )


def _restrictions():
    common = {
        "charged site": "[!+0]",
        "free amine": "[NX3;H1,H2;!$(NC=O);!$(NS(=O)=O)]",
        "other protic site": "[SH,nH,$([OH]-[CX4,c])]",
        "epoxide": "[O;r3]",
        "activated halide": "[$([CX4][Cl,Br,I]),$([C,S](=O)[F,Cl,Br,I])]",
    }
    acid = {**common, "multiple acids": "C(=O)[OH].C(=O)[OH]",
            "alkene": "C=C", "acetal": "[CX4](-O)-O"}
    return {
        _ISOBUTENE: {**acid, "alkene": "C(=O)[OH].C=C",
                     "acid-sensitive mask": "OC(=O)OC(C)(C)C", "Boc group": "NC(=O)OC(C)(C)C"},
        _DICARBONATE: {**acid, "amide or carbamate NH": "[NH]C=O", "oxygen isotope": "[O;!0*]"},
        _PICOLINE: {**common, "another benzylic site": "c[CH3].c[CH3]",
                    "another alkyl group": "c[CX4;H1,H2]", "extra carbonyl": "C=O.C=O",
                    "picoline on aldehyde": "c[CH3].C=O", "nitrile": "C#N",
                    "competing halide": "c[Br,I]", "additional NH": "[NH]"},
        _OXAZOLE: {**common, "multiple amides": "NC(=O).NC(=O)",
                   "multiple ketones": "[$([#6](-[#6])(-[#6])=O)].[$([#6](-[#6])(-[#6])=O)]",
                   "aldehyde": "[CH]=O", "acid": "C(=O)[OH]"},
    }
