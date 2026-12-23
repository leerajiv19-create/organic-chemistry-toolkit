"""Explicit aliphatic diol masks and donor-recovering aqueous cleavage."""

_DONORS = ("vicinal diol", "1,3-diol")
_ALDEHYDE = tuple(f"substituted {d} aldehyde protection" for d in _DONORS)
_KETONE = tuple(f"explicit {d} ketone protection" for d in _DONORS)
_PROTECT = (*_ALDEHYDE, *_KETONE)
_RELEASE = tuple(f"{d}-releasing cyclic acetal or ketal deprotection" for d in _DONORS)
_STEPS = (*_PROTECT, *_RELEASE)

# An imide, amide or ester carbonyl is not another aldehyde or ketone.
_ALD = "H1;$(C-[#6])"
_KET = "H0;$(C(-[#6])-[#6])"
_SITE = "[CX3;+0;$([CH]-[#6]),$(C(-[#6])-[#6])]=O"


def _families():
    # Map 1 is the only newly tetrahedral center. Keep the donor's C-O
    # bonds intact in both directions, including at secondary alcohols.
    for i, (diol, acetal, ketal) in enumerate((
        ("OC[C@H](O)C", "CC1OC[C@@H](C)O1", "CC1(C)OC[C@@H](C)O1"),
        ("OCC(C)(C)CO", "CC1OCC(C)(C)CO1", "CC1(C)OCC(C)(C)CO1"),
    )):
        ids = range(3, 5 + i)
        chain = "".join(f"-[C:{n}]" for n in ids)
        # Exclude fused/bridged diols whose closure depends on relative
        # geometry. Ring connectivity x2 prevents cutting through a tether.
        free = "".join(f"-[CX4;+0;R0:{n}]" for n in ids)
        bound = "".join(f"-[CX4;+0;x2:{n}]" for n in ids)
        donor = "[OH:2]" + chain + "-[OH:6]"
        closed = "[C:1]1-[OH0:2]" + chain + "-[OH0:6]-1"
        opened = "[C:1]=O." + donor
        # The two all-CH2 aldehyde couplings already live in templates.py.
        plain = "!$(O" + "-[CH2]" * len(ids) + "-O);"
        for aldehyde, name, site, substrate, product in (
            (True, _ALDEHYDE[i], _ALD, "CC=O", acetal),
            (False, _KETONE[i], _KET, "CC(C)=O", ketal),
        ):
            exclude = plain if aldehyde else ""
            alcohol = f"[OH;D1;+0;{exclude}X2:2]" + free + "-[OH;D1;+0:6]"
            ring = (f"[CX4;+0;{site}:1]1-[O;D2;+0;{exclude}X2:2]" + bound
                    + "-[O;D2;+0:6]-1")
            yield (
                name,
                f"[CX3;+0;{site}:1]=[O;D1;+0:7]." + alcohol + ">>" + closed + ".[OH2:7]",
                ring + ">>" + opened,
                "Catalytic acid with water removal. Net reversible hemiacetal formation, "
                "dehydration and ring closure; no facial preference assigned. Check steric "
                "hindrance, diol rearrangement and acid sensitivity. Carbonyl O leaves "
                "in water; reverse search assumes unlabeled carbonyl O.",
                (substrate, diol), (product, "O"),
            )

        # The implicit releases only give a carbonyl. Here the intact
        # auxiliary is a coproduct; carbonyl alone cannot specify it in retro.
        ring = ("[CX4;+0;$([CH]-[#6]),$(C(-[#6])-[#6]):1]1-[O;D2;+0:2]"
                + bound + "-[O;D2;+0:6]-1")
        yield (
            _RELEASE[i], ring + ">>" + opened, None,
            "Mild aqueous acid then neutral workup. Net acetal or ketal hydrolysis; "
            "recover the diol and supply carbonyl O from water, neglecting exchange. "
            "Check competing acid hydrolysis under prolonged exposure.",
            (ketal,), ("CC(C)=O", diol),
        )


def _restrictions():
    mask = "[CX4](-O)-O"
    acid_sensitive = {
        "epoxide": "O1CC1",
        "enol ether": "C=C-O",
        "silyl ether": "[Si]-O-[#6]",
        "acyl halide": "C(=O)[F,Cl,Br,I]",
        "organometallic": "[#6]-[Li,Mg,Zn]",
    }
    protect = {
        **acid_sensitive,
        "competing aldehyde or ketone": f"{_SITE}.{_SITE}",
        "hydroxy carbonyl": f"{_SITE}.[OH]",
        "existing acetal or ketal": mask,
        "additional hydroxyl": "[OH].[OH].[OH]",
        "free amine": "[NX3;+0;!$(N-[C,S,P]=[O,S])]",
        "free thiol": "[SH]",
    }
    # Mild hydrolysis of an aliphatic mask can leave the aromatic
    # methylenedioxy bridge intact. Do not generalize to two alkyl acetals.
    labile = "[CX4;!$([CH2]1Oc2ccccc2O1)](-O)-O"
    release = {**acid_sensitive, "multiple masks": f"{labile}.{labile}"}
    return {**{name: protect.copy() for name in _PROTECT},
            **{name: release.copy() for name in _RELEASE}}
