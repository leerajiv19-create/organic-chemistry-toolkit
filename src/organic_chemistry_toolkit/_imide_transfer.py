"""Net activation and cyclodehydration; only the supplied mask contributes carbon."""

_MASK = "primary amine protection with phthalic anhydride"
_BENZIM = "N-alkylbenzimidazole cyclodehydration with a carboxylic acid"
_AZINE = "vicinal diaminoazine cyclodehydration with a carboxylic acid"
_STEPS = (_MASK, _BENZIM, _AZINE)


def _families():
    from ._advanced_families import _PHTHAL_RING

    # The bridging anhydride O leaves in water. The amine N, not a nitrogen
    # from a separate protecting reagent, forms both new acyl bonds.
    partner = "[O;D2;+0:13]" + _PHTHAL_RING
    protected = "[*:1]-[NH0:2]" + _PHTHAL_RING
    carbon = "[CX4,c;+0:1]-"
    yield (
        _MASK,
        carbon + "[NH2;D1;+0:2]." + partner + ">>" + protected + ".[OH2:13]",
        carbon + "[N;D3;+0:2]" + _PHTHAL_RING + ">>[*:1]-[NH2:2].O" + _PHTHAL_RING,
        "Open phthalic anhydride with the primary amine, then heat and remove water "
        "to close the imide. The open amic acid can persist. Check competing ring "
        "nitrogens and heat sensitivity; no preference assigned.",
        ("CCN", "O=C1OC(=O)c2ccccc21"), ("CCN1C(=O)c2ccccc2C1=O", "O"),
    )
    # The two amines must be adjacent on the SAME aromatic six-membered
    # ring. A monosubstituted N fixes the ring orientation.
    acid = "[O;D1;+0:7]=[C;X3;+0;H1,$(C-[#6]):5]-[OH;D1;+0:8]"
    for name, edge, donor, product in (
        (_BENZIM, "c:c:c:c", "CNc1ccccc1N", "Cn1c(C)nc2ccccc21"),
        (_AZINE, "[c,n]:[c,n]:[c,n]:[c,n]", "Nc1ncncc1N", "Cc1nc2cncnc2[nH]1"),
    ):
        alkyl = name == _BENZIM
        # Walk both ends of the shared edge; require an azine N on the
        # remaining path rather than on a substituent.
        ring = f"$(c1:c:{edge}:1)"
        if not alkyl:
            ring += ";!$(c1ccccc1)"
        start = f"[c;R1;+0;{ring}:1]:[c;R1;+0:2]"
        end = f"[c;R2;+0;{ring}:1]1:[c;R2;+0:2]"
        amino = "[NH;D2;+0;$(N-[CX4]):3]" if alkyl else "[NH2;D1;+0:3]"
        attached = "[nH0;D3;+0;$(n-!@[CX4]):3]" if alkyl else "[nH;D2;+0:3]"
        bridge = "[c;R1;+0;H1,$(c-!@[#6]):5]"
        yield (
            name,
            acid + "." + amino + "-" + start + "-[NH2;D1;+0:4]>>"
            "[c:1]1:[c:2]:[nH0:4]:[c:5]:" + ("[nH0:3]" if alkyl else "[nH:3]") +
            ":1.[OH2:7].[OH2:8]",
            end + ":[nH0;D2;+0:4]:" + bridge + ":" + attached +
            ":1>>O=[C:5]O." + ("[NH:3]" if alkyl else "[NH2:3]") + "-[c:1]:[c:2]-[NH2:4]",
            "Activate the acid, form the monoamide, then heat under dehydrating "
            "conditions and neutralize. Net loss of two waters. Check acid-sensitive "
            "groups, competing aromatic substitution and incomplete closure. "
            "Where an NH remains, compare tautomers without ranking them.",
            ("CC(=O)O", donor), (product, "O", "O"),
        )


def _restrictions():
    common = {
        "alkyl halide": "[CX4][Cl,Br,I]",
        "free thiol or alcohol": "[SH,O-,S-,$([OH]-[CX4,c])]",
        "epoxide": "[O;r3]",
        "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "charged nitrogen": "[N+,n+,N-,n-]",
        "amino carbonyl partner": "[NH2].C=O",
    }
    diamine = {
        **common, "extra carbonyl": "C=O.C=O", "third amine": "[NH,NH2].[NH,NH2].[NH,NH2]",
        "amine on acid": "[NH].C=O", "acid-sensitive ether": "[CX4]([O])[O]",
    }
    return {
        _MASK: {**common, "multiple amines": "[NH2].[NH2]", "other NH": "[NH]",
                "multiple cyclic donors": "C(=O)OC(=O).C(=O)OC(=O)"},
        _BENZIM: diamine,
        _AZINE: diamine,
    }
