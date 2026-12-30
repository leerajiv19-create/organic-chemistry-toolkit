"""Carbonylate an acyl hydrazide, then compare sites on the cyclic anion."""

from . import _primary_transfer as _primary

_CLOSE = "acyl hydrazide cyclization to a 1,3,4-oxadiazol-2-one with CDI"
_SITES = {tail: tuple(f"1,3,4-oxadiazol-2-one {site}-alkylation with primary {label}"
                      for site in ("N", "O"))
          for label, tail in (("iodide", "I"), ("bromide", "Br"))}
_BY_SITE = {name: sites for sites in _SITES.values() for name in sites}
_STEPS = (_CLOSE, *_BY_SITE)


def _families():
    # The hydrazide oxygen becomes the ring oxygen; CDI supplies C2 and its oxygen.
    ring = "1:[n;D2;+0:6]:[c;D3;$(c-[#6]);+0:7]:[o;D2;+0:8]:[c;D3;+0:4]:1"
    lactam = "[nH;D2;+0:5]" + ring + "=[O;D1;+0:3]"
    restore = "[nH:5]1:[n:6]:[c:7]:[o:8]:[c:4]:1=[O:3]"
    im = "[n;D3;+0;$(n1[cH]n[cH][cH]1):{}]"
    yield (
        _CLOSE,
        "[NH2;D1;+0:5]-[NH;D2;+0:6]-[C;D3;+0;$(C-[#6]):7]=[O;D1;+0:8]."
        "[O;D1;+0:3]=[C:4](-" + im.format(9) + ")-" + im.format(10)
        + ">>" + restore + ".[nH:9].[nH:10]",
        lactam + ">>[NH2:5]-[NH:6]-[C:7]=[O:8].[O:3]=[C:4](-n1ccnc1)-n1ccnc1",
        "Use carbonyldiimidazole (CDI) under dry conditions, warming for cyclization. "
        "Check incomplete closure and isolate before alkylation. Both imidazoles leave.",
        ("CC(=O)NN", "O=C(n1ccnc1)n1ccnc1"), ("Cc1n[nH]c(=O)o1", "c1cnc[nH]1", "c1cnc[nH]1"),
    )
    for tail, names in _SITES.items():
        for name, product, cut, example in (
            (names[0], "[nH0:5]1:[n:6]:[c:7]:[o:8]:[c:4]:1=[O:3]",
             "[nH0;D3;+0:5]" + ring + "=[O;D1;+0:3]", "CCn1nc(C)oc1=O"),
            (names[1], "[O:3]-[c:4]1:[nH0:5]:[n:6]:[c:7]:[o:8]:1",
             "[O;D2;+0:3]-[c:4]1:[n;D2;+0:5]:[n;D2;+0:6]:[c;D3;$(c-[#6]):7]:[o:8]:1",
             "CCOc1nnc(C)o1"),
        ):
            yield (
                name,
                _primary._CARBON + f"-[{tail};D1;+0:2]." + lactam + ">>[C:1]-" + product + ".[*H:2]",
                _primary._CARBON + "-!@" + cut + ">>[C:1]" + tail + "." + restore,
                "Use base and one equivalent of methyl or primary halide in dry polar aprotic solvent. "
                "Compare ring N, carbonyl O and any phenolic O. Counterion and solvent can change "
                "selectivity. HX denotes acid trapped by base.",
                ("CC" + tail, "Cc1n[nH]c(=O)o1"), (example, tail),
            )


def _restrictions():
    common = {"charge": "[!+0]", "epoxide": "[O;r3]", "thiol": "[SH]",
              "reactive halide": "[C,S](=O)[Cl,Br,I]"}
    capture = {**common, "other nitrogen": "[N;!$(N#C)]", "multiple NH": "[nH].[nH]",
               "other aromatic N": "[nH0;!$(n1[nH]c(=O)oc1)]", "alcohol or acid": "[OH;!$(Oc)]",
               "multiple phenols": "[OH].[OH]", "sulfide": "[SX2]", "tethered halide": "[nH].[CX4][Cl,Br,I]",
               "multiple halides": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]", "sulfonate": "COS(=O)(=O)[#6]"}
    return {
        _CLOSE: {**common, "additional protic site": "[OH,nH]", "other amine": "[N;!$(NN);!$(N#C)]",
                 "multiple hydrazines": "NN.NN", "alkyl halide": "[CX4][Cl,Br,I]",
                 "additional carbonyl": "C=O.C=O"},
        **{name: capture.copy() for name in _BY_SITE},
    }
