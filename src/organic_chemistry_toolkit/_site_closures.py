"""Connect mapped synthesis candidates to independent intramolecular electron paths."""

_ACYL = ("five-membered intramolecular aryl acylation", "intramolecular aryl acylation")
_THIOL = "thioester hydrolysis to thiol"
_DISPLACEMENTS = ("tethered anion displacement", "tethered amine displacement")
_MORPHOLINONES = tuple(f"morpholinone closure from alpha-{x} amide"
                       for x in ("chloro", "bromo", "iodo"))
_STEPS = (*_ACYL, _THIOL, *_DISPLACEMENTS, *_MORPHOLINONES)


def _families():
    # This edit only maps the donor and leaving bond. Ring topology,
    # donor availability and inversion come from independent path search.
    for name, donor, charge, feed, product in (
        (_DISPLACEMENTS[0], "[O,S,N;-1:1]", "+0", "[S-]CCCCBr", "C1CCSC1"),
        (_DISPLACEMENTS[1], "[NX3;+0:1]", "+", "NCCCCBr", "C1CC[NH2+]C1"),
    ):
        yield (
            name, f"({donor}.[C@;X4;H1,H2:2]-[Cl,Br,I,$(OS(=O)(=O)[#6]):3])"
                  f">>[*{charge}:1]-[C@@:2].[*-:3]",
            None,
            "Intramolecular backside attack on a flexible saturated tether. Use the "
            "given ionization state. Neutral amines give ammonium before workup. "
            "Compare elimination, proton transfer and external attack. No rate prediction.",
            (feed,), (product, "[Br-]"),
        )
    # The same tether appears on both sides. Only the aromatic H and
    # the acyl chloride are replaced. Ether O must directly adjoin aryl.
    for size, name in enumerate(_ACYL, 5):
        arm = "-[CX4,OX2;+0:3]-[CX4;+0:4]" + ("-[CX4;+0:5]" if size == 6 else "")
        open_chain = "[cH:1]:[c:2]" + arm + "-[C:6](=[O:7])"
        ring = "[cH0:1]1:[c:2]" + arm + "-[C:6]-1=[O:7]"
        chain = "C" * (size - 3)
        yield (
            name, open_chain + "-[Cl;D1;+0:8]>>" + ring + ".[ClH:8]",
            ring + ">>" + open_chain + "Cl",
            f"Dry AlCl3, then workup. {size}-membered ortho closure onto a tethered "
            "acyl chloride. Check Lewis acid binding, ether cleavage and competing sites.",
            (f"O=C(Cl){chain}c1ccccc1",), (f"O=C1{chain}c2ccccc21", "Cl"),
        )
    yield (
        _THIOL,
        "[#6:1]-[CX3;+0:2](=[O:3])-!@[SX2;+0:4]-[CX4,c:5]"
        ">>[*:1]-[C:2](=[O:3])O.[SH:4]-[*:5]",
        None,
        "Mild aqueous base, then neutralization. Acyl substitution expels thiolate; "
        "workup supplies OH and H. Check disulfide formation and further hydrolysis.",
        ("CC(=O)SCC",), ("CC(=O)O", "CCS"),
    )
    # Ring closure replaces X by the tethered oxygen. Keep atom order
    # at the adjacent carbon and invert only at the attacked alpha carbon.
    for name, x in zip(_MORPHOLINONES, ("Cl", "Br", "I")):
        chain = ("[OH;D1;+0:1]-[CX4;H1,H2;R0;!$(C(-O)(-[!#6])):2]-[CX4;H1,H2;R0:3]-[NX3;+0;H0;R0;$(N([CX4])[CX4]):4]"
                 "-[C;R0:5](=[O:6])-[C@;X4;R0;H1,H2;!$(C-[CX4;H0]);!$(C-[O,N,S,F]):7]")
        ring = "[OH0:1]1-[C:2]-[C:3]-[N:4]-[C:5](=[O:6])-[C@@:7]-1"
        cut = ("[O;R1:1]1-[CX4;H1,H2;R1:2]-[CX4;H1,H2;R1:3]-[N;H0;R1:4]-"
               "[C;R1:5](=[O:6])-[C@@;X4;H1,H2;R1:7]-1")
        yield (
            name, chain + f"-[{x}:8]>>" + ring + ".[*H:8]",
            cut + ">>[OH:1]-[C:2]-[C:3]-[N:4]-[C:5](=[O:6])-[C@:7]" + x,
            "Base in dry polar aprotic solvent. Deprotonate the alcohol, then close "
            "by six-membered intramolecular SN2 with inversion. HX is formal before "
            "base capture. Check elimination, epimerization and intermolecular reaction.",
            (f"CN(CCO)C(=O)C{x}",), ("CN1CCOCC1=O", x),
        )


def _restrictions():
    closure = {
        "other hydroxyl or thiol": "[OH].[OH,SH]", "additional nitrogen": "[#7].[#7]",
        "other leaving group": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]",
        "geminal halides": "[CX4]([Cl,Br,I])[Cl,Br,I]",
        "other carbonyl": "C=O.C=O", "epoxide": "[O;r3]", "charged site": "[!+0]",
    }
    return {**{name: closure.copy() for name in _MORPHOLINONES}, _THIOL: {
        "multiple thioesters": "C(=O)S.C(=O)S",
        "other hydrolyzable acyl group": "C(=O)[Cl,Br,$(O[#6])]",
        "competing electrophile": "[$([CX4][Cl,Br,I]),$([O;r3]),$(C=C-C=O)]",
        "free amine": "[NX3;H1,H2;!$(N[C,S,P]=[O,S])]",
    }}


def _verified(mol):
    """Require a complete electron ledger and an independent direct net edit."""
    from types import SimpleNamespace
    from ._tethered_acylation import _predict, _path

    for candidate in _predict(mol, "", None, []):
        row = SimpleNamespace(**candidate)
        # _path checks the direct endpoint and all ledger fragments, including AlCl3.
        _path(mol, row)
        yield row.products[0]


def _displacement_products(smiles):
    from ._path_review import _review_search

    try:
        report = _review_search(smiles, 1, 60)
    except ValueError:
        # Unsupported discovery input (e.g. size limit) cannot certify an edit.
        return set()
    if report["truncated"]:
        return set()
    return {tuple(sorted(path["smiles"].split("."))) for path in report["paths"]
            if path["moves"] == "intramolecular substitution"}
