"""Fused arene disconnections; aromatic bonds are never ordinary dienophiles."""

from rdkit import Chem


# Four peripheral carbons each lose one hydrogen. Exclude bridgeheads,
# quaternary sites and heteroatom substituents on the oxidized segment.
_SATURATED = "[c:1]1:[c:2]" + "".join(
    f"[CX4;R1;H1,H2;!$(C[!#6]):{i}]" for i in range(3, 7)
) + "1"
_AROMATIC = "[c;R2:1]1:[c;R2:2]" + "".join(
    f":[c;R1;!$(c[!#6]):{i}]" for i in range(3, 7)
) + ":1"

_AROMATIZATION = (
    "tetralin aromatization",
    _SATURATED + ">>[c:1]1:[c:2]:[c:3]:[c:4]:[c:5]:[c:6]:1",
    "Oxidative dehydrogenation (DDQ, heat); check competing benzylic oxidation.",
)

_ADVANCED_CUTS = (
    (
        "Fused arene from a tetrahydroarene",
        _AROMATIC + ">>[c:1]1:[c:2]-[C:3]-[C:4]-[C:5]-[C:6]-1",
        _AROMATIZATION[0],
        "Oxidation",
    ),
    (
        "Open a six-membered hydroarylation ring",
        "[c:1]1:[c:2][CH2:3][CH2:4][CH2:5][CH:6]1[CH3:7]"
        ">>[cH:1]:[c:2][CH2:3][CH2:4][CH2:5][CH:6]=[CH2:7]",
        "intramolecular alkene hydroarylation",
        "C-C disconnection",
    ),
)


def _aromatized_product(product):
    """Drop inherited [C@H] hydrogens and tags only at the four oxidized sites."""
    for atom in product.GetAtoms():
        if atom.HasProp("old_mapno") and atom.GetIntProp("old_mapno") in (3, 4, 5, 6):
            atom.SetNumExplicitHs(0)
            atom.SetNoImplicit(False)
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    return product
