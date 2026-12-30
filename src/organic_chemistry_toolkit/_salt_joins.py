"""Direct displacement by an explicit Na/K salt; no inferred proton transfer."""
from rdkit import Chem


_PRIMARY = "[CX4;H2,H3;+0;!$(C-[CX4;H0]);!$(C([!#6])[!#6]);!$(C-[C]=,#[C]):3]"
_RULES = {}
for _kind, _anion, _neutral in (
    ("alkoxide", "[CX4;H2,H3:1][O-;D1:2]", "[C:1][O+0:2]"),
    ("acetylide", "[C;+0:1]#[C-;D1:2]", "[C:1]#[C+0:2]"),
):
    for _group, _leaving, _released in (
        ("halide", "[Br,I,Cl:4]", "[*-:4]"),
        ("sulfonate", "[O:4][S:5](=[O:6])(=[O:7])[#6:8]", "[O-:4][S:5](=[O:6])(=[O:7])[#6:8]"),
    ):
        _RULES[f"explicit {_kind} displacement of primary {_group}"] = (
            f"({_anion}.[Na+,K+;D0:9]).{_PRIMARY}-{_leaving}>>{_neutral}-[C:3].{_released}.[*:9]")

_WARNING = "Conditional substitution only. Elimination may compete where a beta hydrogen is available."


def _compatible(salt, partner):
    """Restrict to one intact salt and one electrophile without competing traps."""
    if len(Chem.GetMolFrags(salt)) != 2 or len(Chem.GetMolFrags(partner)) != 1:
        return False
    if any(a.GetNumRadicalElectrons() for m in (salt, partner) for a in m.GetAtoms()):
        return False
    if sum(a.GetFormalCharge() != 0 for a in salt.GetAtoms()) != 2:
        return False
    if any(a.GetFormalCharge() for a in partner.GetAtoms()):
        return False
    if any(a.GetAtomicNum() not in (6,8,11,19) for a in salt.GetAtoms()):
        return False
    if any(a.GetAtomicNum() not in (6,8,16,17,35,53) for a in partner.GetAtoms()):
        return False
    if sum(a.GetAtomicNum() in (16,17,35,53) for a in partner.GetAtoms()) != 1:
        return False
    traps = Chem.MolFromSmarts("[$([OH]),$(O1CC1),$(O=C),$(O-O)]")
    return not any(m.HasSubstructMatch(traps) for m in (salt,partner))
