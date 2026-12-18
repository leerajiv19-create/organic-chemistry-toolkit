"""Post-key stereochemical transcription review from the two original diagram sets."""

from rdkit import Chem

from phase53.freeze import REQUESTS as exam3
from phase53b.freeze import REQUESTS as exam2


def drawn(smiles, positions):
    """Reconstruct a tag from sketched bond directions and wedges, without reading @."""
    actual = Chem.MolFromSmiles(smiles)
    model = Chem.Mol(actual)
    Chem.RemoveStereochemistry(model)
    conf = Chem.Conformer(model.GetNumAtoms())
    conf.Set3D(True)
    for i, pos in positions.items():
        conf.SetAtomPosition(i, tuple(float(v) for v in pos))
    model.AddConformer(conf)
    Chem.AssignAtomChiralTagsFromStructure(model)
    tags = []
    for atom in actual.GetAtoms():
        if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            assert all(n.GetIdx() in positions for n in atom.GetNeighbors())
            i = atom.GetIdx()
            assert i in positions and atom.GetChiralTag() == model.GetAtomWithIdx(i).GetChiralTag(), i
            tags.append(i)
    return tags


if __name__ == "__main__":
    # x right, y up, z toward the viewer. Only local geometry is needed.
    directions = {
        "3.2b": (exam3["2b"][0], {0: (0, 2, 1), 1: (0, 1, 0), 2: (1, 0, 0),
                                    3: (2, 0, -1), 4: (0, -1, 0), 6: (-1, .5, 0)}),
        "3.7a": (exam3["7a"][0], {0: (1, 2, 1), 1: (0, 1, 0), 2: (0, 0, 0),
                                    3: (1, -1, -1), 4: (-1, -.5, 0), 7: (-1, 1.5, 0)}),
        "3.7b": (exam3["7b"][0], {1: (-1, .5, 0), 3: (0, 0, 0), 4: (0, -1, 1),
                                    5: (1, .5, 0), 6: (1, 1.5, -1), 7: (2, 0, 0)}),
        "2.6b": (exam2["6b"][0], {1: (-1, 1, 0), 2: (0, 0, 0), 3: (-.5, -1, 1), 4: (1, 0, 0)}),
        "2.7b": (exam2["7b"][0], {0: (-1, .4, 1), 1: (0, 0, 0), 2: (1, .7, 0), 6: (.4, -1, 0)}),
        "2.7c": (exam2["7c"][0], {1: (-1, 0, 1), 4: (0, 0, 0), 5: (.5, 1, 0), 10: (.5, -1, 0)}),
    }
    for label, (substrate, positions) in directions.items():
        print(label, drawn(substrate, positions))
