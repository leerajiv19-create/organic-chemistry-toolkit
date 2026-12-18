"""Score original inputs, including a transcription miss. Audit projections independently."""
import numpy as np

from freeze import HERE, base, predict

LOCK = "fb9522db064934c384ce9f46141d8d43c38de92d904b62e09ace165e7d0bd6eb"


def grade(rows):
    middle = rows["13-middle"]
    return {
        "13-left": rows["13-left"]["mirror"].startswith("Superimposable") and rows["13-left"]["meso"] is False,
        "13-middle": middle["mirror"].startswith("Non-superimposable") and middle["meso"] is False
                     and middle["centers"] == [[2, "S"], [4, "S"]],
        "14-top": rows["14-top"] == "Enantiomers",
        "14-middle": rows["14-middle"] == "Enantiomers",
        "14-bottom": rows["14-bottom"] == "Diastereomers",
    }


def tag(*positions):
    # In SMILES ligand order, viewing the paper with +z towards the reader.
    return "@" if np.linalg.det(np.subtract(positions[:3], positions[3])) > 0 else "@@"


if __name__ == "__main__":
    assert base.digest(HERE / "lock.json") == LOCK
    first = base.verify()
    assert set(base.json.loads((HERE / "screen.json").read_text())["hold"]) == {"13-right"}
    print("Frozen", grade(first))
    up, down = (0, 1, 0), (0, -1, 0)
    ul, ur, ll, lr = (-1, .5, 0), (1, .5, 0), (-1, -.5, 0), (1, -.5, 0)
    near, far = (0, 0, 1), (0, 0, -1)
    assert (tag(down, ul, far, ur), tag(near, lr, up, ll)) == ("@", "@")
    assert (tag(ur, ul, near, down), tag(far, up, lr, ll)) == ("@", "@")
    assert (tag(ll, up, lr, near), tag(ul, down, ur, near)) == ("@", "@@")
    left = tag(up, lr, far, ll), tag(near, ul, down, ur)
    right = tag(up, lr, near, ll), tag(far, down, ur, ul)
    base.REQUESTS["14-middle"] = tuple(f"C[C{a}H](O)[C{b}H](Br)CO" for a, b in (left, right))
    print("Corrected projection, development only", grade(predict()))
