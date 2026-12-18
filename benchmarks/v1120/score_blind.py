"""Score the untouched first pass or an explicit development retest."""

import argparse
import csv
from hashlib import sha256
from pathlib import Path

from rdkit import Chem


EXPECTED = {
    "F19.1a": "CC(OC)CO", "F19.1b": "CC(O)COC", "F19.1c": "CC(O)CCC",
    "F19.1d": "C=CCO.CC(C)C", "F19.1e": "CC1=CCCCC1", "F19.1f": "C=C1CCCCC1",
    "F19.1g": "ClC1(Cl)C2CCCCC12", "F19.1h": "CCC(=O)O", "F19.1i": "CCC=O",
    "F19.1j": "CCCOS(=O)(=O)c1ccc(C)cc1",
    "B16.54a": "CCC(OCC)OCC", "B16.54b": "CCCC(=O)c1ccccc1",
    "B16.54c": "CC[C@H](O)C|CC[C@@H](O)C", "B16.54d": "CCC(O)(C#N)CC",
    "B16.54e": "CCCCO.CCO", "B16.54f": "CCCC1(C)OCCO1",
    "B16.54h": "NCC1CCCCC1",
}


def groups(text, stereo):
    return {Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=stereo)
            for s in text.split("|") if s}


def score(rows):
    for prefix in ("F19", "B16"):
        results = []
        for case, _, _, _, _, status, candidates, favored in rows:
            if not case.startswith(prefix) or case not in EXPECTED:
                continue
            stereo = prefix == "B16"
            key, actual, ranked = [groups(s, stereo) for s in (EXPECTED[case], candidates, favored)]
            results.append((key <= actual, key == actual, key == ranked))
            print(case, status, *results[-1])
        print(prefix, len(results), "included, set, favored:", *map(sum, zip(*results)))


def nmr_score(retest):
    key = dict(a="CCCCCC(=O)CCCCC", b="Brc1ccc(CC)cc1", c="O=C1CCCCC1", d="CCC=CCC")
    if retest:
        from nmr_blind import predict
        rows = list(predict())
    else:
        path = Path(__file__).with_name("nmr-first.csv")
        content = path.read_text(encoding="utf8").replace("\n", "\r\n").encode()
        assert sha256(content).hexdigest() == "a43b83928cd460af5b1f8b830c1ee0c734989f996853cc2965019549d7689df6"
        with path.open(encoding="utf8") as stream:
            rows = list(csv.reader(stream))[1:]
    assert [r[0] for r in rows] == list(key)
    for label, _, _, leaders in rows:
        expected, actual = groups(key[label], False), groups(leaders, False)
        print("B14.44" + label, "included", expected <= actual, "sole leader", expected == actual)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--retest", action="store_true")
    retest = parser.parse_args().retest
    nmr_score(retest)
    if retest:
        from blind import CASES, predict
        score([predict(*r) for r in CASES])
    else:
        path = Path(__file__).with_name("blind-first.csv")
        content = path.read_text(encoding="utf8").replace("\n", "\r\n").encode()
        assert sha256(content).hexdigest() == "3c22832d1a328065e77e67259ce1f4ca898097ee54cdbff06193249b8433bdac"
        with path.open(encoding="utf8") as stream:
            score(list(csv.reader(stream))[1:])
