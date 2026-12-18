"""MIT Spring 2005 exam 1, page 8. Manual structure input, no answer file."""
from contextlib import redirect_stdout
from io import StringIO
import importlib.util
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("screening", HERE.parent / "phase53b/freeze.py")
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)
base.HERE = HERE
EXAM = "ca6b85ccc888249949c99f33fcdaf0380441b67797060f6b76971c7e6458c139"
base.REQUESTS = {
    "13-left": ("CC1C2CCC1CC2",),
    "13-middle": ("NC[C@H](Br)[C@H](C#N)O",),
    "13-right": ("C[C@H](O)[C@@H](O)C",),
    "14-top": ("O[C@H]1C[C@H](O)CC1", "O[C@@H]1C[C@@H](O)CC1"),
    "14-middle": ("C[C@H](O)[C@@H](Br)CO", "C[C@@H](O)[C@@H](Br)CO"),
    "14-bottom": ("C[C@H](Br)[C@H](O)CC", "C[C@H](Br)[C@@H](O)CC"),
}


def predict():
    sys.path.insert(0, str(base.ROOT / "src"))
    import organic_chemistry_toolkit as kit
    from organic_chemistry_toolkit._stereo_analysis import _meso_report
    results = {}
    for name, args in base.REQUESTS.items():
        output = StringIO()
        with redirect_stdout(output):
            if len(args) == 2:
                kit.compare_isomers(*args)
                results[name] = output.getvalue().strip()
            else:
                kit.mirror_image(*args)
                report = dict(mirror=output.getvalue().strip(),
                              meso=_meso_report(base.Chem.MolFromSmiles(args[0]))[0])
                report["centers"] = [list(c) for c in kit.chirality(*args, return_details=True)["centres"]]
                results[name] = report
    return results


if __name__ == "__main__":
    if sys.argv[1:] == ["freeze"]:
        base.save("screen.json", base.screen())
        base.save("first.json", predict())
        base.save("lock.json", dict(source={p.name: base.digest(p) for p in
                       sorted((base.ROOT / "src/organic_chemistry_toolkit").glob("*.py"))},
                       frozen={p: base.digest(HERE / p) for p in ("freeze.py", "screen.json", "first.json")}))
        print(base.digest(HERE / "lock.json"))
    else:
        assert base.verify() == predict()
        print("All predictions reproduced")
