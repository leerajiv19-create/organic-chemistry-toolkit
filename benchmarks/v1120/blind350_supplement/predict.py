"""Create a new snapshot, never open the supplemental solutions."""
import argparse
from contextlib import redirect_stdout
import io
import json
import platform
import re
import sys
from rdkit import rdBase
from pathlib import Path
from cases import cases
from screen import HERE, PRIOR, sha, scan, write

sys.path.insert(0,str(PRIOR))
import run as original


def predict(task, *args):
    kit = original.kit
    if task=="alpha":
        totals = []
        for s in args:
            with redirect_stdout(io.StringIO()) as stream:
                kit.enolate_sites(s)
            totals.append(sum(map(int,re.findall(r"Alpha hydrogens: (\d+)",stream.getvalue()))))
        return totals
    if task=="basic_atom":
        sites = kit.basic_sites(*args)
        return [int(i) for i in sites[sites.midpoint==sites.midpoint.max()].atom]
    if task=="ez":
        return "".join(kit.assign_ez(*args).configuration)
    if task=="cut":
        return original.predict("reduction", *args)  # all exact forward-checked precursor sets
    return original.predict(task,*args)


def source():
    return {p.name:sha(p) for p in (original.SRC/"organic_chemistry_toolkit").glob("*.py")}


def main():
    cli = argparse.ArgumentParser()
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--freeze",action="store_true")
    mode.add_argument("--rerun",type=Path)
    opt = cli.parse_args()
    if opt.freeze:
        if any((HERE/f).exists() for f in ("first.json","lock.json","key.json","screen.json")):
            raise FileExistsError("Already initialized")
        write(HERE/"screen.json",scan())
    else:
        for file,expected in json.loads((HERE/"lock.json").read_text()).items():
            if sha(HERE/file)!=expected:
                raise ValueError(file)
    hashes = source()
    answers = {}
    for k,(_,task,*args) in cases.items():
        try:
            with redirect_stdout(io.StringIO()):
                answers[k] = predict(task,*args)
        except (ValueError,TypeError,IndexError,KeyError,AttributeError) as exc:
            answers[k] = {"error":str(exc)}
    if hashes!=source():
        raise RuntimeError("Package changed while collecting predictions")
    write(opt.rerun or HERE/"first.json",dict(python=platform.python_version(),rdkit=rdBase.rdkitVersion,
          source=hashes,requests=cases,answers=answers))
    print(len(answers),"requests")
    if opt.freeze:
        write(HERE/"lock.json",{f:sha(HERE/f) for f in
              ["cases.py","predict.py","screen.py","screen.json","first.json","../blind350/run.py"]})


if __name__=="__main__":
    main()
