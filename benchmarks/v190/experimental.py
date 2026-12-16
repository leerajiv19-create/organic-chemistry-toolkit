"""Offline position checks against local experimental spectra; see experimental.md."""

import csv
import hashlib
import io
import sys
import tarfile
import zipfile
from collections import Counter, defaultdict
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from organic_chemistry_toolkit import mass_spec
from organic_chemistry_toolkit._jcamp import _read_jcamp
from organic_chemistry_toolkit._overlay import _match, _positions

LOCAL = ROOT / "test problems + data" / "Spectra"
DATA = LOCAL / "v190-experimental"
ATR = {
    "Tert-amyl_ethyl_ether": "CCOC(C)(C)CC",
    "1-1-3-3-tetramethoxypropane": "COC(OC)CC(OC)OC",
    "acetonitrile": "CC#N",
    "1-4-bis-trifluoromethyl-benzene": "FC(F)(F)c1ccc(C(F)(F)F)cc1",
    "3-butoxypropionitrile": "CCCCOCCC#N",
    "Bis-2-2-2-trifluoroethyl-ether": "FC(F)(F)COCC(F)(F)F",
    "Tert-butyl_methyl_ether": "COC(C)(C)C",
    "propylene_carbonate": "CC1COC(=O)O1",
    "C6F6": "Fc1c(F)c(F)c(F)c(F)c1F",
}


def archive(name, checksum):
    path = DATA / name
    if hashlib.md5(path.read_bytes()).hexdigest() != checksum:
        raise ValueError(f"Zenodo checksum mismatch: {name}")
    return path


def predict(smiles):
    with redirect_stdout(io.StringIO()):
        return mass_spec(Chem.MolFromSmiles(smiles), fragments=True)


def ir(series, name, smiles, x, signal):
    if not np.isfinite([x, signal]).all() or not np.all(np.diff(x) * (x[-1] - x[0]) > 0):
        raise ValueError(name)
    obs = x[find_peaks(signal, prominence=0.05 * np.ptp(signal))[0]].tolist()
    pred = [v for v in _positions(Chem.MolFromSmiles(smiles), "IR").position
            if x.min() <= v <= x.max()]
    pairs = _match(pred, obs, 25)
    errors = [abs(pred[i] - obs[j]) for i, j in pairs.items()]
    print(name, "IR matched/predicted/observed", len(pairs), len(pred), len(obs))
    series.append(Counter(records=1, candidates=int(bool(pred)), predicted=len(pred),
                          observed=len(obs), any_hit=int(bool(pairs)), matched=len(pairs),
                          tight=len(_match(pred, obs, 10)), total_error=sum(errors)))


def zenodo():
    ibm, atr = [], []
    with tarfile.open(archive("experimental_data.tar", "bcdfd3f57273082bfb0f2e6c7d099983")) as t:
        base = next(n.removesuffix("reference.csv") for n in t.getnames() if n.endswith("/reference.csv"))
        structures, features = {}, {}
        for row in csv.DictReader(io.TextIOWrapper(t.extractfile(base + "reference.csv"), encoding="utf8")):
            for i in ("component1", "component2"):
                key, smi = row[i + "_id"], row[i + "_smiles"]
                if structures.setdefault(key, smi) != smi:
                    raise ValueError(key)
                features[f"Mix{row['mixture_id']}_{key}"] = smi
        for key, smi in structures.items():
            stream = t.extractfile(base + f"pure_ir_spectra/{key}.csv")
            stream.readline()
            if stream.readline().strip() != b"cm-1;%T":
                raise ValueError(key)
            x, y = np.loadtxt(stream, delimiter=";", unpack=True)
            ir(ibm, key, smi, x, -y)
        ppm, listed = [], []
        for block in t.extractfile(base + "ms.mgf").read().decode().split("BEGIN IONS")[1:]:
            fields = dict(line.split("=", 1) for line in block.splitlines() if "=" in line)
            key = fields["FEATURE_ID"]
            calc = predict(features.pop(key))["ions"]["[M+H]+"]
            ppm.append(abs(float(fields["PEPMASS"]) / calc - 1) * 1e6)
            listed.append(any(abs(float(line.split()[0]) / calc - 1) <= 1e-5
                              for line in block.splitlines() if line[:1].isdigit()))
            if ppm[-1] > 10:
                print("LC outside 10 ppm", key, round(ppm[-1], 2))
        if features:
            raise ValueError(features)
        print("LC features, within 10 ppm, median absolute ppm", len(ppm),
              sum(e <= 10 for e in ppm), np.median(ppm), "in peak list", sum(listed))
    with zipfile.ZipFile(archive("experimental-ir.zip", "44ee9e2248dacd2d0daf8d155db2752f")) as z:
        for name, smi in ATR.items():
            path, = [n for n in z.namelist() if n.endswith("/" + name + ".csv")]
            with z.open(path) as stream:
                if not stream.readline().strip().endswith(b",Absorbance"):
                    raise ValueError(name)
                x, y = np.loadtxt(stream, delimiter=",", unpack=True)
                ir(atr, name, smi, x, y)
    print("IBM", sum(ibm, Counter()), "ATR", sum(atr, Counter()))
    return ibm + atr


def ei(key, smiles, peaks):
    output = predict(smiles)
    molecular = round(output["ions"]["[M]+•"])
    fragments = set(output["fragments"].nominal_mz)
    losses = set(output["neutral_losses"].values())
    candidates = fragments | losses | {molecular}
    obs = set(peaks)
    major = {x for x, y in peaks.items() if y >= 0.05 * max(peaks.values())}
    base = {x for x, y in peaks.items() if y == max(peaks.values())}
    print(key, "EI matched/candidates/observed", len(obs & candidates), len(candidates), len(obs))
    return Counter(records=1, cuts_available=int(bool(fragments)), cuts=len(fragments),
                   cuts_seen=len(obs & fragments), losses=len(losses), losses_seen=len(obs & losses),
                   molecular_seen=int(molecular in obs), observed=len(obs), predicted=len(candidates),
                   matched=len(obs & candidates), any_hit=int(bool(obs & candidates)),
                   base_included=int(bool(base & candidates)), major=len(major),
                   major_matched=len(major & candidates))


def massbank():
    links = defaultdict(set)
    with (LOCAL / "PubChem numeric peaks.csv").open(encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            if (row["technique"] == "GC-MS" and row["instrument"] == "EI-B"
                    and row["source_id"].startswith("JP")):
                links[row["source_id"]].add(row["url"].split("%27")[-2])
    results = {}
    for key in sorted(links):
        lines = (DATA / (key + ".txt")).read_text(encoding="utf8").splitlines()
        fields = dict(line.split(": ", 1) for line in lines if ": " in line)
        smiles = fields["CH$SMILES"]
        mol = Chem.MolFromSmiles(smiles)
        if (fields["ACCESSION"] != "MSBNK-Fac_Eng_Univ_Tokyo-" + key
                or fields["AC$INSTRUMENT_TYPE"] != "EI-B"
                or "AC$MASS_SPECTROMETRY: ION_MODE POSITIVE" not in lines
                or CalcMolFormula(mol) != fields["CH$FORMULA"]
                or links[key] != {Chem.MolToInchiKey(mol)}):
            raise ValueError(key)
        start = lines.index("PK$PEAK: m/z int. rel.int.") + 1
        peaks = {float(x): float(y) for x, y, _ in map(str.split, lines[start:lines.index("//")])}
        if len(peaks) != int(fields["PK$NUM_PEAK"]):
            raise ValueError(key)
        if any(a.GetFormalCharge() or a.GetSymbol() == "S" for a in mol.GetAtoms()):
            print("Outside EI fragment scope", key)
            continue
        results[key] = ei(key, smiles, peaks)
    first = {}
    for key, result in results.items():
        first.setdefault(next(iter(links[key])), result)
    print("MassBank", len(links), "eligible", sum(results.values(), Counter()))
    print("First accession per identity", sum(first.values(), Counter()))


if __name__ == "__main__":
    all_ir = zenodo()
    _, x, y, _ = _read_jcamp(LOCAL / "ethanol-IR.jdx", "IR")
    ir(all_ir, "NIST", "CCO", x, y)
    print("All IR", sum(all_ir, Counter()))
    massbank()
    _, x, y, _ = _read_jcamp(LOCAL / "ethanol-Mass.jdx", "EI")
    print("NIST", ei("ethanol", "CCO", dict(zip(x, y))))
