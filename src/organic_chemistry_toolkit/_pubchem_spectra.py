"""Numeric PUG-View spectra. Never interpret thumbnails as measured peaks."""

from functools import lru_cache
import math
from urllib.parse import quote

import requests


def _sections(section):
    yield section
    for child in section.get("Section", []):
        yield from _sections(child)


def _values(info):
    return [v["String"] for v in info.get("Value", {}).get("StringWithMarkup", []) if v.get("String")]


def _spectra(record):
    refs = {r["ReferenceNumber"]: r for r in record.get("Reference", [])}
    for section in _sections(record):
        heading = section.get("TOCHeading", "")
        groups = {}
        for info in section.get("Information", []):
            ref = info.get("ReferenceNumber")
            if ref is not None:
                groups.setdefault(ref, {})[info.get("Name")] = info
        for ref, fields in groups.items():
            source = refs.get(ref, {})

            def text(key):
                return "; ".join(_values(fields.get(key, {})))

            for key, info in fields.items():
                if key == "Top 5 Peaks" and heading in ("GC-MS", "MS-MS", "Other MS", "LC-MS", "MALDI"):
                    axes = ("m/z", "Intensity")
                    separator = None
                elif heading in ("1H NMR Spectra", "13C NMR Spectra") and key in (
                        "Shifts [ppm]", "Shifts [ppm]:Intensity"):
                    axes = ("ppm", "Intensity") if ":" in key else ("ppm",)
                    separator = ":"
                elif heading in ("1H-1H NMR Spectra", "1H-13C NMR Spectra") and key in (
                        "Shifts [ppm] (F2:F1)", "Shifts [ppm] (F2:F1):Intensity"):
                    axes = ("F2 ppm", "F1 ppm") + (("Intensity",) if key.endswith("Intensity") else ())
                    separator = ":"
                else:
                    continue
                try:
                    rows = [tuple(map(float, item.strip().split(separator)))
                            for value in _values(info) for item in value.split(",") if item.strip()]
                except ValueError:
                    continue
                if not rows or any(len(row) != len(axes) or not all(map(math.isfinite, row)) for row in rows):
                    continue
                yield dict(cid=record["RecordNumber"], compound=record.get("RecordTitle", ""),
                           technique=heading, experiment=text("2D NMR Spectra Type"),
                           source=source.get("SourceName", ""), source_id=source.get("SourceID", ""),
                           reference=ref, spectrum=text("Spectra ID"),
                           url=fields.get("Spectra ID", {}).get("URL") or source.get("URL", ""),
                           license_url=source.get("LicenseURL", ""), solvent=text("Solvent"),
                           frequency=text("Frequency"), ph=text("pH"),
                           instrument=text("Instrument Type") or text("Instrument"),
                           ionization=text("Ionization Mode"), axes=axes, peaks=rows)


@lru_cache(maxsize=32)
def _resolve_cid(query):
    name = query.strip()
    if not name:
        raise ValueError("Enter a compound name or PubChem CID.")
    if name.isdecimal():
        if int(name) < 1:
            raise ValueError("Enter a positive PubChem CID.")
        return int(name)
    response = requests.get(
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{quote(name, safe='')}/cids/JSON",
        timeout=20,
    )
    if response.status_code == 404:
        raise ValueError("PubChem could not find that name. Check the spelling or enter a CID.")
    response.raise_for_status()
    matches = response.json().get("IdentifierList", {}).get("CID", [])
    if len(matches) != 1:
        raise ValueError("No unique PubChem match. Use a more specific name or enter the exact CID.")
    return matches[0]


@lru_cache(maxsize=32)
def _cid_structure(cid):
    response = requests.get(
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/SMILES/JSON",
        timeout=20)
    response.raise_for_status()
    item, = response.json()["PropertyTable"]["Properties"]
    if item["CID"] != cid:
        raise ValueError("Structure CID does not match the spectrum.")
    return item["SMILES"]


@lru_cache(maxsize=32)
def _fetch_spectra(cid):
    if type(cid) is not int or cid <= 0:
        raise ValueError("Enter a positive PubChem CID.")
    response = requests.get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{cid}/JSON",
                            params={"heading": "Spectral Information"}, timeout=20)
    if response.status_code == 404:
        return ()
    response.raise_for_status()
    record = response.json()["Record"]
    if record["RecordNumber"] != cid:
        raise ValueError("PubChem returned a different CID.")
    return tuple(_spectra(record))


def _peak_figure(entry):
    from matplotlib.figure import Figure

    fig = Figure(figsize=(10, 4), layout="constrained")
    ax = fig.subplots()
    axes = entry["axes"]
    columns = list(zip(*entry["peaks"]))
    if axes[0] == "F2 ppm":
        ax.scatter(*columns[:2], marker="x", color="#155e75")
        ax.set(xlabel=axes[0], ylabel=axes[1], title=entry["experiment"] or entry["technique"])
        ax.invert_yaxis()
    else:
        intensity = len(axes) == 2
        ax.vlines(columns[0], 0, columns[1] if intensity else 1, color="#155e75")
        ax.set(xlabel=axes[0], ylabel="Reported intensity" if intensity else "Positions only",
               title=entry["technique"] + (" · top peaks only" if axes[0] == "m/z" else ""))
        if not intensity:
            ax.set_yticks([])
    if axes[0] != "m/z":
        ax.invert_xaxis()
    return fig
