"""Inventory local PubChem SpectraBase annotations without downloading spectra."""

import argparse
import csv
from collections import Counter, defaultdict
import json
from pathlib import Path


def inventory(folder, output=None, paired=None):
    by_cid = defaultdict(set)
    links = defaultdict(lambda: defaultdict(set))
    files = sorted(folder.glob("PubChemAnnotations_SpectraBase_*-Compound.json"))
    if not files:
        raise ValueError("No PubChem SpectraBase annotation exports found.")
    for path in files:
        records = json.loads(path.read_text("utf-8-sig"))["Annotations"]["Annotation"]
        kind = path.stem.removeprefix("PubChemAnnotations_SpectraBase_").removesuffix("-Compound")
        linked = thumbnails = 0
        fields = Counter()
        for record in records:
            cids = record.get("LinkedRecords", {}).get("CID", [])
            if output is not None or paired is not None:
                source_id = record["SourceID"]
                if not source_id.isascii() or not source_id.isalnum():
                    raise ValueError("Unexpected SpectraBase identifier.")
                name = record.get("Name", "").strip()
                if name.startswith(("=", "@", "+", "-")):
                    name = "'" + name
                url = "https://spectrabase.com/spectrum/" + source_id
                if output is not None:
                    output.writerow([kind, name, ";".join(str(int(i)) for i in cids), url])
                for cid in cids:
                    links[int(cid)][kind].add(url)
            linked += bool(cids)
            for cid in cids:
                by_cid[cid].add(kind)
            fields.update(d.get("Name", "(unnamed)") for d in record["Data"])
            thumbnails += any(d.get("Name") == "Thumbnail" for d in record["Data"])
        print(kind, len(records), "records;", linked, "CID-linked;", thumbnails, "thumbnails")
        print("  Fields:", dict(fields))
    print(len(by_cid), "distinct CIDs; number of techniques per CID:", dict(Counter(map(len, by_cid.values()))))
    if paired is not None:
        techniques = ("1H-NMR-Spectra", "13C-NMR-Spectra", "FTIR-Spectra", "GC-MS", "LC-MS")
        paired.writerow(["PubChem CID", "PubChem", *techniques])
        for cid, entries in sorted(links.items()):
            if all(t in entries for t in techniques[:2]):
                paired.writerow([cid, f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}",
                                 *(" ".join(sorted(entries[t])) for t in techniques)])
    return by_cid


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    outputs = parser.add_mutually_exclusive_group()
    outputs.add_argument("--index", type=Path, help="Write a new local CSV with names, CIDs and record links.")
    outputs.add_argument("--paired", type=Path, help="Group records with both proton and carbon NMR by CID.")
    args = parser.parse_args()
    if args.index or args.paired:
        with (args.index or args.paired).open("x", encoding="utf-8-sig", newline="") as f:
            writer = csv.writer(f)
            if args.index:
                writer.writerow(["Technique", "Compound", "PubChem CIDs", "SpectraBase"])
                inventory(args.folder, output=writer)
            else:
                inventory(args.folder, paired=writer)
    else:
        inventory(args.folder)
