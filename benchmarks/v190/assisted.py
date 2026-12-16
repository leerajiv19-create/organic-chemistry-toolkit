"""Run the assisted reader on private JPEGs. Supply only vertical bounds and settings."""

from pathlib import Path

from organic_chemistry_toolkit._axis_reader import _axis
from organic_chemistry_toolkit._integral_reader import _integrals
from organic_chemistry_toolkit._overlay import _match
from organic_chemistry_toolkit._proton_groups import _groups
from organic_chemistry_toolkit._spectrum_image import _digitize, _page


def _read(filename, kind, top, bottom):
    folder = Path(__file__).resolve().parents[2] / "test problems + data" / "Spectra"
    image = _page((folder / filename).read_bytes())
    ticks = _axis(image, kind)
    print(filename, ticks)
    box = ticks["left"], top, ticks["right"], bottom
    table, marked, _ = _digitize(image, box=box, x_left=ticks["x_left"], x_right=ticks["x_right"],
                                  downward=kind == "IR", scan=kind == "IR", ticks=ticks.get("ticks"))
    output = folder / "v190-image-results"
    output.mkdir(exist_ok=True)
    marked.save(output / f"assisted-{kind}.png")
    table.to_csv(output / f"assisted-{kind}.csv", index=False)
    return image, box, table


def _score(expected, observed, tolerance):
    pairs = _match(expected, observed, tolerance)
    print(f"Within ±{tolerance}: {len(pairs)}/{len(expected)}, {len(observed)-len(pairs)} extra")
    return len(pairs)


if __name__ == "__main__":
    image, box, table = _read("nmr.jpg", "1H", 1480, 2115)
    brackets = _integrals(image, box)
    print("Printed relative areas:", brackets)
    groups = _groups(table, solvent="DMSO-d6", water=True, brackets=brackets, max_gap=.18)
    for g in groups:
        print("omit" if g["exclude"] else "keep", g["position"], g["splitting"], g["area"], g["flags"])
    lines = [9.02, 7.36, 7.20, 6.68, 6.53, 1.92]
    contaminants = [3.23, 2.48, 2.45, 2.42]
    _score(lines + contaminants, table.position.tolist(), .015)
    retained = [g for g in groups if not g["exclude"]]
    removed = [p for g in groups if g["exclude"] for p in g["lines"]]
    _score(contaminants, removed, .015)
    centres = [9.02, 7.28, 6.605, 1.92]
    positions = [g["position"] for g in retained]
    matches = _match(centres, positions, .02)
    print("Matched centres:", len(matches), "of 4")
    areas = [.96, 1.97, 1.77, 2.30]
    print("Exact printed areas at matched centres:",
          sum(retained[j]["area"] == areas[i] for i, j in matches.items()), "of 4")
    _, _, ir = _read("IR.jpg", "IR", 75, 460)
    labels = [3158.16, 1650.49, 1608.71, 1560.83, 1503.96, 1435.24, 1369.15,
              1324.60, 1224.30, 1013.08, 966.89, 834.87, 805.28, 679.79, 601.37, 501.18]
    for tolerance in (10, 25):
        _score(labels, ir.position.tolist(), tolerance)
