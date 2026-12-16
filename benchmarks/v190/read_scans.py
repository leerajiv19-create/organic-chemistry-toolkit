"""Check two private JPEGs against manually transcribed labels, using visible ticks."""

from pathlib import Path

import numpy as np

from organic_chemistry_toolkit._overlay import _match
from organic_chemistry_toolkit._spectrum_image import _digitize, _page


def check(path, size, options, labels, tolerance, name):
    image = _page(path.read_bytes())
    if image.size != size:
        raise ValueError(f"Recalibrate {path.name} for {image.size}.")
    table, marked, _ = _digitize(image, **options)
    positions = table.position.to_numpy()
    matches = _match(labels, positions, tolerance)
    errors = [positions[j] - labels[i] for i, j in matches.items()]
    print(name, len(matches), "/", len(labels), "at ±", tolerance,
          "median signed error", round(float(np.median(errors)), 4) if errors else None)
    print("Missed:", [x for i, x in enumerate(labels) if i not in matches])
    print("Extra:", [round(float(x), 3) for j, x in enumerate(positions) if j not in matches.values()])
    out = path.parent / "v190-image-results"
    out.mkdir(exist_ok=True)
    table.to_csv(out / f"{name}.csv", index=False)
    marked.save(out / f"{name}.png")
    return positions


if __name__ == "__main__":
    data = Path(__file__).resolve().parents[2] / "test problems + data" / "Spectra"
    # A low crop clips the largest peaks; positions only, never use these heights.
    nmr = dict(box=(94, 1480, 3183, 2115), x_left=11, x_right=-1)
    labels = [9.02, 7.36, 7.20, 6.68, 6.53, 1.92, 3.23, 2.48, 2.45, 2.42]
    positions = check(data/"nmr.jpg", (3507, 2478), nmr, labels, .015, "nmr")
    assert len(_match(labels, positions, .015)) == 10
    ir = dict(box=(211, 75, 900, 460), x_left=3500, x_right=500, downward=True)
    bands = [3158.16, 1650.49, 1608.71, 1560.83, 1503.96, 1435.24, 1369.15,
             1324.60, 1224.30, 1013.08, 966.89, 834.87, 805.28, 679.79, 601.37, 501.18]
    for scan in (False, True):
        positions = check(data/"IR.jpg", (1000, 812), dict(ir, scan=scan), bands, 25,
                          "IR-scan" if scan else "IR-standard")
        print("Within ±10 cm⁻¹:", len(_match(bands, positions, 10)))
        if scan:
            assert len(_match(bands, positions, 25)) == len(bands)
