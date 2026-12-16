"""Eight private rasters. Separate scale recognition from manually cropped trace checks."""

from pathlib import Path

from organic_chemistry_toolkit._axis_reader import _axis, _crop_axis
from organic_chemistry_toolkit._integral_reader import _integrals
from organic_chemistry_toolkit._overlay import _match
from organic_chemistry_toolkit._spectrum_image import _page, _digitize


# File suffix, plot crop, printed tick anchors (not necessarily crop edges),
# prominence, ink contrast, thin scan, wavelength. Crops tuned on these images.
CASES = [
    ("JO", "3756773571.png", (9, 230, 779, 534), (9, 6, 779, .5), .06, 35, False, None),
    ("SSIPA", "1141383022.jpg", (10, 6, 818, 580), (61.5, 8.5, 817.5, 3.5), .06, 75, False, None),
    ("dibromo", "153203144.png", (43, 285, 812, 507), (43, 8, 792, 0), .06, 75, False, None),
    ("diflunisal", "1350993496.jpg", (5, 55, 284, 269), (30, 7.8, 284, 6.8), .06, 75, False, None),
    ("ferrocene", "2103385189.png", (59, 41, 564, 307), (57, 16, 493, 4), .1, None, True, "µm"),
    ("DCM", "1570888817.png", (362, 110, 3395, 2105), (358, 860, 3251, 1660), .1, None, False, "nm"),
    ("CO2", "2081266911.jpg", (214, 265, 834, 622), (308, 1000, 664.5, 3000), .04, None, True, None),
    ("ANB-high", "2287099770.png", (47, 19, 350, 420), (40, 4000, 350, 2000), .04, 80, False, None),
    ("ANB-low", "2287099770.png", (350, 19, 814, 255), (350, 2000, 814, 500), .04, 80, False, None),
]

REFERENCE = {
    "SSIPA": ([8.69, 8.59, 4.80, 3.98], .03),
    "ANB-high": ([3427.62, 2924.18, 2854.74, 2729.37, 2679.21, 2359.02], 25),
    "ANB-low": ([1797.72, 1699.34, 1606.76, 1456.30, 1377.22, 1317.43, 1166.97,
                 1031.95, 873.78, 813.99, 746.48, 721.40, 559.38], 25),
}


def run(folder):
    output = folder / "v190-image-results" / "additional"
    output.mkdir(parents=True, exist_ok=True)
    for name, suffix, box, ticks, prominence, contrast, scan, unit in CASES:
        path, = folder.glob("*-" + suffix)
        image = _page(path.read_bytes())
        kind = "1H" if "NMR" in path.name else "IR"
        try:
            axis = _axis(image, kind)
            print(name, "automatic:", axis)
        except ValueError:
            print(name, "manual calibration required")
        else:
            extended = _crop_axis(axis, box[::2])
            automatic, _, _ = _digitize(image, box=box, x_left=extended["x_left"], x_right=extended["x_right"],
                                         downward=kind == "IR", scan=scan, prominence=prominence,
                                         contrast=contrast, wavelength=unit)
            automatic.to_csv(output / f"{name}-auto-scale.csv", index=False)
            print("Automatic scale, user crop:", automatic.position.round(3).tolist())
            if name == "SSIPA":
                labels, tol = REFERENCE[name]
                assert len(_match(labels, automatic.position.tolist(), tol)) == 4
        x1, a, x2, b = ticks
        left, right = [a + (x - x1) * (b - a) / (x2 - x1) for x in box[::2]]
        table, marked, _ = _digitize(image, box=box, x_left=left, x_right=right, downward=kind == "IR",
                                     scan=scan, prominence=prominence, contrast=contrast, wavelength=unit)
        if unit:
            table["printed_" + unit] = (1e4 if unit == "µm" else 1e7) / table.position
        if kind == "1H":
            print("Printed areas:", _integrals(image, box))
        table.to_csv(output / f"{name}.csv", index=False)
        marked.save(output / f"{name}.png")
        print(name, "manual", round(left, 5), round(right, 5), len(table), table.position.round(3).tolist())
        if name in REFERENCE:
            labels, tol = REFERENCE[name]
            matches = _match(labels, table.position.tolist(), tol)
            print("At ±", tol, len(matches), "/", len(labels), "extra", len(table)-len(matches),
                  "missed", [v for i, v in enumerate(labels) if i not in matches])


if __name__ == "__main__":
    run(Path(__file__).resolve().parents[2] / "test problems + data" / "Spectra")
