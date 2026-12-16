"""Plain numeric, single-record JCAMP-DX subset used by NIST WebBook."""

from pathlib import Path

import numpy as np


def _read_jcamp(filename, kind):
    from scipy.signal import find_peaks

    with Path(filename).expanduser().open("rb") as stream:
        raw = stream.read(5_000_001)
    if len(raw) > 5_000_000:
        raise ValueError("Use a JCAMP file under 5 MB.")
    meta, lines = {}, []
    data = False
    for line in raw.decode("latin1").splitlines():
        line = line.partition("$$")[0].strip()
        if line.startswith("##"):
            key, _, value = line[2:].partition("=")
            key = key.strip().upper()
            if key in ("TITLE", "XYDATA", "PEAK TABLE") and key in meta:
                raise ValueError("Use one JCAMP record at a time.")
            meta[key] = value.strip()
            data = key in ("XYDATA", "PEAK TABLE")
        elif data and line:
            lines.append(line)
    if not lines or "END" not in meta:
        raise ValueError("Expected a complete plain numeric JCAMP-DX spectrum.")
    try:
        scale = float(meta.get("YFACTOR", "1"))
        if float(meta.get("XFACTOR", "1")) != 1:
            raise ValueError("Only XFACTOR=1 is supported.")
        if (kind == "IR" and meta.get("XUNITS", "").upper() in ("1/CM", "CM-1")
                and meta.get("XYDATA") == "(X++(Y..Y))"):
            start, step = float(meta["FIRSTX"]), float(meta["DELTAX"])
            ys = []
            for line in lines:
                x0, *values = map(float, line.split())
                if not values or not np.isclose(x0, start + len(ys)*step):
                    raise ValueError("IR row does not follow the declared spacing.")
                ys.extend(values)
            x = start + np.arange(len(ys))*step
            y = np.asarray(ys)*scale
            if not step or not np.isclose(x[-1], float(meta["LASTX"])):
                raise ValueError("Invalid IR grid.")
            unit = meta["YUNITS"].upper()
            if unit not in ("ABSORBANCE", "TRANSMITTANCE", "%TRANSMITTANCE"):
                raise ValueError("Expected absorbance or transmittance.")
            signal = y if unit == "ABSORBANCE" else -y
            indices = find_peaks(signal, prominence=.05*np.ptp(y))[0]
        elif (kind == "EI" and meta.get("XUNITS", "").upper() == "M/Z"
              and meta.get("PEAK TABLE") == "(XY..XY)"):
            x, y = np.array([item.split(",") for item in " ".join(lines).split()], dtype=float).T
            y *= scale
            indices = np.arange(len(x))
        else:
            raise ValueError("Choose IR for plain XYDATA or EI for an m/z PEAK TABLE. Verify ionization.")
        if len(x) != int(meta["NPOINTS"]) or not np.isfinite([x, y]).all():
            raise ValueError("Invalid JCAMP point count or values.")
    except KeyError as exc:
        raise ValueError(f"Missing JCAMP field {exc}.") from exc
    return meta, x, y, x[indices].tolist()
