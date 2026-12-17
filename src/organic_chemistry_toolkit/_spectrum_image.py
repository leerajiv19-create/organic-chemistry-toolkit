"""Local, manually calibrated peak picking for a single raster plot."""

from contextlib import closing
from io import BytesIO
from math import isfinite
from numbers import Integral
from threading import Lock

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageOps
from scipy import ndimage
from scipy.signal import find_peaks

_MAX_PIXELS = 16_000_000
_PDF_LOCK = Lock()  # PDFium calls must not overlap.


def _check_size(width, height):
    if width * height > _MAX_PIXELS or max(width, height) > 32000:
        raise ValueError("Image too large. Resize or crop to at most 16 megapixels and 32000 px per side.")


def _rgb(image):
    if "A" in image.getbands() or "transparency" in image.info:
        rgba = image.convert("RGBA")
        background = Image.new("RGB", image.size, "white")
        background.paste(rgba, mask=rgba.getchannel("A"))
        return background
    return image.convert("RGB")


def _page(data: bytes, page: int = 1, *, reaction_prompt=False) -> Image.Image:
    """Decode a PNG/JPEG or render a one-based PDF page at 144 dpi."""
    if not isinstance(page, Integral) or isinstance(page, bool) or page < 1:
        raise ValueError("Page must be a positive integer starting at 1.")
    if data.lstrip().startswith(b"%PDF-"):
        try:
            import pypdfium2 as pdfium
        except ImportError as exc:
            raise ImportError("Install pypdfium2 to render PDFs or upload a PNG/JPEG.") from exc
        try:
            with _PDF_LOCK, closing(pdfium.PdfDocument(data)) as document:
                if page > len(document):
                    raise ValueError(f"Choose a PDF page from 1 to {len(document)}.")
                with closing(document[int(page) - 1]) as sheet:
                    _check_size(*(np.ceil(2 * n) for n in sheet.get_size()))
                    with closing(sheet.render(scale=2)) as bitmap:
                        image = bitmap.to_pil().convert("RGB")
                    if reaction_prompt:
                        from ._reaction_rows import _major_prompt
                        try:
                            with closing(sheet.get_textpage()) as text:
                                prompt = text.get_text_bounded()
                                image.info["major_product"] = _major_prompt(prompt)
                                image.info["single_major"] = _major_prompt(prompt, single=True)
                                if any(token in prompt for token in (
                                        "MgBr", "MgCl", "MgI", "MeSO", "MsCl", "BH3",
                                        "PCC", "ONa", "ether", "mCPBA", "H3O", "O3", "Br2", "Cl2",
                                        "B(CH", "CH2", "CH3")):
                                    from ._boxed_rows import _spans
                                    image.info["reaction_spans"] = _spans(text, image.height)
                        except pdfium.PdfiumError:
                            pass  # Text is optional; the drawing can still be reviewed.
                    return image
        except pdfium.PdfiumError as exc:
            raise ValueError("Cannot render PDF. Check for damage or password protection.") from exc
    if page != 1:
        raise ValueError("PNG and JPEG images have only page 1.")
    try:
        with Image.open(BytesIO(data), formats=("PNG", "JPEG")) as image:
            _check_size(*image.size)
            decoded = _rgb(ImageOps.exif_transpose(image))
            decoded.info.pop("major_product", None)
            decoded.info.pop("single_major", None)
            decoded.info.pop("reaction_spans", None)
            return decoded
    except (OSError, Image.DecompressionBombError) as exc:
        raise ValueError("Cannot read image. Choose a valid PNG, JPEG or PDF.") from exc


def _trace(gray):
    """Return vertical excursions (up positive) and the inferred baseline row."""
    height, width = gray.shape
    background = int(np.median(gray))
    signed = gray.astype(np.int16)
    contrast = background - signed if background > 127 else signed - background
    ink = contrast >= max(25, np.percentile(contrast, 99.95) * 0.48)

    # A full-height rule is indistinguishable from a clipped stick. Keep a
    # margin around the trace when cropping. Bridge short gaps across rules.
    rules = ink.mean(axis=0) >= 0.97
    ink[:, rules] = False
    density = ink.mean(axis=1)
    rows = np.flatnonzero(density > 0.65)
    ink[rows] = False
    connected = ndimage.binary_closing(ink, np.ones((5, 1), bool)) | ink
    labels, count = ndimage.label(connected, np.ones((3, 3), bool))
    if count > 100_000:
        raise ValueError("Too many disconnected marks. Crop more tightly or use a cleaner image.")
    keep = np.zeros(count + 1, bool)
    spans = ndimage.find_objects(labels)
    # Discard detached lettering and speckles, but retain very thin sticks
    # and wide, shallow continuous traces.
    for index, (ys, xs) in enumerate(spans, 1):
        span = xs.stop - xs.start
        rise = ys.stop - ys.start
        keep[index] = (
            span >= max(20, width * 0.08)
            or rise >= max(12, height * 0.075)
            or rise >= max(4, 3 * span)
        )
    # Weight components equally: a single slanted callout can be much
    # wider than all of the actual sticks combined.
    bases = [ys.stop - 1 for index, (ys, _) in enumerate(spans, 1) if keep[index]]
    if bases:
        baseline = np.percentile(bases, 95, method="higher")
        if rows.size:
            nearest = rows[np.argmin(abs(rows - baseline))]
            if abs(nearest - baseline) <= 5:
                baseline = nearest
    else:
        baseline = height - 1
    # An isolated annotation leader can be quite long. Reject components
    # floating above the trace unless they span a substantial part of it.
    for index, (ys, xs) in enumerate(spans, 1):
        if ys.stop < baseline - max(6, height * 0.08) and xs.stop - xs.start < width * 0.35:
            keep[index] = False
    ink &= keep[labels]
    present = ink.any(axis=0)
    tips = ink.argmax(axis=0)
    signal = np.where(present, np.maximum(baseline - tips, 0), 0)
    if rules.any():
        valid = np.flatnonzero(~rules)
        if valid.size:
            signal[rules] = np.interp(np.flatnonzero(rules), valid, signal[valid])
    return signal, baseline, rules.any() or len(rows) > 4


def _scan_trace(gray):
    """Follow a thin, fragmented continuous line without requiring connected ink."""
    height, width = gray.shape
    background = int(np.median(gray))
    contrast = gray.astype(np.int16) - background
    ink = (-contrast if background > 127 else contrast) >= 75
    rules = ink.mean(axis=0) >= .97
    ink[:, rules] = False
    ink[ink.mean(axis=1) > .65] = False
    columns = np.flatnonzero(ink.any(axis=0))
    signal = np.zeros(width)
    if columns.size:
        signal[columns] = height - 1 - ink.argmax(axis=0)[columns]
        # Bridge only short printing dropouts. Long blank spans stay blank.
        for start, end in zip(columns, columns[1:]):
            if 1 < end - start <= 10:
                signal[start:end+1] = np.linspace(signal[start], signal[end], end - start + 1)
    return ndimage.median_filter(signal, size=3), height - 1, rules.any()


def _digitize(image, *, box, x_left, x_right, downward=False, prominence=0.1, scan=False,
              ticks=None, wavelength=None, contrast=None):
    """Pick peaks left-to-right; pixel is absolute x, height is relative to the tallest tip."""
    if len(box) != 4 or not all(isinstance(n, Integral) and not isinstance(n, bool) for n in box):
        raise ValueError("Use four integer crop coordinates (left, top, right, bottom).")
    left, top, right, bottom = map(int, box)
    if not (0 <= left < right < image.width and 0 <= top < bottom < image.height):
        raise ValueError("Crop must lie within the image, with inclusive right and bottom pixels.")
    if min(right - left, bottom - top) < 15:
        raise ValueError("Select a plot at least 16 pixels wide and high.")
    if not all(map(isfinite, (x_left, x_right, x_right - x_left))) or x_left == x_right:
        raise ValueError("Use distinct, finite calibration values at the crop edges.")
    if not 0 <= prominence <= 1:
        raise ValueError("Relative prominence must be between 0 and 1.")

    _check_size(*image.size)
    overlay = _rgb(image)
    gray = np.asarray(overlay.crop((left, top, right + 1, bottom + 1)).convert("L"))
    if contrast is not None:
        if not 1 <= contrast <= 255:
            raise ValueError("Use a contrast threshold from 1 to 255.")
        background = int(np.median(gray))
        gray = np.where(abs(gray.astype(np.int16) - background) >= contrast, 0, 255).astype("uint8")
    trace = _scan_trace if scan else _trace
    signal, baseline, grid = trace(gray[::-1] if downward else gray)
    warnings = [
        "Check the marked peaks and linear axis calibration. Labels, grid lines and overlapping "
        "signals may add or hide peaks. Relative heights only; no automatic integrals."
    ]
    if scan:
        warnings.append("Scan mode bridges short gaps and smooths isolated pixels. "
                        "Check narrow bands, annotations and axis alignment against printed values.")
    if grid:
        warnings.append("Long rules suppressed; check for clipped peaks or grid interference.")
    if signal.max() >= 3:
        relative = signal / signal.max()
        peaks, _ = find_peaks(relative, prominence=prominence)
    else:
        relative = np.zeros_like(signal)
        peaks = np.array([], dtype=int)
    if not peaks.size:
        warnings.append("No peaks detected. Check crop, contrast, direction and prominence.")
    if signal.max() >= baseline - 1 or signal[0] > 3 or signal[-1] > 3:
        warnings.append("Trace may be clipped; include margins. Edge peaks are not picked.")
    pixels = left + peaks
    positions = x_left + peaks / (right - left) * (x_right - x_left)
    if ticks is not None:
        xs, values = np.asarray(ticks, dtype=float).T
        if (len(xs) < 2 or (xs[0], xs[-1], values[0], values[-1]) != (left, right, x_left, x_right)
                or not np.all(np.diff(xs) > 0) or not np.all(np.diff(values) * (x_right - x_left) > 0)):
            raise ValueError("Check the tick sequence and crop endpoints.")
        positions = np.interp(pixels, xs, values)
    if wavelength is not None:
        if wavelength not in ("µm", "nm") or min(x_left, x_right) <= 0:
            raise ValueError("Wavelength axes require positive endpoints in µm or nm.")
        positions = (1e4 if wavelength == "µm" else 1e7) / positions
        warnings.append(f"Converted from {wavelength} to cm⁻¹ after locating each peak.")
    table = pd.DataFrame({
        "position": positions,
        "height": relative[peaks],
        "pixel": pixels,
    })
    draw = ImageDraw.Draw(overlay)
    draw.rectangle((left, top, right, bottom), outline="#009f99", width=2)
    for i in peaks:
        x = int(left + i)
        y = round(bottom - baseline + signal[i] if downward else top + baseline - signal[i])
        draw.ellipse((x - 4, y - 4, x + 4, y + 4), outline="#ff4000", width=2)
    return table, overlay, warnings
