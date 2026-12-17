"""Conservative ink checks for upright, printed alkyl bromides at 144 dpi."""

import numpy as np
from scipy import ndimage
from scipy.signal import find_peaks


def _br(ink):
    """Locate a straight-backed B with two bowls and a separate lowercase r."""
    holes = ndimage.find_objects(ndimage.label(ndimage.binary_fill_holes(ink) ^ ink)[0])
    if len(holes) != 2:
        return
    (top, a), (bottom, b) = holes
    if (abs(a.start-b.start) > 1 or abs(a.stop-b.stop) > 2
            or not 1 <= bottom.start-top.stop <= 4
            or any(not 3 <= s.stop-s.start <= 7 for s in (top, bottom, a, b))):
        return
    x, y = a.start-2, top.start-2
    end = bottom.stop+2
    if x < 3 or y < 1 or not 12 <= end-y <= 19 or end >= len(ink):
        return
    if not ink[y+1:end-1, x:x+2].any(1).all():
        return
    # A blank column after the bowls separates the shoulder from the B.
    blank = np.flatnonzero(~ink[y:end+1, x:].any(0))
    if not len(blank) or not 7 <= blank[0] <= 13:
        return
    split = x+blank[0]
    rows, cols = np.where(ink[y:end+2, split:split+12])
    if (not len(rows) or not 1 <= cols.min() <= 4 or not 4 <= np.ptp(cols)+1 <= 9
            or not 7 <= np.ptp(rows)+1 <= 13 or abs(y+rows.max()+1-end) > 2
            or rows.min() < 3):
        return
    r = ink[y+rows.min():y+rows.max()+1, split+cols.min():split+cols.max()+1]
    if (not r[:3].any(0).all() or not r[1:, :3].any(1).all()
            or r[len(r)//2:, 3:].any() or ndimage.label(r, np.ones((3, 3)))[1] != 1):
        return
    if ink[y-1, x:split].any():
        y -= 1
    return x, y, split+cols.max()+1, end


def _zigzag(mask):
    """Require a single thin trace, straight between all alternating turns."""
    xs = np.flatnonzero(mask.any(0))
    if len(xs) < 30 or np.any(np.diff(xs) != 1):
        return
    trace = mask[:, xs]
    low = trace.argmax(0)
    high = len(trace)-1-trace[::-1].argmax(0)
    widths = high-low+1
    if (np.any(widths != trace.sum(0)) or widths.max() > 8
            or not 2 <= np.median(widths) <= 6):
        return
    mid = (low+high)/2
    turns = np.sort(np.r_[0, find_peaks(mid, prominence=9)[0],
                          find_peaks(-mid, prominence=9)[0], len(xs)-1])
    x, y = xs[turns], mid[turns]
    dx, dy = np.diff(x), np.diff(y)
    lengths = np.hypot(dx, dy)
    if (not 2 <= len(dx) <= 12 or dx.min() < 12 or np.abs(dy).min() < 11
            or np.any(dy[1:]*dy[:-1] >= 0) or not 26 <= np.median(lengths) <= 50
            or np.max(np.abs(mid-np.interp(xs, x, y))) > 3.5):
        return
    return x, y, lengths


def _dimethyl_center(mask, br):
    """Accept a methyl wedge only if a second, equivalent methyl is proven."""
    parts, count = ndimage.label(mask, np.ones((3, 3)))
    if not 6 <= count <= 9:
        return ""
    areas = np.bincount(parts.ravel())[1:]
    main = areas.argmax()+1
    body = parts == main
    # The hashed bond widens toward Br. Its axis must meet the apex of
    # the carbon zigzag; a plain/dashed bond elsewhere is not equivalent.
    bars = []
    for i in range(1, count+1):
        if i == main:
            continue
        v, u = np.where(parts == i)
        if len(v) > 15 and (np.ptp(u) < 3 or np.ptp(v) < 3 or np.corrcoef(u, v)[0, 1] < .45):
            return ""
        bars.append((v.mean(), u.mean(), len(v)))
    v, u, area = np.asarray(sorted(bars)).T
    left, top, _, bottom = br
    if (not 2 <= area[-1] <= 10 or not 3*area[-1] <= area[0] <= 48
            or np.any(np.diff(area) > 2) or np.any(np.diff(v) < 2)
            or np.any(np.diff(u) > -1) or np.max(np.hypot(np.diff(u), np.diff(v))) > 7
            or not 1 <= left-u[0] <= 7 or abs(v[0]-bottom) > 4):
        return ""
    joint = round(v[-1])+3
    if joint >= len(mask):
        return ""
    chain = body.copy()
    chain[:joint] = False
    path = _zigzag(chain)
    if path is None:
        return ""
    x, y, lengths = path
    if (len(x) != 4 or y[0] <= y[1] or abs(y[1]-joint) > 3
            or lengths.max() > 1.2*lengths.min()
            or not 1 <= u[-1]-x[1] <= 7
            or abs(np.hypot(left-x[1], (top+bottom)/2-y[1])-lengths.mean()) > 7):
        return ""
    wedge = body[:joint]
    rows = np.flatnonzero(wedge.any(1))
    if not 21 <= len(rows) <= 40 or rows[0]+len(rows) != joint:
        return ""
    wedge = wedge[rows]
    widths = wedge.sum(1)
    centers = (wedge.argmax(1)+wedge.shape[1]-1-wedge[:, ::-1].argmax(1))/2
    if (widths.max() > 15 or np.mean(widths[4:9]) < 8 or np.mean(widths[-5:]) > 6
            or abs(centers[-1]-x[1]) > 3 or centers[0] >= x[1]-7
            or abs(np.hypot(x[1]-centers[0], y[1]-rows[0])-lengths.mean()) > 7
            # The broad end is cut obliquely; fit the axis below that cap.
            or np.max(abs(centers[5:]-np.linspace(centers[5], x[1], len(rows)-5))) > 3
            or np.any(np.diff(wedge.astype(int), axis=1).clip(min=0).sum(1) != 1)):
        return ""
    return "CCC(C)(C)Br"


def _bromide_geometry(image):
    """Return SMILES only for supported complete traces with visible Br."""
    if image is None or image.width > 650 or image.height > 150:
        return ""
    ink = np.asarray(image.convert("L")) < 155
    if not ink.size or any(edge.any() for edge in (ink[0], ink[-1], ink[:, 0], ink[:, -1])):
        return ""
    br = _br(ink)
    if br is None:
        return ""
    left, top, right, bottom = br
    mask = ink.copy()
    mask[top:bottom, left:right] = False
    if mask[:, left:].any():
        return _dimethyl_center(mask, br)
    path = _zigzag(mask)
    if path is None:
        return ""
    x, y, lengths = path
    # The shortened final stroke ends at the label, not another carbon.
    full = np.median(lengths[:-1])
    if (not 1 <= left-x[-1] <= 7 or not top-2 <= y[-1] <= bottom+2
            or np.max(abs(lengths[:-1]-full)) > .18*full
            or not .55*full <= lengths[-1] <= 1.06*full
            or abs(np.hypot(left+4-x[-2], (top+bottom)/2-y[-2])-full) > .22*full):
        return ""
    return "C"*len(lengths)+"Br"
