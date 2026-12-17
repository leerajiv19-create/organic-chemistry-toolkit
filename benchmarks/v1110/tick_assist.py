"""Score printed tick assistance against the existing visual landmarks."""

from photo_nmr import CASES, PHOTO, compare
from organic_chemistry_toolkit._spectrum_image import _digitize, _page
from organic_chemistry_toolkit._tick_assist import _assist


def main():
    accepted = hits = extras = total = 0
    for lab, page, name, _, box, left, right, expected in CASES:
        image = _page((PHOTO / f"Lab {lab}.pdf").read_bytes(), page)
        total += len(expected)
        print(f"Lab {lab} p{page} {name}")
        try:
            ticks = _assist(image, box, left, right)
        except ValueError as exc:
            print("  declined:", exc)
            continue
        table, _, warnings = _digitize(image, box=box, x_left=left, x_right=right, ticks=ticks)
        count, missed, extra = compare(expected, table.position.tolist())
        accepted += 1
        hits += count
        extras += len(extra)
        print(f"  {len(ticks)} anchors: {table.position.round(3).tolist()}")
        print(f"  {count}/{len(expected)} missed={missed} extra={extra}")
        for warning in warnings:
            if "clipped" in warning:
                print(" ", warning)
    print(f"{accepted}/{len(CASES)} accepted, {hits}/{total} matches, {extras} unmatched picks")


if __name__ == "__main__":
    main()
