"""Raw predictions versus assignments assisted by observed envelopes and J."""

import inspect
import organic_chemistry_toolkit as k
from phase3_snapshot import snapshot


def run():
    for s, expected in [
        ("CC(C)(C)[C@H]1O[C@@H](C)C(=O)[C@@H](C)O1", [1, 2, 6, 9]),
        ("CC(C)(C)C1O[C@@H](C)C(=O)[C@H](C)O1", [1, 1, 1, 3, 3, 9]),
    ]:
        yield "31.10", "integrals", s, expected, sorted(k.predict_h_nmr(s).H) == expected

    enol = r"CC(=O)SC/C=C\O"
    couplings = [(4, 5, 8), (5, 6, 6), (6, 7, 6)]
    for supplied in (False, True):
        opts = {}
        if supplied and "couplings" in inspect.signature(k.predict_h_nmr).parameters:
            opts["couplings"] = couplings
        signals = k.predict_h_nmr(enol, **opts)
        for atom, expected in [(4, "d"), (5, "td"), (6, "t"), (7, "d")]:
            observed = next(row.splitting for row in signals.itertuples() if atom in row.atoms)
            yield ("22.11", "supplied J" if supplied else "default splitting",
                   (enol, atom, couplings if supplied else []), expected,
                   (not supplied or bool(opts)) and observed == expected)

    b = "CC1(C)OC(c2ccccc2)=CC1=O"
    peaks = [(1.43, "s", 6), (5.82, "s", 1), (7.35, "m", 3), (7.68, "m", 2)]
    yield "18.2", "raw groups", b, 4, len(k.predict_h_nmr(b)) == 4
    match = k.solve_spectra("C12H12O2", peaks, candidates=[b])
    yield "18.2", "proton envelope conflicts", (b, peaks), 0, match["candidates"].iloc[0].conflicts == 0


if __name__ == "__main__":
    snapshot(__file__, run(), ["reference", "metric", "input", "expected"], ["match"])
