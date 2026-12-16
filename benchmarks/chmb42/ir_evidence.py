"""Read-only supplement to the 2013 positive-band checks in run.py.

Manual readings of the Winter midterm, pp. 3–4; no automatic peak extraction.
Q4: no clear vinyl pattern (near 1640 and the 990/910 pair), despite other
fingerprint bands. Q6: no clear aromatic ring pattern near 1600/1500, despite
absorption near 1460. These are tentative observations, not blank intervals.
"""

import organic_chemistry_toolkit as k


# Original positive bands and supplied drawings in A–E order, inspected feature,
# historical positive-only tie, expected choice without a reported conflict.
CASES = [
    ("2013 Q4", [3320, 2950, 1050], ["CCC=C", "CCCCO", "C=CCCO", "CCCC(=O)O", "CCCOC"],
     "terminal_alkene", "BC", "B"),
    ("2013 Q6", [2950, 2820, 2720, 1725],
     ["O=C1CCCCC1", "O=CCc1ccccc1", "NC(=O)c1ccccc1", "CCC(C)C=O", "CCC(N)=O"],
     "aromatic", "BD", "D"),
]


def main():
    passed = True
    for ref, bands, options, feature, tie, expected in CASES:
        positive = clear = ""
        for letter, name in zip("ABCDE", options):
            original = k.ir_compare(bands, name)["unassigned"]
            result = k.ir_compare(bands, name, absent=[feature])
            if not original.equals(result["unassigned"]):
                raise AssertionError(f"{ref} {letter}: positive assignments changed")
            if original.empty:
                positive += letter
                if result["conflicts"].empty:
                    clear += letter
        ok = (positive, clear) == (tie, expected)
        print(f"{ref}: positive={positive}, no {feature} conflict={clear}; "
              f"expected {tie} -> {expected}: {'match' if ok else 'review'}")
        passed &= ok
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
