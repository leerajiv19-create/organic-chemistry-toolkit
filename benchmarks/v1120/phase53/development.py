"""Post-key rerun. Do not overwrite the frozen predictions."""

from freeze import predict, verify
from score import PRODUCTS, AROMATIC


if __name__ == "__main__":
    frozen, rerun = verify(), predict()
    print("Product rows unchanged:", all(frozen[k] == rerun[k] for k in PRODUCTS))
    for label, rows in (("frozen", frozen), ("development", rerun)):
        correct = [k for k, expected in AROMATIC.items()
                   if {"aromatic": True, "nonaromatic": False, "antiaromatic": False}.get(rows[k]) == expected]
        print(label, len(correct), "/", len(AROMATIC), correct)
