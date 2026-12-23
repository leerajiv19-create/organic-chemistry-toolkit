"""Check both course collections, including every selectable branch and rendered state."""
import argparse
from collections import Counter
from io import BytesIO
import re

import ipywidgets as w
import numpy as np
from PIL import Image
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from organic_chemistry_toolkit._answer_key import _arrow_panel, _cation_migration
from organic_chemistry_toolkit._arrow_editor import _ledger_mol
from organic_chemistry_toolkit._lecture_arrows import _conditions, _labels, _shown_products
from organic_chemistry_toolkit._lecture_focus import _annotate, _sites
from organic_chemistry_toolkit._reaction_focus import _MARK
from organic_chemistry_toolkit._lecture_structures import _frames, _illustration, _reaction_image, _reaction_images
from organic_chemistry_toolkit._lecture_view import _chapters, _lectures, _flow, _illustrated_path, _lecture_file


def _check_image(data, mol=None, *, overall=False):
    with Image.open(BytesIO(bytes(data))) as frame:
        pixels = np.asarray(frame.convert("RGB"))
        assert np.count_nonzero(pixels[:, :, 0] < 200) > 100
        gold = np.all(abs(pixels.astype(int) - (255, 219, 102)) < 6, axis=2)
        for part in np.array_split(gold, 2 if overall else 1, axis=1):
            assert part.sum() > 15, "missing gold focus"
        if mol is not None:
            for sign, color in ((1, (164, 20, 68)), (-1, (5, 74, 161))):
                count = sum(a.GetFormalCharge() * sign > 0 for a in mol.GetAtoms())
                if count:
                    assert np.count_nonzero(np.all(pixels == color, axis=2)) > 60 * count, (sign, count)


def _edges(mol):
    return {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in mol.GetBonds()}


def _snapshot(course, unit, pages, stats, render):
    branches = _frames[course][unit][pages].split("|")
    labels = _labels[course][unit][pages].split("|")
    for branch, arrows, sites in zip(branches, labels, _sites(course, unit, pages), strict=True):
        molecules = [Chem.MolFromSmiles(s) for s in branch.split()]
        assert all(molecules)
        stats["snapshot branches"] += 1
        stats["structures"] += len(molecules)
        for mol, site in zip(molecules, sites, strict=True):
            _annotate(mol, site)
            assert any(a.HasProp(_MARK) for a in mol.GetAtoms())
        for left, right, label in zip(molecules[:-1], molecules[1:], arrows.split(";"), strict=True):
            assert label
            if label == "resonance":
                # Symmetry-related contributors may have the same canonical SMILES.
                assert [a.GetFormalCharge() for a in left.GetAtoms()] != [a.GetFormalCharge() for a in right.GetAtoms()]
                assert CalcMolFormula(left) == CalcMolFormula(right)
                assert [a.GetAtomicNum() for a in left.GetAtoms()] == [a.GetAtomicNum() for a in right.GetAtoms()]
                assert [a.GetTotalNumHs() for a in left.GetAtoms()] == [a.GetTotalNumHs() for a in right.GetAtoms()]
                assert _edges(left) == _edges(right)
            else:
                assert Chem.MolToSmiles(left) != Chem.MolToSmiles(right)
        if unit == "3" and course == "CHMB42":
            for ion in molecules[1:]:
                assert CalcMolFormula(ion).rstrip("+") == CalcMolFormula(molecules[0])
                assert Chem.GetFormalCharge(ion) == 1
                assert sum(a.GetNumRadicalElectrons() for a in ion.GetAtoms()) == 1
    if render:
        for widget in _reaction_images(w, course, unit, pages):
            _check_image(widget.value, overall=True)
            stats["reaction images"] += 1
        for widget in _illustration(w, course, unit, pages).children:
            if isinstance(widget, w.Image):
                _check_image(widget.value)
                stats["snapshot grids"] += 1


def _playback(course, unit, pages, inputs, stats, render):
    report = _flow(inputs)
    selected = _illustrated_path(report, course, unit, pages)
    steps = report["steps"]
    assert selected in steps.path.values
    assert set(steps.path) == set(range(1, len(report["candidates"]) + 1))
    for number, path in steps.groupby("path"):
        stats["paths"] += 1
        assert path.step.tolist() == list(range(1, len(path) + 1))
        assert path.verified.all() and path.independent_electrons.eq("pass").all()
        assert path.mapped_before.tolist()[1:] == path.mapped_after.tolist()[:-1]
        products = _shown_products(inputs, report, number)
        actual = Counter(Chem.CanonSmiles(s) for s in path.iloc[-1].after.split("."))
        assert not Counter(map(Chem.CanonSmiles, products)) - actual
        if render:
            picture = _reaction_image(w, inputs[0], ".".join(products), _conditions(inputs), path=path)
            _check_image(picture.value, overall=True)
            stats["reaction images"] += 1
        for step in path.itertuples():
            stats["steps"] += 1
            assert step.transfers and len(step.transfers) == len(step.drawing_arrows)
            before, after = map(_ledger_mol, (step.mapped_before, step.mapped_after))
            for (source, sink), (tail, head, _) in zip(step.transfers, step.drawing_arrows, strict=True):
                stats["arrows"] += 1
                assert tail == source
                if isinstance(sink, tuple) and not before.GetBondBetweenAtoms(*sink):
                    donors = source if isinstance(source, tuple) else (source,)
                    assert set(sink).difference(donors) == {head}
                    stats["new bond arrows"] += 1
                else:
                    assert head == sink
            assert CalcMolFormula(before) == CalcMolFormula(after)
            assert Chem.GetFormalCharge(before) == Chem.GetFormalCharge(after)
            for a, b in zip(before.GetAtoms(), after.GetAtoms(), strict=True):
                assert (a.GetAtomicNum(), a.GetIsotope()) == (b.GetAtomicNum(), b.GetIsotope())
            if "hydride shift" in step.action.lower() or "methyl shift" in step.action.lower():
                donor, group, acceptor, _ = _cation_migration(step)
                source, sink, _ = step.drawing_arrows[0]
                assert set(source) == {donor, group} and sink == acceptor
                stats["migrations"] += 1
            if render:
                for end, mol in enumerate((before, after)):
                    _check_image(_arrow_panel(step, full=True, after=bool(end)), mol)
                    stats["arrow panels"] += 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--render", action="store_true")
    parser.add_argument("--local-pages", action="store_true")
    args = parser.parse_args()
    assert __debug__
    errors = []
    for course, units in (("CHMB41", _chapters), ("CHMB42", _lectures)):
        stats = Counter()
        for unit, rows in units.items():
            if args.local_pages:
                import pypdfium2 as pdf
                with pdf.PdfDocument(_lecture_file(course, unit)) as doc:
                    for pages, *_ in rows:
                        assert all(1 <= int(n) <= len(doc) for n in re.findall(r"\d+", pages))
                    stats["PDFs"] += 1
            for pages, name, _, *inputs in rows:
                try:
                    if inputs:
                        _playback(course, unit, pages, inputs, stats, args.render)
                        stats["interactive"] += 1
                    else:
                        _snapshot(course, unit, pages, stats, args.render)
                        stats["illustrated"] += 1
                except Exception as exc:
                    import traceback
                    errors.append((course, unit, name, traceback.extract_tb(exc.__traceback__)[-1].lineno, repr(exc)))
                    print(errors[-1], flush=True)
        print(course, stats, flush=True)
    assert not errors, len(errors)


if __name__ == "__main__":
    main()
