from datetime import datetime, timezone
from io import BytesIO

from PIL import Image, ImageDraw, ImageOps
import pytest
from rdkit import Chem

from organic_chemistry_toolkit import dashboard
from organic_chemistry_toolkit import _drawing_reader as reader
from organic_chemistry_toolkit._drawing_panel import _example


def test_arrow_direction_and_ambiguity():
    scheme = _example()
    for image in (scheme, ImageOps.invert(scheme), scheme.rotate(4, fillcolor="white")):
        left, right = reader._scheme(image)
        assert left.width < 460 and right.width < 460
    for image in (ImageOps.mirror(scheme), left, Image.new("L", (300, 300), 255)):
        with pytest.raises(ValueError, match="right arrow"):
            reader._scheme(image)
    twice = Image.new("RGB", (1000, 540))
    twice.paste(scheme)
    twice.paste(scheme, (0, 270))
    with pytest.raises(ValueError, match="right arrow"):
        reader._scheme(twice)


def test_crop_discards_metadata_and_rejects_blanks():
    image = _example()
    image.info["SMILES"] = "C"
    assert not reader._prepare(image).info
    with pytest.raises(ValueError, match="contrast"):
        reader._prepare(Image.new("RGB", (200, 90), "white"))


def test_trim_detached_frame_but_keep_connected_bond():
    im = Image.new("L", (250, 140), 255)
    pen = ImageDraw.Draw(im)
    pen.line((0, 0, 120, 0), fill=0, width=2)
    pen.line((200, 65, 180, 100, 130, 139, 249, 139), fill=0, width=2)
    clean = reader._trim_rule(im)
    assert clean.getpixel((90, 0)) == 255
    assert clean.getpixel((222, 139)) == 0


def test_ethoxy_expansion_requires_printed_e_and_closed_oxygen():
    im = Image.new("L", (280, 180), 255)
    pen = ImageDraw.Draw(im)
    pen.rectangle((20, 62, 25, 93), fill=0)
    for y in (62, 75, 88):
        pen.rectangle((20, y, 42, y+5), fill=0)
    pen.rectangle((48, 64, 53, 92), fill=0)
    pen.rectangle((45, 70, 58, 74), fill=0)
    pen.ellipse((56, 62, 86, 93), outline=0, width=6)
    pen.line((90, 85, 130, 108, 170, 85), fill=0, width=5)
    expanded = reader._expand_eto(im)
    assert expanded is not None
    assert expanded.crop((128+88, 0, 128+280, 180)).tobytes() == im.crop((88, 0, 280, 180)).tobytes()
    missing = im.copy()
    ImageDraw.Draw(missing).rectangle((65, 60, 75, 70), fill=255)
    assert reader._expand_eto(missing) is None
    pen.rectangle((26, 88, 42, 93), fill=255)
    assert reader._expand_eto(im) is None


def test_ocr_molblock_preserves_stereo_and_rejects_fragments():
    for smiles in ("C[C@@H](O)CC", "C/C=C\\CC"):
        mol = Chem.MolFromSmiles(smiles)
        assert reader._candidate(Chem.MolToMolBlock(mol)) == Chem.MolToSmiles(mol)
    for smiles in ("CCO.CC", "CC", "CC*", "CC[CH2]"):
        with pytest.raises(ValueError):
            reader._candidate(Chem.MolToMolBlock(Chem.MolFromSmiles(smiles)))


def test_no_implicit_download_or_unverified_execution(tmp_path, monkeypatch):
    path = tmp_path / "bad.jar"
    monkeypatch.setattr(reader, "_jar", lambda: path)
    with pytest.raises(ValueError, match="Download"):
        reader._recognize(_example())
    path.write_bytes(b"not a jar")
    with pytest.raises(ValueError, match="checksum"):
        reader._recognize(_example())


def _walk(widget):
    yield widget
    for child in getattr(widget, "children", ()):
        yield from _walk(child)


def test_review_edit_transfer_and_invalidate(monkeypatch):
    ui = dashboard("Problems")
    fields = lambda: {w.description: w for w in _walk(ui) if hasattr(w, "description")}
    f = fields()
    f["Uneven lighting"].value = False
    expected = iter(["CC(=O)c1ccccc1", "CCCc1ccccc1", "C[C@H](O)CC"])
    monkeypatch.setattr(reader, "_recognize", lambda image: next(expected))
    before = f["Problem text"].value
    f["Try arrow example"].click()
    f["Read arrow scheme"].click()
    assert f["Problem text"].value == before
    fields()["Target SMILES"].value = "CC(O)c1ccccc1"
    f["Use reviewed drawing"].click()
    assert f["Problem text"].value == "CC(=O)c1ccccc1>>CC(O)c1ccccc1"
    stream = BytesIO()
    _example().crop((0, 0, 420, 270)).save(stream, format="JPEG")
    f["Choose drawing"].value = (dict(name="photo.jpg", type="image/jpeg", size=stream.tell(),
                                     content=stream.getbuffer(), last_modified=datetime.now(timezone.utc)),)
    assert "Target SMILES" not in fields()
    f["Read molecule"].click()
    f["Use as"].value = "Add to stock"
    f["Use reviewed drawing"].click()
    assert f["Problem text"].value == "CC(=O)c1ccccc1.CC[C@H](C)O>>CC(O)c1ccccc1"
    f["Drawing left / right"].value = (8, 400)
    assert "Drawing SMILES" not in fields()


def test_row_transfer_is_reviewed_and_selection_clears_fields(monkeypatch):
    from organic_chemistry_toolkit import _reaction_rows as rows

    ui = dashboard("Problems")
    fields = lambda: {w.description: w for w in _walk(ui) if hasattr(w, "description")}
    f = fields()
    image = _example()
    monkeypatch.setattr(rows, "_rows", lambda _, **kw: [(image, image, image, None, hint)
                                                        for hint in ("C6H14O", "")])
    monkeypatch.setattr(reader, "_printed_readings", lambda *a: ["CCCO", "CCCO"])
    suggestions = iter([("PBr3 then Mg then carbonyl", "ether", "CC=O"), None])
    monkeypatch.setattr(rows, "_conditions", lambda *a: ("review", next(suggestions)))
    f["Try arrow example"].click()
    f["Find reaction rows"].click()
    f["Read selected row"].click()
    fields()["Partner SMILES"].value = "CCC=O"
    f["Use reviewed drawing"].click()
    draft = f["Problem text"]
    assert draft.value.endswith("Solvent: ether\nPartner: CCC=O\nProduct formula: C6H14O")
    f["Reaction row"].value = 1
    assert "Drawing SMILES" not in fields()
    f["Read selected row"].click()
    assert all(not fields()[key].value for key in ("Partner SMILES", "Reagent profile", "Reaction solvent", "Product formula"))
    draft.value = "manual"
    f["Use reviewed drawing"].click()
    assert draft.value == "manual"


@pytest.mark.parametrize("confirmed", [True, False])
def test_paired_row_confirmation_and_manual_fallback(monkeypatch, confirmed):
    from organic_chemistry_toolkit import _reaction_rows as rows, _paired_drawing, _paired_geometry

    ui = dashboard("Problems")
    fields = lambda: {w.description: w for w in _walk(ui) if hasattr(w, "description")}
    f = fields()
    image = _example()
    pair = ("c1ccoc1", "C/C(C#N)=C/C#N")
    monkeypatch.setattr(rows, "_rows", lambda _, **kw: [(image, image, image, image, "")])
    monkeypatch.setattr(rows, "_conditions", lambda *a: ("review", None))
    monkeypatch.setattr(_paired_drawing, "_paired_preview", lambda *a: pair)
    monkeypatch.setattr(_paired_geometry, "_confirmed_pair", lambda *a: confirmed)
    f["Try arrow example"].click()
    f["Find reaction rows"].click()
    f["Read selected row"].click()
    controls = fields()
    if not confirmed:
        assert all(not controls[key].value for key in ("Drawing SMILES", "Partner SMILES", "Reagent profile"))
        controls["Preview reactant pair"].click()
    assert (controls["Drawing SMILES"].value, controls["Partner SMILES"].value) == pair
    assert controls["Reagent profile"].value == "Furan [4+2]"
    f["Use reviewed drawing"].click()
    assert "Partner: " + pair[1] in f["Problem text"].value


def test_local_engine_from_pixels():
    if not reader._jar().is_file():
        pytest.skip("Optional MolVec installation unavailable")
    try:
        reader._java()
    except ValueError:
        pytest.skip("Optional Java runtime unavailable")
    assert [reader._recognize(image) for image in reader._scheme(_example())] == [
        "CC(=O)c1ccccc1", "CC(O)c1ccccc1"]


def test_disagreeing_photo_readings_do_not_choose_a_stereoisomer(monkeypatch):
    ui = dashboard("Problems")
    readings = iter(["CC(O)CC", "C[C@H](O)CC"])
    monkeypatch.setattr(reader, "_recognize", lambda *args, **kw: next(readings))
    monkeypatch.setattr(reader, "_run_molvec", lambda image: "C[C@H](O)CC")
    controls = {w.description: w for w in _walk(ui) if hasattr(w, "description")}
    controls["Try arrow example"].click()
    controls["Uneven lighting"].value = True
    controls["Read molecule"].click()
    field = next(w for w in _walk(ui) if getattr(w, "description", "") == "Drawing SMILES")
    assert not field.value
    before = controls["Problem text"].value
    controls["Use reviewed drawing"].click()
    assert controls["Problem text"].value == before
    next(w for w in _walk(ui) if getattr(w, "description", "") == "Preview grayscale").click()
    assert field.value == "C[C@H](O)CC"
    controls["Use reviewed drawing"].click()
    assert controls["Problem text"].value == Chem.CanonSmiles(field.value)
