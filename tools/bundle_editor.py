"""Build the portable, offline sketcher for wheels and existing 1.10 installs."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


def main():
    tools = Path(__file__).resolve().parent
    work = Path(sys.argv[1]).resolve()
    archive = tools.parent / "src/organic_chemistry_toolkit/ketcher.zip"
    files = ("index.html", "editor.css", "editor.js", "THIRD-PARTY-NOTICES.txt")
    with TemporaryDirectory() as tmp:
        subprocess.run(["node", tools / "editor/build.cjs", work, tmp], check=True)
        with ZipFile(archive, "w") as output:
            for name in files:
                output.writestr(ZipInfo("dist/" + name), (Path(tmp) / name).read_bytes(),
                                compress_type=ZIP_DEFLATED, compresslevel=9)
    print(archive, archive.stat().st_size)


if __name__ == "__main__":
    main()
