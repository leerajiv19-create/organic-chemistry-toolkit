# Release from GitHub

## One-time setup

1. In GitHub → Settings → Environments, create `pypi`.
2. On PyPI, open **Manage** for `organic-chemistry-toolkit` → **Publishing**.
   Check that the GitHub Trusted Publisher matches these exact fields:
   owner `leerajiv19-create`, repository `organic-chemistry-toolkit`,
   workflow filename `publish.yml`, environment `pypi`.
   A project URL alone does not configure a trusted publisher. No API token is required.

## Prepare a version

Use GitHub Actions with native Node.js 24 support for checkout, Python setup
and artifact transfers. Check the Tests run for Node.js 20 warnings and
confirm the dashboard jobs downloaded the tested distributions before tagging.

1. Update `project.version` in `pyproject.toml`, the changelog and the guide links.
   Update every `/blob/v.../` tag in `PYPI.md` to that version. After publication,
   open the rendered PyPI links and verify they resolve to the tagged guides.
2. From a fresh virtual environment in the project folder:

   ```sh
   python -m pip install -e ".[dev,guide]"
   python -m pytest -q
   python tools/build_guide.py
   python -m build
   python -m twine check --strict dist/*
   ```

3. Compare the installed wheel's version, Python requirement, extras and
   description with `pyproject.toml` and `PYPI.md`. Try the fresh JupyterLab
   instructions in a clean environment. Check current playback and public
   API counts against the installed catalog; keep historical counts in the
   changelog. Commit the package, tests, workflows and versioned PDF. Review the staged file
   list before pushing. Open **Actions → Tests** and check both Python versions.
4. On GitHub → **Releases → Draft a new release**, create a tag such as `v1.7.1`
   at the tested commit. Paste the changelog and publish the release.

Only publishing a non-prerelease GitHub release triggers PyPI publication.
The tag must equal `v` plus the project version. The workflow tests wheels on
Python 3.11 and 3.14, then runs the installed dashboard gate below on the
3.11 job's universal wheel and source archive. Only those tested files are
uploaded. Do not also upload the same filenames manually.

## Required dashboard gate for every release

`tests.yml` calls `dashboard.yml` before publishing. The jobs use temporary
homes and virtual environments outside the checkout. They install `[dashboard]`
from the exact release artifacts, check dependency consistency and import
location, and exercise the installed widgets on Linux, Windows and macOS.
Linux runs a real Chromium session in JupyterLab for both wheel and source installs:
the editor must load, transfer a changed structure and name it correctly.
Opening a fallback SMILES form is not a pass.

Keep a regression for each new workflow and asset. `test_dashboard_install.py`
requires an exercise for every tab. Extend `tools/check_distribution.py` for
new installed-package tests. Optional external engines, models, GPU features
and machine-specific Windows policies need separate checks where applicable.

To reproduce locally, build into a `dist` folder containing one release only,
then run these from the checkout with Python 3.11+:

```sh
python tools/check_distribution.py wheel --browser
python tools/check_distribution.py sdist --browser
```

The browser check installs Chromium in the temporary test directory
unless `OCTK_BROWSER_CHANNEL` selects a local Playwright channel such as
`chrome`. Use `--dist PATH` to select a different artifact directory.

On Windows PowerShell 5.1, redirecting all streams with `*>` can set
`$?` to false when Jupyter logs to stderr even if Python exits normally.
Record `$LASTEXITCODE` immediately after each Python invocation. Require
zero and the final `Installed checks passed:` line for each artifact.

After publication, **Actions → Publish to PyPI → verify-pypi** downloads the
exact version from PyPI without a package cache, verifies both SHA-256 hashes
against the release files and repeats the gate. To reproduce, add `--pypi`
to the commands above with the original release artifacts. A failed
post-publication check does not undo an upload. Investigate before marking
the release verified; a correction needs a new version.
