# Release from GitHub

## One-time setup

1. In GitHub → Settings → Environments, create `pypi`.
2. On PyPI, open **Manage** for `organic-chemistry-toolkit` → **Publishing**.
   Check that the GitHub Trusted Publisher matches these exact fields:
   owner `leerajiv19-create`, repository `organic-chemistry-toolkit`,
   workflow filename `publish.yml`, environment `pypi`.
   A project URL alone does not configure a trusted publisher. No API token is required.

## Prepare a version

1. Update `project.version` in `pyproject.toml`, the changelog and the guide links.
2. From a fresh virtual environment in the project folder:

   ```sh
   python -m pip install -e ".[dev,guide]"
   python -m pytest -q
   python tools/build_guide.py
   python -m build
   python -m twine check --strict dist/*
   ```

3. Commit the package, tests, workflows and versioned PDF. Review the staged file
   list before pushing. Open **Actions → Tests** and check both Python versions.
4. On GitHub → **Releases → Draft a new release**, create a tag such as `v1.7.0`
   at the tested commit. Paste the changelog and publish the release.

Only publishing a non-prerelease GitHub release triggers PyPI publication.
The tag must equal `v` plus the project version. The workflow tests wheels on
Python 3.11 and 3.14, then uploads the tested 3.11 job's universal wheel and
source archive. Inspect **Actions → Publish to PyPI** for the result. Do not
also upload the same filenames manually.

After publication, verify the version in a new environment:

```sh
python -m pip install "organic-chemistry-toolkit[dashboard]==1.7.0"
python -c "import organic_chemistry_toolkit as octk; print(octk.__version__)"
```
