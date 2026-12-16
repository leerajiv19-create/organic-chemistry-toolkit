# V1.9.0 local installation diagnostics

From the checkout root, run `python -B tools/check_install.py` in a terminal.
In a Jupyter notebook opened at the same root, use:

```python
%run tools/check_install.py
```

Compare `sys.executable`, `sys.prefix`, toolkit and RDKit locations and versions.
Different paths can explain why a terminal upgrade did not change a notebook.
Select the intended kernel before using the report's `%pip` suggestions, then
restart it after changes. If sharing the report, redact personal paths.

The script loads `_diagnostics.py` by file path, so even a broken toolkit
import does not prevent the report. Dashboard code can use
`from ._diagnostics import _diagnose` and display `_diagnose()` as plain text.
The checker reads local metadata and top-level module locations. It does not
install, repair, contact a server or validate every dependency. Missing metadata
does not prove a module is absent. Exit status indicates report generation,
not installation health.

`python -B tools/check_install.py --probe-fmcs` explicitly tries the native
import in a fresh process with the same interpreter and a 20-second timeout.
This may trigger Windows application control. Notebook-only import path changes
do not carry over. If policy blocks `rdFMCS.pyd`, ask the administrator to
review the Code Integrity log. Toolkit 1.8.1 deferred this import until
`common_structure` or `structure_difference` is called; upgrading fixes that
startup issue but does not unblock the extension.

## Local checks (2026-12-16)

`python -B -m unittest discover -s tests -p test_install_diagnostics.py`
passed 5/5 on Windows CPython 3.11.18 and 3.14.7. Cases cover a checkout
without site packages (audit guard against toolkit/RDKit imports, subprocess
and socket connection), stale loaded version and environment mismatch,
explicit isolated probe without RDKit, simulated policy denial, and simulated
native crash/timeout. The default 3.14 terminal reported toolkit 1.5.0 and
RDKit 2026.9.3. No real policy denial or live Jupyter session was tested.
