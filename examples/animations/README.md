# Mechanism movies

Open `course-videos/index.html` in a browser after rendering. Keep the
MP4s beside this file. No server, notebook, account or network is needed.
Filter by course, chapter or lecture, or search for a reagent such as `HBr`.
Select a lesson and press Play. Click a caption to replay that transfer;
use the path selector to compare competing outcomes. **Save MP4** copies
the selected clip. The notes describe the lecture example as a whole.

## Reading a movie

- Gold circles identify active sites. Gray numbers use the toolkit's
  zero-based atom indices, which can have gaps because unchanged carbon-bound
  hydrogens are condensed. A bracketed number in a caption is an atom index.
- Follow all arrows in a step together. Each full head transfers an electron
  pair; each fishhook transfers one electron. A new bond is listed by its
  two atoms even when the arrow points to the atom being attacked.
- The drawings before and after each transfer come from the mapped lesson.
  Moving between layouts is schematic. Do not interpret a passing overlap
  as a bond or the interpolated geometry as a transition state. Use the
  endpoints to compare wedges, charge and connectivity.
- **Illustrated overview** means selected structures only. The five
  overview lessons do not have complete electron ledgers. No arrow paths
  are inferred from those snapshots.
- The separate [SN2 example](BacksideAttack.mp4) uses a hand-designed Manim
  scene with verified endpoint poses. See its [storyboard](scenes.md).

## Watch inside the dashboard

Open **CHMB41** or **CHMB42 → Full mechanism → Watch path video**.
The checkout finds `examples/animations/course-videos` automatically.
For an installed package, keep the JSON files beside the MP4s and set
the folder before opening the dashboard, for example in Jupyter:

```python
import os
from pathlib import Path
import organic_chemistry_toolkit as octk

os.environ["OCTK_COURSE_VIDEOS"] = str(Path.home() / "course-videos")
octk.dashboard("CHMB41")
```

The button appears for matching local clips. **Animate electrons** and
**Predict first** work without the movie folder, including on supported
custom reactions. The dashboard never needs Manim, Skia or PyAV to play them.

## Rebuild the lecture library

From the checkout root, use a dedicated Python environment. The following
commands use the development package and optional local rendering tools:

```sh
python -m pip install -e ".[dashboard]" "skia-python==144.1" "av==18.1.1"
python examples/animations/course_films.py --workers 4
python examples/animations/verify_course_films.py
```

Rendering runs on CPU. The reference build uses Windows and Segoe UI.
The renderer draws RDKit vector outlines with Skia, including charge badges,
and encodes H.264 at 1280 × 720. Motion is sampled at 24 frames per second;
reading pauses use longer frame durations. Output is local and excluded
from the Python distribution. Each JSON sidecar records the exact chapter,
path, time offsets, captions and selected products for the offline index.

Use `--only 1 7 86` to render a sample (catalog numbers start at one).
After replacing clips in an existing full set, use `--index-only` to
refresh the player. Use a fresh output folder if the catalog changes.
The verifier compares the player with the lecture catalog and decodes every
movie, checking timestamps, step boundaries and frame dimensions.
Keep assertions enabled: incomplete ledgers, missing endpoint products
and atom mismatches should stop a build.
