"""Notebook-local navigation and optional local study profile."""

from html import escape
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile


_STYLE = """<style>
.octk-shell {
 --ink:#153751; --paper:#f3f7fb; --card:white; --edge:#ccdae5; --accent:#006b63;
 --jp-ui-font-color1:var(--ink); --jp-content-font-color1:var(--ink);
 --jp-layout-color0:var(--card); --jp-layout-color1:var(--paper);
 --jp-widgets-color:var(--ink); --jp-widgets-input-color:var(--ink);
 --jp-widgets-input-background-color:var(--card); --jp-widgets-input-border-color:var(--edge);
 --jp-widgets-label-color:var(--ink); --jp-widgets-dropdown-color:var(--ink);
 background:var(--paper); color:var(--ink); padding:10px; border-radius:14px;
 border:1px solid var(--edge); container-type:inline-size;
}
.octk-shell.octk-dark {
 --ink:#e4eff9; --paper:#102338; --card:#1c334a; --edge:#526a82; --accent:#69dfcf;
 color-scheme:dark;
}
.octk-shell .widget-html-content,.octk-shell .widget-label,
.octk-shell .widget-readout {color:var(--ink);line-height:1.5}
.octk-shell .widget-button {border-radius:7px;min-height:32px;height:auto;white-space:normal;
 background:var(--card);color:var(--ink);border:1px solid var(--edge);padding:4px 10px}
.octk-shell .widget-button:hover {border-color:var(--accent)}
.octk-shell :focus-visible {outline:3px solid #d78a16;outline-offset:-3px}
.octk-shell .octk-active,.octk-shell .octk-tile {background:#123b59;color:white;border-color:#123b59}
.octk-shell .octk-tile {min-height:57px;text-align:left;font-weight:600}
.octk-shell .octk-tile:hover {background:#006b63}
.octk-shell .octk-nav {text-align:left;width:100%;margin:2px 0}
.octk-shell .octk-label {letter-spacing:.11em;font-weight:700;color:var(--accent);font-size:.86em}
.octk-shell .octk-pages {flex:1 1 480px;min-width:0;background:var(--card);border-radius:10px}
.octk-shell .octk-pages > .lm-TabBar,.octk-shell .octk-pages > .p-TabBar {display:none}
.octk-shell .octk-pages > .widget-tab-contents {border:0;padding:12px}
.octk-shell .octk-rail {flex:1 1 174px;max-width:194px;padding-right:10px}
.octk-shell .octk-brand {background:#103551;color:white;border-radius:10px;
 padding:14px 18px;border-left:5px solid #24b7a6;font-size:1.35em;font-weight:600}
.octk-shell input::placeholder {color:var(--ink);opacity:.75}
.octk-shell .octk-rail.octk-invert {display:none}
.octk-shell button i {margin-right:5px}
.octk-shell progress {accent-color:#007970;max-width:100%}
.octk-shell .widget-text input,.octk-shell textarea,.octk-shell select {
 color:var(--ink);background:var(--card);border:1px solid var(--edge);border-radius:5px}
.octk-shell .octk-guidance {padding:10px 14px;border-radius:8px;background:var(--paper)}
.octk-shell .octk-modes {width:100%;max-width:100%;height:auto;flex-wrap:wrap}
.octk-shell .octk-modes .widget-toggle-buttons {flex-wrap:wrap;max-width:100%}
.octk-shell .octk-modes button {min-height:34px;height:auto;white-space:normal}
.octk-shell .octk-modes button.mod-active {background:#006b63;color:white}
.octk-advanced .octk-guidance {display:none}
.octk-shell .octk-section {font-size:1.24em;font-weight:650;margin:12px 0 5px}
@container (max-width:670px) {
 .octk-shell .octk-rail {display:none;max-width:100%;flex:1 1 100%;flex-flow:row wrap;padding:0}
 .octk-shell .octk-rail.octk-invert {display:flex}
 .octk-shell .octk-nav {width:auto;margin:2px}
 .octk-shell .octk-rail > .widget-html {display:none}
}
</style>"""


class _Profile:
    """Only an explicit opt-in creates a profile. Writes replace complete JSON."""

    def __init__(self, path=None):
        self.path = path or Path.home() / ".octk" / "dashboard.json"
        self.error = ""
        self.data = {"exam": {}, "favorites": [], "history": [], "structures": [],
                     "theme": "Light", "mode": "Beginner"}
        self.enabled = False
        try:
            raw = json.loads(self.path.read_text(encoding="utf-8"))
            if not isinstance(raw, dict) or raw.get("version") != 1:
                raise ValueError("Unknown profile version")
            for key, default in self.data.items():
                value = raw.get(key, default)
                if not isinstance(value, type(default)) or (
                    isinstance(value, list) and not all(isinstance(v, str) for v in value)
                ):
                    raise ValueError("Invalid " + key)
            exam = raw.get("exam", {})
            for group, fields in (("courses", ("attempted", "correct", "total")),
                                  ("questions", ("attempted", "correct", "latest"))):
                records = exam.get(group, {})
                if not isinstance(records, dict) or any(
                    not isinstance(row, dict) or any(
                        not isinstance(row.get(field), int) or row[field] < 0 for field in fields
                    ) for row in records.values()
                ):
                    raise ValueError("Invalid exam " + group)
            self.data.update({k: raw[k] for k in self.data if k in raw})
            self.enabled = True
        except FileNotFoundError:
            pass
        except (OSError, ValueError) as exc:
            self.error = f"Using session storage. Cannot read {self.path}: {exc}"

    def write(self):
        if not self.enabled:
            return
        self.path.parent.mkdir(parents=True, exist_ok=True)
        payload = json.dumps(dict(self.data, version=1))
        tmp = None
        try:
            with NamedTemporaryFile("w", encoding="utf-8", dir=self.path.parent, delete=False) as f:
                tmp = Path(f.name)
                f.write(payload)
            os.replace(tmp, self.path)
        finally:
            if tmp is not None:
                tmp.unlink(missing_ok=True)


class _Shell:
    def __init__(self, w, tabs, names, tools, shared, button, line):
        self.w, self.tabs, self.names, self.tools = w, tabs, names, tools
        self.shared, self.button, self.line = shared, button, line
        self.profile = _Profile()
        self.data = self.profile.data
        self.notice = w.HTML(escape(self.profile.error))
        self.current = None
        self.saved = w.Dropdown(description="Saved structures", options=self.data["structures"],
                                style={"description_width": "initial"},
                                layout=w.Layout(width="425px", max_width="100%"))
        self.nav = {}
        self.header = w.HTML()
        self.star = button("Favorite", "star-o")
        self.star.on_click(self._favorite)
        self.rail = w.VBox().add_class("octk-rail")
        self._navigation()
        self.mode = w.ToggleButtons(options=["Beginner", "Advanced"], description="Mode")
        self.theme = w.ToggleButtons(options=["Light", "Dark"], description="Theme")
        for key, item in (("mode", self.mode), ("theme", self.theme)):
            if self.data[key] in item.options:
                item.value = self.data[key]
            item.observe(self._appearance, "value")
        self.advanced = []
        self.settings = self._settings()
        menu = button("Menu", "bars")
        def toggle_menu(_):
            if "octk-invert" in self.rail._dom_classes:
                self.rail.remove_class("octk-invert")
            else:
                self.rail.add_class("octk-invert")
        menu.on_click(toggle_menu)
        settings = button("Settings", "sliders")
        settings.on_click(lambda _: self._toggle(self.settings))
        search, results = self._search()
        from ._dashboard_fields import _fields
        from ._parameter_help import _help_html

        guide = w.HTML("".join(_help_html(section, rows.items()) for section, rows in _fields.items()),
                       layout=w.Layout(display="none", max_height="360px", overflow="auto"))
        help_button = button("Field guide", "question-circle")
        help_button.on_click(lambda _: self._toggle(guide))
        bar = w.VBox([self.header, line(menu, search, self.star, settings, help_button), results, guide,
                      self.settings, self.notice], layout=w.Layout(width="100%"))
        tabs.add_class("octk-pages")
        tabs.layout.width = "auto"
        self.ui = w.Box([self.rail, tabs, bar], layout=w.Layout(
            width="100%", flex_flow="row wrap", align_items="flex-start"))
        bar.layout.order = "-1"
        self.ui.add_class("octk-shell")
        self._appearance()

    @staticmethod
    def _toggle(widget):
        widget.layout.display = "" if widget.layout.display == "none" else "none"

    def save(self):
        try:
            self.profile.write()
        except OSError as exc:
            self.notice.value = "Profile not saved: " + escape(str(exc))

    def _settings(self):
        w = self.w
        remember = w.Checkbox(description="Remember on this computer", indent=False,
                              value=self.profile.enabled, disabled=bool(self.profile.error))
        clear = self.button("Clear history", "trash")
        diagnose = self.button("Check installation", "stethoscope")
        probe = w.Checkbox(description="Also test rdFMCS (may trigger Windows policy notice)",
                           indent=False, layout=w.Layout(width="auto"))
        report = w.HTML()

        def check_install(_):
            from ._diagnostics import _diagnose
            diagnose.disabled = True
            try:
                report.value = '<pre style="white-space:pre-wrap">' + escape(_diagnose(probe.value)) + "</pre>"
            finally:
                diagnose.disabled = False

        diagnose.on_click(check_install)
        probe.observe(lambda _: setattr(report, "value", ""), "value")

        def persist(change):
            self.profile.enabled = change.new
            if change.new:
                self.save()
            else:
                try:
                    self.profile.path.unlink(missing_ok=True)
                except OSError as exc:
                    self.notice.value = "Could not remove profile: " + escape(str(exc))

        def reset_history(_):
            self.data["history"].clear()
            self.save()
            self._refresh()

        remember.observe(persist, "value")
        clear.on_click(reset_history)
        return w.VBox([self.line(self.mode, self.theme), self.line(remember, clear),
                       w.HTML("Advanced opens detailed route controls and hides introductory tips. "
                              "Remember saves settings, favorites, history, saved structures and exam "
                              "progress in " + escape(str(self.profile.path)) +
                               ". Turning it off deletes the file and keeps this session."),
                       self.line(diagnose, probe), report],
                      layout=w.Layout(display="none"))

    def _appearance(self, change=None):
        self.data.update(mode=self.mode.value, theme=self.theme.value)
        for flag, enabled in (("octk-dark", self.theme.value == "Dark"),
                              ("octk-advanced", self.mode.value == "Advanced")):
            (self.ui.add_class if enabled else self.ui.remove_class)(flag)
        for section in self.advanced:
            section.selected_index = 0 if self.mode.value == "Advanced" else None
        if change is not None:
            self.save()

    def details(self, title, controls):
        box = self.w.Accordion(children=[self.w.VBox(controls)],
                               selected_index=0 if self.mode.value == "Advanced" else None)
        box.set_title(0, title)
        self.advanced.append(box)
        return box

    def go(self, name):
        if name == "Reaction sequences":
            self.go("Synthesis")
            self.shared["synthesis_mode"].value = "Synthesis Studio"
            self.shared["studio_view"].value = "Sequences"
        elif name in self.names:
            self.tabs.selected_index = self.names.index(name)
            if name == "Reactions":
                self.shared["reaction_mode"].value = "Predict"
        elif name in self.tools:
            self.tabs.selected_index = self.names.index("Tool index")
            self.shared["choose_function"](name)

    def _link(self, label, key, icon="angle-right", tile=False):
        b = self.button(label, icon)
        b.tooltip = key
        b.on_click(lambda _: self.go(key))
        if tile:
            b.layout.flex = "1 1 190px"
            b.add_class("octk-tile")
        return b

    def _navigation(self):
        items = []
        for label, group in (
            ("", [("Home", "Home", "home")]),
            ("Study", [(c, c, "book") for c in ("CHMB41", "CHMB42", "CHMC42", "Exams", "Practice",
                                                 "Blind Test Studio")]),
            ("Workspace", [
                ("Open problem", "Problems", "folder-open"),
                ("Draw & name", "Workspace", "pencil"), ("Molecules", "Molecules", "flask"),
                ("Reactions", "Reactions", "exchange"), ("Synthesis", "Synthesis", "share-alt"),
                ("Retro", "Retrosynthesis", "sitemap"), ("Spectra", "Spectroscopy", "line-chart"),
                ("Elucidation", "Structure elucidation", "search"),
                ("Reasoning", "Reaction reasoning", "lightbulb-o"), ("Approach", "3D approach", "cubes"),
                ("Stereo", "Stereochemistry", "cubes"), ("3D viewer", "view3D", "cube"),
                ("Quantum", "Quantum chemistry", "circle-o")]),
            ("Reference", [("Reagents", "reagent_reference", "list"),
                           ("Lab calculators", "Laboratory", "calculator"),
                           ("Favorites", "Favorites", "star"), ("Index", "Tool index", "th")]),
            ("Advanced", [("Validation", "Validation", "check-square-o")]),
            ("Shortcuts", [("Plan routes", "plan_retrosynthesis", "sitemap"),
                           ("Solve puzzle", "solve_synthesis_puzzle", "puzzle-piece"),
                           ("Predict reaction", "predict_reaction", "flask"),
                           ("Generate mechanism", "generate_mechanism", "exchange"),
                           ("Solve spectra", "solve_spectra", "line-chart")]),
        ):
            if label:
                items.append(self.w.HTML(f'<div class="octk-label">{label.upper()}</div>'))
            for text, key, icon in group:
                b = self._link(text, key, icon).add_class("octk-nav")
                b.layout.width = None
                self.nav[key] = b
                items.append(b)
        self.rail.children = tuple(items)

    def _search(self):
        w = self.w
        search = w.Text(description="Find", placeholder="Workspace, tool or concept…",
                        style={"description_width": "initial"},
                        layout=w.Layout(flex="1 1 215px", min_width="150px"))
        hits = w.Dropdown(description="Matches", options=[], layout=w.Layout(max_width="100%"))
        launch = self.button("Open", "arrow-right", True)
        results = self.line(hits, launch)
        results.layout.display = "none"
        catalog = {name: name for name in self.names}
        catalog["Reaction sequences"] = "Reaction sequences Synthesis Studio"
        for key, b in self.nav.items():
            catalog[key] = key + " " + b.description
        for row in self.tools.values():
            catalog[row.function] = f"{catalog.get(row.function, '')} {row.function} {row.category} {row.description}"

        def match(_):
            query = search.value.strip().lower()
            matches = [k for k, v in catalog.items()
                       if all(t in v.lower().replace("_", " ") for t in query.replace("_", " ").split())]
            hits.options = sorted(matches, key=lambda k: (not k.lower().startswith(query), k))
            launch.disabled = not matches
            hits.description = "Matches" if matches else "No results"
            results.layout.display = "" if query else "none"

        def open_hit(_):
            if hits.value:
                self.go(hits.value)
                search.value = ""

        search.observe(match, "value")
        launch.on_click(open_hit)
        return search, results

    def _favorite(self, _):
        favorites = self.data["favorites"]
        if self.current in favorites:
            favorites.remove(self.current)
        else:
            favorites.append(self.current)
        self.save()
        self._refresh()

    def _refresh(self):
        starred = self.current in self.data["favorites"]
        self.star.description = "Unfavorite" if starred else "Favorite"
        self.star.icon = "star" if starred else "star-o"
        if self.current in ("Home", "Favorites"):
            self.tabs.children[self.tabs.selected_index].children = (self.home(),)

    def visit(self, key):
        self.current = key
        self.notice.value = escape(self.profile.error)
        self.header.value = (_STYLE + '<div class="octk-brand"><small>ORGANIC CHEMISTRY TOOLKIT</small>'
                             ' &nbsp; / &nbsp; ' + escape(key) + '</div>')
        self.star.disabled = key in ("Home", "Favorites")
        for name, item in self.nav.items():
            (item.add_class if name == key else item.remove_class)("octk-active")
        if not self.star.disabled:
            self.data["history"] = [key] + [x for x in self.data["history"] if x != key][:7]
            self.save()
        self._refresh()

    def home(self):
        w = self.w
        def heading(label):
            return w.HTML(f'<div class="octk-section">{label}</div>')

        def links(key, empty):
            return self.line(*[self._link(n, n) for n in self.data[key]
                               if n in self.names or n in self.tools or n == "Reaction sequences"]
                             ) if self.data[key] else w.HTML(empty)

        favorites = [heading("Favorite tools"), links("favorites", "Open a tool and choose Favorite to pin it here.")]
        if self.current == "Favorites":
            return w.VBox(favorites)
        actions = [self._link(*item, tile=True) for item in (
            ("Open a problem", "Problems", "folder-open"),
            ("Draw a molecule", "Workspace", "pencil"), ("Predict a reaction", "Reactions", "flask"),
            ("Plan a synthesis", "Retrosynthesis", "sitemap"), ("Interpret spectra", "Spectroscopy", "line-chart"),
            ("Explore mechanisms", "generate_mechanism", "exchange"), ("Practice questions", "Practice", "book"))]
        progress = []
        for course in ("CHMB41", "CHMB42", "CHMC42"):
            record = self.data["exam"].get("courses", {}).get(course, {})
            n, total = int(record.get("attempted", 0)), int(record.get("total", 0))
            label = f"{n} of {total} attempted · {int(record.get('correct', 0))} correct" if total else "Start practice"
            practice = self.button(course, "book")
            practice.tooltip = f"Open {course} exams"
            practice.on_click(lambda _, c=course: self.shared["open_practice"](c))
            progress.append(self.line(practice,
                                      w.HTML(f'<progress value="{n}" max="{total or 1}"></progress> {label}')))
        cards = []
        for s in reversed(self.data["structures"][-4:]):
            recall = self.button("Open drawing", "pencil")
            recall.on_click(lambda _, s=s: self.shared["send_to"](s, "Workspace"))
            cards.append(w.VBox([w.HTML(_preview(s, 160)), recall], layout=w.Layout(width="185px")))
        return w.VBox([heading("What would you like to do?"), self.line(*actions),
                       heading("Exam progress"), *progress, *favorites,
                       heading("Saved structures"), self.line(*cards) if cards else
                       w.HTML("Choose Save structure in Draw &amp; name to build your library."),
                       heading("Recently opened"), links("history", "Your recent tools will appear here.")])


def _preview(smiles, width=230, *, drawing=None):
    from rdkit import Chem
    from rdkit.Chem import Draw
    from .naming import structure_name

    try:
        info = structure_name(smiles, online=False)
    except ValueError:
        return "Enter a complete SMILES structure."
    image = Draw.MolsToGridImage([drawing if drawing is not None else Chem.MolFromSmiles(info["smiles"])], molsPerRow=1,
                                 subImgSize=(width, 125), useSVG=True)
    svg = getattr(image, "data", image)
    return (svg[svg.index("<svg"):] + "<br><b>" + escape(info["name"] or info["smiles"]) +
            "</b><br>" + escape(info["formula"]) + f" · {info['molar_mass']:.2f} g/mol")
