from pathlib import Path
from .core import _require_module


def export_selected_cells(filename, cells=None, output="selected.html", *, tags=None):
    """Export saved code-cell outputs as HTML, selected by execution number or tag.

    Run the desired cells and save the notebook first. Uses notebook order.
    Returns the path of the exported HTML file.
    """
    from collections import Counter

    nbformat = _require_module("nbformat", "%pip install nbformat nbconvert")
    nbconvert = _require_module("nbconvert", "%pip install nbformat nbconvert")
    HTMLExporter = nbconvert.HTMLExporter

    if (cells is None) == (tags is None):
        raise ValueError("Choose either cells=[execution numbers] or tags=[cell tags].")

    source, destination = Path(filename), Path(output)
    if source.resolve() == destination.resolve():
        raise ValueError("Choose an HTML output path different from the notebook path.")
    if not source.is_file():
        raise FileNotFoundError(f"Notebook not found: {source}. Check its saved filename.")

    notebook = nbformat.read(source, as_version=4)
    code_cells = [cell for cell in notebook.cells if cell.cell_type == "code"]

    if cells is not None:
        wanted = [cells] if type(cells) is int else list(cells)
        if not wanted or any(type(i) is not int or i <= 0 for i in wanted):
            raise ValueError("Give positive execution numbers, e.g. cells=[5, 6].")
        counts = Counter(cell.execution_count for cell in code_cells)
        missing = sorted(set(wanted) - counts.keys())
        duplicate = sorted(i for i in set(wanted) if counts[i] > 1)
        if missing:
            raise ValueError(
                f"Execution numbers not found: {missing}. Run the cells and save "
                "the notebook, then use the numbers currently shown in Jupyter."
            )
        if duplicate:
            raise ValueError(
                f"Execution numbers are ambiguous: {duplicate}. Use tags or "
                "restart the kernel, clear outputs, rerun and save."
            )
        selected = [cell for cell in code_cells if cell.execution_count in wanted]
    else:
        wanted = [tags] if isinstance(tags, str) else list(tags)
        if not wanted or any(not isinstance(tag, str) or not tag.strip() for tag in wanted):
            raise ValueError("Give one or more nonempty cell tags.")
        wanted = set(wanted)
        known = {tag for cell in code_cells for tag in cell.metadata.get("tags", [])}
        if wanted - known:
            raise ValueError(f"Code-cell tags not found: {sorted(wanted - known)}")
        selected = [cell for cell in code_cells if wanted.intersection(cell.metadata.get("tags", []))]

    if any(not cell.outputs for cell in selected):
        raise ValueError("A selected cell has no saved output. Run it and save the notebook first.")

    notebook.cells = selected
    exporter = HTMLExporter(exclude_input=True, exclude_input_prompt=True, exclude_output_prompt=True)
    html, _ = exporter.from_notebook_node(notebook)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(html, encoding="utf-8")
    print(f"Exported {len(selected)} cell(s) to {destination}")
    return destination
