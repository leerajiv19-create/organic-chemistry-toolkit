"""Build the package PDF from the installed API, examples, and template registry."""

import ast
import inspect
import io
from collections import defaultdict
from pathlib import Path
from xml.sax.saxutils import escape

from matplotlib import get_data_path
from pypdf import PdfReader
from rdkit.Chem import Draw
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (
    SimpleDocTemplate,
    PageBreak,
    Paragraph,
    Preformatted,
    KeepTogether,
    Image,
)

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit.reactions import _RETRO_TEMPLATES


version = octk.__version__
root = Path(__file__).resolve().parents[1]
path = root / f"Organic_Chemistry_Toolkit_V{version}_Guide.pdf"
fonts = Path(get_data_path()) / "fonts" / "ttf"
for key, file in [("Body", "DejaVuSans"), ("Strong", "DejaVuSans-Bold"), ("Code", "DejaVuSansMono")]:
    pdfmetrics.registerFont(TTFont(key, str(fonts / (file + ".ttf"))))
navy = "#153249"
green = "#076961"


def style(font, size, color=navy, **kwargs):
    return ParagraphStyle(
        font,
        fontName=font,
        fontSize=size,
        leading=size * 1.42,
        textColor=HexColor(color),
        spaceAfter=7,
        **kwargs,
    )


title = style("Strong", 22, green)
heading = style("Strong", 12, green, keepWithNext=True, spaceBefore=9)
body = style("Body", 10)
small = style("Body", 8.8)
code = style(
    "Code", 8.2, green, backColor=HexColor("#edf7f5"), borderPadding=5, leftIndent=6, spaceBefore=4
)
story = []


def frame(canvas, doc):
    canvas.saveState()
    canvas.setFillColor(HexColor(green))
    canvas.rect(0, A4[1] - 7, A4[0], 7, fill=1, stroke=0)
    canvas.setFont("Strong", 9)
    canvas.drawString(46, 804, f"ORGANIC CHEMISTRY TOOLKIT     /     {version}")
    canvas.drawRightString(549, 804, "PYTHON   +   JUPYTER")
    canvas.drawString(46, 35, "USER GUIDE     /     " + str(doc.page))
    canvas.drawRightString(549, 35, "Contents")
    canvas.linkAbsolute("", "contents", (472, 28, 552, 49), thickness=0)
    canvas.restoreState()


class Section(Paragraph):
    def __init__(self, label, key):
        super().__init__(escape(label), title)
        self.key = key
        self.label = label

    def draw(self):
        self.canv.bookmarkPage(self.key)
        self.canv.addOutlineEntry(self.label, self.key)
        super().draw()


links = []


def section(label):
    key = f"section{len(links)}"
    links.append(Paragraph(f'<link href="#{key}" color="{green}">{escape(label)}</link>', small))
    story.extend([PageBreak(), Section(label, key)])


def text(value):
    story.append(Paragraph(escape(value), body))


def sub(value):
    story.append(Paragraph(escape(value), heading))


def snippet(value):
    return Preformatted(value, code)


class Qualify(ast.NodeTransformer):
    """Make the bare dashboard examples usable with just the octk alias."""

    def visit_Name(self, node):
        if node.id in octk.__all__:
            return ast.Attribute(ast.Name("octk", ast.Load()), node.id, ast.Load())
        return node


def example(source):
    program = ast.unparse(Qualify().visit(ast.parse(source)))
    if "display(" in program:
        program = "from IPython.display import display\n" + program
    compile(program, "guide", "exec")
    return program


def entry(label, description, program=None):
    parts = [Paragraph(escape(label), heading), Paragraph(escape(description), small)]
    if program:
        longest = max(map(len, program.splitlines()))
        parts.append(
            Preformatted(
                program,
                style(
                    "Code",
                    min(8.4, 782 / longest),
                    green,
                    backColor=HexColor("#edf7f5"),
                    borderPadding=4,
                    leftIndent=5,
                    spaceBefore=3,
                ),
            )
        )
    story.append(KeepTogether(parts))


tools = octk.tool_index(examples=True)
story.append(Section("Organic Chemistry Toolkit", "contents"))
text(
    f"Version {version}  •  {len(tools)} functions  •  {len(octk.reaction_registry)} forward templates  •  {len(_RETRO_TEMPLATES)} disconnections"
)
text(
    "Choose a chapter below or use the PDF bookmarks. Search for a function or reagent by name. Click Contents in the footer to return here."
)
toc_position = len(story)
section("Install and run")
text(
    "Use Python 3.11 or later on Windows, macOS or Linux. Run the command below in a terminal to install the published dashboard edition. On macOS or Linux, use python3 if needed."
)
story.append(snippet('python -m pip install --upgrade "organic-chemistry-toolkit[dashboard]"'))
text(
    'In Jupyter, use %pip instead of python -m pip. Restart the kernel after installation. For an unpublished checkout, run python -m pip install ".[dashboard]" from the folder containing pyproject.toml.'
)
sub("One import in any notebook")
story.append(
    snippet(
        'import organic_chemistry_toolkit as octk\nprint(octk.__version__)\noctk.dashboard("CHMC42")'
    )
)
text(
    "Select Course topic, Function and Run tool. The Index tab searches all functions. Restore example resets the inputs. Export HTML saves a static copy of the latest output. The dashboard needs a widget-capable frontend."
)
sub("A regular Python script")
story.append(
    snippet(
        'import organic_chemistry_toolkit as octk\nr = octk.reaction_outcomes("CC=C", "alkene hydrogenation")\nprint(r["outcomes"])\nprint(octk.tool_index("nmr", examples=True))'
    )
)
text(
    "An outcome is a tuple. Products in the same tuple form together. Different tuples represent alternatives. In a script, print returned values explicitly. Use show=False when available for non-graphical use."
)
sub("Which edition?")
text(
    "The base package includes RDKit, calculations, reaction searches and PubChem lookups. [dashboard] adds widgets, notebook export and 3D display. [quantum] adds PySCF and 3D display. [all] includes both sets. PySCF requires a compatible platform."
)
text(
    "SMILES work offline. Names and numeric CIDs require PubChem. Check structures before interpreting a result. Atom numbering starts at zero; reaction steps start at one. In Python use raw strings for backslashes in stereo SMILES."
)
section("Compare conditions")
text(
    "In Jupyter, open octk.dashboard('predict_reaction'). Select a reagent to load its sample inputs, then edit the structure and conditions. The model compares individual transformations. It does not simulate a whole reaction flask."
)
story.append(
    snippet(
        'for base in ["KOtBu", "NaOEt"]:\n    r = octk.predict_reaction("CC(Br)CC", base, temperature=80)\n    print(base, r["favored"], r["notes"])\n    print(r["candidates"][["rank", "mechanism", "products"]])'
    )
)
pics = Draw.MolsToGridImage(
    [octk.molecule(s) for s in ("CC(Br)CC", "C=CCC", "CC=CC")],
    legends=["2-bromobutane", "KOtBu: 1-butene", "NaOEt, heated: 2-butene"],
    molsPerRow=3,
    subImgSize=(370, 255),
    returnPNG=True,
)
story.append(Image(io.BytesIO(pics), width=480, height=110))
text(
    "Bulky tert-butoxide more easily reaches the terminal beta H. The heated ethoxide model favors elimination and then the more substituted double bond. Neither result assigns E/Z. Remove temperature and compare: for a secondary halide, ethoxide can also substitute, so neither pathway is universally favored."
)
sub("Read the evidence")
text(
    "Inspect reasoning, notes and candidates. Each row gives products, formula, pathway, template, selectivity and bond edits. A single template match often stays unranked. A tied group can contain enantiomers: inspect favored_groups rather than picking the first drawing. Incomplete means some matches could not be evaluated. No prediction is not evidence of no reaction."
)
text(
    "For secondary halides the teaching model uses 60 °C as a heating flag, not a measured transition. It recognizes selected polar aprotic solvents and cool aqueous hydroxide. Water can change halogen addition to halohydrin formation. Enter the reaction solvent, not the workup. Unrecognized solvent text does not adjust the model."
)
sub("Named template versus reagent")
text(
    "reaction_outcomes and explain_product use exact template names. For dehydrohalogenation only, bulky_base=True reverses the substitution preference. Use predict_reaction for competing pathways and sampled trans-diaxial geometry. The general route planner does not infer the base from solvent or temperature."
)
section("Stereochemistry and verification")
sub("Track a center through several steps")
story.append(
    snippet(
        'steps = ["halide to alcohol", "alcohol tosylation", "sulfonate to bromide"]\nt = octk.stereochemical_pathway("C[C@H](Br)CC", steps)\nprint(t[["identity", "before", "after", "event"]])'
    )
)
text(
    "Expect inversion, retention, inversion. The identity column follows the same carbon as product numbering changes. Compare with halide to nitrile on C[C@@H](Br)CO: spatial inversion can leave the CIP label unchanged. A question mark means unspecified. If multiple products are possible, use select={1: 'CC=CC'} for the first step of a matching elimination."
)
sub("Which alkene geometry?")
story.append(
    snippet(
        'ylide = "C[CH-][P+](c1ccccc1)(c1ccccc1)c1ccccc1"\nr = octk.predict_reaction("CC=O", "Wittig", second=ylide)\nprint(r["candidates"][["rank", "stereo"]])'
    )
)
text(
    "A simple unstabilized alkyl ylide often favors Z. Carbonyl- or nitrile-stabilized examples often favor E. The predictor gives both alternatives under this limited model, leaving unsupported cases unresolved. The underlying template remains connectivity-only."
)
sub("Formula or SMILES?")
story.append(
    snippet(
        'octk.formula_analysis("C6H12O6")\noctk.degrees_of_unsaturation("C8H8O2")\noctk.verify_smiles("CCO", formula="C2H6O", mw=46.07)'
    )
)
text(
    "A formula lists elements. A SMILES string encodes a structure. The unsaturation count constrains rings and pi bonds; it cannot identify a unique structure. A passed SMILES check confirms only the constraints supplied."
)
sub("Combustion and balance")
story.append(
    snippet(
        'octk.combustion_analysis(0.46069, 0.8802, 0.54045, 46.07)\noctk.balance_reaction(["CCO", "O=O"], ["O=C=O", "O"])'
    )
)
text(
    "Masses are sample, carbon dioxide and water in grams; molar mass is optional in g/mol. The C/H/O model infers oxygen by difference. The example gives C2H6O. Balancing ethanol combustion gives 1:3:2:3. Supply every species; many reaction templates omit workup reagents or byproducts."
)
section("Routes, spectra and CHMC42")
sub("Build a reaction map")
story.append(
    snippet(
        'rx = ["primary alcohol to aldehyde", "aldehyde to carboxylic acid"]\nG = octk.reaction_network("CCO", depth=2, reactions=rx, show=False)\npath = octk.find_synthesis(G, "CCO", "CC(=O)O", show=False)\nprint(octk.synthesis_route_table(G, path))'
    )
)
text(
    "rx is a list of template names. G is the network of structures and transformations. path is an ordered list of structures. A route is a proposal. Check the actual reagents, functional-group compatibility and configurations before interpreting it. A search limit can hide other routes."
)
sub("Use the course tools")
text(
    "Run octk.course_map() to connect each learning outcome to a tool. Compare route proposals in Retro. For electronic and steric competition, try Predict, protection_review and radical_sites. Compare chair_reduction with trans_diaxial. Use carbonyl_faces and acyclic_addition to compare faces rather than assume a universal major isomer."
)
text(
    "For orbital symmetry compare thermal and photochemical pericyclic_rules. For a bridged cycloaddition try diels_alder with cyclopentadiene and maleic anhydride. Inspect metal_cycle and mechanism_arrows for electron bookkeeping. The Practice tab gives scored CHMC42 questions."
)
sub("Check experimental evidence")
text(
    "Start with the molecular formula and unsaturation. Compare diagnostic IR bands, carbon environments, proton integration and splitting, and mass evidence. spectral_consistency tests a proposed structure; overlapping ranges do not prove an assignment. Correct GC areas for detector response. A melting range alone cannot establish a purity percentage."
)
sub("Checks and troubleshooting")
text(
    "course_checks() tests original revision cases. Dashboard → Synthesis → Validation includes the Chemistry Online exercises. These tests do not grade written reasoning. Check kernel and version if a tool is missing. For notebook export, save the starter after running the tagged cell and supply its path. Online examples need network access. The following examples assume import organic_chemistry_toolkit as octk."
)

groups = defaultdict(list)
for row in tools.itertuples():
    groups[row.category].append(row)
for category, rows in sorted(groups.items()):
    section(category + "  /  functions")
    for r in sorted(rows, key=lambda x: x.function):
        func = getattr(octk, r.function)
        entry(
            r.function + str(inspect.signature(func)),
            " ".join(inspect.getdoc(func).split()),
            example(r.example),
        )
section("Reagent directory")
for r in octk.reagent_reference().itertuples():
    entry(r.reagent + "  /  " + r.role, f"{r.reasoning} {r.limits}  Templates: {r.templates}")
section("Forward templates")
for name, info in sorted(octk.reaction_registry.items(), key=lambda x: x[0].casefold()):
    entry(
        name,
        "  •  ".join(
            str(v)
            for v in [
                f"{info['reactants']} input(s)",
                info["conditions"],
                info["stereochemistry"],
                info["selectivity"],
            ]
            if v
        ),
    )
section("Reverse disconnections")
for label, _, rx, category in _RETRO_TEMPLATES:
    entry(label, f"{category}  •  Forward check: {rx}")
story[toc_position:toc_position] = links
doc = SimpleDocTemplate(
    str(path),
    pagesize=A4,
    topMargin=58,
    bottomMargin=59,
    leftMargin=46,
    rightMargin=46,
    title=f"Organic Chemistry Toolkit {version}",
    author="Organic Chemistry Toolkit",
)
doc.build(story, onFirstPage=frame, onLaterPages=frame)
reader = PdfReader(path)
pages = [p.extract_text() for p in reader.pages]
content = "".join("".join(pages).split())
assert all(name + "(" in content for name in tools.function)
assert len(reader.outline) == len(links) + 1
print(path.name, len(pages), "pages;", len(tools), "functions;", len(links), "links")
