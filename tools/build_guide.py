"""Build the package PDF from the installed API, examples, and template registry."""

import ast
import argparse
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


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--preview", action="store_true", help="Write a separate unreleased guide")
preview = parser.parse_args().preview
version = "1.6.0-preview" if preview else octk.__version__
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
if preview:
    text("Development preview. For the new search controls use the editable checkout and the Organic Chemistry Synthesis kernel. Restart your kernel after changes. The published version does not yet include these controls.")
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
section("Dashboard: plan a route")
text("Four buttons stay above the tabs: Plan routes, Predict reaction, Generate mechanism and Solve spectra. Click a button, edit its Index form, then press Run tool. To return to the original inputs use Restore example. If an old dashboard is still on screen, restart the kernel and run the import and dashboard cells again.")
sub("Guided exercise: make ethyl acetate")
text("1. Open Retro. Change Reverse search to Compare routes. Select Ester from two branches and click Load route example. The stock box uses semicolons: CCBr; CC#N. Only from stock is now on.")
text("2. Click Compare routes. Expand the first route. Each row of drawings has the required input or inputs on the left and the product on the right. Each numbered step includes a reaction and conditions.")
pics = Draw.MolsToGridImage(
    [octk.molecule(s) for s in ("CC(=O)O", "CCO", "CCOC(C)=O")],
    legends=["Input: acetic acid", "Input: ethanol", "Product: ethyl acetate"],
    molsPerRow=3, subImgSize=(370,255),returnPNG=True)
story.append(Image(io.BytesIO(pics), width=480, height=110))
text("3. Find the route with halide to alcohol, nitrile hydrolysis and esterification. The ester disconnection divides the target at the acyl carbon–oxygen bond. Bromoethane supplies ethanol and acetonitrile supplies acetic acid. Other routes may use a single starting material and reserve part of an intermediate for the last step.")
text("4. Reduce Total steps to 2 and rerun. The two preparations plus the coupling require three steps. Turn off Only from stock to see which additional materials could shorten the route. Export HTML saves the last result.")
sub("Run the same exercise in Python")
story.append(snippet('plan = octk.plan_retrosynthesis("CCOC(C)=O", ["CCBr", "CC#N"],\\n                               max_steps=3, stock_only=True)\\nprint(plan["status"], plan["routes"])\\nprint(plan["steps"][["inputs", "reaction", "product", "check"]])'.replace("\\n", "\n")))
text("In the Plan routes form use a quoted list like ['CCBr', 'CC#N']. For suggestions without inventory, use [] and leave stock_only unchecked. The stock list covers molecular building blocks, not reagent availability, quantities or workup materials.")
section("Draw and name a molecule")
text("Click Draw & name. The local kernel starts the installed Ketcher editor automatically. No extra terminal is needed. Draw a molecule and click Use drawing. Check the preview under Active SMILES, then click Name structure. Without the editor, paste a SMILES directly into that field. Try CC(C)O to see propan-2-ol, also called isopropanol.")
story.append(snippet("""import organic_chemistry_toolkit as octk
octk.dashboard("Workspace")"""))
sub("Does the name include the configuration?")
story.append(snippet("""for s in ["CC[C@H](C)O", "CC[C@@H](C)O", "CCC(C)O"]:
    print(s, octk.structure_name(s)["name"])"""))
text("The first two drawings give (2S)-butan-2-ol and (2R)-butan-2-ol. The last has no configuration specified. The @ sign describes the order of neighbours in SMILES, not a universal R or S label.")
text("The offline library matches selected structures. For more coverage, choose Try PubChem if unknown and click Name structure again. This sends an InChIKey for lookup. A name is accepted only for a matching isomeric structure. If none matches, use the formula and preview to check the input. A new molecule may have no database name.")
sub("Use the same drawing in a problem")
text("Save structure keeps the molecule in this dashboard. Recall brings it back. Download a Molfile for later use. To plan a route, send your first molecule to Synthesis / Starting material. Return to Draw & name, draw the product, click Use drawing and send it to Synthesis / Target. For puzzle questions, position 1 is the starting material. Check the destination before running the calculation.")
section("Solve a synthesis puzzle")
text("Click Solve puzzle, then Run tool. The example starts from bromoethane and ends at propanoic acid. Count the carbons: two become three. Which first reagent supplies the extra carbon? A question mark hides the first reagent and the intermediate.")
story.append(snippet("""p = octk.solve_synthesis_puzzle(
    ["CCBr", "?", "CCC(=O)O"], ["?", "nitrile hydrolysis"],
    choices=["NaCN", "NaOH"])
print(p["status"], p["answers"])
print(p["steps"][["step", "reagent", "product", "reason"]])"""))
text("Cyanide substitution gives propanenitrile, CCC#N. Hydrolysis converts the nitrile carbon into the acid carbon. Hydroxide substitution gives ethanol and cannot complete the second arrow. Remove NaCN from choices and run again to see where the chain stops.")
sub("Can more than one answer fit?")
story.append(snippet("""p = octk.solve_synthesis_puzzle(["CC=O", "CCO"], ["?"],
    choices=["NaBH4", "LiAlH4"])
print(p["answers"])"""))
text("Both reagents fit. One match means only one answer survived the supplied clues and model. An incomplete search cannot establish uniqueness. Use [] for choices to try all compatible reagent profiles. To test an unknown start, use ? in the first slot and give a list of candidate starts. For a formula clue use formula:C2H4O. For a coupling, give one partner per arrow, using None for arrows without partners.")
section("Carbon skeletons and search")
sub("Which carbons come from which starting material?")
text("In Retrosynthesis choose Compare routes, select Trace a carbon bond and load the example. Switch to Skeletons and cuts and click Analyse cuts. The target CC(O)CC has four connected carbons. Each of CC=O and CCBr has two. Carbon graphs remove heteroatoms and ignore bond orders. Identical carbon graphs are clues, not identical molecules.")
text("The cuts table prioritizes exact checks and precursor sets close to stock. The cuts column uses zero-based atom indices in forward_product. Switch back to Compare routes and run. The first step can convert the halide to a carbon nucleophile. The next joins the two fragments. Blue and orange show local carbon sources; grey means supplied by the template.")
story.append(snippet('plan = octk.plan_retrosynthesis("CC(O)CC", ["CC=O", "CCBr"],\\n    max_steps=2, carbon_stock=True, show=False)\\nprint(plan["disconnections"].head())\\nprint(plan["steps"][["reaction", "new_cc_bonds", "route_origins"]])'.replace("\\n", "\n")))
text("Trace all target carbon to stock requires every final carbon to have a trace back to a listed starting material. In route_origins, starting material entries give the input SMILES and atom index. Temporary masks can add carbons if they are removed. Missing or ambiguous mappings can exclude proposals. Structural matching alone would allow CCBr to make CCC#N with cyanide; tracing excludes the added carbon.")
sub("Meet in the middle")
text("Load Meet at a primary alcohol. Forward ester hydrolysis gives a primary alcohol. Working backwards from the aldehyde calls for the same alcohol. The planner can join those exact structures and replay the two steps. Set Forward levels to 0 to disable the stock search. Levels 1 and 2 use selected reactions and at most 24 expansions or one quarter of the node budget, whichever is smaller.")
story.append(snippet('r = octk.plan_retrosynthesis("CCC=O", ["CCCOC(C)=O"], max_steps=2,\\n    search="astar", forward_depth=1, stock_only=True, show=False)\\nprint(r["status"], r["meetings"], r["limited"])'.replace("\\n", "\n")))
text("Guided prioritizes carbon graphs near stock. Astar orders partial routes by penalty plus the number of distinct unsolved structures. Breadth explores by steps used. Set 1 to 20 steps and at most 500 expansions. Each branch counts; shared preparations count once. A limited run may have missed routes. A match is a structural proposal, not an experimental guarantee.")
section("Stereochemistry in reverse search")
text("Keep Require exact stereo on. In a concerted Diels-Alder addition, substituents that were on opposite faces of the dienophile remain trans in the ring. When both centres are specified, the reverse search tries both alkene geometries and checks them by forward reaction.")
story.append(snippet("""stock = ["C=CC=C", "C/C=C/C"]
r = octk.plan_retrosynthesis("C[C@H]1CC=CC[C@@H]1C", stock,
    max_steps=1, forward_depth=0, stock_only=True, show=False)
print(r["steps"][["inputs", "check", "forward_product"]])"""))
text("Try changing the target to CC1CC=CCC1C. The question now leaves the product geometry open. For this case select Allow extra final stereo and use one forward level. The model can show a more specific product but must preserve every configuration that you supplied. The extra detail is permitted only at the final arrow.")
story.append(snippet("""r = octk.plan_retrosynthesis("CC1CC=CCC1C", stock, max_steps=1,
    allow_target_variants=True, stock_only=True, show=False)
print(r["status"])
print(r["steps"][["product", "forward_product", "stereo_scope"]])"""))
text("A target variant is a candidate rather than an exact hit. Inspect forward_product and the other outcomes; the drawing does not establish a preferred enantiomer. Turning off Require exact stereo is a broader review mode that also admits unresolved configurations.")
sub("Check both alkene partners")
text("Load Recover both alkene partners. The two ends of a diene become ring centres. When both are specified, the planner tries combinations of diene geometries together with the dienophile. The first inventory below matches; changing one double bond in the diene removes that match.")
story.append(snippet(r'''target = "C[C@@H]1[C@@H](C)[C@@H](C)C=C[C@H]1C"
for diene in ("C/C=C/C=C/C", r"C/C=C/C=C\C"):
    r = octk.plan_retrosynthesis(target, [diene, "C/C=C/C"],
        max_steps=1, forward_depth=0, stock_only=True, show=False)
    print(diene, r["status"])'''))
text("A relative configuration may fit several dienes. Check access to the s-cis conformation. If a cut restores an aromatic ring, the ordinary alkene model cannot justify that forward reaction.")
section("Double-bond position and geometry")
text("In Compare routes, load Move a terminal double bond. The model moves the double bond of pent-1-ene one position along the chain. It lists both E and Z pent-2-ene without choosing a major product. A matching route can involve a mixture or further migration.")
story.append(snippet('''shift = octk.reaction_outcomes("C=CCCC", "terminal alkene isomerization")
print(shift["outcomes"])
print(shift["major_outcomes"])'''))
text("Now try Predict reaction with 2-bromobutane, sodium ethoxide and heat. The model favors an internal double bond. That is a preference for its position. The geometry_options column illustrates E and Z without selecting either. These drawings are not used as exact products in later steps.")
story.append(snippet('''r = octk.predict_reaction("CC(Br)CC", "NaOEt", temperature=80)
print(r["candidates"][["rank", "products", "geometry_options"]])'''))
sub("Compare local AI suggestions with your inventory")
text("In Compare routes, enable Use local AI suggestions. The optional AiZynthFinder worker proposes routes using ZINC. The toolkit tries to reproduce each step from its actual inputs. Only exact matches can enter the search. Your inventory stays separate. If the worker is unavailable, read notes and use the toolkit routes.")
story.append(snippet("""r = octk.plan_retrosynthesis("CC(=O)Oc1ccccc1C(=O)O",
    ["O=C(O)c1ccccc1O", "CC(=O)OC(C)=O"], max_steps=1,
    carbon_stock=True, ai_assist=True, show=False)
print(r["ai_review"])
print(r["routes"])"""))
text("AI route numbers and toolkit route numbers are separate. For aspirin, tracing all final carbons checks whether the acetyl group came from the anhydride in stock. Read comparison for the first difference from route 1 and review for competing products. AI agreement does not improve the ranking or establish a yield.")
sub("Explore a new reaction")
story.append(snippet('print(octk.reagent_reference("MnO2"))\\nprint(octk.predict_reaction("OCCC=CCO", "MnO2")["candidates"])\\nprint(octk.reaction_outcomes("CC(=O)CCC(C)=O", "Paal-Knorr furan"))'.replace("\\n", "\n")))
section("Compare and question a route")
sub("Which route comes first?")
text("Select Compare ester routes, load the example and run it. Compare direct esterification with Baeyer–Villiger oxidation. Both match the target, but the oxidation has competing migrations. A match does not establish that the target dominates.")
text("The routes table counts unresolved steps first, then missing starting materials when inventory is supplied. The next comparison is penalty: one point per step, four more per minor step and one more per step with alternatives. Lower is better. Fewer cautions break otherwise equal ties. Read the notes about deactivated rings, alkene geometry and cycloaddition partners. These are prompts to check the chemistry, not measurements of yield.")
sub("Can you trust the configuration?")
text("Load Check E/Z geometry. The E alkene matches the dissolving-metal model, whereas Lindlar reduction predicts Z. In the steps table, product is required and forward_product is generated. Require exact stereo rejects unresolved matches by default. Even exact_match can be one stereoisomer in a mixture.")
text("To see a limitation, enter C[C@H](O)CC with stock CCC(C)=O, one step and Only from stock. A ketone reduction alone cannot establish the requested enantiomer. Disable Require exact stereo to inspect the proposal. An unresolved intermediate makes later steps conditional on obtaining that configuration.")
sub("Why spend steps on protection?")
text("Load Protect an alcohol. The free OH would quench a Grignard reagent. Look for TBS protection, carbonyl addition and TBS removal. Load Protect an aldehyde to see a cyclic acetal mask the competing aldehyde before ketone reduction. The model checks that the final structure is restored. Verify selective masking, stability and deprotection conditions independently.")
sub("If you see no route")
text("Start by clearing Only from stock and inspecting missing materials. Check stereochemical markers in the target and stock. Total steps covers all branches. Node limit restricts expanded structures; a second limit allows twenty times that many route combinations. If limited is true, raise the node limit. Routes to show controls only the display.")
text("The planner uses a finite library of reverse templates. No result does not imply an impossible synthesis. For more detail use One step to inspect rejected options or Precursor tree to browse branches. Use Predict reaction to examine reagent-dependent alternatives.")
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
    "reaction_outcomes and explain_product use exact template names. For halide and sulfonate elimination, bulky_base=True reverses the substitution preference. Use predict_reaction for competing pathways and sampled trans-diaxial geometry. The general route planner does not infer the base from solvent or temperature."
)
section("Which reagent changes the outcome?")
sub("Compare an acid chloride with two carbon donors")
text(
    "Open Predict reaction and choose the reagent before editing the substrate and second partner. Each choice loads an example. Use CCC(=O)Cl as the substrate for both runs. The cuprate is written as an anion without its spectator lithium ion."
)
story.append(
    snippet(
        'for name, partner in [("Gilman", "C[Cu-]C"), ("Grignard", "C[Mg]Br")]:\n    r = octk.predict_reaction("CCC(=O)Cl", name, second=partner)\n    print(name, r["candidates"][["mechanism", "products"]])'
    )
)
text(
    "The Gilman reagent transfers one methyl group. The ketone remains. The Grignard profile assumes excess reagent: another methyl group adds to the ketone, so workup yields a tertiary alcohol. Look inside changes for the intermediate and both steps. Atom indices restart at the intermediate. Esters and acyclic anhydrides can also undergo two additions."
)
text(
    "Try CCC#N with the Grignard partner instead. A ketone is released only on hydrolysis, after quenching the reagent. Enter the reaction solvent, not the workup. A free OH or NH can consume the reagent."
)
sub("Count the hydrogens before predicting a radical substitution")
story.append(
    snippet(
        'for name in ("Br2/hv", "Cl2/hv"):\n    print(name, octk.predict_reaction("CC(C)C", name)["favored"])'
    )
)
text(
    "There are nine equivalent primary hydrogens but only one tertiary hydrogen. Bromination strongly favors the tertiary site. In the less selective chlorination model the primary sites win together. These illustrative rates are for simple alkanes only. Use radical_sites to inspect the weights."
)
sub("Check geometry and trace electron flow")
text(
    "Epoxide hydrolysis opens the ring by backside attack. The attacked center inverts. A defined cis halohydrin on a five- or six-membered ring cannot close by the modeled backside pathway. An unspecified SMILES gives less evidence: leave out stereochemical conclusions until the faces are known."
)
story.append(
    snippet(
        'r = octk.generate_mechanism("CC=NC", "H3O+", show=False)\nprint(r["steps"][["action", "verified"]])'
    )
)
text(
    "Follow imine protonation, addition of water, proton transfers and release of the amine. The last step regenerates hydronium. The products are shown after neutral workup. Try CN(C)C=C to start with an enamine instead."
)
section("Follow arrows and solve a spectrum")
sub("Read a mechanism one path at a time")
story.append(
    snippet(
        'flow = octk.generate_mechanism("CC(Br)CC", "NaOEt", temperature=80)\nprint(flow["steps"][["path", "step", "action", "after"]])'
    )
)
text(
    "Start with the favored E2 path. Three arrows act together: ethoxide takes a beta hydrogen, its C–H pair forms a double bond, and the C–Br pair leaves with bromide. Another beta site gives another alkene. A separate SN2 path shows attack at carbon instead. The drawing is schematic; it does not establish an anti conformation."
)
text(
    "Try CC(C)(C)Br with H2O to follow a carbocation into competing SN1 and E1 paths. Other choices: NaOH, NaOMe, KOtBu, NaN3, NaCN, NaSH, NaOAc, or HBr and H2O/H+ for alkenes. The generator omits spectator counterions."
)
if hasattr(octk, "solve_synthesis_puzzle"):
    text("CHMB41: try CC(Br)C(C)C with EtOH in Generate mechanism. Compare direct capture, a 1,2 hydride shift and elimination. For a ring closure use OCCCC=C with Br2. Partial means some alternatives have no arrow replay. NaSMe and NaSPh illustrate backside attack.")
    text("Try O=C1CCC1 with NaBH4 in Generate mechanism. Read the hydride transfer first, then protonation at workup. NaBH4 and LiAlH4 arrows cover aldehydes and ketones only. In Predict reaction try CCC#CC with HBr: one addition can give two positions, without a reliable E/Z ranking.")
    text("Use Predict reaction for NaOCl/AcOH oxidation or Hg(OAc)2/MeOH/NaBH4 ether formation. Compare C=CC=C with HBr and HBr (thermodynamic). The latter assumes equilibrium and compares residual double bond substitution. It does not estimate ratios.")
text(
    "Each transfer lists source and destination. An integer is an atom; a pair is a bond. Drawing numbers start at zero; mapped_before uses that number plus one for SMILES atom maps. Verified means electron moves conserve atoms, charge and electron count and reproduce the proposed organic product. Even an implausible intermediate can pass bookkeeping."
)
sub("Compare two esters")
story.append(
    snippet(
        'h = [(1.25, "triplet", 3), (2.05, "singlet", 3), (4.12, "quartet", 2)]\nfit = octk.solve_spectra("C4H8O2", h, [14, 21, 60, 171], [1740], show=True)\nprint(fit["leaders"], fit["status"])\nprint(fit["assignments"])'
    )
)
text(
    "Use ppm for both NMR lists, actual proton counts for integrations, and cm⁻¹ for IR. Use '?' for unknown splitting. The triplet and quartet suggest an ethyl group. The downfield quartet puts its CH₂ next to oxygen; the singlet fits an acetyl methyl. Ethyl acetate scores better than methyl propanoate, which would have an oxygen-bound methyl singlet."
)
text(
    "Only include complete NMR lists. Matching uses each peak once and penalizes missing signals, extra signals, out-of-range shifts, integration and splitting differences. Lower is better. Check all leaders even if top limits the displayed table. Overlap or exchange may hide real signals. An IR match is supporting evidence, not a unique assignment."
)
text(
    "Automatic enumeration covers acyclic C/H/O structures with up to seven heavy atoms, two oxygens and zero or one double bond. It excludes O–O bonds and does not enumerate stereochemistry. For other structures supply candidates, for example octk.solve_spectra('C3H6', c_nmr=[1], candidates=['C1CC1', 'CC=C'])."
)
if hasattr(octk, "solve_synthesis_puzzle"):
    text("Also try saturated acyclic monoamines (up to six carbons), haloalkanes (up to five carbons and three halogens), or one or two separate benzene rings with up to four extra C/O atoms, at most two O and one extra double bond. Read scope to see which structures were assumed.")
    text("Textbook exercise: clear the proton list, enter C4H6O2, carbon shifts [178, 86, 40, 27] and IR [1770]. Compare the leading lactone with alternatives. At two degrees of unsaturation the search allows up to six C/O atoms, at most two O, and either two double bonds, a triple bond or one ring plus a double bond. Some generated graphs may be unstable. Bicyclics are excluded.")
    text("In Solve spectra clear unused fields. Enter C8H10O and [(7.2,'m',5),(4.15,'exchange',1),(3.7,'t',2),(2.7,'t',2)]. A single 5H multiplet can cover several aromatic sites. Look for 2-phenylethanol. Separately entered peaks stay separate.")
    text("In mass_spec turn on fragments for COCCCC: look for the oxonium ion at nominal m/z 45. These are possible electron-ionization cuts, not intensities. In aromaticity turn on return_details for C1=CC=C1 to see why a planar four-electron ring is antiaromatic. The drawing uses graph flags only.")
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
sub("When should the toolkit withhold an answer?")
text("Compare two aldehydes. The first has an internal triple bond. The second has an acidic terminal alkyne hydrogen that can consume the Grignard reagent. Read the notes before accepting a carbonyl addition.")
story.append(snippet("""for s in ("CC#CCC=O", "C#CCC=O"):
    r = octk.predict_reaction(s, "Grignard", second="CC[Mg]Br")
    print(s, r["status"], r["notes"])"""))
text("No prediction means that the model does not support a product under these assumptions. For example, a keto ester can undergo reduction at multiple sites with LiAlH4. A single-site answer could wrongly suggest the other group survives.")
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
