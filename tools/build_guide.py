"""Build the package PDF from the installed API, examples, and template registry."""

import ast
import argparse
import inspect
import io
import re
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
from organic_chemistry_toolkit._dashboard_fields import _fields
from organic_chemistry_toolkit._parameter_help import _instructions, _parameters
from organic_chemistry_toolkit.reactions import _RETRO_TEMPLATES


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--preview", action="store_true", help="Write a separate unreleased guide")
preview = parser.parse_args().preview
version = octk.__version__ + ("-preview" if preview else "")
if not preview and tuple(map(int, version.split(".")[:2])) < (1, 7):
    raise SystemExit("Install this checkout before building the 1.7.0 guide.")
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


def entry(label, description, program=None, parameters=None):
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
    if parameters is not None:
        notes = [Paragraph(f'<font name="Strong">{escape(key)}</font> ({escape(status)}) — {escape(meaning)}',
                           small) for key, status, meaning in parameters]
        if not notes:
            notes.append(Paragraph("No inputs required.", small))
        # Keep short entries intact, but allow long forms to span pages.
        if len(notes) > 6:
            story.append(KeepTogether(parts + notes[:1]))
            story.extend(notes[1:])
            return
        parts.extend(notes)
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
    text("Development preview. Install the editable checkout and restart your kernel.")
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
    "Select Course topic, Function and Run tool. Export HTML saves figures, tables and the current quiz or route selection. Open the file link. Interactive 3D views need internet and WebGL."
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
section("Android: Termux, Ubuntu and a home-screen shortcut")
# Use the same copyable commands as the Markdown guide.
android = (Path(__file__).resolve().parents[1] / "README.md").read_text(encoding="utf8")
android = android.split("### Android with Termux and Ubuntu\n", 1)[1].split("\n### ", 1)[0]
setup, install, launch, notebook, restart, shortcut = re.findall(
    r"```(?:bash|sh|python)\n(.*?)\n```", android, re.S)
sub("1. In Termux")
text("For a 64-bit ARM phone with several GB free. Install Termux from F-Droid (f-droid.org/packages/com.termux/). This runs Ubuntu inside Android without rooting the phone. Physical phone testing is pending. Run one line at a time. Check that uname -m prints aarch64. If Ubuntu is already installed, log in instead of reinstalling.")
story.append(snippet(setup))
sub("2. In Ubuntu")
text("The Ubuntu prompt normally ends in #. Install here, not in native Termux. Ubuntu 24.04 includes Python 3.12 through apt. The last line should print 3. If pip cannot find RDKit, check dpkg --print-architecture for arm64 and which python for the chemistry environment.")
story.append(snippet(install))
sub("3. Start JupyterLab")
text("Ubuntu uses a simulated root account. Keep the server local and leave Termux running.")
story.append(snippet(launch))
text("Copy the full http://127.0.0.1 address including the private token into the same phone's browser. Try landscape and Desktop site. Choose Notebook, Python 3 (ipykernel). Type this cell and tap Run.")
story.append(snippet(notebook))
story.append(PageBreak())
sub("4. Reopen your Android notebook")
text("Save your notebook. In Termux press Ctrl+C, confirm, then type exit to leave Ubuntu. Next time run the first line in Termux and the remaining lines inside Ubuntu. Open the new token URL and rerun the notebook cells.")
story.append(snippet(restart))
sub("5. Optional: make a Chemistry shortcut")
text("Stop the server and type exit to return to Termux. Paste this entire block once in Termux, outside Ubuntu. It creates a launcher named chemistry. Use a different name if you already have a script with that name.")
story.append(snippet(shortcut))
text("Now type chemistry in Termux instead of repeating step 4. For a home-screen button, install Termux:Widget from F-Droid, using the same source as Termux. Open it once. Long-press a blank area of the Android home screen, choose Widgets, then Termux:Widget. Add it and tap chemistry. Refresh its list if needed.")
text("The shortcut starts JupyterLab. Open the new private token URL in your phone browser. If the server is still running, reopen the browser tab instead. Allow Termux to run in the background if Android stops it. Download important notebooks before clearing app data.")

section("Windows: run and restart JupyterLab in Ubuntu")
text("If importing rdBase fails with 'An Application Control policy has blocked this file', Windows may have blocked rdBase.pyd or an RDKitRDBoost DLL after pip installed it. On Windows 11, Windows Subsystem for Linux (WSL) lets you run Linux RDKit locally with Smart App Control on.")
sub("One-time setup")
text("Open PowerShell as administrator and run:")
story.append(snippet("wsl --install -d Ubuntu"))
text("Restart Windows if prompted. Open Ubuntu from Start. Create a Linux username and password. Nothing appears when you type a password, even when sudo asks for it. Press Enter and repeat the password when prompted.")
text("In Ubuntu, run one line at a time. Check for Python 3.11 or newer. This environment is separate from Windows Python.")
story.append(snippet("""python3 --version
sudo apt update
sudo apt install -y python3-venv
python3 -m venv ~/chemistry
source ~/chemistry/bin/activate
python -m pip install "organic-chemistry-toolkit[dashboard]" jupyterlab
python -c "from rdkit import Chem; print(Chem.MolToSmiles(Chem.MolFromSmiles('CCO')))"
"""))
text("If the last line prints CCO, RDKit loaded. Continue below.")
sub("Start or restart JupyterLab")
text("If you stopped the server or restarted Windows, open Ubuntu from Start or run wsl -d Ubuntu in PowerShell. No reinstall is needed. Run these lines in Ubuntu:")
story.append(snippet("cd ~\nsource ~/chemistry/bin/activate\njupyter lab --no-browser"))
text("Keep Ubuntu open. Paste the new localhost URL, including the private token, into your Windows browser. Open a saved notebook and rerun its cells, or choose Notebook, Python 3 (ipykernel). Run this cell with Shift+Enter:")
story.append(snippet("import organic_chemistry_toolkit as octk\noctk.dashboard()"))
text("Only closed the browser tab? In another Ubuntu terminal, activate the environment and run jupyter server list to find the URL.")
text("Missing notebook? Jupyter starts in the launch folder. cd ~ selects Linux home. For a notebook in your Windows user folder, replace cd ~ with the line below, substituting your Windows folder name. You can also use Upload Files.")
story.append(snippet('cd "/mnt/c/Users/YourName"'))
text("Save with Ctrl+S before stopping the server with Ctrl+C in Ubuntu.")
sub("Draw & name has no canvas")
text("Version 1.11 bundles Ketcher. Install the dashboard extra and restart the kernel. For 1.10.0, upload the toolkit's ketcher.zip from src/organic_chemistry_toolkit in the development checkout beside the notebook. Run once, then restart the kernel and reopen the dashboard.")
story.append(snippet('from pathlib import Path\nfrom zipfile import ZipFile\nwith ZipFile("ketcher.zip") as bundle:\n    bundle.extractall(Path.home() / "ketcher-dev")'))


def dashboard_tour():
    section("Dashboard: start on Home")
    story.append(snippet("import organic_chemistry_toolkit as octk\noctk.dashboard()"))
    story.append(Image(str(root / "examples/dashboard-home.jpg"), width=405, height=250))
    sub("Find your tools")
    text("Open Quantum, select Hückel diagram and click Run. The plot appears inside the results. Click Export HTML to save it. Dashboard plots do not require a separate window or a Matplotlib setup command.")
    text("Click Open a problem or run octk.dashboard('Problems'). Click Open problem and Compare structures for the combined spectra example. The known singly charged ion HRMS: [M+H]+ 89.059706 gives neutral Mass: 88.05243. Use just one of these fields. Check ethyl acetate against the other candidates.")
    text("Load problem example offers a structure, product prediction or stock scheme. Import UTF-8 text, a MOL structure, or a PNG containing RDKit SMILES. Import problem sends other images and PDFs to the spectrum reader. For bonds drawn on paper use Read molecular drawings instead.")
    sub("Read a molecular drawing from pixels")
    text("The optional drawings extra includes a Java runtime and dashboard. Run the command below, then restart the kernel.")
    story.append(snippet('python -m pip install -U "organic-chemistry-toolkit[drawings]"'))
    text("In Problems expand Read molecular drawings. Click Download MolVec if shown. This one-time download checks the NCATS MolVec 1.0.1 engine from Maven Central. Reading works offline in the notebook kernel. Choose Try arrow example and Read arrow scheme. Check the original ketone and alcohol against the redraws. Confirm the carbonyl double bond changes to a single bond.")
    text("Correct SMILES and press Enter to redraw. Check every label, ring, charge, bond order, wedge and alkene geometry. An unspecified site may be intentional or a missed wedge. Use reviewed drawing copies the result into Problem text. Open problem and Compare routes searches for a route; reagents are not read from the arrow.")
    text("Use Choose drawing for PNG, JPEG or PDF. Select the page and crop with the sliders. Try Uneven lighting for photos. Crop one structure and click Read molecule. Use Structure to open Draw & name, or Add to stock for each starting material and Set target for the product. Click Use reviewed drawing after each crop. Automatic schemes require one nearly horizontal right arrow and one molecule per side. Enter tiny structures or difficult labels manually.")
    text("Uneven lighting is on by default. Check left-edge EtO labels: touching letters may be expanded to an ethyl group bonded through oxygen. If high-contrast and grayscale readings disagree, the field stays blank. Preview thin strokes appears when a third pass offers another option. Choose a preview or type a correction. Turn off Uneven lighting to try a single pass without expansion.")
    text("Handwriting: the drawings extra includes ONNX Runtime. Click Download label model once for the verified 21 MB PP-OCRv6 model from ModelScope. Recognition then works offline. Crop one MeOH or CH3OH label and click Read chemical label. Check the letters and subscripts. Preview the match or enter MeOH under Chemical label and click Preview label. Both spellings give methanol (CO). You can also type MeOH directly in Problem text without a model.")
    text("For a sketch, crop the entire molecule including attached labels and click Read hand drawing. Try each preview. Count ring vertices and check double bonds, Br and stereochemistry. Geometry alone cannot read wedges. Both handwriting modes leave Drawing SMILES blank until you choose a preview or type a structure. Check the redraw, then click Use reviewed drawing and Open problem.")
    text("Product questions: install both drawing engines. Choose an upright page with one column of right arrows and blank product spaces. Click Find reaction rows, choose a Reaction row and click Read selected row. Compare the starting structure, Reagent profile, Reaction solvent and Partner SMILES with the image. Fill missing conditions from reagent_reference(). A workup is not the reaction solvent. Click Use reviewed drawing, Open problem and Predict reaction. Check unranked alternatives. Multistep questions may need manual entry.")
    text("Try Reactions with substrate CCCC=O, reagent primary amine/H+ and partner CN for an imine. Change to secondary amine/H+ and CNC for an enamine. Compare both geometries. Try O=CCCCO with TsOH (cat) for a cyclic hemiacetal or O=C1CCCCC1 with ethylene glycol/H+ for a ketal. No product ratios are implied.")
    text("Ordered steps: choose H3O+ then TsOH for COC(OC)CCc1ccccc1N. Look for an aldehyde before imine closure. Try PBr3 then Mg then carbonyl with CCCCO, ether and partner O=Cc1ccccc1. The carbonyl partner enters after Mg insertion. Read the intermediates in order and compare the two alcohol configurations. Multiple possible intermediates stop the sequence.")
    text("For CCCC(=O)OCCOC(=O)CCC choose NaOH/H2O (excess). Count repeated products together: two butyrates, two sodium ions and one ethylene glycol. Aqueous NaOH assumes enough base and no acid workup. Try the editable examples for P2O5, CH3I/K2CO3, alkylamine/SNAr, Hg(OAc)2/H2O and H2SO4/benzene. HCl (cold) and HCl/FeCl3 list competing diene products without ranking them.")
    text("Leave Uneven lighting on for printed reaction rows. Two grayscale readings normally need to agree. An upright brominated cage has a separate geometry check. Check the editable Product formula against the page or type it in Reactions. For C=CCCCO with Br2, C5H9BrO fits both cyclic ethers but excludes the dibromides. Clear the field to compare all paths. A formula match does not imply preference.")
    story.append(snippet('''r = octk.predict_reaction("C=CCCCO", "Br2", product_formula="C5H9BrO")
print(r["candidates"][["products", "rank", "verification"]])
print(r["excluded"])'''))
    text("Checks lists the tests applied to each structure. Selected reactions check expected atom and charge changes, carbon connectivity or spatial inversion. This does not balance an entire flask. Try HCl (kinetic) on CC1=CCCC=C1 only for explicit irreversible conditions. Chloride can capture the adjacent site quickly from either face.")
    text("In Reactions, open Practice question. Choose one of 40 exam examples or eight Clayden subparts. Try Fall 2016 2a and 2b to compare a meso product with an enantiomeric pair, or Clayden 10.8 for a lactone. Sketch your answer, then click Predict reaction. Compare the displayed products with the reference drawings and explanation. Editing any input clears the reference. Reselect the question to restore it. Load example selects the reagent default instead.")
    text("Run octk.dashboard('Practice'). Question library has 152 questions: 48 reactions, 68 conceptual exercises and the 36 Exams cards. Filter by course, chapter or paper, topic and difficulty. Pick a question or click Random question. Quick quizzes opens the original quiz modes.")
    text("Try Clayden, Acidity, 8.5. Rank A and B with >, strongest first. Click Check answer, then Show solution. Compare the reference with the live calculation. Enter CC(=O)O; CCO in Try other structures and click Calculate. Midpoints are estimates. Check overlapping ranges in Problems.")
    text("For Fall 2016 2b, enter both product SMILES separated by a semicolon. Include stereochemistry. Only the first scored answer counts. Show solution or Run in Reactions before checking makes the question unscored. Filters keep the dashboard score. Reset score starts over.")
    text("Check Major product requested against the PDF heading or type Request: major product in Problems. The product picker then focuses on favored groups when supported. Expand Compare all paths for alternatives. An unresolved preference leaves candidates available.")
    text("Read Path assessment. Try C=CC(C)C with HBr in CHCl3. Direct capture before hydride migration is a minor candidate. The opposite orientation requires an unfavorable primary cation. Plausible, uncertain means the route could compete; not assessed means no separate assessment applies. A verified mechanism does not establish a yield.")
    text("Try C1=CCCCC1 with HCl in water. Show mechanisms compares chloride and water attack on the same carbocation. Neither path makes a chlorohydrin. No ratio is assumed. For primary amine/H+, try CCCC=O with partner CN. Trace water loss and acid regeneration for each imine geometry.")
    text("With ICH2ZnI/ether follow the methylene to both alkene carbons on one face. With Br2/FeBr3 follow ring attack and proton loss; iron coordination is omitted. Check the oxygen bridge in Furan [4+2] and the retained alcohol oxygen in MsCl/base with pyridine.")
    sub("Compare anti and syn addition")
    text("Enter trans-2-butene as C/C=C/C. Choose Br2, leave solvent blank, predict and click Show mechanisms. Bromide opens the bridge from behind. Both approaches give the same meso product. Switch to OsO4. Both oxygens now add to one face; hydrolysis gives an enantiomeric pair. No ratio is inferred.")
    sub("Follow a carbon through two additions")
    text("For Grignard, enter O=C1OCCCC1 as substrate and C[Mg]I as partner. The first equivalent opens the lactone to a ketone. The second adds to that ketone. Hydronium is tracked from the start but added only at workup. Reactive sites number each input separately from zero. Arrow drawings number all fragments together.")
    story.append(KeepTogether([snippet('''flow = octk.generate_mechanism("O=C1OCCCC1", "Grignard",
                               second="C[Mg]I", show=False)
print(flow["steps"][["step", "action", "after", "verified"]])''')]))
    text("For alkylamine/SNAr try Fc1ccc([N+](=O)[O-])cc1 and partner CCN. Find the nitrogen that adds to the ring and the second amine acting as base. For secondary amine/H+ try CCCC=O and CNC. Which carbon loses H after the iminium ion forms?")
    text("A full page with a single reaction can also request its major product. One candidate alone does not prove selectivity. For butanal and methylamine, E puts the carbon groups on opposite sides of C=N. Both geometries remain possible.")
    text("Choose Explain selected path to follow one product, or Show mechanisms for all routes. Paths start at 1, atoms at 0. Below, compare nearby chloride attack in path 1 with remote attack and a shifted double bond in path 5. Both start from the same allylic ion. With HCl/FeCl3 the arrows omit iron coordination and turnover.")
    story.append(snippet('''for number in (1, 5):
    flow = octk.generate_mechanism("CC1=CCCC=C1", "HCl (kinetic)",
                                   path_number=number, show=False)
    print(flow["steps"][["path", "rank", "action", "after"]])'''))
    text("Compare C=CC(C)(C)C with HBr in CH2Cl2 and with no solvent specified. The neighboring carbon has no H to migrate. Its three equivalent methyl groups give the same rearranged connectivity. Without a specified medium, the model does not rank capture versus migration.")
    text("Course model points to the path through the more stable carbocation. It cannot establish that migration is faster than direct capture. For condensed vinyl drawings with hydrogen and Pd/C, check the wedge and hashes: after reduction two substituents may be identical.")
    text("For a bracket joining two reactions, check both intermediates. Choose alkoxide/OTs. Enter the straight-chain tosylate as Substrate and the alkoxide anion as Partner, without sodium. Explain selected path shows the incoming oxygen forming the ether while the original ester oxygen leaves with tosylate. Suggestions for preparing the intermediates are separate.")
    story.append(snippet('''flow = octk.generate_mechanism(
    "CCOS(=O)(=O)c1ccc(C)cc1", "alkoxide/OTs",
    second="[O-]CCc1ccccc1", show=False)
print(flow["steps"][["action", "after", "verified"]])'''))
    text("Check the interrupted rear bond and downward Br on an upright cage. Two geometry models plus a connectivity reading can resolve a lone conflicting bridgehead tag. Otherwise check Preview bridge perspective if offered. Try Br[C@H]1C[C@H]2CC[C@@H]1C2 with NaOtBu in tBuOH. A near-syn hydrogen allows a conditional alkene candidate without a strained bridgehead double bond. No anti E2 replay or ranking is assigned.")
    text("For separated furan and dicyanoalkene under mild irreversible heating, check both filled drawings or choose Preview reactant pair if offered. Verify the methyl branch and the two nitriles on the same side. Choose Furan [4+2] in Reactions. Oxygen stays in the bridge and cis nitriles stay cis. Compare both endo and exo approaches.")
    story.append(snippet(r'''pair = octk.predict_reaction("c1ccoc1", "Furan [4+2]", second=r"N#C/C=C(\C#N)C")
print(pair["candidates"][["products", "formula"]])'''))
    text("For C1CCC[C@@H]2CCC=C[C@@]12C with ICH2ZnI/ether, the adjacent junction methyl crowds one face. The opposite approach is a steric estimate for this trans-fused system. Both candidates remain available.")
    text("Use Find reaction rows for blank boxes and numbered answers. Check both lines of conditions. Look for a peroxide under HBr, the metal beside a drawn base and the order of workup stages. If drawings disagree, compare previews before transfer.")
    text("In Problems, load Proton NMR and click Add Problem text in Worked exam answers. Confirm inputs and Solve reviewed. Match the 6 H doublet and 1 H septet to the indexed ester. The plot is schematic. For Combined spectra, transcribe measured peaks and delete unused lines. Review conflicts and suggested checks; one candidate alone cannot establish identity.")
    text("Try Stock to target with CC=O.CCBr>>CC(O)CC. Inspect the intermediate and forward replay. The search requires exact reusable stocks and strict stereochemistry. It can miss routes beyond three steps or 50 nodes. Use Build answer PDF to save your work.")
    text("For repeated blank boxes beside E1, E2, SN1 and SN2 choices, check the row temperature and substrate before transfer. Try CI with KOtBu in tBuOH: no beta carbon means no E2. Switch to CCCCBr to compare backside attack and elimination. Worked exam answers marks unresolved major-product requests Limited. KCN uses the cyanide model; the spectator ion is omitted from the arrows.")
    text("In Reactions, compare CC1=CCCCC1 with HBr/ROOR and plain HBr. With peroxide, bromine addition and H abstraction are separate steps. Inspect four configurations. For C[C@@H](F)[C@@H](Br)c1ccccc1 with KOtBu, the departing Br must oppose the adjacent H. This places F opposite phenyl in the E alkene.")
    text("Try C=CC1CCCCC1 with HCl in CH2Cl2. A hydride shift gives a tertiary carbocation before capture. With BrCC(C)(C)CCCBr and NaCN in DMF, crowding hinders attack at one end. Only the first substitution is shown.")
    text("For dimethylamine, inspect inversion and the positive nitrogen before proton loss. For Mg then water, form the aryl Grignard in dry ether first, then protonate carbon. Partial means only the water quench has arrows. Insertion is checked as a net change.")
    story.append(snippet('''ion = octk.predict_reaction("CC[C@H](Br)C", "dimethylamine")
workup = octk.predict_reaction("Cc1ccc(Br)cc1", "Mg then water", "ether")
print(ion["candidates"].products, workup["candidates"].changes)'''))
    sub("Read a workup and connected boxes")
    text("In Problems use Choose drawing, then Index exam PDF. Pick an Exam page by its topic hints. Pages without searchable text still need inspection. Find reaction rows can split aligned grids with a clear gutter, left column first.")
    text("Find exam questions lists numbered prompts and selected printed curved arrows. Select Exam question and Load selected question. Check Problem text, fill missing structures and click Open problem. Some prompts are reading only. Carbon classes counts carbon neighbors. The four-alcohol acidity exercise compares methanol through tert-butanol in water.")
    text("Try Curved arrows: elimination. The three arrows act together: methoxide takes H, a double bond forms and bromide leaves. Include methanol and bromide with propene. In Curved arrows: addition, hydroxide donates to trimethylborane, placing the negative charge on boron. These two layouts require selectable labels and visible arrowheads.")
    story.append(snippet("Task: arrows\nMove: elimination\nStructures: C[O-]; CC(Br)C"))
    text("Verify both wedges and both dashed bonds in a diaryl halide. For hydration compare direct attack with a hydride shift, then compare both faces of a ring. Unspecified ring junctions remain open.")
    story.append(snippet('''for alkene in ["C=CC(C)CC", "C=C1CCC2CCCCC2C1"]:
    flow = octk.generate_mechanism(alkene, "H2O/H+", "water", show=False)
    print(flow["steps"][["path", "action", "verified"]])'''))
    text("Choose Problem example, then Load problem example. Edit Structures and click Open problem. Try Hybridization, Acidity, Resonance, Conformation and Naming. Use semicolons between SMILES. Atom numbers start at zero. Overlapping acidity ranges stay unranked. Naming requires exact offline matches.")
    text("Draw from name: try (R)-3-methylpent-1-ene. Name positions start at 1. The offline reader handles selected chains, rings and substituents. Check each lettered name before confirming a scanned draft. For Isomer relationship, compare C[C@H](F)CC; C[C@@H](F)CC. Use Configuration for individual labels. Chair flip compares axial crowding. In Resonance, follow the nitrogen lone pair in CC(=O)N from drawing 1 to drawing 2.")
    text("Try Basicity with Nc1ccccc1; CCN. Compare the conjugate-acid pKa ranges: higher means a stronger base. Overlaps stay unranked. Carbocation stability compares simple acyclic alkyl ions before shifts. Aromaticity checks conjugation and planarity. For Resonance, enter CC(=O)[O-] and follow the charge between numbered oxygen atoms.")
    text("In Missing reagent and intermediate, a question mark marks a gap. Try this in Problem text. BH3 followed by oxidation gives butan-1-ol, then PCC gives butanal. Matches depend on the choices.")
    story.append(snippet('Task: synthesis\nStructures: C=CCC; ?; CCCC=O\nReagents: ?; PCC\nChoices: BH3; HBr'))
    text("Use Mechanism steps for intermediates or Explain selected path in Reactions for arrows. A Grignard quench tracks both deuteriums. Amide removes the terminal alkyne proton to form ammonia. These are formal electron transfers.")
    story.append(snippet('''for s, r, medium in [("CC[Mg]Br", "D2O", "THF"),
                     ("CC#C", "NaNH2", "liquid ammonia")]:
    flow = octk.generate_mechanism(s, r, medium, show=False)
    print(flow["steps"][["action", "arrow_guide", "after"]])'''))
    text("Switch products to compare Product configurations. Use the atom numbers on the product drawing. An R/S label can change when priorities change, even without spatial inversion.")
    text("Use Find reaction rows on a full upright PDF with selectable text. Select BH3 for the alcohol box or BH3 then PCC for the next box. Both start from the same terminal alkene. Ordered steps shows the alcohol before isolation and dry oxidation to an aldehyde. A downward D2O arrow starts from the printed Grignard reagent.")
    story.append(snippet(r'''for substrate, reagent in [
    ("CC1=CCCCC1", "BD3"), ("CC(C)CC[Mg]Br", "D2O"),
    (r"C/C=C\C", "Hg(OAc)2 then NaBH4"), ("C=CC1CCCC1", "BH3 then PCC")
]:
    result = octk.predict_reaction(substrate, reagent, solvent="THF")
    print(result["candidates"][["products", "formula", "stereo"]])'''))
    text("In Reactions try Product formula C7H13DO for the BD3 example. [2H] is deuterium. After alkaline peroxide, D and OH are on the same face. D2O replaces C-Mg with C-D. With aqueous oxymercuration then reduction, compare both configurations of 2-butanol. That reduction is not strictly anti and has no arrow replay.")
    sub("Track a workup")
    text("Select Explain selected path for BD3. Follow a C-D bond through oxidation. Three copies of the alkene illustrate trialkylborane formation, not the actual distribution. Arrow panels show reacting fragments with their original ledger indices. Peroxide and water are reserved for workup.")
    story.append(KeepTogether([snippet('''flow = octk.generate_mechanism("CC1=CCCCC1", "BD3", "THF",
                               path_number=1, show=False)
print(flow["steps"][["step", "action", "verified"]])
surface = octk.generate_mechanism("CC/C(C)=C(C)/CC", "H2/Pt-C", show=False)
print(*surface["surface_paths"][1], sep="\\n")''')]))
    text("The surface model checks net hydrogen addition and stereochemistry. A request for arrow steps remains Limited. Try CCC#CCC with Hg(OAc)2/H2O to see the enol become a ketone. Try O=C(O)CCC(=O)O with P2O5 for one possible phosphate activation pathway. Neither replay establishes the exact species present.")
    text("For Br[C@H]1C[C@H]2CC[C@@H]1C2 with NaOtBu in tBuOH, compare the estimated dihedral angles with syn (0 degrees) and anti (180 degrees). These are modeled reactant angles. The cage product remains conditional.")
    text("In Reactions try CC/C(C)=C(C)/CC with H2/Pt-C or C/C=C/C with ICH2ZnI/ether. Both additions occur from one face. Compare NaOtBu in tBuOH on Br[C@H]1[C@H](C)CCCC1 with NaOEt in EtOH on SCC[C@@H]1[C@H](Br)CCCC1. Look for anti elimination in the first and sulfur ring closure with inversion in the second. Try Show mechanisms with C=CC(CC)(CC)CC and H2O/H+ in water to see an ethyl group migrate. A connectivity preference does not choose an enantiomer.")
    text("Menu opens or closes navigation. It starts closed on narrow screens. Type ester in Find, choose a match and click Open. Favorite pins the current tool to Home. Index has editable forms for all functions. In Settings choose Light or Dark. Beginner shows introductory tips. Advanced opens Search limits & strategy in Retro. Both modes use the same chemistry.")
    sub("Take a product to another tool")
    text("Choose Reactions, select a reagent and click Load example. Edit Substrate or open Draw or recall. Enter SMILES, use a saved molecule or click Use drawing in the local editor. Predict reaction compares products. Select a product, then Show mechanisms to replay supported paths. Use the path numbers to relate the arrows to the list. An unranked list has no preferred order.")
    text("Use as substrate starts another step. Save to library keeps the product. Workspace opens the drawing; 3D opens its form. Spectroscopy adds a candidate. Check the formula and observations before comparing it.")
    sub("Keep your progress")
    text("Settings → Remember on this computer saves your preferences, favorites, history, structures and completed exam progress to ~/.octk/dashboard.json on the kernel computer. Use one dashboard at a time. Drafts and active sessions are not restored. Turning this off removes the file and keeps the current session.")
    section("Dashboard: compare evidence")
    sub("Follow an atom from a structure to a signal")
    text("Open Spectra → Compare unknowns. Run Compare structures for the ester. Select a candidate, then choose Assigned atom. Compare its supplied and estimated signals using Comparison zoom. Select a 2D peak to see a correlation map. COSY relates proton signals; HSQC and HMBC link proton and carbon signals.")
    text("In Predict from structure choose the proton drawing and shifts view. Try c1ccc2c(c1)Oc1ccccc1O2. Two groups of four H give eight in total. The lower trace simulates coupling within each ring at 400 MHz using illustrative ortho, meta and para J values of 8, 2 and 0.5 Hz. Supported benzene rings use approximate substituent effects. Other sites use range midpoints. A shared estimate does not prove equivalence.")
    text("With anywidget, try clicking the numbered atom and then a peak. Turn off Enable plot and atom clicks to use static diagrams. Use the dropdowns for overlapping signals. Atom numbers start at zero and observed peak numbers start at one.")
    sub("Inspect a splitting pattern")
    text("Try CCO in proton prediction. The CH₂ quartet is close to the purple OH signal. Fast proton exchange usually removes resolved OH or NH splitting; slow exchange can reveal coupling.")
    text("Choose Peak viewer and highlight a proton row. Try Zoom around row and change J₁, J₂ and Linewidth in Hz. J₂ varies the second spacing in compound patterns. The purple steps sum entered H counts. The line shapes illustrate first-order splitting, not a fit to measured data.")
    sub("Trace a preparation")
    text("In Retro → Compare routes, load Share an intermediate. Leave Draw routes on. Compare routes displays the molecular tree. Select Step to inspect reagents, changed bonds, carbon sources, stereo, competing products and cautions. A mechanism guide may be schematic. Use structure opens the selected drawing. When several routes fit, enable Compare two routes and select a different step in each panel.")
    sub("Study and review")
    text("Choose a course from Menu and a topic. Read its principle, open Worked example and try Review question. The practice button opens the course exam bank. In a timed session use Question navigator to move between drafts. Flag question keeps the session open for review after the last submission. Resubmit edits before finishing. Focus mode hides navigation; the timer continues.")
    text("Home counts distinct questions by latest result. Topic scores count attempts. Review missed shows solutions. Correct connectivity with the wrong stereochemistry gets separate feedback but earns no points.")
dashboard_tour()
section("Reactivity and sequences")
text("In Reactions, choose Predict to try a reagent, Named template to apply a rule, or Mechanism editor to draw arrows. Under Named template, choose Single reaction for one input or Coupling for two. Click Run template. In Draw & name, send a starting material to Reactions for a template or to Synthesis for route planning.")
text("In Reactions set Substrate to CC(Br)CC. Enter [Na+].CCCC[O-] in Typed reagent. Leave Partner and conditions blank. Click Predict reaction and inspect the reactive sites. The negatively charged oxygen can attack carbon from behind or remove a neighboring hydrogen. Compare Show mechanisms with a new run at 80 °C. Heating is a qualitative hint, not a universal threshold.")
text("In Python, report['reactivity'] lists matched groups by zero-based input indices, reagent roles, blocks and cautions. A block stops prediction. A caution flags a competing process. For example, adding a Grignard reagent to O=CCCO risks consuming it at the free OH before carbonyl addition. Protecting that group changes the problem.")
text("In Predict, use CCC[C@H](C)[C@@H](O)CC with HCl. After water leaves, a neighboring hydrogen can move with its bonding electrons. Compare chloride capture before and after this shift. The rearranged chloride has two identical carbon chains, so its central carbon is no longer a stereocenter.")
text("Try O=CCc1ccccc1 with MeOH/H+. Explain selected path shows a hemiacetal at step three: one OH and one methoxy group. A second methanol gives the acetal with two methoxy groups. Removing water favors protection. With a carboxylic acid the same conditions can give a methyl ester instead.")
text("Try C1=CC=CCC1 with Br2 in CH2Cl2. Bromine can add at neighboring carbons or the ends of the four-carbon system as the double bond shifts. In Named template, reductive ozonolysis gives two fragments together. Dihydroxylation compares one addition with excess oxidant: each OH pair arrives on the same face of its own double bond.")
sub("Follow the charge")
text("Choose Synthesis → Synthesis Studio → Sequences and click Run sequence. PCC oxidizes ethanol to ethanal. Assume isolation and a change to dry solvent. CH3MgBr supplies methyl to the carbonyl carbon. The oxygen becomes negatively charged. H3O+ transfers a proton to give 2-propanol. The formal MgX+ countercharge is included in the balance check, not in the drawn organic fragment.")
text("Remove the last row and rerun: the alkoxide needs workup. One equivalent means one mole per mole of reactant. After two equivalents of Grignard, allow one proton equivalent for the alkoxide and another to quench excess reagent. A blank amount assumes enough. Net profiles do not estimate quantities or show every charged intermediate.")
text("Choose Compare both carbonyl faces, Load sequence, then Run sequence. Inspect branch switches drawings between the two configurations. Neither branch order nor a branch limit predicts abundance. Use Open in Workspace to edit a structure or Use as start to copy it without the old history.")
section("Blind Test Studio")
text("For an independent check, use Reactions and select a path. Partial means some checks apply; unknown means no independent endpoint rule. Inspect bond and charge differences rather than assuming a full balance for omitted reagents. Arrow replay compares electron counts separately. A count cannot establish a rate or preferred product.")
text("After grading, download assessments.json. In Review previous assessments paste the file contents and click Recheck saved predictions. Gains and losses compare the frozen and current outcomes against the same reference. This is post-key development evidence. Download comparison preserves both grades.")
text("Open Study → Blind Test Studio. Try the example CCBr with NaOH in water at 20 °C. Turn on Grade favored set. Click Lock prediction and download the JSON before reading the key. Enter CCO in Expected groups, then Compare with key. Ethanol is included and favored. An extra elimination candidate means the full candidate set differs from this major-only key.")
text("For your own question, enter a source ID, type SMILES or transfer a drawing, and replace or clear all example conditions. Enter a formula only when supplied. If the key leaves stereochemistry open, turn off Grade exact stereo before locking. Isotopes still count. Use one line per alternative, with a dot between products formed together. Repeat identical fragments.")
text("Build assessment PDF saves an individual report. Download assessments before closing the widget. The digest checks the saved prediction against changes, not when the key was read. After reading a key, treat further attempts as practice.")
sub("Read the chemical evidence")
text("In E2, a hydrogen on the neighboring carbon and the leaving group must usually point in opposite directions along the reacting bond. With both configurations specified and just one such hydrogen, changing one center can reverse the alkene geometry. The route planner checks this constraint too. An E1 reaction through a carbocation does not inherit that rule.")
text("Try CC(Cl)CC with NaOH and leave the solvent and temperature blank. The preferred elimination product is but-2-ene. This compares alkenes only. Substitution can compete, so the overall favored set is empty. In Python, read preferred_elimination separately from favored_groups.")
text("Reactive sites are places to inspect, not a guarantee of reaction. A change in atom counts relative to the drawn inputs can reflect an omitted reagent or workup. Verified arrow steps check a modeled path; a surface model checks a net transformation. Neither measures a yield. Backside displacement inverts local geometry even if changed priorities leave the same R or S label.")
text("Compare NaBH4 and NaBH4 (excess) on CC(=O)CCC=O. The first lists individual reductions. The second models both carbonyl groups reacting. Excess NaBH4 and H2/Pd-C cover one to four supported sites. Excess PCC covers two to four sites on a simple open chain. They do not determine the order of events.")
section("Synthesis Studio")
text("Operation tells the toolkit what to do. Partner supplies a second molecule when the operation needs one. See Dashboard field guide in Contents for a worked example and every Studio field.")
text("In Synthesis select Synthesis Studio → Scheme. Choose a Studio example. Run example loads and solves it. Load example lets you edit first; Run synthesis solves your current work. Undo restores the previous scheme. Switch Layout between Linear and Freeform. Each M number identifies the same molecule in both views. Freeform remembers drag positions. Sequences keeps its own edits.")
text("Try Convergent ester. Click Run example and Apply scheme. Ethanol from bromoethane meets acetic acid from acetonitrile. Both branches must agree on the exact molecules used for esterification. Moving a node does not change the reaction order.")
text("Select a node, draw or type SMILES, and drag it or edit X and Y. Choose New or an existing arrow. Set the substrate, optional partner, product and operation, then click Set arrow. Supply the starts. Try ? for a gap or formula:C2H6O for an intermediate. Use Save project and download the JSON file. Open project restores a saved board.")
text("Select the ester and click Suggest routes to node. This searches from known starting nodes independently of your arrows. Without stock it suggests precursors. Compare cautions, branches and competing products. Open in Studio loads a route with exact steps; Undo restores your scheme. Search is bounded. Reuse does not track quantities.")
sub("Explore the 21 general examples")
text("Try Find the starting material, Formula clue and Fill two gaps. Compare Convergent ester with One alcohol, two products. In Two reducing agents compare the reagents. In Substitution or elimination, open Conditions and vary the temperature. Reagent profiles accept solvent and °C; fixed templates use their own conditions.")
text("Inspect SN2 inversion and Epoxide opening for stereo. Track carbons in Grignard addition and Nitrile chain extension. Try Hydroboration and oxidation, Protect a carbonyl, Beckmann rearrangement and Baeyer–Villiger migration. Compare alternative products. To edit using the main drawing workspace, send a drawing to Synthesis → Studio node.")
text("Advanced: in E/Z fork, choose different reductions for two portions of the same alkyne. In Double Grignard, follow the transient ketone between additions. Protect and extend and Masked aldehyde show why unprotected carbonyls interfere with Grignard chemistry. Build a biaryl prepares a Suzuki partner. In Convergent ketone prepare two branches separately, join and oxidize. These are reaction models, not experimental procedures.")
sub("Compare disconnections")
text("In Retro, try Diversify final cuts. It shows distinct last operations and precursor combinations before repeats within each stereo and stock tier. Toggle protection to compare routes. Make intermediate requires a structure made and consumed; remove it from inventory.")
story.append(snippet('import organic_chemistry_toolkit as octk\nr = octk.plan_retrosynthesis("CCOC(C)=O", ["CCBr", "CC#N"],\n    stock_only=True, via="CCO", final_reaction="esterification",\n    diverse_cuts=True, show=False)\nprint(r["steps"])'))
section("Practice with structures and observations")
sub("Stereo studio")
text("In Stereo open Stereo studio and click Update stereo. Change the butane angle from 180 to 60 degrees to compare anti and gauche. In Fischer orientation rotate alanine by 180 degrees. Both horizontal and vertical positions swap, preserving configuration. In Haworth and chair choose beta D-glucose. Switch 4C1 to 1C4: C1 OH stays up but becomes axial. Chair flip and Conformation analysis sample geometries; force-field estimates are not measured populations.")
sub("Mechanism editor")
text("In Reactions open Mechanism editor. For CCBr and NaOH, path 1, click atom 3 then 1, then bond 1–2 and atom 2. Or enter 3>1; 1-2>2. Click Check step. Hydroxide donates an electron pair as bromide leaves with the bonding pair. Draw or type CCO and Compare product. For longer paths inspect the intermediate before Next step. Only the indexed arrows of verified two-electron paths are graded.")
sub("Compare unknowns")
text("In Spectra try the EI alcohol investigation. Combine selected nominal EI fragments with NMR, DEPT, COSY, HSQC, HMBC, IR and neutral exact mass. Omit molecular and isotope peaks. Change 31 to 45: both isomers now have a modeled cleavage. Matches break ties only. No intensity model is used; a missing pathway is inconclusive.")
story.append(snippet('r = octk.solve_spectra("C3H8O", candidates=["CCCO", "CC(C)O"],\n    mass=60.057515, ir=[3350], ei_mz=[31])\nprint(r["leaders"])'))
sub("Adaptive tutor")
text("In Exams choose Adaptive tutor. Start a session. Click Hint twice to reveal successive clues. After an error read the diagnosis and retry. The first attempt counts. Finish the session to update progress. Missed cards come before unseen ones next time.")
section("CHMB41 and CHMB42 Studio projects")
text("Choose a Course topic in CHMB41 or CHMB42 and click Open topic in Synthesis Studio. Or start from Synthesis Studio and choose Example collection: General, CHMB41 or CHMB42. Browse Studio example, predict the answer, then choose Load example to edit or Run example to reload and solve. Run synthesis keeps your edits. Undo restores the previous scheme.")
sub("CHMB41: 12 projects")
text("Chapters 1–5 cover electron counting, alkyne acidity, Newman rotation, mirror images and E/Z geometry. Chapters 6–10 explore peroxide effects, alkyne extension, cycloaddition, conjugation, substitution versus elimination and epoxide opening. Final review combines chain extension with alkene geometry.")
text("Try Ch 7: Assemble Z-pent-2-ene. Add two carbons to the three-carbon alkyne, then choose Lindlar reduction. Apply scheme and compare the two alkyl groups. Change the target to the E isomer and solve again. Which reduction changes?")
sub("CHMB42: 15 projects")
text("For a symmetry extension, compare CCC(Cl)CC and CC(Cl)C in proton NMR. The two methylene groups of 3-chloropentane contribute two sets of two H. In 2-chloropropane the equivalent methyls give one set of six H. Face A/B labels distinguish environments without claiming separate experimental shift values.")
text("In C[C@H](O)CC the @ specifies the configuration of the alcohol carbon. The neighboring CH2 hydrogens give two different environments, one H each. The table does not assign which is farther downfield.")
text("Try C=CC and C=C(C)C. In the first molecule, only one terminal hydrogen is on the same side of the double bond as the methyl group. In the second, both sides have identical methyl groups. Compare the number of table rows, not just plotted positions. With CCC1CCC1, a ring CH2 can have one hydrogen on the ethyl side and one opposite it, even as the ring puckers. Assume an achiral solvent and fast conformational averaging.")
text("In Predict compare CC=CC(C)C with HBr and with HCl. Both double-bond carbons can accept H. The positive charge can also move when a nearby hydrogen migrates with its bonding electrons. Select Explain selected path to follow the shift. Compare faces for the direct products; the rearranged carbon bears two identical methyls. Stability alone does not say how rapidly halide traps each ion.")
text("Lectures 1–2 cover aromaticity and directing groups. Lectures 3–5 give mass, IR and NMR clues. Formula constrains composition; interpret spectra yourself. For L5, both propanal and acetone fit C3H6O. Only acetone has equivalent methyl groups giving one six-proton singlet.")
text("Lectures 6–11 cover acyl substitution, Grignard addition, enolates, aldol and Claisen reactions, amines and pyrrole. Try L7–8: Assemble hexan-3-one. Oxidize one portion of propan-1-ol to propanal. Convert another to the bromide, then the Grignard reagent. Join in dry solvent. Work up and oxidize the six-carbon secondary alcohol. The two review projects combine spectral clues and aromatic synthesis.")
section("Discover and check reaction paths")
text("Open Reasoning. Load Resonance in an amide and Map electrons. Carbon 2 accepts electron density at the carbonyl. Nitrogen donation reduces its electrophilicity; conjugation also puts carbon 0 in play. Formal charges are integers. Partial charges are Gasteiger estimates, not rates. Contributor atom maps start at one. A count of nearby C-H bonds does not establish orbital alignment.")
text("Load Substitution or elimination. Enter CCO as Expected component. Discover paths gives an ethanol mixture and an elimination alternative. Inspect path shows each electron pair. A number means an atom, a pair means a bond. The examiner checks electron and atom accounting, bond edits and specified backside inversion. A component may also be a spectator or intermediate.")
text("Optional example: change the mixture to CC(Br)CCBr.[OH-]. Clear the key. Enter CCCBr.[OH-] | substitution | + in Training rows. The primary site resembles this example. Use unambiguous analogues. Signed votes average up to five nearest whole-mixture and reactive-site similarity products plus ties. They only order checked paths and are not probabilities.")
sub("How much reagent is available?")
text("In Reactions, select a Reagent and click Load example before editing. Predict reaction shows possible products. An equivalent means one mole of reagent per mole of starting material. Compare C#CCC=C with H2/Pd-C and H2/Pd-C (excess). Complete reduction uses three equivalents: two for the triple bond and one for the double bond. Without an amount, single-site products can appear too.")
text("Try HBr (excess) on CCC#C. Follow the vinyl bromide intermediate to the product with two bromines on one carbon. This assumes polar addition without peroxide. On CC#CCC compare both possible positions. Neither is ranked.")
text("Select Grignard (1 equiv, acid quench). A carboxylic acid uses up the donor by proton transfer. The result shows the substrate ion before workup. Select LDA then alkyl halide then water and load its example. Partner is the alkyl halide, CCBr. Compare ketone faces shows the two ways to attach ethyl at the carbon next to the carbonyl. Water comes last, so leave Solvent blank or use dry THF.")
text("Try O=C1CCCO1, a cyclic ester. LiAlH4 opens it to a diol after workup. NaOH then HCl opens it to a hydroxy acid. Use that acid as substrate with H+ (cat) to model ring closure with water removal. MeOH/H+ assumes excess methanol and water removal for carbonyl protection; H2O/H+ can reverse it. These outcomes do not measure equilibrium or yield.")
sub("What can compete at an allylic site?")
text("An allylic carbon is next to a double bond. In Reactions choose Reagent, Load example and then edit Substrate. Leave Partner, Temperature and Product formula empty. Predict reaction, choose a Product and Explain selected path. Passing electron checks do not establish which pathway dominates.")
text("NaNH2 on CC(I)/C=C/CC(C)=O in NH3: the amide ion can replace iodine directly or attack the far end as the double bond moves. Compare removal of H next to iodine with removal of H beside the ketone. In the second case the electron pairs can shift along the chain, giving a diene conjugated with the ketone. A stepwise pathway is also possible.")
text("HBr on CC(C)(C)/C=C/C(O)C(C)C in AcOH: protonate OH and lose water. Two drawings show the same allylic ion. Compare direct elimination with a hydrogen or methyl migration before proton loss. Bromide capture can compete.")
text("Load AgNO3 with C=CCC(Br)C=C and leave Solvent blank. Silver assists bromide departure; nitrate represents a proton acceptor. Compare the two trienes. Separate thermal possibilities require an extra assumption. In a Cope rearrangement the starting diene breaks its central single bond as the ends join. The triene instead closes with six electrons and keeps the carbon chain intact. Its two arms must be on the same side of the middle double bond.")
sub("Which bond breaks?")
text("In Reactions → Predict compare CC(C)COc1ccccc1 and CC(C)(C)Oc1ccccc1 with HBr. In both, oxygen gains H. Bromide attacks the primary carbon directly in the first. The second releases a tertiary cation before bromide capture. With TFA instead, compare proton loss to make isobutene.")
text("Try CCC(=O)N with CH3MgBr. Methyl takes an amide proton to make methane. Acid workup restores the amide. With COC(=O)OC and excess PhMgBr, two substitutions give an ester then a ketone. A third phenyl group adds before workup. Select Explain selected path to see when protons enter.")
story.append(snippet('r = octk.generate_mechanism("CCC(=O)N", "CH3MgBr", show=False)\nprint(r["steps"][["action", "independent_electrons"]])'))
text("Try C#CCCCC with one equivalent of Cl2. The two chlorines end up opposite each other. For CC#CCC with BH3 and oxidative workup compare both ketones. The OH on a double bond marks an enol, which rearranges to a carbonyl compound.")
sub("Which double bond reacts?")
text("In Reactions enter C=C(C)C1CC=C(C)C(=O)C1. Only the ring double bond is conjugated to the carbonyl: one single bond separates them. The neighboring carbon is alpha. The next one is beta. Compare LiAlH4 with no partner: direct 1,2 reduction makes an alcohol in this example.")
text("For 1,4 addition choose Gilman then H3O+ and Partner C[Cu-]C. One methyl group bonds to beta. Acid added later protonates the enolate at alpha, restoring the ketone. This formal transfer omits lithium and individual copper steps. Compare aza-Michael with CN. Nitrogen bonds to beta, giving N+ and O- in the same intermediate. A second amine illustrates proton transfer and is regenerated. No preferred face is assigned.")
story.append(snippet('r = octk.generate_mechanism("C=C(C)C1CC=C(C)C(=O)C1", "aza-Michael",\\n    second="CN", show=False)\\nprint(r["steps"][["action", "independent_electrons"]])'.replace("\\n", "\n")))
text("In Reactions → Named template → Coupling use aza-Michael addition on O=C1C=CCCC1 with CNC. In Retro try target CN(C)C1CCCC(=O)C1 and stock O=C1C=CCCC1;CNC. Removing the beta C-N bond recovers the enone and dimethylamine.")
sub("Can I see a minor product?")
text("In Reactions try CC1=CCCCC1 with HBr. The favored orientation develops tertiary carbocation character. Secondary carbocation character makes the other orientation less favorable, but still plausible. Look for Predicted minor. Clear Major product requested and predict again to select and replay the minor path.")
story.append(snippet('r = octk.predict_reaction("CC1=CCCCC1", "HBr")\nprint(r["favored_groups"], r["minor_groups"])'))
text("minor_groups requires every modeled path to that product to support a minor assignment. Plausible, unranked means the conditions do not settle the preference. No yield or ratio is implied.")
sub("Which hydrogen leaves a vinyl halide?")
text(r"In Reactions compare CC/C=C/Cl and CC/C=C\Cl. Leave Partner blank. Solvent means the initial medium: liquid ammonia, not water. Predict reaction, then Explain selected path. Amide removes H on the carbon opposite the chlorine-bearing carbon of C=C. The C-H pair forms a second pi bond as chloride leaves. H and Cl are syn (same side) in the first drawing, anti (opposite sides) in the second. Anti is generally easier; neither alkyne has an E/Z label.")
story.append(snippet('r = octk.generate_mechanism("CC/C=C/Cl", "2 equiv NaNH2 then H3O+", show=False)\nprint(r["steps"][["action", "after"]])'))
text("NaNH2 shows one elimination. NaNH2 then H3O+ also shows acid capturing ammonia. With 2 equiv NaNH2 then H3O+, the second equivalent removes the terminal alkyne H. Acid restores the neutral alkyne. Hydronium in the ledger is reserved for workup. No rate or yield is inferred.")
sub("What leaves an acyl carbon?")
text("In Reactions use H2O/H+ (H3O+) with no partner. Compare CCC(=O)OC, CCC(=O)N and CCC(=O)Cl. All give propanoic acid. Water adds to the carbonyl and the four-bonded intermediate collapses. Acid helps the ester release methanol and is regenerated. Nitrogen donation makes the amide harder to attack: assume heating. Ammonia takes up acid to give ammonium. Chloride can leave without prior protonation; water captures the released proton.")
story.append(snippet('r = octk.generate_mechanism("CCC(=O)N", "H3O+", show=False)\nprint(r["steps"][["action", "independent_electrons"]])\nprint(r["candidates"].iloc[0].changes["coproducts"])'))
text("show=False skips drawings. Coproducts include regenerated species. Electron checks do not measure rate. Try NaOAc on the acid chloride in dry conditions: acetate gives an anhydride. Choose acyl chloride + nucleophile with the ester and Partner Nc1ccccc1. Aniline gives a conditional amide and methanol endpoint assuming sufficient time and heat. The model withholds it at an explicit 25 C or lower. With an acid chloride a second amine takes up the proton; for alcohol partners triethylamine acts as base.")
sub("When a known reagent gives no answer")
text("In Reactions compare Lindlar on C#CCCCC and CC#CCC. The terminal alkene has no E/Z label because its end carbon bears two H. The internal example gives Z. With NH2NH2/KOH/heat, an aldehyde RCHO gives RCH3.")
text("In Reactions → Named template → Coupling try acetylide carbonyl addition on CCCCCC=O with C#[C-]. Protonation gives an alcohol. For acetylide alkylation use a primary alkyl halide instead. Supply the charged acetylide in either slot, or a neutral terminal alkyne first to assume prior deprotonation. Acetylide methylation and ethylation supply carbon from reagent; use explicit halide stock to trace it.")
text("Williamson ether synthesis: try Oc1ccccc1 and CCI. Phenoxide replaces iodine on ethyl carbon. A methyl or primary alkyl sulfonate can also supply an alkyl group.")
sub("Which carbons survive the route?")
text("In Retro choose Compare routes, select Alkylate a cyclic keto ester, Load route example and Compare routes. A diethyl Dieckmann closure makes a five-membered ring and releases ethanol. Alkylation adds propyl between two carbonyls. Removing H there gives an enolate stabilized by both oxygens. This site preference assumes single deprotonation and carbon attack; it does not predict the face, oxygen attack or a second deprotonation.")
text("Hydrolysis and decarboxylation of the cyclic ethyl beta-keto ester releases ethanol and carbon dioxide. The intermediate enol is flat at the reacting carbon. Its previous configuration cannot decide the new face.")
story.append(snippet('r = octk.plan_retrosynthesis("CCCC1CCCC1=O",\\n    ["CCOC(=O)CCCCC(=O)OCC", "CCCBr"], max_steps=3,\\n    max_nodes=50, search="guided", carbon_stock=True, show=False)\\nprint(r["expanded"], r["carbon_pruned"], r["limited"])'.replace("\\n", "\n")))
text("Search limits & strategy: guided search uses carbon skeletons and local bonds to choose what to explore first. Only exact stock matches count. Expanded counts structures explored. Trace all target carbon to stock skips branches that cannot supply the surviving atoms within the steps left; carbon_pruned reports this count. Limited means alternatives may remain.")
text("Load Fuse rings by conjugate addition. Temporary silyl carbons leave during Saegusa-Ito oxidation, which creates an enone. Michael addition attaches a second enone, then intramolecular Michael addition closes the fused ring. Check competing enolates. Ring junction stereo is unresolved.")
text("In Reactions → Named template → Single reaction compare keto ester Claisen 5-membered closure on CC(=O)CCC(=O)OC with the 6-membered closure on CC(=O)CCCC(=O)OC. Both make cyclic diketones. Try diethyl Dieckmann 6-membered closure on CCOC(=O)CCCCCC(=O)OCC to keep an ester.")
text("Use O=C1CCCCC1 with CCOC=O for cyclic ketone alpha formylation or CCOC(=O)CCC for cyclic ketone alpha acylation. The preformed ketone enolate attacks the ester carbonyl. Ethoxide leaves. The protonated product can enolize.")
sub("Opening rings in synthesis")
text("Michael addition: enter the donor first. For nitroalkane Michael addition use C[N+](=O)[O-] with O=C1C=CCCC1. The nitro group stabilizes the donor after it loses H. In malonate Michael addition to nitroalkene use COC(=O)CC(=O)OC with C=C[N+](=O)[O-]. Here the nitro group activates the acceptor. For malonate Michael addition to unsaturated nitrile use C=CC#N as partner instead.")
text("Try Michael addition with CC(=O)CC(=O)OCC and C=CC(C)=O. Select the product formed by attack from between the carbonyls. The ester remains. Apply acetoacetic ester hydrolysis and decarboxylation separately to release ethanol and carbon dioxide and obtain CC(=O)CCCC(C)=O.")
text("In Reactions → Named template → Single reaction enter COC(=O)CCCCC(=O)OC and choose Dieckmann 5-membered closure. Removing H beside one ester creates an enolate that attacks the other ester. Methoxide leaves. A second removable H permits enolate trapping before protonation. Add one chain carbon for Dieckmann 6-membered closure.")
text("Use cyclic beta-keto ester hydrolysis and decarboxylation on the ring ester. Hydrolysis gives an acid; heating releases carbon dioxide. Check ketals for acid sensitivity. In route details coproducts form alongside the selected product, whereas other outcomes compete. CO in SMILES means methanol. Only modeled fragments appear.")
text("For arene succinylation use COc1ccccc1 and O=C1CCC(=O)O1. Compare ring positions. For Reformatsky addition use CC(C)=O and BrCC(=O)OC. Zinc enables attack on the ketone while retaining the ester. Try gamma hydroxy ester cyclization on CC(O)CCC(=O)OC alone to make a lactone and methanol.")
text("Try HWE enone formation on O=C1CCCCC1 with CCOP(=O)(OCC)CC(C)=O. Use the enone with C=C[Mg]Br for Grignard copper-catalyzed vinyl addition. Copper favors conjugate attack in this model; direct carbonyl attack can compete. Apply terminal alkene to keto aldehyde to the vinyl product to split off formaldehyde. In reverse, oxidative alkene cleavage can also trace a six-carbon diacid back to a cyclohexene.")
text("Try intramolecular aldol condensation on O=CC1(CC(C)=O)CCCCC1 in Reactions. A spiro junction shares one carbon between rings. With two matching methyl or ethyl esters on an activated adduct, use the matching alcohol as solvent and compare competing enolates.")
text("In Reactions → Named template → Coupling try 1,4-diol acetonide formation with O=C1C[C@H](CO)[C@H](CO)C1 and acetone CC(C)=O as partner. The two OH groups join through the acetone carbon to make a seven-membered ketal. The reverse cut gives the diol and acetone. On five- or six-membered rings the two arms must be explicitly cis (on the same face). Check for other competing carbonyl groups.")
sub("Which end of a diol oxidizes?")
text("In Reactions load Ag2CO3 on Celite, enter benzene for Solvent and 80 for Temperature, then Predict reaction. In OCCC(=C)CO, the OH on a carbon next to a double bond is allylic. Oxidation there is favored. Switch Product and compare Ordered steps. The other OH attacks the new aldehyde to form a cyclic hemiacetal (lactol). A second oxidation gives a cyclic ester (lactone). These are structural stages, not electron replay.")
text("Count both OH-bearing carbons and the carbons between them. Add one oxygen to find the ring size. The model considers five to seven members. Try CC(O)CCO: the chain is too short. With CC(O)CCCO the ring is possible, but oxidation of the secondary alcohol can instead produce a ketone.")
sub("Which bond does the catalyst reduce?")
text("In Reactions select a Reagent and click Load example before editing Substrate. Leave Partner, Product formula and Temperature blank. Predict reaction, then choose a Product to read the site comparison. Atom numbers refer to the input drawing.")
text("With H2/RhCl(PPh3)3 on C=CCC(C)=CC, dissolved Wilkinson catalyst can approach the terminal double bond more easily than the crowded internal one. Compare H2/Pd-C (excess) for complete reduction. Comparable sites can give several candidates.")
text("With H2/Pd-C on C=CCNC(=O)OCc1ccccc1, compare alkene reduction and removal of Cbz, a protecting group on nitrogen. Both together consume two hydrogen molecules. Look for toluene and carbon dioxide beside the free amine. Zn/AcOH on BrCCCC(=O)CBr instead replaces the bromine beside the ketone. The more distant bromine remains.")
text("Load BH3.SMe2/catalytic (S)-2-methyl-CBS on CC(=O)c1ccccc1. Assume dry THF followed by workup. Switch to the (R) catalyst to reverse the preferred face. The catalyst model compares the positions of the large and small branches. The product R/S label is calculated afterward. On CCC(C)=O the size difference is less clear, so neither face is ranked.")
text("Net reduction balance counts atoms and charge, including other fragments. Dots separate molecules. Zinc salts are shown as ions. The CBS balance uses BH3 and water for one hydride transfer and later workup; BH2OH represents remaining atoms. A balanced net transformation does not verify catalyst intermediates or establish a yield.")
sub("When does the ring lose water?")
text("In Reactions select intramolecular aldol and Load example. Leave Partner, Temperature and Product formula blank. Predict reaction, choose a Product and click Explain selected path. Aqueous base removes a proton from an alpha carbon, the carbon next to C=O. The resulting enolate attacks the second carbonyl. Count both ends of this path. The model checks five- and six-membered closures on open-chain aldehydes and ketones.")
text("Choose intramolecular aldol addition to stop at the alcohol. Condensation needs a second alpha H for the illustrated E1cB path: remove H, then expel hydroxide. The net loss is water. Heating can promote this step. The general profile shows both stages without choosing an isolated product. In Reactions → Named template select either stage; in retrosynthesis open the new carbon bond and restore the second carbonyl. Try CC1=CC(=O)CCC1 from stock CC(=O)CCCC(C)=O.")
text("For NaNH2 try CC[C@@H](Br)[C@H](C)C(C)=O. Change one @ or @@ tag to switch the geometry predicted for direct anti elimination. The hydrogen and leaving group must point opposite ways. Other elimination sites and stepwise reactions can compete. For HOAc on CC(C)(Br)CC compare capture by acetic acid with proton loss. A preference within elimination does not decide between elimination and substitution.")
text("Try DCl on C1=CC=CCC1. The label [2H] is deuterium. It stays at one end of the diene, distinguishing adjacent from remote chloride capture. The positive charge is shared between sites; the resonance drawings represent one intermediate. No exchange with solvent is assumed.")
sub("Can two steps make a fused ring?")
text("Robinson annulation combines Michael addition and aldol condensation. For a reverse search, try CC12CCC(=O)C=C1CCCC2=O from CC1C(=O)CCCC1=O and C=CC(C)=O with two steps and exact stock. The new ring shares one bond with the old ring. Open the double bond and restore the second carbonyl, then find the earlier carbon join.")
text("In Reactions enter CC(=O)CCC1(C)C(=O)CCCC1=O and choose intramolecular aldol addition. The comparison checks for an alkylated junction between ketones in a five- or six-membered ring. The formal hydroxide path does not establish junction stereochemistry or show an amine catalyst.")
text("Try CC(=O)C(C(=O)OCC)CCC(C)=O with intramolecular aldol condensation and EtOH as Solvent. Both ring products keep the ester. Assume ethoxide in ethanol for an ethyl ester, methoxide in methanol (MeOH) for a methyl ester. Hydrolysis and loss of carbon dioxide require separate steps.")
sub("What can the intermediate do next?")
text("In Reactions select NaOH, click Load example, then enter OCC(CCl)CBr as Substrate and water as Solvent. Leave Partner, Temperature and Product formula blank. Predict reaction, choose a Product and click Explain selected path. Hydroxide can take a proton from the alcohol. The resulting negative oxygen (alkoxide) can attack either arm. Count oxygen plus three carbons: either path makes a four-membered ether.")
text("When only the halogens differ, bromide usually leaves more readily than chloride. preferred_closure compares only the ring products. It does not make closure the overall winner. Try OCC(CCl)CCBr: different ring sizes remove this simple comparison. The hydroxide model checks primary sites and rings of three to six atoms.")
text("Try RLi with ClCCCC1CO1, Partner CC[Li] and THF as Solvent. The carbon donor opens the epoxide at its less substituted end. Before water is added the alkoxide can close a five-membered ring. This model assumes a straight-chain alkyl lithium, dry ether or THF, a terminal epoxide and a primary chloride giving a five- or six-membered ring.")
text("Load the KH or NaH example. Hydride removes a proton from CH2 between two stabilizing groups, forming hydrogen gas. The negative carbon is one resonance drawing, not a neutral workup product. The model covers pairs of ketone, ester, nitrile or dialkyl phosphonate groups in dry ether or THF.")
text("Load KF to see three arrows in one step. Fluoride attacks the far end of a terminal alkene, the double bond shifts and carboxylate leaves. This possible path assumes available fluoride and a tertiary acetate or trifluoroacetate. For HBr on COc1ccc(CO)cc1, protonation lets water leave. Direct attack and ionization can give the same product; the arrows illustrate direct attack under mild conditions.")
sub("Which carbonyl reacts?")
text("In Reactions enter COC(=O)CCC(=O)CCC=O, select NaBH4, enter MeOH as Solvent and check Compare ketone faces. Predict reaction numbers the input from zero. C[10] is an accessible aldehyde, so it is a likely first site. C[6] is a ketone. C[2] is an ester: its neighboring oxygen donates electron density, and it usually survives mild reduction.")
text("Switch to NaBH4 (excess) and predict again. Both C[6] and C[10] become alcohol sites. This does not choose a ketone face. Pick a Product and click Explain selected path. Two hydride transfers and two proton transfers give four checked steps. Their order is illustrative. One donor drawing per transfer is bookkeeping, not a required amount.")
text("In Python, carbonyl_selectivity lists input indices by group. Read extent before preferred_sites: these are likely initial sites for one event, or the sites reduced at completion. retained_esters lists the esters expected to survive. Check supported and reason. Branching near the aldehyde in CC(=O)C(C)(C)C=O can prevent a reliable ranking.")
sub("Repeated molecules and workup")
text("In Reactions load NaOEt then H3O+. Leave Partner blank: two copies of the same ethyl ester react. The carbon next to the carbonyl needs two hydrogens, one for initial enolate formation and one for deprotonation after the new carbon-carbon bond forms. Read Ordered steps. The neutral beta-keto ester requires acid workup. With NaOEt in EtOH alone this last step is an assumption. Match NaOMe to a methyl ester instead.")
text("Load EtBr excess/NaOH or MeI excess/NaOH. An amine with three carbon bonds still has a lone pair. After a fourth bond forms, nitrogen is positive and cannot add another group. Counterions are omitted from the drawing. This illustrates a possible endpoint, not a yield.")
text("Try CCOC(C)=O with NaOH then HCl. Read both fragments in the same path. The acid must be separated and dried before an acid chloride step. Amide hydrolysis may require heating; a neutral amine drawing does not specify its actual protonation in acid.")
text("HNO2/HCl and NaNO2/HCl use the cold diazotization model. Try Nc1ccccc1 with Temp (°C) set to 3. The charged intermediate omits chloride. A subsequent reaction such as CuCN capture is a separate step.")
sub("Follow the carbon atoms through oxidation")
text("In Reactions, try CC(C)=CCC with KMnO4/heat. Count hydrogens on each carbon of the double bond before splitting it. No H gives a ketone, one H an acid after workup, and two H carbon dioxide. Read every product in the same path together. Ring opening can give one molecule. Benzylic oxidation can compete.")
text("Compare CCCO and CC(O)C with Jones. In water with sufficient oxidant, the primary alcohol goes through an aldehyde to an acid. The secondary alcohol gives a ketone. For Br2 excess/NaOMe load the example and inspect Ordered steps. Both hydrogens on the carbon beside the ketone are replaced in sequence. A methyl ketone can cleave instead and is excluded.")
sub("Geometry and energy")
text("Open Approach. Analyze the trans chair and then load the cis example. Only the cis example has an axial hydrogen at beta carbon 2 in the axial bromide chair. Shape counts are not populations. Compare both faces of the alpha-methoxy aldehyde. Metal binding is an assumption, not established by the drawing.")
text("In Reasoning click Compare energies. A has a lower barrier, B a lower product free energy. Clear both energy pairs and enter 5 10 for pKa: log10 K is 5 at the stated conditions. A local xTB executable can instead calculate one gas-phase electronic energy in hartree for a single specified structure. Do not use that number as a free energy or barrier.")
section("Compare evidence and routes")
text("In the reaction predictor try CCCBr with NaCCH in dry THF. Select a product and expand Full mixture and pair transfers. Acetylide can join the chains or remove a beta hydrogen. At 70 °C the model leaves this competition open. For CCC(=O)Cl choose acyl chloride + nucleophile and enter CN as partner. A second amine accepts a proton. A checked path does not establish yield.")
text("3D approach tests selected E2 sites or enumerated ketone hydride faces on fully specified substrates up to 24 heavy atoms. It requests 12 conformers and uses a 1.2 angstrom probe. Negative clearance means overlap. An unsampled alignment can still occur.")
text("In Reasoning, Screen solvent is the liquid used in the Suzuki experiment. Screen reagent is its additive. Select THF and K3PO4 and click Compare ligands. Ligands bind the catalyst; None is a no-addition control. Points compare product UV signals in the training data. Try NaOH instead. Rankings do not use the drawing, predict yield or reliably pick a single winner.")
text("In Retro try target CCCCC1CCCCC1 with stock OCC1CCCCC1 and CCCO, five steps and carbon stock enabled. An aldehyde can become a sulfur-stabilized carbon donor via a dithiane. Alkylation with a primary bromide joins the branches. Removal of sulfur gives the hydrocarbon.")
text("Stock only checks the starting structures. Named reagents can still supply carbon. Carbon stock requires every target carbon to trace back to inventory. For example, to make CC1(O)CCCC1 from O=C1CCCC1, include C[Mg]Br as the source of the extra methyl group. Outside stock counts target carbons not traced to inventory.")
text("Load Generate from symmetry. Blank candidate SMILES requests generation from formula. C3H6O permits a ring or double bond. Two distinct carbon environments, one carbonyl and a six-proton singlet support acetone. The M+2/M fraction checks composition only. Read the generation limits before interpreting a leading fit.")
text("Convergent priority minimizes the longest chain of dependent steps among discovered routes after stereo, stock and requested selectivity checks. Strategic disconnections show which step built a surviving target carbon bond and possible roles of the actual inputs. Check competing functional groups.")
text("In Elucidation load Same formula and mass and compare the two esters. They tie. Load Distinguish two esters. The quartet at 4.12 ppm and a directly attached carbon at 60 ppm support an oxygen-bound CH2. Inspect both candidates. Count signals from one and drawing atoms from zero. Missing observations cannot prove a group is absent.")
text("In Stereo studio, use Newman accessibility on butane at 180, 60 and 0 degrees. A missing sampled minimum does not exclude a reactive conformation. Meso recognition compares the whole structure with its mirror. In Carbonyl faces select the carbon index, not oxygen, and compare hydride delivery from both sides. Only the supported anchored chair model offers a conditional preference.")
text("In Retro choose Compare routes. Route priority orders the routes found after stereo, missing stock and any requested selectivity preference. Shortest counts steps, minimal protection counts masking and removal, and stock carbon favors more target carbons traced to inventory. Target bond numbers use the returned target structure starting from zero. Unmapped connections may be missing.")
section("Draw a synthesis and solve gaps")
text("In Synthesis Studio select Fill two gaps and click Load example. In Linear, M1 is bromoethane, M3 is ethanal and A1 is NaOH. Click Run synthesis. Look for ethanol at M2 and PCC at A2. Why PCC? The intermediate is a primary alcohol and the target is an aldehyde.")
story.append(snippet('import organic_chemistry_toolkit as octk\nr = octk.solve_synthesis_puzzle(["CCBr", "?", "CC=O"],\n    ["NaOH", "?"], choices=["NaBH4", "PCC"])\nprint(r["answers"])'))
text("Select a Scheme and choose an arrow under Inspect. Replay arrow shows electron flow when a verified path matches. Read other product sets and cautions. Apply scheme copies the gaps. Run again after changes. Build route PDF creates a download link. Export HTML includes the selected replay.")
text("New scheme clears the example. Type SMILES or click Draw M1 and Use drawing. Enter a reagent or template above each arrow, a partner below if needed. Add arrow extends the chain. Insert before the selected arrow or delete it and its output. Scroll sideways on long routes.")
text("Use ? for a missing reagent or structure. Try formula:C2H4O instead of a structure. Separate choices or possible starts with semicolons. Up to ten paths are displayed from 500 checks. Search order is not a product preference. Missing results may reflect model limits.")
sub("Inspect a migration")
story.append(snippet('run = octk.generate_mechanism("CC(=O)C1CCCCC1",\n    "Baeyer-Villiger", show=False)\nprint(run["candidates"][["products", "rank"]])'))
text("Compare the two possible migrating groups. Neither is ranked here. In Generate mechanism also try Beckmann for ketoximes or Curtius for acyl azides. Curtius stops at the isocyanate. A group can migrate with spatial retention even when the CIP letter changes.")
text("For a chair example, use NaBH4 on O=C1CCC(C(C)(C)C)CC1. Compare the cis and trans alcohols in the chair with equatorial tert-butyl. The preference is qualitative, not a ratio.")
sub("Optional experimental shifts")
text("In Spectroscopy, Load path model selects a locally trained shift-model-v2-paths.json. Choose V2 pooled or a supported solvent. Read the method for each signal: + paths uses substituent corrections, rule is a fallback. Support counts training structures, not certainty. The data and fitted file are not bundled.")
section("Fischer projections and rigid groups")
sub("Choose the vertical chain")
text("In Stereo, choose Fischer projection under Analysis. Draw a structure or enter isomeric SMILES and click Run. Use Molecules → Atom numbers to see zero-based indices. For a custom orientation open Index, select fischer_projection and enter a list in backbone, ordered from top to bottom.")
story.append(snippet('import organic_chemistry_toolkit as octk\noctk.fischer_projection("D-Glucose")\na = octk.fischer_projection("N[C@@H](C)C(=O)O", backbone=[3, 1, 2])\nprint(a["rows"][0]["left"])  # NH2'))
text("With COOH above and CH3 below, the amino group is on the left. Horizontal bonds point toward you; vertical bonds point away. The highlighted chain shows the orientation. C[5] means the substituent starts at carbon index 5. Do not infer R or S from a side alone.")
text("Try CC(O)C(=O)O without a backbone. Unspecified groups appear unordered. If there is no suitable open chain, for example in a ring-only structure, read the reason beside the structure. Named aldoses use their customary numbering.")
sub("Count environments, not just peaks")
story.append(snippet('print(octk.predict_h_nmr("ClC1CC1"))\nprint(octk.predict_c_nmr("CC(C)=CC=C(C)C"))'))
text("The cyclopropane has one CH proton and two sets of two CH2 protons, cis or trans to chlorine. In the diene, each end has two methyl groups facing different substituents across the double bond. Expect four carbon environments. Face A/B rows share possible atom indices. Identical midpoint estimates do not predict identical measured shifts.")
section("Edit a route and replay arrows")
text("In Retro → Compare routes load Protect an aldehyde. Expand Starting material & available reagents. Select profiles to require a matching forward prediction at every step. Ctrl/Cmd-click to deselect. Empty means unrestricted. Solvents and workups are assumed. Use Only from stock to require all structural inputs.")
story.append(snippet('import organic_chemistry_toolkit as octk\np = octk.plan_retrosynthesis(\n    "CC(O)CCC=O", ["CC(=O)CCC=O"], required_start="CC(=O)CCC=O",\n    reagents=["ethylene glycol/H+", "NaBH4", "H2O/H+"],\n    stock_only=True)\nprint(p["steps"][["reaction", "conditions", "forward_product"]])'))
text("Click Compare routes. Select a step and Replay arrows. Protecting the aldehyde leaves the ketone available for reduction. Ketone protection can compete. Removing water favors protection; aqueous acid releases the carbonyl. The open hydroxyaldehyde may cyclize to a hemiacetal. Structural replay cannot establish selective isolation.")
text("Choose an intermediate or alternative in Structure and click Edit & replan. Edit Required start or draw a replacement. Click Compare routes again. This new search assumes the edited start is available alongside existing stock. In Python, include required_start in inventory. Export HTML saves the illustrations and selected replay.")
sub("Compare competing paths")
story.append(snippet('r = octk.generate_mechanism("C=CC(C)(C)C", "HCl",\n                            enumerate_faces=True, show=False)\nprint(r["candidates"][["products", "assessment"]])'))
text("Compare direct capture from either face with migration. A candidate need not be favored. Try Me2Cu(CN)Li2 on CC(C)[C@@H]1[C@@](C)(CC)O1 in Generate mechanism. Backside attack inverts the attacked site; the other retains oxygen. Check the spatial arrangement separately from CIP labels.")
section("Build a worked exam answer PDF")
story.append(snippet('import organic_chemistry_toolkit as octk\noctk.dashboard("Problems")'))
sub("Try two questions first")
text("Expand Worked exam answers. Choose Predict products in Problem example, then Load problem example. Click Add Problem text. Set Part label to 1A and check the following inputs. Add the last line to request the major product.")
story.append(snippet("Substrate: CC(C)Br\nReagent: NaOEt\nTemperature: 80\nRequest: major product"))
text("Click Preview inputs and compare the redraw. Confirm inputs. Repeat with Mechanism steps as 1B, then click Solve reviewed. Use Exam part to compare the answers. A correction clears that calculation and the download link. Confirm and solve again.")
sub("Work one question at a time")
text("Replace the example SMILES and conditions in Problem text. Check wedges, solvents and workup order before confirming. To work directly in Synthesis, open Draw & name, paste SMILES or draw and click Use drawing. Choose Synthesis · Starting material under Send to and click Send structure.")
text("Use Problem text replaces the selected inputs. Add Problem text creates a new part. Use the examples to supply missing structures, synthesis clues, concepts or selected electron moves. Confirm each part you want to calculate.")
sub("Interpret and save")
text("Read each pathway separately. The preferred group, if supported, appears above competing paths. Check the atom indices on each drawing. Numbered curved arrows refer to the step shown. Product prediction can succeed without a verified arrow replay. A change of CIP label alone does not prove spatial inversion.")
text("Calculated means the model ran. Limited flags issues such as a missing preference or incomplete replay. Check input means a calculation failed. Use Exclude part to skip a question.")
text("Choose Build answer PDF, then Download worked answers. The PDF includes part labels, reviewed inputs, explanations, generated drawings and unresolved entries. Save it before Clear paper or a kernel restart.")
section("Dashboard: plan a route")
text("The shortcuts include Plan routes, Predict reaction, Generate mechanism and Solve spectra. Click a button, edit its Index form, then press Run tool. To return to the original inputs use Restore example. If an old dashboard is still on screen, restart the kernel and run the import and dashboard cells again.")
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
def autonomous_synthesis():
    section("Autonomous synthesis from stock")
    sub("Protect an alcohol before two additions")
    text("In Problems enter CC(O)CC(=O)OC.C[Mg]Br>>CC(O)CC(C)(C)O. A dot separates reusable stock entries. Click Open problem and check the structures. In Retro choose four total steps and one forward level, then Compare routes. Mask the free alcohol, use the same Grignard reagent twice, then remove the mask. The ketone represents a reaction stage, not an isolated product.")
    story.append(snippet('''r = octk.plan_retrosynthesis("CC(O)CC(C)(C)O",
    ["CC(O)CC(=O)OC", "C[Mg]Br"], max_steps=4, max_nodes=100,
    forward_depth=1, carbon_stock=True, review_competition=True, show=False)
print(r["steps"][["reaction", "check", "rationale"]])'''))
    text("Other choices include masking an amine before alcohol acylation and protecting a carbonyl before preparing a Grignard reagent for epoxide opening. Check acyl migration and workup compatibility. New templates also cover Cbz and Fmoc primary alcohol carbonates, selected ureas, thioureas and diaryl sulfides.")
    sub("Prepare both partners")
    text("In Retro → Compare routes select Prepare the amine partner. Click Load route example, then Compare routes. Forward levels = 2 lets the planner prepare an amine before combining it with the ester. Try one level and compare. For two independent preparations, use the example below.")
    story.append(snippet('''r = octk.plan_retrosynthesis(
    "CCC(=O)NCC", ["C=CC(=O)OC", "CCBr"], max_steps=3,
    max_nodes=90, forward_depth=2, carbon_stock=True, show=False)
print(r["routes"][["steps", "longest_branch", "joins"]])
print(r["steps"][["stage", "depends_on", "reaction", "product"]])'''))
    text("One branch hydrogenates the alkene. The other makes an amine. Ester aminolysis joins them. The longest branch has two steps but you need three in total. The depends_on column gives earlier step numbers. Load Share an intermediate to see a different pattern: reserve some ethanol and oxidize the rest before combining the two portions. The uses column counts input slots, not quantities.")
    sub("Compare alternatives")
    text("Type ester aminolysis in Exclude templates to forbid that template. Separate names with semicolons. In Python use exclude=['ester aminolysis']. Related templates are separate choices. Load Inspect a competing site and try Skip disfavored steps (avoid_minor=True). It removes steps where another outcome is favored. Unranked candidates remain possible. Expand Other template outcomes to see competing products.")
    text("Load Mask before metal insertion. The aldehyde would react with an organometallic reagent. Form the acetal first, then inspect the workup before restoring the aldehyde. Load Retain a ketone to see a temporary ketal during ester reduction. Each protection and release counts toward Total steps.")
    sub("Trace a ring from a malonate")
    story.append(snippet('''r = octk.plan_retrosynthesis(
    "O=C(O)C1CCCC1", ["CCOC(=O)CC(=O)OCC", "BrCCCCCl"],
    max_steps=5, max_nodes=90, carbon_stock=True, show=False)
print(r["steps"].query("route == 1")[["reaction", "product"]])'''))
    text("Four carbons from the dihalide join the central carbon of the malonate to close a five-membered ring. The model counts two ester hydrolyses. Decarboxylation removes one carboxyl group. Trace the remaining acid carbon back to stock.")
    sub("Which puzzle clue is ambiguous?")
    story.append(snippet('''p = octk.solve_synthesis_puzzle(
    ["CC=O", "?", "CC(=O)O"], ["?", "Jones"], choices=["LiAlH4", "NaBH4"])
print(p["inferences"])'''))
    text("Both first reagents fit, but the intermediate is ethanol in both chains. Positions start at one in the reagent and structure lists separately. Checks count distinct predictions. Do not infer uniqueness from a limited search.")
autonomous_synthesis()
section("Stereochemistry in reverse search")
text("Keep Require exact stereo on. In a concerted Diels-Alder addition, substituents that were on opposite faces of the dienophile remain trans in the ring. When both centres are specified, the reverse search tries both alkene geometries and checks them by forward reaction.")
story.append(snippet("""stock = ["C=CC=C", "C/C=C/C"]
r = octk.plan_retrosynthesis("C[C@H]1CC=CC[C@@H]1C", stock,
    max_steps=1, forward_depth=0, stock_only=True, show=False)
print(r["steps"][["inputs", "check", "forward_product"]])"""))
text("Try changing the target to CC1CC=CCC1C. The question now leaves the product geometry open. For this case select Allow extra final stereo and use one forward level. The model can show a more specific product but must preserve every configuration that you supplied. The extra detail is permitted only at the final arrow.")
text("Inspect Compatible final stereoisomers in the selected step. Choose one in Structure, click Set exact target and run Compare routes again. This keeps your inventory and checks the more specific target with exact stereo enabled.")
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
sub("Check the coupling partner")
text("In Retro → Compare routes load Couple an aryl iodide. Inspect the actual iodide used instead of the example bromide from the reverse rule. Prepare a boronate partner uses diboron from stock to make an aryl pinacol boronate (Bpin) before coupling. Hydrolysis to an aryl boronic acid is also modeled.")
text("In Search limits & strategy enable Review competing products (review_competition=True). Read the competition table: co-products form together; alternative sets are other outcomes. Unranked means the model has no preference. Prefer fewer competing steps (prioritize_selectivity=True) ranks fewer disfavored steps, then fewer steps with alternatives, after stereo and stock checks. Coverage varies by rule; this is not a yield prediction.")
text("In Compare routes, load Move a terminal double bond. The model moves the double bond of pent-1-ene one position along the chain. It lists both E and Z pent-2-ene without choosing a major product. A matching route can involve a mixture or further migration.")
story.append(snippet('''shift = octk.reaction_outcomes("C=CCCC", "terminal alkene isomerization")
print(shift["outcomes"])
print(shift["major_outcomes"])'''))
text("Now try Predict reaction with 2-bromobutane, sodium ethoxide and heat. The model favors an internal double bond. That is a preference for its position. The geometry_options column illustrates E and Z without selecting either. These drawings are not used as exact products in later steps.")
text("Compare c1ccccc1CC(Br)c1ccccc1 with NaOEt at 80 °C. Either adjacent CH2 hydrogen can align opposite bromine by rotation. The model includes both E and Z stilbene as products. It can favor the elimination pathway without preferring one geometry.")
text("Isotope labels: terminal alkyne rules that assume an implicit hydrogen skip an end labelled with [2H]. This reflects limited isotope tracking, not chemical inertness.")
story.append(snippet('''r = octk.predict_reaction("CC(Br)CC", "NaOEt", temperature=80)
print(r["candidates"][["rank", "products", "geometry_options"]])'''))
sub("Compare local AI suggestions with your inventory")
text("Read proposal_status in ai_review. Connected routes use every step in order. Compare required_stock with missing_stock. Exact stock and all_steps_replayed answer separate questions. A replayed AI suggestion still needs to meet the planner's step, protection and carbon limits.")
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
    text("CHMB41: try CC(Br)C(C)C with EtOH in Generate mechanism. Compare direct capture, a 1,2 hydride shift and elimination. For a ring closure use OCCCC=C with Br2. Partial means some alternatives or stages have no arrow replay. NaSMe and NaSPh illustrate backside attack.")
    text("In Generate mechanism select NaCN. In the favored path cyanide attacks carbon 10 from behind. Oxygen stays on carbon 9 and gains a proton at workup. The locked chair favors two axial groups pointing in opposite directions. Carbon 10 inverts in space even though its R/S label stays the same.")
    story.append(snippet('ring = "C[C@@]12CCCC[C@H]1CC[C@@H]3[C@H]2O3"\nflow = octk.generate_mechanism(ring, "NaCN", show=False)\nprint(flow["steps"][["path", "rank", "action", "verified"]])'))
    text("Replace the substrate with C[C@H]1[C@H](CC)O1. Both paths can be verified but the flexible molecule lacks the locked chair used to rank them. Try NaN3 for azide attack.")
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
    "By default supply complete NMR lists. Matching uses each peak once and penalizes missing signals, extra signals, out-of-range shifts, integration and splitting differences. Lower is better. Check all leaders even if top limits the displayed table. Overlap or exchange may hide real signals. An IR match is supporting evidence, not a unique assignment."
)
def interactive_spectroscopy():
    sub("Investigate an unknown in Spectra")
    text("Open Spectra → Compare unknowns. Start with the ester and click Compare structures. Choose an Assignment to highlight its atoms and peak. Compare a runner-up under Inspect structure. Download assignments saves the displayed table. Reproduce in Python gives the exact inputs. Predict this structure opens the original prediction tools.")
    text("Try the DEPT-135 investigation. Delete the minus sign to see a tie. Restore it to identify a CH₂ carbon at 65 ppm. Enter + for CH or CH₃, - for CH₂, 0 for absent and ? for unchecked, in carbon list order. Allow partial NMR lists when other peaks were omitted.")
    story.append(snippet("""fit = octk.solve_spectra("C3H8O", c_nmr=[65], dept135=[-1],
                         partial=True, candidates=["CCCO", "CC(C)O"])
print(fit["leaders"], fit["assignments"])"""))
    text("Number peaks starting at 1 in each input list. COSY 1 3 links two proton signals. HSQC 1 1 links a proton directly to carbon. HMBC 2 4 looks two or three bonds away. The calculator can change a tentative assignment to fit the links. A limited result means the assignment search hit its bound or aromatic grouping is ambiguous with cross-peaks.")
    story.append(snippet("""fit = octk.solve_spectra("C4H8O2", h, [14, 21, 60, 171], [1740],
    candidates=["CCOC(C)=O", "CCC(=O)OC"], dept135=[1, 1, -1, 0],
    correlations=[("COSY", 1, 3), ("HSQC", 1, 1), ("HMBC", 2, 4)])
print(fit["leaders"])"""))
    sub("What did you actually observe?")
    text("Choose the CHMB42 alcohol example. Two candidates fit the listed IR bands. If you inspected the terminal alkene pattern and found it absent, select it under Checked absent. Compare again. The unsaturated alcohol now has a conflict. This is supporting evidence only. A blank field means no observation.")
    story.append(snippet("""bands = [3320, 2950, 1050]
print(octk.ir_compare(bands, "C=CCCO", absent=["terminal_alkene"])["conflicts"])
fit = octk.solve_spectra(ir=bands, candidates=["C=CCCO", "CCCCO"],
                         absent=["terminal_alkene"])
print(fit["leaders"])"""))
    text("Other absence keys: aromatic, carbonyl, broad_oh, nitrile, terminal_alkyne, aldehyde_ch and nh. Use Blank investigation with one candidate SMILES per line, or send a drawing from Draw → Spectroscopy · Add candidate. Supply a formula only when every candidate should have that formula.")
    text("Peak viewer accepts two pasted CSV or tab-separated columns: position and positive intensity. Click Plot peaks. Use peak list replaces that NMR or IR list and clears dependent links. For protons, use integrated H counts, not line heights. MS is view-only. Enter neutral monoisotopic mass in Da for a comparison, not the m/z of an adduct.")
    sub("See proton splitting")
    text("Select 1H in Peak viewer. Enter ppm, H count and optional splitting. Try 1.25,3,t for a triplet or 4.12,2,q for a quartet. Select Highlight row and click Plot peaks. Count the lines in the expanded views: 1:2:1 and 1:3:3:1. Each expansion is scaled separately. The plot uses illustrative J values of 7 Hz and, for compound patterns, 2 Hz. Unknown splitting shows only the center. Use peak list transfers the splitting labels.")
    sub("Read an infrared trace")
    text("Select IR in Peak viewer. Each spectrum keeps its own inputs. Ethanol shows a broad O–H trough near 3370 cm⁻¹. Choose 2-Butanone and click Load IR example. Look for a sharper C=O trough near 1715. Lower transmittance means stronger absorption. The horizontal scale expands below 2000 cm⁻¹.")
    text("For a simulated curve paste wavenumber (400–4000 cm⁻¹), relative absorbance and optional full width at half maximum in cm⁻¹. Try 3370,87,325 for a broad band. The default width is 22 cm⁻¹. For instrument data choose Measured trace (%T) and paste wavenumber and percent transmittance. Points are connected without broadening. For a structure-based teaching estimate try:")
    story.append(snippet('octk.ir_spectrum("CCO")'))
    story.append(snippet("""fit = octk.solve_spectra(candidates=["CCCl", "CCCCl", "CC(Cl)C"],
                         mass=78.023628, ppm=5)
print(fit["leaders"])  # isomers have the same mass"""))
    sub("When an OH coupling is resolved")
    text("In Index → predict_h_nmr uncheck equal_j. Enter measured (atom, atom, J in Hz) triples for adjacent H-bearing atoms. Atom indices start at zero. Include all resolved partners of each listed site. These measurements replace the default splitting at those sites. At atom 6 two equal couplings give a triplet. The OH now gives a doublet instead of an exchange label.")
    story.append(snippet(r'''enol = r"CC(=O)SC/C=C\O"
print(octk.predict_h_nmr(enol))
print(octk.predict_h_nmr(enol, couplings=[(4, 5, 8), (5, 6, 6), (6, 7, 6)]))'''))
interactive_spectroscopy()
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
    "In Index, open predict_reaction and select Wittig. A simple unstabilized alkyl ylide often favors Z under salt-free conditions. Carbonyl- or nitrile-stabilized examples often favor E. A methyl/formyl ylide gives both candidates without a ranking."
)
story.append(snippet('step = octk.reaction_outcomes("CC=O", "Wittig reaction", second=ylide)\nprint(step["outcomes"])'))
text("Each group contains the alkene and phosphine oxide. C/C=C/C is E and C/C=C\\C is Z. CC=CC leaves geometry open for a target drawn without stereochemistry. It is not a third isomer. To carry the Z alkene forward in multistep_synthesis, use select={1: r'C/C=C\\C'}.")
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
def advanced_examples():
    sub("Read an atom table")
    text("In Index select hybridization, type C=C=C and enable return_details. The middle carbon is linear (sp); each end is trigonal planar (sp2). These are ideal orbital arrangements. Lone pairs can be delocalized. For nonaromatic carbon, hetero_bond_order adds bond orders to atoms other than carbon and hydrogen.")
    story.append(snippet("""print(octk.hybridization("C=C=C", return_details=True)["atoms"])
octk.functional_groups("OC1OCCC1")
octk.reactive_sites("CC(=[NH2+])C")
print(octk.predict_h_nmr("O=C1C=CC(C)(C)C1"))"""))
    text("Look for one hemiacetal, an electrophilic iminium carbon and two vinyl doublets, respectively. The splitting model assumes simple first-order coupling.")
    sub("Conjugation, tautomers and ring opening")
    text("In Index choose conjugation and enable return_details. Each list contains the atom indices of one connected system. For tautomers, inspect the possible structures without assuming they are equally abundant.")
    story.append(snippet("""print(octk.conjugation("C=CC=CCCC=CC=O", return_details=True)["systems"])
print(octk.tautomers("O=c1cccc[nH]1", return_details=True)["smiles"])
print(octk.predict_c_nmr("O=C1C=C([O-])CC(C)(C)C1"))
r = octk.predict_reaction("O=C1OCCCC1", "Grignard", second="C[Mg]I")
print(r["candidates"][["products", "changes"]])"""))
    text("Look for five carbon environments in the symmetric enolate. In the lactone example, follow ring opening to the keto alkoxide, a second addition at the new ketone, then protonation to give a diol.")
    sub("Optical rotation and mirror images")
    text("Open Index, choose optical_rotation and run the example. Use reference specific rotation, cell length in dm and concentration in g/mL. Halve the concentration to 0.05: the predicted angle changes from -12 to -6 degrees. Keep the solvent, temperature and wavelength fixed. R/S does not tell you the rotation sign.")
    story.append(snippet("""print(octk.optical_rotation(-60, 2, 0.1))
forms = octk.stereoisomers("CC(O)C(O)C", return_details=True)
print(forms["enantiomer_pairs"], forms["self_mirrors"])
print(octk.predict_h_nmr("CCCC[N+](=O)[O-]", equal_j=True))"""))
    text("Find one mirror pair and one self-mirror in the diol. In proton NMR, use equal_j only when the measured vicinal couplings are similar. Compare the two middle methylenes with the option off.")
    sub("Compare direct and conjugate attack")
    text("In Index open generate_mechanism. Enter O=C1C=CCC1 and NaBH4. Follow the first path to an allylic alcohol. In the other path hydride attacks the beta carbon, giving an enolate and then a saturated ketone after workup. Verification checks electron bookkeeping and the product, not which path wins.")
    story.append(snippet("""paths = octk.generate_mechanism("O=C1C=CCC1", "NaBH4", show=False)
print(paths["steps"][["path", "action", "verified"]])
print(octk.reaction_outcomes("Clc1ccncc1", "SNAr amination")["outcomes"])
print(octk.predict_reaction("COc1ccccc1", "Na/NH3")["candidates"].products)"""))
    sub("Which face does hydride attack?")
    text("In Index open generate_mechanism. Select NaBH4, enter CCC(C)=O and check enumerate_faces. The flat ketone has two faces. Follow each through workup. The two alcohols are mirror images; neither is favored here. Incoming H has lowest priority, so Re attack gives S and Si attack gives R.")
    story.append(snippet("""paths = octk.generate_mechanism("CCC(C)=O", "NaBH4",
                                enumerate_faces=True, show=False)
print(paths["candidates"][["hydride_face", "products", "rank"]])
print(paths["steps"][["path", "action", "verified"]])"""))
    text("Uncheck the box for an unspecified product. Now enter CCCCC(=O)[C@@H](Cl)CC. The existing stereocentre prompts both paths automatically. Polar Felkin–Anh control favors Re here. Change @@ to @ and compare. Verification checks electron moves and product identity, not the preference. The same checkbox is available in predict_reaction and reaction_outcomes.")
    sub("What changes when peroxide is present?")
    text("In Generate mechanism choose HBr, then enter C=C(C)C. Repeat with HBr/ROOR. A full arrow moves a pair of electrons; a fishhook moves one. In the favored radical path, Br attaches to the terminal carbon, leaving a more substituted radical. Follow H transfer to see Br radical regenerated. This starts after initiation.")
    story.append(snippet("""for reagent in ("HBr", "HBr/ROOR"):
    r = octk.generate_mechanism("C=C(C)C", reagent, show=False)
    print(r["candidates"][["products", "rank"]])
    print(r["steps"][["path", "action", "electrons_per_arrow", "verified"]])"""))
    text("Try HCl with CC(C)C=C. Compare immediate chloride capture with a hydride shift, where H travels with its bonding electrons. A verified path balances and reaches its candidate. It need not be preferred.")
    sub("Compare aldol products")
    text("In Index open reaction_outcomes. Select aldol addition, enter CCC=O and second CC=O, then check enumerate_faces. The reacting carbon becomes flat in the enolate. Compare the alpha substituent with beta OH along a zigzag chain. Same side means syn, opposite sides anti. Look for two of each. None marks an unspecified drawing, not a fifth isomer.")
    story.append(snippet("""r = octk.reaction_outcomes("CCC=O", "aldol addition", "CC=O",
                           enumerate_faces=True)
for row in r["ranked_outcomes"]:
    print(row["aldol_relative"], row["products"])
print(octk.reaction_outcomes("CC(=O)CC(O)C", "aldol dehydration")["outcomes"])"""))
    text("For dehydration look for E, Z and an unspecified drawing. For Claisen rearrangement enter C=C(OCC)OC(C(C)C)C=C(C)C with second blank. Compare geometry_options with enumerate_faces off, then switch it on to include both drawings. The chair model suggests E in this example.")
    sub("Compare Peterson eliminations")
    text("Open reaction_outcomes in Index. For this substrate, basic conditions remove groups from the same side (syn) to give Z. Acidic conditions remove them from opposite sides (anti) to give E. Change one @@ to @ to switch the results.")
    story.append(snippet("""substrate = "C[C@@H]([Si](C)(C)C)[C@@H](O)C"
for medium in ("basic", "acidic"):
    print(octk.reaction_outcomes(substrate, f"{medium} Peterson elimination")["outcomes"])"""))
    sub("Which group moves?")
    text("In Index open reaction_outcomes and choose Beckmann rearrangement. The group opposite the leaving oxygen moves to nitrogen. Reverse the slash before oxygen and compare the two amides. The pinacol model considers only carbon shifts. Curtius stops at the isocyanate.")
    story.append(snippet(r'''for oxime in ("C/C(=N/O)c1ccccc1", r"C/C(=N\O)c1ccccc1"):
    print(octk.reaction_outcomes(oxime, "Beckmann rearrangement")["outcomes"])
print(octk.reaction_outcomes("CC(C)(O)C(C)(C)O", "pinacol rearrangement")["outcomes"])
print(octk.reaction_outcomes("CC(=O)N=[N+]=[N-]", "Curtius rearrangement")["outcomes"])'''))
    text(r"In tautomers try CCC(C)=NNc1ccccc1. Compare both possible alpha-H shifts without assuming which form dominates. In predict_h_nmr try C/C=C\C(C)C. The vinyl protons couple to each other and to a methyl or methine, giving estimated dq and dd patterns.")
    sub("Compare rings and stereo assumptions")
    text("The toolkit samples 443 of 444 Clayden problems. A check can test one supplied intermediate or equation. For a ring-size comparison, use reaction_outcomes in Index. Supply the radical shown here. Both pathways include hydrogen capture, without ranking their rates.")
    story.append(snippet('''radical = "C=CCCC[C](C#N)C(=O)OCC"
for mode in ("5-exo", "6-endo"):
    print(octk.reaction_outcomes(radical, f"{mode} radical cyclization")["outcomes"])
print(octk.reaction_outcomes("C[C@H]1C=C[C@H]1CC", "4pi ring opening")["outcomes"])
print(octk.reaction_outcomes("CC(=O)Cl", "Stille coupling", "C[Sn](C)(C)/C=C/CC")["outcomes"])'''))
    text("Thermal opening of the cis cyclobutene gives E,Z or Z,E. Change one @ to @@ to try the trans case. In the Stille example the vinyl group changes partners while keeping its geometry.")
    text("In Index open tautomers and turn on return_details. Compare vitamin C with retain_stereo on and off. The default may remove a label if another form makes that centre planar. Retention assumes no epimerization at centres that stay tetrahedral.")
    story.append(snippet('''vitamin_c = "OC[C@H](O)[C@H]1OC(=O)C(O)=C1O"
forms = octk.tautomers(vitamin_c, retain_stereo=True, return_details=True)
print(forms["note"], forms["smiles"])'''))
    sub("CHMB41 and CHMB42 practice")
    text("Open octk.dashboard('CHMB41') or use a book button in Menu. Choose Course topic, then Example. Predict what will happen before you click Run tool. Open Check your reasoning for the original explanation. Change an input, run again, then use Restore example to undo your edits.")
    text("CHMB41 has 23 examples. Try chapter 9 and compare the substitution and elimination pathways. CHMB42 has 27 examples. In Midterm review, choose Spectral unknowns and 2013 Q11. How can six carbons produce only two carbon signals? Open Python example to copy the calculation.")
    sub("Practice and timed exams")
    text("Run octk.dashboard('Exams'). Choose a course, chapter and difficulty. Each course has twelve original questions. Try CHMC42 chapter 28 at Intermediate. Choose Start session, then Hint if needed. Enter SMILES or choose Draw answer and Use drawing. Submit answer checks the structure including stereochemistry.")
    text("Timed exam hides hints and explanations until grading. Submit each answer before time expires. Unanswered questions count as missed. Finish to see chapter scores and use Retry missed for untimed practice. Enable Remember on this computer to keep completed progress across restarts.")
advanced_examples()
sub("Use the CHMC42 course tools")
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
    "course_checks() tests original revision cases. Dashboard → Advanced → Validation includes the Chemistry Online exercises. These tests do not grade written reasoning. Check kernel and version if a tool is missing. For notebook export, save the starter after running the tagged cell and supply its path. Online examples need network access. The following examples assume import organic_chemistry_toolkit as octk."
)

section("Spectroscopy and synthesis  /  worked examples")
text("Windows: If Application Control blocks rdBase, see Windows: run and restart JupyterLab in Ubuntu. If it blocks only rdFMCS.pyd, upgrade to 1.8.1 or later and restart the kernel. Only common_structure and structure_difference need that extension.")
text("Open Settings → Check installation to compare the Python path with your notebook kernel. From a checkout, python tools/check_install.py works even if toolkit import fails. The separate rdFMCS probe is optional.")
sub("Identify an unknown from an image")
text("Spectroscopy → Read image → Try carbon example → Extract peaks. Check 171, 60, 21 and 14 ppm against the marked carbon spectrum. Correct the list, then Send to unknowns. This starts a new investigation unless you choose to keep other evidence.")
text("Enter neutral exact mass 88.05243 Da. Choose Find CHNO formulas, then Use formula for C4H8O2. Enter these proton signals, one per line, as ppm, splitting and absolute H count:")
story.append(snippet("1.25 t 3\n2.05 s 3\n4.12 q 2"))
text("Compare structures favors ethyl acetate. The triplet and quartet suggest an ethyl group; the downfield quartet is consistent with CH2 bonded to oxygen. Check the 3 H singlet against an acetyl methyl. Read Evidence and next checks for conflicting signals and follow-up experiments. Small neutral single-N structures with at most one O are also searchable: up to six heavy atoms for zero or one degree of unsaturation, five for two. No zwitterions or bicyclics.")
text("For PNG, JPEG or PDF choose Preview file. Crop a single linear plot without labels, setting the pink edges at known ticks. Enter both axis values in that order. Select downward peaks for IR transmittance. Check grid lines and missed peaks. Changing calibration resets edits. Combine multiplet lines into centres yourself; heights are not integrals. Send EI peaks to Overlay only: an ion m/z need not equal the neutral mass.")
text("For a faint printed IR curve, try Thin scanned IR trace. Exclude text and borders first. It bridges small gaps but can suppress narrow bands. Compare the positions with printed values before transferring.")
text("For a faint trace try Ink contrast 75; 0 restores automatic detection. Look beyond the outermost numbered ticks for other peaks. For an IR wavelength plot choose the printed unit (micrometres or nanometres) and calibrate in that unit. Positions convert to inverse centimetres after extraction. Download out-of-range positions as CSV. Read sections with different scales separately.")
text("For two linear sections sharing a labelled junction, select IR, inverse centimetres and Read split IR scale. Turn off crop extrapolation and read the axis. Check the junction and both endpoints. Fewer than three numbered intervals per side? Uncheck split mode and read one section at a time.")
sub("Review a proton image")
text("For apparent J estimates enter the proton frequency before Suggest groups. Zero means unknown. A spacing of 0.0175 ppm at 400 MHz gives 7 Hz. A tentative dd may also be two doublets. Check individual lines; unresolved patterns and solvent overlap can prevent a reading.")
text("If a peak lies outside the numbered ticks on a straight scale, first set the horizontal crop to include it. Check Keep my horizontal crop and click Read horizontal axis. Verify extrapolated positions near the edges.")
text("For a warped NMR scan, crop one trace just above its printed axis. Set the two edge pixels and ppm values (high to low). Find intermediate ticks uses the marks below the crop and your endpoints, not the digits. Check the pink marks. Edit Interior ticks with one full-page pixel and ppm pair per line from left to right, excluding endpoints. Clear to use a straight scale. Try carbon example, then Find intermediate ticks: 250 160 means pixel 250 marks 160 ppm. Click Extract peaks.")
text("After Preview file choose 1H and Read horizontal axis. Verify the pink edges and tick values, or set them manually. Crop vertically to exclude labels but keep the original page intact. Extract peaks, choose the solvent, optionally flag water and click Suggest groups. Check the component lines and tentative splitting. Recheck any omitted signal that may overlap solvent. Use a smaller line gap if unrelated peaks merge.")
text("Printed integrals are relative areas. If a known 2 H signal reads 1.92, enter 0.96 as Area per 1 H. Use selected groups replaces the draft. A count is suggested only within 0.2 H of a positive integer. For example, 7.28 d ? needs a count before solving; 7.28 ? 2 has a known count but unknown splitting. Restore raw lines undoes grouping. Overlay accepts positions alone.")
sub("Compare predicted and reported spectra")
text("The optional extension in benchmarks/v1110/shifts.py fits broader groups for rare environments. In Overlay click Load extended V2 if detected, or enter the JSON path and select V2 pooled. Local v2 pooled shell means a related-site estimate without a solvent correction.")
text("After Compare positions, select a predicted NMR line or an atom in the linked diagram. Use the selector for overlapping sites. For an optional V2 model trained with benchmarks/v190/shifts.py, supply its JSON and choose V2 pooled or a solvent. Check method for fallback estimates. Average errors improved on held-out data but worsened on the small D2O handbook panel.")
text("For reported data, open Spectra → PubChem spectra, enter Ethanol or its CID 702 and click Fetch and plot. Choose a record and run again. Check the source, field and solvent before comparing positions. Peak intensities are not proton counts. Mass lists show only the reported top peaks; some compounds have links but no numeric data.")
text("Check Compare 1D NMR with prediction to see a mirror plot for the same CID. For offline practice open Overlay, enter CCO, choose 1H, enter 1.17, 3.64 and click Compare positions. Predictions point up. Observations point down. Enter 1 under Highlight row and rerun to see the atoms. After Run template, choose a Product or intermediate and click Predict spectra to use that structure.")
text("Positions pair at most once within the chosen tolerance. Mean distance covers matched positions only. Extra lines can be multiplet components. Exchangeable H sites stay unpaired. These are tentative matches, not experimental atom assignments. Leave Shift model JSON blank for rules or enter a local model built with benchmarks/v180/assigned.py. Support counts training structures. Separate CH₂ estimates do not identify which H is which.")
text("For IR or EI, type positions in cm⁻¹ or m/z, or leave the list blank and supply a local numeric JCAMP-DX file. IR uses evenly spaced XYDATA, a 5% prominence cutoff and a free O–H estimate for gas samples. EI uses a PEAK TABLE. Verify ionization and identity. Single cuts give possible ions, not intensities.")
sub("Compare two protons on the same carbon")
text("Spectra → Coupled CH₂ → Simulate fragment. A and B are on one carbon and X on the next. Try 100 then 600 MHz. Dotted lines mark supplied shifts. The trace includes only these three spins; other partners are omitted. The example uses H6a, H6b and H5 from Qin and Yu, Alkaloids, compound 2-1-1 (D₂O), with assumed negative geminal and positive vicinal coupling signs. Use Export HTML to keep the settings and plot.")
text("To use a fitted model instead, supply a local GISSMO spin_simulation.xml file containing one unsplit matrix of 1–8 protons. This replaces A/B/X and J values. Set field and linewidth and rerun. The plotted trace is a simulation, not the original measurement.")
sub("Read an alcohol spectrum")
text("Spectra → Predict from structure: enter CCO. CH₃ is a triplet and CH₂ a quartet. The OH proton often exchanges too fast for resolved coupling. In the carbon drawing + shifts view, equal stick heights are schematic, not integrals.")
text("To try slower exchange, open predict_h_nmr in Tool index, leave equal_j off and enter the triples below in couplings. They give two neighboring atom numbers (starting at zero) and J in Hz. The CH₂ pattern now contains a quartet of doublets. The spacings are supplied; the positions are still illustrative.")
story.append(snippet('''import organic_chemistry_toolkit as octk
print(octk.predict_h_nmr("CCO", couplings=[(0, 1, 7), (1, 2, 5)]))'''))
text("On a selected CDCl₃ development panel, 28 proton and 38 carbon shifts fall within the estimated ranges. Average absolute shift errors are 0.148 and 6.804 ppm respectively. Source: Gottlieb et al., DOI 10.1021/jo971176v. These are broad teaching ranges, not fitted spectra.")
sub("Which molecule opens the bridge?")
text("In Reactions, use CC=C with Br2. Water gives a halohydrin. Methanol gives a haloether and halide can compete. The bridge blocks one face, so the nucleophile attacks from the opposite face. Follow numbered arrows together within a step. Compare the two mirror products before choosing one.")
story.append(snippet('''flow = octk.generate_mechanism("CC=C", "Br2", solvent="MeOH", show=False)
print(flow["steps"][["path", "action", "arrow_guide"]])'''))
sub("Work backward and check the geometry")
text("Compare routes → Recover alkene from a bromoether → Load route example. Switch stock from E to Z: anti addition gives the wrong relative configuration. Methanol supplies the extra carbon, so tracing all carbon to the alkene alone also fails.")
story.append(snippet('''r = octk.plan_retrosynthesis("CO[C@@H](C)[C@@H](C)Br", ["C/C=C/C"],
    max_steps=1, stock_only=True, show=False)
print(r["status"], r["steps"][["reaction", "check"]])'''))
sub("Save your drawings and report")
text("Draw & name → Use drawing → Name structure. Try COCC (methoxyethane). Save structure adds it to your library. Under Structure projects add notes, choose Save project, then download the JSON. Open file merges saved structures and replaces the active drawing and notes. It also accepts a single .mol file.")
text("Run a calculation, export HTML and open the file in a browser. Choose Print / Save PDF, select Save as PDF and check the preview. Keep HTML for interactive 3D models; PDF is static.")

section("Dashboard field guide")
text(_instructions)
text("Find the screen below, or search this PDF for a function name. Each function entry includes its example and parameter definitions.")
for screen, fields in _fields.items():
    sub(screen)
    for label, meaning in fields.items():
        story.append(Paragraph(f'<font name="Strong">{escape(label)}</font> — {escape(meaning)}', small))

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
            _parameters(r.function, func),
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
for name in tools.function:
    for key, status, meaning in _parameters(name, getattr(octk, name)):
        assert "".join(f"{key} ({status}) — {meaning}".split()) in content, (name, key)
assert len(reader.outline) == len(links) + 1
print(path.name, len(pages), "pages;", len(tools), "functions;", len(links), "links")
