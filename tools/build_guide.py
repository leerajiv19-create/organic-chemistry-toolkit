"""Build the package PDF from the installed API, examples, and template registry."""

import argparse
import ast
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
    Image,
    KeepTogether,
    PageBreak,
    Paragraph,
    Preformatted,
    SimpleDocTemplate,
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
text("New to Jupyter? Install and launch JupyterLab in the same environment, then choose Notebook → Python 3 in the browser.")
story.append(snippet('python -m pip install "jupyterlab>=4,<5"\npython -m jupyterlab'))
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
    r"```(?:bash|sh|python)\n(.*?)\n```", android, re.DOTALL)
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
text("In Draw & name, tap Clear and Single. Drag to draw a bond. Tap an end carbon to extend it, then tap O and the new end to make ethanol. Choose Use drawing, then Name structure. Swipe along the tool row for Pan, Undo and zoom. Scroll the notebook outside the canvas. Touch controls are included in 1.11.8.")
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
    text("In Reactions > Predict, use CC1CO1 with NaOEt in EtOH. Explain selected path shows terminal attack before aqueous workup. Try HCl or HBr and compare both attack sites. Enter water to include competing diols, or use H2O/H+ for hydrolysis. No site ratio is assigned. With CC(C)=O or CC(C)C=O, secondary amine/H+ and partner CNC, follow the final alpha hydrogen transfer. Prediction-only reagents such as PCC and mCPBA can give products without arrow replay.")
    text("In Tool index > check_balance, turn on isotope_aware to count labels separately. Try reactants ['[2H]O[2H]'] and products ['O']. The [2H] delta is -2 because two labels disappear. The default element and charge check passes. Neither mode verifies label positions.")
    text("In Reactions → Predict enter CC[Mg]Br, leave Partner blank and type 1) pentan-2-one in THF 2) H3O+. Compare stereochemistry varies only the new alcohol center. Water in stage one would instead quench the donor. Try COC(=O)[CH-]C(=O)OC with butanal: the immediate alkoxide stays negative until protonated.")
    text("Net steps: try CCC(C(=O)O)C(=O)O with heat and count the carbon in CO2. For C1CCCN1C1=CCCCC1 with butanoyl chloride then hot aqueous acid, each diketone comes with a protonated amine. These net products do not establish an elementary mechanism or a preferred face.")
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
    text("For alkylamine/SNAr try Fc1ccc([N+](=O)[O-])cc1 and partner CCN. Find the nitrogen that adds to the ring and the second amine acting as base. For secondary amine/H+ try CCC(C)=O and CNC. Removing H from one side of the iminium ion gives a terminal alkene. The other side gives E and Z alternatives. All three paths regenerate acid.")
    text("Try C[C@H]1[C@H](CC)O1 with H2O/H+, MeOH/H+ or EtOH/H+. Watch the attacked carbon invert. For C1CCC2OC2C1 with H2O/H+, compare the two mirror-image trans diols from the assumed cis-fused epoxide.")
    text("For CC1(C)CO1 with MeOH/H+ or EtOH/H+, compare both paths. The solvent attacks the protonated epoxide, then another solvent molecule removes a proton.")
    text("Try CC(=O)Cl with acyl chloride + nucleophile and partner NCCO. Nitrogen gives an amide; oxygen gives an ester. Triethylamine captures acid. Later acyl transfer is possible. For OCCC(O)C compare PCC or Jones at one site with PCC (excess) at both sites. Protect the other alcohol if you need selective oxidation.")
    text("In Predict, try [18OH]CC=CC(O)C with MnO2. Both alcohols are next to the double bond. Oxidation on the left puts oxygen-18 in the aldehyde. Oxidation on the right gives a ketone and leaves the label on the alcohol. Compare these single-site alternatives without assuming a preference. Independent review checks the carbonyl site and isotope placement, not individual electron transfers on the manganese dioxide surface.")
    text("In Predict, try C/C=C/[13C](=[18O])C[C@H](OC)C with Luche. The carbonyl becomes an alcohol. Follow carbon-13 and oxygen-18 and check that the existing alkene geometry and remote stereocentre survive. The new alcohol centre has no assigned face. The partial stereo result reflects that uncertainty.")
    text("Replay the same Luche example. Hydride adds to the carbonyl carbon while the pi pair moves to oxygen. Workup then protonates oxygen. The formal drawing omits cerium coordination and actual boron speciation.")
    text("Try a ketone with two different alpha positions. Compare C-alkylation at each site in cold dry THF. Isolate the neutral ketone after aqueous workup before adding borohydride. The drawing retains later reagents for atom tracking. No site or face is ranked.")
    story.append(snippet('import organic_chemistry_toolkit as octk\nflow = octk.generate_mechanism("CCC(C)=O",\n    "LDA then alkyl halide then water then NaBH4",\n    second="CCBr", solvent="THF", temperature=-78, show=False)\nprint(flow["steps"][["path", "action", "independent_electrons"]])'))
    story.append(snippet('import organic_chemistry_toolkit as octk\nflow = octk.generate_mechanism("C/C=C/[13C](=[18O])C[C@H](OC)C", "Luche", show=False)\nprint(flow["steps"][["action", "independent_electrons"]])'))
    story.append(snippet('import organic_chemistry_toolkit as octk\nr = octk.predict_reaction("C/C=C/[13C](=[18O])C[C@H](OC)C", "Luche", show=False)\nprint(r["candidates"][["products", "rank"]])\nprint(r["audit"]["independent"][0]["isotope_positions"])'))
    text("A full page with a single reaction can also request its major product. One candidate alone does not prove selectivity. For butanal and methylamine, E puts the carbon groups on opposite sides of C=N. Both geometries remain possible.")
    text("Choose Explain selected path to follow one product, or Show mechanisms for all routes. Paths start at 1, atoms at 0. Below, compare nearby chloride attack in path 1 with remote attack and a shifted double bond in path 5. Both start from the same allylic ion. With HCl/FeCl3 the arrows omit iron coordination and turnover.")
    story.append(snippet('''for number in (1, 5):
    flow = octk.generate_mechanism("CC1=CCCC=C1", "HCl (kinetic)",
                                   path_number=number, show=False)
    print(flow["steps"][["path", "rank", "action", "after"]])'''))
    sub("Play and export a mechanism")
    text("In Reactions, enter CC(=O)O with Typed reagent EtOH, H+, heat. Leave Partner and Solvent blank. Predict reaction, then Explain selected path. Use Play, Next step, Previous step or the Arrow step slider. Compare arrows on the left with the result on the right. Show mechanisms loads all supported routes; Replay path selects one.")
    text("Expand All mapped fragments. Drawing atom 0 is SMILES map :1. Track the ethanol oxygen into the ester. Water shuttles protons and hydronium returns. Export CDXML creates an editable download of the selected replay, including intermediates. Partial paths include only replayed steps.")
    text("Try CCOC(C)=O with H3O+, heat. Water now attacks and ethanol leaves. With NaOH/H2O (excess) instead, one hydroxide is consumed per ester and the carboxylate remains until acid workup.")
    text("Try NCCO with Ac2O (excess), pyridine. Follow the two acetyl transfers to nitrogen and oxygen. The amide nitrogen does not react a second time. For C=C(C)C=C with pent-2-yne, compare two ring products. One alkyne pi bond remains. A formal product does not guarantee easy conversion.")
    text("For COC(OC)CC enter Treat the acetal with dilute hydrochloric acid in excess water. Look for propanal and two methanol molecules. Follow the seven steps to see where the carbonyl oxygen comes from. In other questions, asking for a major product does not break a tie.")
    text("Try CCOC(C)(OCC)CC with H2O/H+ in water. Both ethoxy groups leave as ethanol and the carbonyl returns. Compare CC(=O)CCC1OCCO1 with NaBH4 in EtOH: only the exposed ketone is reduced. The acetal stays intact under these mild conditions.")
    text("Try CCC=C with O3; Me2S; give all products with counts. Only the first two clauses are reaction stages. Look for one propanal and one formaldehyde. In Python, inspect result['context']['conditions'] and result['context']['instructions'] to check the split.")
    text("For CCC=O try 1) EtMgBr (1.15 equiv), dry THF, 5 °C, 0.3 M, 45 min; 2) NH4Cl(aq). Ethyl adds before aqueous workup, giving pentan-3-ol. Enter time and molarity once. These describe the first stage and do not predict conversion.")
    text("Compare C=CCCC and C#CCCC with 1) 9-BBN, THF; 2) H2O2, NaOH(aq). Look for pentan-1-ol from the alkene and pentanal from the alkyne after enol tautomerization. These are net products only.")
    text("Try CCCCC=O with: Add ethylmagnesium bromide to the depicted aldehyde in dry ether followed by water. Draw the product. Check that water appears in stage 2. The product is heptan-3-ol; either configuration can form.")
    text("Try CC[C@H]1CO1 with 1. LiAlH4, dry ether; 2. H2O. Hydride attacks the terminal ring carbon. Water then protonates oxygen. The other ring carbon retains its configuration.")
    text("Leave fixed temperature blank. For CCCC=O enter EtMgBr in dry ether from 4 °C to room temperature for 20 min followed by water. Conditions and evidence shows stage 1 warming. Stage 2 gives hexan-3-ol. This records a change, not a rate. Starts from 0 to below 18 °C are supported for selected Grignard, borohydride and hydroboration reactions.")
    text("Try 1) EtMgBr, dry THF, 3 °C to 24 °C; 2) NH4Cl(aq), 19 °C. The first stage ends at 24 °C; the quench is at 19 °C. Both temperatures must be in the supported ambient range of 18 to 25 °C.")
    text("For CCC1OCCO1, H3O+, excess water, heat displays propanal and the released ethylene glycol. For CCC(=O)Cl, excess NH3(aq) gives an amide candidate. Excess is not a concentration; hydrolysis competition is unresolved.")
    text("Enter CC=O once, clear Typed reagent and choose self-aldol addition. Leave Partner blank: a second copy is supplied. Step 3 gives CC(O)CC=O. Type NaOH, heat and predict again. Step 4 removes an H beside the carbonyl before hydroxide leaves in step 5 (E1cB), giving CC=CC=O. No E/Z preference is assumed.")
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
    text("In Predict from structure choose the proton drawing and shifts view. Try c1ccc2c(c1)Oc1ccccc1O2. Two groups of four H give eight in total. The lower trace simulates coupling within each ring at 400 MHz using illustrative ortho, meta and para J values of 8, 2 and 0.5 Hz. Estimates use benzene substituent effects, local groups or range midpoints. A shared estimate does not prove equivalence.")
    text("Compare CCN, Cc1ccc(N)cc1 and CC(=O)NC. Look for NH in the table. An amide usually appears farther downfield (higher ppm) than an alkyl amine. The range is a guide. Solvent, concentration and hydrogen bonding can move NH and OH signals; exchange can hide them.")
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
text("In Predict, try CC[Mg]Cl with (2R)-2-methylbutanal then water. Compare stereochemistry: only the new alcohol center varies. For ring opening, use O=C1OCCC1 with ethylamine, heat. Nitrogen bonds to the carbonyl carbon, and the former ring oxygen becomes OH in the same molecule. Follow the three formal steps; proton shuttles are simplified.")
text("Try COc1ccc(C=O)cc1 with ethyl (triphenylphosphoranylidene)acetate. Compare the E and Z alkenes. The ester stabilizes this preformed Wittig reagent. E is usually favored under the assumed dry, salt-free conditions. No ratio is implied.")
text("In Predict, use CCC[C@H](C)[C@@H](O)CC with HCl. After water leaves, a neighboring hydrogen can move with its bonding electrons. Compare chloride capture before and after this shift. The rearranged chloride has two identical carbon chains, so its central carbon is no longer a stereocenter.")
text("Try O=CCc1ccccc1 with MeOH/H+. Explain selected path shows a hemiacetal at step three: one OH and one methoxy group. A second methanol gives the acetal with two methoxy groups. Removing water favors protection. With a carboxylic acid the same conditions can give a methyl ester instead.")
text("Try C1=CC=CCC1 with Br2 in CH2Cl2. Bromine can add at neighboring carbons or the ends of the four-carbon system as the double bond shifts. In Named template, reductive ozonolysis gives two fragments together. Dihydroxylation compares one addition with excess oxidant: each OH pair arrives on the same face of its own double bond.")
sub("Follow the charge")
text("Choose Synthesis → Synthesis Studio → Sequences and click Run sequence. PCC oxidizes ethanol to ethanal. Assume isolation and a change to dry solvent. CH3MgBr supplies methyl to the carbonyl carbon. The oxygen becomes negatively charged. H3O+ transfers a proton to give 2-propanol. The formal MgX+ countercharge is included in the balance check, not in the drawn organic fragment.")
text("Remove the last row and rerun: the alkoxide needs workup. One equivalent means one mole per mole of reactant. After two equivalents of Grignard, allow one proton equivalent for the alkoxide and another to quench excess reagent. A blank amount assumes enough. Net profiles do not estimate quantities or show every charged intermediate.")
text("Choose Compare both carbonyl faces, Load sequence, then Run sequence. Inspect branch switches drawings between the two configurations. Neither branch order nor a branch limit predicts abundance. Use Open in Workspace to edit a structure or Use as start to copy it without the old history.")
text("Load Protect OH and extend an alkene. TBS shields the alcohol. Compare both epoxides from mCPBA. After drying, C[Mg]Br adds methyl at the terminal carbon. Brief mild workup leaves TBS attached until TBAF removes it. Change Partner in step 3 to CC[Mg]Br for ethyl.")
text("Load Ester → isolated acid → amide. NaOH then HCl gives butanoic acid and ethanol. Isolate and dry assumes separation of the neutral product entered in Isolate SMILES. Keep CCCC(=O)O for the acid chloride step and then react with methylamine. Try water instead of DCM in step 3 to see why the branch stops. Isolation preserves the exact structure; it cannot supply a missing acid workup.")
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
sub("Read synthesis results")
text("In Synthesis > Compare reactions use CC(O)CC and the two default reactions. Set Product sets per reaction to 4 and run again to see but-1-ene. In Python use max_display=4. The table includes all sets. Unspecified CC=CC is for replay, not a third geometric isomer. Elimination products ranks substitution, not E/Z. The alpha and beta view counts from a carbonyl, not a halide.")
text("Plan a route numbers the steps by returned route and draws route 1. A network path table instead lists every option along the path. A search limit can hide alternatives. No restriction triggered does not guarantee a matching site. A stopped multistep report is exportable for review; check which step failed.")
section("Synthesis Studio")
text("Operation tells the toolkit what to do. Partner supplies a second molecule when the operation needs one. See Dashboard field guide in Contents for a worked example and every Studio field.")
text("In Synthesis select Synthesis Studio → Scheme. Choose a Studio example. Run example loads and solves it. Load example lets you edit first; Run synthesis solves your current work. Undo restores the previous scheme. Each M number identifies one molecule on the Freeform board. Saved projects remember drag positions. Older Linear projects open on this board too. Sequences keeps its own edits.")
text("Try Convergent ester. Click Run example and Apply scheme. Ethanol from bromoethane meets acetic acid from acetonitrile. Both branches must agree on the exact molecules used for esterification. Moving a node does not change the reaction order.")
text("Select a node, draw or type SMILES, and drag it or edit X and Y. Choose New or an existing arrow. Set the substrate, optional partner, product and operation, then click Set arrow. Supply the starts. Try ? for a gap or formula:C2H6O for an intermediate. Use Save project and download the JSON file. Open project restores a saved board.")
text("Select the ester and click Suggest routes to node. This searches from known starting nodes independently of your arrows. Without stock it suggests precursors. Compare cautions, branches and competing products. Open in Studio loads a route with exact steps; Undo restores your scheme. Search is bounded. Reuse does not track quantities.")
sub("Explore the 21 general examples")
text("Try Find the starting material, Formula clue and Fill two gaps. Compare Convergent ester with One alcohol, two products. In Two reducing agents compare the reagents. In Substitution or elimination, open Conditions and vary the temperature. Reagent profiles accept solvent and °C; fixed templates use their own conditions.")
text("Inspect SN2 inversion and Epoxide opening for stereo. Track carbons in Grignard addition and Nitrile chain extension. Try Hydroboration and oxidation, Protect a carbonyl, Beckmann rearrangement and Baeyer–Villiger migration. Compare alternative products. To edit using the main drawing workspace, send a drawing to Synthesis → Studio node.")
text("Advanced: in E/Z fork, choose different reductions for two portions of the same alkyne. In Double Grignard, follow the transient ketone between additions. Protect and extend and Masked aldehyde show why unprotected carbonyls interfere with Grignard chemistry. Build a biaryl prepares a Suzuki partner. In Convergent ketone prepare two branches separately, join and oxidize. These are reaction models, not experimental procedures.")
text("Double Grignard: click Run example. Under Inspect, select A2 and Replay arrow to see ester addition and methoxide loss. Replay A3 for the second methyl addition and protonation to a tertiary alcohol. Each replay uses local atom numbers. Acid enters only after both additions. The TBS mask is assumed to survive brief mild workup.")
sub("Compare disconnections")
text("In Retro, try Diversify final cuts. It shows distinct last operations and precursor combinations before repeats within each stereo and stock tier. Toggle protection to compare routes. Make intermediate requires a structure made and consumed; remove it from inventory.")
story.append(snippet('import organic_chemistry_toolkit as octk\nr = octk.plan_retrosynthesis("CCOC(C)=O", ["CCBr", "CC#N"],\n    stock_only=True, via="CCO", final_reaction="esterification",\n    diverse_cuts=True, show=False)\nprint(r["steps"])'))
text("In Retro, load Meet at a primary alcohol under Compare routes. Expand Search limits & strategy and change Search order from guided to learned. This experimental offline model uses generated examples to estimate distance from stock. It only changes which branches are tried first. Compare status and expanded at equal limits. Neither speed nor experimental success is guaranteed.")
text("Try hybrid under Search order to prioritize bonds often formed or changed in patent reactions. Each route still needs a forward match. For the ester below, read product_bond_edits as pairs of atom indices in forward_product, starting at zero. These are structural changes, not product preferences.")
text("Try bidirectional in Retro > Compare routes. Set one step and enter CCNC(C)=CC(C)=O from CC(=O)CC(C)=O; CCN. Both arms of a target bond must match available fragments before the proposed join is tested forward. The amine supplies two carbons, the diketone five. Use one stock entry per structural portion and exact stereo. A local model orders cuts but does not determine feasibility.")
story.append(snippet('import organic_chemistry_toolkit as octk\nr = octk.plan_retrosynthesis("CCNC(C)=CC(C)=O", ["CC(=O)CC(C)=O", "CCN"],\n    search="bidirectional", max_steps=1, max_nodes=30, carbon_stock=True,\n    review_competition=True, show=False)\nprint(r["steps"][["reaction", "input_portions", "traced_portions"]])\nprint(r["steps"].iloc[0].mapped_edits)'))
text("input_portions counts inventory entries from zero; None means a prepared molecule. traced_portions pairs each carbon's stock position with its original atom index. In mapped_edits, product_sites counts from zero. Bond records use one-based map numbers across the step inputs, followed by old and new bond orders. Zero means absent. Omitted atoms are absent from the main product. These edits are not a mechanism.")
text("Try CCOCCC from CC[O-].[Na+]; CCCBr. Keep sodium with ethoxide. Bromide leaves during ether formation; elimination to propene competes. Simple Na/K alkoxides and acetylides can displace an accessible primary halide or sulfonate. No preference is assumed.")
text("Why repeat a stock entry? Make the ester separately. Two ethyl groups are needed: one replaces methoxy and the next adds to the resulting ketone before workup. Compare one and two portions of ethyl bromide. portion_batches records both entries used in one Grignard preparation. Freeform expands repeated preparations into distinct arrows. Replan after editing to check quantities.")
text("Try CCN1CCC(CC)CC1 from OC(C)C1CCNCC1; CCO in four operations. Compare dehydration with preparation of the alkyl halide on a separate branch. Both feed amine alkylation. Hydrogenation then removes the remaining double bond. Review amine protonation and possible catalyst binding.")
story.append(snippet('import organic_chemistry_toolkit as octk\nr = octk.plan_retrosynthesis("CCN1CCC(CC)CC1", ["OC(C)C1CCNCC1", "CCO"],\n    search="bidirectional", max_steps=4, max_nodes=30, first_match=True,\n    carbon_stock=True, review_competition=True, show=False)\nprint(r["steps"][["reaction", "depends_on", "cautions"]])'))
story.append(snippet('import organic_chemistry_toolkit as octk\nfor copies in (1, 2):\n    r = octk.plan_retrosynthesis("CCC(O)(CC)CCC",\n        ["CCCC(=O)O", "CO"] + ["CCBr"] * copies, search="bidirectional",\n        max_steps=4, max_nodes=30, first_match=True, carbon_stock=True, show=False)\n    print(copies, r["found"], r["limited"])\n    if r["found"]:\n        print(r["steps"][["reaction", "portion_batches"]])'))
story.append(snippet('import organic_chemistry_toolkit as octk\nr = octk.plan_retrosynthesis("CCOC(C)=O", ["CCBr", "CC#N"],\n    search="hybrid", max_steps=3, max_nodes=50,\n    carbon_stock=True, show=False)\nprint(r["status"])\nif r["found"]:\n    print(r["steps"][["forward_product", "product_bond_edits"]])'))
story.append(snippet('import organic_chemistry_toolkit as octk\nfor order in ("guided", "learned"):\n    r = octk.plan_retrosynthesis("CCC=O", ["CCCOC(C)=O"],\n        search=order, max_steps=2, max_nodes=30, forward_depth=1,\n        carbon_stock=True, show=False)\n    print(order, r["status"], r["expanded"], r["limited"])'))
text("Need one route? Select Stop at first exact stock match under Search limits & strategy. This requires inventory, strict stereo and no target variants. The first match may not be the shortest. Use top=1 instead to compare routes and display the highest ranked one. Carbon tracing remains a separate switch.")
text("Where did the new carbon come from? In Retro > Compare routes enter CCCn1cc(C(=O)NN)c2ccccc21 from c1ccc2[nH]ccc2c1; CCCBr; NN; O=C(OC(=O)C(F)(F)F)C(F)(F)F. Use four steps, 30 nodes, one forward level and first exact stock match. Leave full tracing off initially.")
text("One arm of the anhydride attaches to a prepared indole. Hydrolysis removes the trifluoromethyl group. The carbonyl carbon stays. Look for 12 stock carbons and zero outside stock. Remove the anhydride and compare. Turn on full tracing to reject routes that need a carbon from an unlisted reagent.")
text("Why try a temporary group? In Retro > Compare routes enter NC(Cc1ccccn1)c1cccc(F)c1 from Cc1ccccn1; O=C1NC(=O)c2ccccc21; O=Cc1cccc(F)c1. Set four steps, 30 nodes and one forward level. Enable first exact stock match and full carbon tracing. Compare guided and hybrid. An alcohol forms first. Phthalimide supplies nitrogen, but all its carbons leave when the amine is released. The target does not specify stereochemistry.")
story.append(snippet('r = octk.plan_retrosynthesis("CCC=O", ["CCCOC(C)=O"],\n    first_match=True, max_steps=3, max_nodes=30,\n    carbon_stock=True, review_competition=True, show=False)\nprint(r["status"], r["found"], r["expanded"])'))
text("Which oxygen becomes the ether oxygen? In Retro > Compare routes, use COC(C)=CC(C)=O from CC(=O)CC(C)=O; CI; CC[O-].[Na+]. Choose one step and enable competition review. Keep the salt as one entry. In dry THF, ethoxide removes the middle hydrogen from the ketone before methyl iodide enters. Either carbonyl oxygen can bond to methyl. Carbon attack competes. Inspect both arrow paths; no product or E/Z preference is assigned.")
story.append(snippet('import organic_chemistry_toolkit as octk\nr = octk.plan_retrosynthesis("COC(C)=CC(C)=O",\n    ["CC(=O)CC(C)=O", "CI", "CC[O-].[Na+]"], max_steps=1,\n    carbon_stock=True, review_competition=True, show=False)\nstep = r["steps"].iloc[0]\nprint(step.conditions, step.ether_oxygen_origins)'))
text("The pairs (1, 2) and (1, 6) trace product oxygen 1 to either ketone oxygen. Use zero-based indices in the displayed canonical SMILES. The input list gives ketone, halide and salt; conditions gives the order of addition. This terminal model covers simple acyclic ketones and the shared site of 1,3-diketones.")
text("To make the ketone first, set Depth to 2. Use COC(C)=C(C)C(C)=O from CC(=O)CC(C)=O; CI; CC[O-].[Na+]; CI; CC[O-].[Na+]. The first methyl bonds to carbon. Fresh ethoxide removes the remaining middle hydrogen before a second methyl bonds to oxygen. Replay each attack. Freeform keeps the salt after | on each arrow but does not count portions.")
text("Click Replay arrows in Compare routes, or choose a solved arrow under Inspect and click Replay arrow in Freeform. Press Play transfer for proton removal. Switch to stage 2 to play halide capture. Drag the slider to compare the arrows and structures. The static diagrams follow the player.")
story.append(snippet('import organic_chemistry_toolkit as octk\nstock = ["CC(=O)CC(C)=O", "CI", "CC[O-].[Na+]", "CI", "CC[O-].[Na+]"]\nr = octk.plan_retrosynthesis("COC(C)=C(C)C(C)=O", stock,\n    max_steps=2, max_nodes=30, carbon_stock=True,\n    review_competition=True, show=False)\nprint(r["steps"][["reaction", "stock_slots", "product"]])\nprint(r["steps"].iloc[-1].carbon_portions)'))
text("Here stock_slots is (0, 1, 2) then (None, 3, 4). None means the prepared ketone. carbon_portions pairs each carbon's stock slot with its atom index in the canonical stock SMILES. ether_oxygen_stock lists product oxygen, original stock slot and original oxygen. Python counts from zero; the dashboard numbers stock entries from one.")
text("Which carbons become the ring? In Compare routes, enter CCN1CCCC1 from O=C1CCC(=O)O1; CCN. Choose two steps and require full carbon tracing. Ethylamine supplies the ethyl group and nitrogen. Succinic anhydride supplies all four ring carbons. The two carbonyl carbons become the CH2 groups beside nitrogen.")
story.append(snippet('import organic_chemistry_toolkit as octk\nr = octk.plan_retrosynthesis("CCN1CCCC1", ["O=C1CCC(=O)O1", "CCN"],\n    max_steps=2, first_match=True, carbon_stock=True, show=False)\nprint(r["steps"][["reaction", "forward_product"]])\nprint(r["steps"].iloc[-1].route_origins)'))
text("For O=C(Cl)CCc1ccc(F)cc1 try morpholine, Et3N in Predict reaction. Morpholine supplies the amide nitrogen and triethylamine captures acid. An empty favored_groups means no preference was assigned. These are net transformations, not full arrow replays.")
section("Practice with structures and observations")
sub("Stereo studio")
text("In Stereo open Stereo studio and click Update stereo. Change the butane angle from 180 to 60 degrees to compare anti and gauche. In Fischer orientation rotate alanine by 180 degrees. Both horizontal and vertical positions swap, preserving configuration. In Haworth and chair choose beta D-glucose. Switch 4C1 to 1C4: C1 OH stays up but becomes axial. Chair flip and Conformation analysis sample geometries; force-field estimates are not measured populations.")
sub("Mechanism editor")
text("In Reactions open Mechanism editor. For CCBr and NaOH, path 1, click atom 3 then 1, then bond 1–2 and atom 2. Or enter 3>1; 1-2>2. Click Check step. Hydroxide donates an electron pair as bromide leaves with the bonding pair. Draw or type CCO and Compare product.")
text("Under Practice choose CHMB41 or CHMB42, then a chapter or lecture and a lesson. Select Path before drawing. Changing paths resets your work. Edit step keeps your arrows while you move between supplied intermediates. Check mechanism grades every step against this path. Simultaneous arrows may be entered in any order. Other mechanisms are not graded. Five view-only lessons have no verified arrow key.")
text("Try CHMB42, Lecture 11, pages 68–69, Side-chain radical bromination. Each fishhook moves one electron. Tap atom 8 then the amber forming bond 8–11. Move one electron from bond 1–11 to 8–11 and the other to atom 1. Or enter 8>8-11; 1-11>8-11; 1-11>1. Check step, then Next step. Hint describes the change; click again for sources. Show solution opens playback and CDXML export. Once all steps pass, Compare product checks your final structure, including specified stereo.")
sub("Compare unknowns")
text("In Spectra try the EI alcohol investigation. Combine selected nominal EI fragments with NMR, DEPT, COSY, HSQC, HMBC, IR and neutral exact mass. Omit molecular and isotope peaks. Change 31 to 45: both isomers now have a modeled cleavage. Matches break ties only. No intensity model is used; a missing pathway is inconclusive.")
story.append(snippet('r = octk.solve_spectra("C3H8O", candidates=["CCCO", "CC(C)O"],\n    mass=60.057515, ir=[3350], ei_mz=[31])\nprint(r["leaders"])'))
sub("Adaptive tutor")
text("In Exams choose Adaptive tutor. Start a session. Click Hint twice to reveal successive clues. After an error read the diagnosis and retry. The first attempt counts. Finish the session to update progress. Missed cards come before unseen ones next time.")
section("CHMB41 and CHMB42 lecture mechanisms")
text("Choose Lecture mechanism and select the Full mechanism tab. Try Ch. 6: 1,2-Hydride shift in CHMB41 or L. 9: Aldol condensation by E1cb in CHMB42. Read the numbered stages before checking the drawings.")
text("Reaction opens first. Read the reagents above the straight reaction arrow. Numbered lines give the order of addition. Choose Full mechanism for the steps. Replay path updates the Reaction tab. Curved arrows show electron movement. In illustrated walkthroughs each arrow labels the reagent, condition or change; the last structure on a row starts the next row.")
text("Of 180 examples, 175 offer arrow playback. Click Next step or scroll to the final state. Replay path switches alternatives. Export CDXML saves that path. Five illustrated walkthroughs use selected structures. Fumarase uses generic proton sites and a supplied product face. Sandmeyer chlorination uses a formal copper radical model.")
text("Select Animate electrons and Play transfer. Pause or drag the slider. Turn on Predict first before advancing, tap the source and destination of each arrow, then Check prediction or Reveal transfer. These controls also work for supported custom reactions. Watch path video opens a matching local movie when available.")
text("In Ch. 7, Dissolving-metal reduction alternates single electrons with proton transfers. Each Na supplies one solvated electron. In step 1, two other fishhooks split a pi pair. Compare the E alkene with the Lindlar example. For resonance, select Animate electron pairs after choosing a comparison. Gold dots move while the atoms stay fixed.")
text("In CHMB42 Lecture 2, Aromatic directing effects, click Resonance after at step 1. Use Compare to follow the same nuclei. Oxygen can donate in the ortho and para examples, but not the meta example. Resonance before and after show checked shifts for supported closed-shell states, with up to 24 drawings. These are not extra steps.")
text("In Lecture 3, McLafferty rearrangement starts with the molecular ion. Each fishhook moves one electron. Follow the hydrogen to oxygen. In Lectures 7-8, Formaldehyde: iminium and cyclic aminal, switch Replay path and check the starting amine again. Each path is a separate experiment.")
text("Gold highlights the reaction site. In playback follow the electron sources on the left and their destinations on the right. In the hydride shift, follow the ring hydrogen as it moves to the adjacent carbon. In the methyl shift an entire methyl group moves instead.")
text("Look for the circled signs beside individual atoms: blue minus for negative charge and red plus for positive charge. In CHMB42 Lecture 10, Malonic ester synthesis, follow the negative charge through enolate formation and compare it with the state after the new carbon-carbon bond forms.")
text("Compare two examples with the same title prefix. Choose each under Lecture mechanism and select Full mechanism. In CHMB41 Chapter 6, predict which nucleophile opens the bridge in 2-Methylpropene or which carbon gains OH in 1-Butene. In Chapter 7, follow 1-Pentyne to a ketone or aldehyde. In Chapter 9, compare cyanide and azide on 2-Bromobutane, then small and bulky bases on 2-Bromo-2-methylbutane.")
text("In CHMB42 Lecture 6, compare ethanol and ethylamine in Acetyl chloride, then trace the ring oxygen in Lactone opening. In Lectures 7–8, use Ethyl Grignard to compare primary and tertiary alcohols, then Cyclohexanone to compare cyanide with hydride. In Lecture 9, run both Propanal examples. Find the last shared intermediate before the condensation loses the elements of water.")
text("CHMB42 Lecture 2: choose Ortho and para · toluene. Number the methyl-bearing carbon C1. Ortho is C2 or C6, meta is C3 or C5, and para is C4. Switch Replay path. Look for the carbon that gains Br, then loses H. The guide lists three possible locations of positive charge in one intermediate, not three steps.")
text("Compare chlorobenzene with trifluoromethylbenzene. Both slow ring attack, but only chlorine can donate a lone pair directly into the ring. Compare anisole and acetanilide with methyl benzoate and nitrobenzene. Try tert-butylbenzene for crowding. In 4-nitroanisole and 4-methylanisole, predict whether the group at C4 agrees with methoxy at C1 before revealing the paths.")
text("View lecture page → Choose PDF opens your own chapter or lecture PDF from any folder. Change PDF page if the numbering differs. The dashboard remembers your choice for this unit during the session. Course PDFs are not included. Both tabs work without them.")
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
text("Try ethyl acrylate C=CC(=O)OCC with Me2NH. Explain selected path shows attack at the terminal carbon and a proton relay through a second amine. The ester survives. The model covers simple alkyl acrylates with secondary alkylamines. Check ester aminolysis and polymerization; no preference is assigned.")
text("In Named template compare aldol dehydration on CC(=O)[C@H](C)C(O)CC and the form with [C@@H]. The alpha hydrogen leaves as the double bond forms. Both E and Z are possible. An unspecified double bond is not a third geometry.")
text("In the same Coupling list, try Hantzsch 2-aminothiazole formation with CC(=O)CBr and NC(N)=S. Thiourea supplies ring carbon 2, sulfur and both nitrogens. The carbonyl carbon becomes position 4 and the carbon losing bromine becomes position 5. The neutral product assumes basic workup. Try lactam N-alkylation with O=C1CCCN1 and CCBr to attach ethyl to a cyclic amide nitrogen. O- and C-alkylation can compete. These are net transformations.")
text("Switch to Single reaction. Try 1,3,4-oxadiazole cyclodehydration on CC(=O)NNC(=O)CC. The ring keeps both carbonyl carbons, both nitrogens and one oxygen. Try N-benzyl amine deprotection on CCNCc1ccccc1 or N,N-dibenzyl amine deprotection on CCN(Cc1ccccc1)Cc1ccccc1. Both show ethylamine. The second models complete removal of two benzyl groups, not selective removal of one. Check other sites that could be reduced.")
text("In Coupling try methyl ketone enolate acylation with an ester on CC(=O)c1ccccc1 and CCOC(C)=O. Follow with pyrazole formation from a 1,3-diketone using CC(=O)CC(=O)c1ccccc1 and NN. Two waters leave. Compare N-H tautomers with the distinct regioisomers in aminopyrazole formation from an alkoxymethylenemalononitrile using COC=C(C#N)C#N and CNN.")
text("Compare routes to CCc1nc2ccccc2s1 from Nc1ccccc1S. With CCC(=O)O the net closure loses two waters. With CCC=O the benzothiazoline needs a separate oxidation. Try CC(=O)NCCO for oxazoline closure. CC(=O)NN plus S=C=S gives thiol and thione drawings of an oxadiazole; the proton and double bonds shift. Clc1ccccn1 with excess NCCN models one substitution; further arylation can compete.")
text("Try aromatic bromination of Cc1cc(N)n(-c2ccccc2)n1. The amino group activates C4 on the five-membered ring. Compare alternative sites. This assumes a neutral substrate and one substitution, not a measured ratio.")
text("In Retro > Compare routes, target COc1ccc([13CH2]Br)cc1 using COc1ccc(Br)cc1, CN(C)[13CH]=O and BrC(Br)(Br)Br. The labelled carbon starts in DMF. Follow it through an aldehyde and alcohol to the bromide. In the Appel step the carbon from carbon tetrabromide leaves as bromoform. Triphenylphosphine is a named reagent.")
text("Compare CC(=O)CC(=O)CC plus NNc1ccccc1 in pyrazole formation from a 1,3-diketone and a monosubstituted hydrazine. The two orientations put the methyl and ethyl groups at different positions. Both release two waters. Neither is ranked.")
text("Use O=Cc1ccc(F)cc1 with CCNC to replace fluoride para to an aldehyde. The corresponding meta isomer lacks this activation. Compare Clc1nc2ccccc2o1 with morpholine (N1CCOCC1), or close OCCc1cccnc1Cl with its own oxygen. With Cn1cncc1 and N-bromosuccinimide, compare two ring sites without assuming radical conditions.")
text("CC(O)c1ccccc1 with O=S(Cl)Cl can give a secondary benzylic chloride. Excess piperazine (N1CCNCC1) can trap it. Check elimination and repeated alkylation. The rule does not assign a configuration. For carboxymethylation try CCCO plus ClCC(=O)O. The alcohol oxygen remains in the ether. To remove a benzenesulfonyl group try O=S(=O)(c1ccccc1)n1cccc1.")
text("Which nitrogen closes the ring? In Retro > Compare routes use target Cc1csc(Nc2ccccc2)n1 with CC(=O)CBr and NC(=S)Nc1ccccc1. Compare the two possible ring nitrogens. Different connectivity is not resonance. Water and the acid equivalent form alongside each product. To see limiting thiourea formation, use Nc1ccc(N)cc1 with CCN=C=S. Separate the mono-adduct before adding another donor.")
text("Follow the labelled atoms from Br[13C]#[15N] and CC(C)(C)OC(=O)N1[C@H](CC)COC1(C)C to [15NH2][13C]1=N[C@H](CC)CO1. Hydrolysis and Boc removal reveal the amino alcohol. Its nitrogen enters the ring. The labelled nitrogen ends up outside it.")
text("For CCC[18O]c1ccccc1 use [18OH]c1ccccc1, CCCO and CS(=O)(=O)Cl. Compare alcohol activation then substitution with a direct Mitsunobu route. The phenol supplies the ether oxygen. Propene can compete with substitution. With CCN instead of phenol check repeated alkylation.")
text("Try CCO with COS(=O)(=O)OC for methyl transfer, BrCc1ccccc1 with N for ammonia substitution, or CCN with CCOC(=O)N1C(=O)c2ccccc2C1=O for phthalimide protection. For Cc1ccccc1 with O=S(=O)(O)Cl compare all ring sites. CCC(C)=O with CON gives an oxime ether without an E/Z assignment. Mild THP removal from CC(C)(C)OC(=O)NCCOC1CCCCO1 assumes the Boc group survives; check this before using the route.")
text("Why make an ester just to remove it? Try CCOC(=O)c1ccc(COC)nc1 with CCOC(=O)c1ccc(C)nc1, OOC(=O)c1cccc(Cl)c1, CC(=O)OC(C)=O and CI. Allow four steps. Pyridine N-oxidation enables the Boekelheide rearrangement. Isolate the side-chain acetate, then use ethanolysis to release the alcohol before methylation. The original ethyl ester can exchange with ethanol without changing its structure. Do not infer oxygen isotope retention. Check competing N-methylation.")
text("In Named template > Coupling, try CCCOS(C)(=O)=O with C[34SH] for mesylate displacement. The thiol supplies the labelled sulfur. At a suitable secondary ring carbon the attack inverts the site; elimination may compete. For acetoacetylation try CCO and C=C1CC(=O)O1. The lactone opens to give a beta-keto ester.")
text("Combine CC(=O)NN with CCN=C=S, then cyclize the open adduct. Compare CCn1c(C)nnc1S with CCn1c(C)n[nH]c1=S. A proton moves, so these are tautomers. For other ring closures try NNc1ccccn1 or CNc1ccccc1N with CCOC(C)(OCC)OCC. Three ethanol molecules leave. With Nc1ccccc1N and CC(=N)OCC the imidate supplies the central carbon of a benzimidazole.")
text("In Reactions > Named template > Coupling enter CS(=O)(=O)Cl and Nc1ccc(Nc2ccccc2)cc1. Compare sulfonylation of the primary aniline and secondary aryl amine. These are alternatives, not two products formed together. In Single reaction try Cc1ccn(C2CCCCO2)n1 with azole N-THP deprotection. Put H on the nitrogen that held THP. The drawing does not tell you which tautomer dominates. N-Boc and conditional N-PMB cleavage use different acid conditions.")
text("With CN1CCCCC1 and O=C(Cl)Oc1ccccc1, N-demethylation first gives a carbamate. Hydrolysis releases the amine. Keeping nitrogen masked during phenol alkylation can prevent it from reacting with the alkyl halide. For a different example, cyclize CC(=O)NN with O=C(n1ccnc1)n1ccnc1 (CDI). Compare ring nitrogen and carbonyl oxygen alkylation of Cc1n[nH]c(=O)o1 with CCI. No site preference is assumed.")
text("Where does the urea carbonyl come from? In Named template > Coupling try CCN with O=[13C](Cl)Oc1ccccc1 (primary amine capture of phenyl chloroformate). Use the resulting carbamate with N1CCCCC1 (O-phenyl carbamate aminolysis with a secondary amine). The label stays in the urea; phenol leaves. To form a cyclic carbamate instead, try NCCO with CDI. After isolating O=C1NCCO1, enter CCC(=O)Cl first and this ring second for oxazolidinone N-acylation.")
text("For CI and Nc1cc(=O)cc[nH]1 compare attack by 4-pyridone nitrogen, oxygen or the amino group. These products compete. For NC(=S)Nc1cc(C)ccc1 compare the two ortho sites in oxidative arylthiourea cyclization. In contrast, complete methyl/ethyl diester hydrolysis of CCOC(=O)CCC(=O)OC gives methanol, ethanol and the diacid together after acidification.")
text("Which oxygen moves? In Named template > Coupling try sulfide to sulfoxide with a peroxyacid. Enter CCSC and CC(=O)O[18OH]. The labelled oxygen moves to sulfur and acetic acid forms alongside the sulfoxide. A second oxygen transfer needs another portion of peracid. For phenol O-sulfonylation use Oc1ccccc1 with CS(=O)(=O)Cl. This makes an O-S bond. Chlorosulfonation of anisole (COc1ccccc1) with O=S(=O)(O)Cl makes a ring C-S bond instead. Compare the open ring sites; ether cleavage can compete.")
text("Two routes to an isoxazoline: compare both aldoxime oxidative cycloaddition templates for CC=NO and C=CC. The methyl group from propene can land at ring carbon 4 or 5. Neither orientation is ranked. For enone cyclocondensation enter CC(=O)C=CC and NO (hydroxylamine). The ketone oxygen leaves as water, and hydroxylamine supplies both ring heteroatoms.")
text("Where can bromine attach? In Named template > Coupling use dialkyl ketone alpha bromination with bromine. Enter CCC(C)=O and BrBr. Either carbon next to the carbonyl can react. The two groups are alternatives; Br in each group represents HBr. For iodoazine substitution with a free amine try Ic1cnccn1 and CNC. Ring nitrogen helps activate the carbon bearing iodine. An ordinary iodobenzene does not meet this rule.")
text("In examples/halide_sites.py, follow the three-carbon chain from CCCI into a benzothiophene ether. The planner can open the sulfur ring on paper to identify an arylthio ketone, then checks the forward ring closure and loss of water. Compare reaction at sulfur and oxygen when the starting thiol also bears a phenol.")
text("Does the oxygen stay or leave? In Named template > Coupling choose phenol triflation with triflic anhydride. Use [18OH]c1ccccc1 and O=S(=O)(C(F)(F)F)OS(=O)(=O)C(F)(F)F. The labelled oxygen stays on the phenyl ring and bonds to sulfur. For secondary alkylamine substitution with primary mesylate, enter CNC and CCC[18O]S(C)(=O)=O. The amine attacks carbon. The oxygen leaves with the mesylate. Compare elimination and further alkylation.")
text("Try pyrrole N-sulfonylation with sulfonyl chloride: enter CCS(=O)(=O)Cl first and c1cc[nH]c1 second. Isolate the N-sulfonyl pyrrole before ring acetylation with CC(=O)OC(C)=O. The acetyl group can attach next to nitrogen or one carbon farther away. Compare both positions in examples/sulfonyl_transfer.py; neither is ranked.")
text("Which ester did you start with? Try octk.retrosynthesis('CCC(=O)O'). Both methyl and ethyl propanoate can give this acid. In examples/reverse_stock.py the bottle contains a labelled propyl ester instead. The carbon-13 label leaves in propanol. The second example reduces an aldehyde before removing Cbz, a group that protects nitrogen. This avoids exposing the aldehyde to a free amine under hydrogenation conditions.")
text("Where does the nitrile nitrogen go? In Named template > Coupling, enter CCC#[15N]. With hydrogen sulfide (S in SMILES), nitrogen-15 stays on the thioamide. With cysteamine (NCCS), the ring takes its nitrogen from cysteamine and labelled ammonia leaves. Run examples/nitrile_atoms.py to compare. The example also shows ester hydrolysis before loss of carbon dioxide. Only the carbon becoming CH2 loses its configuration.")
text("For activated chloroazine cyanation, compare Clc1cc(Cl)ccn1 with C#N or [C-]#N in the matching template. The first records a neutral donor before base activation; the second records an ion. Both ring sites are candidates. A match alone does not tell you which product predominates.")
text("Which nitrogen gets protected? In Named template > Coupling, choose mono-Boc transfer to an alkylamine with an aniline or phenol. Enter NCCc1ccc(N)cc1 and CC(C)(C)OC(=O)OC(=O)OC(C)(C)C. Compare the side-chain nitrogen and the nitrogen attached directly to the ring. In examples/competing_amines.py, isolate the side-chain protected product before acylating the other nitrogen. The route needs that isomer; it does not predict which isomer predominates.")
text("For a cyclic amide, try N-Boc protection of a lactam with Boc2O using O=C1CCCN1 and the same donor. For a separate carbon-tracing exercise, use Single reaction > malonic acid derivative decarboxylation with CC([13C](=O)O)C(=O)O. Which carbon leaves as carbon dioxide? Compare both possible destinations of the label.")
text("Where does the alcohol oxygen go? In Named template > Coupling, choose primary alcohol fluorination with DAST. Enter CCC[18OH] and CCN(CC)S(F)(F)F. Fluorine replaces OH and oxygen-18 appears on sulfur in this net model. Elimination or rearrangement may compete.")
text("In examples/alcohol_transfers.py, compare OCCO and OCCCO with COC(C)(C)OC (2,2-dimethoxypropane). Count the atoms in each ring. Both alcohol oxygens stay in the ring; two methanol molecules leave. The example also reduces an ester with LiBH4 before closing a ring through nitrogen and oxygen. Check whether the Boc group survives each step.")
text("DMF or DMF-DMA? In Named template > Coupling, choose activated ketone methylene condensation with DMF-DMA. Use CCOC(=O)CC(C)=O and CO[13CH](OC)N(C)C. Find carbon-13 in the new double bond. Two methanol molecules leave. In examples/formyl_donors.py the labelled carbon then joins a pyrimidine ring. Compare this with aryl bromide metal exchange and formylation with DMF: CN(C)[13CH]=O supplies an aldehyde carbon instead.")
text("Which ketone gives pentane? Both pentan-2-one and pentan-3-one work on paper. In Named template > Single reaction, try Wolff-Kishner reduction on CCC(=O)CC. The carbon stays when C=O becomes CH2. Compare ionic deoxygenation of a diaryl or propargylic benzylic alcohol on CC#C[C@H]([18OH])c1ccccc1. Find oxygen-18 in the formal water product. Check possible allene formation and triple bond reduction. See examples/ketone_restoration.py.")
text("Where does the phenol oxygen come from? In Named template > Coupling, try diazonium hydrolysis with explicit water. Enter [15N]#[N+]c1ccc(F)cc1 and [18OH2]. Oxygen-18 enters the phenol. Both nitrogen atoms leave together as nitrogen gas. Run examples/diazonium_water.py to trace the two separate steps.")
text("Which hydrogen is replaced? In Named template > Coupling, enter COc1ccc(C)cc1 and O=C1CCC(=O)N1Br (NBS). Compare activated benzene ring bromination with NBS under polar conditions and benzylic methyl bromination with NBS under radical conditions. The first replaces a ring hydrogen. The second converts CH3 to CH2Br. Both release succinimide. See examples/halogen_sites.py.")
text("Which oxygen stays in the ring? In Named template > Coupling, choose oxazole formation from an alpha-bromo ketone and primary amide. Enter CC(=[17O])CBr and CCC(=[18O])N. This model places oxygen-18 in the ring and oxygen-17 in water. Oxygen exchange can change an experimental result. See examples/partner_atoms.py.")
text("Where does the alcohol oxygen go? In Named template > Coupling, choose N-acyl oxazolidinone methanolysis. Enter CC[C@H](C)C(=O)N1C(=O)OC[C@@H]1Cc1ccccc1 and C[18OH]. Find [18O] in the ester. The second product is the recovered chiral auxiliary. The model assumes no oxygen exchange or epimerization. See examples/auxiliary_atoms.py.")
text("Which atom forms the bond? In Named template > Coupling, choose aryl iodide coupling at sulfur or nitrogen of an aminothiophenol. Enter Fc1ccc(I)cc1 and [15NH2]c1cccc([34SH])c1. The carbon that lost iodine bonds to sulfur-34 or nitrogen-15. Neither site is ranked first. See examples/competing_sites.py for both products and a second example with two amines competing for one Boc group.")
text("Which oxygen enters the ring? In Named template > Coupling, choose isoxazole from a 1,3-diketone and hydroxylamine. Try CCC(=O)CC(C)=O and [15NH2][18OH]. Nitrogen-15 and oxygen-18 stay together in the ring. Both ketone oxygens leave in water. Compare the two positions of the ethyl group. See examples/ring_partners.py for this reaction, an epoxide opening and an aryl triflate coupling.")
text("Which benzyl group leaves? In Named template > Coupling, choose N-debenzylative carbamoylation of a cyclic amine with a chloroformate. Try Fc1ccc([13CH2]N2CCCCC2)cc1 and O=C(Cl)OCc1ccccc1. The labeled carbon leaves nitrogen in benzyl chloride. The other benzyl group stays on oxygen in the carbamate. These products form together. In examples/temporary_carbons.py, compare a temporary benzyl ester. Why must the planner find a reagent even when none of its carbons stay in the target?")
text("Which oxygen leaves? In Named template > Coupling, choose crossed aldol condensation of an aryl methyl ketone and aromatic aldehyde. Enter CC(=[18O])c1ccccc1 and [17O]=Cc1ccccc1. Oxygen-18 stays on the ketone. The formal map puts oxygen-17 in water. The enone and water form together. Run examples/oxygen_fates.py to compare two alternative products when a pyridone reacts through nitrogen or oxygen.")
text("Where does the nitrogen go? In Named template > Coupling, choose nitrile condensation with ethylenediamine to an imidazoline. Enter CC[13C]#[15N] and NCCN. Carbon-13 joins the ring, but nitrogen-15 leaves in ammonia. Both ring nitrogens come from NCCN. Run examples/nitrile_fates.py to compare reduction and explore competing nitrogen sites.")
text("Can an ester survive ring formation? In Named template > Coupling, try Hantzsch thiazole formation with a thioamide. Enter CC(=O)CCl and CC[13C](=O)[18O]CC(N)=S. The ester remains attached. Run ester hydrolysis on the product. Oxygen-18 stays with the alcohol and carbon-13 leaves in the acid. See examples/thiazole_esters.py. The ring alone does not identify the original chloride or bromide.")
text("Which bromine is replaced? In Named template > Coupling, choose aryl bromide coupling with a primary alkylamine. Enter Cc1ccc(Br)cc1Br and CCN (ethylamine). Either brominated ring carbon can form a C-N bond. The products are alternatives with no predicted preference. Br in each group represents HBr before base capture. Run examples/aryl_amination.py to compare bromine on a side chain with bromine on a ring.")
text("In Reactions > Predict try CCOS(C)(=O)=O with NaI in acetone. Play both arrows together. Iodide attacks carbon while the C-O bond electrons move to oxygen. The mesylate leaves as an anion. For CCCBr with NaCCH in dry THF, compare attack at carbon (SN2) with removal of a neighboring hydrogen (E2). Elimination gives propene, acetylene and bromide. The sodium ion is a spectator.")
text("For isoindoline formation by double benzylic substitution use BrCc1ccccc1CBr and CCN. Compare phthalic anhydride cyclodehydration on O=C(O)c1ccccc1C(=O)O, then phthalimide formation with formamide using the anhydride and NC=O. In phthalimide reduction to isoindoline on O=C1NC(=O)c2ccccc21 both carbonyl carbons become methylenes.")
text("In Coupling compare thiophene ring bromination with NBS and benzylic methyl bromination with NBS on Cc1cccs1 and O=C1CCC(=O)N1Br. Electrophilic conditions give three ring candidates; the radical model changes the methyl group. No ring site is ranked. In Single reaction try thiophene annulation of an arylthio ketone on CC(=O)CSc1ccccc1. The ketone oxygen leaves in water.")
text("For hydroxypyrimidine formation with an amidine use NC=N and COC(=O)CC(C)=O. Both ring nitrogens come from the amidine. Follow with 4-hydroxypyrimidine C5 iodination with iodine using Cc1cc(O)ncn1 and II. For Hantzsch thiazole formation with a thioamide try CC(=O)CBr and CCC(N)=S. Find the ethyl group at C2.")
text("For primary alcohol chlorination with thionyl chloride use CC[18OH] and O=S(Cl)Cl. Find the oxygen label in sulfur dioxide. In alkanethiol alkylation with a primary halide use [13CH3]S and CCCl. The labelled methyl stays on sulfur. For amine acylation with an anhydride try CCN and CC(=O)OC(=O)CC. Each candidate amide comes with a different acid.")
text("In Coupling try oxidative aminobenzothiazole formation with thiocyanate on Cc1ccc([15NH2])cc1 and N#C[S-]. The aniline nitrogen enters the ring. Repeat with Cc1ccc(N)cc1 and [15N]#C[S-]: the labelled amino group is outside the ring. Starting with N#CS requires thiocyanic acid deprotonation first.")
text("Try arenethiol alkylation with a primary halide on Sc1ccccc1 and COC(CBr)OC. Use the organic product in benzothiophene cyclization of an arylthio acetal. Two methanols leave. Set forward_depth=2 in the planner to allow both operations. For benzylic methyl bromination with NBS use Cc1ccccc1 and O=C1CCC(=O)N1Br. Look for the new bond on the side chain.")
text("In Reactions > Named template > Coupling, try activated aryl fluoride substitution with a phenolic oxygen on O=Cc1ccc(F)cc1F and Oc1cccnc1. Both fluorines are activated by the aldehyde. Compare both ether products without assuming a preferred site. Check competing nitrogen sites.")
text("For methylsulfonyl azine substitution with a phenol, use CS(=O)(=O)c1ccncc1 and Oc1ccccc1. The phenolic oxygen joins the rings. The methyl carbon leaves with sulfur. The acid coproduct is formal; protonation depends on workup.")
text("In Named template > Coupling, try carboxylic acid activation with N-hydroxysuccinimide. Use CCC(=O)O and [18OH]N1C(=O)CCC1=O. With carbodiimide activation the labelled NHS oxygen joins the acid carbonyl carbon to nitrogen. The drawn water is formal: the leaving acid oxygen can enter the urea byproduct. Compare carboxylate SN2 ester formation with a primary alkyl bromide using CCC(=O)O and CCCBr. Base forms a carboxylate, which supplies the ester oxygen. Base captures the formal HBr. The chloride template accepts ClCc1ccccc1.")
text("In Named template > Coupling, try aromatic cyclic anhydride hydrolysis with hydroxide then acid workup: O=C1OC(=O)c2ncccc21 and [18OH-]. Either carbonyl can receive oxygen-18. Without the label the two products look identical. For aromatic cyclic anhydride hydrolysis with water, use O. For pyridinedicarboxylic anhydride mono-opening with an alcohol, use CO and compare the two half-esters.")
text("With explain=True, look under why > changes for product_origins and, when present, alternative_product_origins. Keep each set of assignments together. Symmetry can make assignments equivalent. In a plan, atom_origin_options lists local alternatives for the forward product; route_origins traces one carbon path.")
text("Try primary alkyl bromide substitution with thioacetate ion: CCCBr and CC(=O)[S-]. Sulfur attaches to the primary carbon. Choose the thioacetic acid version for CC(=O)S with base, or select chloride or iodide for CCCCl or CCCI. Hydrolysis to the thiol is separate.")
text("For amine N-formylation with methyl formate use CCN and CO[13CH]=O. Carbon-13 enters the amide and methanol leaves. Ethyl formate (CCOC=O) releases ethanol instead. For amine N-sulfamoylation with sulfamoyl chloride try CNC and [15NH2]S(=O)(=O)Cl. The labelled nitrogen stays attached to sulfur.")
text("For benzylic chloride ether formation with a primary alcohol, try ClCc1ccc(C(=O)O)cc1 and CCO. The alcohol replaces chloride at the carbon beside the ring. Allow for acid neutralization and alkoxide formation, then acidify. Cl represents formal HCl. Open anhydrides first because they can consume the alcohol.")
text("In Named template > Coupling, choose secondary amine hydroxymethylation with formaldehyde. Use CNC and [13CH2]=O. Next try Mannich aminomethylation of a phenol or hydroxypyridone with CN(C)[13CH2]O and Oc1ccccc1. Follow carbon-13 from formaldehyde to the bridge between nitrogen and either a ring carbon (ortho or para) or oxygen. Each alternative also gives water. Oxygen capture can reverse; no major product is assigned.")
text("In Named template > Coupling, try aryl phosphorodichloridate monoamination with O=P(Cl)(Cl)Oc1ccccc1 and CCN. Then use aryl phosphoramidochloridate alcoholysis with CCNP(=O)(Cl)Oc1ccccc1 and CC(O)CO. Either alcohol site can react. Compare both products; no preferred site or phosphorus configuration is assigned. Cl represents formal HCl trapped by base.")
text("In Named template > Coupling, try imine formation with O=Cc1ccccc1 and CN. Then use aldimine addition with a trimethylsilyl enol ether: CN=Cc1ccccc1 and C=C(C)O[Si](C)(C)C. The enol carbon bonds to the imine carbon. The enol oxygen becomes the ketone oxygen. New stereocenters are unspecified.")
text("For N-sulfinyl aldimine formation from sulfinamide and aldehyde use CC(C)(C)[S@](N)=O and CC=O. Separate and dry the imine before Grignard addition to N-sulfinyl aldimine: CC=N[S@](=O)C(C)(C)C and CC[Mg]Br. Sulfur geometry is retained. It does not establish the new carbon configuration.")
text("Three inputs in two steps: in Named template > Coupling, try alcohol activation with carbonyldiimidazole (CDI) using CCO and O=C(n1ccnc1)n1ccnc1. Next, use imidazolyl carbonate aminolysis with a primary amine on CCOC(=O)n1ccnc1 and CN. In Route search, trace CCOC(=O)NC to all three inputs. CDI supplies the carbonyl carbon.")
text("Try acyl isothiocyanate formation from acyl chloride and thiocyanate using CC(=O)Cl and N#C[S-]. Then select primary amine addition to acyl isothiocyanate with CCN and CC(=O)N=C=S. Thiocyanate supplies the carbon bonded to sulfur. Adding amine before conversion can give an amide instead.")
text("In Named template > Coupling, use activated fluorobenzene substitution with a thiolate anion: Fc1ccc(C#N)cc1 and CC[S-]. Look for fluoride ion. Use the separate chloride or bromide templates for those halogens. For aromatic nitration with explicit nitric acid, try c1ccccc1 and O=[15N+]([O-])[18OH]. Nitrogen-15 enters the nitro group. Oxygen-18 is drawn in water; exchange is not modeled.")
text("Try activated bromoazine substitution with an alcohol (Brc1ccncc1 and CCO), methylsulfinyl azine substitution with a primary arylamine (CS(=O)c1ncccn1 and Nc1ccccc1), or chloroazole substitution with a secondary dialkylamine (Cn1nc(Cl)nc1 and CNC). For activated chloroazine substitution with ammonia use Clc1ncc(C(=O)O)cc1 and N. Excess ammonia forms a salt; acid workup restores the acid.")
text("In Named template > Coupling, try activated fluorobenzene substitution with a thiol: Fc1ccc(C#N)cc1 and CCS. Move cyano to meta with Fc1cc(C#N)ccc1: the modeled activation is lost. Ortho and para nitro groups work too. Select the matching fluoride, chloride or bromide rule.")
text("For aryl bromide coupling with a primary arylamine use Brc1ccccc1 and Nc1ccccc1; the iodide has its own rule. For activated fluoroazine substitution with hydrazine use Fc1ccncc1 and NN. The activated chloroazine rule also shows HX before base capture; the older chloride rule omits HCl.")
text("In Named template > Single reaction, try dialdehyde reduction with excess NaBH4 on O=CCCCC=O. Both ends become primary alcohols. For the reverse change try double primary alcohol oxidation with PCC on OCCCCCO.")
text("In Coupling, try acyl bromide aminolysis with CC(=O)Br and CCN or CNC. For anhydrides use CC(=O)O and CCC(=O)Cl or CCOC(=O)Cl. For aryl chloride O-arylation of a phenol use Clc1ccccc1 and Oc1ccccc1. HBr or HCl denotes acid before capture by base.")
text("In Named template > Coupling, try succinic anhydride mono-opening with a primary amine. Use O=C1CCC(=O)O1 and CCN. After mild opening and acid workup, one molecule contains an amide and an acid. Heating can favor imide formation. Try O=C1C(C)CC(=O)O1 to compare two attack sites. Glutaric and phthalic anhydrides, secondary amines and alcohols have separate choices.")
text("Which nitrogen reacts? In Plan routes, one nitrogen in this diamine sits in the ring and one sticks out. The requested product attaches through the ring nitrogen. Look for the other attachment in other_products, alongside formal HF (F) before base capture. Unranked means that matching the target does not tell us which site wins.")
story.append(snippet('import organic_chemistry_toolkit as octk\nr = octk.plan_retrosynthesis(\n    "N#Cc1ccc(N2CCC(N)C2)cc1", ["N#Cc1ccc(F)cc1", "NC1CCNC1"],\n    max_steps=1, max_nodes=30, stock_only=True, carbon_stock=True,\n    first_match=True, show=False)\nprint(r["steps"][["forward_product", "other_products", "selectivity"]])'))
text("How does a ring get its two carbons? Try this oxadiazole in Plan routes. Hydrazine replaces the ester methoxy group to give CCCC(=O)NN. The two nitrogen atoms stay together. The ester carbonyl supplies the ring carbon next to propyl. Cyanogen bromide supplies the one bearing N. Stock fragments help order the search; each step still needs a forward check.")
story.append(snippet('import organic_chemistry_toolkit as octk\nr = octk.plan_retrosynthesis(\n    "CCCc1nnc(N)o1", ["CCCC(=O)OC", "NN", "BrC#N"],\n    max_steps=2, max_nodes=30, stock_only=True, carbon_stock=True,\n    first_match=True, show=False)\nprint(r["steps"][["reaction", "forward_product"]])\nprint(r["steps"].iloc[-1].route_origins)'))
text("For primary alkyl bromide exchange with iodide ion, enter CCCBr and [127I-]. Follow the iodine label into propyl iodide and find the bromide ion. For the chloride template try CCCCl. Sodium is a spectator; enter iodide, not neutral iodine.")
text("In Named template > Coupling, try methyl ester hydrolysis with hydroxide then acid workup. Use CCC(=O)OC and [18OH-]. The labelled oxygen enters propanoic acid after workup; the ester oxygen leaves in methanol. The water template uses [18OH2] instead. These net drawings do not predict oxygen exchange.")
text("For aryl chloride Suzuki coupling with an arylboronic acid, join Clc1ccccc1 and OB(O)c1ccccc1. For aryl bromide N-arylation of carbazole, use Brc1ccccc1 and c1ccc2[nH]c3ccccc3c2c1. For Mitsunobu ether formation with a phenol, try Oc1ccccc1 and C[C@H](O)CC. The alcohol center inverts and the phenol supplies the ether oxygen. Water is formal bookkeeping, not the actual fate of the alcohol oxygen.")
text("In Reactions > Named template > Coupling, choose C4-substituted pyrazole formation from a 1,3-diketone. Enter CC(=O)C(CC)C(C)=O and NN. The central carbon becomes ring carbon 4 and keeps its ethyl group. Two waters leave. Compare N-H tautomers.")
text("In Single reaction, choose terminal alkyne retro-Favorskii deprotection. Try CC(C)(O)C#Cc1ccccc1. Both triple-bond carbons stay in phenylacetylene. The other three side-chain carbons leave as acetone. Check base sensitivity and complete workup before a separate addition.")
text("For 2,5-dimethylpyrrole amine protection use CC[15NH2] and CC(=O)CCC(C)=O. Track the nitrogen through 2,5-dimethylpyrrole amine deprotection. For aminopyrazole C4 chlorination with sulfuryl chloride try Cn1nc(N)cc1 and O=S(=O)(Cl)Cl. Nitrogen chlorination can compete.")
text("Use O-sulfamoylation with sulfamoyl chloride on CC[18OH] and NS(=O)(=O)Cl. Compare alcohol sulfamoylation with an activated aryl sulfamate using NS(=O)(=O)Oc1c(F)c(F)c(F)c(F)c1F instead. The alcohol oxygen stays in the product. Plain phenyl sulfamate is outside the transfer model.")
text("In uracil ring N-alkylation try Nc1cc(=O)[nH]c(=O)[nH]1 and CI. Both nitrogen sites are candidates. In 6-aminouracil C5 nitrosation use Cn1c(=O)cc(N)n(C)c1=O and O[15N]=O. Follow with 5-nitroso-6-aminouracil reduction. Find the labelled nitrogen in the new amino group.")
text("In Single reaction try benzylic chloride hydrogenolysis on ClCc1ccccc1 and FC(F)(Cl)c1ccccc1. Chlorine on the carbon next to the ring is replaced by hydrogen. Both fluorines stay. Cl represents an HCl equivalent. Compare Clc1ccccc1, which has chlorine directly on the ring.")
text("In Coupling try aniline ortho methylthiomethylation on Nc1ccccc1 and [13CH3]SC. The new side chain attaches next to the amino group. Try both products in Single reaction with benzyl methyl sulfide desulfurization. Only the carbon next to the ring stays attached. Methane accounts for the other carbon; its isolation is not predicted.")
text("In Coupling try enolate alkylation on CCC(=O)N1C(=O)OC[C@H]1C with CCI. Both faces are candidates. Under Single reaction try N-acyl oxazolidinone reductive cleavage on CC[C@H](C)C(=[18O])N1C(=O)OC[C@H]1C. Find the labelled oxygen in the alcohol and the original ring in the recovered auxiliary.")
text("For N-benzhydryl amine deprotection, try CCN(C)C(c1ccccc1)c1ccccc1. Hydrogenolysis gives the amine and diphenylmethane together. Check other groups that can react with hydrogen.")
text("In Coupling try activated aryl fluoride substitution with an alcohol on Fc1ccc(C#N)cc1F and CCO. The nitrile activates the opposite fluorine, not the meta one. Compare N#Cc1ccc(F)cc1F and [13CH3][18OH]. Two sites are now possible. Follow the labelled oxygen and carbon together. The model assumes alkoxide formation and does not choose a winner.")
text("Try chloroazine substitution with hydrazine on Clc1ccncc1 and N[15NH2]. Either nitrogen can attach. The ring nitrogen helps nucleophilic substitution, but the electron-poor ring resists ordinary electrophilic substitution. Compare aromatic iodination on the same ring.")
text("Under Coupling try activated chloroazine substitution with an alcohol on Clc1ccncc1 and CCO, or activated aryl fluoride substitution with ammonia on N#Cc1ccc(F)cc1 and N. Compare a meta substituent: activation is site-specific. No site preference is implied.")
text("For oxime formation with hydroxylamine use CC(C)=O and [15NH2]O. In Single reaction use oxime reduction to primary amine on CC(C)=[15N]O. The nitrogen label stays on the amine. Water is shown after workup.")
text("In Coupling use Gattermann-Koch formylation with CO on c1ccccc1 and [13C-]#[O+]. The labelled carbon becomes the aldehyde carbon. Typing CO instead gives methanol. Strongly deactivated rings are outside this model.")
text("In Reasoning load Ring closure with inversion, set Move depth to 1 and click Discover paths. Oxygen attacks the carbon bearing Br from behind. The carbon inverts and bromide leaves. Try Ammonium before workup: the new nitrogen bond leaves a positive charge. Neither path predicts a rate.")
text("Load Ester hydrolysis with labelled hydroxide and click Discover paths at Move depth 3. Hydroxide attacks the ester carbonyl. The double bond reforms as ethoxide leaves. Ethoxide takes a proton, giving ethanol. Oxygen-18 stays in acetate. Acid workup is a separate operation. Compare Ester aminolysis to see methylamine attack instead.")
text("In Plan routes try O=Cc1ccc(-c2ccccc2)cc1 with [13CH3]OC(=O)c1ccc(Br)cc1 and OB(O)c1ccccc1 in stock. Allow two steps and choose DIBAL-H ester reduction as the final reaction. The Suzuki coupling retains the labelled methyl group. After cold partial reduction and workup, the aldehyde carbon comes from the ester carbonyl.")
text("To remove one ester while keeping another, enter CCOCc1ccc(CO)cc1 with CCOC(=O)c1ccc(COC(C)=O)cc1 and CCI in stock. Allow three steps, one forward level and LiAlH4 ester reduction as Last template. Ethanol matches the ethyl ester: exchange there leaves the same structure, while the acetate releases an alcohol. Iodoethane supplies the ether carbons. The final reduction releases ethanol.")
text("Try CCOCCNC with CNCCO and CCI. Clear Last template. A free amine can also attack iodoethane. Compare Try protection on and off: Boc masks the amine before ether formation, then acid removes Boc and neutralization gives the free base.")
text("Try [13CH3]COc1ccc(N)cc1 from Nc1ccc(O)cc1 and [13CH3]CI. Follow carbon-13 into the ether. Both nitrogen and oxygen can attack. Allow three steps to protect nitrogen, form the ether and release the amine. Compare a two-step limit.")
text("Try CCCCC(C)N from C=CCCC1(C)OC[C@H](C)O1 and N with one forward level and three steps. Hydrogenate the alkene, release the ketone and recover the chiral diol, then use ammonia for reductive amination. Two exposed aldehydes or ketones would require evidence for site selection.")
text("Which chlorine leaves first? In Plan routes try CCNC(=O)CNC from CCN, CN and O=C(Cl)CCl. Allow two steps and one forward level. Ethylamine attacks the acid chloride carbonyl first, giving CCNC(=O)CCl. Methylamine can then displace chloride at CH2. Check for further alkylation. With a free thiol, sulfur can also attack.")
text("Try CCc1ccc(N)cc1 from C=Cc1ccc(NC(=O)CC)cc1. Hydrogenate the alkene with nitrogen protected, then hydrolyze the amide. Look for propanoic acid in coproducts. Its three carbons came from the actual protecting group.")
text("Try CCNC(=O)c1ccc(O)cc1 from CC(=O)Oc1ccc(C(=O)Cl)cc1 and CCN. Make the amide first, then release the phenol and acetic acid. Water added first would attack the acid chloride. Avoid prolonged hydrolysis of the amide.")
text("Try CC(=O)N1CCNCC1 from CC(=O)Cl and CC(C)(C)OC(=O)N1CCNCC1. Keep Boc on one nitrogen until the other has been acylated. Removing Boc first risks acylating both sites.")
text("For CCC(O)(C)CCC(C)=O from CC(=O)CCC1(C)OCCO1 and CCBr, allow three steps and one forward level. Add the Grignard reagent to the exposed ketone, then open the cyclic ketal and recover ethylene glycol. Check acid sensitivity of the alcohol. For DIBAL-H reduction to an aldehyde, free OH or amine N-H may consume hydride.")
text("Can a protecting group supply carbon? Try explicit Boc2O amine protection followed by Boc carbamate N-alkylation. Five Boc2O carbons stay; the rest leave as tert-butanol and carbon dioxide. Base removes the N-H proton before methyl iodide reacts. Check competing oxygen attack; no preference is assigned.")
story.append(snippet('stock = ["CCN", "CI", "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"]\nplan = octk.plan_retrosynthesis("CCN(C)C(=O)OC(C)(C)C", stock,\n    max_steps=2, max_nodes=30, forward_depth=1, first_match=True,\n    carbon_stock=True, show=False)\nprint(plan["steps"][["reaction", "product", "coproducts"]])'))
text("Trace both ends of COC(=O)CCC#N. Excess LiAlH4 reduces the ester and nitrile together to NCCCCO plus methanol after workup. Boc2O can protect the amine; check competing O-acylation. Before oxidizing an amino alcohol, consider acylating nitrogen to avoid a free aminoaldehyde.")
text("In Named template try LiAlH4 alkyl carbamate reduction on CCO[13C](=O)NCCO. The carbonyl carbon becomes N-methyl and ethanol leaves. Compare lactam N-alkylation on O=C1CCc2ccccc2N1 with CI: the methyl comes from CI. Check competing O-alkylation.")
text("In Plan routes try Cc1ccc(Oc2ccccn2)cc1 from Fc1ccccn1 and Cc1ccc(O)cc1. Phenolic oxygen replaces fluorine. For the ring example below, NO means hydroxylamine. The nitrile supplies C3 of the 1,2,4-oxadiazole and acetyl chloride supplies C5. Check competing N-acylation of the amidoxime. These are net steps.")
story.append(snippet('r = octk.plan_retrosynthesis("CCc1noc(C)n1", ["CCC#N", "NO", "CC(=O)Cl"],\n    max_steps=2, max_nodes=30, forward_depth=1, first_match=True,\n    carbon_stock=True, show=False)\nprint(r["steps"][["reaction", "product", "coproducts"]])'))
text("Trace an intermediate: CCN=C=S gets its middle carbon from S=C=S. Base and further activation are required. The S entry is formal atom balance. Substitute S=C(Cl)Cl to compare carbon donors. Hydrazine (NN) adds at the middle carbon; repeated addition can compete.")
story.append(snippet('r = octk.plan_retrosynthesis("CCNC(=S)NN", ["CCN", "NN", "S=C=S"],\n    max_steps=2, max_nodes=30, forward_depth=1, carbon_stock=True,\n    first_match=True, show=False)\nprint(r["steps"][["reaction", "product", "coproducts"]])'))
text("Try CN1CCOCC1=O from CN(CCO)C(=O)CCl. The alcohol oxygen closes a six-membered ring by backside substitution. Compare elimination. Try OCCCCO from COC(=O)CCC(=O)OCC: excess LiAlH4 reduces both esters. Methanol and ethanol are recovered after workup.")
text(r"In Named template, compare Baeyer-Villiger oxidation of CC(=O)/C=C/C and CC(=O)/C=C\C. Follow the two sides of the double bond when oxygen is inserted. The vinyl and methyl migration products are alternatives without a predicted preference. Peracids may also attack the alkene.")
story.append(snippet('import organic_chemistry_toolkit as octk\nfor source in ("[O-]CCC[C@H](Br)C", "OCCC[C@H](Br)C"):\n    r = octk.reaction_outcomes(source, "tethered anion displacement")\n    print(r["outcomes"])'))
text("Only the first input supplies an alkoxide. In Plan routes try O=C1CCOc2ccccc21 from Oc1ccccc1 and O=C(O)CCBr. Form the ether before activating the acid, then close the ring. Otherwise the acid chloride competes for the phenoxide. Allow enough base for both acidic groups.")
text("In Coupling try quinoxaline formation with a vicinal dicarbonyl on CC(=O)C(C)=O and Nc1ccccc1N. Each nitrogen captures a different carbonyl. Compare benzimidazole cyclodehydration with a carboxylic acid using CC(=O)O instead. The two nitrogens capture the same acid carbon. Both net reactions release two waters.")
text("In Single reaction try LiAlH4 diacid reduction on O=C(O)CCC(=O)O. Excess hydride and workup reduce both ends to give OCCCCO. The single-acid rule cannot assume that one free acid survives.")
text("Under Coupling choose activated chloroazine substitution with ammonia. Compare Clc1cnccc1C#N and Clc1cnccc1CC#N with [15NH3]. The ring N is meta in both. Only the first has a directly conjugated ortho nitrile. Try the thiol rule with CCS to see the same site test.")
text("In Plan routes enter CCSC(C)=O and inventory ['CC(=O)O', 'O=S(Cl)Cl', 'CCS']. Enable carbon_stock. The acid supplies the acetyl group and the thiol supplies the ethyl group. Thionyl chloride activates the acid. Compare oxalyl chloride O=C(Cl)C(=O)Cl: both of its carbons leave as gases.")
text("In Predict use CC(=O)Cl, acyl chloride + nucleophile and partner CCS. Follow sulfur attack, carbonyl reformation with chloride departure, and proton capture by triethylamine. Coupling shows acid chloride thiolysis with HCl before base capture. Compare acid bromide thiolysis with CC(=O)Br.")
text("In Coupling try explicit vicinal diol ketone protection on CCC(C)=O and OC[C@H](O)C. Both diol oxygens enter the ring. Compare substituted 1,3-diol aldehyde protection on CC=O and OCC(C)(C)CO. In Single reaction try vicinal diol-releasing cyclic acetal or ketal deprotection on CCC1(C)OCCO1 to recover the ketone and glycol.")
text("For hydrazine annulation of ortho F aryl nitrile (1H), use N#Cc1ccccc1F and NN. The nitrile nitrogen becomes the amino group. Compare the 2H tautomer. In aminoazine annulation of alpha Br carbonyl (primary), use CC(=O)CBr and Nc1ccccn1. Both nitrogens come from the aminoazine. Compare the secondary rule on CC(=O)C(C)Br. These are net transformations without a preferred pathway.")
text("Under Coupling, try terminal alkene epoxidation with a peroxyacid on C=CCC and CC(=O)O[18OH]. The labelled end oxygen enters the epoxide; acetic acid forms alongside it. Compare the two faces without assuming either dominates.")
text("Use activated aryl fluoride substitution with cyanide ion on Fc1ccncc1 and [13C-]#N. Compare Fc1cccnc1: the meta nitrogen does not provide the same activation. Neutral C#N requires separate activation. Try activated bromoazine substitution with a thiol on Brc1ccncc1 and CCS.")
text("Compare alcohol acetylation with acetic anhydride on OCC(O)C and CC(=O)OC(C)=O with alcohol coupling with chloroformate on CCO and COC(=O)Cl. The diol has two unranked sites. Follow both alcohol fragments into the carbonate.")
text("Try phenol coupling with alkyl chloroformate on Oc1ccc(F)cc1 and CCOC(=O)Cl. The phenol oxygen bonds to the carbonyl carbon. Base captures the acid equivalent. For arenethiol displacement of primary bromide with retained chloride, try Sc1ccccc1 and ClCCCBr. The remaining chloride can react again.")
text("For pyrrole or azole N-alkylation with primary bromide, enter CCCBr and Cc1cc[nH]n1. Compare drawn NH and adjacent N. Both sites are candidates, with no preferred site assigned. For ethylene oxide opening use C1CO1 and c1ccc2[nH]ccc2c1. Follow the new two-carbon chain to the alcohol after workup.")
text("Try phthalimide alkylation with primary mesylate on CCCOS(=O)(=O)C and O=C1NC(=O)c2ccccc21. Then run phthalimide hydrazinolysis on the N-propyl product to release propylamine. All three propyl carbons come from the mesylate.")
text("In Coupling try primary amine protection with phthalic anhydride on Nc1cc(C)n[nH]1 and O=C1OC(=O)c2ccccc21. Keep the amino nitrogen under the mask while adding ethyl to a ring nitrogen using CCI. Compare N sites. Phthalimide hydrazinolysis releases the amino group; check competing hydrazine acceptors.")
text("In Retro try CC(C)(C)OC(=O)CC[C@H](F)CN from O=C(O)CC[C@H](F)CNC(=O)OCC1c2ccccc2-c2ccccc21 and C=C(C)C. Allow two steps and trace carbons. Form the tert-butyl ester first, then remove Fmoc with base. Five carbons from the protected acid and four from isobutene remain. Di-tert-butyl dicarbonate has its own donor rule; check competing Boc protection.")
text("In Coupling compare 2-pyridone N-alkylation with primary bromide and the O-alkylation rule on CCBr and O=c1cccc[nH]1. Compare both attachments; solvent and counterion can change the preference. For picoline addition to an aromatic aldehyde use Cc1ccccn1 and O=Cc1ccccc1. Opposite faces give two mirror images.")
text("In Single reaction try Robinson-Gabriel oxazole cyclodehydration on CC(=O)N[C@H](C)C(=O)CC. Replace @ with @@ and repeat. Both give the same ring because that carbon becomes planar.")
text("In Retro try c1ccc(OC2CCCCC2)cc1 from Oc1ccccc1, OC1CCCCC1 and CS(=O)(=O)Cl. The alcohol forms a mesylate. Phenoxide supplies the ether oxygen. Substitution inverts a stereogenic ring carbon, but elimination can give an alkene instead. Compare the tosylate using Cc1ccc(S(=O)(=O)Cl)cc1.")
text("Try O=C1NCc2ccccc21 from COC(=O)c1ccccc1C#N in Retro with two steps and carbon tracing. Selective hydrogenation converts the nitrile to an amine. The amine attacks the neighboring ester, closing a five-membered lactam and releasing methanol. A strong hydride can also reduce the ester and prevent closure.")
text("In Coupling compare both products of phenol acylation with anhydride on Oc1ccc(F)cc1 and CCC(=O)OC(C)=O. Each ester forms with a different acid. In Retro the same mixed anhydride can supply either acyl group even when the phenol is an intermediate.")
text("For 3-amino-1,2,4-triazole from aminoguanidine and methyl ester (1H), use NNC(=N)N and CCC(=O)OC. Compare the 2H and 4H forms: the proton occupies different sites. Methanol and water leave. Match the donor drawing: NN=C(N)N uses the hydrazone tautomer entry. For C/C=C/C(=O)OC check competing conjugate addition.")
text("In Coupling try Fischer indole synthesis with N[15NH]c1ccccc1 and CC(=O)c1ccccc1. The labelled nitrogen stays in the ring. Switch to [15NH2]Nc1ccccc1 and find the label in ammonia instead. The carbonyl carbon becomes position 2 next to nitrogen.")
text("Compare aniline diazotization with nitrous acid on Nc1ccccc1 and O=[15N]O. The label sits on the outer nitrogen of the diazonium ion. In Retro, try Oc1ccccc1 from Nc1ccccc1 and O=NO. Cold diazotization comes before hydrolysis.")
text("For indole C3 cyanation with chlorosulfonyl isocyanate use c1ccc2[nH]ccc2c1 and O=[13C]=NS(=O)(=O)Cl. Find the labelled carbon in the nitrile. The model assumes DMF before aqueous workup.")
text("For N-alkylpyrrole C-acylation with an aromatic acyl chloride use Cn1cccc1 and O=C(Cl)c1ccccc1. Compare substitution next to nitrogen and one position farther away. Each ring product is an alternative; HCl is a formal coproduct.")
text("Which partner supplies the central carbon? In Reactions > Named template > Coupling try dialkyl urea formation with CCN and CN=[13C]=O. The labelled carbon ends up between two nitrogens. For diaryl thiourea formation use Nc1ccccc1 and S=C=Nc1ccc(F)cc1. Sulfur stays attached.")
text("Use a dry, neutral amine. In secondary amine capture of alkyl isocyanate alongside a lactam try CNCCC1CCC(=O)N1 and CCN=C=O. The free amine reacts; strong base could change the site. For primary amine addition to acyl isothiocyanate try CCN and CC(=O)N=C=S. Acyl substitution may compete.")
text("Try 4-nitrophenyl ester aminolysis with CC(=O)Oc1ccc([N+](=O)[O-])cc1 and CCN. The amide and 4-nitrophenol form together. For methyl ester acylation with dimethyl methylphosphonate use COC(=O)c1ccccc1 and COP(C)(=O)OC. Preform the carbon nucleophile. The carbon bonded to P joins the carbonyl carbon. These are net products, not guaranteed major products.")
text("Where did the extra carbon come from? In Reactions > Named template > Coupling try dithiane formation with explicit 1,3-propanedithiol on CC=O and SCCCS. Both sulfurs and all three dithiol carbons enter the ring.")
text("Try oxazoline formation from an aromatic nitrile and amino alcohol on N#Cc1ccccc1 and CC(C)(N)CO. The nitrile carbon stays but its nitrogen leaves as ammonia. The amino alcohol supplies the ring nitrogen and oxygen.")
text("Try alpha hydroxymethylation of a branched nitrile with formaldehyde on CC(C#N)c1ccccc1 and C=O. Formaldehyde supplies CH2OH. In Index > reaction_outcomes use enumerate_faces. Deprotonation removes the original configuration at the carbon next to the nitrile.")
text("Try furan alpha formylation with DMF on Cc1ccco1 and CN(C)C=O. DMF supplies the aldehyde carbon. Its new oxygen comes from water during workup. Compare Cc1cocc1, which has two different open positions next to the ring oxygen.")
text("In Retro > Compare routes try O=Cc1ccc(CCCC(=O)O)o1 from O=C(O)CCCc1ccco1; CCO; CN(C)C=O. Use three steps, one forward level and full tracing. Ethanol temporarily protects the acid as an ester. Hydrolysis releases ethanol after formylation.")
text("Which oxygen enters a benzoxazole? In Reactions > Named template > Coupling try benzoxazole formation from a carboxylic acid and ortho-aminophenol. Enter CC(=O)O and Nc1ccccc1O. The neighboring amino and hydroxyl groups supply the nitrogen and oxygen in Cc1nc2ccccc2o1. The acid supplies the carbon between them. Two waters balance atoms on paper, not the actual Deoxo-Fluor byproducts.")
text("In Retro > Compare routes try N1CCC(CC1)c1nc2ccccc2o1 from COC(=O)C1CCN(C(=O)OC(C)(C)C)CC1; Nc1ccccc1O. Use three steps, one forward level and full tracing. Hydrolyze the ester, form the ring, then remove Boc. Check Boc survival, competing reaction at oxygen and incomplete ring closure.")
text("Which nitrogen forms the urea? In Reactions > Named template > Coupling try secondary aliphatic amine addition to alkyl isocyanate. Enter CNC and CCN=C=O. The amine nitrogen bonds to the carbon in N=C=O. The other nitrogen gains hydrogen, giving CCNC(=O)N(C)C. Use the neutral amine. Water can consume the isocyanate.")
text("In Retro > Compare routes try C=CCN1CCN(C(=O)NCC)CC1=O from CC(C)(C)OC(=O)N1CCNC(=O)C1; C=CCBr; CCN=C=O. Use three steps, one forward level and full tracing. Boc blocks one nitrogen while the lactam (cyclic amide) nitrogen receives an allyl group. Removing Boc frees the amine for the last step.")
text("Can an alkyne add to an aldehyde while keeping its ester? In Reactions > Named template > Coupling try zinc-mediated methyl propiolate addition to an aldehyde. Enter C#CC(=O)OC first and O=Cc1ccccc1 second. This assumes a Me2Zn and ProPhenol premix, then aldehyde and workup. The terminal alkyne carbon bonds to the aldehyde carbon.")
text("In Index > reaction_outcomes check enumerate_faces. The two alcohol configurations are possibilities. No ligand configuration is specified, so neither is ranked. Check for competing methyl transfer.")
text("In Retro > Compare routes try O=C(O)C#CC(=O)c1ccccc1 from C#CC(=O)OC; O=Cc1ccccc1. Use three steps, one forward level and full tracing. Oxidation removes the new stereocenter. Hydrolysis releases methanol, leaving three donor carbons in the acid. Check for unwanted addition to the triple bond.")
text("Where do the three new ring carbons come from? In Reactions > Named template > Coupling try 5-aminopyrazole condensation with diethyl ethoxymethylenemalonate on CCn1nccc1N and CCOC=C(C(=O)OCC)C(=O)OCC. The amino group replaces the ethoxy group on the double bond.")
text("Switch to Single reaction. Try Gould-Jacobs cyclization of a pyrazolylaminomethylenemalonate on CCOC(=O)C(=CNc1ccnn1CC)C(=O)OCC. Use ester hydrolysis on CCOC(=O)c1cnc2c(cnn2CC)c1O, then 4-hydroxypyrazolopyridine-5-carboxylic acid decarboxylation on CCn1ncc2c(O)c(C(=O)O)cnc21.")
text("In Retro > Compare routes try CCn1ncc2c(O)ccnc21 from CCn1nccc1N; CCOC=C(C(=O)OCC)C(=O)OCC. Use four steps, one forward level, competition review and full tracing. The first three steps each release ethanol. Both alkene carbons and one ester carbonyl carbon enter the ring. The other carbonyl carbon leaves as CO2. The 4-hydroxy drawing can also have a 4-oxo tautomer.")
text("Which end of an allyl group joins the ring? In Reactions > Named template > Single reaction try aromatic Claisen rearrangement of an allyl aryl ether on C=CCOc1cc(C)ccc1. The far end bonds at either open position next to oxygen. Try [13CH2]=CCOc1ccccc1 to follow carbon-13 into C=C[13CH2]c1ccccc1O.")
text("Use that phenol in ortho-allylphenol cyclization to a dihydrobenzofuran. Oxygen closes a five-membered ring. In reaction_outcomes use enumerate_faces=True to see both configurations. The default unspecified drawing is not a third stereoisomer.")
text("In Retro > Compare routes try CC1Cc2cc(O)c(C)cc2O1 from CCC(=O)Oc1ccc(O)cc1C; C=CCBr. Use four steps, one forward level, competition review and full carbon tracing. Hydrolysis releases propionic acid last. Check ester survival under hot aluminum alkoxide.")
text("Which sulfur came from the reagent? In Reactions > Named template > Coupling try thiophene chlorosulfonation with chlorosulfonic acid on CCC(=O)Nc1sccc1C and O=S(=O)(O)Cl. Ring sulfur stays in place. The acid provides the new SO2Cl group. Both open positions are candidates. O represents water for atom balance, not an instruction to add water.")
text("In Retro > Compare routes try CCC(=O)Nc1sc(S(=O)(=O)Cl)cc1C from CCC(=O)Cl; Cc1ccsc1N; O=S(=O)(O)Cl. Use two steps, competition review and full tracing. Make the amide first. The acid is required even though it supplies no carbon. Check amide survival and sulfonyl chloride hydrolysis.")
text("Where does the methyl group go on an aminouracil? In Reactions > Named template > Coupling try 6-aminouracil from N-alkylurea and ethyl cyanoacetate with CCNC(N)=O and CCOC(=O)CC#N. The ethyl group on urea stays on ring nitrogen 1. The ester releases ethanol. The nitrile nitrogen becomes the outside amino group.")
text("Try 6-aminouracil N3 methylation with dimethyl sulfate on CCn1c(N)cc(=O)[nH]c1=O with COS(=O)(=O)OC. One methyl transfers. The other stays in the sulfate fragment, shown as methyl hydrogen sulfate for atom accounting.")
text("In Retro > Compare routes try CCn1c(N)cc(=O)n(C)c1=O from CCNC(N)=O; CCOC(=O)CC#N; COS(=O)(=O)OC. Use two steps, competition review and full tracing. Compare N3, both carbonyl oxygens and the outside amino nitrogen. These are alternatives, not a prediction of the major product.")
text("Which halogen stays in a quinazoline? In Reactions > Named template > Coupling try alkoxybenzene ring bromination with molecular bromine on CCOc1ccc(C=O)c(F)c1 and BrBr. Both sites next to ethoxy are open. Neither is ranked. Br represents HBr in the coproduct list.")
text("Try 2-aminoquinazoline from ortho-fluorobenzaldehyde and guanidine on CCOc1cc(F)c(C=O)cc1Br and N=C(N)N. Fluorine leaves; bromine stays. Guanidine supplies both ring nitrogens, C2 and the amino group. The aldehyde carbon becomes C4. F and O represent HF and water before neutralization.")
text("In Retro > Compare routes try CCOc1cc2nc(NC(=O)CC)ncc2cc1Br from CCOc1ccc(C=O)c(F)c1; BrBr; N=C(N)N; CCC(=O)OC(=O)CC. Use three steps, one forward level, competition review and full tracing. The final step transfers a propionyl group to the amino group and releases propionic acid.")
text("Which end of a fused ring becomes a ketone? In Reactions > Named template > Single reaction select aerobic benzylic methylene oxidation in a fused ring. Try c1ccc2c(c1)CCCC2. Both CH2 groups next to benzene give the same ketone by symmetry. Now try CC(=O)Nc1ccc2c(c1)CCCC2. Its two ends give different ketones.")
text("In Retro > Compare routes try CC(=O)Nc1ccc2c(c1)C(=O)CCC2 from Nc1ccc2c(c1)CCCC2; CC(=O)OC(C)=O. Use two steps, one forward level, competition review and full tracing. First acetylate the amine. The oxidation assumes oxygen and a cobalt(II)/NHPI catalyst system. Check further oxidation. Neither ketone is ranked as major.")
text("In Coupling try amine acylation with an anhydride on Nc1ccccc1 and CC(=O)OC(=O)CC. Either acyl group can transfer. The other leaves as a carboxylic acid.")
text("Can hydroxylamine react in two places? In Reactions > Named template > Coupling try COC(=O)c1ccc(C#N)cc1 and NO. Compare hydroxylamine addition to a cyanobenzoic acid or ester with hydroxamate formation from a cyanobenzoate. Attack at the nitrile keeps the ester. Attack at the ester releases methanol and keeps the nitrile. Neither pathway is ranked.")
text("In Retro > Compare routes try COC(=O)c1ccc(-c2noc(C)n2)cc1 from COC(=O)c1ccc(C#N)cc1; NO; CC(=O)OC(C)=O. Use two steps, one forward level, competition review and full tracing. The nitrile supplies C3, hydroxylamine supplies ring oxygen, and one anhydride arm supplies C5 and its methyl group.")
text("In Coupling compare the four 1,2,4-oxadiazole anhydride templates. CCC(N)=NO and CCC(=N)NO are tautomers: a hydrogen and double bond change position. Both give the same ring with acetic anhydride CC(=O)OC(C)=O. With propionic anhydride CCC(=O)OC(=O)CC, C5 carries ethyl instead.")
text("Which carbons survive pyrazole formation? In Retro > Compare routes try O=Cc1cc(-c2ccccc2)n[nH]1 from CC(=O)c1ccccc1; CCOC(=O)C(=O)OCC; NN. Use four steps, one forward level, first exact match, competition review and full carbon tracing.")
text("In Coupling try aryl methyl ketone acylation with diethyl oxalate on the first two inputs. Ethanol leaves. Compare the dimethyl oxalate template with COC(=O)C(=O)OC. Methanol leaves instead.")
text("Use pyrazole carboxylate from a 2,4-dioxoester with CCOC(=O)C(=O)CC(=O)c1ccccc1 and NN. Two waters leave. The N-H positions are tautomers. Try 2,4-dioxoester hydrazinolysis with the same inputs to see competing ester attack.")
text("The route reduces the ester to an alcohol, then oxidizes it to the aldehyde. Allow extra hydride for N-H deprotonation and restore N-H at workup. One oxalate carbon enters the ring and the other becomes the aldehyde carbon. Neither ethyl group remains.")
text("Where do the atoms in an aminopyrimidine come from? In Retro > Compare routes try Nc1nc(-c2ccccc2)ccn1 from CC(=O)c1ccccc1; COC(OC)N(C)C; N=C(N)N. Enable full carbon tracing and first exact match. Allow two steps.")
text("In Coupling try aryl methyl ketone condensation with DMF-DMA using the first two structures. The acetal supplies one carbon. Two methanols leave. Compare E and Z, then use either drawing in enaminone cyclization with guanidine (the third structure). Guanidine supplies the carbon between the ring nitrogens and all three nitrogens. Dimethylamine and water leave.")
text("Try aryl amine addition to alkyl isocyanate on Nc1ccccc1 and CCN=[13C]=O. Find the labelled carbon between the nitrogens. In Retro try CCNC(=O)Nc1ccc(C(N)=O)cc1 from COC(=O)c1ccc(N)cc1; CCN=C=O; N. Make the urea under dry conditions first. Then ammonia converts the ester to an amide, assuming the urea survives.")
text("Which sulfur reagent do I need? In Coupling try aryl bromide methylthiolation with dimethyl disulfide on Brc1ccc(OC)cc1 and CSSC. One methylthio group replaces bromine. CSO represents the other sulfur arm for formal balance, not an isolated product. KOH supplies potassium and hydroxide. Compare the iodide entry on Ic1ccc(OC)cc1.")
text("In Retro > Compare routes try CSc1ccc(C=O)cc1 from Brc1ccc(C=O)cc1; CSSC. Enable protection, full carbon tracing and first exact match. Three steps: mask the aldehyde as an acetal, couple under hot basic conditions, then restore the aldehyde. Only one methyl carbon comes from the disulfide.")
text("In Coupling try aromatic aldehyde condensation with FAMSO on O=Cc1ccccc1 and CSCS(C)=O. The carbon between the sulfur atoms forms a double bond to the aldehyde carbon. Both sulfur atoms stay attached. Compare the unranked E/Z drawings. Water forms alongside each product.")
text("Where does the new carbon come from? In Retro > Compare routes try NCc1ccccc1CO from OCc1ccccc1; CN(C)C=O; CON. Use three steps, one forward level, only stock, full carbon tracing and first exact match. Assume alkoxide formation and ortho metalation before adding DMF. The open aldehyde can cyclize. Its new carbon comes from DMF.")
text("Methoxyamine supplies nitrogen through an oxime ether. After reduction and aqueous workup, its methyl group leaves in methanol. Neither E/Z form is ranked. Replace DMF with N-formylpiperidine (O=CN1CCCCC1) and CON with CCON. Look for piperidine and ethanol. For N-alkylimidazole C2 formylation with DMF try Cn1cncc1 and CN(C)[13CH]=O in Coupling. The label is in the aldehyde.")
text("For N-alkylindole C3 trifluoroacetylation with trifluoroacetic anhydride use Cn1ccc2ccccc21 and O=C(OC(=O)C(F)(F)F)C(F)(F)F. In Single reaction apply base hydrolysis of an aryl trifluoromethyl ketone to the ketone. The acid retains the carbonyl carbon; fluoroform carries off the other carbon.")
text("For Corey-Chaykovsky epoxidation with dimethylsulfonium methylide try CC=O and [13CH2-][S+](C)C. For sulfoxonium use [13CH2-][S+](C)(C)=O. The label enters the epoxide; THF alone cannot supply that carbon. For terminal epoxide opening by pyrrole or azole try CC1CO1 and Cc1cc[nH]n1. Compare the drawn NH and adjacent N. Terminal attack preserves the other C-O bond.")
text("In Retro try CCn1cc(C#N)c(N)n1 from Nc1c(C#N)c[nH]n1 and CCBr in one step. The nitrile can reduce amino nucleophilicity. Compare the two ring nitrogens and the amino group outside the ring. Unranked means no major site is assigned. Without a conjugated electron-withdrawing group, plan for amine protection.")
text("In Coupling compare benzimidazolinone N-arylation with activated chloroazine and the O-arylation entry on Clc1ccncc1 and Cn1c(=O)[nH]c2ccccc21. N attack keeps the carbonyl; O attack makes an ether. For the fluoroazine pair use Fc1ccncc1.")
text("Try double Friedel-Crafts annulation with a 1,3-dichloride on c1ccccc1 and CC(C)(Cl)CC(C)(C)Cl. Compare the five-membered ring with the six-membered ring from the 1,4-dichloride entry and CC(C)(Cl)CCC(C)(C)Cl. Rearrangement and elimination can compete.")
text("For N-alkylbenzimidazole cyclodehydration with a carboxylic acid use CC(=O)O and CNc1ccccc1N. For vicinal diaminoazine cyclodehydration use the same acid and Nc1ncncc1N. Both nitrogens attach to the acid carbon. Two waters leave. Alternative NH positions are tautomers.")
text("Try 1,2,4-oxadiazole from amidoxime and ethyl ester with CC(N)=NO and CCC(=O)OCC. The ring oxygen comes from the amidoxime. Follow the ester oxygens into water and ethanol. If you enter CC(=N)NO, choose the N-hydroxyamidine tautomer rule. Match methyl or ethyl to the ester you have.")
text("For pyrazole from a beta-dimethylamino enal or enone use CC(=O)C=CN(C)C and NN. Both ring nitrogens come from hydrazine. The NH drawings differ in proton placement. Try CNN in both N-substituted rules to see distinct unranked orientations.")
text("In Retro enter Nc1cc(C2CCCCC2)no1 with CCOC(=O)C1CCCCC1, CC#N and NO as separate stock entries. Use two steps, zero forward layers and full carbon tracing. The ethyl ester loses ethanol. Both acetonitrile carbons enter the ring. Compare the 5-amino and 3-aminoisoxazole pathways in Coupling on CC(=O)CC#N and NO; neither orientation is ranked.")
text("Compare secondary alcohol inversion with phthalimide and Dihydropyran THP alcohol protection on C[C@H](O)CC. Use O=C1NC(=O)c2ccccc21 for substitution or C1=COCCC1 for protection. Substitution inverts the alcohol center. Protection keeps the original C-O bond and creates an acetal center with two possible configurations. Try THP alcohol deprotection on CCOC1CCCCO1.")
text("In Retro try CCNC(=O)CCC(=O)NC with COC(=O)CCC(=O)Cl, CN and CCN as separate stock entries. With two steps and one forward layer, inspect how the acid chloride reacts before the ester. The first intermediate must actually be made from stock.")
text("In Coupling try alcohol activation with sulfonyl chloride on C[C@H](O)CC and CS(=O)(=O)Cl. The alcohol oxygen stays attached to carbon. Use the sulfonate in alkyl sulfonate cyanation with cyanide ion and [13C-]#N. The incoming carbon attacks from behind and the oxygen leaves with the sulfonate. The spatial arrangement inverts; recheck priority labels separately. Elimination can compete.")
text("Under Single reaction use vinyl ether hydrolysis on C=COCCC. The original oxygen stays in propanol. Both vinyl carbons leave together in acetaldehyde. Compare C=CCOCCC: an extra carbon separates the double bond and oxygen, so this allyl ether does not match.")
text("In Coupling try sulfonic acid activation with thionyl chloride on CCS(=O)(=O)O and O=S(Cl)Cl. The sulfonyl chloride forms alongside sulfur dioxide and HCl. Assume dry conditions and removal of excess reagent. Use CCS(=O)(=O)Cl and [15NH3] in sulfonyl chloride ammonolysis. Find the labelled nitrogen in the sulfonamide. Cl denotes the HCl equivalent before excess ammonia traps it.")
text("Compare sulfonamide formation with CCN and sulfonamide formation with a secondary amine with CNC. Use the same sulfonyl chloride each time. Count the hydrogens left on nitrogen. Both amine templates assume a separate base and show the organic product only.")
text("In Coupling try cyanohydrin formation with HCN on CCC=O and [13CH]#N. Trace the label to the new nitrile carbon. Compare imine formation with ammonia on CCC=O and [15NH3]. The imine can react without isolation. Use Strecker addition to an NH imine on CCC=[15NH] and [13CH]#N. The amino nitrogen came from ammonia. Cyanide attacks; HCN supplies the nitrile unit overall.")
text("Where did the nitrile carbon come from? In Plan routes try this secondary amine. The first event puts OH and N on the same carbon. Water leaves and cyanide adds through an iminium ion. Treat these as two events in one mixture, with no preferred face. Compare unlabelled C#N: it cannot supply carbon-13.")
story.append(snippet('import organic_chemistry_toolkit as octk\nr = octk.plan_retrosynthesis(\n    "CCC([13C]#N)N1CCCC1", ["CCC=O", "C1CCNC1", "[13CH]#N"],\n    max_steps=2, max_nodes=30, forward_depth=1, stock_only=True,\n    carbon_stock=True, first_match=True, show=False)\nprint(r["steps"][["reaction", "forward_product", "coproducts"]])\nprint(r["steps"].iloc[-1].route_origins)'))
text("In Coupling, try Doebner condensation with malonic acid on CCC=O and O=C(O)CC(=O)O. The product acid has five carbons: three from the aldehyde, two from malonic acid. The other carbon leaves in CO2. Water forms too. E and Z are candidates, not a ranking. The drawing without geometry is for replay.")
text("Try chloroazine substitution with a primary amine on Clc1ccncc1 and CCN. Switch to chloroazine substitution with a secondary amine and N1CCOCC1. Compare Clc1cccnc1: a meta ring nitrogen does not provide the same activation. Under Single reaction, use aryl benzyl ether deprotection on COc1ccc(OCc2ccccc2)cc1. The benzyl group becomes toluene.")
text("In Coupling, use Mitsunobu substitution with phthalimide on CCCO and N1C(=O)c2ccccc2C1=O. Copy the product into Single reaction and run phthalimide hydrazinolysis. Look for CCCN alongside phthalhydrazide. Repeat with Mitsunobu substitution with N-hydroxyphthalimide and ON1C(=O)c2ccccc2C1=O. Now you get CCCON: the incoming partner supplied the oxygen next to nitrogen. These net substitutions model unhindered primary alcohols.")
text("In Predict, enter CSCCCO with Jones or PCC. Oxidation at sulfur competes with oxidation of the alcohol. Try CSCC=C with mCPBA and Compare stereochemistry. An epoxide and a sulfoxide both add one oxygen, so the formula cannot distinguish them. In Single reaction compare sulfide to sulfoxide and sulfide to sulfone on CCSC, then sulfoxide to sulfone on CCS(C)=O. These are possible endpoints, not a ranking.")
text("Try thiophene-2-carboxylic acid protodecarboxylation on O=[13C](O)c1cccs1. The label leaves in carbon dioxide, formed together with thiophene. In Coupling, try reductive amination with ammonia on CC(=O)CC with N as the partner. Both configurations are possible and further alkylation may compete.")
text("Try an azo coupling. Nitrous acid (O=NO) helps form a diazonium ion. The plan selects the requested para product. Look for an ortho alternative in other_products. A route to a target does not establish the product ratio.")
story.append(snippet('import organic_chemistry_toolkit as octk\nplan = octk.plan_retrosynthesis(\n    "Oc1ccc(N=Nc2ccc(F)cc2)cc1", ["Nc1ccc(F)cc1", "O=NO", "Oc1ccccc1"],\n    stock_only=True, carbon_stock=True, first_match=True,\n    max_steps=2, max_nodes=30, show=False)\nprint(plan["steps"][["reaction", "other_products"]])'))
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
text("In Index open acid_base. Enter H2SO4 for pKa and 2 for pH, or run octk.acid_base('H2SO4', pH=2). The three percentages add to 100. Bisulfate and sulfate are nearly equal near the second pKa. The preset uses approximate aqueous pKas of −3 and 1.99; concentrated acid can differ. Try [2.15, 7.20, 12.35] for phosphoric acid or 4.76 for a single pKa.")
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
text("In Synthesis Studio select Fill two gaps and click Load example. M1 is bromoethane, M3 is ethanal and A1 is NaOH. Click Run synthesis. Look for ethanol at M2 and PCC at A2. Why PCC? The intermediate is a primary alcohol and the target is an aldehyde.")
story.append(snippet('import organic_chemistry_toolkit as octk\nr = octk.solve_synthesis_puzzle(["CCBr", "?", "CC=O"],\n    ["NaOH", "?"], choices=["NaBH4", "PCC"])\nprint(r["answers"])'))
text("Select a Scheme and choose an arrow under Inspect. Replay arrow shows electron flow when a verified path matches. Read other product sets and cautions. Apply scheme copies the gaps. Run again after changes. Build route PDF creates a download link. Export HTML includes the selected replay.")
text("New scheme starts with M1. Type SMILES or click Draw node and Use drawing. Add arrow extends the selected node. Enter an Operation and click Set arrow. To include a second reactant, use Add node, enter its structure, then select its M number as Partner on the arrow. Remove arrow keeps the nodes. Delete arrow bypasses the product.")
text("Use ? for a missing reagent or structure. Try formula:C2H4O instead of a structure. Separate choices or possible starts with semicolons. Up to ten paths are displayed from 500 checks. Search order is not a product preference. Missing results may reflect model limits.")
sub("Inspect a migration")
story.append(snippet('run = octk.generate_mechanism("CC(=O)C1CCCCC1",\n    "Baeyer-Villiger", show=False)\nprint(run["candidates"][["products", "rank"]])'))
text("Compare the two possible migrating groups. Neither is ranked here. In Generate mechanism also try Beckmann for ketoximes or Curtius for acyl azides. Curtius stops at the isocyanate. A group can migrate with spatial retention even when the CIP letter changes.")
text("For a chair example, use NaBH4 on O=C1CCC(C(C)(C)C)CC1. Compare the cis and trans alcohols in the chair with equatorial tert-butyl. The preference is qualitative, not a ratio.")
sub("Optional experimental shifts")
text("In Spectroscopy, Load path model selects a locally trained shift-model-v2-paths.json. Choose V2 pooled or a supported solvent. Read the method for each signal: + paths uses substituent corrections, rule is a fallback. Support counts training structures, not certainty. The data and fitted file are not bundled.")
text("In Predict from structure set Prediction solvent. Compare phenol in CDCl3 and DMSO-d6. Selected NH and OH estimates use solvent rules. D2O and CD3OD flag exchange risk: the plot omits flagged peaks but the table counts structural H. Enter a local V2 path in Proton model JSON or click Load neighbor model when available. It includes NH/OH and nearby atom estimates. Check method for pooled estimates. The range still describes the rule.")
story.append(snippet('print(octk.predict_h_nmr("Oc1ccccc1", solvent="DMSO-d6"))'))
section("Fischer projections and rigid groups")
sub("Choose the vertical chain")
text("In Stereo, choose Fischer projection under Analysis. Draw a structure or enter isomeric SMILES and click Run. Use Molecules → Atom numbers to see zero-based indices. For a custom orientation open Index, select fischer_projection and enter a list in backbone, ordered from top to bottom.")
story.append(snippet('import organic_chemistry_toolkit as octk\noctk.fischer_projection("D-Glucose")\na = octk.fischer_projection("N[C@@H](C)C(=O)O", backbone=[3, 1, 2])\nprint(a["rows"][0]["left"])  # NH2'))
text("With COOH above and CH3 below, the amino group is on the left. Horizontal bonds point toward you; vertical bonds point away. The highlighted chain shows the orientation. C[5] means the substituent starts at carbon index 5. Do not infer R or S from a side alone.")
text("Try CC(O)C(=O)O without a backbone. Unspecified groups appear unordered. If there is no suitable open chain, for example in a ring-only structure, read the reason beside the structure. Named sugars use their customary numbering.")
text("In Stereo studio choose Haworth and chair, then D-fructose under Sugar. Read the Fischer OH positions at C3, C4 and C5: left, right, right. The C2 ketone becomes the anomeric carbon. The oxygen from C5 closes the five-membered furanose; the oxygen from C6 closes the six-membered pyranose. Switch alpha to beta: the D-sugar C2 OH moves from down to up and the C1 group moves oppositely. L sugars reverse these directions.")
text("Try D or L fructose, allulose (psicose), sorbose or tagatose. Index → haworth_projection accepts a name or fully specified open-chain aldose or 2-ketose SMILES. The default ring is a drawing choice, not an abundance estimate.")
text("All 15 aldoses and eight ketoses from three through six carbons have Fischer views. Dihydroxyacetone is achiral: omit D and L. Like glyceraldehyde and erythrulose, it cannot close a five- or six-membered ring. Erythrose, threose, ribulose and xylulose can close a furanose. Aldopentoses and hexoses offer both ring sizes. Select Both rings for D-glucose and D-galactose: C4 controls the direction of the C5–C6 side chain in the furanose.")
story.append(snippet('octk.fischer_projection("dihydroxyacetone")\noctk.fischer_projection("L-Erythrulose")\noctk.compare_anomers("D-Ribulose")\noctk.haworth_projection("D-Xylulose", "beta")\noctk.haworth_projection("D-Ribose", ring="pyranose")\noctk.haworth_projection("D-Glucose", ring="furanose")'))
story.append(snippet('octk.fischer_projection("D-Fructose")\noctk.haworth_projection("D-Fructose", "beta")\noctk.compare_anomers("L-Tagatose", ring="pyranose")'))
text("In Stereo studio choose Disaccharides and click Update stereo. Follow the blue oxygen. Maltose has an alpha 1-to-4 link, whereas cellobiose and lactose have beta 1-to-4 links. Lactose starts with galactose instead of glucose. Toggle Free C1: only the reducing glucose changes. Its Fischer view opens that end while keeping C4 linked.")
text("Sucrose joins glucose C1 (alpha) to fructose C2 (beta). Trehalose joins two glucose C1 sites (both alpha). Neither has a free reducing end. Their Fischer views show separate sugars after hydrolysis, not intact open chains. Leave ring on auto.")
text("In Index select carbohydrate under Function. Pick Lactose or D-Ribose under Sugar, leave ring on auto and click Run tool. The ring menu follows your selection. Choose Custom input to enter an open-chain SMILES or use the drawing workspace.")
text("For lactose, Fischer opens only the glucose end. Galactose C1 is locked in the glycosidic bond. Select After hydrolysis to see both Fischer projections: D-galactose and D-glucose differ at C4.")
story.append(snippet('octk.haworth_projection("sucrose")\noctk.compare_anomers("lactose")\noctk.fischer_projection("lactose", hydrolyze=True)\noctk.fischer_projection("maltose")'))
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
text("Try Substrate: C=CC#N and Reagent: 1,3-butadiene, heat on separate lines. Omit Partner because the reagent supplies it. Preview inputs shows the diene first to match the explanation. Open problem copies the wording into Typed reagent. With CCO, try (i) NaH (ii) CH3I or NaH followed by CH3I. Put a reaction temperature before step two.")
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
sub("Read the endpoint before choosing a workup")
text("Alcohol to chloride assumes SOCl2 with pyridine. Chloride attacks from the back at a primary or secondary carbon. A specified reacting center inverts; neighboring centers retain their spatial arrangement. Reassign R/S on the product. To consider ionization or rearrangement, use the HCl reagent profile instead.")
text("In Reactions → Predict, enter acetophenone as CC(=O)c1ccccc1. Leave Partner blank. I2/NaOH gives benzoate; I2/NaOH then H3O+ gives benzoic acid because acid is added after cleavage. Iodoform appears under coproducts. The named haloform cleavage template assumes acid workup and lists both organic fragments together.")
story.append(snippet('for key in ("I2/NaOH", "I2/NaOH then H3O+"):\n    r = octk.predict_reaction("CC(=O)c1ccccc1", key)\n    print(key, r["candidates"].products.tolist())'))
text("In an RLi or LiAlH4 arrow sequence, water or acid represents later workup. An ester takes two hydride transfers. The intermediate aldehyde is reduced again before the alcohol is isolated.")
text("For major-product questions check the favored products. Try C1=CC=CCC1 with HCl: two capture paths give the same connectivity. With CCCBr and NaCCH a blank Solvent assumes dry conditions. Backside attack favors pent-1-yne; propene is a possible minor product. On substituted benzenes a site between two groups can be harder to reach than another directed site.")
text("Try CC(C)C(C)(Br)CC with HOAc and Major product requested. Preferred within elimination only compares alkenes; substitution can compete. In Named template, try CC=O with Wittig ethylidenation. E and Z are distinct. Replay only leaves geometry open for matching a route. In Python, product_outcomes omits this extra drawing; outcomes keeps it.")
text("In Predict, choose HBr for CC#CCCC and check Compare stereochemistry. With one equivalent, H and Br usually end up opposite in this course model. Br and the higher-priority carbon chain are then together (Z). Both bromine positions are possible. Clear Major product requested to see E alternatives. The vinyl cation is formal bookkeeping, not proof of a free intermediate.")
text(r"Try CC/C([2H])=C([2H])\C with H2/Pt. Each [2H] is deuterium. Ordinary H adds from one face of the double bond; compare the two mirror products assuming no isotope exchange. With C=CCCCC and Br2, light, compare direct substitution sites. The allylic radical is resonance stabilized. Addition across the double bond is outside this ranking.")
text("For C[C@H](O)[C@H](Br)CC choose Na2CO3 and leave Partner blank. Carbonate can remove an alcohol proton. Even a little alkoxide can close onto the neighboring carbon as Br leaves. That carbon inverts; the alcohol carbon keeps its arrangement. On five- or six-membered rings draw OH and halogen on opposite faces.")
text("Try O=C(O)c1ccc(O)cc1 with 2 Na2CO3 then EtBr then H3O+. Leave Partner blank. Carbonate removes the acid proton first, then can remove the phenol proton. Assuming both groups lose H+, phenoxide attack is favored in the course model. Compare the competing ester. Both products have formula C9H10O3 after acid workup.")
text("Compare CCC(=O)Cl and CCC(=O)OC with Grignard and Partner C[Mg]Br. Both use two methyl transfers. The ketone reacts again before workup. For CCC(=O)N with LiAlH4, nitrogen stays attached and oxygen leaves bound to aluminum. This is one formal pathway through an imine, not an identification of the aluminum species in solution.")
sub("Use Partner only for a second molecule")
text("For Diels-Alder enter the diene first and an alkene as Partner. The diene must be able to bend into an s-cis arrangement. Compare the two faces without assuming a ratio. For Zn use a simple aldehyde or ketone and an allylic halide such as C=CCBr. For CrCl2/NiCl2 put the vinyl halide and carbonyl in the same molecule and leave Partner blank.")
story.append(snippet('g = octk.generate_mechanism("C=CC=C", "Diels-Alder",\n    second="C/C=C/C", show=False)\nprint(g["steps"][["path", "action", "independent_electrons"]])'))
text("Try C=CCCCC=C with Grubbs II and toluene. Each ring closure releases ethylene. With four vinyl groups compare partial and complete closure, or choose Grubbs II double RCM for two closures. The Zn, Cr and Grubbs models check net products, not elementary metal cycles.")
section("Carbon skeletons and search")
text("Try CC(O)CC with H3PO4/heat in Predict reaction. Turn on Compare stereochemistry and use Explain selected path for 1-butene and the E and Z forms of 2-butene. The alcohol dehydration template favors the internal double bond without choosing E or Z. In Python, octk.reaction_outcomes('CC(O)CC', 'alcohol dehydration')['product_outcomes'] omits the extra replay drawing with unspecified geometry.")
text("An exact route can depend on a minor product. For example, dehydration, hydration and another dehydration can move a double bond. Hydration is reversible and the final dehydration may favor a different alkene. Use avoid_minor=True to exclude routes relying on predicted minor products.")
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
    sub("Trace a ring closure in Retro > Compare routes")
    text("Try Cc1cc(N)n(-c2ccccc2)n1 as target with CC(=O)CC#N and NNc1ccccc1 as stock. The two hydrazine nitrogens become neighbors in the ring. The nitrile nitrogen becomes the amino group outside the ring. The ketone oxygen leaves in water. This is a net reaction, not a prediction of the product ratio.")
    sub("Practice in Retro")
    text("Choose an Example level: Beginner, Intermediate, Advanced or Challenge. Browse the 38 examples without changing your inputs. Try a disconnection before opening Show hint. Load route example opens Compare routes and fills in the target, inventory and limits. Edit them or click Compare routes to solve. Open in Studio copies a route for editing.")
    text("Start with Make ethyl propanoate, then Build pentanal from ethyne. Try Retain a stereocenter and set Z geometry to separate the configuration already in stock from the geometry you must create.")
    sub("Challenge: Converge on ethyl pentanoate")
    text("Compare using bromoethane directly with preparing ethanol separately. Trace four carbons to butanoic acid, two to bromoethane and the new carbonyl to carbon dioxide. Why keep ethanol away from the Grignard reagent?")
    story.append(snippet('''plan = octk.plan_retrosynthesis("CCOC(=O)CCCC", ["CCCC(=O)O", "CCBr", "O=C=O"],
    max_steps=6, max_nodes=40, top=2, stock_only=True,
    diverse_cuts=True, carbon_stock=True, review_competition=True, show=False)
print(plan["steps"][["route", "reaction", "inputs", "depends_on"]])'''))
    text("Remove carbon dioxide and try again. A search cap can hide alternatives. Count transformations across both branches; one template may represent several operations.")
    sub("Trace carbon from labelled CO2")
    text("In Retro select Compare routes and load Trace carbon from labelled CO2. Magnesium inserts into the alkyl chloride. Carbon dioxide supplies the new carboxyl carbon. Acid is added only after addition: starting in water would quench the Grignard reagent.")
    story.append(snippet('''r = octk.plan_retrosynthesis("CCC[13C](=O)O", ["CCCCl", "O=[13C]=O"],
    reagents=["Mg/ether", "CO2/H3O+"], max_steps=2, forward_depth=0,
    carbon_stock=True, stock_only=True, show=False)
print(r["steps"][["inputs", "forward_product", "route_origins"]])'''))
    text("Replace only the stock gas with O=C=O. The target still requests carbon-13, so this inventory no longer works. In Predict reaction use CO2/H3O+ with the gas as the optional second structure to track its label.")
    sub("Add to a ketone beside an aldehyde")
    text("In Retro choose Compare routes and load this example. An aldehyde usually reacts more readily with a Grignard reagent than a ketone. Mask the aldehyde as an acetal, add ethyl to the ketone, then restore the aldehyde. Check whether the ketone could also form an acetal.")
    story.append(snippet('''r = octk.plan_retrosynthesis("CCC(C)(O)CCCCC=O", ["CC(=O)CCCCC=O", "CC[Mg]Br"],
    reagents=["ethylene glycol/H+", "Grignard", "H2O/H+"],
    max_steps=3, max_nodes=24, carbon_stock=True, show=False)
print(r["steps"][["reaction", "reagent_profile", "cautions"]])'''))
    text("Exclude cyclic acetal protection and compare. The allowed reagents cannot make the six-membered alternative. Clear Allowed reagents to try the 1,3-propanediol template. Structural replay does not prove selective formation.")
    sub("Prepare both amide partners")
    text("In Retro select Compare routes, then Prepare both amide partners. Load the example and compare. Hydrogenate the alkene in the ester. Separately replace bromide with azide and reduce it to ethylamine. The final aminolysis needs both products. Excluding the combined amine template shows all four steps. Trace the two carbons on nitrogen back to bromoethane. The ester supplies only the four acyl carbons.")
    story.append(snippet('''r = octk.plan_retrosynthesis("CCCC(=O)NCC", ["C=CCC(=O)OCC", "CCBr"],
    max_steps=4, max_nodes=30, forward_depth=1, carbon_stock=True,
    exclude="halide to primary amine", show=False)
print(r["steps"][["reaction", "inputs", "depends_on", "route_origins"]])'''))
    text("With a large inventory, required starts and fragments resembling the target or its precursors receive priority. The planner still has to reproduce the exact structures. A limited search may miss other routes.")
    sub("Follow both faces through oxidation")
    text("Hydroboration and oxidative workup of 1-ethylcyclohexene can give two trans alcohols. PCC removes the alcohol stereocenter but leaves its neighbor. Inspect other_products: matching one configuration does not establish selective formation. For an unspecified target choose Allow extra final stereo in Retro to inspect variants. Carbon indices refer to the actual forward product.")
    story.append(snippet('''r = octk.plan_retrosynthesis("CC[C@H]1CCCCC1=O", ["CCC1=CCCCC1"],
    max_steps=2, forward_depth=0, carbon_stock=True, show=False)
print(r["steps"][["reaction", "forward_product", "other_products"]])'''))
    sub("Protect an alcohol before two additions")
    text("In Problems enter CC(O)CC(=O)OC.C[Mg]Br>>CC(O)CC(C)(C)O. A dot separates reusable stock entries. Click Open problem and check the structures. In Retro choose four total steps and one forward level, then Compare routes. Mask the free alcohol, use the same Grignard reagent twice, then remove the mask. The ketone represents a reaction stage, not an isolated product.")
    story.append(snippet('''r = octk.plan_retrosynthesis("CC(O)CC(C)(C)O",
    ["CC(O)CC(=O)OC", "C[Mg]Br"], max_steps=4, max_nodes=100,
    forward_depth=1, carbon_stock=True, review_competition=True, show=False)
print(r["steps"][["reaction", "check", "rationale"]])'''))
    text("Other choices include masking an amine before alcohol acylation and protecting a carbonyl before preparing a Grignard reagent for epoxide opening. Check acyl migration and workup compatibility. New templates also cover Cbz and Fmoc primary alcohol carbonates, selected ureas, thioureas and diaryl sulfides.")
    text("Try target [13CH3]N1CC[C@H](N)C1 with stock O=C(OCc1ccccc1)N1CC[C@H](NC(=O)OC(C)(C)C)C1 and [13CH2]=O. Allow protection, require stock carbon and use three steps, 40 nodes and forward depth one. Hydrogenolysis removes Cbz from the ring nitrogen while Boc protects the other nitrogen. Formaldehyde supplies the labelled methyl carbon. Acid removes Boc; the free amine assumes a basic workup.")
    text("For target CCC[13C]#N, require stock carbon and use CCCCl and [13C-]#N. The labelled cyanide ion supplies the last carbon. Replace it with [13CH]#N and allow two steps: HCN deprotonation now comes first. In Named template → Coupling compare alkyl halide cyanation with cyanide ion (backside substitution) and aryl halide cyanation with cyanide ion (metal-mediated coupling). The models accept the free ion or its sodium or potassium salt. These are net structural checks.")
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
text("Try 2-bromobutane with sodium ethoxide and heat. The model favors the internal double bond. By default geometry_options illustrates E and Z. Check Compare stereochemistry to replay them separately. Either hydrogen on the adjacent CH2 can rotate opposite bromine. A preferred position does not choose between E and Z.")
text("Compare c1ccccc1CC(Br)c1ccccc1 with NaOEt at 80 °C. Either adjacent CH2 hydrogen can align opposite bromine by rotation. The model includes both E and Z stilbene as products. It can favor the elimination pathway without preferring one geometry.")
text("Isotope labels: terminal alkyne rules that assume an implicit hydrogen skip an end labelled with [2H]. This reflects limited isotope tracking, not chemical inertness.")
story.append(snippet('''r = octk.predict_reaction("CC(Br)CC", "NaOEt", temperature=80)
print(r["candidates"][["rank", "products", "geometry_options"]])
r = octk.predict_reaction("CC(Br)CC", "NaOEt", temperature=80,
                          enumerate_faces=True)
print(r["favored_groups"], r["favored"])'''))
sub("Track the oxygen in an ether")
text("In Reactions enter CCBr, typed reagent [K+].[13CH3][18O-] and solvent methanol. Leave Partner blank. Compare the direct and after exchange substitution paths with Explain selected path. Direct attack puts both labels in the ether. When the supplied ion first takes a proton from methanol, the solvent supplies the attacking oxygen and both labels stay in the alcohol. The potassium spectator is omitted. The number of paths does not measure a product ratio.")
story.append(snippet('''flow = octk.generate_mechanism("CCBr", "[K+].[13CH3][18O-]",
                               "methanol", show=False)
for row in flow["candidates"].itertuples():
    print(row.products, row.changes["coproducts"])'''))
sub("Read conditions and evidence")
text("In Reactions, choose Predict. Solvent means the medium at the start. THF/H2O can quench a carbon donor; put a later water workup in the reagent sequence instead. Mixed solvents may be unresolved. No prediction does not mean no reaction. Open Conditions and evidence to see what was recognized. Time and molarity are recorded only, not used to infer conversion.")
story.append(snippet('''r = octk.predict_reaction("CCC=O", "CH3MgBr", "THF/H2O")
print(r["reactivity"]["blocked"])
f = octk.generate_mechanism("CCCC=C", "Br2", "water, 0.25 M, 30 min", show=False)
print(f["context"], f["evidence"]["outcome"])'''))
text("Each arrow path checks mapped continuity and required final fragments before display. These formal checks do not establish the fastest pathway. In retrosynthesis, condition_review says whether the selected reagent was replayed. Compare condition_alternatives with the narrower template alternatives.")
text("competing_reactions(60, 70, -15, -25) takes two activation energies and two standard reaction Gibbs energies in kJ/mol. The temperature T is in kelvin. Initial rate shares assume equal prefactors and common rate-law terms. Equilibrium fractions assume ideal interconverting products. Neither is a yield.")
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
def reaction_walkthroughs():
    sub("How to type a reaction from a question")
    text("In Reactions, choose Predict. Enter CC(C)O as Substrate and 1. NaH; 2. CH3I as Typed reagent. Leave Partner blank: methyl iodide is already specified. Hydride removes the alcohol proton, then oxygen attacks the methyl carbon to make an ether. Use Partner for a separately drawn reactant.")
    text("For CCOC(=O)CC try 1. 2 eq. MeMgBr 2. H3O+. The 2 eq. means two copies of the donor in stage one. The ketone reacts again before stage two. For C[C@H](O)CC try TsCl, Et3N then NaCN. Activation retains the arrangement at carbon; substitution inverts it. Add then LiAlH4 then water to reduce the new nitrile. The arrows use formal hydride transfers and omit metal coordination.")
    sub("Follow one atom through separate operations")
    text("Open Synthesis Studio, Sequences and choose Invert an alcohol via acetate. In the Reagent box, then separates operations. DMF belongs only to the acetate stage. Leave the separate Solvent and Temperature fields empty. Run the sequence. Acetate attacks from behind. Hydrolysis then removes the acetyl group without a second inversion.")
    text("Replace NaOAc with potassium benzoate or sodium propionate. Compare the middle structures: the ester changes but the substitution pathway still flips the alcohol once. Elimination can compete.")
    text("In Retro, give CC[C@H](O)CCC as stock and CC[C@@H](O)CCC as the target. Allow three steps and one forward level with carbon_stock enabled. The acetate route flips the center once and all six target carbons trace to stock. PBr3 followed by backside substitution with hydroxide would flip the center twice.")
    text("Try CC[C@H](Br)CCC with KN3 then LAH then water. Track the nitrogen that replaces bromine. It stays on carbon while two nitrogens leave together. These formal arrows omit aluminum coordination. The final amine assumes free-base isolation.")
    story.append(snippet('label = "MsCl, Et3N then NaOAc in DMF then NaOH, water, heat"\n'
                         'r = octk.predict_reaction("C[C@H](O)CCC", label)\n'
                         'for stage in r["candidates"].iloc[0].changes["steps"]:\n'
                         '    print(stage["template"], stage["product"])'))
    text("In Predict, try CCC(=O)CCC=O with 1. 1 equiv. MeMgBr 2. H3O+. The aldehyde is easier to approach than the ketone. Compare ethylene glycol, H+; NaBH4; H3O+. If the aldehyde is masked and isolated first, the ketone reacts instead. Acid restores the aldehyde.")
    text("Try CC(=O)CCC1(C)OCCO1 with 1. EtMgBr 2. H3O+. Ethyl adds to the exposed ketone. A brief rinse may leave the other ketone protected. A longer aqueous acid treatment can uncover it. With no duration given, compare both products.")
    text("For NCCCC=O with HCl (cat.), follow six arrow steps. The amine reaches the aldehyde on the same chain, closing a five-membered ring. Water leaves and the acid returns. The neutral imine assumes water removal and isolation.")
    sub("Compare competing pathways")
    text("For a single step, enter C[C@H]1C[Br+]1 and water. Water opens the bridge from behind. Enter the product C[C@@H]([OH2+])CBr with water to see the separate proton transfer. For another inversion, try CC[C@H](C)[OH+]P(Br)Br with bromide ion.")
    text("Compare ClC1CCCCO1 with MeOH/heat, CCC(Br)C with H2O/heat and FC1(CCl)CCCC1 with NaI/acetone/heat. Look for the bond that breaks. These are substitution paths; heating can also promote elimination. Try CC1C=CC=C1 with NaOMe/MeOH then neutralize. Returning H to the ring can make a new isomer or restore the starting structure.")
    text("If the exercise starts with an ion, stop after the requested step. Use C[CH+]CC with water: oxygen gains a bond and becomes positive. Try C[NH+]=C1CCCC1 with [AlH4-] to track H from aluminum, or C[O+](C)C with [C-]#C to see propyne and dimethyl ether form together.")
    text("Try CCc1ccccc1 with NBS/hv or CCC(C)CC with Br2 light. Each fishhook moves one electron. Propagation consumes a bromine radical and returns another. For C=CC(C)CC with NBS heat, turn on face enumeration and compare capture at either end. Resonance drawings describe one radical.")
    text("Try CCC(O)C(C)C with catalytic sulfuric acid, leaving solvent and temperature blank. Under assumed water removal and equilibration, direct elimination and a hydride shift can lead to the same alkene. With O=C(Cl)CCc1ccccc1 and AlCl3, follow the new ring bond and the return of aromaticity. The free ketone assumes workup.")
    text("Try CCOC(C)=O with hydroxide (first addition). A bare OH- on a supported single ester also assumes this first step. The former carbonyl oxygen becomes negative. Compare NaOH/H2O (excess) to see cleavage and proton transfer. With CC#CCC and HgSO4 H2SO4 H2O, follow water oxygen through an enol (OH on a double-bond carbon) to either ketone. This simplified catalyst cycle does not choose between the two orientations.")
    text("In Problems, choose First ester intermediate. Request: first step stops H3O+ at the protonated carbonyl and water. Remove that line for hydrolysis. With OH- the first step instead adds oxygen. Try CCOC(=O)CC with 1.0 eq. LDA for an enolate before quenching. Only one resonance form is drawn.")
    text("Choose First lactone hydride addition in Problems. After one hydride adds to O=C1OCCC1, the ring is still closed. The O-Al bond and separate lithium ion show the formal charge balance. Remove Request: first step to compare the final diol.")
    text("Choose First enol protonation. H+ is carried by hydronium. Stop at the charged carbonyl and water, then remove Request: first step to see propanal and acid regeneration. The C+-OH and C=OH+ drawings describe the same intermediate.")
    text("In Predict, compare C[CH+]C(C)C with carbocation rearrangement and C=CC(C)CC with MeOH/H+. Follow an adjacent C-H bond toward positive carbon. In the second example methanol can also trap the cation directly. Select Compare stereochemistry to inspect the faces.")
    text("Try CCCC#C with BH3, THF then NaOH, H2O2. Compare both oxygen positions after one addition. Further addition is possible. With C=CCC#C and excess hydrogen, Pt, count three H2 molecules in the net reduction.")
    text("Compare CCC#CCCC with H2, Lindlar Cat. and Na/NH3. The poisoned catalyst delivers both H atoms on one face, favoring Z. For CCC(C)CC compare bromine, heat with Br2/hv. Heat or light can start the chain; the arrows show propagation.")
    text("Try COC(=O)CCC(C)=O with (a) excess LAH in dry THF; (b) acidic work-up. Dry THF is the solvent for reduction. Acid is added later. Remove excess to compare single-site possibilities. With CCCCBr, try sodium thiophenolate (1.3 equiv.) in dimethyl sulfoxide. Sulfur replaces bromide; equivalents describe the amount supplied, not the yield.")
    text("For CCOC(C)=O compare NaOH/H2O (excess) with 1) KOH(aq), heat 2) H3O+. Both release ethanol. In the second example the final arrows show acetate taking a proton from hydronium to give acetic acid. For CCC(=O)Cl with excess NH3, find the ammonia that becomes part of the amide and the one that accepts a proton.")
    text("In Predict, enter CCOC(=O)CBr with PPh3 then n-BuLi then propanal. First make the salt and remove a proton. The resulting ylide reacts with the aldehyde. Follow the oxygen to phosphine oxide. Both alkene geometries are shown; E is favored for this ester-stabilized ylide. No ratio is predicted.")
    text("The same first-step hydronium request works for CCC(=O)NCC. Compare CC(O)=NC with imidic acid tautomerization: a proton shuttle gives a neutral amide. Use CCC(C)=O with ethylamine pH 4 to follow imine formation. With HCN instead, Compare stereochemistry shows both cyanohydrin hands. Reversible addition does not establish a ratio.")
    text("Load drawn ylide olefination. Compare E and Z and follow oxygen into phosphine oxide. The preference assumes dry salt-free conditions. Load acetylide then aqueous workup to follow attack before protonation. For primary alcohol/H+ put a carboxylic acid in Substrate and the alcohol in Partner. Excess alcohol and water removal favor ester formation.")
    text("Try CCC[Li] with 2 n-propyllithium, CuI. The coefficient counts the drawing twice. Use the cuprate with 1-bromocyclohexene for net coupling. Try CCOC(=O)CCCCC(=O)OCC with one equivalent LDA then H3O+, heat. Under dilute conditions, ring closure and hot hydrolysis give a ketone, two ethanol molecules and carbon dioxide. These are net operations.")
    text("Use aluminate collapse on [Li+].CC(OC)O[AlH3-] to see C=O return and the departing methoxy group bind aluminum. This groups bond changes without assigning timing. With CCC(N)=O and HCl, water, heat, follow ammonia into ammonium. With CC1(C)OCCO1 and excess water, catalytic acid, look for both ketone and glycol.")
    text("Enter CC[Li] with (R)-2-methyloxirane then aqueous workup and leave Partner empty. The named epoxide becomes input 1. The drawn donor attacks CH2; the other center retains its spatial arrangement. For two drawings choose alkyl metal then aqueous workup and put the donor in Partner. In Problems choose Protect, extend and oxidize to follow the net stages of a protected Grignard sequence. The aldehyde addition includes its quench; Mg insertion has no elementary arrows.")
    text("Use CC(O)C1CCC1 with H2SO4 in Predict. Assuming dehydrating acid, the strained four-membered ring can expand when water leaves. Choose Explain selected path to see the migrating bond. Compare with a direct elimination. Use H3PO4, heat to specify heating.")
    text("Try C1=CCCCC1 with 1. mCPBA 2. KOH, water. First an oxygen atom bridges the double bond. Hydroxide then attacks the three-membered ring from behind. Follow both oxygens to the opposite faces of the final diol.")
    text("Try CCC(Br)(c1ccccc1)c1ccccc1 with DMSO, heat and then run a separate prediction with water. Two phenyl rings help stabilize the positive charge. Compare loss of a neighboring hydrogen on heating with capture in unheated water.")
    text("Try C=[N+](C)[O-] with cis-2-butene, heat. Choose Explain selected path. Both new bonds form on one face. Change cis to trans to place the methyl groups on opposite ring faces. With [2H][C@H]1C=CC=C[C@H]1[2H] and heat, follow both deuterium labels through ring opening. Two allowed rotations do not imply equal amounts.")
    text("Compare CCCCBr with 1 equivalent calcium carbide and CCCC#N with NaOH, water, heat. The first adds two carbons and stops at an acetylide. The second keeps the nitrile carbon and gives a carboxylate. Both products are negative ions before workup. These net predictions omit metal counterions.")
    story.append(snippet('r = octk.predict_reaction("CC(C)O", "1. NaH; 2. CH3I")\nprint(r["resolved_partner"], r["candidates"].products.tolist())\nprint(r["audit"]["independent"][0]["net_balance"])'))
    text("Commas can group materials. Use numbered stages or then for order. Try 1. DIBAL-H, -78 °C; 2. water with CCC(=O)OC. A typed temperature must agree with Temp (°C). Read notes for assumptions about heat and amount. A tuple lists products made together. preferred_ring compares ring monobromides only; favored_groups compares overall outcomes. Balance alone does not verify electron flow.")
    sub("What changes when I change the order or amount?")
    text("Try CCC1CO1 with MeMgBr, ether then mild H3O+. The carbon donor opens the less crowded end of the epoxide in dry ether. Only then does water give the alcohol. Water at the start would consume the donor. With CCCC#C and 1. NaNH2; 2. CH3CH2I, amide first removes a terminal H. The resulting carbon nucleophile attacks ethyl iodide.")
    text("One equivalent means one mole of reagent per mole of substrate. With CCC#CC compare HBr (1.0 eq.) and 2 equivalents hydrogen bromide. One addition leaves a double bond. Two place two bromines on the same carbon. Amount alone does not choose the carbon.")
    text("Try OCCCC(=O)O with cat. sulfuric acid. Water removal favors a five-membered ester. With CCOC(=O)CC(=O)C and strong H3O+, heat, ketone and ethanol form together. Other fragments lists carbon dioxide. Compare stereochemistry varies new centers. Both mirror images may be favored together.")
    sub("Which atom reacts?")
    text("With CC(=O)c1ccc(O)cc1 and hydroxide ion, the phenolic oxygen loses H before the ketone side chain does. Try CC=CC(=O)C with LDA. Count from the carbonyl: alpha is one carbon away, gamma is three. LDA (gamma) specifies the site; use it only when the question does. Different positions for the negative charge in one delocalized ion are resonance drawings, not extra products.")
    text("Try OCCC[C@H]1CO1 with H+. The tethered alcohol can open the epoxide from behind to make a five- or six-membered ring. Compare NCCCCCl with BuLi, THF. The base removes H from nitrogen before nitrogen attacks the carbon carrying chlorine.")
    text("With CC(N(C)C)CC and 1. excess CH3I 2. Ag2O, H2O 3. heat, look for an alkene and an amine together. With CCC(=O)Cl and NaN3 then H2O/heat, count the amine carbons: the missing one leaves as carbon dioxide. These are net predictions, not full arrow sequences.")
    text("For CC(=O)C=C with 1) KCN 2) H3O+ 3) BH3 4) H3O+, trace the cyanide carbon to CH2OH. This assumes addition two carbons from the carbonyl, full hydrolysis to an acid, drying, and reduction of that acid while the ketone survives. The result is conditional.")
    sub("When should I stop?")
    text("Try CC(=O)CC(O)(C)C with basic aqueous solution, heat. The two acetone molecules form together. With OCC(=O)[C@@H](O)CO and aqueous base, compare four open-chain sugar states, including the original. This is one exchange cycle, not the whole mixture.")
    text("Try CC#[N+][O-] with heat and Partner C#CC(=O)OC. Compare two ways of closing the five-membered ring. Then try C/C=C/Br with Pd(0), triethylamine and Partner C=CC#N. The Heck model keeps the old alkene geometry and favors a new linear E alkene. It predicts products, not individual catalyst steps.")
    text("Try CC[Mg]Br with CO2, then compare 1. CO2 2. H3O+. Before workup, the carboxylate is negative. The acid step adds H. With C[S+](C)C.[I-] and NaH, find the negative carbon beside positive sulfur. This ylide is the answer before further trapping.")
    text("Try Cc1ccccc1Br with NaNH2, NH3. Loss of H next to Br and loss of Br give benzyne. Amide can attack either end. For C=CC=C compare (Z)-pent-2-enal and (E)-pent-2-enal as Typed reagent. The name supplies the partner. Check whether its groups end up on the same or opposite faces of the ring.")
    text("With CNCCC(C)=O and formaldehyde, H+, formaldehyde bridges nitrogen to a carbon next to the ketone. With CC1(OCCO1)CCCCNC and 1. H3O+ 2. NaBH3CN, H+, acid uncovers a ketone before ring closure and reduction. Both are net predictions. With CC(=O)CCCC=C and OsO4 then H+, the open diol has arrow replay; further cyclic ketal formation depends on water activity.")
    sub("Names, order and reaction extent")
    text("With O=C1OCCC1 try (i) two equivalents methyllithium, THF (ii) water. The first addition opens the cyclic ester. The second adds to the ketone. Explain selected path shows both additions and the two workup protons. If using the lactone dropdown, enter C[Li] once as Partner.")
    text("Try OCCCC=C with 1. TBSCl, imidazole 2. mCPBA 3. EtMgBr 4. mild H3O+ 5. TBAF. Protect the OH, form the epoxide, then add ethyl at the terminal carbon. Fluoride removes the protecting group. This net answer leaves the new alcohol configuration open.")
    text("Leave Partner blank when Typed reagent names the second structure. With C=CC#N and 1,3-butadiene, heat, the indexed drawings put the diene first. With CCC#CC=CC and maleic anhydride, an ordinary cycloaddition would require a strained cyclic allene. No reaction is a prediction for these mild conditions only.")
    text("OCCO with butanal, TsOH closes an acetal ring if water is removed. NCC(=O)OC with N-acetyl-L-alanine, DCC, THF forms a peptide bond. Compare the D form. Retention assumes coupling before the original center has time to change configuration.")
    text("For CCOC(=O)CCC(=O)CCC#N with 1. excess LiAlH4 2. H2O, trace all three reduced sites and the released ethanol. The new alcohol face is unspecified. For Brc1ccccc1 with 1. HNO3/H+ 2. NaOMe, separate the acid before adding methoxide. Nitro next to or opposite Br can stabilize the intermediate in substitution.")
reaction_walkthroughs()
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
text("For CC(C)c1ccc(OCC)cc1, compare the default aromatic multiplets with couplings [(4, 5, 8), (10, 11, 8)]. Resolving only the adjacent proton pairs gives two apparent doublets, each integrating to 2H. The 8 Hz spacing is illustrative. Real aromatic patterns can be more complex.")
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
