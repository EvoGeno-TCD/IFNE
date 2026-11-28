#!/usr/bin/env python3
"""Fig. 2a in paper: IFNE presence/absence across 50 mammals with IFNE origin marked.
Inputs: species_tree_for_iTOL.nwk, itol_species_labels.txt (same folder).
Output: Fig2a_IFNE_presence.svg / .pdf / .png"""
import re, logging, matplotlib
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

TREE, LABELS = "species_tree_for_iTOL.nwk", "itol_species_labels.txt"
OUT = "Fig2a_IFNE_presence"

# ---- style (matches figure style key) ----
IFNE, IFNE_TEXT = "#EC5FA0", "#C8357D"   # pink for marks; darker shade for text (4.9:1)
ABSENT_C, INK, MUTED = "#9A9A9A", "#1A1A1A", "#6E6E6E"
NAMES = "common"                        # "common" or "latin"
plt.rcParams.update({"font.family": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                     "svg.fonttype": "none", "pdf.fonttype": 42, "font.size": 6.5})
W_MM, ROW_MM = 118, 2.9

COMMON = {
 "Mus musculus": "House mouse", "Rattus norvegicus": "Brown rat", "Cricetulus griseus": "Chinese hamster",
 "Dipodomys ordii": "Ord's kangaroo rat", "Ochotona princeps": "American pika", "Tupaia chinensis": "Chinese tree shrew",
 "Papio anubis": "Olive baboon", "Macaca mulatta": "Rhesus macaque", "Homo sapiens": "Human",
 "Pan troglodytes": "Chimpanzee", "Galeopterus variegatus": "Sunda colugo", "Ovis aries": "Sheep",
 "Bos taurus": "Cattle", "Tursiops truncatus": "Common bottlenose dolphin", "Orcinus orca": "Orca",
 "Mesoplodon densirostris": "Blainville's beaked whale", "Sus scrofa": "Pig", "Camelus ferus": "Wild Bactrian camel",
 "Equus caballus": "Horse", "Myotis davidii": "David's myotis", "Pteropus alecto": "Black flying fox",
 "Rhinolophus sinicus": "Chinese rufous horseshoe bat", "Vulpes vulpes": "Red fox", "Sorex araneus": "Common shrew",
 "Erinaceus europaeus": "European hedgehog", "Trichechus manatus latirostris": "Florida manatee",
 "Loxodonta africana": "African bush elephant", "Echinops telfairi": "Lesser hedgehog tenrec",
 "Elephantulus edwardii": "Cape rock sengi", "Orycteropus afer afer": "Southern aardvark",
 "Dasypus novemcinctus": "Nine-banded armadillo", "Petauroides volans": "Greater glider",
 "Macropus giganteus": "Eastern grey kangaroo", "Dendrolagus spadix": "Lowlands tree-kangaroo",
 "Lagostrophus fasciatus": "Banded hare-wallaby", "Trichosurus vulpecula": "Common brushtail possum",
 "Lasiorhinus krefftii": "Northern hairy-nosed wombat", "Phascolarctos cinereus": "Koala",
 "Sarcophilus harrisii": "Tasmanian devil", "Isoodon auratus": "Golden bandicoot", "Macrotis lagotis": "Greater bilby",
 "Notoryctes caurinus": "Northern marsupial mole", "Dromiciops gliroides": "Monito del monte",
 "Glironia venusta": "Bushy-tailed opossum", "Caluromysiops irrupta": "Black-shouldered opossum",
 "Caenolestes caniventer": "Gray-bellied caenolestid", "Tachyglossus aculeatus": "Short-beaked echidna",
 "Zaglossus bartoni": "Eastern long-beaked echidna", "Zaglossus attenboroughi": "Attenborough's long-beaked echidna",
 "Ornithorhynchus anatinus": "Platypus"}

# ---- clades with IFNE, and lineage brackets (internal node names or tip ids) ----
PRESENT_CLADE = "clade_Eutherians"
LINEAGES = [("Euarchontoglires", "node0005"), ("Laurasiatheria", "node0015"),
            ("Afrotheria", "node0029"), ("Xenarthra", "sp0031"),
            ("Metatheria", "clade_Metatherians"), ("Prototheria", "clade_Prototherians")]

# ---- parse newick (topology + internal node names) ----
def parse(s):
    s = s.strip().rstrip(";"); i = 0
    def node():
        nonlocal i
        kids = []
        if s[i] == "(":
            i += 1
            while True:
                kids.append(node())
                if s[i] == ",": i += 1; continue
                if s[i] == ")": i += 1; break
        m = re.match(r"[^,();:]*", s[i:]); name = m.group(0); i += len(name)
        if i < len(s) and s[i] == ":":
            m = re.match(r":[^,();]*", s[i:]); i += len(m.group(0))
        return {"name": name, "kids": kids}
    return node()
root = parse(open(TREE).read())
lab = dict(l.split(",", 1) for l in open(LABELS).read().splitlines()
           if re.match(r"sp\d+,", l))

tips, nodes = [], {}
def walk(n, depth, parent=None):
    n["depth"], n["parent"] = depth, parent
    if n["name"]: nodes[n["name"]] = n
    if not n["kids"]:
        n["y"] = len(tips); tips.append(n)
    for k in n["kids"]: walk(k, depth + 1, n)
    if n["kids"]: n["y"] = (n["kids"][0]["y"] + n["kids"][-1]["y"]) / 2
walk(root, 0)
DMAX = max(t["depth"] for t in tips)
def leaves(n): return [n] if not n["kids"] else [x for k in n["kids"] for x in leaves(k)]
present = {t["name"] for t in leaves(nodes[PRESENT_CLADE])}
def inside(n, clade):
    while n is not None:
        if n is clade: return True
        n = n["parent"]
    return False

# ---- layout (mm) ----
N = len(tips); H_MM = N * ROW_MM + 16
X0, XT = 8.0, 40.0                 # root .. tip x
XN, XD, XB = XT + 1.5, 82.0, 87.0  # names, dots, bracket
STEM = 2.5                         # extra depth units given to the two deepest
x_of = lambda d: X0 + (XT - X0) * (min(d, 2) * STEM + max(d - 2, 0)) / (2 * STEM + DMAX - 2)
fig = plt.figure(figsize=(W_MM / 25.4, H_MM / 25.4))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W_MM); ax.set_ylim(H_MM, 0); ax.axis("off")
Y0 = 9.0
y_of = lambda y: Y0 + y * ROW_MM

def draw(n):
    col = INK if inside(n, nodes[PRESENT_CLADE]) else ABSENT_C
    x = XT if not n["kids"] else x_of(n["depth"])
    if n["kids"]:
        ys = [y_of(k["y"]) for k in n["kids"]]
        ax.plot([x, x], [min(ys), max(ys)], color=col, lw=0.6, solid_capstyle="butt")
        for k in n["kids"]:
            kc = INK if inside(k, nodes[PRESENT_CLADE]) else ABSENT_C
            kx = XT if not k["kids"] else x_of(k["depth"])
            ax.plot([x, kx], [y_of(k["y"])] * 2, color=kc, lw=0.6, solid_capstyle="butt")
            draw(k)
draw(root)
ax.plot([X0 - 1.5, X0], [y_of(root["y"])] * 2, color=ABSENT_C, lw=0.6)

# IFNE origin: tick on the eutherian stem
e = nodes[PRESENT_CLADE]; xs = (x_of(e["parent"]["depth"]) + x_of(e["depth"])) / 2
ax.add_patch(Rectangle((xs - 0.45, y_of(e["y"]) - 1.3), 0.9, 2.6, color=IFNE, zorder=5))
ax.text(xs + 0.6, y_of(e["y"]) - 1.9, "IFNE origin", ha="right", va="bottom",
        color=IFNE_TEXT, fontsize=6, fontweight="bold")

# tip labels and presence dots
ax.text(XD, Y0 - 3.2, "IFNE", ha="center", va="bottom", fontsize=6.5, fontweight="bold")
for t in tips:
    y = y_of(t["y"]); p = t["name"] in present
    latin = lab.get(t["name"], t["name"])
    ax.text(XN, y, COMMON.get(latin, latin) if NAMES == "common" else latin, va="center",
            style="normal" if NAMES == "common" else "italic",
            color=INK if p else MUTED, fontsize=6.5)
    if p: ax.plot(XD, y, "o", ms=3.6, mfc=IFNE, mec=IFNE, mew=0.6)
    else: ax.plot(XD, y, "o", ms=3.2, mfc="white", mec=ABSENT_C, mew=0.7)

# lineage brackets
for name, nid in LINEAGES:
    n = nodes.get(nid) or next(t for t in tips if t["name"] == nid)
    ys = [y_of(t["y"]) for t in leaves(n)]; a, b = min(ys) - 0.9, max(ys) + 0.9
    p = inside(n, nodes[PRESENT_CLADE])
    c = MUTED if p else ABSENT_C
    ax.plot([XB, XB], [a, b], color=c, lw=0.6)
    for yy in (a, b): ax.plot([XB - 0.8, XB], [yy, yy], color=c, lw=0.6)
    ax.text(XB + 1.2, (a + b) / 2, name, va="center", fontsize=6.5,
            fontweight="bold" if p else "normal", color=INK if p else MUTED)

# second-level bracket: Eutheria
ys = [y_of(t["y"]) for t in leaves(nodes[PRESENT_CLADE])]; a, b = min(ys) - 0.9, max(ys) + 0.9
XE = XB + 24
ax.plot([XE, XE], [a, b], color=INK, lw=0.6)
for yy in (a, b): ax.plot([XE - 0.8, XE], [yy, yy], color=INK, lw=0.6)
ax.text(XE + 1.4, (a + b) / 2, "Eutheria", rotation=270, va="center", ha="left",
        fontsize=7, fontweight="bold", color=INK)

# legend
yl = y_of(N - 1) + 5.5
ax.plot(X0 - 5, yl, "o", ms=3.6, mfc=IFNE, mec=IFNE); ax.text(X0 - 3, yl, "IFNE ortholog present", va="center")
ax.plot(X0 + 27, yl, "o", ms=3.2, mfc="white", mec=ABSENT_C, mew=0.7); ax.text(X0 + 29, yl, "Absent", va="center")

for ext in ("svg", "pdf", "png"):
    fig.savefig(f"{OUT}.{ext}", dpi=600, facecolor="white")
print("wrote", OUT + ".svg/.pdf/.png")
