#!/usr/bin/env python3
"""
IFNE shared inactivating mutations figure (Fig. 3B)
====================================================

  a  Cladogram + per-species map of inactivating lesions along the human IFNE
     CDS (codon coordinates). A lesion carried by >1 species in the same
     sharing group is tied by a highlighted column: evidence that it predates
     their split.

  b  Protein-alignment zooms (from TOGA2 protein_alignment_clean) around
     shared premature stops, so the reader can see identity-by-descent.

Changes from previous version
-----------------------------
* Mutation data regenerated from TOGA2 hg38 projections only (one assembly per
  species, named in the accession column). HLbosTau10 projections are not used.
* Plecturocebus removed (HLbos-only projections; not IFNE). Mouse lemurs
  (Microcebus) and pangolins (Pholidota) added. Titi bracket relabelled
  Cheracebus.
* Axis is in codons of human IFNE (NP_795372, 208 aa), as TOGA2 reports codons.
* Codons >= CTERM_START are shaded as 'variable C-terminus, not scored': the
  +2 shift at ~188-191 is present in 95% of intact TOGA2 projections, and
  intact genes carry indels across codons 189-209. Lesions there are drawn
  faded and are excluded from shared counts and loss inference.
* Shared lesions are shaded by whether they are carried by every species in
  the clade(s) involved (gold) or only some (grey-beige).
* Shared lesions are assigned automatically (identical type, codon and label
  within a sharing group) instead of hand-typed share ids. Brackets report
  lesions shared by ALL species vs by a subset; the filled (lineage) star
  needs >= 1 lesion shared by all members.
* Right-hand column: aligned query protein length (aa) from TOGA2. NOTE: aligned lengths (186-212 aa) are close to
  human IFNE (208 aa); bars are drawn on the reference axis for every species.

Output is SVG with live <text> elements (svg.fonttype = 'none').

    python3 ifne_shared_mutations.py

Requires only matplotlib.
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch, Polygon
import math

# =============================================================================
# 0. Switches
# =============================================================================
OUT_SVG   = "IFNE_small_shared_mutations.svg"
OUT_PNG   = "IFNE_small_shared_mutations.png"

CDS_LEN     = 208            # human IFNE, codons (NP_795372)
CTERM_START = 186            # first codon of the unscored C-terminal region
GENE        = "IFNE"
INCLUDE_PANGOLINS = True     # set False to drop the Pholidota block

# Clades whose species may share a lesion across the clade boundary
# (anything else: sharing is counted within a clade only, so a recurrent site
# such as the stop at codon 149 is not tied between unrelated lineages)
SHARE_GROUPS = [{"Caviidae", "Bathyergidae"}]   # Hystricomorpha

# =============================================================================
# 1. Data  -- EDIT THIS BLOCK
# =============================================================================
# (clade, common name, latin name, assembly/accession, aligned aa, lesions)
# Source: TOGA2 hg38 projection, inactivating_mutations (inactivating=YES;
# COMPENSATION entries omitted). pos = codon in human IFNE.
# kind:  'fs' frameshift ('+1', '-2'), 'stop' (codon), 'start', 'del' (needs
#        'end'), 'splice'.
# Optional per-lesion share=False forces a lesion to be treated as unshared.

SPECIES = [
    ("Reference", "Human", "Homo sapiens", "NM_176891.5", 208, []),
    ("Cheracebus", "Lucifer titi monkey", "Cheracebus lucifer", "cheLuc1", 207, [
        dict(kind="stop", pos=55, label="TAA"),
        dict(kind="stop", pos=149, label="TGA"),
        dict(kind="fs", pos=189, label="+2"),
    ]),
    ("Cheracebus", "Black titi monkey", "Cheracebus lugens", "cheLug1", 207, [
        dict(kind="stop", pos=55, label="TAA"),
        dict(kind="stop", pos=149, label="TGA"),
        dict(kind="fs", pos=189, label="+2"),
    ]),
    ("Cheracebus", "Red-headed titi monkey", "Cheracebus regulus", "cheReg1", 207, [
        dict(kind="stop", pos=55, label="TAA"),
        dict(kind="stop", pos=149, label="TGA"),
        dict(kind="fs", pos=189, label="+2"),
    ]),
    ("Cheracebus", "Collared titi monkey", "Cheracebus torquatus", "cheTor1", 207, [
        dict(kind="stop", pos=55, label="TAA"),
        dict(kind="stop", pos=149, label="TGA"),
        dict(kind="fs", pos=189, label="+2"),
    ]),
    ("Microcebus", "Gray mouse lemur", "Microcebus murinus", "micMuri4A", 209, [
        dict(kind="fs", pos=77, label="-1"),
        dict(kind="fs", pos=153, label="+1"),
        dict(kind="fs", pos=158, label="+1"),
        dict(kind="stop", pos=165, label="TAG"),
        dict(kind="fs", pos=188, label="+2"),
    ]),
    ("Microcebus", "Reddish-gray mouse lemur", "Microcebus griseorufus", "micGri1", 210, [
        dict(kind="fs", pos=77, label="-1"),
        dict(kind="fs", pos=153, label="+1"),
        dict(kind="fs", pos=158, label="+1"),
        dict(kind="stop", pos=165, label="TAG"),
        dict(kind="fs", pos=188, label="+2"),
    ]),
    ("Microcebus", "Goodman's mouse lemur", "Microcebus lehilahytsara", "micMit1", 210, [
        dict(kind="fs", pos=77, label="-1"),
        dict(kind="stop", pos=101, label="TAG"),
        dict(kind="stop", pos=125, label="TGA"),
        dict(kind="fs", pos=153, label="+1"),
        dict(kind="fs", pos=158, label="+1"),
        dict(kind="stop", pos=165, label="TAG"),
        dict(kind="fs", pos=188, label="+2"),
    ]),
    ("Microcebus", "Golden-brown mouse lemur", "Microcebus ravelobensis", "micRav1", 209, [
        dict(kind="fs", pos=77, label="-1"),
        dict(kind="stop", pos=101, label="TAG"),
        dict(kind="fs", pos=153, label="+1"),
        dict(kind="fs", pos=158, label="+1"),
        dict(kind="stop", pos=165, label="TAG"),
        dict(kind="fs", pos=188, label="+2"),
    ]),
    ("Microcebus", "Northern rufous mouse lemur", "Microcebus tavaratra", "micTav1", 210, [
        dict(kind="fs", pos=77, label="-1"),
        dict(kind="stop", pos=101, label="TAG"),
        dict(kind="stop", pos=125, label="TGA"),
        dict(kind="fs", pos=153, label="+1"),
        dict(kind="fs", pos=159, label="+1"),
        dict(kind="stop", pos=165, label="TAG"),
        dict(kind="fs", pos=188, label="+2"),
    ]),
    ("Caviidae", "Guinea pig", "Cavia porcellus", "cavPor4", 196, [
        dict(kind="fs", pos=79, label="-1"),
        dict(kind="stop", pos=107, label="TAG"),
        dict(kind="stop", pos=117, label="TAG"),
        dict(kind="fs", pos=149, label="-2"),
        dict(kind="fs", pos=189, label="+2"),
    ]),
    ("Caviidae", "Montane guinea pig", "Cavia tschudii", "cavTsc1", 196, [
        dict(kind="fs", pos=79, label="-1"),
        dict(kind="stop", pos=107, label="TAG"),
        dict(kind="stop", pos=117, label="TAG"),
        dict(kind="fs", pos=149, label="-2"),
        dict(kind="fs", pos=189, label="+2"),
    ]),
    ("Caviidae", "Capybara", "Hydrochoerus hydrochaeris", "hydHyd2", 186, [
        dict(kind="fs", pos=21, label="-1"),
        dict(kind="stop", pos=51, label="TAG"),
        dict(kind="fs", pos=87, label="-1"),
        dict(kind="stop", pos=117, label="TAG"),
        dict(kind="stop", pos=149, label="TGA"),
        dict(kind="fs", pos=169, label="-1"),
        dict(kind="stop", pos=174, label="TAA"),
        dict(kind="fs", pos=189, label="+2"),
    ]),
    ("Bathyergidae", "Cape dune mole-rat", "Bathyergus suillus", "batSui1", 201, [
        dict(kind="fs", pos=13, label="+1"),
        dict(kind="fs", pos=40, label="-1"),
        dict(kind="fs", pos=51, label="+1"),
        dict(kind="fs", pos=58, label="+1"),
        dict(kind="stop", pos=64, label="TAG"),
        dict(kind="fs", pos=136, label="+1"),
        dict(kind="stop", pos=149, label="TGA"),
        dict(kind="stop", pos=174, label="TGA"),
        dict(kind="fs", pos=189, label="-2"),
        dict(kind="fs", pos=201, label="-1"),
    ]),
    ("Bathyergidae", "Ansell's mole-rat", "Fukomys anselli", "fukAnse1", 201, [
        dict(kind="fs", pos=13, label="+1"),
        dict(kind="fs", pos=36, label="-1"),
        dict(kind="fs", pos=51, label="+1"),
        dict(kind="stop", pos=64, label="TAG"),
        dict(kind="fs", pos=130, label="+1"),
        dict(kind="stop", pos=135, label="TAA"),
        dict(kind="stop", pos=149, label="TGA"),
        dict(kind="stop", pos=174, label="TGA"),
        dict(kind="fs", pos=189, label="-2"),
        dict(kind="fs", pos=201, label="-1"),
    ]),
    ("Bathyergidae", "Damara mole-rat", "Fukomys damarensis", "fukDam2", 201, [
        dict(kind="fs", pos=13, label="+1"),
        dict(kind="fs", pos=36, label="-1"),
        dict(kind="fs", pos=51, label="+1"),
        dict(kind="stop", pos=64, label="TAG"),
        dict(kind="fs", pos=130, label="+1"),
        dict(kind="stop", pos=135, label="TAA"),
        dict(kind="stop", pos=149, label="TGA"),
        dict(kind="stop", pos=174, label="TGA"),
        dict(kind="fs", pos=189, label="-2"),
        dict(kind="fs", pos=201, label="-1"),
    ]),
    ("Bathyergidae", "Naked mole-rat", "Heterocephalus glaber", "hetGla5", 198, [
        dict(kind="fs", pos=36, label="-1"),
        dict(kind="fs", pos=50, label="+1"),
        dict(kind="fs", pos=130, label="+1"),
        dict(kind="fs", pos=134, label="-1"),
        dict(kind="fs", pos=136, label="+1"),
        dict(kind="stop", pos=149, label="TGA"),
        dict(kind="stop", pos=174, label="TGA"),
        dict(kind="fs", pos=189, label="+2"),
        dict(kind="fs", pos=209, label="+2"),
    ]),
    ("Pholidota", "Sunda pangolin", "Manis javanica", "manJava4", 212, [
        dict(kind="stop", pos=72, label="TAG"),
        dict(kind="fs", pos=82, label="-1"),
        dict(kind="stop", pos=149, label="TAA"),
        dict(kind="fs", pos=174, label="-1"),
        dict(kind="fs", pos=191, label="+2"),
    ]),
    ("Pholidota", "Chinese pangolin", "Manis pentadactyla", "manPen4", 212, [
        dict(kind="stop", pos=72, label="TAG"),
        dict(kind="fs", pos=82, label="-1"),
        dict(kind="fs", pos=174, label="-1"),
        dict(kind="fs", pos=191, label="+2"),
    ]),
    ("Pholidota", "Tree pangolin", "Phataginus tricuspis", "phaTri2", 212, [
        dict(kind="stop", pos=72, label="TAG"),
        dict(kind="fs", pos=82, label="-1"),
        dict(kind="fs", pos=174, label="-1"),
        dict(kind="fs", pos=188, label="+2"),
    ]),]
if not INCLUDE_PANGOLINS:
    SPECIES = [s for s in SPECIES if s[0] != "Pholidota"]

# Topology for the cladogram (nested tuples of clade names)
TOPOLOGY = (((("Reference", "Cheracebus"), "Microcebus"),
             ("Caviidae", "Bathyergidae")), "Pholidota")

CLADE_LABEL = {
    "Cheracebus":   ("Cheracebus", "Pitheciidae"),
    "Microcebus":   ("Microcebus", "Cheirogaleidae"),
    "Caviidae":     ("Caviidae", "Hystricomorpha"),
    "Bathyergidae": ("Bathyergidae", "Hystricomorpha"),
    "Pholidota":    ("Pholidota", "Manidae"),
}

# Alignment zooms for panel b: TOGA2 protein_alignment_clean, '*' = stop,
# '-' = gap. 'start' = human codon of the first non-gap reference residue.
ALIGNMENTS = [
    dict(title="Shared TAA, codon 55 (Cheracebus)", start=49,
         rows=[("Human",        "SIQQCL-PHRKNFL"),
               ("C. lucifer",   "SIQQCL*-QRKNFM"),
               ("C. lugens",    "SIQQCL*-QRKNFM"),
               ("C. regulus",   "SIQQCL*-QRKNFM"),
               ("C. torquatus", "SIQQCL*-QRKNFM")]),
    dict(title="Shared TAG, codon 165 (Microcebus)", start=160,
         rows=[("Human",            "YSTCA-WAIVQV"),
               ("M. murinus",       "CSSCI*-TIIQV"),
               ("M. griseorufus",   "CSSCI*-TIIQV"),
               ("M. lehilahytsara", "CSSCI*-TIIQV"),
               ("M. ravelobensis",  "CSSCI*-TIIQV"),
               ("M. tavaratra",     "CSSCI*-TIIQV")]),
    dict(title="Shared TAG, codon 72 (Pholidota)", start=69,
         rows=[("Human",           "PQQ-YQKGHTLAI"),
               ("M. javanica",     "P-H*YQKGHTITI"),
               ("M. pentadactyla", "P-H*YQKGHTITI"),
               ("P. tricuspis",    "P-R*YQKRHTITI")]),
]
if not INCLUDE_PANGOLINS:
    ALIGNMENTS = ALIGNMENTS[:2]

# =============================================================================
# 2. Style
# =============================================================================
FONTS = ["Helvetica", "Arial", "Liberation Sans", "DejaVu Sans"]
MONO  = ["Courier New", "Liberation Mono", "DejaVu Sans Mono", "monospace"]
plt.rcParams.update({"font.family": FONTS, "svg.fonttype": "none",
                     "pdf.fonttype": 42})

C_CDS, C_CDS_EDGE = "#8FBDBD", "#4E8C8C"
C_INTACT   = "#1F6B3E"
C_FS       = "#D55E00"
C_FS_TRI   = "#4D4D4D"
C_STOP     = "#111111"
C_START    = "#8C4AA8"
C_DEL      = "#FFFFFF"
C_SHARE    = "#EFE4CB"
C_SHARE_LN = "#A8863C"
C_SHARE_TX = "#7A6126"
C_SUB      = "#EDEBE6"      # shared by a subset of the clade
C_SUB_LN   = "#B5B0A6"
C_SUB_TX   = "#8A857B"
C_TREE     = "#333333"
C_LOSS     = "#D92B30"
C_MUTED    = "#6E6E6E"
C_RULE     = "#BFBFBF"
C_CTERM    = "#E6E6E6"      # unscored C-terminal band
C_FADED    = "#A6A6A6"      # lesions inside the band

FS_TAG, FS_NAME, FS_LAT, FS_SMALL, FS_AXIS = 8, 6, 5, 5, 5.5

W_MM = 230.0
TREE_X0, TREE_X1 = 3.0, 19.0
NAME_X           = 20.5
BAR_X0, BAR_X1   = 73.0, 186.0
COL_AA           = 192.0      # right-hand columns
BRK_X            = 199.0
ROW_TOP          = 13.0
ROW_H            = 10.0
CLADE_GAP        = 2.6
BAR_H            = 3.1

cod2mm = lambda p: BAR_X0 + (min(p, CDS_LEN) / CDS_LEN) * (BAR_X1 - BAR_X0)   # clamp past-stop lesions to the end

# =============================================================================
# 3. Layout + shared-lesion and loss-level inference
# =============================================================================
def leaves(node):
    return [node] if isinstance(node, str) else [x for n in node for x in leaves(n)]

ORDER = leaves(TOPOLOGY)
clades = {}
for clade, common, latin, acc, aa, muts in SPECIES:
    clades.setdefault(clade, dict(name=clade, members=[]))
    for mu in muts:
        mu["scored"] = mu["pos"] < CTERM_START
    clades[clade]["members"].append(dict(common=common, latin=latin, acc=acc,
                                         aa=aa, muts=muts, clade=clade))
ORDER = [c for c in ORDER if c in clades]
clades = [clades[c] for c in ORDER]

y, order = ROW_TOP, []
for cl in clades:
    cl["y0"] = y
    for m in cl["members"]:
        m["y"] = y
        order.append(m)
        y += ROW_H
    cl["y1"] = cl["members"][-1]["y"]
    y += CLADE_GAP
A_BOTTOM = y - CLADE_GAP
ROW_YS = [m["y"] for m in order]
H_MM = A_BOTTOM + 72.0

def group_of(clade):
    for g in SHARE_GROUPS:
        if clade in g:
            return "|".join(sorted(g))
    return clade

# shared = identical (kind, codon, label) in >1 species of the same group;
# only scored lesions are eligible
carriers = {}
for m in order:
    if m["clade"] == "Reference":
        continue
    for mu in m["muts"]:
        if mu["scored"] and mu.get("share", True) is not False:
            key = (group_of(m["clade"]), mu["kind"], mu["pos"], mu["label"])
            carriers.setdefault(key, []).append(m["y"])
shared = {k: dict(pos=k[2], label=k[3], ys=ys)
          for k, ys in carriers.items() if len(ys) > 1}
for m in order:
    for mu in m["muts"]:
        key = (group_of(m["clade"]), mu["kind"], mu["pos"], mu["label"])
        mu["_shared"] = key in shared and mu["scored"]

clade_of_y = {m["y"]: m["clade"] for m in order}
members_of = {cl["name"]: {m["y"] for m in cl["members"]} for cl in clades}
for g in shared.values():
    cls = {clade_of_y[y] for y in g["ys"]}
    g["all"] = all(members_of[c] <= set(g["ys"]) for c in cls)

for cl in clades:
    if cl["name"] == "Reference":
        cl["loss"] = None
        continue
    ys = {m["y"] for m in cl["members"]}
    cl["n_all"] = sum(1 for g in shared.values() if ys <= set(g["ys"]))
    cl["n_sub"] = sum(1 for g in shared.values()
                      if set(g["ys"]) & ys and not ys <= set(g["ys"]))
    cl["loss"] = "lineage" if cl["n_all"] > 0 and len(ys) > 1 else "species"

# =============================================================================
# 4. Canvas
# =============================================================================
fig = plt.figure(figsize=(W_MM / 25.4, H_MM / 25.4), dpi=600)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W_MM); ax.set_ylim(H_MM, 0); ax.axis("off")

def txt(x, y, s, size=FS_NAME, ha="left", va="center", color="black",
        weight="normal", style="normal", family=None, **kw):
    ax.text(x, y, s, fontsize=size, ha=ha, va=va, color=color,
            fontweight=weight, fontstyle=style, family=family or FONTS, **kw)

def line(x0, y0, x1, y1, lw=0.5, color=C_TREE, **kw):
    ax.plot([x0, x1], [y0, y1], lw=lw, color=color, solid_capstyle="butt", **kw)

def star(x, y, r=0.95, filled=True):
    pts = []
    for i in range(10):
        a = -math.pi / 2 + i * math.pi / 5
        rr = r if i % 2 == 0 else r * 0.45
        pts.append((x + rr * math.cos(a), y + rr * math.sin(a)))
    ax.add_patch(Polygon(pts, closed=True,
                         facecolor=C_LOSS if filled else "white",
                         edgecolor=C_LOSS if not filled else "white",
                         lw=0.45 if not filled else 0.25, zorder=7))

# =============================================================================
# 5. Panel a
# =============================================================================
txt(2.0, 4.6, "a", size=FS_TAG, weight="bold", va="top")

# ---- unscored C-terminal band (behind everything) ---------------------------
xb0 = cod2mm(CTERM_START)
ax.add_patch(Rectangle((xb0, ROW_TOP - BAR_H / 2 - 3.5), BAR_X1 - xb0,
                       A_BOTTOM - ROW_TOP + BAR_H + 3.9,
                       facecolor=C_CTERM, edgecolor="none", zorder=0))
txt(BAR_X1, ROW_TOP - BAR_H / 2 - 4.3,
    "Variable\nC-terminus", size=FS_SMALL - 0.5, ha="right",
    va="bottom", color=C_MUTED, linespacing=1.0)

# column headers
txt(COL_AA, ROW_TOP - BAR_H / 2 - 4.3, "Aligned\naa", size=FS_SMALL - 0.5,
    ha="center", va="bottom", color=C_MUTED, linespacing=1.0)

# ---- shared tie-columns -----------------------------------------------------
for g in shared.values():
    x, ys = cod2mm(g["pos"]), sorted(g["ys"])
    for yv in ys:
        ax.add_patch(Rectangle((x - 1.15, yv - BAR_H / 2 - 1.9), 2.3,
                               BAR_H + 3.8,
                               facecolor=C_SHARE if g["all"] else C_SUB,
                               edgecolor="none", zorder=1))
    for ya, yb in zip(ys, ys[1:]):
        adj = ROW_YS.index(yb) - ROW_YS.index(ya) == 1
        ax.plot([x, x], [ya + BAR_H / 2 + 1.9, yb - BAR_H / 2 - 1.9],
                lw=0.4, color=(C_SHARE_LN if g["all"] else C_SUB_LN) if adj else "#C9C9C9",
                ls=(0, (1.6, 1.2)) if adj else (0, (0.6, 1.8)), zorder=2)
    txt(x, ys[0] - BAR_H / 2 - 2.4, g["label"], size=FS_SMALL, ha="center",
        va="bottom", color=C_SHARE_TX if g["all"] else C_SUB_TX,
        weight="bold" if g["all"] else "normal")

# ---- cladogram (generic, from TOPOLOGY) ------------------------------------
cy = {c["name"]: (c["y0"] + c["y1"]) / 2 for c in clades}
X_STEM = 15.5
def depth(node):
    return 0 if isinstance(node, str) else 1 + max(depth(n) for n in node)
DMAX = depth(TOPOLOGY)
def draw(node, d=0):
    """returns y of node; internal nodes placed by depth from root"""
    if isinstance(node, str):
        return cy[node]
    x = TREE_X0 + d * (X_STEM - TREE_X0) / DMAX
    ys = [draw(n, d + 1) for n in node]
    for n, yc in zip(node, ys):
        xc = X_STEM if isinstance(n, str) else TREE_X0 + (d + 1) * (X_STEM - TREE_X0) / DMAX
        line(x, yc, xc, yc, lw=0.6)
    line(x, min(ys), x, max(ys), lw=0.6)
    return sum(ys) / len(ys)
y_root = draw(TOPOLOGY)
line(TREE_X0 - 1.0, y_root, TREE_X0, y_root, lw=0.6)

for c in clades:
    col = C_LOSS if c.get("loss") else C_TREE
    lw  = 0.8 if c.get("loss") else 0.6
    line(X_STEM, cy[c["name"]], TREE_X1, cy[c["name"]], lw=lw, color=col)
    if len(c["members"]) > 1:
        line(TREE_X1, c["y0"], TREE_X1, c["y1"], lw=lw, color=col)
    for m in c["members"]:
        line(TREE_X1, m["y"], NAME_X - 1.2, m["y"], lw=lw, color=col)
    if c.get("loss") == "lineage":
        star((X_STEM + TREE_X1) / 2, cy[c["name"]], filled=True)
    elif c.get("loss") == "species":
        for m in c["members"]:
            star(NAME_X - 3.0, m["y"], filled=False)

# ---- species rows -----------------------------------------------------------
for m in order:
    yv = m["y"]
    txt(NAME_X, yv - 1.15, m["common"], size=FS_NAME)
    txt(NAME_X, yv + 1.55, m["latin"], size=FS_LAT, style="italic",
        color=C_MUTED)
    txt(BAR_X0 - 2.0, yv - 1.15, m["acc"], size=FS_LAT - 0.4, ha="right",
        color=C_MUTED)
    ax.add_patch(FancyBboxPatch(
        (BAR_X0, yv - BAR_H / 2), BAR_X1 - BAR_X0, BAR_H,
        boxstyle="round,pad=0,rounding_size=0.35",
        facecolor=C_CDS, edgecolor=C_CDS_EDGE, lw=0.35, zorder=3))
    txt(COL_AA, yv, f"{m['aa']}", size=FS_SMALL, ha="center", color=C_MUTED)

    if not m["muts"]:
        txt((BAR_X0 + BAR_X1) / 2, yv, "Intact ORF", size=FS_SMALL,
            color=C_INTACT, weight="bold", ha="center")
        continue

    for mu in m["muts"]:
        x, k = cod2mm(mu["pos"]), mu["kind"]
        fc = C_FS if mu["scored"] else C_FADED
        sc = C_STOP if mu["scored"] else C_FADED
        if k == "del":
            x2 = cod2mm(mu["end"])
            ax.add_patch(Rectangle((x, yv - BAR_H / 2), x2 - x, BAR_H,
                                   facecolor=C_DEL, edgecolor=C_CDS_EDGE,
                                   lw=0.35, ls=(0, (1.2, 1.0)), zorder=4))
        elif k == "fs":
            ax.plot([x, x], [yv - BAR_H / 2, yv + BAR_H / 2], lw=0.7,
                    color=fc, zorder=5)
            ax.add_patch(Polygon([(x - 0.75, yv - BAR_H / 2 - 1.5),
                                  (x + 0.75, yv - BAR_H / 2 - 1.5),
                                  (x, yv - BAR_H / 2 - 0.35)], closed=True,
                                 facecolor=C_FS_TRI if mu["scored"] else C_FADED,
                                 edgecolor="none", zorder=5))
        elif k == "stop":
            ax.plot([x, x], [yv - BAR_H / 2 - 0.7, yv + BAR_H / 2 + 0.7],
                    lw=1.1, color=sc, zorder=5)
        elif k == "start":
            ax.plot([x, x], [yv - BAR_H / 2 - 0.7, yv + BAR_H / 2 + 0.7],
                    lw=1.1, color=C_START if mu["scored"] else C_FADED, zorder=5)
        if not mu["_shared"]:
            near_l, near_r = x < BAR_X0 + 5, x > BAR_X1 - 3
            txt(x + (1.0 if near_l else -1.0 if near_r else 0),
                yv - BAR_H / 2 - 1.9, mu["label"], size=FS_SMALL,
                ha="left" if near_l else "right" if near_r else "center",
                va="bottom", color=C_MUTED if mu["scored"] else C_FADED)

# ---- clade brackets -------------------------------------------------------
for c in clades:
    if c["name"] == "Reference":
        txt(BRK_X + 1.2, cy["Reference"], "Reference", size=FS_SMALL,
            weight="bold")
        continue
    y0, y1 = c["y0"] - BAR_H / 2 - 0.4, c["y1"] + BAR_H / 2 + 0.4
    line(BRK_X, y0, BRK_X, y1, lw=0.5, color=C_MUTED)
    line(BRK_X - 0.9, y0, BRK_X, y0, lw=0.5, color=C_MUTED)
    line(BRK_X - 0.9, y1, BRK_X, y1, lw=0.5, color=C_MUTED)
    name, sub = CLADE_LABEL.get(c["name"], (c["name"], ""))
    ym = (y0 + y1) / 2
    txt(BRK_X + 1.2, ym, name, size=FS_SMALL, weight="bold",
        style="italic" if name in ("Cheracebus", "Microcebus") else "normal")

# ---- codon ruler ------------------------------------------------------------
ruler_y = A_BOTTOM + 1.2
line(BAR_X0, ruler_y, BAR_X1, ruler_y, lw=0.35, color="black")
for p in list(range(0, CDS_LEN, 50)) + [CDS_LEN]:
    x = cod2mm(p)
    line(x, ruler_y, x, ruler_y + 1.0, lw=0.35, color="black")
    txt(x, ruler_y + 1.6, str(p), size=FS_AXIS, ha="center", va="top")
txt((BAR_X0 + BAR_X1) / 2, ruler_y + 5.0,
    f"Codon position in human {GENE}", size=FS_AXIS,
    ha="center", va="top")

# =============================================================================
# 6. Legends
# =============================================================================
LG1 = ruler_y + 10.0
LG2 = LG1 + 4.3

def legend_item(x, y, label, draw_fn, pad=5.0):
    draw_fn(x, y)
    txt(x + 3.4, y, label, size=FS_SMALL, va="center")
    return x + 3.4 + len(label) * 1.05 + pad

legend_item(TREE_X0 + 1.0, LG1, "Lineage-level loss",
            lambda x, y: star(x + 0.4, y, filled=True))
legend_item(TREE_X0 + 1.0, LG2, "Species-level loss",
            lambda x, y: star(x + 0.4, y, filled=False))

row1 = [
    ("CDS", lambda x, y: ax.add_patch(Rectangle(
        (x - 1.0, y - 1.1), 3.4, 2.2, facecolor=C_CDS,
        edgecolor=C_CDS_EDGE, lw=0.35))),
    ("Frameshift indel", lambda x, y: (
        ax.plot([x, x], [y - 1.2, y + 1.2], lw=0.7, color=C_FS),
        ax.add_patch(Polygon([(x - 0.75, y - 2.4), (x + 0.75, y - 2.4),
                              (x, y - 1.3)], closed=True, facecolor=C_FS_TRI)))),
    ("Premature stop", lambda x, y: ax.plot(
        [x, x], [y - 1.5, y + 1.5], lw=1.1, color=C_STOP)),
]
row2 = [
    ("Shared by all in clade", lambda x, y: ax.add_patch(Rectangle(
        (x - 1.0, y - 1.8), 3.0, 3.6, facecolor=C_SHARE, edgecolor="none"))),
    ("Shared by some", lambda x, y: ax.add_patch(Rectangle(
        (x - 1.0, y - 1.8), 3.0, 3.6, facecolor=C_SUB, edgecolor="none"))),
    ("Not scored", lambda x, y: ax.add_patch(Rectangle(
        (x - 1.0, y - 1.8), 3.0, 3.6, facecolor=C_CTERM, edgecolor="none"))),
]
for row, yy in ((row1, LG1), (row2, LG2)):
    x = BAR_X0
    for label, draw_fn in row:
        x = legend_item(x, yy, label, draw_fn)

# =============================================================================
# 7. Panel b: protein alignment zooms
# =============================================================================
B_TOP = LG2 + 8.0
txt(2.0, B_TOP, "b", size=FS_TAG, weight="bold", va="top")

CELL, LBL_W, RH = 1.7, 22.0, 3.3
BLK_Y = B_TOP + 6.2
bx = 8.0
for blk in ALIGNMENTS:
    ncol = max(len(s) for _, s in blk["rows"])
    seq_x0 = bx + LBL_W
    txt(bx, BLK_Y - 2.6, blk["title"], size=FS_SMALL, weight="bold")
    hl = sorted({i for _, s in blk["rows"][1:] for i, ch in enumerate(s)
                 if ch == "*"})
    for i in hl:
        ax.add_patch(Rectangle((seq_x0 + i * CELL, BLK_Y - 1.7), CELL,
                               len(blk["rows"]) * RH + 0.2,
                               facecolor="#FBD9D9", edgecolor="none", zorder=0))
    for r, (name, seq) in enumerate(blk["rows"]):
        ry = BLK_Y + r * RH
        txt(seq_x0 - 1.5, ry, name, size=FS_SMALL, ha="right",
            style="italic" if r else "normal")
        for i, ch in enumerate(seq):
            col = "#C0392B" if ch == "*" else ("#9A9A9A" if ch == "-" else "#333333")
            txt(seq_x0 + i * CELL + CELL / 2, ry, ch, size=FS_SMALL,
                ha="center", color=col, family=MONO,
                weight="bold" if ch == "*" else "normal")
    # ruler: human codon numbers on non-gap reference columns
    ry = BLK_Y + len(blk["rows"]) * RH - 0.8
    line(seq_x0, ry, seq_x0 + ncol * CELL, ry, lw=0.3, color=C_RULE)
    k = blk["start"]
    for i, ch in enumerate(blk["rows"][0][1]):
        if ch == "-":
            continue
        if k % 5 == 0:
            x = seq_x0 + i * CELL + CELL / 2
            line(x, ry, x, ry + 0.8, lw=0.3, color=C_RULE)
            txt(x, ry + 1.3, str(k), size=FS_AXIS - 0.5, ha="center",
                va="top", color=C_MUTED)
        k += 1
    bx = seq_x0 + ncol * CELL + 12.0


# =============================================================================
# 8. Export
# =============================================================================
fig.savefig(OUT_SVG, format="svg", facecolor="white")
fig.savefig(OUT_PNG, format="png", dpi=600, facecolor="white")
print("wrote", OUT_SVG, "and", OUT_PNG)
