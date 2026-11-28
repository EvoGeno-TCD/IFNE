#!/usr/bin/env python3
"""Fig. 1d: AU topology tests for IFNE placement.

Reads USER TREES table from an IQ-TREE .iqtree file and plots AU p-values
(log axis) with dLnL -  one row per candidate tree.

    python3 fig1d_au_test.py                     # uses topology_test.iqtree
    python3 fig1d_au_test.py topology_test_v2.iqtree # if using updated file - for example

Edit HYPOTHESES so that each tree number (order in candidate_trees.tre) has a label and colour. Rows not listed are skipped.
"""
import re, sys, math, logging, matplotlib
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
matplotlib.use("Agg")
import matplotlib.pyplot as plt

IQTREE = sys.argv[1] if len(sys.argv) > 1 else "topology_test.iqtree"
OUT = "Fig1d_AU_test"

# tree number -> (label, colour). Current run (5 trees):
HYPOTHESES = {
    1: ("ML tree (unconstrained)", "#333333"),
    2: ("IFNE + IFNA",             "#56B4E9"),
    3: ("IFNE + IFNB",             "#0072B2"),
    4: ("IFNE + IFNK",             "#B8860B"),
    5: ("IFNE + IFNW",             "#009E73"),
}
# For topology_test_v2.iqtree (7 trees) use:
# HYPOTHESES = {
#     1: ("ML tree (unconstrained)",          "#333333"),
#     2: ("IFNE + IFNA",                      "#56B4E9"),
#     3: ("IFNE + IFNB",                      "#0072B2"),
#     4: ("IFNE + IFNK",                      "#B8860B"),
#     5: ("IFNE + IFNW/IFNT",                 "#009E73"),
#     6: ("IFNE + IFNA/W/T + marsupial IFN",  "#56B4E9"),
#     7: ("IFNE + IFNA/W/T",                  "#56B4E9"),
# }
ALPHA = 0.05

plt.rcParams.update({"font.family": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                     "svg.fonttype": "none", "pdf.fonttype": 42, "font.size": 6.5,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "xtick.minor.width": 0.4})

# ---- parse USER TREES table ----
txt = open(IQTREE).read()
block = txt.split("USER TREES", 1)[1]
rows = []
for line in block.splitlines():
    m = re.match(r"\s*(\d+)\s+(-?[\d.]+)\s+([\d.]+)\s+.*?([\d.eE+-]+)\s*[+-]\s*$", line)
    if m:
        rows.append(dict(tree=int(m.group(1)), logL=float(m.group(2)),
                         dlnl=float(m.group(3)), p=float(m.group(4))))
if not rows:
    sys.exit("no USER TREES rows found in " + IQTREE)
rows = [r for r in rows if r["tree"] in HYPOTHESES]
rows.sort(key=lambda r: r["dlnl"])
n = len(rows)

# ---- figure ----
W_MM, H_MM = 88, 20 + 7.5 * n
fig = plt.figure(figsize=(W_MM / 25.4, H_MM / 25.4))
ax = fig.add_axes([0.36, 15 / H_MM, 0.39, (H_MM - 21) / H_MM])

pmin = min(r["p"] for r in rows)
lo = 10 ** (math.floor(math.log10(max(pmin, 1e-300))) - 2)
ax.set_xscale("log"); ax.set_xlim(1.6, lo)       # p = 1 on the left
ax.set_ylim(n - 0.5, -0.6)
ax.axvline(ALPHA, color="#555555", lw=0.6, ls=(0, (2.5, 2)))
ax.text(ALPHA, -0.62, f"p = {ALPHA}", ha="center", va="bottom", fontsize=6, color="#555555")

for i, r in enumerate(rows):
    lab, col = HYPOTHESES[r["tree"]]
    ax.axhline(i, color="#EEEEEE", lw=0.6, zorder=0)
    rejected = r["p"] < ALPHA
    ax.plot(max(r["p"], lo), i, "o", ms=5, mfc=col if rejected else "white",
            mec=col, mew=1.2, zorder=3, clip_on=False)
    fig.text(0.34, ax.transData.transform((1, i))[1] / fig.dpi / (H_MM / 25.4), lab,
             ha="right", va="center", fontsize=6.5)
    p_txt = "1" if r["p"] >= 0.9995 else (f"{r['p']:.3f}" if r["p"] >= 0.001 else f"{r['p']:.1e}")
    yfig = ax.transData.transform((1, i))[1] / fig.dpi / (H_MM / 25.4)
    fig.text(0.855, yfig, f"{r['dlnl']:.1f}", ha="right", va="center", fontsize=6.5)
    fig.text(0.985, yfig, p_txt, ha="right", va="center", fontsize=6.5)

top = ax.transData.transform((1, -0.6))[1] / fig.dpi / (H_MM / 25.4)
fig.text(0.855, top + 0.01, "ΔlnL", ha="right", va="bottom", fontsize=6.5, fontweight="bold")
fig.text(0.985, top + 0.01, "p (AU)", ha="right", va="bottom", fontsize=6.5, fontweight="bold")

decades = list(range(0, int(math.log10(lo)) - 1, -10))
ax.set_xticks([10.0 ** d for d in decades])
SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
ax.set_xticklabels(["1" if d == 0 else "10" + str(d).translate(SUP) for d in decades])
ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
ax.set_yticks([])
for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
ax.set_xlabel("AU test p-value", fontsize=6.5, labelpad=2)

# legend
lx = 0.36
fig.text(lx, 0.012, "●", color="#555555", fontsize=7, va="bottom")
fig.text(lx + 0.03, 0.012, "Rejected", fontsize=6.5, va="bottom")
fig.text(lx + 0.17, 0.012, "○", color="#555555", fontsize=7, va="bottom")
fig.text(lx + 0.20, 0.012, "Not rejected", fontsize=6.5, va="bottom")

for ext in ("svg", "pdf", "png"):
    fig.savefig(f"{OUT}.{ext}", dpi=600, facecolor="white")
print(f"{n} trees plotted from {IQTREE} -> {OUT}.svg/.pdf/.png")
