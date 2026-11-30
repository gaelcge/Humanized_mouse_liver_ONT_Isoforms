"""
Step 07 - Isoform usage per liver: the share of each gene's reads in each
predicted product (canonical, alternative full-length, mOGT, truncated, no
protein), by treatment group. Descriptive only, no test.

RULES: house-analysis-rules 2026-11-25

WHY THIS WAY
    The user asked to see usage without testing it. Usage is a fraction of a
    gene's reads, so its precision depends on how many reads the liver has:
    the read total is printed above every bar, bars from fewer than
    FADE_BELOW_READS reads are faded, and a pooled bar per group (sum of its
    4 livers) gives the steadier summary. Products, not single isoforms, are
    stacked, so the classes match steps 05-06.

REQUIRES
    steps 01 (reads per isoform and liver) and 05 (product of each isoform)

INPUTS
    <STEP01_DIR>/01_ogt_oga_counts_long.tsv
    <STEP05_DIR>/05_isoform_names.tsv

OUTPUTS (in <OUT_DIR>)
    07_isoform_usage_per_liver.tsv     reads and fraction per gene x liver x product (plus pooled rows)
    07_ogt_oga_isoform_usage.png
    07_plot_isoform_usage.py           frozen copy
    07_provenance.txt

USAGE
    python 07_plot_isoform_usage.py   (every parameter is set in section 0)
"""

# ===========================================================================
# 0. parameters
#
# WHAT: paths, panel and group order, colours, fade threshold.
# WHY:  FADE_BELOW_READS = 5: below 5 reads one read moves a fraction by more
#       than 20 points. A display choice, not a filter: every liver is drawn.
#       Low-read bars are hatched, not faded: a faded dark blue would read as
#       the light-blue product class.
# REF:  none; display threshold set from the per-liver read totals
# ===========================================================================
import hashlib
import shutil
import sys
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Patch

PROJECT_ROOT = ""   # absolute path of the project folder that holds GSE224278/; no default
assert PROJECT_ROOT, "set PROJECT_ROOT in section 0"
PROJECT_ROOT = Path(PROJECT_ROOT)

STEP01_DIR = PROJECT_ROOT / "1_isoforms" / "01_extract_ogt_oga"
STEP05_DIR = PROJECT_ROOT / "1_isoforms" / "05_plot_isoform_classes"
OUT_DIR = PROJECT_ROOT / "1_isoforms" / "07_plot_isoform_usage"

PANEL_ROWS = [("human", "OGT"), ("human", "OGA"), ("mouse", "Ogt"), ("mouse", "Oga")]
GROUP_ORDER = ["AL", "Fast", "DMSO", "Fenofibrate", "Rosiglitazone", "GW4064"]
GROUP_TICK = {"AL": "AL", "Fast": "Fast", "DMSO": "DMSO", "Fenofibrate": "Feno",
              "Rosiglitazone": "Rosi", "GW4064": "GW4064"}
OUTCOME_COLOUR = {   # same classes and colours as step 05; stacking order bottom to top
    "canonical protein": "#0072B2",
    "alternative full-length protein": "#56B4E9",
    "mOGT": "#E69F00",
    "truncated protein, NMD candidate": "#D55E00",
    "no protein (retained intron / non-coding)": "#999999",
}
# legend text: the literature names behind each class (step 06 figure shows each protein)
LEGEND_LABEL = {
    "canonical protein": "canonical: ncOGT (long, nucleocytoplasmic) / OGA-L (long)",
    "alternative full-length protein": "alternative full-length: ncOGT d13-22 / OGA-L with an in-frame skip",
    "mOGT": "mOGT (mitochondrial OGT; human transcript retaining intron 4)",
    "truncated protein, NMD candidate": "truncated OGA, premature stop (NMD candidate, little protein expected)",
    "no protein (retained intron / non-coding)": "no protein: mouse transcript retaining intron 4 (no mOGT start) / non-coding Ogt-205",
}
FADE_BELOW_READS = 5
BAR_WIDTH = 0.8
GAP_BETWEEN_GROUPS = 1.0          # empty slots between treatment groups
GAP_BETWEEN_EXPERIMENTS = 1.6     # extra gap between diet and agonist blocks
DPI = 200
FONT_SIZES = (8, 7, 6)

inputs = {"counts": STEP01_DIR / "01_ogt_oga_counts_long.tsv", "names": STEP05_DIR / "05_isoform_names.tsv"}
for path in inputs.values():
    assert path.is_file(), f"input missing: {path}"
OUT_DIR.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family": "sans-serif", "font.size": FONT_SIZES[0],
                     "axes.titlesize": FONT_SIZES[0], "axes.labelsize": FONT_SIZES[0],
                     "xtick.labelsize": FONT_SIZES[2], "ytick.labelsize": FONT_SIZES[2],
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": DPI})
print(f"OUT_DIR = {OUT_DIR.resolve()}")

# ===========================================================================
# 1. reads per gene x liver x product, and fractions
#
# WHAT: joins each isoform's reads to its product (step 05), sums per product,
#       adds one pooled row per group (sum of its livers), and computes the
#       fraction of the gene's reads. Prints reads per liver per gene.
# ===========================================================================
counts = pd.read_csv(inputs["counts"], sep="\t")
names = pd.read_csv(inputs["names"], sep="\t")
counts = counts.merge(names[["species", "isoform_label", "outcome"]], on=["species", "isoform_label"],
                      validate="many_to_one")
assert set(counts.outcome) <= set(OUTCOME_COLOUR), set(counts.outcome)
per_liver = (counts.groupby(["species", "gene", "group", "replicate", "sample", "outcome"])["reads"]
             .sum().reset_index())
pooled = (per_liver.groupby(["species", "gene", "group", "outcome"])["reads"].sum().reset_index()
          .assign(replicate=0, sample=lambda d: d.group + "_pool"))
usage = pd.concat([per_liver, pooled], ignore_index=True)
usage["gene_reads"] = usage.groupby(["species", "gene", "sample"])["reads"].transform("sum")
usage["fraction"] = usage.reads / usage.gene_reads.where(usage.gene_reads > 0)
gene_reads_per_liver = per_liver.groupby(["species", "gene", "sample"])["reads"].sum()
print(gene_reads_per_liver.groupby(["species", "gene"]).agg(["min", "median", "max"]).to_string())
print(f"livers with < {FADE_BELOW_READS} reads per gene:",
      (gene_reads_per_liver < FADE_BELOW_READS).groupby(["species", "gene"]).sum().to_dict())

# ===========================================================================
# 2. stacked bars per liver, pooled bar per group
#
# WHAT: one panel per species x gene; x = livers in group order, then the
#       group's pooled bar (outlined); bar = fractions by product; n above.
#       Prints the file written.
# ===========================================================================
fig, axes = plt.subplots(len(PANEL_ROWS), 1, figsize=(7.4, 8.4), sharex=True)
positions, tick_labels, group_centres = [], [], {}
x = 0.0
for k, group in enumerate(GROUP_ORDER):
    if k == 2:
        x += GAP_BETWEEN_EXPERIMENTS
    start = x
    for replicate in range(1, 5):
        positions.append((group, replicate, x))
        x += 1
    positions.append((group, 0, x + 0.2))          # pooled bar, set slightly apart
    group_centres[group] = (start + x + 0.2) / 2
    x += 1 + GAP_BETWEEN_GROUPS
for ax, (species, gene) in zip(axes, PANEL_ROWS):
    panel = usage[(usage.species == species) & (usage.gene == gene)]
    for group, replicate, xpos in positions:
        bar = panel[(panel.group == group) & (panel.replicate == replicate)]
        n_reads = int(bar.reads.sum())
        is_pool = replicate == 0
        low_reads = (not is_pool) and n_reads < FADE_BELOW_READS
        bottom = 0.0
        for outcome, colour in OUTCOME_COLOUR.items():
            share = bar.loc[bar.outcome == outcome, "fraction"].sum() if n_reads else 0.0
            if share > 0:
                ax.bar(xpos, share, bottom=bottom, width=BAR_WIDTH, color=colour,
                       hatch="////" if low_reads else None,
                       edgecolor="black" if is_pool else ("white" if low_reads else "none"),
                       linewidth=0.6 if is_pool else 0)
                bottom += share
        if n_reads == 0:
            ax.bar(xpos, 1.0, width=BAR_WIDTH, facecolor="none", edgecolor="#CCCCCC", linewidth=0.4,
                   linestyle=":")
        ax.text(xpos, 1.02, str(n_reads), ha="center", va="bottom", fontsize=FONT_SIZES[2] - 1,
                fontweight="bold" if is_pool else "normal", color="#888888" if low_reads else "black")
    ax.set_ylim(0, 1.12)
    ax.set_yticks([0, 0.5, 1])
    ax.set_ylabel(f"$\\it{{{gene}}}$ ({species})\nfraction of reads")
for group, centre in group_centres.items():
    axes[-1].text(centre, -0.16, GROUP_TICK[group], ha="center", va="top",
                  transform=axes[-1].get_xaxis_transform(), fontsize=FONT_SIZES[1])
for ax in axes:
    ax.set_xticks([p[2] for p in positions])
    ax.set_xticklabels(["pool" if p[1] == 0 else str(p[1]) for p in positions], fontsize=FONT_SIZES[2] - 1)
    ax.tick_params(axis="x", length=0)
fig.align_ylabels(axes)
handles = [Patch(facecolor=c, label=LEGEND_LABEL[o]) for o, c in OUTCOME_COLOUR.items()]
fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=FONT_SIZES[1],
           bbox_to_anchor=(0.5, 0.0), title="predicted product (steps 03-05)", title_fontsize=FONT_SIZES[1])
fig.text(0.5, -0.035,
         f"Bars: livers 1-4 per group, then the group's pooled reads (outlined). Number above = reads for the gene. "
         f"Hatched: fewer than {FADE_BELOW_READS} reads. Descriptive only; no statistical test.",
         ha="center", fontsize=FONT_SIZES[2])
fig.subplots_adjust(left=0.1, right=0.99, top=0.98, bottom=0.14, hspace=0.35)
figure_png = OUT_DIR / "07_ogt_oga_isoform_usage.png"
fig.savefig(figure_png, bbox_inches="tight")
plt.close(fig)

# ===========================================================================
# 3. write the usage table, frozen script copy and provenance
#
# WHAT: writes 07_isoform_usage_per_liver.tsv; prints files and sizes.
# ===========================================================================
def sha256_of(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


usage_tsv = OUT_DIR / "07_isoform_usage_per_liver.tsv"
usage.sort_values(["species", "gene", "group", "replicate", "outcome"]).to_csv(usage_tsv, sep="\t", index=False)
this_script = Path(__file__).resolve()
shutil.copy2(this_script, OUT_DIR / this_script.name)
provenance_lines = [
    "step: 07_plot_isoform_usage",
    f"run_at: {datetime.now().isoformat(timespec='seconds')}",
    f"script: {this_script}  sha256={sha256_of(this_script)}",
    f"python: {sys.version.split()[0]}  pandas: {pd.__version__}  matplotlib: {matplotlib.__version__}",
    *[f"input: {p}  sha256={sha256_of(p)}" for p in inputs.values()],
]
(OUT_DIR / "07_provenance.txt").write_text("\n".join(provenance_lines) + "\n")
for path in [usage_tsv, figure_png]:
    print(f"wrote {path.name}: {path.stat().st_size / 1024:.0f} kB")
