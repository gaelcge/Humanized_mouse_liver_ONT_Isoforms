"""
Step 02 - Plots of OGT and OGA isoforms: TPM per treatment group, and exon
structures, human and mouse.

RULES: house-analysis-rules 2026-11-25

WHY THIS WAY
    Every replicate is drawn (4 per group) with a median tick, because most
    isoforms have 0 to 3 reads per sample: a mean with an error bar would hide
    that the signal is a handful of molecules. No test is run: at 1 to 17 reads
    per isoform over 24 samples there is no power, and a p-value would invite
    a claim the data cannot carry.
    Each panel has its own y-axis (TPM ranges from ~1 to ~70 between isoforms);
    the total read count is printed in each panel title instead.

REQUIRES
    step 01 (isoform table, exons, counts, splice events)

INPUTS (in <STEP01_DIR>)
    01_ogt_oga_transcripts.tsv, 01_ogt_oga_exons.tsv, 01_ogt_oga_counts_long.tsv,
    01_intron_chain_vs_annotated.tsv

OUTPUTS (in <OUT_DIR>)
    02_ogt_oga_tpm_by_group.png/.pdf      4 rows (species x gene) x up to 4 isoforms
    02_ogt_oga_exon_structures.png/.pdf   one panel per species x gene, isoforms as rows
    02_median_tpm_by_group.tsv            the medians drawn as ticks
    02_plot_ogt_oga_isoforms.py      frozen copy of this script
    02_provenance.txt

USAGE
    python 02_plot_ogt_oga_isoforms.py   (every parameter is set in section 0)
"""

# ===========================================================================
# 0. parameters
#
# WHAT: paths, panel order, colours. Asserts step 01 outputs exist.
# ===========================================================================
import hashlib
import shutil
import sys
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT_ROOT = ""   # absolute path of the project folder that holds GSE224278/; no default
assert PROJECT_ROOT, "set PROJECT_ROOT in section 0"
PROJECT_ROOT = Path(PROJECT_ROOT)
STEP01_DIR = PROJECT_ROOT / "1_isoforms" / "01_extract_ogt_oga"
OUT_DIR = PROJECT_ROOT / "1_isoforms" / "02_plot_ogt_oga_isoforms"

PANEL_ROWS = [("human", "OGT"), ("human", "OGA"), ("mouse", "Ogt"), ("mouse", "Oga")]
ASSEMBLY = {"human": "hg38", "mouse": "mm10"}
GROUP_ORDER = ["AL", "Fast", "DMSO", "Fenofibrate", "Rosiglitazone", "GW4064"]
GROUP_TICK = {"AL": "AL", "Fast": "Fast", "DMSO": "DMSO", "Fenofibrate": "Feno",
              "Rosiglitazone": "Rosi", "GW4064": "GW4064"}
# Okabe-Ito colours; the two diet groups share the blue family
GROUP_COLOUR = {"AL": "#56B4E9", "Fast": "#0072B2", "DMSO": "#7F7F7F",
                "Fenofibrate": "#E69F00", "Rosiglitazone": "#CC79A7", "GW4064": "#009E73"}
GAP_BETWEEN_EXPERIMENTS = 0.8            # x-gap separating the diet and agonist experiments
JITTER_WIDTH = 0.12
SEED = 0
DPI = 200
FONT_SIZES = (8, 7, 6)                    # titles/labels, annotations, ticks

inputs = {name: STEP01_DIR / name for name in
          ["01_ogt_oga_transcripts.tsv", "01_ogt_oga_exons.tsv",
           "01_ogt_oga_counts_long.tsv", "01_intron_chain_vs_annotated.tsv"]}
for path in inputs.values():
    assert path.is_file(), f"step 01 output missing: {path}"
OUT_DIR.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family": "sans-serif", "font.size": FONT_SIZES[0],
                     "axes.titlesize": FONT_SIZES[0], "axes.labelsize": FONT_SIZES[0],
                     "xtick.labelsize": FONT_SIZES[2], "ytick.labelsize": FONT_SIZES[2],
                     "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": DPI})
print(f"OUT_DIR = {OUT_DIR.resolve()}")

# ===========================================================================
# 1. load step 01 tables
#
# WHAT: reads the four tables; prints isoforms per species x gene.
# ===========================================================================
isoforms = pd.read_csv(inputs["01_ogt_oga_transcripts.tsv"], sep="\t")
exons = pd.read_csv(inputs["01_ogt_oga_exons.tsv"], sep="\t")
counts_long = pd.read_csv(inputs["01_ogt_oga_counts_long.tsv"], sep="\t")
events = pd.read_csv(inputs["01_intron_chain_vs_annotated.tsv"], sep="\t")
assert set(counts_long.group) == set(GROUP_ORDER), set(counts_long.group)
isoforms = isoforms.merge(events[["species", "isoform_label", "events"]],
                          on=["species", "isoform_label"], validate="one_to_one")
print(isoforms.groupby(["species", "gene"]).size().to_string())

# x position of each group: the agonist block starts after a gap
group_x = {}
for k, group in enumerate(GROUP_ORDER):
    group_x[group] = k + (GAP_BETWEEN_EXPERIMENTS if k >= 2 else 0)

# ===========================================================================
# 2. TPM per group, one panel per isoform
#
# WHAT: rows = species x gene, columns = isoforms by total reads; each point
#       is one liver, black tick = group median. Prints the median TPM per
#       group for each isoform.
# ===========================================================================
rng = np.random.default_rng(SEED)
n_cols = int(isoforms.groupby(["species", "gene"]).size().max())
fig, axes = plt.subplots(len(PANEL_ROWS), n_cols, figsize=(7.2, 7.4), squeeze=False)
median_rows = []
for r, (species, gene) in enumerate(PANEL_ROWS):
    row_isoforms = (isoforms[(isoforms.species == species) & (isoforms.gene == gene)]
                    .sort_values("total_reads", ascending=False))
    for c in range(n_cols):
        ax = axes[r, c]
        if c >= len(row_isoforms):
            ax.set_visible(False)
            continue
        iso = row_isoforms.iloc[c]
        values = counts_long[counts_long.tpm_row_id == iso.tpm_row_id]
        assert len(values) == 24, (iso.isoform_label, len(values))
        for group in GROUP_ORDER:
            tpm_group = values.loc[values.group == group, "tpm"].to_numpy()
            x0 = group_x[group]
            ax.scatter(x0 + rng.uniform(-JITTER_WIDTH, JITTER_WIDTH, len(tpm_group)),
                       tpm_group, s=9, color=GROUP_COLOUR[group], edgecolor="white",
                       linewidth=0.3, zorder=3, rasterized=True)
            median_tpm = float(np.median(tpm_group))
            ax.plot([x0 - 0.28, x0 + 0.28], [median_tpm, median_tpm], color="black",
                    linewidth=1.0, zorder=2)
            median_rows.append({"species": species, "gene": gene,
                                "isoform_label": iso.isoform_label, "group": group,
                                "median_tpm": round(median_tpm, 2),
                                "livers_detected": int((tpm_group > 0).sum())})
        ax.set_xticks([group_x[g] for g in GROUP_ORDER])
        ax.set_xticklabels([GROUP_TICK[g] for g in GROUP_ORDER], rotation=90)
        ax.set_title(f"{iso.isoform_label}\n{iso.total_reads} reads, "
                     f"{iso.samples_detected}/24 livers", loc="left",
                     fontsize=FONT_SIZES[1])
        ax.set_ylim(bottom=-0.06 * max(values.tpm.max(), 1))
        ax.margins(x=0.06)
        if c == 0:
            ax.set_ylabel("TPM")
    # row header: italic gene symbol and species
    axes[r, 0].annotate(f"$\\it{{{gene}}}$ ({species})", xy=(-0.42, 0.5),
                        xycoords="axes fraction", rotation=90, ha="center", va="center",
                        fontsize=FONT_SIZES[0])
fig.text(0.5, 0.005, "Diet: AL ad libitum, Fast 24 h  |  Agonists after 6 h fast: DMSO, "
         "fenofibrate (PPARa), rosiglitazone (PPARg), GW4064 (FXR)   n = 4 livers per group",
         ha="center", fontsize=FONT_SIZES[1])
fig.tight_layout(rect=(0.03, 0.02, 1, 1), h_pad=1.2, w_pad=0.8)
tpm_png = OUT_DIR / "02_ogt_oga_tpm_by_group.png"
fig.savefig(tpm_png, bbox_inches="tight")
fig.savefig(tpm_png.with_suffix(".pdf"), bbox_inches="tight")   # vector copy for print
plt.close(fig)
medians = pd.DataFrame(median_rows)
print(medians.pivot_table(index=["species", "gene", "isoform_label"], columns="group",
                          values="median_tpm", sort=False)[GROUP_ORDER].to_string())

# ===========================================================================
# 3. exon structures
#
# WHAT: one panel per species x gene; each isoform is a row, exons as boxes on
#       genomic coordinates, introns as lines; label gives reads and the splice
#       difference from the annotated comparison isoform (step 01 section 5).
#       Prints the panels drawn.
# ===========================================================================
fig, axes = plt.subplots(len(PANEL_ROWS), 1, figsize=(7.2, 7.0), squeeze=False)
for r, (species, gene) in enumerate(PANEL_ROWS):
    ax = axes[r, 0]
    row_isoforms = (isoforms[(isoforms.species == species) & (isoforms.gene == gene)]
                    .sort_values("total_reads", ascending=False).reset_index(drop=True))
    for k, iso in row_isoforms.iterrows():
        y = -k
        iso_exons = exons[exons.tpm_row_id == iso.tpm_row_id]
        colour = "#333333" if iso.events == "same intron chain" else "#0072B2"
        ax.plot([iso.start, iso.end], [y, y], color=colour, linewidth=0.7, zorder=1)
        for _, ex in iso_exons.iterrows():
            ax.add_patch(plt.Rectangle((ex.start, y - 0.28), ex.end - ex.start + 1, 0.56,
                                       facecolor=colour, edgecolor="none", zorder=2))
        ax.text(1.01, y, f"{iso.isoform_label}  ({iso.total_reads} reads)",
                transform=ax.get_yaxis_transform(), va="bottom", fontsize=FONT_SIZES[1])
        ax.text(1.01, y, iso.events, transform=ax.get_yaxis_transform(), va="top",
                fontsize=FONT_SIZES[2], color="#555555")
    chrom, strand = row_isoforms.chrom.iloc[0], row_isoforms.strand.iloc[0]
    ax.set_ylim(-len(row_isoforms) + 0.4, 0.6)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.margins(x=0.01)
    ax.set_title(f"$\\it{{{gene}}}$ ({species}), {chrom} {strand} strand, {ASSEMBLY[species]}",
                 loc="left")
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(
        lambda v, _: f"{v / 1e6:.2f} Mb"))
    print(f"  {species} {gene}: {len(row_isoforms)} isoforms")
fig.text(0.01, 0.01, "dark = same intron chain as the annotated comparison isoform; "
         "blue = differs (event named under the label; intron numbers 5'->3' "
         "along the comparison isoform)", fontsize=FONT_SIZES[1])
# explicit margins: tight_layout cannot reserve the right-hand label column
fig.subplots_adjust(left=0.02, right=0.56, top=0.96, bottom=0.08, hspace=0.55)
structure_png = OUT_DIR / "02_ogt_oga_exon_structures.png"
fig.savefig(structure_png, bbox_inches="tight")
fig.savefig(structure_png.with_suffix(".pdf"), bbox_inches="tight")
plt.close(fig)

# ===========================================================================
# 4. frozen script copy and provenance
#
# WHAT: copies this script beside its figures; writes input checksums.
# ===========================================================================
def sha256_of(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


this_script = Path(__file__).resolve()
shutil.copy2(this_script, OUT_DIR / this_script.name)
medians.to_csv(OUT_DIR / "02_median_tpm_by_group.tsv", sep="\t", index=False)
provenance_lines = [
    "step: 02_plot_ogt_oga_isoforms",
    f"run_at: {datetime.now().isoformat(timespec='seconds')}",
    f"script: {this_script}  sha256={sha256_of(this_script)}",
    f"python: {sys.version.split()[0]}  pandas: {pd.__version__}  "
    f"matplotlib: {matplotlib.__version__}",
    *[f"input: {p}  sha256={sha256_of(p)}" for p in inputs.values()],
]
(OUT_DIR / "02_provenance.txt").write_text("\n".join(provenance_lines) + "\n")
for path in [tpm_png, tpm_png.with_suffix(".pdf"), structure_png,
             structure_png.with_suffix(".pdf"), OUT_DIR / "02_median_tpm_by_group.tsv"]:
    print(f"wrote {path.name}: {path.stat().st_size / 1024:.0f} kB")
