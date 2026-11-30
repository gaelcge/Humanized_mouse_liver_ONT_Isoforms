"""
Step 05 - Figures of OGT and OGA isoforms annotated with their literature
names (ncOGT, mOGT, OGT-RI, OGA-L, truncated OGA), human and mouse.

RULES: house-analysis-rules 2026-11-25

WHY THIS WAY
    Same two figures as step 02, with each isoform named from steps 03 and 04
    and coloured by what it is predicted to make: the canonical protein, an
    alternative full-length protein, mOGT, a truncated protein from an NMD
    candidate, or no protein. Step 02 stays as published; a later step may not
    feed an earlier one.
    Every liver is drawn with a median tick; no test is run (METHODS_CHOICES #4).

REQUIRES
    steps 01, 03, 04

INPUTS
    <STEP01_DIR>/01_ogt_oga_transcripts.tsv, 01_ogt_oga_exons.tsv, 01_ogt_oga_counts_long.tsv
    <STEP03_DIR>/03_isoform_classes.tsv, 03_reference_transcripts.tsv, 03_reference_exons.tsv
    <STEP04_DIR>/04_sequence_checks.tsv

OUTPUTS (in <OUT_DIR>)
    05_isoform_names.tsv                  the name and outcome class drawn for each isoform
    05_ogt_oga_tpm_by_isoform_class.png/.pdf
    05_ogt_oga_exon_structures_by_class.png/.pdf
    05_plot_isoform_classes.py            frozen copy
    05_provenance.txt

USAGE
    python 05_plot_isoform_classes.py   (every parameter is set in section 0)
"""

# ===========================================================================
# 0. parameters
#
# WHAT: paths, panel order, group and outcome colours. Asserts inputs exist.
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
from matplotlib.patches import Patch

PROJECT_ROOT = ""   # absolute path of the project folder that holds GSE224278/; no default
assert PROJECT_ROOT, "set PROJECT_ROOT in section 0"
PROJECT_ROOT = Path(PROJECT_ROOT)

STEP01_DIR = PROJECT_ROOT / "1_isoforms" / "01_extract_ogt_oga"
STEP03_DIR = PROJECT_ROOT / "1_isoforms" / "03_annotate_isoform_classes"
STEP04_DIR = PROJECT_ROOT / "1_isoforms" / "04_check_mogt_ogas_by_sequence"
OUT_DIR = PROJECT_ROOT / "1_isoforms" / "05_plot_isoform_classes"

PANEL_ROWS = [("human", "OGT"), ("human", "OGA"), ("mouse", "Ogt"), ("mouse", "Oga")]
ASSEMBLY = {"human": "hg38", "mouse": "mm10"}
GROUP_ORDER = ["AL", "Fast", "DMSO", "Fenofibrate", "Rosiglitazone", "GW4064"]
GROUP_TICK = {"AL": "AL", "Fast": "Fast", "DMSO": "DMSO", "Fenofibrate": "Feno",
              "Rosiglitazone": "Rosi", "GW4064": "GW4064"}
GROUP_COLOUR = {"AL": "#56B4E9", "Fast": "#0072B2", "DMSO": "#7F7F7F",
                "Fenofibrate": "#E69F00", "Rosiglitazone": "#CC79A7", "GW4064": "#009E73"}
# predicted outcome -> colour (Okabe-Ito); order is the legend order
OUTCOME_COLOUR = {
    "canonical protein":                    "#0072B2",
    "alternative full-length protein":      "#56B4E9",
    "mOGT":                                 "#E69F00",
    "truncated protein, NMD candidate":     "#D55E00",
    "no protein (retained intron / non-coding)": "#999999",
}
CANONICAL_NAMES = {"ncOGT", "OGA-L"}
GAP_BETWEEN_EXPERIMENTS = 0.8
JITTER_WIDTH = 0.12
SEED = 0
DPI = 200
FONT_SIZES = (8, 7, 6)

inputs = {"transcripts": STEP01_DIR / "01_ogt_oga_transcripts.tsv",
          "exons": STEP01_DIR / "01_ogt_oga_exons.tsv",
          "counts": STEP01_DIR / "01_ogt_oga_counts_long.tsv",
          "classes": STEP03_DIR / "03_isoform_classes.tsv",
          "reference_transcripts": STEP03_DIR / "03_reference_transcripts.tsv",
          "reference_exons": STEP03_DIR / "03_reference_exons.tsv",
          "checks": STEP04_DIR / "04_sequence_checks.tsv"}
for path in inputs.values():
    assert path.is_file(), f"input missing: {path}"
OUT_DIR.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family": "sans-serif", "font.size": FONT_SIZES[0],
                     "axes.titlesize": FONT_SIZES[0], "axes.labelsize": FONT_SIZES[0],
                     "xtick.labelsize": FONT_SIZES[2], "ytick.labelsize": FONT_SIZES[2],
                     "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": DPI})
print(f"OUT_DIR = {OUT_DIR.resolve()}")

# ===========================================================================
# 1. one name and one outcome per isoform
#
# WHAT: joins step 01, 03 and 04 tables on (species, isoform_label); derives
#       the drawn name and outcome class by the rules below. Prints the table.
# WHY:  rules, in order: a step 04 mOGT hit (50/50) -> mOGT; a step 04 mOGT
#       test without a start -> OGT-RI, no protein; a step 04 OGA truncation ->
#       truncated, NMD candidate; FSM to ncOGT/OGA-L, or same CDS -> canonical;
#       FSM to another UniProt isoform, or an in-frame change -> alternative
#       full-length; a transcript with no UniProt isoform -> no protein.
# ===========================================================================
isoforms = pd.read_csv(inputs["transcripts"], sep="\t")
exons = pd.read_csv(inputs["exons"], sep="\t")
counts_long = pd.read_csv(inputs["counts"], sep="\t")
classes = pd.read_csv(inputs["classes"], sep="\t")
checks = pd.read_csv(inputs["checks"], sep="\t")
reference_transcripts = pd.read_csv(inputs["reference_transcripts"], sep="\t")
reference_exons = pd.read_csv(inputs["reference_exons"], sep="\t")
key = ["species", "isoform_label"]
annotated = (isoforms.merge(classes[key + ["sqanti_category", "sqanti_subcategory", "isoform_name"]],
                            on=key, validate="one_to_one")
             .merge(checks[key + ["test", "identity_to_mOGT_unique", "predicted_protein_aa",
                                  "met1_orf_reaches_661"]],
                    on=key, how="left", validate="one_to_one"))
assert len(annotated) == len(isoforms) == 16, len(annotated)

names, short_names, outcomes = [], [], []
for _, iso in annotated.iterrows():
    sub = str(iso.sqanti_subcategory)
    if iso.test == "mOGT" and iso.identity_to_mOGT_unique == "50/50":
        name, outcome = "mOGT (OGT-RI, retained intron 4)", "mOGT"
        short = "mOGT (OGT-RI)"
    elif iso.test == "mOGT":
        name, outcome = "OGT-RI (retained intron 4), no mOGT start", "no protein (retained intron / non-coding)"
        short = "OGT-RI, no mOGT start"
    elif iso.test == "OGA-S":
        # length from the OGA-L Met1 frame (step 04); the cause is the first stop it meets
        assert pd.notna(iso.predicted_protein_aa), f"{iso.isoform_label}: start codon not in the read"
        cause = ("exon skip, frameshift" if iso.met1_orf_reaches_661
                 else "stop in retained intron 8; also exon skip")
        name = f"OGA, {int(iso.predicted_protein_aa)} aa ({cause})"
        short = (f"OGA {int(iso.predicted_protein_aa)} aa (skip)" if iso.met1_orf_reaches_661
                 else f"OGA {int(iso.predicted_protein_aa)} aa (RI 8)")
        outcome = "truncated protein, NMD candidate"
    elif iso.isoform_name in CANONICAL_NAMES:
        name, outcome = iso.isoform_name, "canonical protein"
        short = name
    elif "same CDS" in str(iso.isoform_name):
        name, outcome = iso.isoform_name.split(" (")[0] + " (alternative 5' UTR)", "canonical protein"
        short = iso.isoform_name.split(" (")[0] + " (alt. 5' UTR)"
    elif "no UniProt isoform" in str(iso.isoform_name):
        name, outcome = iso.isoform_name.split(" (")[0] + " (non-coding)", "no protein (retained intron / non-coding)"
        short = name
    elif iso.sqanti_category == "FSM":
        name, outcome = iso.isoform_name, "alternative full-length protein"
        short = name
    elif "in frame" in sub:
        codon = sub.split("at codon ")[1].split(",")[0]
        skipped_nt = int(sub.split(" nt,")[0].split(", ")[-1])
        name = f"OGA-L, in-frame skip of {skipped_nt // 3} aa at {codon}"
        short = f"OGA-L, in-frame -{skipped_nt // 3} aa"
        outcome = "alternative full-length protein"
    else:
        raise ValueError(f"no naming rule for {iso.species} {iso.isoform_label}: {iso.isoform_name} | {sub}")
    names.append(name)
    short_names.append(short)
    outcomes.append(outcome)
annotated["drawn_name"], annotated["short_name"], annotated["outcome"] = names, short_names, outcomes
assert annotated.short_name.str.len().max() <= 24, annotated.short_name.tolist()
assert set(annotated.outcome) <= set(OUTCOME_COLOUR), set(annotated.outcome)
print(annotated[["species", "gene", "isoform_label", "total_reads", "drawn_name", "outcome"]].to_string(index=False))

group_x = {g: k + (GAP_BETWEEN_EXPERIMENTS if k >= 2 else 0) for k, g in enumerate(GROUP_ORDER)}
legend_handles = [Patch(facecolor=c, edgecolor="none", label=o) for o, c in OUTCOME_COLOUR.items()]

# ===========================================================================
# 2. TPM per group, one panel per isoform, title coloured by outcome
#
# WHAT: as step 02; each panel title gives the name (in its outcome colour),
#       the FLAIR id and the read total. Prints the file written.
# ===========================================================================
rng = np.random.default_rng(SEED)
n_cols = int(annotated.groupby(["species", "gene"]).size().max())
fig, axes = plt.subplots(len(PANEL_ROWS), n_cols, figsize=(7.6, 8.0), squeeze=False)
for r, (species, gene) in enumerate(PANEL_ROWS):
    row_isoforms = (annotated[(annotated.species == species) & (annotated.gene == gene)]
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
            ax.scatter(x0 + rng.uniform(-JITTER_WIDTH, JITTER_WIDTH, len(tpm_group)), tpm_group,
                       s=9, color=GROUP_COLOUR[group], edgecolor="white", linewidth=0.3,
                       zorder=3, rasterized=True)
            ax.plot([x0 - 0.28, x0 + 0.28], [np.median(tpm_group)] * 2, color="black",
                    linewidth=1.0, zorder=2)
        ax.set_xticks([group_x[g] for g in GROUP_ORDER])
        ax.set_xticklabels([GROUP_TICK[g] for g in GROUP_ORDER], rotation=90)
        ax.set_title(iso.short_name, loc="left", fontsize=FONT_SIZES[0],
                     color=OUTCOME_COLOUR[iso.outcome], pad=9)
        ax.text(0, 1.0, f"{iso.isoform_label}: {iso.total_reads} reads, {iso.samples_detected}/24 livers",
                transform=ax.transAxes, fontsize=FONT_SIZES[2], color="#444444", va="bottom")
        ax.set_ylim(bottom=-0.06 * max(values.tpm.max(), 1))
        ax.margins(x=0.06)
        if c == 0:
            ax.set_ylabel(f"$\\it{{{gene}}}$ ({species})\nTPM")
fig.align_ylabels(axes[:, 0])
fig.tight_layout(rect=(0.03, 0.09, 1, 1), h_pad=1.6, w_pad=0.8)
fig.legend(handles=legend_handles, loc="lower center", ncol=3, frameon=False,
           fontsize=FONT_SIZES[1], bbox_to_anchor=(0.5, 0.0),
           title="title colour = predicted product (steps 03-04)", title_fontsize=FONT_SIZES[1])
fig.text(0.5, -0.025, "Diet: AL ad libitum, Fast 24 h  |  Agonists after 6 h fast: DMSO, fenofibrate (PPARa), "
         "rosiglitazone (PPARg), GW4064 (FXR)   n = 4 livers per group", ha="center", fontsize=FONT_SIZES[2])
tpm_png = OUT_DIR / "05_ogt_oga_tpm_by_isoform_class.png"
fig.savefig(tpm_png, bbox_inches="tight")
fig.savefig(tpm_png.with_suffix(".pdf"), bbox_inches="tight")
plt.close(fig)

# ===========================================================================
# 3. exon structures coloured by outcome
#
# WHAT: as step 02; exons coloured by predicted product; label = name and
#       reads, second line = SQANTI3 category and FLAIR id. On top, the
#       Ensembl canonical transcript (ncOGT or OGA-L) with exons numbered
#       5'->3', CDS tall and UTR short; intron k lies between exons k and k+1,
#       the numbering used in steps 03-05 labels. Prints the file.
# ===========================================================================
REFERENCE_Y = 1.5                       # reference track above the isoform rows
NUMBER_ROW = 1.0                        # label row height above the reference line
NUMBER_WIDTH_FACTOR = 1.6               # label slot = widest number x this (leaves a visible gap)
TOP_MARGIN = 1.7                        # data units kept above the reference line for the labels
fig, axes = plt.subplots(len(PANEL_ROWS), 1, figsize=(7.4, 10.2), squeeze=False)
number_labels, pending_numbers = [], []
for r, (species, gene) in enumerate(PANEL_ROWS):
    ax = axes[r, 0]
    row_isoforms = (annotated[(annotated.species == species) & (annotated.gene == gene)]
                    .sort_values("total_reads", ascending=False).reset_index(drop=True))

    # reference track: the canonical Ensembl transcript of this gene
    canonical = reference_transcripts[(reference_transcripts.gene == gene) & reference_transcripts.is_canonical]
    assert len(canonical) == 1 and canonical.isoform_name.iloc[0] in CANONICAL_NAMES, canonical
    canonical = canonical.iloc[0]
    ref_exons = reference_exons[reference_exons.ensembl_transcript == canonical.ensembl_transcript]
    ax.plot([ref_exons.start.min(), ref_exons.end.max()], [REFERENCE_Y] * 2, color="black",
            linewidth=0.7, zorder=1)
    for _, ex in ref_exons.iterrows():
        # UTR part short, CDS part tall
        ax.add_patch(plt.Rectangle((ex.start, REFERENCE_Y - 0.12), ex.end - ex.start + 1, 0.24,
                                   facecolor="black", edgecolor="none", zorder=2))
        cds_s, cds_e = max(ex.start, canonical.cds_start), min(ex.end, canonical.cds_end)
        if cds_s <= cds_e:
            ax.add_patch(plt.Rectangle((cds_s, REFERENCE_Y - 0.28), cds_e - cds_s + 1, 0.56,
                                       facecolor="black", edgecolor="none", zorder=2))
    # numbers are placed after the layout is fixed (section 3, end), from rendered boxes
    pending_numbers.append((ax, [((ex.start + ex.end) / 2, int(ex.exon_number))
                                 for _, ex in ref_exons.sort_values("start").iterrows()]))
    ax.text(1.01, REFERENCE_Y, f"{canonical.isoform_name} reference: Ensembl {canonical.ensembl_name}",
            transform=ax.get_yaxis_transform(), va="bottom", fontsize=FONT_SIZES[1], fontweight="bold")
    ax.text(1.01, REFERENCE_Y, "exons numbered 5'->3'; tall = CDS", transform=ax.get_yaxis_transform(),
            va="top", fontsize=FONT_SIZES[2], color="#555555")
    ax.axhline(REFERENCE_Y - 0.75, color="#BBBBBB", linewidth=0.5, zorder=0)
    for k, iso in row_isoforms.iterrows():
        y = -k
        colour = OUTCOME_COLOUR[iso.outcome]
        ax.plot([iso.start, iso.end], [y, y], color=colour, linewidth=0.7, zorder=1)
        for _, ex in exons[exons.tpm_row_id == iso.tpm_row_id].iterrows():
            ax.add_patch(plt.Rectangle((ex.start, y - 0.28), ex.end - ex.start + 1, 0.56,
                                       facecolor=colour, edgecolor="none", zorder=2))
        ax.text(1.01, y, f"{iso.drawn_name}  ({iso.total_reads} reads)",
                transform=ax.get_yaxis_transform(), va="bottom", fontsize=FONT_SIZES[1])
        ax.text(1.01, y, f"{iso.sqanti_category}, {iso.isoform_label}", transform=ax.get_yaxis_transform(),
                va="top", fontsize=FONT_SIZES[2], color="#555555")
    ax.set_ylim(-len(row_isoforms) + 0.4, REFERENCE_Y + TOP_MARGIN)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.margins(x=0.01)
    ax.set_title(f"$\\it{{{gene}}}$ ({species}), {row_isoforms.chrom.iloc[0]} "
                 f"{row_isoforms.strand.iloc[0]} strand, {ASSEMBLY[species]}", loc="left")
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v / 1e6:.2f} Mb"))
fig.legend(handles=legend_handles, loc="lower left", ncol=3, frameon=False, fontsize=FONT_SIZES[1],
           bbox_to_anchor=(0.01, 0.0), title="colour = predicted product (steps 03-04)",
           title_fontsize=FONT_SIZES[1])
fig.subplots_adjust(left=0.02, right=0.56, top=0.97, bottom=0.10, hspace=0.45)
# place exon numbers on one row above the reference, spread apart where exons
# crowd, each joined to its exon centre by a thin leader line
renderer = fig.canvas.get_renderer()


def spread_positions(desired_px, width_px):
    """Pack labels of equal width without overlap, each group centred on the
    mean of its desired positions (merge overlapping groups until stable)."""
    groups = [[x] for x in desired_px]
    merged = True
    while merged:
        merged = False
        for i in range(len(groups) - 1):
            left_a = np.mean(groups[i]) - len(groups[i]) * width_px / 2
            left_b = np.mean(groups[i + 1]) - len(groups[i + 1]) * width_px / 2
            if left_a + len(groups[i]) * width_px > left_b:
                groups[i] = groups[i] + groups.pop(i + 1)
                merged = True
                break
    positions = []
    for g in groups:
        left = np.mean(g) - len(g) * width_px / 2
        positions += [left + width_px * (k + 0.5) for k in range(len(g))]
    return positions


for ax, numbers in pending_numbers:
    ax.set_xlim(ax.get_xlim())                       # freeze limits so pixels map back exactly
    probe = ax.text(0, 0, "88", fontsize=FONT_SIZES[2])
    width_px = probe.get_window_extent(renderer).width * NUMBER_WIDTH_FACTOR
    probe.remove()
    to_px, to_data = ax.transData, ax.transData.inverted()
    desired_px = [to_px.transform((x, REFERENCE_Y))[0] for x, _ in numbers]
    label_px = spread_positions(desired_px, width_px)
    for (x, number), lx_px in zip(numbers, label_px):    # both come from `numbers`, same order
        lx = to_data.transform((lx_px, 0))[0]
        ax.plot([x, lx], [REFERENCE_Y + 0.32, REFERENCE_Y + NUMBER_ROW - 0.08], color="#999999",
                linewidth=0.4, zorder=1)
        number_labels.append(ax.text(lx, REFERENCE_Y + NUMBER_ROW, str(number), ha="center",
                                     va="bottom", fontsize=FONT_SIZES[2]))
    print(f"  exon numbers: {len(numbers)} placed")

# no two exon numbers may overlap once rendered
boxes = [t.get_window_extent(renderer) for t in number_labels]
n_overlaps = sum(boxes[i].overlaps(boxes[j]) for i in range(len(boxes)) for j in range(i + 1, len(boxes)))
print(f"exon number labels: {len(boxes)}, overlapping pairs: {n_overlaps}")
assert n_overlaps == 0, "exon numbers overlap; raise NUMBER_MIN_GAP"
structure_png = OUT_DIR / "05_ogt_oga_exon_structures_by_class.png"
fig.savefig(structure_png, bbox_inches="tight")
fig.savefig(structure_png.with_suffix(".pdf"), bbox_inches="tight")
plt.close(fig)

# ===========================================================================
# 4. write the name table, frozen script copy and provenance
#
# WHAT: writes 05_isoform_names.tsv; prints each file and its size.
# ===========================================================================
def sha256_of(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


names_tsv = OUT_DIR / "05_isoform_names.tsv"
annotated[["species", "gene", "isoform_label", "tpm_row_id", "total_reads", "sqanti_category",
           "drawn_name", "short_name", "outcome"]].to_csv(names_tsv, sep="\t", index=False)
this_script = Path(__file__).resolve()
shutil.copy2(this_script, OUT_DIR / this_script.name)
provenance_lines = [
    "step: 05_plot_isoform_classes",
    f"run_at: {datetime.now().isoformat(timespec='seconds')}",
    f"script: {this_script}  sha256={sha256_of(this_script)}",
    f"python: {sys.version.split()[0]}  pandas: {pd.__version__}  matplotlib: {matplotlib.__version__}",
    *[f"input: {p}  sha256={sha256_of(p)}" for p in inputs.values()],
]
(OUT_DIR / "05_provenance.txt").write_text("\n".join(provenance_lines) + "\n")
for path in [names_tsv, tpm_png, tpm_png.with_suffix(".pdf"), structure_png, structure_png.with_suffix(".pdf")]:
    print(f"wrote {path.name}: {path.stat().st_size / 1024:.0f} kB")
