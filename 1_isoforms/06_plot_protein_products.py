"""
Step 06 - Predicted OGT and OGA proteins drawn as literature-style domain
diagrams (TPR repeats, GH84 domain, mitochondrial N-terminus), to scale.

RULES: house-analysis-rules 2026-11-25

WHY THIS WAY
    Papers draw ncOGT, mOGT, sOGT, OGA-L and OGA-S as protein bars with their
    repeats and domains. Each detected transcript is turned into the protein it
    is predicted to make (steps 03-04), transcripts making the same protein are
    pooled into one row, and every row is drawn on the UniProt residue
    coordinates of the canonical protein, with UniProt features on top.
    sOGT and OGA-S are drawn as outlines for comparison: UniProt isoforms not
    detected in these livers. Mouse proteins have the same length as human
    (1,046 and 916 aa) and are drawn on human residue numbers.
    Each row is annotated with what a reader needs to place it: its
    literature name (long / short / mitochondrial), its length, the TPR
    repeats or GH84 domain it keeps, whether it keeps the active site, what
    changed relative to the canonical protein, and the UniProt curated
    subcellular location of the matching human isoform. All but the names
    are computed from the residue segments and the UniProt tables.

REQUIRES
    0_reference/01 (UniProt tables), steps 03, 04, 05

INPUTS
    <STEP05_DIR>/05_isoform_names.tsv, <STEP03_DIR>/03_isoform_classes.tsv,
    <STEP04_DIR>/04_sequence_checks.tsv,
    <UNIPROT_DIR>/uniprot_features.tsv, uniprot_alternative_sequences.tsv, uniprot_canonical.fasta,
    uniprot_isoforms.tsv, uniprot_subcellular_location.tsv

OUTPUTS (in <OUT_DIR>)
    06_protein_products.tsv            one row per predicted protein: segments, transcripts, reads
    06_isoform_products.tsv            one row per isoform with a predicted protein: isoform -> product
    06_ogt_oga_protein_products.png/.pdf
    06_plot_protein_products.py        frozen copy
    06_provenance.txt

USAGE
    python 06_plot_protein_products.py   (every parameter is set in section 0)
"""

# ===========================================================================
# 0. parameters
#
# WHAT: paths, colours, the literature-only isoforms to draw as outlines.
# ===========================================================================
import hashlib
import re
import shutil
import sys
import textwrap
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Patch, Rectangle

PROJECT_ROOT = ""   # absolute path of the project folder that holds GSE224278/; no default
assert PROJECT_ROOT, "set PROJECT_ROOT in section 0"
PROJECT_ROOT = Path(PROJECT_ROOT)
REFERENCE_DIR = ""   # absolute path of the shared reference folder (0_reference/01 output); no default
assert REFERENCE_DIR, "set REFERENCE_DIR in section 0"
REFERENCE_DIR = Path(REFERENCE_DIR)

UNIPROT_DIR = REFERENCE_DIR / "uniprot_2026_04"
STEP03_DIR = PROJECT_ROOT / "1_isoforms" / "03_annotate_isoform_classes"
STEP04_DIR = PROJECT_ROOT / "1_isoforms" / "04_check_mogt_ogas_by_sequence"
STEP05_DIR = PROJECT_ROOT / "1_isoforms" / "05_plot_isoform_classes"
OUT_DIR = PROJECT_ROOT / "1_isoforms" / "06_plot_protein_products"

FAMILIES = {"OGT": ("OGT", "Ogt"), "OGA": ("OGA", "Oga")}     # panel -> gene symbols (human, mouse)
CANONICAL_ACCESSION = {"OGT": "O15294", "OGA": "O60502"}
MOGT_REPLACED_UP_TO, MOGT_UNIQUE_AA = 176, 50
# UniProt isoforms drawn as outlines: (panel, name, description of the alternative-sequence entry)
LITERATURE_ONLY = [("OGT", "sOGT", "in isoform 4"), ("OGA", "OGA-S", "in isoform 3")]
# product -> matching human UniProt isoform (sequence identity: steps 03-04)
UNIPROT_ISOFORM_OF_PRODUCT = {"ncOGT": "O15294-1", "ncOGT d13-22": "O15294-3", "mOGT": "O15294-2",
                              "sOGT (UniProt)": "O15294-4", "OGA-L": "O60502-1", "OGA-S (UniProt)": "O60502-3"}
# plain-language names used in the literature
LITERATURE_ALIAS = {"ncOGT": "long, nucleocytoplasmic", "mOGT": "mitochondrial", "sOGT (UniProt)": "short",
                    "OGA-L": "long", "OGA-S (UniProt)": "short"}
OUTCOME_COLOUR = {"canonical protein": "#0072B2", "alternative full-length protein": "#56B4E9",
                  "mOGT": "#E69F00", "truncated protein, NMD candidate": "#D55E00",
                  "literature isoform, not detected": "#999999"}
FEATURE_COLOUR = {"TPR": ("#D9D9D9", "#BDBDBD"), "GH84": "#9ECAE1", "MTS": "#E69F00",
                  "novel": "#D55E00"}
DPI = 200
FONT_SIZES = (8, 7, 6)
FIGSIZE_IN = (7.4, 10.5)
LINE_PT = 7.2          # line spacing of the per-row text column
LABEL_WRAP = 58        # characters per line in the text column
KEY_WRAP = 150         # characters per line in the how-to-read key
KEY_BOTTOM = 0.005     # figure fraction where the key starts
LEGEND_BOTTOM = 0.085  # figure fraction where the legend starts (above the key)
AXES_BOTTOM = 0.165    # figure fraction where the OGA axis starts (above the legend)

inputs = {"names": STEP05_DIR / "05_isoform_names.tsv", "classes": STEP03_DIR / "03_isoform_classes.tsv",
          "checks": STEP04_DIR / "04_sequence_checks.tsv", "features": UNIPROT_DIR / "uniprot_features.tsv",
          "alternative": UNIPROT_DIR / "uniprot_alternative_sequences.tsv",
          "canonical": UNIPROT_DIR / "uniprot_canonical.fasta",
          "uniprot_isoforms": UNIPROT_DIR / "uniprot_isoforms.tsv",
          "location": UNIPROT_DIR / "uniprot_subcellular_location.tsv"}
for path in inputs.values():
    assert path.is_file(), f"input missing: {path}"
OUT_DIR.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family": "sans-serif", "font.size": FONT_SIZES[0],
                     "axes.titlesize": FONT_SIZES[0], "axes.labelsize": FONT_SIZES[0],
                     "xtick.labelsize": FONT_SIZES[2], "ytick.labelsize": FONT_SIZES[2],
                     "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
                     "savefig.dpi": DPI})
print(f"OUT_DIR = {OUT_DIR.resolve()}")

# ===========================================================================
# 1. load tables
#
# WHAT: step 03-05 tables and UniProt features; canonical lengths. Prints the
#       feature counts per panel.
# ===========================================================================
names = pd.read_csv(inputs["names"], sep="\t")
classes = pd.read_csv(inputs["classes"], sep="\t")
checks = pd.read_csv(inputs["checks"], sep="\t")
features = pd.read_csv(inputs["features"], sep="\t", keep_default_na=False)
alternative = pd.read_csv(inputs["alternative"], sep="\t", keep_default_na=False)
uniprot_isoforms = pd.read_csv(inputs["uniprot_isoforms"], sep="\t")
location = pd.read_csv(inputs["location"], sep="\t", keep_default_na=False)
fasta_lines = inputs["canonical"].read_text().splitlines()
canonical_length = {fasta_lines[k][1:].split("|")[0]: len(fasta_lines[k + 1]) for k in range(0, len(fasta_lines), 2)}
key = ["species", "isoform_label"]
isoforms = (names.merge(classes[key + ["sqanti_subcategory"]], on=key, validate="one_to_one")
            .merge(checks[key + ["test", "predicted_protein_aa", "met1_orf_reaches_661",
                                 "c_terminus_from_662_aa"]], on=key, how="left", validate="one_to_one"))
assert len(isoforms) == 16, len(isoforms)
for panel, accession in CANONICAL_ACCESSION.items():
    f = features[features.accession == accession]
    print(f"  {panel} {accession}: {canonical_length[accession]} aa; features {f.type.value_counts().to_dict()}")

# ===========================================================================
# 2. one protein per transcript, pooled into products
#
# WHAT: each transcript becomes segments of canonical residues kept, plus an
#       optional mitochondrial N-terminus or novel C-terminal residues; the
#       rules read the step 03 event strings and step 04 checks. Transcripts
#       with the same protein are pooled. Prints the product table.
# WHY:  a product is defined by its protein, not its transcript: ncOGT made
#       from human OGT-202 and mouse a2329f4f is one row.
# ===========================================================================
def protein_of(iso):
    """(name, kept segments, mts_aa, novel_tail_aa) for one transcript."""
    panel = "OGT" if iso.gene in FAMILIES["OGT"] else "OGA"
    length = canonical_length[CANONICAL_ACCESSION[panel]]
    sub = str(iso.sqanti_subcategory)
    if iso.outcome == "mOGT":
        return "mOGT", ((MOGT_REPLACED_UP_TO + 1, length),), MOGT_UNIQUE_AA, 0
    if iso.test == "OGA-S":
        if iso.met1_orf_reaches_661:
            shared = 661
        else:   # stops in the retained intron: shared up to the codon before it
            shared = int(re.search(r"retained intron \d+ in CDS at codon (\d+)", sub).group(1)) - 1
        tail = int(iso.predicted_protein_aa) - shared
        return f"OGA 1-{shared} + {tail} new aa ({int(iso.predicted_protein_aa)} aa)", ((1, shared),), 0, tail
    if iso.drawn_name.startswith("ncOGT d13-22"):
        var = alternative[(alternative.accession == "O15294") & (alternative.description == "in isoform 1")]
        assert len(var) == 1, var
        s, e = int(var.start.iloc[0]), int(var.end.iloc[0])
        return "ncOGT d13-22", ((1, s - 1), (e + 1, length)), 0, 0
    if "in-frame skip" in iso.drawn_name:
        m = re.search(r"exon skip in CDS at codon (\d+), introns [\d-]+, (\d+) nt, in frame", sub)
        codon, skipped_aa = int(m.group(1)), int(m.group(2)) // 3
        return (f"OGA-L, residues {codon}-{codon + skipped_aa - 1} skipped (in frame)",
                ((1, codon - 1), (codon + skipped_aa, length)), 0, 0)
    if iso.outcome == "canonical protein":
        return ("ncOGT" if panel == "OGT" else "OGA-L"), ((1, length),), 0, 0
    return None                                         # no protein predicted


rows = []
for _, iso in isoforms.iterrows():
    product = protein_of(iso)
    if product is None:
        continue
    name, segments, mts_aa, tail_aa = product
    rows.append({"panel": "OGT" if iso.gene in FAMILIES["OGT"] else "OGA", "product": name,
                 "segments": ";".join(f"{s}-{e}" for s, e in segments), "mts_aa": mts_aa,
                 "novel_tail_aa": tail_aa, "outcome": iso.outcome, "species": iso.species, "isoform_label": iso.isoform_label,
                 "transcript": f"{iso.isoform_label} ({iso.total_reads})", "reads": iso.total_reads})
per_transcript = pd.DataFrame(rows)
products = (per_transcript.groupby(["panel", "product", "segments", "mts_aa", "novel_tail_aa", "outcome"],
                                   sort=False)
            .apply(lambda g: pd.Series({
                "human_reads": int(g.loc[g.species == "human", "reads"].sum()),
                "mouse_reads": int(g.loc[g.species == "mouse", "reads"].sum()),
                "transcripts": "; ".join(f"{s}: {', '.join(g.loc[g.species == s, 'transcript'])}"
                                         for s in ["human", "mouse"] if (g.species == s).any())}),
                   include_groups=False)
            .reset_index())
for panel, name, description in LITERATURE_ONLY:
    var = alternative[(alternative.accession == CANONICAL_ACCESSION[panel]) & (alternative.description == description)]
    length = canonical_length[CANONICAL_ACCESSION[panel]]
    if name == "sOGT":
        assert len(var) == 1 and var.start.iloc[0] == 1, var
        segments, tail = f"{int(var.end.iloc[0]) + 1}-{length}", 0
    else:   # OGA-S: canonical up to the first changed residue, then the new residues
        changed = var[var.alternative != ""]
        assert len(changed) == 1, var
        segments, tail = f"1-{int(changed.start.iloc[0]) - 1}", len(changed.alternative.iloc[0])
    products = pd.concat([products, pd.DataFrame([{
        "panel": panel, "product": f"{name} (UniProt)", "segments": segments, "mts_aa": 0,
        "novel_tail_aa": tail, "outcome": "literature isoform, not detected",
        "human_reads": 0, "mouse_reads": 0, "transcripts": "not detected in these livers"}])],
        ignore_index=True)
products["total_reads"] = products.human_reads + products.mouse_reads
print(products[["panel", "product", "segments", "mts_aa", "novel_tail_aa", "human_reads",
                "mouse_reads"]].to_string(index=False))

# ===========================================================================
# 2b. per-product annotation
#
# WHAT: for each product: length (aa); OGT TPR repeats kept in full or in
#       part; OGA GH84 domain complete, partial or absent; active site kept;
#       canonical residues missing or replaced; UniProt location of the
#       matching human isoform (UniProt names an isoform "Isoform <name>").
#       Prints the annotation table, then checks the facts the key states.
# ===========================================================================
def number_ranges(numbers):
    """[5, 6, 7, 9] -> '5-7, 9'."""
    runs, start = [], None
    for k, n in enumerate(numbers):
        if start is None:
            start = n
        if k == len(numbers) - 1 or numbers[k + 1] != n + 1:
            runs.append(f"{start}-{n}" if n > start else f"{n}")
            start = None
    return ", ".join(runs)


def kept_residues_of(segments):
    return {r for seg in segments.split(";") for r in range(int(seg.split("-")[0]), int(seg.split("-")[1]) + 1)}


def annotate(row):
    panel_features = features[features.accession == CANONICAL_ACCESSION[row.panel]]
    length = canonical_length[CANONICAL_ACCESSION[row.panel]]
    kept_residues = kept_residues_of(row.segments)

    def coverage(start, end):
        n = sum(r in kept_residues for r in range(start, end + 1))
        return "full" if n == end - start + 1 else ("part" if n else "none")

    if row.panel == "OGT":
        tprs = panel_features[(panel_features.type == "Repeat") & panel_features.description.str.startswith("TPR")]
        state = {int(re.search(r"TPR (\d+)", t.description).group(1)): coverage(t.start, t.end) for t in tprs.itertuples()}
        full = [n for n, c in state.items() if c == "full"]
        part = [n for n, c in state.items() if c == "part"]
        domain = f"TPR {number_ranges(full)}" + (f" (+ part of {number_ranges(part)})" if part else "")
    else:
        gh84 = panel_features[(panel_features.type == "Domain") & (panel_features.description == "GH84")].iloc[0]
        domain = {"full": "GH84 complete", "part": "GH84 partial", "none": "no GH84"}[coverage(gh84.start, gh84.end)]
    site = int(panel_features[panel_features.type == "Active site"].start.iloc[0])
    missing = sorted(set(range(1, length + 1)) - kept_residues)
    missing_text = number_ranges(missing) if missing else ""
    if row.mts_aa:
        change = f"residues {missing_text} replaced by a {row.mts_aa}-aa N-terminus"
    elif missing:
        change = f"lacks residues {missing_text}" + (f", + {row.novel_tail_aa} new aa" if row.novel_tail_aa else "")
    else:
        change = "full canonical sequence"
    isoform_id = UNIPROT_ISOFORM_OF_PRODUCT.get(row["product"])
    if isoform_id is None:
        where = "UniProt location: none (no UniProt isoform)"
    else:
        name = uniprot_isoforms.loc[uniprot_isoforms.isoform_id == isoform_id, "names"].iloc[0].split("|")[0]
        places = location[(location.accession == isoform_id.split("-")[0]) & (location.molecule == f"Isoform {name}")]
        where = (f"UniProt location ({isoform_id}): " + ", ".join(places.location.str.lower())) if len(places) else \
                f"UniProt location ({isoform_id}): not annotated"
    return pd.Series({"length_aa": len(kept_residues) + row.mts_aa + row.novel_tail_aa, "domains_kept": domain,
                      "active_site_kept": site in kept_residues, "change_vs_canonical": change,
                      "uniprot_isoform": isoform_id or "", "uniprot_location": where,
                      "literature_alias": LITERATURE_ALIAS.get(row["product"], "")})


products = pd.concat([products, products.apply(annotate, axis=1)], axis=1)
print(products[["product", "length_aa", "domains_kept", "active_site_kept", "change_vs_canonical",
                "uniprot_location"]].to_string(index=False))
# facts stated in the key, checked rather than assumed
OGT_AFTER_TPR = 474   # first residue after the last TPR (UniProt TPR 13 ends at 473)
ogt_c_terminal = set(range(OGT_AFTER_TPR, canonical_length["O15294"] + 1))
assert all(ogt_c_terminal <= kept_residues_of(segs) for segs in products[products.panel == "OGT"].segments), \
    "an OGT product lacks part of the post-TPR region: revise the key"
truncated = products[products.outcome == "truncated protein, NMD candidate"]
assert (truncated.domains_kept == "GH84 complete").all() and truncated.active_site_kept.all(), truncated

# ===========================================================================
# 3. draw the domain diagrams
#
# WHAT: one panel per gene family; one bar per product, ordered by total
#       reads with literature-only outlines last. Kept residues are a grey bar
#       with UniProt features (TPR repeats alternating shades, GH84 domain);
#       skipped residues are a thin line; the mOGT N-terminus and novel
#       C-terminal residues are coloured blocks; a triangle marks the active
#       site where it is kept. Prints the file written.
# ===========================================================================
fig, axes = plt.subplots(2, 1, figsize=FIGSIZE_IN, gridspec_kw={"height_ratios": [4.6, 6.6]})
for ax, panel in zip(axes, ["OGT", "OGA"]):
    accession = CANONICAL_ACCESSION[panel]
    length = canonical_length[accession]
    panel_features = features[features.accession == accession]
    tprs = panel_features[(panel_features.type == "Repeat") & panel_features.description.str.startswith("TPR")]
    gh84 = panel_features[(panel_features.type == "Domain") & (panel_features.description == "GH84")]
    active = panel_features[panel_features.type == "Active site"]
    rows_panel = products[products.panel == panel].copy()
    rows_panel["is_literature"] = rows_panel.outcome == "literature isoform, not detected"
    rows_panel = rows_panel.sort_values(["is_literature", "total_reads"], ascending=[True, False]).reset_index(drop=True)
    for k, row in rows_panel.iterrows():
        y = -k
        kept = [tuple(int(v) for v in seg.split("-")) for seg in row.segments.split(";")]
        outline = row.is_literature
        # skipped residues between kept segments: thin line
        for (s1, e1), (s2, e2) in zip(kept[:-1], kept[1:]):
            ax.plot([e1, s2], [y, y], color="#555555", linewidth=0.8, zorder=1)
        for s, e in kept:
            ax.add_patch(Rectangle((s - 0.5, y - 0.22), e - s + 1, 0.44, facecolor="none" if outline else "#F0F0F0",
                                   edgecolor="#555555", linewidth=0.6, linestyle="--" if outline else "-", zorder=2))
            if outline:
                continue
            for j, tpr in enumerate(tprs.itertuples()):
                a, b = max(s, tpr.start), min(e, tpr.end)
                if a <= b:
                    ax.add_patch(Rectangle((a - 0.5, y - 0.22), b - a + 1, 0.44,
                                           facecolor=FEATURE_COLOUR["TPR"][j % 2], edgecolor="none", zorder=3))
            for dom in gh84.itertuples():
                a, b = max(s, dom.start), min(e, dom.end)
                if a <= b:
                    ax.add_patch(Rectangle((a - 0.5, y - 0.22), b - a + 1, 0.44,
                                           facecolor=FEATURE_COLOUR["GH84"], edgecolor="none", zorder=3))
            for site in active.itertuples():
                if s <= site.start <= e:
                    ax.plot(site.start, y + 0.34, marker="v", color="black", markersize=3.5, zorder=4)
        if row.mts_aa:
            first = kept[0][0]
            ax.add_patch(Rectangle((first - 0.5 - row.mts_aa, y - 0.22), row.mts_aa, 0.44,
                                   facecolor=FEATURE_COLOUR["MTS"], edgecolor="none", zorder=3))
        if row.novel_tail_aa:
            last = kept[-1][1]
            ax.add_patch(Rectangle((last + 0.5, y - 0.22), row.novel_tail_aa, 0.44,
                                   facecolor="none" if outline else FEATURE_COLOUR["novel"],
                                   edgecolor=FEATURE_COLOUR["novel"], hatch="////" if outline else None,
                                   linewidth=0.6, zorder=3))
        if k == 0:   # name the feature blocks once, on the top row
            if len(tprs):
                ax.text((tprs.start.min() + tprs.end.max()) / 2, y + 0.3, f"TPR 1-{len(tprs)}",
                        ha="center", va="bottom", fontsize=FONT_SIZES[2], color="#555555")
            for dom in gh84.itertuples():
                ax.text((dom.start + dom.end) / 2, y, "GH84", ha="center", va="center",
                        fontsize=FONT_SIZES[2], color="#08306B", zorder=5)
        # text column: name (+ literature alias), then structure, change, location, reads
        reads = ("not detected in these livers" if outline else
                 f"human {row.human_reads}, mouse {row.mouse_reads} reads")
        title = row["product"] + (f"  ({row.literature_alias})" if row.literature_alias else "")
        detail = [f"{row.length_aa} aa | {row.domains_kept} | active site {'kept' if row.active_site_kept else 'lost'}",
                  *textwrap.wrap(row.change_vs_canonical, LABEL_WRAP),
                  *textwrap.wrap(row.uniprot_location, LABEL_WRAP), reads]
        top_pt = (len(detail) + 1) * LINE_PT / 2
        ax.annotate(title, xy=(1.01, y), xycoords=("axes fraction", "data"), xytext=(0, top_pt),
                    textcoords="offset points", va="top", fontsize=FONT_SIZES[1], color=OUTCOME_COLOUR[row.outcome])
        for j, line in enumerate(detail, start=1):
            ax.annotate(line, xy=(1.01, y), xycoords=("axes fraction", "data"), xytext=(0, top_pt - j * LINE_PT),
                        textcoords="offset points", va="top", fontsize=FONT_SIZES[2],
                        color="#333333" if line is not reads else "#777777")
    ax.set_xlim(-10, length + 40)
    ax.set_ylim(-len(rows_panel) + 0.4, 0.75)
    ax.set_yticks([])
    ax.set_xlabel("residue (canonical numbering)")
    ax.set_title(f"$\\it{{{panel}}}$ predicted proteins (UniProt {accession}, {length} aa)", loc="left")
legend_handles = [Patch(facecolor=FEATURE_COLOUR["TPR"][0], edgecolor="#BDBDBD", label="TPR repeat (UniProt)"),
                  Patch(facecolor=FEATURE_COLOUR["GH84"], label="GH84 catalytic domain"),
                  Patch(facecolor=FEATURE_COLOUR["MTS"], label="mOGT N-terminus (50 aa)"),
                  Patch(facecolor=FEATURE_COLOUR["novel"], label="new residues after frameshift / intron"),
                  plt.Line2D([], [], color="black", marker="v", linestyle="none", markersize=4, label="active site"),
                  Patch(facecolor="none", edgecolor="#555555", linestyle="--", label="UniProt isoform, not detected")]
fig.legend(handles=legend_handles, loc="lower left", ncol=3, frameon=False, fontsize=FONT_SIZES[1],
           bbox_to_anchor=(0.01, LEGEND_BOTTOM))
# how-to-read key; every statement is checked in section 2b
key_lines = [
    "How to read: each bar is one protein, drawn on the residue numbers of the canonical protein "
    "(ncOGT, OGA-L); products are predicted from the transcript sequence (steps 03-04).",
    f"OGT: the TPR repeats form a long protein-binding arm that recognises substrates. The forms differ in how many "
    f"repeats they keep, expected to change which proteins they modify. Every OGT form shown keeps residues "
    f"{OGT_AFTER_TPR}-{canonical_length['O15294']} after the TPRs (the catalytic part, with the active site).",
    "OGA: GH84 is the domain that removes O-GlcNAc. The truncated forms keep it but lose the C-terminal part; "
    "their transcripts carry a premature stop codon, which marks them for nonsense-mediated decay (NMD), "
    "so little protein is expected.",
    "Location: UniProt 2026_04 curated subcellular location of the matching human isoform; "
    "predicted products with no UniProt isoform have none.",
]
fig.text(0.01, KEY_BOTTOM, "\n".join(textwrap.fill(line, KEY_WRAP) for line in key_lines),
         ha="left", va="bottom", fontsize=FONT_SIZES[2], color="#333333", linespacing=1.35)
fig.subplots_adjust(left=0.03, right=0.60, top=0.97, bottom=AXES_BOTTOM, hspace=0.24)
figure_png = OUT_DIR / "06_ogt_oga_protein_products.png"
fig.savefig(figure_png, bbox_inches="tight")
fig.savefig(figure_png.with_suffix(".pdf"), bbox_inches="tight")
plt.close(fig)

# ===========================================================================
# 4. write the product table, frozen script copy and provenance
#
# WHAT: writes 06_protein_products.tsv; prints each file and its size.
# ===========================================================================
def sha256_of(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


products_tsv = OUT_DIR / "06_protein_products.tsv"
products.to_csv(products_tsv, sep="\t", index=False)
isoform_products_tsv = OUT_DIR / "06_isoform_products.tsv"
per_transcript[["species", "isoform_label", "panel", "product"]].to_csv(isoform_products_tsv, sep="\t", index=False)
this_script = Path(__file__).resolve()
shutil.copy2(this_script, OUT_DIR / this_script.name)
provenance_lines = [
    "step: 06_plot_protein_products",
    f"run_at: {datetime.now().isoformat(timespec='seconds')}",
    f"script: {this_script}  sha256={sha256_of(this_script)}",
    f"python: {sys.version.split()[0]}  pandas: {pd.__version__}  matplotlib: {matplotlib.__version__}",
    *[f"input: {p}  sha256={sha256_of(p)}" for p in inputs.values()],
]
(OUT_DIR / "06_provenance.txt").write_text("\n".join(provenance_lines) + "\n")
for path in [products_tsv, isoform_products_tsv, figure_png, figure_png.with_suffix(".pdf")]:
    print(f"wrote {path.name}: {path.stat().st_size / 1024:.0f} kB")
