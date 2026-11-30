"""
Step 08 - One annotation table for every detected OGT/OGA isoform: structure
(SQANTI3-style category, splice event, Ensembl match), predicted protein,
literature name, UniProt isoform and location, read support.

RULES: house-analysis-rules 2026-11-25

WHY THIS WAY
    Steps 01-06 each establish one property of an isoform; a reader wants them
    side by side. This step only joins their tables on (species, isoform
    label) and writes the result twice: as TSV for analysis and as a Markdown
    table for the repository front page. Nothing is recomputed, so each value
    keeps the step that produced it as its source (column `source` in the
    column guide written beside the table).

REQUIRES
    0_reference/01 (UniProt Ensembl links), steps 01, 03, 05, 06

INPUTS
    <STEP01_DIR>/01_ogt_oga_transcripts.tsv, <STEP03_DIR>/03_isoform_classes.tsv,
    <STEP05_DIR>/05_isoform_names.tsv, <STEP06_DIR>/06_isoform_products.tsv,
    <STEP06_DIR>/06_protein_products.tsv, <UNIPROT_DIR>/uniprot_ensembl_links.tsv

OUTPUTS (in <OUT_DIR>)
    08_isoform_annotation.tsv          one row per isoform (16), every column
    08_isoform_annotation.md           the same rows, reader columns, Markdown
    08_annotation_columns.tsv          column guide: meaning and source step
    08_write_isoform_annotation.py     frozen copy
    08_provenance.txt

USAGE
    python 08_write_isoform_annotation.py   (every parameter is set in section 0)
"""

# ===========================================================================
# 0. parameters
#
# WHAT: paths, the number of livers, and the column guide (name, meaning,
#       source step) that fixes the column order of the output.
# ===========================================================================
import hashlib
import shutil
import sys
from datetime import datetime
from pathlib import Path

import pandas as pd

PROJECT_ROOT = ""   # absolute path of the project folder that holds GSE224278/; no default
assert PROJECT_ROOT, "set PROJECT_ROOT in section 0"
PROJECT_ROOT = Path(PROJECT_ROOT)
REFERENCE_DIR = ""   # absolute path of the shared reference folder (0_reference/01 output); no default
assert REFERENCE_DIR, "set REFERENCE_DIR in section 0"
REFERENCE_DIR = Path(REFERENCE_DIR)

UNIPROT_DIR = REFERENCE_DIR / "uniprot_2026_04"

STEP01_DIR = PROJECT_ROOT / "1_isoforms" / "01_extract_ogt_oga"
STEP03_DIR = PROJECT_ROOT / "1_isoforms" / "03_annotate_isoform_classes"
STEP05_DIR = PROJECT_ROOT / "1_isoforms" / "05_plot_isoform_classes"
STEP06_DIR = PROJECT_ROOT / "1_isoforms" / "06_plot_protein_products"
OUT_DIR = PROJECT_ROOT / "1_isoforms" / "08_write_isoform_annotation"

N_LIVERS = 24
NO_PROTEIN = "no protein predicted"
COLUMNS = [   # (column, meaning, source step)
    ("species", "human (hepatocytes) or mouse (residual liver cells)", "01"),
    ("gene", "gene symbol", "01"),
    ("isoform", "isoform label: Ensembl name if the GEO id is annotated, else 'novel' + first 8 characters of the FLAIR id", "01"),
    ("flair_transcript_id", "transcript id in the GEO GTF and TPM table", "01"),
    ("n_exons", "exons in the GEO GTF", "01"),
    ("length_nt", "transcript length (nt)", "01"),
    ("sqanti_category", "SQANTI3-style category vs Ensembl 116: FSM full splice match, NIC novel in catalog, NNC novel not in catalog", "03"),
    ("splice_event", "what differs from the closest Ensembl transcript (empty for FSM)", "03"),
    ("ensembl_match", "Ensembl transcript(s) with the same intron chain (FSM), else the closest one", "03"),
    ("predicted_protein", "protein predicted from the transcript sequence", "04, 06"),
    ("literature_name", "name used in the literature (long / short / mitochondrial), where one applies", "06"),
    ("product_class", "canonical, alternative full-length, mOGT, truncated (NMD candidate) or no protein", "05"),
    ("uniprot_isoform", "UniProt isoform of the same species: human by identical sequence; mouse by the UniProt "
     "link of its Ensembl match (same protein); empty for proteins with no UniProt isoform", "06, 08"),
    ("protein_aa", "predicted protein length (aa)", "06"),
    ("domains_kept", "OGT: TPR repeats kept; OGA: GH84 domain complete / partial", "06"),
    ("active_site_kept", "UniProt active site residue kept (OGT 508, OGA 175)", "06"),
    ("change_vs_canonical", "canonical residues missing or replaced", "06"),
    ("uniprot_location_human", "UniProt 2026_04 curated subcellular location of the matching human isoform", "06"),
    ("total_reads", "reads over the 24 livers (recovered from TPM, step 01)", "01"),
    ("livers_detected", f"livers with at least one read, of {N_LIVERS}", "01"),
]
# columns shown on the front page (the TSV has all of them)
MARKDOWN_COLUMNS = ["species", "gene", "isoform", "sqanti_category", "splice_event", "ensembl_match",
                    "predicted_protein", "literature_name", "uniprot_isoform", "protein_aa", "domains_kept",
                    "total_reads", "livers_detected"]

inputs = {"transcripts": STEP01_DIR / "01_ogt_oga_transcripts.tsv",
          "classes": STEP03_DIR / "03_isoform_classes.tsv",
          "names": STEP05_DIR / "05_isoform_names.tsv",
          "isoform_products": STEP06_DIR / "06_isoform_products.tsv",
          "products": STEP06_DIR / "06_protein_products.tsv",
          "uniprot_links": UNIPROT_DIR / "uniprot_ensembl_links.tsv"}
for path in inputs.values():
    assert path.is_file(), f"input missing: {path}"
OUT_DIR.mkdir(parents=True, exist_ok=True)
print(f"OUT_DIR = {OUT_DIR.resolve()}")

# ===========================================================================
# 1. join the step tables on (species, isoform label)
#
# WHAT: one row per isoform; the predicted protein comes from step 06 (none
#       for the two no-protein isoforms), its properties from the step 06
#       product table. Every join is checked one-to-one. Prints the row count.
# ===========================================================================
key = ["species", "isoform_label"]
transcripts = pd.read_csv(inputs["transcripts"], sep="\t")
classes = pd.read_csv(inputs["classes"], sep="\t", keep_default_na=False)
names = pd.read_csv(inputs["names"], sep="\t")
isoform_products = pd.read_csv(inputs["isoform_products"], sep="\t")
products = pd.read_csv(inputs["products"], sep="\t", keep_default_na=False)
uniprot_links = pd.read_csv(inputs["uniprot_links"], sep="\t", keep_default_na=False)

annotation = (transcripts[key + ["gene", "transcript_id", "n_exons", "length_nt", "total_reads", "samples_detected"]]
              .merge(classes[key + ["sqanti_category", "sqanti_subcategory", "matched_transcripts",
                                    "closest_transcript"]], on=key, validate="one_to_one")
              .merge(names[key + ["outcome"]], on=key, validate="one_to_one")
              .merge(isoform_products[key + ["panel", "product"]], on=key, how="left", validate="one_to_one")
              .merge(products[["panel", "product", "literature_alias", "uniprot_isoform", "length_aa",
                               "domains_kept", "active_site_kept", "change_vs_canonical", "uniprot_location"]],
                     on=["panel", "product"], how="left", validate="many_to_one"))
assert len(annotation) == len(transcripts) == 16, len(annotation)
no_protein = annotation["product"].isna()
assert (annotation.loc[no_protein, "outcome"] == "no protein (retained intron / non-coding)").all(), \
    annotation.loc[no_protein, key + ["outcome"]]
print(f"{len(annotation)} isoforms; {int(no_protein.sum())} with no predicted protein")

# ===========================================================================
# 2. reader columns
#
# WHAT: renames to the column guide, fills the no-protein rows, strips the
#       "UniProt location (<id>): " prefix (the id has its own column), and
#       orders rows by species, gene and reads. Prints the table.
# ===========================================================================
annotation = annotation.rename(columns={
    "isoform_label": "isoform", "transcript_id": "flair_transcript_id", "sqanti_subcategory": "splice_event",
    "product": "predicted_protein", "literature_alias": "literature_name", "outcome": "product_class",
    "length_aa": "protein_aa", "samples_detected": "livers_detected"})
annotation["ensembl_match"] = annotation.matched_transcripts.where(annotation.matched_transcripts != "",
                                                                   "closest " + annotation.closest_transcript)
annotation["predicted_protein"] = annotation.predicted_protein.fillna(NO_PROTEIN)
# mouse rows: the step 06 product carries the human UniProt id; replace it by the
# mouse isoform linked to the Ensembl transcript the isoform matches (FSM) or is
# closest to (NIC with the same protein, step 03)
isoform_of_transcript = (uniprot_links.assign(transcript=uniprot_links.ensembl_transcript.str.split(".").str[0])
                         .set_index("transcript", verify_integrity=True).isoform_id)
first_ensembl_id = annotation.ensembl_match.str.extract(r"(ENS[A-Z]*T\d+)")[0]
is_mouse_known = (annotation.species == "mouse") & annotation.uniprot_isoform.fillna("").ne("")
annotation.loc[is_mouse_known, "uniprot_isoform"] = first_ensembl_id[is_mouse_known].map(isoform_of_transcript)
assert annotation.loc[is_mouse_known, "uniprot_isoform"].str.match(r"^(Q8CGY8|Q9EQQ9)-\d$").all(), \
    annotation.loc[is_mouse_known, ["isoform", "ensembl_match", "uniprot_isoform"]]
annotation["uniprot_location_human"] = (annotation.uniprot_location.fillna("")
                                  .str.replace(r"^UniProt location( \([^)]*\))?: ", "", regex=True))
for column in ["literature_name", "uniprot_isoform", "domains_kept", "change_vs_canonical"]:
    annotation[column] = annotation[column].fillna("")
annotation["protein_aa"] = annotation.protein_aa.astype("Int64")
annotation["active_site_kept"] = annotation.active_site_kept.map({True: "yes", False: "no"}).fillna("")
annotation["gene_order"] = annotation.gene.str.upper()
annotation = (annotation.sort_values(["species", "gene_order", "total_reads"], ascending=[True, False, False])
              [[c for c, _, _ in COLUMNS]].reset_index(drop=True))
print(annotation[["species", "gene", "isoform", "sqanti_category", "predicted_protein", "literature_name",
                  "total_reads"]].to_string(index=False))

# ===========================================================================
# 3. write TSV, Markdown, column guide, frozen script copy and provenance
#
# WHAT: Markdown escapes "|" and shows "livers_detected" as "k/24". Prints
#       each file and its size.
# ===========================================================================
def sha256_of(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def markdown_table(table):
    cells = table.astype(str).replace({"<NA>": ""}).apply(lambda col: col.str.replace("|", "\\|", regex=False))
    lines = ["| " + " | ".join(table.columns) + " |", "|" + "---|" * len(table.columns)]
    lines += ["| " + " | ".join(row) + " |" for row in cells.itertuples(index=False)]
    return "\n".join(lines) + "\n"


annotation_tsv = OUT_DIR / "08_isoform_annotation.tsv"
annotation.to_csv(annotation_tsv, sep="\t", index=False)
shown = annotation[MARKDOWN_COLUMNS].copy()
shown["livers_detected"] = shown.livers_detected.astype(str) + f"/{N_LIVERS}"
annotation_md = OUT_DIR / "08_isoform_annotation.md"
annotation_md.write_text(markdown_table(shown))
columns_tsv = OUT_DIR / "08_annotation_columns.tsv"
pd.DataFrame(COLUMNS, columns=["column", "meaning", "source_step"]).to_csv(columns_tsv, sep="\t", index=False)
this_script = Path(__file__).resolve()
shutil.copy2(this_script, OUT_DIR / this_script.name)
provenance_lines = [
    "step: 08_write_isoform_annotation",
    f"run_at: {datetime.now().isoformat(timespec='seconds')}",
    f"script: {this_script}  sha256={sha256_of(this_script)}",
    f"python: {sys.version.split()[0]}  pandas: {pd.__version__}",
    *[f"input: {p}  sha256={sha256_of(p)}" for p in inputs.values()],
]
(OUT_DIR / "08_provenance.txt").write_text("\n".join(provenance_lines) + "\n")
for path in [annotation_tsv, annotation_md, columns_tsv]:
    print(f"wrote {path.name}: {path.stat().st_size / 1024:.1f} kB")
