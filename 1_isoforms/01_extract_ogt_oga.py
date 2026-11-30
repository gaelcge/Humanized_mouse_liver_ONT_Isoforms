"""
Step 01 - OGT and OGA isoforms, human and mouse: identities, exon structures,
read counts.

RULES: house-analysis-rules 2026-11-25

WHY THIS WAY
    The livers are humanized (human hepatocytes in a mouse host), and the study
    quantified human and mouse reads separately. Both species are extracted
    here with identical code; the mouse table reflects residual mouse cells.
    The isoforms are the study's own FLAIR isoforms (GTF source column
    "FLAIR"), so exon structures come from the study's GTF, not a reference
    GTF: novel isoforms (read-UUID names) exist only there.
    The table's "TPM" is reads x 1e6 / reads per sample, with no length
    normalisation (every value is an exact integer multiple of the smallest
    nonzero value in its sample). Read counts are therefore recovered exactly
    and carried beside TPM, because most values are 1 to 3 reads.

REQUIRES
    nothing upstream (first step)

INPUTS
    <GEO_DIR>/GSE224278_nanopore_<species>_transcripts_tpm_donor1.txt
    <GEO_DIR>/GSE224278_<species>.isoforms.donor1.gtf
    <REFERENCE_DIR>/ensembl_lookup/<gene_id>.json   (downloaded only if absent)

OUTPUTS (in <OUT_DIR>; every table has a species column)
    01_ogt_oga_transcripts.tsv       one row per isoform: ids, name, locus, exons, length, total reads
    01_ogt_oga_exons.tsv             one row per exon
    01_ogt_oga_counts_long.tsv       one row per isoform x sample: group, TPM, reads
    01_library_reads_per_sample.tsv  reads per sample implied by each TPM table
    01_locus_overlap_check.tsv       other transcripts overlapping the OGT/OGA spans
    01_intron_chain_vs_annotated.tsv each isoform's introns compared with an annotated isoform
    01_tpm_rows_not_in_gtf.tsv       TPM ids with no GTF record (study inconsistency)
    01_extract_ogt_oga.py            frozen copy of this script
    01_provenance.txt                input checksums, versions, date

USAGE
    python 01_extract_ogt_oga.py      (every parameter is set in section 0)
"""

# ===========================================================================
# 0. parameters
#
# WHAT: paths, genes, comparison isoforms and sample groups. Asserts that the
#       inputs exist. Prints the resolved paths.
# WHY:  one root, set by the reader, with no default: an unset root stops the
#       script instead of writing somewhere unintended -> METHODS_CHOICES #1
# ===========================================================================
import hashlib
import json
import shutil
import sys
import urllib.request
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = ""   # absolute path of the project folder that holds GSE224278/; no default
assert PROJECT_ROOT, "set PROJECT_ROOT in section 0"
PROJECT_ROOT = Path(PROJECT_ROOT)

GEO_DIR = PROJECT_ROOT / "GSE224278"
REFERENCE_DIR = PROJECT_ROOT / "data" / "reference"
OUT_DIR = PROJECT_ROOT / "1_isoforms" / "01_extract_ogt_oga"

SPECIES = {
    "human": {"tpm_txt": GEO_DIR / "GSE224278_nanopore_human_transcripts_tpm_donor1.txt",
              "gtf": GEO_DIR / "GSE224278_human.isoforms.donor1.gtf",
              "genes": {"ENSG00000147162": "OGT", "ENSG00000198408": "OGA"}},
    "mouse": {"tpm_txt": GEO_DIR / "GSE224278_nanopore_mouse_transcripts_tpm_donor1.txt",
              "gtf": GEO_DIR / "GSE224278_mouse.isoforms.donor1.gtf",
              "genes": {"ENSMUSG00000034160": "Ogt", "ENSMUSG00000025220": "Oga"}},
}

# Each gene's intron chains are compared with one annotated full-length isoform:
# the Ensembl canonical where the table has it. Mouse Ogt-201 (canonical,
# ENSMUST00000044475) is absent from the table, so mouse Ogt uses Ogt-202.
COMPARE_TO = {"OGT": "ENST00000373719", "OGA": "ENST00000361464",
              "Ogt": "ENSMUST00000119299", "Oga": "ENSMUST00000026243"}

# column prefix -> (group, experiment). Order here is the plotting order.
GROUPS = {
    "AL":             ("AL",            "diet"),
    "Fast":           ("Fast",          "diet"),
    "DMSO_":          ("DMSO",          "agonist"),
    "Fenofibrate_":   ("Fenofibrate",   "agonist"),
    "Rosiglitazone_": ("Rosiglitazone", "agonist"),
    "GW4064_":        ("GW4064",        "agonist"),
}
N_SAMPLES_EXPECTED = 24
N_PER_GROUP_EXPECTED = 4
ENSEMBL_REST = "https://rest.ensembl.org"

for species, spec in SPECIES.items():
    for key in ["tpm_txt", "gtf"]:
        assert spec[key].is_file(), f"{species} input missing: {spec[key]}"
assert set(COMPARE_TO) == {g for s in SPECIES.values() for g in s["genes"].values()}
assert PROJECT_ROOT.is_dir(), f"PROJECT_ROOT does not exist: {PROJECT_ROOT}"
OUT_DIR.mkdir(parents=True, exist_ok=True)
(REFERENCE_DIR / "ensembl_lookup").mkdir(parents=True, exist_ok=True)
print(f"PROJECT_ROOT = {PROJECT_ROOT.resolve()}")
print(f"OUT_DIR      = {OUT_DIR.resolve()}")


def sha256_of(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


# ===========================================================================
# 1. Ensembl transcript names (reference data, cached)
#
# WHAT: one Ensembl REST lookup per gene, cached as JSON with a PROVENANCE.txt
#       line; downloaded only if the cache file is absent. Builds the map
#       transcript id (no version) -> Ensembl name, e.g. ENST00000373719 -> OGT-201.
#       Prints the release and the number of names per gene.
# WHY:  names come from the current Ensembl release, while the study used an
#       older annotation (gene versions .14 human, .13 mouse). Stable ids carry
#       over; names are a label only, and every table keeps the ids.
# REF:  Ensembl REST API, lookup/id endpoint (Yates et al. 2015,
#       doi:10.1093/bioinformatics/btu613)
# ===========================================================================
ensembl_cache = REFERENCE_DIR / "ensembl_lookup"
provenance_ref = ensembl_cache / "PROVENANCE.txt"
transcript_names = {}
for spec in SPECIES.values():
    for gene_id, symbol in spec["genes"].items():
        cache_json = ensembl_cache / f"{gene_id}.json"
        if not cache_json.is_file():
            request = urllib.request.Request(f"{ENSEMBL_REST}/lookup/id/{gene_id}?expand=1",
                                             headers={"Content-Type": "application/json"})
            cache_json.write_bytes(urllib.request.urlopen(request, timeout=60).read())
            release_request = urllib.request.Request(f"{ENSEMBL_REST}/info/data",
                                                     headers={"Content-Type": "application/json"})
            release = json.loads(urllib.request.urlopen(release_request, timeout=60).read())["releases"]
            with open(provenance_ref, "a") as handle:
                handle.write(f"{cache_json.name}\t{ENSEMBL_REST}/lookup/id/{gene_id}?expand=1\t"
                             f"downloaded {datetime.now().date()}\tEnsembl release {release}\t"
                             f"sha256={sha256_of(cache_json)}\n")
        lookup = json.loads(cache_json.read_text())
        assert lookup["display_name"] == symbol, (gene_id, lookup["display_name"], symbol)
        names = {t["id"]: t["display_name"] for t in lookup["Transcript"]}
        transcript_names.update(names)
        print(f"  {symbol} ({gene_id}): {len(names)} Ensembl transcripts")
print(provenance_ref.read_text().strip())

# ===========================================================================
# 2. load TPM tables, recover read counts, build the sample key
#
# WHAT: per species, reads the TPM table and converts TPM to reads. Prints the
#       largest deviation from an integer (must be ~0), the read range per
#       sample, and n per group.
# WHY:  the smallest nonzero TPM in a sample is one read; valid only if every
#       value is an integer multiple of it, which is asserted.
# REF:  none; property measured on these tables (deviation printed below)
# ===========================================================================
tpm_by_species, reads_by_species, library_tables = {}, {}, []
for species, spec in SPECIES.items():
    tpm = pd.read_csv(spec["tpm_txt"], sep="\t", index_col=0)
    tpm.columns = tpm.columns.str.strip()            # human file has CRLF line ends
    assert tpm.shape[1] == N_SAMPLES_EXPECTED and tpm.index.is_unique, tpm.shape
    tpm_per_read = tpm.where(tpm > 0).min()
    reads = tpm / tpm_per_read
    # relative, not absolute: the file stores ~10 significant digits, so a
    # 5,380-read value carries ~1e-6 absolute error (human, measured 2026-11-30)
    rel_dev = (reads - reads.round()).abs() / reads.round().clip(lower=1)
    max_rel_dev = float(rel_dev.max().max())
    assert max_rel_dev < 1e-8, f"{species}: TPM is not an integer multiple of one read"
    reads = reads.round().astype(int)
    tpm_by_species[species], reads_by_species[species] = tpm, reads
    library_tables.append(pd.DataFrame({"species": species, "sample": reads.columns,
                                        "reads_in_table": reads.sum().to_numpy()}))
    print(f"{species}: {len(tpm):,} transcripts; max relative deviation from integer "
          f"{max_rel_dev:.1e}; reads per sample {reads.sum().min():,} to {reads.sum().max():,}")
library_reads = pd.concat(library_tables, ignore_index=True)
assert (tpm_by_species["human"].columns == tpm_by_species["mouse"].columns).all()

sample_rows = []
for sample in tpm_by_species["human"].columns:
    matches = [prefix for prefix in GROUPS if sample.startswith(prefix)]
    assert len(matches) == 1, f"{sample}: matched {matches}"
    group, experiment = GROUPS[matches[0]]
    sample_rows.append({"sample": sample, "group": group, "experiment": experiment,
                        "replicate": int(sample[len(matches[0]):])})
sample_key = pd.DataFrame(sample_rows)
assert (sample_key.groupby("group").size() == N_PER_GROUP_EXPECTED).all()
print("n per group:", sample_key.groupby("group", sort=False).size().to_dict())

# ===========================================================================
# 3. parse the study GTFs and select OGT and OGA isoforms
#
# WHAT: per species, reads transcript and exon records, keeps the OGT/OGA
#       isoforms, adds name, exon count, length, total reads. Prints the
#       isoform table.
# WHY:  "-1"-suffixed ids (e.g. ENST00000373719.8-1) are FLAIR isoforms named
#       after an annotated transcript; section 5 tests what they share with it.
# REF:  Tang et al. 2020, doi:10.1038/s41467-020-15171-6 (FLAIR)
# ===========================================================================
gtf_transcripts_by_species, isoform_tables, exon_tables, unmatched_tables = {}, [], [], []
for species, spec in SPECIES.items():
    gtf = pd.read_csv(spec["gtf"], sep="\t", header=None, comment="#",
                      names=["chrom", "source", "feature", "start", "end",
                             "score", "strand", "frame", "attributes"])
    # the regexes pull the quoted value after each attribute name
    gtf["gene_id"] = gtf.attributes.str.extract(r'gene_id "([^"]+)"', expand=False)
    gtf["transcript_id"] = gtf.attributes.str.extract(r'transcript_id "([^"]+)"', expand=False)
    assert gtf.gene_id.notna().all() and gtf.transcript_id.notna().all()
    gtf["tpm_row_id"] = gtf.transcript_id + "_" + gtf.gene_id       # the TPM table's id format
    gtf = gtf.drop(columns="attributes")

    transcripts = gtf[gtf.feature == "transcript"].copy()
    assert transcripts.tpm_row_id.is_unique
    tpm_ids = tpm_by_species[species].index
    # the study's TPM table and GTF disagree on a few ids (2 human rows on
    # 2026-11-30, none at OGT/OGA): listed in a file; asserted absent for targets
    unmatched = tpm_ids[~tpm_ids.isin(transcripts.tpm_row_id)]
    target_pattern = "|".join(spec["genes"])
    assert not unmatched.str.contains(target_pattern).any(), \
        f"{species}: OGT/OGA TPM rows missing from GTF: {list(unmatched)}"
    unmatched_tables.append(pd.DataFrame({"species": species, "tpm_row_id": unmatched}))
    print(f"{species}: GTF transcripts {len(transcripts):,}, TPM rows {len(tpm_ids):,}, "
          f"TPM rows not in GTF {len(unmatched)}")
    gtf_transcripts_by_species[species] = transcripts

    transcripts["gene_id_nover"] = transcripts.gene_id.str.split(".").str[0]
    isoforms = transcripts[transcripts.gene_id_nover.isin(spec["genes"])].copy()
    isoforms["species"] = species
    isoforms["gene"] = isoforms.gene_id_nover.map(spec["genes"])
    # base Ensembl id: drop the version and FLAIR's "-n" suffix
    isoforms["ensembl_base_id"] = isoforms.transcript_id.str.extract(r"^(ENS\w*T\d+)", expand=False)
    is_annotated = isoforms.ensembl_base_id.notna()
    has_suffix = isoforms.transcript_id.str.contains(r"-\d+$")
    isoforms["annotation"] = np.select([is_annotated & ~has_suffix, is_annotated & has_suffix],
                                       ["annotated", "annotated_suffix"], "novel")
    isoforms["isoform_label"] = np.where(
        is_annotated,
        isoforms.ensembl_base_id.map(transcript_names)
        + isoforms.transcript_id.str.extract(r"(-\d+)$", expand=False).fillna(""),
        "novel " + isoforms.transcript_id.str[:8])
    assert isoforms.isoform_label.notna().all(), "annotated isoform without an Ensembl name"
    assert isoforms.isoform_label.is_unique, isoforms.isoform_label.tolist()
    isoforms = isoforms[isoforms.tpm_row_id.isin(tpm_ids)]

    exons = gtf[(gtf.feature == "exon") & gtf.tpm_row_id.isin(isoforms.tpm_row_id)].copy()
    exons["exon_nt"] = exons.end - exons.start + 1
    exon_summary = exons.groupby("tpm_row_id").agg(n_exons=("exon_nt", "size"),
                                                   length_nt=("exon_nt", "sum"))
    isoforms = isoforms.merge(exon_summary, left_on="tpm_row_id", right_index=True,
                              how="left", validate="one_to_one")
    reads = reads_by_species[species]
    isoforms["total_reads"] = isoforms.tpm_row_id.map(reads.sum(axis=1))
    isoforms["samples_detected"] = isoforms.tpm_row_id.map((reads > 0).sum(axis=1))
    exons["species"] = species
    isoform_tables.append(isoforms)
    exon_tables.append(exons)

isoforms = (pd.concat(isoform_tables, ignore_index=True)
            .sort_values(["species", "gene", "total_reads"], ascending=[True, False, False]))
isoform_exons = pd.concat(exon_tables, ignore_index=True).merge(
    isoforms[["tpm_row_id", "gene", "isoform_label"]], on="tpm_row_id", validate="many_to_one")
assert isoforms.tpm_row_id.is_unique
print(isoforms[["species", "gene", "isoform_label", "start", "end", "n_exons",
                "length_nt", "total_reads", "samples_detected"]].to_string(index=False))

# ===========================================================================
# 4. counts in long format
#
# WHAT: isoform x sample rows with TPM and reads, joined to the sample key.
#       Prints the row count (isoforms x 24).
# ===========================================================================
long_tables = []
for species in SPECIES:
    ids = isoforms.loc[isoforms.species == species, "tpm_row_id"]
    tpm_long = (tpm_by_species[species].loc[ids].rename_axis("tpm_row_id").reset_index()
                .melt(id_vars="tpm_row_id", var_name="sample", value_name="tpm"))
    reads_long = (reads_by_species[species].loc[ids].rename_axis("tpm_row_id").reset_index()
                  .melt(id_vars="tpm_row_id", var_name="sample", value_name="reads"))
    long_tables.append(tpm_long.merge(reads_long, on=["tpm_row_id", "sample"],
                                      validate="one_to_one"))
counts_long = (pd.concat(long_tables, ignore_index=True)
               .merge(sample_key, on="sample", validate="many_to_one")
               .merge(isoforms[["tpm_row_id", "species", "gene", "isoform_label", "annotation"]],
                      on="tpm_row_id", validate="many_to_one"))
assert len(counts_long) == len(isoforms) * N_SAMPLES_EXPECTED, len(counts_long)
print(f"counts_long rows: {len(counts_long)} ({len(isoforms)} isoforms x {N_SAMPLES_EXPECTED})")

# ===========================================================================
# 5. checks: locus overlap, and intron chains against an annotated isoform
#
# WHAT: (a) every other transcript overlapping an OGT/OGA span, either strand,
#       with total reads; (b) per isoform, introns shared with, missing from and
#       extra to the COMPARE_TO isoform, plus 5' and 3' end offsets. Prints both.
# WHY:  (a) FLAIR gives a gene id only to isoforms matching the annotation, so
#       locus reads can sit under an unassigned "chr:bin" id. (b) separates a
#       5'-truncated molecule (direct RNA reads start at the poly(A) tail and
#       often stop short of the 5' end) from a true alternative structure.
# REF:  Tang et al. 2020, doi:10.1038/s41467-020-15171-6 (FLAIR naming);
#       Garalde et al. 2018, doi:10.1038/nmeth.4577 (direct RNA, 3'-to-5' reads)
# ===========================================================================
overlap_rows = []
for (species, gene), iso in isoforms.groupby(["species", "gene"]):
    transcripts = gtf_transcripts_by_species[species]
    chrom, span_start, span_end = iso.chrom.iloc[0], iso.start.min(), iso.end.max()
    others = transcripts[(transcripts.chrom == chrom) & (transcripts.start <= span_end)
                         & (transcripts.end >= span_start)
                         & ~transcripts.tpm_row_id.isin(isoforms.tpm_row_id)]
    reads = reads_by_species[species]
    for _, row in others.iterrows():
        overlap_rows.append({"species": species, "gene_locus": gene,
                             "tpm_row_id": row.tpm_row_id, "chrom": chrom,
                             "start": row.start, "end": row.end, "strand": row.strand,
                             "same_strand_as_gene": row.strand == iso.strand.iloc[0],
                             "in_tpm_table": row.tpm_row_id in reads.index,
                             "total_reads": int(reads.loc[row.tpm_row_id].sum())
                             if row.tpm_row_id in reads.index else 0})
locus_overlap = pd.DataFrame(overlap_rows, columns=["species", "gene_locus", "tpm_row_id",
                                                    "chrom", "start", "end", "strand",
                                                    "same_strand_as_gene", "in_tpm_table",
                                                    "total_reads"])
print(f"other transcripts overlapping the OGT/OGA spans: {len(locus_overlap)}")
print(locus_overlap.to_string(index=False))

introns_by_isoform = {}
for tpm_row_id, ex in isoform_exons.sort_values("start").groupby("tpm_row_id"):
    starts, ends = ex.start.to_numpy(), ex.end.to_numpy()
    introns_by_isoform[tpm_row_id] = set(zip(ends[:-1] + 1, starts[1:] - 1))

chain_rows = []
for _, iso in isoforms.iterrows():
    reference_rows = isoforms[(isoforms.ensembl_base_id == COMPARE_TO[iso.gene])
                              & (isoforms.annotation == "annotated")]
    assert len(reference_rows) == 1, (iso.gene, len(reference_rows))
    ref = reference_rows.iloc[0]
    own, ref_introns = introns_by_isoform[iso.tpm_row_id], introns_by_isoform[ref.tpm_row_id]
    # 5' end is the start coordinate on the + strand, the end coordinate on -
    if iso.strand == "+":
        offset_5p, offset_3p = iso.start - ref.start, iso.end - ref.end
    else:
        offset_5p, offset_3p = ref.end - iso.end, ref.start - iso.start
    missing = ref_introns - own
    missing_within_span = {i for i in missing if i[0] > iso.start and i[1] < iso.end}
    extra = own - ref_introns

    # name each difference, with reference intron numbers counted 5'->3'
    ref_order = sorted(ref_introns, reverse=(iso.strand == "-"))
    intron_number = {intron: k + 1 for k, intron in enumerate(ref_order)}
    own_exons = isoform_exons.loc[isoform_exons.tpm_row_id == iso.tpm_row_id, ["start", "end"]]
    events, explained = [], set()
    for new_intron in sorted(extra):
        inside = sorted(intron_number[i] for i in missing_within_span
                        if i[0] >= new_intron[0] and i[1] <= new_intron[1])
        touching = sorted(intron_number[i] for i in missing_within_span
                          if i[0] <= new_intron[1] and i[1] >= new_intron[0])
        if len(inside) >= 2:
            events.append(f"exon skipping (replaces introns {inside[0]}-{inside[-1]})")
        elif len(touching) == 1:
            events.append(f"alternative splice site (intron {touching[0]})")
        else:
            events.append(f"novel intron {new_intron[0]}-{new_intron[1]}")
        explained.update(i for i in missing_within_span
                         if i[0] <= new_intron[1] and i[1] >= new_intron[0])
    for intron in sorted(missing_within_span - explained, key=intron_number.get):
        covered = ((own_exons.start <= intron[0]) & (own_exons.end >= intron[1])).any()
        events.append(f"retained intron {intron_number[intron]}" if covered
                      else f"missing intron {intron_number[intron]}")
    n_missing_5p_or_3p = len(missing) - len(missing_within_span)
    if n_missing_5p_or_3p:
        events.append(f"{n_missing_5p_or_3p} introns outside span (truncated end)")

    chain_rows.append({"species": iso.species, "gene": iso.gene,
                       "isoform_label": iso.isoform_label, "compared_with": ref.isoform_label,
                       "n_introns": len(own), "shared": len(own & ref_introns),
                       "missing_outside_span": n_missing_5p_or_3p,
                       "missing_within_span": len(missing_within_span),
                       "extra": len(extra),
                       "offset_5p_nt": int(offset_5p), "offset_3p_nt": int(offset_3p),
                       "events": "; ".join(events) if events else "same intron chain"})
intron_chain = pd.DataFrame(chain_rows)
print("offsets in nt, 5'->3' along the transcript: positive 5' = starts downstream "
      "(shorter); positive 3' = ends downstream (longer)")
print(intron_chain.to_string(index=False))

# ===========================================================================
# 6. write outputs, frozen script copy and provenance
#
# WHAT: writes the tables listed in the header. Prints each file and its rows.
# ===========================================================================
transcript_cols = ["species", "gene", "isoform_label", "annotation", "transcript_id",
                   "gene_id", "tpm_row_id", "chrom", "start", "end", "strand",
                   "n_exons", "length_nt", "total_reads", "samples_detected"]
outputs = {
    "01_ogt_oga_transcripts.tsv": isoforms[transcript_cols],
    "01_ogt_oga_exons.tsv": isoform_exons[["species", "gene", "isoform_label", "tpm_row_id",
                                           "chrom", "start", "end", "strand", "exon_nt"]],
    "01_ogt_oga_counts_long.tsv": counts_long[["species", "gene", "isoform_label",
                                               "annotation", "tpm_row_id", "sample", "group",
                                               "experiment", "replicate", "tpm", "reads"]],
    "01_library_reads_per_sample.tsv": library_reads,
    "01_locus_overlap_check.tsv": locus_overlap,
    "01_intron_chain_vs_annotated.tsv": intron_chain,
    "01_tpm_rows_not_in_gtf.tsv": pd.concat(unmatched_tables, ignore_index=True),
}
for filename, table in outputs.items():
    table.to_csv(OUT_DIR / filename, sep="\t", index=False)
    print(f"wrote {filename}: {len(table)} rows")

this_script = Path(__file__).resolve()
shutil.copy2(this_script, OUT_DIR / this_script.name)
provenance_lines = [
    "step: 01_extract_ogt_oga",
    f"run_at: {datetime.now().isoformat(timespec='seconds')}",
    f"script: {this_script}  sha256={sha256_of(this_script)}",
    f"python: {sys.version.split()[0]}  pandas: {pd.__version__}  numpy: {np.__version__}",
    *[f"input: {spec[key]}  sha256={sha256_of(spec[key])}"
      for spec in SPECIES.values() for key in ["tpm_txt", "gtf"]],
    f"reference: {provenance_ref}",
    "source: GEO GSE224278, donor 1 (Jiang et al. 2024, doi:10.1016/j.jhep.2023.11.020)",
]
(OUT_DIR / "01_provenance.txt").write_text("\n".join(provenance_lines) + "\n")
print("wrote 01_provenance.txt")
