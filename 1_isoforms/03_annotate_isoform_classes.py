"""
Step 03 - Name each OGT/OGA isoform: SQANTI3 structural category against
Ensembl transcripts, and the literature isoform name through UniProt.

RULES: house-analysis-rules 2026-11-25

WHY THIS WAY
    No tool assigns literature names (ncOGT, mOGT, sOGT, OGA-L, OGA-S) to
    read-based isoforms. UniProt links each named protein isoform to an Ensembl
    transcript, so a structural match to that transcript carries the name.
    Categories follow SQANTI3 (FSM, ISM, NIC, NNC), applied at two loci with
    the same definitions instead of running SQANTI3 genome-wide.
    mOGT and sOGT have no Ensembl transcript in UniProt, so they cannot be
    named by structure; an isoform that only matches part of a transcript
    (ISM) is reported as compatible with every named isoform containing it,
    because direct RNA reads are often 5'-truncated.

REQUIRES
    0_reference/01 (Ensembl and UniProt tables), step 01 (isoform table and exons)

INPUTS
    <STEP01_DIR>/01_ogt_oga_transcripts.tsv, 01_ogt_oga_exons.tsv
    <ENSEMBL_DIR>/ensembl_transcripts.tsv, ensembl_exons.tsv   (0_reference/01)
    <UNIPROT_DIR>/uniprot_isoforms.tsv, uniprot_ensembl_links.tsv  (0_reference/01)

OUTPUTS (in <OUT_DIR>)
    03_isoform_classes.tsv            one row per isoform: category, matches, names
    03_reference_transcripts.tsv      Ensembl transcripts used, with UniProt isoform and name
    03_reference_exons.tsv            their exons on the study assembly, numbered 5'->3'
    03_annotate_isoform_classes.py    frozen copy
    03_provenance.txt

USAGE
    python 03_annotate_isoform_classes.py   (every parameter is set in section 0)
"""

# ===========================================================================
# 0. parameters
#
# WHAT: paths, UniProt accessions and the literature name of each UniProt
#       isoform. Asserts inputs exist.
# WHY:  mouse UniProt entries give no common names; mouse isoforms are named
#       by equivalence to human (same length, same residues 13-22 missing)
#       -> METHODS_CHOICES #5
# REF:  UniProt O15294, Q8CGY8, O60502, Q9EQQ9 (isoform names and Ensembl links)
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
ENSEMBL_DIR = REFERENCE_DIR / "ensembl_release116"
UNIPROT_DIR = REFERENCE_DIR / "uniprot_2026_04"
STEP01_DIR = PROJECT_ROOT / "1_isoforms" / "01_extract_ogt_oga"
OUT_DIR = PROJECT_ROOT / "1_isoforms" / "03_annotate_isoform_classes"

GENE_IDS = {"OGT": "ENSG00000147162", "OGA": "ENSG00000198408",
            "Ogt": "ENSMUSG00000034160", "Oga": "ENSMUSG00000025220"}
UNIPROT_ACCESSIONS = {"OGT": "O15294", "Ogt": "Q8CGY8", "OGA": "O60502", "Oga": "Q9EQQ9"}

# literature name per UniProt isoform; residue ranges from UniProt "Alternative sequence"
ISOFORM_NAMES = {
    "O15294-1": "ncOGT",                  # UniProt name: Nucleocytoplasmic isoform, ncOGT
    "O15294-2": "mOGT",                   # Mitochondrial isoform, mOGT
    "O15294-3": "ncOGT d13-22",           # residues 13-22 missing; no common name
    "O15294-4": "sOGT",                   # Short isoform, sOGT
    "Q8CGY8-1": "ncOGT",                  # full length, 1,046 aa, as human ncOGT
    "Q8CGY8-2": "ncOGT d13-22",           # residues 13-22 missing, as human O15294-3
    "O60502-1": "OGA-L",                  # full length, 916 aa
    "O60502-2": "OGA d346-398 d691-704",
    "O60502-3": "OGA-S",                  # UniProt synonym MGEA5s
    "O60502-4": "OGA d346-398",
    "Q9EQQ9-1": "OGA-L",                  # full length, 916 aa
    "Q9EQQ9-2": "OGA (UniProt isoform 2)",
    "Q9EQQ9-3": "OGA (UniProt isoform 3)",
}

# named splice events: (closest isoform name, event) -> literature label.
# Park et al. 2017 (doi:10.1016/j.celrep.2017.07.017): retention of the fourth
# intron of OGT (OGT-RI), measured in human cells; the intron is reported as
# more conserved among vertebrates than other OGT introns, so mouse intron 4
# carries the same label -> METHODS_CHOICES #6
LITERATURE_EVENTS = {("ncOGT", "retained intron 4"): "OGT-RI"}

for path in [STEP01_DIR / "01_ogt_oga_transcripts.tsv", STEP01_DIR / "01_ogt_oga_exons.tsv"]:
    assert path.is_file(), f"step 01 output missing: {path}"
for path in [ENSEMBL_DIR / "ensembl_transcripts.tsv", ENSEMBL_DIR / "ensembl_exons.tsv",
             UNIPROT_DIR / "uniprot_isoforms.tsv", UNIPROT_DIR / "uniprot_ensembl_links.tsv"]:
    assert path.is_file(), f"run 0_reference/01 first: {path}"
OUT_DIR.mkdir(parents=True, exist_ok=True)
print(f"OUT_DIR = {OUT_DIR.resolve()}")


def sha256_of(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def introns_of(exon_pairs):
    """Introns (start, end) in genomic order from a list of (start, end) exons."""
    exon_pairs = sorted(exon_pairs)
    return tuple((exon_pairs[k][1] + 1, exon_pairs[k + 1][0] - 1)
                 for k in range(len(exon_pairs) - 1))


def lookup_from_tables(gene_id):
    """The Ensembl lookup/id?expand=1 structure, rebuilt from the shared
    ensembl_transcripts.tsv and ensembl_exons.tsv (0_reference/01)."""
    rows = ensembl_transcripts[ensembl_transcripts.gene_id == gene_id]
    assert len(rows), gene_id
    transcripts = []
    for _, t in rows.iterrows():
        exon_rows = ensembl_exons[ensembl_exons.transcript_id == t.transcript_id]
        entry = {"id": t.transcript_id, "display_name": t.transcript_name, "biotype": t.biotype,
                 "is_canonical": bool(t.is_canonical), "strand": 1 if t.strand == "+" else -1,
                 "Exon": [{"start": int(e.start), "end": int(e.end)} for e in exon_rows.itertuples()]}
        if pd.notna(t.cds_start):
            entry["Translation"] = {"start": int(t.cds_start), "end": int(t.cds_end)}
        transcripts.append(entry)
    first = rows.iloc[0]
    return {"assembly_name": first.assembly, "seq_region_name": str(first.seq_region),
            "start": int(first.gene_start), "end": int(first.gene_end), "Transcript": transcripts}


# ===========================================================================
# 1. UniProt isoforms and their Ensembl transcripts (shared reference folder)
#
# WHAT: reads the UniProt isoform and Ensembl-link tables (0_reference/01);
#       builds Ensembl transcript (no version) -> UniProt isoform. Asserts every
#       UniProt isoform has a name in section 0. Prints the release and links.
# ===========================================================================
uniprot_isoforms = pd.read_csv(UNIPROT_DIR / "uniprot_isoforms.tsv", sep="\t")
uniprot_links = pd.read_csv(UNIPROT_DIR / "uniprot_ensembl_links.tsv", sep="\t")
missing_names = set(uniprot_isoforms.isoform_id) - set(ISOFORM_NAMES)
assert not missing_names, f"UniProt isoforms without a name in section 0: {missing_names}"
assert set(uniprot_isoforms.accession) == set(UNIPROT_ACCESSIONS.values()), set(uniprot_isoforms.accession)
links = uniprot_links.dropna(subset=["isoform_id"])
transcript_to_isoform = (links.assign(transcript=links.ensembl_transcript.str.split(".").str[0])
                         .set_index("transcript").isoform_id.to_dict())
print((UNIPROT_DIR / "PROVENANCE.txt").read_text().splitlines()[0])
print("Ensembl -> UniProt links:", transcript_to_isoform)

# ===========================================================================
# 2. reference transcripts on the study's assembly
#
# WHAT: intron chains of every multi-exon Ensembl transcript of the four genes.
#       Human GRCh38 is hg38 (offset 0); mouse GRCm39 is shifted to mm10 by
#       one offset per locus, estimated from the annotated FLAIR isoforms of
#       that gene and asserted exact for every one of their introns.
#       Prints the offset per gene and the number of transcripts.
# WHY:  Ensembl REST now serves mouse on GRCm39 only; within one gene the two
#       assemblies differ by a constant shift if the locus is unchanged, and
#       the exact-match assertion stops the script if it is not.
# REF:  none; verified on the data (offsets and matched introns printed below)
# ===========================================================================
isoforms = pd.read_csv(STEP01_DIR / "01_ogt_oga_transcripts.tsv", sep="\t")
exons = pd.read_csv(STEP01_DIR / "01_ogt_oga_exons.tsv", sep="\t")
ensembl_transcripts = pd.read_csv(ENSEMBL_DIR / "ensembl_transcripts.tsv", sep="\t")
ensembl_exons = pd.read_csv(ENSEMBL_DIR / "ensembl_exons.tsv", sep="\t")
chain_by_isoform = {row_id: introns_of(list(zip(ex.start, ex.end)))
                    for row_id, ex in exons.groupby("tpm_row_id")}

reference_rows, reference_chains, reference_exons = [], {}, {}
for gene, gene_id in GENE_IDS.items():
    lookup = lookup_from_tables(gene_id)
    ensembl_chains = {t["id"]: introns_of([(e["start"], e["end"]) for e in t["Exon"]])
                      for t in lookup["Transcript"]}
    # anchors: FLAIR isoforms named exactly after an Ensembl transcript share its intron chain
    anchors = isoforms[(isoforms.gene == gene) & (isoforms.annotation == "annotated")]
    offsets = set()
    for _, anchor in anchors.iterrows():
        ensembl_chain = ensembl_chains[anchor.transcript_id.split(".")[0]]
        flair_chain = chain_by_isoform[anchor.tpm_row_id]
        assert len(ensembl_chain) == len(flair_chain), (gene, anchor.isoform_label)
        offsets.update(f[0] - e[0] for f, e in zip(flair_chain, ensembl_chain))
        offsets.update(f[1] - e[1] for f, e in zip(flair_chain, ensembl_chain))
    assert len(offsets) == 1, f"{gene}: no single assembly offset {offsets}"
    offset = offsets.pop()
    print(f"  {gene}: {lookup['assembly_name']} -> study assembly offset {offset:+,} nt "
          f"(exact on {len(anchors)} anchor isoforms); {len(ensembl_chains)} Ensembl transcripts")
    for t in lookup["Transcript"]:
        chain = tuple((s + offset, e + offset) for s, e in ensembl_chains[t["id"]])
        if not chain:
            continue                                  # single-exon transcripts have no junctions
        reference_chains[(gene, t["id"])] = chain
        reference_exons[(gene, t["id"])] = sorted((e["start"] + offset, e["end"] + offset)
                                                  for e in t["Exon"])
        uniprot_isoform = transcript_to_isoform.get(t["id"])
        translation = t.get("Translation")           # absent for non-coding transcripts
        reference_rows.append({"gene": gene, "ensembl_transcript": t["id"],
                               "ensembl_name": t["display_name"], "biotype": t["biotype"],
                               "strand": "+" if t["strand"] == 1 else "-",
                               "is_canonical": bool(t.get("is_canonical")),
                               "n_introns": len(chain), "uniprot_isoform": uniprot_isoform,
                               "isoform_name": ISOFORM_NAMES.get(uniprot_isoform),
                               "cds_start": translation["start"] + offset if translation else None,
                               "cds_end": translation["end"] + offset if translation else None})
references = pd.DataFrame(reference_rows)
print(references.dropna(subset=["uniprot_isoform"])[
    ["gene", "ensembl_transcript", "ensembl_name", "uniprot_isoform", "isoform_name"]].to_string(index=False))

# ===========================================================================
# 3. SQANTI3 categories
#
# WHAT: per isoform, compares its intron chain with every reference chain of
#       its gene. FSM: identical chain. ISM: chain is a consecutive part of a
#       reference chain (5' fragment, 3' fragment, internal). NIC: novel chain
#       using only known splice sites (subtype intron retention when an exon
#       covers a known intron). NNC: at least one novel donor or acceptor.
#       Prints the category table.
# REF:  Pardo-Palacios et al. 2024, Nat Methods, doi:10.1038/s41592-024-02229-2
#       (SQANTI3 category definitions)
# ===========================================================================
reference_by_id = references.set_index(["gene", "ensembl_transcript"])


def names_for(gene, transcript_ids):
    """Literature names of the UniProt-linked transcripts among transcript_ids."""
    names = sorted({reference_by_id.loc[(gene, t), "isoform_name"] for t in transcript_ids
                    if pd.notna(reference_by_id.loc[(gene, t), "isoform_name"])})
    return " or ".join(names)


def codon_at(gene, transcript, position, strand):
    """Codon of a reference transcript's CDS in which a genomic position falls."""
    ref = reference_by_id.loc[(gene, transcript)]
    cds_exons = [(max(s, ref.cds_start), min(e, ref.cds_end))
                 for s, e in reference_exons[(gene, transcript)]
                 if e >= ref.cds_start and s <= ref.cds_end]
    if strand == "+":
        upstream_nt = sum(min(e, position - 1) - s + 1 for s, e in cds_exons if s < position)
    else:
        upstream_nt = sum(e - max(s, position + 1) + 1 for s, e in cds_exons if e > position)
    return int(upstream_nt // 3 + 1)


# check codon_at against UniProt: the first differing junction of a named
# variant, placed on the canonical CDS, must fall at the variant's first residue
VALIDATION = [("OGT", "ENST00000373701", "ENST00000373719", "+", 13),   # ncOGT d13-22
              ("OGA", "ENST00000439817", "ENST00000361464", "-", 346)]  # OGA d346-398
for gene, variant, canonical, strand, uniprot_residue in VALIDATION:
    differing = sorted(set(reference_chains[(gene, variant)]) - set(reference_chains[(gene, canonical)]),
                       reverse=(strand == "-"))[0]
    five_prime = differing[0] if strand == "+" else differing[1]
    codon = codon_at(gene, canonical, five_prime, strand)
    print(f"  codon_at check {gene} {variant}: codon {codon}, UniProt first changed residue {uniprot_residue}")
    assert abs(codon - uniprot_residue) <= 1, (gene, variant, codon, uniprot_residue)


class_rows = []
for _, iso in isoforms.iterrows():
    chain = chain_by_isoform[iso.tpm_row_id]
    gene_refs = {t: c for (g, t), c in reference_chains.items() if g == iso.gene}
    known_starts = {i[0] for c in gene_refs.values() for i in c}
    known_ends = {i[1] for c in gene_refs.values() for i in c}
    known_introns = {i for c in gene_refs.values() for i in c}

    fsm = [t for t, c in gene_refs.items() if c == chain]
    ism = {}
    for t, c in gene_refs.items():
        n = len(chain)
        for k in range(len(c) - n + 1):
            if c[k:k + n] == chain and n < len(c):
                lower_missing, upper_missing = k > 0, k + n < len(c)
                # transcript 5' end is the lower coordinate on + strand
                five_missing, three_missing = ((lower_missing, upper_missing) if iso.strand == "+"
                                               else (upper_missing, lower_missing))
                ism[t] = ("internal fragment" if five_missing and three_missing
                          else "5' fragment" if five_missing else "3' fragment")
    closest = max(gene_refs, key=lambda t: (len(set(gene_refs[t]) & set(chain)),
                                            reference_by_id.loc[(iso.gene, t), "is_canonical"],
                                            pd.notna(reference_by_id.loc[(iso.gene, t), "isoform_name"])))
    if fsm:
        category, subcategory, matched = "FSM", "", fsm
        name = names_for(iso.gene, fsm) or "; ".join(
            f"{reference_by_id.loc[(iso.gene, t), 'ensembl_name']} "
            f"({reference_by_id.loc[(iso.gene, t), 'biotype']}, no UniProt isoform)" for t in fsm)
    elif ism:
        category, matched = "ISM", sorted(ism)
        subcategory = "; ".join(sorted(set(ism.values())))
        name = names_for(iso.gene, matched) or "no UniProt isoform"
    else:
        novel_site = any(i[0] not in known_starts or i[1] not in known_ends for i in chain)
        own_exons = exons.loc[exons.tpm_row_id == iso.tpm_row_id, ["start", "end"]]
        retains_known_intron = any(((own_exons.start < i[0]) & (own_exons.end > i[1])).any()
                                   for i in known_introns if iso.start < i[0] and i[1] < iso.end)
        category = "NNC" if novel_site else "NIC"
        subcategory = ("intron retention" if retains_known_intron else
                       "at least one novel splice site" if novel_site else
                       "combination of known junctions" if set(chain) <= known_introns
                       else "combination of known splice sites")
        matched = []
        # what differs from the closest transcript, and whether it lies in its CDS
        ref = reference_by_id.loc[(iso.gene, closest)]
        ref_chain = set(gene_refs[closest])
        in_span = {i for i in ref_chain if iso.start < i[0] and i[1] < iso.end}
        extra = sorted(set(chain) - ref_chain)
        missing = sorted(in_span - set(chain))
        has_cds = pd.notna(ref.cds_start)
        in_cds = (lambda i: has_cds and ref.cds_start <= i[0] and i[1] <= ref.cds_end)
        # intron numbers along the closest transcript, 5'->3'
        ref_order = sorted(ref_chain, reverse=(iso.strand == "-"))
        number = {intron: k + 1 for k, intron in enumerate(ref_order)}
        closest_name = ref.isoform_name if pd.notna(ref.isoform_name) else ref.ensembl_name


        differences, explained = [], set()
        for junction in extra:
            carriers = sorted({reference_by_id.loc[(iso.gene, t), "isoform_name"]
                               if pd.notna(reference_by_id.loc[(iso.gene, t), "isoform_name"])
                               else reference_by_id.loc[(iso.gene, t), "ensembl_name"]
                               for t, c in gene_refs.items() if junction in c})
            where = "in CDS" if in_cds(junction) else "outside CDS"
            source = f"as in {', '.join(carriers)}" if carriers else "novel junction"
            replaced = sorted(number[i] for i in missing if junction[0] <= i[0] and i[1] <= junction[1])
            skipped = [e for e in reference_exons[(iso.gene, closest)]
                       if junction[0] < e[0] and e[1] < junction[1]]
            # 5' boundary of the change, in transcript orientation
            five_prime = junction[0] if iso.strand == "+" else junction[1]
            at_codon = f" at codon {codon_at(iso.gene, closest, five_prime, iso.strand)}" if where == "in CDS" else ""
            touched = sorted(number[i] for i in ref_chain
                             if i[0] <= junction[1] and i[1] >= junction[0])
            if replaced and skipped:
                skipped_nt = sum(e[1] - e[0] + 1 for e in skipped)
                frame = "in frame" if skipped_nt % 3 == 0 else "frameshift"
                differences.append(f"exon skip {where}{at_codon}, introns {replaced[0]}-{replaced[-1]}, "
                                   f"{skipped_nt} nt, {frame} ({source})")
            elif touched:
                differences.append(f"alternative splice site {where}{at_codon}, intron "
                                   f"{'-'.join(map(str, touched))} ({source})")
            else:
                differences.append(f"extra intron {where}{at_codon} ({source})")
            explained.update(i for i in missing if i[0] <= junction[1] and i[1] >= junction[0])
        for intron in sorted(set(missing) - explained, key=number.get):
            covered = ((own_exons.start < intron[0]) & (own_exons.end > intron[1])).any()
            where = "in CDS" if in_cds(intron) else "outside CDS"
            event = f"{'retained' if covered else 'lost'} intron {number[intron]}"
            label = LITERATURE_EVENTS.get((closest_name, event))
            five_prime = intron[0] if iso.strand == "+" else intron[1]
            at_codon = f" at codon {codon_at(iso.gene, closest, five_prime, iso.strand)}" if where == "in CDS" else ""
            differences.append(f"{event} {where}{at_codon}" + (f" ({label})" if label else ""))
        covers_cds = has_cds and iso.start <= ref.cds_start and iso.end >= ref.cds_end
        same_cds = covers_cds and not any("in CDS" in d for d in differences)
        name = (f"{closest_name} (same CDS; differs outside CDS)" if same_cds
                else f"novel, closest {closest_name}")
        subcategory = subcategory + "; " + "; ".join(differences)
    class_rows.append({
        "species": iso.species, "gene": iso.gene, "isoform_label": iso.isoform_label,
        "total_reads": iso.total_reads, "sqanti_category": category,
        "sqanti_subcategory": subcategory,
        "matched_transcripts": ";".join(f"{t} ({reference_by_id.loc[(iso.gene, t), 'ensembl_name']})"
                                        for t in matched),
        "closest_transcript": f"{closest} ({reference_by_id.loc[(iso.gene, closest), 'ensembl_name']})",
        "isoform_name": name})
classes = pd.DataFrame(class_rows)
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 90)
print(classes[["species", "gene", "isoform_label", "total_reads", "sqanti_category",
               "sqanti_subcategory", "isoform_name"]].to_string(index=False))

# ===========================================================================
# 4. write outputs, frozen script copy and provenance
#
# WHAT: writes the two tables; prints each file and its rows.
# ===========================================================================
# reference exons on the study assembly, numbered 5'->3' (used by step 05 figures)
exon_rows = []
for (gene, transcript_id), exon_pairs in reference_exons.items():
    strand = reference_by_id.loc[(gene, transcript_id), "strand"]
    ordered = sorted(exon_pairs, reverse=(strand == "-"))
    exon_rows += [{"gene": gene, "ensembl_transcript": transcript_id, "exon_number": k + 1,
                   "start": s, "end": e} for k, (s, e) in enumerate(ordered)]
reference_exon_table = pd.DataFrame(exon_rows)
classes.to_csv(OUT_DIR / "03_isoform_classes.tsv", sep="\t", index=False)
references.to_csv(OUT_DIR / "03_reference_transcripts.tsv", sep="\t", index=False)
reference_exon_table.to_csv(OUT_DIR / "03_reference_exons.tsv", sep="\t", index=False)
this_script = Path(__file__).resolve()
shutil.copy2(this_script, OUT_DIR / this_script.name)
provenance_lines = [
    "step: 03_annotate_isoform_classes",
    f"run_at: {datetime.now().isoformat(timespec='seconds')}",
    f"script: {this_script}  sha256={sha256_of(this_script)}",
    f"python: {sys.version.split()[0]}  pandas: {pd.__version__}",
    *[f"input: {p}  sha256={sha256_of(p)}" for p in
      [STEP01_DIR / "01_ogt_oga_transcripts.tsv", STEP01_DIR / "01_ogt_oga_exons.tsv"]],
    f"reference: {UNIPROT_DIR / 'PROVENANCE.txt'}",
    f"reference: {ENSEMBL_DIR / 'PROVENANCE.txt'}",
]
(OUT_DIR / "03_provenance.txt").write_text("\n".join(provenance_lines) + "\n")
for name, table in [("03_isoform_classes.tsv", classes), ("03_reference_transcripts.tsv", references),
                    ("03_reference_exons.tsv", reference_exon_table)]:
    print(f"wrote {name}: {len(table)} rows")
