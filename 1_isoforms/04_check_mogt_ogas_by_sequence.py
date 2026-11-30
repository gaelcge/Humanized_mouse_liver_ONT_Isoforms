"""
Step 04 - Sequence check: can the OGT retained-intron isoforms encode mOGT,
and do the OGA exon-skip isoforms encode OGA-S?

RULES: house-analysis-rules 2026-11-25

WHY THIS WAY
    Step 03 found two positional coincidences that structure alone cannot
    settle. mOGT (UniProt O15294-2) replaces ncOGT residues 1-176 with a unique
    50-aa N-terminus, and OGT intron 4 is retained at codon 178. OGA-S (UniProt
    O60502-3) leaves OGA-L at residue 663 with 15 new residues, and the
    frameshifting OGA exon skip starts at codon 662. Translating the isoform
    sequences in the ncOGT / OGA-L reading frame answers both.
    The genome sequence and frame handling are proven first: the Ensembl CDS of
    ncOGT and OGA-L, translated, must equal the UniProt sequences exactly.

REQUIRES
    0_reference/01, step 01 (isoforms, exons), step 03 (events, reference CDS coordinates)

INPUTS
    <STEP01_DIR>/01_ogt_oga_transcripts.tsv, 01_ogt_oga_exons.tsv
    <STEP03_DIR>/03_isoform_classes.tsv, 03_reference_transcripts.tsv
    <ENSEMBL_DIR>/ensembl_transcripts.tsv, ensembl_exons.tsv, region_<gene>_*.fa   (0_reference/01)
    <UNIPROT_DIR>/uniprot_canonical.fasta, uniprot_alternative_sequences.tsv       (0_reference/01)

OUTPUTS (in <OUT_DIR>)
    04_sequence_checks.tsv               one row per tested isoform
    04_check_mogt_ogas_by_sequence.py    frozen copy
    04_provenance.txt

USAGE
    python 04_check_mogt_ogas_by_sequence.py   (every parameter is set in section 0)
"""

# ===========================================================================
# 0. parameters
#
# WHAT: paths, the four genes with their canonical Ensembl transcript and
#       UniProt accession, and the peptide windows used to fix the frame.
# WHY:  the frame of a (possibly 5'-truncated) isoform is fixed by finding a
#       stretch of the canonical protein in its 3-frame translation: 20 aa
#       occur once by chance with probability ~1e-26 per position.
# ===========================================================================
import hashlib
import shutil
import sys
from datetime import datetime
from pathlib import Path

import warnings

import Bio
import pandas as pd
from Bio import BiopythonWarning
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Seq import Seq

# a partial codon means a frame error somewhere: stop instead of warning
warnings.simplefilter("error", BiopythonWarning)

PROJECT_ROOT = ""   # absolute path of the project folder that holds GSE224278/; no default
assert PROJECT_ROOT, "set PROJECT_ROOT in section 0"
PROJECT_ROOT = Path(PROJECT_ROOT)

REFERENCE_DIR = ""   # absolute path of the shared reference folder (0_reference/01 output); no default
assert REFERENCE_DIR, "set REFERENCE_DIR in section 0"
REFERENCE_DIR = Path(REFERENCE_DIR)
ENSEMBL_DIR = REFERENCE_DIR / "ensembl_release116"
UNIPROT_DIR = REFERENCE_DIR / "uniprot_2026_04"
STEP01_DIR = PROJECT_ROOT / "1_isoforms" / "01_extract_ogt_oga"
STEP03_DIR = PROJECT_ROOT / "1_isoforms" / "03_annotate_isoform_classes"
OUT_DIR = PROJECT_ROOT / "1_isoforms" / "04_check_mogt_ogas_by_sequence"

GENES = {   # gene -> (species for Ensembl REST, gene id, canonical transcript, UniProt accession)
    "OGT": ("human", "ENSG00000147162", "ENST00000373719", "O15294"),
    "Ogt": ("mouse", "ENSMUSG00000034160", "ENSMUST00000044475", "Q8CGY8"),
    "OGA": ("human", "ENSG00000198408", "ENST00000361464", "O60502"),
    "Oga": ("mouse", "ENSMUSG00000025220", "ENSMUST00000026243", "Q9EQQ9"),
}
MOGT_ISOFORM, MOGT_REPLACED_UP_TO = "O15294-2", 176       # mOGT: residues 1-176 replaced
OGAS_ISOFORM, OGAS_DIVERGES_AT = "O60502-3", 663          # OGA-S: new residues from 663
OGAS_TRANSCRIPT = "ENST00000370094"                       # UniProt link for OGA-S
FRAME_WINDOW_AA = 20                                      # canonical peptide used to fix the frame

for path in [STEP01_DIR / "01_ogt_oga_transcripts.tsv", STEP01_DIR / "01_ogt_oga_exons.tsv",
             STEP03_DIR / "03_isoform_classes.tsv", STEP03_DIR / "03_reference_transcripts.tsv"]:
    assert path.is_file(), f"input missing: {path}"
OUT_DIR.mkdir(parents=True, exist_ok=True)
for path in [ENSEMBL_DIR / "ensembl_transcripts.tsv", ENSEMBL_DIR / "ensembl_exons.tsv",
             UNIPROT_DIR / "uniprot_canonical.fasta", UNIPROT_DIR / "uniprot_alternative_sequences.tsv"]:
    assert path.is_file(), f"run 0_reference/01 first: {path}"
print(f"OUT_DIR = {OUT_DIR.resolve()}  biopython {Bio.__version__}")


def sha256_of(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ===========================================================================
# 1. load tables, UniProt sequences and Ensembl transcripts
#
# WHAT: reads step 01/03 tables and the shared UniProt and Ensembl tables;
#       builds the mOGT and OGA-S protein sequences from UniProt's
#       "Alternative sequence" entries. Prints their lengths and the assembly
#       offset per gene (study coordinate minus Ensembl coordinate).
# ===========================================================================
isoforms = pd.read_csv(STEP01_DIR / "01_ogt_oga_transcripts.tsv", sep="\t")
exons = pd.read_csv(STEP01_DIR / "01_ogt_oga_exons.tsv", sep="\t")
classes = pd.read_csv(STEP03_DIR / "03_isoform_classes.tsv", sep="\t")
references = pd.read_csv(STEP03_DIR / "03_reference_transcripts.tsv", sep="\t")

ensembl_transcripts = pd.read_csv(ENSEMBL_DIR / "ensembl_transcripts.tsv", sep="\t")
ensembl_exons = pd.read_csv(ENSEMBL_DIR / "ensembl_exons.tsv", sep="\t")
alternative_sequences = pd.read_csv(UNIPROT_DIR / "uniprot_alternative_sequences.tsv", sep="\t",
                                    keep_default_na=False)
# canonical UniProt sequences: header ">accession|gene|canonical", sequence on the next line
fasta_lines = (UNIPROT_DIR / "uniprot_canonical.fasta").read_text().splitlines()
uniprot_sequence = {fasta_lines[k][1:].split("|")[0]: fasta_lines[k + 1] for k in range(0, len(fasta_lines), 2)}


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


canonical_protein, lookups, offsets = {}, {}, {}
for gene, (species, gene_id, canonical, accession) in GENES.items():
    canonical_protein[gene] = uniprot_sequence[accession]
    lookups[gene] = lookup_from_tables(gene_id)
    # step 03 shifted CDS coordinates to the study assembly; recover that shift
    shifts = set()
    for t in lookups[gene]["Transcript"]:
        row = references[(references.gene == gene) & (references.ensembl_transcript == t["id"])]
        if t.get("Translation") and len(row):
            shifts.add(int(row.cds_start.iloc[0]) - t["Translation"]["start"])
    assert len(shifts) == 1, (gene, shifts)
    offsets[gene] = shifts.pop()
    variants = alternative_sequences[alternative_sequences.accession == accession]
    if gene == "OGT":
        var = variants[variants.end == MOGT_REPLACED_UP_TO]
        assert len(var) == 1, var
        mogt_unique = var.alternative.iloc[0].split("|")[0]
        mogt_protein = mogt_unique + canonical_protein[gene][MOGT_REPLACED_UP_TO:]
    if gene == "OGA":
        var = variants[variants.start == OGAS_DIVERGES_AT]
        assert len(var) == 1, var
        ogas_tail = var.alternative.iloc[0].split("|")[0]
        ogas_protein = canonical_protein[gene][:OGAS_DIVERGES_AT - 1] + ogas_tail
print(f"mOGT: {len(mogt_protein)} aa, unique N-terminus {len(mogt_unique)} aa: {mogt_unique}")
print(f"OGA-S: {len(ogas_protein)} aa, new C-terminus {len(ogas_tail)} aa: {ogas_tail}")
print("assembly offsets (study - Ensembl):", offsets)

# ===========================================================================
# 2. genome sequence per locus (shared reference folder)
#
# WHAT: one region FASTA per gene (0_reference/01: Ensembl gene +/- 5 kb,
#       + strand). Asserts the region's assembly and that it covers every
#       FLAIR isoform of the gene. Prints the region and its length.
# REF:  Ensembl REST sequence/region (Yates et al. 2015, doi:10.1093/bioinformatics/btu613)
# ===========================================================================
region = {}
for gene, (species, gene_id, canonical, accession) in GENES.items():
    lookup, offset = lookups[gene], offsets[gene]
    fasta_files = sorted(ENSEMBL_DIR.glob(f"region_{gene}_{lookup['assembly_name']}_*.fa"))
    assert len(fasta_files) == 1, (gene, fasta_files)
    lines = fasta_files[0].read_text().splitlines()
    # header: >chromosome:<assembly>:<chr>:<start>:<end>:1
    _, assembly, chrom, start, end, strand = lines[0][1:].split(":")
    start, end = int(start), int(end)
    assert (assembly, chrom, strand) == (lookup["assembly_name"], lookup["seq_region_name"], "1"), lines[0]
    flair = isoforms[isoforms.gene == gene]
    assert start <= int(flair.start.min()) - offset and int(flair.end.max()) - offset <= end, \
        f"{gene}: region does not cover the FLAIR isoforms"
    sequence = "".join(lines[1:]).upper()
    assert len(sequence) == end - start + 1, (gene, len(sequence), end - start + 1)
    region[gene] = (start, sequence)
    print(f"  {gene}: {lines[0]}  {len(sequence):,} nt")


def spliced(gene, exon_pairs, strand):
    """Transcript sequence (5'->3') from exons given in Ensembl coordinates."""
    start, sequence = region[gene]
    joined = "".join(sequence[s - start:e - start + 1] for s, e in sorted(exon_pairs))
    return joined if strand == "+" else str(Seq(joined).reverse_complement())


def ensembl_exons(gene, transcript_id):
    t = next(t for t in lookups[gene]["Transcript"] if t["id"] == transcript_id)
    return [(e["start"], e["end"]) for e in t["Exon"]], t


# ===========================================================================
# 3. validation: Ensembl CDS translated must equal UniProt
#
# WHAT: translates the CDS of each canonical transcript (and of OGA-203, the
#       transcript UniProt links to OGA-S) and compares with UniProt. Asserts
#       identity for the four canonical proteins; prints the OGA-203 result.
# ===========================================================================
def translated_cds(gene, transcript_id):
    exon_pairs, t = ensembl_exons(gene, transcript_id)
    cds_start, cds_end = t["Translation"]["start"], t["Translation"]["end"]
    cds_pairs = [(max(s, cds_start), min(e, cds_end)) for s, e in exon_pairs
                 if e >= cds_start and s <= cds_end]
    return str(Seq(spliced(gene, cds_pairs, "+" if t["strand"] == 1 else "-")).translate(to_stop=True))


for gene, (species, gene_id, canonical, accession) in GENES.items():
    protein = translated_cds(gene, canonical)
    print(f"  {gene} {canonical}: translated {len(protein)} aa, UniProt {len(canonical_protein[gene])} aa, "
          f"identical={protein == canonical_protein[gene]}")
    assert protein == canonical_protein[gene], f"{gene}: CDS translation differs from UniProt"
ogas_from_ensembl = translated_cds("OGA", OGAS_TRANSCRIPT)
print(f"  OGA {OGAS_TRANSCRIPT} (UniProt OGA-S link): {len(ogas_from_ensembl)} aa, "
      f"identical to UniProt OGA-S = {ogas_from_ensembl == ogas_protein}")

# ===========================================================================
# 4. translate each tested isoform in the canonical reading frame
#
# WHAT: tested isoforms are those step 03 marked with OGT-RI (mOGT test) or an
#       OGA exon skip at codon 662 (OGA-S test). For each: transcript
#       sequence; frame fixed by a canonical 20-aa window just before the
#       event; then
#         mOGT test - walk upstream in that frame to the first stop, take the
#           first Met after it as a candidate start, and align the N-terminal
#           extension to the mOGT unique 50 aa; also report whether the ORF
#           from ncOGT Met1 is interrupted by a stop inside intron 4.
#         OGA-S test - translate downstream from the window to the first stop
#           and align the new C-terminus with the OGA-S 15 aa.
#       Prints one result line per isoform.
# WHY:  BLOSUM62 global alignment gives percent identity even when the mouse
#       sequence differs from the human reference.
# REF:  Henikoff and Henikoff 1992, doi:10.1073/pnas.89.22.10915 (BLOSUM62);
#       Nagy and Maquat 1998, doi:10.1016/S0968-0004(98)01208-0 (50-nt NMD rule)
# ===========================================================================
aligner = PairwiseAligner()
aligner.mode = "global"
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score, aligner.extend_gap_score = -10, -0.5


def identity(query, target):
    """Identical residues / length of target, from a global alignment."""
    if not query:
        return 0, len(target)
    alignment = aligner.align(query, target)[0]
    return alignment.counts().identities, len(target)


def peptide_hits(transcript, peptide):
    """Nucleotide offsets in transcript where peptide is encoded, any of 3 frames."""
    hits = []
    for frame in range(3):
        protein = str(Seq(transcript[frame:len(transcript) - (len(transcript) - frame) % 3]).translate())
        k = protein.find(peptide)
        while k >= 0:
            hits.append(frame + 3 * k)
            k = protein.find(peptide, k + 1)
    return hits


def find_frame(transcript, peptide):
    hits = peptide_hits(transcript, peptide)
    assert len(hits) == 1, f"frame window found {len(hits)} times"
    return hits[0]


def nmd_candidate(exon_lengths_5to3, stop_start_nt):
    """50-nt rule: a stop codon more than 50 nt upstream of the last exon-exon
    junction marks the transcript as an NMD candidate."""
    last_junction_nt = sum(exon_lengths_5to3[:-1])
    return stop_start_nt < last_junction_nt - 50


check_rows = []
for _, cls in classes.iterrows():
    is_mogt_test = "OGT-RI" in str(cls.sqanti_subcategory)
    is_ogas_test = cls.gene in ("OGA", "Oga") and "exon skip in CDS at codon 662" in str(cls.sqanti_subcategory)
    if not (is_mogt_test or is_ogas_test):
        continue
    iso = isoforms[(isoforms.species == cls.species) & (isoforms.isoform_label == cls.isoform_label)].iloc[0]
    offset = offsets[cls.gene]
    iso_exons = [(s - offset, e - offset) for s, e in
                 exons.loc[exons.tpm_row_id == iso.tpm_row_id, ["start", "end"]].itertuples(index=False)]
    transcript = spliced(cls.gene, iso_exons, iso.strand)
    exon_lengths_5to3 = [e - s + 1 for s, e in sorted(iso_exons, reverse=(iso.strand == "-"))]
    canonical = canonical_protein[cls.gene]
    row = {"species": cls.species, "gene": cls.gene, "isoform_label": cls.isoform_label,
           "total_reads": cls.total_reads}

    if is_mogt_test:
        # window = ncOGT residues 177-196, the first residues shared with mOGT
        window = canonical[MOGT_REPLACED_UP_TO:MOGT_REPLACED_UP_TO + FRAME_WINDOW_AA]
        p = find_frame(transcript, window)
        k = p - 3
        while k >= 0 and str(Seq(transcript[k:k + 3]).translate()) != "*":
            k -= 3
        upstream = str(Seq(transcript[k + 3:p]).translate())      # in frame, after the last stop
        # the 5' end can cut the stretch mid-codon; k + 3 >= 0 keeps whole codons
        first_met = upstream.find("M")
        extension = upstream[first_met:] if first_met >= 0 else ""
        ident, n = identity(extension, mogt_unique)
        # the whole in-frame stretch, Met or not: homology without a start codon
        stretch_ident, _ = identity(upstream[-len(mogt_unique):], mogt_unique)
        # does the ncOGT ORF from Met1 reach residue 177, or stop in the intron?
        met1_hits = peptide_hits(transcript, canonical[:FRAME_WINDOW_AA])
        assert len(met1_hits) <= 1, met1_hits
        met1 = met1_hits[0] if met1_hits else None
        if met1 is None:
            met1_result = "ncOGT start not in this isoform (5' incomplete)"
        else:
            # translate the Met1 frame on its own: residue 177 may sit in another frame
            usable = len(transcript) - (len(transcript) - met1) % 3
            orf = str(Seq(transcript[met1:usable]).translate(to_stop=True))
            met1_stop_nt = met1 + 3 * len(orf)
            same_frame = (p - met1) % 3 == 0
            met1_result = (f"stops after {len(orf)} codons, "
                           f"{'before' if met1_stop_nt < p else 'after'} residue 177 position; "
                           f"residue 177 {'in' if same_frame else 'out of'} the Met1 frame; "
                           f"NMD candidate {nmd_candidate(exon_lengths_5to3, met1_stop_nt)}")
        downstream = str(Seq(transcript[p:len(transcript) - (len(transcript) - p) % 3]).translate(to_stop=True))
        mogt_stop_nt = p + 3 * len(downstream)
        row.update({"test": "mOGT",
                    "upstream_in_frame_stop": k >= 0,
                    "in_frame_stretch_before_177_aa": len(upstream),
                    "stretch_bounded_by": "in-frame stop" if k >= 0 else "transcript 5' end",
                    "stretch_last50_identity_to_mOGT_unique": f"{stretch_ident}/{len(mogt_unique)}",
                    "candidate_extension_aa": len(extension),
                    "candidate_extension": extension,
                    "identity_to_mOGT_unique": f"{ident}/{n}",
                    "ncOGT_Met1_orf": met1_result,
                    "downstream_reaches_canonical_end": downstream == canonical[MOGT_REPLACED_UP_TO:],
                    "predicted_protein_aa": len(extension) + len(downstream) if extension else None,
                    "mOGT_orf_nmd_candidate": nmd_candidate(exon_lengths_5to3, mogt_stop_nt) if extension else None})
        print(f"  mOGT  {cls.species} {cls.isoform_label}: in-frame stretch before residue 177 "
              f"{len(upstream)} aa ({upstream}), bounded by {'in-frame stop' if k >= 0 else 'transcript 5 end'}, "
              f"last 50 aa identity {stretch_ident}/{len(mogt_unique)} to mOGT unique; "
              f"extension {len(extension)} aa, identity "
              f"{ident}/{n} to mOGT unique; ncOGT Met1 ORF {met1_result}; "
              f"downstream = ncOGT 177-end: {row['downstream_reaches_canonical_end']}")

    if is_ogas_test:
        # window = OGA-L residues 642-661; codon 662 spans the junction the skip changes,
        # so the compared tail starts at residue 662 (OGA-S: residue 662 + 15 new residues)
        last_shared = OGAS_DIVERGES_AT - 2
        window = canonical[last_shared - FRAME_WINDOW_AA:last_shared]
        p = find_frame(transcript, window) + 3 * FRAME_WINDOW_AA
        tail = str(Seq(transcript[p:len(transcript) - (len(transcript) - p) % 3]).translate(to_stop=True))
        ogas_target = canonical[last_shared] + ogas_tail
        ident, n = identity(tail, ogas_target)
        # the protein is what the OGA-L Met1 frame makes: a retained intron upstream
        # of the window (b6613286, intron 8) may stop it long before residue 662
        met1_hits = peptide_hits(transcript, canonical[:FRAME_WINDOW_AA])
        assert len(met1_hits) <= 1, met1_hits
        if met1_hits:
            met1 = met1_hits[0]
            usable = len(transcript) - (len(transcript) - met1) % 3
            met1_orf = str(Seq(transcript[met1:usable]).translate(to_stop=True))
            reaches_window = met1_orf.find(window) >= 0
            protein_aa = len(met1_orf)
            stop_nt = met1 + 3 * len(met1_orf)
        else:
            reaches_window, protein_aa = None, None             # 5' incomplete: start not in the read
            stop_nt = p + 3 * len(tail)
        row.update({"test": "OGA-S", "c_terminus_from_662_aa": len(tail), "c_terminus_from_662": tail,
                    "met1_orf_reaches_661": reaches_window,
                    "nmd_candidate": nmd_candidate(exon_lengths_5to3, stop_nt),
                    "identity_to_OGA-S_662_677": f"{ident}/{n}",
                    "predicted_protein_aa": protein_aa})
        print(f"  OGA-S {cls.species} {cls.isoform_label}: C-terminus from 662 = {tail} ({len(tail)} aa); "
              f"identity {ident}/{n} to OGA-S 662-677 ({ogas_target}); Met1 ORF reaches 661: "
              f"{reaches_window}; protein from Met1 {row['predicted_protein_aa']} aa; "
              f"NMD candidate {row['nmd_candidate']}")
    check_rows.append(row)
checks = pd.DataFrame(check_rows)

# ===========================================================================
# 5. write outputs, frozen script copy and provenance
#
# WHAT: writes the check table; prints its rows.
# ===========================================================================
checks.to_csv(OUT_DIR / "04_sequence_checks.tsv", sep="\t", index=False)
this_script = Path(__file__).resolve()
shutil.copy2(this_script, OUT_DIR / this_script.name)
provenance_lines = [
    "step: 04_check_mogt_ogas_by_sequence",
    f"run_at: {datetime.now().isoformat(timespec='seconds')}",
    f"script: {this_script}  sha256={sha256_of(this_script)}",
    f"python: {sys.version.split()[0]}  pandas: {pd.__version__}  biopython: {Bio.__version__}",
    *[f"input: {p}  sha256={sha256_of(p)}" for p in
      [STEP01_DIR / "01_ogt_oga_transcripts.tsv", STEP01_DIR / "01_ogt_oga_exons.tsv",
       STEP03_DIR / "03_isoform_classes.tsv", STEP03_DIR / "03_reference_transcripts.tsv"]],
    f"reference: {ENSEMBL_DIR / 'PROVENANCE.txt'}",
    f"reference: {UNIPROT_DIR / 'PROVENANCE.txt'}",
]
(OUT_DIR / "04_provenance.txt").write_text("\n".join(provenance_lines) + "\n")
print(f"wrote 04_sequence_checks.tsv: {len(checks)} rows")
