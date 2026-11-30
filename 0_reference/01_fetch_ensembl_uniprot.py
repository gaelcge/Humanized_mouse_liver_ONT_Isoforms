"""
Reference step 01 - Ensembl and UniProt records for OGT and OGA (human, mouse),
as TSV and FASTA tables in a shared reference folder.

RULES: house-analysis-rules 2026-11-25

WHY THIS WAY
    Reference data is data, not output: fetched once, pinned, and reused by
    every analysis step and project. Raw REST responses (JSON) are kept in
    RAW_DIR and downloaded only if absent; the tables the analysis reads are
    written to REFERENCE_DIR as TSV and FASTA, each listed with its sha256 in
    a PROVENANCE.txt that records the source URL, date and release.
    Region sequences cover each Ensembl gene plus PAD_NT on both sides, so the
    study's isoforms (whose ends can extend past the annotation) fall inside.

REQUIRES
    nothing (first step of the reference layer)

OUTPUTS (in <REFERENCE_DIR>)
    ensembl_release<r>/ensembl_transcripts.tsv   one row per transcript (CDS bounds if coding)
    ensembl_release<r>/ensembl_exons.tsv         one row per exon
    ensembl_release<r>/region_<gene>_<assembly>_<chr>_<start>_<end>.fa
    ensembl_release<r>/PROVENANCE.txt
    uniprot_<release>/uniprot_isoforms.tsv       isoform ids and names
    uniprot_<release>/uniprot_alternative_sequences.tsv
    uniprot_<release>/uniprot_ensembl_links.tsv  Ensembl transcript -> UniProt isoform
    uniprot_<release>/uniprot_canonical.fasta    displayed (canonical) sequence per entry
    uniprot_<release>/uniprot_features.tsv       repeats, domains, regions, motifs, active sites
    uniprot_<release>/uniprot_subcellular_location.tsv  location per isoform (UniProt curated comment)
    uniprot_<release>/PROVENANCE.txt

USAGE
    python 01_fetch_ensembl_uniprot.py   (every parameter is set in section 0)
"""

# ===========================================================================
# 0. parameters
#
# WHAT: destination and raw-cache folders, genes, accessions, padding.
# ===========================================================================
import hashlib
import json
import sys
import urllib.request
from datetime import datetime
from pathlib import Path

import pandas as pd

REFERENCE_DIR = ""   # absolute path of the shared reference folder (0_reference/01 output); no default
assert REFERENCE_DIR, "set REFERENCE_DIR in section 0"
REFERENCE_DIR = Path(REFERENCE_DIR)
RAW_DIR = REFERENCE_DIR / "raw_rest_responses"   # raw JSON/FASTA as downloaded

GENES = {   # symbol -> (Ensembl species, gene id, UniProt accession)
    "OGT": ("human", "ENSG00000147162", "O15294"),
    "Ogt": ("mouse", "ENSMUSG00000034160", "Q8CGY8"),
    "OGA": ("human", "ENSG00000198408", "O60502"),
    "Oga": ("mouse", "ENSMUSG00000025220", "Q9EQQ9"),
}
ENSEMBL_REST = "https://rest.ensembl.org"
UNIPROT_REST = "https://rest.uniprot.org/uniprotkb"
PAD_NT = 5000

RAW_DIR.mkdir(parents=True, exist_ok=True)
print(f"REFERENCE_DIR = {REFERENCE_DIR.resolve()}\nRAW_DIR       = {RAW_DIR.resolve()}")


def sha256_of(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def fetch(url, destination, content_type):
    """Download url to destination unless already there. Returns the UniProt
    release header when one is sent, True for another download, False if cached."""
    if destination.is_file():
        return False
    request = urllib.request.Request(url, headers={"Content-Type": content_type})
    with urllib.request.urlopen(request, timeout=120) as response:
        destination.write_bytes(response.read())
        return response.headers.get("X-UniProt-Release") or True


# ===========================================================================
# 1. raw responses (downloaded only if absent)
#
# WHAT: Ensembl release, one Ensembl lookup and one UniProt record per gene.
#       Prints the releases.
# REF:  Ensembl REST (Yates et al. 2015, doi:10.1093/bioinformatics/btu613)
# ===========================================================================
release_json = RAW_DIR / "ensembl_info_data.json"
fetch(f"{ENSEMBL_REST}/info/data", release_json, "application/json")
ensembl_release = json.loads(release_json.read_text())["releases"][0]
uniprot_release = None
for symbol, (species, gene_id, accession) in GENES.items():
    fetch(f"{ENSEMBL_REST}/lookup/id/{gene_id}?expand=1", RAW_DIR / f"{gene_id}.json", "application/json")
    downloaded = fetch(f"{UNIPROT_REST}/{accession}.json", RAW_DIR / f"{accession}.json", "application/json")
    if isinstance(downloaded, str):
        uniprot_release = downloaded
# a UniProt record carries no release string; it comes from the download header, logged once
uniprot_log = RAW_DIR / "uniprot_release.txt"
if uniprot_release:
    uniprot_log.write_text(uniprot_release + "\n")
assert uniprot_log.is_file(), f"UniProt release unknown: write it to {uniprot_log}"
uniprot_release = uniprot_log.read_text().strip()
print(f"Ensembl release {ensembl_release}; UniProt release {uniprot_release}")

ensembl_dir = REFERENCE_DIR / f"ensembl_release{ensembl_release}"
uniprot_dir = REFERENCE_DIR / f"uniprot_{uniprot_release}"
ensembl_dir.mkdir(parents=True, exist_ok=True)
uniprot_dir.mkdir(parents=True, exist_ok=True)

# ===========================================================================
# 2. Ensembl tables and region sequences
#
# WHAT: transcripts and exons from the lookups (native assembly: GRCh38,
#       GRCm39); one region FASTA per gene (gene +/- PAD_NT, + strand).
#       Prints rows and region lengths.
# ===========================================================================
transcript_rows, exon_rows = [], []
for symbol, (species, gene_id, accession) in GENES.items():
    lookup = json.loads((RAW_DIR / f"{gene_id}.json").read_text())
    assert lookup["display_name"] == symbol, (gene_id, lookup["display_name"])
    for t in lookup["Transcript"]:
        translation = t.get("Translation")
        transcript_rows.append({
            "gene": symbol, "gene_id": gene_id, "gene_version": lookup["version"],
            "assembly": lookup["assembly_name"], "seq_region": lookup["seq_region_name"],
            "gene_start": lookup["start"], "gene_end": lookup["end"],
            "transcript_id": t["id"], "transcript_version": t["version"],
            "transcript_name": t["display_name"], "biotype": t["biotype"],
            "is_canonical": bool(t.get("is_canonical")), "strand": "+" if t["strand"] == 1 else "-",
            "start": t["start"], "end": t["end"],
            "cds_start": translation["start"] if translation else None,
            "cds_end": translation["end"] if translation else None})
        exon_rows += [{"gene": symbol, "transcript_id": t["id"], "exon_id": e["id"],
                       "start": e["start"], "end": e["end"]} for e in t["Exon"]]
    start, end, chrom = lookup["start"] - PAD_NT, lookup["end"] + PAD_NT, lookup["seq_region_name"]
    fasta = ensembl_dir / f"region_{symbol}_{lookup['assembly_name']}_{chrom}_{start}_{end}.fa"
    raw_fasta = RAW_DIR / fasta.name
    fetch(f"{ENSEMBL_REST}/sequence/region/{species}/{chrom}:{start}..{end}:1", raw_fasta, "text/x-fasta")
    lines = raw_fasta.read_text().splitlines()
    sequence = "".join(lines[1:]).upper()
    assert len(sequence) == end - start + 1, (symbol, len(sequence))
    # rewrapped at 60 nt so the shared copy is a conventional FASTA
    fasta.write_text(lines[0] + "\n" + "\n".join(sequence[k:k + 60] for k in range(0, len(sequence), 60)) + "\n")
    print(f"  {symbol}: {len(lookup['Transcript'])} transcripts; region {lines[0]} {len(sequence):,} nt")
transcripts = pd.DataFrame(transcript_rows)
transcripts["cds_start"] = transcripts.cds_start.astype("Int64")
transcripts["cds_end"] = transcripts.cds_end.astype("Int64")
exons_table = pd.DataFrame(exon_rows)
transcripts.to_csv(ensembl_dir / "ensembl_transcripts.tsv", sep="\t", index=False)
exons_table.to_csv(ensembl_dir / "ensembl_exons.tsv", sep="\t", index=False)
print(f"  ensembl_transcripts.tsv {len(transcripts)} rows; ensembl_exons.tsv {len(exons_table)} rows")

# ===========================================================================
# 3. UniProt tables
#
# WHAT: isoform ids and names, alternative-sequence features, Ensembl links,
#       domain features, subcellular location per isoform, canonical
#       sequences. Prints rows per table.
# REF:  UniProt release in PROVENANCE (release paper to be added)
# ===========================================================================
isoform_rows, varseq_rows, link_rows, fasta_lines, feature_rows, location_rows = [], [], [], [], [], []
FEATURE_TYPES = ["Repeat", "Domain", "Region", "Motif", "Active site", "Transit peptide"]
for symbol, (species, gene_id, accession) in GENES.items():
    record = json.loads((RAW_DIR / f"{accession}.json").read_text())
    for comment in record["comments"]:
        if comment["commentType"] == "ALTERNATIVE PRODUCTS":
            for iso in comment["isoforms"]:
                names = [iso["name"]["value"]] + [s["value"] for s in iso.get("synonyms", [])]
                isoform_rows += [{"gene": symbol, "accession": accession, "isoform_id": i,
                                  "names": "|".join(names), "sequence_status": iso["isoformSequenceStatus"]}
                                 for i in iso["isoformIds"]]
        # "molecule" names the isoform ("Isoform 2"); absent = the entry as a whole
        if comment["commentType"] == "SUBCELLULAR LOCATION":
            location_rows += [{"gene": symbol, "accession": accession,
                               "molecule": comment.get("molecule", "entry"),
                               "location": loc["location"]["value"],
                               "topology": loc.get("topology", {}).get("value", "")}
                              for loc in comment.get("subcellularLocations", [])]
    for feature in record["features"]:
        if feature["type"] == "Alternative sequence":
            alt = feature.get("alternativeSequence") or {}
            varseq_rows.append({"gene": symbol, "accession": accession,
                                "start": feature["location"]["start"]["value"],
                                "end": feature["location"]["end"]["value"],
                                "description": feature.get("description", ""),
                                "original": alt.get("originalSequence", ""),
                                "alternative": "|".join(alt.get("alternativeSequences", []))})
        if feature["type"] in FEATURE_TYPES:
            feature_rows.append({"gene": symbol, "accession": accession, "type": feature["type"],
                                 "start": feature["location"]["start"]["value"],
                                 "end": feature["location"]["end"]["value"],
                                 "description": feature.get("description", "")})
    for xref in record["uniProtKBCrossReferences"]:
        if xref["database"] == "Ensembl":
            protein = {p["key"]: p["value"] for p in xref.get("properties", [])}.get("ProteinId")
            link_rows.append({"gene": symbol, "accession": accession, "ensembl_transcript": xref["id"],
                              "ensembl_protein": protein, "isoform_id": xref.get("isoformId")})
    fasta_lines += [f">{accession}|{symbol}|canonical", record["sequence"]["value"]]
tables = {"uniprot_isoforms.tsv": pd.DataFrame(isoform_rows),
          "uniprot_alternative_sequences.tsv": pd.DataFrame(varseq_rows),
          "uniprot_ensembl_links.tsv": pd.DataFrame(link_rows),
          "uniprot_features.tsv": pd.DataFrame(feature_rows),
          "uniprot_subcellular_location.tsv": pd.DataFrame(location_rows)}
for name, table in tables.items():
    table.to_csv(uniprot_dir / name, sep="\t", index=False)
    print(f"  {name} {len(table)} rows")
(uniprot_dir / "uniprot_canonical.fasta").write_text("\n".join(fasta_lines) + "\n")

# ===========================================================================
# 4. provenance
#
# WHAT: one PROVENANCE.txt per source: URLs, raw-response checksums, the
#       release, and the sha256 of every table written. Prints the folders.
# ===========================================================================
stamp = (f"written {datetime.now().isoformat(timespec='seconds')} by 0_reference/01_fetch_ensembl_uniprot.py "
         f"(python {sys.version.split()[0]}, pandas {pd.__version__})")
ensembl_lines = [f"Ensembl release {ensembl_release} ({ENSEMBL_REST}); GRCh38 for human, GRCm39 for mouse", stamp,
                 *[f"raw {p.name}  sha256={sha256_of(p)}  url={ENSEMBL_REST}/lookup/id/{p.stem}?expand=1"
                   for p in sorted(RAW_DIR.glob("ENS*.json"))],
                 *[f"raw {p.name}  sha256={sha256_of(p)}" for p in sorted(RAW_DIR.glob("region_*.fa"))],
                 *[f"file {p.name}  sha256={sha256_of(p)}" for p in sorted(ensembl_dir.glob("*"))
                   if p.name != "PROVENANCE.txt"]]
(ensembl_dir / "PROVENANCE.txt").write_text("\n".join(ensembl_lines) + "\n")
uniprot_lines = [f"UniProt release {uniprot_release} ({UNIPROT_REST})", stamp,
                 *[f"raw {a}.json  sha256={sha256_of(RAW_DIR / f'{a}.json')}  url={UNIPROT_REST}/{a}.json"
                   for _, _, a in GENES.values()],
                 *[f"file {p.name}  sha256={sha256_of(p)}" for p in sorted(uniprot_dir.glob("*"))
                   if p.name != "PROVENANCE.txt"]]
(uniprot_dir / "PROVENANCE.txt").write_text("\n".join(uniprot_lines) + "\n")
print(f"wrote {ensembl_dir.name}/ ({len(list(ensembl_dir.iterdir()))} files), "
      f"{uniprot_dir.name}/ ({len(list(uniprot_dir.iterdir()))} files)")
