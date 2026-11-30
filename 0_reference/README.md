# 0_reference: shared reference tables

Writes the Ensembl and UniProt records the analysis reads, as TSV and FASTA,
into one shared reference folder (`REFERENCE_DIR`, set in section 0) that any
project can reuse. Raw REST responses are kept in `REFERENCE_DIR/raw_rest_responses/`
and downloaded only if absent, so a re-run reproduces the same tables; each
source folder has a `PROVENANCE.txt` with URLs, release, date and sha256 of
every file.

| Step | Script | Consumes | Produces | Establishes |
|---|---|---|---|---|
| 01 | `01_fetch_ensembl_uniprot.py` | Ensembl REST (release 116), UniProt REST (release 2026_04) | `ensembl_release116/` (transcripts, exons, 4 region FASTAs), `uniprot_2026_04/` (isoforms, alternative sequences, Ensembl links, features, subcellular location per isoform, canonical FASTA) | the pinned reference copy used by `1_isoforms` steps 01, 03, 04, 06 |

## Step 01

    python 01_fetch_ensembl_uniprot.py

Runtime under a minute with network access (seconds when raw responses are cached).

- Yates et al. 2015, Bioinformatics, doi:10.1093/bioinformatics/btu613: Ensembl
  REST API (lookup/id, sequence/region, info/data).
- UniProt REST API, release 2026_04 (release paper not yet verified; to be added).
- Regions are each Ensembl gene +/- 5,000 nt so the study's isoform ends fall
  inside; `1_isoforms/04` asserts the coverage.
