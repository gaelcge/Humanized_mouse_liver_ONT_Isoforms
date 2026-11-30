# 1_isoforms: OGT and OGA isoforms in humanized mouse livers (GSE224278, donor 1)

Establishes which OGT and OGA isoforms are detected by Nanopore direct RNA
sequencing in human hepatocytes and in residual mouse liver cells, how many
reads support each, and how their splice structures differ from the annotated
isoforms.

| Step | Script | Consumes | Produces | Establishes |
|---|---|---|---|---|
| 01 | `01_extract_ogt_oga.py` | GEO TPM tables and isoform GTFs (human, mouse), Ensembl lookups | `01_*.tsv` | 16 isoforms (4 per species x gene); TPM is exact reads x 1e6 / reads per sample; no OGT/OGA reads hidden under unassigned loci (all overlapping transcripts antisense); human novel OGT isoform retains intron 4; OGA exon skip (introns 10-11) in both species; mouse Ogt-201 (canonical) absent |
| 02 | `02_plot_ogt_oga_isoforms.py` | step 01 tables | `02_ogt_oga_tpm_by_group.png`, `02_ogt_oga_exon_structures.png`, `02_median_tpm_by_group.tsv` | OGT isoforms are 3 to 17 reads in total over 24 livers (no group comparison possible); OGA canonical lowest in Fast in both species (descriptive, n = 4) |

## Data

GEO GSE224278, donor 1 (Jiang et al. 2024, J Hepatol,
doi:10.1016/j.jhep.2023.11.020). Humanized livers; direct RNA sequencing;
isoforms defined and quantified by the authors with FLAIR. Assemblies: hg38
(human), mm10 (mouse). Groups (n = 4 each): AL, Fast (24 h) for diet; DMSO,
fenofibrate, rosiglitazone, GW4064 after 6 h fast for agonists.

## Step 01

    python 01_extract_ogt_oga.py

Outputs: seven tables and a provenance file in `1_isoforms/01_extract_ogt_oga/`;
runtime about 1 min (two GTFs, 64 and 156 MB).

- Tang et al. 2020, Nat Commun, doi:10.1038/s41467-020-15171-6: FLAIR, the
  authors' isoform pipeline, whose naming (read-UUID novel isoforms, `chr:bin`
  unassigned loci, `-n` suffix for an annotated splice chain with other ends)
  this step parses.
- Garalde et al. 2018, Nat Methods, doi:10.1038/nmeth.4577: direct RNA reads
  run 3' to 5', so 5'-truncated molecules are expected; supports reading 5'
  offsets as possible truncation.
- Yates et al. 2015, Bioinformatics, doi:10.1093/bioinformatics/btu613:
  Ensembl REST API, source of transcript names (release 116, cached in
  `data/reference/ensembl_lookup/` with `PROVENANCE.txt`).
- Splice-event naming (retained intron, exon skipping, alternative splice site)
  is a descriptive comparison of exon coordinates: no precedent cited; rules
  are in the script, section 5.

## Step 02

    python 02_plot_ogt_oga_isoforms.py

Outputs: two figures and one table in `1_isoforms/02_plot_ogt_oga_isoforms/`;
runtime a few seconds.

- No statistical method is applied (METHODS_CHOICES #4).
- Okabe and Ito 2008, Color Universal Design (web): colour-blind-safe palette;
  website citation, carries no analytical weight.
