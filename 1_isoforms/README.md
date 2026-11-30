# 1_isoforms: OGT and OGA isoforms in humanized mouse livers (GSE224278, donor 1)

Establishes which OGT and OGA isoforms are detected by Nanopore direct RNA
sequencing in human hepatocytes and in residual mouse liver cells, how many
reads support each, and how their splice structures differ from the annotated
isoforms.

| Step | Script | Consumes | Produces | Establishes |
|---|---|---|---|---|
| 01 | `01_extract_ogt_oga.py` | GEO TPM tables and isoform GTFs (human, mouse), Ensembl lookups | `01_*.tsv` | 16 isoforms (4 per species x gene); TPM is exact reads x 1e6 / reads per sample; no OGT/OGA reads hidden under unassigned loci (all overlapping transcripts antisense); human novel OGT isoform retains intron 4; OGA exon skip (introns 10-11) in both species; mouse Ogt-201 (canonical) absent |
| 02 | `02_plot_ogt_oga_isoforms.py` | step 01 tables | `02_ogt_oga_tpm_by_group.png`, `02_ogt_oga_exon_structures.png`, `02_median_tpm_by_group.tsv` | OGT isoforms are 3 to 17 reads in total over 24 livers (no group comparison possible); OGA canonical lowest in Fast in both species (descriptive, n = 4) |
| 03 | `03_annotate_isoform_classes.py` | step 01 tables, Ensembl lookups, UniProt records | `03_isoform_classes.tsv`, `03_reference_transcripts.tsv`, `03_reference_exons.tsv` | SQANTI3 category and literature name per isoform; mouse full-length ncOGT present (novel a2329f4f, same CDS as Ogt-201); OGT-RI (retained intron 4, codon 178) in both species; OGA exon skip at codon 662 (86 nt, frameshift) in both species; mOGT and sOGT not nameable by structure |
| 04 | `04_check_mogt_ogas_by_sequence.py` | steps 01 and 03 tables, Ensembl region sequences, UniProt | `04_sequence_checks.tsv` | Ensembl CDS translations equal UniProt (ncOGT, OGA-L both species; OGA-203 = OGA-S); human OGT-RI isoform encodes mOGT exactly (50/50); mouse OGT-RI has a homologous stretch (26/50) but no in-frame ATG; OGA skip at codon 662 gives a 666-aa OGA (not OGA-S), NMD candidate, both species; mouse b6613286 stops in retained intron 8 (421 aa) |
| 05 | `05_plot_isoform_classes.py` | steps 01, 03, 04 tables | `05_isoform_names.tsv`, `05_ogt_oga_tpm_by_isoform_class.png/.pdf`, `05_ogt_oga_exon_structures_by_class.png/.pdf` | one name and predicted product per isoform, drawn on the step 02 figures; structure figure topped by the Ensembl canonical transcript with exons numbered 5'->3' (the numbering used in the labels) |
| 06 | `06_plot_protein_products.py` | steps 03-05 tables, UniProt features, isoforms and subcellular location | `06_protein_products.tsv`, `06_isoform_products.tsv`, `06_ogt_oga_protein_products.png/.pdf` | predicted proteins as literature-style domain diagrams; each row states its literature name (long / short / mitochondrial), length, TPR repeats or GH84 domain kept, active site, change vs the canonical protein and UniProt location, with a how-to-read key: mOGT keeps TPR 4 (part) to 13; the 666-aa OGA has the OGA-S shape with a different C-terminus; the in-frame 33-aa OGA skip cuts the GH84 domain |
| 07 | `07_plot_isoform_usage.py` | steps 01, 05 tables | `07_isoform_usage_per_liver.tsv`, `07_ogt_oga_isoform_usage.png` | isoform usage per liver and pooled per group, descriptive only; OGT has 0-5 reads per liver (23 of 24 human and 24 of 24 mouse livers below 5), so OGT usage is not interpretable per liver; OGA is mostly canonical in every group (pooled 87-100% human, 90-100% mouse) |
| 08 | `08_write_isoform_annotation.py` | steps 01, 03, 05, 06 tables, UniProt Ensembl links | `08_isoform_annotation.tsv/.md`, `08_annotation_columns.tsv` | one annotation row per isoform (16): structure, Ensembl match, predicted protein, literature name, UniProt isoform, domains kept, location, reads; joins only, nothing recomputed |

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
  Ensembl REST API, source of transcript names (release 116, read from the
  shared reference folder written by `0_reference/01_fetch_ensembl_uniprot.py`).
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

## Step 03

    python 03_annotate_isoform_classes.py

Outputs: two tables in `1_isoforms/03_annotate_isoform_classes/`; runtime a few seconds.

- Pardo-Palacios et al. 2024, Nat Methods, doi:10.1038/s41592-024-02229-2:
  SQANTI3 structural categories (FSM, ISM, NIC, NNC), applied here at two loci.
- UniProt release 2026_04, records O15294, Q8CGY8, O60502, Q9EQQ9 (tables in
  the shared reference folder, `uniprot_2026_04/`, with PROVENANCE.txt):
  isoform names and their Ensembl transcript links. Release paper not yet
  verified; to be added.
- Park et al. 2017, Cell Rep, doi:10.1016/j.celrep.2017.07.017: OGT retained
  fourth intron (OGT-RI).
- Codon positions are checked against UniProt in the script: the ncOGT d13-22
  and OGA d346-398 junctions fall at codons 13 and 346.

## Step 04

    python 04_check_mogt_ogas_by_sequence.py

Outputs: one table in `1_isoforms/04_check_mogt_ogas_by_sequence/`; region
sequences read from the shared reference folder (`ensembl_release116/region_*.fa`);
runtime a few seconds.

- Ensembl REST sequence/region (Yates et al. 2015, doi:10.1093/bioinformatics/btu613):
  genomic sequence of each locus (GRCh38, GRCm39).
- Cock et al. 2009, Bioinformatics, doi:10.1093/bioinformatics/btp163: Biopython
  (translation, pairwise alignment).
- Henikoff and Henikoff 1992, PNAS, doi:10.1073/pnas.89.22.10915: BLOSUM62.
- Nagy and Maquat 1998, Trends Biochem Sci, doi:10.1016/S0968-0004(98)01208-0:
  50-nt rule for NMD candidates.

## Step 05

    python 05_plot_isoform_classes.py

Outputs: one table and two figures (PNG and PDF) in `1_isoforms/05_plot_isoform_classes/`;
runtime a few seconds. Naming rules are in section 1 of the script. No statistical
method is applied (METHODS_CHOICES #4); colours are the Okabe-Ito palette.

## Step 06

    python 06_plot_protein_products.py

Outputs: one table and one figure (PNG and PDF) in `1_isoforms/06_plot_protein_products/`;
runtime a few seconds. Repeats, domains and active sites are UniProt features
(`uniprot_2026_04/uniprot_features.tsv`); UniProt annotates no OGT catalytic-domain
range and no OGA C-terminal domain, so neither is drawn. Mouse proteins are drawn
on human residue numbers (same lengths, 1,046 and 916 aa).

## Step 07

    python 07_plot_isoform_usage.py

Outputs: one table and one figure in `1_isoforms/07_plot_isoform_usage/`; runtime a few seconds.
Descriptive only, by decision of the user: no test of differential usage is run.

Caveats carried in the figure and to be stated with it:

- A fraction is only as precise as its read count. Reads per liver: human OGT 0-5,
  mouse Ogt 0-4, human OGA 0-21, mouse Oga 3-36. Bars from fewer than 5 reads are
  hatched (one read then moves the fraction by 20 points or more).
- Pooled bars sum a group's 4 livers; they are steadier but hide liver-to-liver
  variation, which the four bars beside them show.
- Products are predictions (steps 03-04): mOGT and truncated OGA are inferred from
  transcript sequence, not measured as protein.
- Reads are assigned to isoforms by the data authors' FLAIR quantification; reads
  compatible with several isoforms are assigned by its rules, and 5'-truncated
  direct RNA reads can favour shorter or 3'-shared isoforms.
- Mouse reads come from residual mouse cells in humanized livers, not mouse hepatocytes alone.

## Step 08

    python 08_write_isoform_annotation.py

Outputs: three tables in `1_isoforms/08_write_isoform_annotation/`; runtime about a second.
The step joins the tables of steps 01, 03, 05 and 06 on (species, isoform label)
and recomputes nothing; the column guide names the source step of each column.

- Mouse UniProt isoforms: step 06 pools human and mouse isoforms that make the
  same protein and carries the human UniProt id. For mouse rows this step takes
  the UniProt isoform linked to the Ensembl transcript the isoform matches (FSM)
  or is closest to (NIC with the same protein, step 03): Ogt-201 -> Q8CGY8-1,
  Ogt-202 -> Q8CGY8-2, Oga-201 -> Q9EQQ9-1 (UniProt Ensembl cross-references,
  release 2026_04).
- `uniprot_location_human` is the location UniProt curates for the human
  isoform; it is shown for mouse rows too, as the same protein.
