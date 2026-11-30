# Humanized mouse liver ONT isoforms: OGT and OGA

> **Status:** exploratory reanalysis, work in progress. Donor 1 only (n = 4 livers
> per group); descriptive, no statistical tests. Donor 2 (AL vs Fast, n = 3) is
> not yet included.

Which isoforms of **OGT** (O-GlcNAc transferase) and **OGA** (O-GlcNAcase), the
two enzymes that add and remove O-GlcNAc, are expressed in humanized mouse
livers, what protein each is predicted to make, and how their use varies with
diet and nuclear-receptor agonists. Data: public Oxford Nanopore direct RNA
sequencing (GEO GSE224278, donor 1), human hepatocyte and residual mouse
liver transcripts, analysed with identical code.

**Contents:** [Key findings](#key-findings) ·
[Background: OGT and OGA isoforms](#background-ogt-and-oga-isoforms) ·
[Isoform annotation](#isoform-annotation) · [Figures](#figures) ·
[Data](#data) · [Pipeline](#pipeline) · [Running](#running) ·
[Caveats](#caveats) · [References](#references)

## Key findings

Descriptive, donor 1, n = 4 livers per group, 24 livers per species.

- **16 isoforms**, 4 per gene and species; 8 match an Ensembl transcript exactly
  (FSM), 8 are novel in catalog (NIC): known splice sites in a new combination, or a
  retained intron.
- **The canonical proteins dominate:** ncOGT (long OGT) and OGA-L (long OGA).
  OGA-L has 176 reads in human and 312 in mouse (all 24 mouse livers).
- **mOGT (mitochondrial OGT) is detected in human only**: 6 reads in 6 of 24
  livers, from a transcript that retains intron 4 (the OGT-RI of Park et al.
  2017). Translated, it encodes the 50-residue mOGT N-terminus exactly. The
  mouse transcript retaining intron 4 has no in-frame start for mOGT.
- **sOGT (short OGT) and OGA-S (short OGA) are not detected.** sOGT differs
  only at its 5' end, which direct RNA reads often lack, so it cannot be called.
- **A truncated OGA in both species:** skipping exon 11 (86 nt) shifts the frame
  at codon 662 and gives a 666-aa protein. It is *not* OGA-S, and the transcript
  is a candidate for nonsense-mediated decay (NMD).
- **OGT is sparsely captured** (3-17 reads per isoform over 24 livers), so its
  usage cannot be compared between groups. OGA is 87-100% canonical in every
  group (human) and 90-100% (mouse).

## Background: OGT and OGA isoforms

One gene each; the isoforms differ at the N-terminus (OGT) or C-terminus (OGA).
Lengths, domains and locations are from UniProt release 2026_04.

| Name in the literature | UniProt (human) | Length | Keeps | UniProt location | Made by | In these livers |
|---|---|---|---|---|---|---|
| **ncOGT**, long, nucleocytoplasmic | O15294-1 (canonical) | 1046 aa | TPR 1-13 + catalytic part | cytoplasm, nucleus, cell membrane, mitochondrion membrane, cell projection | full-length transcript | yes, both species |
| **mOGT**, mitochondrial | O15294-2 | 920 aa | TPR 5-13 (+ part of 4) + catalytic part | mitochondrion, membrane | residues 1-176 replaced by a 50-aa N-terminus (here encoded in retained intron 4) | human only |
| **sOGT**, short | O15294-4 | 665 aa | TPR 11-13 (+ part of 10) + catalytic part | cytoplasm, nucleus | starts at residue 382 | not callable |
| **OGA-L**, long | O60502-1 (canonical) | 916 aa | GH84 domain + C-terminal part | cytoplasm | full-length transcript | yes, both species |
| **OGA-S**, short | O60502-3 | 677 aa | GH84 domain; new 15-aa C-terminus after residue 662 | nucleus | different 3' end (Ensembl OGA-203) | no |

- **TPR repeats** form OGT's long protein-binding arm, which recognises
  substrates. The OGT forms differ in how many repeats they keep, which is
  expected to change which proteins they modify; all keep the catalytic part
  (residues 474-1046, with the active site).
- **GH84** is the domain of OGA that removes O-GlcNAc (active site residue 175).
- Primary descriptions: ncOGT and mOGT, Hanover et al. 2003 and Love et al.
  2003; the short nuclear OGA variant, Comtesse et al. 2001; OGA-S at lipid
  droplets, Keembiyehetty et al. 2011; OGT intron 4 retention (OGT-RI), Park et
  al. 2017 ([References](#references)).

## Isoform annotation

Every detected isoform with its structure, predicted protein and read support
(step 08). Full table with all columns:
[`annotation/08_isoform_annotation.tsv`](annotation/08_isoform_annotation.tsv);
column meanings and source steps:
[`annotation/08_annotation_columns.tsv`](annotation/08_annotation_columns.tsv).

- **isoform**: Ensembl name if the GEO isoform is annotated (a `-1` suffix
  marks the same splice chain with other ends); otherwise `novel` + the first 8
  characters of its FLAIR id.
- **sqanti_category**: FSM, same intron chain as an Ensembl transcript; NIC,
  novel combination of known splice sites. **splice_event** names what differs;
  exon and intron numbers follow the canonical Ensembl transcript, 5' to 3'.
- **uniprot_isoform**: same-species UniProt isoform with the same protein;
  empty when the predicted protein has none.

| species | gene | isoform | sqanti_category | splice_event | ensembl_match | predicted_protein | literature_name | uniprot_isoform | protein_aa | domains_kept | total_reads | livers_detected |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| human | OGT | OGT-202-1 | FSM |  | ENST00000373719 (OGT-202);ENST00001133382 (OGT-236) | ncOGT | long, nucleocytoplasmic | O15294-1 | 1046 | TPR 1-13 | 11 | 6/24 |
| human | OGT | novel 4277c9e1 | NIC | intron retention; retained intron 4 in CDS at codon 178 (OGT-RI) | closest ENST00000373719 (OGT-202) | mOGT | mitochondrial | O15294-2 | 920 | TPR 5-13 (+ part of 4) | 6 | 6/24 |
| human | OGT | OGT-202 | FSM |  | ENST00000373719 (OGT-202);ENST00001133382 (OGT-236) | ncOGT | long, nucleocytoplasmic | O15294-1 | 1046 | TPR 1-13 | 4 | 4/24 |
| human | OGT | OGT-201 | FSM |  | ENST00000373701 (OGT-201) | ncOGT d13-22 |  | O15294-3 | 1036 | TPR 2-13 (+ part of 1) | 3 | 3/24 |
| human | OGA | OGA-202 | FSM |  | ENST00000361464 (OGA-202);ENST00001139175 (OGA-242) | OGA-L | long | O60502-1 | 916 | GH84 complete | 150 | 20/24 |
| human | OGA | OGA-202-1 | FSM |  | ENST00000361464 (OGA-202);ENST00001139175 (OGA-242) | OGA-L | long | O60502-1 | 916 | GH84 complete | 26 | 13/24 |
| human | OGA | novel 253e4c00 | NIC | combination of known junctions; exon skip in CDS at codon 662, introns 10-11, 86 nt, frameshift (as in OGA-209, OGA-227, OGA-240) | closest ENST00000361464 (OGA-202) | OGA 1-661 + 5 new aa (666 aa) |  |  | 666 | GH84 complete | 5 | 3/24 |
| human | OGA | novel 56765804 | NIC | combination of known junctions; exon skip in CDS at codon 218, introns 5-6, 99 nt, in frame (as in OGA-204) | closest ENST00000361464 (OGA-202) | OGA-L, residues 218-250 skipped (in frame) |  |  | 883 | GH84 partial | 4 | 4/24 |
| mouse | Ogt | novel a2329f4f | NIC | combination of known junctions; extra intron outside CDS (as in Ogt-206, ncOGT d13-22) | closest ENSMUST00000044475 (Ogt-201) | ncOGT | long, nucleocytoplasmic | Q8CGY8-1 | 1046 | TPR 1-13 | 17 | 11/24 |
| mouse | Ogt | Ogt-202 | FSM |  | ENSMUST00000119299 (Ogt-202) | ncOGT d13-22 |  | Q8CGY8-2 | 1036 | TPR 2-13 (+ part of 1) | 11 | 8/24 |
| mouse | Ogt | novel 45b54339 | NIC | intron retention; retained intron 4 in CDS at codon 178 (OGT-RI) | closest ENSMUST00000044475 (Ogt-201) | no protein predicted |  |  |  |  | 9 | 8/24 |
| mouse | Ogt | Ogt-205 | FSM |  | ENSMUST00000153979 (Ogt-205) | no protein predicted |  |  |  |  | 4 | 4/24 |
| mouse | Oga | Oga-201 | FSM |  | ENSMUST00000026243 (Oga-201) | OGA-L | long | Q9EQQ9-1 | 916 | GH84 complete | 312 | 24/24 |
| mouse | Oga | novel 99ad4297 | NIC | combination of known junctions; exon skip in CDS at codon 662, introns 10-11, 86 nt, frameshift (as in Oga-206, Oga-221) | closest ENSMUST00000026243 (Oga-201) | OGA 1-661 + 5 new aa (666 aa) |  |  | 666 | GH84 complete | 14 | 9/24 |
| mouse | Oga | novel b6613286 | NIC | intron retention; exon skip in CDS at codon 662, introns 10-11, 86 nt, frameshift (as in Oga-206, Oga-221); retained intron 8 in CDS at codon 399 | closest ENSMUST00000026243 (Oga-201) | OGA 1-398 + 23 new aa (421 aa) |  |  | 421 | GH84 complete | 9 | 7/24 |
| mouse | Oga | novel 85a9d77e | NIC | combination of known splice sites; exon skip in CDS at codon 604, introns 9-11, 261 nt, in frame (novel junction) | closest ENSMUST00000026243 (Oga-201) | OGA-L, residues 604-690 skipped (in frame) |  |  | 829 | GH84 complete | 2 | 2/24 |

## Figures

Each is made by the script named with it; PDF copies are in `figures/`.

**1. Exon structures, coloured by predicted product**
(`1_isoforms/05_plot_isoform_classes.py`). The canonical Ensembl transcript
is on top of each panel, exons numbered 5'->3' (intron k lies between exons k
and k+1, the numbering used in the labels).

![Exon structures coloured by predicted product](figures/05_ogt_oga_exon_structures_by_class.png)

**2. Predicted proteins as domain diagrams**
(`1_isoforms/06_plot_protein_products.py`). One bar per protein on canonical
residue numbers, with UniProt TPR repeats, GH84 domain and active site. Each
row gives the literature name, length, repeats or domain kept, change from the
canonical protein and UniProt location; a key under the figure explains how to
read it. Dashed: UniProt isoforms not detected here (sOGT, OGA-S).

![Predicted OGT and OGA proteins as domain diagrams](figures/06_ogt_oga_protein_products.png)

**3. Expression of each isoform** (`1_isoforms/05_plot_isoform_classes.py`).
TPM per liver by group; title colour = predicted product; black tick = group
median. No statistical test.

![TPM per liver, isoforms named by predicted product](figures/05_ogt_oga_tpm_by_isoform_class.png)

**4. Isoform usage** (`1_isoforms/07_plot_isoform_usage.py`). Fraction of
each gene's reads per predicted protein: four livers, then the group pooled.
Number above = reads; hatched = fewer than 5 reads. Descriptive only.

![Isoform usage per liver and pooled per group](figures/07_ogt_oga_isoform_usage.png)

The first versions of figures 1 and 3, before isoforms were named, are kept
for the record: [`figures/02_ogt_oga_exon_structures.png`](figures/02_ogt_oga_exon_structures.png),
[`figures/02_ogt_oga_tpm_by_group.png`](figures/02_ogt_oga_tpm_by_group.png).

## Data

Not included in this repository. Download from GEO
[GSE224278](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224278)
(supplementary files, donor 1) into `<PROJECT_ROOT>/GSE224278/`, unzipped:

    GSE224278_nanopore_human_transcripts_tpm_donor1.txt
    GSE224278_nanopore_mouse_transcripts_tpm_donor1.txt
    GSE224278_human.isoforms.donor1.gtf
    GSE224278_mouse.isoforms.donor1.gtf

Data paper: Jiang et al. 2024, J Hepatol, doi:10.1016/j.jhep.2023.11.020.
Design (n = 4 livers per group): ad libitum (AL) and 24 h fasted (Fast) for
diet; DMSO, fenofibrate (PPARa agonist), rosiglitazone (PPARg agonist) and
GW4064 (FXR agonist) after 6 h fasting. Assemblies: hg38 (human), mm10 (mouse).

Upstream (by the data authors, not run here): direct RNA reads were assembled
into isoforms and quantified with FLAIR (Tang et al. 2020). The TPM values are
reads x 1e6 / reads per sample (no length normalisation), so step 01 recovers
exact read counts.

## Pipeline

| Step | Script | Establishes |
|---|---|---|
| ref 01 | `0_reference/01_fetch_ensembl_uniprot.py` | pinned Ensembl (release 116) and UniProt (2026_04) tables: transcripts, exons, region sequences, isoforms, features, subcellular location |
| 01 | `1_isoforms/01_extract_ogt_oga.py` | the 16 OGT/OGA isoforms and their exact read counts per liver |
| 02 | `1_isoforms/02_plot_ogt_oga_isoforms.py` | first look: TPM per liver and exon structures |
| 03 | `1_isoforms/03_annotate_isoform_classes.py` | SQANTI3-style category and splice event of each isoform vs Ensembl |
| 04 | `1_isoforms/04_check_mogt_ogas_by_sequence.py` | by translation: the human intron-4 isoform encodes mOGT; the OGA exon skip is not OGA-S |
| 05 | `1_isoforms/05_plot_isoform_classes.py` | one name and predicted product per isoform; figures 1 and 3 |
| 06 | `1_isoforms/06_plot_protein_products.py` | predicted proteins as domain diagrams; figure 2 |
| 07 | `1_isoforms/07_plot_isoform_usage.py` | isoform usage per liver and group, descriptive; figure 4 |
| 08 | `1_isoforms/08_write_isoform_annotation.py` | the isoform annotation table above |

Each layer has a `README.md` (steps, outputs, citations) and a
`METHODS_CHOICES.md` (choices a reader could mistake for errors).

## Running

    pip install -r requirements.txt
    # set REFERENCE_DIR (and PROJECT_ROOT where present) in section 0 of each
    # script; neither has a default, so an unset path stops the script
    python 0_reference/01_fetch_ensembl_uniprot.py
    python 1_isoforms/01_extract_ogt_oga.py
    python 1_isoforms/02_plot_ogt_oga_isoforms.py
    python 1_isoforms/03_annotate_isoform_classes.py
    python 1_isoforms/04_check_mogt_ogas_by_sequence.py
    python 1_isoforms/05_plot_isoform_classes.py
    python 1_isoforms/06_plot_protein_products.py
    python 1_isoforms/07_plot_isoform_usage.py
    python 1_isoforms/08_write_isoform_annotation.py

Outputs go to `<PROJECT_ROOT>/1_isoforms/<step>/`, outside this repository,
each beside a frozen copy of its script and a provenance file. The figures in
`figures/` and the tables in `annotation/` are copies of those outputs.
`0_reference/01` downloads the Ensembl and UniProt records once (raw responses
kept in `<REFERENCE_DIR>/raw_rest_responses/`) and writes the TSV and FASTA
tables the analysis reads, with a PROVENANCE.txt per source.

## Caveats

- **Read depth.** A fraction is only as precise as its read count: per liver,
  human OGT 0-5 reads, mouse Ogt 0-4, human OGA 0-21, mouse Oga 3-36. No group
  test is run (`1_isoforms/METHODS_CHOICES.md` #4).
- **Predicted, not measured, proteins.** mOGT and the truncated OGA forms are
  inferred from transcript sequence. OGT-RI is described as a nuclear RNA (Park
  et al. 2017), so its translation in these livers is not shown.
- **5' ends.** Direct RNA reads run 3' to 5' and are often 5'-truncated
  (Garalde et al. 2018). This hides sOGT and can shift reads between isoforms
  that share a 3' end.
- **Mouse reads** come from residual mouse cells in humanized livers, not from
  mouse hepatocytes alone. The canonical mouse Ogt-201 splice chain is absent
  from the GEO table; the most-read mouse Ogt isoform has the same coding
  sequence with a different 5' UTR.
- Two human TPM ids have no GTF record (neither at OGT/OGA); listed by step 01.

## References

- Comtesse et al. 2001, Biochem Biophys Res Commun, doi:10.1006/bbrc.2001.4815 (nuclear variant of MGEA5/OGA)
- Hanover et al. 2003, Arch Biochem Biophys, doi:10.1016/s0003-9861(02)00578-7 (ncOGT and mOGT from one gene)
- Love et al. 2003, J Cell Sci, doi:10.1242/jcs.00246 (mitochondrial and nucleocytoplasmic targeting of OGT)
- Keembiyehetty et al. 2011, J Cell Sci, doi:10.1242/jcs.083287 (lipid-droplet-targeted OGA isoform)
- Park et al. 2017, Cell Rep, doi:10.1016/j.celrep.2017.07.017 (OGT intron 4 retention)
- Jiang et al. 2024, J Hepatol, doi:10.1016/j.jhep.2023.11.020 (data)
- Tang et al. 2020, Nat Commun, doi:10.1038/s41467-020-15171-6 (FLAIR)
- Pardo-Palacios et al. 2024, Nat Methods, doi:10.1038/s41592-024-02229-2 (SQANTI3 categories)
- Garalde et al. 2018, Nat Methods, doi:10.1038/nmeth.4577 (direct RNA sequencing)
- Yates et al. 2015, Bioinformatics, doi:10.1093/bioinformatics/btu613 (Ensembl REST)
- Cock et al. 2009, Bioinformatics, doi:10.1093/bioinformatics/btp163 (Biopython)
- Henikoff & Henikoff 1992, PNAS, doi:10.1073/pnas.89.22.10915 (BLOSUM62)
- Nagy & Maquat 1998, Trends Biochem Sci, doi:10.1016/S0968-0004(98)01208-0 (NMD 50-nt rule)
- UniProt release 2026_04, https://www.uniprot.org (isoforms, features, subcellular location)

## License

MIT (see `LICENSE`).
