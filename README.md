# Humanized mouse liver ONT isoforms: OGT and OGA

Analysis code for OGT (O-GlcNAc transferase) and OGA (O-GlcNAcase) transcript
isoforms in humanized mouse livers, from public Oxford Nanopore direct RNA
sequencing (GEO GSE224278, donor 1). Human hepatocyte transcripts and residual
mouse liver transcripts were quantified separately by the data authors; both
are analysed here with identical code.

## Data

Not included in this repository. Download from GEO
[GSE224278](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224278)
(supplementary files, donor 1) into `<PROJECT_ROOT>/GSE224278/`, unzipped:

    GSE224278_nanopore_human_transcripts_tpm_donor1.txt
    GSE224278_nanopore_mouse_transcripts_tpm_donor1.txt
    GSE224278_human.isoforms.donor1.gtf
    GSE224278_mouse.isoforms.donor1.gtf

Data paper: Jiang et al. 2024, Comprehensive gene profiling of the metabolic
landscape of humanized livers in mice, J Hepatol, doi:10.1016/j.jhep.2023.11.020.

Design (n = 4 livers per group): ad libitum (AL) and 24 h fasted (Fast) for
diet; DMSO, fenofibrate (PPARa agonist), rosiglitazone (PPARg agonist) and
GW4064 (FXR agonist) after 6 h fasting for agonists. Assemblies: hg38 (human),
mm10 (mouse).

## Upstream processing (by the data authors, not run here)

Direct RNA reads were assembled into isoforms and quantified with FLAIR
(Tang et al. 2020, Nat Commun, doi:10.1038/s41467-020-15171-6); the GEO GTFs
and TPM tables are its outputs. The TPM values are reads x 1e6 / reads per
sample (no length normalisation), so step 01 recovers exact read counts.

## Layers

| Layer | Establishes |
|---|---|
| `1_isoforms/` | which OGT/OGA isoforms are detected, read support per isoform, splice differences from the annotated isoforms, abundance per treatment group |

Each layer has its own `README.md` (steps, commands, citations) and
`METHODS_CHOICES.md` (choices a reader could mistake for errors).

## Running

    pip install -r requirements.txt
    # set PROJECT_ROOT in section 0 of each script (no default), then:
    python 1_isoforms/01_extract_ogt_oga.py
    python 1_isoforms/02_plot_ogt_oga_isoforms.py

Outputs are written to `<PROJECT_ROOT>/1_isoforms/<step>/`, outside this
repository, each beside a frozen copy of its script and a provenance file.
Step 01 downloads four Ensembl REST lookups (transcript names) once into
`<PROJECT_ROOT>/data/reference/ensembl_lookup/`.

## Known caveats carried in the code

- OGT is captured at 3 to 17 reads per isoform over 24 livers; no group test
  is run (`1_isoforms/METHODS_CHOICES.md` #4).
- The canonical mouse Ogt-201 isoform is absent from the GEO mouse table.
- Two human TPM ids have no GTF record (neither at OGT/OGA); listed by step 01.
