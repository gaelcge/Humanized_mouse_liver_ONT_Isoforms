# METHODS_CHOICES: 1_isoforms

No package tutorial governs this layer; the entries record choices a reader
could mistake for errors.

## #1  Output root of the first run
Tutorial step:  none (house rule: one PROJECT_ROOT, all paths derived from it)
Replaced by:    published scripts use one PROJECT_ROOT for inputs and outputs; the run that produced the first outputs wrote them to a separate output root
Why:            the project folder was read-only to the environment of that first run; the computation is identical
Source:         analysis decision
Approved:       2026-11-30 by the user
REF:            none

## #2  Read counts recovered from TPM, with a relative tolerance
Tutorial step:  none
Replaced by:    reads = TPM / smallest nonzero TPM per sample, asserted integer within relative 1e-8
Why:            every value is an integer multiple of the per-sample minimum (mouse max relative deviation 9.0e-15, human 6.1e-10). An absolute 1e-6 tolerance failed on 8 human values of 2,433 to 5,380 reads (the file stores ~10 significant digits)
Source:         unanticipated at runtime
Approved:       2026-11-30 by the user
REF:            none; measured on the GEO tables, 2026-11-30

## #3  TPM-to-GTF id match asserted for OGT/OGA only
Tutorial step:  none
Replaced by:    unmatched ids listed in 01_tpm_rows_not_in_gtf.tsv; script stops only if one is an OGT/OGA row
Why:            2 of 44,468 human TPM ids have no GTF record (one carries an Ensembl gene id in the GTF and a chr:bin id in the table); neither is at OGT/OGA. Mouse: 0
Source:         unanticipated at runtime
Approved:       2026-11-30 by the user
REF:            none

## #4  No statistical test between groups
Tutorial step:  none
Replaced by:    every liver plotted, median tick, read totals in titles
Why:            OGT isoforms total 3 to 17 reads over 24 livers; the most-read isoform (mouse Oga-201) has 312 reads. A test at n = 4 with 0 to 15 reads per liver would report noise
Source:         analysis decision
Approved:       2026-11-30 by the user
REF:            none

## #5  Mouse isoform names by equivalence to human
Tutorial step:  none
Replaced by:    Q8CGY8-1 named ncOGT, Q8CGY8-2 named ncOGT d13-22, Q9EQQ9-1 named OGA-L
Why:            mouse UniProt entries number isoforms without common names; the mouse proteins have the same length (1,046 and 916 aa) and the same residues 13-22 missing as the named human isoforms
Source:         analysis decision
Approved:       2026-11-30 by the user
REF:            UniProt O15294, Q8CGY8, O60502, Q9EQQ9

## #6  OGT-RI label applied to mouse intron 4
Tutorial step:  none
Replaced by:    retained intron 4 of ncOGT labelled OGT-RI in both species
Why:            Park et al. 2017 measured OGT-RI in human cells and report the fourth intron as more conserved among vertebrates than other OGT introns; the mouse retained intron sits at the same CDS position (codon 178) as the human one
Source:         analysis decision
Approved:       2026-11-30 by the user
REF:            Park et al. 2017, Cell Rep, doi:10.1016/j.celrep.2017.07.017

## #7  SQANTI3 categories computed at two loci, not by running SQANTI3
Tutorial step:  SQANTI3 qc on the whole transcriptome (genome FASTA + reference GTF)
Replaced by:    FSM/ISM/NIC/NNC definitions applied to OGT/OGA intron chains against Ensembl release 116 transcripts
Why:            16 isoforms at two loci; a genome-wide run needs references not held locally and returns no literature names
Source:         analysis decision
Approved:       2026-11-30 by the user
REF:            Pardo-Palacios et al. 2024, Nat Methods, doi:10.1038/s41592-024-02229-2

## #8  Mouse Ensembl coordinates shifted from GRCm39 to mm10 by a constant per locus
Tutorial step:  none (a liftOver chain would be the general tool)
Replaced by:    one offset per gene (Ogt +956,394 nt, Oga +11,561 nt), asserted exact on every intron of the annotated FLAIR isoforms
Why:            Ensembl REST serves mouse on GRCm39 only; within one locus a constant shift is exact when the locus is unchanged, and the assertion stops the script otherwise
Source:         analysis decision
Approved:       2026-11-30 by the user
REF:            none; verified on the data

## #9  Candidate mOGT start = first in-frame ATG after the upstream stop
Tutorial step:  none
Replaced by:    in the frame of ncOGT residue 177, the stretch back to the nearest in-frame stop is translated and its first Met taken as the start
Why:            standard ORF definition; initiation at non-AUG codons is not considered, so "no mOGT start" in mouse means no in-frame ATG (the stretch is 26/50 identical to human mOGT)
Source:         analysis decision
Approved:       2026-11-30 by the user
REF:            none

## #10  Mouse UniProt isoform taken from the Ensembl match (step 08)
Tutorial step:  none
Replaced by:    for a mouse isoform whose predicted protein has a human UniProt isoform, the UniProt isoform cross-referenced to the Ensembl transcript it matches (FSM) or is closest to (NIC with the same protein): Ogt-201 -> Q8CGY8-1, Ogt-202 -> Q8CGY8-2, Oga-201 -> Q9EQQ9-1
Why:            step 06 pools human and mouse isoforms that make the same protein and carries the human UniProt id; the mouse entries are cross-referenced to Ensembl transcripts in UniProt. Step 04 showed the Ensembl CDS translation equals UniProt for the canonical mouse proteins (Ogt-201, Oga-201); Ogt-202 -> Q8CGY8-2 rests on the cross-reference alone. The script asserts every mouse id is a Q8CGY8 or Q9EQQ9 isoform
Source:         analysis decision
Approved:       2026-11-30 by the user
REF:            none; UniProt release 2026_04 Ensembl cross-references
