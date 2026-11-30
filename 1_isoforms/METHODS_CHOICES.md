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
