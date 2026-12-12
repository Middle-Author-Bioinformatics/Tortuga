# Files and interpretation

Each sample has `ITSME/` and `MitoLooper/`, regardless of branch success. Start
with `dashboard.html` at the cohort root and `cohort_summary.csv`.

| Result | Where to look |
| --- | --- |
| Retained mitochondrial assembly | `SAMPLE/MitoLooper/best_sequence.fasta` |
| Native mitochondrial annotation | MITOS GFF and feature table under `SAMPLE/MitoLooper/` |
| Reported rDNA sequence records | `SAMPLE/ITSME/reported_loci.fasta` |
| Extracted ITS cassette | `SAMPLE/ITSME/complete_ITS.fasta` |
| Per-record ITS lengths and observed taxonomy | `cohort_its_loci.csv` |
| Variant membership, alignments and IUPAC summaries | `SAMPLE/ITSME/variants/` |
| Method outcomes and decisions | `SAMPLE/stages.tsv`, `stages.json`, and `logs/` |
| Reference choice | `reference_selection.tsv` and `reference_failures.tsv` |

Older layouts can retain aliases under `final/`. Annotation and graph names may
be prefixed or hashed during compaction; use the dashboard download inventory
and retained-output manifest rather than assuming one exact annotation filename.

## Topology, annotation and identity are separate

Circular recovery is a stopping condition, not proof that all genes are present
or that a specimen has the expected species identity. A linear candidate can
still receive MITOS annotation. The source header, N assessment, gene counts,
COI/ITS lineage and agreement rank provide different pieces of evidence.

`Match · genus` means agreement at genus; it does not confirm species. Missing
evidence remains unresolved. An assembly reference is not a predicted identity.
The displayed COI lineage comes from observed reference matches.

## ITS records and variants

A `NODE_...` record is an assembled contig; `ITSME_LOCUS_...` is a validated
graph reconstruction. They can overlap or contain the same ITS cassette with
different flanking rRNA lengths. Complete-record counts are not phased
haplotype counts. The cassette spans ITS1–5.8S–ITS2; full rDNA length also
includes the retained rRNA flanks.

Compatible variants retain their original sequences and separate alignments.
Substitution-only groups can have an IUPAC consensus; indel groups keep a gapped
alignment without inventing a presence/absence IUPAC character. See
[assembly evidence and ITS variants](assembly-evidence.md) for grouping limits.
