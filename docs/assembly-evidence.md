# Assembly evidence and ITS sequence variants (2.6.0)

## Attached-log follow-up (2.6.1)

The mtGrasp 1.1.8 failure log shows its subsampling helper prepending the current
directory to an already absolute `out_dir`. Its Snakefile also uses `out_dir`
as a library wildcard, embedding that absolute path in output names. Tortuga
now passes `-o output` from the isolated attempt directory while retaining
absolute read/reference inputs. Versioned final names such as
`*.final-mtgrasp_v1.1.8-assembly.fa` are also detected and retained. The MITOS
directory argument from 2.6.0 addresses a separate upstream dependency.

Sean's supplied GetOrganelle summary script informed the audit of merged-node
IDs, raw scaffold lengths, native circular markers, GC, COI labels and missing
graph nodes. Matching `graphN` files are associated exactly. Missing metadata
stays unknown; all final path FASTAs are assessed rather than an arbitrary first
file. `unique_node_bp_before_overlaps` is a unique-node sum, not an assembled
genome length: overlaps have not been deducted. GC uses the bases with known GC
state (ACGTWS, with S counted as GC), and reports the denominator. Native COI
labels complement the existing protein/COI/BOLD screens; no duplicate BLAST pass
or automatic concatenation of unrelated HSPs is introduced.
Audit totals cover all final path records, including alternative assemblies;
they are not a sum of fragments belonging to the selected genome.

The NOVOPlasty debug log now supplies bounded native counter ranges and counts,
completion messages and final logged contig headers/lengths/ambiguities. Those
logged contigs are distinguished from the selected retained genome. Native
`READ_LENGTH`/`AVERAGE_COVERAGE` debug counters are not presented as sequencer
read length or a calibrated final-genome coverage estimate. The provided example
was used to verify the parser, not added to the public repository or mixed into
another sample's report.

## Mitogenomes

NOVOPlasty results use an **Assembly evidence** tab rather than an empty graph.
New runs enable `Extended log = 1` and retain the native text logs, a bounded
excerpt and a download link. `Save assembled reads` remains `no`. A log is
evidence of tool execution, not a replacement assembly graph. Existing runs can
show retained logs, but an extended log that was never generated cannot be
recovered by rebuilding HTML.

The top metrics include retained-contig count, N count, longest N run, a
GetOrganelle convoluted-path flag and comparison of observed versus expected
taxonomy. N-run coordinates are 1-based inclusive on the retained sequence,
after any documented terminal-overlap removal. Other IUPAC ambiguities are
counted separately in `best_candidate.sequence_health`. Ns are assessed and
reported; they are not silently edited, and do not change circle-first stopping.
Native GetOrganelle `nearly-complete.graph` outputs are closed assemblies with
gaps and retain that evidence alongside their ambiguity assessment.

Convoluted is **Yes** if a single GetOrganelle attempt produced multiple final
`*.path_sequence.fasta` files or a reported path repeats a node ID, regardless
of orientation. It is **No** only when every retained path can be parsed and
neither condition occurs. Missing/unrecognized path evidence is **Not assessed**;
other assemblers show **N/A**. These flags invite review; they do not prove an
assembly is wrong. Method evidence stores the file names, headers, lengths,
node paths and repeated nodes, even when the first circle stops assessment of
later candidates. This implements the checks described in the client notes;
it does not claim to reproduce an unavailable external red-flag script.

Contigs counts the FASTA records in the selected retained assembly, not the
number of alternative candidates or methods. The current selector retains one
candidate record. Its original assembler header, source-file record count and
selection reason remain separate evidence. Native MITOS GFF downloads use a
download link. Circular-origin features use the annotated segments from both
ends, ordered by transcript parts when provided, with strand-aware extraction.
An incomplete annotation cannot supply unannotated missing gene sequence.

Taxonomy comparisons say **Match**, **Non-match** or **Unresolved**, with the
most resolved comparable rank. A genus-level match does not confirm the
expected species. COI comparison uses the observed shared reference lineage;
ITS comparison uses its observed consensus. Missing evidence is never replaced
by the expected name. Older BOLD metadata lacks rank columns; unambiguous names
and recognizable lineage context are used where possible, otherwise comparison
remains unresolved. The existing assembly acceptance and taxonomy gates remain
separate. New recovery records explain why a method ran, what it recovered and
why later methods ran or were skipped. Older runs cannot acquire missing
decision records without reanalysis.

mtGrasp now receives `-mp` pointing to the directory of the automatically
selected MITOS executable, when its absolute entry point is available. Upstream
mtGrasp probes for MITOS even with its own optional annotation disabled. This
addresses that environment/path dependency; an actual failing log is still
needed to diagnose a particular installation, missing Snakefile or dependency.

## ITS records, sequence groups and consensuses

The selector labels **Contig** (native assembled sequence) versus **Graph locus**
(validated reconstruction). A 6,340 bp contig and a 6,596 bp graph locus can
contain the same ITS cassette with different rRNA flanks. `Complete records`
counts reported reconstruction records, not independent loci or phased
haplotypes. Each record shows its header, source path when known, and why it
qualified for reporting.

Use the accompanying ITSME 1.9.1 `itsme.v2.sh` update to preserve distinct validated
graph sequences with the same taxonomy. Earlier ITSME versions selected the
longest path per resolved taxonomy; Tortuga cannot restore cleaned alternatives
from that output. Native contigs and reconstructed loci remain unchanged.

At report refresh, Tortuga extracts the ITS1–5.8S–ITS2 cassette for each eligible
taxonomically passing record. It groups records with identical observed lineage
and at least 99% global pairwise identity, with every member passing against
every other member. Obvious length differences are screened before alignment.
Taxonomy alone never merges sequences. These are conservative **sequence
groups**, not proof of allelic phase, locus homology or biological haplotypes.
The bounded comparison includes up to 64 cassettes, each 100–10,000 bp; omitted
records are explicitly listed in `ITSME/variants/summary.json` and remain in the
original outputs.

Distinct variants remain in the original FASTAs. `ITSME/variants/` adds a
deduplicated cassette FASTA, group membership/variable-column counts, global
star alignments for variant groups, and an IUPAC consensus for substitution-only
groups. Existing ambiguous bases are retained conservatively. Indel groups keep
their gapped alignment and original variants, and have no IUPAC consensus:
IUPAC cannot represent the presence/absence of a nucleotide. Singletons and
identical-cassette aliases do not get redundant consensus copies. This is an
assembly-sequence summary, not read-based phasing or variant-frequency calling.

## Refresh an existing completed run

```bash
git -C /home/ark/MAB/bin/Tortuga pull --ff-only
git -C /home/ark/MAB/bin/ITSME pull --ff-only

bash /home/ark/MAB/bin/Tortuga/refresh_reports.sh \
  /home/ark/MAB/NOAA/CA_intertidal/both_results_v250_circle_test

bash /home/ark/MAB/bin/Tortuga/build_dashboard.sh \
  /home/ark/MAB/NOAA/CA_intertidal/both_results_v250_circle_test \
  --bold-metadata /home/ark/MAB/NOAA/BOLD/prepared_fixed/metadata.tsv
```

These commands use retained evidence and refresh reporting; they do not rerun
assembly, BOLD or MITOS. The first also writes the variant summaries/alignments.
Rebuilding HTML alone does not perform variant alignment. Both commands refuse
an active run lock. New runs retain extended logs, path audits and decisions;
recovering previously discarded ITS paths requires a fresh ITSME run.


