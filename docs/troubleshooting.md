# Troubleshooting and reported issue status

Status checked against the source on 10 December 2026. A code fix does not by
itself establish successful recovery on a client's dataset.

| Reported issue | Current status |
| --- | --- |
| Installing tool packages did not install ITSME scripts; `chmod` failed | Tortuga setup fetches the separate ITSME repository. Standalone instructions now clone source first and use `bash`. |
| `update_blastdb.pl` versus `update_blastdb` | Fixed in ITSME database helper 1.1.0: detect either installed executable. |
| Unsupported `--blastdb_version` and thread flag | Helper 1.1.0 omits the version flag and detects `num_threads` or `num_cores` from help; otherwise uses the downloader's default. |
| Galaxy seed downloads fail over HTTPS | Helper 1.1.0 tries the public HTTP endpoint if HTTPS fails and rejects a non-FASTA response. Actual network availability still depends on the host. |
| Paired plus single reads | ITSME supports an additional `-s` stream; 1.9.2 adds `-U` as an alias. Tortuga currently forwards original pairs without merging, so it does not create this extra stream. |
| Sea-star inward recruitment rejected | Not demonstrated resolved. V2 adds guarded bridge rescue, but a dataset rerun and inspection are still needed. |
| ITSx cannot find a 5.8S boundary | Not diagnosed from the provided log; needs the candidate sequence and ITSx output. |
| Many overlapping assembly contigs | Not evidence of distinct ITS haplotypes. V2 validates graph reconstructions and retains different sequences; inspect source/path and variant reports. |
| mtGrasp duplicated output paths | Tortuga 2.6.1 uses a relative output name inside an isolated attempt and detects versioned final FASTAs. A real-tool Belly rerun is still needed. |

The database-helper and standalone instructions require updating ITSME as well
as Tortuga. Check `bash /home/ark/MAB/bin/ITSME/setup_db.sh --version` for 1.1.0.

## Sea-star recovery: what the supplied log establishes

The command used `itsme.sh` (the older 1.8 entry point), whereas Tortuga uses
`itsme.v2.sh`. The log reports 144.8-fold new-read growth against a 3-fold guard,
and roughly 2.86 million proposed outward templates against a 25,000 limit.
Those proposed extensions were rejected; accepted seed reads still proceeded
to assembly. Zero dual-anchor loci were then reported. This establishes a
recovery failure for that attempt, not the cause of the unexpected recruitment.

Use the current v2 entry point in a fresh directory and inspect:

- `recruitment.tsv` and `recruitment_graph.tsv`;
- `taxon_bins/*/bridge_rescue.tsv` and per-bin assemblies/graphs;
- partial-locus and graph-path validation tables;
- ITSx logs and the actual candidate sequence around 5.8S.

Keep the growth and branch guards in place while diagnosing the sample.
Raising limits to millions of reads can recruit repeats or unrelated sequence.
Bridge rescue is conditional on suitable contig tips and cannot guarantee a
complete locus. A successful exit means the pipeline finished; it does not mean
a complete ITS locus was recovered.

## Evidence to include with a failure report

Provide the version, exact command, `run_summary.txt`, affected stage log,
recruitment/validation tables and relevant FASTA/graph. Raw read access is needed
for a biological recovery rerun. A server path alone does not give another
machine access to the data. Keep client sequences out of public documentation.
