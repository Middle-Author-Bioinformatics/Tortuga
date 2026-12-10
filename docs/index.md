# Tortuga

Recover mitochondrial genomes and nuclear ITS/rDNA sequences, then explore the
retained sequences, annotations and evidence in a portable HTML dashboard.

| Component | Responsibility |
| --- | --- |
| Tortuga | Unified controller, reference choice, validation, cleanup and reporting |
| MitoLooper | Sequential mitochondrial recovery code maintained inside Tortuga |
| ITSME | Separate repository for targeted nuclear rDNA recovery, called by Tortuga |

Start with [software installation](installation.md), then
[database preparation](databases.md), then [run an analysis](usage.md).
Existing Belly installations can reuse their tools and reference data.

The main entry point remains `pipeline_controller.sh --pipeline both`.
Choose `itsme` or `mitolooper` to run a single branch. Read
[results and interpretation](results.md) before treating a recovered sequence as
a confirmed species identification or a complete biological genome.

The [troubleshooting page](troubleshooting.md) records which reported installation
issues have code fixes and which biological recovery questions still need data.
The documentation website is built separately from the offline results dashboard.
