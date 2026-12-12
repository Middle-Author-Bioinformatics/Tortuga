# Run an analysis

Tortuga processes a directory of paired FASTQs sequentially. A sample sheet
supplies expected identity and optional taxonomy/reference overrides. Keep the
expected identity independent of the reference chosen for assembly.

## Run both branches

```bash
bash /home/ark/MAB/bin/Tortuga/pipeline_controller.sh \
  --pipeline both \
  -i /home/ark/MAB/NOAA/CA_intertidal/raw_reads \
  --samples /home/ark/MAB/NOAA/CA_intertidal/CA_intertidal_samples_full_taxonomy.tsv \
  --genbank-dir /home/ark/MAB/NOAA/mitos_genbank \
  --reference-match hierarchy \
  --bold-fasta /home/ark/MAB/NOAA/BOLD/prepared_fixed/coi.fasta \
  --bold-metadata /home/ark/MAB/NOAA/BOLD/prepared_fixed/metadata.tsv \
  --mitos-refdir /home/ark/MAB/NOAA/mitos_data \
  --mitos-refseqver refseq89m \
  --itsme-db /home/ark/databases/itsme_db \
  --sensitivity 2 --recovery-policy circle-first \
  --assembly-timeout 0 -t 32 -m 200 \
  -o /home/ark/MAB/NOAA/CA_intertidal/both_results_new
```

Use a new output directory for changed inputs/settings. `--only-sample W30877`
tests one sample. `--resume` reuses matching checkpoints with the same inputs
and settings; compaction limits which stages can be rerun from saved work.

## Choose a branch

| Choice | Inputs |
| --- | --- |
| `--pipeline both` | Paired reads, sample metadata, mitochondrial resources and ITSME database |
| `--pipeline mitolooper` | Same mitochondrial inputs; ITSME database is unnecessary |
| `--pipeline itsme` | Paired-read directory and ITSME database; no mitochondrial resources |

```bash
bash /home/ark/MAB/bin/Tortuga/pipeline_controller.sh \
  --pipeline itsme -i /home/ark/MAB/NOAA/CA_intertidal/raw_reads \
  --itsme-db /home/ark/databases/itsme_db --sensitivity 2 \
  -t 32 -m 200 -o /home/ark/MAB/NOAA/CA_intertidal/itsme_results_new
```

## Recovery order

The default mitochondrial policy tries NOVOPlasty, GetOrganelle, MitoFinder and
mtGrasp from reads. The first assessed circular candidate stops later
mitochondrial methods. ITSME still runs when requested.

Without a circle, optional metaSPAdes assembly and graph/contig recovery follow.
`--assembly-timeout 0` gives WGS no deadline. `--no-assembly` (alias
`--no-assemble`) skips this WGS fallback; initial recovery tools still assemble
reads internally. With no circle at the end, gene recovery ranks linear
candidates before length; `--linear-ranking length` reverses that priority.

## Paired and single reads

The current Tortuga interface discovers pairs and forwards original R1/R2 to
ITSME. It does not merge them or generate an additional unpaired stream.
Standalone ITSME v2 accepts a required pair plus optional `-s` additional single
reads (`-U` is an alias starting in 1.9.2). Single-read-only input is not supported.
Do not supply both merged reads and the original copies of those same reads.

See the [complete controller guide](controller.md) for reference matching,
annotation, acceptance settings, timeouts and output controls.
