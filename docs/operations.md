# Refresh, annotation and cleanup

## Update the report from retained results

```bash
bash /home/ark/MAB/bin/Tortuga/refresh_reports.sh \
  /home/ark/MAB/NOAA/CA_intertidal/both_results_v250_circle_test

bash /home/ark/MAB/bin/Tortuga/build_dashboard.sh \
  /home/ark/MAB/NOAA/CA_intertidal/both_results_v250_circle_test \
  --bold-metadata /home/ark/MAB/NOAA/BOLD/prepared_fixed/metadata.tsv
```

Report refresh writes saved-data summaries and compatible ITS variant alignments.
Dashboard rebuilding reads retained evidence. These commands do not repeat
assembly, BOLD searching or MITOS. Move the whole results directory when sharing
the report so relative download links keep working.

## Annotate saved mitochondrial candidates

```bash
bash /home/ark/MAB/bin/Tortuga/annotate_existing.sh \
  /home/ark/MAB/NOAA/CA_intertidal/both_results_v250_circle_test
```

Add `--recheck-bold` only when the COI search/target decision should be repeated.
Unchanged successful annotations can be reused. Read the
[controller guide](controller.md#annotation-and-bold-validation-230) before
changing thresholds or forcing an annotation attempt.

## Storage and running jobs

Compact cleanup is the default. Retain intermediates explicitly when debugging
or benchmarking; a later HTML rebuild cannot restore deleted source graphs,
discarded graph paths or an extended log that was never generated.

```bash
bash /home/ark/MAB/bin/Tortuga/compact_outputs.sh \
  /home/ark/MAB/NOAA/CA_intertidal/both_results_v250_circle_test
```

Cleanup and report-changing helpers respect the active-run lock. Do not bypass
it while a run is writing output. See [cleanup controls](controller.md#compact-outputs-by-default-210)
and [validation](validation.md) for scope and retained-file checks.
