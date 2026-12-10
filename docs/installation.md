# Install the software

These examples use the Belly paths. Substitute your own absolute paths on
another machine. Software and databases are separate setup steps.

## 1. Fetch Tortuga and ITSME

```bash
git clone https://github.com/Middle-Author-Bioinformatics/Tortuga.git /home/ark/MAB/bin/Tortuga
bash /home/ark/MAB/bin/Tortuga/install.sh
```

The installer clones missing ITSME into `/home/ark/MAB/bin/ITSME`. It reuses an
existing source checkout. Installing Conda packages alone does not fetch the
ITSME scripts. Commands use `bash`; no `chmod` step is required.

For existing clean Git installations:

```bash
git -C /home/ark/MAB/bin/Tortuga pull --ff-only
bash /home/ark/MAB/bin/Tortuga/install.sh --update-itsme
```

The update refuses tracked local edits. `--itsme-dir` selects another source
location; pass its `itsme.v2.sh` path with `--itsme-script` when running.

## 2. Prepare the execution environments

Reuse the Belly environments if they already work. New installations need an
environment containing the controller's Python/Biopython and ITSME tools:

```bash
mamba create -y -n itsme -c conda-forge -c bioconda \
  python=3.11 biopython bowtie2 samtools bcftools spades blast itsx bbmap \
  trimmomatic flash2 pigz seqkit fastp minimap2
```

The mitochondrial branch also needs its assemblers and MITOS. Reuse existing
environments first. The automatic priority order is documented in the
[Belly setup guide](belly-setup.md#automatic-choices-and-notes-about-alternatives).
Examples for missing environments:

```bash
mamba create -y -n getorganelle -c conda-forge -c bioconda getorganelle
mamba create -y -n mtgrasp -c conda-forge -c bioconda mtgrasp
mamba create -y -n mito-mitos2 -c conda-forge -c bioconda 'mitos>=2'
```

NOVOPlasty needs its Perl entry point and MitoFinder needs a working native or
container installation. An explicit command configuration can point to these.
See the [software configuration example](https://github.com/Middle-Author-Bioinformatics/Tortuga/blob/main/config.example.json).
The controller checks existing prefixes; it does not merge environments or
silently switch to another installation after a selected program fails.

## 3. Verify and prepare databases

```bash
bash /home/ark/MAB/bin/Tortuga/pipeline_controller.sh --version
bash /home/ark/MAB/bin/ITSME/itsme.v2.sh --version
```

To probe tool entry points from the Belly controller environment:

```bash
/home/ark/miniconda3/bin/conda run --no-capture-output \
  -p /home/ark/miniconda3/envs/itsme \
  python /home/ark/MAB/bin/Tortuga/check_tools.py --branch full \
  --itsme-script /home/ark/MAB/bin/ITSME/itsme.v2.sh \
  -o /home/ark/MAB/bin/Tortuga/tool_checks.json
```

A help probe checks launchability. It does not verify successful assembly or
database contents. Continue with [download and prepare databases](databases.md).
On another host, specify the actual `--env-root` and `--conda` prefixes.
