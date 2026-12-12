# Read the Docs setup

This repository uses the same MkDocs **readthedocs** theme and build approach as
MetaHopper. Navigation and search are built from Markdown. The website needs
neither Conda analysis tools nor biological reference data.

## Connect your account

After merging the documentation PR:

1. Sign in at [Read the Docs](https://app.readthedocs.org/) with your GitHub account.
2. Give its GitHub integration access to `Middle-Author-Bioinformatics/Tortuga`.
3. Choose **Add project**, select that repository and continue.
4. Use branch `main` and the root `.readthedocs.yaml` file; confirm that the file exists.
5. Build `latest` and check the build log, navigation and search.

The configuration is ready for import; it does not create your hosting account
or reserve a documentation URL. Once the project builds, add its actual URL to
the repository homepage and README, and set `site_url` in `mkdocs.yml`.
Subsequent builds follow the connected Git integration. See the official
[project import guide](https://docs.readthedocs.com/platform/stable/intro/add-project.html)
and [MkDocs deployment guide](https://docs.readthedocs.com/platform/stable/intro/mkdocs.html).

## Build locally

```bash
python3 -m venv .venv-docs
. .venv-docs/bin/activate
python -m pip install -r requirements-docs.txt
python tools/sync_docs.py --check
python -m mkdocs build --strict
python -m mkdocs serve
```

`site/` contains the generated website. GitHub Actions runs the same strict
build and retains an artifact; it does not publish to GitHub Pages. Documentation
hosting is separate from the portable `dashboard.html` produced by analysis.

## Keep the manual current

The focused installation, usage, results and troubleshooting pages live in
`docs/`. Existing operational guides remain maintained at the repository root;
`tools/sync_docs.py` mirrors them into MkDocs and rewrites local links. After
editing a root guide, run `python tools/sync_docs.py`. CI checks that those pages
match, avoiding two conflicting copies of database or controller instructions.

Document the purpose, prerequisites, command, outputs, interpretation and reuse
behavior of new features. Test command examples against the actual parser.
Never add private client reports, credentials or raw data to the public manual.
