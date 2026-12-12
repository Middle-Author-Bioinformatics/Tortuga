"""Keep existing operational guides and their MkDocs pages in sync."""
from pathlib import Path
import argparse
import re

ROOT = Path(__file__).resolve().parents[1]
PAGES = {'DATABASES.md':'databases.md','BELLY_SETUP.md':'belly-setup.md',
         'DASHBOARD.md':'dashboard.md','ASSEMBLY_EVIDENCE.md':'assembly-evidence.md',
         'REFERENCE_SELECTION.md':'reference-selection.md','CONTROLLER.md':'controller.md',
         'VALIDATION.md':'validation.md','CHANGELOG.md':'releases.md'}


def render(source):
    text = (ROOT/source).read_text()
    def link(match):
        label, destination = match.groups()
        path, separator, fragment = destination.partition('#')
        if path in PAGES:
            destination = PAGES[path]+(separator+fragment if separator else '')
        elif path == 'README.md':
            destination = 'index.md'
        elif not (path.startswith(('https:','http:','mailto:','#')) or not path):
            destination = 'https://github.com/Middle-Author-Bioinformatics/Tortuga/blob/main/'+destination
        return '['+label+']('+destination+')'
    return re.sub(r'\[([^\]]+)\]\(([^)\s]+)\)',link,text)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true')
    args = parser.parse_args()
    stale = []
    for source, target in PAGES.items():
        path = ROOT/'docs'/target; expected = render(source)
        if args.check:
            if not path.is_file() or path.read_text() != expected:
                stale.append(target)
        else:
            path.parent.mkdir(parents=True,exist_ok=True); path.write_text(expected)
    if stale:
        parser.exit(1,'Stale documentation: '+', '.join(stale)+'. Run python tools/sync_docs.py.\n')


if __name__ == '__main__':
    main()
