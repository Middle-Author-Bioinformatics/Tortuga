"""Small, retained assembly evidence. No graph or sequence is invented."""
from __future__ import annotations

from collections import Counter
from pathlib import Path
import re


def sequence_health(sequence):
    sequence = sequence.upper()
    runs = [{'start': match.start()+1, 'end': match.end(), 'length': len(match[0])}
            for match in re.finditer('N+', sequence)]
    return {'length_bp': len(sequence), 'n_bp': sequence.count('N'),
            'n_percent': round(100*sequence.count('N')/len(sequence), 4) if sequence else 0,
            'n_runs': runs, 'longest_n_run_bp': max((r['length'] for r in runs), default=0),
            'other_ambiguous_bp': sum(base not in 'ACGTN' for base in sequence)}


def path_nodes(description):
    """GetOrganelle headers: >1 … path=12+,34-,12+ or >12+,34-,12+ …"""
    match = re.search(r'(?:^|\s)(?:path|nodes?)\s*[=:]\s*([^\s]+)', description, re.I)
    token = match[1] if match else description.split()[0] if description.split() else ''
    token = re.sub(r'\(circular\)$', '', token, flags=re.I)
    token = re.sub(r'^scaffold_\d+--', '', token)
    if not re.fullmatch(r'\d+[+-](?:[,;_]\d+[+-])*', token):
        return []
    return re.findall(r'(\d+)[+-]', token)


def getorganelle_audit(files):
    from Bio import SeqIO
    records = []
    for path in files:
        for record in SeqIO.parse(path, 'fasta'):
            nodes = path_nodes(record.description)
            records.append({'file': Path(path).name, 'header': record.description,
                            'length_bp': len(record.seq), 'node_path': nodes,
                            'repeated_nodes': sorted(node for node, count in Counter(nodes).items() if count > 1)})
    multiple = len(files) > 1
    repeated = any(record['repeated_nodes'] for record in records)
    # A missing node path is unknown, rather than proof of a simple path.
    assessed = bool(records) and all(record['node_path'] for record in records)
    return {'convoluted': True if multiple or repeated else False if assessed else None,
            'multiple_final_fastas': multiple, 'final_fasta_count': len(files),
            'record_count': len(records), 'repeated_nodes': repeated,
            'paths_assessed': assessed, 'records': records}


def log_excerpt(path, maximum=70):
    """Bounded native lines, not inferred biological conclusions."""
    selected = []
    pattern = re.compile(r'circular|contig|assembl|coverage|ambigu|gap|seed|extend|warning|error|overlap|hetero', re.I)
    with Path(path).open(errors='replace') as handle:
        for line in handle:
            if pattern.search(line):
                selected.append(line.strip()[:500])
                if len(selected) >= maximum:
                    break
    return selected


def recovery_log_files(folder, method):
    """Include NOVOPlasty's Log_*.txt and Extended log*.txt, never read FASTQs."""
    paths = []
    for path in sorted(Path(folder).rglob('*')):
        if path.is_file() and not path.is_symlink() and path.suffix.lower() in {'.log', '.txt', '.err'}:
            if method == 'novoplasty' and re.search(r'log|extend', path.name, re.I):
                paths.append(path)
    return paths


def selection_reason(summary):
    if summary.get('recovery_selection') == 'first_circular':
        return 'First circular assembly recovered.'
    if summary.get('recovery_selection') == 'best_linear':
        return ('Longest linear candidate; gene recovery breaks ties.' if summary.get('linear_ranking') == 'length'
                else 'Most expected genes recovered; length breaks ties.')
    return 'Selected by the saved acceptance policy.'
