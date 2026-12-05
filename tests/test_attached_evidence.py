import json
from pathlib import Path
import subprocess
import sys

import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from assembly_audit import getorganelle_audit, novoplasty_log_summary, path_nodes
import configure_belly
from dashboard_fixture import put
from test_pipeline import fixture, summary


def test_attached_mtgrasp_failure_shape_uses_relative_output_and_collects_versioned_final(fixture):
    fixture['argv'].remove('--keep-intermediates')
    code,events = fixture['run']({'mtgrasp':{'circular':True,'complete':True,'versioned':True,'reject_absolute_output':True}},
                               ['--recovery-policy','circle-first'])
    assert code == 0
    invocation = next(event for event in events if event['tool']=='mtgrasp')
    assert invocation['args'][invocation['args'].index('-o')+1] == 'output'
    assert Path(invocation['cwd']).is_absolute()
    assert Path(invocation['args'][invocation['args'].index('-r1')+1]).is_absolute()
    result = summary(fixture)
    assert result['best_method'] == 'mtgrasp' and result['annotation_ok']
    assert result['best_candidate']['source_file'].endswith('.final-mtgrasp_v1.1.8-assembly.fa')
    assert list((fixture['out']/'W30877/MitoLooper').glob('*.final-mtgrasp_v1.1.8-assembly.fa'))


def test_sean_merged_node_headers_and_missing_graph_nodes(tmp_path):
    fasta = put(tmp_path/'animal_mt.complete.graph1.1.path_sequence.fasta',
                '>scaffold_1--12_34+,9-,12_34+(circular)\nACGTSWNN\n')
    put(tmp_path/'animal_mt.complete.graph1.path_sequence.gfa','H\tVN:Z:1.0\nS\t12_34\tACG\nS\t9\t*\tLN:i:5\n')
    put(tmp_path/'animal_mt.complete.graph10.path_sequence.gfa','S\tbogus\tAAAA\n')
    put(tmp_path/'animal_mt.csv','EDGE\tlength\tloci\n12\t3\tcox1,nad2\n')
    audit = getorganelle_audit([fasta]); record = audit['records'][0]
    assert path_nodes('scaffold_1--12_34+,9-,12_34+(circular)') == ['12_34','9','12_34']
    assert audit['convoluted'] and record['repeated_nodes'] == ['12_34']
    assert audit['circular_scaffold_count'] == 1 and audit['total_bp'] == 8
    assert record['unique_node_bp_before_overlaps'] == 8 and record['missing_graph_nodes'] == []
    assert record['gc_percent'] == 50 and record['cox1_annotation'] is True
    fasta.write_text('>12_34+,404-\nAAAA\n')
    record = getorganelle_audit([fasta])['records'][0]
    assert record['missing_graph_nodes'] == ['404'] and record['unique_node_bp_before_overlaps'] is None


def test_novo_debug_counters_are_not_mistaken_for_final_contigs(tmp_path):
    log = put(tmp_path/'log_extended_test.txt',
        'Project name = Example\nGenome range = 120000-180000\nRead Length = 300\n'
        '300 READ_LENGTH\n300 POSITION\n551 READ_COUNT\n551 AVERAGE_COVERAGE\nOPTION5\n'
        '>1118173\nAAAA\nstop NOFORWARD\n'
        '------------Assembly 1 finished: Contigs are automatically merged in Merged_contigs file------------\n'
        '>Contig01+first\nACGTNN\n>Contig02+second\nGCR\n')
    result = novoplasty_log_summary(log)
    assert result['logged_final_contig_count'] == 2
    assert result['logged_final_contigs'][0]['n_bp'] == 2
    assert result['logged_final_contigs'][1]['other_ambiguous_bp'] == 1
    assert result['native_counters']['POSITION']['max'] == 300
    assert result['markers']['option'] == 1
    assert result['config']['read_length'] == '300'


def git(*args,cwd=None):
    return subprocess.run(['git',*args],cwd=cwd,text=True,capture_output=True,check=True)


def test_installer_fetches_separate_itsme_and_reuses_local_changes(tmp_path):
    origin = tmp_path/'origin'; origin.mkdir()
    git('init','--initial-branch=main',cwd=origin)
    put(origin/'itsme.v2.sh','#!/bin/bash\necho 1.9.1\n')
    git('add','.',cwd=origin)
    git('-c','user.name=Test','-c','user.email=test@example.invalid','commit','-m','initial',cwd=origin)
    root = tmp_path/'code with spaces'/'Tortuga'; root.mkdir(parents=True)
    installer = put(root/'install.sh',(Path(__file__).resolve().parents[1]/'install.sh').read_text())
    run = lambda *extra: subprocess.run(['bash',str(installer),'--itsme-url',str(origin),*extra],text=True,capture_output=True)
    first = run(); assert first.returncode == 0, first.stderr
    dependency = root.parent/'ITSME/itsme.v2.sh'
    assert dependency.is_file()
    dependency.write_text('local edit\n')
    assert run().returncode == 0 and dependency.read_text() == 'local edit\n'
    update = run('--update-itsme')
    assert update.returncode != 0 and 'local changes' in update.stderr
    assert dependency.read_text() == 'local edit\n'
    dependency.write_text((origin/'itsme.v2.sh').read_text())
    cache = put(dependency.parent/'__pycache__/local-cache','cache')
    assert run('--update-itsme').returncode == 0
    assert cache.read_text() == 'cache'


def test_installer_refuses_unrelated_existing_destination(tmp_path):
    root=tmp_path/'Tortuga'; root.mkdir()
    installer=put(root/'install.sh',(Path(__file__).resolve().parents[1]/'install.sh').read_text())
    keep=put(root.parent/'ITSME/unrelated.txt','keep me')
    result=subprocess.run(['bash',str(installer)],text=True,capture_output=True)
    assert result.returncode != 0 and 'nothing overwritten' in result.stderr
    assert keep.read_text() == 'keep me'


def test_default_itsme_finds_setup_sibling_then_legacy_fallback(tmp_path,monkeypatch):
    monkeypatch.setattr(configure_belly,'__file__',str(tmp_path/'Tortuga/configure_belly.py'))
    legacy = configure_belly.default_itsme_script()
    sibling = put(tmp_path/'ITSME/itsme.v2.sh','entry point')
    assert configure_belly.default_itsme_script() == sibling
    sibling.unlink()
    assert configure_belly.default_itsme_script() == legacy
