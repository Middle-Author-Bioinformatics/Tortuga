import json
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from assembly_audit import sequence_health, getorganelle_audit, path_nodes
from report_evidence import read_annotation, reverse_complement, taxonomy_agreement
from its_variants import pair_alignment, star_alignment, iupac_consensus, write_variants
from dashboard_fixture import make_demo, put
from test_pipeline import fixture, summary
from compact_outputs import compact_sample
import build_dashboard as dashboard


def test_n_runs_are_separate_from_other_ambiguity():
    health = sequence_health('AC'+'N'*65+'GNR')
    assert health['n_bp'] == 66 and health['longest_n_run_bp'] == 65
    assert health['other_ambiguous_bp'] == 1
    assert health['n_runs'] == [{'start':3,'end':67,'length':65},{'start':69,'end':69,'length':1}]


def test_getorganelle_flags_alternatives_repeats_and_unknowns(tmp_path):
    path = put(tmp_path/'animal_mt.complete.graph1.1.path_sequence.fasta', '>1 path=12+,34-,12-\nACGT\n')
    result = getorganelle_audit([path])
    assert result['convoluted'] is True and result['records'][0]['repeated_nodes'] == ['12']
    path.write_text('>12+,34-,56+\nACGT\n')
    assert getorganelle_audit([path])['convoluted'] is False
    alternative = put(tmp_path/'animal_mt.complete.graph1.2.path_sequence.fasta', '>other\nAAAA\n')
    assert getorganelle_audit([path,alternative])['convoluted'] is True
    assert getorganelle_audit([alternative])['convoluted'] is None
    assert getorganelle_audit([])['convoluted'] is None
    assert path_nodes('contig_1 length=4000') == []
    assert path_nodes('12+,34-,12-(circular)') == ['12','34','12']
    assert path_nodes('scaffold_1--12+,34-,12-') == ['12','34','12']


def test_getorganelle_nearly_complete_graph_is_closed_with_gaps_not_linear():
    from mito_pipeline import native_circular
    assert native_circular('getorganelle','animal_mt.nearly-complete.graph1.1.path_sequence.fasta','') == 'getorganelle_closed_graph_with_gaps'
    assert native_circular('getorganelle','animal_mt.scaffolds.graph1.1.path_sequence.fasta','') == 'not_established'


@pytest.mark.parametrize('strand', ['+','-'])
@pytest.mark.parametrize('labels', [True,False])
def test_split_circular_cds_popup_contains_both_ends_in_transcript_order(tmp_path,strand,labels):
    sequence = 'ACGTAGCATCGATTCGACTA'
    # Same CDS ID is allowed on multiple GFF rows. MITOS can also use -a/-b names.
    attrs_tail = 'ID=tail;Name=cox1_0-a' if labels else 'ID=c1;Name=cox1'
    attrs_head = 'ID=head;Name=cox1_0-b' if labels else 'ID=c1;Name=cox1'
    if strand == '-' and labels:
        attrs_tail, attrs_head = attrs_head, attrs_tail
    path = put(tmp_path/'result.gff',
        f'mt\tMITOS\tCDS\t1\t5\t.\t{strand}\t0\t{attrs_head}\n'
        f'mt\tMITOS\tCDS\t17\t20\t.\t{strand}\t0\t{attrs_tail}\n')
    result = read_annotation(path,20,circular=True,sequence=sequence)
    assert len(result['features']) == 1
    expected = sequence[16:]+sequence[:5]
    if strand == '-':
        expected = reverse_complement(expected)
    assert result['features'][0]['sequence'] == expected
    assert len(result['features'][0]['sequence']) == 9


def test_split_cds_does_not_collapse_distinct_gene_copies(tmp_path):
    path = put(tmp_path/'result.gff',
        'mt\tMITOS\tgene\t1\t3\t.\t+\t.\tName=cox1_0\n'
        'mt\tMITOS\tgene\t7\t9\t.\t+\t.\tName=cox1_1\n')
    assert len(read_annotation(path,12,circular=True,sequence='ACGT'*3)['features']) == 2


def test_match_rank_is_observed_and_missing_is_not_mismatch():
    expected = {'kingdom':'Animalia','family':'Veneridae','genus':'Tivela','species':'Tivela stultorum'}
    assert taxonomy_agreement(expected,'Tivela stultorum','Meretrix','Animalia;Veneridae;Meretrix')['status'] == 'non_match'
    genus = taxonomy_agreement(expected,'Tivela stultorum','Tivela','Animalia;Veneridae;Tivela')
    assert genus['status'] == 'match' and genus['rank'] == 'genus'
    species = taxonomy_agreement(expected,'Tivela stultorum','Tivela other','Animalia;Veneridae;Tivela;Tivela other')
    assert species['status'] == 'non_match' and species['rank'] == 'species'
    assert taxonomy_agreement(expected,'Tivela stultorum','')['status'] == 'unresolved'
    assert taxonomy_agreement({},'Tivela stultorum','Tivela stultorum')['rank'] == 'species'


def test_substitution_consensus_preserves_variant_sequences():
    variants = {'A':'ACGTACGT','B':'ACATGCGT','C':'ACGTACGT'}
    aligned = star_alignment(variants)
    assert aligned == variants
    assert iupac_consensus(aligned) == 'ACRT RCGT'.replace(' ','')
    assert variants['B'] == 'ACATGCGT'
    assert iupac_consensus({'a':'ACGN','b':'ACGT'}) == 'ACGN'


def test_indel_variants_have_alignment_without_misleading_iupac_consensus():
    variants = {'A':'ACGT'*30, 'B':'ACGT'*15+'G'+'ACGT'*15}
    aligned = star_alignment(variants)
    assert len({len(seq) for seq in aligned.values()}) == 1
    assert {name:seq.replace('-','') for name,seq in aligned.items()} == variants
    assert iupac_consensus(aligned) is None


def test_variants_compare_the_cassette_not_different_flank_lengths(tmp_path):
    from mito_pipeline import write_table
    root = make_demo(tmp_path/'results',samples=1)
    sample = root/'W30877'
    a = 'A'*300+'ACGT'*100+'T'*200
    b = 'C'*200+'ACGT'*50+'G'+'CGT'+'ACGT'*49+'G'*400
    c = 'A'*300+'TGCA'*100+'T'*200
    records = {'ITSME_BIN_001_NODE_1':a,'ITSME_LOCUS_000001':b,'different':c}
    put(sample/'ITSME/reported_loci.fasta',''.join('>'+name+'\n'+seq+'\n' for name,seq in records.items()))
    rows = []
    for name,seq,start in [(list(records)[0],a,301),(list(records)[1],b,201),('different',c,301)]:
        rows.append({'contig':name,'locus_type':'COMPLETE_DUAL_ANCHOR','length_bp':len(seq),
                     'ITS1_coordinates':f'{start}-{start+149}','5.8S_coordinates':f'{start+150}-{start+249}',
                     'ITS2_coordinates':f'{start+250}-{start+399}','taxonomy_status':'PASS_taxonomically_coherent',
                     'consensus_taxonomy':'Metazoa; Siphonophorae'})
    write_table(sample/'ITSME/master_summary.csv',rows,delimiter=',')
    before = (sample/'ITSME/reported_loci.fasta').read_bytes()
    result = write_variants(sample, json.loads((sample/'final/summary.json').read_text()))
    assert len(result['groups']) == 2 and result['groups'][0]['distinct_sequences'] == 2
    assert result['groups'][0]['polymorphic_columns'] == 1
    assert (sample/'ITSME/reported_loci.fasta').read_bytes() == before


def test_novo_evidence_and_health_survive_compaction_and_circle_still_stops(fixture):
    code,events = fixture['run']({'novoplasty':{'circular':True,'complete':False,'n_bp':66,'native_log':True}},
                               ['--recovery-policy','circle-first'])
    assert code == 0
    result = summary(fixture)
    assert result['n_bp'] == 66 and result['fragment_count'] == 1
    assert 'getorganelle' not in [event['tool'] for event in events]
    sample = fixture['out']/'W30877'
    data = dashboard.build_data(fixture['out'])['samples'][0]
    assert data['mito']['health']['n_bp'] == 66
    assert data['mito']['header'].startswith('candidate')
    assert data['mito']['selection_reason'] == 'First circular assembly recovered.'
    assert 'Seed extension' in data['mito']['log_excerpt']
    assert any('Circular candidate' in stage.get('reason','') for stage in data['stages'])
    assert any(stage['stage']=='getorganelle' and 'Circular' in stage['reason'] for stage in data['stages'])


def test_mtgrasp_receives_selected_mitos_directory_as_one_argument(fixture,tmp_path):
    config = Path(fixture['argv'][fixture['argv'].index('--config')+1])
    content = json.loads(config.read_text())
    old = content['commands']['mitos2']
    entry = put(tmp_path/'mitos env/bin/runmitos.py',
        'import runpy, sys\n'
        f'sys.argv = {old[1:]!r} + sys.argv[1:]\n'
        f'runpy.run_path({old[1]!r}, run_name="__main__")\n')
    content['commands']['mitos2'] = [sys.executable,str(entry)]
    config.write_text(json.dumps(content))
    code,events = fixture['run']({'mtgrasp':{'circular':True,'complete':True}},['--recovery-policy','circle-first'])
    assert code == 0
    command = next(event['args'] for event in events if event['tool']=='mtgrasp')
    assert command[command.index('-mp')+1] == str(entry.parent)
    assert summary(fixture)['best_method'] == 'mtgrasp'


def test_variant_reporting_refuses_linked_branch_output(tmp_path):
    sample = tmp_path/'sample'; sample.mkdir()
    outside = tmp_path/'outside'; outside.mkdir()
    (sample/'ITSME').symlink_to(outside, target_is_directory=True)
    with pytest.raises(ValueError,match='linked'):
        write_variants(sample,{})
    assert not list(outside.iterdir())
