"""Pattern matching as SGD's PatMatch (gene_list.patmatch), on conftest's toy genome (CHR_I, CHR_MT, W303)."""
import pytest
from fastapi.testclient import TestClient

from gene_list import api, patmatch
from gene_list.patmatch import Records, compile_pattern, search, translate


@pytest.fixture
def client(instance_extras):
    return TestClient(api.create_app([instance_extras]))


def test_translate_takes_patmatch_syntax():
    assert translate('ELVIS', 'protein') == ('(?:ELVIS)', True, 5)
    assert translate('sjgo>', 'protein')[0] == '(?:S[ACFGILMVWY]G[DEHKNQRST])$'      # J, O; any case
    assert translate('(YDXXX){2,}', 'protein')[0] == '(?:(?:YD...){2,})'
    assert translate('L{3,5}X{5}DGO', 'protein')[0] == '(?:L{3,5}.{5}DG[DEHKNQRST])'
    assert translate('<ATGX{6,10}RTTRTT', 'dna')[0] == '^(?:ATG.{6,10}[AG]TT[AG]TT)'
    assert translate('[RY]N{,3}acgu', 'dna')[0] == '(?:[AGCT].{0,3}ACGT)'            # codes in [ ], U is T
    assert translate('NDBB...[VILM]Z[DE]...[^PG]', 'protein')[0].endswith('[^PG])')
    assert translate('TATAWAWR', 'dna')[1:] == (False, 8)
    for bad, kind in [('AC', 'dna'), ('ACGE', 'dna'), ('AC<GT', 'dna'), ('[ACG', 'dna'), ('AC{x}GT', 'dna'),
                      ('MUST', 'protein'), ('A|C|G', 'dna')]:
        with pytest.raises(ValueError):
            translate(bad, kind)


def test_mismatches_need_plain_patterns_as_on_sgd():
    rx, variable = compile_pattern('ACGGCGTA', 'dna', 1, 's')
    assert variable and rx.pattern == '(?:ACGGCGTA){s<=1,e<=1}'
    assert compile_pattern('ACGGCGTA', 'dna')[1] is False            # exact, fixed length
    assert compile_pattern('L{3,5}DG', 'protein')[1] is True         # a repeat range: hits are the shortest
    with pytest.raises(ValueError, match='plain'):
        compile_pattern('ACGRCG', 'dna', 1)
    with pytest.raises(ValueError, match='at least 7'):
        compile_pattern('ACGGCG', 'dna', 3)


def recs(*seqs, kind='dna'):
    return Records([('s%d' % i, s, {'gene': 'g%d' % i}) for i, s in enumerate(seqs)], kind)


def hits(seqs, pattern, kind='dna', mismatches=0, **kw):
    rx, shortest = compile_pattern(pattern, kind, mismatches)
    return [(h['name'], h['start'], h['end'], h['strand'], h['match'])
            for h in search(recs(*seqs, kind=kind), rx, shortest=shortest, **kw)['hits']]


def test_search_finds_both_strands_without_overlaps():
    # GAATTC is its own reverse complement: found on both strands; the match shown as the dataset has it
    assert hits(['AAGAATTCAA'], 'GAATTC') == [('s0', 3, 8, '+', 'GAATTC'), ('s0', 3, 8, '-', 'GAATTC')]
    assert hits(['AAGAATTCAA'], 'GAATTC', strand='dataset') == [('s0', 3, 8, '+', 'GAATTC')]
    # CTTATCTTATC: GATAAG twice on the reverse strand, overlapping; nrgrep keeps the first on the top strand
    assert hits(['CTTATCTTATC'], 'GATAAG') == [('s0', 1, 6, '-', 'CTTATC')]
    assert hits(['GATAAGATAAG'], 'GATAAG') == [('s0', 1, 6, '+', 'GATAAG')]
    # < and > hold each strand's own 5' and 3' ends
    assert hits(['ATGCCCCAT'], '<ATG') == [('s0', 1, 3, '+', 'ATG'), ('s0', 7, 9, '-', 'CAT')]
    assert hits(['ATGCCCCAT'], 'CAT>', strand='dataset') == [('s0', 7, 9, '+', 'CAT')]


def test_search_reports_the_shortest_match_as_nrgrep_does():
    # L{3,5}: the shortest that fits; with a mismatch, of two equally good ends the earlier
    assert hits(['QLLLLLDGQ'], 'L{3,5}DG', 'protein') == [('s0', 4, 8, '+', 'LLLDG')]
    assert hits(['AAGLFGAA'], 'GLFGQ', 'protein', 1) == [('s0', 3, 6, '+', 'GLFG')]


def test_search_stops_at_max_hits_and_can_keep_to_genes():
    rx, _ = compile_pattern('ACG', 'dna')
    r = search(recs('ACGTACGT', 'ACGAACG', 'TTTT'), rx, strand='dataset', max_hits=3)
    assert len(r['hits']) == 3 and r['stopped'] == 'hits'
    r = search(recs('ACGTACGT', 'ACGAACG', 'TTTT'), rx, strand='dataset', only={'g1', 'g2'})
    assert [h['name'] for h in r['hits']] == ['s1', 's1'] and r['searched'] == 2 and not r['stopped']


def test_sgd_dataset_names():
    strains = ['W303', 'X2180-1A']
    assert patmatch.sgd_dataset('orf_pep', strains) == ('S288C', 'orf_pep')
    assert patmatch.sgd_dataset('NotFeature.dna', strains) == ('S288C', 'NotFeature')
    assert patmatch.sgd_dataset('W303_JRIU00000000_SGD_cds', strains) == ('W303', 'cds')
    assert patmatch.sgd_dataset('X2180-1A_SGD_2015_JRIZ00000000', strains) == ('X2180-1A', 'genome')
    assert patmatch.sgd_dataset('yeast_nrpep', strains) is None


def pm(client, **kw):
    return client.post('/sgd/api/patmatch', json=kw)


def test_patmatch_datasets_from_the_genome_and_gene_models(client):
    assert {d['key'] for d in client.get('/sgd/api/config').json()['patmatch']['reference']} >= {'orf_pep',
                                                                                                 'NotFeature'}
    # ATG1's protein (ATG AAA TTT GGG TAA): MKFG; a hit links to the gene
    r = pm(client, pattern='mkfg', kind='pep', dataset='orf_pep').json()
    assert [(h['systematic'], h['start'], h['end']) for h in r['hits']] == [('YGL180W', 1, 4)]
    assert r['hits'][0]['url'].endswith('S1')
    assert (r['hits'][0]['before'], r['hits'][0]['after']) == ('', '')        # a hit with its context: none here
    h = pm(client, pattern='AAATTT', kind='dna', dataset='genoSc', strand='dataset').json()['hits'][0]
    assert (h['before'], h['match'], h['after']) == ('CCCCCCCCCCATG', 'AAATTT', 'GTATGTGGGTAACCC')
    # ACT1 is on the minus strand at 37-45 (ATGTGGTGA): found on the reverse strand of the genome
    h = pm(client, pattern='ATGTGGTGA', kind='dna', dataset='genoSc.dna').json()['hits']
    assert [(x['name'], x['strand'], x['start'], x['end'], x['match']) for x in h] == [
        ('chrI', '-', 37, 45, 'TCACCACAT')]
    # genomic DNA with flanks keeps its place on the chromosome (the toy chrI is within every ORF's 1 kb)
    h = pm(client, pattern='GTATGT', kind='dna', dataset='orf_genomic_1000', strand='dataset',
           genes=['SGD:S1']).json()['hits']
    assert [(x['systematic'], x['chrom'], x['chrom_start'], x['chrom_end']) for x in h] == [
        ('YGL180W', 'chrI', 20, 25)]


def test_patmatch_between_features_and_strains(client):
    # SGD's features cover 11-31 (YGL180W) and 37-45 (YFL039C): the DNA between them is 1-10, 32-36, 46-48 and
    # chrmt, named by the features' systematic names as SGD names them
    r = pm(client, pattern='CCCCC', kind='dna', dataset='NotFeature', strand='dataset').json()
    assert [(h['name'], h['chrom_start'], h['between']) for h in r['hits']] == [
        ('chrI:1-10', 1, [None, 'YGL180W']), ('chrI:1-10', 6, [None, 'YGL180W']),
        ('chrI:32-36', 32, ['YGL180W', 'YFL039C'])]
    assert r['searched'] == 4
    # W303's ATG1 has no intron: ATGAAATTTTAA, MKF
    r = pm(client, pattern='MKF', kind='pep', dataset='W303_JRIU00000000_SGD_pep').json()
    assert (r['strain'], r['dataset'], [h['systematic'] for h in r['hits']]) == ('W303', 'pep', ['YGL180W'])
    assert pm(client, pattern='MKF', kind='pep', dataset='pep', strain='W303', genes=['SGD:S4']).json()['hits'] == []


def test_patmatch_rejects_what_it_cannot_do(client):
    assert pm(client, pattern='AC', kind='dna', dataset='genoSc').status_code == 422
    assert pm(client, pattern='ACGT', kind='dna', dataset='orf_pep').status_code == 422          # a DNA pattern
    assert pm(client, pattern='ACGT', kind='dna', dataset='yeast_gb').status_code == 422         # not here
    assert pm(client, pattern='ACGT', kind='dna', dataset='genoSc', genes=['SGD:S1']).status_code == 422
    assert pm(client, pattern='ACGRT', kind='dna', dataset='genoSc', mismatches=1).status_code == 422


def test_patmatch_sequence_shows_one_whole_sequence(client):
    # by its name in the dataset, or for a gene dataset by the gene's name (SGD's links: seqname=YGL180W)
    s = client.post('/sgd/api/patmatch/sequence', json={'dataset': 'orf_pep', 'name': 'YGL180W'}).json()
    assert (s['name'], s['seq'], s['symbol'], s['kind']) == ('SGD:S1', 'MKFG', 'ATG1', 'protein')
    s = client.post('/sgd/api/patmatch/sequence', json={'dataset': 'NotFeature.dna', 'name': 'chrI:32-36'}).json()
    assert (s['seq'], s['between']) == ('CCCCC', ['YGL180W', 'YFL039C'])
    assert client.post('/sgd/api/patmatch/sequence', json={'dataset': 'orf_pep', 'name': 'nope'}).status_code == 404
