"""Gene and region sequences from the genome and gene models (conftest's toy genome: CHR_I, CHR_MT)."""
import pytest
from fastapi.testclient import TestClient

from gene_list import api, sequences


@pytest.fixture
def client(instance_extras):
    return TestClient(api.create_app([instance_extras]))


def seqs(client, genes, **kw):
    r = client.post('/sgd/api/sequences', json={'genes': genes, **kw})
    assert r.status_code == 200, r.text
    return r.json()


def by_symbol(res):
    return {s['symbol']: s for s in res['sequences']}


def test_config_lists_chromosomes_and_links(client):
    cfg = client.get('/sgd/api/config').json()
    assert cfg['chromosomes'] == [{'name': 'chrI', 'length': 48}, {'name': 'chrmt', 'length': 12}]
    assert '{loc}' in cfg['sequence_links']['jbrowse']


def test_genomic_runs_from_start_to_stop_codon_with_introns(client):
    s = by_symbol(seqs(client, ['SGD:S1', 'SGD:S4']))
    assert s['ATG1']['seq'] == 'ATGAAATTTGTATGTGGGTAA' and (s['ATG1']['start'], s['ATG1']['end']) == (11, 31)
    assert s['ATG1']['introns'] == 1
    assert s['ACT1']['seq'] == 'ATGTGGTGA' and s['ACT1']['strand'] == '-'      # the minus strand, read 5' to 3'


def test_flanks_follow_the_strand(client):
    s = by_symbol(seqs(client, ['SGD:S1', 'SGD:S4'], up=3, down=2))
    assert s['ATG1']['seq'] == 'CCC' + 'ATGAAATTTGTATGTGGGTAA' + 'CC' and s['ATG1']['start'] == 8
    # upstream of a minus-strand gene is to its right: chrI 46-48 (AAA), read as TTT; downstream 35-36 (CC) as GG
    assert s['ACT1']['seq'] == 'TTT' + 'ATGTGGTGA' + 'GG' and (s['ACT1']['start'], s['ACT1']['end']) == (35, 48)
    mt = by_symbol(seqs(client, ['SGD:S8'], up=5))['HHF1']
    assert mt['seq'] == 'ATGTGAATATAA' and mt['notes'] == ['flank stops at the end of chrmt']


def test_coding_and_protein(client):
    coding = by_symbol(seqs(client, ['SGD:S1', 'SGD:S4', 'SGD:S7'], kind='coding'))
    assert coding['ATG1']['seq'] == 'ATGAAATTTGGGTAA' and coding['ACT1']['seq'] == 'ATGTGGTGA'
    assert coding['TUB2']['seq'] == 'CCCCCC'          # its CDS names a parent the file lacks: YFL037W_...
    protein = by_symbol(seqs(client, ['SGD:S1', 'SGD:S4', 'SGD:S8'], kind='protein'))
    assert protein['ATG1']['seq'] == 'MKFG' and protein['ACT1']['seq'] == 'MW'
    assert protein['HHF1']['seq'] == 'MWM'            # yeast mitochondrial code: TGA is W, ATA is M


def test_pseudogenes_and_genes_without_sequence(client):
    res = seqs(client, ['SGD:S3', 'SGD:S5', 'SGD:S6'], kind='coding')
    assert by_symbol(res)['ATG17']['seq'] == 'ATGAAA' and by_symbol(res)['ATG17']['notes']
    # CDC28 has a gene model but no coding sequence; TUB1 has no gene model at all
    assert res['missing'] == [{'id': 'SGD:S5', 'symbol': 'CDC28', 'model': True},
                              {'id': 'SGD:S6', 'symbol': 'TUB1', 'model': False}]
    assert by_symbol(seqs(client, ['SGD:S5']))['CDC28']['seq'] == 'AAA'     # its genomic DNA is the feature


def test_reverse_complement(client):
    assert by_symbol(seqs(client, ['SGD:S4'], reverse=True))['ACT1']['seq'] == 'TCACCACAT'
    assert by_symbol(seqs(client, ['SGD:S4'], kind='protein', reverse=True))['ACT1']['seq'] == 'MW'


def test_region(client):
    def region(**kw):
        return client.post('/sgd/api/sequence-region', json=kw)
    r = region(chrom='chrI', start=11, end=19).json()
    assert r['seq'] == 'ATGAAATTT' and r['strand'] == '+'
    assert region(chrom='chrI', start=19, end=11).json()['seq'] == 'AAATTTCAT'      # end first: minus strand
    assert region(chrom='chrI', start=11, end=19, reverse=True).json()['strand'] == '-'
    assert region(chrom='chrI', start=40, end=900).json()['end'] == 48
    assert region(chrom='chrX', start=1, end=5).status_code == 422
    assert region(chrom='chrI', start=100, end=200).status_code == 422
    assert region(chrom='chrI', start=1, end=sequences.MAX_REGION + 1).status_code == 422


def test_bad_requests(client):
    assert client.post('/sgd/api/sequences', json={'genes': ['SGD:S1'], 'kind': 'rna'}).status_code == 422
    assert client.post('/sgd/api/sequences', json={'genes': ['SGD:S1'], 'up': 10**6}).status_code == 422


def test_species_without_a_genome(instance):
    c = TestClient(api.create_app([instance]))
    assert c.get('/sgd/api/config').json()['chromosomes'] == []
    assert c.post('/sgd/api/sequences', json={'genes': ['SGD:S1']}).status_code == 422


def test_translate():
    assert sequences.translate('ATGTGATAA') == 'M*'
    assert sequences.translate('ATGTGAATA', 3) == 'MWM'
    assert sequences.translate('ATGNNN') == 'MX'
