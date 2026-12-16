"""The chromosome map: the physical map from the gene file's coordinates (conftest: the toy genes on chrI at
100 * i) and WormBase's genetic map from SimpleMine (conftest's toy SimpleMine file: ATG1 at VII -1.5 +/- 0.0)."""
import pytest
from fastapi.testclient import TestClient

from gene_list import api, chromosomes


@pytest.fixture(autouse=True)
def few_genes(monkeypatch):
    monkeypatch.setattr(chromosomes, 'MIN_GENES', 1)       # the toy chromosomes have only a few genes
    monkeypatch.setattr(chromosomes, '_loaded', {})


def chrom_map(client, genes, kind):
    return client.post('/sgd/api/chromosome-map', json={'genes': genes, 'kind': kind})


def test_chromosome_order():
    def ordered(names, roman):
        return sorted(names, key=lambda c: chromosomes.order(c, roman))
    assert ordered(['chrIV', 'chrI', 'chrXVI', 'chrX', 'chrmt', 'chrIX'], True) == \
        ['chrI', 'chrIV', 'chrIX', 'chrX', 'chrXVI', 'chrmt']
    assert ordered(['X', 'IV', 'I', 'MtDNA', 'V'], True) == ['I', 'IV', 'V', 'X', 'MtDNA']
    assert ordered(['X', '10', '2', 'MT', 'Y', '1'], False) == ['1', '2', '10', 'X', 'Y', 'MT']
    assert ordered(['3R', 'X', '2L', '4', '2R', 'mitochondrion_genome'], False) == \
        ['2L', '2R', '3R', '4', 'X', 'mitochondrion_genome']
    assert ordered(['Chr2S', 'Chr1S', 'Chr1L', 'Chr10'], False) == ['Chr1L', 'Chr1S', 'Chr2S', 'Chr10']
    assert chromosomes.SCAFFOLD.match('Sca33') and chromosomes.SCAFFOLD.match('211000022278279')
    assert not chromosomes.SCAFFOLD.match('chrIV')


def test_physical_map(instance):
    client = TestClient(api.create_app([instance]))
    assert client.get('/sgd/api/config').json()['chromosome_maps'] == ['physical']
    r = chrom_map(client, ['SGD:S1', 'SGD:S4'], 'physical')
    assert r.status_code == 200, r.text
    j = r.json()
    assert (j['unit'], [c['name'] for c in j['chromosomes']]) == ('Mb', ['chrI'])
    g = {x['symbol']: x for x in j['genes']}
    assert g['ATG1']['chrom'] == 'chrI' and g['ATG1']['start'] == 100 and g['ATG1']['url']
    assert j['chromosomes'][0]['start'] == 0 and j['chromosomes'][0]['end'] >= g['ACT1']['end'] / 1e6
    assert chrom_map(client, ['SGD:S1'], 'genetic').status_code == 422           # no genetic map here
    assert chrom_map(client, ['SGD:S1'], 'bogus').status_code == 422


def test_genetic_map_from_simplemine(instance_extras):
    client = TestClient(api.create_app([instance_extras]))
    assert client.get('/sgd/api/config').json()['chromosome_maps'] == ['physical', 'genetic']
    j = chrom_map(client, ['SGD:S1', 'SGD:S2'], 'genetic').json()
    assert j['unit'] == 'cM' and [c['name'] for c in j['chromosomes']] == ['VII']
    assert [(g['symbol'], g['chrom'], g['position'], g['error']) for g in j['genes']] == [('ATG1', 'VII', -1.5, 0.0)]
    assert [g['symbol'] for g in j['missing']] == ['ATG13']           # N.A. in SimpleMine


def test_genes_on_scaffolds_are_listed_apart(instance, monkeypatch):
    monkeypatch.setattr(chromosomes, 'SCAFFOLD', chromosomes.re.compile(r'^chrI$'))
    j = chrom_map(TestClient(api.create_app([instance])), ['SGD:S1'], 'physical').json()
    assert j['chromosomes'] == [] and [g['symbol'] for g in j['elsewhere']] == ['ATG1']
