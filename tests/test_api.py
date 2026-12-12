"""The web API on the toy instance; SPELL is replaced by a stub."""
import pytest
from fastapi.testclient import TestClient

from gene_list import api


@pytest.fixture
def client(instance):
    return TestClient(api.create_app([instance]))


def test_config_and_pages(client):
    cfg = client.get('/sgd/api/config').json()
    assert cfg['release'] == '9.9.0' and cfg['gene_count'] == 8 and cfg['spell']
    assert client.get('/sgd/').status_code == 200
    assert client.get('/sgd', follow_redirects=False).headers['location'] == '/sgd/'
    assert 'SGD Gene List Analysis' in client.get('/').text
    assert client.get('/health/sgd').json() == {'ok': True} and client.get('/health/xx').status_code == 404


def test_resolve_table_and_downloads(client):
    res = client.post('/sgd/api/resolve', json={'text': 'ATG1\nATG13\nnope'}).json()
    assert [g['symbol'] for g in res['genes']] == ['ATG1', 'ATG13'] and res['unknown'] == ['nope']
    assert res['genes'][0]['url'] == 'https://www.yeastgenome.org/locus/S1'
    ids = [g['id'] for g in res['genes']]
    table = client.post('/sgd/api/table', json={'genes': ids, 'columns': ['symbol', 'bogus']}).json()
    assert [c['key'] for c in table['columns']] == ['id', 'symbol']
    tsv = client.post('/sgd/api/table', json={'all_genes': True, 'columns': ['symbol'], 'format': 'tsv'})
    assert tsv.text.splitlines()[0] == 'Gene ID\tGene symbol' and len(tsv.text.splitlines()) == 9
    ann = client.post('/sgd/api/annotations', json={'genes': ids, 'type': 'phenotype'})
    assert ann.headers['content-disposition'] == 'attachment; filename="sgd_phenotype.tsv"'
    assert client.post('/sgd/api/annotations', json={'genes': ids, 'type': 'x'}).status_code == 422


def test_enrichment_and_network(client):
    ids = ['SGD:S1', 'SGD:S2', 'SGD:S3']
    res = client.post('/sgd/api/enrichment', json={'genes': ids, 'categories': ['go_process'], 'fdr': 1}).json()
    assert res['results'][0]['terms'][0]['genes'][0] == {'id': 'SGD:S1', 'symbol': 'ATG1'}
    assert client.post('/sgd/api/enrichment', json={'genes': ids, 'categories': ['x']}).status_code == 422
    net = client.post('/sgd/api/network', json={'genes': ids}).json()
    assert len(net['nodes']) == 3 and net['edges']


def test_expression_asks_spell(client, monkeypatch):
    calls = []

    def fake(base, path, body=None):
        calls.append((base, path, body))
        if path == '/api/search':
            return {'query': [{'id': 11, 'mod_id': 'S1', 'standard': 'ATG1'}, {'id': 12, 'mod_id': 'S2',
                                                                              'standard': 'ATG13'}],
                    'datasets': [{'id': 5, 'title': 'Starvation', 'weight': 3.2}]}
        return {'dataset_id': 5, 'conditions': ['a'], 'rows': []}

    monkeypatch.setattr(api, 'spell_call', fake)
    res = client.post('/sgd/api/expression', json={'genes': ['SGD:S1', 'SGD:S2']}).json()
    assert res['query'][0] == {'spell_id': 11, 'gene_id': 'SGD:S1', 'symbol': 'ATG1'}
    assert res['datasets'][0]['title'] == 'Starvation'
    assert calls[0] == ('http://spell.test', '/api/search', {'genes': ['SGD:S1', 'SGD:S2'], 'limit': 1,
                                                             'datasets': 25})
    client.get('/sgd/api/expression/5?genes=11,12,x')
    assert calls[-1][1] == '/api/datasets/5/expression?genes=11,12'
    assert client.post('/sgd/api/expression', json={'genes': ['SGD:S1']}).status_code == 422


def test_term_search_and_genes(client):
    cfg = client.get('/sgd/api/config').json()
    assert [k['key'] for k in cfg['term_kinds']] == ['go', 'phenotype', 'disease']
    assert client.get('/sgd/api/terms', params={'kind': 'go', 'q': 'autophagy'}).json()['terms'][0]['id'] == \
        'GO:0006914'
    assert client.get('/sgd/api/terms', params={'kind': 'x', 'q': 'a'}).status_code == 422
    res = client.get('/sgd/api/term-genes', params={'kind': 'go', 'term': 'GO:0000045',
                                                    'evidence': 'experimental,bogus'}).json()
    assert res['term']['name'] == 'autophagosome assembly' and len(res['genes']) == 3
    assert client.get('/sgd/api/term-genes', params={'kind': 'go', 'term': 'GO:1'}).status_code == 404
