"""The web API on the toy instance; SPELL is replaced by a stub."""
import urllib.parse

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
    assert client.get('/sgd', follow_redirects=False).headers['location'] == 'sgd/'     # relative: works under a prefix
    assert '<title>Gene List Explorer</title>' in client.get('/').text
    assert 'Where the data comes from' in client.get('/data-sources').text
    assert 'how the tools work' in client.get('/tools').text
    assert all('analytics.js' in client.get(u).text for u in ('/', '/sgd/', '/data-sources', '/tools'))
    assert 'G-H3F65KGJDR' in client.get('/static/analytics.js').text     # Alliance GA4, www only
    assert client.get('/health/sgd').json() == {'ok': True} and client.get('/health/xx').status_code == 404
    # app.js is checked again on every load, so a deploy reaches browsers at once
    js = client.get('/static/app.js')
    assert js.headers['cache-control'] == 'no-cache'
    again = client.get('/static/app.js', headers={'If-None-Match': js.headers['etag']})
    assert again.status_code == 304 and again.headers['cache-control'] == 'no-cache'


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
    spell_ids = {'S1': 11, 'S2': 12, 'S3': 13, 'S4': 14}

    def fake(base, path, body=None):
        calls.append((base, path, body))
        if path == '/api/search':
            return {'query': [{'id': spell_ids[g.split(':')[1]], 'mod_id': g.split(':')[1], 'standard': g}
                              for g in body['genes']],
                    'datasets': [{'id': 5, 'title': 'Starvation', 'weight': 3.2}]}
        if path.startswith('/api/genes/lookup'):
            names = urllib.parse.unquote(path.split('q=')[1]).split(',')
            return {'genes': [{'id': spell_ids[n], 'mod_id': n, 'standard': n}
                              for n in names if n != 'S4']}             # S4 is not in SPELL
        ids = path.split('genes=')[1].split(',')
        return {'dataset_id': 5, 'conditions': ['a'], 'rows': [{'gene_id': int(i), 'values': [0.0]} for i in ids]}

    monkeypatch.setattr(api, 'spell_call', fake)
    monkeypatch.setattr(api, 'SPELL_MAX_GENES', 2)
    monkeypatch.setattr(api, 'URL_GENES', 2)
    res = client.post('/sgd/api/expression', json={'genes': ['SGD:S1', 'SGD:S2', 'SGD:S3', 'SGD:S4']}).json()
    assert calls[0] == ('http://spell.test', '/api/search', {'genes': ['SGD:S1', 'SGD:S2'], 'limit': 1,
                                                             'datasets': 25})
    assert [(q['gene_id'], q['searched']) for q in res['query']] == \
        [('SGD:S1', True), ('SGD:S2', True), ('SGD:S3', False)]
    assert res['not_searched'] == ['ATG17', 'ACT1']
    assert res['not_in_spell'] == ['ACT1'] and res['datasets'][0]['title'] == 'Starvation'
    values = client.post('/sgd/api/expression/5', json={'spell_ids': [11, 12, 13]}).json()
    assert [r['gene_id'] for r in values['rows']] == [11, 12, 13]           # two requests of at most 2 genes
    assert [c[1] for c in calls[-2:]] == ['/api/datasets/5/expression?genes=11,12',
                                          '/api/datasets/5/expression?genes=13']
    assert client.post('/sgd/api/expression', json={'genes': ['SGD:S1']}).status_code == 422


def test_term_search_and_genes(client):
    cfg = client.get('/sgd/api/config').json()
    assert [k['key'] for k in cfg['term_kinds']] == ['go', 'phenotype', 'disease']
    assert client.get('/sgd/api/terms', params={'kind': 'go', 'q': 'autophagy'}).json()['terms'][0]['id'] == \
        'GO:0006914'
    assert client.get('/sgd/api/terms', params={'kind': 'x', 'q': 'a'}).status_code == 422
    # exact synonyms find their term (and say which synonym matched); a name ranks before a synonym as good
    hits = client.get('/sgd/api/terms', params={'kind': 'go', 'q': 'autophagy'}).json()['terms']
    assert [(t['id'], t.get('synonym')) for t in hits[:2]] == [('GO:0006914', None), ('GO:0000045', 'autophagy')]
    hits = client.get('/sgd/api/terms', params={'kind': 'disease', 'q': 'malignant'}).json()['terms']
    assert [(t['id'], t['name'], t['synonym'], t['genes']) for t in hits] == \
        [('DOID:162', 'cancer', 'malignant neoplasm', 1)]
    assert 'synonym' not in client.get('/sgd/api/terms', params={'kind': 'disease', 'q': 'cancer'}).json()['terms'][0]
    # other scopes (RELATED, NARROW) are not the same term; LIKE's wildcards match only themselves
    for q in ('tumour', 'PAS formation', 'v%le', 'vacuole_formation'):
        assert client.get('/sgd/api/terms', params={'kind': 'go' if 'a' in q else 'disease', 'q': q}).json() == \
            {'terms': []}, q
    res = client.get('/sgd/api/term-genes', params={'kind': 'go', 'term': 'GO:0000045',
                                                    'evidence': 'experimental,bogus'}).json()
    assert res['term']['name'] == 'autophagosome assembly' and len(res['genes']) == 3
    assert client.get('/sgd/api/term-genes', params={'kind': 'go', 'term': 'GO:1'}).status_code == 404


def test_table_follows_the_input_rows(client):
    res = client.post('/sgd/api/resolve', json={'text': 'ATG1 nope ATG1 ACT1', 'keep_duplicates': True}).json()
    table = client.post('/sgd/api/table', json={'rows': res['rows'], 'columns': ['symbol']}).json()
    assert [c['key'] for c in table['columns']] == ['input', 'id', 'symbol']
    assert [(r['input'], r['id'], r['symbol']) for r in table['rows']] == [
        ('ATG1', 'SGD:S1', 'ATG1'), ('nope', 'not found', ''), ('ATG1', 'SGD:S1', 'ATG1'), ('ACT1', 'SGD:S4', 'ACT1')]
    tsv = client.post('/sgd/api/table', json={'rows': res['rows'], 'columns': ['symbol'], 'format': 'tsv'}).text
    assert tsv.splitlines()[:3] == ['Your input\tGene ID\tGene symbol', 'ATG1\tSGD:S1\tATG1', 'nope\tnot found\t']


@pytest.fixture
def two_species(instance, tmp_path):
    """The toy SGD instance and a copy of it as a second species ('other', with its own name and species)."""
    import shutil
    other = str(tmp_path / 'other')
    shutil.copytree(instance, other, symlinks=True)
    toml = open(other + '/mod.toml').read().replace('key = "sgd"', 'key = "other"').replace(
        'name = "SGD"', 'name = "Other"').replace('species = "Saccharomyces cerevisiae"', 'species = "Other species"')
    open(other + '/mod.toml', 'w').write(toml)
    return TestClient(api.create_app([other, instance]))


def test_landing_and_species_list(two_species):
    assert two_species.get('/').status_code == 200
    info = two_species.get('/api/species').json()
    assert [s['key'] for s in info['species']] == ['sgd', 'other']       # MOD_ORDER first, others after
    assert info['species'][0]['genes'] == 8 and 'ATG1' in info['species'][0]['example']
    kinds = [k['key'] for k in info['species'][0]['term_kinds']]       # the landing page's "start from" buttons
    assert kinds[:3] == ['go', 'phenotype', 'disease']
    assert ('id', 'Gene ID', 'Identifiers') in [tuple(c) for c in info['columns']]


def test_any_species_resolve_and_table(two_species):
    res = two_species.post('/api/any/resolve', json={'text': 'ATG1 nope SHARED Atg1'}).json()
    assert [(r['input'], r['mod'], r['status']) for r in res['rows']] == [
        ('ATG1', 'sgd', 'matched'), ('ATG1', 'other', 'matched'), ('nope', None, 'not found'),
        ('SHARED', None, 'matches 2 genes in SGD; matches 2 genes in Other')]
    assert res['counts'] == {'sgd': 1, 'other': 1} and res['unknown'] == ['nope', 'SHARED']     # Atg1 = ATG1
    cs = two_species.post('/api/any/resolve', json={'text': 'ATG1 Atg1', 'case_sensitive': True}).json()
    assert [r['input'] for r in cs['rows'] if r['mod']] == ['ATG1', 'ATG1']        # Atg1 is not ATG1
    table = two_species.post('/api/any/table', json={'rows': res['rows'], 'columns': ['symbol']}).json()
    assert [c['key'] for c in table['columns']] == ['input', 'id', 'species', 'symbol']
    assert [(r['species'], r['id']) for r in table['rows']] == [
        ('Saccharomyces cerevisiae', 'SGD:S1'), ('Other species', 'SGD:S1'), ('', 'not found'),
        ('', 'matches 2 genes in SGD; matches 2 genes in Other')]
    assert table['urls']['sgd|SGD:S1'] == 'https://www.yeastgenome.org/locus/S1'
    tsv = two_species.post('/api/any/table', json={'rows': res['rows'], 'columns': ['symbol'],
                                                     'format': 'tsv'}).text.splitlines()
    assert tsv[0] == 'Your input\tGene ID\tSpecies\tGene symbol'
    assert tsv[1] == 'ATG1\tSGD:S1\tSaccharomyces cerevisiae\tATG1'


def test_case_sensitive_resolve(client):
    assert client.post('/sgd/api/resolve', json={'text': 'atg1 ATG1', 'case_sensitive': True}).json()['unknown'] == \
        ['atg1']


def test_orthologs(client):
    assert client.get('/sgd/api/config').json()['ortholog_species'] == ['Homo sapiens']
    res = client.post('/sgd/api/orthologs', json={'genes': ['SGD:S1', 'SGD:S5'], 'species': 'Homo sapiens',
                                                  'level': 'best_reverse'}).json()
    assert [r['ortholog_id'] for r in res['rows']] == ['HGNC:12558', 'HGNC:1771']
    assert client.post('/sgd/api/orthologs', json={'genes': ['SGD:S1'], 'species': 'Homo sapiens',
                                                   'level': 'bogus'}).status_code == 422


def test_browse_and_phenotype_qualifier(client):
    cfg = client.get('/sgd/api/config').json()
    assert 'phenotype' in cfg['browse_kinds'] and cfg['phenotype_qualifiers'] == ['decreased']
    top = client.get('/sgd/api/term-children?kind=phenotype').json()['terms']
    below = client.get('/sgd/api/term-children', params={'kind': 'phenotype', 'term': top[0]['id']}).json()['terms']
    assert 'resistance to chemicals' in [t['name'] for t in below]
    assert client.get('/sgd/api/term-children?kind=paper').status_code == 422
    res = client.get('/sgd/api/term-genes', params={'kind': 'phenotype', 'term': 'APO:0000087',
                                                    'qualifier': '!normal'}).json()
    assert [g['id'] for g in res['genes']] == ['SGD:S1']
