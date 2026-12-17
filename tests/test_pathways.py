"""The Pathways tab's API on conftest's YeastPathways table (an "actin pathway" with ACT1 and TUB1)."""
import pytest
from fastapi.testclient import TestClient

from gene_list import api


@pytest.fixture
def client(instance_extras):
    return TestClient(api.create_app([instance_extras]))


def test_all_pathways_and_one_pathway(client):
    all_ = client.get('/sgd/api/pathways').json()['pathways']
    # a pathway whose enzymes' genes are not known is listed too
    assert all_ == [{'id': 'YeastPathways:actin pathway', 'name': 'actin pathway', 'genes': 2},
                    {'id': 'YeastPathways:an enzyme-only pathway', 'name': 'an enzyme-only pathway', 'genes': 0}]
    r = client.post('/sgd/api/pathway', json={'pathway': 'an enzyme-only pathway'}).json()
    assert r['genes'] == [] and [(s['enzyme'], s['ec']) for s in r['steps']] == [('enzyme 4', 'EC:4.4.4.4')]
    r = client.post('/sgd/api/pathway', json={'pathway': 'actin pathway'}).json()
    assert [g['symbol'] for g in r['genes']] == ['ACT1', 'TUB1']
    # a step whose enzyme's gene is not known is kept, as YeastPathways lists it
    assert [(s['enzyme'], s['ec'], [g['symbol'] for g in s['genes']]) for s in r['steps']] == [
        ('enzyme', '1.1.1.1', ['ACT1']), ('enzyme 2', '', ['TUB1']), ('enzyme 3', '', [])]
    assert r['references'] == ['PMID:2'] and r['yeastpathways'].endswith('object=actin%20pathway')
    # by ID, and from a link by its words
    assert client.post('/sgd/api/pathway', json={'pathway': 'YeastPathways:actin pathway'}).json()['name'] == \
        'actin pathway'
    assert client.post('/sgd/api/pathway', json={'pathway': 'ACTIN'}).json()['name'] == 'actin pathway'
    assert client.post('/sgd/api/pathway', json={'pathway': 'glycolysis'}).status_code == 404


def test_the_lists_pathways(client):
    r = client.post('/sgd/api/list-pathways', json={'genes': ['SGD:S4', 'SGD:S1']}).json()
    assert [(x['name'], [g['symbol'] for g in x['hits']], x['size']) for x in r['pathways']] == [
        ('actin pathway', ['ACT1'], 2)]
    assert (r['genes_in_pathways'], r['list_size']) == (1, 2)
