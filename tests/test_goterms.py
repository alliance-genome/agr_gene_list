"""GO Term Finder and the GO Slim Mapper, on the toy SGD build (conftest): P annotations S1-S3 autophagosome
assembly, S4/S6/S7 cytoskeleton organization, S5/S8 biological_process itself; F S1, S5; C S1 (cytoplasm)."""
import os
import sqlite3

import pytest
from fastapi.testclient import TestClient

from gene_list import api, goterms

ASSEMBLY, AUTOPHAGY, CYTOSKELETON = 'GO:0000045', 'GO:0006914', 'GO:0007010'


@pytest.fixture
def client(instance):
    # one electronic annotation more: S4 in autophagosome assembly (IEA)
    con = sqlite3.connect(os.path.join(instance, 'current', 'gene_list.sqlite'))
    con.execute("INSERT INTO go VALUES ('SGD:S4', ?, 'P', 'involved_in', 'IEA', 'GO_REF:1', '', 'SGD')", (ASSEMBLY,))
    con.commit()
    con.close()
    return TestClient(api.create_app([instance]))


def run(client, **kw):
    body = {'genes': ['SGD:S1', 'SGD:S2', 'SGD:S3'], 'aspects': ['P'], 'cutoff': 1}
    body.update(kw)
    return client.post('/sgd/api/go-term-finder', json=body)


def terms(res, i=0):
    return {t['id']: t for t in res.json()['results'][i]['terms']}


def test_options_count_evidence(client):
    opts = client.get('/sgd/api/go-term-finder/options').json()
    assert opts['evidence'] == {'IDA': 11, 'IEA': 1}           # the NOT annotation is left out
    assert opts['corrections'] == ['bonferroni', 'simulation', 'none']


def test_term_finder_counts_and_p_values(client):
    r = run(client)
    assert r.status_code == 200
    a = r.json()['results'][0]
    # every gene with a GO annotation is the background; the list's terms include their ancestors
    assert a['aspect'] == 'P' and a['list_size'] == 3 and a['background'] == 8 and a['tested'] == 2
    t = terms(r)
    assert set(t) == {ASSEMBLY, AUTOPHAGY}
    assert t[ASSEMBLY]['count'] == 3 and t[ASSEMBLY]['term_genes'] == 4
    assert t[ASSEMBLY]['p'] == pytest.approx(4 / 56)            # C(4,3) C(4,0) / C(8,3)
    assert t[ASSEMBLY]['p_corrected'] == pytest.approx(min(1, 2 * 4 / 56))
    assert [g['symbol'] for g in t[ASSEMBLY]['genes']] == ['ATG1', 'ATG13', 'ATG17']
    assert t[ASSEMBLY]['fdr'] is not None and t[ASSEMBLY]['url']


def test_excluding_evidence_keeps_the_background(client):
    r = run(client, exclude_evidence=['IEA'])
    t = terms(r)
    assert t[ASSEMBLY]['term_genes'] == 3 and t[ASSEMBLY]['p'] == pytest.approx(1 / 56)
    assert r.json()['results'][0]['background'] == 8


def test_cutoff_and_each_aspect(client):
    assert terms(run(client, cutoff=0.1, exclude_evidence=['IEA'])).keys() == {ASSEMBLY, AUTOPHAGY}
    assert terms(run(client, cutoff=0.01)) == {}
    res = run(client, aspects=['P', 'F', 'C'], genes=['SGD:S1', 'SGD:S5']).json()['results']
    assert [a['aspect'] for a in res] == ['P', 'F', 'C']
    assert res[1]['terms'][0]['name'] == 'protein kinase activity'
    assert res[2]['unannotated'] == 1           # S5 has no cellular component annotation


def test_custom_background(client):
    r = run(client, genes=['SGD:S1', 'SGD:S2', 'SGD:S6'],
            background=['SGD:S1', 'ATG13', 'SGD:S3', 'SGD:S4', 'SGD:S5', 'nope'])
    j = r.json()
    a = j['results'][0]
    assert a['background'] == 5 and a['custom_background'] and a['list_size'] == 2
    assert a['not_in_background'] == ['TUB1'] and j['background_unknown'] == ['nope']
    assert run(client, background=['nope']).status_code == 422


def test_corrections(client):
    t = terms(run(client, correction='simulation', fdr=True))[ASSEMBLY]
    assert 0 < t['p_corrected'] <= 1 and t['false_positives'] is not None
    assert terms(run(client, correction='none', fdr=False))[ASSEMBLY]['p_corrected'] is None
    assert run(client, correction='bogus').status_code == 422
    assert run(client, aspects=['X']).status_code == 422


def test_graph(client):
    r = client.post('/sgd/api/go-term-finder/graph', json={'genes': ['SGD:S1', 'SGD:S2', 'SGD:S3'],
                                                           'aspect': 'P', 'cutoff': 1})
    assert r.status_code == 200
    g = r.json()
    nodes = {n['id']: n for n in g['nodes']}
    # the enriched terms and their ancestors up to the root, each linked to its closest ancestor
    assert set(nodes) == {'GO:0008150', AUTOPHAGY, ASSEMBLY} and g['drawn'] == g['total'] == 2
    assert {(e['source'], e['target']) for e in g['edges']} == {('GO:0008150', AUTOPHAGY), (AUTOPHAGY, ASSEMBLY)}
    assert not nodes['GO:0008150']['enriched'] and nodes[ASSEMBLY]['enriched']
    # the genes go under the most specific enriched term only
    assert nodes[ASSEMBLY]['genes'] == ['ATG1', 'ATG13', 'ATG17'] and nodes[AUTOPHAGY]['genes'] == []
    assert nodes[ASSEMBLY]['p'] == pytest.approx(min(1, 2 * 4 / 56)) and nodes[ASSEMBLY]['url']


def test_graph_draws_the_best_terms(client, monkeypatch):
    monkeypatch.setattr(goterms, 'GRAPH_MAX_TERMS', 1)
    g = client.post('/sgd/api/go-term-finder/graph', json={'genes': ['SGD:S1', 'SGD:S2', 'SGD:S3'],
                                                           'aspect': 'P', 'cutoff': 1}).json()
    assert g['drawn'] == 1 and g['total'] == 2
    # the best term is drawn, with its ancestors (not enriched in this drawing) and all its genes
    assert [n['id'] for n in g['nodes'] if n['enriched']] == [ASSEMBLY]
    assert next(n for n in g['nodes'] if n['id'] == ASSEMBLY)['genes'] == ['ATG1', 'ATG13', 'ATG17']


def test_only_the_last_species_used_are_kept(monkeypatch):
    monkeypatch.setattr(goterms, '_loaded', goterms.OrderedDict())
    monkeypatch.setattr(goterms, 'MAX_SPECIES', 2)
    monkeypatch.setattr(goterms, 'GoTools', lambda inst: ('tools', inst))
    a, b, c = 'a', 'b', 'c'
    first = goterms.tools_for(a)
    goterms.tools_for(b)
    assert goterms.tools_for(a) is first            # kept and reused
    goterms.tools_for(c)                            # b was used least recently: dropped
    assert list(goterms._loaded) == [a, c]
def test_graph_needs_terms(client):
    r = client.post('/sgd/api/go-term-finder/graph', json={'genes': ['SGD:S1'], 'aspect': 'P', 'cutoff': 0.01})
    assert r.status_code == 422


def test_slims_from_go_subsets(client):
    cfg = client.get('/sgd/api/config').json()
    assert cfg['go_slims'] == [{'key': 'goslim_agr', 'label': 'Alliance GO slim'},
                               {'key': 'goslim_yeast', 'label': 'Yeast GO slim'}]   # no generic slim terms here
    slims = {s['key']: s for s in client.get('/sgd/api/go-slims').json()}
    assert [t['name'] for t in slims['goslim_agr']['terms']['P']] == ['autophagy', 'cytoskeleton organization']
    assert [t['id'] for t in slims['goslim_agr']['terms']['C']] == ['GO:0005737']


def test_slim_mapper(client):
    r = client.post('/sgd/api/go-slim', json={'genes': ['SGD:S1', 'SGD:S4', 'SGD:S5', 'SGD:S6'],
                                              'slim': 'goslim_agr', 'aspect': 'P'})
    assert r.status_code == 200
    j = r.json()
    rows = {t['name']: t for t in j['terms']}
    # S4 counts under both: autophagosome assembly (IEA) and cytoskeleton organization
    assert [g['symbol'] for g in rows['cytoskeleton organization']['genes']] == ['ACT1', 'TUB1']
    assert rows['autophagy']['count'] == 2 and rows['autophagy']['genome'] == 4
    assert [g['symbol'] for g in j['other']] == ['CDC28']        # annotated only to biological_process
    assert j['list_size'] == 4 and j['annotated'] == 4 and j['genome_annotated'] == 8 and j['unannotated'] == []
    one = client.post('/sgd/api/go-slim', json={'genes': ['SGD:S1', 'SGD:S4'], 'slim': 'goslim_agr',
                                                'aspect': 'C'}).json()
    assert one['terms'][0]['count'] == 1 and [g['symbol'] for g in one['unannotated']] == ['ACT1']
    only = client.post('/sgd/api/go-slim', json={'genes': ['SGD:S1', 'SGD:S4'], 'slim': 'goslim_agr',
                                                 'aspect': 'P', 'terms': [CYTOSKELETON]}).json()
    assert [t['id'] for t in only['terms']] == [CYTOSKELETON] and [g['symbol'] for g in only['other']] == ['ATG1']
    assert client.post('/sgd/api/go-slim', json={'genes': ['SGD:S1'], 'slim': 'goslim_generic',
                                                 'aspect': 'P'}).status_code == 422
