"""SGD's genetic map, Interaction Search and Genome Snapshot on conftest's toy SGD build: ATG1 (S1) at -5.5 cM in
SGD_features.tab, ACT1 (S4) at -20.0 cM only in genetic_map.tab; ACT1 interacts physically with TUB1 and
genetically with TUB2."""
import sqlite3

import pytest
from fastapi.testclient import TestClient

from gene_list import api, chromosomes, config, extras


@pytest.fixture
def client(instance_extras):
    return TestClient(api.create_app([instance_extras]))


def db(root):
    return sqlite3.connect(config.paths(root)['current'] + '/gene_list.sqlite')


def test_genetic_positions_from_features_then_genetic_map(tmp_path):
    feats, gmap = tmp_path / 'f.tab', tmp_path / 'g.tab'
    feats.write_text('S1\tORF\tVerified\tYGL180W\tATG1\t\tchromosome 7\t\t7\t1\t9\tW\t-5.5\n'
                     'S1\tCDS\t\t\t\t\tYGL180W\t\t7\t1\t9\tW\t\n'
                     'S2\tORF\tVerified\tYPR185W\tATG13\t\tchromosome 16\t\t16\t1\t9\tW\t\n')
    row = ['x', '1', '0', '1', '', '', '1', '1', '', '', '']
    gmap.write_text('\t'.join(row + ['ATG13', 'YPR185W', '16', '12', 'S2', 'ATG1', 'YGL180W', '7', '-9', 'S1',
                                     'R']) + '\n')
    gene = {'S1': 'SGD:S1', 'S2': 'SGD:S2'}.get
    found = list(extras.read_genetic_positions(str(feats), str(gmap), lambda *n: next(
        (gene(x) for x in n if gene(x)), None)))
    # the features file wins where both place a gene; the genetic map fills in the rest
    assert found == [('SGD:S1', 'genetic_position', 'chrVII -5.5'), ('SGD:S2', 'genetic_position', 'chrXVI 12')]


def test_build_keeps_positions_and_chromosome_features(instance_extras):
    with db(instance_extras) as con:
        props = dict(con.execute("SELECT gene_id, value FROM gene_props WHERE prop = 'genetic_position'"))
        feats = con.execute('SELECT chrom, type, qualifier, name FROM chromosome_features ORDER BY name').fetchall()
    assert props == {'SGD:S1': 'chrI -5.5', 'SGD:S4': 'chrI -20.0'}
    # a CDS is part of its ORF, not a feature of the chromosome
    assert feats == [('2-micron', 'ORF', 'Verified', 'R0010W'), ('chrI', 'ORF', 'Uncharacterized', 'YFL039C'),
                     ('chrI', 'ORF', 'Verified', 'YGL180W')]


def test_genetic_map_for_sgd(instance_extras, monkeypatch):
    # without WormBase's SimpleMine positions (conftest gives the toy SGD some), SGD's own are the genetic map;
    # a chromosome with two genes is drawn (SGD's have at least 19 with positions)
    monkeypatch.setattr(chromosomes, 'MIN_GENES', 1)
    with db(instance_extras) as con:
        con.execute("DELETE FROM gene_props WHERE prop = 'sm:map_position'")
    client = TestClient(api.create_app([instance_extras]))
    cfg = client.get('/sgd/api/config').json()
    assert 'genetic' in cfg['chromosome_maps']
    # how many genes each map can place, for the page to say
    assert cfg['chromosome_map_genes']['genetic'] == 2 and cfg['chromosome_map_genes']['physical'] > 2
    r = client.post('/sgd/api/chromosome-map', json={'genes': ['SGD:S1', 'SGD:S4', 'SGD:S2'], 'kind': 'genetic'})
    r = r.json()
    assert {(g['symbol'], g['chrom'], g['position']) for g in r['genes']} == {('ATG1', 'chrI', -5.5),
                                                                              ('ACT1', 'chrI', -20.0)}
    assert [g['symbol'] for g in r['missing']] == ['ATG13']
    cols = {c[0]: c[1] for c in client.get('/sgd/api/config').json()['columns']}
    assert cols['genetic_position'] == 'Genetic map position (cM)'


def test_interactions_of_a_list(client):
    r = client.post('/sgd/api/interactions', json={'genes': ['SGD:S4'], 'kinds': ['physical', 'genetic']}).json()
    rows = {(r['names'][x['partner']]['symbol'], x['kind']) for x in r['rows']}
    assert all(x['gene'] == 'SGD:S4' for x in r['rows'])
    assert ('TUB2', 'genetic') in rows
    s = r['genes'][0]
    assert s['gene'] == 'SGD:S4' and s['genetic'] == 1 and s['partners'] == len({p for p, _ in rows})
    gen = next(x for x in r['rows'] if x['kind'] == 'genetic')
    assert gen['records'] == 1 and gen['methods'] == ['genetic interference'] and gen['references']
    # a kind not asked for is left out; an unknown kind is ignored
    only = client.post('/sgd/api/interactions', json={'genes': ['SGD:S4'], 'kinds': ['genetic', 'nope']}).json()
    assert only['kinds'] == ['genetic'] and {x['kind'] for x in only['rows']} == {'genetic'}


def test_interaction_types_lose_biogrids_cut_tail(instance):
    from gene_list.analysis import INTERACTION_TYPE_TAIL
    assert INTERACTION_TYPE_TAIL.sub('', 'synthetic lethality (sensu biogrid') == 'synthetic lethality'
    assert INTERACTION_TYPE_TAIL.sub('', 'physical association') == 'physical association'


def test_genome_snapshot(instance_extras):
    # name a toy APO term as one of SGD's phenotype slim terms
    with db(instance_extras) as con:
        con.execute("UPDATE terms SET name = 'stress resistance' WHERE id = 'APO:0000087'")
    client = TestClient(api.create_app([instance_extras]))
    r = client.get('/sgd/api/genome-snapshot').json()
    # the 2-micron plasmid (its own GFF) after the genome's sequences, with its length
    assert r['source'] == 'features'
    assert [c['label'] for c in r['chromosomes']] == ['I', 'Mito', '2-micron']
    assert r['chromosomes'][-1]['length'] == 6318
    orf = r['features'][0]
    assert (orf['type'], orf['total'], orf['counts']) == ('ORF', 3, {'chrI': 2, '2-micron': 1})
    assert [(q['name'], q['total']) for q in orf['qualifiers']] == [('Verified', 2), ('Uncharacterized', 1)]
    # GO: SGD's own slim mapping (go_slim_mapping.tab), not GO's subsets
    assert r['go']['source'] == 'mapping' and r['go']['label'] == 'Yeast GO slim'
    # gene products: the two genes and the complex mapped to autophagy
    assert [(t['name'], t['genes'], t['complexes'], t['products']) for t in r['go']['aspects']['P']['terms']] == [
        ('autophagy', 2, 1, 3)]
    # SGD's phenotype slim terms the toy APO has ("inviable" is one too); the others are left out
    assert r['phenotype']['slim'] and {t['name'] for t in r['phenotype']['terms']} == {'stress resistance',
                                                                                       'inviable'}


def test_one_genes_network_adds_its_partners(client):
    # added genes must connect two list genes, except for a one-gene list (the Interactions page's network)
    r = client.post('/sgd/api/network', json={'genes': ['SGD:S4'], 'kinds': ['physical', 'genetic'],
                                              'neighbors': 5}).json()
    assert len(r['nodes']) > 1 and r['edges'] and all('SGD:S4' in (e['source'], e['target']) for e in r['edges'])


def test_chrom_sizes_read_from_a_fasta_index(tmp_path):
    fai = tmp_path / 'g.fai'
    fai.write_text('1\t248956422\t3\t80\t81\nNT_187361.1\t175055\t252068502\t80\t81\n')
    assert list(extras.read_chrom_sizes(str(fai))) == [('1', 248956422), ('NT_187361.1', 175055)]


def test_physical_map_draws_true_lengths(instance, monkeypatch):
    # a build without the genome's sequence (every species but SGD) takes lengths from the assembly's index
    monkeypatch.setattr(chromosomes, 'MIN_GENES', 1)
    with db(instance) as con:
        chroms = [c for (c,) in con.execute("SELECT DISTINCT chromosome FROM genes WHERE chromosome <> ''")]
        con.executemany('INSERT INTO chromosome_lengths VALUES (?, ?)', [(c, 5_000_000) for c in chroms])
    client = TestClient(api.create_app([instance]))
    r = client.post('/sgd/api/chromosome-map', json={'genes': ['SGD:S1', 'SGD:S4'], 'kind': 'physical'}).json()
    assert r['chromosomes'] and all(c['length_known'] and c['end'] == 5.0 for c in r['chromosomes'])


def test_genes_in_a_region(instance, monkeypatch):
    monkeypatch.setattr(chromosomes, 'MIN_GENES', 1)
    client = TestClient(api.create_app([instance]))
    chrom = client.get('/sgd/api/config').json()['region_chromosomes'][0]['name']
    every = client.get('/sgd/api/region-genes', params={'chrom': chrom}).json()
    assert every['chrom'] == chrom and every['total'] == len(every['genes']) > 2
    starts = [g['start'] for g in every['genes']]
    assert starts == sorted(starts)
    # written as people write it: without "chr", in lower case
    loose = client.get('/sgd/api/region-genes', params={'chrom': chrom.lower().replace('chr', '')}).json()
    assert loose['chrom'] == chrom
    # a stretch: genes overlapping it, or only those wholly inside it
    a, b = every['genes'][1], every['genes'][2]
    part = client.get('/sgd/api/region-genes', params={'chrom': chrom, 'start': a['start'], 'end': b['end']}).json()
    assert {a['id'], b['id']} <= {g['id'] for g in part['genes']}
    inside = client.get('/sgd/api/region-genes', params={'chrom': chrom, 'start': a['start'] + 1, 'end': b['end'],
                                                          'within': True}).json()
    assert a['id'] not in {g['id'] for g in inside['genes']} and b['id'] in {g['id'] for g in inside['genes']}
    assert client.get('/sgd/api/region-genes', params={'chrom': 'chrZZ'}).status_code == 422
    assert client.get('/sgd/api/region-genes', params={'chrom': chrom, 'start': 500, 'end': 10}).status_code == 422


def test_sequence_tools_path_serves_the_same_app(instance):
    # the dev server has no proxy: /sequence-tools/<mod>/... is answered as /<mod>/...
    client = TestClient(api.create_app([instance]))
    assert client.get('/sequence-tools/sgd/').text == client.get('/sgd/').text
    assert client.get('/sequence-tools/sgd/api/config').json()['key'] == 'sgd'
    assert client.get('/sequence-tools/static/app.js').status_code == 200
    for path in ('/sequence-tools', '/sequence-tools/'):
        r = client.get(path, follow_redirects=False)
        assert (r.status_code, r.headers['location']) == (301, '/sequence-tools/sgd/')
    r = client.get('/sequence-tools/sgd', follow_redirects=False)
    assert (r.status_code, r.headers['location']) == (308, 'sgd/')
    assert client.get('/sgd/api/config').status_code == 200
    # where the Sequence Tools page sends the other tools: www's /gene-list-explorer/ paths work here too
    assert client.get('/gene-list-explorer/sgd/').text == client.get('/sgd/').text
    assert client.get('/gene-list-explorer/').text == client.get('/').text
    r = client.get('/gene-list-explorer', follow_redirects=False)
    assert (r.status_code, r.headers['location']) == (301, '/gene-list-explorer/')
