"""Build, identifier resolution, the gene table, annotation downloads, enrichment and networks on the toy release."""
import math
import sqlite3

import pytest

from gene_list import analysis, cli, config


@pytest.fixture
def inst(instance):
    return analysis.Instance(instance, config.load(instance))


def test_build_loads_every_file(instance):
    con = sqlite3.connect(instance + '/current/gene_list.sqlite')
    count = dict((t, con.execute('SELECT count(*) FROM %s' % t).fetchone()[0]) for t in (
        'genes', 'go', 'phenotype', 'disease', 'expression', 'orthologs', 'alleles', 'interactions'))
    assert count == {'genes': 8, 'go': 12, 'phenotype': 2, 'disease': 2, 'expression': 1, 'orthologs': 4,
                     'alleles': 1, 'interactions': 5}
    kinds = dict(con.execute('SELECT kind, count(*) FROM interactions GROUP BY kind'))
    assert kinds == {'physical': 3, 'molecular': 1, 'genetic': 1}     # protein-small molecule is "molecular"
    # the observable, not the qualifier, is the phenotype term; the statement keeps both
    assert con.execute("SELECT term_id, statement FROM phenotype WHERE gene_id = 'SGD:S1'").fetchone() == \
        ('APO:0000087', 'decreased resistance to chemicals')
    assert con.execute("SELECT biotype, description FROM genes WHERE id = 'SGD:S1'").fetchone() == \
        ('protein coding gene', 'A kinase.')
    assert con.execute("SELECT count(*) FROM terms WHERE id = 'GO:0000001'").fetchone()[0] == 0   # obsolete


def test_resolve_by_every_kind_of_identifier(inst):
    res = inst.resolve('atg1, YPR185W;SGD:S3 S4 852457 P09733 APG1 L8 nothing shared ATG1')
    assert [m['matched_by'] for m in res['matches']] == ['symbol', 'systematic', 'id', 'id', 'ncbi', 'uniprot',
                                                         'synonym', 'secondary', 'symbol']
    assert res['genes'] == ['SGD:S1', 'SGD:S2', 'SGD:S3', 'SGD:S4', 'SGD:S5', 'SGD:S6', 'SGD:S8']
    assert res['unknown'] == ['nothing']
    assert [c['symbol'] for c in res['ambiguous'][0]['candidates']] == ['TUB1', 'TUB2']
    assert inst.resolve('ATG1 ATG1', keep_duplicates=True)['genes'] == ['SGD:S1', 'SGD:S1']


def test_gene_table_columns(inst):
    cols = ['id', 'symbol', 'go_process', 'phenotype', 'disease', 'physical', 'genetic', 'molecular',
            'expression_location', 'alleles', 'ortholog:Homo sapiens', 'coordinates']
    rows = {r['id']: r for r in inst.gene_table(['SGD:S1', 'SGD:S4', 'SGD:S5', 'SGD:S8'], cols)}
    assert rows['SGD:S1']['go_process'] == 'autophagosome assembly'
    assert rows['SGD:S1']['phenotype'] == 'decreased resistance to chemicals'
    assert set(rows['SGD:S1']['physical'].split(' | ')) == {'ATG13', 'ATG17'}
    assert rows['SGD:S4']['genetic'] == 'TUB2' and rows['SGD:S4']['molecular'] == 'TUB1'
    assert rows['SGD:S5']['disease'] == 'cancer (implicated via orthology)'
    assert rows['SGD:S5']['ortholog:Homo sapiens'] == 'CDK1' and rows['SGD:S5']['alleles'] == 'cdc28-1'
    assert rows['SGD:S8']['go_process'] == 'biological_process'     # the NOT annotation is left out
    assert rows['SGD:S1']['coordinates'] == 'chrI:100-150 (+) R64'
    assert 'ortholog:Homo sapiens' in [c[0] for c in inst.columns()]


def test_annotation_downloads(inst):
    _, header, rows = inst.annotations('go', ['SGD:S8'])
    assert header[:6] == ['Gene ID', 'Symbol', 'Aspect', 'Qualifier', 'GO ID', 'GO term']
    assert sorted(r[3] for r in rows) == ['NOT|involved_in', 'involved_in']
    _, header, rows = inst.annotations('interaction', ['SGD:S1'])
    assert len(header) == len(rows[0]) and {r[3] for r in rows} == {'ATG13', 'ATG17'}
    for kind in inst.ANNOTATIONS:
        _, header, rows = inst.annotations(kind, list(inst.genes))
        assert rows and all(len(r) == len(header) for r in rows), kind


def test_enrichment_matches_the_hypergeometric_test(inst):
    res = inst.enrich(['SGD:S1', 'SGD:S2', 'SGD:S3'], 'go_process', fdr_cutoff=1)
    assert (res['annotated'], res['background']) == (3, 8)          # every gene has a P annotation, if only the root
    top = res['terms'][0]
    assert top['id'] == 'GO:0000045' and top['count'] == 3 and top['term_genes'] == 3
    p = math.comb(3, 3) * math.comb(5, 0) / math.comb(8, 3)
    assert top['p'] == pytest.approx(p)
    assert [a['id'] for a in top['also']] == ['GO:0006914']          # same genes as its parent
    assert all(t['id'] != 'GO:0008150' for t in res['terms'])         # the root is not tested
    assert analysis.hypergeom_sf(2, 20, 5, 4) == pytest.approx(
        sum(math.comb(5, k) * math.comb(15, 4 - k) for k in range(2, 5)) / math.comb(20, 4))


def test_enrichment_cutoffs(inst):
    assert inst.enrich(['SGD:S1', 'SGD:S2', 'SGD:S3'], 'go_process', fdr_cutoff=1e-9)['terms'] == []
    assert inst.enrich(['SGD:S1'], 'go_process', fdr_cutoff=1)['terms'] == []          # min 2 list genes
    assert inst.enrich(['SGD:S1'], 'go_process', fdr_cutoff=1, min_count=1)['terms']


def test_network(inst):
    net = inst.network(['SGD:S1', 'SGD:S2', 'SGD:S3'], ['physical'])
    pairs = {(e['source'], e['target']): e for e in net['edges']}
    assert set(pairs) == {('SGD:S1', 'SGD:S2'), ('SGD:S1', 'SGD:S3')}
    assert pairs[('SGD:S1', 'SGD:S2')]['records'] == 2
    net = inst.network(['SGD:S4', 'SGD:S6'], ['shared_go'])
    assert [(e['source'], e['target'], e['terms']) for e in net['edges']] == \
        [('SGD:S4', 'SGD:S6', ['cytoskeleton organization', 'biological_process'])]
    net = inst.network(['SGD:S2', 'SGD:S3'], ['physical'], neighbors=5)
    assert [n['id'] for n in net['nodes'] if not n['in_list']] == ['SGD:S1']       # links both list genes


def test_cli_status_and_rollback(instance, capsys):
    assert cli.main(['status', instance]) == 0
    assert 'release 9.9.0' in capsys.readouterr().out
    assert cli.main(['rollback', instance]) == 1                 # only one build
    assert cli.main(['build', instance]) == 0
    assert cli.main(['rollback', instance]) == 0


def test_search_terms_and_term_genes(inst):
    hits = inst.search_terms('go', 'autophag')
    assert [h['id'] for h in hits] == ['GO:0006914', 'GO:0000045']      # prefix matches, shorter name first
    assert hits[0]['genes'] == 3 and hits[0]['namespace'] == 'biological process'
    assert inst.search_terms('go', 'GO:0000045')[0]['name'] == 'autophagosome assembly'
    assert inst.search_terms('go', 'cytoskeleton organ')[0]['genes'] == 3       # S8's NOT annotation is left out
    assert inst.search_terms('go', 'old term') == [] and inst.search_terms('go', ' ') == []
    genes = lambda r: [g['symbol'] for g in r['genes']]
    assert genes(inst.term_genes('go', 'GO:0006914')) == ['ATG1', 'ATG13', 'ATG17']
    assert genes(inst.term_genes('go', 'GO:0006914', descendants=False)) == []
    assert genes(inst.term_genes('go', 'GO:0000045', evidence=['computational'])) == []
    assert genes(inst.term_genes('go', 'GO:0000045', evidence=['experimental'])) == ['ATG1', 'ATG13', 'ATG17']
    assert genes(inst.term_genes('phenotype', 'APO:0000001')) == ['ATG1', 'ATG13']     # observable, not qualifier
    # TUB1 is curated as not implicated in cancer: not one of its genes, for a list or for enrichment
    assert genes(inst.term_genes('disease', 'DOID:4')) == ['CDC28']
    assert genes(inst.term_genes('disease', 'DOID:4', orthology=False)) == []
    assert 'SGD:S6' not in inst.sets['disease'].term_genes.get('DOID:162', ())
    with pytest.raises(ValueError):
        inst.term_genes('go', 'GO:9999999')


def test_resolve_rows_panther_families_and_duplicates(inst):
    res = inst.resolve('TUB1 PTHR11588 nothing SHARED ATG1 tub1')
    # a PANTHER family stands for all its genes; a synonym shared by two genes is ambiguous
    assert [(m['input'], m['gene_id'], m['matched_by']) for m in res['matches']] == [
        ('TUB1', 'SGD:S6', 'symbol'), ('PTHR11588', 'SGD:S6', 'panther'), ('PTHR11588', 'SGD:S7', 'panther'),
        ('ATG1', 'SGD:S1', 'symbol'), ('tub1', 'SGD:S6', 'symbol')]
    assert res['genes'] == ['SGD:S6', 'SGD:S7', 'SGD:S1']
    assert [(r['input'], r['gene_id'], r['status']) for r in res['rows']] == [
        ('TUB1', 'SGD:S6', 'matched'), ('PTHR11588', 'SGD:S7', 'matched'), ('nothing', None, 'not found'),
        ('SHARED', None, 'matches 2 genes'), ('ATG1', 'SGD:S1', 'matched')]
    dup = inst.resolve('TUB1 PTHR11588 tub1', keep_duplicates=True)
    assert [r['gene_id'] for r in dup['rows']] == ['SGD:S6', 'SGD:S6', 'SGD:S7', 'SGD:S6']


def test_gene_table_ids_and_automated_description(inst):
    plain = inst.gene_table(['SGD:S1', 'SGD:S5'], ['physical', 'ortholog:Homo sapiens', 'auto_description'])
    assert plain[0]['physical'].split(' | ')[0] in ('ATG13', 'ATG17') and plain[0]['auto_description'] == 'A kinase.'
    ids = inst.gene_table(['SGD:S1', 'SGD:S5'], ['physical', 'ortholog:Homo sapiens'], with_ids=True)
    assert set(ids[0]['physical'].split(' | ')) == {'SGD:S2:ATG13', 'SGD:S3:ATG17'}
    assert ids[1]['ortholog:Homo sapiens'] == 'HGNC:1771:CDK1'


def test_read_gaf_keeps_prefixed_gene_ids(tmp_path):
    """MGI and the human GAF give column 2 with its prefix (MGI:101757, HGNC:100; the human file says RGD in
    column 1); SGD, FlyBase and others give it bare."""
    from gene_list import readers
    gaf = tmp_path / 'g.gaf'
    row = '%s\t%s\tX\tenables\tGO:1\tPMID:1\tIDA\t\tF\tn\t\tprotein\ttaxon:1\t2020\tX\t\t\n'
    gaf.write_text('!gaf\n' + row % ('RGD', 'HGNC:100') + row % ('MGI', 'MGI:101757') + row % ('SGD', 'S1'))
    assert [r[0] for r in readers.read_gaf(str(gaf))] == ['HGNC:100', 'MGI:101757', 'SGD:S1']


def test_phenotype_term_rules():
    """[phenotype] terms picks an annotation's phenotype term by prefix and namespace, best rule first."""
    import sqlite3
    from gene_list import build
    con = sqlite3.connect(':memory:')
    con.execute('CREATE TABLE terms (id TEXT, name TEXT, ontology TEXT, namespace TEXT)')
    con.executemany('INSERT INTO terms VALUES (?, ?, ?, ?)', [
        ('FBcv:1', 'lethal', 'phenotype', 'phenotypic_class'), ('FBcv:2', 'recessive', 'phenotype', 'dominance'),
        ('FBbt:1', 'wing', 'phenotype', ''), ('APO:3', 'decreased', 'phenotype', 'qualifier'),
        ('APO:87', 'resistance', 'phenotype', 'observable')])
    fly = build.phenotype_term_picker(con, {'phenotype': {'terms': ['FBcv:phenotypic_class', 'FBbt']}})
    assert fly(['FBcv:2', 'FBbt:1', 'FBcv:1']) == 'FBcv:1'        # the class beats the anatomy; recessive never
    assert fly(['FBcv:2', 'FBbt:1']) == 'FBbt:1' and fly(['GO:1', 'FBdv:1']) == ''
    sgd = build.phenotype_term_picker(con, {})
    assert sgd(['APO:3', 'APO:87']) == 'APO:87' and sgd([]) == ''


def test_ontology_lists():
    from gene_list import config, fetch
    cfg = {'files': {'BGI': 'FB'}, 'ontologies': {'go': 'GO', 'phenotype': ['FBCV', 'FBBT']}}
    assert config.ontology_names(cfg) == [('go', 'GO'), ('phenotype', 'FBCV'), ('phenotype', 'FBBT')]
    assert [w[0] for w in fetch.wanted(cfg)] == ['GENE', 'ONTOLOGY-FBBT', 'ONTOLOGY-FBCV', 'ONTOLOGY-GO']


def test_homeologs_and_packed_cross_references(tmp_path):
    """X. laevis: a name without .L/.S stands for both homeologs; Xenbase packs several RefSeq IDs into one
    cross-reference."""
    import gzip
    import json
    from gene_list import readers
    bgi = {'data': [{'symbol': s, 'basicGeneticEntity': {
        'primaryId': 'Xenbase:XB-GENE-%d' % n, 'taxonId': 'NCBITaxon:8355',
        'crossReferences': [{'id': 'RefSeq:XP_%d|RefSeq:NP_%d' % (n, n)}]}} for n, s in
        ((1, 'atg5.L'), (2, 'atg5.S'), (3, 'atg7.L'))]}
    path = tmp_path / 'bgi.json.gz'
    with gzip.open(path, 'wt') as fh:
        json.dump(bgi, fh)
    genes = list(readers.read_bgi(str(path), 'NCBITaxon:8355'))
    assert genes[0]['xrefs']['refseq'] == ['XP_1', 'NP_1']


def test_homeolog_names_expand(tmp_path):
    import os
    from conftest import CONFIG, write_release
    from gene_list import build
    root = str(tmp_path / 'xl')
    os.makedirs(os.path.join(root, 'raw'))
    toml = open(CONFIG).read().replace('[mod]\n', '[mod]\nhomeolog_suffixes = ["1", "2"]\n')   # TUB1/TUB2 -> TUB
    open(os.path.join(root, 'mod.toml'), 'w').write(toml)
    write_release(os.path.join(root, 'raw', '9.9.0'))
    p = config.paths(root)
    build.build_instance(p, config.load(root), config.latest_release(p['raw']), log=lambda *a: None)
    inst = analysis.Instance(root, config.load(root))
    res = inst.resolve('TUB TUB1')
    assert [(m['input'], m['gene_id'], m['matched_by']) for m in res['matches']] == [
        ('TUB', 'SGD:S6', 'homeolog'), ('TUB', 'SGD:S7', 'homeolog'), ('TUB1', 'SGD:S6', 'symbol')]
    assert res['ambiguous'] == []


def test_network_defaults_follow_the_data(inst, monkeypatch):
    """Interaction kinds are drawn by default only when the species has plenty of them; otherwise shared GO."""
    assert inst.network_defaults == ['shared_go']                 # the toy release has a handful of interactions
    monkeypatch.setattr(analysis, 'MIN_DEFAULT_INTERACTIONS', 1)
    again = analysis.Instance(inst.root, inst.cfg)
    assert again.network_defaults == ['physical', 'genetic']


def test_paralogs(tmp_path):
    import json
    from gene_list import readers
    path = tmp_path / 'p.json'
    path.write_text(json.dumps({'data': [
        {'gene1': 'DRSC:S1', 'gene2': 'DRSC:S2', 'rank': 1, 'identity': 40, 'similarity': 60,
         'predictionMethodsMatched': ['PANTHER', 'OMA']},
        {'gene1': 'DRSC:HGNC:5', 'gene2': 'DRSC:HGNC:7', 'rank': 1, 'identity': 30, 'similarity': 50},
        {'gene1': 'DRSC:S1', 'gene2': 'DRSC:S9', 'rank': 2, 'identity': 1, 'similarity': 2}]}))
    assert list(readers.read_paralogs(str(path), {'SGD:S1', 'SGD:S2', 'HGNC:5', 'HGNC:7'})) == [
        ('SGD:S1', 'SGD:S2', 1, 40, 60, 'PANTHER|OMA'), ('HGNC:5', 'HGNC:7', 1, 30, 50, '')]


def test_update_notices_files_added_to_the_config(instance, monkeypatch, capsys):
    """update rebuilds when the config names a release file that was not downloaded (PARALOGY added later)."""
    from gene_list import fetch
    monkeypatch.setattr(fetch, 'current_release', lambda: '9.9.0')
    from gene_list import extras
    monkeypatch.setattr(fetch, 'fetch', lambda *a, **k: (_ for _ in ()).throw(AssertionError('no download')))
    monkeypatch.setattr(extras, 'fetch_extras', lambda *a, **k: (None, False))
    p = config.paths(instance)
    # the toy release has every file the config names except the paralogs; without those, nothing is missing
    assert cli.missing_files(p, config.load(instance), '9.9.0') == ['PARALOGY']
    toml = open(instance + '/mod.toml').read().replace('PARALOGY = "SGD"\n', '')
    open(instance + '/mod.toml', 'w').write(toml)
    assert cli.missing_files(p, config.load(instance), '9.9.0') == []
    assert cli.main(['update', instance]) == 0
    assert 'already built' in capsys.readouterr().out
    toml = open(instance + '/mod.toml').read().replace('ORTHOLOGY-ALLIANCE = "COMBINED"\n',
                                                       'ORTHOLOGY-ALLIANCE = "COMBINED"\nNEWFILE = "SGD"\n')
    open(instance + '/mod.toml', 'w').write(toml)
    assert cli.missing_files(p, config.load(instance), '9.9.0') == ['NEWFILE']


def test_orthologs_of_a_list(inst):
    rows = inst.orthologs_of(['SGD:S1', 'SGD:S5', 'SGD:S2'], 'Homo sapiens', 'best')
    assert [(r['gene_id'], r['ortholog_symbol']) for r in rows] == [
        ('SGD:S1', 'ULK1'), ('SGD:S1', 'ULK2'), ('SGD:S5', 'CDK1')]
    assert rows[0]['symbol'] == 'ATG1' and rows[0]['matched'] == 6 and rows[0]['out_of'] == 9
    both = inst.orthologs_of(['SGD:S1'], 'Homo sapiens', 'best_reverse')
    assert [r['ortholog_symbol'] for r in both] == ['ULK1']
    every = inst.orthologs_of(['SGD:S1'], 'Homo sapiens', 'all')
    assert [r['ortholog_symbol'] for r in every] == ['ULK1', 'ULK2', 'ULK3']
    assert inst.orthologs_of(['SGD:S1'], 'Mus musculus', 'all') == []


def _anatomy_instance(tmp_path, ontologies, extra_toml=''):
    """A toy WormBase-like instance whose expression file has WBbt anatomy terms (S1-S3 in the pharynx's muscle
    cells, S4-S8 in the intestine), with the given [ontologies] lines and extra mod.toml text."""
    import json
    import os
    from conftest import CONFIG, TAXON, gz, tsv, write_release
    from gene_list import build
    root = str(tmp_path / 'wb')
    os.makedirs(os.path.join(root, 'raw'))
    toml = open(CONFIG).read().replace('phenotype = "APO"', '').replace('[ontologies]\n', '[ontologies]\n' + ontologies)
    if 'anatomy' in ontologies:
        toml = toml.replace('[ontologies]\n', '[ontologies]\nphenotype = "APO"\n')
    open(os.path.join(root, 'mod.toml'), 'w').write(toml + extra_toml)
    release = os.path.join(root, 'raw', '9.9.0')
    write_release(release)
    gz(os.path.join(release, 'wbbt.obo.gz'), '[Term]\nid: WBbt:1\nname: organism\n\n'
       '[Term]\nid: WBbt:2\nname: pharynx\nis_a: WBbt:1\n\n'
       '[Term]\nid: WBbt:3\nname: pharyngeal muscle cell\nrelationship: part_of WBbt:2\n\n'
       '[Term]\nid: WBbt:4\nname: intestine\nis_a: WBbt:1\n')
    rows = [(g, 'WBbt:3') for g in ('S1', 'S2', 'S3')] + [(g, 'WBbt:4') for g in ('S4', 'S5', 'S6', 'S7', 'S8')]
    tsv(os.path.join(release, 'expr.tsv.gz'),
        ['Species', 'SpeciesID', 'GeneID', 'GeneSymbol', 'Location', 'StageTerm', 'AssayID', 'AssayTermName',
         'CellularComponentID', 'AnatomyTermID', 'Source', 'Reference'],
        [['x', TAXON, 'SGD:' + g, g, 'loc', '', 'MMO:1', 'assay', '', t, 'WB', 'PMID:1'] for g, t in rows]
        + [['x', TAXON, 'SGD:S1', 'S1', 'patch', '', 'MMO:1', 'assay', 'GO:0005737', '', 'SGD', 'PMID:1']])
    manifest = json.load(open(os.path.join(release, 'manifest.json')))
    manifest['files']['ONTOLOGY-WBBT'] = {'file': 'wbbt.obo.gz', 'url': 'test://wbbt.obo.gz'}
    json.dump(manifest, open(os.path.join(release, 'manifest.json'), 'w'))
    p = config.paths(root)
    build.build_instance(p, config.load(root), config.latest_release(p['raw']), log=lambda *a: None)
    return root


@pytest.mark.parametrize('ontologies', ['anatomy = "WBBT"\n', 'phenotype = ["APO", "WBBT"]\n'])
def test_anatomy_enrichment(tmp_path, ontologies):
    """With an anatomy ontology in [ontologies], the expression file's anatomy terms become an enrichment
    category and a term list, counted for each term's parents (part_of as well as is_a). Fly and zebrafish load
    their anatomy ontology as a phenotype ontology; their anatomy terms count all the same."""
    root = _anatomy_instance(tmp_path, ontologies)
    inst = analysis.Instance(root, config.load(root))
    assert inst.categories['anatomy'] == inst.term_kinds['anatomy'] == 'Anatomy (expression)'
    assert inst.sets['anatomy'].background == {'SGD:S%d' % n for n in range(1, 9)}     # GO CC rows left out
    res = inst.enrich(['SGD:S1', 'SGD:S2', 'SGD:S3'], 'anatomy', fdr_cutoff=1)
    top = res['terms'][0]
    assert (top['count'], top['term_genes']) == (3, 3)
    # the pharynx has the same genes as its muscle cells (via part_of), so the two share one row
    assert {top['id']} | {a['id'] for a in top['also']} == {'WBbt:2', 'WBbt:3'}
    assert [g['symbol'] for g in inst.term_genes('anatomy', 'WBbt:2')['genes']] == ['ATG1', 'ATG13', 'ATG17']
    assert inst.term_url('WBbt:2') == 'https://wormbase.org/species/all/anatomy_term/WBbt:2'


def test_no_anatomy_without_its_ontology(inst):
    assert 'anatomy' not in inst.categories and 'anatomy' not in inst.term_kinds


def test_enrichment_counts_a_gene_once(inst):
    once = inst.enrich(['SGD:S1', 'SGD:S2', 'SGD:S3'], 'go_process', fdr_cutoff=1)
    twice = inst.enrich(['SGD:S1', 'SGD:S1', 'SGD:S2', 'SGD:S3'], 'go_process', fdr_cutoff=1)
    assert twice == once


def test_fdr_counts_every_term_in_the_background(inst):
    # Benjamini-Hochberg over all the terms a list could hit, as SGD's Gene List Analysis does, not only the
    # ones the list happens to share: a small list's one shared term must not pass on a correction of 1
    res = inst.enrich(['SGD:S1', 'SGD:S2', 'SGD:S3'], 'go_process', fdr_cutoff=1)
    sets = inst.sets['go_process']
    assert res['tested'] == sets.testable == sum(len(g) < len(sets.background) for g in sets.term_genes.values())
    assert res['tested'] > len(res['terms']) + sum(len(t['also']) for t in res['terms'])
    top = res['terms'][0]
    assert top['p_bonferroni'] == pytest.approx(min(1, top['p'] * res['tested']))
    assert top['fdr'] >= top['p'] * res['tested'] / len(res['terms'] + [a for t in res['terms'] for a in t['also']])
    custom = inst.enrich(['SGD:S1', 'SGD:S2', 'SGD:S3'], 'go_process', fdr_cutoff=1, background=list(inst.genes))
    assert custom['tested'] == res['tested']


def test_qualified_phenotype_enrichment(instance):
    # SGD's statements put the qualifier before the observable: each pair is its own term, "normal" left out
    db = sqlite3.connect('%s/current/gene_list.sqlite' % instance)
    db.execute("INSERT INTO phenotype VALUES ('SGD:S3', 'APO:0000087', 'normal resistance to chemicals', 'PMID:2')")
    db.commit()
    db.close()
    inst = analysis.Instance(instance, config.load(instance))
    assert list(inst.categories).index('phenotype_qualifier') == list(inst.categories).index('phenotype') + 1
    sets = inst.sets['phenotype_qualifier']
    assert sets.gene_terms == {'SGD:S1': {'APO:0000087|decreased'}}
    assert 'SGD:S3' in inst.sets['phenotype'].term_genes['APO:0000087']      # the observable still counts it
    assert inst.term_name('APO:0000087|decreased') == 'resistance to chemicals: decreased'
    assert inst.term_url('APO:0000087|decreased') == inst.term_url('APO:0000087')
    res = inst.enrich(['SGD:S1'], 'phenotype_qualifier', fdr_cutoff=1, min_count=1)
    assert res['label'] == 'Phenotype (with qualifier)' and res['annotated'] == 1


def test_no_qualified_phenotypes_without_qualifiers(instance):
    # statements that are just the term name (WormBase, MGI, RGD) give no qualified category
    db = sqlite3.connect('%s/current/gene_list.sqlite' % instance)
    db.execute('UPDATE phenotype SET statement = (SELECT name FROM terms WHERE id = term_id)')
    db.commit()
    db.close()
    inst = analysis.Instance(instance, config.load(instance))
    assert 'phenotype_qualifier' not in inst.categories and 'phenotype_qualifier' not in inst.sets


def test_phenotype_list_by_qualifier(instance):
    # starting a list from an SGD phenotype: one qualifier, or all but "normal" (SGD's default)
    db = sqlite3.connect('%s/current/gene_list.sqlite' % instance)
    db.execute("INSERT INTO phenotype VALUES ('SGD:S3', 'APO:0000087', 'normal resistance to chemicals', 'PMID:2')")
    db.commit()
    db.close()
    inst = analysis.Instance(instance, config.load(instance))
    assert inst.phenotype_qualifiers == ['decreased', 'normal']

    def genes(qualifier):
        return [g['id'] for g in inst.term_genes('phenotype', 'APO:0000087', qualifier=qualifier)['genes']]

    assert genes(None) == ['SGD:S1', 'SGD:S3']
    assert genes(analysis.NOT_NORMAL) == ['SGD:S1'] == genes('decreased')
    assert genes('normal') == ['SGD:S3'] and genes('increased') == []
    assert [g['id'] for g in inst.term_genes('phenotype', 'APO:0000001', qualifier='normal')['genes']] == ['SGD:S3']


def test_browse_terms(inst):
    # ontologies open a level at a time from their top terms; counts include the more specific terms
    assert {'go', 'phenotype', 'disease'} <= set(inst.browse_kinds())
    top = inst.term_children('phenotype')
    assert [t['id'] for t in top] == ['APO:0000001'] and top[0]['children'] == 2
    below = inst.term_children('phenotype', 'APO:0000001')
    assert [t['name'] for t in below] == ['inviable', 'resistance to chemicals']
    assert all(t['children'] == 0 and t['genes'] == len(inst.sets['phenotype'].term_genes[t['id']]) for t in below)
    assert inst.term_children('phenotype', 'APO:0000087') == []
    with pytest.raises(ValueError):
        inst.term_children('paper')


def test_go_files_from_the_go_site(instance, tmp_path):
    # [extra_files] gaf and go_ontology replace the Alliance release's GAF and GO ontology in a build
    import gzip
    import json
    import os
    from conftest import OBO
    from gene_list import build, fetch
    cfg = config.load(instance)
    p = config.paths(instance)
    d = os.path.join(p['raw'], 'extras')
    os.makedirs(d, exist_ok=True)
    with gzip.open(os.path.join(d, 'gaf.gz'), 'wt') as fh:
        fh.write('!gaf-version: 2.2\nSGD\tS2\tX\tenables\tGO:0099999\tPMID:9\tIDA\t\tF\tn\t\tprotein\t'
                 'taxon:559292\t20260805\tSGD\t\t\n')
    with open(os.path.join(d, 'go_ontology.tab'), 'w') as fh:
        fh.write(OBO + '\n[Term]\nid: GO:0099999\nname: newer term\nnamespace: molecular_function\n'
                 'is_a: GO:0003674\n')
    with open(os.path.join(d, 'manifest.json'), 'w') as fh:
        json.dump({'gaf': {'url': 'test://gaf', 'file': 'gaf.gz'},
                   'go_ontology': {'url': 'test://go', 'file': 'go_ontology.tab'}}, fh)
    build.build_instance(p, cfg, config.latest_release(p['raw']), log=lambda *a: None)
    db = sqlite3.connect('%s/current/gene_list.sqlite' % instance)
    assert db.execute('SELECT gene_id, term_id FROM go').fetchall() == [('SGD:S2', 'GO:0099999')]
    assert db.execute("SELECT name FROM terms WHERE id = 'GO:0099999'").fetchone() == ('newer term',)
    assert dict(db.execute('SELECT key, value FROM build_info'))['extra_gaf'].startswith('test://gaf')
    # nor is the Alliance GO ontology downloaded when the GO site's is used
    assert 'ONTOLOGY-GO' not in [w[0] for w in fetch.wanted(cfg)] and 'GAF' not in [w[0] for w in fetch.wanted(cfg)]
    # a config needs a GAF from one place or the other
    toml = open(os.path.join(instance, 'mod.toml')).read()
    with open(os.path.join(instance, 'mod.toml'), 'w') as fh:
        fh.write(toml.replace('gaf = "https://current.geneontology.org/annotations/gaf/YEAST-mod.gaf.gz"\n', ''))
    with pytest.raises(ValueError, match='GAF'):
        config.load(instance)


def test_update_holds_go_files_until_a_new_release(instance, monkeypatch, capsys):
    # the daily update takes the GO site's files again only with a new Alliance release (or --force)
    from gene_list import extras, fetch
    holds = []
    monkeypatch.setattr(extras, 'fetch_extras', lambda *a, **k: (holds.append(k.get('hold')), (None, False))[1])
    monkeypatch.setattr(fetch, 'current_release', lambda: '9.9.0')
    toml = open(instance + '/mod.toml').read().replace('PARALOGY = "SGD"\n', '')   # the toy release has none
    open(instance + '/mod.toml', 'w').write(toml)
    assert cli.main(['update', instance]) == 0 and 'already built' in capsys.readouterr().out
    assert set(holds[-1]) == set(extras.GO_KINDS)
    monkeypatch.setattr(fetch, 'current_release', lambda: '9.10.0')
    monkeypatch.setattr(fetch, 'fetch', lambda *a, **k: (_ for _ in ()).throw(RuntimeError('stop before download')))
    with pytest.raises(RuntimeError):
        cli.main(['update', instance])
    assert holds[-1] == ()


def test_tea_terms_filters():
    # the WormBase Enrichment Suite's three filters on a small tree (counts include more specific terms)
    def g(n, start=0):
        return set(range(start, start + n))
    term_genes = {'root': g(110), 'big': g(60), 'small': g(20, 60), 'other': g(30, 80),
                  'L': g(40), 'R': g(39)}           # a left/right pair: R is nearly all of L and R together
    children = {'root': ['big', 'small', 'other'], 'big': ['L', 'R']}
    kept = analysis.tea_terms(term_genes, children, cutoff=25)
    assert 'small' not in kept                                    # 1. under the annotation cutoff
    assert not {'L', 'R'} & kept and 'big' in kept                # 2. redundant sisters go, their parent stays
    assert {'root', 'other'} <= kept                              # 3. a child (small) went, so root stays
    children['root'] = ['big', 'other']
    assert 'root' not in analysis.tea_terms(term_genes, children, cutoff=25)   # every child stays: ceiling

def test_enrichment_with_tea_filters(inst, monkeypatch):
    # only the kept terms are tested and counted; categories the filters don't cover are unchanged
    sets = inst.sets['go_process']
    assert sets.tea is not None and inst.sets['disease'].tea is None
    ids = ['SGD:S1', 'SGD:S2', 'SGD:S3']
    plain = inst.enrich(ids, 'go_process', fdr_cutoff=1)
    sets.tea, sets.tea_testable = {'GO:0006914'}, 1
    res = inst.enrich(ids, 'go_process', fdr_cutoff=1, tea=True)
    assert res['tea'] and res['tested'] == 1 and [t['id'] for t in res['terms']] == ['GO:0006914']
    assert res['terms'][0]['also'] == [] and plain['tested'] > 1
    assert inst.enrich(ids, 'disease', fdr_cutoff=1, tea=True)['tea'] is False


def test_anatomy_counts_tissues_from_a_gene_field(tmp_path):
    # WormBase: SimpleMine's "Genomic Study Tissue" names count as anatomy annotations, matched by exact term name
    extra = '\n[anatomy]\ngene_props = ["sm:study_tissue"]\nprefix = "WBbt"\nlabel = "Anatomy (all)"\n'
    root = _anatomy_instance(tmp_path, 'anatomy = "WBBT"\n', extra)
    db = sqlite3.connect('%s/current/gene_list.sqlite' % root)
    db.execute("INSERT INTO gene_props VALUES ('SGD:S5', 'sm:study_tissue', 'Pharynx, nowhere')")
    db.commit()
    db.close()
    inst = analysis.Instance(root, config.load(root))
    assert inst.categories['anatomy'] == 'Anatomy (all)'
    assert inst.sets['anatomy'].gene_terms['SGD:S5'] == {'WBbt:1', 'WBbt:2', 'WBbt:4'}      # 'nowhere' is no term
    assert 'SGD:S5' in [g['id'] for g in inst.term_genes('anatomy', 'WBbt:2')['genes']]
    assert 'SGD:S5' not in [g['id'] for g in inst.term_genes('anatomy', 'WBbt:3')['genes']]   # nor its muscle cells
