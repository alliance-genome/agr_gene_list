"""The MOD's extra files (SGD: regulation, complexes, pathways, domains, PTMs, literature, complementation, protein
properties): download, build, and what they add to the analysis."""
import json
import os
import urllib.error

import pytest

from gene_list import analysis, config, extras


@pytest.fixture
def inst(instance_extras):
    return analysis.Instance(instance_extras, config.load(instance_extras))


def test_extras_add_categories_terms_and_tables(inst):
    assert inst.set_kinds == ['regulator', 'complex', 'pathway', 'domain', 'goslim', 'chemical']
    assert inst.tables == {'regulation', 'ptm', 'literature', 'complementation', 'protein_properties',
                           'coexpression'}
    assert list(inst.categories)[-4:] == ['regulator', 'complex', 'pathway', 'domain']
    assert {'regulation', 'shared_complex', 'shared_pathway', 'shared_domain', 'coexpression',
            'shared_paper'} <= set(inst.network_kinds)
    assert 'goslim' not in inst.categories and 'chemical' not in inst.categories        # list inputs only
    sym = lambda r: [g['symbol'] for g in r['genes']]   # noqa: E731
    assert sym(inst.term_genes('complex', 'CPX-1')) == ['ATG1', 'ATG13', 'ATG17']    # the small molecule is skipped
    assert sym(inst.term_genes('pathway', 'YeastPathways:actin pathway')) == ['ACT1', 'TUB1']
    assert sym(inst.term_genes('domain', 'IPR000719')) == ['ATG1', 'CDC28']
    # regulator sets are named after the regulator; the unknown regulator NOPE is skipped
    assert inst.search_terms('regulator', 'ACT1') == [{'id': 'SGD:S4', 'name': 'ACT1', 'namespace': '', 'genes': 2,
                                                      'url': 'https://www.yeastgenome.org/locus/S4'}]
    assert inst.enrich(['SGD:S1', 'SGD:S2', 'SGD:S3'], 'complex', fdr_cutoff=1)['terms'][0]['id'] == 'CPX-1'


def test_extras_in_table_network_and_downloads(inst):
    row = inst.gene_table(['SGD:S1'], ['regulators', 'targets', 'set:complex', 'set:domain', 'ptm', 'literature'])[0]
    assert row == {'regulators': 'ACT1', 'targets': '', 'set:complex': 'Atg1 complex',
                   'set:domain': 'Protein kinase domain', 'ptm': 'S20 phosphorylated residue', 'literature': '1'}
    assert inst.gene_table(['SGD:S4'], ['targets'])[0]['targets'] == 'ATG1 | ATG13'
    net = inst.network(['SGD:S1', 'SGD:S4'], ['regulation'])
    assert [(e['source'], e['target'], e['directed']) for e in net['edges']] == [('SGD:S4', 'SGD:S1', True)]
    assert inst.network(['SGD:S6', 'SGD:S4'], ['shared_pathway'])['edges'][0]['terms'] == ['actin pathway']
    for kind in ('regulation', 'complex', 'pathway', 'domain', 'ptm', 'literature', 'complementation',
                 'protein_properties', 'goslim', 'chemical', 'coexpression'):
        _, header, rows = inst.annotations(kind, list(inst.genes))
        assert rows and all(len(r) == len(header) for r in rows), kind
    assert inst.annotations('protein_properties', ['SGD:S1'])[2] == [['SGD:S1', 'ATG1', '101707.3', '6.61']]


def test_no_extras_without_files(instance):
    inst = analysis.Instance(instance, config.load(instance))
    assert inst.set_kinds == [] and inst.tables == set() and 'regulation' not in inst.ANNOTATIONS


def test_fetch_extras_downloads_only_changed_files(tmp_path, monkeypatch):
    cfg = {'extra_files': {'base': 'https://example.org/', 'regulation': 'regulation.tab',
                           'complex': 'https://other.org/c.tab'}}
    etags, got = {'https://example.org/regulation.tab': '"a"', 'https://other.org/c.tab': '"b"'}, []
    monkeypatch.setattr(extras, '_head', lambda url: {'etag': etags[url], 'last_modified': 'today'})

    def fake_download(url, path):
        got.append(url)
        open(path, 'w').write('x')

    monkeypatch.setattr(extras, 'download', fake_download)
    d, changed = extras.fetch_extras(str(tmp_path), cfg, log=lambda *a: None)
    assert changed and sorted(got) == sorted(etags)
    assert json.load(open(os.path.join(d, 'manifest.json')))['regulation']['etag'] == '"a"'
    assert extras.fetch_extras(str(tmp_path), cfg, log=lambda *a: None) == (d, False) and len(got) == 2
    etags['https://other.org/c.tab'] = '"c"'
    assert extras.fetch_extras(str(tmp_path), cfg, log=lambda *a: None)[1] and got[-1] == 'https://other.org/c.tab'
    with pytest.raises(ValueError, match='unknown kinds: bogus'):
        extras.fetch_extras(str(tmp_path), {'extra_files': {'bogus': 'x'}})


def test_builds_without_extra_tables_still_load(instance):
    """A build made before extra files existed (no gene_sets or regulation tables) still serves."""
    import sqlite3
    db = os.path.join(instance, 'current', 'gene_list.sqlite')
    con = sqlite3.connect(db)
    for table in ('gene_sets', 'regulation', 'ptm', 'literature', 'complementation', 'protein_properties'):
        con.execute('DROP TABLE %s' % table)
    con.commit()
    con.close()
    inst = analysis.Instance(instance, config.load(instance))
    assert inst.set_kinds == [] and inst.tables == set()


def test_fetch_extras_without_etags_uses_date_and_size(tmp_path, monkeypatch):
    cfg = {'extra_files': {'refseq': 'https://ncbi.example/x.gff.gz'}}
    head, got = {'etag': None, 'last_modified': 'Mon', 'length': '10'}, []
    monkeypatch.setattr(extras, '_head', lambda url: dict(head))
    monkeypatch.setattr(extras, 'download', lambda url, path: (got.append(url), open(path, 'w').write('x')))
    d, changed = extras.fetch_extras(str(tmp_path), cfg, log=lambda *a: None)
    assert changed and os.path.exists(os.path.join(d, 'refseq.gz'))
    assert extras.fetch_extras(str(tmp_path), cfg, log=lambda *a: None)[1] is False and len(got) == 1
    head['last_modified'] = 'Tue'
    assert extras.fetch_extras(str(tmp_path), cfg, log=lambda *a: None)[1] and len(got) == 2


def test_fetch_extras_keeps_the_last_copy_when_a_server_is_down(tmp_path, monkeypatch):
    cfg = {'extra_files': {'variants': 'https://ebi.example/v.vcf.gz', 'refseq': 'https://ncbi.example/r.gff.gz'}}
    down, got = set(), []

    def head(url):
        if url in down:
            raise urllib.error.URLError(ConnectionRefusedError(111, 'Connection refused'))
        return {'etag': '"%d"' % len(got), 'last_modified': 'Mon'}

    monkeypatch.setattr(extras, '_head', head)
    monkeypatch.setattr(extras, 'download', lambda url, path: (got.append(url), open(path, 'w').write('x')))
    d, _ = extras.fetch_extras(str(tmp_path), cfg, log=lambda *a: None)
    before = json.load(open(os.path.join(d, 'manifest.json')))
    down.add('https://ebi.example/v.vcf.gz')
    logged = []
    d, changed = extras.fetch_extras(str(tmp_path), cfg, log=logged.append)
    assert changed and got[-1] == 'https://ncbi.example/r.gff.gz'          # refseq's ETag moved on
    assert json.load(open(os.path.join(d, 'manifest.json')))['variants'] == before['variants']
    assert any('WARNING: could not get variants' in line for line in logged)
    # no copy to fall back on: the update fails
    with pytest.raises(urllib.error.URLError):
        extras.fetch_extras(str(tmp_path / 'new'), cfg, log=lambda *a: None)


def test_wormbase_release_placeholder(monkeypatch):
    class Resp:
        def __init__(self, body):
            self.body = body

        def read(self):
            return self.body.encode()

        def __enter__(self):
            return self

        def __exit__(self, *a):
            pass

    monkeypatch.setattr(extras.urllib.request, 'urlopen',
                        lambda url, timeout: Resp('<a href="WS297/">x</a><a href="WS299/">y</a><a href="WS298/">z</a>'))

    def head(url):
        if 'WS299' in url:              # the newest release is still being filled
            raise extras.urllib.error.HTTPError(url, 404, 'missing', {}, None)
        return {'etag': '"1"'}

    monkeypatch.setattr(extras, '_head', head)
    url = 'https://ftp.ebi.ac.uk/pub/databases/wormbase/releases/{WS}/species/c_elegans/x.{WS}.vcf.gz'
    assert extras._resolve(url) == extras.WORMBASE_RELEASES + 'WS298/species/c_elegans/x.WS298.vcf.gz'


def test_readers_for_refseq_variants_and_gff(tmp_path):
    from gene_list import readers
    gff = tmp_path / 'ncbi.gff'
    gff.write_text('##gff-version 3\n'
                   'I\tRefSeq\tgene\t1\t9\t.\t+\t.\tID=gene-A;Dbxref=GeneID:111\n'
                   'I\tRefSeq\tmRNA\t1\t9\t.\t+\t.\tDbxref=GeneID:111,GenBank:NM_1.2;transcript_id=NM_1.2\n'
                   'I\tRefSeq\ttranscript\t1\t9\t.\t+\t.\tDbxref=GeneID:111;transcript_id=NR_5.1\n'
                   'I\tRefSeq\tmRNA\t1\t9\t.\t+\t.\tDbxref=GeneID:999;transcript_id=NM_9.1\n'
                   'I\tRefSeq\tCDS\t1\t9\t.\t+\t.\tDbxref=GeneID:111;protein_id=NP_1.1\n')
    assert list(extras.read_refseq(str(gff), {'111': 'WB:A'})) == [('WB:A', 'NM_1.2'), ('WB:A', 'NR_5.1')]
    vcf = tmp_path / 'v.vcf'
    vcf.write_text('##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from EnsEMBL VEP. '
                   'Format: Transcript|Gene|Consequence|Impact">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
                   'I\t5\tWBVar1\tC\tT\t.\t.\tSN=VC1;PN=gk1;CSQ=T1|WBGene1|missense_variant&splice_region_variant|M,'
                   'T2|WBGene1|intron_variant|L,T3|WBGene2|upstream_gene_variant|L\n'
                   'I\t9\tWBVar2\tC\tT\t.\t.\tSN=VC2\n'
                   'I\t12\tWBVar3\tC\tT\t.\t.\tCSQ=T1|WBGene1|stop_gained|H\n')
    gene = {'WBGENE1': 'WB:WBGene1', 'WBGENE2': 'WB:WBGene2'}.get
    assert list(extras.read_variants(str(vcf), lambda n: gene(n.upper()))) == [
        ('WB:WBGene1', 'WB:WBVar1', 'gk1', 'missense_variant, splice_region_variant'),
        ('WB:WBGene2', 'WB:WBVar1', 'gk1', 'upstream_gene_variant'),
        ('WB:WBGene1', 'WB:WBVar3', 'WBVar3', 'stop_gained')]
    wbgff = tmp_path / 'wb.gff'
    wbgff.write_text('I\tWormBase\tgene\t1\t9\t.\t+\t.\tID=Gene:WBGene1;curie=WB:WBGene1;sequence_name=Y1.1;'
                     'interpolated_map_position=-2.5\n'
                     'I\tWormBase\tmRNA\t1\t9\t.\t+\t.\tParent=Gene:WBGene1;wormpep=CE1\n'
                     'I\tWormBase\tmRNA\t1\t9\t.\t+\t.\tParent=Gene:WBGene1;wormpep=CE1\n')
    assert list(readers.read_gff_properties(str(wbgff), {'WB:WBGene1'})) == [
        ('WB:WBGene1', 'map_position', '-2.5'), ('WB:WBGene1', 'sequence_name', 'Y1.1'),
        ('WB:WBGene1', 'wormpep', 'CE1')]


def test_regulation_is_drawn_by_default(inst):
    assert inst.network_defaults == ['regulation']                # few interactions, but SGD's regulation data


def test_goslim_chemical_paper_and_coexpression_inputs(inst):
    sym = lambda r: [g['symbol'] for g in r['genes']]   # noqa: E731
    assert sym(inst.term_genes('goslim', 'GO:0006914')) == ['ATG1', 'ATG13']
    assert inst.search_terms('goslim', 'other')[0]['id'] == 'GO-slim:other'      # slim terms without a GO ID
    chem = inst.search_terms('chemical', 'hydroxy')[0]
    assert chem['id'] == 'chemical:hydroxyurea' and chem['genes'] == 2           # the amount is dropped
    assert inst.search_terms('chemical', 'caffeine')[0]['genes'] == 1
    assert inst.search_terms('paper', 'PMID:4') == inst.search_terms('paper', '4') == [
        {'id': 'PMID:4', 'name': 'Smith (2000) A paper', 'namespace': '', 'genes': 1,
         'url': 'https://pubmed.ncbi.nlm.nih.gov/4/'}]
    assert inst.search_terms('paper', 'smith paper')[0]['id'] == 'PMID:4'
    assert sym(inst.term_genes('paper', 'PMID:4')) == ['ATG1']
    hit = inst.search_terms('coexpression', 'atg1')[0]
    assert hit['id'] == 'SGD:S1'
    assert sym(inst.term_genes('coexpression', 'SGD:S1', top=2)) == ['ATG1', 'ATG13', 'ATG17']   # by rank
    row = inst.gene_table(['SGD:S1'], ['coexpressed', 'set:goslim', 'set:chemical'])[0]
    assert row == {'coexpressed': 'ATG13 | ATG17 | ACT1', 'set:goslim': 'autophagy',
                   'set:chemical': 'hydroxyurea | caffeine'}


def test_coexpression_and_paper_edges(inst):
    net = inst.network(['SGD:S1', 'SGD:S2', 'SGD:S4'], ['coexpression'])
    assert sorted((e['source'], e['target'], e['rank']) for e in net['edges']) == [
        ('SGD:S1', 'SGD:S2', 1), ('SGD:S1', 'SGD:S4', 3)]        # the pair once, at its best rank


def test_term_links(inst):
    assert inst.term_url('GO:0006914') == 'https://www.yeastgenome.org/go/GO:0006914'          # SGD's own page
    assert inst.term_url('CPX-1') == 'https://www.yeastgenome.org/complex/CPX-1'
    assert inst.term_url('IPR000719') == 'https://www.ebi.ac.uk/interpro/entry/InterPro/IPR000719/'
    assert inst.term_url('DOID:4') == 'https://www.alliancegenome.org/disease/DOID:4'
    assert inst.term_url('SGD:S4') == 'https://www.yeastgenome.org/locus/S4'                   # a regulator
    assert inst.term_url('ZZO:1') == 'https://www.ebi.ac.uk/ols4/ontologies/zzo/classes?obo_id=ZZO:1'
    assert inst.term_url('chemical:hydroxyurea') is None
    assert 'L-histidine+biosynthesis' in inst.term_url('YeastPathways:L-histidine biosynthesis')
    assert inst.enrich(['SGD:S1', 'SGD:S2', 'SGD:S3'], 'complex', fdr_cutoff=1)['terms'][0]['url'].endswith('CPX-1')


def test_term_nodes_and_feature_status(inst):
    net = inst.network(['SGD:S4', 'SGD:S6'], ['shared_go'], term_nodes=True)
    terms = [n for n in net['nodes'] if n.get('term')]
    assert [t['symbol'] for t in terms] == ['cytoskeleton organization', 'biological_process']
    assert sorted((e['source'], e['target']) for e in net['edges'])[0] == ('SGD:S4', 'term:shared_go:GO:0007010')
    assert inst.gene_table(['SGD:S1'], ['status'])[0]['status'] == 'Verified'


def test_wormbase_simplemine_fields(instance_extras):
    inst = analysis.Instance(instance_extras, config.load(instance_extras))
    cols = {k: (label, group) for k, label, group in inst.columns()}
    assert cols['sm:map_position'] == ('Genetic map position', 'WormBase SimpleMine')
    assert 'sm:balancer' not in cols                      # not in this file: no column
    rows = inst.gene_table(['SGD:S1', 'SGD:S2'], ['sm:transcript', 'sm:map_position', 'sm:expression_clusters'])
    assert rows[0]['sm:transcript'] == 'YGL180W.1, YGL180W.2' and rows[0]['sm:map_position'] == 'VII -1.5 +/- 0.0'
    assert rows[0]['sm:expression_clusters'] == 'Enriched in neurons; and gut'
    assert rows[1]['sm:map_position'] == ''               # N.A. is no data
    # transcripts and RNAi clones name their gene; an operon or TreeFam family stands for all its genes
    res = inst.resolve('ygl180w.2\nMV_YGL180W\nCEOP9\nTF105', keep_duplicates=True)
    assert [(m['input'], m['gene_id'], m['matched_by']) for m in res['matches']] == [
        ('ygl180w.2', 'SGD:S1', 'transcript'), ('MV_YGL180W', 'SGD:S1', 'rnai_clone'),
        ('CEOP9', 'SGD:S1', 'operon'), ('CEOP9', 'SGD:S2', 'operon'),
        ('TF105', 'SGD:S1', 'treefam'), ('TF105', 'SGD:S2', 'treefam')]
    assert not res['ambiguous']
    # WormPep and RefSeq IDs from the file; a RefSeq ID matches whatever its version
    res = inst.resolve('CE99\nNM_1.4\nnp_2.1')
    assert [m['gene_id'] for m in res['matches']] == ['SGD:S1', 'SGD:S1', 'SGD:S2'] and not res['unknown']


def test_browse_gene_sets(inst):
    # gene sets with no hierarchy (complexes, pathways, GO slim...) browse as one list at the top
    for kind in inst.set_kinds:
        if kind not in inst.term_kinds:
            continue
        assert kind in inst.browse_kinds()
        top = inst.term_children(kind)
        assert {t['id'] for t in top} == set(inst.sets[kind].term_genes) and all(t['children'] == 0 for t in top)
        assert inst.term_children(kind, top[0]['id']) == []


def test_held_extras_wait_for_the_next_alliance_release(tmp_path, monkeypatch):
    # the GO site's files are downloaded the first time, then kept while held, however often GO changes them
    cfg = {'extra_files': {'gaf': 'https://go.org/YEAST-mod.gaf.gz', 'regulation': 'https://sgd.org/regulation.tab'}}
    etags, got = {'https://go.org/YEAST-mod.gaf.gz': '"1"', 'https://sgd.org/regulation.tab': '"1"'}, []
    monkeypatch.setattr(extras, '_head', lambda url: {'etag': etags[url]})
    monkeypatch.setattr(extras, 'download', lambda url, path: (got.append(url), open(path, 'w').write('x')))
    hold = tuple(extras.GO_KINDS)
    d, changed = extras.fetch_extras(str(tmp_path), cfg, log=lambda *a: None, hold=hold)
    assert changed and len(got) == 2                                    # nothing to keep yet: both downloaded
    etags = {u: '"2"' for u in etags}
    assert extras.fetch_extras(str(tmp_path), cfg, log=lambda *a: None, hold=hold)[1]
    assert got[2:] == ['https://sgd.org/regulation.tab']                # the GAF waits
    assert json.load(open(os.path.join(d, 'manifest.json')))['gaf']['etag'] == '"1"'
    extras.fetch_extras(str(tmp_path), cfg, log=lambda *a: None)       # a new Alliance release: nothing held
    assert got[-1] == 'https://go.org/YEAST-mod.gaf.gz'
