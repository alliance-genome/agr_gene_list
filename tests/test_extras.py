"""The MOD's extra files (SGD: regulation, complexes, pathways, domains, PTMs, literature, complementation, protein
properties): download, build, and what they add to the analysis."""
import json
import os

import pytest

from gene_list import analysis, config, extras


@pytest.fixture
def inst(instance_extras):
    return analysis.Instance(instance_extras, config.load(instance_extras))


def test_extras_add_categories_terms_and_tables(inst):
    assert inst.set_kinds == ['regulator', 'complex', 'pathway', 'domain']
    assert inst.tables == {'regulation', 'ptm', 'literature', 'complementation', 'protein_properties'}
    assert list(inst.categories)[-4:] == ['regulator', 'complex', 'pathway', 'domain']
    assert {'regulation', 'shared_complex', 'shared_pathway', 'shared_domain'} <= set(inst.network_kinds)
    sym = lambda r: [g['symbol'] for g in r['genes']]   # noqa: E731
    assert sym(inst.term_genes('complex', 'CPX-1')) == ['ATG1', 'ATG13', 'ATG17']    # the small molecule is skipped
    assert sym(inst.term_genes('pathway', 'YeastPathways:actin pathway')) == ['ACT1', 'TUB1']
    assert sym(inst.term_genes('domain', 'IPR000719')) == ['ATG1', 'CDC28']
    # regulator sets are named after the regulator; the unknown regulator NOPE is skipped
    assert inst.search_terms('regulator', 'ACT1') == [{'id': 'SGD:S4', 'name': 'ACT1', 'namespace': '', 'genes': 2}]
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
                 'protein_properties'):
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
