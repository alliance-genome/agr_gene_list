"""Strain alignments (gene_list.alignment) on conftest's toy genome: S288C and W303."""
import shutil

import pytest
from fastapi.testclient import TestClient

from gene_list import alignment, api


@pytest.fixture
def client(instance_extras):
    return TestClient(api.create_app([instance_extras]))


def test_coding_dna_follows_the_protein_alignment_codon_by_codon():
    assert alignment.thread_codons('M-KF', 'ATGAAATTTTAA') == ('ATG---AAATTT', 'TAA')
    assert alignment.thread_codons('MK', 'ATGAAATT') == ('ATGAAA', 'TT')        # an incomplete codon left over


def test_columns_are_coloured_as_on_sgd():
    # the share of a column's residues that are the most common one, gaps left out
    rows = ['MKFAAAAAAA', 'MKLAAAAAAA', 'M-FAAAAAAA', 'MKFAAAAAAA']
    assert alignment.column_levels(rows)[:3] == ['identical', 'identical', 'medium']        # F 3 of 4: 75%
    assert alignment.column_levels(['A'] * 9 + ['C'])[0] == 'high'                         # 90%
    assert alignment.column_levels(['AB', 'CB'])[0] == 'low'


def test_rows_are_compared_with_the_reference():
    out = alignment.compare([('S288C', 'MKF-'), ('W303', 'MKLA'), ('SK1', 'M-F-')])
    assert out == [{'differences': 0, 'identity': 100.0}, {'differences': 2, 'identity': 66.7},
                   {'differences': 1, 'identity': 66.7}]


def test_newick_trees_are_read():
    t = alignment.parse_newick('((S288C:0.001,W303:0.002):0.003,SK1:0.01);')
    assert [c['name'] for c in t['children'][0]['children']] == ['S288C', 'W303']
    assert t['children'][1] == {'name': 'SK1', 'length': 0.01, 'children': []}


def fake_clustalo(named, timeout=None):
    """Pads each sequence at its end, as an alignment of sequences that differ only at their ends would be."""
    n = max(len(s) for _, s in named)
    return {name: s.ljust(n, '-') for name, s in named}, '(%s);' % ','.join('%s:0.1' % name for name, _ in named)


def test_strain_alignment_of_a_gene(client, monkeypatch):
    monkeypatch.setattr(alignment, 'clustalo', fake_clustalo)
    monkeypatch.setattr(alignment, '_cache', type(alignment._cache)())
    r = client.post('/sgd/api/strain-alignment', json={'gene': 'SGD:S1'})
    assert r.status_code == 200, r.text
    j = r.json()
    # ATG1: S288C's protein is MKFG (its intron spliced out), W303's MKF
    assert [(x['strain'], x['aligned']) for x in j['protein']['rows']] == [('S288C', 'MKFG'), ('W303', 'MKF-')]
    assert j['protein']['levels'] == 'iiii'
    # the coding DNA follows codon by codon; the stop codons line up at the end
    assert [x['aligned'] for x in j['dna']['rows']] == ['ATGAAATTTGGGTAA', 'ATGAAATTT---TAA']
    assert j['protein']['rows'][1]['differences'] == 1 and j['dna']['rows'][1]['identity'] == 80.0
    assert j['symbol'] == 'ATG1' and [c['name'] for c in j['tree']['children']] == ['S288C', 'W303']
    # the reference alone is not an alignment; a gene without a coding sequence has none
    assert client.post('/sgd/api/strain-alignment', json={'gene': 'SGD:S1', 'strains': ['S288C']}).status_code == 422
    assert client.post('/sgd/api/strain-alignment', json={'gene': 'SGD:S5'}).status_code == 422
    assert client.post('/sgd/api/strain-alignment', json={'gene': 'SGD:nope'}).status_code == 422


@pytest.mark.skipif(not shutil.which(alignment.CLUSTALO), reason='Clustal Omega is not installed')
def test_clustal_omega_aligns_and_gives_a_tree():
    aligned, newick = alignment.clustalo([('a', 'MKFGLLV'), ('b', 'MKFLLV'), ('c', 'MKFGLLA')])
    assert set(aligned) == {'a', 'b', 'c'} and len({len(s) for s in aligned.values()}) == 1
    assert aligned['b'].replace('-', '') == 'MKFLLV' and all(n in newick for n in 'abc')
