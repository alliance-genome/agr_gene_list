"""Strain variants (gene_list.variants) and the Variant Viewer's API, on conftest's toy genome (S288C and W303)."""
import random

import pytest
from fastapi.testclient import TestClient

from gene_list import api, variants


@pytest.fixture
def client(instance_extras):
    return TestClient(api.create_app([instance_extras]))


def test_a_strains_locus_is_aligned_and_its_differences_found():
    random.seed(3)
    ref = ''.join(random.choice('ACGT') for _ in range(3000))
    s = list(ref)
    s[100] = 'A' if s[100] != 'A' else 'C'
    strain = ''.join(s[:1500]) + 'TTTT' + ''.join(s[1500:2500]) + ''.join(s[2510:])
    window = 'GGGGCCCC' * 40 + strain + 'ACACAC' * 50          # a window wider than the locus
    cols = variants.align_locus(ref, window)
    assert ''.join(r for r, _ in cols if r != '-') == ref
    assert variants.edits(cols) == [['S', 101, ref[100], s[100]], ['I', 1500, '', 'TTTT'],
                                    ['D', 2501, ref[2500:2510], '']]
    assert variants.identity(cols) == pytest.approx(2989 / 2990)        # gaps left out
    assert variants.edits(variants.align_locus(ref, 'AA' + ref + 'CC')) == []
    # a strain's contig ending inside the locus: not a deletion
    assert variants.edits(variants.align_locus(ref, 'TT' + ref[:2900]), (False, True))[-1] == ['U', 2901, 3000]


def test_variants_are_classified_against_the_gene_model():
    # 3 bases upstream, coding 4-9 (ATG AAA), an intron 10-12, coding 13-18 (TTT TAA), 2 downstream
    locus = 'CCC' + 'ATGAAA' + 'GTA' + 'TTTTAA' + 'GG'
    by = {'W303': [['S', 9, 'A', 'G'], ['S', 11, 'T', 'C'], ['I', 14, '', 'TTT']],
          'SK1': [['S', 9, 'A', 'G'], ['S', 15, 'T', 'A'], ['D', 2, 'C', '']],
          'Y55': [['S', 16, 'T', 'G']]}
    out = {(v['kind'], v['pos']): v for v in variants.classify(locus, 3, 15, [(4, 9), (13, 18)], by)}
    assert out[('SNP', 9)]['effect'] == 'synonymous' and out[('SNP', 9)]['strains'] == ['W303', 'SK1']
    assert out[('SNP', 15)]['aa'] == 'F3L' and out[('SNP', 15)]['effect'] == 'missense'
    assert out[('SNP', 16)]['effect'] == 'stop lost'
    assert out[('SNP', 11)]['region'] == 'intron' and out[('deletion', 2)]['region'] == 'upstream'
    assert out[('insertion', 14)]['effect'] == 'in-frame'
    rows, cols = variants.star_alignment(locus, by, ['W303', 'SK1'])
    assert dict(rows)['W303'] == 'CCCATGAAGGCATTTTTTTAAGG' and cols[14:17] == [0, 0, 0]


def test_locus_flanks_reach_the_neighbouring_genes():
    models = {'a': ('chrI', '+', 100, 200, 'gene', [(100, 200)]), 'b': ('chrI', '-', 260, 300, 'gene', [(260, 300)]),
              'c': ('chrI', '+', 3000, 3100, 'gene', [(3000, 3100)])}
    f = variants.flanks(models)
    assert f['a'] == (1000, 59) and f['b'] == (1000, 59) and f['c'][0] == 1000


def test_domains_are_merged_for_drawing():
    rows = [('IPR1', 'Zn', 10, 40), ('IPR1', 'Zn', 12, 45), ('IPR2', 'Kinase', 100, 300), ('IPR1', 'Zn', 400, 420)]
    assert variants.merge_domains(rows) == [{'id': 'IPR1', 'name': 'Zn', 'start': 10, 'end': 45},
                                            {'id': 'IPR2', 'name': 'Kinase', 'start': 100, 'end': 300},
                                            {'id': 'IPR1', 'name': 'Zn', 'start': 400, 'end': 420}]


def test_a_genes_variants(client):
    # ATG1: W303's has no intron; S288C's 20-25 (locus 10-15) and the GGG codon after it are missing in W303
    r = client.post('/sgd/api/variants', json={'gene': 'SGD:S1'}).json()
    assert (r['locus'], r['up'], r['down'], r['exons']) == ('ATGAAATTTGTATGTGGGTAACCCCC', 0, 5, [[1, 9], [16, 21]])
    v = {(x['kind'], x['pos']): x for x in r['variants']}
    assert v[('deletion', 10)]['ref'] == 'GTATGTGGG' and v[('deletion', 10)]['effect'] == 'in-frame'
    assert v[('SNP', 24)]['region'] == 'downstream' and v[('SNP', 24)]['chrom_pos'] == 34
    assert r['strains'][0]['strain'] == 'W303' and r['strains'][0]['protein_score'] == 1.0
    assert r['aligned'] == [['W303', 'ATGAAATTT---------TAACCTCA']]
    # a gene that is not an ORF has none; a list's scores leave such genes out
    assert client.post('/sgd/api/variants', json={'gene': 'SGD:S5'}).status_code == 422
    j = client.post('/sgd/api/variant-scores', json={'genes': ['SGD:S1', 'SGD:S4', 'SGD:S5']}).json()
    assert [g['symbol'] for g in j['genes']] == ['ATG1', 'ACT1'] and j['left_out'] == ['CDC28']
    assert j['genes'][0]['scores']['W303'] == {'dna': 1.0, 'protein': 1.0, 'snps': 2, 'indels': 1}
