"""PCR primers (gene_list.primers): Primer3 with SGD's Primer Design settings, on a fixed random sequence, and the
API on conftest's toy genes."""
import random

import pytest
from fastapi.testclient import TestClient

from gene_list import api, primers
from gene_list.sequences import reverse_complement

random.seed(7)
TEMPLATE = ''.join(random.choice('ACGT') for _ in range(1500))


def test_pairs_flank_the_target():
    pairs, notes = primers.design(TEMPLATE, 500, 900)
    assert 1 <= len(pairs) <= primers.NUM_RETURN
    for p in pairs:
        left, right = p['left'], p['right']
        product = TEMPLATE[left['start'] - 1:left['start'] - 1 + p['product']]
        assert product.startswith(left['sequence']) and product.endswith(reverse_complement(right['sequence']))
        assert left['start'] < 500 and right['start'] + right['length'] - 1 > 900       # around the target
        assert 18 <= left['length'] <= 23 and 57 <= left['tm'] <= 62 and 30 <= left['gc'] <= 70


def test_maximum_product_and_bad_ranges():
    pairs, _ = primers.design(TEMPLATE, 100, 1200, max_product=1350)
    assert pairs and all(1100 <= p['product'] <= 1350 for p in pairs)
    with pytest.raises(ValueError, match='maximum product size'):
        primers.design(TEMPLATE, 100, 900, max_product=500)
    with pytest.raises(ValueError, match='within the sequence'):
        primers.design(TEMPLATE, 900, 500)
    with pytest.raises(ValueError, match='within the sequence'):
        primers.design(TEMPLATE, 1, 2000)
    with pytest.raises(ValueError, match='no sequence'):
        primers.design('1234 \n', 1, 2)


def test_no_pairs_says_why():
    pairs, notes = primers.design('ACGT' * 300, 400, 600)
    assert pairs == [] and 'considered' in notes['PRIMER_LEFT_EXPLAIN']


def test_api(instance_extras):
    client = TestClient(api.create_app([instance_extras]))
    r = client.post('/sgd/api/primers', json={'sequence': TEMPLATE[:1200], 'start': 500, 'end': 900})
    assert r.status_code == 200, r.text
    j = r.json()
    assert j['pairs'] and j['offset'] == 0 and j['template_length'] == 1200
    p = j['pairs'][0]
    assert p['sequence'].startswith(p['left']['sequence']) and p['left']['from_start'] == p['left']['start']
    # a gene's template is its genomic DNA with up to 1 kb each side: the toy ATG1 (chrI 11-31) has 10 bases up
    r = client.post('/sgd/api/primers', json={'gene': 'SGD:S1'})
    assert r.status_code == 422 and 'within the sequence' in r.json()['detail']
    assert client.post('/sgd/api/primers', json={}).status_code == 422
    assert client.post('/sgd/api/primers', json={'gene': 'SGD:S6', 'strain': 'W303'}).status_code == 422  # no TUB1
