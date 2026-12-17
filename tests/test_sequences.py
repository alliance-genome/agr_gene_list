"""Gene and region sequences from the genome and gene models (conftest's toy genome: CHR_I, CHR_MT)."""
import pytest
from fastapi.testclient import TestClient

from gene_list import api, sequences


@pytest.fixture
def client(instance_extras):
    return TestClient(api.create_app([instance_extras]))


def seqs(client, genes, **kw):
    r = client.post('/sgd/api/sequences', json={'genes': genes, **kw})
    assert r.status_code == 200, r.text
    return r.json()


def by_symbol(res):
    return {s['symbol']: s for s in res['sequences']}


def test_config_lists_chromosomes_and_links(client):
    cfg = client.get('/sgd/api/config').json()
    assert cfg['chromosomes'] == [{'name': 'chrI', 'length': 48}, {'name': 'chrmt', 'length': 12}]
    assert '{loc}' in cfg['sequence_links']['jbrowse']


def test_genomic_runs_from_start_to_stop_codon_with_introns(client):
    s = by_symbol(seqs(client, ['SGD:S1', 'SGD:S4']))
    assert s['ATG1']['seq'] == 'ATGAAATTTGTATGTGGGTAA' and (s['ATG1']['start'], s['ATG1']['end']) == (11, 31)
    assert s['ATG1']['introns'] == 1
    assert s['ACT1']['seq'] == 'ATGTGGTGA' and s['ACT1']['strand'] == '-'      # the minus strand, read 5' to 3'


def test_flanks_follow_the_strand(client):
    s = by_symbol(seqs(client, ['SGD:S1', 'SGD:S4'], up=3, down=2))
    assert s['ATG1']['seq'] == 'CCC' + 'ATGAAATTTGTATGTGGGTAA' + 'CC' and s['ATG1']['start'] == 8
    # upstream of a minus-strand gene is to its right: chrI 46-48 (AAA), read as TTT; downstream 35-36 (CC) as GG
    assert s['ACT1']['seq'] == 'TTT' + 'ATGTGGTGA' + 'GG' and (s['ACT1']['start'], s['ACT1']['end']) == (35, 48)
    mt = by_symbol(seqs(client, ['SGD:S8'], up=5))['HHF1']
    assert mt['seq'] == 'ATGTGAATATAA' and mt['notes'] == ['flank stops at the end of chrmt']


def test_coding_and_protein(client):
    coding = by_symbol(seqs(client, ['SGD:S1', 'SGD:S4', 'SGD:S7'], kind='coding'))
    assert coding['ATG1']['seq'] == 'ATGAAATTTGGGTAA' and coding['ACT1']['seq'] == 'ATGTGGTGA'
    assert coding['TUB2']['seq'] == 'CCCCCC'          # its CDS names a parent the file lacks: YFL037W_...
    protein = by_symbol(seqs(client, ['SGD:S1', 'SGD:S4', 'SGD:S8'], kind='protein'))
    assert protein['ATG1']['seq'] == 'MKFG' and protein['ACT1']['seq'] == 'MW'
    assert protein['HHF1']['seq'] == 'MWM'            # yeast mitochondrial code: TGA is W, ATA is M


def test_pseudogenes_and_genes_without_sequence(client):
    res = seqs(client, ['SGD:S3', 'SGD:S5', 'SGD:S6'], kind='coding')
    assert by_symbol(res)['ATG17']['seq'] == 'ATGAAA' and by_symbol(res)['ATG17']['notes']
    # CDC28 has a gene model but no coding sequence; TUB1 has no gene model at all
    assert res['missing'] == [{'id': 'SGD:S5', 'symbol': 'CDC28', 'strain': 'S288C', 'model': True},
                              {'id': 'SGD:S6', 'symbol': 'TUB1', 'strain': 'S288C', 'model': False}]
    assert by_symbol(seqs(client, ['SGD:S5']))['CDC28']['seq'] == 'AAA'     # its genomic DNA is the feature


def test_reverse_complement(client):
    assert by_symbol(seqs(client, ['SGD:S4'], reverse=True))['ACT1']['seq'] == 'TCACCACAT'
    assert by_symbol(seqs(client, ['SGD:S4'], kind='protein', reverse=True))['ACT1']['seq'] == 'MW'


def test_region(client):
    def region(**kw):
        return client.post('/sgd/api/sequence-region', json=kw)
    r = region(chrom='chrI', start=11, end=19).json()
    assert r['seq'] == 'ATGAAATTT' and r['strand'] == '+'
    assert region(chrom='chrI', start=19, end=11).json()['seq'] == 'AAATTTCAT'      # end first: minus strand
    assert region(chrom='chrI', start=11, end=19, reverse=True).json()['strand'] == '-'
    assert region(chrom='chrI', start=40, end=900).json()['end'] == 48
    assert region(chrom='chrX', start=1, end=5).status_code == 422
    assert region(chrom='chrI', start=100, end=200).status_code == 422
    assert region(chrom='chrI', start=1, end=sequences.MAX_REGION + 1).status_code == 422


def test_bad_requests(client):
    assert client.post('/sgd/api/sequences', json={'genes': ['SGD:S1'], 'kind': 'rna'}).status_code == 422
    assert client.post('/sgd/api/sequences', json={'genes': ['SGD:S1'], 'up': 10**6}).status_code == 422


def test_species_without_a_genome(instance):
    c = TestClient(api.create_app([instance]))
    assert c.get('/sgd/api/config').json()['chromosomes'] == []
    assert c.post('/sgd/api/sequences', json={'genes': ['SGD:S1']}).status_code == 422


def test_translate():
    assert sequences.translate('ATGTGATAA') == 'M*'
    assert sequences.translate('ATGTGAATA', 3) == 'MWM'
    assert sequences.translate('ATGNNN') == 'MX'


# ----- restriction fragments and six-frame translations (SGD's EMBOSS restrict and remap)

SITES = 'ATGGAATTCAAAGCTTTGGCTAGCAAATAA'     # EcoRI G^AATTC at 4-9, AluI AG^CT at 12-15, NheI G^CTAGC at 19-24


def test_restriction_sites_give_cuts_and_fragments():
    cutting, not_cutting = sequences.restriction_sites(SITES)
    c = {r['enzyme']: r for r in cutting}
    assert c['EcoRI']['site'] == 'G^AATT_C' and c['EcoRI']['cuts'] == [4] and c['EcoRI']['fragments'] == [4, 26]
    assert c['AluI']['cuts'] == [13] and 'AluBI' in c['AluI']['also']        # isoschizomers are listed once
    assert c['NheI']['cuts'] == [19] and c['BmtI']['cuts'] == [23]           # neoschizomers cut elsewhere
    nothing = [r['enzyme'] for r in not_cutting]
    assert 'BamHI' in nothing and 'EcoRI' not in nothing
    names = [r['enzyme'] for r in cutting] + nothing
    assert len(names) == len(set(names)) == len(sequences.enzymes())
    assert all(len(e.site) >= 4 and e.suppl for e, _ in sequences.enzymes())   # commercial, 4+ base sites


def test_restriction_sites_give_ends_as_sgds_restriction_mapper():
    cutting, not_cutting = sequences.restriction_sites(SITES + 'GGTACC')     # KpnI GGTAC^C
    c = {r['enzyme']: r for r in cutting}
    assert (c['EcoRI']['type'], c['EcoRI']['overhang'], c['EcoRI']['size']) == ("5' overhang", 4, 6)
    assert (c['KpnI']['type'], c['KpnI']['overhang']) == ("3' overhang", 4)
    assert (c['AluI']['type'], c['AluI']['overhang'], c['AluI']['size']) == ('blunt end', 0, 4)
    bam = next(r for r in not_cutting if r['enzyme'] == 'BamHI')
    assert (bam['site'], bam['type']) == ('G^GATC_C', "5' overhang")


def test_clean_dna_takes_pasted_sequences():
    assert sequences.clean_dna('>my seq\n1 acgt nnRY\n61 gg\n') == 'ACGTNNRYGG'
    for bad in ('', '>only a header\n', 'ACGU', 'MKLV PEPTIDE'):
        try:
            sequences.clean_dna(bad)
        except ValueError:
            continue
        raise AssertionError(bad)


def test_six_frame_marks_cuts_over_the_translations():
    cutting, _ = sequences.restriction_sites(SITES)
    text = sequences.six_frame(SITES, [r for r in cutting if r['enzyme'] in ('EcoRI', 'AluI')])
    lines = text.splitlines()
    seq_line = next(i for i, line in enumerate(lines) if line.startswith('  1 '))
    assert lines[seq_line] == '  1 %s 30' % SITES
    col = lambda line, s: line.index(s) - 4          # noqa: E731  (sequence starts at column 4)
    assert col(lines[seq_line - 4], '|') == 4                     # EcoRI cuts before base 5 (0-based 4)
    assert 'EcoRI' in lines[seq_line - 5] and 'AluI' in lines[seq_line - 5]
    assert lines[seq_line - 3] == ' +1  M  E  F  K  A  L  A  S  K  *'           # amino acids under codon middles
    assert lines[seq_line + 1] == '    ' + 'TACCTTAAGTTTCGAAACCGATCGTTTATT'
    assert lines[seq_line + 2].startswith(' -1  H  F  E') and lines[seq_line + 2].endswith('F  L')


def analysis(client, **kw):
    return client.post('/sgd/api/sequence-analysis', json=kw)


def test_sequence_analysis_of_genes_and_regions(client):
    r = analysis(client, analysis='restriction', gene='SGD:S1')
    assert r.status_code == 200, r.text
    j = r.json()
    assert (j['symbol'], j['kind'], j['length'], j['table']) == ('ATG1', 'genomic', 21, 1)
    assert j['rebase'].startswith('REBASE ') and len(j['enzymes']) + len(j['not_cutting']) == \
        len(sequences.enzymes())
    # flanks and coding DNA as the sequence table gives them
    assert analysis(client, analysis='restriction', gene='SGD:S1', up=3, down=2).json()['length'] == 26
    assert analysis(client, analysis='restriction', gene='SGD:S1', kind='coding').json()['length'] == 15
    # a mitochondrial region reads with the yeast mitochondrial code: ATG TGA ATA TAA is M W M stop
    j = analysis(client, analysis='six-frame', chrom='chrmt', start=1, end=12).json()
    assert j['table'] == 3 and j['kind'] == 'region' and ' +1  M  W  M  *' in j['text'].splitlines()


def test_sequence_analysis_of_a_pasted_sequence(client):
    j = analysis(client, analysis='restriction', sequence='>x\n' + SITES.lower()).json()
    assert (j['kind'], j['length'], j['table']) == ('pasted', 30, 1) and 'chrom' not in j
    assert next(r for r in j['enzymes'] if r['enzyme'] == 'EcoRI')['cuts'] == [4]
    # reverse complement: EcoRI's site (a palindrome, bases 4-9) is at 22-27, cut after its G
    j = analysis(client, analysis='restriction', sequence=SITES, reverse=True).json()
    assert next(r for r in j['enzymes'] if r['enzyme'] == 'EcoRI')['cuts'] == [22]
    j = analysis(client, analysis='six-frame', sequence=SITES).json()
    assert ' +1  M  E  F  K  A  L  A  S  K  *' in j['text'].splitlines()
    assert analysis(client, analysis='restriction', sequence='PEPTIDE').status_code == 422


def test_sequence_analysis_rejects_what_it_cannot_do(client, monkeypatch):
    assert analysis(client, analysis='blast', gene='SGD:S1').status_code == 422
    assert analysis(client, analysis='restriction', gene='SGD:S1', kind='protein').status_code == 422
    assert analysis(client, analysis='restriction', gene='SGD:nope').status_code == 422
    assert analysis(client, analysis='restriction').status_code == 422
    monkeypatch.setattr(sequences, 'MAX_ANALYSIS', 10)
    r = analysis(client, analysis='six-frame', gene='SGD:S1')
    assert r.status_code == 422 and 'at most 10' in r.json()['detail']


# ----- other strains (SGD's assemblies; conftest's toy W303), read from the build per request


def test_strains_are_listed_and_read_per_request(client):
    assert client.get('/sgd/api/config').json()['strains'] == ['S288C', 'W303']
    res = seqs(client, ['SGD:S1', 'SGD:S4', 'SGD:S6'], strains=['S288C', 'W303'])
    # each gene in each strain, gene by gene; TUB1 is in neither
    assert [(s['symbol'], s['strain']) for s in res['sequences']] == [
        ('ATG1', 'S288C'), ('ATG1', 'W303'), ('ACT1', 'S288C'), ('ACT1', 'W303')]
    w = {s['symbol']: s for s in res['sequences'] if s['strain'] == 'W303'}
    assert w['ATG1']['seq'] == 'ATGAAATTTTAA' and w['ATG1']['introns'] == 0          # no intron in W303
    assert (w['ATG1']['chrom'], w['ATG1']['start'], w['ATG1']['end']) == ('JRIU01000001.1', 3, 14)
    assert w['ACT1']['seq'] == 'ATGTGGTGA' and w['ACT1']['strand'] == '-'
    assert res['missing'] == [{'id': 'SGD:S6', 'symbol': 'TUB1', 'strain': s, 'model': False}
                              for s in ('S288C', 'W303')]
    assert res['strains'] == ['S288C', 'W303']


def test_strain_flanks_coding_and_protein(client):
    w = by_symbol(seqs(client, ['SGD:S1'], strains=['W303'], up=5, down=1))['ATG1']
    # 5 upstream reach past the contig's start: 2 bases there, and a note
    assert w['seq'] == 'GG' + 'ATGAAATTTTAA' + 'C' and w['start'] == 1 and w['notes']
    assert by_symbol(seqs(client, ['SGD:S1'], strains=['W303'], kind='protein'))['ATG1']['seq'] == 'MKF'
    assert seqs(client, ['SGD:S1'])['sequences'][0]['strain'] == 'S288C'               # the default
    r = client.post('/sgd/api/sequences', json={'genes': ['SGD:S1'], 'strains': ['Nope']})
    assert r.status_code == 422 and 'Nope' in r.json()['detail']


def test_strain_requests_are_capped(client, monkeypatch):
    monkeypatch.setattr(sequences, 'MAX_SEQUENCES', 3)
    assert client.post('/sgd/api/sequences', json={'genes': ['SGD:S1', 'SGD:S4', 'SGD:S6']}).status_code == 200
    r = client.post('/sgd/api/sequences', json={'genes': ['SGD:S1', 'SGD:S4'], 'strains': ['S288C', 'W303']})
    assert r.status_code == 422 and 'at most 3' in r.json()['detail']


def test_strain_analysis(client):
    j = analysis(client, analysis='six-frame', gene='SGD:S1', strain='W303').json()
    assert (j['strain'], j['length'], j['chrom']) == ('W303', 12, 'JRIU01000001.1')
    assert ' +1  M  K  F  *' in j['text'].splitlines()
    r = analysis(client, analysis='restriction', gene='SGD:S6', strain='W303')
    assert r.status_code == 422 and 'W303' in r.json()['detail']


def test_contig_names():
    assert sequences.contig_name('gi|696448743|gb|JRIU01000216.1|') == 'JRIU01000216.1'
    assert sequences.contig_name('chrI') == 'chrI'
