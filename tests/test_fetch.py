"""Downloading a release: the files the config names, from the Downloads page or else the FMS snapshot (checked
against the Alliance's MD5 of their content)."""
import gzip
import hashlib
import json
import os

import pytest

from gene_list import fetch

CFG = {'files': {'BGI': 'SGD', 'GAF': 'SGD'}, 'ontologies': {'go': 'GO'}}
DOWNLOADS_FILES = fetch.downloads_files         # the real one; tests replace it
GZ = gzip.compress(b'x' * 10, mtime=0)          # every file of the Downloads page tests
CONTENT = {'BGI': b'{"data": []}', 'GAF': b'!gaf\n', 'ONTOLOGY': b'format-version: 1.2\n'}


def listing(bad=None):
    out = {}
    for dtype, sub in (('BGI', 'SGD'), ('GAF', 'SGD'), ('ONTOLOGY', 'GO'), ('GAF', 'WB')):
        body = CONTENT[dtype]
        out[(dtype, sub)] = {'s3Url': 'https://example.org/9.9.0/%s_%s.gz' % (dtype, sub),
                             'md5Sum': 'x' if dtype == bad else hashlib.md5(body).hexdigest()}
    return out


@pytest.fixture(autouse=True)
def no_downloads_page(monkeypatch):
    """The Downloads page lists nothing unless a test says so."""
    monkeypatch.setattr(fetch, 'downloads_files', lambda release: {})


@pytest.fixture
def downloads(monkeypatch):
    got = []

    def fake_download(url, path):
        got.append(url)
        dtype = os.path.basename(url).split('_')[0]
        with gzip.open(path, 'wb') as fh:
            fh.write(CONTENT[dtype])

    monkeypatch.setattr(fetch, 'download', fake_download)
    return got


def test_fetch_writes_files_and_manifest(tmp_path, monkeypatch, downloads):
    monkeypatch.setattr(fetch, 'release_files', lambda release: listing())
    d = fetch.fetch(str(tmp_path), CFG, '9.9.0', log=lambda *a: None)
    manifest = json.load(open(os.path.join(d, 'manifest.json')))
    # the FMS's BGI file is the gene file (GENE)
    assert sorted(manifest['files']) == ['GAF', 'GENE', 'ONTOLOGY-GO'] and len(downloads) == 3
    assert {f['source'] for f in manifest['files'].values()} == {'fms'}
    fetch.fetch(str(tmp_path), CFG, '9.9.0', log=lambda *a: None)
    assert len(downloads) == 3                        # unchanged files are not downloaded again


def test_fetch_checks_md5_and_missing_files(tmp_path, monkeypatch, downloads):
    monkeypatch.setattr(fetch, 'release_files', lambda release: listing(bad='GAF'))
    with pytest.raises(RuntimeError, match='MD5 mismatch'):
        fetch.fetch(str(tmp_path), CFG, '9.9.0', log=lambda *a: None)
    monkeypatch.setattr(fetch, 'release_files', lambda release: {})
    with pytest.raises(RuntimeError, match='no file for GENE/SGD'):
        fetch.fetch(str(tmp_path), CFG, '9.9.0', log=lambda *a: None)


def page_entry(dtype, sub, date='2026-12-10T07:00:00Z'):
    return {'s3Url': 'https://download.example.org/9.9.0/downloads/%s_TSV_%s.tsv.gz' % (dtype, sub),
            'lastModified': date, 'size': len(GZ), 'fileType': 'TSV'}


def test_fetch_prefers_the_downloads_page(tmp_path, monkeypatch):
    """Files on the Downloads page come from there; the FMS gives the rest (ontologies, paralogy, variants by
    taxon), and the files the page can't serve yet (FMS_ONLY)."""
    cfg = {'mod': {'taxon': 'NCBITaxon:6239'}, 'ontologies': {'go': 'GO'},
           'files': {'BGI': 'WB', 'GENE-DESCRIPTION-TSV': 'WB', 'PHENOTYPE': 'WB', 'DISEASE-ALLIANCE': 'WB',
                     'VARIANT-ALLELE': 'NCBITaxon6239', 'PARALOGY': 'WB'}}
    page = {(t, 'WB'): page_entry(t, 'WB') for t in ('GENE', 'PHENOTYPE-ALLIANCE', 'DISEASE-ALLIANCE')}
    fms = {(t, s): {'s3Url': 'https://fms.example.org/9.9.0/%s_%s.json.gz' % (t, s),
                    'md5Sum': hashlib.md5(b'x' * 10).hexdigest(), 'uploadDate': '2023-09-21T00:00:00Z'}
           for t, s in (('PHENOTYPE', 'WB'), ('VARIANT-ALLELE', 'NCBITaxon6239'), ('PARALOGY', 'WB'),
                        ('ONTOLOGY', 'GO'), ('DISEASE-ALLIANCE', 'WB'))}
    monkeypatch.setattr(fetch, 'downloads_files', lambda release: page)
    monkeypatch.setattr(fetch, 'release_files', lambda release: fms)
    got = []

    def fake_download(url, path):
        got.append(url)
        with open(path, 'wb') as fh:
            fh.write(GZ)

    monkeypatch.setattr(fetch, 'download', fake_download)
    log = []
    d = fetch.fetch(str(tmp_path), cfg, '9.9.0', log=log.append)
    files = json.load(open(os.path.join(d, 'manifest.json')))['files']
    source = {k: (v['source'], v['file']) for k, v in files.items()}
    assert source == {'GENE': ('downloads', 'GENE_TSV_WB.tsv.gz'),             # BGI and its descriptions, in one
                      'DISEASE-ALLIANCE': ('downloads', 'DISEASE-ALLIANCE_TSV_WB.tsv.gz'),
                      'PHENOTYPE-ALLIANCE': ('fms', 'PHENOTYPE_WB.json.gz'),    # no term IDs on the page (FMS_ONLY)
                      'VARIANT-ALLELE': ('fms', 'VARIANT-ALLELE_NCBITaxon6239.json.gz'),    # not on the page
                      'PARALOGY': ('fms', 'PARALOGY_WB.json.gz'), 'ONTOLOGY-GO': ('fms', 'ONTOLOGY_GO.json.gz')}
    assert any('PARALOGY/WB: not on the Downloads page; the FMS file from 2023-09-21' in m for m in log)
    assert not any('ONTOLOGY' in m and 'not on the Downloads page' in m for m in log)
    n = len(got)
    fetch.fetch(str(tmp_path), cfg, '9.9.0', log=lambda *a: None)
    assert len(got) == n                  # kept: page files of the same date and size, FMS files of the same MD5
    page[('GENE', 'WB')] = page_entry('GENE', 'WB', date='2026-12-11T00:00:00Z')      # remade: downloaded again
    got.clear()
    fetch.fetch(str(tmp_path), cfg, '9.9.0', log=lambda *a: None)
    assert [u for u in got if 'download.example.org' in u] == [page[('GENE', 'WB')]['s3Url']]


def test_downloads_files_keeps_the_release_and_prefers_tsv(monkeypatch):
    listed = [dict(page_entry('GENE', 'SGD'), dataType='GENE', dataSubType='SGD', releaseVersion='9.9.0',
                   fileType=ft, s3Url=ft) for ft in ('JSON', 'TSV')]
    listed.append(dict(listed[0], releaseVersion='9.8.0', dataSubType='WB'))
    monkeypatch.setattr(fetch, '_get_json', lambda url: listed)
    assert {k: v['s3Url'] for k, v in DOWNLOADS_FILES('9.9.0').items()} == {('GENE', 'SGD'): 'TSV'}


def test_current_release_follows_the_website(monkeypatch):
    answers = {fetch.FMS + '/releaseversion/current': {'releaseVersion': '9.2.0'},
               fetch.SITE_RELEASE: {'releaseVersion': '9.3.0'}}
    monkeypatch.setattr(fetch, '_get_json', lambda url: answers[url])
    snapshots = {'9.3.0': listing()}
    monkeypatch.setattr(fetch, 'release_files', lambda release: snapshots.get(release, {}))
    assert fetch.current_release() == '9.3.0'
    snapshots.clear()                       # the FMS has no 9.3.0 snapshot yet
    assert fetch.current_release() == '9.2.0'
    answers[fetch.SITE_RELEASE] = {'releaseVersion': '9.1.0'}
    assert fetch.current_release() == '9.2.0'


def test_download_refuses_a_cut_off_file(tmp_path, monkeypatch):
    # EBI's FTP server sometimes closes the connection early: a short or broken .gz never replaces the file
    import io
    whole = gzip.compress(b'x' * 100000)

    class Resp(io.BytesIO):
        def __init__(self, body, length):
            super().__init__(body)
            self.headers = {'Content-Length': str(length)}

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

    monkeypatch.setattr(fetch, 'RETRIES', ())
    target = tmp_path / 'v.gz'
    target.write_bytes(whole)
    monkeypatch.setattr(fetch.urllib.request, 'urlopen', lambda *a, **k: Resp(whole[:50], len(whole)))
    with pytest.raises(fetch.IncompleteDownload, match='got 50 of'):
        fetch.download('https://ebi.example/v.gz', str(target))
    monkeypatch.setattr(fetch.urllib.request, 'urlopen', lambda *a, **k: Resp(whole[:50], 50))   # no true length
    with pytest.raises(fetch.IncompleteDownload):
        fetch.download('https://ebi.example/v.gz', str(target))
    assert target.read_bytes() == whole and not (tmp_path / 'v.gz.part').exists()       # the old copy stays
    monkeypatch.setattr(fetch.urllib.request, 'urlopen', lambda *a, **k: Resp(whole, len(whole)))
    fetch.download('https://ebi.example/v.gz', str(target))
    assert target.read_bytes() == whole


def test_fetch_takes_the_newest_human_gaf(tmp_path, monkeypatch):
    """The human GAF (FMS_LATEST) is the FMS's newest upload, not the release snapshot's, when that is newer."""
    cfg = {'mod': {'taxon': 'NCBITaxon:9606'}, 'files': {'GAF': 'HUMAN'}, 'ontologies': {}}
    snapshot = {('GAF', 'HUMAN'): {'s3Url': 'https://fms.example.org/9.2.0/GAF_HUMAN_0.gaf.gz',
                                   'md5Sum': hashlib.md5(b'x' * 10).hexdigest(), 'uploadDate': '2026-09-28T16:53:06'}}
    newer = {'s3Url': 'https://fms.example.org/10.0.0/GAF_HUMAN_0.gaf.gz',
             'md5Sum': hashlib.md5(b'x' * 10).hexdigest(), 'uploadDate': '2026-11-18T18:35:50'}
    monkeypatch.setattr(fetch, 'release_files', lambda release: snapshot)
    got = []

    def fake_download(url, path):
        got.append(url)
        with open(path, 'wb') as fh:
            fh.write(GZ)

    monkeypatch.setattr(fetch, 'download', fake_download)
    url_of = lambda d: json.load(open(os.path.join(d, 'manifest.json')))['files']['GAF']['url']  # noqa: E731
    monkeypatch.setattr(fetch, 'latest_file', lambda t, s: newer)
    assert url_of(fetch.fetch(str(tmp_path / 'a'), cfg, '9.9.0', log=lambda *a: None)) == newer['s3Url']
    # an older "latest" (or none) leaves the snapshot's
    monkeypatch.setattr(fetch, 'latest_file', lambda t, s: dict(newer, uploadDate='2026-01-01'))
    assert url_of(fetch.fetch(str(tmp_path / 'b'), cfg, '9.9.0', log=lambda *a: None)) == \
        snapshot[('GAF', 'HUMAN')]['s3Url']

    def down(t, s):
        raise fetch.urllib.error.URLError('refused')

    monkeypatch.setattr(fetch, 'latest_file', down)
    log = []
    assert url_of(fetch.fetch(str(tmp_path / 'c'), cfg, '9.9.0', log=log.append)) == \
        snapshot[('GAF', 'HUMAN')]['s3Url']
    assert any('could not ask the FMS for the newest GAF/HUMAN' in m for m in log)


def test_latest_file_picks_the_newest(monkeypatch):
    monkeypatch.setattr(fetch, '_get_json', lambda url: [
        {'s3Url': 'a', 'uploadDate': '2026-09-28'}, {'s3Url': 'b', 'uploadDate': '2026-11-18'}, {'uploadDate': 'z'}])
    assert fetch.latest_file('GAF', 'HUMAN')['s3Url'] == 'b'
    monkeypatch.setattr(fetch, '_get_json', lambda url: [])
    assert fetch.latest_file('GAF', 'HUMAN') is None
