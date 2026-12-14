"""Downloading a release: the files the config names, checked against the Alliance's MD5 of their content."""
import gzip
import hashlib
import json
import os

import pytest

from gene_list import fetch

CFG = {'files': {'BGI': 'SGD', 'GAF': 'SGD'}, 'ontologies': {'go': 'GO'}}
CONTENT = {'BGI': b'{"data": []}', 'GAF': b'!gaf\n', 'ONTOLOGY': b'format-version: 1.2\n'}


def listing(bad=None):
    out = {}
    for dtype, sub in (('BGI', 'SGD'), ('GAF', 'SGD'), ('ONTOLOGY', 'GO'), ('GAF', 'WB')):
        body = CONTENT[dtype]
        out[(dtype, sub)] = {'s3Url': 'https://example.org/9.9.0/%s_%s.gz' % (dtype, sub),
                             'md5Sum': 'x' if dtype == bad else hashlib.md5(body).hexdigest()}
    return out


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
    assert sorted(manifest['files']) == ['BGI', 'GAF', 'ONTOLOGY-GO'] and len(downloads) == 3
    fetch.fetch(str(tmp_path), CFG, '9.9.0', log=lambda *a: None)
    assert len(downloads) == 3                        # unchanged files are not downloaded again


def test_fetch_checks_md5_and_missing_files(tmp_path, monkeypatch, downloads):
    monkeypatch.setattr(fetch, 'release_files', lambda release: listing(bad='GAF'))
    with pytest.raises(RuntimeError, match='MD5 mismatch'):
        fetch.fetch(str(tmp_path), CFG, '9.9.0', log=lambda *a: None)
    monkeypatch.setattr(fetch, 'release_files', lambda release: {})
    with pytest.raises(RuntimeError, match='no file for BGI/SGD'):
        fetch.fetch(str(tmp_path), CFG, '9.9.0', log=lambda *a: None)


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
