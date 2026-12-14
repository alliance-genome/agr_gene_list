"""Download a MOD's input files from an Alliance release.

The Alliance file management system (FMS) lists each release's files by data type and sub type.
fetch() downloads the ones named in the config's [files] and [ontologies] into raw/<release>/ and
writes manifest.json there; files whose MD5 already matches are not downloaded again.
"""
import gzip
import hashlib
import json
import os
import shutil
import time
import urllib.error
import urllib.request

from . import config

FMS = 'https://fms.alliancegenome.org/api'
SITE_RELEASE = 'https://www.alliancegenome.org/api/releaseInfo'
TIMEOUT = 300
RETRIES = (5, 20, 60)      # seconds to wait before each retry; some servers (EBI) refuse connections now and then
# Every download says who it is: the GO site refuses Python's default User-Agent (Python-urllib) with a 403
USER_AGENT = 'gene-list/1.0 (Alliance Gene List Explorer; https://github.com/alliance-genome/agr_gene_list)'
_opener = urllib.request.build_opener()
_opener.addheaders = [('User-Agent', USER_AGENT)]
urllib.request.install_opener(_opener)


def retry(fn, *args):
    """fn(*args), retried after network errors (but not HTTP errors such as 404)."""
    for wait in RETRIES + (None,):
        try:
            return fn(*args)
        except urllib.error.HTTPError:
            raise
        except (urllib.error.URLError, ConnectionError, TimeoutError):
            if wait is None:
                raise
            time.sleep(wait)


def _get_json(url):
    def get():
        with urllib.request.urlopen(url, timeout=TIMEOUT) as resp:
            return json.load(resp)
    return retry(get)


def _version(v):
    return tuple(int(x) if x.isdigit() else 0 for x in v.split('.'))


def current_release():
    """The release the Alliance website is serving, when the FMS has its snapshot; else the FMS's current release.
    The FMS moves its current release on the planned release date, which can be days after the website (9.3.0 was
    live on the website on 2026-12-10 while the FMS still said 9.2.0 until 12-16)."""
    fms = _get_json(FMS + '/releaseversion/current')['releaseVersion']
    try:
        site = _get_json(SITE_RELEASE)['releaseVersion']
        if _version(site) > _version(fms) and release_files(site):
            return site
    except (urllib.error.URLError, ConnectionError, TimeoutError, KeyError, ValueError, TypeError):
        pass
    return fms


def release_files(release):
    """Return {(data type, sub type): file entry} for a release's snapshot."""
    snap = _get_json('%s/snapshot/release/%s' % (FMS, release))
    files = snap.get('snapShot', snap)['dataFiles']
    return {(f['dataType']['name'], f['dataSubType']['name']): f for f in files}


def wanted(cfg):
    """[(key, data type, sub type)] for the config: [files] by type, ontologies as ONTOLOGY/<name>."""
    out = [(t, t, sub) for t, sub in cfg['files'].items()]
    out += [('ONTOLOGY-' + name, 'ONTOLOGY', name) for name in sorted({n for _, n in config.ontology_names(cfg)})]
    # the GO ontology comes from the GO site when [extra_files] go_ontology names it
    if 'go_ontology' in cfg.get('extra_files', {}):
        out = [w for w in out if w[0] != 'ONTOLOGY-GO']
    return out


def md5(path):
    """MD5 of the file's content; the Alliance lists the MD5 of a .gz file's uncompressed content."""
    h = hashlib.md5()
    with (gzip.open if path.endswith('.gz') else open)(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


class IncompleteDownload(ConnectionError):
    """The connection closed before the whole file arrived (EBI's FTP server cuts some downloads short)."""


def download(url, path):
    """Download url to path, only replacing path once the whole file has arrived: its size matches the
    Content-Length, and a .gz file decompresses to the end. A cut-off download is retried like a refused
    connection."""
    def get():
        tmp = path + '.part'
        with urllib.request.urlopen(url, timeout=TIMEOUT) as resp, open(tmp, 'wb') as fh:
            expected = resp.headers.get('Content-Length')
            shutil.copyfileobj(resp, fh)
        size = os.path.getsize(tmp)
        if expected and expected.isdigit() and size != int(expected):
            os.remove(tmp)
            raise IncompleteDownload('%s: got %d of %s bytes' % (url, size, expected))
        if url.endswith('.gz'):
            try:
                with gzip.open(tmp, 'rb') as fh:
                    while fh.read(1 << 20):
                        pass
            except (EOFError, OSError) as e:
                os.remove(tmp)
                raise IncompleteDownload('%s: %s' % (url, e))
        os.replace(tmp, path)
    retry(get)


def fetch(raw_dir, cfg, release=None, log=print):
    """Download the release's files into raw_dir/<release>/; return that directory."""
    release = release or current_release()
    listing = release_files(release)
    out_dir = os.path.join(raw_dir, release)
    os.makedirs(out_dir, exist_ok=True)
    manifest = {'release': release, 'files': {}}
    missing = []
    for key, dtype, sub in wanted(cfg):
        entry = listing.get((dtype, sub))
        if entry is None:
            missing.append('%s/%s' % (dtype, sub))
            continue
        url = entry['s3Url']
        path = os.path.join(out_dir, os.path.basename(url))
        if os.path.exists(path) and md5(path) == entry.get('md5Sum'):
            log('  have %s' % os.path.basename(path))
        else:
            log('  downloading %s' % url)
            download(url, path)
            if entry.get('md5Sum') and md5(path) != entry['md5Sum']:
                raise RuntimeError('MD5 mismatch for %s' % url)
        manifest['files'][key] = {'file': os.path.basename(path), 'url': url, 'md5': entry.get('md5Sum'),
                                  'uploaded': entry.get('uploadDate')}
    if missing:
        raise RuntimeError('release %s has no file for %s' % (release, ', '.join(missing)))
    with open(os.path.join(out_dir, 'manifest.json'), 'w') as fh:
        json.dump(manifest, fh, indent=1)
    return out_dir
