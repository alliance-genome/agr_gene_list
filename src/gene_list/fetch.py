"""Download a MOD's input files from an Alliance release.

Each file named in the config's [files] (data type = sub type) comes from the release's Downloads page
(www.alliancegenome.org/downloads, listed by /api/downloads): files made for that release. The Alliance file
management system (FMS) snapshot of a release also lists files by data type and sub type, but many are carried
over from earlier releases (in 9.3.0: paralogy from 2023, disease and orthology from 9.0.0), so it is used only
for what the Downloads page lacks: the ontologies, paralogy, and a few data types for some species (FMS_ONLY and
files the page has none of). fetch() downloads them into raw/<release>/ and writes manifest.json there, with
each file's source and date; files already there (same MD5, or same size and date) are not downloaded again.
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
DOWNLOADS = 'https://www.alliancegenome.org/api/downloads'
# Data types the Downloads page names differently: the gene file (GENE) has what BGI and GENE-DESCRIPTION-TSV had
RENAMED = {'BGI': 'GENE', 'GENE-DESCRIPTION-TSV': 'GENE', 'PHENOTYPE': 'PHENOTYPE-ALLIANCE'}
FMS_NAME = {'GENE': 'BGI', 'PHENOTYPE-ALLIANCE': 'PHENOTYPE'}
# Downloads page files a species can't use yet: the phenotype files of WormBase, ZFIN and FlyBase give no
# phenotype term IDs (9.3.0), which phenotype enrichment needs; the FMS's phenotype files still have them
FMS_ONLY = {('PHENOTYPE-ALLIANCE', 'WB'), ('PHENOTYPE-ALLIANCE', 'ZFIN'), ('PHENOTYPE-ALLIANCE', 'FB')}
# FMS files whose newest upload is used rather than the release snapshot's: the human GAF, which RGD submits after
# processing GOC's human file, is filed under the next release (2026-11-18, 10.0.0/GAF/HUMAN) before that release's
# snapshot exists, so the 9.3.0 snapshot still has September's. Like the other species' GO files, it is taken again
# with each new Alliance release (or update --force).
FMS_LATEST = {('GAF', 'HUMAN')}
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


def downloads_files(release):
    """{(data type, sub type): file entry} of the Downloads page, if it lists this release (TSV before JSON)."""
    out = {}
    for f in _get_json(DOWNLOADS):
        if f.get('releaseVersion') != release:
            continue
        key = (f['dataType'], f['dataSubType'])
        if key not in out or f.get('fileType') == 'TSV':
            out[key] = f
    return out


def wanted(cfg):
    """[(key, data type, sub type)] for the config: [files] by type (older names as the Downloads page names
    them; variant files by MOD, not taxon), ontologies as ONTOLOGY/<name>."""
    files = {RENAMED.get(t, t): sub for t, sub in cfg['files'].items()}
    if str(files.get('VARIANT-ALLELE', '')).startswith('NCBITaxon') and 'GENE' in files:
        files['VARIANT-ALLELE'] = files['GENE']
    out = [(t, t, sub) for t, sub in files.items()]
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


def latest_file(dtype, sub):
    """The FMS's newest upload of a data type and sub type, or None."""
    files = _get_json('%s/datafile/by/%s/%s?latest=true' % (FMS, dtype, sub))
    files = [f for f in (files if isinstance(files, list) else [files]) if f.get('s3Url')]
    return max(files, key=lambda f: f.get('uploadDate') or '') if files else None


def _fms_variant_sub(cfg, sub):
    """The FMS names variant files by taxon (NCBITaxon559292), the Downloads page by MOD (SGD)."""
    taxon = cfg['mod'].get('taxon', '')
    return taxon.replace(':', '') if taxon.startswith('NCBITaxon') else sub


def fetch(raw_dir, cfg, release=None, log=print):
    """Download the release's files into raw_dir/<release>/; return that directory."""
    release = release or current_release()
    listing = release_files(release)
    try:
        page = downloads_files(release)
    except (urllib.error.URLError, ConnectionError, TimeoutError, ValueError) as e:
        raise RuntimeError('could not list the Downloads page files (%s)' % e)
    if not page:
        log('  WARNING: the Downloads page does not list release %s; using the FMS snapshot only' % release)
    out_dir = os.path.join(raw_dir, release)
    os.makedirs(out_dir, exist_ok=True)
    old = {}
    if os.path.exists(os.path.join(out_dir, 'manifest.json')):
        with open(os.path.join(out_dir, 'manifest.json')) as fh:
            old = json.load(fh).get('files', {})
    manifest = {'release': release, 'files': {}}
    missing = []
    for key, dtype, sub in wanted(cfg):
        entry = page.get((dtype, sub)) if (dtype, sub) not in FMS_ONLY else None
        if entry is not None:
            url, md5sum, date, source = entry['s3Url'], None, entry.get('lastModified'), 'downloads'
            # files of a release keep their names; a remade one has a new date (and, mostly, size)
            have = old.get(key, {}).get('url') == url and old[key].get('uploaded') == date
            size = entry.get('size')
        else:
            fms_type = FMS_NAME.get(dtype, dtype)
            fms_sub = _fms_variant_sub(cfg, sub) if dtype == 'VARIANT-ALLELE' else sub
            entry = listing.get((fms_type, fms_sub))
            if (fms_type, fms_sub) in FMS_LATEST:
                try:
                    newest = latest_file(fms_type, fms_sub)
                except (urllib.error.URLError, ConnectionError, TimeoutError, ValueError) as e:
                    log('  WARNING: could not ask the FMS for the newest %s/%s (%s); using the release\'s' % (
                        fms_type, fms_sub, e))
                    newest = None
                if newest and (entry is None or (newest.get('uploadDate') or '') > (entry.get('uploadDate') or '')):
                    entry = newest
            if entry is None:
                missing.append('%s/%s' % (dtype, sub))
                continue
            url, md5sum, date, source = entry['s3Url'], entry.get('md5Sum'), entry.get('uploadDate'), 'fms'
            have, size = None, None
            if not dtype.startswith('ONTOLOGY') and page:
                log('  %s/%s: not on the Downloads page; the FMS file from %s' % (dtype, sub, (date or '?')[:10]))
        path = os.path.join(out_dir, os.path.basename(url))
        if os.path.exists(path) and (md5(path) == md5sum if md5sum else
                                     have and (size is None or os.path.getsize(path) == size)):
            log('  have %s' % os.path.basename(path))
        else:
            log('  downloading %s' % url)
            download(url, path)
            if md5sum and md5(path) != md5sum:
                raise RuntimeError('MD5 mismatch for %s' % url)
        manifest['files'][key] = {'file': os.path.basename(path), 'url': url, 'md5': md5sum, 'uploaded': date,
                                  'source': source}
    if missing:
        raise RuntimeError('release %s has no file for %s' % (release, ', '.join(missing)))
    with open(os.path.join(out_dir, 'manifest.json'), 'w') as fh:
        json.dump(manifest, fh, indent=1)
    return out_dir
