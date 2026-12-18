"""MOD download files with data the Alliance files don't carry (for SGD: regulation, complexes, pathways, protein
domains, PTMs, literature, functional complementation and protein properties).

The config's [extra_files] maps a kind to a URL (relative URLs are joined to its `base`; {release} in a URL is
the Alliance release being built, for files kept per release such as the gene models Alliance JBrowse 2 shows).
fetch_extras() keeps them in raw/extras/ with manifest.json (ETag, Last-Modified and size of each file); a file is
downloaded again only when its ETag (or, without one, its date or size) changes. These files change
weekly, more often than Alliance releases.
"""
import gzip
import json
import os
import re
import urllib.error
import urllib.request

from .fetch import TIMEOUT, download, retry

# The extra kinds a build knows how to read; each kind's reader is below
KINDS = ('regulation', 'complex', 'pathway', 'domain', 'ptm', 'literature', 'complementation', 'protein_properties',
         'refseq', 'variants', 'goslim', 'chemical', 'coexpression', 'features', 'genetic_map', 'two_micron',
         'simplemine', 'gaf', 'go_ontology', 'genome', 'gene_models', 'chrom_sizes')
# Other strains' gene models with their genomes ([strains] in the config, one GFF3 per strain): kinds strain:<name>
STRAIN = 'strain:'
# GO annotations and the GO ontology from the GO Consortium's site; a build uses them in place of the Alliance
# release's GAF and GO ontology. They are taken again only with a new Alliance release (fetch_extras(hold=...)),
# so GO data changes in step with the rest of the release.
GO_KINDS = {'gaf': 'GAF', 'go_ontology': 'ONTOLOGY-GO'}
WORMBASE_RELEASES = 'https://ftp.ebi.ac.uk/pub/databases/wormbase/releases/'


def _head(url):
    """The file's ETag, Last-Modified and size. Servers that refuse HEAD (SPELL's downloads) get a GET whose body
    is not read."""
    def head(method):
        req = urllib.request.Request(url, method=method)
        with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
            return {'etag': resp.headers.get('ETag'), 'last_modified': resp.headers.get('Last-Modified'),
                    'length': resp.headers.get('Content-Length')}
    try:
        return retry(head, 'HEAD')
    except urllib.error.HTTPError as e:
        if e.code != 405:
            raise
        return retry(head, 'GET')


def latest_wormbase_release(path):
    """The newest WormBase release (WS298, ...) on the EBI mirror that has `path` (with {WS} in it)."""
    def listing():
        with urllib.request.urlopen(WORMBASE_RELEASES, timeout=TIMEOUT) as resp:
            return resp.read().decode()
    releases = sorted({int(m) for m in re.findall(r'href="WS(\d+)/"', retry(listing))}, reverse=True)
    for n in releases[:3]:             # the newest folder can still be filling up
        url = WORMBASE_RELEASES + path.replace('{WS}', 'WS%d' % n)
        try:
            _head(url)
            return url
        except urllib.error.HTTPError:
            continue
    raise RuntimeError('no WormBase release has %s' % path)


def _version(head):
    """What identifies a file's version: its ETag, or (NCBI sends none) its Last-Modified date and size."""
    return head.get('etag') or (head.get('last_modified') and (head.get('last_modified'), head.get('length')))


def _resolve(url, release=None):
    """A URL with {WS} is a path in the newest WormBase release that has it; {release} is the Alliance release."""
    if '{release}' in url:
        if not release:
            raise ValueError('%s needs the Alliance release' % url)
        url = url.replace('{release}', release)
    if '{WS}' not in url:
        return url
    return latest_wormbase_release(url.split('/releases/', 1)[1] if '/releases/' in url else url)


def fetch_extras(raw_dir, cfg, log=print, hold=(), release=None):
    """Download changed extra files into raw_dir/extras/; return (directory, whether anything changed). Kinds in
    hold keep the copy already downloaded, if there is one, without asking the server. release fills in {release}
    in URLs."""
    wanted = dict(cfg.get('extra_files', {}))
    base = wanted.pop('base', '')
    wanted = {k: v if re.match(r'https?://', v) else base + v for k, v in wanted.items()}
    strains = dict(cfg.get('strains', {}))
    base = strains.pop('base', '')
    wanted.update({STRAIN + k: v if re.match(r'https?://', v) else base + v for k, v in strains.items()})
    out_dir = os.path.join(raw_dir, 'extras')
    if not wanted:
        return None, False
    unknown = sorted(k for k in set(wanted) - set(KINDS) if not k.startswith(STRAIN))
    if unknown:
        raise ValueError('[extra_files] has unknown kinds: %s' % ', '.join(unknown))
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, 'manifest.json')
    old = json.load(open(path)) if os.path.exists(path) else {}
    manifest, changed = {}, False
    for kind, url in sorted(wanted.items()):
        prev = old.get(kind, {})
        if kind in hold and prev and os.path.exists(os.path.join(out_dir, prev['file'])):
            log('  keeping %s from %s until the next Alliance release' % (kind, prev.get('last_modified') or 'before'))
            manifest[kind] = prev
            continue
        try:
            url = _resolve(url, release)
            name = re.sub(r'[^\w.-]', '_', kind) + ('.gz' if url.endswith('.gz') else '.tab')
            target = os.path.join(out_dir, name)
            head = _head(url)
            if os.path.exists(target) and prev.get('url') == url and _version(head) and \
                    _version(prev) == _version(head):
                log('  have %s' % kind)
            else:
                log('  downloading %s' % url)
                download(url, target)
                changed = True
        except (urllib.error.URLError, ConnectionError, TimeoutError) as e:
            # A server that is down (EBI's FTP refuses connections now and then) shouldn't hold up a new release:
            # keep the copy downloaded last time, if there is one.
            if not prev or not os.path.exists(os.path.join(out_dir, prev['file'])):
                raise
            log('  WARNING: could not get %s from %s (%s); keeping the copy from %s' % (
                kind, url, e, prev.get('last_modified') or 'the last update'))
            manifest[kind] = prev
            continue
        manifest[kind] = {'url': url, 'file': name, **head}
    if set(manifest) != set(old):
        changed = True
    with open(path, 'w') as fh:
        json.dump(manifest, fh, indent=1)
    return out_dir, changed


def load_manifest(raw_dir):
    path = os.path.join(raw_dir, 'extras', 'manifest.json')
    return json.load(open(path)) if os.path.exists(path) else {}


def _open(path):
    return gzip.open(path, 'rt', encoding='utf-8', errors='replace') if path.endswith('.gz') else \
        open(path, encoding='utf-8', errors='replace')


def _rows(path, skip_header=None):
    """Tab-separated rows; a first row starting with skip_header is a header and skipped."""
    with _open(path) as fh:
        for i, line in enumerate(fh):
            if not line.strip():
                continue
            cells = line.rstrip('\n').split('\t')
            if i == 0 and skip_header and cells[0] == skip_header:
                continue
            yield cells


def _cell(cells, i):
    return cells[i].strip() if len(cells) > i else ''


def read_regulation(path, gene):
    """(regulator, target, assay, regulator type, regulation of, direction, happens during, strain, reference)"""
    for c in _rows(path):
        reg, tgt = gene(c[1], c[0]), gene(_cell(c, 3), _cell(c, 2))
        if reg and tgt:
            yield (reg, tgt) + tuple(_cell(c, i) for i in range(4, 11))


def read_complexes(path, gene):
    """Gene sets: (complex ID, complex name, gene id). Subunits that aren't genes (small molecules) are skipped."""
    for c in _rows(path):
        cpx, name = _cell(c, 1), _cell(c, 2)
        for sub in set(_cell(c, 7).split('|')):
            g = gene(sub, sub)
            if cpx and g:
                yield cpx, name, g


def read_pathways(path, gene):
    """Gene sets: (pathway ID, pathway name, gene id); YeastPathways names serve as IDs."""
    seen = set()
    for c in _rows(path):
        name, g = _cell(c, 0), gene(_cell(c, 3), _cell(c, 3))
        if name and g and (name, g) not in seen:
            seen.add((name, g))
            yield 'YeastPathways:' + name, name, g


def read_pathway_steps(path, gene):
    """SGD's YeastPathways table, row by row: (pathway, enzyme, EC number, gene id or '', gene name, reference),
    for the Pathways tab's pathway pages."""
    for c in _rows(path):
        name = _cell(c, 0)
        if name:
            g = _cell(c, 3)
            yield name, _cell(c, 1), _cell(c, 2), (gene(g, g) or '') if g else '', g, _cell(c, 4)


def read_domains(path, gene):
    """Gene sets: (InterPro ID, InterPro name, gene id), from InterProScan matches with an InterPro entry."""
    seen = set()
    for c in _rows(path):
        ipr, g = _cell(c, 11), gene(_cell(c, 0), _cell(c, 0))
        if g and ipr.startswith('IPR') and (ipr, g) not in seen:
            seen.add((ipr, g))
            yield ipr, _cell(c, 12), g


def read_ptms(path, gene):
    """(gene, residue, position, modification, PSI-MOD ID, modifier, strain, reference)"""
    for c in _rows(path, skip_header='SGDID'):
        g = gene(_cell(c, 1), _cell(c, 2), _cell(c, 0))
        if g:
            yield (g, _cell(c, 3), _cell(c, 4), _cell(c, 5), _cell(c, 6), _cell(c, 8) or _cell(c, 7), _cell(c, 9),
                   _cell(c, 10))


def read_literature(path, gene):
    """(gene, reference, citation, topics)"""
    for c in _rows(path):
        g = gene(_cell(c, 3), _cell(c, 2), _cell(c, 5))
        if g:
            yield g, _cell(c, 0), _cell(c, 1), _cell(c, 4).replace('|', '; ')


def read_complementation(path, gene):
    """(gene, human gene, HGNC ID, direction, reference, source, note)"""
    for c in _rows(path, skip_header='Systematic name'):
        g = gene(_cell(c, 0), _cell(c, 1))
        if g:
            yield (g,) + tuple(_cell(c, i) for i in range(2, 8))


def read_protein_properties(path, gene):
    """(gene, JSON of the properties by column name) and the column names."""
    rows = _rows(path)
    header = next(rows)
    out = []
    for c in rows:
        g = gene(c[0], c[0])
        if g:
            out.append((g, json.dumps(dict(zip(header[1:], c[1:])))))
    return header[1:], out


GFF_TRANSCRIPTS = {'mRNA', 'ncRNA', 'lnc_RNA', 'transcript', 'tRNA', 'rRNA', 'snoRNA', 'snRNA', 'miRNA',
                   'primary_transcript', 'antisense_RNA', 'telomerase_RNA', 'RNase_P_RNA', 'RNase_MRP_RNA', 'SRP_RNA'}


def _gff_attrs(cell):
    return dict(kv.split('=', 1) for kv in cell.split(';') if '=' in kv)


def read_refseq(path, ncbi_gene):
    """RefSeq transcripts from an NCBI RefSeq genome GFF: (gene id, RefSeq ID with version). ncbi_gene maps NCBI
    Gene IDs to gene ids."""
    seen = set()
    with _open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            c = line.rstrip('\n').split('\t')
            if len(c) < 9 or c[2] not in GFF_TRANSCRIPTS:
                continue
            a = _gff_attrs(c[8])
            tid = a.get('transcript_id', '')
            ids = re.findall(r'GeneID:(\d+)', a.get('Dbxref', ''))
            g = ncbi_gene.get(ids[0]) if ids else None
            if g and re.match(r'[NX][MR]_', tid) and (g, tid) not in seen:
                seen.add((g, tid))
                yield g, tid


def read_variants(path, gene):
    """Variants by gene from a WormBase variations VCF (VEP consequences name the genes): (gene id, variant ID,
    public name, consequence)."""
    fields = None
    with _open(path) as fh:
        for line in fh:
            if line.startswith('##INFO=<ID=CSQ'):
                fields = line.split('Format: ')[1].split('"')[0].split('|')
                gi, ci = fields.index('Gene'), fields.index('Consequence')
                continue
            if line.startswith('#') or fields is None:
                continue
            c = line.rstrip('\n').split('\t', 8)
            info = c[7]
            if 'CSQ=' not in info:
                continue
            attrs = dict(kv.split('=', 1) for kv in info.split(';') if '=' in kv)
            name = attrs.get('PN') or c[2]
            by_gene = {}
            for csq in attrs['CSQ'].split(','):
                parts = csq.split('|')
                if len(parts) > max(gi, ci) and parts[gi]:
                    by_gene.setdefault(parts[gi], parts[ci].replace('&', ', '))
            for wbgene, consequence in by_gene.items():
                g = gene(wbgene)
                if g:
                    yield g, 'WB:' + c[2], name, consequence


def read_go_slim(path, gene):
    """Gene sets: (GO ID, GO slim term name, gene id) from SGD's go_slim_mapping.tab."""
    seen = set()
    for c in _rows(path):
        g, name, goid = gene(_cell(c, 2), _cell(c, 0)), _cell(c, 4), _cell(c, 5)
        tid = goid or 'GO-slim:' + name             # 'other' slim terms have no GO ID
        if g and name and (tid, g) not in seen:
            seen.add((tid, g))
            yield tid, name, g


def read_go_slim_complexes(path):
    """(GO ID, complex ID) from SGD's go_slim_mapping.tab: the protein complexes (CPX-) it maps to slim terms, which
    SGD's Genome Snapshot counts as gene products beside the genes."""
    seen = set()
    for c in _rows(path):
        cpx, goid = _cell(c, 0), _cell(c, 5)
        if cpx.startswith('CPX-') and goid and (goid, cpx) not in seen:
            seen.add((goid, cpx))
            yield goid, cpx


def read_chemicals(path, gene):
    """Gene sets: (chemical, chemical, gene id) from SGD's phenotype_data.tab, the chemicals of each gene's mutant
    phenotypes; amounts are dropped (sodium chloride (0.4M) -> sodium chloride)."""
    seen = set()
    for c in _rows(path):
        g = gene(_cell(c, 3), _cell(c, 0))
        for chem in _cell(c, 10).split('|'):
            chem = re.sub(r'\s*\([^()]*\)\s*$', '', chem).strip()
            if g and chem and (chem, g) not in seen:
                seen.add((chem, g))
                yield 'chemical:' + chem, chem, g


def read_coexpression(path, gene, top=100):
    """SPELL's precomputed top co-expressed genes of each gene: (gene id, partner id, rank, score)."""
    for c in _rows(path, skip_header='query_systematic'):
        if len(c) < 6 or int(c[2]) > top:
            continue
        a, b = gene(c[0], c[1]), gene(c[3], c[4])
        if a and b and a != b:
            yield a, b, int(c[2]), float(c[5])


def read_feature_status(path, gene):
    """SGD's feature qualifier (Verified, Uncharacterized, Dubious) of each gene: (gene id, 'status', qualifier)."""
    for c in _rows(path):
        g, status = gene(_cell(c, 0), _cell(c, 3)), _cell(c, 2)
        if g and status:
            yield g, 'status', status


_ROMAN = ['I', 'II', 'III', 'IV', 'V', 'VI', 'VII', 'VIII', 'IX', 'X', 'XI', 'XII', 'XIII', 'XIV', 'XV', 'XVI']


def read_feature_spans(path):
    """Where each of SGD's chromosomal features is (ORFs, RNA genes, ARSs, LTRs, telomeres, centromeres...):
    (chromosome, start, end, type, name), the chromosome named as the genome FASTA names it (chrI..chrXVI, chrmt
    for SGD's chromosome 17). SGD's PatMatch makes its "NotFeature" dataset from the bases no feature covers."""
    for c in _rows(path):
        num, a, b = _cell(c, 8), _cell(c, 9), _cell(c, 10)
        if not (num.isdigit() and a.isdigit() and b.isdigit()):
            continue
        n = int(num)
        chrom = 'chr' + _ROMAN[n - 1] if 1 <= n <= 16 else 'chrmt' if n == 17 else None
        if chrom:
            lo, hi = sorted((int(a), int(b)))
            # a CDS, intron or other part names no feature of its own: the feature it is part of
            yield chrom, lo, hi, _cell(c, 1), _cell(c, 3) or _cell(c, 6)


def read_chromosome_features(path):
    """SGD's features placed on a chromosome itself (ORFs, RNA genes, ARSs, LTRs, telomeres, centromeres...; not
    their CDSs, introns and other parts), for the Genome Snapshot: (chromosome, type, qualifier, name). The
    qualifier is an ORF's Verified, Uncharacterized or Dubious."""
    for c in _rows(path):
        num = _cell(c, 8)
        if not (num.isdigit() and _cell(c, 6).startswith('chromosome')):
            continue
        n = int(num)
        chrom = 'chr' + _ROMAN[n - 1] if 1 <= n <= 16 else 'chrmt' if n == 17 else None
        if chrom:
            yield chrom, _cell(c, 1), _cell(c, 2).split('|')[0], _cell(c, 3)


def read_chrom_sizes(path):
    """Each sequence's length from a genome's FASTA index (.fai: name, length, ...), as Alliance JBrowse 2 keeps
    one for each species' assembly: (name, length)."""
    for c in _rows(path):
        if len(c) > 1 and c[1].isdigit():
            yield c[0], int(c[1])


TWO_MICRON = '2-micron'


def read_two_micron(path):
    """SGD's 2-micron plasmid GFF (SGD_features.tab leaves the plasmid out), for the Genome Snapshot: its genes as
    chromosome features (TWO_MICRON, 'ORF', classification, name) and its length."""
    genes, status, length = [], {}, None
    with _open(path) as fh:
        for line in fh:
            c = line.rstrip('\n').split('\t')
            if line.startswith('##FASTA'):
                break
            if line.startswith('#') or len(c) < 9:
                continue
            a = dict(kv.split('=', 1) for kv in c[8].split(';') if '=' in kv)
            if c[2] == 'region':
                length = int(c[4])
            elif c[2] == 'gene':
                genes.append(a.get('ID', ''))
            elif c[2] == 'CDS' and a.get('orf_classification'):
                status[a.get('Parent', '').replace('_mRNA', '')] = a['orf_classification']
    return [(TWO_MICRON, 'ORF', status.get(g, ''), g) for g in genes], length


GENETIC_POSITION = 'genetic_position'


def _chromosome(num):
    return 'chr' + _ROMAN[int(num) - 1] if num.isdigit() and 1 <= int(num) <= 16 else None


def read_genetic_positions(features, genetic_map, gene):
    """Each gene's position on SGD's genetic map, in cM from its chromosome's centromere (negative: the left arm), as
    (gene id, 'genetic_position', 'chrXI -116.7'): from SGD_features.tab's genetic position (kept current), then,
    for genes it has none for, from genetic_map.tab (SGD's two-point mapping data, no longer updated; the two agree
    where both place a gene). Either path may be None."""
    seen = set()
    if features:
        for c in _rows(features):
            pos, chrom = _cell(c, 12), _chromosome(_cell(c, 8))
            g = gene(_cell(c, 0), _cell(c, 3)) if pos and chrom else None
            if g and g not in seen:
                seen.add(g)
                yield g, GENETIC_POSITION, '%s %s' % (chrom, pos)
    if genetic_map:
        for c in _rows(genetic_map):
            for i in (11, 16):            # gene1, gene2: name, ORF name, chromosome, genetic position, SGDID
                pos, chrom = _cell(c, i + 3), _chromosome(_cell(c, i + 2))
                g = gene(_cell(c, i + 4), _cell(c, i + 1), _cell(c, i)) if pos and chrom else None
                if g and g not in seen:
                    seen.add(g)
                    yield g, GENETIC_POSITION, '%s %s' % (chrom, pos)


# WormBase SimpleMine's own source file (one row per gene, a column per SimpleMine field, from Wen Chen at Caltech):
# the fields our Alliance-based columns don't cover, or cover differently, as (file column, prop, column label)
SIMPLEMINE_COLUMNS = [
    ('Transcript', 'sm:transcript', 'Transcripts'),
    ('Operon', 'sm:operon', 'Operon'),
    ('Protein Domain', 'sm:protein_domain', 'Protein domains'),
    ('Reference UniProt ID', 'sm:reference_uniprot', 'Reference UniProt ID'),
    ('TreeFam', 'sm:treefam', 'TreeFam'),
    ('RefSeq_mRNA', 'sm:refseq_mrna', 'RefSeq mRNA'),
    ('RefSeq_protein', 'sm:refseq_protein', 'RefSeq protein'),
    ('RNAi Clone', 'sm:rnai_clone', 'RNAi clones'),
    ('Genetic Map Position', 'sm:map_position', 'Genetic map position'),
    ('Balancer', 'sm:balancer', 'Balancers'),
    ('Transcription Factors', 'sm:transcription_factors', 'Transcription factors'),
    ('RNAi Phenotype Observed', 'sm:rnai_phenotype', 'RNAi phenotype observed'),
    ('Allele Phenotype Observed', 'sm:allele_phenotype', 'Allele phenotype observed'),
    ('Coding_exon Non_silent Allele', 'sm:coding_allele', 'Coding exon non-silent alleles'),
    ('Interacting Gene', 'sm:interacting', 'Interacting genes'),
    ('Interacting Gene Exclude High-throughput', 'sm:interacting_lt', 'Interacting genes (excluding high-throughput)'),
    ('Expr_pattern Tissue', 'sm:expr_tissue', 'Expression pattern tissue'),
    ('Genomic Study Tissue', 'sm:study_tissue', 'Genomic study tissue'),
    ('Expr_pattern LifeStage', 'sm:expr_stage', 'Expression pattern life stage'),
    ('Genomic Study LifeStage', 'sm:study_stage', 'Genomic study life stage'),
    ('Expression Cluster Summary', 'sm:expression_clusters', 'Expression cluster summary'),
    ('Reference', 'sm:reference', 'References'),
]
# SimpleMine identifiers a list can use, as a name kind: a transcript, protein or RNAi clone names its gene, an
# operon or TreeFam family stands for all its genes. RefSeq IDs also go in without their version.
SIMPLEMINE_NAMES = {'Transcript': 'transcript', 'WormPep': 'wormpep', 'RefSeq_mRNA': 'refseq',
                    'RefSeq_protein': 'refseq', 'RNAi Clone': 'rnai_clone', 'Operon': 'operon', 'TreeFam': 'treefam'}


def read_simplemine(path, gene):
    """WormBase SimpleMine's source file: (gene id, prop, value) for SIMPLEMINE_COLUMNS, and (gene id, name, name
    kind) for SIMPLEMINE_NAMES, as two lists."""
    props, names = [], set()
    with _open(path) as fh:
        header = fh.readline().rstrip('\n').split('\t')
        col = {h: i for i, h in enumerate(header)}
        wanted = [(col[h], prop) for h, prop, _ in SIMPLEMINE_COLUMNS if h in col]
        named = [(col[h], kind) for h, kind in SIMPLEMINE_NAMES.items() if h in col]
        for line in fh:
            c = line.rstrip('\n').split('\t')
            g = gene(_cell(c, 0))
            if not g:
                continue
            for i, prop in wanted:
                v = _cell(c, i).replace('\\/', '/').replace('\\;', ';')
                if v and v != 'N.A.':
                    props.append((g, prop, v))
            for i, kind in named:
                for n in re.split(r',\s*', _cell(c, i)):
                    if n and n != 'N.A.':
                        names.add((n.upper(), g, kind))
                        if kind == 'refseq':
                            names.add((n.split('.')[0].upper(), g, kind))
    return props, names


SET_READERS = {'complex': read_complexes, 'pathway': read_pathways, 'domain': read_domains, 'goslim': read_go_slim,
               'chemical': read_chemicals}


def gene_finder(con):
    """gene(*names) -> gene id from the first name that matches a gene's ID, systematic name or symbol."""
    names = {}
    for name, gid, kind in con.execute("SELECT name, gene_id, kind FROM names WHERE kind IN ('id', 'systematic', "
                                       "'symbol')"):
        names.setdefault(name, gid)

    def gene(*candidates):
        for n in candidates:
            n = (n or '').strip().upper()
            if n:
                g = names.get(n) or names.get(re.sub(r'^SGD:', '', n))
                if g:
                    return g
        return None
    return gene
