"""Build gene_list.sqlite from one downloaded release (raw/<release>/ with manifest.json)."""
import json
import os
import shutil
import sqlite3
import time

from . import config, extras, readers, sequences, variants

SCHEMA = """
CREATE TABLE genes (id TEXT PRIMARY KEY, local_id TEXT, symbol TEXT, name TEXT, synopsis TEXT, description TEXT,
    biotype TEXT, chromosome TEXT, start INTEGER, end INTEGER, strand TEXT, assembly TEXT, ncbi TEXT, uniprot TEXT,
    ensembl TEXT, panther TEXT, refseq TEXT, systematic TEXT, synonyms TEXT);
CREATE TABLE names (name TEXT, gene_id TEXT, kind TEXT);
CREATE TABLE terms (id TEXT PRIMARY KEY, name TEXT, ontology TEXT, namespace TEXT);
CREATE TABLE term_parents (term_id TEXT, parent_id TEXT);
CREATE TABLE term_synonyms (term_id TEXT, synonym TEXT);
CREATE TABLE term_subsets (term_id TEXT, subset TEXT);
CREATE TABLE go (gene_id TEXT, term_id TEXT, aspect TEXT, qualifier TEXT, evidence TEXT, reference TEXT,
    with_from TEXT, source TEXT);
CREATE TABLE phenotype (gene_id TEXT, term_id TEXT, statement TEXT, reference TEXT);
CREATE TABLE disease (gene_id TEXT, term_id TEXT, association TEXT, evidence TEXT, ortholog TEXT, reference TEXT);
CREATE TABLE expression (gene_id TEXT, location TEXT, stage TEXT, assay TEXT, term_id TEXT, reference TEXT);
CREATE TABLE interactions (gene_a TEXT, gene_b TEXT, kind TEXT, method TEXT, type TEXT, reference TEXT, source TEXT,
    interaction_id TEXT);
CREATE TABLE orthologs (gene_id TEXT, ortholog_id TEXT, symbol TEXT, species TEXT, matched INTEGER, out_of INTEGER,
    best INTEGER, best_rev INTEGER);
CREATE TABLE alleles (gene_id TEXT, allele_id TEXT, symbol TEXT, variant_type TEXT, consequence TEXT);
CREATE TABLE build_info (key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE gene_sets (kind TEXT, term_id TEXT, gene_id TEXT);
CREATE TABLE gene_props (gene_id TEXT, prop TEXT, value TEXT);
CREATE TABLE paralogs (gene_id TEXT, paralog_id TEXT, rank INTEGER, identity INTEGER, similarity INTEGER,
    methods TEXT);
CREATE TABLE coexpression (gene_id TEXT, partner_id TEXT, rank INTEGER, score REAL);
CREATE TABLE regulation (regulator TEXT, target TEXT, assay TEXT, regulator_type TEXT, regulation_of TEXT,
    direction TEXT, happens_during TEXT, strain TEXT, reference TEXT);
CREATE TABLE ptm (gene_id TEXT, residue TEXT, position TEXT, modification TEXT, psimod TEXT, modifier TEXT,
    strain TEXT, reference TEXT);
CREATE TABLE literature (gene_id TEXT, reference TEXT, citation TEXT, topics TEXT);
CREATE TABLE complementation (gene_id TEXT, human_gene TEXT, hgnc TEXT, direction TEXT, reference TEXT, source TEXT,
    note TEXT);
CREATE TABLE protein_properties (gene_id TEXT PRIMARY KEY, properties TEXT);
CREATE TABLE genome (chrom TEXT PRIMARY KEY, seq TEXT);
CREATE TABLE features (chrom TEXT, start INTEGER, end INTEGER, type TEXT, name TEXT);
CREATE TABLE chromosome_features (chrom TEXT, type TEXT, qualifier TEXT, name TEXT);
CREATE TABLE chromosome_lengths (chrom TEXT PRIMARY KEY, length INTEGER);
CREATE TABLE complex_slims (term_id TEXT, complex TEXT);
CREATE TABLE pathway_steps (pathway TEXT, enzyme TEXT, ec TEXT, gene_id TEXT, gene_name TEXT, reference TEXT);
CREATE TABLE gene_models (gene_id TEXT PRIMARY KEY, chrom TEXT, strand TEXT, start INTEGER, end INTEGER,
                          feature TEXT, cds TEXT);
CREATE TABLE strain_contigs (strain TEXT, contig TEXT, length INTEGER, seq TEXT, PRIMARY KEY (strain, contig));
CREATE TABLE strain_gene_models (strain TEXT, gene_id TEXT, contig TEXT, strand TEXT, start INTEGER, end INTEGER,
                                 feature TEXT, cds TEXT, PRIMARY KEY (strain, gene_id));
"""
INDEXES = """
CREATE INDEX names_name ON names (name);
CREATE INDEX go_gene ON go (gene_id);
CREATE INDEX phenotype_gene ON phenotype (gene_id);
CREATE INDEX disease_gene ON disease (gene_id);
CREATE INDEX expression_gene ON expression (gene_id);
CREATE INDEX interactions_a ON interactions (gene_a);
CREATE INDEX interactions_b ON interactions (gene_b);
CREATE INDEX orthologs_gene ON orthologs (gene_id);
CREATE INDEX alleles_gene ON alleles (gene_id);
CREATE INDEX gene_sets_gene ON gene_sets (gene_id);
CREATE INDEX gene_props_gene ON gene_props (gene_id);
CREATE INDEX paralogs_gene ON paralogs (gene_id);
CREATE INDEX paralogs_paralog ON paralogs (paralog_id);
CREATE INDEX coexpression_gene ON coexpression (gene_id);
CREATE INDEX regulation_regulator ON regulation (regulator);
CREATE INDEX regulation_target ON regulation (target);
CREATE INDEX ptm_gene ON ptm (gene_id);
CREATE INDEX literature_gene ON literature (gene_id);
CREATE INDEX complementation_gene ON complementation (gene_id);
"""


def _ontology_kind(cfg):
    """{ontology file key: kind ('go', 'disease', 'phenotype', 'anatomy', ...)}."""
    return {'ONTOLOGY-' + name: kind for kind, name in config.ontology_names(cfg)}


def phenotype_term_picker(con, cfg):
    """pick(term ids) -> the annotation's phenotype term, the one enrichment and networks use.

    With [phenotype] terms (a list of "PREFIX" or "PREFIX:namespace", best first), the first term that matches;
    without, the first term that is not a qualifier (SGD's APO statements pair a qualifier, decreased, with an
    observable, resistance to chemicals). '' if none: the statement is still shown and downloaded."""
    rules = cfg.get('phenotype', {}).get('terms')
    if not rules:
        qualifiers = {r[0] for r in con.execute("SELECT id FROM terms WHERE namespace = 'qualifier'")}
        return lambda ts: next((t for t in ts if t not in qualifiers), ts[0] if ts else '')
    namespace = dict(con.execute("SELECT id, namespace FROM terms WHERE ontology = 'phenotype'"))

    def matches(term, rule):
        prefix, _, ns = rule.partition(':')
        return term.split(':')[0] == prefix and (not ns or namespace.get(term) == ns)

    def pick(ts):
        for rule in rules:
            for t in ts:
                if matches(t, rule):
                    return t
        return ''
    return pick


# The Downloads page's GENE file lists every genomic feature a MOD submits (MGI's enhancers and CTCF binding sites,
# WormBase's TF binding sites: 9 in 10 of their rows). Its genes are the features of these SO types or their is_a
# descendants: genes, pseudogenes and transcripts (RGD types some RNA genes as transcripts: scaRNA, mt_tRNA), and
# the other types MODs submitted to the FMS's gene files: heritable phenotypic markers (MGI), blocked reading frames
# and non-transcribed regions (SGD), gene segments (MGI's immunoglobulin segments), antisense (RGD). For 9.3.0 this
# keeps every gene the FMS's files had but 8 human biological regions (MGI has 21,261 features of that type).
GENE_TYPES = ('SO:0000704', 'SO:0000336', 'SO:0000673', 'SO:0001500', 'SO:0000718', 'SO:0000183', 'SO:3000000',
              'SO:0001741', 'SO:0000077')


def gene_types(so):
    """GENE_TYPES and their is_a descendants in the Sequence Ontology."""
    children = {}
    for t, v in so.items():
        for p in v['is_a']:
            children.setdefault(p, []).append(t)
    out, todo = set(GENE_TYPES), list(GENE_TYPES)
    while todo:
        for c in children.get(todo.pop(), ()):
            if c not in out:
                out.add(c)
                todo.append(c)
    return out


def build(release_dir, out_path, cfg, extras_dir=None, log=print):
    with open(os.path.join(release_dir, 'manifest.json')) as fh:
        manifest = json.load(fh)
    files = {k: os.path.join(release_dir, v['file']) for k, v in manifest['files'].items()}
    # the GO site's GAF and GO ontology, when the config downloads them, replace the Alliance release's
    extra = extras.load_manifest(os.path.dirname(extras_dir)) if extras_dir else {}
    for kind, key in extras.GO_KINDS.items():
        if kind in extra:
            files[key] = os.path.join(extras_dir, extra[kind]['file'])
    if 'GAF' not in files:
        raise ValueError('no GO annotation file: [files] GAF or [extra_files] gaf')
    mod = cfg['mod']
    if os.path.exists(out_path):
        os.remove(out_path)
    con = sqlite3.connect(out_path)
    con.executescript(SCHEMA)
    t0 = time.time()

    so = readers.read_obo(files['ONTOLOGY-SO']) if 'ONTOLOGY-SO' in files else {}
    # the Downloads page's GENE file has the automated descriptions; the FMS's BGI file had a file of its own
    genes = list(readers.read_genes(files.get('GENE') or files['BGI'], mod['taxon'], gene_types(so) if so else None))
    descriptions = {g['id']: g['description'] for g in genes if g.get('description')}
    if 'GENE-DESCRIPTION-TSV' in files:
        descriptions = readers.read_descriptions(files['GENE-DESCRIPTION-TSV'])
    gene_ids = {g['id'] for g in genes}
    if so:                              # feature types by name (protein coding gene, ncRNA gene, ...)
        for g in genes:
            if g['biotype'] in so:
                g['biotype'] = so[g['biotype']]['name'].replace('_', ' ')
    names, id_map = [], {}
    homeologs = cfg['mod'].get('homeolog_suffixes', [])

    def add_name(name, gid, kind):
        if name:
            names.append((name.upper(), gid, kind))
            if kind != 'homeolog':        # a homeolog name stands for two genes; interactions name one
                id_map.setdefault(name.upper(), gid)

    rows = []
    for g in genes:
        local = g['id'].split(':', 1)[1]
        x = g['xrefs']
        rows.append((g['id'], local, g['symbol'], g['name'], g['synopsis'], descriptions.get(g['id'], ''),
                     g['biotype'], g['chromosome'], g['start'], g['end'], g['strand'], g['assembly'],
                     '|'.join(x.get('ncbi', [])), '|'.join(x.get('uniprot', [])), '|'.join(x.get('ensembl', [])),
                     '|'.join(x.get('panther', [])), '|'.join(x.get('refseq', [])), '|'.join(g['systematic']),
                     '|'.join(g['synonyms'] + g['secondary_ids'])))
        add_name(g['id'], g['id'], 'id')
        add_name(local, g['id'], 'id')
        add_name(g['symbol'], g['id'], 'symbol')
        for suffix in homeologs:              # X. laevis: trnt1 stands for trnt1.L and trnt1.S
            if g['symbol'].endswith(suffix):
                add_name(g['symbol'][:-len(suffix)], g['id'], 'homeolog')
        for s in g['systematic']:
            add_name(s, g['id'], 'systematic')
        for s in g['secondary_ids']:
            add_name(s, g['id'], 'secondary')
            add_name(s.split(':', 1)[-1], g['id'], 'secondary')
        for s in g['synonyms']:
            add_name(s, g['id'], 'synonym')
        for kind in ('ncbi', 'uniprot', 'ensembl', 'refseq', 'panther'):
            for v in x.get(kind, []):
                add_name(v, g['id'], kind)
                if kind == 'refseq' and '.' in v:       # NM_001179032.1 is also NM_001179032
                    add_name(v.split('.')[0], g['id'], kind)
    # symbols and systematic names win over synonyms when the interaction files are mapped
    for n, gid, kind in names:
        if kind in ('id', 'symbol', 'systematic'):
            id_map[n] = gid
    con.executemany('INSERT INTO genes VALUES (%s)' % ','.join('?' * 19), rows)
    con.executemany('INSERT INTO names VALUES (?, ?, ?)', set(names))
    log('  %d genes, %d names (%.0fs)' % (len(rows), len(set(names)), time.time() - t0))

    for key, kind in _ontology_kind(cfg).items():
        if key not in files or kind == 'feature_type':
            continue
        terms = readers.read_obo(files[key])
        con.executemany('INSERT OR IGNORE INTO terms VALUES (?, ?, ?, ?)',
                        [(t, v['name'], kind, v['namespace']) for t, v in terms.items()])
        con.executemany('INSERT INTO term_parents VALUES (?, ?)',
                        [(t, p) for t, v in terms.items() for p in v['parents']])
        con.executemany('INSERT INTO term_synonyms VALUES (?, ?)',
                        {(t, s) for t, v in terms.items() for s in v['synonyms'] if s.lower() != v['name'].lower()})
        if kind == 'go':        # GO's slims, for the GO Slim Mapper
            con.executemany('INSERT INTO term_subsets VALUES (?, ?)',
                            [(t, s) for t, v in terms.items() for s in v['subsets'] if s.startswith('goslim_')])
        log('  %s: %d terms' % (key, len(terms)))

    def load(table, n, rows, label):
        t = time.time()
        rows = list(rows)
        con.executemany('INSERT INTO %s VALUES (%s)' % (table, ','.join('?' * n)), rows)
        log('  %s: %d rows (%.0fs)' % (label, len(rows), time.time() - t))

    load('go', 8, (r for r in readers.read_gaf(files['GAF']) if r[0] in gene_ids), 'GO annotations')
    if 'PHENOTYPE' in files and 'PHENOTYPE-ALLIANCE' not in files:      # the FMS's name for it
        files['PHENOTYPE-ALLIANCE'] = files['PHENOTYPE']
    if 'PHENOTYPE-ALLIANCE' in files:
        # SGD's APO statements pair a qualifier (decreased) with an observable (resistance to chemicals);
        # the observable is the term enrichment and networks use, the statement keeps the whole phenotype
        pick = phenotype_term_picker(con, cfg)
        load('phenotype', 4, ((g, pick(ts), st, ref) for g, ts, st, ref in
                              readers.read_phenotypes(files['PHENOTYPE-ALLIANCE'], gene_ids)), 'phenotypes')
    if 'DISEASE-ALLIANCE' in files:
        load('disease', 6, readers.read_disease(files['DISEASE-ALLIANCE'], gene_ids), 'disease')
    if 'EXPRESSION-ALLIANCE' in files:
        load('expression', 6, readers.read_expression(files['EXPRESSION-ALLIANCE'], gene_ids), 'expression')
    if 'ORTHOLOGY-ALLIANCE' in files:
        load('orthologs', 8, readers.read_orthologs(files['ORTHOLOGY-ALLIANCE'], gene_ids), 'orthologs')
    if 'PARALOGY' in files:
        load('paralogs', 6, readers.read_paralogs(files['PARALOGY'], gene_ids), 'paralogs')
    if 'GFF' in files:
        load('gene_props', 3, readers.read_gff_properties(files['GFF'], gene_ids), 'GFF gene properties')
    if 'VARIANT-ALLELE' in files:
        load('alleles', 5, readers.read_alleles(files['VARIANT-ALLELE'], gene_ids), 'alleles')
    for key, kind in (('INTERACTION-MOL', 'molecular'), ('INTERACTION-GEN', 'genetic')):
        if key in files:
            load('interactions', 8, readers.read_interactions(files[key], kind, id_map, mod['taxon']),
                 '%s interactions' % kind)

    if extras_dir:
        load_extras(con, extras_dir, log)
    info = {'release': manifest['release'], 'built': time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()),
            'mod': mod['key']}
    info.update({'file_' + k: v['url'] for k, v in manifest['files'].items()})
    for kind, e in (extras.load_manifest(os.path.dirname(extras_dir)) if extras_dir else {}).items():
        info['extra_' + kind] = '%s (%s)' % (e['url'], e.get('last_modified') or '')
    con.executemany('INSERT OR REPLACE INTO build_info VALUES (?, ?)', info.items())
    con.executescript(INDEXES)
    con.commit()
    con.execute('VACUUM')
    con.close()
    log('  built %s in %.0fs' % (out_path, time.time() - t0))


def load_extras(con, extras_dir, log=print):
    """Load the MOD's extra files (extras.KINDS) that were downloaded into extras_dir."""
    gene = extras.gene_finder(con)
    manifest = extras.load_manifest(os.path.dirname(extras_dir))
    have = {k: os.path.join(extras_dir, e['file']) for k, e in manifest.items()}
    symbol = dict(con.execute('SELECT id, symbol FROM genes'))

    def load(table, n, rows, label):
        t = time.time()
        rows = list(rows)
        con.executemany('INSERT INTO %s VALUES (%s)' % (table, ','.join('?' * n)), rows)
        log('  %s: %d rows (%.0fs)' % (label, len(rows), time.time() - t))
        return rows

    for kind, reader in extras.SET_READERS.items():
        if kind in have:
            rows = list(reader(have[kind], gene))
            con.executemany('INSERT OR IGNORE INTO terms VALUES (?, ?, ?, ?)',
                            {(t, name, kind, '') for t, name, _ in rows})
            load('gene_sets', 3, ((kind, t, g) for t, _, g in rows), kind)
    if 'goslim' in have:
        load('complex_slims', 2, extras.read_go_slim_complexes(have['goslim']), 'GO slim complexes')
    if 'pathway' in have:
        load('pathway_steps', 6, extras.read_pathway_steps(have['pathway'], gene), 'pathway steps')
    if 'regulation' in have:
        rows = load('regulation', 9, extras.read_regulation(have['regulation'], gene), 'regulation')
        # each regulator's targets are a gene set, named after the regulator
        regulators = {r[0] for r in rows}
        con.executemany('INSERT OR IGNORE INTO terms VALUES (?, ?, ?, ?)',
                        [(g, symbol[g], 'regulator', '') for g in regulators])
        con.executemany('INSERT INTO gene_sets VALUES (?, ?, ?)', {('regulator', r[0], r[1]) for r in rows})
    if 'ptm' in have:
        load('ptm', 8, extras.read_ptms(have['ptm'], gene), 'PTMs')
    if 'literature' in have:
        load('literature', 4, extras.read_literature(have['literature'], gene), 'literature')
    if 'complementation' in have:
        load('complementation', 7, extras.read_complementation(have['complementation'], gene),
             'functional complementation')
    if 'features' in have:
        load('gene_props', 3, extras.read_feature_status(have['features'], gene), 'feature status')
        load('features', 5, extras.read_feature_spans(have['features']), 'feature locations')
        load('chromosome_features', 4, extras.read_chromosome_features(have['features']), 'chromosome features')
    if 'chrom_sizes' in have:
        load('chromosome_lengths', 2, extras.read_chrom_sizes(have['chrom_sizes']), 'chromosome lengths')
    if 'two_micron' in have:
        rows, length = extras.read_two_micron(have['two_micron'])
        load('chromosome_features', 4, rows, '2-micron plasmid features')
        if length:
            con.execute('INSERT OR REPLACE INTO build_info VALUES (?, ?)',
                        ('chromosome_length:' + extras.TWO_MICRON, str(length)))
    if 'features' in have or 'genetic_map' in have:
        load('gene_props', 3, extras.read_genetic_positions(have.get('features'), have.get('genetic_map'), gene),
             'genetic map positions')
    if 'simplemine' in have:
        props, names = extras.read_simplemine(have['simplemine'], gene)
        load('gene_props', 3, props, 'WormBase SimpleMine fields')
        con.executemany('INSERT INTO names VALUES (?, ?, ?)', names)
    if 'coexpression' in have:
        load('coexpression', 4, extras.read_coexpression(have['coexpression'], gene), 'SPELL co-expression')
    if 'refseq' in have:
        ncbi = {}
        for gid, ids in con.execute("SELECT id, ncbi FROM genes WHERE ncbi <> ''"):
            for n in ids.split('|'):
                ncbi.setdefault(n, gid)
        by_gene = {}
        for gid, tid in extras.read_refseq(have['refseq'], ncbi):
            by_gene.setdefault(gid, []).append(tid)
        con.executemany('UPDATE genes SET refseq = ? WHERE id = ?', [('|'.join(t), g) for g, t in by_gene.items()])
        con.executemany('INSERT INTO names VALUES (?, ?, ?)', {(n.upper(), g, 'refseq') for g, ts in by_gene.items()
                                                              for t in ts for n in (t, t.split('.')[0])})
        log('  RefSeq: %d transcripts of %d genes' % (sum(map(len, by_gene.values())), len(by_gene)))
    if 'variants' in have:
        known = set(con.execute('SELECT gene_id, allele_id FROM alleles'))
        rows = extras.read_variants(have['variants'], gene)
        load('alleles', 5, ((g, vid, name, '', csq) for g, vid, name, csq in rows if (g, vid) not in known),
             'variants')
    if 'genome' in have and 'gene_models' in have:
        # the genome and gene models Alliance JBrowse 2 shows, for gene and region sequences (gene_list.sequences)
        load('genome', 2, sequences.read_genome(have['genome']), 'genome sequences')
        load('gene_models', 7, {r[0]: r for r in sequences.read_gene_models(have['gene_models'], gene)}.values(),
             'gene models')
    for kind in sorted(k for k in have if k.startswith(extras.STRAIN)):
        # another strain's gene models and genome (one GFF3 with ##FASTA), read per request (gene_list.sequences)
        strain, t = kind[len(extras.STRAIN):], time.time()
        models = {r[0]: r for r in sequences.read_gene_models(have[kind], gene, sequences.contig_name)}
        con.executemany('INSERT INTO strain_gene_models VALUES (?, ?, ?, ?, ?, ?, ?, ?)',
                        [(strain,) + r for r in models.values()])
        contigs = [(strain, c, len(s), s) for c, s in sequences.read_gff_genome(have[kind])]
        con.executemany('INSERT INTO strain_contigs VALUES (?, ?, ?, ?)', contigs)
        log('  strain %s: %d genes, %d contigs, %s bases (%.0fs)' % (
            strain, len(models), len(contigs), format(sum(c[2] for c in contigs), ','), time.time() - t))
    if 'domain' in have:
        con.executescript(variants.SCHEMA)
        load('domain_spans', 5, variants.read_domain_spans(have['domain'], gene), 'protein domain locations')
    if any(k.startswith(extras.STRAIN) for k in have) and 'genome' in have and 'gene_models' in have:
        # each ORF's variants in the other strains (SGD's Variant Viewer; gene_list.variants)
        variants.build(con, log)
    if 'protein_properties' in have:
        columns, rows = extras.read_protein_properties(have['protein_properties'], gene)
        load('protein_properties', 2, rows, 'protein properties')
        con.execute('INSERT INTO build_info VALUES (?, ?)', ('protein_property_columns', json.dumps(columns)))


def list_builds(builds_dir):
    return sorted(d for d in os.listdir(builds_dir) if not d.endswith('.tmp')) if os.path.isdir(builds_dir) else []


def build_instance(p, cfg, release_dir, keep=3, log=print):
    """Build into builds/<stamp>/, point current at it and keep the newest `keep` builds; return the stamp."""
    stamp = base = time.strftime('%Y%m%d-%H%M%S', time.gmtime())
    n = 1
    while os.path.exists(os.path.join(p['builds'], stamp)):      # two builds in the same second
        stamp = '%s-%d' % (base, n)
        n += 1
    tmp = os.path.join(p['builds'], stamp + '.tmp')
    os.makedirs(tmp, exist_ok=True)
    extras_dir = os.path.join(p['raw'], 'extras')
    has_extras = bool(cfg.get('extra_files') or cfg.get('strains')) and \
        os.path.exists(os.path.join(extras_dir, 'manifest.json'))
    build(release_dir, os.path.join(tmp, 'gene_list.sqlite'), cfg, extras_dir if has_extras else None, log=log)
    final = os.path.join(p['builds'], stamp)
    os.rename(tmp, final)
    switch(p, stamp)
    for old in list_builds(p['builds'])[:-keep]:
        if os.path.realpath(p['current']) != os.path.realpath(os.path.join(p['builds'], old)):
            shutil.rmtree(os.path.join(p['builds'], old))
    return stamp


def switch(p, stamp):
    link = p['current'] + '.new'
    if os.path.lexists(link):
        os.remove(link)
    os.symlink(os.path.join('builds', stamp), link)
    os.replace(link, p['current'])
