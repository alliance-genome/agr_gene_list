"""The Genome Snapshot, as SGD's (yeastgenome.org/genomesnapshot) shows it: the genome's inventory of features per
chromosome (ORFs split into Verified, Uncharacterized and Dubious), and how many genes each GO slim term and each
phenotype slim term covers.

SGD's inventory counts the features placed on the chromosomes themselves (SGD_features.tab rows whose parent is a
chromosome: ORFs, RNA genes, ARSs, LTRs, telomeres, centromeres...) and the 2-micron plasmid's genes (its own GFF);
for another species it counts the genes of each biotype in the Alliance gene file.

GO: for SGD, its own mapping of gene products to the Yeast GO slim (go_slim_mapping.tab, from its manually curated
and high-throughput annotations; genes and protein complexes, as its page counts them; the file's terms of other
slims left out), with the genes annotated to the aspect's root with ND
("annotated to unknown"); for another species, the genes annotated to each term of its own GO slim, or else the
Alliance's, or a more specific term. Phenotype: each term of SGD's phenotype slim (the observables its page shows;
SGD marks them in its database and publishes no list), counted as SGD counts it: the genes annotated to the term
plus the genes annotated to its children (a gene in both counts twice). Other species: the genes under each broad
category of their phenotype ontology (PHENOTYPE_GROUPS), each gene counted once.
"""
import sqlite3
import threading
from collections import defaultdict

from . import chromosomes, goterms

# SGD's phenotype slim, as its Genome Snapshot shows it (2026-12-18)
PHENOTYPE_SLIM = ('stress resistance', 'competitive fitness', 'metabolism and growth', 'viable',
                  'chromosome/plasmid maintenance', 'haploinsufficient', 'lifespan', 'filamentous growth', 'inviable',
                  'cellular morphology', 'sexual cycle', 'haploproficient', 'intracellular transport',
                  'culture appearance', 'mitotic cell cycle', 'budding', 'viability', 'cell death', 'prion state')
# Each phenotype ontology's broad categories: the children of these terms (the first prefix that most of the
# species' phenotype annotations use picks the row): (label, parent terms, terms left out)
PHENOTYPE_GROUPS = {
    'APO': ('the Ascomycete Phenotype Ontology (APO)', ['APO:0000023', 'APO:0000049', 'APO:0000066', 'APO:0000094',
                                                        'APO:0000216', 'APO:0000217', 'APO:0000287'], ()),
    'WBPhenotype': ('the WormBase Phenotype Ontology (physiology and anatomical phenotypes)',
                    ['WBPhenotype:0000519', 'WBPhenotype:0002551'], ()),
    'MP': ('the Mammalian Phenotype Ontology (MP)', ['MP:0000001'], ('MP:0002873',)),         # not "normal phenotype"
    'HP': ('the Human Phenotype Ontology (HPO), under "Phenotypic abnormality"', ['HP:0000118'], ()),
    'XPO': ('the Xenopus Phenotype Ontology (XPO)', ['XPO:0000000'], ()),
    'FBcv': ("FlyBase's phenotypic classes (FBcv)", ['FBcv:0001347'], ()),
    'ZFA': ('the anatomical systems affected (ZFIN records phenotypes on zebrafish anatomy, ZFA)', ['ZFA:0001439'],
            ()),
}
LENGTH_KEY = 'chromosome_length:'   # build_info: lengths of sequences the genome file lacks (SGD's 2-micron plasmid)
LABELS = {'chrmt': 'Mito', '2-micron': '2-micron'}

_cache = {}
_lock = threading.Lock()


def _chromosomes(con, info):
    """[(chromosome, length or None)], in natural order: the genome's sequences (SGD) and any other sequence the
    build has a length for, or the chromosomes of the genes' coordinates with as many genes as the chromosome map
    draws."""
    try:
        lengths = dict(con.execute('SELECT chrom, length(seq) FROM genome'))
    except sqlite3.OperationalError:
        lengths = {}
    if not lengths:         # the chromosomes with genes, with the assembly's lengths where the build has them
        sizes = chromosomes.true_lengths(con)
        lengths = {c: sizes.get(c) for (c,) in con.execute(
            "SELECT chromosome FROM genes WHERE chromosome <> '' GROUP BY chromosome HAVING count(*) >= ?",
            (chromosomes.MIN_GENES,))}
    extra = {k[len(LENGTH_KEY):]: int(v) for k, v in info.items() if k.startswith(LENGTH_KEY)}
    names = [c for c in lengths if not chromosomes.SCAFFOLD.match(c)]
    roman = any(chromosomes._roman(c.replace('chr', '')) for c in names if c not in ('X', 'chrX'))
    out = [(c, lengths[c]) for c in sorted(names, key=lambda c: chromosomes.order(c, roman))]
    return out + [(c, n) for c, n in extra.items() if c not in lengths]


def _inventory(con, chroms):
    """Feature types, most first: {type, total, counts: {chromosome: n}, qualifiers: [{name, total, counts}]}."""
    try:
        found = con.execute('SELECT chrom, type, qualifier FROM chromosome_features').fetchall()
        source = 'features'
    except sqlite3.OperationalError:
        found = []
    if not found:
        found = [(c, b or 'unknown', '') for c, b in con.execute(
            "SELECT chromosome, biotype FROM genes WHERE chromosome <> ''")]
        source = 'genes'
    wanted = set(chroms)
    counts = defaultdict(lambda: defaultdict(int))
    quals = defaultdict(lambda: defaultdict(lambda: defaultdict(int)))
    for chrom, typ, qual in found:
        if chrom in wanted:
            counts[typ][chrom] += 1
            if typ == 'ORF' and qual:
                quals[typ][qual][chrom] += 1
    rows = []
    for typ, by in counts.items():
        row = {'type': typ, 'total': sum(by.values()), 'counts': dict(by), 'qualifiers': []}
        for q in ('Verified', 'Uncharacterized', 'Dubious'):
            if q in quals.get(typ, {}):
                row['qualifiers'].append({'name': q, 'total': sum(quals[typ][q].values()),
                                          'counts': dict(quals[typ][q])})
        rows.append(row)
    rows.sort(key=lambda r: (-r['total'], r['type']))
    return source, rows


def _go(inst, con):
    """{slim, label, source, aspects: {aspect: {label, annotated, unknown, terms: [{id, name, url, genes}]}}}."""
    choices = goterms.slim_choices(inst)
    own = goterms.SPECIES_SLIMS.get(inst.key)
    mapped = inst.sets.get('goslim')         # SGD's own gene to slim mapping
    if not choices and not mapped:
        return None
    choice = next((c for c in choices if own and c['key'] == own[0]), choices[0] if choices else None)
    out = {'slim': own[0] if mapped and own else choice['key'], 'label': own[1] if mapped and own else choice['label'],
           'source': 'mapping' if mapped else 'annotations', 'aspects': {}}
    complexes = {}
    if mapped:
        try:
            complexes = dict(con.execute('SELECT term_id, count(DISTINCT complex) FROM complex_slims GROUP BY term_id'))
        except sqlite3.OperationalError:            # a build made before complexes were kept
            pass
    for aspect, (namespace, root, label) in goterms.ASPECTS.items():
        sets = inst.sets[{'P': 'go_process', 'F': 'go_function', 'C': 'go_component'}[aspect]]
        if mapped:
            # the mapping file also maps to other slims' terms (transport, biosynthetic process): keep the
            # species' own slim, as SGD's page does
            subset = inst.subsets.get(own[0]) if own else None
            ids = [t for t in mapped.term_genes if t != root and inst.terms.get(t, ('', '', ''))[2] == namespace
                   and (not subset or t in subset)]
            genes = mapped.term_genes
        elif aspect in choice['terms']:
            ids, genes = [t['id'] for t in choice['terms'][aspect]], sets.term_genes
        else:
            continue
        rows = [{'id': t, 'name': inst.terms[t][0], 'url': inst.term_url(t), 'genes': len(genes.get(t, ())),
                 'complexes': complexes.get(t, 0)} for t in ids]
        for r in rows:
            r['products'] = r['genes'] + r['complexes']
        rows.sort(key=lambda r: (-r['products'], r['name'].lower()))
        unknown = con.execute("SELECT count(DISTINCT gene_id) FROM go WHERE term_id = ? AND evidence = 'ND'",
                              (root,)).fetchone()[0]
        out['aspects'][aspect] = {'label': label, 'annotated': len(sets.background), 'unknown': unknown,
                                  'terms': [r for r in rows if r['products']]}
    return out


def _phenotype(inst, con):
    """{annotated, ontology, slim, terms: [{id, name, url, genes}]}: SGD's phenotype slim, or else the broad
    categories of the species' phenotype ontology (PHENOTYPE_GROUPS); None without phenotype annotations."""
    sets = inst.sets.get('phenotype')
    if not sets or not sets.background:
        return None
    found = con.execute("SELECT substr(term_id, 1, instr(term_id, ':') - 1) AS p, count(*) FROM phenotype "
                        "WHERE term_id LIKE '%:%' GROUP BY p ORDER BY 2 DESC LIMIT 1").fetchone()
    prefix = found[0] if found else None
    if prefix not in PHENOTYPE_GROUPS:
        return None
    label, anchors, skip = PHENOTYPE_GROUPS[prefix]
    children = defaultdict(list)
    for child, parent in con.execute('SELECT term_id, parent_id FROM term_parents WHERE term_id LIKE ?',
                                     (prefix + ':%',)):
        children[parent].append(child)
    ids, slim = [], False
    if prefix == 'APO':
        by_name = {name: t for t, (name, _, _) in inst.terms.items() if t.startswith('APO:') and name in PHENOTYPE_SLIM}
        ids = [by_name[n] for n in PHENOTYPE_SLIM if n in by_name]
        slim = bool(ids)
    if not ids:
        ids = list(dict.fromkeys(t for a in anchors for t in children.get(a, ()) if t not in skip))
    count = _sgd_count(con, children) if slim else (lambda t: len(sets.term_genes.get(t, ())))
    terms = [{'id': t, 'name': inst.terms.get(t, (t,))[0], 'url': inst.term_url(t), 'genes': count(t)} for t in ids]
    terms = sorted((t for t in terms if t['genes']), key=lambda t: (-t['genes'], t['name'].lower()))
    return {'annotated': len(sets.background), 'ontology': label, 'slim': slim, 'terms': terms} if terms else None


def _sgd_count(con, children):
    """SGD's count for a phenotype slim term: the genes annotated to it plus the genes annotated to its children."""
    direct = defaultdict(set)
    for g, t in con.execute("SELECT gene_id, term_id FROM phenotype WHERE term_id LIKE 'APO:%'"):
        direct[t].add(g)

    def count(t):
        below = set().union(*(direct.get(c, set()) for c in children.get(t, ())))
        return len(direct.get(t, ())) + len(below)
    return count


def snapshot(inst):
    """The species' Genome Snapshot (kept with the build: a new build is a new Instance)."""
    with _lock:
        hit = _cache.get(inst.db_path)
        if hit and hit[0] is inst:
            return hit[1]
    with inst.db() as con:
        chroms = _chromosomes(con, inst.info)
        source, rows = _inventory(con, [c for c, _ in chroms])
        go = _go(inst, con)
        phenotype = _phenotype(inst, con)
    out = {'chromosomes': [{'name': c, 'label': LABELS.get(c, c.replace('chr', '')), 'length': n}
                           for c, n in chroms],
           'source': source, 'features': rows, 'genes': len(inst.genes), 'go': go, 'phenotype': phenotype,
           'built': inst.info.get('built'), 'release': inst.info.get('release')}
    with _lock:
        _cache[inst.db_path] = (inst, out)
    return out
