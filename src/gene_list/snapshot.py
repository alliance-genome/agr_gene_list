"""The Genome Snapshot, as SGD's (yeastgenome.org/genomesnapshot) shows it: the genome's inventory of features per
chromosome (ORFs split into Verified, Uncharacterized and Dubious), and how many genes each GO slim term and each
broad phenotype covers.

SGD's inventory counts the features placed on the chromosomes themselves (SGD_features.tab rows whose parent is a
chromosome: ORFs, RNA genes, ARSs, LTRs, telomeres, centromeres...); for another species it counts the genes of
each biotype in the Alliance gene file. The GO part counts, for each term of the species' own GO slim (the Yeast GO
slim for SGD) or else the Alliance's, the genes annotated to it or a more specific term. The phenotype part counts
the genes under each observable one level below the eight broad groups of the Ascomycete Phenotype Ontology (APO);
SGD picks its own slim of observables, which these come close to.
"""
import sqlite3
import threading
from collections import defaultdict

from . import chromosomes, goterms

APO_ROOT = 'APO:0000017'            # observable

_cache = {}
_lock = threading.Lock()


def _chromosomes(con):
    """[(chromosome, length or None)], in natural order: the genome's sequences (SGD), or the chromosomes of the
    genes' coordinates with as many genes as the chromosome map draws."""
    try:
        lengths = dict(con.execute('SELECT chrom, length(seq) FROM genome'))
    except sqlite3.OperationalError:
        lengths = {}
    if not lengths:
        lengths = {c: None for (c,) in con.execute(
            "SELECT chromosome FROM genes WHERE chromosome <> '' GROUP BY chromosome HAVING count(*) >= ?",
            (chromosomes.MIN_GENES,))}
    names = [c for c in lengths if not chromosomes.SCAFFOLD.match(c)]
    roman = any(chromosomes._roman(c.replace('chr', '')) for c in names if c not in ('X', 'chrX'))
    return [(c, lengths[c]) for c in sorted(names, key=lambda c: chromosomes.order(c, roman))]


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


def _go(inst):
    """{slim, label, aspects: {aspect: {label, annotated, terms: [{id, name, url, genes}]}}}, or None."""
    choices = goterms.slim_choices(inst)
    if not choices:
        return None
    own = goterms.SPECIES_SLIMS.get(inst.key)
    choice = next((c for c in choices if own and c['key'] == own[0]), choices[0])
    out = {'slim': choice['key'], 'label': choice['label'], 'aspects': {}}
    for aspect, terms in choice['terms'].items():
        sets = inst.sets[{'P': 'go_process', 'F': 'go_function', 'C': 'go_component'}[aspect]]
        rows = [{'id': t['id'], 'name': t['name'], 'url': inst.term_url(t['id']),
                 'genes': len(sets.term_genes.get(t['id'], ()))} for t in terms]
        rows.sort(key=lambda r: (-r['genes'], r['name'].lower()))
        out['aspects'][aspect] = {'label': goterms.ASPECTS[aspect][2], 'annotated': len(sets.background),
                                  'terms': rows}
    return out


def _phenotype(inst, con):
    """{annotated, groups: [{id, name, genes, terms: [{id, name, url, genes}]}]} from APO, or None."""
    sets = inst.sets.get('phenotype')
    if not sets or not sets.background:
        return None
    children = defaultdict(list)
    for child, parent in con.execute("SELECT term_id, parent_id FROM term_parents WHERE term_id LIKE 'APO:%'"):
        children[parent].append(child)
    groups = []
    for g in children.get(APO_ROOT, ()):
        terms = [{'id': t, 'name': inst.terms.get(t, (t,))[0], 'url': inst.term_url(t),
                  'genes': len(sets.term_genes.get(t, ()))} for t in children.get(g, ())]
        terms = sorted((t for t in terms if t['genes']), key=lambda t: (-t['genes'], t['name'].lower()))
        n = len(sets.term_genes.get(g, ()))
        if n:
            groups.append({'id': g, 'name': inst.terms.get(g, (g,))[0], 'url': inst.term_url(g), 'genes': n,
                           'terms': terms})
    if not groups:
        return None
    groups.sort(key=lambda g: (-g['genes'], g['name'].lower()))
    return {'annotated': len(sets.background), 'groups': groups}


def snapshot(inst):
    """The species' Genome Snapshot (kept with the build: a new build is a new Instance)."""
    with _lock:
        hit = _cache.get(inst.db_path)
        if hit and hit[0] is inst:
            return hit[1]
    with inst.db() as con:
        chroms = _chromosomes(con)
        source, rows = _inventory(con, [c for c, _ in chroms])
        phenotype = _phenotype(inst, con)
    out = {'chromosomes': [{'name': c, 'length': n} for c, n in chroms], 'source': source, 'features': rows,
           'genes': len(inst.genes), 'go': _go(inst), 'phenotype': phenotype}
    with _lock:
        _cache[inst.db_path] = (inst, out)
    return out
