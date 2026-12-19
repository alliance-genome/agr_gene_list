"""Where a list's genes are on the chromosomes, for the chromosome map (a request WormBase users make often): each
gene's position on the physical map (Mb, from the gene file's coordinates; every species) or the genetic map (cM:
WormBase SimpleMine's genetic map positions; SGD's, from SGD_features.tab and genetic_map.tab), with each
chromosome's extent so the page can draw the chromosomes to scale (their true lengths, from the genome or
the assembly's FASTA index, where the build has them).

The chromosomes drawn are the sequences with at least MIN_GENES genes, leaving out unplaced scaffolds (Xenbase's
Sca*, FlyBase's Unmapped_* and numbered contigs, FlyBase's rDNA), in natural order: numbers or Roman numerals,
then arms (2L before 2R) and subgenomes (Chr1L before Chr1S), then sex chromosomes and the mitochondrial genome.
"""
import re
import sqlite3
import threading
from collections import defaultdict

MIN_GENES = 10
SCAFFOLD = re.compile(r'^(sca|unmapped|rdna)|^\d{9,}$', re.I)
MITOCHONDRIAL = re.compile(r'^(chr)?(mt|mtdna|m|mito.*|mitochondrion.*)$', re.I)
ROMAN = {'I': 1, 'V': 5, 'X': 10}
# WormBase SimpleMine: "I -0.41 +/- 0.00" or "X -14.41"; SGD: "chrXI -116.7"
GENETIC = re.compile(r'^\s*(\S+)\s+(-?\d+(?:\.\d+)?)(?:\s*\+/-\s*(\d+(?:\.\d+)?))?')
GENETIC_PROPS = ('sm:map_position', 'genetic_position')
KINDS = {'physical': ('Physical map', 'Mb'), 'genetic': ('Genetic map', 'cM')}


def _roman(s):
    """The value of a Roman numeral of I, V and X (chromosomes I to XVI), or None."""
    if not s or any(c not in ROMAN for c in s):
        return None
    total = 0
    for i, c in enumerate(s):
        v = ROMAN[c]
        total += -v if i + 1 < len(s) and ROMAN[s[i + 1]] > v else v
    return total


def order(name, roman=True):
    """Sort key for chromosome names: chrIV, IV, 4, 2L, Chr9_10S; then X, Y, W, Z; then the mitochondrial genome.
    roman=False for species whose X is the sex chromosome, not ten."""
    if MITOCHONDRIAL.match(name):
        return (3, 0, '')
    core = re.sub(r'^chr', '', name, flags=re.I)
    m = re.match(r'^(\d+)(.*)$', core)
    if m:
        return (0, int(m.group(1)), m.group(2))
    m = re.match(r'^([IVX]+)(.*)$', core)
    if roman and m and _roman(m.group(1)):
        return (0, _roman(m.group(1)), m.group(2))
    return (1, 0, core)


def true_lengths(con):
    """{chromosome: length in bases}: the reference genome's own (SGD's build keeps its sequence), or else the
    assembly's FASTA index (chrom_sizes); {} for a build with neither."""
    for q in ('SELECT chrom, length(seq) FROM genome', 'SELECT chrom, length FROM chromosome_lengths'):
        try:
            found = dict(con.execute(q))
        except sqlite3.OperationalError:
            continue
        if found:
            return found
    return {}


class Maps:
    """One build's chromosome maps, set up on first use: each kind's chromosomes (name, start, end, genes) and every
    placed gene's position."""

    def __init__(self, inst):
        self.inst = inst
        self.lock = threading.Lock()
        self.maps = {}
        with inst.db() as con:
            # the species' genetic map positions, if it has any
            self.genetic_prop = next((p for p in GENETIC_PROPS if p in inst.props), None)
            self.genetic = bool(self.genetic_prop)
            # how many genes each map can place, for the page to say (SGD's genetic map has 665 of ~7,000)
            self.counts = {'physical': con.execute(
                "SELECT count(*) FROM genes WHERE chromosome <> '' AND start IS NOT NULL").fetchone()[0]}
            if self.genetic:
                self.counts['genetic'] = con.execute(
                    'SELECT count(DISTINCT gene_id) FROM gene_props WHERE prop = ?', (self.genetic_prop,)).fetchone()[0]
            self.has_physical = bool(self.counts['physical'])

    def kinds(self):
        return [k for k in KINDS if (k == 'genetic' and self.genetic) or (k == 'physical' and self.has_physical)]

    def _load(self, kind):
        """{gene: (chromosome, position, start, end, error)} and the chromosomes drawn, as dicts."""
        pos = {}
        with self.inst.db() as con:
            if kind == 'physical':
                for g, chrom, start, end in con.execute(
                        "SELECT id, chromosome, start, end FROM genes WHERE chromosome <> '' AND start IS NOT NULL"):
                    end = end or start
                    pos[g] = (chrom, (start + end) / 2e6, start, end, None)
                lengths = true_lengths(con)
            else:
                for g, value in con.execute('SELECT gene_id, value FROM gene_props WHERE prop = ?',
                                            (self.genetic_prop,)):
                    m = GENETIC.match(value)
                    if m:
                        pos[g] = (m.group(1), float(m.group(2)), None, None,
                                  float(m.group(3)) if m.group(3) else None)
                lengths = {}
        count, lo, hi = defaultdict(int), {}, {}
        for chrom, p, start, end, _ in pos.values():
            count[chrom] += 1
            a, b = (0.0, end / 1e6) if kind == 'physical' else (p, p)
            lo[chrom], hi[chrom] = min(lo.get(chrom, a), a), max(hi.get(chrom, b), b)
        roman = any(_roman(re.sub(r'^chr', '', c, flags=re.I)) for c in count if c.upper() not in ('X', 'CHRX'))
        drawn = sorted((c for c in count if count[c] >= MIN_GENES and not SCAFFOLD.match(c)),
                       key=lambda c: order(c, roman))
        chromosomes = []
        for c in drawn:
            end = lengths[c] / 1e6 if c in lengths else hi[c]
            chromosomes.append({'name': c, 'start': 0.0 if kind == 'physical' else lo[c], 'end': end,
                                'genes': count[c], 'length_known': c in lengths})
        return pos, chromosomes

    def regions(self):
        """The chromosomes a region can be taken from: [{name, length}] in natural order (length in bases)."""
        if not self.has_physical:
            return []
        _, chroms = self.get('physical')
        return [{'name': c['name'], 'length': round(c['end'] * 1e6)} for c in chroms]

    def chromosome(self, name):
        """A chromosome by name as people write it: chrIV, IV, iv, 4 for chr4, Chr1L...; None if no match."""
        names = [c['name'] for c in self.regions()]
        want = name.strip().lower()
        bare = lambda n: re.sub(r'^chr', '', n.lower())          # noqa: E731
        for n in names:
            if n.lower() == want or bare(n) == bare(want):
                return n
        return None

    def region_genes(self, chrom, start=None, end=None, within=False, limit=20000):
        """{chrom, start, end, genes: [{id, symbol, name, start, end, strand, biotype}], total} for a region; genes
        overlapping it (or wholly inside it, within=True), in order of their start."""
        name = self.chromosome(chrom)
        if not name:
            raise ValueError('no chromosome %s here; choose one of %s' % (
                chrom, ', '.join(c['name'] for c in self.regions())))
        length = next(c['length'] for c in self.regions() if c['name'] == name)
        lo, hi = start or 1, end or length
        if lo > hi:
            raise ValueError('the start (%s) is after the end (%s)' % (format(lo, ','), format(hi, ',')))
        cond = 'start >= ? AND end <= ?' if within else 'end >= ? AND start <= ?'
        with self.inst.db() as con:
            rows = con.execute('SELECT id, start, end, strand, biotype FROM genes WHERE chromosome = ? AND start IS '
                               'NOT NULL AND ' + cond + ' ORDER BY start, end', (name, lo, hi)).fetchall()
        genes = []
        for gid, a, b, strand, biotype in rows[:limit]:
            g = self.inst.genes[gid]
            genes.append({'id': gid, 'symbol': g['symbol'], 'name': g['name'], 'systematic': g['systematic'],
                          'url': self.inst.gene_url(gid), 'start': a, 'end': b or a, 'strand': strand,
                          'biotype': biotype})
        return {'chrom': name, 'start': lo, 'end': hi, 'within': within, 'genes': genes, 'total': len(rows)}

    def get(self, kind):
        with self.lock:
            if kind not in self.maps:
                self.maps[kind] = self._load(kind)
            return self.maps[kind]

    def map(self, ids, kind):
        """The chromosomes of a map kind and where each list gene is on them: genes on a chromosome drawn, genes
        placed elsewhere (scaffolds), and genes with no position of this kind."""
        if kind not in self.kinds():
            raise ValueError('no %s map for this species' % kind)
        pos, chromosomes = self.get(kind)
        shown = {c['name'] for c in chromosomes}
        genes, elsewhere, missing = [], [], []
        for g in ids:
            p = pos.get(g)
            if p is None:
                missing.append(g)
            elif p[0] not in shown:
                elsewhere.append(g)
            else:
                chrom, position, start, end, error = p
                genes.append({'id': g, 'chrom': chrom, 'position': round(position, 6 if kind == 'physical' else 4),
                              'start': start, 'end': end, 'error': error})
        label, unit = KINDS[kind]
        return {'kind': kind, 'label': label, 'unit': unit, 'chromosomes': chromosomes, 'genes': genes,
                'elsewhere': elsewhere, 'missing': missing}


_loaded = {}
_lock = threading.Lock()


def for_instance(inst):
    """The Instance's Maps (kept with the Instance: a new build is a new Instance)."""
    with _lock:
        maps = _loaded.get(inst.db_path)
        if maps is None or maps.inst is not inst:
            maps = _loaded[inst.db_path] = Maps(inst)
        return maps
