"""Variants of the other strains against the reference, as SGD's Variant Viewer shows them: for each ORF, its locus
(the gene from start to stop codon with its introns, and the DNA up to its neighbours, at most MAX_FLANK on each
side) aligned in every strain to S288C's, the differences (SNPs, insertions, deletions) and each strain's
similarity to S288C, of its DNA and of its protein.

Made when the build has other strains (SGD's 11), once per build, and kept in the build: strain_variants holds each
strain's differences from the reference locus, variant_loci each locus's flanks. The pages read them and classify
the variants against the gene model (gene_list.api, /api/variants).

Each strain's locus is found by its own gene model, with a margin, and aligned to the reference: exact shared
stretches (unique 20-mers in both, in order) anchor the alignment and only what lies between them is aligned base
by base (Biopython's PairwiseAligner), so near-identical loci take milliseconds.
"""
import bisect
import json
import time

from . import sequences

MAX_FLANK = 1000                # bases of a locus up- and downstream of the gene, at most (to its neighbours)
MARGIN = 300                    # extra bases of each strain's window, so its locus need not match its gene model
K = 20                          # anchors: unique K-mers shared by both loci
MAX_SEGMENT = 20000             # a stretch between anchors aligned base by base, at most (longer: left unaligned)

SCHEMA = """
CREATE TABLE IF NOT EXISTS variant_loci (gene_id TEXT PRIMARY KEY, up INTEGER, down INTEGER);
CREATE TABLE IF NOT EXISTS strain_variants (gene_id TEXT, strain TEXT, dna_score REAL, protein_score REAL,
                                            edits TEXT, PRIMARY KEY (gene_id, strain));
CREATE TABLE IF NOT EXISTS domain_spans (gene_id TEXT, interpro TEXT, name TEXT, start INTEGER, end INTEGER);
"""

_aligners = {}


def _aligner(kind):
    """PairwiseAligner for DNA (end gaps free: a strain's window is wider than the locus) or for proteins."""
    if kind not in _aligners:
        from Bio import Align
        if kind == 'dna':
            a = Align.PairwiseAligner(mode='global', match_score=2, mismatch_score=-3, open_gap_score=-6,
                                      extend_gap_score=-1, end_gap_score=0)
        else:
            from Bio.Align import substitution_matrices
            a = Align.PairwiseAligner(mode='global', open_gap_score=-10, extend_gap_score=-0.5,
                                      substitution_matrix=substitution_matrices.load('BLOSUM62'))
        _aligners[kind] = a
    return _aligners[kind]


def _unique_kmers(seq):
    seen, dup = {}, set()
    for i in range(len(seq) - K + 1):
        k = seq[i:i + K]
        if k in seen:
            dup.add(k)
        else:
            seen[k] = i
    for k in dup:
        del seen[k]
    return seen


def _anchors(ref, qry):
    """Shared exact stretches in order, as (ref start, qry start, length), not overlapping."""
    r_k = _unique_kmers(ref)
    pairs = []
    for k, j in _unique_kmers(qry).items():
        i = r_k.get(k)
        if i is not None:
            pairs.append((i, j))
    pairs.sort()
    # the longest chain increasing in both (patience sorting on the qry positions)
    tails, tails_at, back = [], [], [None] * len(pairs)
    for n, (_, j) in enumerate(pairs):
        p = bisect.bisect_left(tails, j)
        back[n] = tails_at[p - 1] if p else None
        if p == len(tails):
            tails.append(j)
            tails_at.append(n)
        else:
            tails[p], tails_at[p] = j, n
    chain, n = [], tails_at[-1] if tails_at else None
    while n is not None:
        chain.append(pairs[n])
        n = back[n]
    chain.reverse()
    blocks = []
    for i, j in chain:
        if blocks:
            bi, bj, bl = blocks[-1]
            if i - bi == j - bj and i <= bi + bl:          # the same diagonal, touching: one block
                blocks[-1] = (bi, bj, max(bl, i - bi + K))
                continue
            if i < bi + bl or j < bj + bl:                 # overlapping the last block: start after it
                cut = max(bi + bl - i, bj + bl - j)
                if cut >= K:
                    continue
                i, j = i + cut, j + cut
                blocks.append((i, j, K - cut))
                continue
        blocks.append((i, j, K))
    return blocks


def _pair(ref, qry, free_ends=False):
    """Columns of a base-by-base alignment of two short stretches: [(ref base or '-', qry base or '-')]."""
    if not ref and not qry:
        return []
    if not ref:
        return [('-', c) for c in qry]
    if not qry:
        return [(c, '-') for c in ref]
    if len(ref) > MAX_SEGMENT or len(qry) > MAX_SEGMENT:
        return None
    a = _aligner('dna')
    if not free_ends:
        a.end_gap_score = -6
    try:
        aln = a.align(ref, qry)[0]
    finally:
        a.end_gap_score = 0
    r, q = aln[0], aln[1]
    return list(zip(r, q))


def align_locus(ref, window):
    """The reference locus aligned to a strain's window (wider than its locus): columns [(ref, qry)] over the
    whole reference locus, the window's own ends dropped; None if the two cannot be aligned."""
    i = window.find(ref)
    if i >= 0:                                              # identical: no need to align
        return [(c, c) for c in ref]
    blocks = _anchors(ref, window)
    if not blocks:
        cols = _pair(ref, window, free_ends=True)
        return _trim(cols) if cols is not None else None
    cols = []
    r0, q0, _ = blocks[0]
    # before the first anchor: the window's own start is free
    lead = _pair(ref[:r0], window[max(0, q0 - r0 - MARGIN):q0], free_ends=True)
    if lead is None:
        return None
    cols += _trim(lead, end=False)
    for n, (i, j, length) in enumerate(blocks):
        cols += [(c, c) for c in ref[i:i + length]]
        if n + 1 < len(blocks):
            ni, nj, _ = blocks[n + 1]
            mid = _pair(ref[i + length:ni], window[j + length:nj])
            if mid is None:
                return None
            cols += mid
    i, j, length = blocks[-1]
    rest = len(ref) - (i + length)
    tail = _pair(ref[i + length:], window[j + length:j + length + rest + MARGIN], free_ends=True)
    if tail is None:
        return None
    cols += _trim(tail, start=False)
    return cols


def _trim(cols, start=True, end=True):
    """Drops the window's bases beyond the reference locus (columns with no reference base at either end)."""
    a, b = 0, len(cols)
    if start:
        while a < b and cols[a][0] == '-':
            a += 1
    if end:
        while b > a and cols[b - 1][0] == '-':
            b -= 1
    return cols[a:b]


def edits(cols, window_cut=(False, False)):
    """A strain's differences from the reference locus, from aligned columns, in reference positions (1-based):
    ['S', pos, ref base, alt base], ['I', pos after which, '', inserted], ['D', first pos, deleted, ''], and
    ['U', first pos, last pos] for reference bases at a locus end that the strain's sequence does not reach because
    its contig ends there (window_cut: whether the window was cut short at the locus's start and end)."""
    n = len(cols)
    first = next((k for k, (_, q) in enumerate(cols) if q != '-'), n)
    last = next((k for k in range(n - 1, -1, -1) if cols[k][1] != '-'), -1)
    out, pos, k = [], 0, 0
    while k < n:
        r, q = cols[k]
        if r == '-':
            ins = ''
            while k < n and cols[k][0] == '-':
                ins += cols[k][1]
                k += 1
            out.append(['I', pos, '', ins])
            continue
        if q == '-':
            start, deleted, at_start = pos + 1, '', k < first
            while k < n and cols[k][1] == '-' and cols[k][0] != '-':
                deleted += cols[k][0]
                pos += 1
                k += 1
            at_end = k > last
            if (at_start and window_cut[0]) or (at_end and window_cut[1]):
                out.append(['U', start, pos])
            else:
                out.append(['D', start, deleted, ''])
            continue
        pos += 1
        if r != q:
            out.append(['S', pos, r, q])
        k += 1
    return out


def identity(cols, lo=1, hi=None):
    """Share of the reference bases lo..hi (1-based) with a strain base opposite that are the same (gaps left
    out, as SGD's scores)."""
    same = diff = pos = 0
    for r, q in cols:
        if r == '-':
            continue
        pos += 1
        if pos < lo or (hi is not None and pos > hi) or q == '-':
            continue
        if r == q:
            same += 1
        else:
            diff += 1
    return same / (same + diff) if same + diff else None


def protein_identity(ref, qry):
    """Share of aligned residues that are the same, of two proteins (Biopython, BLOSUM62)."""
    if not ref or not qry:
        return None
    if ref == qry:
        return 1.0
    c = _aligner('protein').align(ref, qry)[0].counts()
    return c.identities / (c.identities + c.mismatches) if c.identities + c.mismatches else None


def _cut(seq, start, end, strand):
    """seq[start..end] (1-based, inclusive, kept within the sequence), on the strand; and whether either end was
    cut short (the 5' and 3' ends on that strand)."""
    s, e = max(1, start), min(len(seq), end)
    piece = seq[s - 1:e]
    short = (s != start, e != end)
    if strand == '-':
        return sequences.reverse_complement(piece), short[::-1]
    return piece, short


def _body(model):
    """A gene model's body: from its first to its last coding base, or the whole feature."""
    chrom, strand, start, end, feature, pieces = model
    return (pieces[0][0], pieces[-1][1]) if pieces else (start, end)


def flanks(models):
    """For each gene, the bases of its locus up- and downstream: to the nearest other gene on that side, at most
    MAX_FLANK (none where genes overlap)."""
    by_chrom = {}
    for g, m in models.items():
        by_chrom.setdefault(m[0], []).append((m[2], m[3], g))
    out = {}
    for spans in by_chrom.values():
        spans.sort()
        ends = []                              # running furthest end of the genes before each one
        far = 0
        for s, e, g in spans:
            ends.append(far)
            far = max(far, e)
        starts = [s for s, _, _ in spans]
        for n, (s, e, g) in enumerate(spans):
            m = models[g]
            lo, hi = _body(m)
            left = lo - ends[n] - 1 if n else MAX_FLANK
            nxt = bisect.bisect_right(starts, e)
            right = (starts[nxt] - hi - 1) if nxt < len(spans) else MAX_FLANK
            # genes starting inside this one do not count as neighbours of its far side
            left, right = max(0, min(MAX_FLANK, left)), max(0, min(MAX_FLANK, right))
            out[g] = (left, right) if m[1] != '-' else (right, left)
    return out


def _protein(seq, pieces, strand, chrom, mito):
    if not pieces:
        return ''
    order = pieces if strand != '-' else pieces[::-1]
    cds = ''.join(_cut(seq, s, e, strand)[0] for s, e in order)
    return sequences.translate(cds, 3 if chrom in mito else 1)


def build(con, log=print):
    """Each ORF's variants in each other strain, kept in the build (strain_variants, variant_loci)."""
    con.executescript(SCHEMA)
    strains = [r[0] for r in con.execute('SELECT DISTINCT strain FROM strain_gene_models ORDER BY strain')]
    if not strains:
        return
    t0 = time.time()
    genome = dict(con.execute('SELECT chrom, seq FROM genome'))
    models = {}
    for gid, chrom, strand, start, end, feature, cds in con.execute('SELECT * FROM gene_models'):
        models[gid] = (chrom, strand, start, end, feature, sequences._pieces(cds))
    near = flanks(models)
    orfs = [g for g, m in models.items() if m[5] and m[0] in genome]
    loci, ref_protein = {}, {}
    for g in orfs:
        chrom, strand, start, end, feature, pieces = models[g]
        lo, hi = _body(models[g])
        up, down = near[g]
        a, b = (lo - up, hi + down) if strand != '-' else (lo - down, hi + up)
        seq, _ = _cut(genome[chrom], a, b, strand)
        # a flank stopped at the chromosome's end: the locus is what there is
        cut_up = max(0, 1 - a) if strand != '-' else max(0, b - len(genome[chrom]))
        cut_down = max(0, b - len(genome[chrom])) if strand != '-' else max(0, 1 - a)
        up, down = up - cut_up, down - cut_down
        loci[g] = (seq, up, down, hi - lo + 1)
        ref_protein[g] = _protein(genome[chrom], pieces, strand, chrom, sequences.MITOCHONDRIAL)
    con.executemany('INSERT INTO variant_loci VALUES (?, ?, ?)', [(g, v[1], v[2]) for g, v in loci.items()])
    total = 0
    for strain in strains:
        t = time.time()
        contigs = dict(con.execute('SELECT contig, seq FROM strain_contigs WHERE strain = ?', (strain,)))
        rows = []
        for gid, contig, strand, start, end, feature, cds in con.execute(
                'SELECT gene_id, contig, strand, start, end, feature, cds FROM strain_gene_models WHERE strain = ?',
                (strain,)):
            if gid not in loci or contig not in contigs:
                continue
            ref, up, down, body = loci[gid]
            pieces = sequences._pieces(cds)
            lo, hi = (pieces[0][0], pieces[-1][1]) if pieces else (start, end)
            # the window: the strain's gene with the locus's flanks and a margin (more if its gene is shorter)
            extra = MARGIN + max(0, body - (hi - lo + 1))
            a, b = (lo - up - extra, hi + down + extra) if strand != '-' else (lo - down - extra, hi + up + extra)
            window, short = _cut(contigs[contig], a, b, strand)
            cols = align_locus(ref, window)
            if cols is None:
                continue
            ed = edits(cols, short)
            protein = _protein(contigs[contig], pieces, strand, contig, ())
            rows.append((gid, strain, _round(identity(cols, up + 1, up + body)),
                         _round(protein_identity(ref_protein[gid], protein)), json.dumps(ed, separators=(',', ':'))))
        con.executemany('INSERT INTO strain_variants VALUES (?, ?, ?, ?, ?)', rows)
        total += len(rows)
        log('  variants %s: %d genes (%.0fs)' % (strain, len(rows), time.time() - t))
    log('  variants: %d ORFs x %d strains, %d rows (%.0fs)' % (len(loci), len(strains), total, time.time() - t0))


def _round(x):
    return round(x, 5) if x is not None else None


def merge_domains(rows):
    """A protein's domains for drawing: each InterPro entry once per stretch (SGD's file has a row for each member
    database's match), overlapping matches of one entry joined; as dicts, in order."""
    by_id = {}
    for ipr, name, start, end in sorted(rows, key=lambda r: (r[0], r[2])):
        spans = by_id.setdefault(ipr, [name, []])[1]
        if spans and start <= spans[-1][1]:
            spans[-1][1] = max(spans[-1][1], end)
        else:
            spans.append([start, end])
    out = [{'id': ipr, 'name': name, 'start': s, 'end': e} for ipr, (name, spans) in by_id.items() for s, e in spans]
    return sorted(out, key=lambda d: (d['start'], -d['end']))


def read_domain_spans(path, gene):
    """Where each InterPro entry lies in a protein: (gene id, InterPro ID, name, start, end), from SGD's
    InterProScan file (one row per match; the same entry's matches at one place kept once)."""
    from .extras import _cell, _rows
    seen = set()
    for c in _rows(path):
        ipr, g = _cell(c, 11), gene(_cell(c, 0), _cell(c, 0))
        start, end = _cell(c, 6), _cell(c, 7)
        if g and ipr.startswith('IPR') and start.isdigit() and end.isdigit():
            key = (g, ipr, int(start), int(end))
            if key not in seen:
                seen.add(key)
                yield g, ipr, _cell(c, 12), int(start), int(end)


# ----- a gene's page: its locus, its variants classified, the strains' loci aligned

def exons_in_locus(model, up, down):
    """The gene's coding pieces as (start, end) in locus positions (1-based, along the gene), in order."""
    chrom, strand, start, end, feature, pieces = model
    lo, hi = _body(model)
    if strand != '-':
        first = lo - up
        return [(s - first + 1, e - first + 1) for s, e in pieces]
    last = hi + up
    return [(last - e + 1, last - s + 1) for s, e in pieces[::-1]]


def locus_to_chrom(model, up, pos):
    """A locus position's chromosome coordinate."""
    lo, hi = _body(model)
    return lo - up + pos - 1 if model[1] != '-' else hi + up - pos + 1


def region(pos, up, body, exons):
    """Where a locus position lies: 'upstream', 'downstream', 'coding' or 'intron'."""
    if pos <= up:
        return 'upstream'
    if pos > up + body:
        return 'downstream'
    return 'coding' if any(a <= pos <= b for a, b in exons) else 'intron'


def _cds_index(pos, exons):
    """A coding locus position's index in the coding sequence (0-based)."""
    n = 0
    for a, b in exons:
        if a <= pos <= b:
            return n + pos - a
        n += b - a + 1
    return None


def classify(locus, up, body, exons, by_strain, code=1):
    """The variants of all strains, merged: one entry per distinct change, with its region, its kind (SNP,
    insertion, deletion), its effect where it falls in coding DNA (synonymous, missense with the amino acid change,
    nonsense, stop lost; frameshift or in-frame for an insertion or deletion) and the strains that have it."""
    cds = ''.join(locus[a - 1:b] for a, b in exons)
    table = sequences.CODE[code]
    merged = {}
    for strain, ed in by_strain.items():
        snps = {e[1]: e[3] for e in ed if e[0] == 'S'}
        for e in ed:
            kind = e[0]
            if kind == 'U':
                continue
            pos = e[1]
            # an insertion: where the base before it is; a deletion: coding if any base it takes is
            reg = region(max(pos, 1), up, body, exons)
            if kind == 'D' and any(region(p, up, body, exons) == 'coding' for p in range(pos, pos + len(e[2]))):
                reg = 'coding'
            key = (kind, pos, e[2], e[3])
            v = merged.get(key)
            if v is None:
                v = merged[key] = {'kind': {'S': 'SNP', 'I': 'insertion', 'D': 'deletion'}[kind], 'pos': pos,
                                   'ref': e[2], 'alt': e[3], 'region': reg, 'effect': '', 'strains': []}
                if reg == 'coding':
                    if kind == 'S':
                        i = _cds_index(pos, exons)
                        c0 = i - i % 3
                        codon = list(cds[c0:c0 + 3])
                        # the strain's other SNPs in the same codon count too
                        for p in range(3):
                            lp = _locus_of(c0 + p, exons)
                            if lp in snps:
                                codon[p] = snps[lp]
                        ref_aa = table.get(cds[c0:c0 + 3], 'X')
                        alt_aa = table.get(''.join(codon), 'X')
                        aa = '%s%d%s' % (ref_aa, c0 // 3 + 1, alt_aa)
                        v['effect'] = ('synonymous' if ref_aa == alt_aa else 'nonsense' if alt_aa == '*' else
                                       'stop lost' if ref_aa == '*' else 'missense')
                        v['aa'] = aa
                    else:
                        n = len(e[3]) if kind == 'I' else len(e[2])
                        v['effect'] = 'in-frame' if n % 3 == 0 else 'frameshift'
            v['strains'].append(strain)
    return sorted(merged.values(), key=lambda v: (v['pos'], v['kind']))


def _locus_of(i, exons):
    """The locus position of a coding sequence index (0-based)."""
    n = 0
    for a, b in exons:
        if i < n + b - a + 1:
            return a + i - n
        n += b - a + 1
    return None


def star_alignment(locus, by_strain, order):
    """The strains' loci aligned on the reference (theirs from their differences): rows of aligned text in order,
    and for each column its reference position (0 for a column inserted after the reference base before)."""
    width = {}                                             # the widest insertion after each reference position
    for ed in by_strain.values():
        for e in ed:
            if e[0] == 'I':
                width[e[1]] = max(width.get(e[1], 0), len(e[3]))
    cols = []
    for p in range(len(locus) + 1):
        if p:
            cols.append(p)
        cols += [0] * width.get(p, 0)
    rows = {}
    for strain in order:
        ed = by_strain.get(strain, [])
        seq = list(locus)
        ins, gone = {}, set()
        for e in ed:
            if e[0] == 'S':
                seq[e[1] - 1] = e[3]
            elif e[0] == 'I':
                ins[e[1]] = e[3]
            elif e[0] == 'D':
                gone.update(range(e[1], e[1] + len(e[2])))
            elif e[0] == 'U':
                gone.update(range(e[1], e[2] + 1))
        uncovered = {p for e in ed if e[0] == 'U' for p in range(e[1], e[2] + 1)}
        out = []
        for p in range(len(locus) + 1):
            if p:
                out.append(('.' if p in uncovered else '-') if p in gone else seq[p - 1])
            w = width.get(p, 0)
            if w:
                out.append(ins.get(p, '').ljust(w, '-'))
        rows[strain] = ''.join(out)
    return [(s, rows[s]) for s in order], cols
