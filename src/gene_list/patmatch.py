"""Pattern matching, as SGD's PatMatch does it (Yan et al., Bioinformatics 2005): a short DNA or peptide pattern,
with PatMatch's syntax, searched in a whole dataset of sequences (every ORF's DNA or protein, the DNA between
genes, the genome; S288C or another strain), on both strands, with up to three mismatches.

SGD translates the pattern for nrgrep; here it becomes a regular expression for the regex package, whose fuzzy
matching gives the mismatches (substitutions, insertions and deletions, any or all of them). As on SGD, hits do
not overlap, mismatches need a plain pattern (no ambiguity codes, classes or repeats), three of them a pattern of
at least seven residues, and the reverse strand is searched as the reverse complement of each sequence (so < and >
mean its 5' and 3' ends).

The datasets come from the build's genome and gene models (gene_list.sequences), as SGD's are made from its own:
ORF coding DNA, ORF genomic DNA (with 1,000 bases up- and downstream, or none), the DNA between genes and the
chromosomes, and ORF proteins; for another strain, its genome and its genes' coding DNA and proteins.
"""
import threading
import time
from collections import OrderedDict

from . import sequences

MAX_MISMATCHES = 3
MIN_RESIDUES = 3                # SGD's minimum pattern
MIN_RESIDUES_3 = 7              # and for three mismatches
DEFAULT_HITS = 500
MAX_HITS = 100_000              # SGD's "no limit"
CONTEXT = 15                    # residues shown on each side of a hit (as CGD's PatMatch shows them)
TIME_LIMIT = 20                 # seconds a search may take before it stops with what it has found
FLANK = 1000                    # orf_genomic_1000

DNA = set('ACGT')
PROTEIN = set('ACDEFGHIKLMNPQRSTVWY')
# ambiguity codes, as SGD's patmatch_to_nrgrep.pl has them; None: any residue (its wildcards)
DNA_CODES = {'R': 'AG', 'Y': 'CT', 'S': 'CG', 'W': 'AT', 'M': 'AC', 'K': 'GT', 'V': 'ACG', 'H': 'ACT',
             'D': 'AGT', 'B': 'CGT', 'N': None, 'X': None}
PROTEIN_CODES = {'J': 'ACFGILMVWY', 'O': 'DEHKNQRST', 'B': 'DN', 'Z': 'EQ', 'X': None}

# the datasets: key (SGD's file names, so its links work), label, sequence kind
REFERENCE_DATASETS = [
    ('orf_dna', 'ORF coding DNA', 'dna'),
    ('orf_genomic', 'ORF genomic DNA, start to stop codon with introns', 'dna'),
    ('orf_genomic_1000', 'ORF genomic DNA with 1,000 bases up- and downstream', 'dna'),
    ('NotFeature', 'DNA between genes', 'dna'),
    ('genoSc', 'Chromosomes (the whole genome)', 'dna'),
    ('orf_pep', 'ORF proteins', 'protein'),
]
STRAIN_DATASETS = [
    ('genome', 'Genome (its contigs)', 'dna'),
    ('cds', 'Coding DNA of its genes', 'dna'),
    ('pep', 'Proteins of its genes', 'protein'),
]
GENE_DATASETS = {'orf_dna', 'orf_genomic', 'orf_genomic_1000', 'orf_pep', 'cds', 'pep'}
_CACHED = 4                     # datasets kept in memory (the reference's are about 40 MB together)


def datasets(strains):
    """The datasets for the config: the reference's and, if the build has other strains, theirs."""
    out = {'reference': [{'key': k, 'label': lab, 'kind': kind} for k, lab, kind in REFERENCE_DATASETS]}
    if strains:
        out['strain'] = [{'key': k, 'label': lab, 'kind': kind} for k, lab, kind in STRAIN_DATASETS]
    return out


def sgd_dataset(dataset, strains):
    """SGD's dataset names: a strain's are its assembly's name (W303_SGD_2015_JRIU00000000), with _cds or _pep.
    Returns (strain, dataset) in this module's terms, or None if it is not one of them."""
    if dataset.removesuffix('.dna') in {k for k, _, _ in REFERENCE_DATASETS}:     # genoSc.dna, NotFeature.dna
        return sequences.REFERENCE, dataset.removesuffix('.dna')
    for strain in sorted(strains, key=len, reverse=True):
        if dataset.upper().startswith(strain.upper() + '_') or dataset.upper() == strain.upper():
            kind = 'cds' if dataset.endswith('_cds') else 'pep' if dataset.endswith('_pep') else 'genome'
            return strain, kind
    return None


def residues(pattern):
    """How many residues a pattern stands for at least, as SGD counts them: a class or group is one."""
    n, depth = 0, 0
    for ch in pattern:
        if ch in '([':
            n += depth == 0
            depth += 1
        elif ch in ')]':
            depth -= 1
        elif ch == '{':
            depth += 1000          # a repeat's numbers are not residues
        elif ch == '}':
            depth -= 1000
        elif depth == 0 and ch not in '<>':
            n += 1
    return n


def translate(pattern, kind):
    """A PatMatch pattern as a regular expression: (source, plain, residues), plain meaning exact residues only
    (the patterns mismatches are allowed with). ValueError for what PatMatch does not take."""
    p = ''.join(pattern.split()).upper()
    if not p:
        raise ValueError('no pattern')
    start = p.startswith('<')
    end = p.endswith('>') and len(p) > 1
    body = p[1 if start else 0:len(p) - 1 if end else len(p)]
    if '<' in body or '>' in body:
        raise ValueError('< can only start a pattern and > end it')
    if kind == 'dna':
        body = body.replace('U', 'T')
        letters, codes = DNA, DNA_CODES
    else:
        if 'U' in body:
            raise ValueError('U is not an amino acid code here')
        letters, codes = PROTEIN, PROTEIN_CODES
    out, plain, i, in_class = [], True, 0, False
    while i < len(body):
        ch = body[i]
        if ch.isalpha():
            if ch in letters:
                out.append(ch)
            elif ch in codes:
                plain = False
                members = codes[ch]
                if in_class:
                    out.append(members or 'A-Z')
                else:
                    out.append('[%s]' % members if members else '.')
            else:
                raise ValueError('%s is not a %s code' % (ch, 'nucleotide' if kind == 'dna' else 'amino acid'))
        elif ch == '.':
            plain = False
            out.append('A-Z' if in_class else '.')
        elif ch == '[':
            if in_class:
                raise ValueError('[ ] cannot be nested')
            in_class, plain = True, False
            out.append('[')
            if body[i + 1:i + 2] == '^':
                out.append('^')
                i += 1
        elif ch == ']':
            if not in_class:
                raise ValueError('] without [')
            in_class = False
            out.append(']')
        elif ch == '(' and not in_class:
            plain = False
            out.append('(?:')
        elif ch == ')' and not in_class:
            plain = False
            out.append(')')
        elif ch == '{' and not in_class:
            j = body.find('}', i)
            spec = body[i + 1:j] if j > 0 else ''
            lo, _, hi = spec.partition(',')
            if j < 0 or not spec or not (lo.isdigit() or lo == '') or not (hi.isdigit() or hi == '') or \
                    (',' not in spec and not lo):
                raise ValueError('repeats are {m}, {m,}, {,n} or {m,n}')
            plain = False
            out.append('{%s%s}' % (lo or '0', (',' + hi) if ',' in spec else ''))
            i = j
        else:
            raise ValueError('%s is not part of PatMatch\'s syntax' % ch)
        i += 1
    if in_class:
        raise ValueError('[ without ]')
    if residues(body) < MIN_RESIDUES and '{' not in body:     # SGD does not count a pattern with repeats
        raise ValueError('a pattern needs at least %d residues' % MIN_RESIDUES)
    source = ''.join(out)
    return ('^' if start else '') + '(?:%s)' % source + ('$' if end else ''), plain, residues(body)


def compile_pattern(pattern, kind, mismatches=0, types='ids'):
    """The compiled search (regex package) for a PatMatch pattern with up to mismatches mismatches of the given
    types (i insertions, d deletions, s substitutions), and whether its matches can have different lengths at one
    place (mismatches or a repeat range: each hit is then the shortest, as nrgrep reports it)."""
    import regex
    source, plain, n = translate(pattern, kind)
    if mismatches:
        if not plain:
            raise ValueError('mismatches can only be allowed for a pattern of plain residues (no ambiguity codes, '
                             '[ ], ( ) or { }), as on SGD')
        if mismatches > MAX_MISMATCHES:
            raise ValueError('at most %d mismatches' % MAX_MISMATCHES)
        if mismatches == 3 and n < MIN_RESIDUES_3:
            raise ValueError('three mismatches need a pattern of at least %d residues' % MIN_RESIDUES_3)
        kinds = [t for t in 'ids' if t in types] or list('ids')
        fuzzy = ','.join('%s<=%d' % (t, mismatches) for t in kinds) + ',e<=%d' % mismatches
        a = source.index('(?:')
        b = source.rindex(')') + 1
        source = source[:a] + source[a:b] + '{%s}' % fuzzy + source[b:]
    try:
        rx = regex.compile(source, regex.ENHANCEMATCH if mismatches else 0)
    except regex.error as e:
        raise ValueError('the pattern cannot be read: %s' % e)
    # a pattern anchored at the end can't be shortened (the end of a shortened stretch would count as the end)
    variable = bool(mismatches or regex.search(r'\{\d*,', source)) and not source.endswith('$')
    return rx, variable


class Records:
    """A dataset's sequences: (name, sequence, info) in order, info saying what the sequence is (gene, chromosome
    and where its bases are on the chromosome when that is a straight run)."""

    def __init__(self, items, kind):
        self.items, self.kind = items, kind
        self.bases = sum(len(s) for _, s, _ in items)
        self._by_name = None

    def get(self, name):
        """One sequence and its info by name, or None."""
        if self._by_name is None:
            self._by_name = {n: (s, i) for n, s, i in self.items}
        return self._by_name.get(name)


_cache = OrderedDict()
_lock = threading.Lock()


def records(inst, strain, dataset):
    """A dataset's Records, built from the genome and gene models on first use and kept for the next searches."""
    key = (inst.db_path, id(inst), strain, dataset)
    with _lock:
        if key in _cache:
            _cache.move_to_end(key)
            return _cache[key]
    recs = _build(inst, strain, dataset)
    with _lock:
        _cache[key] = recs
        while len(_cache) > _CACHED:
            _cache.popitem(last=False)
    return recs


def _orfs(models):
    """The ORFs: genes with coding pieces, and pseudogenes; Verified, Uncharacterized and Dubious alike, as SGD's
    PatMatch datasets have them."""
    return [g for g, m in models.items() if m[5] or m[4] == 'pseudogene']


def _features(inst, models):
    """(chromosome, start, end, name) of every feature the DNA between genes leaves out: SGD's chromosomal
    features (its PatMatch's NotFeature: ORFs, RNA genes, ARSs, LTRs, telomeres...) where the build has them,
    otherwise the genes, each from its first to its last coding base if it has any (the Alliance's gene features
    also cover UTRs)."""
    try:
        with inst.db() as con:
            rows = con.execute('SELECT chrom, start, end, name FROM features').fetchall()
    except Exception:                      # a build made before the features were kept
        rows = []
    if rows:
        return rows
    return [(m[0], m[5][0][0] if m[5] else m[2], m[5][-1][1] if m[5] else m[3], g) for g, m in models.items()]


def _build(inst, strain, dataset):
    seqs = inst.sequences
    kinds = dict((k, kind) for k, _, kind in REFERENCE_DATASETS + STRAIN_DATASETS)
    if dataset not in kinds:
        raise ValueError('unknown dataset %s' % dataset)
    items = []
    if strain == sequences.REFERENCE:
        if dataset not in {k for k, _, _ in REFERENCE_DATASETS}:
            raise ValueError('%s is a dataset of other strains' % dataset)
        order = {c: i for i, c in enumerate(seqs.chromosomes)}
        models = seqs.models
        if dataset == 'genoSc':
            for chrom, seq in seqs.chromosomes.items():
                items.append((chrom, seq, {'chrom': chrom, 'offset': 1, 'strand': '+'}))
        elif dataset == 'NotFeature':
            by_chrom = {}
            for chrom, s, e, name in _features(inst, models):
                by_chrom.setdefault(chrom, []).append((s, e, name))
            for chrom, seq in seqs.chromosomes.items():
                pos, before = 1, None
                for s, e, name in sorted(by_chrom.get(chrom, [])) + [(len(seq) + 1, len(seq) + 1, None)]:
                    if s > pos:
                        items.append(('%s:%d-%d' % (chrom, pos, s - 1), seq[pos - 1:s - 1],
                                      {'chrom': chrom, 'offset': pos, 'strand': '+', 'between': (before, name)}))
                    if e + 1 > pos:
                        pos, before = e + 1, name
        else:
            genes = _orfs(models)
            genes.sort(key=lambda g: (order.get(models[g][0], 1e9), models[g][2]))
            kind = {'orf_dna': 'coding', 'orf_pep': 'protein'}.get(dataset, 'genomic')
            flank = FLANK if dataset == 'orf_genomic_1000' else 0
            for g in genes:
                s = seqs.gene(g, kind, flank, flank)
                if s and s['seq']:
                    items.append((g, s['seq'], _gene_info(s, kind)))
    else:
        if strain not in seqs.strains:
            raise ValueError('unknown strain %s' % strain)
        if dataset not in {k for k, _, _ in STRAIN_DATASETS}:
            raise ValueError('%s is a dataset of the reference' % dataset)
        with inst.db() as con:
            contigs = {c: s for c, s in con.execute(
                'SELECT contig, seq FROM strain_contigs WHERE strain = ? ORDER BY rowid', (strain,))}
            if dataset == 'genome':
                for c, seq in contigs.items():
                    items.append((c, seq, {'chrom': c, 'offset': 1, 'strand': '+'}))
            else:
                rows = con.execute('SELECT gene_id, contig, strand, start, end, feature, cds FROM strain_gene_models '
                                   'WHERE strain = ?', (strain,)).fetchall()
        if dataset != 'genome':
            def cut(contig, start, end):
                seq = contigs.get(contig, '')
                s, e = max(1, start), min(len(seq), end)
                return seq[s - 1:e], s, e
            kind = 'coding' if dataset == 'cds' else 'protein'
            corder = {c: i for i, c in enumerate(contigs)}
            for gid, contig, strand_, start, end, feature, cds in sorted(rows, key=lambda r: (corder.get(r[1], 1e9),
                                                                                             r[3])):
                model = (contig, strand_, start, end, feature, sequences._pieces(cds))
                s = seqs._gene(gid, kind, 0, 0, False, strain, model, cut)
                if s and s['seq']:
                    items.append((gid, s['seq'], _gene_info(s, kind)))
    return Records(items, kinds[dataset])


def _gene_info(s, kind):
    info = {'gene': s['id'], 'chrom': s['chrom']}
    if kind == 'genomic':
        # genomic DNA is a straight run of the chromosome: its first base is the gene's 5' end less its flank
        info.update(strand=s['strand'], offset=s['start'] if s['strand'] != '-' else s['end'])
    return info


def search(recs, rx, strand='both', max_hits=DEFAULT_HITS, only=None, time_limit=TIME_LIMIT, shortest=False):
    """Hits of a compiled pattern in a dataset's Records: each with the sequence's name and info, start and end
    (1-based, on the sequence as the dataset has it), strand ('+' the sequence as given, '-' its reverse
    complement), the bases or residues matched (as the dataset has them, as SGD shows them) with up to CONTEXT on
    each side (before, after), and its mismatches.
    Hits are chosen as SGD's nrgrep finds them scanning the sequence (the reverse strand with the pattern's reverse
    complement): the match that ends first, then the next that starts after it, and so on; shortest: each match
    the shortest at its start (compile_pattern says when that matters). Stops at max_hits (0: MAX_HITS) or after
    time_limit seconds. only: the gene IDs to search (gene datasets)."""
    limit = max_hits or MAX_HITS
    strands = ['+'] if recs.kind == 'protein' or strand == 'dataset' else ['-'] if strand == 'reverse' \
        else ['+', '-']
    hits, searched, bases, stopped = [], 0, 0, None
    t0 = time.time()
    for name, seq, info in recs.items:
        if only is not None and info.get('gene') not in only:
            continue
        searched += 1
        bases += len(seq)
        found = []
        n = len(seq)
        try:
            for st in strands:
                left = max(0.1, time_limit - (time.time() - t0))
                if st == '+':
                    spans = [(a + 1, b, m) for a, b, m in _matches(rx, seq, shortest, left)]
                else:
                    spans = [(n - b + 1, n - a, m) for a, b, m in
                             _matches(rx, sequences.reverse_complement(seq), shortest, left)]
                for start, end, m in _first_ending(spans):
                    # the bases as the dataset has them (SGD shows them so), on either strand
                    found.append({'name': name, 'start': start, 'end': end, 'strand': st,
                                  'match': seq[start - 1:end], 'mismatches': sum(m.fuzzy_counts),
                                  'before': seq[max(0, start - 1 - CONTEXT):start - 1],
                                  'after': seq[end:end + CONTEXT],
                                  **_place(info, start, end, st)})
                    if len(found) >= limit:     # a chromosome can have more hits than wanted
                        break
        except TimeoutError:
            stopped = 'time'
        found.sort(key=lambda h: (h['start'], h['strand']))
        hits.extend(found)
        if len(hits) >= limit:
            del hits[limit:]
            stopped = 'hits'
        if stopped:
            break
        if time.time() - t0 > time_limit:
            stopped = 'time'
            break
    return {'hits': hits, 'searched': searched, 'bases': bases, 'stopped': stopped,
            'seconds': round(time.time() - t0, 2)}


def _matches(rx, text, shortest, timeout):
    """Every match in text, overlapping ones too, as (start, end, match), 0-based; with shortest, each match the
    shortest at its start."""
    for m in rx.finditer(text, overlapped=True, concurrent=True, timeout=timeout):
        a, b = m.span()
        if shortest:
            for e in range(a + 1, b):
                s = rx.fullmatch(text, a, e, concurrent=True)
                if s:
                    m, b = s, e
                    break
        if b > a:
            yield a, b, m


def _first_ending(spans):
    """The hits nrgrep reports of (start, end, match) on the top strand: the one that ends first (of two ending
    together, the shorter), then the first to end of those that start after it, and so on."""
    last = 0
    for start, end, m in sorted(spans, key=lambda h: (h[1], -h[0])):
        if start > last:
            last = end
            yield start, end, m


def _place(info, start, end, strand):
    """What a hit's sequence is and, when its bases are a straight run of a chromosome, where the hit is on it."""
    out = {k: v for k, v in info.items() if k in ('gene', 'between')}
    if 'offset' in info:
        o = info['offset']
        if info['strand'] == '-':
            lo, hi = o - end + 1, o - start + 1
        else:
            lo, hi = o + start - 1, o + end - 1
        chrom_strand = strand if info['strand'] != '-' else ('-' if strand == '+' else '+')
        out.update(chrom=info['chrom'], chrom_start=lo, chrom_end=hi, chrom_strand=chrom_strand)
    elif 'chrom' in info:
        out['chrom'] = info['chrom']
    return out
