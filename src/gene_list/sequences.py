"""Gene and region sequences, as SGD's Gene/Sequence Resources gives them, from the Alliance's genome files: the
genome FASTA and the gene models (GFF3) that Alliance JBrowse 2 shows (the MOD's gene models in the Alliance
release; for SGD, the S288C reference genome).

For each gene: its genomic DNA (for a protein-coding gene from the start codon to the stop codon, with any
introns, as SGD gives it; otherwise the whole feature), optionally with bases upstream and downstream; its coding
DNA (the CDS pieces joined); and its protein (the coding DNA translated, with the yeast mitochondrial code for
mitochondrial genes). Any stretch of a chromosome can be had too. Every sequence can be reverse-complemented.
"""
import gzip
import re
import threading
from collections import defaultdict
from urllib.parse import unquote

MAX_FLANK = 10_000              # bases up- or downstream of a gene
MAX_REGION = 2_000_000          # bases in a chromosome region (a whole yeast chromosome fits)
MITOCHONDRIAL = {'chrmt', 'chrM', 'MT', 'mitochondrion_genome'}
# bases for restriction fragments or a six-frame translation (the longest yeast gene, MDN1, is under 15,000)
MAX_ANALYSIS = 50_000
LINE = 60                       # bases a line of a six-frame translation

_BASES = 'TCAG'
_CODONS = [a + b + c for a in _BASES for b in _BASES for c in _BASES]
_STANDARD = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
# NCBI genetic code 3, yeast mitochondrial: TGA is W, ATA is M, CTN is T. NCBI calls CGA and CGC absent; SGD's
# proteins read them as R, and so does this
_YEAST_MITO = 'FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
CODE = {1: dict(zip(_CODONS, _STANDARD)), 3: dict(zip(_CODONS, _YEAST_MITO))}
_COMPLEMENT = str.maketrans('ACGTRYKMBVDHNacgtrykmbvdhn', 'TGCAYRMKVBHDNtgcayrmkvbhdn')


def reverse_complement(seq):
    return seq.translate(_COMPLEMENT)[::-1]


def translate(dna, table=1):
    """The protein a coding sequence encodes, without the final stop; codons with other letters than ACGT are X."""
    code = CODE[table]
    protein = ''.join(code.get(dna[i:i + 3], 'X') for i in range(0, len(dna) - 2, 3))
    return protein[:-1] if protein.endswith('*') else protein


def _sites_text(e):
    """An enzyme's site with its cuts (G^AATT_C: ^ the top strand, _ the bottom), or the bare site."""
    return e.site if e.cut_twice() else e.elucidate()


_enzymes = None


def enzymes():
    """The restriction enzymes SGD's EMBOSS restrict and remap use (-enzyme all -sitelen 4, their defaults): the
    commercially available ones with a site of 4 bases or more, one per group of isoschizomers with the same site
    and cuts (the one most suppliers sell), with the group's other names. From REBASE, as bundled with Biopython."""
    global _enzymes
    if _enzymes is None:
        from Bio.Restriction import CommOnly
        groups = defaultdict(list)
        for e in CommOnly:
            if e.size >= 4 and not e.is_unknown():
                groups[(e.site, e.fst5, e.fst3, e.scd5, e.scd3)].append(e)
        out = []
        for members in groups.values():
            members.sort(key=lambda e: (-len(e.suppl), str(e)))
            out.append((members[0], sorted(str(e) for e in members[1:])))
        _enzymes = sorted(out, key=lambda m: str(m[0]).lower())
    return _enzymes


def rebase_version():
    """The REBASE release Biopython's enzymes come from ("REBASE 404, Biopython 1.89")."""
    import Bio
    from Bio.Restriction import Restriction_Dictionary
    with open(Restriction_Dictionary.__file__) as fh:
        m = re.search(r'REBASE emboss files version (\d+)', fh.read(4000))
    return 'REBASE %s, Biopython %s' % (m.group(1) if m else '?', Bio.__version__)


def restriction_sites(seq):
    """Each enzyme's cuts in a DNA sequence (linear), as a dict: enzyme, also (isoschizomers), site, cuts (the
    1-based bases each top-strand cut follows) and fragments (their lengths in order along the sequence); and
    the enzymes that do not cut."""
    from Bio.Restriction import RestrictionBatch
    from Bio.Seq import Seq
    groups = enzymes()
    found = RestrictionBatch([e for e, _ in groups]).search(Seq(seq), linear=True)
    cutting, not_cutting = [], []
    for e, others in groups:
        # Biopython gives the first base after each cut; a cut at either end splits nothing
        after = sorted({p - 1 for p in found.get(e, ()) if 1 < p <= len(seq)})
        if not after:
            not_cutting.append(str(e))
            continue
        bounds = [0] + after + [len(seq)]
        cutting.append({'enzyme': str(e), 'also': others, 'site': _sites_text(e), 'cuts': after,
                        'fragments': [b - a for a, b in zip(bounds, bounds[1:])]})
    return cutting, not_cutting


def six_frame(seq, cutting=(), table=1):
    """A six-frame translation map of a DNA sequence, as text (like SGD's EMBOSS remap), 60 bases a line: the
    cut sites marked above (each enzyme's name starts over the first base after its cut), the three forward
    frames, the sequence numbered from 1, its complement, and the three reverse frames. Each amino acid stands
    under the middle base of its codon."""
    n, code = len(seq), CODE[table]
    rc = reverse_complement(seq)
    frames = []
    for f in range(3):
        row = [' '] * n
        for j in range(f, n - 2, 3):
            row[j + 1] = code.get(seq[j:j + 3], 'X')
        frames.append(('+%d' % (f + 1), ''.join(row)))
    for f in range(3):
        row = [' '] * n
        for k in range(f, n - 2, 3):
            row[n - k - 2] = code.get(rc[k:k + 3], 'X')
        frames.append(('-%d' % (f + 1), ''.join(row)))
    marks = defaultdict(list)           # 0-based index of the first base after a cut -> enzymes
    for c in cutting:
        for a in c['cuts']:
            marks[a].append(c['enzyme'])
    complement = seq.translate(_COMPLEMENT)
    w = max(3, len(str(n)))
    pad = ' ' * (w + 1)
    lines = []
    for i in range(0, n, LINE):
        end = min(n, i + LINE)
        rows, ticks = [], [' '] * (end - i)
        for col in sorted(x - i for x in marks if i <= x < end):
            ticks[col] = '|'
            for name in sorted(marks[col + i], key=str.lower):
                for row in rows:                # the first row with room (a space after the last name)
                    if len(row) < col:
                        row.extend(' ' * (col - len(row)) + name)
                        break
                else:
                    rows.append(list(' ' * col + name))
        lines += [pad + ''.join(r).rstrip() for r in reversed(rows)]
        if rows:
            lines.append(pad + ''.join(ticks).rstrip())
        lines += [('%*s %s' % (w, name, row[i:end])).rstrip() for name, row in frames[:3]]
        lines.append('%*d %s %d' % (w, i + 1, seq[i:end], end))
        lines.append(pad + complement[i:end])
        lines += [('%*s %s' % (w, name, row[i:end])).rstrip() for name, row in frames[3:]]
        lines.append('')
    return '\n'.join(lines)


def _open(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def read_genome(path):
    """(name, sequence) for each sequence of a FASTA file, upper case."""
    name, parts = None, []
    with _open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                if name:
                    yield name, ''.join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name:
        yield name, ''.join(parts).upper()


def read_gene_models(path, gene):
    """(gene ID, chromosome, strand, start, end, feature type, CDS pieces) for each gene of a GFF3 file whose ID,
    name or curie names a gene of the build. The CDS pieces ("start-end,..." in chromosome order) are those of the
    gene's transcript with the longest coding sequence; genes without one have none."""
    genes, parent_of, cds = {}, {}, defaultdict(set)
    with _open(path) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            c = line.rstrip('\n').split('\t')
            if len(c) < 9:
                continue
            attrs = dict(a.split('=', 1) for a in c[8].split(';') if '=' in a)
            fid, parents = attrs.get('ID'), [p for p in attrs.get('Parent', '').split(',') if p]
            if c[2] == 'CDS':
                for p in parents:
                    cds[p].add((int(c[3]), int(c[4])))
            elif not parents and fid:
                genes[fid] = (c[0], c[6], int(c[3]), int(c[4]), c[2],
                              [unquote(attrs.get(k, '')) for k in ('curie', 'gene_id', 'ID', 'Name')])
            elif fid:
                parent_of[fid] = parents[0]
    by_gene = defaultdict(list)
    for transcript, pieces in cds.items():
        # a CDS's parent is a transcript of the gene, or the gene; SGD's transposable element genes and pseudogenes
        # name a parent (YAR009C_transposable_element) the file has no row for: the gene is the ID it starts with
        g = transcript if transcript in genes else parent_of.get(transcript) or next(
            (transcript[:i] for i, ch in enumerate(transcript) if ch == '_' and transcript[:i] in genes), None)
        if g in genes:
            by_gene[g].append(sorted(pieces))
    for fid, (chrom, strand, start, end, feature, names) in genes.items():
        gid = gene(*names)
        if not gid:
            continue
        coding = max(by_gene.get(fid, [[]]), key=lambda ps: sum(e - s + 1 for s, e in ps))
        yield gid, chrom, strand, start, end, feature, ','.join('%d-%d' % p for p in coding)


class Sequences:
    """The genome and gene models of one Instance's build, read on first use."""

    def __init__(self, inst):
        self.inst = inst
        with inst.db() as con:
            self.chromosomes = {name: seq for name, seq in con.execute('SELECT chrom, seq FROM genome')}
            self.models = {}
            for gid, chrom, strand, start, end, feature, cds in con.execute('SELECT * FROM gene_models'):
                pieces = [tuple(map(int, p.split('-'))) for p in cds.split(',')] if cds else []
                self.models[gid] = (chrom, strand, start, end, feature, pieces)

    def _cut(self, chrom, start, end):
        """Bases start..end (1-based, inclusive) of a chromosome, within its ends; and the stretch actually cut."""
        seq = self.chromosomes[chrom]
        s, e = max(1, start), min(len(seq), end)
        return seq[s - 1:e], s, e

    def gene(self, gid, kind='genomic', up=0, down=0, reverse=False):
        """One gene's sequence as a dict (location, sequence, notes), or None when it has none of this kind."""
        model = self.models.get(gid)
        if not model:
            return None
        chrom, strand, start, end, feature, pieces = model
        notes = []
        if kind == 'genomic':
            s, e = (pieces[0][0], pieces[-1][1]) if pieces else (start, end)
            lo, hi = (s - up, e + down) if strand != '-' else (s - down, e + up)
            seq, lo2, hi2 = self._cut(chrom, lo, hi)
            if (lo2, hi2) != (lo, hi):
                notes.append('flank stops at the end of %s' % chrom)
            if strand == '-':
                seq = reverse_complement(seq)
            loc = (lo2, hi2)
        else:
            if not pieces and feature == 'pseudogene':
                # pseudogenes have no CDS in the gene models; SGD gives the whole feature as their coding sequence
                pieces = [(start, end)]
                notes.append('pseudogene: the whole feature, which may have stop codons')
            if not pieces:
                return None
            order = pieces if strand != '-' else pieces[::-1]
            parts = [self._cut(chrom, s, e)[0] for s, e in order]
            seq = ''.join(reverse_complement(p) if strand == '-' else p for p in parts)
            if kind == 'protein':
                seq = translate(seq, 3 if chrom in MITOCHONDRIAL else 1)
            loc = (pieces[0][0], pieces[-1][1])
        if reverse and kind != 'protein':
            seq = reverse_complement(seq)
        return {'id': gid, 'chrom': chrom, 'start': loc[0], 'end': loc[1], 'strand': strand, 'feature': feature,
                'introns': max(0, len(pieces) - 1), 'seq': seq, 'notes': notes}

    def region(self, chrom, start, end, reverse=False):
        """A chromosome region; start after end means the minus strand (as SGD's tool takes it)."""
        if chrom not in self.chromosomes:
            raise ValueError('unknown chromosome %s' % chrom)
        minus = start > end
        lo, hi = min(start, end), max(start, end)
        if hi - lo + 1 > MAX_REGION:
            raise ValueError('a region can be at most %s bases' % format(MAX_REGION, ','))
        seq, lo, hi = self._cut(chrom, lo, hi)
        if not seq:
            raise ValueError('%s has %s bases' % (chrom, format(len(self.chromosomes[chrom]), ',')))
        if minus != bool(reverse):
            seq = reverse_complement(seq)
        return {'chrom': chrom, 'start': lo, 'end': hi, 'strand': '-' if minus != bool(reverse) else '+',
                'seq': seq}


_loaded = {}
_lock = threading.Lock()


def for_instance(inst):
    """The Instance's Sequences, read on first use (kept with the Instance: a new build is a new Instance)."""
    with _lock:
        seqs = _loaded.get(inst.db_path)
        if seqs is None or seqs.inst is not inst:
            seqs = _loaded[inst.db_path] = Sequences(inst)
        return seqs
