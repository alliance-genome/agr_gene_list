"""Gene and region sequences, as SGD's Gene/Sequence Resources gives them, from the Alliance's genome files: the
genome FASTA and the gene models (GFF3) that Alliance JBrowse 2 shows (the MOD's gene models in the Alliance
release; for SGD, the S288C reference genome).

For each gene: its genomic DNA (for a protein-coding gene from the start codon to the stop codon, with any
introns, as SGD gives it; otherwise the whole feature), optionally with bases upstream and downstream; its coding
DNA (the CDS pieces joined); and its protein (the coding DNA translated, with the yeast mitochondrial code for
mitochondrial genes). Any stretch of a chromosome can be had too. Every sequence can be reverse-complemented.
"""
import gzip
import threading
from collections import defaultdict
from urllib.parse import unquote

MAX_FLANK = 10_000              # bases up- or downstream of a gene
MAX_REGION = 2_000_000          # bases in a chromosome region (a whole yeast chromosome fits)
MITOCHONDRIAL = {'chrmt', 'chrM', 'MT', 'mitochondrion_genome'}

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
