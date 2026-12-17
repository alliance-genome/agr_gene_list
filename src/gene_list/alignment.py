"""Strain alignments, as SGD's Strain Alignment shows them: a gene's protein and coding DNA in every strain the build
has (S288C and SGD's 11 other strains), aligned, with a tree of the strains.

SGD aligned each ORF's proteins and its coding DNA separately with Clustal Omega 1.2.4 and kept the files. Here the
proteins are aligned with the same Clustal Omega when a gene is asked for, and the coding DNA is laid onto the
protein alignment codon by codon (each amino acid its codon, each gap three), so DNA gaps always fall between
codons. That takes a moment for most genes (MDN1, the longest, about 8 seconds); the last alignments are kept.
"""
import os
import re
import subprocess
import tempfile
import threading
from collections import OrderedDict

CLUSTALO = os.environ.get('CLUSTALO', 'clustalo')
TIMEOUT = 25                    # seconds Clustal Omega may take (the Alliance's CloudFront gives up at 30)
CACHED = 200                    # alignments kept
# SGD's colours for a column: the share of its residues that are the most common one (gaps left out)
LEVELS = [(100, 'identical'), (90, 'high'), (75, 'medium'), (0, 'low')]

_cache = OrderedDict()
_lock = threading.Lock()


def version():
    """Clustal Omega's version ("1.2.4"), or None if it is not installed."""
    try:
        return subprocess.run([CLUSTALO, '--version'], capture_output=True, text=True, timeout=10).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return None


def clustalo(named, timeout=TIMEOUT):
    """Aligned sequences ({name: aligned}) and the guide tree (Newick) of [(name, sequence)], by Clustal Omega."""
    with tempfile.TemporaryDirectory() as d:
        src, out, tree = (os.path.join(d, f) for f in ('in.fa', 'out.fa', 'tree.dnd'))
        with open(src, 'w') as fh:
            for i, (_, seq) in enumerate(named):
                fh.write('>s%d\n%s\n' % (i, seq))
        try:
            subprocess.run([CLUSTALO, '-i', src, '-o', out, '--outfmt=fa', '--guidetree-out=' + tree,
                            '--output-order=input-order', '--force'], check=True, capture_output=True,
                           timeout=timeout)
        except FileNotFoundError:
            raise ValueError('Clustal Omega is not installed here')
        except subprocess.TimeoutExpired:
            raise ValueError('the alignment took longer than %d seconds' % timeout)
        except subprocess.CalledProcessError as e:
            raise ValueError('Clustal Omega failed: %s' % (e.stderr or b'').decode(errors='replace').strip()[:300])
        aligned, name = {}, None
        with open(out) as fh:
            for line in fh:
                line = line.strip()
                if line.startswith('>'):
                    name = named[int(line[2:])][0]
                    aligned[name] = []
                elif name is not None:
                    aligned[name].append(line)
        with open(tree) as fh:
            newick = re.sub(r'\bs(\d+):', lambda m: '%s:' % named[int(m.group(1))][0], fh.read().strip())
    return {n: ''.join(parts) for n, parts in aligned.items()}, newick


def thread_codons(aligned_protein, cds):
    """A coding sequence laid onto its aligned protein: each amino acid its codon, each gap three gaps. What is left
    after the last codon (the stop codon, an incomplete codon) is returned apart, to be aligned at the end."""
    out, i = [], 0
    for aa in aligned_protein:
        if aa == '-':
            out.append('---')
        else:
            out.append(cds[i:i + 3].ljust(3, '-'))
            i += 3
    return ''.join(out), cds[i:]


def column_levels(rows):
    """For each column of aligned rows, SGD's level: the share of its residues (gaps left out) that are the most
    common one, as 'identical' (100%), 'high' (90-99%), 'medium' (75-89%) or 'low'."""
    out = []
    for col in zip(*rows):
        counts = {}
        for c in col:
            if c not in '-*':
                counts[c] = counts.get(c, 0) + 1
        n = sum(counts.values())
        share = 100 * max(counts.values()) / n if n else 0
        out.append(next(name for floor, name in LEVELS if share >= floor))
    return out


def align(strains):
    """A gene's alignment across strains: strains is [(strain, coding DNA, protein)], the reference first. Returns
    the aligned proteins and coding DNA (both in strain order) and the tree of the strains. Kept for the next
    request for the same sequences."""
    key = tuple(strains)
    with _lock:
        if key in _cache:
            _cache.move_to_end(key)
            return _cache[key]
    # Clustal Omega reads a stop (*) inside a protein badly: it stands as X, one codon still
    proteins = [(s, p.replace('*', 'X')) for s, _, p in strains]
    if len(strains) == 1:
        aligned, newick = {strains[0][0]: proteins[0][1]}, '(%s);' % strains[0][0]
    else:
        aligned, newick = clustalo(proteins)
    protein = [(s, _with_gaps(p, aligned[s])) for s, _, p in strains]      # its own stops back in
    dna, tails = [], []
    for s, cds, _ in strains:
        body, tail = thread_codons(aligned[s], cds)
        dna.append([s, body])
        tails.append(tail)
    width = max(len(t) for t in tails)
    for row, tail in zip(dna, tails):
        row[1] += tail.ljust(width, '-')
    out = {'protein': protein, 'dna': [tuple(r) for r in dna], 'tree': newick}
    with _lock:
        _cache[key] = out
        while len(_cache) > CACHED:
            _cache.popitem(last=False)
    return out


def _with_gaps(protein, aligned):
    """The protein's own residues (with its stops) placed as aligned places them."""
    out, i = [], 0
    for a in aligned:
        if a == '-':
            out.append('-')
        else:
            out.append(protein[i])
            i += 1
    return ''.join(out)


def compare(rows):
    """Each row against the first (the reference): {'differences': columns where they differ (a residue or a gap),
    'identity': % of the reference's residues the row has the same}."""
    ref = rows[0][1]
    n = sum(c != '-' for c in ref) or 1
    out = []
    for _, seq in rows:
        diff = sum(a != b for a, b in zip(ref, seq) if not (a == '-' and b == '-'))
        same = sum(a == b for a, b in zip(ref, seq) if a != '-')
        out.append({'differences': diff, 'identity': round(100 * same / n, 1)})
    return out


def parse_newick(text):
    """A Newick tree as nested dicts: {'name', 'length', 'children'}."""
    pos = 0

    def node():
        nonlocal pos
        n = {'name': '', 'length': 0.0, 'children': []}
        if text[pos] == '(':
            pos += 1
            while True:
                n['children'].append(node())
                if text[pos] == ',':
                    pos += 1
                    continue
                pos += 1                       # ')'
                break
        m = re.compile(r'[^:,();]*').match(text, pos)
        n['name'], pos = m.group().strip(), m.end()
        if pos < len(text) and text[pos] == ':':
            m = re.compile(r':\s*([-0-9.eE]+)').match(text, pos)
            n['length'], pos = float(m.group(1)), m.end()
        return n
    text = re.sub(r'\s+', '', text)
    return node()
