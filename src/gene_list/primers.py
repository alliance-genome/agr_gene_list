"""PCR primer design, as SGD's Primer Design tool (yeastgenome.org/primer3) does it: Primer3 (primer3-py) picks
left and right primers around a target in a template, with SGD's settings.

The template is a gene's genomic DNA with up to 1 kb on each side (any strain the build has), or a pasted sequence.
The target is given like SGD's: from start to end in bases from the gene's start codon (negative: upstream), or
from the sequence's first base. SGD's default target is bases 500 to 900, and its default product sizes are
Primer3's ranges from 100 to 1,000 bases unless a maximum product size is given (SGD's form asks for one, but its
backend never read it: here it is used).
"""
FLANK = 1000                    # bases of a gene's template up- and downstream of it, as SGD's 1 kb sequences
MAX_TEMPLATE = 60_000           # a pasted sequence or gene template, in bases
DEFAULTS = {'start': 500, 'end': 900, 'min_size': 18, 'opt_size': 20, 'max_size': 23, 'min_tm': 57, 'opt_tm': 59,
            'max_tm': 62, 'min_gc': 30, 'opt_gc': 50, 'max_gc': 70, 'self_any': 8, 'self_end': 3, 'pair_any': 8,
            'pair_end': 3}
PRODUCT_SIZES = [[100, 150], [150, 250], [100, 300], [301, 400], [401, 500], [501, 600], [601, 700], [701, 850],
                 [851, 1000]]
NUM_RETURN = 5

# SGD's Primer3 settings (SGDBackend-Nex2 src/views.py primer3), the ones its form does not set
SGD_SETTINGS = {
    'PRIMER_FIRST_BASE_INDEX': 1, 'PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT': 1,
    'PRIMER_THERMODYNAMIC_TEMPLATE_ALIGNMENT': 0, 'PRIMER_PICK_LEFT_PRIMER': 1, 'PRIMER_PICK_INTERNAL_OLIGO': 0,
    'PRIMER_PICK_RIGHT_PRIMER': 1, 'PRIMER_LIBERAL_BASE': 1, 'PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS': 0,
    'PRIMER_LOWERCASE_MASKING': 0, 'PRIMER_PICK_ANYWAY': 0, 'PRIMER_EXPLAIN_FLAG': 1, 'PRIMER_MASK_TEMPLATE': 0,
    'PRIMER_TASK': 'generic', 'PRIMER_MASK_FAILURE_RATE': 0.1, 'PRIMER_MASK_5P_DIRECTION': 1,
    'PRIMER_MASK_3P_DIRECTION': 0, 'PRIMER_MIN_QUALITY': 0, 'PRIMER_MIN_END_QUALITY': 0,
    'PRIMER_QUALITY_RANGE_MIN': 0, 'PRIMER_QUALITY_RANGE_MAX': 100, 'PRIMER_PAIR_MAX_DIFF_TM': 5.0,
    'PRIMER_TM_FORMULA': 1, 'PRIMER_PRODUCT_MIN_TM': -1000000.0, 'PRIMER_PRODUCT_OPT_TM': 0.0,
    'PRIMER_PRODUCT_MAX_TM': 1000000.0, 'PRIMER_NUM_RETURN': NUM_RETURN, 'PRIMER_MAX_END_STABILITY': 9.0,
    'PRIMER_MAX_LIBRARY_MISPRIMING': 12.0, 'PRIMER_PAIR_MAX_LIBRARY_MISPRIMING': 20.0,
    'PRIMER_MAX_SELF_ANY_TH': 45.0, 'PRIMER_MAX_SELF_END_TH': 35.0, 'PRIMER_PAIR_MAX_COMPL_ANY_TH': 45.0,
    'PRIMER_PAIR_MAX_COMPL_END_TH': 35.0, 'PRIMER_MAX_HAIRPIN_TH': 24.0,
    'PRIMER_MAX_TEMPLATE_MISPRIMING_TH': 40.0, 'PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING_TH': 70.0,
    'PRIMER_MAX_TEMPLATE_MISPRIMING': 12.0, 'PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING': 24.0,
    'PRIMER_MAX_NS_ACCEPTED': 0, 'PRIMER_MAX_POLY_X': 4, 'PRIMER_INSIDE_PENALTY': -1.0,
    'PRIMER_OUTSIDE_PENALTY': 0, 'PRIMER_GC_CLAMP': 0, 'PRIMER_MAX_END_GC': 5,
    'PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE': 3, 'PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE': 3,
    'PRIMER_MIN_5_PRIME_OVERLAP_OF_JUNCTION': 7, 'PRIMER_MIN_3_PRIME_OVERLAP_OF_JUNCTION': 4,
    'PRIMER_SALT_MONOVALENT': 50.0, 'PRIMER_SALT_CORRECTIONS': 1, 'PRIMER_SALT_DIVALENT': 1.5,
    'PRIMER_DNTP_CONC': 0.6, 'PRIMER_DNA_CONC': 50.0, 'PRIMER_SEQUENCING_SPACING': 500,
    'PRIMER_SEQUENCING_INTERVAL': 250, 'PRIMER_SEQUENCING_LEAD': 50, 'PRIMER_SEQUENCING_ACCURACY': 20,
    'PRIMER_WT_SIZE_LT': 1.0, 'PRIMER_WT_SIZE_GT': 1.0, 'PRIMER_WT_TM_LT': 1.0, 'PRIMER_WT_TM_GT': 1.0,
    'PRIMER_PAIR_WT_PR_PENALTY': 1.0,
}


def design(template, start, end, settings=None, force_ends=False, max_product=None):
    """Primer pairs for the target template[start..end] (1-based, inclusive). Returns (pairs, notes): each pair a
    dict of left and right primers (start, length, sequence, Tm, GC%) and its product size and penalty; notes are
    Primer3's account of the primers it considered and rejected. force_ends puts the primers' 3' ends at the
    target's ends."""
    import primer3
    s = dict(DEFAULTS, **(settings or {}))
    template = ''.join(c for c in template.upper() if c.isalpha())
    if not template:
        raise ValueError('no sequence')
    if len(template) > MAX_TEMPLATE:
        raise ValueError('at most %s bases' % format(MAX_TEMPLATE, ','))
    if not 1 <= start < end <= len(template):
        raise ValueError('the target must be within the sequence (1 to %s), its start before its end'
                         % format(len(template), ','))
    length = end - start
    if max_product:
        if max_product < length:
            raise ValueError('the maximum product size cannot be less than the target (%d bases)' % length)
        sizes = [[length, max_product]]
    elif length > 800:
        sizes = [[length, length + 300]]
    else:
        sizes = PRODUCT_SIZES
    seq_args = {'SEQUENCE_ID': 'target', 'SEQUENCE_TEMPLATE': template}
    if force_ends:
        seq_args.update(SEQUENCE_FORCE_LEFT_END=start, SEQUENCE_FORCE_RIGHT_END=end)
    else:
        seq_args['SEQUENCE_TARGET'] = [[start, length]]
    globals_ = dict(SGD_SETTINGS, PRIMER_MIN_SIZE=s['min_size'], PRIMER_OPT_SIZE=s['opt_size'],
                    PRIMER_MAX_SIZE=s['max_size'], PRIMER_MIN_TM=s['min_tm'], PRIMER_OPT_TM=s['opt_tm'],
                    PRIMER_MAX_TM=s['max_tm'], PRIMER_MIN_GC=s['min_gc'], PRIMER_OPT_GC_PERCENT=s['opt_gc'],
                    PRIMER_MAX_GC=s['max_gc'], PRIMER_MAX_SELF_ANY=s['self_any'], PRIMER_MAX_SELF_END=s['self_end'],
                    PRIMER_PAIR_MAX_COMPL_ANY=s['pair_any'], PRIMER_PAIR_MAX_COMPL_END=s['pair_end'],
                    PRIMER_PRODUCT_SIZE_RANGE=sizes)
    r = primer3.bindings.design_primers(seq_args, globals_)
    pairs = []
    for i in range(r.get('PRIMER_PAIR_NUM_RETURNED', 0)):
        pair = {'product': r['PRIMER_PAIR_%d_PRODUCT_SIZE' % i], 'penalty': round(r['PRIMER_PAIR_%d_PENALTY' % i], 3)}
        for side in ('LEFT', 'RIGHT'):
            pos, n = r['PRIMER_%s_%d' % (side, i)]
            # Primer3 gives a right primer by its 3' end (its rightmost base); both are given here by their
            # leftmost base on the template
            first = pos if side == 'LEFT' else pos - n + 1
            pair[side.lower()] = {'start': first, 'length': n, 'sequence': r['PRIMER_%s_%d_SEQUENCE' % (side, i)],
                                  'tm': round(r['PRIMER_%s_%d_TM' % (side, i)], 1),
                                  'gc': round(r['PRIMER_%s_%d_GC_PERCENT' % (side, i)], 1)}
        pairs.append(pair)
    notes = {k: r[k] for k in ('PRIMER_LEFT_EXPLAIN', 'PRIMER_RIGHT_EXPLAIN', 'PRIMER_PAIR_EXPLAIN') if r.get(k)}
    return pairs, notes
