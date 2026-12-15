"""SGD's GO tools for every species: GO Term Finder (go-termfinder-python, the Python port of the Perl
GO::TermFinder that SGD, CGD and MGI run) and the GO Slim Mapper.

Both read a build's GO annotations and ontology: the GO Consortium's GAF and go-basic.obo (the Alliance's GAF
for human). GO Term Finder runs one aspect at a time, like SGD's: the background is every gene with a GO
annotation (or the user's list), evidence codes can be left out, and the p-values are Bonferroni- or
simulation-corrected, optionally with a false discovery rate.
"""
import io
import threading
from collections import OrderedDict, defaultdict
from dataclasses import replace

from go_termfinder import UNANNOTATED_GO_ID, Annotations, Ontology, Term, TermFinder, write_graph

ASPECTS = {'P': ('biological_process', 'GO:0008150', 'Biological process'),
           'F': ('molecular_function', 'GO:0003674', 'Molecular function'),
           'C': ('cellular_component', 'GO:0005575', 'Cellular component')}
CORRECTIONS = ('bonferroni', 'simulation', 'none')
SIMULATION_MAX_GENES = 2000     # simulation tests 1,000 random lists the size of the user's
GRAPH_MAX_TERMS = 80
SEED = 1                        # simulation and FDR draws are reproducible
FINDER_CACHE = 24
GO_URL = 'https://amigo.geneontology.org/amigo/term/<REPLACE_THIS>'
# GO's slims (subsets in go-basic.obo): the Alliance's and the generic one for every species, and the species' own
SLIMS = OrderedDict([('goslim_agr', 'Alliance GO slim'), ('goslim_generic', 'Generic GO slim')])
SPECIES_SLIMS = {'sgd': ('goslim_yeast', 'Yeast GO slim'), 'mgi': ('goslim_mouse', 'Mouse GO slim'),
                 'fb': ('goslim_drosophila', 'Drosophila GO slim')}


class GoTools:
    """GO Term Finder and the GO Slim Mapper over one Instance's build, set up on first use."""

    def __init__(self, inst):
        self.inst = inst
        self.lock = threading.Lock()
        self.finders = OrderedDict()
        anc = inst.term_ancestors
        self.ontologies = {}
        for aspect, (namespace, root, _) in ASPECTS.items():
            ids = {t for t, (_, ont, ns) in inst.terms.items() if ont == 'go' and ns == namespace}
            kept = {t for t in ids if root in anc.get(t, ())}    # terms that reach the root; others are dropped
            terms = {t: Term(t, inst.terms[t][0], tuple(p for p in inst.parents.get(t, ()) if p in kept))
                     for t in kept}
            self.ontologies[aspect] = Ontology(aspect, terms, {})
        # gene -> aspect -> evidence code -> GO IDs; genes with any GO annotation make the default background
        self.by_evidence = defaultdict(lambda: defaultdict(lambda: defaultdict(set)))
        self.evidence = defaultdict(int)
        with inst.db() as con:
            for g, t, aspect, code in con.execute(
                    "SELECT gene_id, term_id, aspect, evidence FROM go WHERE qualifier NOT LIKE 'NOT%'"):
                if aspect in ASPECTS and g in inst.genes:
                    self.by_evidence[g][aspect][code].add(t)
                    self.evidence[code] += 1
        self.names = {g: [inst.genes[g]['symbol'] or g] for g in self.by_evidence}
        self.annotations = {}

    def annotations_for(self, exclude):
        """Annotations without the excluded evidence codes; a gene left with none stays in the background."""
        key = frozenset(exclude)
        if key not in self.annotations:
            terms = {g: {a: set().union(*(ids for code, ids in by_code.items() if code not in key))
                         for a, by_code in by_aspect.items()}
                     for g, by_aspect in self.by_evidence.items()}
            self.annotations[key] = Annotations.from_mapping(terms, self.names)
        return self.annotations[key]

    def finder(self, aspect, exclude=(), background=None):
        """A TermFinder for the aspect; with the default background it is kept for later queries."""
        with self.lock:
            ann = self.annotations_for(exclude)
            if background is not None:
                return TermFinder(self.ontologies[aspect], ann, population=list(background))
            key = (aspect, frozenset(exclude))
            if key not in self.finders:
                self.finders[key] = TermFinder(self.ontologies[aspect], ann)
                while len(self.finders) > FINDER_CACHE:
                    self.finders.popitem(last=False)
            self.finders.move_to_end(key)
            return self.finders[key]

    def find_terms(self, ids, aspect, exclude=(), correction='bonferroni', fdr=True, cutoff=0.01, background=None):
        """GO Term Finder for one aspect: the terms whose corrected p-value (the p-value without a correction)
        is at most cutoff, with the counts the test used. The list's genes without a GO annotation count as
        unannotated, as in GO::TermFinder; with a background list, genes outside it are left out."""
        if aspect not in ASPECTS:
            raise ValueError('unknown aspect %s' % aspect)
        if correction not in CORRECTIONS:
            raise ValueError('correction must be one of %s' % ', '.join(CORRECTIONS))
        if correction == 'simulation' and len(ids) > SIMULATION_MAX_GENES:
            raise ValueError('simulation correction takes at most %d genes' % SIMULATION_MAX_GENES)
        finder = self.finder(aspect, exclude, background)
        outside = []
        if background is not None:
            bg = set(background)
            outside = [g for g in ids if g not in bg]
            ids = [g for g in ids if g in bg]
            if not ids:
                raise ValueError('none of the list genes are in the background')
        results = finder.find_terms(ids, correction=correction, calculate_fdr=fdr, seed=SEED)
        # list genes with no annotation in the aspect (the package reports them only when 2 or more)
        ont, ann = finder.ontology, finder.annotations
        unannotated = sum(not any(ont.term(t) for t in ann.go_ids(g, aspect)) for g in ids)
        shown = [r for r in results if r.go_id != UNANNOTATED_GO_ID and score(r) <= cutoff]
        inst = self.inst
        terms = [{'id': r.go_id, 'name': r.term, 'count': r.query_count, 'term_genes': r.background_count,
                  'p': r.p_value, 'p_corrected': r.corrected_p_value, 'fdr': r.fdr_rate,
                  'false_positives': r.expected_false_positives, 'url': inst.term_url(r.go_id),
                  'genes': sorted(r.annotated_genes, key=lambda g: inst.genes[g]['symbol'].upper())}
                 for r in shown]
        return {'aspect': aspect, 'label': ASPECTS[aspect][2], 'list_size': finder.query_size,
                'background': finder.total_num_genes, 'custom_background': background is not None,
                'not_in_background': outside, 'unannotated': unannotated,
                'tested': sum(r.go_id != UNANNOTATED_GO_ID for r in results), 'correction': correction,
                'cutoff': cutoff, 'terms': terms}, shown, finder

    def graph(self, ids, aspect, exclude=(), correction='bonferroni', fdr=False, cutoff=0.01, background=None):
        """The enriched terms and their ancestors as an SVG GO tree, with the list genes under their terms."""
        _, shown, finder = self.find_terms(ids, aspect, exclude, correction, fdr, cutoff, background)
        if not shown:
            raise ValueError('no terms pass the cutoff')
        if len(shown) > GRAPH_MAX_TERMS:
            raise ValueError('too many terms to draw (%d, at most %d): use a lower cutoff' % (len(shown),
                                                                                            GRAPH_MAX_TERMS))
        symbols = self.inst.genes
        shown = [replace(r, annotated_genes={g: symbols[g]['symbol'] for g in r.annotated_genes}) for r in shown]
        out = io.StringIO()
        write_graph(shown, ontology=finder.ontology, annotations=finder.annotations, file=out, format='svg',
                    goid_url=GO_URL)
        return out.getvalue()


def slim_choices(inst):
    """The slims a species can use, each with its terms by aspect (cheap: no GoTools needed)."""
    choices = OrderedDict(SLIMS)
    own = SPECIES_SLIMS.get(inst.key)
    if own:
        choices[own[0]] = own[1]
    out = []
    for key, label in choices.items():
        by_aspect = {}
        for aspect, (namespace, root, _) in ASPECTS.items():
            terms = sorted((t for t in inst.subsets.get(key, ())
                            if inst.terms.get(t, ('', '', ''))[2] == namespace and t != root),
                           key=lambda t: inst.terms[t][0].lower())
            if terms:
                by_aspect[aspect] = [{'id': t, 'name': inst.terms[t][0]} for t in terms]
        if by_aspect:
            out.append({'key': key, 'label': label, 'terms': by_aspect})
    return out


def map_slim(inst, ids, slim, aspect, terms=None):
    """GO Slim Mapper: each chosen slim term's list genes (annotated to it or a more specific term) and genome
    genes, then the list genes no chosen term covers and those without an annotation in the aspect."""
    choice = next((s for s in slim_choices(inst) if s['key'] == slim), None)
    if choice is None or aspect not in choice['terms']:
        raise ValueError('no %s terms in %s' % (ASPECTS.get(aspect, ('?',) * 3)[2].lower(), slim))
    allowed = [t['id'] for t in choice['terms'][aspect]]
    wanted = set(terms or ())
    chosen = [t for t in allowed if t in wanted] if wanted else allowed
    if not chosen:
        raise ValueError('choose at least one slim term')
    sets = inst.sets[{'P': 'go_process', 'F': 'go_function', 'C': 'go_component'}[aspect]]
    annotated = [g for g in ids if g in sets.background]
    covered, rows = set(), []
    for t in chosen:
        genes = [g for g in annotated if g in sets.term_genes.get(t, ())]
        covered.update(genes)
        rows.append({'id': t, 'name': inst.terms[t][0], 'url': inst.term_url(t), 'count': len(genes),
                     'genome': len(sets.term_genes.get(t, ())), 'genes': by_symbol(inst, genes)})
    rows.sort(key=lambda r: (-r['count'], -r['genome'], r['name'].lower()))
    annotated_set = set(annotated)
    return {'slim': slim, 'label': choice['label'], 'aspect': aspect, 'aspect_label': ASPECTS[aspect][2],
            'list_size': len(ids), 'annotated': len(annotated), 'genome_annotated': len(sets.background),
            'terms': rows, 'other': by_symbol(inst, [g for g in annotated if g not in covered]),
            'unannotated': by_symbol(inst, [g for g in ids if g not in annotated_set])}


def by_symbol(inst, genes):
    return sorted(genes, key=lambda g: inst.genes[g]['symbol'].upper())


def score(r):
    return r.p_value if r.corrected_p_value is None else r.corrected_p_value
