"""Queries over one build: resolve identifiers, per-gene tables, annotation downloads, enrichment and networks."""
import json
import math
import os
import re
import sqlite3
import threading
import urllib.parse
from collections import defaultdict

from . import extras, goterms, sequences

MAX_LIST = 5000             # genes analysed at once (the gene table takes the whole genome)
SPLIT = re.compile(r'[\s,;]+')
# Best kind of match first; a name that matches several genes at its best kind is ambiguous
NAME_RANK = {'id': 0, 'symbol': 1, 'systematic': 2, 'secondary': 3, 'ncbi': 4, 'uniprot': 4, 'ensembl': 4,
             'refseq': 4, 'transcript': 4, 'wormpep': 4, 'synonym': 5, 'rnai_clone': 5, 'homeolog': 6, 'panther': 7, 'treefam': 7,
             'operon': 7}
REFSEQ_VERSION = re.compile(r'^[A-Z]{2}_\d+\.\d+$', re.I)
# A PANTHER or TreeFam family ID stands for every gene in the family and a WormBase operon for its genes (as in
# SimpleMine), and an X. laevis name without its .L/.S suffix for both homeologs; none is an ambiguous name
FAMILY_KINDS = {'panther', 'treefam', 'operon', 'homeolog'}
GO_ASPECTS = {'go_process': ('P', 'GO biological process'), 'go_function': ('F', 'GO molecular function'),
              'go_component': ('C', 'GO cellular component')}
CATEGORIES = {**{k: v[1] for k, v in GO_ASPECTS.items()}, 'phenotype': 'Phenotype', 'disease': 'Human disease'}
# SGD's phenotype statements put a qualifier before the observable ("decreased resistance to chemicals"); its
# Gene List Analysis enriches each observable and qualifier pair (leaving out "normal"), without parent terms
QUALIFIED_PHENOTYPE = 'Phenotype (with qualifier)'
# Starting a list from a phenotype: '!normal' (SGD's default) leaves out "normal" (no phenotype observed) results
NOT_NORMAL = '!normal'
# Browsing terms to start a list: ontologies as a tree opened a level at a time; gene sets with no hierarchy as one
# list, when they have at most this many terms (SGD's InterPro domains have too many)
TREE_KINDS = ('go', 'phenotype', 'disease', 'anatomy')
BROWSE_MAX_FLAT = 2000
# Where the genes are expressed: the expression file's anatomy terms, offered when the MOD lists an anatomy ontology
ANATOMY = 'Anatomy (expression)'
# Gene sets from a MOD's extra files (gene_sets table): enrichment category, list input and gene table column
# labels (None: not offered) and the shared-term network kind (key, label, largest term counted, terms to share)
SET_KINDS = {
    'regulator': ('Transcriptional regulators', 'Regulator targets', None, None),
    'complex': ('Macromolecular complexes', 'Complex', 'Macromolecular complexes',
                ('shared_complex', 'Same complex', 200, 1)),
    'pathway': ('Pathways', 'Pathway', 'Pathways', ('shared_pathway', 'Same pathway', 100, 1)),
    'domain': ('Protein domains (InterPro)', 'Protein domain', 'Protein domains (InterPro)',
               ('shared_domain', 'Shared protein domains', 50, 1)),
    'goslim': (None, 'GO slim term', 'GO slim terms', None),
    'chemical': (None, 'Chemical', 'Chemicals in mutant phenotypes', None),
}
# Term pages by ID prefix ({id} the term ID, {local} the part after the colon, {name} the term name); a MOD's own
# pages first (MOD_TERM_LINKS), then these, then the EBI Ontology Lookup Service for any other OBO ontology
TERM_LINKS = {
    'GO': 'https://www.ebi.ac.uk/QuickGO/term/{id}',
    'DOID': 'https://www.alliancegenome.org/disease/{id}',
    'MP': 'https://www.informatics.jax.org/vocab/mp_ontology/{id}',
    'EMAPA': 'https://www.informatics.jax.org/vocab/gxd/anatomy/{id}',
    'ZFA': 'https://zfin.org/{id}',
    'FBbt': 'https://flybase.org/reports/{id}',
    'WBbt': 'https://wormbase.org/species/all/anatomy_term/{id}',
    'CPX': 'https://www.ebi.ac.uk/complexportal/complex/{id}',
    'IPR': 'https://www.ebi.ac.uk/interpro/entry/InterPro/{id}/',
    'PMID': 'https://pubmed.ncbi.nlm.nih.gov/{local}/',
}
MOD_TERM_LINKS = {
    'sgd': {'GO': 'https://www.yeastgenome.org/go/{id}', 'APO': 'https://www.yeastgenome.org/observable/{id}',
            'CPX': 'https://www.yeastgenome.org/complex/{id}',
            'YeastPathways': 'https://pathway.yeastgenome.org/YEAST/search-query?type=PATHWAY&name={name}'},
}
OLS = 'https://www.ebi.ac.uk/ols4/ontologies/{ontology}/classes?obo_id={id}'
DEFAULT_MAX_TERMS = 30    # shared terms drawn as nodes, per kind
COEXPRESSION_TOP = 50    # co-expression network edges: one gene among the other's top 50 in SPELL
PAPER_MAX_GENES = 20     # co-cited papers count when they are about at most this many genes
# Shared-term networks count only terms specific enough to mean something
SHARED = {'shared_go': ('go', 100, 2), 'shared_phenotype': ('phenotype', 100, 2), 'shared_disease': ('disease', 50, 1)}
# Starting a list from a term: the annotation kinds and GO evidence groups that can be chosen
TERM_KINDS = {'go': 'GO term', 'phenotype': 'Phenotype', 'disease': 'Human disease'}
GO_EVIDENCE = {
    'experimental': ('EXP', 'IDA', 'IPI', 'IMP', 'IGI', 'IEP', 'HTP', 'HDA', 'HMP', 'HGI', 'HEP'),
    'phylogenetic': ('IBA', 'IBD', 'IKR', 'IRD'),
    'computational': ('IEA', 'ISS', 'ISO', 'ISA', 'ISM', 'IGC', 'RCA'),
    'author': ('TAS', 'NAS', 'IC', 'ND'),
}
MAX_TERM_HITS = 25
# The WormBase Enrichment Suite's filters (tea_terms): minimum genes per term by category, the sister redundancy
# threshold ('any' method) and the fewest genes a term needs to be considered at all
TEA_CUTOFF = {'anatomy': 33, 'phenotype': 50, 'go_process': 33, 'go_function': 33, 'go_component': 33}
TEA_SIMILARITY = 0.95
TEA_NODE_MIN = 2
MIN_DEFAULT_INTERACTIONS = 10_000    # interactions of a kind for the network to draw that kind by default
INTERACTION_KINDS = ('physical', 'genetic', 'molecular')
# the Alliance files cut BioGRID's interaction types short: "synthetic lethality (sensu biogrid"
INTERACTION_TYPE_TAIL = re.compile(r'\s*\(sensu biogrid\)?$', re.I)
# map_position: WormBase's interpolated genetic map position, which the GFF has only for genes not mapped directly
PROP_LABELS = {'sequence_name': 'Sequence name', 'map_position': 'Interpolated map position', 'wormpep': 'WormPep ID',
               'status': 'Feature status', 'genetic_position': 'Genetic map position (cM)'}


def log_comb(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_sf(k, M, K, N):
    """P(X >= k) for X ~ Hypergeometric(population M, K successes, N draws)."""
    hi = min(K, N)
    if k > hi:
        return 0.0
    base = log_comb(M, N)
    logs = [log_comb(K, i) + log_comb(M - K, N - i) - base for i in range(k, hi + 1)]
    top = max(logs)
    return min(1.0, math.exp(top) * sum(math.exp(x - top) for x in logs))


def phenotype_qualifier(statement, name):
    """The qualifier before the observable in an SGD phenotype statement ('decreased' in 'decreased resistance to
    chemicals' for the term 'resistance to chemicals'); '' when the statement is just the term name."""
    statement = statement or ''
    return statement[:-len(name)].strip() if statement.endswith(' ' + name) else ''


def tea_terms(term_genes, children, cutoff, threshold=None, node_min=None):
    """The terms the WormBase Enrichment Suite's filters keep for testing (TEA: Angeles-Albores et al. 2016,
    BMC Bioinformatics; GO and phenotype: microPublication Biology 2018). term_genes counts each term's genes with
    its more specific terms'; terms with fewer than node_min genes are left out from the start.
      1. annotation: drop terms with fewer than `cutoff` genes;
      2. redundancy: a term's children are sisters; if any sister has more than `threshold` of the genes of all
         the sisters together, the sisters add nothing over their parent and all of them are dropped;
      3. ceiling: drop a parent whose children all passed 1 and 2 (they say everything it says, more precisely).
    Returns the set of terms kept."""
    threshold = TEA_SIMILARITY if threshold is None else threshold
    node_min = TEA_NODE_MIN if node_min is None else node_min
    nodes = {t for t, genes in term_genes.items() if len(genes) >= node_min}
    dropped = {t for t in nodes if len(term_genes[t]) < cutoff}
    families = {}
    for parent in nodes:
        sisters = [c for c in set(children.get(parent, ())) if c in nodes]
        if sisters:
            families[parent] = sisters
    for sisters in families.values():
        together = len(set().union(*(term_genes[c] for c in sisters)))
        if any(len(term_genes[c]) > threshold * together for c in sisters):
            dropped.update(sisters)
    ceiling = {p for p, sisters in families.items() if not any(c in dropped for c in sisters)}
    return nodes - dropped - ceiling


def ancestors(parents):
    """{term: set of the term and all its ancestors} from {term: [parent ids]}."""
    memo = {}

    def walk(t):
        if t not in memo:
            memo[t] = {t}           # guards against cycles
            acc = {t}
            for p in parents.get(t, ()):
                acc |= walk(p)
            memo[t] = acc
        return memo[t]

    for t in list(parents):
        walk(t)
    return memo


class TermSets:
    """Annotations of one kind propagated to ancestor terms: gene -> terms and term -> genes."""

    def __init__(self, direct, anc):
        self.gene_terms = {g: set().union(*(anc.get(t, {t}) for t in ts)) for g, ts in direct.items()}
        self.direct = direct
        self.term_genes = defaultdict(set)
        for g, ts in self.gene_terms.items():
            for t in ts:
                self.term_genes[t].add(g)
        self.background = set(self.gene_terms)
        # terms a test could find enriched: not every annotated gene has them
        self.testable = sum(len(gs) < len(self.background) for gs in self.term_genes.values())
        self.tea = None           # the terms the WormBase Enrichment Suite's filters keep (tea_terms), if they apply
        self.tea_testable = 0


class Instance:
    """One MOD's live build, opened read-only, with the annotation sets enrichment needs kept in memory."""

    def __init__(self, root, cfg):
        self.root, self.cfg = root, cfg
        self.key = cfg['mod']['key']
        self.db_path = os.path.join(root, 'current', 'gene_list.sqlite')
        self.local = threading.local()
        with self.db() as con:
            self.info = dict(con.execute('SELECT key, value FROM build_info'))
            self.genes = {r['id']: dict(r) for r in con.execute(
                'SELECT id, local_id, symbol, name, systematic, biotype, synonyms FROM genes')}
            self.terms = {r['id']: (r['name'], r['ontology'], r['namespace'])
                          for r in con.execute('SELECT * FROM terms')}
            self.has_term_synonyms = bool(con.execute(
                "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'term_synonyms'").fetchone())
            self.parents, self.children = defaultdict(list), defaultdict(list)
            for t, p in con.execute('SELECT term_id, parent_id FROM term_parents'):
                self.parents[t].append(p)
                self.children[p].append(t)
            anc = self.term_ancestors = ancestors(self.parents)
            go = {a: defaultdict(set) for a in 'PFC'}
            for g, t, aspect in con.execute("SELECT gene_id, term_id, aspect FROM go WHERE qualifier NOT LIKE 'NOT%'"):
                if t in self.terms:
                    go[aspect][g].add(t)
            pheno, disease, anatomy = defaultdict(set), defaultdict(set), defaultdict(set)
            qualified, self.qualified_names, qualifiers = defaultdict(set), {}, defaultdict(int)
            for g, t, statement in con.execute('SELECT gene_id, term_id, statement FROM phenotype'):
                if t in self.terms:
                    pheno[g].add(t)
                    name = self.terms[t][0]
                    qualifier = phenotype_qualifier(statement, name)
                    if qualifier:
                        qualifiers[qualifier] += 1
                    if qualifier and qualifier != 'normal':
                        key = '%s|%s' % (t, qualifier)
                        qualified[g].add(key)
                        self.qualified_names[key] = '%s: %s' % (name, qualifier)
            # a gene curated as not implicated (is_not_implicated_in) is not one of the disease's genes
            for g, t in con.execute("SELECT gene_id, term_id FROM disease WHERE instr(association, '_not_') = 0"):
                if t in self.terms:
                    disease[g].add(t)
            # an expression row's term is its anatomy term or, without one, a GO cellular component; FlyBase's
            # anatomy ontology (FBbt) is loaded as a phenotype ontology, so any loaded non-GO term counts
            for g, t in con.execute("SELECT DISTINCT e.gene_id, e.term_id FROM expression e JOIN terms t "
                                    "ON t.id = e.term_id WHERE t.ontology <> 'go'"):
                anatomy[g].add(t)
            # [anatomy] gene_props: gene fields that list tissue names, also counted as anatomy annotations (WormBase:
            # SimpleMine's "Genomic Study Tissue", the tissues of its high-throughput expression clusters, as
            # WormBase's TEA counts them); a name counts when it is exactly one term's name with the given prefix
            self.anatomy_extra = defaultdict(set)          # term -> genes, for lists made from an anatomy term
            extra_cfg = cfg.get('anatomy', {})
            if extra_cfg.get('gene_props') and anatomy and con.execute(
                    "SELECT 1 FROM sqlite_master WHERE name = 'gene_props'").fetchone():
                prefix = extra_cfg.get('prefix', '') + ':'
                by_name = defaultdict(set)
                for tid, (name, _, _) in self.terms.items():
                    if tid.startswith(prefix):
                        by_name[name.lower()].add(tid)
                q = ','.join('?' * len(extra_cfg['gene_props']))
                for g, value in con.execute('SELECT gene_id, value FROM gene_props WHERE prop IN (%s)' % q,
                                            extra_cfg['gene_props']):
                    for name in value.split(', '):
                        ids = by_name.get(name.strip().lower(), ())
                        if len(ids) == 1:
                            t = next(iter(ids))
                            anatomy[g].add(t)
                            self.anatomy_extra[t].add(g)
            self.ortholog_species = [r[0] for r in con.execute(
                'SELECT species FROM orthologs GROUP BY species ORDER BY count(*) DESC')]
        self.sets = {k: TermSets(go[a], anc) for k, (a, _) in GO_ASPECTS.items()}
        self.sets['phenotype'] = TermSets(pheno, anc)
        # the qualifiers a phenotype list can be limited to, most used first (SGD only)
        self.phenotype_qualifiers = sorted(qualifiers, key=lambda q: (-qualifiers[q], q)) if qualified else []
        if qualified:
            self.sets['phenotype_qualifier'] = TermSets(qualified, {})
        self.sets['disease'] = TermSets(disease, anc)
        if anatomy:
            self.sets['anatomy'] = TermSets(anatomy, anc)
        for kind, cutoff in TEA_CUTOFF.items():
            if kind in self.sets:
                sets = self.sets[kind]
                sets.tea = tea_terms(sets.term_genes, self.children, cutoff)
                sets.tea_testable = sum(len(sets.term_genes[t]) < len(sets.background) for t in sets.tea)
        all_go = defaultdict(set)
        for a in 'PFC':
            for g, ts in go[a].items():
                all_go[g] |= ts
        self.sets['go'] = TermSets(all_go, anc)
        # gene sets from the MOD's extra files: no hierarchy, so each gene counts for its own terms only
        # (builds made before extra files were supported have none of these tables)
        with self.db() as con:
            present = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type = 'table'")}
            members = defaultdict(lambda: defaultdict(set))
            if 'gene_sets' in present:
                for kind, t, g in con.execute('SELECT kind, term_id, gene_id FROM gene_sets'):
                    members[kind][g].add(t)
            self.tables = {t for t in ('regulation', 'ptm', 'literature', 'complementation', 'protein_properties',
                                       'paralogs', 'coexpression')
                           if t in present and con.execute('SELECT 1 FROM %s LIMIT 1' % t).fetchone()}
            self.protein_columns = json.loads(self.info.get('protein_property_columns') or '[]')
            self.props = [r[0] for r in con.execute('SELECT DISTINCT prop FROM gene_props')] \
                if 'gene_props' in present else []
            self.has_refseq = bool(con.execute("SELECT 1 FROM genes WHERE refseq <> '' LIMIT 1").fetchone())
            # chromosomes for gene and region sequences (gene_list.sequences); builds without the genome have none
            self.chromosomes = [{'name': c, 'length': n} for c, n in con.execute(
                'SELECT chrom, length(seq) FROM genome ORDER BY rowid')] if 'genome' in present and \
                con.execute('SELECT 1 FROM gene_models LIMIT 1').fetchone() else []
            # other strains with gene sequences (SGD's), after the reference; builds without them have none
            self.strains = ([sequences.REFERENCE] + [r[0] for r in con.execute(
                'SELECT DISTINCT strain FROM strain_gene_models ORDER BY strain COLLATE NOCASE')]) \
                if self.chromosomes and 'strain_gene_models' in present else []
            # GO slims (go-basic.obo subsets); builds made before they were kept have none
            self.subsets = defaultdict(set)
            if 'term_subsets' in present:
                for t, s in con.execute('SELECT term_id, subset FROM term_subsets'):
                    self.subsets[s].add(t)
        self.set_kinds = [k for k in SET_KINDS if members.get(k)]
        for kind in self.set_kinds:
            self.sets[kind] = TermSets(members[kind], {})
        anatomy_kind = {'anatomy': cfg.get('anatomy', {}).get('label', ANATOMY)} if anatomy else {}
        base = {}
        for k, label in CATEGORIES.items():
            base[k] = label
            if k == 'phenotype' and qualified:       # the qualified phenotypes right after the phenotypes
                base['phenotype_qualifier'] = QUALIFIED_PHENOTYPE
        self.categories = {**base, **anatomy_kind,
                           **{k: SET_KINDS[k][0] for k in self.set_kinds if SET_KINDS[k][0]}}
        self.term_kinds = {**TERM_KINDS, **anatomy_kind, **{k: SET_KINDS[k][1] for k in self.set_kinds}}
        if 'literature' in self.tables:
            self.term_kinds['paper'] = 'Paper'
        if 'coexpression' in self.tables:
            self.term_kinds['coexpression'] = 'Co-expressed genes'
        self.shared = dict(SHARED)
        for k in self.set_kinds:
            if SET_KINDS[k][3]:
                key, _, max_genes, min_shared = SET_KINDS[k][3]
                self.shared[key] = (k, max_genes, min_shared)
        labels = {'physical': 'Protein-protein interactions', 'genetic': 'Genetic interactions',
                  'molecular': 'Other molecular interactions', 'shared_go': 'Shared GO terms',
                  'shared_phenotype': 'Shared phenotypes', 'shared_disease': 'Shared diseases'}
        if 'regulation' in self.tables:
            labels['regulation'] = 'Regulation (regulator to target)'
        labels.update({SET_KINDS[k][3][0]: SET_KINDS[k][3][1] for k in self.set_kinds if SET_KINDS[k][3]})
        if 'coexpression' in self.tables:
            labels['coexpression'] = 'Co-expression (SPELL)'
        if 'literature' in self.tables:
            labels['shared_paper'] = 'Co-cited papers'
        if 'paralogs' in self.tables:
            labels['paralog'] = 'Paralogs'
        self.network_kinds = labels
        # Drawn by default: the interaction kinds the species has plenty of, and regulation; shared GO terms when
        # none (rat, zebrafish and Xenopus have few interactions in the Alliance files)
        with self.db() as con:
            counts = dict(con.execute('SELECT kind, count(*) FROM interactions GROUP BY kind'))
        self.network_defaults = [k for k in ('physical', 'genetic') if counts.get(k, 0) >= MIN_DEFAULT_INTERACTIONS]
        if 'regulation' in self.tables:
            self.network_defaults.append('regulation')
        if not self.network_defaults:
            self.network_defaults = ['shared_go']
        self.ANNOTATIONS = dict(Instance.ANNOTATIONS)
        if 'regulation' in self.tables:
            self.ANNOTATIONS['regulation'] = ('Regulation', [
                'Gene ID', 'Symbol', 'Role', 'Partner ID', 'Partner symbol', 'Assay', 'Regulator type', 'Regulation of',
                'Direction', 'Happens during', 'Strain', 'Reference'], None)
        for k in self.set_kinds:
            if SET_KINDS[k][2]:
                self.ANNOTATIONS[k] = (SET_KINDS[k][2], ['Gene ID', 'Symbol', 'Term ID', 'Term'], None)
        extra = {
            'ptm': ('Post-translational modifications', ['Gene ID', 'Symbol', 'Residue', 'Position', 'Modification',
                                                         'PSI-MOD ID', 'Modifier', 'Strain', 'Reference'],
                    'SELECT gene_id, residue, position, modification, psimod, modifier, strain, reference FROM ptm'),
            'complementation': ('Functional complementation', ['Gene ID', 'Symbol', 'Human gene', 'HGNC ID',
                                                               'Direction', 'Reference', 'Source', 'Note'],
                                'SELECT gene_id, human_gene, hgnc, direction, reference, source, note '
                                'FROM complementation'),
            'literature': ('Literature', ['Gene ID', 'Symbol', 'Reference', 'Citation', 'Topics'],
                           'SELECT gene_id, reference, citation, topics FROM literature'),
            'protein_properties': ('Protein properties', ['Gene ID', 'Symbol'] + self.protein_columns, None),
            'paralogs': ('Paralogs', ['Gene ID', 'Symbol', 'Paralog ID', 'Paralog symbol', 'Rank', 'Identity (%)',
                                      'Similarity (%)', 'Methods'], None),
            'coexpression': ('Co-expressed genes (SPELL top 100)', ['Gene ID', 'Symbol', 'Rank', 'Partner ID',
                                                                   'Partner symbol', 'Score'], None),
        }
        self.ANNOTATIONS.update({k: v for k, v in extra.items() if k in self.tables})

    def db(self):
        con = sqlite3.connect('file:%s?mode=ro' % self.db_path, uri=True, check_same_thread=False)
        con.row_factory = sqlite3.Row
        return _Closing(con)

    # ----- identifiers

    def _same_case(self, gid, kind, token):
        """Whether token matches the gene's name in case too (IDs match in any case)."""
        g = self.genes[gid]
        if kind == 'symbol':
            return g['symbol'] == token
        if kind in ('systematic', 'synonym'):
            return token in (g['systematic'] or '').split('|') + (g['synonyms'] or '').split('|')
        return True

    def resolve(self, text, keep_duplicates=False, case_sensitive=False):
        """Resolve pasted identifiers. Returns {'genes': [gene id], 'matches': [{input, gene_id, matched_by}],
        'ambiguous': [{input, candidates}], 'unknown': [input], 'rows': [{input, gene_id, status}]}; rows follow
        the input order, one per gene (a PANTHER family gives several), and leave out repeated genes unless
        keep_duplicates. With case_sensitive, names must match in case too (Atg5 is not ATG5)."""
        tokens = [t for t in SPLIT.split(text or '') if t]
        matches, ambiguous, unknown, genes, seen, rows_out = [], [], [], [], set(), []
        with self.db() as con:
            for tok in tokens:
                rows = con.execute('SELECT gene_id, kind FROM names WHERE name = ?', (tok.upper(),)).fetchall()
                if not rows and ':' in tok:
                    rows = con.execute('SELECT gene_id, kind FROM names WHERE name = ?',
                                       (tok.split(':', 1)[1].upper(),)).fetchall()
                if not rows and REFSEQ_VERSION.match(tok):
                    # another version of a RefSeq ID (NM_059707.6 when NCBI's file has .7)
                    rows = con.execute("SELECT gene_id, kind FROM names WHERE name = ? AND kind = 'refseq'",
                                       (tok.rsplit('.', 1)[0].upper(),)).fetchall()
                if case_sensitive:
                    rows = [r for r in rows if self._same_case(r['gene_id'], r['kind'], tok)]
                if not rows:
                    unknown.append(tok)
                    rows_out.append({'input': tok, 'gene_id': None, 'status': 'not found'})
                    continue
                best = min(NAME_RANK.get(r['kind'], 9) for r in rows)
                ids = sorted({r['gene_id'] for r in rows if NAME_RANK.get(r['kind'], 9) == best},
                             key=lambda g: self.genes[g]['symbol'].upper())
                kind = next(r['kind'] for r in rows if NAME_RANK.get(r['kind'], 9) == best)
                if len(ids) > 1 and kind not in FAMILY_KINDS:
                    ambiguous.append({'input': tok, 'candidates': [self.brief(g) for g in ids]})
                    rows_out.append({'input': tok, 'gene_id': None, 'status': 'matches %d genes' % len(ids)})
                    continue
                for gid in ids:
                    matches.append({'input': tok, 'gene_id': gid, 'matched_by': kind})
                    if keep_duplicates or gid not in seen:
                        genes.append(gid)
                        seen.add(gid)
                        rows_out.append({'input': tok, 'gene_id': gid, 'status': 'matched'})
        return {'genes': genes, 'matches': matches, 'ambiguous': ambiguous, 'unknown': unknown, 'rows': rows_out}

    def brief(self, gid):
        g = self.genes[gid]
        return {'id': gid, 'symbol': g['symbol'], 'name': g['name'], 'systematic': g['systematic'],
                'url': self.gene_url(gid)}

    def gene_url(self, gid):
        return self.cfg['mod']['gene_url'].format(id=gid, local_id=self.genes[gid]['local_id'])

    def check(self, ids, limit=MAX_LIST):
        ids = [g for g in dict.fromkeys(ids) if g in self.genes]
        if len(ids) > limit:
            raise ValueError('at most %d genes at a time (got %d)' % (limit, len(ids)))
        return ids

    # ----- the list's orthologs in another species

    ORTHOLOG_LEVELS = {'best': 'best = 1', 'best_reverse': 'best = 1 AND best_rev = 1', 'all': '1'}

    def orthologs_of(self, gene_ids, species, level='best'):
        """The genes' orthologs in one species, in list order (then by algorithms matched): best keeps each gene's
        best-scoring orthologs (Alliance IsBestScore), best_reverse also needs the ortholog's best match to be the
        gene (IsBestRevScore), all keeps every ortholog the Alliance lists."""
        order = {g: i for i, g in enumerate(gene_ids)}
        with self.db() as con:
            rows = con.execute(
                'SELECT gene_id, ortholog_id, symbol, matched, out_of, best, best_rev FROM orthologs WHERE species = ? '
                'AND %s AND gene_id IN (SELECT value FROM json_each(?))' % self.ORTHOLOG_LEVELS[level],
                (species, json.dumps(list(order)))).fetchall()
        rows.sort(key=lambda r: (order[r['gene_id']], -r['matched'], r['symbol']))
        return [{'gene_id': r['gene_id'], 'symbol': self.genes[r['gene_id']]['symbol'], 'ortholog_id': r['ortholog_id'],
                 'ortholog_symbol': r['symbol'], 'matched': r['matched'], 'out_of': r['out_of'],
                 'best': bool(r['best']), 'best_reverse': bool(r['best_rev'])} for r in rows]

    # ----- starting a list from a term

    def search_terms(self, kind, query):
        """Terms of this kind with annotated genes whose ID, name or an exact synonym matches the query: exact ID,
        name or synonym first, then those starting with it, then those containing every word, shorter before
        longer (the name before a synonym as long); at most MAX_TERM_HITS. A term found by a synonym says which
        ("spinocerebellar ataxia" finds autosomal dominant cerebellar ataxia, the parent of spinocerebellar
        ataxia 1-40). Papers are found by PubMed ID or by words of their citation, co-expressed genes by the
        gene's name."""
        q = (query or '').strip().lower()
        if not q:
            return []
        if kind == 'paper':
            return self._search_papers(q)
        if kind == 'coexpression':
            return self._search_coexpression(query.strip())
        sets = self.sets[kind]
        words = q.split()
        best = {}           # term -> (rank, length of the text matched, whether a synonym), synonym matched

        def match(t, text, synonym=None):
            low = text.lower()
            if low == q or (synonym is None and t.lower() == q):
                rank = 0
            elif low.startswith(q):
                rank = 1
            elif all(w in low for w in words):
                rank = 2
            else:
                return
            key = (rank, len(text), synonym is not None)
            if t not in best or key < best[t][0]:
                best[t] = (key, synonym)

        for t in sets.term_genes:
            match(t, self.terms.get(t, (t,))[0])
        for t, synonym in self._synonyms_with(words):
            if t in sets.term_genes:
                match(t, synonym, synonym)
        hits = []
        for t, (key, synonym) in best.items():
            name, _, namespace = self.terms.get(t, (t, '', ''))
            hits.append((key, name, t, namespace, synonym))
        hits.sort()
        out = []
        for _, name, t, ns, synonym in hits[:MAX_TERM_HITS]:
            hit = {'id': t, 'name': name, 'namespace': ns.replace('_', ' '), 'genes': len(sets.term_genes[t]),
                   'url': self.term_url(t, name)}
            if synonym:
                hit['synonym'] = synonym
            out.append(hit)
        return out

    def _synonyms_with(self, words):
        """(term, exact synonym) for the synonyms that contain every word (builds before synonyms: none)."""
        if not self.has_term_synonyms:
            return []
        like = ['%%%s%%' % w.replace('\\', '\\\\').replace('%', '\\%').replace('_', '\\_') for w in words]
        with self.db() as con:
            return con.execute('SELECT term_id, synonym FROM term_synonyms WHERE '
                               + ' AND '.join(["synonym LIKE ? ESCAPE '\\'"] * len(words)), like).fetchall()

    def descendants(self, term):
        out, todo = {term}, [term]
        while todo:
            for c in self.children.get(todo.pop(), ()):
                if c not in out:
                    out.add(c)
                    todo.append(c)
        return out

    def _search_papers(self, q):
        pmid = re.sub(r'^pmid:\s*', '', q)
        with self.db() as con:
            if pmid.isdigit():
                rows = con.execute('SELECT reference, citation, count(DISTINCT gene_id) FROM literature WHERE '
                                   'reference = ? GROUP BY reference', ('PMID:' + pmid,)).fetchall()
            else:
                where = ' AND '.join(['citation LIKE ?'] * len(q.split()))
                rows = con.execute('SELECT reference, citation, count(DISTINCT gene_id) AS n FROM literature WHERE %s '
                                   'GROUP BY reference ORDER BY n DESC LIMIT ?' % where,
                                   ['%%%s%%' % w for w in q.split()] + [MAX_TERM_HITS]).fetchall()
        return [{'id': ref, 'name': citation, 'namespace': '', 'genes': n, 'url': self.term_url(ref)}
                for ref, citation, n in rows]

    def _search_coexpression(self, q):
        """Genes with SPELL co-expression results whose name matches (exactly, then by prefix)."""
        with self.db() as con:
            ids = [r[0] for r in con.execute('SELECT DISTINCT gene_id FROM names WHERE name = ?', (q.upper(),))]
            if not ids:
                ids = [r[0] for r in con.execute("SELECT DISTINCT gene_id FROM names WHERE kind = 'symbol' AND name "
                                                 'LIKE ? LIMIT 50', (q.upper() + '%',))]
            have = {r[0] for r in con.execute('SELECT DISTINCT gene_id FROM coexpression WHERE gene_id IN (%s)'
                                              % ','.join('?' * len(ids)), ids)} if ids else set()
        ids = sorted(have, key=lambda g: (self.genes[g]['symbol'].upper() != q.upper(), self.genes[g]['symbol']))
        return [{'id': g, 'name': self.genes[g]['symbol'], 'namespace': self.genes[g]['name'] or '', 'genes': 100,
                 'url': self.gene_url(g)}
                for g in ids[:MAX_TERM_HITS]]

    def term_genes(self, kind, term, descendants=True, evidence=None, orthology=True, top=25, qualifier=None):
        """Genes annotated to a term (and, with descendants, to its more specific terms). For GO, evidence limits
        the annotations to some GO_EVIDENCE groups; for disease, orthology=False leaves out associations inferred
        via orthology; for a phenotype, qualifier keeps one qualifier's annotations (NOT_NORMAL: all but
        "normal"). NOT annotations never count."""
        if kind == 'coexpression':           # the gene and its top co-expressed genes, best first
            if term not in self.genes:
                raise ValueError('unknown gene %s' % term)
            with self.db() as con:
                partners = [r[0] for r in con.execute('SELECT partner_id FROM coexpression WHERE gene_id = ? AND '
                                                      'rank <= ? ORDER BY rank', (term, top))]
            return {'term': {'id': term, 'name': self.genes[term]['symbol']}, 'kind': kind, 'descendants': False,
                    'genes': [self.brief(g) for g in [term] + partners]}
        if kind == 'paper':
            with self.db() as con:
                rows = con.execute('SELECT DISTINCT gene_id, citation FROM literature WHERE reference = ?',
                                   (term,)).fetchall()
            if not rows:
                raise ValueError('unknown paper %s' % term)
            ordered = sorted({g for g, _ in rows}, key=lambda g: self.genes[g]['symbol'].upper())
            return {'term': {'id': term, 'name': rows[0][1]}, 'kind': kind, 'descendants': False,
                    'genes': [self.brief(g) for g in ordered]}
        if term not in self.terms:
            raise ValueError('unknown term %s' % term)
        if kind in self.set_kinds:
            ordered = sorted(self.sets[kind].term_genes.get(term, ()), key=lambda g: self.genes[g]['symbol'].upper())
            return {'term': {'id': term, 'name': self.term_name(term)}, 'kind': kind, 'descendants': False,
                    'genes': [self.brief(g) for g in ordered]}
        terms = sorted(self.descendants(term) if descendants else {term})
        genes = set()
        with self.db() as con:
            for chunk in _chunks(terms, 900):
                q = ','.join('?' * len(chunk))
                if kind == 'go':
                    codes = None if evidence is None else \
                        {c for g in evidence for c in GO_EVIDENCE.get(g, ())}
                    for gid, code in con.execute("SELECT gene_id, evidence FROM go WHERE qualifier NOT LIKE 'NOT%%' "
                                                 'AND term_id IN (%s)' % q, chunk):
                        if codes is None or code in codes:
                            genes.add(gid)
                elif kind == 'phenotype':
                    for gid, tid, statement in con.execute(
                            'SELECT gene_id, term_id, statement FROM phenotype WHERE term_id IN (%s)' % q, chunk):
                        if qualifier:
                            found = phenotype_qualifier(statement, self.term_name(tid))
                            if found == 'normal' if qualifier == NOT_NORMAL else found != qualifier:
                                continue
                        genes.add(gid)
                elif kind == 'disease':
                    for gid, assoc in con.execute('SELECT gene_id, association FROM disease WHERE term_id IN (%s)'
                                                  % q, chunk):
                        if '_not_' not in assoc and (orthology or 'orthology' not in assoc):
                            genes.add(gid)
                elif kind == 'anatomy':
                    genes.update(r[0] for r in con.execute(
                        'SELECT gene_id FROM expression WHERE term_id IN (%s)' % q, chunk))
                    for t in chunk:
                        genes.update(self.anatomy_extra.get(t, ()))
                else:
                    raise ValueError('unknown kind %s' % kind)
        ordered = sorted(genes, key=lambda g: self.genes[g]['symbol'].upper())
        return {'term': {'id': term, 'name': self.term_name(term)}, 'kind': kind, 'descendants': descendants,
                'genes': [self.brief(g) for g in ordered]}

    def browse_kinds(self):
        """The term kinds whose terms can be browsed instead of searched."""
        return [k for k in self.term_kinds if k in TREE_KINDS and k in self.sets
                or k in self.set_kinds and len(self.sets[k].term_genes) <= BROWSE_MAX_FLAT]

    def term_children(self, kind, term=None):
        """Browsing: the terms of this kind with annotated genes just below term (the top terms without one), by
        name, each with its genes (counted with its more specific terms) and how many such terms are below it.
        Gene sets with no hierarchy give all their terms at the top."""
        if kind not in self.browse_kinds():
            raise ValueError('terms of kind %s cannot be browsed' % kind)
        have = self.sets[kind].term_genes
        if kind not in TREE_KINDS:
            ids = list(have) if term is None else []
        elif term is None:
            ids = [t for t in have if not any(p in have for p in self.parents.get(t, ()))]
        else:
            ids = [c for c in set(self.children.get(term, ())) if c in have]

        def below(t):
            return sum(c in have for c in set(self.children.get(t, ()))) if kind in TREE_KINDS else 0

        out = [{'id': t, 'name': self.term_name(t), 'namespace': self.terms.get(t, ('', '', ''))[2].replace('_', ' '),
                'genes': len(have[t]), 'children': below(t), 'url': self.term_url(t, self.term_name(t))} for t in ids]
        return sorted(out, key=lambda x: (x['namespace'], x['name'].lower()))

    # ----- the gene table (SimpleMine columns)

    def columns(self):
        """[(key, label, group)] for the gene table, in display order."""
        cols = [('id', 'Gene ID', 'Identifiers'), ('symbol', 'Gene symbol', 'Identifiers'),
                ('name', 'Gene name', 'Identifiers'), ('description', 'Description', 'Identifiers'),
                ('auto_description', 'Automated description (Alliance)', 'Identifiers'),
                ('species', 'Species', 'Identifiers'), ('biotype', 'Biotype', 'Identifiers'),
                ('coordinates', 'Chromosome coordinates', 'Identifiers'), ('ncbi', 'NCBI ID', 'Identifiers'),
                ('ensembl', 'Ensembl ID', 'Identifiers'), ('uniprot', 'UniProtKB ID', 'Identifiers'),
                ('panther', 'PANTHER ID', 'Identifiers')]
        if self.has_refseq:
            cols.append(('refseq', 'RefSeq ID', 'Identifiers'))
        cols += [(p, PROP_LABELS.get(p, p), 'Identifiers') for p in PROP_LABELS if p in self.props]
        cols += [(p, label, 'WormBase SimpleMine') for _, p, label in extras.SIMPLEMINE_COLUMNS if p in self.props]
        cols += [('synonyms', 'Synonyms', 'Identifiers'),
                ('go_process', 'GO biological process', 'Annotations'),
                ('go_function', 'GO molecular function', 'Annotations'),
                ('go_component', 'GO cellular component', 'Annotations'), ('phenotype', 'Phenotypes', 'Annotations'),
                ('disease', 'Disease association', 'Annotations'),
                ('expression_location', 'Expression location', 'Annotations'),
                ('expression_stage', 'Expression stage', 'Annotations'), ('alleles', 'Alleles and variants',
                                                                          'Annotations'),
                ('genetic', 'Genetic interactions', 'Interactions'), ('physical', 'Protein-protein interactions',
                                                                      'Interactions'),
                ('molecular', 'Other molecular interactions', 'Interactions')]
        if 'regulation' in self.tables:
            cols += [('regulators', 'Regulators', 'Biology'), ('targets', 'Regulation targets', 'Biology')]
        cols += [('set:' + k, SET_KINDS[k][2], 'Biology') for k in self.set_kinds if SET_KINDS[k][2]]
        if 'coexpression' in self.tables:
            cols.append(('coexpressed', 'Top co-expressed genes (SPELL)', 'Biology'))
        if 'ptm' in self.tables:
            cols.append(('ptm', 'Post-translational modifications', 'Biology'))
        if 'complementation' in self.tables:
            cols.append(('complementation', 'Functional complementation (human)', 'Biology'))
        if 'literature' in self.tables:
            cols.append(('literature', 'Papers', 'Biology'))
        if 'paralogs' in self.tables:
            cols.append(('paralogs', 'Paralogs', 'Orthologs'))
        cols += [('ortholog:' + s, s + ' orthologs', 'Orthologs') for s in self.ortholog_species]
        return cols

    def gene_table(self, ids, columns, with_ids=False):
        """One row per gene: {column key: text}. Multi-valued cells are joined with ' | '; with_ids, genes in
        interaction, regulation and ortholog cells show as ID:symbol (as in SimpleMine)."""
        def name(gid, symbol=None):
            symbol = symbol or self.genes[gid]['symbol']
            return '%s:%s' % (gid, symbol) if with_ids else symbol

        wanted = set(columns)
        rows = {g: {} for g in ids}
        with self.db() as con:
            for chunk in _chunks(ids, 900):
                q = ','.join('?' * len(chunk))
                for r in con.execute('SELECT * FROM genes WHERE id IN (%s)' % q, chunk):
                    row = rows[r['id']]
                    row.update(id=r['id'], symbol=r['symbol'], name=r['name'],
                               description=r['synopsis'] or r['description'], auto_description=r['description'],
                               species=self.cfg['mod']['species'],
                               biotype=r['biotype'], ncbi=r['ncbi'], ensembl=r['ensembl'], uniprot=r['uniprot'],
                               panther=r['panther'], refseq=r['refseq'].replace('|', ' | '),
                               synonyms=r['synonyms'].replace('|', ' | '),
                               coordinates='%s:%s-%s (%s) %s' % (r['chromosome'], r['start'], r['end'], r['strand'],
                                                                 r['assembly']) if r['start'] else '')
                multi = defaultdict(lambda: defaultdict(list))

                def add(col, gid, value):
                    if value and value not in multi[col][gid]:
                        multi[col][gid].append(value)

                if wanted & set(GO_ASPECTS):
                    aspect_col = {v[0]: k for k, v in GO_ASPECTS.items()}
                    for r in con.execute("SELECT gene_id, term_id, aspect FROM go WHERE qualifier NOT LIKE 'NOT%%' "
                                         'AND gene_id IN (%s)' % q, chunk):
                        add(aspect_col[r['aspect']], r['gene_id'], self.term_name(r['term_id']))
                if 'phenotype' in wanted:
                    for r in con.execute('SELECT gene_id, term_id, statement FROM phenotype WHERE gene_id IN (%s)'
                                         % q, chunk):
                        add('phenotype', r['gene_id'], r['statement'] or self.term_name(r['term_id']))
                if 'disease' in wanted:
                    for r in con.execute('SELECT gene_id, term_id, association FROM disease WHERE gene_id IN (%s)'
                                         % q, chunk):
                        # the association type, as in SimpleMine: implicated, biomarker, ... via orthology
                        assoc = r['association'].replace('is_', '').replace('_in', '').replace('_', ' ')
                        add('disease', r['gene_id'], '%s (%s)' % (self.term_name(r['term_id']), assoc))
                wanted_props = wanted & set(self.props)
                if wanted_props:
                    for gid, prop, value in con.execute('SELECT gene_id, prop, value FROM gene_props WHERE gene_id '
                                                        'IN (%s)' % q, chunk):
                        if prop in wanted_props:
                            add(prop, gid, value)
                if wanted & {'expression_location', 'expression_stage'}:
                    for r in con.execute('SELECT gene_id, location, stage FROM expression WHERE gene_id IN (%s)'
                                         % q, chunk):
                        add('expression_location', r['gene_id'], r['location'])
                        add('expression_stage', r['gene_id'], r['stage'])
                if 'alleles' in wanted:
                    for r in con.execute('SELECT gene_id, symbol FROM alleles WHERE gene_id IN (%s)' % q, chunk):
                        add('alleles', r['gene_id'], r['symbol'])
                if wanted & {'genetic', 'physical', 'molecular'}:
                    for a, b, kind in con.execute(
                            'SELECT gene_a, gene_b, kind FROM interactions WHERE gene_a IN (%s) UNION '
                            'SELECT gene_b, gene_a, kind FROM interactions WHERE gene_b IN (%s)' % (q, q),
                            chunk + chunk):
                        add(kind, a, name(b))
                if any(c.startswith('ortholog:') for c in wanted):
                    for r in con.execute('SELECT gene_id, ortholog_id, symbol, species FROM orthologs WHERE gene_id '
                                         'IN (%s) '
                                         'ORDER BY matched DESC' % q, chunk):
                        add('ortholog:' + r['species'], r['gene_id'], name(r['ortholog_id'], r['symbol']))
                if wanted & {'regulators', 'targets'}:
                    for reg, tgt in con.execute(
                            'SELECT DISTINCT regulator, target FROM regulation WHERE target IN (%s) UNION '
                            'SELECT DISTINCT regulator, target FROM regulation WHERE regulator IN (%s)' % (q, q),
                            chunk + chunk):
                        if tgt in rows:
                            add('regulators', tgt, name(reg))
                        if reg in rows:
                            add('targets', reg, name(tgt))
                for kind in self.set_kinds:
                    if 'set:' + kind in wanted:
                        for gid, t in con.execute('SELECT gene_id, term_id FROM gene_sets WHERE kind = ? AND '
                                                  'gene_id IN (%s)' % q, [kind] + chunk):
                            add('set:' + kind, gid, self.term_name(t))
                if 'ptm' in wanted:
                    for r in con.execute('SELECT gene_id, residue, position, modification FROM ptm WHERE gene_id '
                                         'IN (%s)' % q, chunk):
                        add('ptm', r['gene_id'], '%s%s %s' % (r['residue'], r['position'], r['modification']))
                if 'complementation' in wanted:
                    for r in con.execute('SELECT gene_id, human_gene, direction FROM complementation WHERE gene_id '
                                         'IN (%s)' % q, chunk):
                        add('complementation', r['gene_id'], '%s (%s)' % (r['human_gene'], r['direction']))
                if 'paralogs' in wanted:
                    for a, b in con.execute('SELECT gene_id, paralog_id FROM paralogs WHERE gene_id IN (%s) UNION '
                                            'SELECT paralog_id, gene_id FROM paralogs WHERE paralog_id IN (%s)'
                                            % (q, q), chunk + chunk):
                        if a in rows:
                            add('paralogs', a, name(b))
                if 'coexpressed' in wanted:
                    for a, b in con.execute('SELECT gene_id, partner_id FROM coexpression WHERE gene_id IN (%s) AND '
                                            'rank <= 10 ORDER BY rank' % q, chunk):
                        add('coexpressed', a, name(b))
                if 'literature' in wanted:
                    for gid, n in con.execute('SELECT gene_id, count(DISTINCT reference) FROM literature WHERE '
                                              'gene_id IN (%s) GROUP BY gene_id' % q, chunk):
                        add('literature', gid, str(n))
                for col, by_gene in multi.items():
                    for gid, values in by_gene.items():
                        rows[gid][col] = ' | '.join(values)
        return [{c: rows[g].get(c, '') for c in columns} for g in ids]

    def term_name(self, tid):
        t = self.terms.get(tid)
        return t[0] if t else self.qualified_names.get(tid, tid)

    def term_url(self, tid, name=None):
        """A page for the term: its gene's page for a regulator, else by ID prefix (TERM_LINKS, the MOD's own pages
        and [links] in mod.toml first, then the Ontology Lookup Service for OBO IDs); None if there is none."""
        if tid in self.genes:
            return self.gene_url(tid)
        tid = tid.split('|')[0]                        # a qualified phenotype links to its observable
        prefix, _, local = tid.partition(':')
        if not local:                                  # IPR000719, CPX-1676
            m = re.match(r'[A-Za-z]+', tid)
            prefix, local = (m.group(0) if m else ''), tid
        links = {**TERM_LINKS, **MOD_TERM_LINKS.get(self.key, {}), **self.cfg.get('links', {})}
        template = links.get(prefix)
        if not template and re.match(r'[A-Za-z]+:\d+$', tid) and prefix not in ('chemical', 'GO-slim'):
            template = OLS.replace('{ontology}', prefix.lower())
        if not template:
            return None
        return template.format(id=tid, local=local, name=urllib.parse.quote_plus(name or self.term_name(tid)))

    # ----- annotation downloads (one row per annotation)

    ANNOTATIONS = {
        'go': ('GO annotations', ['Gene ID', 'Symbol', 'Aspect', 'Qualifier', 'GO ID', 'GO term', 'Evidence',
                                  'With/from', 'Reference', 'Source'],
               "SELECT gene_id, aspect, qualifier, term_id, evidence, with_from, reference, source FROM go"),
        'phenotype': ('Phenotypes', ['Gene ID', 'Symbol', 'Phenotype', 'Term ID', 'Term', 'Reference'],
                      'SELECT gene_id, statement, term_id, reference FROM phenotype'),
        'disease': ('Disease', ['Gene ID', 'Symbol', 'Association', 'DO ID', 'Disease', 'Evidence', 'Ortholog',
                                'Reference'],
                    'SELECT gene_id, association, term_id, evidence, ortholog, reference FROM disease'),
        'expression': ('Expression', ['Gene ID', 'Symbol', 'Location', 'Stage', 'Assay', 'Term ID', 'Reference'],
                       'SELECT gene_id, location, stage, assay, term_id, reference FROM expression'),
        'interaction': ('Interactions', ['Gene ID', 'Symbol', 'Partner ID', 'Partner symbol', 'Type',
                                         'Detection method', 'Interaction type', 'Reference', 'Source',
                                         'Interaction ID'], None),
        'ortholog': ('Orthologs', ['Gene ID', 'Symbol', 'Ortholog ID', 'Ortholog symbol', 'Species',
                                   'Methods matched', 'Methods', 'Best', 'Best reverse'],
                     'SELECT gene_id, ortholog_id, symbol, species, matched, out_of, best, best_rev FROM orthologs'),
        'allele': ('Alleles and variants', ['Gene ID', 'Symbol', 'Allele ID', 'Allele', 'Variant type',
                                            'Consequence'],
                   'SELECT gene_id, allele_id, symbol, variant_type, consequence FROM alleles'),
    }

    def annotation_types(self):
        return [{'key': k, 'label': v[0], 'columns': v[1]} for k, v in self.ANNOTATIONS.items()]

    def annotations(self, kind, ids):
        label, header, sql = self.ANNOTATIONS[kind]
        out = []
        with self.db() as con:
            for chunk in _chunks(ids, 900):
                q = ','.join('?' * len(chunk))
                if kind == 'interaction':
                    cur = con.execute(
                        'SELECT gene_a, gene_b, kind, method, type, reference, source, interaction_id '
                        'FROM interactions WHERE gene_a IN (%s) UNION ALL '
                        'SELECT gene_b, gene_a, kind, method, type, reference, source, interaction_id '
                        'FROM interactions WHERE gene_b IN (%s) AND gene_a <> gene_b' % (q, q),
                        chunk + chunk)
                    for r in cur:
                        out.append([r[0], self.genes[r[0]]['symbol'], r[1], self.genes[r[1]]['symbol']] + list(r[2:]))
                    continue
                if kind == 'regulation':
                    cols = 'assay, regulator_type, regulation_of, direction, happens_during, strain, reference'
                    cur = con.execute(
                        "SELECT regulator, 'regulator', target, %s FROM regulation WHERE regulator IN (%s) UNION ALL "
                        "SELECT target, 'target', regulator, %s FROM regulation WHERE target IN (%s)"
                        % (cols, q, cols, q), chunk + chunk)
                    for r in cur:
                        out.append([r[0], self.genes[r[0]]['symbol'], r[1], r[2], self.genes[r[2]]['symbol']] +
                                   list(r[3:]))
                    continue
                if kind in self.set_kinds:
                    for gid, t in con.execute('SELECT gene_id, term_id FROM gene_sets WHERE kind = ? AND gene_id IN '
                                              '(%s)' % q, [kind] + chunk):
                        out.append([gid, self.genes[gid]['symbol'], t, self.term_name(t)])
                    continue
                if kind == 'paralogs':
                    cols = 'rank, identity, similarity, methods'
                    for r in con.execute('SELECT gene_id, paralog_id, %s FROM paralogs WHERE gene_id IN (%s) UNION ALL '
                                         'SELECT paralog_id, gene_id, %s FROM paralogs WHERE paralog_id IN (%s)'
                                         % (cols, q, cols, q),
                                         chunk + chunk):
                        out.append([r[0], self.genes[r[0]]['symbol'], r[1], self.genes[r[1]]['symbol']] + list(r[2:]))
                    continue
                if kind == 'coexpression':
                    for r in con.execute('SELECT gene_id, rank, partner_id, score FROM coexpression WHERE gene_id IN '
                                         '(%s) ORDER BY gene_id, rank' % q, chunk):
                        out.append([r[0], self.genes[r[0]]['symbol'], r[1], r[2], self.genes[r[2]]['symbol'], r[3]])
                    continue
                if kind == 'protein_properties':
                    for gid, props in con.execute('SELECT gene_id, properties FROM protein_properties WHERE gene_id '
                                                  'IN (%s)' % q, chunk):
                        props = json.loads(props)
                        out.append([gid, self.genes[gid]['symbol']] + [props.get(c, '') for c in self.protein_columns])
                    continue
                for r in con.execute(sql + ' WHERE gene_id IN (%s)' % q, chunk):
                    r = list(r)
                    gid = r[0]
                    if kind == 'go':
                        r = r[:3] + [r[3], self.term_name(r[3])] + r[4:]
                    elif kind == 'phenotype':
                        r = r[:3] + [self.term_name(r[2])] + r[3:]
                    elif kind == 'disease':
                        r = r[:3] + [self.term_name(r[2])] + r[3:]
                    elif kind == 'ortholog':
                        r = r[:6] + ['yes' if r[6] else 'no', 'yes' if r[7] else 'no']
                    out.append([gid, self.genes[gid]['symbol']] + r[1:])
        return label, header, out

    # ----- enrichment

    @property
    def sequences(self):
        """Gene and region sequences (sequences.Sequences), read on first use."""
        if not self.chromosomes:
            raise ValueError('this species has no genome sequence here')
        return sequences.for_instance(self)

    @property
    def go_tools(self):
        """GO Term Finder (goterms.GoTools), set up on first use and kept while the species is among the last used."""
        return goterms.tools_for(self)

    def enrich(self, ids, category, fdr_cutoff=0.05, min_count=2, max_results=100, background=None, tea=False):
        """Hypergeometric test of each term with at least min_count list genes against the genes with any
        annotation of this kind (or the given background), Benjamini-Hochberg FDR; terms whose list genes equal
        a higher-ranked term's are folded into its 'also'. The corrections count every term with genes in the
        background, not only the ones with min_count list genes: choosing the tests by the list's own overlaps
        would make a small list's few shared terms look significant. With tea, only the terms the WormBase
        Enrichment Suite's filters keep are tested (and counted), for the categories they apply to."""
        sets = self.sets[category]
        bg = sets.background if background is None else sets.background & set(background)
        ids = list(dict.fromkeys(ids))      # a gene listed twice (Keep duplicate genes) counts once
        listed = [g for g in ids if g in bg]
        M, N = len(bg), len(listed)
        keep = sets.tea if tea else None
        result = {'category': category, 'label': self.categories[category], 'list_size': len(ids), 'annotated': N,
                  'background': M, 'terms': [], 'tested': 0, 'tea': keep is not None}
        if N == 0:
            return result
        hits = defaultdict(list)
        for g in listed:
            for t in sets.gene_terms[g]:
                hits[t].append(g)
        tested = []
        for t, genes in hits.items():
            if keep is not None and t not in keep:
                continue
            K = len(sets.term_genes[t] & bg) if background is not None else len(sets.term_genes[t])
            if len(genes) < min_count or K >= M:
                continue
            tested.append((hypergeom_sf(len(genes), M, K, N), t, genes, K))
        if background is None:
            n = sets.tea_testable if keep is not None else sets.testable
        else:
            n = sum(0 < len(gs & bg) < M for t, gs in sets.term_genes.items() if keep is None or t in keep)
        tested.sort(key=lambda x: (x[0], -len(x[2]), x[1]))
        fdrs, prev = [0.0] * len(tested), 1.0
        for i in range(len(tested) - 1, -1, -1):
            prev = min(prev, tested[i][0] * n / (i + 1))
            fdrs[i] = prev
        out, by_genes = [], {}
        for (p, t, genes, K), fdr in zip(tested, fdrs):
            if fdr > fdr_cutoff:
                break
            key = frozenset(genes)
            if key in by_genes:
                by_genes[key]['also'].append({'id': t, 'name': self.term_name(t)})
                continue
            if len(out) >= max_results:
                continue
            row = {'id': t, 'name': self.term_name(t), 'count': len(genes), 'list_annotated': N,
                   'term_genes': K, 'background': M, 'fold': round(len(genes) / N / (K / M), 2),
                   'p': p, 'p_bonferroni': min(1.0, p * n), 'fdr': fdr,
                   'genes': sorted(genes, key=lambda g: self.genes[g]['symbol'].upper()), 'also': [],
                   'url': self.term_url(t)}
            by_genes[key] = row
            out.append(row)
        result.update(terms=out, tested=n)
        return result

    # ----- network

    def _extra_edges(self, con, kinds, members):
        """{(a, b, kind): edge} among the list genes for co-expression (one gene among the other's top
        COEXPRESSION_TOP in SPELL), co-cited papers (papers about at most PAPER_MAX_GENES genes) and paralogs."""
        edges = {}
        ids = sorted(members)
        q = ','.join('?' * len(ids))
        if 'coexpression' in kinds and 'coexpression' in self.tables and ids:
            for a, b, rank, score in con.execute(
                    'SELECT gene_id, partner_id, rank, score FROM coexpression WHERE gene_id IN (%s) AND partner_id '
                    'IN (%s) AND rank <= ?' % (q, q), ids + ids + [COEXPRESSION_TOP]):
                key = (min(a, b), max(a, b), 'coexpression')
                best = edges.get(key)
                if not best or rank < best['rank']:
                    edges[key] = _pairs_edge(key[0], key[1], 'coexpression', 1, rank=rank, score=score,
                                             terms=['rank %d in %s\'s SPELL results' % (rank,
                                                                                    self.genes[a]['symbol'])])
        if 'shared_paper' in kinds and 'literature' in self.tables and ids:
            papers = defaultdict(set)
            for ref, g in con.execute('SELECT reference, gene_id FROM literature WHERE gene_id IN (%s)' % q, ids):
                papers[ref].add(g)
            shared = {ref: gs for ref, gs in papers.items() if len(gs) > 1}
            if shared:
                refs = list(shared)
                sizes = dict(con.execute('SELECT reference, count(DISTINCT gene_id) FROM literature WHERE reference '
                                         'IN (%s) GROUP BY reference' % ','.join('?' * len(refs)), refs))
                pairs = defaultdict(list)
                for ref, gs in shared.items():
                    if sizes.get(ref, 0) <= PAPER_MAX_GENES:
                        gs = sorted(gs)
                        for i, a in enumerate(gs):
                            for b in gs[i + 1:]:
                                pairs[(a, b)].append(ref)
                for (a, b), refs_ in pairs.items():
                    edges[(a, b, 'shared_paper')] = _pairs_edge(a, b, 'shared_paper', len(refs_), terms=refs_[:5])
        if 'paralog' in kinds and 'paralogs' in self.tables and ids:
            for a, b, ident in con.execute('SELECT gene_id, paralog_id, identity FROM paralogs WHERE gene_id IN (%s) '
                                           'AND paralog_id IN (%s)' % (q, q), ids + ids):
                key = (min(a, b), max(a, b), 'paralog')
                edges[key] = _pairs_edge(key[0], key[1], 'paralog', 1, terms=['%s%% identity' % ident])
        return edges

    def interactions(self, ids, kinds=INTERACTION_KINDS):
        """The list genes' interactions, as SGD's Interactions pages list a gene's: one row per list gene, partner
        and kind (physical, genetic, molecular) with its interaction types and assays, records and references;
        and for each list gene its partners by kind and how many partners are both physical and genetic."""
        kinds = [k for k in kinds if k in INTERACTION_KINDS]
        members = set(ids)
        rows = {}
        if kinds and members:
            q, k = ','.join('?' * len(members)), ','.join('?' * len(kinds))
            with self.db() as con:
                found = con.execute(
                    'SELECT gene_a, gene_b, kind, method, type, reference FROM interactions WHERE kind IN (%s) AND '
                    '(gene_a IN (%s) OR gene_b IN (%s))' % (k, q, q), kinds + list(members) * 2).fetchall()
            for a, b, kind, method, typ, ref in found:
                for gene, partner in ((a, b), (b, a)) if a != b else ((a, b),):
                    if gene not in members or partner not in self.genes:
                        continue
                    r = rows.get((gene, partner, kind))
                    if r is None:
                        r = rows[(gene, partner, kind)] = {'gene': gene, 'partner': partner, 'kind': kind,
                                                           'types': set(), 'methods': set(), 'records': 0,
                                                           'references': set()}
                    r['records'] += 1
                    if typ:
                        r['types'].add(INTERACTION_TYPE_TAIL.sub('', typ))
                    if method:
                        r['methods'].add(method)
                    if ref:
                        r['references'].add(ref)
        by_gene = defaultdict(lambda: defaultdict(set))
        out = []
        for r in rows.values():
            by_gene[r['gene']][r['kind']].add(r['partner'])
            out.append(dict(r, types=sorted(r['types']), methods=sorted(r['methods']),
                            references=sorted(r['references'])))
        out.sort(key=lambda r: (self.genes[r['gene']]['symbol'].upper(), -len(r['references']), -r['records'],
                                self.genes[r['partner']]['symbol'].upper(), r['kind']))
        summary = []
        for g in ids:
            parts = by_gene.get(g, {})
            summary.append({'gene': g, **{k: len(parts.get(k, ())) for k in kinds},
                            'both': len(parts.get('physical', set()) & parts.get('genetic', set())),
                            'partners': len(set().union(*parts.values())) if parts else 0})
        return {'kinds': kinds, 'genes': summary, 'rows': out}

    def network(self, ids, kinds=('physical', 'genetic'), min_evidence=1, neighbors=0, max_edges=3000,
                term_nodes=False, max_terms=DEFAULT_MAX_TERMS):
        """Nodes are the list genes (plus up to `neighbors` outside genes that connect the most list genes);
        edges join two genes by interaction (one edge per pair and kind, with the number of records and
        references), by regulation (regulator to target) or by shared specific terms (self.shared)."""
        members = set(ids)
        edges = {}
        inter = [k for k in kinds if k in ('physical', 'genetic', 'molecular')]
        regulation = 'regulation' in kinds and 'regulation' in self.tables
        extra = []
        with self.db() as con:
            if inter or regulation:
                kq = ','.join('?' * len(inter))
                pairs = defaultdict(lambda: {'n': 0, 'refs': set(), 'methods': set()})

                def add(key, method, ref):
                    e = pairs[key]
                    e['n'] += 1
                    if ref:
                        e['refs'].add(ref)
                    if method:
                        e['methods'].add(method)

                for chunk in _chunks(list(members), 400):
                    q = ','.join('?' * len(chunk))
                    if inter:
                        for a, b, kind, method, ref in con.execute(
                                'SELECT gene_a, gene_b, kind, method, reference FROM interactions WHERE kind IN (%s) '
                                'AND (gene_a IN (%s) OR gene_b IN (%s))' % (kq, q, q), inter + chunk + chunk):
                            if a != b:
                                add((min(a, b), max(a, b), kind), method, ref)
                    if regulation:           # directed: the key keeps regulator first
                        for a, b, method, ref in con.execute(
                                'SELECT regulator, target, assay, reference FROM regulation WHERE regulator IN (%s) '
                                'OR target IN (%s)' % (q, q), chunk + chunk):
                            if a != b:
                                add((a, b, 'regulation'), method, ref)
                if neighbors:
                    # outside genes that connect two or more list genes (a one-gene list: its partners), those
                    # connecting the most first, then those with the most references
                    links, refs = defaultdict(set), defaultdict(int)
                    for (a, b, kind), e in pairs.items():
                        if len(e['refs']) >= min_evidence:
                            if a in members and b not in members:
                                links[b].add(a)
                                refs[b] += len(e['refs'])
                            elif b in members and a not in members:
                                links[a].add(b)
                                refs[a] += len(e['refs'])
                    need = min(2, len(members))
                    ranked = sorted((g for g in links if len(links[g]) >= need),
                                    key=lambda g: (-len(links[g]), -refs[g], g))
                    extra = ranked[:neighbors]
                shown = members | set(extra)
                for (a, b, kind), e in pairs.items():
                    if a in shown and b in shown and (a in members or b in members) and \
                            max(1, len(e['refs'])) >= min_evidence:
                        edges[(a, b, kind)] = {'source': a, 'target': b, 'kind': kind, 'records': e['n'],
                                               'references': len(e['refs']), 'methods': sorted(e['methods'])[:8],
                                               'directed': kind == 'regulation'}
        with self.db() as con:
            edges.update(self._extra_edges(con, kinds, members))
        term_nodes_out = []
        for kind in kinds:
            if kind not in self.shared:
                continue
            set_key, max_genes, min_shared = self.shared[kind]
            sets = self.sets[set_key]
            specific = defaultdict(set)
            for g in members:
                for t in sets.gene_terms.get(g, ()):
                    if len(sets.term_genes[t]) <= max_genes:
                        specific[t].add(g)
            if term_nodes:
                # the terms with the most list genes become nodes, linked to their genes
                top = sorted((t for t, gs in specific.items() if len(gs) > 1),
                             key=lambda t: (-len(specific[t]), len(sets.term_genes[t]), t))[:max_terms]
                for t in top:
                    tid = 'term:%s:%s' % (kind, t)
                    term_nodes_out.append({'id': tid, 'symbol': self.term_name(t), 'term': True, 'kind': kind,
                                           'url': self.term_url(t), 'genes': len(sets.term_genes[t])})
                    for g in sorted(specific[t]):
                        edges[(g, tid, kind)] = _pairs_edge(g, tid, kind, 1, terms=[self.term_name(t)])
                continue
            shared = defaultdict(list)
            for t, gs in specific.items():
                gs = sorted(gs)
                for i, a in enumerate(gs):
                    for b in gs[i + 1:]:
                        shared[(a, b)].append(t)
            for (a, b), ts in shared.items():
                if len(ts) >= min_shared:
                    edges[(a, b, kind)] = {'source': a, 'target': b, 'kind': kind, 'records': len(ts),
                                           'references': 0,
                                           'terms': [self.term_name(t) for t in sorted(ts, key=lambda t: len(
                                               sets.term_genes[t]))[:5]]}
        edge_list = sorted(edges.values(), key=lambda e: (-e['references'], -e['records']))
        cut = len(edge_list) > max_edges
        edge_list = edge_list[:max_edges]
        nodes = [{**self.brief(g), 'in_list': g in members} for g in list(ids) + extra] + term_nodes_out
        return {'nodes': nodes, 'edges': edge_list, 'edges_cut': cut}


def _pairs_edge(a, b, kind, records, **more):
    return {'source': a, 'target': b, 'kind': kind, 'records': records, 'references': 0, **more}


class _Closing:
    def __init__(self, con):
        self.con = con

    def __enter__(self):
        return self.con

    def __exit__(self, *exc):
        self.con.close()


def _chunks(items, n):
    items = list(items)
    for i in range(0, len(items), n):
        yield items[i:i + n]
