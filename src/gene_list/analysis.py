"""Queries over one build: resolve identifiers, per-gene tables, annotation downloads, enrichment and networks."""
import json
import math
import os
import re
import sqlite3
import threading
from collections import defaultdict

MAX_LIST = 5000             # genes analysed at once (the gene table takes the whole genome)
SPLIT = re.compile(r'[\s,;]+')
# Best kind of match first; a name that matches several genes at its best kind is ambiguous
NAME_RANK = {'id': 0, 'symbol': 1, 'systematic': 2, 'secondary': 3, 'ncbi': 4, 'uniprot': 4, 'ensembl': 4,
             'refseq': 4, 'synonym': 5, 'homeolog': 6, 'panther': 7}
# A PANTHER family ID stands for every gene in the family (as in SimpleMine), and an X. laevis name without its
# .L/.S suffix for both homeologs; neither is an ambiguous name
FAMILY_KINDS = {'panther', 'homeolog'}
GO_ASPECTS = {'go_process': ('P', 'GO biological process'), 'go_function': ('F', 'GO molecular function'),
              'go_component': ('C', 'GO cellular component')}
CATEGORIES = {**{k: v[1] for k, v in GO_ASPECTS.items()}, 'phenotype': 'Phenotype', 'disease': 'Human disease'}
# Gene sets from a MOD's extra files (gene_sets table): enrichment label, term input label, shared-term network
SET_KINDS = {
    'regulator': ('Transcriptional regulators', 'Regulator targets', None),
    'complex': ('Macromolecular complexes', 'Complex', ('shared_complex', 'Same complex', 200, 1)),
    'pathway': ('Pathways', 'Pathway', ('shared_pathway', 'Same pathway', 100, 1)),
    'domain': ('Protein domains (InterPro)', 'Protein domain', ('shared_domain', 'Shared protein domains', 50, 1)),
}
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
MIN_DEFAULT_INTERACTIONS = 10_000    # interactions of a kind for the network to draw that kind by default
# map_position: WormBase's interpolated genetic map position, which the GFF has only for genes not mapped directly
PROP_LABELS = {'sequence_name': 'Sequence name', 'map_position': 'Interpolated map position', 'wormpep': 'WormPep ID'}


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
            parents, self.children = defaultdict(list), defaultdict(list)
            for t, p in con.execute('SELECT term_id, parent_id FROM term_parents'):
                parents[t].append(p)
                self.children[p].append(t)
            anc = ancestors(parents)
            go = {a: defaultdict(set) for a in 'PFC'}
            for g, t, aspect in con.execute("SELECT gene_id, term_id, aspect FROM go WHERE qualifier NOT LIKE 'NOT%'"):
                if t in self.terms:
                    go[aspect][g].add(t)
            pheno, disease = defaultdict(set), defaultdict(set)
            for g, t in con.execute('SELECT gene_id, term_id FROM phenotype'):
                if t in self.terms:
                    pheno[g].add(t)
            for g, t in con.execute('SELECT gene_id, term_id FROM disease'):
                if t in self.terms:
                    disease[g].add(t)
            self.ortholog_species = [r[0] for r in con.execute(
                'SELECT species FROM orthologs GROUP BY species ORDER BY count(*) DESC')]
        self.sets = {k: TermSets(go[a], anc) for k, (a, _) in GO_ASPECTS.items()}
        self.sets['phenotype'] = TermSets(pheno, anc)
        self.sets['disease'] = TermSets(disease, anc)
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
            self.tables = {t for t in ('regulation', 'ptm', 'literature', 'complementation', 'protein_properties')
                           if t in present and con.execute('SELECT 1 FROM %s LIMIT 1' % t).fetchone()}
            self.protein_columns = json.loads(self.info.get('protein_property_columns') or '[]')
            self.props = [r[0] for r in con.execute('SELECT DISTINCT prop FROM gene_props')] \
                if 'gene_props' in present else []
            self.has_refseq = bool(con.execute("SELECT 1 FROM genes WHERE refseq <> '' LIMIT 1").fetchone())
        self.set_kinds = [k for k in SET_KINDS if members.get(k)]
        for kind in self.set_kinds:
            self.sets[kind] = TermSets(members[kind], {})
        self.categories = {**CATEGORIES, **{k: SET_KINDS[k][0] for k in self.set_kinds}}
        self.term_kinds = {**TERM_KINDS, **{k: SET_KINDS[k][1] for k in self.set_kinds}}
        self.shared = dict(SHARED)
        for k in self.set_kinds:
            if SET_KINDS[k][2]:
                key, _, max_genes, min_shared = SET_KINDS[k][2]
                self.shared[key] = (k, max_genes, min_shared)
        labels = {'physical': 'Protein-protein interactions', 'genetic': 'Genetic interactions',
                  'molecular': 'Other molecular interactions', 'shared_go': 'Shared GO terms',
                  'shared_phenotype': 'Shared phenotypes', 'shared_disease': 'Shared diseases'}
        if 'regulation' in self.tables:
            labels['regulation'] = 'Regulation (regulator to target)'
        labels.update({SET_KINDS[k][2][0]: SET_KINDS[k][2][1] for k in self.set_kinds if SET_KINDS[k][2]})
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
            if k != 'regulator':
                self.ANNOTATIONS[k] = (SET_KINDS[k][0], ['Gene ID', 'Symbol', 'Term ID', 'Term'], None)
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

    # ----- starting a list from a term

    def search_terms(self, kind, query):
        """Terms of this kind with annotated genes whose ID or name matches the query: exact ID or name first,
        then names starting with it, then names containing every word; at most MAX_TERM_HITS."""
        sets = self.sets[kind]
        q = (query or '').strip().lower()
        if not q:
            return []
        words = q.split()
        hits = []
        for t, genes in sets.term_genes.items():
            name, _, namespace = self.terms.get(t, (t, '', ''))
            low = name.lower()
            if t.lower() == q or low == q:
                rank = 0
            elif low.startswith(q):
                rank = 1
            elif all(w in low for w in words):
                rank = 2
            else:
                continue
            hits.append((rank, len(name), name, t, namespace, len(genes)))
        hits.sort()
        return [{'id': t, 'name': name, 'namespace': ns.replace('_', ' '), 'genes': n}
                for _, _, name, t, ns, n in hits[:MAX_TERM_HITS]]

    def descendants(self, term):
        out, todo = {term}, [term]
        while todo:
            for c in self.children.get(todo.pop(), ()):
                if c not in out:
                    out.add(c)
                    todo.append(c)
        return out

    def term_genes(self, kind, term, descendants=True, evidence=None, orthology=True):
        """Genes annotated to a term (and, with descendants, to its more specific terms). For GO, evidence limits
        the annotations to some GO_EVIDENCE groups; for disease, orthology=False leaves out associations inferred
        via orthology. NOT annotations never count."""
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
                    genes.update(r[0] for r in con.execute(
                        'SELECT gene_id FROM phenotype WHERE term_id IN (%s)' % q, chunk))
                elif kind == 'disease':
                    for gid, assoc in con.execute('SELECT gene_id, association FROM disease WHERE term_id IN (%s)'
                                                  % q, chunk):
                        if orthology or 'orthology' not in assoc:
                            genes.add(gid)
                else:
                    raise ValueError('unknown kind %s' % kind)
        ordered = sorted(genes, key=lambda g: self.genes[g]['symbol'].upper())
        return {'term': {'id': term, 'name': self.term_name(term)}, 'kind': kind, 'descendants': descendants,
                'genes': [self.brief(g) for g in ordered]}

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
        cols += [('set:' + k, SET_KINDS[k][0], 'Biology') for k in ('complex', 'pathway', 'domain')
                 if k in self.set_kinds]
        if 'ptm' in self.tables:
            cols.append(('ptm', 'Post-translational modifications', 'Biology'))
        if 'complementation' in self.tables:
            cols.append(('complementation', 'Functional complementation (human)', 'Biology'))
        if 'literature' in self.tables:
            cols.append(('literature', 'Papers', 'Biology'))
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
        return t[0] if t else tid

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

    def enrich(self, ids, category, fdr_cutoff=0.05, min_count=2, max_results=100, background=None):
        """Hypergeometric test of each term with at least min_count list genes against the genes with any
        annotation of this kind (or the given background), Benjamini-Hochberg FDR; terms whose list genes equal
        a higher-ranked term's are folded into its 'also'."""
        sets = self.sets[category]
        bg = sets.background if background is None else sets.background & set(background)
        listed = [g for g in ids if g in bg]
        M, N = len(bg), len(listed)
        result = {'category': category, 'label': self.categories[category], 'list_size': len(ids), 'annotated': N,
                  'background': M, 'terms': [], 'tested': 0}
        if N == 0:
            return result
        hits = defaultdict(list)
        for g in listed:
            for t in sets.gene_terms[g]:
                hits[t].append(g)
        tested = []
        for t, genes in hits.items():
            K = len(sets.term_genes[t] & bg) if background is not None else len(sets.term_genes[t])
            if len(genes) < min_count or K >= M:
                continue
            tested.append((hypergeom_sf(len(genes), M, K, N), t, genes, K))
        n = len(tested)
        tested.sort(key=lambda x: (x[0], -len(x[2]), x[1]))
        fdrs, prev = [0.0] * n, 1.0
        for i in range(n - 1, -1, -1):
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
                   'genes': sorted(genes, key=lambda g: self.genes[g]['symbol'].upper()), 'also': []}
            by_genes[key] = row
            out.append(row)
        result.update(terms=out, tested=n)
        return result

    # ----- network

    def network(self, ids, kinds=('physical', 'genetic'), min_evidence=1, neighbors=0, max_edges=3000):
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
                    links = defaultdict(set)
                    for (a, b, kind), e in pairs.items():
                        if len(e['refs']) >= min_evidence:
                            if a in members and b not in members:
                                links[b].add(a)
                            elif b in members and a not in members:
                                links[a].add(b)
                    ranked = sorted((g for g in links if len(links[g]) >= 2), key=lambda g: (-len(links[g]), g))
                    extra = ranked[:neighbors]
                shown = members | set(extra)
                for (a, b, kind), e in pairs.items():
                    if a in shown and b in shown and (a in members or b in members) and \
                            max(1, len(e['refs'])) >= min_evidence:
                        edges[(a, b, kind)] = {'source': a, 'target': b, 'kind': kind, 'records': e['n'],
                                               'references': len(e['refs']), 'methods': sorted(e['methods'])[:8],
                                               'directed': kind == 'regulation'}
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
        nodes = [{**self.brief(g), 'in_list': g in members} for g in list(ids) + extra]
        return {'nodes': nodes, 'edges': edge_list, 'edges_cut': cut}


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
