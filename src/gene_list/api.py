"""Web app: one page and API per MOD, under /<mod>/ (for example /sgd/ and /wb/)."""
import json
import os
import urllib.error
import urllib.parse
import urllib.request

from fastapi import FastAPI, HTTPException, Query
from fastapi.responses import FileResponse, HTMLResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

from . import config
from .analysis import GO_EVIDENCE, MAX_LIST, Instance

STATIC_DIR = os.path.join(os.path.dirname(__file__), 'static')
SPELL_TIMEOUT = 90
SPELL_MAX_GENES = 200       # SPELL's limit for one search, gene lookup or expression request
HEATMAP_MAX_GENES = 1000    # list genes the heatmap shows
URL_GENES = 100             # genes per SPELL GET request: the Alliance CloudFront refuses URLs over ~2,000 characters


class ResolveRequest(BaseModel):
    text: str = Field(..., max_length=2_000_000)
    keep_duplicates: bool = False


class GenesRequest(BaseModel):
    genes: list[str] = Field(default_factory=list, max_length=100_000)


class InputRow(BaseModel):
    input: str = Field(..., max_length=200)
    gene_id: str | None = None
    status: str = Field('matched', max_length=50)


class TableRequest(GenesRequest):
    all_genes: bool = False
    columns: list[str] = Field(default_factory=list, max_length=200)
    format: str = 'json'
    rows: list[InputRow] | None = Field(None, max_length=100_000,
                                        description="one table row per input (from resolve's rows), with the input")
    with_ids: bool = False


class EnrichmentRequest(GenesRequest):
    categories: list[str] | None = Field(None, max_length=20, description='default: every category')
    fdr: float = Field(0.05, gt=0, le=1)
    min_count: int = Field(2, ge=1, le=50)


class ValuesRequest(BaseModel):
    spell_ids: list[int] = Field(..., max_length=HEATMAP_MAX_GENES)


class AnnotationRequest(GenesRequest):
    type: str


class NetworkRequest(GenesRequest):
    kinds: list[str] = Field(default_factory=lambda: ['physical', 'genetic'], max_length=10)
    min_evidence: int = Field(1, ge=1, le=50)
    neighbors: int = Field(0, ge=0, le=100)


def tsv(name, header, rows):
    clean = (lambda v: '' if v is None else str(v).replace('\t', ' ').replace('\n', ' '))
    body = '\n'.join('\t'.join(clean(c) for c in r) for r in [header] + rows) + '\n'
    return Response(body, media_type='text/tab-separated-values',
                    headers={'Content-Disposition': 'attachment; filename="%s"' % name})


def spell_call(base, path, body=None):
    req = urllib.request.Request(base.rstrip('/') + path, data=json.dumps(body).encode() if body else None,
                                 headers={'Content-Type': 'application/json'})
    try:
        with urllib.request.urlopen(req, timeout=SPELL_TIMEOUT) as resp:
            return json.load(resp)
    except urllib.error.HTTPError as e:
        detail = e.read().decode('utf-8', 'replace')[:500]
        raise HTTPException(502 if e.code >= 500 else e.code, 'SPELL: %s' % detail)
    except (urllib.error.URLError, TimeoutError) as e:
        raise HTTPException(502, 'SPELL could not be reached: %s' % e)


def mod_routes(app, inst):
    p = '/%s' % inst.key
    mod = inst.cfg['mod']

    def genes_of(req, limit=MAX_LIST):
        try:
            return inst.check(req.genes, limit)
        except ValueError as e:
            raise HTTPException(422, str(e))

    @app.get(p + '/api/config')
    def get_config():
        return {'key': inst.key, 'name': mod['name'], 'title': mod['title'], 'species': mod['species'],
                'example': mod.get('example', ''), 'release': inst.info.get('release'),
                'built': inst.info.get('built'), 'columns': inst.columns(), 'annotation_types': inst.annotation_types(),
                'categories': [{'key': k, 'label': v} for k, v in inst.categories.items()],
                'spell': bool(mod.get('spell_url')), 'spell_url': mod.get('spell_url'), 'max_list': MAX_LIST,
                'term_kinds': [{'key': k, 'label': v} for k, v in inst.term_kinds.items()],
                'network_kinds': [{'key': k, 'label': v} for k, v in inst.network_kinds.items()],
                'go_evidence': list(GO_EVIDENCE),
                'gene_count': len(inst.genes)}

    @app.post(p + '/api/resolve')
    def resolve(req: ResolveRequest):
        out = inst.resolve(req.text, req.keep_duplicates)
        out['genes'] = [inst.brief(g) for g in out['genes']]
        return out

    @app.get(p + '/api/terms')
    def terms(kind: str, q: str = Query(..., max_length=200)):
        if kind not in inst.term_kinds:
            raise HTTPException(422, 'unknown kind')
        return {'terms': inst.search_terms(kind, q)}

    @app.get(p + '/api/term-genes')
    def term_genes(kind: str, term: str, descendants: bool = True, evidence: str | None = None,
                   orthology: bool = True):
        if kind not in inst.term_kinds:
            raise HTTPException(422, 'unknown kind')
        groups = None if evidence is None else [g for g in evidence.split(',') if g in GO_EVIDENCE]
        try:
            return inst.term_genes(kind, term, descendants, groups, orthology)
        except ValueError as e:
            raise HTTPException(404, str(e))

    @app.post(p + '/api/table')
    def table(req: TableRequest):
        if req.all_genes:
            ids = sorted(inst.genes, key=lambda g: inst.genes[g]['symbol'].upper())
        elif req.rows is not None:
            ids = list(dict.fromkeys(r.gene_id for r in req.rows if r.gene_id in inst.genes))
        else:
            ids = [g for g in req.genes if g in inst.genes]
        known = {c[0]: c[1] for c in inst.columns()}
        cols = [c for c in (req.columns or ['id', 'symbol', 'name', 'description']) if c in known]
        if 'id' not in cols:
            cols.insert(0, 'id')
        if req.format == 'json' and len(ids) > MAX_LIST:
            raise HTTPException(422, 'too many genes to show; download the table instead')
        rows = inst.gene_table(ids, cols, req.with_ids)
        if req.rows is not None and not req.all_genes:     # one row per input, in input order, with the input
            by_id = dict(zip(ids, rows))
            rows = [{'input': r.input, **by_id[r.gene_id]} if r.gene_id in by_id else
                    {'input': r.input, **{c: '' for c in cols}, 'id': r.status} for r in req.rows]
            cols = ['input'] + cols
            known['input'] = 'Your input'
        if req.format == 'tsv':
            return tsv('%s_gene_table.tsv' % inst.key, [known[c] for c in cols], [[r[c] for c in cols] for r in rows])
        return {'columns': [{'key': c, 'label': known[c]} for c in cols], 'rows': rows,
                'urls': {g: inst.gene_url(g) for g in ids}}

    @app.post(p + '/api/annotations')
    def annotations(req: AnnotationRequest):
        if req.type not in inst.ANNOTATIONS:
            raise HTTPException(422, 'unknown annotation type')
        label, header, rows = inst.annotations(req.type, genes_of(req))
        return tsv('%s_%s.tsv' % (inst.key, req.type), header, rows)

    @app.post(p + '/api/enrichment')
    def enrichment(req: EnrichmentRequest):
        ids = genes_of(req)
        out = []
        for c in req.categories or list(inst.categories):
            if c not in inst.categories:
                raise HTTPException(422, 'unknown category %s' % c)
            res = inst.enrich(ids, c, fdr_cutoff=req.fdr, min_count=req.min_count)
            for t in res['terms']:
                t['genes'] = [{'id': g, 'symbol': inst.genes[g]['symbol']} for g in t['genes']]
            out.append(res)
        return {'results': out}

    @app.post(p + '/api/network')
    def network(req: NetworkRequest):
        return inst.network(genes_of(req, 1000), req.kinds, req.min_evidence, req.neighbors)

    @app.post(p + '/api/expression')
    def expression(req: GenesRequest):
        """Ask SPELL which datasets the list genes are most co-expressed in (its multi-gene search, which takes at
        most SPELL_MAX_GENES genes: the first ones of the list), then look up the SPELL IDs of the other list genes
        so the heatmap can show up to HEATMAP_MAX_GENES of them."""
        if not mod.get('spell_url'):
            raise HTTPException(404, 'no SPELL for this MOD')
        ids = genes_of(req)
        if len(ids) < 2:
            raise HTTPException(422, 'expression needs at least 2 genes')
        searched = ids[:SPELL_MAX_GENES]
        searched_set = set(searched)
        res = spell_call(mod['spell_url'], '/api/search', {'genes': searched, 'limit': 1, 'datasets': 25})
        found = list(res.get('query', []))
        rest = ids[SPELL_MAX_GENES:HEATMAP_MAX_GENES]
        for i in range(0, len(rest), URL_GENES):
            chunk = [inst.genes[g]['local_id'] for g in rest[i:i + URL_GENES]]
            found += spell_call(mod['spell_url'], '/api/genes/lookup?q=' +
                                urllib.parse.quote(','.join(chunk)))['genes']
        by_local = {inst.genes[g]['local_id']: g for g in ids}
        query = []
        for q in found:
            gid = by_local.get(q.get('mod_id'))
            query.append({'spell_id': q['id'], 'gene_id': gid, 'symbol': q.get('standard') or q.get('systematic'),
                          'searched': gid in searched_set})
        in_spell = {q['gene_id'] for q in query}

        def symbol(g):
            return inst.genes[g]['symbol']

        datasets = [{k: d.get(k) for k in ('id', 'title', 'first_author', 'year', 'geo_id', 'pubmed_id', 'num_conds',
                                           'assay', 'value_type', 'tags', 'weight')} for d in res.get('datasets', [])]
        return {'query': query, 'datasets': datasets, 'list_size': len(ids), 'searched': len(searched),
                'not_searched': [symbol(g) for g in ids[SPELL_MAX_GENES:]],
                'not_in_spell': [symbol(g) for g in ids[:HEATMAP_MAX_GENES] if g not in in_spell],
                'not_shown': len(ids) - min(len(ids), HEATMAP_MAX_GENES), 'spell_url': mod['spell_url']}

    @app.post(p + '/api/expression/{dataset_id}')
    def expression_values(dataset_id: int, req: ValuesRequest):
        """A dataset's values for the given SPELL gene IDs, asked URL_GENES at a time."""
        if not mod.get('spell_url'):
            raise HTTPException(404, 'no SPELL for this MOD')
        out = None
        for i in range(0, len(req.spell_ids), URL_GENES):
            chunk = ','.join(str(g) for g in req.spell_ids[i:i + URL_GENES])
            part = spell_call(mod['spell_url'], '/api/datasets/%d/expression?genes=%s' % (dataset_id, chunk))
            if out is None:
                out = part
            else:
                out['rows'] += part['rows']
        return out or {'dataset_id': dataset_id, 'conditions': [], 'rows': []}

    @app.get(p + '/', include_in_schema=False)
    def page():
        return FileResponse(os.path.join(STATIC_DIR, 'index.html'), headers={'Cache-Control': 'no-cache'})

    @app.get(p, include_in_schema=False)
    def page_redirect():
        return Response(status_code=308, headers={'Location': p + '/'})


# The landing page lists the MODs in this order (others after them, by name)
MOD_ORDER = ['sgd', 'wb', 'mgi', 'rgd', 'zfin', 'fb', 'xbxl', 'xbxt', 'human']


def create_app(roots):
    app = FastAPI(title='Gene List Analysis', docs_url='/api/docs', openapi_url='/api/openapi.json')
    instances = []
    for root in roots:
        inst = Instance(root, config.load(root))
        instances.append(inst)
        mod_routes(app, inst)
    instances.sort(key=lambda i: (MOD_ORDER.index(i.key) if i.key in MOD_ORDER else len(MOD_ORDER),
                                  i.cfg['mod']['title']))

    @app.get('/health/{mod}', include_in_schema=False)
    def health(mod: str):
        if not any(i.key == mod for i in instances):
            raise HTTPException(404, 'unknown MOD')
        return {'ok': True}

    @app.get('/', include_in_schema=False)
    def landing():
        items = ''.join('<li><a href="%s/">%s</a> (Alliance release %s)</li>'
                        % (i.key, i.cfg['mod']['title'], i.info.get('release')) for i in instances)
        return HTMLResponse('<!doctype html><meta charset="utf-8"><title>Gene List Analysis</title>'
                            '<body style="font-family:sans-serif;margin:2rem"><h1>Gene List Analysis</h1>'
                            '<ul>%s</ul></body>' % items)

    app.mount('/static', StaticFiles(directory=STATIC_DIR), name='static')
    return app
