"""Web app: one page and API per MOD, under /<mod>/ (for example /sgd/ and /wb/)."""
import html
import json
import os
import re
import sqlite3
import urllib.error
import urllib.parse
import urllib.request

from fastapi import FastAPI, HTTPException, Query
from fastapi.responses import FileResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

from . import config
from . import alignment, chromosomes, goterms, patmatch, primers, sequences, snapshot, variants
from .analysis import GO_EVIDENCE, MAX_LIST, SPLIT, Instance

STATIC_DIR = os.path.join(os.path.dirname(__file__), 'static')
SPELL_TIMEOUT = 90
SPELL_MAX_GENES = 200       # SPELL's limit for one search, gene lookup or expression request
HEATMAP_MAX_GENES = 1000    # list genes the heatmap shows
URL_GENES = 100             # genes per SPELL GET request: the Alliance CloudFront refuses URLs over ~2,000 characters


class RevalidatedStatic(StaticFiles):
    """Static files the browser checks again on every load (a 304 when unchanged), so a deploy's app.js and
    style.css reach everyone at once instead of after the browser's own cache guess."""

    def file_response(self, *args, **kwargs):
        resp = super().file_response(*args, **kwargs)
        resp.headers['Cache-Control'] = 'no-cache'
        return resp


class ResolveRequest(BaseModel):
    text: str = Field(..., max_length=2_000_000)
    keep_duplicates: bool = False
    case_sensitive: bool = False


class GenesRequest(BaseModel):
    genes: list[str] = Field(default_factory=list, max_length=100_000)


class InputRow(BaseModel):
    input: str = Field(..., max_length=200)
    gene_id: str | None = None
    status: str = Field('matched', max_length=50)


class AnyInputRow(InputRow):
    mod: str | None = None


class AnyTableRequest(BaseModel):
    rows: list[AnyInputRow] = Field(..., max_length=100_000)
    columns: list[str] = Field(default_factory=list, max_length=200)
    format: str = 'json'
    with_ids: bool = False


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
    tea: bool = Field(False, description='test only the terms the WormBase Enrichment Suite filters keep')


class GoTermFinderRequest(GenesRequest):
    aspects: list[str] = Field(['P', 'F', 'C'], max_length=3, description='P, F and/or C, each tested on its own')
    exclude_evidence: list[str] = Field(default_factory=list, max_length=50, description='evidence codes left out')
    correction: str = Field('bonferroni', description='bonferroni, simulation or none')
    fdr: bool = True
    cutoff: float = Field(0.01, gt=0, le=1, description='largest corrected p-value shown')
    background: list[str] | None = Field(None, max_length=100_000,
                                         description='names or IDs; default: every gene with a GO annotation')


class GoGraphRequest(GoTermFinderRequest):
    aspect: str = 'P'


class ChromosomeMapRequest(GenesRequest):
    kind: str = Field('physical', description='physical (Mb) or genetic (cM; WormBase and SGD)')


class GoSlimRequest(GenesRequest):
    slim: str = Field(..., max_length=100)
    aspect: str = 'P'
    terms: list[str] | None = Field(None, max_length=1000, description='slim terms to use; default: all')


class SequencesRequest(GenesRequest):
    kind: str = Field('genomic', description='genomic, coding or protein')
    up: int = Field(0, ge=0, le=sequences.MAX_FLANK, description='bases upstream (genomic only)')
    down: int = Field(0, ge=0, le=sequences.MAX_FLANK, description='bases downstream (genomic only)')
    reverse: bool = Field(False, description='reverse complement (DNA only)')
    strains: list[str] = Field(default_factory=lambda: [sequences.REFERENCE], min_length=1, max_length=20,
                               description='strains (the config lists them); each gene once per strain')


class RegionRequest(BaseModel):
    chrom: str = Field(..., max_length=100)
    start: int = Field(..., ge=1)
    end: int = Field(..., ge=1, description='before start: the minus strand')
    reverse: bool = False


class SequenceAnalysisRequest(BaseModel):
    analysis: str = Field(..., description='restriction (fragments) or six-frame (translation)')
    gene: str | None = Field(None, max_length=200, description="a gene's DNA (as /api/sequences gives it)")
    kind: str = Field('genomic', description='genomic or coding')
    up: int = Field(0, ge=0, le=sequences.MAX_FLANK)
    down: int = Field(0, ge=0, le=sequences.MAX_FLANK)
    chrom: str | None = Field(None, max_length=100, description='or a chromosome region')
    start: int | None = Field(None, ge=1)
    end: int | None = Field(None, ge=1)
    reverse: bool = False
    max_cuts: int = Field(0, ge=0, description='six-frame: mark only enzymes that cut at most this often (0: all)')
    strain: str = Field(sequences.REFERENCE, max_length=50, description="the gene's strain")
    sequence: str | None = Field(None, max_length=sequences.MAX_ANALYSIS * 2,
                                 description="or a pasted DNA sequence (as SGD's Restriction Mapper takes)")


class PatmatchRequest(BaseModel):
    pattern: str = Field(..., max_length=200, description="a PatMatch pattern (SGD's syntax)")
    kind: str = Field('protein', description='protein or dna (SGD: seqtype pep or nuc)')
    dataset: str = Field('orf_pep', max_length=200, description="a dataset key, or SGD's dataset name")
    strain: str = Field(sequences.REFERENCE, max_length=50)
    strand: str = Field('both', description="both, dataset (the strand in the dataset) or reverse (its reverse "
                        "complement)")
    mismatches: int = Field(0, ge=0, le=patmatch.MAX_MISMATCHES)
    insertions: bool = True
    deletions: bool = True
    substitutions: bool = True
    max_hits: int = Field(patmatch.DEFAULT_HITS, ge=0, le=patmatch.MAX_HITS, description='0: no limit')
    genes: list[str] | None = Field(None, max_length=MAX_LIST, description="search only these genes' sequences")


class PatmatchSequenceRequest(BaseModel):
    dataset: str = Field(..., max_length=200, description="a dataset key, or SGD's dataset name")
    strain: str = Field(sequences.REFERENCE, max_length=50)
    name: str = Field(..., max_length=200, description="a sequence's name in the dataset (a gene's ID or name)")


class InteractionsRequest(GenesRequest):
    kinds: list[str] = Field(['physical', 'genetic'], max_length=3, description='physical, genetic and/or molecular')


class PathwayRequest(BaseModel):
    pathway: str = Field(..., max_length=300, description="a pathway's ID (YeastPathways:<name>) or name")


class VariantRequest(BaseModel):
    gene: str = Field(..., max_length=200, description="a gene's ID")


class StrainAlignmentRequest(BaseModel):
    gene: str = Field(..., max_length=200, description="a gene's ID")
    strains: list[str] | None = Field(None, max_length=50, description='the strains to align (default: all)')


class PrimerRequest(BaseModel):
    gene: str | None = Field(None, max_length=200, description="the template: the gene's genomic DNA +/- 1 kb")
    strain: str = Field(sequences.REFERENCE, max_length=50)
    sequence: str | None = Field(None, max_length=primers.MAX_TEMPLATE * 2, description='or a pasted sequence')
    start: int = Field(primers.DEFAULTS['start'], description="target start: bases from the gene's start codon "
                       "(negative: upstream) or from the sequence's first base")
    end: int = Field(primers.DEFAULTS['end'])
    force_ends: bool = Field(False, description="put the primers' 3' ends at the target's ends")
    max_product: int | None = Field(None, ge=1, le=primers.MAX_TEMPLATE)
    min_size: int = Field(18, ge=1, le=36)
    opt_size: int = Field(20, ge=1, le=36)
    max_size: int = Field(23, ge=1, le=36)
    min_tm: float = Field(57, ge=0, le=100)
    opt_tm: float = Field(59, ge=0, le=100)
    max_tm: float = Field(62, ge=0, le=100)
    min_gc: float = Field(30, ge=0, le=100)
    opt_gc: float = Field(50, ge=0, le=100)
    max_gc: float = Field(70, ge=0, le=100)
    self_any: float = Field(8, ge=0, le=100)
    self_end: float = Field(3, ge=0, le=100)
    pair_any: float = Field(8, ge=0, le=100)
    pair_end: float = Field(3, ge=0, le=100)


class ValuesRequest(BaseModel):
    spell_ids: list[int] = Field(..., max_length=HEATMAP_MAX_GENES)


class OrthologRequest(GenesRequest):
    species: str = Field(..., max_length=100)
    level: str = Field('best', description='best, best_reverse or all')


class AnnotationRequest(GenesRequest):
    type: str


class NetworkRequest(GenesRequest):
    kinds: list[str] = Field(default_factory=lambda: ['physical', 'genetic'], max_length=10)
    min_evidence: int = Field(1, ge=1, le=50)
    neighbors: int = Field(0, ge=0, le=100)
    term_nodes: bool = False
    max_terms: int = Field(30, ge=1, le=200)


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
        logo, homepage = MOD_BRANDING.get(inst.key, (None, None))
        return {'key': inst.key, 'name': mod['name'], 'title': mod['title'], 'species': mod['species'],
                'logo': mod.get('logo', logo), 'homepage': mod.get('homepage', homepage),
                'example': mod.get('example', ''), 'release': inst.info.get('release'),
                'built': inst.info.get('built'), 'columns': inst.columns(), 'annotation_types': inst.annotation_types(),
                'categories': [{'key': k, 'label': v} for k, v in inst.categories.items()],
                'spell': bool(mod.get('spell_url')), 'spell_url': mod.get('spell_url'), 'max_list': MAX_LIST,
                'term_kinds': [{'key': k, 'label': v} for k, v in inst.term_kinds.items()],
                'browse_kinds': inst.browse_kinds(), 'phenotype_qualifiers': inst.phenotype_qualifiers,
                'network_kinds': [{'key': k, 'label': v} for k, v in inst.network_kinds.items()],
                'network_defaults': inst.network_defaults,
                'go_evidence': list(GO_EVIDENCE), 'ortholog_species': inst.ortholog_species,
                'go_slims': [{'key': s['key'], 'label': s['label']} for s in goterms.slim_choices(inst)],
                'chromosomes': inst.chromosomes, 'strains': inst.strains,
                'chromosome_maps': chromosomes.for_instance(inst).kinds(),
                'chromosome_map_genes': chromosomes.for_instance(inst).counts,
                'region_chromosomes': chromosomes.for_instance(inst).regions(),
                'patmatch': patmatch.datasets(inst.strains[1:]) if inst.chromosomes else None,
                'sequence_links': inst.cfg.get('sequences', {}),
                'gene_count': len(inst.genes)}

    @app.post(p + '/api/resolve')
    def resolve(req: ResolveRequest):
        out = inst.resolve(req.text, req.keep_duplicates, req.case_sensitive)
        out['genes'] = [inst.brief(g) for g in out['genes']]
        return out

    @app.post(p + '/api/orthologs')
    def orthologs(req: OrthologRequest):
        """The list's orthologs in another species, one row per gene and ortholog."""
        if req.level not in inst.ORTHOLOG_LEVELS:
            raise HTTPException(422, 'level must be one of ' + ', '.join(inst.ORTHOLOG_LEVELS))
        return {'rows': inst.orthologs_of(genes_of(req), req.species, req.level)}

    @app.get(p + '/api/terms')
    def terms(kind: str, q: str = Query(..., max_length=200)):
        if kind not in inst.term_kinds:
            raise HTTPException(422, 'unknown kind')
        return {'terms': inst.search_terms(kind, q)}

    @app.get(p + '/api/term-children')
    def term_children(kind: str, term: str | None = None):
        """Browsing terms: the terms just below term, or the top terms without one."""
        try:
            return {'terms': inst.term_children(kind, term or None)}
        except ValueError as e:
            raise HTTPException(422, str(e))

    @app.get(p + '/api/term-genes')
    def term_genes(kind: str, term: str, descendants: bool = True, evidence: str | None = None,
                   orthology: bool = True, top: int = Query(25, ge=1, le=100),
                   qualifier: str | None = Query(None, max_length=100)):
        if kind not in inst.term_kinds:
            raise HTTPException(422, 'unknown kind')
        groups = None if evidence is None else [g for g in evidence.split(',') if g in GO_EVIDENCE]
        try:
            return inst.term_genes(kind, term, descendants, groups, orthology, top, qualifier or None)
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
            res = inst.enrich(ids, c, fdr_cutoff=req.fdr, min_count=req.min_count, tea=req.tea)
            for t in res['terms']:
                t['genes'] = [{'id': g, 'symbol': inst.genes[g]['symbol']} for g in t['genes']]
            out.append(res)
        return {'results': out}

    def go_background(names):
        """The background list as gene IDs, and the names that matched no gene (or several)."""
        if names is None:
            return None, []
        res = inst.resolve(' '.join(names))
        if not res['genes']:
            raise HTTPException(422, 'none of the background genes were found')
        return res['genes'], res['unknown'] + [a['input'] for a in res['ambiguous']]

    @app.get(p + '/api/go-term-finder/options')
    def go_term_finder_options():
        """The evidence codes of this species' GO annotations, with how many annotations use each."""
        tools = inst.go_tools
        return {'evidence': dict(sorted(tools.evidence.items(), key=lambda kv: -kv[1])),
                'groups': GO_EVIDENCE, 'corrections': goterms.CORRECTIONS,
                'simulation_max_genes': goterms.SIMULATION_MAX_GENES}

    @app.post(p + '/api/go-term-finder')
    def go_term_finder(req: GoTermFinderRequest):
        """GO Term Finder (go-termfinder-python), one result per aspect."""
        ids = genes_of(req)
        background, bg_unknown = go_background(req.background)
        out = []
        for aspect in dict.fromkeys(req.aspects):
            try:
                res, _, _ = inst.go_tools.find_terms(ids, aspect, req.exclude_evidence, req.correction, req.fdr,
                                                     req.cutoff, background)
            except ValueError as e:
                raise HTTPException(422, str(e))
            for t in res['terms']:
                t['genes'] = [{'id': g, 'symbol': inst.genes[g]['symbol']} for g in t['genes']]
            res['not_in_background'] = [inst.genes[g]['symbol'] for g in res['not_in_background']]
            out.append(res)
        return {'results': out, 'background_unknown': bg_unknown}

    @app.post(p + '/api/go-term-finder/graph')
    def go_term_finder_graph(req: GoGraphRequest):
        """The GO tree of one aspect's enriched terms: nodes (terms, with their list genes) and edges."""
        ids = genes_of(req)
        background, _ = go_background(req.background)
        try:
            res = inst.go_tools.graph(ids, req.aspect, req.exclude_evidence, req.correction, req.fdr, req.cutoff,
                                      background)
        except ValueError as e:
            raise HTTPException(422, str(e))
        for n in res['nodes']:
            if 'genes' in n:
                n['genes'] = sorted((inst.genes[g]['symbol'] for g in n['genes']), key=str.upper)
        return res

    @app.get(p + '/api/go-slims')
    def go_slims():
        return goterms.slim_choices(inst)

    @app.post(p + '/api/go-slim')
    def go_slim(req: GoSlimRequest):
        """GO Slim Mapper: how many list genes each slim term covers."""
        try:
            res = goterms.map_slim(inst, genes_of(req), req.slim, req.aspect, req.terms)
        except ValueError as e:
            raise HTTPException(422, str(e))
        brief = lambda gs: [{'id': g, 'symbol': inst.genes[g]['symbol']} for g in gs]   # noqa: E731
        for t in res['terms']:
            t['genes'] = brief(t['genes'])
        res['other'], res['unannotated'] = brief(res['other']), brief(res['unannotated'])
        return res

    @app.post(p + '/api/sequences')
    def gene_sequences(req: SequencesRequest):
        """Each list gene's genomic DNA (with flanks), coding DNA or protein, from the Alliance's genome files."""
        if req.kind not in ('genomic', 'coding', 'protein'):
            raise HTTPException(422, 'kind must be genomic, coding or protein')
        try:
            seqs = inst.sequences
        except ValueError as e:
            raise HTTPException(422, str(e))
        strains = list(dict.fromkeys(req.strains))
        unknown = [s for s in strains if s not in (inst.strains or [sequences.REFERENCE])]
        if unknown:
            raise HTTPException(422, 'unknown strain: %s' % ', '.join(unknown))
        ids = genes_of(req)
        if len(ids) * len(strains) > sequences.MAX_SEQUENCES:
            raise HTTPException(422, '%d genes in %d strains is %s sequences; at most %s at once' % (
                len(ids), len(strains), format(len(ids) * len(strains), ','), format(sequences.MAX_SEQUENCES, ',')))
        out, missing = [], []
        for g in ids:                        # each gene in every strain asked for, as SGD's tool lists them
            for strain in strains:
                s = seqs.gene(g, req.kind, req.up, req.down, req.reverse, strain)
                if s is None:
                    missing.append((g, strain))
                    continue
                s.update(symbol=inst.genes[g]['symbol'], systematic=inst.genes[g]['systematic'])
                out.append(s)
        # model: the strain has the gene, but no sequence of this kind (not protein-coding)
        brief = [{'id': g, 'symbol': inst.genes[g]['symbol'], 'strain': strain,
                  'model': (g in seqs.models) if strain == sequences.REFERENCE else
                  seqs.gene(g, 'genomic', strain=strain) is not None} for g, strain in missing]
        return {'kind': req.kind, 'up': req.up, 'down': req.down, 'reverse': req.reverse, 'strains': strains,
                'sequences': out, 'missing': brief}

    @app.post(p + '/api/chromosome-map')
    def chromosome_map(req: ChromosomeMapRequest):
        """Where the list's genes are on the chromosomes (physical map in Mb, or the genetic map in cM), with
        each chromosome's extent, for the chromosome map."""
        try:
            res = chromosomes.for_instance(inst).map(genes_of(req), req.kind)
        except ValueError as e:
            raise HTTPException(422, str(e))
        for g in res['genes']:
            g.update(symbol=inst.genes[g['id']]['symbol'], url=inst.gene_url(g['id']))
        brief = lambda gs: [{'id': g, 'symbol': inst.genes[g]['symbol']} for g in gs]   # noqa: E731
        res['elsewhere'], res['missing'] = brief(res['elsewhere']), brief(res['missing'])
        return res

    @app.get(p + '/api/region-genes')
    def region_genes(chrom: str = Query(..., max_length=100), start: int | None = Query(None, ge=0),
                     end: int | None = Query(None, ge=0), within: bool = False):
        """The genes in a chromosome region (FlyBase's CytoSearch, RGD's region input), in order along it: those
        overlapping it, or with within=true only those wholly inside it; no start or end: to that end of the
        chromosome."""
        try:
            return chromosomes.for_instance(inst).region_genes(chrom, start, end, within)
        except ValueError as e:
            raise HTTPException(422, str(e))

    @app.post(p + '/api/primers')
    def design_primers(req: PrimerRequest):
        """PCR primers around a target, as SGD's Primer Design does: in a gene's genomic DNA with up to 1 kb on each
        side (the target counted from the start codon), or in a pasted sequence (counted from its first base)."""
        settings = {k: getattr(req, k) for k in primers.DEFAULTS if k not in ('start', 'end')}
        out = {'start': req.start, 'end': req.end}
        try:
            if req.gene:
                if req.gene not in inst.genes:
                    raise ValueError('unknown gene %s' % req.gene)
                s = inst.sequences.gene(req.gene, 'genomic', primers.FLANK, primers.FLANK, strain=req.strain)
                if s is None:
                    raise ValueError('%s is not in %s' % (inst.genes[req.gene]['symbol'], req.strain))
                template, offset = s['seq'], s['up']
                out.update(gene=req.gene, symbol=inst.genes[req.gene]['symbol'],
                           systematic=inst.genes[req.gene]['systematic'], strain=req.strain, chrom=s['chrom'],
                           strand=s['strand'], up=s['up'], down=s['down'],
                           gene_length=len(template) - s['up'] - s['down'])
            elif req.sequence:
                template, offset = req.sequence, 0
            else:
                raise ValueError('give a gene or a sequence')
            pairs, notes = primers.design(template, offset + req.start, offset + req.end, settings, req.force_ends,
                                          req.max_product)
        except ValueError as e:
            raise HTTPException(422, str(e))
        template = ''.join(c for c in template.upper() if c.isalpha())
        for pair in pairs:                   # positions from the start codon too, and the product's sequence
            for side in ('left', 'right'):
                pair[side]['from_start'] = pair[side]['start'] - offset
            a = pair['left']['start']
            pair['sequence'] = template[a - 1:a - 1 + pair['product']]
        out.update(pairs=pairs, notes=notes, template_length=len(template), offset=offset, settings=settings,
                   force_ends=req.force_ends, max_product=req.max_product)
        return out

    def pm_dataset(req):
        """(strain, dataset, its sequence kind) of a PatMatch request; SGD's dataset names are taken too."""
        if not inst.chromosomes:
            raise HTTPException(404, 'no genome sequence for this MOD')
        found = patmatch.sgd_dataset(req.dataset, inst.sequences.strains) \
            if req.strain == sequences.REFERENCE else None
        strain, dataset = found or (req.strain, req.dataset)
        kinds = {k: kind for k, _, kind in patmatch.REFERENCE_DATASETS + patmatch.STRAIN_DATASETS}
        if dataset not in kinds:
            raise HTTPException(422, 'unknown dataset %s' % req.dataset)
        return strain, dataset, kinds[dataset]

    def pm_label(dataset):
        return {k: lab for k, lab, _ in patmatch.REFERENCE_DATASETS + patmatch.STRAIN_DATASETS}[dataset]

    @app.post(p + '/api/patmatch')
    def pattern_match(req: PatmatchRequest):
        """A DNA or peptide pattern searched in a whole dataset, as SGD's PatMatch does (gene_list.patmatch)."""
        strain, dataset, dataset_kind = pm_dataset(req)
        try:
            if req.strand not in ('both', 'dataset', 'reverse'):
                raise ValueError('strand must be both, dataset or reverse')
            kind = {'pep': 'protein', 'nuc': 'dna'}.get(req.kind, req.kind)
            if kind != dataset_kind:
                raise ValueError('a %s pattern needs a %s dataset' % (kind, 'protein' if kind == 'protein' else
                                                                    'DNA'))
            types = ''.join(t for t, on in (('i', req.insertions), ('d', req.deletions), ('s', req.substitutions))
                            if on)
            rx, shortest = patmatch.compile_pattern(req.pattern, kind, req.mismatches, types)
            recs = patmatch.records(inst, strain, dataset)
        except ValueError as e:
            raise HTTPException(422, str(e))
        only = None
        if req.genes is not None:
            if dataset not in patmatch.GENE_DATASETS:
                raise HTTPException(422, 'only the gene datasets can be limited to the list')
            only = set(genes_of(req, MAX_LIST))
        out = patmatch.search(recs, rx, req.strand, req.max_hits, only, shortest=shortest)
        for h in out['hits']:
            g = inst.genes.get(h.get('gene'))
            if g:
                h.update(symbol=g['symbol'], systematic=g['systematic'], url=inst.gene_url(h['gene']))
            if h.get('between'):
                h['between'] = [inst.genes[b]['symbol'] if b in inst.genes else b for b in h['between']]
        out.update(pattern=req.pattern, kind=kind, dataset=dataset, strain=strain, strand=req.strand,
                   mismatches=req.mismatches, types=types, max_hits=req.max_hits or patmatch.MAX_HITS,
                   sequences=len(recs.items), regex=rx.pattern, label=pm_label(dataset))
        return out

    @app.post(p + '/api/patmatch/sequence')
    def pattern_match_sequence(req: PatmatchSequenceRequest):
        """One sequence of a PatMatch dataset, whole, to show a hit in (SGD's /nph-patmatch?seqname= page): by its
        name in the dataset, or for a gene dataset by the gene's name (SGD's links give the systematic name)."""
        strain, dataset, kind = pm_dataset(req)
        try:
            recs = patmatch.records(inst, strain, dataset)
        except ValueError as e:
            raise HTTPException(422, str(e))
        name, found = req.name, recs.get(req.name)
        if found is None and dataset in patmatch.GENE_DATASETS:
            ids = inst.resolve(req.name)['genes']
            if ids:
                name, found = ids[0], recs.get(ids[0])
        if found is None:
            raise HTTPException(404, '%s is not in this dataset' % req.name)
        seq, info = found
        out = {'name': name, 'seq': seq, 'kind': kind, 'dataset': dataset, 'strain': strain,
               'label': pm_label(dataset), **{k: v for k, v in info.items() if k != 'offset'}}
        g = inst.genes.get(info.get('gene'))
        if g:
            out.update(symbol=g['symbol'], systematic=g['systematic'], url=inst.gene_url(info['gene']))
        return out

    # ----- Pathways (SGD's YeastPathways table: gene_sets kind 'pathway', pathway_steps)

    def plain(name):
        """A YeastPathways name as plain text (its names carry HTML: &beta;, <i>, <sub>)."""
        return html.unescape(re.sub(r'<[^>]+>', '', name))

    def pathway_sets():
        with inst.db() as con:
            names = {t: plain(n) for t, n in con.execute("SELECT id, name FROM terms WHERE ontology = 'pathway'")}
            try:                               # and the pathways without a known gene (enzymes only)
                for (n,) in con.execute('SELECT DISTINCT pathway FROM pathway_steps'):
                    names.setdefault('YeastPathways:' + n, plain(n))
            except sqlite3.OperationalError:   # a build made before the steps were kept
                pass
            members = {}
            for t, g in con.execute("SELECT term_id, gene_id FROM gene_sets WHERE kind = 'pathway'"):
                members.setdefault(t, []).append(g)
        return names, members

    @app.get(p + '/api/pathways')
    def all_pathways():
        """Every pathway with its gene count, by name (SGD: YeastPathways)."""
        names, members = pathway_sets()
        if not names:
            raise HTTPException(404, 'no pathways for this MOD')
        return {'pathways': sorted(({'id': t, 'name': n, 'genes': len(members.get(t, []))}
                                    for t, n in names.items()), key=lambda x: x['name'].lower())}

    @app.post(p + '/api/pathway')
    def one_pathway(req: PathwayRequest):
        """A pathway's enzymes, EC numbers, genes and references, step by step as YeastPathways lists them."""
        names, members = pathway_sets()
        want = plain(req.pathway).lower()
        # its ID, its name, or (from a link) the shortest name with all the words asked for
        pid = req.pathway if req.pathway in names else next(
            (t for t, n in names.items() if n.lower() == want), None) or next(
            (t for t, n in sorted(names.items(), key=lambda x: len(x[1]))
             if all(w in n.lower() for w in want.split())), None)
        if pid is None:
            raise HTTPException(404, 'no pathway %s' % req.pathway)
        name = names[pid]
        raw = pid.split(':', 1)[1]                 # the name as the table has it
        steps, refs = [], []
        try:
            with inst.db() as con:
                rows = con.execute('SELECT enzyme, ec, gene_id, gene_name, reference FROM pathway_steps '
                                   'WHERE pathway = ? ORDER BY rowid', (raw,)).fetchall()
        except sqlite3.OperationalError:       # a build made before the steps were kept
            rows = []
        by_step = {}
        for enzyme, ec, gid, gname, ref in rows:
            key = (enzyme, ec)
            if key not in by_step:
                by_step[key] = {'enzyme': plain(enzyme), 'ec': ec, 'genes': []}
                steps.append(by_step[key])
            if gname and all(x.get('name') != gname for x in by_step[key]['genes']):
                g = inst.genes.get(gid)
                by_step[key]['genes'].append({'id': gid, 'name': gname, 'symbol': g['symbol'] if g else gname,
                                              'systematic': g['systematic'] if g else '',
                                              'url': inst.gene_url(gid) if g else ''})
            for r in ref.split('|') if ref else []:
                if r and r not in refs:
                    refs.append(r)
        genes = [inst.brief(g) for g in members.get(pid, []) if g in inst.genes]
        return {'id': pid, 'name': name, 'genes': sorted(genes, key=lambda g: g['symbol'].lower()),
                'steps': [s for s in steps if s['enzyme'] or s['ec'] or s['genes']], 'references': refs,
                'yeastpathways': 'https://pathway.yeastgenome.org/YEAST/substring-search?type=PATHWAY&object='
                                 + urllib.parse.quote(name)}

    @app.post(p + '/api/interactions')
    def list_interactions(req: InteractionsRequest):
        """The list genes' interactions (SGD's Interaction Search and Interactions pages): one row per list gene,
        partner and kind, with its interaction types, assays and references; and each list gene's partner counts."""
        res = inst.interactions(genes_of(req), req.kinds)
        named = {r['gene'] for r in res['rows']} | {r['partner'] for r in res['rows']} | {
            g['gene'] for g in res['genes']}
        res['names'] = {g: inst.brief(g) for g in named}
        return res

    @app.get(p + '/api/genome-snapshot')
    def genome_snapshot():
        """The Genome Snapshot: the features on each chromosome, and the genes each GO slim term and each broad
        phenotype covers."""
        return snapshot.snapshot(inst)

    @app.post(p + '/api/list-pathways')
    def list_pathways(req: GenesRequest):
        """The pathways the list's genes are in: each with the list genes in it and its size, most hits first."""
        names, members = pathway_sets()
        if not names:
            raise HTTPException(404, 'no pathways for this MOD')
        ids = set(genes_of(req))
        out = []
        for t, gs in members.items():
            hits = [g for g in gs if g in ids]
            if hits:
                out.append({'id': t, 'name': names.get(t, t), 'size': len(gs),
                            'hits': sorted((inst.brief(g) for g in hits), key=lambda g: g['symbol'].lower())})
        out.sort(key=lambda x: (-len(x['hits']), x['size'], x['name'].lower()))
        return {'pathways': out, 'genes_in_pathways': len({g['id'] for x in out for g in x['hits']}),
                'list_size': len(ids)}

    def variant_rows(con, gene_ids):
        try:
            q = ','.join('?' * len(gene_ids))
            return con.execute('SELECT gene_id, strain, dna_score, protein_score, edits FROM strain_variants '
                               'WHERE gene_id IN (%s)' % q, gene_ids).fetchall()
        except sqlite3.OperationalError:       # a build made before variants were kept
            raise HTTPException(404, 'no strain variants in this build')

    @app.post(p + '/api/variants')
    def gene_variants(req: VariantRequest):
        """A gene's variants in the other strains, as SGD's Variant Viewer shows them (gene_list.variants): its
        locus (gene with introns and flanks), each strain's similarity to S288C, the variants classified and
        merged across strains, the loci aligned, and the gene's protein domains."""
        if len(inst.strains) < 2:
            raise HTTPException(404, 'no other strains for this MOD')
        if req.gene not in inst.genes:
            raise HTTPException(422, 'unknown gene %s' % req.gene)
        seqs = inst.sequences
        model = seqs.models.get(req.gene)
        g = inst.genes[req.gene]
        if not model or not model[5]:
            raise HTTPException(422, '%s is not an ORF (no coding sequence)' % g['symbol'])
        with inst.db() as con:
            try:                               # builds made before variants and domain places were kept
                row = con.execute('SELECT up, down FROM variant_loci WHERE gene_id = ?', (req.gene,)).fetchone()
            except sqlite3.OperationalError:
                row = None
            if row is None:
                raise HTTPException(404, 'no strain variants for %s in this build' % g['symbol'])
            up, down = row
            rows = variant_rows(con, [req.gene])
            try:
                domains = con.execute('SELECT interpro, name, start, end FROM domain_spans WHERE gene_id = ? '
                                      'ORDER BY start', (req.gene,)).fetchall()
            except sqlite3.OperationalError:
                domains = []
        chrom, strand = model[0], model[1]
        lo, hi = variants._body(model)
        a, b = (lo - up, hi + down) if strand != '-' else (lo - down, hi + up)
        locus = seqs.region(chrom, a, b)['seq'] if strand != '-' else seqs.region(chrom, b, a)['seq']
        body = hi - lo + 1
        exons = variants.exons_in_locus(model, up, down)
        by_strain = {s: json.loads(ed) for _, s, _, _, ed in rows}
        order = [s for s in inst.strains[1:] if s in by_strain]
        aligned, cols = variants.star_alignment(locus, by_strain, order)
        scores = {s: (d, pr) for _, s, d, pr, _ in rows}
        found = variants.classify(locus, up, body, exons, by_strain, seqs.code(req.gene))
        for v in found:
            v['chrom_pos'] = variants.locus_to_chrom(model, up, max(v['pos'], 1))
        return {'gene': req.gene, 'symbol': g['symbol'], 'systematic': g['systematic'], 'url': inst.gene_url(req.gene),
                'chrom': chrom, 'strand': strand, 'start': min(a, b), 'end': max(a, b), 'up': up, 'down': down,
                'body': body, 'exons': exons, 'reference': sequences.REFERENCE, 'locus': locus,
                'strains': [{'strain': s, 'dna_score': scores[s][0], 'protein_score': scores[s][1],
                             'snps': sum(e[0] == 'S' for e in by_strain[s]),
                             'indels': sum(e[0] in 'ID' for e in by_strain[s]),
                             'uncovered': sum(e[2] - e[1] + 1 for e in by_strain[s] if e[0] == 'U')} for s in order],
                'missing': [s for s in inst.strains[1:] if s not in by_strain],
                'variants': found, 'aligned': aligned, 'columns': cols,
                'domains': variants.merge_domains(domains),
                'protein_length': len(seqs.gene(req.gene, 'protein')['seq'])}

    @app.post(p + '/api/variant-scores')
    def variant_scores(req: GenesRequest):
        """Each list gene's DNA and protein similarity to S288C in each other strain (SGD's Variant Viewer
        heatmap); genes without strain variants (not ORFs) are left out."""
        if len(inst.strains) < 2:
            raise HTTPException(404, 'no other strains for this MOD')
        ids = genes_of(req)
        with inst.db() as con:
            rows = variant_rows(con, ids)
        by_gene = {}
        for gid, s, d, pr, ed in rows:
            e = json.loads(ed)
            by_gene.setdefault(gid, {})[s] = {'dna': d, 'protein': pr, 'snps': sum(x[0] == 'S' for x in e),
                                              'indels': sum(x[0] in 'ID' for x in e)}
        return {'strains': inst.strains[1:], 'reference': sequences.REFERENCE,
                'genes': [{'gene': gid, 'symbol': inst.genes[gid]['symbol'],
                           'systematic': inst.genes[gid]['systematic'], 'scores': by_gene[gid]}
                          for gid in ids if gid in by_gene],
                'left_out': [inst.genes[g]['symbol'] for g in ids if g not in by_gene]}

    @app.post(p + '/api/strain-alignment')
    def strain_alignment(req: StrainAlignmentRequest):
        """A gene's protein and coding DNA aligned across strains, as SGD's Strain Alignment shows them
        (gene_list.alignment: Clustal Omega for the proteins, the DNA laid onto them codon by codon)."""
        if len(inst.strains) < 2:
            raise HTTPException(404, 'no other strains for this MOD')
        if req.gene not in inst.genes:
            raise HTTPException(422, 'unknown gene %s' % req.gene)
        wanted = [s for s in inst.strains if req.strains is None or s in req.strains]
        if sequences.REFERENCE not in wanted:
            wanted.insert(0, sequences.REFERENCE)
        seqs, rows, missing = inst.sequences, [], []
        for s in wanted:
            cds, protein = seqs.gene(req.gene, 'coding', strain=s), seqs.gene(req.gene, 'protein', strain=s)
            if cds and protein and cds['seq']:
                rows.append((s, cds['seq'], protein['seq']))
            else:
                missing.append(s)
        g = inst.genes[req.gene]
        if not rows or rows[0][0] != sequences.REFERENCE:
            raise HTTPException(422, '%s has no coding sequence in %s' % (g['symbol'], sequences.REFERENCE))
        if len(rows) < 2:
            raise HTTPException(422, '%s is not in the gene models of any other strain%s' % (
                g['symbol'], ' chosen' if req.strains is not None else ''))
        try:
            a = alignment.align(rows)
        except ValueError as e:
            raise HTTPException(503, str(e))
        out = {'gene': req.gene, 'symbol': g['symbol'], 'systematic': g['systematic'],
               'url': inst.gene_url(req.gene), 'missing': missing, 'tree': alignment.parse_newick(a['tree']),
               'newick': a['tree'], 'clustalo': alignment.version()}
        for kind in ('protein', 'dna'):
            out[kind] = {'rows': [{'strain': s, 'aligned': seq, **c} for (s, seq), c in
                                  zip(a[kind], alignment.compare(a[kind]))],
                         'levels': ''.join(lev[0] for lev in alignment.column_levels([r[1] for r in a[kind]]))}
        return out

    @app.post(p + '/api/sequence-region')
    def region_sequence(req: RegionRequest):
        """A stretch of a chromosome (end before start: the minus strand)."""
        try:
            return inst.sequences.region(req.chrom, req.start, req.end, req.reverse)
        except ValueError as e:
            raise HTTPException(422, str(e))

    @app.post(p + '/api/sequence-analysis')
    def sequence_analysis(req: SequenceAnalysisRequest):
        """Restriction fragments or a six-frame translation of a gene's DNA, a chromosome region or a pasted
        sequence, as SGD's Gene/Sequence Resources and Restriction Mapper give them (EMBOSS restrict and remap and
        scan_for_matches there; REBASE's enzymes from Biopython here)."""
        if req.analysis not in ('restriction', 'six-frame'):
            raise HTTPException(422, 'analysis must be restriction or six-frame')
        if req.kind not in ('genomic', 'coding'):
            raise HTTPException(422, 'kind must be genomic or coding')
        try:
            seqs = inst.sequences
            if req.gene:
                if req.gene not in inst.genes:
                    raise ValueError('unknown gene %s' % req.gene)
                s = seqs.gene(req.gene, req.kind, req.up, req.down, req.reverse, req.strain)
                if s is None:
                    raise ValueError('%s has no %s DNA in %s' % (inst.genes[req.gene]['symbol'], req.kind,
                                                                 req.strain))
                s.update(symbol=inst.genes[req.gene]['symbol'], systematic=inst.genes[req.gene]['systematic'])
            elif req.chrom and req.start and req.end:
                s = seqs.region(req.chrom, req.start, req.end, req.reverse)
            elif req.sequence:
                seq = sequences.clean_dna(req.sequence)
                s = {'seq': sequences.reverse_complement(seq) if req.reverse else seq}
            else:
                raise ValueError('give a gene, a chromosome region or a DNA sequence')
        except ValueError as e:
            raise HTTPException(422, str(e))
        seq = s.pop('seq')
        if len(seq) > sequences.MAX_ANALYSIS:
            raise HTTPException(422, '%s bases; at most %s can be analyzed' % (
                format(len(seq), ','), format(sequences.MAX_ANALYSIS, ',')))
        cutting, not_cutting = sequences.restriction_sites(seq)
        table = seqs.code(req.gene) if req.gene else 3 if s.get('chrom') in sequences.MITOCHONDRIAL else 1
        kind = req.kind if req.gene else 'region' if req.chrom else 'pasted'
        out = dict(s, analysis=req.analysis, length=len(seq), kind=kind,
                   reverse=req.reverse, enzymes=cutting, not_cutting=not_cutting, table=table,
                   rebase=sequences.rebase_version())
        if req.analysis == 'six-frame':
            marked = [c for c in cutting if not req.max_cuts or len(c['cuts']) <= req.max_cuts]
            out.update(text=sequences.six_frame(seq, marked, table), max_cuts=req.max_cuts)
        return out

    @app.post(p + '/api/network')
    def network(req: NetworkRequest):
        return inst.network(genes_of(req, 1000), req.kinds, req.min_evidence, req.neighbors,
                            term_nodes=req.term_nodes, max_terms=req.max_terms)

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

    # A relative redirect (/sgd -> sgd/), so it also holds under a path prefix (/gene-list-explorer/sgd)
    @app.get(p, include_in_schema=False)
    def page_redirect():
        return Response(status_code=308, headers={'Location': p.rsplit('/', 1)[1] + '/'})


# The MOD logos in the Alliance masthead (static/img) and the MODs' home pages; [mod] logo and homepage override
MOD_BRANDING = {
    'sgd': ('alliance_logo_sgd.png', 'https://www.yeastgenome.org'),
    'wb': ('alliance_logo_wormbase.png', 'https://wormbase.org'),
    'mgi': (None, 'https://www.informatics.jax.org'),
    'rgd': (None, 'https://rgd.mcw.edu'),
    'zfin': (None, 'https://zfin.org'),
    'fb': (None, 'https://flybase.org'),
    'xbxl': (None, 'https://www.xenbase.org'),
    'xbxt': (None, 'https://www.xenbase.org'),
}

# The landing page lists the MODs in this order (others after them, by name)
MOD_ORDER = ['sgd', 'wb', 'mgi', 'rgd', 'zfin', 'fb', 'xbxl', 'xbxt', 'human']


# Paths the app also answers under when no proxy strips them (the dev server), as www has them, with the species
# each opens at (None: the landing page): /sequence-tools/<mod>/... is /<mod>/..., where the page offers only the
# sequence tools, and /gene-list-explorer/... is /.... Behind the Alliance's nginx the prefix is gone before the
# request gets here.
PATH_ALIASES = {'/sequence-tools': 'sgd/', '/gene-list-explorer': None}


class PathAliases:
    """ASGI middleware: serve PATH_ALIASES' paths as the paths under them; the alias itself opens its species."""

    def __init__(self, app):
        self.app = app

    async def __call__(self, scope, receive, send):
        if scope['type'] == 'http':
            path = scope['path']
            for alias, home in PATH_ALIASES.items():
                if path == alias or (path == alias + '/' and home):
                    await Response(status_code=301, headers={'Location': f'{alias}/{home or ""}'})(
                        scope, receive, send)
                    return
                if path.startswith(alias + '/'):
                    rest = path[len(alias):]
                    scope = dict(scope, path=rest, raw_path=rest.encode())
                    break
        await self.app(scope, receive, send)


def create_app(roots):
    app = FastAPI(title='Gene List Explorer', docs_url='/api/docs', openapi_url='/api/openapi.json')
    app.add_middleware(PathAliases)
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

    by_key = {i.key: i for i in instances}

    def any_columns():
        """Gene table columns across all species: each key once, in the order the species list them."""
        out = {}
        for inst in instances:
            for key, label, group in inst.columns():
                out.setdefault(key, (key, label, group))
        return list(out.values())

    @app.get('/api/species')
    def species():
        """The species served, for the landing page's pull-down, with the gene table columns for Any species."""
        return {'species': [{'key': i.key, 'name': i.cfg['mod']['name'], 'title': i.cfg['mod']['title'],
                             'species': i.cfg['mod']['species'], 'release': i.info.get('release'),
                             'genes': len(i.genes), 'example': i.cfg['mod'].get('example', ''),
                             'term_kinds': [{'key': k, 'label': v} for k, v in i.term_kinds.items()]}
                            for i in instances],
                'columns': any_columns(), 'max_list': MAX_LIST}

    @app.post('/api/any/resolve')
    def any_resolve(req: ResolveRequest):
        """Look the identifiers up in every species. rows: one per input and species that has it (in input order,
        then species order), plus one 'not found' row for inputs no species has."""
        per = {i.key: i.resolve(req.text, req.keep_duplicates, req.case_sensitive) for i in instances}
        order = {}
        for tok in (t for t in SPLIT.split(req.text) if t):
            order.setdefault(tok, len(order))
        rows, notes = [], {}
        # inputs matched in some species (a repeated gene is merged away unless keep_duplicates; it was found)
        found = {m['input'] for v in per.values() for m in v['matches']}
        for n, inst in enumerate(instances):
            for r in per[inst.key]['rows']:
                if r['gene_id']:
                    rows.append((order[r['input']], n, {**r, 'mod': inst.key}))
                elif r['status'] != 'not found':          # ambiguous in this species
                    notes.setdefault(r['input'], []).append('%s in %s' % (r['status'], inst.cfg['mod']['name']))
        for tok in order:
            if tok not in found:
                status = '; '.join(notes.get(tok, [])) or 'not found'
                rows.append((order[tok], len(instances), {'input': tok, 'gene_id': None, 'status': status,
                                                          'mod': None}))
        rows.sort(key=lambda x: x[:2])
        counts = {k: len(v['genes']) for k, v in per.items() if v['genes']}
        return {'rows': [r for _, _, r in rows], 'counts': counts,
                'unknown': [t for t in order if t not in found]}

    @app.post('/api/any/table')
    def any_table(req: AnyTableRequest):
        known = {c[0]: c[1] for c in any_columns()}
        cols = [c for c in (req.columns or ['id', 'symbol', 'name', 'description']) if c in known]
        if 'id' not in cols:
            cols.insert(0, 'id')
        if req.format == 'json' and len(req.rows) > MAX_LIST:
            raise HTTPException(422, 'too many genes to show; download the table instead')
        tables, urls = {}, {}
        for key in {r.mod for r in req.rows if r.mod in by_key}:
            inst = by_key[key]
            ids = list(dict.fromkeys(r.gene_id for r in req.rows if r.mod == key and r.gene_id in inst.genes))
            # columns another species has (its own orthologs, SGD's extra data) are blank here
            own = {c[0] for c in inst.columns()}
            tables[key] = dict(zip(ids, inst.gene_table(ids, [c for c in cols if c in own], req.with_ids)))
            urls.update({'%s|%s' % (key, g): inst.gene_url(g) for g in ids})
        out = []
        for r in req.rows:
            row = tables.get(r.mod, {}).get(r.gene_id)
            species_name = by_key[r.mod].cfg['mod']['species'] if r.mod in by_key else ''
            base = {c: '' for c in cols}
            out.append({'input': r.input, 'mod': r.mod or '', **base, **(row or {'id': r.status}),
                        'species': species_name})
        cols = ['input'] + cols
        known['input'] = 'Your input'
        if 'species' not in cols:
            cols.insert(2, 'species')
        if req.format == 'tsv':
            return tsv('alliance_gene_table.tsv', [known[c] for c in cols], [[r[c] for c in cols] for r in out])
        return {'columns': [{'key': c, 'label': known[c]} for c in cols], 'rows': out, 'urls': urls}

    @app.get('/', include_in_schema=False)
    def landing():
        return FileResponse(os.path.join(STATIC_DIR, 'landing.html'), headers={'Cache-Control': 'no-cache'})

    @app.get('/data-sources', include_in_schema=False)
    def data_sources():
        """Where each species' data comes from (a page to share, also outside the Alliance)."""
        return FileResponse(os.path.join(STATIC_DIR, 'data-sources.html'), headers={'Cache-Control': 'no-cache'})

    @app.get('/tools', include_in_schema=False)
    def tools():
        """What each species has and how each tool works (static/tools.html; edit it when a tool changes)."""
        return FileResponse(os.path.join(STATIC_DIR, 'tools.html'), headers={'Cache-Control': 'no-cache'})

    app.mount('/static', RevalidatedStatic(directory=STATIC_DIR), name='static')
    return app
