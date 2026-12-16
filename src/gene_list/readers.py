"""Readers for the Alliance files a build uses. Each yields plain tuples or dicts; build.py stores them."""
import gzip
import json
import re

XREF_PREFIX = {'NCBI_Gene': 'ncbi', 'UniProtKB': 'uniprot', 'ENSEMBL': 'ensembl', 'PANTHER': 'panther',
               'RefSeq': 'refseq'}


def opener(path):
    return gzip.open(path, 'rt', encoding='utf-8', errors='replace') if path.endswith('.gz') else \
        open(path, encoding='utf-8', errors='replace')


def tsv_rows(path):
    """Rows of an Alliance TSV as dicts: '#' lines and blank lines skipped, the first other line is the header."""
    with opener(path) as fh:
        header = None
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            cells = line.rstrip('\n').split('\t')
            if header is None:
                header = cells
                continue
            yield dict(zip(header, cells))


def read_bgi(path, taxon):
    """Genes from a BGI JSON file: one dict per gene of the taxon."""
    with opener(path) as fh:
        data = json.load(fh)['data']
    for rec in data:
        ent = rec['basicGeneticEntity']
        if ent.get('taxonId') != taxon:
            continue
        gid = ent['primaryId']
        xrefs = {}
        systematic = []
        for x in ent.get('crossReferences', []):
            # Xenbase packs several IDs into one: RefSeq:XP_041445376|RefSeq:NP_001089848
            for xid in x['id'].split('|'):
                prefix, _, local = xid.partition(':')
                kind = XREF_PREFIX.get(prefix)
                if kind:
                    xrefs.setdefault(kind, []).append(local)
                elif xid != gid and 'gene/spell' in x.get('pages', []):
                    systematic.append(local)       # SGD's systematic name / WB's public name in the SPELL link
        loc = (ent.get('genomeLocations') or [{}])[0]
        yield {
            'id': gid, 'symbol': rec.get('symbol') or gid, 'name': rec.get('name') or '',
            'synopsis': rec.get('geneSynopsis') or '', 'biotype': rec.get('soTermId') or '',
            'chromosome': loc.get('chromosome', ''), 'start': loc.get('startPosition'), 'end': loc.get('endPosition'),
            'strand': loc.get('strand', ''), 'assembly': loc.get('assembly', ''),
            'synonyms': ent.get('synonyms', []), 'secondary_ids': ent.get('secondaryIds', []),
            'systematic': systematic, 'xrefs': xrefs,
        }


WB_GFF_PROPS = {'interpolated_map_position': 'map_position', 'sequence_name': 'sequence_name'}


def read_gff_properties(path, gene_ids):
    """Gene properties from a MOD GFF that the gene files lack (WormBase: interpolated genetic map position, given
    only for genes without a mapped position; sequence name; WormPep IDs of the transcripts): (gene id, property,
    value)."""
    seen = set()
    with opener(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            c = line.rstrip('\n').split('\t')
            if len(c) < 9:
                continue
            a = dict(kv.split('=', 1) for kv in c[8].split(';') if '=' in kv)
            if c[2] == 'gene':
                g = a.get('curie') or a.get('gene_id')
                for attr, prop in WB_GFF_PROPS.items():
                    if g in gene_ids and a.get(attr) and (g, prop) not in seen:
                        seen.add((g, prop))
                        yield g, prop, a[attr]
            elif a.get('wormpep') and a.get('Parent', '').startswith('Gene:'):
                g = 'WB:' + a['Parent'][5:]
                if g in gene_ids and (g, a['wormpep']) not in seen:
                    seen.add((g, a['wormpep']))
                    yield g, 'wormpep', a['wormpep']


def read_paralogs(path, gene_ids):
    """Paralog pairs from an Alliance PARALOGY file: (gene id, paralog id, rank, identity, similarity, methods).
    The files give gene IDs with a DRSC: prefix (DRSC:S000028519, DRSC:FBgn...); the MOD prefix is put back by
    matching the local ID to the MOD's genes."""
    by_local = {g.split(':', 1)[1]: g for g in gene_ids}

    def gene(ident):
        ident = re.sub(r'^DRSC:', '', ident)       # DRSC:HGNC:5 -> HGNC:5; DRSC:S000028519 -> S000028519
        return ident if ident in gene_ids else by_local.get(ident)

    with opener(path) as fh:
        data = json.load(fh)['data']
    for r in data:
        a, b = gene(r['gene1']), gene(r['gene2'])
        if a and b and a != b:
            yield a, b, r.get('rank'), r.get('identity'), r.get('similarity'), \
                '|'.join(r.get('predictionMethodsMatched', []))


def read_descriptions(path):
    """{gene id: automated description} from GENE-DESCRIPTION-TSV."""
    out = {}
    with opener(path) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            cells = line.rstrip('\n').split('\t')
            if len(cells) >= 3 and cells[2] and cells[2] != 'No description available':
                out[cells[0]] = cells[2]
    return out


_SYNONYM = re.compile(r'"((?:[^"\\]|\\.)*)"\s+(\w+)')     # synonym: "text" SCOPE [xrefs]


def read_obo(path, namespaces=None):
    """{term id: {'name', 'namespace', 'parents', 'subsets', 'synonyms'}} for non-obsolete terms (parents over is_a
    and part_of; subsets such as GO's slims; only EXACT synonyms, other names for the very same term)."""
    terms, cur = {}, None

    def flush():
        if cur and cur.get('id') and not cur.get('obsolete'):
            if namespaces is None or cur.get('namespace') in namespaces:
                terms[cur['id']] = cur

    with opener(path) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if line.startswith('['):
                flush()
                cur = ({'parents': [], 'name': '', 'namespace': '', 'subsets': [], 'synonyms': []}
                       if line == '[Term]' else None)
            elif cur is not None and ': ' in line:
                key, val = line.split(': ', 1)
                if key == 'id':
                    cur['id'] = val
                elif key == 'name':
                    cur['name'] = val
                elif key == 'namespace':
                    cur['namespace'] = val
                elif key == 'is_obsolete' and val == 'true':
                    cur['obsolete'] = True
                elif key == 'is_a':
                    cur['parents'].append(val.split(' ', 1)[0])
                elif key == 'relationship' and val.startswith('part_of '):
                    cur['parents'].append(val.split(' ')[1])
                elif key == 'subset':
                    cur['subsets'].append(val.split(' ', 1)[0])
                elif key == 'synonym':
                    m = _SYNONYM.match(val)
                    if m and m.group(2) == 'EXACT':
                        cur['synonyms'].append(m.group(1).replace('\\"', '"'))
    flush()
    for t in terms.values():
        t['parents'] = [p for p in t['parents'] if p in terms]
    return terms


GO_ASPECT = {'P': 'biological_process', 'F': 'molecular_function', 'C': 'cellular_component'}


def read_gaf(path):
    """GO annotations: (gene id, GO id, aspect, qualifier, evidence, reference, with, source). NOT annotations
    are kept (qualifier says so); enrichment skips them."""
    with opener(path) as fh:
        for line in fh:
            if line.startswith('!'):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 15:
                continue
            # column 2 is the gene's ID with its prefix (MGI:101757, HGNC:100) or without (S000000001, FBgn0000008)
            gid = f[1] if ':' in f[1] else '%s:%s' % (f[0], f[1])
            yield gid, f[4], f[8], f[3], f[6], f[5], f[7], f[14]


def read_phenotypes(path, gene_ids):
    """Gene-level phenotype annotations: (gene id, [term ids in order], statement, reference). Annotations of
    alleles and other entities are skipped; the Alliance files also list them under the gene."""
    with opener(path) as fh:
        data = json.load(fh)['data']
    for rec in data:
        gid = rec['objectId']
        if gid not in gene_ids:
            continue
        terms = sorted(rec.get('phenotypeTermIdentifiers', []), key=lambda t: t.get('termOrder', 0))
        terms = [re.sub(r'^WB:(?=WBPhenotype:)', '', t['termId']) for t in terms]
        ev = rec.get('evidence', {})
        ref = ev.get('publicationId') or (ev.get('crossReference') or {}).get('id', '')
        # ZFIN statements italicise gene names with HTML (cardiac ventricle <i>tbx2b</i> expression)
        yield gid, terms, re.sub(r'<[^>]+>', '', rec.get('phenotypeStatement', '')), ref


def read_disease(path, gene_ids):
    """Gene-level disease annotations: (gene id, DOID, association, evidence code name, ortholog, reference)."""
    for r in tsv_rows(path):
        if r.get('DBobjectType') != 'gene' or r.get('DBObjectID') not in gene_ids:
            continue
        yield (r['DBObjectID'], r['DOID'], r['AssociationType'], r.get('EvidenceCodeName', ''),
               r.get('WithOrtholog', ''), r.get('Reference', ''))


def read_expression(path, gene_ids):
    """Expression annotations: (gene id, location, stage, assay, term id, reference)."""
    for r in tsv_rows(path):
        if r.get('GeneID') not in gene_ids:
            continue
        term = r.get('AnatomyTermID') or r.get('CellularComponentID') or ''
        yield (r['GeneID'], r.get('Location', ''), r.get('StageTerm', ''), r.get('AssayTermName', ''), term,
               r.get('Reference', ''))


def read_orthologs(path, gene_ids):
    """Orthologs of the MOD's genes: (gene id, ortholog id, symbol, species, algorithms matched, out of, best,
    best reverse)."""
    for r in tsv_rows(path):
        a, b = r.get('Gene1ID'), r.get('Gene2ID')
        if a in gene_ids and b not in gene_ids:
            yield (a, b, r['Gene2Symbol'], r['Gene2SpeciesName'], int(r['AlgorithmsMatch'] or 0),
                   int(r['OutOfAlgorithms'] or 0), r['IsBestScore'] == 'Yes', r['IsBestRevScore'] == 'Yes')


def read_alleles(path, gene_ids):
    """Alleles and variants by gene: (gene id, allele id, allele symbol, variant type, consequence)."""
    seen = set()
    for r in tsv_rows(path):
        gid = r.get('AlleleAssociatedGeneId') or r.get('VariantAffectedGeneId')
        if gid not in gene_ids:
            continue
        key = (gid, r['AlleleId'], r.get('VariantId', ''))
        if key in seen:
            continue
        seen.add(key)
        yield gid, r['AlleleId'], r.get('AlleleSymbol', ''), r.get('VariantsTypeName', ''), \
            r.get('MostSevereConsequenceName', '')


MI_NAME = re.compile(r'psi-mi:"(MI:\d+)"\((.*?)\)')


def _mi(cell):
    return '|'.join(m.group(2) for m in MI_NAME.finditer(cell))


def read_interactions(path, kind, id_map, taxid):
    """PSI-MITAB 2.7 interactions between two genes of the taxon: (gene a, gene b, kind, method, type, reference,
    source, interaction id). kind is 'genetic' or 'molecular'; molecular rows between two proteins are
    'physical'. id_map maps the identifiers MITAB uses (entrez, uniprot, wormbase, systematic
    names) to gene ids; rows whose partners can't both be mapped are skipped."""
    tax = 'taxid:%s' % taxid.split(':')[1]

    def gene(*cells):
        for cell in cells:
            for ident in cell.split('|'):
                _, _, local = ident.partition(':')
                local = local.split('(')[0].strip('"')
                g = id_map.get(local) or id_map.get(local.upper())
                if g:
                    return g
        return None

    with opener(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 15 or not f[9].startswith(tax) or not f[10].startswith(tax):
                continue
            if len(f) > 35 and f[35] == 'true':      # negative results
                continue
            a, b = gene(f[0], f[2]), gene(f[1], f[3])
            if not a or not b:
                continue
            refs = [x.split(':', 1)[1] for x in f[8].split('|') if x.startswith('pubmed:')]
            row_kind = kind
            if kind == 'molecular' and len(f) > 21 and 'protein' in f[20] and 'protein' in f[21]:
                row_kind = 'physical'
            yield (a, b, row_kind, _mi(f[6]), _mi(f[11]), 'PMID:' + refs[0] if refs else '', _mi(f[12]),
                   f[13].split('|')[0])
