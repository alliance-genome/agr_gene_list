'use strict';
// Gene List Explorer page. The page is served at /<mod>/ and talks to ./api/.

const $ = (sel) => document.querySelector(sel);
const DEFAULT_COLUMNS = ['id', 'symbol', 'name', 'description', 'biotype', 'go_process', 'phenotype', 'disease',
  'ortholog:Homo sapiens'];
// Network edge colours by kind; the kinds a MOD offers come from its config
const EDGE_COLORS = { physical: '#1f77b4', genetic: '#2ca02c', molecular: '#17becf', shared_go: '#ff7f0e',
  shared_phenotype: '#9467bd', shared_disease: '#d62728', regulation: '#8c564b', shared_complex: '#e377c2',
  shared_pathway: '#bcbd22', shared_domain: '#7f7f7f', coexpression: '#e6a700', shared_paper: '#4c6fa8',
  paralog: '#0b8a6a' };
const DATASET_FIELDS = ['title', 'first_author', 'year'];

let cfg = null;
let served = null;         // every species served (../api/species), for the species pull-down and orthologs
agGrid.ModuleRegistry.registerModules([agGrid.AllCommunityModule]);
const GRID_THEME = agGrid.themeQuartz.withParams({ fontSize: 14, headerFontSize: 13 });
let genes = [];            // resolved genes: [{id, symbol, name, url}]
let inputRows = null;      // one gene table row per input: [{input, gene_id, status}]
let network = null;
let spellQuery = [];
let source = 'paste';
let sourceNote = null;     // where the list came from when it was made from a term
let chosenTerm = null;
const EVIDENCE_LABELS = { experimental: 'Experimental', phylogenetic: 'Phylogenetic', computational: 'Computational',
  author: 'Author or curator statement' };

function el(tag, attrs, ...children) {
  const node = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (k === 'class') node.className = v;
    else if (k.startsWith('on')) node.addEventListener(k.slice(2), v);
    else if (v !== null && v !== undefined && v !== false) node.setAttribute(k, v === true ? '' : v);
  }
  for (const c of children.flat()) {
    if (c !== null && c !== undefined && c !== false) node.append(c instanceof Node ? c : String(c));
  }
  return node;
}

async function api(path, body) {
  const opts = body === undefined ? {} : {
    method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body),
  };
  const resp = await fetch('api/' + path, opts);
  if (!resp.ok) {
    let msg = resp.statusText;
    try {
      const j = await resp.json();
      msg = typeof j.detail === 'string' ? j.detail : JSON.stringify(j.detail);
    } catch (e) { /* not JSON */ }
    throw new Error(msg);
  }
  return resp;
}

const json = async (path, body) => (await api(path, body)).json();

async function download(path, body, filename) {
  const blob = await (await api(path, body)).blob();
  saveBlob(blob, filename);
}

function saveBlob(blob, filename) {
  const a = el('a', { href: URL.createObjectURL(blob), download: filename });
  document.body.append(a);
  a.click();
  setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 1000);
}

function saveTsv(filename, header, rows) {
  const clean = (v) => (v === null || v === undefined ? '' : String(v).replace(/[\t\n]/g, ' '));
  const text = [header, ...rows].map((r) => r.map(clean).join('\t')).join('\n') + '\n';
  saveBlob(new Blob([text], { type: 'text/tab-separated-values' }), filename);
}

function busy(target, text) {
  target.replaceChildren(el('p', { class: 'busy' }, text || 'Working…'));
}

function fail(target, err) {
  target.replaceChildren(el('p', { class: 'error' }, err.message || String(err)));
}

const geneIds = () => genes.map((g) => g.id);
const geneLink = (g) => el('a', { href: g.url, target: 'gene' }, g.symbol);
// A p-value below the smallest double (~1e-308) comes back as 0; show it as a bound, not as zero
const P_FLOOR = '<1e-300';
const fmtP = (p) => (p === 0 ? P_FLOOR : p < 0.001 ? p.toExponential(1) : p.toPrecision(2));
const tsvP = (p) => (p === 0 ? P_FLOOR : p);

// ----- start-up

async function init() {
  [cfg, served] = await Promise.all([json('config'),
    fetch('../api/species').then((r) => (r.ok ? r.json() : null)).catch(() => null)]);
  document.title = siteTitle();
  // under /sequence-tools/ the page is the species' Sequence Tools (only SGD has them: no species menu)
  if (sequenceSite()) document.body.classList.add('sequence-site');
  allianceTheme({ base: '../', title: siteTitle(), logo: cfg.logo, homepage: cfg.homepage, release: cfg.release,
    crumbs: sequenceSite() ? [{ text: 'Sequence Tools', href: './' }, { text: cfg.species }]
      : [{ text: 'Gene List Explorer', href: '../' }, speciesCrumb()] });
  $('#release').textContent = `Data: Alliance release ${cfg.release} (${cfg.species}).`;
  $('#gene-count').textContent = cfg.gene_count.toLocaleString();
  $('#footer').textContent = `Built ${cfg.built} from Alliance release ${cfg.release}. ` + (sequenceSite()
    ? `${siteTitle()} brings SGD's sequence tools to the Alliance: Gene/Sequence Resources, PatMatch, Primer `
      + 'Design, Restriction Mapper, Strain Alignment and Variant Viewer. '
    : 'Gene List Explorer includes SGD\'s Gene List Analysis, GO Term Finder and GO Slim Mapper, '
      + 'and WormBase and Alliance SimpleMine. ');
  $('#footer').append(Object.assign(document.createElement('a'),
    {href: '../data-sources', textContent: 'Where the data comes from'}), ' · ',
  Object.assign(document.createElement('a'), {href: '../tools', textContent: 'How the tools work'}), '.');
  buildSourceTabs();
  buildColumnPicker();
  buildCategoryPicker();
  buildEdgePicker();
  buildDownloads();
  $('#example').onclick = () => { $('#genes').value = cfg.example; sourceNote = null; };
  $('#genes').addEventListener('input', () => { sourceNote = null; });
  $('#clear').onclick = () => { $('#genes').value = ''; $('#resolve').replaceChildren(); $('#results').hidden = true; };
  $('#file').onchange = async (e) => {
    const f = e.target.files[0];
    if (f) $('#genes').value = await f.text();
  };
  $('#analyze').onclick = analyze;
  $('#all-genes').onclick = () => download('table', { all_genes: true, columns: chosenColumns(), format: 'tsv' },
    `${cfg.key}_all_genes.tsv`).catch((e) => alert(e.message));
  for (const b of document.querySelectorAll('.tabs button')) b.onclick = () => showTab(b.dataset.tab);
  $('#show-table').onclick = showTable;
  $('#table-tsv').onclick = () => download('table', { ...tableRequest(), format: 'tsv' },
    `${cfg.key}_gene_table.tsv`).catch((e) => alert(e.message));
  $('#run-enrichment').onclick = runEnrichment;
  $('#tea').onchange = () => drawn.enrichment && runEnrichment();
  for (const r of document.querySelectorAll('[name=enrich-method]')) r.onchange = chooseEnrichMethod;
  $('#run-gotf').onclick = runGoTermFinder;
  $('#gotf-fdr').onchange = () => { gotfFdrChosen = true; };
  buildSlimPicker();
  buildSequences();
  buildChromosomeMap();
  $('#run-network').onclick = runNetwork;
  $('#layout').onchange = () => network && network.layout(layoutOptions()).run();
  $('#show-alone').onchange = runNetwork;
  // a changed connection kind or setting redraws the network at once (Draw does it again)
  for (const id of ['#edge-kinds', '#min-evidence', '#neighbors']) {
    $(id).addEventListener('change', () => drawn.network && runNetwork());
  }
  $('#term-nodes').onchange = runNetwork;
  $('#heat-order').onchange = () => lastHeat && drawHeatmap();
  $('#heat-tsv').onclick = heatTsv;
  $('#network-tsv').onclick = networkTsv;
  $('#run-expression').onclick = runExpression;
  $('#run-expression').hidden = !cfg.spell;
  $('.tabs [data-tab=expression]').hidden = !cfg.spell;      // only MODs with a SPELL have expression
  $('.tabs [data-tab=pathways]').hidden = !hasPathways();     // only MODs with pathways (SGD: YeastPathways)
  if (hasPathways()) $('#pathway-browser').replaceChildren(pathwayBrowser($('#pathway-detail')));
}

// Each tab's results are made the first time the tab is opened for a list (grids and the network need a
// visible container to lay out).
const drawn = { genes: false, enrichment: false, network: false, expression: false, goslim: false,
  sequences: false, chromosomes: false, pathways: false };

function showTab(name) {
  for (const b of document.querySelectorAll('.tabs button')) b.classList.toggle('active', b.dataset.tab === name);
  for (const t of document.querySelectorAll('.tab')) t.hidden = t.id !== 'tab-' + name;
  if (name === 'genes' && !drawn.genes) showTable();
  if (name === 'enrichment' && !drawn.enrichment) runEnrichment();
  if (name === 'goslim' && !drawn.goslim) runSlim();
  if (name === 'sequences' && !drawn.sequences) runSequences();
  if (name === 'chromosomes' && !drawn.chromosomes) runChromosomeMap();
  if (name === 'network') {
    if (!drawn.network) {
      runNetwork();
      runInteractions();
    } else if (network) network.resize();
  }
  if (name === 'expression' && cfg.spell && !drawn.expression) runExpression();
  if (name === 'pathways' && !drawn.pathways) runListPathways();
}

// ----- resolving the list

async function analyze() {
  const box = $('#resolve');
  if (!$('#genes').value.trim()) {
    box.replaceChildren(el('p', { class: 'warn' }, 'Paste or upload some genes first.'));
    return;
  }
  busy(box, 'Looking up the genes…');
  let res;
  try {
    res = await json('resolve', { text: $('#genes').value, keep_duplicates: $('#keep-duplicates').checked,
      case_sensitive: $('#case-sensitive').checked });
  } catch (e) {
    fail(box, e);
    return;
  }
  genes = res.genes;
  for (const f of pmSyncs) f();          // PatMatch's "only my list" follows the list
  inputRows = res.rows;
  // (no orthologs picker when the server has no other species: replaceChildren would print its null)
  box.replaceChildren(...(sourceNote ? [el('p', { class: 'source-note' }, sourceNote)] : []), resolveSummary(res),
    ...[orthologPicker(), genes.length ? combinePicker() : null].filter(Boolean));
  if (!genes.length && !res.ambiguous.length) return;
  startAnalysis();
}

function resolveSummary(res) {
  const out = el('div', { class: 'resolve' });
  const mapping = el('button', { class: 'link small' }, 'Download mapping (TSV)');
  mapping.onclick = () => {
    const byId = Object.fromEntries(res.genes.map((g) => [g.id, g]));
    saveTsv(`${cfg.key}_gene_mapping.tsv`, ['Input', 'Status', 'Matched as', 'Gene ID', 'Symbol'], [
      ...res.matches.map((m) => [m.input, 'matched', m.matched_by, m.gene_id, (byId[m.gene_id] || {}).symbol]),
      ...res.ambiguous.map((a) => [a.input, 'ambiguous', '', a.candidates.map((c) => c.id).join(','),
        a.candidates.map((c) => c.symbol).join(',')]),
      ...res.unknown.map((u) => [u, 'not found', '', '', '']),
    ]);
  };
  out.append(el('p', {}, el('b', {}, `${genes.length} genes`), ' recognised',
    res.unknown.length ? `, ${res.unknown.length} not found` : '',
    res.ambiguous.length ? `, ${res.ambiguous.length} match more than one gene` : '', '. ', mapping));
  if (res.unknown.length) {
    out.append(el('p', { class: 'warn' }, 'Not found: ', res.unknown.slice(0, 100).join(', '),
      res.unknown.length > 100 ? ' …' : ''));
  }
  if (res.ambiguous.length) {
    const list = el('div', { class: 'ambiguous' }, el('p', {}, 'Pick the gene you meant (or leave it out):'));
    for (const a of res.ambiguous) {
      const sel = el('select', { 'data-input': a.input }, el('option', { value: '' }, '— leave out —'),
        a.candidates.map((c) => el('option', { value: c.id }, `${c.symbol} (${c.id}) ${c.name || ''}`)));
      sel.onchange = () => {
        const c = a.candidates.find((x) => x.id === sel.value);
        genes = genes.filter((g) => !a.candidates.some((x) => x.id === g.id));
        if (c) genes.push(c);
        const row = inputRows.find((r) => r.input === a.input && (!r.gene_id || a.candidates.some((x) =>
          x.id === r.gene_id)));
        if (row) Object.assign(row, c ? { gene_id: c.id, status: 'matched' } : { gene_id: null,
          status: `matches ${a.candidates.length} genes` });
        out.querySelector('b').textContent = `${genes.length} genes`;
        startAnalysis();
      };
      list.append(el('label', {}, a.input, ' ', sel));
    }
    out.append(list);
  }
  return out;
}

function startAnalysis() {
  $('#results').hidden = !genes.length;
  if (!genes.length) return;
  network = null;
  drawn.genes = drawn.enrichment = drawn.network = drawn.expression = drawn.goslim = drawn.sequences = false;
  drawn.chromosomes = drawn.pathways = false;
  $('#seq-primers').replaceChildren();
  $('#seq-alignment').replaceChildren();
  $('#seq-variants').replaceChildren();
  $('#enrichment').replaceChildren();
  $('#datasets').replaceChildren();
  $('#heatmap').replaceChildren();
  $('#cy').replaceChildren();
  $('#network-info').replaceChildren();
  $('#interaction-list').replaceChildren();
  $('#gene-grid').replaceChildren();
  // stay on the tab the user is on (they may have switched while the list was looked up)
  const active = document.querySelector('.tabs button.active');
  showTab(active ? active.dataset.tab : 'genes');
}

// ----- starting from a chromosome region (FlyBase's CytoSearch, RGD's region input): the genes overlapping it,
// or wholly inside it, in order along the chromosome

const fmtBp = (n) => Math.round(n).toLocaleString();
let regionResult = null;

function regionSourceForm() {
  const box = $('#source-region');
  if (box.childElementCount) return;
  const chroms = cfg.region_chromosomes || [];
  const chrom = el('select', { id: 'region-chrom', 'aria-label': 'Chromosome' }, ...chroms.map((c) => el('option',
    { value: c.name }, `${c.name} (${(c.length / 1e6).toFixed(c.length < 1e7 ? 2 : 1)} Mb)`)));
  const start = el('input', { id: 'region-start', type: 'text', inputmode: 'numeric', placeholder: 'start',
    size: 12, 'aria-label': 'Start (bp)' });
  const end = el('input', { id: 'region-end', type: 'text', inputmode: 'numeric', placeholder: 'end', size: 12,
    'aria-label': 'End (bp)' });
  const text = el('input', { id: 'region-text', type: 'text', placeholder: `e.g. ${chroms[0] ? chroms[0].name : 'chr1'}`
    + ':100000-200000', size: 28, 'aria-label': 'Region as chromosome:start-end' });
  const within = el('input', { id: 'region-within', type: 'checkbox' });
  const go = el('button', { class: 'primary' }, 'Find the genes');
  go.onclick = findRegionGenes;
  for (const i of [start, end, text]) {
    i.addEventListener('keydown', (e) => { if (e.key === 'Enter') findRegionGenes(); });
  }
  text.addEventListener('input', () => { if (text.value.trim()) { start.value = ''; end.value = ''; } });
  box.replaceChildren(
    el('p', { class: 'note' }, 'The genes in a stretch of a chromosome, in order along it. Leave the start or end '
      + 'empty to go to that end of the chromosome.'),
    el('div', { class: 'row' }, el('label', {}, 'Chromosome ', chrom), el('label', {}, 'from ', start),
      el('label', {}, 'to ', end), el('span', { class: 'note' }, 'bp')),
    el('div', { class: 'row' }, el('label', {}, 'or type a region ', text)),
    el('div', { class: 'row' }, el('label', {}, within, ' Only genes wholly inside the region (otherwise: any '
      + 'gene overlapping it)')),
    el('div', { class: 'row' }, go), el('div', { id: 'region-out' }));
}

async function findRegionGenes() {
  regionSourceForm();
  const out = $('#region-out');
  const num = (v) => (v.trim() ? Number(v.replace(/[,\s]/g, '')) : null);
  let chrom = $('#region-chrom').value;
  let start = num($('#region-start').value);
  let end = num($('#region-end').value);
  const typed = $('#region-text').value.trim();
  if (typed) {
    const m = typed.match(/^([^:\s]+)\s*(?::\s*([\d,]+)\s*(?:-|\.\.)\s*([\d,]+))?$/);
    if (!m) {
      out.replaceChildren(el('p', { class: 'warn' }, 'Type a region as chromosome:start-end, e.g. chrIV:100000-200000, '
        + 'or a chromosome alone.'));
      return;
    }
    [chrom, start, end] = [m[1], m[2] ? num(m[2]) : null, m[3] ? num(m[3]) : null];
  }
  if ((start !== null && Number.isNaN(start)) || (end !== null && Number.isNaN(end))) {
    out.replaceChildren(el('p', { class: 'warn' }, 'The start and end are base positions, e.g. 100000.'));
    return;
  }
  busy(out, 'Finding the genes…');
  const q = new URLSearchParams({ chrom, within: $('#region-within').checked });
  if (start !== null) q.set('start', start);
  if (end !== null) q.set('end', end);
  try {
    regionResult = await json(`region-genes?${q}`);
  } catch (e) {
    fail(out, e);
    return;
  }
  const r = regionResult;
  const sel = $('#region-chrom');
  if ([...sel.options].some((o) => o.value === r.chrom)) sel.value = r.chrom;
  const where = `${r.chrom}:${fmtBp(r.start)}-${fmtBp(r.end)}`;
  const n = r.genes.length;
  const use = el('button', { class: 'primary' }, n > cfg.max_list ? `Analyze the first ${cfg.max_list.toLocaleString()}`
    : `Analyze these ${n.toLocaleString()} genes`);
  use.disabled = !n;
  use.onclick = () => {
    const list = r.genes.slice(0, cfg.max_list);
    $('#genes').value = list.map((g) => g.id).join('\n');
    showSource('paste');
    sourceNote = [`The ${r.total.toLocaleString()} genes ${r.within ? 'wholly inside' : 'overlapping'} ${where}`
      + (list.length < r.total ? `; the first ${list.length.toLocaleString()} along it` : '') + '.'];
    analyze();
  };
  const save = el('button', { class: 'link small' }, 'Download TSV');
  save.onclick = () => saveTsv(`${cfg.key}_${r.chrom}_${r.start}-${r.end}_genes.tsv`, ['gene id', 'symbol',
    'name', 'chromosome', 'start', 'end', 'strand', 'biotype'], r.genes.map((g) => [g.id, g.symbol, g.name, r.chrom,
    g.start, g.end, g.strand, g.biotype]));
  const shown = r.genes.slice(0, 200);
  out.replaceChildren(
    el('p', {}, el('b', {}, `${r.total.toLocaleString()} genes`), ` ${r.within ? 'wholly inside' : 'overlapping'} `
      + `${where} (${fmtBp(r.end - r.start + 1)} bp).`),
    el('div', { class: 'row' }, use, n ? save : ''),
    n ? el('div', { class: 'scroll seq-table region-table' }, el('table', { class: 'grid' },
      el('thead', {}, el('tr', {}, ...['Gene', 'Name', 'Start', 'End', 'Strand', 'Biotype'].map((h) => el('th', {},
        h)))),
      el('tbody', {}, ...shown.map((g) => el('tr', {}, el('td', {}, geneLink(g)), el('td', {}, g.name || ''),
        el('td', { class: 'n' }, fmtBp(g.start)), el('td', { class: 'n' }, fmtBp(g.end)), el('td', {}, g.strand || ''),
        el('td', {}, (g.biotype || '').replace(/_/g, ' '))))))) : '',
    n > shown.length ? el('p', { class: 'note' }, `The first ${shown.length} are shown; the download has them all.`)
      : '');
}

// ----- combining lists (RGD's OLGA): the list analyzed with another list, as their overlap, their union or
// the genes of only one of them

function combinePicker() {
  const other = el('textarea', { rows: 4, spellcheck: 'false', placeholder: 'Paste the other list (names or IDs)',
    'aria-label': 'The other list' });
  const go = el('button', {}, 'Compare');
  const out = el('div');
  go.onclick = async () => {
    if (!other.value.trim()) {
      out.replaceChildren(el('p', { class: 'warn' }, 'Paste the other list first.'));
      return;
    }
    busy(out, 'Looking up the other list…');
    let res;
    try {
      res = await json('resolve', { text: other.value, case_sensitive: $('#case-sensitive').checked });
    } catch (e) {
      fail(out, e);
      return;
    }
    const mine = genes.map((g) => g.id);
    const mineSet = new Set(mine);
    const theirs = res.genes.map((g) => g.id);
    const theirSet = new Set(theirs);
    const sets = [
      ['In both lists', mine.filter((g) => theirSet.has(g))],
      ['In either list', [...new Set([...mine, ...theirs])]],
      ['Only in this list', mine.filter((g) => !theirSet.has(g))],
      ['Only in the other list', theirs.filter((g) => !mineSet.has(g))],
    ];
    const lost = res.rows.filter((r) => !r.gene_id).length;
    out.replaceChildren(
      el('p', { class: 'note' }, `This list: ${mine.length.toLocaleString()} genes; the other: `
        + `${theirs.length.toLocaleString()} genes` + (lost ? ` (${lost} names not found)` : '') + '.'),
      el('div', { class: 'row' }, ...sets.map(([label, ids]) => {
        const b = el('button', {}, `${label} (${ids.length.toLocaleString()})`);
        b.disabled = !ids.length;
        b.onclick = () => {
          $('#genes').value = ids.join('\n');
          sourceNote = [`${label}: ${ids.length.toLocaleString()} genes, from a list of ${mine.length} and one of `
            + `${theirs.length}.`];
          analyze();
          window.scrollTo({ top: 0, behavior: 'smooth' });
        };
        return b;
      })));
  };
  return el('details', { class: 'combine' }, el('summary', {}, 'Combine with another list (overlap, union, '
    + 'difference)'), other, el('div', { class: 'row' }, go), out);
}

// ----- starting from a term (GO, phenotype, disease)

function buildSourceTabs() {
  const tabs = $('#source-tabs');
  for (const k of cfg.term_kinds) tabs.append(el('button', { 'data-source': k.key }, k.label));
  if ((cfg.region_chromosomes || []).length) {
    tabs.append(el('button', { 'data-source': 'region' }, 'Chromosome region'));
  }
  for (const b of tabs.querySelectorAll('button')) b.onclick = () => showSource(b.dataset.source);
  $('#term-evidence').append(el('span', { class: 'note' }, 'GO evidence:'), ...cfg.go_evidence.map((g) =>
    el('label', {}, el('input', { type: 'checkbox', value: g, checked: true }), ' ', EVIDENCE_LABELS[g] || g)));
  let timer = null;
  $('#term-q').addEventListener('input', () => {
    clearTimeout(timer);
    timer = setTimeout(searchTerms, 200);
  });
  $('#term-q').addEventListener('keydown', (e) => {
    if (e.key === 'Enter') {
      const first = $('#term-hits').querySelector('li');
      if (first) first.click();
    }
  });
  for (const id of ['#term-descendants', '#term-ortho', '#top-n', '#term-qual']) $(id).onchange = countTermGenes;
  // SGD phenotypes can be limited to one qualifier; by default "normal" (no phenotype observed) is left out
  $('#term-qual').append(el('option', { value: '!normal' }, 'Any except normal (no phenotype observed)'),
    ...cfg.phenotype_qualifiers.map((q) => el('option', { value: q }, q)));
  $('#browse-terms').onclick = toggleBrowse;
  $('#term-evidence').onchange = countTermGenes;
  $('#term-genes').onclick = analyzeTerm;
}

function showSource(name) {
  source = name;
  for (const b of $('#source-tabs').querySelectorAll('button')) b.classList.toggle('active', b.dataset.source === name);
  $('#source-paste').hidden = name !== 'paste';
  $('#source-term').hidden = name === 'paste' || name === 'region';
  $('#source-region').hidden = name !== 'region';
  if (name === 'region') {
    regionSourceForm();
    return;
  }
  if (name === 'paste') return;
  const kind = cfg.term_kinds.find((k) => k.key === name);
  $('#term-label').textContent = {
    go: 'GO term (name or ID, e.g. autophagy or GO:0006914)',
    phenotype: 'Phenotype (name or ID)',
    disease: 'Human disease (name or DOID, e.g. Parkinson\'s disease)',
    anatomy: 'Anatomy term where the genes are expressed (name or ID, e.g. pharynx)',
    complex: 'Macromolecular complex (name or Complex Portal ID)',
    pathway: 'Pathway (YeastPathways name)',
    regulator: 'Transcriptional regulator (gene name); the list is its targets',
    domain: 'Protein domain (InterPro name or ID)',
    goslim: 'GO slim term (name or GO ID)',
    chemical: 'Chemical (in mutant phenotypes, e.g. hydroxyurea)',
    paper: 'Paper (PubMed ID, or words from the citation such as author and title)',
    coexpression: 'Gene (its top co-expressed genes in SPELL)',
  }[name] || kind.label;
  $('#term-descendants').parentElement.parentElement.hidden =
    !['go', 'phenotype', 'disease', 'anatomy'].includes(name);
  $('#term-evidence').hidden = name !== 'go';
  $('#term-orthology').hidden = name !== 'disease';
  $('#term-top').hidden = name !== 'coexpression';
  $('#term-qualifier').hidden = !(name === 'phenotype' && cfg.phenotype_qualifiers.length);
  $('#browse-terms').hidden = !cfg.browse_kinds.includes(name);
  $('#browse-terms').textContent = 'Browse the terms';
  $('#term-browse').hidden = true;
  $('#term-q').value = '';
  $('#term-hits').hidden = true;
  chooseTerm(null);
  $('#term-q').focus();
}

async function searchTerms() {
  const q = $('#term-q').value.trim();
  const hits = $('#term-hits');
  if (q.length < 2) {
    hits.hidden = true;
    return;
  }
  let res;
  try {
    res = await json(`terms?kind=${source}&q=${encodeURIComponent(q)}`);
  } catch (e) {
    return;
  }
  if (q !== $('#term-q').value.trim()) return;           // a newer search is on its way
  hits.replaceChildren(...(res.terms.length ? res.terms.map((t) => {
    const li = el('li', {}, el('span', { class: 'term' }, t.name),
      ...(t.synonym ? [el('span', { class: 'note' }, ` (synonym: ${t.synonym})`)] : []),
      el('span', { class: 'id' }, ` ${t.id}`),
      el('span', { class: 'note' }, ` ${t.namespace ? t.namespace + ' · ' : ''}${t.genes} genes`));
    li.onclick = () => {
      hits.hidden = true;
      $('#term-q').value = t.name;
      chooseTerm(t);
    };
    return li;
  }) : [el('li', { class: 'note' }, 'No annotated terms match.')]));
  hits.hidden = false;
}

// Browsing instead of searching: ontologies as a tree opened a level at a time, other term sets as one list
function toggleBrowse() {
  const box = $('#term-browse');
  box.hidden = !box.hidden;
  $('#browse-terms').textContent = box.hidden ? 'Browse the terms' : 'Hide the terms';
  if (!box.hidden && box.dataset.kind !== source) {
    box.dataset.kind = source;
    box.replaceChildren();
    browseLevel(box, null);
  }
}

async function browseLevel(box, term) {
  const kind = source;
  box.append(el('p', { class: 'busy' }, 'Loading…'));
  let res;
  try {
    res = await json(`term-children?kind=${kind}` + (term ? `&term=${encodeURIComponent(term)}` : ''));
  } catch (e) {
    box.replaceChildren(el('p', { class: 'error' }, e.message));
    return;
  }
  if (kind !== source) return;
  const ul = el('ul', {}, res.terms.map((t) => {
    const li = el('li', {});
    const pick = el('button', { class: 'link', title: t.id }, t.name);
    pick.onclick = () => {
      $('#term-q').value = t.name;
      $('#term-hits').hidden = true;
      chooseTerm(t);
    };
    const where = t.namespace && !term ? ` · ${t.namespace}` : '';
    const count = el('span', { class: 'note' }, ` ${t.genes} genes${where}`);
    if (t.children) {
      const sub = el('div', { hidden: true });
      const open = el('button', { class: 'twist', 'aria-label': 'Show the more specific terms' }, '▸');
      open.onclick = () => {
        sub.hidden = !sub.hidden;
        open.textContent = sub.hidden ? '▸' : '▾';
        if (!sub.hidden && !sub.childElementCount) browseLevel(sub, t.id);
      };
      li.append(open, pick, count, sub);
    } else {
      li.append(el('span', { class: 'twist' }), pick, count);
    }
    return li;
  }));
  box.replaceChildren(ul);
  // a single top term (the ontology's root) opens at once
  if (!term && res.terms.length === 1 && res.terms[0].children) ul.querySelector('.twist').click();
}

function termParams() {
  const p = new URLSearchParams({ kind: source, term: chosenTerm.id,
    descendants: $('#term-descendants').checked });
  if (source === 'go') {
    p.set('evidence', [...$('#term-evidence').querySelectorAll('input:checked')].map((i) => i.value).join(','));
  }
  if (source === 'disease') p.set('orthology', $('#term-ortho').checked);
  if (source === 'coexpression') p.set('top', $('#top-n').value);
  if (!$('#term-qualifier').hidden) p.set('qualifier', $('#term-qual').value);
  return p;
}

function chooseTerm(t) {
  chosenTerm = t;
  $('#term-chosen').textContent = t ? t.name + (/^(YeastPathways|chemical|GO-slim):/.test(t.id) ? '' : ` (${t.id})`)
    : '';
  $('#term-genes').disabled = !t;
  $('#term-count').textContent = '';
  if (t) countTermGenes();
}

let termResult = null;

async function countTermGenes() {
  if (!chosenTerm) return;
  const count = $('#term-count');
  count.textContent = 'Counting…';
  try {
    termResult = await json('term-genes?' + termParams());
  } catch (e) {
    count.textContent = e.message;
    return;
  }
  const n = termResult.genes.length;
  count.textContent = `${n} genes` + (n > cfg.max_list ? ` (only the first ${cfg.max_list} can be analysed)` : '');
  $('#term-genes').disabled = !n;
}

async function analyzeTerm() {
  if (!termResult || termResult.term.id !== chosenTerm.id) await countTermGenes();
  if (!termResult || !termResult.genes.length) return;
  const kind = source;
  const kindLabel = cfg.term_kinds.find((k) => k.key === kind).label;
  const list = termResult.genes.slice(0, cfg.max_list);
  $('#genes').value = list.map((g) => g.symbol).join('\n');
  const parts = [];
  if (termResult.descendants) parts.push('including more specific terms');
  if (source === 'go') {
    const ev = [...$('#term-evidence').querySelectorAll('input')];
    if (ev.some((i) => !i.checked)) {
      parts.push('evidence: ' + ev.filter((i) => i.checked).map((i) => EVIDENCE_LABELS[i.value]).join(', '));
    }
  }
  if (source === 'disease' && !$('#term-ortho').checked) parts.push('without associations via orthology');
  if (!$('#term-qualifier').hidden) {
    const q = $('#term-qual').value;
    parts.push(q === '!normal' ? 'any qualifier except normal' : `qualifier: ${q}`);
  }
  showSource('paste');
  const total = termResult.genes.length;
  const what = {
    go: 'genes annotated to the GO term', regulator: 'targets of the transcriptional regulator',
    complex: 'subunits of the complex', pathway: 'genes in the pathway', domain: 'genes with the protein domain',
    goslim: 'genes in the GO slim term', chemical: 'genes with mutant phenotypes involving',
    paper: 'genes in the Literature Guide for the paper',
  }[kind] || `genes annotated to the ${kindLabel.toLowerCase()}`;
  const id = termResult.term.id.replace(/^(YeastPathways|chemical|GO-slim):.*/, '');
  const count = total > list.length ? `The first ${list.length} of ${total}` : `${total}`;
  sourceNote = (kind === 'coexpression'
    ? `${count} genes: ${termResult.term.name} and its top ${total - 1} co-expressed genes in SPELL`
    : `${count} ${what} ${termResult.term.name}` + (id ? ` (${id})` : '')) +
    (parts.length ? `, ${parts.join('; ')}` : '') + '. You can edit the list and analyze it again.';
  analyze();
}

// ----- gene table

function buildColumnPicker() {
  const groups = {};
  for (const [key, label, group] of cfg.columns) (groups[group] = groups[group] || []).push([key, label]);
  const box = $('#columns');
  for (const [group, cols] of Object.entries(groups)) {
    box.append(el('fieldset', {}, el('legend', {}, group), cols.map(([key, label]) =>
      el('label', {}, el('input', { type: 'checkbox', value: key, checked: DEFAULT_COLUMNS.includes(key) }),
        ' ', label))));
  }
  $('#cols-all').onclick = () => box.querySelectorAll('input').forEach((i) => { i.checked = true; });
  $('#cols-default').onclick = () => box.querySelectorAll('input').forEach((i) => {
    i.checked = DEFAULT_COLUMNS.includes(i.value);
  });
}

const chosenColumns = () => [...$('#columns').querySelectorAll('input:checked')].map((i) => i.value);

let geneGrid = null;

// AG Grid with 10 rows per page. Rows have a fixed height; long cells are cut after a few lines and show
// their whole text on hover (the TSV download has everything).
function makeGrid(container, columnDefs, rowData, rowHeight) {
  container.replaceChildren();
  return agGrid.createGrid(container, {
    theme: GRID_THEME,
    columnDefs,
    rowData,
    rowHeight,
    defaultColDef: { sortable: true, resizable: true, filter: true, minWidth: 110, flex: 1 },
    tooltipShowDelay: 300,
    pagination: true,
    paginationPageSize: 10,
    paginationPageSizeSelector: [10, 25, 50, 100],
    domLayout: 'autoHeight',
    suppressCellFocus: true,
    enableCellTextSelection: true,
  });
}

const WIDE = { description: 3, auto_description: 3, name: 1.3 };

// The gene table follows the input: one row per input (not-found ones too), unless the list came from
// somewhere else.
function tableRequest() {
  return { genes: geneIds(), rows: inputRows, columns: chosenColumns(), with_ids: $('#with-ids').checked };
}

async function showTable() {
  drawn.genes = true;
  const box = $('#gene-grid');
  busy(box, 'Loading…');
  let res;
  try {
    res = await json('table', tableRequest());
  } catch (e) {
    fail(box, e);
    return;
  }
  const link = (p) => (res.urls[p.data.id] ? el('a', { href: res.urls[p.data.id], target: 'gene' }, p.value)
    : el('span', { class: 'warn-text' }, p.value));
  const columnDefs = res.columns.map((c) => ({
    colId: c.key,
    headerName: c.label,
    valueGetter: (p) => p.data[c.key],
    cellRenderer: c.key === 'id' || c.key === 'symbol' ? link : (p) => clamp(p.value, 4),
    tooltipValueGetter: (p) => (p.value && p.value.length > 60 ? p.value : null),
    flex: WIDE[c.key] || 1,
    minWidth: WIDE[c.key] === 3 ? 300 : c.key === 'id' ? 205 : 130,
  }));
  if (geneGrid) geneGrid.destroy();
  geneGrid = makeGrid(box, columnDefs, res.rows, 96);
}

// Cell text cut after `lines` lines (CSS line clamp); the grid shows the whole text as a tooltip.
const clamp = (text, lines) => el('div', { class: 'clamp', style: `-webkit-line-clamp:${lines}` }, text || '');

// ----- enrichment

function buildCategoryPicker() {
  $('#categories').append(...cfg.categories.map((c) => el('label', {},
    el('input', { type: 'checkbox', value: c.key, checked: true }), ' ', c.label)));
}

const enrichMethod = () => document.querySelector('[name=enrich-method]:checked').value;

async function runEnrichment() {
  if (enrichMethod() === 'gotf') return runGoTermFinder();
  drawn.enrichment = true;
  const box = $('#enrichment');
  const categories = [...$('#categories').querySelectorAll('input:checked')].map((i) => i.value);
  busy(box, 'Testing terms…');
  let res;
  try {
    res = await json('enrichment', { genes: geneIds(), categories, fdr: +$('#fdr').value,
      min_count: +$('#min-count').value, tea: $('#tea').checked });
  } catch (e) {
    fail(box, e);
    return;
  }
  box.replaceChildren(...res.results.map(enrichmentTable));
}

function netLink(t) {
  const b = el('button', { class: 'link small net-link', title: 'Show these genes in the network' }, '◉ network');
  b.onclick = () => openTermNetwork(t);
  return b;
}

function enrichmentTable(r) {
  const title = el('h3', {}, r.label, el('span', { class: 'count' },
    ` ${r.terms.length} terms · ${r.annotated} of ${r.list_size} list genes annotated · ` +
    `${r.background} genes in the background · ${r.tested} terms tested` +
    (r.tea ? ' (WormBase Enrichment Suite filters)' : '')));
  if (!r.terms.length) {
    return el('section', { class: 'enrich' }, title, el('p', { class: 'note' }, 'No enriched terms.'));
  }
  const tsvButton = el('button', { class: 'link small' }, 'Download TSV');
  tsvButton.onclick = () => saveTsv(`${cfg.key}_${r.category}_enrichment${r.tea ? '_tea' : ''}.tsv`,
    ['Term ID', 'Term', 'List genes', 'List genes annotated', 'Term genes', 'Background', 'Fold', 'P', 'Bonferroni',
      'FDR', 'Genes', 'Same genes'],
    r.terms.map((t) => [t.id, t.name, t.count, t.list_annotated, t.term_genes, t.background, t.fold, tsvP(t.p),
      tsvP(t.p_bonferroni), tsvP(t.fdr), t.genes.map((g) => g.symbol).join(','),
      t.also.map((a) => a.name).join('; ')]));
  const box = el('div', { class: 'enrich-grid' });
  const section = el('section', { class: 'enrich' }, title, tsvButton, box);
  const num = { flex: 0, filter: 'agNumberColumnFilter', cellClass: 'ag-right-aligned-cell',
    headerClass: 'ag-right-aligned-header' };
  makeGrid(box, [
    { headerName: 'Term', field: 'name', flex: 3, minWidth: 280,
      tooltipValueGetter: (p) => (p.data.also.length ? 'Same genes: ' + p.data.also.map((a) => a.name).join('; ')
        : null),
      cellRenderer: (p) => el('div', { class: 'clamp', style: '-webkit-line-clamp:3' },
        p.data.url ? el('a', { class: 'term', href: p.data.url, target: 'term' }, p.data.name)
          : el('span', { class: 'term' }, p.data.name), el('span', { class: 'id' }, ' ' + p.data.id), ' ',
        netLink(p.data),
        p.data.also.length ? el('div', { class: 'also' }, `same genes: ${p.data.also.length} more terms`) : '') },
    { ...num, headerName: 'List', field: 'count', width: 95,
      valueFormatter: (p) => `${p.value}/${p.data.list_annotated}` },
    { ...num, headerName: 'Genome', field: 'term_genes', width: 120,
      valueFormatter: (p) => `${p.value}/${p.data.background}` },
    { ...num, headerName: 'Fold', field: 'fold', width: 95 },
    { ...num, headerName: 'FDR', field: 'fdr', width: 100, sort: 'asc', valueFormatter: (p) => fmtP(p.value) },
    { ...num, headerName: 'Bonferroni', field: 'p_bonferroni', width: 125, valueFormatter: (p) => fmtP(p.value) },
    { headerName: 'Genes', colId: 'genes', flex: 2, minWidth: 220,
      valueGetter: (p) => p.data.genes.map((g) => g.symbol).join(', '),
      tooltipValueGetter: (p) => p.value, cellRenderer: (p) => clamp(p.value, 3) },
  ], r.terms, 72);
  return section;
}

// ----- GO Term Finder (go-termfinder-python): one GO aspect at a time, as on SGD

let gotfOptions = null;
// The false discovery rate (50 random lists) takes most of the time for big lists: the page leaves it out for lists
// over this size unless the user ticks it
const GOTF_FDR_MAX_GENES = 500;
let gotfFdrChosen = false;
let gotfRun = 0;            // a newer run's results replace an older run's, whichever comes back first
const GOTF_ASPECTS = { P: 'biological process', F: 'molecular function', C: 'cellular component' };

async function chooseEnrichMethod() {
  const gotf = enrichMethod() === 'gotf';
  $('#explorer-options').hidden = gotf;
  $('#gotf-options').hidden = !gotf;
  $('#enrichment').replaceChildren();
  if (gotf && !gotfOptions) {
    try {
      gotfOptions = await json('go-term-finder/options');
      buildEvidencePicker();
    } catch (e) {
      fail($('#gotf-evidence'), e);
    }
  }
  if (drawn.enrichment) runEnrichment();
}

function buildEvidencePicker() {
  const counts = gotfOptions.evidence;
  const groups = Object.entries(gotfOptions.groups).map(([group, codes]) => {
    const present = codes.filter((c) => counts[c]);
    if (!present.length) return null;
    return el('div', { class: 'ev-group' }, el('span', { class: 'ev-head' }, EVIDENCE_LABELS[group] || group),
      ...present.map((c) => el('label', {}, el('input', { type: 'checkbox', value: c }), ` ${c} `,
        el('span', { class: 'count' }, counts[c].toLocaleString()))));
  });
  $('#gotf-evidence').replaceChildren(el('p', { class: 'note' },
    'Ticked codes are left out: their annotations do not count. Numbers are annotations of this species.'),
  ...groups.filter(Boolean));
}

function gotfRequest() {
  const background = $('#gotf-background').value.split(/[\s,;]+/).filter(Boolean);
  return { genes: geneIds(),
    aspects: [...$('#gotf-aspects').querySelectorAll('input:checked')].map((i) => i.value),
    exclude_evidence: [...$('#gotf-evidence').querySelectorAll('input:checked')].map((i) => i.value),
    correction: $('#gotf-correction').value, fdr: $('#gotf-fdr').checked, cutoff: +$('#gotf-cutoff').value,
    background: background.length ? background : null };
}

async function runGoTermFinder() {
  drawn.enrichment = true;
  const box = $('#enrichment');
  const autoFdr = !gotfFdrChosen && genes.length > GOTF_FDR_MAX_GENES;
  if (!gotfFdrChosen) $('#gotf-fdr').checked = !autoFdr;
  const req = gotfRequest();
  if (!req.aspects.length) {
    box.replaceChildren(el('p', { class: 'warn' }, 'Choose at least one aspect.'));
    return;
  }
  const simMax = gotfOptions ? gotfOptions.simulation_max_genes : GOTF_FDR_MAX_GENES;
  if (req.correction === 'simulation' && genes.length > simMax) {
    box.replaceChildren(el('p', { class: 'warn' }, `Simulation correction takes at most ${simMax} genes ` +
      `(this list has ${genes.length}): choose Bonferroni, or a shorter list.`));
    return;
  }
  const run = ++gotfRun;
  const notes = el('div');
  if (autoFdr) {
    notes.append(el('p', { class: 'note' }, `The false discovery rate is left out for lists over ` +
      `${GOTF_FDR_MAX_GENES} genes, as it takes a while; tick False discovery rate to include it.`));
  }
  // each aspect is its own request, shown as soon as it is done (biological process takes longest)
  const slots = req.aspects.map((a) => {
    const slot = el('div');
    busy(slot, `Running GO Term Finder: ${GOTF_ASPECTS[a]}…`);
    return slot;
  });
  box.replaceChildren(notes, ...slots);
  let warned = false;
  await Promise.all(req.aspects.map(async (aspect, i) => {
    let res;
    try {
      res = await json('go-term-finder', { ...req, aspects: [aspect] });
    } catch (e) {
      if (run === gotfRun) fail(slots[i], e);
      return;
    }
    if (run !== gotfRun) return;
    if (!warned && res.background_unknown.length) {
      warned = true;
      notes.append(el('p', { class: 'warn' },
        `Background names not found (left out): ${res.background_unknown.join(', ')}`));
    }
    slots[i].replaceChildren(...res.results.map((r) => gotfTable(r, req)));
  }));
}

function gotfTable(r, req) {
  const corrected = r.correction !== 'none';
  const bg = r.custom_background ? 'your background' : 'genes with a GO annotation';
  const title = el('h3', {}, 'GO ' + r.label.toLowerCase(), el('span', { class: 'count' },
    ` ${r.terms.length} terms at ${corrected ? 'corrected ' : ''}p ≤ ${r.cutoff} · ${r.list_size} list genes ` +
    `against ${r.background} ${bg} · ${r.tested} terms tested`));
  const notes = [];
  if (r.unannotated) {
    notes.push(el('p', { class: 'note' }, `${r.unannotated} of the ${r.list_size} list genes have no ` +
      `${r.label.toLowerCase()} annotation${req.exclude_evidence.length ? ' with the evidence codes kept' : ''}; ` +
      'they count in the list size, as in GO::TermFinder.'));
  }
  if (r.not_in_background.length) {
    notes.push(el('p', { class: 'warn' }, `Not in your background (left out): ${r.not_in_background.join(', ')}`));
  }
  if (!r.terms.length) {
    return el('section', { class: 'enrich' }, title, ...notes, el('p', { class: 'note' }, 'No terms pass the cutoff.'));
  }
  const name = `${cfg.key}_go_term_finder_${r.aspect}`;
  const tsvButton = el('button', { class: 'link small' }, 'Download TSV');
  tsvButton.onclick = () => saveTsv(name + '.tsv',
    ['GO ID', 'GO term', 'List genes', 'List size', 'Background genes', 'Background size', 'P', 'Corrected P',
      'FDR', 'Expected false positives', 'Genes', 'Gene IDs'],
    r.terms.map((t) => [t.id, t.name, t.count, r.list_size, t.term_genes, r.background, tsvP(t.p),
      t.p_corrected === null ? '' : tsvP(t.p_corrected), t.fdr ?? '', t.false_positives ?? '',
      t.genes.map((g) => g.symbol).join(','), t.genes.map((g) => g.id).join(',')]));
  const graphBox = el('div', { class: 'go-graph', hidden: true });
  const graphButton = el('button', { class: 'link small' }, 'Draw GO tree');
  graphButton.onclick = () => drawGoGraph(graphBox, { ...req, aspect: r.aspect, fdr: false }, name);
  const box = el('div', { class: 'enrich-grid' });
  const section = el('section', { class: 'enrich' }, title, ...notes, tsvButton, ' ', graphButton, graphBox, box);
  const num = { flex: 0, filter: 'agNumberColumnFilter', cellClass: 'ag-right-aligned-cell',
    headerClass: 'ag-right-aligned-header' };
  const pct = (a, b) => (b ? ` (${(100 * a / b).toFixed(1)}%)` : '');
  makeGrid(box, [
    { headerName: 'GO term', field: 'name', flex: 3, minWidth: 280,
      cellRenderer: (p) => el('div', { class: 'clamp', style: '-webkit-line-clamp:3' },
        p.data.url ? el('a', { class: 'term', href: p.data.url, target: 'term' }, p.data.name)
          : el('span', { class: 'term' }, p.data.name), el('span', { class: 'id' }, ' ' + p.data.id), ' ',
        netLink(p.data)) },
    { ...num, headerName: 'List', field: 'count', width: 130,
      valueFormatter: (p) => `${p.value}/${r.list_size}${pct(p.value, r.list_size)}` },
    { ...num, headerName: 'Background', field: 'term_genes', width: 150,
      valueFormatter: (p) => `${p.value}/${r.background}${pct(p.value, r.background)}` },
    { ...num, headerName: 'P', field: 'p', width: 95, sort: corrected ? null : 'asc',
      valueFormatter: (p) => fmtP(p.value) },
    ...(corrected ? [{ ...num, headerName: 'Corrected P', field: 'p_corrected', width: 130, sort: 'asc',
      valueFormatter: (p) => fmtP(p.value) }] : []),
    ...(req.fdr ? [{ ...num, headerName: 'FDR', field: 'fdr', width: 95,
      valueFormatter: (p) => (p.value === null ? '' : `${(100 * p.value).toFixed(1)}%`) }] : []),
    { headerName: 'Genes', colId: 'genes', flex: 2, minWidth: 220,
      valueGetter: (p) => p.data.genes.map((g) => g.symbol).join(', '),
      tooltipValueGetter: (p) => p.value, cellRenderer: (p) => clamp(p.value, 3) },
  ], r.terms, 72);
  return section;
}

// The GO tree, drawn as CGD's GO Term Finder draws it (after GO::View): a layered top-down layout, terms coloured
// by p-value, ancestors beige, and the list genes in boxes under the most specific enriched terms (genes with the
// same terms share a box).
const GO_COLORS = [[1e-10, '#FFCC66'], [1e-8, '#FFFF00'], [1e-6, '#00FF00'], [1e-4, '#00FFFF'], [Infinity, '#6699FF']];
const GO_ANCESTOR = '#DDCCAA';
const GO_GENE = '#B8D4E8';
const GO_FONT = '14px Lato, "Segoe UI", system-ui, sans-serif';
const GO_TERM_WIDTH = 170;
const GO_GENE_WIDTH = 220;
const GO_LINE = 18;
const GO_PAD = 8;
const GO_LAYER_GAP = 70;
const GO_NODE_GAP = 24;
const GO_READABLE_ZOOM = 0.9;      // below this the labels are too small to read: start there and let people pan
const goColor = (p) => GO_COLORS.find(([cut]) => p <= cut)[1];

let measureCtx = null;
function wrapLabel(text, maxWidth) {
  if (!measureCtx) measureCtx = document.createElement('canvas').getContext('2d');
  measureCtx.font = GO_FONT;
  const lines = [];
  for (const word of text.split(' ')) {
    const last = lines[lines.length - 1];
    if (last !== undefined && measureCtx.measureText(`${last} ${word}`).width <= maxWidth) {
      lines[lines.length - 1] = `${last} ${word}`;
    } else {
      lines.push(word);
    }
  }
  const width = Math.max(...lines.map((l) => measureCtx.measureText(l).width));
  return { label: lines.join('\n'), width: Math.ceil(width) + 2 * GO_PAD, height: lines.length * GO_LINE + 2 * GO_PAD };
}

// Each node one layer below its lowest parent; nodes in a layer reordered by their neighbours' mean position to
// cut edge crossings. Returns Cytoscape preset positions.
function layeredPositions(nodes, edges) {
  const parents = new Map(nodes.map((n) => [n.data.id, []]));
  const children = new Map(nodes.map((n) => [n.data.id, []]));
  for (const { data } of edges) {
    parents.get(data.target).push(data.source);
    children.get(data.source).push(data.target);
  }
  const level = new Map();
  const levelOf = (id) => {
    if (!level.has(id)) {
      const ps = parents.get(id);
      level.set(id, ps.length ? 1 + Math.max(...ps.map(levelOf)) : 0);
    }
    return level.get(id);
  };
  const layers = [];
  for (const n of nodes) (layers[levelOf(n.data.id)] ||= []).push(n.data.id);
  const rank = new Map();
  const setRanks = (layer) => layer.forEach((id, i) => rank.set(id, (i + 0.5) / layer.length));
  layers.forEach(setRanks);
  const reorder = (layer, neighbours) => {
    const key = new Map(layer.map((id) => {
      const ns = neighbours.get(id);
      return [id, ns.length ? ns.reduce((sum, n) => sum + rank.get(n), 0) / ns.length : rank.get(id)];
    }));
    layer.sort((x, y) => key.get(x) - key.get(y));
    setRanks(layer);
  };
  for (let sweep = 0; sweep < 6; sweep++) {
    layers.slice(1).forEach((layer) => reorder(layer, parents));
    layers.slice(0, -1).reverse().forEach((layer) => reorder(layer, children));
  }
  const size = new Map(nodes.map((n) => [n.data.id, n.data]));
  const positions = {};
  let y = 0;
  for (const layer of layers) {
    const height = Math.max(...layer.map((id) => size.get(id).height));
    const total = layer.reduce((sum, id) => sum + size.get(id).width, 0) + GO_NODE_GAP * (layer.length - 1);
    let x = -total / 2;
    for (const id of layer) {
      const { width } = size.get(id);
      positions[id] = { x: x + width / 2, y: y + height / 2 };
      x += width + GO_NODE_GAP;
    }
    y += height + GO_LAYER_GAP;
  }
  return positions;
}

function goGraphElements(g) {
  const nodes = g.nodes.map((n) => ({ data: { id: n.id, ...wrapLabel(n.name, GO_TERM_WIDTH), kind: 'term',
    url: n.url, color: n.enriched ? goColor(n.p) : GO_ANCESTOR,
    tip: n.enriched ? `${n.name} (${n.id}): ${n.count} list genes, p ${fmtP(n.p)}` : `${n.name} (${n.id})` } }));
  const edges = g.edges.map((e, i) => ({ data: { id: `h${i}`, source: e.source, target: e.target } }));
  // genes with the same most specific terms share one box
  const termsOf = new Map();
  for (const n of g.nodes) {
    for (const gene of n.genes || []) (termsOf.get(gene) || termsOf.set(gene, []).get(gene)).push(n.id);
  }
  const boxes = new Map();
  for (const [gene, terms] of termsOf) {
    const key = terms.sort().join('|');
    (boxes.get(key) || boxes.set(key, { terms, genes: [] }).get(key)).genes.push(gene);
  }
  let i = 0;
  for (const { terms, genes: gs } of boxes.values()) {
    const id = `genes${i++}`;
    nodes.push({ data: { id, ...wrapLabel(gs.join(' '), GO_GENE_WIDTH), kind: 'genes', tip: gs.join(', ') } });
    for (const t of terms) edges.push({ data: { id: `${id}-${t}`, source: t, target: id, gene: true } });
  }
  return { nodes, edges };
}

// Moving and zooming the GO tree without a mouse drag: buttons on the tree and the arrow and +/- keys
const GO_PAN_STEP = 0.4;           // a step moves this share of the pane
const GO_ZOOM_STEP = 1.25;
const GO_KEYS = { ArrowLeft: ['pan', 1, 0], ArrowRight: ['pan', -1, 0], ArrowUp: ['pan', 0, 1],
  ArrowDown: ['pan', 0, -1], '+': ['zoom', GO_ZOOM_STEP], '=': ['zoom', GO_ZOOM_STEP],
  '-': ['zoom', 1 / GO_ZOOM_STEP] };

function goGraphMove(cy, how, a, b) {
  if (how === 'zoom') {
    cy.zoom({ level: cy.zoom() * a, renderedPosition: { x: cy.width() / 2, y: cy.height() / 2 } });
  } else {
    cy.panBy({ x: a * cy.width() * GO_PAN_STEP, y: b * cy.height() * GO_PAN_STEP });
  }
}

function goGraphControls(getCy) {
  const button = (text, title, ...step) => {
    const b = el('button', { type: 'button', title, 'aria-label': title }, text);
    b.onclick = () => goGraphMove(getCy(), ...step);
    return b;
  };
  return el('div', { class: 'go-graph-controls' },
    button('↑', 'Move up', ...GO_KEYS.ArrowUp),
    el('div', {}, button('←', 'Move left', ...GO_KEYS.ArrowLeft), button('→', 'Move right', ...GO_KEYS.ArrowRight)),
    button('↓', 'Move down', ...GO_KEYS.ArrowDown),
    el('div', { class: 'zoom' }, button('+', 'Zoom in', ...GO_KEYS['+']), button('−', 'Zoom out', ...GO_KEYS['-'])));
}

function fitGoGraph(cy, whole) {
  cy.fit(undefined, 30);
  if (whole || cy.zoom() >= GO_READABLE_ZOOM) return;
  const box = cy.elements().boundingBox();
  cy.zoom(GO_READABLE_ZOOM);
  cy.pan({ x: cy.width() / 2 - ((box.x1 + box.x2) / 2) * GO_READABLE_ZOOM, y: 30 - box.y1 * GO_READABLE_ZOOM });
}

async function drawGoGraph(box, req, name) {
  box.hidden = false;
  busy(box, 'Drawing the GO tree…');
  let g;
  try {
    g = await json('go-term-finder/graph', req);
  } catch (e) {
    fail(box, e);
    return;
  }
  const { nodes, edges } = goGraphElements(g);
  const positions = layeredPositions(nodes, edges);
  const pane = el('div', { class: 'go-graph-pane', tabindex: 0 });
  const whole = el('button', { class: 'link small' }, 'Show the whole tree');
  const png = el('button', { class: 'link small' }, 'Download PNG');
  const swatch = (color, text) => el('span', {},
    el('span', { class: 'swatch', style: `background:${color}` }), ' ' + text);
  const legend = el('span', { class: 'go-legend' },
    ...['≤1e-10', '≤1e-8', '≤1e-6', '≤1e-4', 'larger'].map((t, i) => swatch(GO_COLORS[i][1], t)),
    swatch(GO_ANCESTOR, 'ancestor'), swatch(GO_GENE, 'list genes'));
  const some = g.drawn < g.total ? `The best ${g.drawn} of the ${g.total} terms are drawn (a lower cutoff shows ` +
    'fewer). ' : '';
  box.replaceChildren(el('p', { class: 'note' }, some, `Colour: ${req.correction === 'none' ? '' : 'corrected '}` +
    'p-value. Drag anywhere to move (or use the arrows: buttons or keys); scroll or +/- to zoom; click a term to ' +
    'open it. ', whole, ' ', png), legend, el('div', { class: 'go-graph-wrap' }, pane, goGraphControls(() => cy)));
  const label = { label: 'data(label)', 'text-wrap': 'wrap', 'font-size': '14px',
    'font-family': 'Lato, "Segoe UI", system-ui, sans-serif', 'line-height': GO_LINE / 14, 'text-valign': 'center',
    'text-halign': 'center', color: '#000', width: 'data(width)', height: 'data(height)', 'border-width': 1 };
  const cy = cytoscape({
    container: pane,
    elements: { nodes, edges },
    style: [
      { selector: 'node[kind="term"]', style: { ...label, 'text-max-width': `${GO_TERM_WIDTH + 10}px`,
        'background-color': 'data(color)', shape: 'roundrectangle', 'border-color': '#666' } },
      { selector: 'node[kind="genes"]', style: { ...label, 'text-max-width': `${GO_GENE_WIDTH + 10}px`,
        'background-color': GO_GENE, shape: 'rectangle', 'border-color': '#999' } },
      { selector: 'edge', style: { width: 1.5, 'line-color': '#333', 'curve-style': 'bezier' } },
      { selector: 'edge[?gene]', style: { width: 1, 'line-color': '#999' } },
    ],
    layout: { name: 'preset', positions: (n) => positions[n.id()] },
    minZoom: 0.1,
    maxZoom: 3,
    autoungrabify: true,      // terms stay put, so dragging anywhere moves the whole tree
  });
  pane.addEventListener('keydown', (e) => {
    const step = GO_KEYS[e.key];
    if (!step) return;
    e.preventDefault();
    goGraphMove(cy, ...step);
  });
  // Cytoscape pans only from the background; the tree is mostly terms, so a drag that starts on one moves it too
  let dragFrom = null;
  let dragged = false;
  cy.on('tapstart', 'node', (e) => { dragFrom = { ...e.renderedPosition }; dragged = false; });
  cy.on('tapdrag', (e) => {
    if (!dragFrom) return;
    const p = e.renderedPosition;
    cy.panBy({ x: p.x - dragFrom.x, y: p.y - dragFrom.y });
    dragFrom = { ...p };
    dragged = true;
  });
  cy.on('tapend', () => { dragFrom = null; });
  cy.on('tap', 'node[kind="term"]', (e) => dragged || window.open(e.target.data('url'), 'term'));
  cy.on('mouseover', 'node', (e) => { pane.title = e.target.data('tip'); });
  cy.on('mouseout', 'node', () => { pane.title = ''; });
  whole.onclick = () => fitGoGraph(cy, true);
  png.onclick = () => saveBlob(cy.png({ output: 'blob', full: true, scale: 2, bg: '#ffffff' }), name + '.png');
  setTimeout(() => fitGoGraph(cy, false), 50);
}

// ----- GO Slim Mapper

let slims = null;

function buildSlimPicker() {
  const tab = $('.tabs [data-tab=goslim]');
  tab.hidden = !(cfg.go_slims || []).length;
  if (tab.hidden) return;
  $('#slim').replaceChildren(...cfg.go_slims.map((s) => el('option', { value: s.key }, s.label)));
  $('#slim').onchange = showSlimAspects;
  $('#slim-aspect').onchange = showSlimTerms;
  $('#run-slim').onclick = runSlim;
  $('#slim-all').onclick = () => tickSlimTerms(true);
  $('#slim-none').onclick = () => tickSlimTerms(false);
  $('#slim-terms').addEventListener('change', countSlimTerms);
}

const ASPECT_LABELS = { P: 'Biological process', F: 'Molecular function', C: 'Cellular component' };

async function loadSlims() {
  if (!slims) {
    slims = Object.fromEntries((await json('go-slims')).map((s) => [s.key, s]));
    showSlimAspects();
  }
}

function showSlimAspects() {
  const slim = slims[$('#slim').value];
  $('#slim-aspect').replaceChildren(...Object.keys(slim.terms).map((a) =>
    el('option', { value: a }, ASPECT_LABELS[a])));
  showSlimTerms();
}

function showSlimTerms() {
  const terms = slims[$('#slim').value].terms[$('#slim-aspect').value] || [];
  $('#slim-terms').replaceChildren(...terms.map((t) => el('label', {},
    el('input', { type: 'checkbox', value: t.id, checked: true }), ' ', t.name)));
  countSlimTerms();
}

function tickSlimTerms(on) {
  for (const b of $('#slim-terms').querySelectorAll('input')) b.checked = on;
  countSlimTerms();
}

function countSlimTerms() {
  const boxes = [...$('#slim-terms').querySelectorAll('input')];
  $('#slim-term-count').textContent = `${boxes.filter((b) => b.checked).length} of ${boxes.length}`;
}

async function runSlim() {
  drawn.goslim = true;
  const box = $('#goslim');
  busy(box, 'Mapping to the slim…');
  let res;
  try {
    await loadSlims();
    const boxes = [...$('#slim-terms').querySelectorAll('input')];
    const ticked = boxes.filter((b) => b.checked).map((b) => b.value);
    if (!ticked.length) throw new Error('Choose at least one slim term.');
    res = await json('go-slim', { genes: geneIds(), slim: $('#slim').value, aspect: $('#slim-aspect').value,
      terms: ticked.length === boxes.length ? null : ticked });
  } catch (e) {
    fail(box, e);
    return;
  }
  box.replaceChildren(slimTable(res));
}

function slimTable(r) {
  const title = el('h3', {}, `${r.label}: ${r.aspect_label.toLowerCase()}`, el('span', { class: 'count' },
    ` ${r.annotated} of ${r.list_size} list genes annotated · ${r.genome_annotated} genes annotated in the genome`));
  const pct = (a, b) => (b ? (100 * a / b).toFixed(1) + '%' : '');
  const rows = r.terms.map((t) => ({ ...t, list_pct: pct(t.count, r.annotated), genome_pct: pct(t.genome,
    r.genome_annotated) }));
  const tsvButton = el('button', { class: 'link small' }, 'Download TSV');
  tsvButton.onclick = () => saveTsv(`${cfg.key}_${r.slim}_${r.aspect}.tsv`,
    ['GO ID', 'Slim term', 'List genes', 'List genes annotated', '% of list', 'Genome genes', 'Genome genes annotated',
      '% of genome', 'Genes', 'Gene IDs'],
    [...rows.map((t) => [t.id, t.name, t.count, r.annotated, t.list_pct, t.genome, r.genome_annotated, t.genome_pct,
      t.genes.map((g) => g.symbol).join(','), t.genes.map((g) => g.id).join(',')]),
    ['', 'Other (annotated, to none of these terms)', r.other.length, r.annotated, pct(r.other.length, r.annotated),
      '', '', '', r.other.map((g) => g.symbol).join(','), r.other.map((g) => g.id).join(',')],
    ['', `No ${r.aspect_label.toLowerCase()} annotation`, r.unannotated.length, '', '', '', '', '',
      r.unannotated.map((g) => g.symbol).join(','), r.unannotated.map((g) => g.id).join(',')]]);
  const grid = el('div', { class: 'enrich-grid' });
  const num = { flex: 0, filter: 'agNumberColumnFilter', cellClass: 'ag-right-aligned-cell',
    headerClass: 'ag-right-aligned-header' };
  makeGrid(grid, [
    { headerName: 'Slim term', field: 'name', flex: 2, minWidth: 240,
      cellRenderer: (p) => el('div', {}, el('a', { class: 'term', href: p.data.url, target: 'term' }, p.data.name),
        el('span', { class: 'id' }, ' ' + p.data.id), ' ', p.data.count ? netLink(p.data) : '') },
    { ...num, headerName: 'List', field: 'count', width: 140, sort: 'desc',
      valueFormatter: (p) => `${p.value}/${r.annotated} (${p.data.list_pct})` },
    { ...num, headerName: 'Genome', field: 'genome', width: 200,
      valueFormatter: (p) => `${p.value}/${r.genome_annotated} (${p.data.genome_pct})` },
    { headerName: 'Genes', colId: 'genes', flex: 3, minWidth: 240,
      valueGetter: (p) => p.data.genes.map((g) => g.symbol).join(', '),
      tooltipValueGetter: (p) => p.value, cellRenderer: (p) => clamp(p.value, 3) },
  ], rows, 72);
  const rest = (label, gs) => (gs.length ? el('p', { class: 'note' }, el('b', {}, `${label} (${gs.length}): `),
    gs.map((g) => g.symbol).join(', ')) : null);
  return el('section', { class: 'enrich' }, title, tsvButton, grid,
    rest('Annotated, but to none of these terms', r.other),
    rest(`No ${r.aspect_label.toLowerCase()} annotation`, r.unannotated));
}

// ----- network

function buildEdgePicker() {
  $('#edge-kinds').append(...cfg.network_kinds.map((k) => el('label', {},
    el('input', { type: 'checkbox', value: k.key, checked: cfg.network_defaults.includes(k.key) }), ' ',
    el('span', { class: 'swatch', style: `background:${EDGE_COLORS[k.key] || '#999'}` }), ' ', k.label)));
  $('#legend').append(el('span', {}, el('span', { class: 'dot in' }), ' list gene'),
    el('span', {}, el('span', { class: 'dot out' }), ' added gene'));
}

let lastNetwork = null;
let networkRun = 0;          // ticking several boxes quickly starts several runs: only the last one draws

async function runNetwork() {
  drawn.network = true;
  const run = ++networkRun;
  const info = $('#network-info');
  const kinds = [...$('#edge-kinds').querySelectorAll('input:checked')].map((i) => i.value);
  busy(info, 'Collecting connections…');
  let res;
  try {
    res = await json('network', { genes: geneIds(), kinds, min_evidence: +$('#min-evidence').value,
      neighbors: +$('#neighbors').value, term_nodes: $('#term-nodes').checked });
  } catch (e) {
    if (run === networkRun) fail(info, e);
    return;
  }
  // Nothing connects the genes by the chosen kinds: try shared GO terms, which connect most lists, and say so
  let fallback = '';
  if (!res.edges.length && !kinds.includes('shared_go') && res.nodes.length > 1) {
    const box = $('#edge-kinds').querySelector('input[value=shared_go]');
    try {
      const more = await json('network', { genes: geneIds(), kinds: [...kinds, 'shared_go'],
        min_evidence: +$('#min-evidence').value, neighbors: +$('#neighbors').value,
        term_nodes: $('#term-nodes').checked });
      if (more.edges.length) {
        res = more;
        box.checked = true;
        fallback = `No ${kinds.length ? 'connections of the chosen kinds' : 'kinds chosen'}; showing shared GO ` +
          'terms instead. ';
      }
    } catch (e) { /* keep the empty network */ }
  }
  if (run !== networkRun) return;
  lastNetwork = res;
  const connected = new Set(res.edges.flatMap((e) => [e.source, e.target]));
  const alone = res.nodes.filter((n) => !connected.has(n.id) && !n.term);
  const showAlone = $('#show-alone').checked;
  const termCount = res.nodes.filter((n) => n.term).length;
  info.replaceChildren(fallback + `${res.nodes.length - termCount} genes` + (termCount ? `, ${termCount} terms` : '') +
    `, ${res.edges.length} connections` +
    (res.edges_cut ? ' (the weakest connections were left out)' : '') +
    (alone.length ? `; not connected: ${alone.map((n) => n.symbol).join(', ')}` : ''));
  if (typeof cytoscape === 'undefined') {
    fail(info, new Error('The network viewer could not be loaded.'));
    return;
  }
  const color = EDGE_COLORS;
  const elements = [
    ...res.nodes.filter((n) => connected.has(n.id) || (showAlone && !n.term)).map((n) => ({ data: {
      id: n.id, label: n.term ? shortLabel(n.symbol) : n.symbol, full: n.symbol, url: n.url, inList: n.in_list,
      term: !!n.term, color: n.term ? EDGE_COLORS[n.kind] || '#999' : null } })),
    ...res.edges.map((e, i) => ({ data: { id: 'e' + i, source: e.source, target: e.target, kind: e.kind,
      color: color[e.kind] || '#999', arrow: e.directed ? 'triangle' : 'none',
      width: Math.min(8, 1 + Math.log2(1 + (e.references || e.records))),
      tip: edgeTip(e) } })),
  ];
  network = cytoscape({
    container: $('#cy'),
    elements,
    style: [
      { selector: 'node', style: { label: 'data(label)', 'font-size': 10, 'text-valign': 'center', color: '#111',
        'background-color': '#9ecae1', width: 34, height: 34, 'border-width': 1, 'border-color': '#3182bd' } },
      { selector: 'node[!inList]',
        style: { 'background-color': '#eee', 'border-color': '#999', shape: 'round-rectangle' } },
      { selector: 'edge', style: { 'line-color': 'data(color)', width: 'data(width)', opacity: 0.7,
        'curve-style': 'bezier', 'target-arrow-shape': 'data(arrow)', 'target-arrow-color': 'data(color)' } },
      { selector: 'node[?term]', style: { shape: 'round-rectangle', 'background-color': '#fff',
        'border-color': 'data(color)', 'border-width': 2, width: 'label', height: 22, padding: '4px',
        'font-size': 11, 'text-wrap': 'none' } },
      { selector: '.faded', style: { opacity: 0.12 } },
    ],
    layout: layoutOptions(),
  });
  network.on('tap', 'node', (evt) => {
    const n = evt.target;
    network.elements().addClass('faded');
    n.closedNeighborhood().removeClass('faded');
  });
  network.on('tap', (evt) => { if (evt.target === network) network.elements().removeClass('faded'); });
  network.on('dbltap', 'node', (evt) => evt.target.data('url') && window.open(evt.target.data('url'), 'gene'));
  network.on('mouseover', 'node[?term]', (evt) => { info.title = evt.target.data('full'); });
  network.on('mouseover', 'edge', (evt) => { info.title = evt.target.data('tip'); });
}

function layoutOptions() {
  const name = $('#layout').value;
  if (name === 'concentric') {
    return { name, animate: false, minNodeSpacing: 12, concentric: (n) => n.degree(), levelWidth: () => 2 };
  }
  if (name === 'circle') return { name, animate: false };
  return { name: 'cose', animate: false, nodeRepulsion: 9000, idealEdgeLength: 90 };
}

const shortLabel = (s) => (s.length > 32 ? s.slice(0, 30) + '…' : s);

// "network" from an enrichment row: the term's list genes open as their own list on the Network tab, in one
// browser tab that every such link reuses (this page keeps its list and results). localStorage, not
// sessionStorage, since a tab that is already open does not see this page's sessionStorage.
const NETWORK_TAB = 'gene-list-network';
const NETWORK_HANDOFF = 'gene-list-network-handoff';

function openTermNetwork(t) {
  const note = `The ${t.genes.length} genes of your ${genes.length}-gene list annotated to "${t.name}" (${t.id}), `
    + 'from the enrichment table.';
  try {
    localStorage.setItem(NETWORK_HANDOFF, JSON.stringify({ mod: cfg.key, text: t.genes.map((g) => g.id).join('\n'),
      note }));
  } catch (e) { /* storage off: the new tab opens with an empty box */ }
  const w = window.open(`./?network=${Date.now()}`, NETWORK_TAB);   // a new URL, so a reused tab reloads
  if (w) w.focus();
}

function edgeTip(e) {
  if (e.terms) return `${e.records} shared: ${e.terms.join('; ')}`;
  return `${e.kind}: ${e.records} records, ${e.references} references; ${e.methods.join(', ')}`;
}

function networkTsv() {
  if (!lastNetwork) return;
  const sym = Object.fromEntries(lastNetwork.nodes.map((n) => [n.id, n.symbol]));
  saveTsv(`${cfg.key}_network.tsv`, ['Gene A', 'Symbol A', 'Gene B', 'Symbol B', 'Kind', 'Records', 'References',
    'Methods or terms'], lastNetwork.edges.map((e) => [e.source, sym[e.source], e.target, sym[e.target], e.kind,
    e.records, e.references, (e.terms || e.methods || []).join('; ')]));
}

// ----- the list's interactions, as SGD's Interaction Search and Interactions pages list a gene's: one row per list
// gene, partner and kind, and each gene's partners by kind (SGD's physical/genetic Venn counts)

const INTERACTION_ROWS = 500;          // rows drawn at once; the download has them all
const INTERACTION_KIND_LABELS = { physical: 'Physical', genetic: 'Genetic', molecular: 'Other molecular' };

async function runInteractions() {
  const box = $('#interaction-list');
  const kinds = (cfg.network_kinds || []).map((k) => k.key).filter((k) => k in INTERACTION_KIND_LABELS);
  if (!kinds.length) {
    box.replaceChildren();
    return;
  }
  busy(box, 'Listing the interactions…');
  let r;
  try {
    r = await json('interactions', { genes: geneIds(), kinds });
  } catch (e) {
    fail(box, e);
    return;
  }
  box.replaceChildren(interactionList(r));
}

function interactionList(r) {
  const name = (id) => r.names[id] || { id, symbol: id };
  const inList = new Set(r.genes.map((g) => g.gene));
  const refLink = (x) => (x.startsWith('PMID:') ? el('a', { href: `https://pubmed.ncbi.nlm.nih.gov/${x.slice(5)}/`,
    target: 'ref' }, x) : x);
  const kind = el('select', { 'aria-label': 'Kind of interaction' }, el('option', { value: '' }, 'All kinds'),
    ...r.kinds.map((k) => el('option', { value: k }, INTERACTION_KIND_LABELS[k])));
  const q = el('input', { type: 'search', placeholder: 'Filter: gene, type or assay', 'aria-label':
    'Filter the interactions', class: 'pm-pattern' });
  const among = el('input', { type: 'checkbox' });
  const count = el('span', { class: 'note' });
  const body = el('tbody');
  const more = el('p', { class: 'note' });
  const save = el('button', { class: 'link small' }, 'Download TSV');
  const use = el('button', {});
  let shown = [];
  const draw = () => {
    const words = q.value.toLowerCase().split(/\s+/).filter(Boolean);
    shown = r.rows.filter((x) => (!kind.value || x.kind === kind.value) && (!among.checked || inList.has(x.partner))
      && words.every((w) => [name(x.gene).symbol, name(x.partner).symbol, name(x.partner).systematic, ...x.types,
        ...x.methods].some((v) => (v || '').toLowerCase().includes(w))));
    const partners = new Set(shown.map((x) => x.partner));
    count.textContent = `${shown.length} of ${r.rows.length} rows, ${partners.size} partners`;
    use.textContent = `Analyze these ${partners.size} partners`;
    use.disabled = !partners.size;
    body.replaceChildren(...shown.slice(0, INTERACTION_ROWS).map((x) => el('tr', {},
      el('td', {}, geneLink(name(x.gene))), el('td', {}, geneLink(name(x.partner))),
      el('td', {}, INTERACTION_KIND_LABELS[x.kind] || x.kind), el('td', {}, x.types.join('; ')),
      el('td', {}, x.methods.join('; ')), el('td', { class: 'n' }, x.records),
      el('td', { title: x.references.join(' ') }, x.references.length > 3 ? `${x.references.length} references`
        : x.references.map((ref, i) => [i ? ', ' : '', refLink(ref)]).flat()))));
    more.textContent = shown.length > INTERACTION_ROWS ? `The first ${INTERACTION_ROWS} rows are shown; filter `
      + 'them, or download them all.' : '';
  };
  kind.onchange = draw;
  q.oninput = draw;
  among.onchange = draw;
  save.onclick = () => saveTsv(`${cfg.key}_interactions.tsv`, ['gene id', 'gene', 'partner id', 'partner', 'kind',
    'interaction types', 'assays', 'records', 'references'], shown.map((x) => [x.gene, name(x.gene).symbol,
    x.partner, name(x.partner).symbol, x.kind, x.types.join('; '), x.methods.join('; '), x.records,
    x.references.join(' ')]));
  use.onclick = () => {
    const partners = [...new Set(shown.map((x) => x.partner))];
    $('#genes').value = partners.map((g) => name(g).systematic || name(g).symbol).join('\n');
    sourceNote = [`The interaction partners of ${r.genes.length === 1 ? name(r.genes[0].gene).symbol
      : `your ${r.genes.length} genes`}${kind.value ? ` (${INTERACTION_KIND_LABELS[kind.value].toLowerCase()})`
      : ''}.`];
    analyze();
    window.scrollTo({ top: 0, behavior: 'smooth' });
  };
  draw();
  const summary = r.genes.length <= 200 ? el('div', { class: 'scroll seq-table' }, el('table', { class: 'grid' },
    el('thead', {}, el('tr', {}, ...['Gene', ...r.kinds.map((k) => `${INTERACTION_KIND_LABELS[k]} partners`),
      ...(r.kinds.includes('physical') && r.kinds.includes('genetic') ? ['Both physical and genetic'] : []),
      'All partners'].map((h) => el('th', {}, h)))),
    el('tbody', {}, ...r.genes.map((g) => el('tr', {}, el('td', {}, geneLink(name(g.gene))),
      ...r.kinds.map((k) => el('td', { class: 'n' }, g[k])),
      ...(r.kinds.includes('physical') && r.kinds.includes('genetic') ? [el('td', { class: 'n' }, g.both)] : []),
      el('td', { class: 'n' }, g.partners)))))) : '';
  return el('section', { class: 'enrich' },
    el('h3', {}, 'Interactions', el('span', { class: 'count' }, ` ${r.rows.length} gene–partner pairs`)),
    el('p', { class: 'note' }, 'Each list gene\'s interaction partners from the Alliance\'s interaction files '
      + '(BioGRID, IntAct and others): one row per gene, partner and kind, with the interaction types, assays, '
      + 'records and references; most references first.'),
    summary,
    el('div', { class: 'row' }, kind, q, el('label', {}, among, ' Only partners in the list'), count),
    el('div', { class: 'row' }, save, use),
    r.rows.length ? el('div', { class: 'scroll seq-table' }, el('table', { class: 'grid' },
      el('thead', {}, el('tr', {}, ...['Gene', 'Partner', 'Kind', 'Interaction type', 'Assay', 'Records',
        'References'].map((h) => el('th', {}, h)))), body)) : el('p', { class: 'note' },
      'None of the list genes has an interaction.'),
    more);
}

// ----- Genome Snapshot (gene_list.snapshot), as SGD's: the features on each chromosome, and the genes under each GO
// slim term and each broad phenotype; a GO or phenotype bar opens its genes as a list

const QUALIFIERS = ['Verified', 'Uncharacterized', 'Dubious'];

function snapshotBars(rows, max) {
  return el('div', { class: 'gs-bars' }, ...rows.flatMap((r) => {
    const width = `${Math.max(0.3, 85 * r.value / (max || 1))}%`;      // room for the count beside the longest
    const parts = r.parts && r.parts.length ? r.parts.map((p, i) => el('span', { class: `gs-q${i}`, title:
      `${p.name}: ${p.value.toLocaleString()}`, style: `width:${100 * p.value / (r.value || 1)}%` })) : [];
    const label = r.onclick ? el('button', { class: 'link small', onclick: r.onclick, title: r.title || '' },
      r.label) : r.label;
    return [el('div', { class: 'gs-label' }, label), el('div', { class: 'gs-track' },
      el('div', { class: r.other ? 'gs-bar gs-other' : 'gs-bar', style: `width:${width}` }, ...parts),
      el('span', { class: 'gs-n' }, r.value.toLocaleString()))];
  }));
}

async function snapshotList(kind, term, name, label) {
  let r;
  try {
    r = await json(`term-genes?kind=${kind}&term=${encodeURIComponent(term)}&descendants=true&top=1`);
  } catch (e) {
    alert(e.message);
    return;
  }
  const list = r.genes.slice(0, cfg.max_list);
  $('#genes').value = list.map((g) => g.id || g.symbol).join('\n');
  sourceNote = [`The genes annotated to the ${label} "${name}" (${term}) or a more specific term, from the Genome `
    + `Snapshot${r.genes.length > list.length ? `; the first ${list.length} of ${r.genes.length}` : ''}.`];
  analyze();
  window.scrollTo({ top: 0, behavior: 'smooth' });
}

// The whole genome's features as one chart, or each chromosome's ORFs and other features
function inventoryGraph(r) {
  const orf = r.features.find((f) => f.qualifiers.length);
  const other = r.features.filter((f) => f !== orf);
  const legend = (n, quals) => el('p', { class: 'note' }, `${n.toLocaleString()} ORFs:`,
    ...quals.map((q, i) => [el('span', { class: `gs-key gs-q${i}` }),
      `${n ? Math.round(100 * q.value / n) : 0}% ${q.name}`]).flat());
  const whole = el('div', {},
    orf ? legend(orf.total, orf.qualifiers.map((q) => ({ name: q.name, value: q.total }))) : '',
    snapshotBars(r.features.map((f) => ({ label: f.type.replace(/_/g, ' '), value: f.total, other: f !== orf,
      parts: f.qualifiers.map((q) => ({ name: q.name, value: q.total })) })),
    Math.max(...r.features.map((f) => f.total), 1)));
  if (!orf) return whole;
  // each chromosome: its ORFs by status and its other features, all to one scale
  const jbrowse = (cfg.sequence_links || {}).jbrowse;
  const inGenome = new Set((cfg.chromosomes || []).map((c) => c.name));
  const per = r.chromosomes.map((c) => {
    const n = orf.counts[c.name] || 0;
    const quals = orf.qualifiers.map((q) => ({ name: q.name, value: q.counts[c.name] || 0 }));
    return { c, n, quals, other: other.reduce((a, f) => a + (f.counts[c.name] || 0), 0) };
  });
  const top = Math.max(...per.map((x) => Math.max(x.n, x.other)), 1);
  const byChrom = el('div', { hidden: true }, ...per.map(({ c, n, quals, other: rest }) => el('div',
    { class: 'gs-chrom' },
    el('h4', {}, c.label === 'Mito' ? 'Mitochondrial genome' : c.label === '2-micron' ? '2-micron plasmid'
      : `Chromosome ${c.label}`,
    c.length ? el('span', { class: 'count' }, ` · ${c.length.toLocaleString()} bp`) : '',
    jbrowse && c.length && inGenome.has(c.name) ? [' · ', el('a', { href: jbrowse.replace('{loc}',
      `${c.name}:1..${c.length}`), target: 'jbrowse', class: 'small' }, 'JBrowse')] : ''),
    legend(n, quals),
    snapshotBars([{ label: 'ORF', value: n, parts: quals }, { label: 'Other', value: rest, other: true }], top))));
  const toggle = el('button', { class: 'link small' }, 'Show by chromosome');
  toggle.onclick = () => {
    byChrom.hidden = !byChrom.hidden;
    whole.hidden = !byChrom.hidden;
    toggle.textContent = byChrom.hidden ? 'Show by chromosome' : 'Show the whole genome';
  };
  return el('div', {}, el('div', { class: 'row' }, toggle), whole, byChrom);
}

function inventoryTable(r) {
  const orf = r.features.find((f) => f.qualifiers.length);
  const rows = r.features.flatMap((f) => [[f.type.replace(/_/g, ' '), f.counts, f.total],
    ...(f === orf ? f.qualifiers.map((q) => [`${q.name} ${f.type}`, q.counts, q.total]) : [])]);
  const lengthTotal = r.chromosomes.reduce((a, c) => a + (c.length || 0), 0);
  const save = el('button', { class: 'link small' }, 'Download TSV');
  save.onclick = () => saveTsv(`${cfg.key}_genome_inventory.tsv`, ['feature type',
    ...r.chromosomes.map((c) => c.label), 'total'], [['length (bp)', ...r.chromosomes.map((c) => c.length ?? ''),
    lengthTotal || ''], ...rows.map(([t, counts, total]) => [t, ...r.chromosomes.map((c) => counts[c.name] || 0),
    total])]);
  return el('div', {}, el('div', { class: 'row' }, save),
    el('div', { class: 'scroll seq-table' }, el('table', { class: 'grid' },
      el('thead', {}, el('tr', {}, el('th', {}, 'Feature type'), ...r.chromosomes.map((c) => el('th', {}, c.label)),
        el('th', {}, 'Total'))),
      el('tbody', {},
        lengthTotal ? el('tr', {}, el('td', {}, 'Length (bp)'), ...r.chromosomes.map((c) => el('td', { class: 'n' },
          c.length ? c.length.toLocaleString() : '')), el('td', { class: 'n' }, lengthTotal.toLocaleString())) : '',
        ...rows.map(([t, counts, total]) => el('tr', {}, el('td', {}, t), ...r.chromosomes.map((c) => el('td',
          { class: 'n' }, (counts[c.name] || 0).toLocaleString())), el('td', { class: 'n' },
          total.toLocaleString())))))));
}

// two views of one section, as tabs (SGD's Graph and Table)
function viewTabs(views) {
  const body = el('div');
  const buttons = views.map(([label, make], i) => el('button', { class: i ? '' : 'active', onclick: () => {
    buttons.forEach((b, j) => b.classList.toggle('active', i === j));
    body.replaceChildren(make());
  } }, label));
  body.replaceChildren(views[0][1]());
  return el('div', {}, el('div', { class: 'gs-tabs', role: 'tablist' }, ...buttons), body);
}

const SNAPSHOT_SHOWN = 30;         // GO slim bars shown before "Show all"

async function genomeSnapshot(box) {
  busy(box, 'Taking the snapshot…');
  let r;
  try {
    r = await json('genome-snapshot');
  } catch (e) {
    fail(box, e);
    return;
  }
  const when = r.built ? ` (built ${r.built.slice(0, 10)}, Alliance release ${r.release})` : '';
  const parts = [el('p', {}, `The annotation status of the ${cfg.species} genome${when}: its features, and how its `
    + 'genes are annotated to GO slim and phenotype slim terms. '
    + (r.source === 'features' ? 'All of it comes from SGD\'s download files and the Alliance release.' : '')),
  el('h3', {}, 'Genome inventory', el('span', { class: 'count' }, r.source === 'features'
    ? ` · features on ${r.chromosomes.length} chromosomes and plasmids` : ` · ${r.genes.toLocaleString()} genes `
    + 'by biotype')),
  el('p', { class: 'note' }, r.source === 'features' ? 'The features placed on the chromosomes (SGD_features.tab) and '
    + 'the 2-micron plasmid: ORFs (by status), RNA genes, ARSs, LTRs, telomeres, centromeres and more.'
    : 'The genes on the chromosomes, by biotype (the Alliance gene file).'),
  viewTabs([['Graph', () => inventoryGraph(r)], ['Table', () => inventoryTable(r)]])];
  // GO slim terms, an aspect at a time, the most genes first
  if (r.go) {
    const aspects = Object.keys(r.go.aspects);
    const out = el('div');
    const pick = (a, all = false) => {
      const x = r.go.aspects[a];
      // "annotated to unknown" takes its place by size, as on SGD's page
      const rows = [...(x.unknown ? [{ label: 'annotated to unknown', value: x.unknown, other: true,
        title: `genes annotated to ${x.label.toLowerCase()} itself (ND: no biological data available)` }] : []),
      ...x.terms.map((t) => ({ label: t.name, value: t.products ?? t.genes, title: `${t.id}: ${t.genes} genes`
        + (t.complexes ? ` and ${t.complexes} complexes` : '') + '; click to analyze the genes',
      onclick: () => snapshotList(r.go.source === 'mapping' ? 'goslim' : 'go', t.id, t.name,
        'GO slim term') }))].sort((a, b) => b.value - a.value);
      const more = rows.length > SNAPSHOT_SHOWN && !all ? el('p', { class: 'note' },
        `The ${SNAPSHOT_SHOWN} largest of ${rows.length} are shown. `, el('button', { class: 'link small',
          onclick: () => pick(a, true) }, 'Show all')) : '';
      out.replaceChildren(snapshotBars(all ? rows : rows.slice(0, SNAPSHOT_SHOWN),
        Math.max(...rows.map((x) => x.value), 1)), more);
    };
    parts.push(el('h3', {}, 'GO annotations', el('span', { class: 'count' }, ` · ${r.go.label}`)),
      el('p', { class: 'note' }, r.go.source === 'mapping' ? 'The gene products (genes and protein complexes) SGD '
        + 'maps to each term of the Yeast GO slim (go_slim_mapping.tab, from its manually curated and '
        + 'high-throughput annotations), and the genes annotated to the aspect itself with ND ("annotated to '
        + 'unknown"). A gene product can map to more than one term. Click a term to analyze its genes.'
        : 'The genes annotated to each slim term or a more specific one. '
        + 'Click a term to analyze its genes.'),
      el('div', { class: 'row', role: 'radiogroup' }, ...aspects.map((a, i) => el('label', {}, el('input', {
        type: 'radio', name: 'gs-aspect', value: a, checked: i === 0, onchange: () => pick(a) }),
      ` ${r.go.aspects[a].label}`))), out);
    pick(aspects[0]);
  }
  if (r.phenotype) {
    const p = r.phenotype;
    const out = el('div');
    const draw = (all = false) => {
      const rows = p.terms.map((t) => ({ label: t.name, value: t.genes, title: `${t.id}: analyze its genes`,
        onclick: () => snapshotList('phenotype', t.id, t.name, 'phenotype') }));
      out.replaceChildren(snapshotBars(all ? rows : rows.slice(0, SNAPSHOT_SHOWN),
        Math.max(...rows.map((x) => x.value), 1)), rows.length > SNAPSHOT_SHOWN && !all ? el('p', { class: 'note' },
        `The ${SNAPSHOT_SHOWN} largest of ${rows.length} are shown. `, el('button', { class: 'link small',
          onclick: () => draw(true) }, 'Show all')) : '');
    };
    parts.push(el('h3', {}, 'Phenotype annotations', el('span', { class: 'count' },
      ` · ${p.annotated.toLocaleString()} genes with a phenotype`)),
    el('p', { class: 'note' }, p.slim ? 'Each term of SGD\'s phenotype slim (Ascomycete Phenotype Ontology '
      + 'observables), counted as SGD counts it: the genes annotated to the term plus those annotated to its '
      + 'children. Click a term to analyze every gene under it.'
      : `The genes with a phenotype under each broad category of ${p.ontology}, each gene counted once (a gene can `
      + 'be under several). Click a category to analyze its genes.'), out);
    draw();
  }
  box.replaceChildren(el('section', { class: 'enrich' }, ...parts));
}

// ----- expression (SPELL)

async function runExpression() {
  drawn.expression = true;
  const list = $('#datasets');
  const n = genes.length;
  busy(list, n > 200
    ? `Searching SPELL with the first 200 of the ${n} genes (SPELL's limit); this can take up to 30 seconds…`
    : `Searching SPELL with ${n} genes${n > 50 ? '; this can take up to 30 seconds' : ''}…`);
  $('#heatmap').replaceChildren();
  let res;
  try {
    res = await json('expression', { genes: geneIds() });
  } catch (e) {
    fail(list, e);
    return;
  }
  spellQuery = res.query;
  list.replaceChildren(...res.datasets.map((d) => {
    const item = el('li', {}, el('button', { class: 'link dataset' }, d.title),
      el('div', { class: 'note' }, DATASET_FIELDS.slice(1).map((f) => d[f]).filter(Boolean).join(' '),
        ` · ${d.num_conds} conditions · ${d.assay || ''} · weight ${d.weight.toFixed(1)}%`));
    item.querySelector('button').onclick = () => showHeatmap(d, item);
    return item;
  }));
  const notes = [];
  if (res.not_searched.length) {
    notes.push(el('details', { class: 'note' }, el('summary', {}, `SPELL searched the first ${res.searched} of the ` +
      `${res.list_size} genes (its limit); the heatmap still shows ` +
      (res.not_shown ? `the first ${res.list_size - res.not_shown}.` : 'all of them.') + ' Left out of the search:'),
    res.not_searched.join(', ')));
  }
  if (res.not_in_spell.length) {
    notes.push(el('details', { class: 'note' }, el('summary', {},
      `${res.not_in_spell.length} genes are not in SPELL:`), res.not_in_spell.join(', ')));
  }
  list.prepend(...notes);
  // Open the best dataset that measures at least half of the list genes (the top ones may measure only a few)
  const items = [...list.querySelectorAll('li')];
  for (const [i, item] of items.slice(0, 5).entries()) {
    const measured = await showHeatmap(res.datasets[i], item);
    if (measured >= spellQuery.length / 2) return;
  }
  if (items.length) await showHeatmap(res.datasets[0], items[0]);
}

async function showHeatmap(d, item) {
  if (item) {
    item.parentElement.querySelectorAll('li').forEach((li) => li.classList.remove('active'));
    item.classList.add('active');
  }
  const box = $('#heatmap');
  busy(box, 'Loading expression values…');
  let res;
  try {
    res = await json(`expression/${d.id}`, { spell_ids: spellQuery.map((q) => q.spell_id) });
  } catch (e) {
    fail(box, e);
    return 0;
  }
  lastHeat = { d, res };
  return drawHeatmap();
}

let lastHeat = null;

// The heatmap of the last dataset, genes in clustered (average linkage on correlation) or list order
function drawHeatmap() {
  const { d, res } = lastHeat;
  const box = $('#heatmap');
  const symbol = Object.fromEntries(spellQuery.map((q) => [q.spell_id, q.symbol]));
  let rows = res.rows.filter((r) => r.values);
  if ($('#heat-order').value === 'clustered') rows = clusterOrder(rows);
  lastHeat.rows = rows;
  lastHeat.symbol = symbol;
  const all = rows.flatMap((r) => r.values).filter((v) => v !== null).map(Math.abs).sort((a, b) => a - b);
  const scale = all.length ? all[Math.floor(all.length * 0.95)] || 1 : 1;
  const cellW = Math.max(4, Math.min(18, Math.floor(900 / Math.max(1, res.conditions.length))));
  const canvas = el('canvas', { width: res.conditions.length * cellW, height: rows.length * 14 });
  const ctx = canvas.getContext('2d');
  rows.forEach((r, i) => r.values.forEach((v, j) => {
    ctx.fillStyle = heatColor(v, scale);
    ctx.fillRect(j * cellW, i * 14, cellW, 14);
  }));
  canvas.onmousemove = (e) => {
    const j = Math.floor(e.offsetX / cellW);
    const i = Math.floor(e.offsetY / 14);
    if (rows[i] && res.conditions[j] !== undefined) {
      const v = rows[i].values[j];
      canvas.title = `${symbol[rows[i].gene_id]} · ${res.conditions[j]}: ${v === null ? 'missing' : v}`;
    }
  };
  const names = el('div', { class: 'heat-names' }, rows.map((r) => el('div', {}, symbol[r.gene_id])));
  const shown = new Set(rows.map((r) => r.gene_id));
  const unmeasured = res.rows.filter((r) => !shown.has(r.gene_id)).map((r) => symbol[r.gene_id]);
  box.replaceChildren(
    el('h3', {}, d.title),
    el('p', { class: 'note' }, `${rows.length} genes × ${res.conditions.length} conditions` +
      (unmeasured.length ? `; not measured in this dataset: ${unmeasured.join(', ')}` : '') + '. ',
    el('a', { href: `${cfg.spell_url}/#/dataset/${d.id}`, target: 'spell' }, 'Open in SPELL')),
    el('div', { class: 'heat' }, names, el('div', { class: 'heat-canvas' }, canvas)),
    el('div', { class: 'heat-legend' }, el('span', { style: `background:${heatColor(-scale, scale)}` }),
      ` −${scale.toFixed(1)} `, el('span', { style: `background:${heatColor(0, scale)}` }), ' 0 ',
      el('span', { style: `background:${heatColor(scale, scale)}` }), ` +${scale.toFixed(1)}`));
  return rows.length;
}

// Gene order for the heatmap: average-linkage clustering on correlation (up to CLUSTER_MAX genes), else each
// next gene is the one most correlated with the last placed (fast for big lists).
const CLUSTER_MAX = 300;

function correlation(a, b) {
  let n = 0; let sa = 0; let sb = 0; let saa = 0; let sbb = 0; let sab = 0;
  for (let i = 0; i < a.length; i += 1) {
    if (a[i] === null || b[i] === null) continue;
    n += 1; sa += a[i]; sb += b[i]; saa += a[i] * a[i]; sbb += b[i] * b[i]; sab += a[i] * b[i];
  }
  if (n < 3) return 0;
  const cov = sab - (sa * sb) / n;
  const den = Math.sqrt((saa - (sa * sa) / n) * (sbb - (sb * sb) / n));
  return den ? cov / den : 0;
}

function clusterOrder(rows) {
  const n = rows.length;
  if (n < 3) return rows;
  const sim = rows.map((r, i) => rows.map((q, j) => (i === j ? 1 : correlation(r.values, q.values))));
  if (n > CLUSTER_MAX) {
    const order = [0];
    const left = new Set(rows.keys());
    left.delete(0);
    while (left.size) {
      const last = order[order.length - 1];
      let best = null;
      for (const j of left) if (best === null || sim[last][j] > sim[last][best]) best = j;
      order.push(best);
      left.delete(best);
    }
    return order.map((i) => rows[i]);
  }
  // clusters: {members: [row indexes in leaf order]}; join the two with the highest average similarity
  let clusters = rows.map((_, i) => [i]);
  const avg = (a, b) => {
    let t = 0;
    for (const i of a) for (const j of b) t += sim[i][j];
    return t / (a.length * b.length);
  };
  while (clusters.length > 1) {
    let bi = 0; let bj = 1; let best = -Infinity;
    for (let i = 0; i < clusters.length; i += 1) {
      for (let j = i + 1; j < clusters.length; j += 1) {
        const v = avg(clusters[i], clusters[j]);
        if (v > best) { best = v; bi = i; bj = j; }
      }
    }
    const merged = clusters[bi].concat(clusters[bj]);
    clusters = clusters.filter((_, k) => k !== bi && k !== bj).concat([merged]);
  }
  return clusters[0].map((i) => rows[i]);
}

function heatTsv() {
  if (!lastHeat || !lastHeat.rows) return;
  const { d, res, rows, symbol } = lastHeat;
  saveTsv(`${cfg.key}_spell_dataset_${d.id}.tsv`, ['Gene', ...res.conditions],
    rows.map((r) => [symbol[r.gene_id], ...r.values.map((v) => (v === null ? '' : v))]));
}

// SPELL-style colours: blue below the gene's mean, yellow above, grey for missing values.
function heatColor(v, scale) {
  if (v === null || Number.isNaN(v)) return '#bbb';
  const x = Math.max(-1, Math.min(1, v / scale));
  if (x >= 0) return `rgb(${Math.round(255 * x)},${Math.round(230 * x)},0)`;
  return `rgb(0,${Math.round(90 * -x)},${Math.round(255 * -x)})`;
}

// ----- annotation downloads

function buildDownloads() {
  $('#downloads').append(...cfg.annotation_types.map((t) => {
    const b = el('button', {}, t.label);
    b.onclick = () => download('annotations', { genes: geneIds(), type: t.key }, `${cfg.key}_${t.key}.tsv`)
      .catch((e) => alert(e.message));
    return el('div', {}, b, el('span', { class: 'note' }, ' ' + t.columns.join(', ')));
  }));
}

// The species in the header is a pull-down of every species served (and Any species, on the landing page);
// picking one opens that page with the list in the box, which it runs.
function speciesCrumb() {
  if (!served || served.species.length < 2) return { text: cfg.species };
  const menu = served.species.map((s) => ({ value: s.key, text: `${s.species} (${s.name})` }));
  menu.push({ value: 'any', text: 'Any species' });
  return { label: 'Species', menu, value: cfg.key, onchange: switchSpecies };
}

function switchSpecies(key) {
  const text = $('#genes').value;
  if (text.trim()) {
    handOff({ mod: key, text, case_sensitive: $('#case-sensitive').checked,
      keep_duplicates: $('#keep-duplicates').checked });
  }
  location.href = key === 'any' ? '../' : `../${key}/`;
}

function handOff(h) {
  try {
    sessionStorage.setItem('gene-list-handoff', JSON.stringify(h));
  } catch (e) { /* storage off: the page opens with an empty box */ }
}

// ----- the list's orthologs in another species: looked up here, then opened on that species' page

const ORTHOLOG_LEVELS = [
  ['best', 'Best matches', 'Each gene\'s best-scoring orthologs (Alliance best score)'],
  ['best_reverse', 'Best both ways', 'Best matches whose own best match is the gene (best score and best reverse '
    + 'score)'],
  ['all', 'All orthologs', 'Every ortholog the Alliance lists, from any number of methods'],
];

function orthologPicker() {
  const targets = (served ? served.species : []).filter((s) => s.key !== cfg.key &&
    cfg.ortholog_species.includes(s.species));
  if (!genes.length || !targets.length) return null;
  const species = el('select', { 'aria-label': 'Species' },
    targets.map((s) => el('option', { value: s.key }, `${s.species} (${s.name})`)));
  const level = el('select', { 'aria-label': 'Which orthologs' },
    ORTHOLOG_LEVELS.map(([v, label, title]) => el('option', { value: v, title }, label)));
  const msg = el('span', { class: 'note' });
  const go = el('button', {}, 'Open →');
  go.onclick = async () => {
    const target = targets.find((s) => s.key === species.value);
    msg.textContent = ' Looking up orthologs…';
    try {
      await openOrthologs(target, level.value);
    } catch (e) {
      msg.textContent = ' ' + e.message;
    }
  };
  const ortho = el('p', { class: 'ortholog-picker' }, 'Orthologs of this list in ', species, ' ', level, ' ', go, msg);
  ortho.title = 'From the Alliance orthology (DIOPT-based); the other species\' page opens with the orthologs';
  return ortho;
}

async function openOrthologs(target, level) {
  const list = geneIds();
  const res = await json('orthologs', { genes: list, species: target.species, level });
  const ids = [...new Set(res.rows.map((r) => r.ortholog_id))];
  const found = new Set(res.rows.map((r) => r.gene_id));
  const symbol = Object.fromEntries(genes.map((g) => [g.id, g.symbol]));
  const missing = list.filter((g) => !found.has(g));
  if (!ids.length) throw new Error(`None of the genes has ${level === 'all' ? 'an ortholog' : 'such an ortholog'} `
    + `in ${target.species}.`);
  const label = ORTHOLOG_LEVELS.find((l) => l[0] === level)[1].toLowerCase();
  const note = `${ids.length} ${target.species} orthologs (${label}) of ${found.size} of the ${list.length} `
    + `${cfg.species} genes` + (missing.length
    ? `; none for ${missing.slice(0, 20).map((g) => symbol[g]).join(', ')}${missing.length > 20 ? ' …' : ''}`
    : '') + '.';
  const mapping = [...res.rows.map((r) => [r.gene_id, r.symbol, r.ortholog_id, r.ortholog_symbol,
    `${r.matched} of ${r.out_of}`, r.best ? 'Yes' : 'No', r.best_reverse ? 'Yes' : 'No']),
  ...missing.map((g) => [g, symbol[g], '', '', '', '', ''])];
  handOff({ mod: target.key, text: ids.join('\n'), note, from: cfg.key, mapping });
  location.href = `../${target.key}/`;
}

// ----- Sequences (SGD's Gene/Sequence Resources), from the Alliance's genome files (gene_list.sequences)

const SEQ_KINDS = { genomic: 'genomic DNA', coding: 'coding DNA', protein: 'protein' };
const SEQ_PREVIEW = 100;          // sequences shown on the page; the FASTA download has them all
const seqKind = () => document.querySelector('[name=seq-kind]:checked').value;
const fastaEntry = (header, seq) => `>${header}\n${(seq.match(/.{1,60}/g) || []).join('\n')}\n`;

function buildSequences() {
  const tab = $('.tabs [data-tab=sequences]');
  tab.hidden = !(cfg.chromosomes || []).length;
  if (tab.hidden) return;
  $('#seq-genome').textContent = `${cfg.species}, ${cfg.chromosomes.length} chromosomes`;
  buildStrains();
  const sync = () => {
    const kind = seqKind();
    $('#seq-up').disabled = $('#seq-down').disabled = kind !== 'genomic';
    $('#seq-reverse').disabled = kind === 'protein';
  };
  for (const r of document.querySelectorAll('[name=seq-kind]')) {
    r.onchange = () => {
      sync();
      if (drawn.sequences) runSequences();
    };
  }
  sync();
  $('#run-sequences').onclick = runSequences;
  $('#seq-region').replaceChildren(regionForm());
  if (cfg.patmatch) {
    $('#seq-patmatch-title').hidden = false;
    $('#seq-patmatch').replaceChildren(patmatchForm({}, true));
  }
}

// Other strains (SGD's assemblies): checkboxes, the reference first and checked; several at once, as on SGD. The
// Sequences tab has a picker, and so does the Gene/Sequence Resources banner (?tool=sequences), so strains can be
// chosen before the list is run; both show one choice
const REFERENCE = () => (cfg.strains || [])[0];
let strainChoice = new Set();
const chosenStrains = () => (cfg.strains || []).filter((s) => strainChoice.has(s));

function syncStrainPickers() {
  for (const b of document.querySelectorAll('.seq-strains input')) b.checked = strainChoice.has(b.value);
}

function chooseStrains(names) {
  strainChoice = new Set(names.length ? names : [REFERENCE()]);      // at least the reference
  syncStrainPickers();
  if (drawn.sequences) runSequences();
}

function strainPicker() {
  const strains = cfg.strains || [];
  const boxes = strains.map((s) => el('label', {}, el('input', { type: 'checkbox', value: s,
    checked: strainChoice.has(s), onchange: (e) => chooseStrains(
      strains.filter((x) => (x === s ? e.target.checked : strainChoice.has(x)))) }), ` ${s}`));
  const pick = (label, names) => el('button', { class: 'link small', onclick: () => chooseStrains(names) }, label);
  return [el('span', { class: 'label' }, 'Strains:'), ...boxes, el('span', { class: 'picks' }, pick('all', strains),
    ' · ', pick(`${REFERENCE()} only`, [REFERENCE()]))];
}

function buildStrains() {
  const box = $('#seq-strains');
  const strains = cfg.strains || [];
  box.hidden = strains.length < 2;
  if (box.hidden) return;
  strainChoice = new Set([REFERENCE()]);
  box.replaceChildren(...strainPicker());
  $('#seq-strain-note').textContent = ` Other strains: SGD's assemblies (${strains.length - 1}), from SGD's archive; `
    + 'their genes come from each strain\'s own gene models, so a gene can differ from the reference (W303\'s ACT1 '
    + 'has no intron) or be missing. The chromosome region box is for the reference.';
}

function setStrains(names) {
  const known = (cfg.strains || []).filter((s) => names.includes(s));
  if (!known.length) return;
  strainChoice = new Set(known);
  syncStrainPickers();
}

function jbrowseLink(chrom, start, end, text) {
  const url = (cfg.sequence_links || {}).jbrowse;
  const loc = `${chrom}:${start}..${end}`;
  return url ? el('a', { href: url.replace('{loc}', encodeURIComponent(loc)), target: 'jbrowse' }, text || loc)
    : (text || loc);
}

function saveFasta(text, filename) {
  saveBlob(new Blob([text], { type: 'text/plain' }), filename);
}

async function runSequences() {
  drawn.sequences = true;
  const box = $('#sequences');
  const kind = seqKind();
  const genomic = kind === 'genomic';
  const req = { genes: geneIds(), kind, up: genomic ? +$('#seq-up').value || 0 : 0,
    down: genomic ? +$('#seq-down').value || 0 : 0, reverse: kind !== 'protein' && $('#seq-reverse').checked };
  if ((cfg.strains || []).length > 1) req.strains = chosenStrains();
  busy(box, 'Getting the sequences…');
  let res;
  try {
    res = await json('sequences', req);
  } catch (e) {
    fail(box, e);
    return;
  }
  if (primerMode) $('#sequences').before($('#seq-primers'));
  if (restrictionMode) $('#sequences').before($('#seq-analysis'));
  if (alignMode) $('#sequences').before($('#seq-alignment'));
  if (variantMode) $('#sequences').before($('#seq-variants'));
  for (const f of pmSyncs) f();
  box.replaceChildren(sequenceResults(res));
  $('#seq-analysis').replaceChildren();
  // a tool's page runs its analysis on every new list (a link's &emboss= only on the first)
  const analysis = pendingAnalysis || toolAnalysis;
  if (variantMode && analysis === 'variants') {
    pendingAnalysis = null;
    runVariants(geneIds(), $('#seq-variants'));
  }
  $('#one-gene')?.remove();
  if (analysis && analysis !== 'variants' && res.sequences.length && (kind !== 'protein' || analysis === 'alignment')) {
    const run = (s) => runAnalysis({ analysis, gene: s.id, kind, up: res.up, down: res.down, reverse: res.reverse,
      strain: s.strain }, $('#seq-analysis'));
    run(res.sequences[0]);
    if (ONE_GENE_BOX[analysis]) oneGeneChooser(res, res.sequences[0], run, analysis);
  }
  pendingAnalysis = null;
}

// The one-gene tools (Restriction Mapper, Primer Design, Strain Alignment) show one gene at a time, as SGD's do:
// with more genes, the others are offered above its result
const ONE_GENE_BOX = { restriction: '#seq-analysis', primers: '#seq-primers', alignment: '#seq-alignment' };

function oneGeneChooser(res, shown, run, analysis) {
  const seen = new Set();
  const choices = res.sequences.filter((s) => !seen.has(s.id) && seen.add(s.id));
  $('#one-gene')?.remove();
  if (choices.length < 2) return;
  const name = (s) => s.symbol || s.systematic || s.id;
  const line = el('p', { id: 'one-gene', class: 'one-gene' }, 'Showing ', el('strong', {}, name(shown)),
    ' (one gene at a time). Pick another: ', choices.filter((s) => s.id !== shown.id).flatMap((s, i) => [
      i ? ' · ' : '', el('button', { class: 'link', onclick: () => {
        run(s);
        oneGeneChooser(res, s, run, analysis);
      } }, name(s))]));
  $(ONE_GENE_BOX[analysis]).before(line);
}

function sequenceResults(r) {
  const what = SEQ_KINDS[r.kind] + (r.up || r.down ? `, plus ${r.up} bases upstream and ${r.down} downstream` : '')
    + (r.reverse ? ', reverse complement' : '');
  // with strains, each header starts GENE_STRAIN, as on SGD
  const strained = (cfg.strains || []).length > 1;
  const header = (s) => `${s.systematic || s.id}${strained ? '_' + s.strain : ''} ${s.symbol} ${s.id} `
    + `${s.chrom}:${s.start}-${s.end}(${s.strand}) ` + what;
  const text = r.sequences.map((s) => fastaEntry(header(s), s.seq)).join('');
  const unit = r.kind === 'protein' ? 'aa' : 'bp';
  const save = el('button', {}, 'Download FASTA');
  save.onclick = () => saveFasta(text, `${cfg.key}_${r.kind}${r.reverse ? '_reverse' : ''}.fasta`);
  const copy = el('button', { class: 'link small' }, 'Copy FASTA');
  copy.onclick = () => navigator.clipboard.writeText(text).then(() => { copy.textContent = 'Copied'; });
  const parts = [el('h3', {}, `${r.sequences.length} sequence${r.sequences.length === 1 ? '' : 's'}`,
    el('span', { class: 'count' }, ` ${what}`)),
    el('div', { class: 'row' }, save, copy)];
  for (const strain of r.strains || [undefined]) {
    const these = r.missing.filter((g) => !strain || g.strain === strain);
    const none = these.filter((g) => g.model).map((g) => g.symbol);
    const unplaced = these.filter((g) => !g.model).map((g) => g.symbol);
    const where = strained ? ` in ${strain}` : '';
    if (none.length) parts.push(el('p', { class: 'note' }, `No ${SEQ_KINDS[r.kind]}${where} (not protein-coding): `
      + none.join(', ')));
    if (unplaced.length) parts.push(el('p', { class: 'warn' }, (strain && strain !== REFERENCE()
      ? `Not in ${strain}'s gene models: ` : `Not in the genome annotation${where}: `) + unplaced.join(', ')));
  }
  if (!r.sequences.length) return el('section', { class: 'enrich' }, ...parts);
  const byId = Object.fromEntries(genes.map((g) => [g.id, g]));
  const dna = r.kind !== 'protein';
  const analyze = (s, analysis) => runAnalysis({ analysis, gene: s.id, kind: r.kind, up: r.up, down: r.down,
    reverse: r.reverse, strain: s.strain }, $('#seq-analysis'));
  const several = (r.strains || []).length > 1;
  // Alliance JBrowse shows the reference only; another strain's location is its contig's
  const where = (s) => (!s.strain || s.strain === REFERENCE() ? jbrowseLink(s.chrom, s.start, s.end)
    : `${s.chrom}:${s.start}..${s.end}`);
  const rows = r.sequences.map((s) => el('tr', {},
    el('td', {}, byId[s.id] ? geneLink(byId[s.id]) : s.symbol, el('span', { class: 'id' }, ` ${s.systematic || ''}`)),
    ...(several ? [el('td', {}, s.strain)] : []),
    el('td', {}, where(s), ` (${s.strand})`),
    el('td', { class: 'n' }, `${s.seq.length.toLocaleString()} ${unit}`),
    el('td', {}, s.feature.replace(/_/g, ' ') + (s.introns ? `, ${s.introns} intron${s.introns > 1 ? 's' : ''}` : '')
      + (s.notes.length ? `; ${s.notes.join('; ')}` : '')),
    ...(dna ? [el('td', {}, ...geneAnalyses().map(([key, label], i) => [i ? ' · ' : '',
      el('button', { class: 'link small', onclick: () => analyze(s, key) }, label)]).flat())] : [])));
  const heads = ['Gene', ...(several ? ['Strain'] : []), 'Location (JBrowse)', 'Length', 'Feature',
    ...(dna ? ['Analyze'] : [])];
  const table = el('div', { class: 'scroll seq-table' }, el('table', { class: 'grid' },
    el('thead', {}, el('tr', {}, ...heads.map((h) => el('th', {}, h)))),
    el('tbody', {}, ...rows)));
  const shown = r.sequences.slice(0, SEQ_PREVIEW);
  const preview = el('pre', { class: 'fasta' }, shown.map((s) => fastaEntry(header(s), s.seq)).join(''));
  const more = r.sequences.length > SEQ_PREVIEW
    ? el('p', { class: 'note' }, `The first ${SEQ_PREVIEW} are shown; Download FASTA has all ${r.sequences.length}.`)
    : '';
  if (primerMode || restrictionMode || alignMode || variantMode) {
    return el('section', { class: 'enrich' }, ...parts, table, el('details', {},
      el('summary', {}, `Show the sequences (FASTA)`), more, preview));
  }
  return el('section', { class: 'enrich' }, ...parts, table, more, preview);
}

function regionForm() {
  const chrom = el('select', {}, ...cfg.chromosomes.map((c) =>
    el('option', { value: c.name }, `${c.name} (${c.length.toLocaleString()} bp)`)));
  const start = el('input', { type: 'number', min: 1, value: 1, class: 'coord', 'aria-label': 'Start' });
  const end = el('input', { type: 'number', min: 1, value: 1000, class: 'coord', 'aria-label': 'End' });
  const reverse = el('input', { type: 'checkbox' });
  const go = el('button', {}, 'Get region');
  const out = el('div');
  go.onclick = async () => {
    busy(out, 'Getting the region…');
    let r;
    try {
      r = await json('sequence-region', { chrom: chrom.value, start: +start.value, end: +end.value,
        reverse: reverse.checked });
    } catch (e) {
      fail(out, e);
      return;
    }
    const name = `${r.chrom}:${r.start}-${r.end}(${r.strand})`;
    const text = fastaEntry(`${name} ${cfg.species}`, r.seq);
    const save = el('button', {}, 'Download FASTA');
    save.onclick = () => saveFasta(text, `${cfg.key}_${r.chrom}_${r.start}-${r.end}.fasta`);
    const shown = text.length > 200000 ? text.slice(0, 200000) + '…\n' : text;
    const result = el('div');
    const buttons = r.seq.length <= MAX_ANALYSIS ? ANALYSES.map(([key, label]) => el('button',
      { class: 'link small', onclick: () => runAnalysis({ analysis: key, chrom: r.chrom, start: +start.value,
        end: +end.value, reverse: reverse.checked }, result) }, label)) : [];
    out.replaceChildren(el('p', {}, jbrowseLink(r.chrom, r.start, r.end, name),
      ` · ${r.seq.length.toLocaleString()} bp `, save, ...buttons.map((b) => [' ', b]).flat()), result,
    el('pre', { class: 'fasta' }, shown));
  };
  return el('div', {}, el('div', { class: 'row' }, el('label', {}, 'Chromosome ', chrom),
    el('label', {}, 'from ', start), el('label', {}, 'to ', end),
    el('label', {}, reverse, ' Reverse complement'), go),
  el('p', { class: 'note' }, 'An end before the start gives the minus strand. At most 2,000,000 bases.'), out);
}

// Restriction fragments and six-frame translations of a gene's DNA or a region, like SGD's Gene/Sequence Resources
// (EMBOSS restrict and remap there); the enzymes are REBASE's, from Biopython (gene_list.sequences)
const ANALYSES = [['restriction', 'Restriction fragments'], ['six-frame', 'Six-frame translation']];
// a gene also gets PCR primers (SGD's Primer Design, gene_list.primers); a region does not
const GENE_ANALYSES = [...ANALYSES, ['primers', 'Primers']];
// and, with other strains, its strain alignment (gene_list.alignment)
const geneAnalyses = () => ((cfg.strains || []).length > 1 ? [...GENE_ANALYSES, ['alignment', 'Align strains'],
  ['variants', 'Variants']] : GENE_ANALYSES);
const MAX_ANALYSIS = 50000;
const CUT_LIMITS = [[0, 'any number of times'], [1, 'once'], [2, 'at most twice'], [3, 'at most 3 times']];
// the restriction map's filters, SGD's Restriction Mapper's: the enzymes' ends (or six-base sites) and their cuts
const END_TYPES = [['all', 'all enzymes'], ["5' overhang", '5′ overhang'], ["3' overhang", '3′ overhang'],
  ['blunt end', 'blunt end'], ['six', 'six-base cutters']];
const CUT_COUNTS = [['any', 'any number of times'], ['1', 'once'], ['2', 'twice'], ['-2', 'at most twice'],
  ['-3', 'at most 3 times']];
const END_COLORS = { "5' overhang": '#b5179e', "3' overhang": '#2b8a3e', 'blunt end': '#d9480f' };
// SGD's links say &type= with its option names
const SGD_TYPES = { "3'overhang": ["3' overhang", 'any'], "5'overhang": ["5' overhang", 'any'],
  'blunt end': ['blunt end', 'any'], 'cut once': ['all', '1'], 'cut twice': ['all', '2'],
  'six-base cutters': ['six', 'any'] };
let restrictionFilter = { type: 'all', cuts: 'any' };   // the last filter chosen, kept for the next gene
let pendingAnalysis = null;           // from a link: ?tool=sequences&genes=YFL039C&emboss=restrict (or remap)
let toolAnalysis = null;              // a tool's own analysis (?tool=restriction...), run for every list
let primerMode = false;               // ?tool=primers: the primers above the sequences, which are folded
let restrictionMode = false;          // ?tool=restriction: the restriction map above the sequences, likewise
let alignMode = false;                // ?tool=strain-alignment: the strain alignment above the sequences, likewise
let variantMode = false;              // ?tool=variants: the Variant Viewer above the sequences, likewise

async function runAnalysis(req, box) {
  if (req.analysis === 'alignment') {
    runAlignment(req.gene, $('#seq-alignment'));
    return;
  }
  if (req.analysis === 'variants') {
    // under a list's heatmap, a gene's variants open below it, keeping the heatmap
    if (variantGeneBox && variantGeneBox.isConnected) showVariantGene(req.gene, variantGeneBox, true);
    else runVariants([req.gene], $('#seq-variants'));
    return;
  }
  if (req.analysis === 'primers') {
    // primers have their own area, so restriction fragments or a six-frame translation don't replace them
    primerForm(req, box.id === 'seq-analysis' ? $('#seq-primers') : box);
    return;
  }
  busy(box, 'Analyzing…');
  let r;
  try {
    r = await json('sequence-analysis', req);
  } catch (e) {
    fail(box, e);
    return;
  }
  box.replaceChildren(analysisResult(r, req, box));
  if (box.id === 'seq-analysis' && $('#seq-primers').childElementCount) {
    box.prepend(el('p', {}, el('button', { class: 'link small', onclick: () => $('#seq-primers')
      .scrollIntoView({ behavior: 'smooth', block: 'start' }) }, '↑ Back to the primers')));
  }
  box.scrollIntoView({ behavior: 'smooth', block: 'start' });
}

function analysisResult(r, req, box) {
  const title = Object.fromEntries(ANALYSES)[r.analysis];
  const loc = r.chrom ? `${r.chrom}:${r.start}-${r.end}(${r.strand})` : '';
  const other = r.strain && r.strain !== REFERENCE();
  const what = r.kind === 'pasted' ? `pasted sequence${r.reverse ? ', reverse complement' : ''}`
    : r.kind === 'region' ? `${loc}${r.reverse ? ', reverse complement' : ''}`
    : `${r.systematic || r.id} ${r.symbol}${other ? ' · ' + r.strain : ''} · ${SEQ_KINDS[r.kind]}`
      + (req.up || req.down ? `, plus ${req.up} bases upstream and ${req.down} downstream` : '')
      + (r.reverse ? ', reverse complement' : '');
  const name = r.kind === 'pasted' ? 'sequence' : r.kind === 'region' ? `${r.chrom}_${r.start}-${r.end}`
    : (r.systematic || r.symbol || r.id) + (other ? '_' + r.strain : '');
  const limit = el('select', {}, ...CUT_LIMITS.map(([n, label]) => el('option', { value: n }, label)));
  limit.value = r.analysis === 'six-frame' ? r.max_cuts || 0 : 0;
  const head = [el('h3', {}, title, el('span', { class: 'count' }, ` ${what}`)),
    el('p', { class: 'note' }, !loc ? '' : other ? loc : jbrowseLink(r.chrom, r.start, r.end, loc),
      `${loc ? ' · ' : ''}${r.length.toLocaleString()} bp · `
      + `commercially available enzymes with sites of 4 or more bases, one per set of isoschizomers (${r.rebase})`
      + (r.table === 3 ? ' · yeast mitochondrial code' : ''))];
  const cutsLabel = el('label', {}, 'Enzymes that cut ', limit);
  if (r.analysis === 'six-frame') {
    limit.onchange = () => runAnalysis({ ...req, max_cuts: +limit.value }, box);
    const save = el('button', {}, 'Download text');
    save.onclick = () => saveBlob(new Blob([r.text], { type: 'text/plain' }), `${cfg.key}_${name}_six_frame.txt`);
    const marked = r.enzymes.filter((c) => !r.max_cuts || c.cuts.length <= r.max_cuts).length;
    return el('section', { class: 'enrich' }, ...head, el('div', { class: 'row' }, cutsLabel, save),
      el('p', { class: 'note' }, `${marked} enzymes marked; each name starts over the first base after its cut. `
        + 'Frames +1 to +3 read the top strand, -1 to -3 the bottom; each amino acid is under the middle base of '
        + 'its codon (* a stop).'),
      el('pre', { class: 'fasta six-frame' }, r.text));
  }
  const types = el('select', { 'aria-label': 'Enzyme type' },
    ...END_TYPES.map(([v, label]) => el('option', { value: v }, label)));
  const counts = el('select', { 'aria-label': 'Cuts' }, ...CUT_COUNTS.map(([v, label]) => el('option', { value: v },
    label)));
  types.value = restrictionFilter.type;
  counts.value = restrictionFilter.cuts;
  const ofType = (c) => (types.value === 'all' || (types.value === 'six' ? c.size === 6 : c.type === types.value));
  const cutsOk = (c) => {
    const n = c.cuts.length;
    const v = counts.value;
    return v === 'any' || (v.startsWith('-') ? n <= -v : n === +v);
  };
  const map = el('div', { class: 'scroll rest-map' });
  const summary = el('p', { class: 'note' });
  const tbody = el('tbody');
  const notCut = el('details');
  let shown = [];
  const sizes = (list) => list.map((n) => n.toLocaleString()).join(', ');
  const fill = () => {
    restrictionFilter = { type: types.value, cuts: counts.value };
    shown = r.enzymes.filter((c) => ofType(c) && cutsOk(c));
    summary.textContent = `${shown.length} of the ${r.enzymes.length} enzymes that cut. Sites: ^ marks the cut in `
      + 'the top strand, _ in the bottom strand. Fragments are in order along the sequence, then by size.';
    map.replaceChildren(restrictionMap(shown, r.length, box.clientWidth || 900));
    tbody.replaceChildren(...shown.map((c) => el('tr', {},
      el('td', {}, c.enzyme, c.also.length ? el('span', { class: 'id', title: 'Isoschizomers' },
        ` (${c.also.join(', ')})`) : ''),
      el('td', { class: 'site' }, c.site),
      el('td', {}, el('span', { class: 'end-type', style: `color:${END_COLORS[c.type]}` }, '■'), ' ', c.type
        + (c.overhang ? ` (${c.overhang})` : '')),
      el('td', { class: 'n' }, c.cuts.length), el('td', {}, sizes(c.cuts)), el('td', {}, sizes(c.fragments)),
      el('td', {}, sizes([...c.fragments].sort((x, y) => y - x))))));
    const none = r.not_cutting.filter(ofType);
    notCut.replaceChildren(el('summary', {}, `${none.length} enzymes${types.value === 'all' ? '' : ' of this kind'} `
      + 'do not cut'), el('p', { class: 'note' }, none.map((c) => c.enzyme).join(', ')));
  };
  types.onchange = fill;
  counts.onchange = fill;
  fill();
  const save = el('button', {}, 'Download TSV');
  save.onclick = () => saveTsv(`${cfg.key}_${name}_restriction.tsv`,
    ['enzyme', 'isoschizomers', 'site', 'ends', 'overhang (bases)', 'cuts', 'cut after base', 'fragments (bp)',
      'fragments by size (bp)'],
    shown.map((c) => [c.enzyme, c.also.join(' '), c.site, c.type, c.overhang, c.cuts.length, c.cuts.join(' '),
      c.fragments.join(' '), [...c.fragments].sort((x, y) => y - x).join(' ')]));
  const saveNone = el('button', { class: 'link small' }, 'Download the enzymes that do not cut');
  saveNone.onclick = () => saveTsv(`${cfg.key}_${name}_not_cutting.tsv`, ['enzyme', 'site', 'ends',
    'overhang (bases)'], r.not_cutting.filter(ofType).map((c) => [c.enzyme, c.site, c.type, c.overhang]));
  return el('section', { class: 'enrich' }, ...head,
    el('div', { class: 'row' }, el('label', {}, 'Show ', types), el('label', {}, 'that cut ', counts), save,
      saveNone),
    summary, map,
    el('div', { class: 'scroll seq-table' }, el('table', { class: 'grid' },
      el('thead', {}, el('tr', {}, ...['Enzyme', 'Site', 'Ends (overhang)', 'Cuts', 'Cuts after base',
        'Fragments (bp)', 'By size'].map((h) => el('th', {}, h)))), tbody)),
    notCut);
}

// The restriction map, as SGD's Restriction Mapper draws it: a line along the sequence for each enzyme, its cuts
// marked in the colour of its ends; hover a cut for where it is
function restrictionMap(list, length, width) {
  const ROW = 16;
  const LEFT = 92;
  const right = width - 16;
  const top = 40;
  const x = (b) => LEFT + (b / length) * (right - LEFT);
  const step = niceStep(length / 8);
  const axis = [sv('line', { x1: LEFT, x2: right, y1: top - 8, y2: top - 8, stroke: '#666' })];
  for (let b = 0; b <= length; b += step) {
    axis.push(sv('line', { x1: x(b), x2: x(b), y1: top - 12, y2: top - 8, stroke: '#666' }),
      sv('text', { x: x(b), y: top - 15, 'text-anchor': 'middle', 'font-size': 10, fill: '#444' },
        b.toLocaleString()));
  }
  const legend = Object.entries(END_COLORS).map(([t, color], i) => sv('g', {},
    sv('rect', { x: LEFT + i * 110, y: 2, width: 9, height: 9, fill: color }),
    sv('text', { x: LEFT + i * 110 + 13, y: 10, 'font-size': 11, fill: '#333' }, t)));
  const rows = list.map((c, i) => {
    const y = top + i * ROW + ROW / 2;
    return sv('g', {}, sv('title', {}, `${c.enzyme} ${c.site} · ${c.type} · cuts ${c.cuts.length} time`
      + `${c.cuts.length > 1 ? 's' : ''}`),
    sv('text', { x: LEFT - 6, y: y + 4, 'text-anchor': 'end', 'font-size': 11, fill: '#222' }, c.enzyme),
    sv('line', { x1: LEFT, x2: right, y1: y, y2: y, stroke: '#ddd' }),
    ...c.cuts.map((n) => sv('line', { x1: x(n), x2: x(n), y1: y - 6, y2: y + 6, stroke: END_COLORS[c.type],
      'stroke-width': 2 }, sv('title', {}, `${c.enzyme} cuts after base ${n.toLocaleString()}`))));
  });
  const h = top + list.length * ROW + 8;
  return sv('svg', { width, height: h, viewBox: `0 0 ${width} ${h}`, role: 'img',
    'aria-label': `Restriction map of ${list.length} enzymes`, class: 'restriction-map' },
  ...legend, ...axis, ...rows);
}

// ----- Chromosome map: where the list's genes are on the chromosomes (gene_list.chromosomes), on the physical map
// (Mb; every species) or the genetic map (cM: WormBase's from SimpleMine, SGD's). Drawn as SVG: the chromosomes
// side by side to one scale, each list gene a tick with its name beside it (names pushed apart so they don't overlap)

const SVG_NS = 'http://www.w3.org/2000/svg';
const MAP_KINDS = { genetic: 'Genetic map (cM)', physical: 'Physical map (Mb)' };
const MAP_HEIGHT = 520;           // the plot's height in pixels
const LABEL_GAP = 11;             // pixels between gene names
let chromMap = null;              // the last map drawn (its response), for the downloads

function sv(tag, attrs, ...children) {
  const node = document.createElementNS(SVG_NS, tag);
  for (const [k, v] of Object.entries(attrs || {})) node.setAttribute(k, v);
  for (const c of children.flat()) {
    if (c !== null && c !== undefined && c !== '') node.append(c instanceof Node ? c : document.createTextNode(c));
  }
  return node;
}

const mapKind = () => (document.querySelector('[name=chrom-kind]:checked') || {}).value;

function buildChromosomeMap() {
  const kinds = cfg.chromosome_maps || [];
  const tab = $('.tabs [data-tab=chromosomes]');
  tab.hidden = !kinds.length;
  if (tab.hidden) return;
  // WormBase users asked for the genetic map: it comes first there; &kind=genetic asks for it anywhere
  const asked = new URLSearchParams(location.search).get('kind');
  const ordered = (asked === 'genetic' || (cfg.key === 'wb' && asked !== 'physical') ? ['genetic', 'physical']
    : ['physical', 'genetic']).filter((k) => kinds.includes(k));
  // a genetic map covers only the genes mapped genetically: say how many, so its reach is clear before choosing it
  const counts = cfg.chromosome_map_genes || {};
  $('#chrom-kinds').replaceChildren(...ordered.map((k, i) => el('label', {}, el('input', { type: 'radio',
    name: 'chrom-kind', value: k, checked: i === 0, onchange: () => drawn.chromosomes && runChromosomeMap() }),
  ` ${MAP_KINDS[k]}`, k === 'genetic' && counts.genetic ? el('span', { class: 'note' },
    ` · ${counts.genetic.toLocaleString()} genes`) : '')));
  $('#chrom-labels').onchange = () => chromMap && drawChromosomeMap(chromMap);
  $('#chrom-positions').onchange = () => chromMap && drawChromosomeMap(chromMap);
  $('#chrom-svg').onclick = () => chromMap && saveBlob(new Blob([svgText()], { type: 'image/svg+xml' }),
    `${cfg.key}_${chromMap.kind}_map.svg`);
  $('#chrom-png').onclick = () => chromMap && savePng();
  $('#chrom-tsv').onclick = () => chromMap && saveTsv(`${cfg.key}_${chromMap.kind}_map.tsv`,
    ['gene id', 'symbol', 'chromosome', `position (${chromMap.unit})`, 'error (cM)', 'start (bp)', 'end (bp)'],
    chromMap.genes.map((g) => [g.id, g.symbol, g.chrom, g.position, g.error ?? '', g.start ?? '', g.end ?? '']));
}

async function runChromosomeMap() {
  drawn.chromosomes = true;
  const box = $('#chromosome-map');
  busy(box, 'Placing the genes…');
  try {
    chromMap = await json('chromosome-map', { genes: geneIds(), kind: mapKind() });
  } catch (e) {
    chromMap = null;
    fail(box, e);
    return;
  }
  if (!chromMap.genes.length && !chromMap.elsewhere.length) {
    noneOnMap(chromMap);
    return;
  }
  drawChromosomeMap(chromMap);
}

// None of the list genes is on this map (most often the genetic map, which covers only the genes mapped
// genetically): say so plainly, with a way to the other map, rather than draw empty chromosomes
function noneOnMap(m) {
  const genetic = m.kind === 'genetic';
  const counts = cfg.chromosome_map_genes || {};
  const other = (cfg.chromosome_maps || []).find((k) => k !== m.kind);
  const switchTo = other ? el('button', { onclick: () => {
    const radio = document.querySelector(`[name=chrom-kind][value=${other}]`);
    if (radio) radio.checked = true;
    runChromosomeMap();
  } }, `Show the ${MAP_KINDS[other].replace(/ \(.*/, '').toLowerCase()}`) : '';
  const n = counts.genetic || 0;
  // a genetic map that covers few genes (SGD's: 665 of ~7,000) holds the loci mapped by classical genetics
  const reach = genetic ? `${cfg.name} has genetic map positions for ${n.toLocaleString()} of its `
    + `${(cfg.gene_count || 0).toLocaleString()} genes` + (n < (cfg.gene_count || 0) / 2 ? ', most of them loci '
    + 'mapped by classical genetics; genes found later, from the genome sequence, have none.' : '.')
    : 'The Alliance gene file gives none of them a location on the chromosomes.';
  $('#chromosome-map').replaceChildren(el('div', { class: 'chrom-none' },
    el('p', {}, el('b', {}, `None of your ${m.missing.length} genes has a `
      + `${genetic ? 'genetic map position' : 'chromosome location'}.`), ' ', reach),
    switchTo));
  $('#chrom-note').textContent = '';
  $('#chrom-missing').replaceChildren(el('p', { class: 'note' }, `No ${genetic ? 'genetic map position'
    : 'location'}: `, m.missing.map((g) => g.symbol).join(', ')));
}

function spread(items, top, bottom) {
  // Label positions near their ticks but at least LABEL_GAP apart and inside top..bottom
  const ys = items.map((it) => it.y);
  for (let i = 0; i < ys.length; i++) ys[i] = Math.max(ys[i], i ? ys[i - 1] + LABEL_GAP : top);
  for (let i = ys.length - 1; i >= 0; i--) {
    ys[i] = Math.min(ys[i], i < ys.length - 1 ? ys[i + 1] - LABEL_GAP : bottom);
  }
  return ys;
}

// a mitochondrial genome (tens of kb beside chromosomes of Mb) is drawn only when a list gene is on it
const MITO = /^(chr)?(mt|mtdna|m|mito.*|mitochondrion.*)$/i;

function drawChromosomeMap(m) {
  const box = $('#chromosome-map');
  const genetic = m.kind === 'genetic';
  const onChrom = new Set(m.genes.map((g) => g.chrom));
  const chroms = m.chromosomes.filter((c) => !MITO.test(c.name) || onChrom.has(c.name));
  const lo = Math.min(...chroms.map((c) => c.start));
  const hi = Math.max(...chroms.map((c) => c.end));
  const width = Math.max(box.clientWidth || 900, 600);
  const left = 56;
  const top = 34;
  const y = (v) => top + ((v - lo) / ((hi - lo) || 1)) * MAP_HEIGHT;
  const showNames = $('#chrom-labels').checked;
  const showPositions = $('#chrom-positions').checked;         // beside the names, so exported figures have them
  const position = (g) => (genetic ? g.position.toFixed(1) : g.position.toFixed(2));
  const byChrom = {};
  for (const g of m.genes) (byChrom[g.chrom] = byChrom[g.chrom] || []).push(g);
  // Each chromosome's column is as wide as its longest label (a chromosome with no list genes, just the bar), so
  // labels never run into the next chromosome; room to spare is shared out, up to 260 pixels a column
  const measure = document.createElement('canvas').getContext('2d');
  measure.font = '10px system-ui, sans-serif';
  const slots = Math.floor(MAP_HEIGHT / LABEL_GAP);
  const need = chroms.map((c) => {
    const these = byChrom[c.name] || [];
    // the bar is at 14-22 in its column and a label starts at 37, so a column needs 23 plus its widest label to
    // keep clear of the next bar (and 28, room for a bar and its name, otherwise)
    if (!showNames || !these.length || these.length > slots) return 28;
    return 27 + Math.max(...these.map((g) => measure.measureText(g.symbol
      + (showPositions ? ` (${position(g)})` : '')).width));
  });
  const spare = Math.max(0, (width - left - 10 - need.reduce((a, b) => a + b, 0)) / chroms.length);
  const cols = need.map((n) => Math.max(n, Math.min(260, n + spare)));
  const offsets = cols.map((_, i) => cols.slice(0, i).reduce((a, b) => a + b, 0));
  const total = cols.reduce((a, b) => a + b, 0);
  const fmt = (v) => (genetic ? v.toFixed(2) : v >= 1 ? v.toFixed(2) : (v * 1000).toFixed(1) + ' kb');
  const svg = sv('svg', { xmlns: SVG_NS, width: left + total + 10, height: top + MAP_HEIGHT + 30,
    class: 'chrom-map', 'font-family': 'system-ui, sans-serif', 'font-size': 10 });
  svg.append(sv('rect', { x: 0, y: 0, width: '100%', height: '100%', fill: '#ffffff' }));
  // the scale on the left, and 0 cM across the genetic map
  const step = niceStep((hi - lo) / 8);
  const decimals = Math.max(0, -Math.floor(Math.log10(step)));     // the axis in the unit it is headed with
  for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) {
    svg.append(sv('line', { x1: left - 6, x2: left - 2, y1: y(v), y2: y(v), stroke: '#888' }),
      sv('text', { x: left - 8, y: y(v) + 3, 'text-anchor': 'end', fill: '#555' }, v.toFixed(decimals)));
  }
  svg.append(sv('text', { x: 4, y: top - 18, fill: '#555' }, m.unit));
  if (genetic && lo < 0 && hi > 0) {
    svg.append(sv('line', { x1: left, x2: left + total, y1: y(0), y2: y(0), stroke: '#bbb',
      'stroke-dasharray': '3 3' }));
  }
  chroms.forEach((c, i) => {
    const x = left + offsets[i] + 14;
    const these = (byChrom[c.name] || []).sort((a, b) => a.position - b.position);
    const name = c.name.replace(/^chr/i, '');
    svg.append(sv('text', { x: x + 4, y: top - 10, 'text-anchor': 'middle', 'font-weight': 600, 'font-size': 11 },
      name));
    svg.append(sv('rect', { x, y: y(c.start), width: 8, height: Math.max(2, y(c.end) - y(c.start)), rx: 4,
      fill: '#dde7ea', stroke: '#9bb3ba' }, sv('title', {}, `${c.name}: ${fmt(c.start)} to ${fmt(c.end)} `
      + `${genetic ? 'cM' : ''}`.trim() + ` · ${c.genes.toLocaleString()} genes`)));
    const labelled = showNames && these.length <= slots;
    const ys = labelled ? spread(these.map((g) => ({ y: y(g.position) })), top, top + MAP_HEIGHT) : [];
    these.forEach((g, j) => {
      const ty = y(g.position);
      const where = `${g.symbol} · ${c.name} ${genetic ? g.position.toFixed(2) + (g.error != null
        ? ` ± ${g.error.toFixed(2)}` : '') + ' cM' : `${(g.start || 0).toLocaleString()}..`
        + `${(g.end || 0).toLocaleString()}`}`;
      const link = sv('a', { href: g.url, target: 'gene' }, sv('title', {}, where),
        sv('line', { x1: x - 4, x2: x + 12, y1: ty, y2: ty, stroke: '#c2410c', 'stroke-width': 1.5 }));
      if (labelled) {
        link.append(sv('polyline', { points: `${x + 12},${ty} ${x + 18},${ys[j]} ${x + 21},${ys[j]}`, fill: 'none',
          stroke: '#c2410c', 'stroke-width': 0.6 }),
        sv('text', { x: x + 23, y: ys[j] + 3, fill: '#1b2528' }, g.symbol,
          showPositions ? sv('tspan', { fill: '#666' }, ` (${position(g)})`) : ''));
      }
      svg.append(link);
    });
    if (these.length && !labelled) {
      svg.append(sv('text', { x: x + 4, y: top + MAP_HEIGHT + 16, 'text-anchor': 'middle', fill: '#555' },
        `${these.length} genes`));
    }
  });
  box.replaceChildren(svg);
  const shown = m.genes.length;
  const lengths = genetic ? (cfg.key === 'sgd' ? 'Positions are SGD\'s genetic map positions, in cM from the '
    + 'centromere (negative: the left arm), from its features file and two-point mapping data; '
    : 'Positions are WormBase\'s genetic map positions (SimpleMine), with their errors; ')
    + 'each chromosome is drawn from its leftmost to its rightmost gene, centred on 0 cM.'
    : chroms.every((c) => c.length_known) ? 'Chromosomes are drawn to their full lengths.'
      : 'Chromosome lengths are the extent of their annotated genes.';
  $('#chrom-note').textContent = `${shown} of ${m.genes.length + m.elsewhere.length + m.missing.length} genes `
    + `placed. ${lengths} Hover over a gene for its position; click it for its page. Where a chromosome has more `
    + 'genes than fit, only their ticks are drawn.';
  const notes = [];
  if (m.elsewhere.length) notes.push(el('p', { class: 'note' }, 'On sequences not drawn (unplaced scaffolds): ',
    m.elsewhere.map((g) => g.symbol).join(', ')));
  if (m.missing.length) notes.push(el('p', { class: 'note' }, `No ${genetic ? 'genetic map position' : 'location'}: `,
    m.missing.map((g) => g.symbol).join(', ')));
  $('#chrom-missing').replaceChildren(...notes);
}

function niceStep(raw) {
  const p = 10 ** Math.floor(Math.log10(raw || 1));
  return [1, 2, 5, 10].map((f) => f * p).find((s) => s >= raw) || p * 10;
}

function svgText() {
  const svg = $('#chromosome-map svg');
  return '<?xml version="1.0" encoding="UTF-8"?>\n' + new XMLSerializer().serializeToString(svg);
}

function savePng() {
  const svg = $('#chromosome-map svg');
  const w = +svg.getAttribute('width');
  const h = +svg.getAttribute('height');
  const img = new Image();
  img.onload = () => {
    const canvas = el('canvas', { width: w * 2, height: h * 2 });
    const ctx = canvas.getContext('2d');
    ctx.scale(2, 2);
    ctx.drawImage(img, 0, 0);
    canvas.toBlob((b) => saveBlob(b, `${cfg.key}_${chromMap.kind}_map.png`), 'image/png');
  };
  img.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(svgText());
}

// ----- PCR primers, as SGD's Primer Design (gene_list.primers; Primer3 with SGD's settings): a gene's genomic DNA
// with up to 1 kb on each side, the target counted from its start codon; or a pasted sequence

const PRIMER_FIELDS = [            // [key, label, default] in SGD's form order
  ['start', 'Target start', 500], ['end', 'Target end', 900], ['max_product', 'Maximum product size (optional)', ''],
  ['min_size', 'Primer length: min', 18], ['opt_size', 'optimum', 20], ['max_size', 'max', 23],
  ['min_tm', 'Tm (°C): min', 57], ['opt_tm', 'optimum', 59], ['max_tm', 'max', 62],
  ['min_gc', 'GC (%): min', 30], ['opt_gc', 'optimum', 50], ['max_gc', 'max', 70],
  ['self_any', 'Max self complementarity', 8], ['self_end', "max 3' self", 3],
  ['pair_any', 'Max pair complementarity', 8], ['pair_end', "max 3' pair", 3]];

let primerSettings = null;            // the last settings used, kept for the next gene or strain

function primerForm(req, box) {
  const last = primerSettings || {};
  const inputs = Object.fromEntries(PRIMER_FIELDS.map(([k, , v]) => [k, el('input', { type: 'number',
    value: k in last ? last[k] : v,
    class: 'bp', 'aria-label': k })]));
  const field = (k) => el('label', {}, `${PRIMER_FIELDS.find((f) => f[0] === k)[1]} `, inputs[k]);
  const force = el('input', { type: 'checkbox', checked: !!last.force_ends });
  const pasted = el('textarea', { rows: 4, cols: 70, placeholder: 'Or paste a DNA sequence (bases only; the target '
    + 'is then counted from its first base)' });
  const out = el('div');
  const gene = req.gene && (genes.find((g) => g.id === req.gene) || {}).symbol;
  const strain = req.strain && req.strain !== REFERENCE() ? ` · ${req.strain}` : '';
  const go = el('button', {}, 'Design primers');
  go.onclick = () => {
    const body = { force_ends: force.checked };
    for (const [k] of PRIMER_FIELDS) if (inputs[k].value !== '') body[k] = +inputs[k].value;
    primerSettings = { ...body };
    if (pasted.value.trim()) body.sequence = pasted.value;
    else Object.assign(body, { gene: req.gene, strain: req.strain || REFERENCE() || 'S288C' });
    runPrimers(body, out);
  };
  const about = req.gene ? 'As SGD\'s Primer Design: Primer3 with SGD\'s settings. The template is the gene\'s '
    + 'genomic DNA with up to 1 kb on each side; the target is counted from its start codon (negative: upstream). '
    + 'SGD\'s default target is bases 500 to 900.'
    : 'Paste a DNA sequence below (bases only; numbers and spaces are ignored) and set the target, counted from '
    + 'its first base. Primer3 runs with SGD\'s settings.';
  box.replaceChildren(el('section', { class: 'enrich' },
    el('h3', {}, 'PCR primers', el('span', { class: 'count' }, ` ${gene || (req.gene ? '' : 'for a sequence')}`
      + strain)),
    el('p', { class: 'note' }, about),
    el('div', { class: 'row primer-fields' }, field('start'), field('end'), field('max_product'),
      el('label', {}, force, " Force the primers' 3' ends to the target's ends")),
    el('div', { class: 'row primer-fields' }, field('min_size'), field('opt_size'), field('max_size')),
    el('div', { class: 'row primer-fields' }, field('min_tm'), field('opt_tm'), field('max_tm')),
    el('div', { class: 'row primer-fields' }, field('min_gc'), field('opt_gc'), field('max_gc')),
    el('div', { class: 'row primer-fields' }, field('self_any'), field('self_end'), field('pair_any'),
      field('pair_end')),
    pasted, el('div', { class: 'row' }, go), out));
  if (req.gene) {
    box.scrollIntoView({ behavior: 'smooth', block: 'start' });
    go.click();                        // the defaults at once, as SGD's links do
  }
}

async function runPrimers(body, out) {
  busy(out, 'Picking primers…');
  let r;
  try {
    r = await json('primers', body);
  } catch (e) {
    fail(out, e);
    return;
  }
  const name = r.gene ? (r.systematic || r.symbol) + (r.strain && r.strain !== REFERENCE() ? '_' + r.strain : '')
    : 'sequence';
  if (!r.pairs.length) {
    out.replaceChildren(el('p', { class: 'warn' }, 'Primer3 found no primer pairs with these settings.'),
      el('pre', { class: 'fasta' }, Object.entries(r.notes).map(([k, v]) => `${k.replace('PRIMER_', '')
        .replace('_EXPLAIN', '').toLowerCase()}: ${v}`).join('\n')));
    return;
  }
  const where = (p) => (r.gene ? `${p.from_start}` : `${p.start}`);
  const product = el('div');
  const show = (pair, row) => {
    for (const tr of row.parentNode.children) tr.classList.toggle('chosen', tr === row);
    const s = pair.sequence;
    const L = pair.left.length;
    const R = pair.right.length;
    product.replaceChildren(el('p', { class: 'note' }, `Pair ${r.pairs.indexOf(pair) + 1}: product of `
      + `${pair.product} bp, primers marked`),
    el('pre', { class: 'fasta primer-product' }, el('mark', {}, s.slice(0, L)), s.slice(L, s.length - R),
      el('mark', {}, s.slice(s.length - R))));
  };
  const rows = r.pairs.map((p, i) => {
    const tr = el('tr', {}, el('td', { class: 'n' }, i + 1),
      el('td', { class: 'site' }, p.left.sequence), el('td', { class: 'n' }, where(p.left)),
      el('td', { class: 'n' }, p.left.tm), el('td', { class: 'n' }, p.left.gc),
      el('td', { class: 'site' }, p.right.sequence), el('td', { class: 'n' }, where(p.right)),
      el('td', { class: 'n' }, p.right.tm), el('td', { class: 'n' }, p.right.gc),
      el('td', { class: 'n' }, p.product), el('td', { class: 'n' }, p.penalty));
    tr.onclick = () => show(p, tr);
    return tr;
  });
  const save = el('button', { class: 'link small' }, 'Download TSV');
  save.onclick = () => saveTsv(`${cfg.key}_${name}_primers.tsv`, ['pair', 'left primer', 'left start', 'left Tm',
    'left GC%', 'right primer', 'right start', 'right Tm', 'right GC%', 'product (bp)', 'penalty'],
  r.pairs.map((p, i) => [i + 1, p.left.sequence, where(p.left), p.left.tm, p.left.gc, p.right.sequence,
    where(p.right), p.right.tm, p.right.gc, p.product, p.penalty]));
  const from = r.gene ? 'from the start codon' : 'in the sequence';
  out.replaceChildren(el('div', { class: 'row' }, el('span', { class: 'note' }, `${r.pairs.length} pairs; `
    + `positions are each primer's first base on the top strand, ${from}. Click a pair for its product.`), save),
  el('div', { class: 'scroll seq-table' }, el('table', { class: 'grid primer-table' },
    el('thead', {}, el('tr', {}, ...['#', 'Left primer (5′→3′)', 'Start', 'Tm', 'GC%',
      'Right primer (5′→3′)', 'Start', 'Tm', 'GC%', 'Product', 'Penalty'].map((h) => el('th', {}, h)))),
    el('tbody', {}, ...rows))),
  product);
  show(r.pairs[0], rows[0]);
}

// Links straight to a tool, for MODs' own GO Term Finder and GO Slim Mapper links: ?tool=go-term-finder or
// ?tool=go-slim opens that tool once the list is analyzed; &genes=ATG1,ATG13 (separated by commas, spaces or
// semicolons) fills in the list and analyzes it at once. The URL stays, so the link can be bookmarked.
// The page says which tool it is opening: a banner above the list, the Analyze button, the title and the heading.
const TOOLS = {
  'go-term-finder': ['enrichment', 'GO Term Finder', 'Find the GO terms your genes share more often than chance ' +
    'would give. Paste or upload your genes and click Run GO Term Finder; the options (aspects, evidence codes, ' +
    'background, correction) and the results open below.'],
  'go-slim': ['goslim', 'GO Slim Mapper', 'Sort your genes into broad GO categories, the terms of a GO slim. ' +
    'Paste or upload your genes and click Run GO Slim Mapper; choose the slim, the aspect and its terms below.'],
  'chromosome-map': ['chromosomes', 'Chromosome map', 'See where your genes are on the chromosomes: on the ' +
    'genetic map (cM; WormBase and SGD) or the physical map (Mb), each gene marked and named. Paste or upload ' +
    'your genes and click Draw the map.', 'Draw the map'],
  primers: ['sequences', 'Primer Design', 'Design PCR primers with Primer3 and SGD\'s settings: for a gene, in S288C ' +
    'or another strain (the template is its genomic DNA with up to 1 kb on each side), or for a DNA sequence you ' +
    'paste. Enter a gene and click Design primers; the target and the primer settings come up with the results.',
  'Design primers'],
  patmatch: ['sequences', 'Pattern Matching', 'Search every ORF, its protein, the DNA between genes or the whole ' +
    'genome (S288C or another strain) for a short DNA or peptide pattern, as SGD\'s PatMatch does: ambiguity codes, ' +
    'classes, repeats and up to 3 mismatches. Enter a pattern and click Search.', 'Use these genes'],
  interactions: ['network', 'Interactions', 'See the physical and genetic interactions of your genes, as SGD\'s ' +
    'Interactions pages list a gene\'s: each gene\'s partners with the interaction types, assays and references, ' +
    'and the network they make. Enter one or more genes and click Show interactions.', 'Show interactions'],
  'genome-snapshot': ['chromosomes', 'Genome Snapshot', 'The genome at a glance, as SGD\'s Genome Snapshot shows ' +
    'it: the features on each chromosome, and how many genes each GO slim term and each broad phenotype covers. ' +
    'Click a GO or phenotype bar to analyze its genes; or paste genes below to place them on the chromosomes.',
  'Draw the map'],
  pathways: ['pathways', 'Pathways', 'SGD\'s biochemical pathways (YeastPathways): browse all of them, each with '
    + 'its enzymes, EC numbers, genes and references, or enter your genes and click Find pathways to see the '
    + 'pathways they are in.', 'Find pathways'],
  restriction: ['sequences', 'Restriction Mapper', 'Map the restriction sites in a gene (in S288C or another ' +
    'strain, with flanking bases if you like) or in a DNA sequence you paste: each enzyme\'s cuts drawn along the ' +
    'sequence, its fragments, and the enzymes that do not cut. Enter a gene and click Map restriction sites; ' +
    'choose the kind of enzyme and how often it cuts above the map.', 'Map restriction sites'],
  variants: ['sequences', 'Variant Viewer', 'See how SGD\'s 11 other strains differ from S288C, as SGD\'s Variant ' +
    'Viewer shows it: for a list, each gene\'s DNA and protein similarity to S288C in every strain; for a gene, its ' +
    'SNPs, insertions and deletions in the coding DNA, introns and flanks, drawn on the gene and aligned. Enter ' +
    'genes and click Show variants.', 'Show variants'],
  'strain-alignment': ['sequences', 'Strain Alignment', 'See a gene\'s protein and coding DNA aligned across ' +
    'S288C and SGD\'s 11 other strains, as SGD\'s Strain Alignment shows them: a tree of the strains, each column ' +
    'coloured by how identical it is, and the residues that differ from S288C. Enter a gene and click Align strains.',
  'Align strains'],
  sequences: ['sequences', 'Gene/Sequence Resources', 'Get the genomic DNA (with flanking bases if you like), ' +
    'coding DNA or protein of your genes (in S288C or other strains), and their restriction fragments or ' +
    'six-frame translations. Paste or ' +
    'upload your genes and click Get sequences; or, for any stretch of a chromosome, open Get a chromosome region ' +
    'instead.', 'Get sequences'],
};
// a tool a species does not have (no GO slims, no genome sequence here) opens the page as usual
const toolMissing = (tab, key) => (tab === 'goslim' && !(cfg.go_slims || []).length)
  || (tab === 'chromosomes' && !(cfg.chromosome_maps || []).length)
  || (tab === 'sequences' && !(cfg.chromosomes || []).length) || (key === 'patmatch' && !cfg.patmatch)
  || (['strain-alignment', 'variants'].includes(key) && (cfg.strains || []).length < 2)
  || (tab === 'pathways' && !hasPathways())
  || (key === 'interactions' && !(cfg.network_kinds || []).some((k) => k.key in INTERACTION_KIND_LABELS));

// Under /sequence-tools/ (www.alliancegenome.org/sequence-tools/sgd/) the page offers only the sequence tools,
// Gene/Sequence Resources when no tool is named; the gene-list tools stay under /gene-list-explorer/
const SEQUENCE_TOOLS = ['sequences', 'patmatch', 'primers', 'restriction', 'strain-alignment', 'variants'];
const SEQUENCE_SITE = '/sequence-tools/';
const sequenceSite = () => location.pathname.includes(SEQUENCE_SITE);
const siteTitle = () => (sequenceSite() ? `${cfg.name} Sequence Tools` : cfg.title);
const explorerUrl = (search = '') => location.pathname.replace(SEQUENCE_SITE, '/gene-list-explorer/') + search;

function openTool() {
  const params = new URLSearchParams(location.search);
  if (sequenceSite()) {
    // another tool, or one this species lacks, opens in the Gene List Explorer
    const key = params.get('tool') || 'sequences';
    if (!SEQUENCE_TOOLS.includes(key) || toolMissing(TOOLS[key][0], key)) {
      location.replace(explorerUrl(location.search));
      return true;
    }
    params.set('tool', key);
  }
  const tool = TOOLS[params.get('tool')];
  // SGD's tools name the gene seqname= (Restriction Mapper) or name= (Primer Design)
  // (and SGD's Strain Alignment locus=)
  const listed = (params.get('genes') || (params.get('tool') === 'patmatch' ? '' : params.get('seqname')
    || params.get('name') || params.get('locus')) || '').split(/[\s,;]+/)
    .filter(Boolean);
  if (!tool && !listed.length) return false;
  // SGD's links name EMBOSS programs: emboss=restrict (restriction fragments) or remap (six-frame translation)
  const wanted = { restrict: 'restriction', remap: 'six-frame', restriction: 'restriction', 'six-frame': 'six-frame',
    primers: 'primers', primer3: 'primers' };
  if (tool && tool[0] === 'sequences') {
    // ?tool=primers is Primer Design: the primers for the first gene, shown first (SGD's /primer3?name= links)
    primerMode = params.get('tool') === 'primers';
    // ?tool=restriction is the Restriction Mapper (SGD's /restrictionMapper?seqname=ACT1&type=cut once links)
    restrictionMode = params.get('tool') === 'restriction';
    // ?tool=strain-alignment is Strain Alignment (SGD's /strainAlignment?locus=ACT1&type=dna links)
    alignMode = params.get('tool') === 'strain-alignment';
    variantMode = params.get('tool') === 'variants';
    if (alignMode && ['dna', 'protein'].includes(params.get('type'))) alignView = params.get('type');
    toolAnalysis = primerMode ? 'primers' : restrictionMode ? 'restriction' : alignMode ? 'alignment'
      : variantMode ? 'variants' : null;
    pendingAnalysis = toolAnalysis || wanted[params.get('emboss') || params.get('analysis')] || null;
    const preset = SGD_TYPES[(params.get('type') || '').toLowerCase()];
    if (preset) restrictionFilter = { type: preset[0], cuts: preset[1] };
    // &strains=W303,SK1 (or &strain=W303; SGD's own links say strains=W303|S288C)
    const strains = (params.get('strains') || params.get('strain') || '').split(/[\s,;|]+/).filter(Boolean);
    if (strains.length) setStrains(strains);
  }
  if (tool && !toolMissing(tool[0], params.get('tool'))) {
    if (tool[0] === 'enrichment') {
      document.querySelector('[name=enrich-method][value=gotf]').checked = true;
      chooseEnrichMethod();
    }
    for (const b of document.querySelectorAll('.tabs button')) b.classList.toggle('active', b.dataset.tab === tool[0]);
    showToolBanner(tool, params.get('tool'));
  }
  if (listed.length) {
    $('#genes').value = listed.join('\n');
    analyze();
  }
  return true;
}

// Pathways (SGD's YeastPathways table): the pathways of the list's genes, every pathway, and a pathway's steps
const hasPathways = () => (cfg.term_kinds || []).some((k) => k.key === 'pathway');
let pathwayIndex = null;              // every pathway (name, gene count), fetched once

async function runListPathways() {
  drawn.pathways = true;
  // the tool page's own "Browse all pathways" gives way to the tab's, once there is a list
  const bannerBrowse = document.querySelector('.tool-banner .tool-region');
  if (bannerBrowse) bannerBrowse.hidden = true;
  const box = $('#list-pathways');
  busy(box, 'Finding the pathways…');
  let r;
  try {
    r = await json('list-pathways', { genes: geneIds() });
  } catch (e) {
    fail(box, e);
    return;
  }
  const detail = $('#pathway-detail');
  const save = el('button', { class: 'link small' }, 'Download TSV');
  save.onclick = () => saveTsv(`${cfg.key}_list_pathways.tsv`, ['pathway', 'list genes in it', 'pathway genes',
    'list genes'], r.pathways.map((x) => [x.name, x.hits.length, x.size, x.hits.map((g) => g.symbol).join(' ')]));
  box.replaceChildren(el('section', { class: 'enrich' },
    el('h3', {}, 'Your genes\' pathways', el('span', { class: 'count' }, ` ${r.pathways.length} pathways, `
      + `${r.genes_in_pathways} of the ${r.list_size} list genes in them`)),
    el('p', { class: 'note' }, 'SGD\'s biochemical pathways (YeastPathways) with any list gene, most list genes '
      + 'first. The Enrichment tab tests them for enrichment. Click a pathway for its steps.'),
    r.pathways.length ? el('div', { class: 'row' }, save) : '',
    r.pathways.length ? el('div', { class: 'scroll seq-table' }, el('table', { class: 'grid' },
      el('thead', {}, el('tr', {}, ...['Pathway', 'List genes', 'Pathway genes', 'Which'].map((h) => el('th', {},
        h)))),
      el('tbody', {}, ...r.pathways.map((x) => el('tr', {},
        el('td', {}, el('button', { class: 'link small', onclick: () => showPathway(x.id, detail) }, x.name)),
        el('td', { class: 'n' }, x.hits.length), el('td', { class: 'n' }, x.size),
        el('td', {}, ...x.hits.map((g, i) => [i ? ', ' : '', geneLink(g)]).flat())))))) : el('p', { class: 'note' },
      'None of the list genes is in a pathway.')));
}

// All pathways, filtered as you type
function pathwayBrowser(detail) {
  const q = el('input', { type: 'search', placeholder: 'Filter pathways, e.g. glycolysis', 'aria-label':
    'Filter pathways', class: 'pm-pattern' });
  const body = el('tbody');
  const count = el('span', { class: 'note' });
  const draw = () => {
    const words = q.value.toLowerCase().split(/\s+/).filter(Boolean);
    const shown = (pathwayIndex || []).filter((x) => words.every((w) => x.name.toLowerCase().includes(w)));
    count.textContent = `${shown.length} of ${(pathwayIndex || []).length} pathways`;
    body.replaceChildren(...shown.map((x) => el('tr', {},
      el('td', {}, el('button', { class: 'link small', onclick: () => showPathway(x.id, detail) }, x.name)),
      el('td', { class: 'n' }, x.genes))));
  };
  q.oninput = draw;
  const box = el('div', {}, el('div', { class: 'row' }, q, count),
    el('div', { class: 'scroll seq-table' }, el('table', { class: 'grid' },
      el('thead', {}, el('tr', {}, el('th', {}, 'Pathway'), el('th', {}, 'Genes'))), body)));
  const load = async () => {
    if (!pathwayIndex) {
      try {
        pathwayIndex = (await json('pathways')).pathways;
      } catch (e) {
        fail(body, e);
        return;
      }
    }
    draw();
  };
  load();
  return box;
}

async function showPathway(id, box) {
  busy(box, 'Getting the pathway…');
  let r;
  try {
    r = await json('pathway', { pathway: id });
  } catch (e) {
    fail(box, e);
    return;
  }
  const ref = (x) => (x.startsWith('PMID:') ? el('a', { href: `https://pubmed.ncbi.nlm.nih.gov/${x.slice(5)}/`,
    target: 'ref' }, x) : x.startsWith('SGD_REF:') ? el('a', { href: `https://www.yeastgenome.org/reference/`
    + `${x.slice(8)}`, target: 'ref' }, x) : x);
  const ec = (x) => (x ? el('a', { href: `https://enzyme.expasy.org/EC/${x.replace(/^EC:/, '')}`, target: 'ec' },
    x.replace(/^EC:/, '')) : '');
  const use = el('button', {}, `Analyze these ${r.genes.length} genes`);
  use.onclick = () => {
    $('#genes').value = r.genes.map((g) => g.systematic || g.symbol).join('\n');
    sourceNote = [`The genes of the pathway ${r.name} (YeastPathways).`];
    analyze();
    window.scrollTo({ top: 0, behavior: 'smooth' });
  };
  box.replaceChildren(el('section', { class: 'enrich' },
    el('h3', {}, r.name, el('span', { class: 'count' }, ` · ${r.genes.length} genes`)),
    el('div', { class: 'row' }, r.genes.length ? use : el('span', { class: 'note' }, r.steps.length
      ? 'No gene is known for its enzymes.' : 'SGD\'s pathway table lists no enzymes or genes for it; YeastPathways '
      + 'has its reactions.'), el('a', { href: r.yeastpathways, target: 'yeastpathways', class: 'small' },
      'The pathway on YeastPathways (with its diagram)')),
    r.steps.length ? el('div', { class: 'scroll seq-table' }, el('table', { class: 'grid' },
      el('thead', {}, el('tr', {}, ...['Enzyme', 'EC', 'Genes'].map((h) => el('th', {}, h)))),
      el('tbody', {}, ...r.steps.map((s) => el('tr', {}, el('td', {}, s.enzyme || '–'), el('td', {}, ec(s.ec)),
        el('td', {}, ...s.genes.map((g, i) => [i ? ', ' : '', g.url ? el('a', { href: g.url, target: 'gene' },
          g.symbol) : g.name]).flat())))))) : '',
    r.references.length ? el('p', { class: 'note' }, 'References: ', ...r.references.map((x, i) => [i ? ', ' : '',
      ref(x)]).flat()) : ''));
  box.scrollIntoView({ behavior: 'smooth', block: 'start' });
}

// Variant Viewer, as SGD's: for a list, each gene's DNA and protein similarity to S288C in every strain (a heatmap,
// the strains clustered); for a gene, its variants drawn on the gene, listed and aligned (gene_list.variants)
let variantScore = 'dna';             // the heatmap's score: dna or protein
let variantGeneBox = null;            // under a list's heatmap, where a gene's variants open
const VARIANT_KINDS = { synonymous: ['Synonymous', '#2f9e44'], missense: ['Non-synonymous', '#e8590c'],
  nonsense: ['Nonsense', '#c92a2a'], 'stop lost': ['Stop lost', '#c92a2a'], frameshift: ['Frameshift', '#862e9c'],
  'in-frame': ['In-frame indel', '#9c36b5'], intron: ['Intron', '#748ffc'], upstream: ['Upstream', '#adb5bd'],
  downstream: ['Downstream', '#adb5bd'] };
const variantClass = (v) => (v.region === 'coding' ? v.effect : v.region);

async function runVariants(geneList, box) {
  busy(box, 'Getting the variants…');
  box.scrollIntoView({ behavior: 'smooth', block: 'start' });
  if (geneList.length === 1) {
    showVariantGene(geneList[0], box, null);
    return;
  }
  let r;
  try {
    r = await json('variant-scores', { genes: geneList });
  } catch (e) {
    fail(box, e);
    return;
  }
  const gene = el('div');
  variantGeneBox = gene;
  box.replaceChildren(variantHeatmap(r, (g) => showVariantGene(g, gene, box)), gene);
}

// The heatmap: genes down, strains across (clustered by their scores), each cell's colour the gene's identity to
// S288C in that strain
function variantHeatmap(r, open) {
  const strains = clusterStrains(r);
  const shade = (x) => (x === null || x === undefined ? 'var(--surface)'
    : x >= 1 ? '#f8f9fa' : x >= 0.999 ? '#ffe8cc' : x >= 0.995 ? '#ffc078' : x >= 0.99 ? '#fd7e14'
      : x >= 0.95 ? '#e8590c' : '#a61e4d');
  const body = el('tbody');
  const draw = () => body.replaceChildren(...r.genes.map((g) => el('tr', {},
    el('th', { scope: 'row' }, el('button', { class: 'link small', onclick: () => open(g.gene) }, g.symbol),
      el('span', { class: 'id' }, ` ${g.systematic}`)),
    ...strains.map((s) => {
      const c = g.scores[s];
      const x = c ? c[variantScore] : null;
      return el('td', { class: 'vh-cell', style: `background:${shade(x)}`, title: c ? `${g.symbol} in ${s}: `
        + `${variantScore === 'dna' ? 'DNA' : 'protein'} ${(100 * x).toFixed(2)}% identical to ${r.reference}; `
        + `${c.snps} SNPs, ${c.indels} insertions or deletions` : `${g.symbol}: not in ${s}'s gene models` },
      c ? '' : '–');
    }))));
  draw();
  const pick = el('div', { class: 'row', role: 'radiogroup', 'aria-label': 'Score' }, el('span', { class: 'note' },
    'Colour by'), ...[['dna', 'DNA identity'], ['protein', 'Protein identity']].map(([k, label]) => el('label', {},
    el('input', { type: 'radio', name: 'variant-score', value: k, checked: k === variantScore,
      onchange: () => { variantScore = k; draw(); } }), ` ${label}`)));
  const legend = el('div', { class: 'row align-legend' }, el('span', { class: 'note' }, `Identity to ${r.reference}:`),
    ...[['#f8f9fa', '100%'], ['#ffe8cc', '99.9%+'], ['#ffc078', '99.5%+'], ['#fd7e14', '99%+'], ['#e8590c', '95%+'],
      ['#a61e4d', 'less']].map(([c, t]) => el('span', { class: 'al-key', style: `background:${c};`
      + `color:${c === '#a61e4d' || c === '#e8590c' ? '#fff' : 'inherit'}` }, t)));
  const save = el('button', { class: 'link small' }, 'Download TSV');
  save.onclick = () => saveTsv(`${cfg.key}_strain_similarity.tsv`, ['gene', 'symbol', 'strain', 'DNA identity',
    'protein identity', 'SNPs', 'insertions or deletions'], r.genes.flatMap((g) => strains.map((s) => {
    const c = g.scores[s] || {};
    return [g.systematic, g.symbol, s, c.dna ?? '', c.protein ?? '', c.snps ?? '', c.indels ?? ''];
  })));
  return el('section', { class: 'enrich' },
    el('h3', {}, 'Variant Viewer', el('span', { class: 'count' }, ` ${r.genes.length} genes · ${strains.length} `
      + `strains against ${r.reference}`)),
    el('p', { class: 'note' }, 'Each gene\'s identity to S288C in each strain, of its DNA (from start to stop codon, '
      + 'with introns) or its protein; gaps left out, as on SGD. Strains are ordered by how alike their scores are. '
      + 'Click a gene for its variants.'
      + (r.left_out.length ? ` Not ORFs with strain sequences, left out: ${r.left_out.join(', ')}.` : '')),
    pick, legend, el('div', { class: 'row' }, save),
    el('div', { class: 'scroll vh-wrap' }, el('table', { class: 'grid variant-heatmap' },
      el('thead', {}, el('tr', {}, el('th', {}, 'Gene'), ...strains.map((s) => el('th', { class: 'vh-head' },
        el('span', {}, s))))), body)));
}

// Strains ordered by average-linkage clustering of their scores across the genes (as SGD's heatmap is)
function clusterStrains(r) {
  const vec = (s) => r.genes.map((g) => (g.scores[s] ? g.scores[s].dna : 1));
  let groups = r.strains.map((s) => ({ order: [s], v: vec(s) }));
  const dist = (a, b) => Math.sqrt(a.v.reduce((t, x, i) => t + (x - b.v[i]) ** 2, 0));
  while (groups.length > 1) {
    let best = [0, 1, Infinity];
    for (let i = 0; i < groups.length; i++) {
      for (let j = i + 1; j < groups.length; j++) {
        const d = dist(groups[i], groups[j]);
        if (d < best[2]) best = [i, j, d];
      }
    }
    const [i, j] = best;
    const a = groups[i];
    const b = groups[j];
    const n = a.order.length + b.order.length;
    const merged = { order: [...a.order, ...b.order], v: a.v.map((x, k) => (x * a.order.length
      + b.v[k] * b.order.length) / n) };
    groups = groups.filter((_, k) => k !== i && k !== j).concat([merged]);
  }
  return groups[0] ? groups[0].order : [];
}

async function showVariantGene(gene, box, scrollFrom) {
  busy(box, 'Getting the variants…');
  let r;
  try {
    r = await json('variants', { gene });
  } catch (e) {
    fail(box, e);
    return;
  }
  box.replaceChildren(variantGene(r));
  if (scrollFrom) box.scrollIntoView({ behavior: 'smooth', block: 'start' });
}

function variantGene(r) {
  const genePos = (p) => (p <= r.up ? p - r.up - 1 : p - r.up);          // from the start codon (no 0)
  const chromLoc = `${r.chrom}:${r.start.toLocaleString()}-${r.end.toLocaleString()} (${r.strand})`;
  const strainTable = el('div', { class: 'scroll' }, el('table', { class: 'grid align-summary' },
    el('thead', {}, el('tr', {}, ...['Strain', 'DNA identity', 'Protein identity', 'SNPs', 'Insertions, deletions']
      .map((h) => el('th', {}, h)))),
    el('tbody', {}, ...r.strains.map((s) => el('tr', {}, el('td', {}, s.strain),
      el('td', { class: 'n' }, s.dna_score === null ? '–' : `${(100 * s.dna_score).toFixed(2)}%`),
      el('td', { class: 'n' }, s.protein_score === null ? '–' : `${(100 * s.protein_score).toFixed(2)}%`),
      el('td', { class: 'n' }, s.snps), el('td', { class: 'n' }, s.indels))))));
  // the variants, filterable
  const filter = el('select', { 'aria-label': 'Show' }, ...[['all', 'all variants'], ['gene', 'in the gene'],
    ['coding', 'in the coding DNA'], ['changing', 'changing the protein']].map(([v, t]) => el('option', { value: v },
    t)));
  const keep = (v) => (filter.value === 'all' || (filter.value === 'gene' && ['coding', 'intron'].includes(v.region))
    || (filter.value === 'coding' && v.region === 'coding')
    || (filter.value === 'changing' && v.region === 'coding' && v.effect !== 'synonymous'));
  const tbody = el('tbody');
  const change = (v) => (v.kind === 'SNP' ? `${v.ref}→${v.alt}` : v.kind === 'insertion' ? `+${v.alt}`
    : `−${v.ref}`);
  const fill = () => tbody.replaceChildren(...r.variants.filter(keep).map((v) => el('tr', {},
    el('td', { class: 'n' }, genePos(Math.max(v.pos, 1)).toLocaleString()),
    el('td', { class: 'n' }, v.chrom_pos.toLocaleString()),
    el('td', {}, el('span', { class: 'var-dot', style: `background:${VARIANT_KINDS[variantClass(v)][1]}` }), ' ',
      v.region), el('td', {}, v.kind), el('td', { class: 'site' }, change(v)),
    el('td', {}, v.effect + (v.aa ? ` (${v.aa})` : '')),
    el('td', { class: 'n' }, v.strains.length), el('td', {}, v.strains.join(', ')))));
  filter.onchange = fill;
  fill();
  const save = el('button', { class: 'link small' }, 'Download the variants (TSV)');
  save.onclick = () => saveTsv(`${cfg.key}_${r.systematic}_variants.tsv`, ['position from start codon',
    'chromosome position', 'region', 'kind', 'reference', 'variant', 'effect', 'amino acid', 'strains', 'strain names'],
  r.variants.map((v) => [genePos(Math.max(v.pos, 1)), v.chrom_pos, v.region, v.kind, v.ref, v.alt, v.effect,
    v.aa || '', v.strains.length, v.strains.join(' ')]));
  const onlyVar = el('input', { type: 'checkbox', checked: true });
  const alignBox = el('div', { class: 'scroll' });
  const drawAlign = () => alignBox.replaceChildren(variantAlignment(r, onlyVar.checked));
  onlyVar.onchange = drawAlign;
  drawAlign();
  const fasta = [[r.reference, r.locus], ...r.aligned].map(([s, seq]) => fastaEntry(`${r.systematic}_${s}`, seq))
    .join('');
  const missing = r.missing.length ? el('p', { class: 'warn' }, `Not in these strains' gene models: `
    + r.missing.join(', ')) : '';
  return el('section', { class: 'enrich' },
    el('h3', {}, 'Variants', el('span', { class: 'count' }, ` ${r.systematic} `,
      el('a', { href: r.url, target: 'gene' }, r.symbol), ` · ${chromLoc} · ${r.strains.length} strains against `
      + r.reference)),
    el('p', { class: 'note' }, 'The locus: the gene from start to stop codon with its introns '
      + `(${r.body.toLocaleString()} bp), with ${r.up.toLocaleString()} bp upstream and `
      + `${r.down.toLocaleString()} bp downstream (to the neighbouring genes, at most 1 kb). Each strain's locus `
      + `is found in its own genome and aligned to ${r.reference}'s; positions count from the start codon `
      + '(upstream negative).'),
    missing, variantDiagram(r), strainTable,
    el('div', { class: 'row' }, el('label', {}, 'Show ', filter), save,
      el('a', { class: 'small', href: `./?tool=strain-alignment&genes=${encodeURIComponent(r.systematic)}`,
        target: '_blank' }, 'The protein aligned (Strain Alignment)')),
    el('div', { class: 'scroll seq-table' }, el('table', { class: 'grid' },
      el('thead', {}, el('tr', {}, ...['Position', 'Chromosome', 'Region', 'Kind', 'Change', 'Effect', 'Strains',
        'Which'].map((h) => el('th', {}, h)))), tbody)),
    el('h3', {}, 'The loci aligned'),
    el('div', { class: 'row' }, el('label', {}, onlyVar, ' Only the stretches with variants'),
      el('button', { class: 'link small', onclick: () => saveBlob(new Blob([fasta], { type: 'text/plain' }),
        `${cfg.key}_${r.systematic}_loci_aligned.fasta`) }, 'Download the alignment (FASTA)')),
    el('p', { class: 'note' }, 'Positions count from the A of the start codon (+1); upstream is negative, with '
      + 'no 0. Above each block: = coding, - intron, blank flank. Bases unlike '
      + `${r.reference}'s are red; . a stretch the strain's sequence does not reach. In the rows, - is a gap: red `
      + `in a strain's row, bases ${r.reference} has and the strain lacks; in ${r.reference}'s row, bases a strain `
      + 'has (red in its row) and it lacks.'), alignBox);
}

// The gene drawn: its locus, coding pieces as boxes, introns as lines, its protein domains under it, and each
// variant a tick above, as tall as the share of strains that have it
function variantDiagram(r) {
  const W = 1000;
  const L = r.locus.length;
  const left = 10;
  const x = (p) => left + ((p - 1) / Math.max(1, L - 1)) * (W - 2 * left);
  const parts = [];
  const axis = 70;
  parts.push(sv('line', { x1: x(1), x2: x(L), y1: axis, y2: axis, class: 'tree-line' }));
  parts.push(sv('line', { x1: x(r.up + 1), x2: x(r.up + r.body), y1: axis, y2: axis, stroke: '#1c7ed6',
    'stroke-width': 3 }));
  for (const [a, b] of r.exons) {
    parts.push(sv('rect', { x: x(a), y: axis - 8, width: Math.max(1, x(b) - x(a)), height: 16, fill: '#1c7ed6',
      rx: 2 }, sv('title', {}, `coding ${a - r.up}..${b - r.up}`)));
  }
  // a protein position's place on the locus
  const cdsLen = r.exons.reduce((t, [a, b]) => t + b - a + 1, 0);
  const atCds = (i) => {
    let n = 0;
    for (const [a, b] of r.exons) {
      if (i < n + b - a + 1) return a + i - n;
      n += b - a + 1;
    }
    return r.exons.length ? r.exons[r.exons.length - 1][1] : 1;
  };
  const rows = [];
  for (const d of r.domains) {
    const a = atCds(Math.min(cdsLen - 1, (d.start - 1) * 3));
    const b = atCds(Math.min(cdsLen - 1, d.end * 3 - 1));
    // the name inside its box if it fits, else just after it
    const textW = 5.2 * d.name.length;
    const inside = x(b) - x(a) > textW + 8;
    const end = inside ? x(b) : x(b) + 4 + textW;
    let row = rows.findIndex((last) => last < x(a) - 4);
    if (row < 0) {
      row = rows.length;
      rows.push(0);
    }
    rows[row] = end;
    const y = axis + 18 + row * 18;
    parts.push(sv('g', {}, sv('title', {}, `${d.id} ${d.name} (amino acids ${d.start}-${d.end})`),
      sv('rect', { x: x(a), y, width: Math.max(2, x(b) - x(a)), height: 12, rx: 6, fill: '#e3d7ff',
        stroke: '#7048e8' }),
      sv('text', { x: inside ? x(a) + 4 : x(b) + 4, y: y + 10, 'font-size': 9, fill: 'var(--text)' }, d.name)));
  }
  const n = Math.max(1, r.strains.length);
  for (const v of r.variants) {
    const k = VARIANT_KINDS[variantClass(v)];
    const h = 8 + 40 * (v.strains.length / n);
    parts.push(sv('line', { x1: x(Math.max(v.pos, 1)), x2: x(Math.max(v.pos, 1)), y1: axis - 10, y2: axis - 10 - h,
      stroke: k[1], 'stroke-width': 2 }, sv('title', {}, `${v.kind} ${v.kind === 'SNP' ? `${v.ref}→${v.alt}` : ''} `
      + `at ${(Math.max(v.pos, 1) <= r.up ? Math.max(v.pos, 1) - r.up - 1 : Math.max(v.pos, 1) - r.up)} (${v.region}`
      + `${v.effect ? ', ' + v.effect : ''}${v.aa ? ' ' + v.aa : ''}): ${v.strains.join(', ')}`)));
  }
  const height = axis + 24 + rows.length * 18;
  const used = [...new Set(r.variants.map(variantClass))];
  return el('div', {}, el('div', { class: 'scroll' }, sv('svg', { width: W, height, viewBox: `0 0 ${W} ${height}`,
    class: 'variant-diagram', role: 'img', 'aria-label': `${r.symbol} with its variants` }, ...parts)),
  el('div', { class: 'row align-legend' }, el('span', { class: 'note' }, 'Variants:'),
    ...used.map((c) => el('span', { class: 'note' }, el('span', { class: 'var-dot',
      style: `background:${VARIANT_KINDS[c][1]}` }), ` ${VARIANT_KINDS[c][0]}`)),
    el('span', { class: 'note' }, '· tick height: how many strains · boxes: coding DNA · purple: protein domains')));
}

// The loci aligned, 60 columns a block, with a line marking coding (=) and intron (-) columns
function variantAlignment(r, onlyVariants) {
  const rows = [[r.reference, r.locus.split('')], ...r.aligned.map(([s, a]) => [s, null, a])];
  const cols = r.columns;
  const refRow = [];
  for (const p of cols) refRow.push(p ? r.locus[p - 1] : '-');
  const feature = cols.map((p, i) => {
    let q = p;
    for (let j = i; !q && j > 0; j--) q = cols[j - 1];
    if (!q || q <= r.up || q > r.up + r.body) return ' ';
    return r.exons.some(([a, b]) => q >= a && q <= b) ? '=' : '-';
  }).join('');
  const w = Math.max(...rows.map((x) => x[0].length));
  const esc = (s) => s.replace(/[&<>]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;' }[c]));
  let html = '';
  for (let b = 0; b < cols.length; b += 60) {
    const e = Math.min(cols.length, b + 60);
    const differs = r.aligned.some(([, a]) => a.slice(b, e) !== refRow.slice(b, e).join(''));
    if (onlyVariants && !differs) continue;
    const firstPos = cols.slice(b, e).find((p) => p) || 0;
    const lastPos = [...cols.slice(b, e)].reverse().find((p) => p) || 0;
    const gp = (p) => (p <= r.up ? p - r.up - 1 : p - r.up);
    html += `${''.padEnd(w)}        ${feature.slice(b, e)}\n`;
    html += `${esc(r.reference).padEnd(w)} ${String(gp(firstPos)).padStart(6)} ${refRow.slice(b, e).join('')} `
      + `${gp(lastPos)}\n`;
    for (const [s, a] of r.aligned) {
      let line = '';
      for (let j = b; j < e; j++) {
        const c = a[j];
        line += c !== refRow[j] && c !== '.' ? `<span class="al-diff">${c}</span>` : c;
      }
      html += `${esc(s).padEnd(w)}        ${line}\n`;
    }
    html += '\n';
  }
  const pre = el('pre', { class: 'fasta strain-alignment' });
  pre.innerHTML = html || 'No variants.';
  return pre;
}

// Strain Alignment, as SGD's: a gene's protein or coding DNA aligned across the strains, each column coloured by how
// identical it is (SGD's colours), residues that differ from the reference marked, and a tree of the strains
let alignView = 'protein';            // protein or dna (SGD's type=)
const ALIGN_LEVELS = { i: '100% identical', h: '90–99%', m: '75–89%', l: 'under 75%' };
const ALIGN_BLOCK = 60;               // columns a block

async function runAlignment(gene, box) {
  busy(box, 'Aligning the strains…');
  box.scrollIntoView({ behavior: 'smooth', block: 'start' });
  let r;
  try {
    r = await json('strain-alignment', { gene });
  } catch (e) {
    fail(box, e);
    return;
  }
  const view = el('div');
  const draw = () => view.replaceChildren(alignmentView(r, alignView));
  const kinds = el('div', { class: 'row', role: 'radiogroup', 'aria-label': 'Alignment of' },
    ...[['protein', 'Protein'], ['dna', 'Coding DNA']].map(([k, label]) => el('label', {}, el('input',
      { type: 'radio', name: 'align-kind', value: k, checked: k === alignView,
        onchange: () => { alignView = k; draw(); } }), ` ${label}`)));
  draw();
  box.replaceChildren(el('section', { class: 'enrich' },
    el('h3', {}, 'Strain alignment', el('span', { class: 'count' }, ` ${r.systematic} `,
      el('a', { href: r.url, target: 'gene' }, r.symbol), ` · ${r.protein.rows.length} strains`)), kinds, view));
}

function alignmentView(r, kind) {
  const a = r[kind];
  const rows = a.rows;
  const unit = kind === 'dna' ? 'bp' : 'aa';
  const ref = rows[0].aligned;
  const plain = (s) => s.replace(/-/g, '');
  const name = (row) => `${r.systematic}_${row.strain}`;
  const fasta = (gaps) => rows.map((x) => fastaEntry(name(x), gaps ? x.aligned : plain(x.aligned))).join('');
  const label = kind === 'dna' ? 'coding DNA' : 'protein';
  const file = `${cfg.key}_${r.systematic}_${kind}`;
  const save = (text, ext, what) => el('button', { class: 'link small', onclick: () => saveBlob(new Blob([text],
    { type: 'text/plain' }), `${file}${ext}`) }, what);
  const summary = el('div', { class: 'scroll' }, el('table', { class: 'grid align-summary' },
    el('thead', {}, el('tr', {}, ...['Strain', 'Length', `Identical to ${rows[0].strain}`, 'Differences']
      .map((h) => el('th', {}, h)))),
    el('tbody', {}, ...rows.map((x, i) => el('tr', {}, el('td', {}, x.strain),
      el('td', { class: 'n' }, `${plain(x.aligned).length.toLocaleString()} ${unit}`),
      el('td', { class: 'n' }, i ? `${x.identity}%` : '—'),
      el('td', { class: 'n' }, i ? x.differences.toLocaleString() : '—'))))));
  // the alignment, a block of columns at a time; runs of one colour and kind are one span
  const w = Math.max(...rows.map((x) => x.strain.length));
  const nw = String(Math.max(...rows.map((x) => plain(x.aligned).length))).length;
  const done = rows.map(() => 0);
  const esc = (s) => s.replace(/[&<>]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;' }[c]));
  let html = '';
  for (let b = 0; b < a.levels.length; b += ALIGN_BLOCK) {
    const e = Math.min(a.levels.length, b + ALIGN_BLOCK);
    rows.forEach((x, i) => {
      const part = x.aligned.slice(b, e);
      const n = plain(part).length;
      const start = done[i] + 1;
      done[i] += n;
      let line = '';
      let run = '';
      let cls = null;
      for (let j = b; j < e; j++) {
        const c = x.aligned[j];
        const k = `al-${a.levels[j]}${i && c !== '-' && c !== ref[j] ? ' al-diff' : ''}`;
        if (k !== cls) {
          if (run) line += `<span class="${cls}">${run}</span>`;
          run = '';
          cls = k;
        }
        run += c;
      }
      if (run) line += `<span class="${cls}">${run}</span>`;
      html += `${esc(x.strain).padEnd(w)} ${String(n ? start : '').padStart(nw)} ${line} ${n ? done[i] : ''}\n`;
    });
    html += '\n';
  }
  const pre = el('pre', { class: 'fasta strain-alignment' });
  pre.innerHTML = html;
  const legend = el('div', { class: 'row align-legend' }, el('span', { class: 'note' }, 'Columns:'),
    ...Object.entries(ALIGN_LEVELS).map(([k, t]) => el('span', { class: `al-${k} al-key` }, t)),
    el('span', { class: 'note' }, el('span', { class: 'al-diff' }, 'X'), ` differs from ${rows[0].strain}`));
  const missing = r.missing.length ? el('p', { class: 'warn' }, `Not in these strains' gene models: `
    + r.missing.join(', ')) : '';
  return el('div', {},
    el('p', { class: 'note' }, `Proteins aligned with Clustal Omega ${r.clustalo || ''}, as SGD aligns them; `
      + 'the coding DNA is laid onto the protein alignment codon by codon, so its gaps fall between codons (SGD '
      + 'aligned the DNA on its own). A column\'s colour is the share of its residues that are the most common '
      + 'one, gaps left out, as on SGD.'),
    missing,
    el('div', { class: 'row' }, save(fasta(true), '_aligned.fasta', `Download the ${label} alignment (FASTA)`),
      save(fasta(false), '.fasta', `Download the ${label} sequences (FASTA)`),
      save(r.newick + '\n', '.dnd', 'Download the tree (Newick)')),
    el('div', { class: 'align-top' }, treeSvg(r.tree), summary),
    legend, el('div', { class: 'scroll' }, pre));
}

// A tree of the strains (Clustal Omega's guide tree), drawn as a phylogram: branch lengths along x
function treeSvg(tree) {
  const ROW = 18;
  const LABEL = 110;
  const W = 380;
  const leaves = [];
  const place = (n, x) => {
    n.x = x;
    if (!n.children.length) {
      n.y = leaves.length * ROW + 12;
      leaves.push(n);
    } else {
      n.children.forEach((c) => place(c, x + Math.max(0, c.length)));
      n.y = (n.children[0].y + n.children[n.children.length - 1].y) / 2;
    }
  };
  place(tree, 0);
  const far = Math.max(...leaves.map((n) => n.x)) || 1;
  const sx = (x) => 8 + (x / far) * (W - LABEL - 16);
  const parts = [];
  const draw = (n) => {
    if (!n.children.length) {
      parts.push(sv('text', { x: sx(n.x) + 4, y: n.y + 4, 'font-size': 11 }, n.name));
      return;
    }
    const ys = n.children.map((c) => c.y);
    parts.push(sv('line', { x1: sx(n.x), x2: sx(n.x), y1: Math.min(...ys), y2: Math.max(...ys), class: 'tree-line' }));
    for (const c of n.children) {
      parts.push(sv('line', { x1: sx(n.x), x2: sx(c.x), y1: c.y, y2: c.y, class: 'tree-line' }));
      draw(c);
    }
  };
  draw(tree);
  // a scale bar (Clustal Omega's guide tree distances), unless the strains are all but identical
  const h = leaves.length * ROW + 30;
  const deepest = Math.max(...leaves.map((n) => n.x));
  if (deepest > 0.0005) {
    const step = niceStep(far / 4);
    parts.push(sv('line', { x1: 8, x2: sx(step), y1: h - 10, y2: h - 10, class: 'tree-line' }),
      sv('text', { x: sx(step) + 4, y: h - 6, 'font-size': 10 }, `${step} (distance)`));
  } else {
    parts.push(sv('text', { x: 8, y: h - 6, 'font-size': 10 }, 'The strains are all but identical'));
  }
  return el('figure', { class: 'strain-tree-box' }, sv('svg', { width: W, height: h, viewBox: `0 0 ${W} ${h}`,
    class: 'strain-tree', role: 'img', 'aria-label': 'Guide tree of the strains' }, ...parts),
  el('figcaption', { class: 'note' }, 'Clustal Omega\'s guide tree of the strains'));
}

// Pattern Matching, as SGD's PatMatch (gene_list.patmatch): a short DNA or peptide pattern in a whole dataset (every
// ORF's DNA or protein, the DNA between features, the genome; S288C or another strain), with up to 3 mismatches.
// The Sequences tab has it, limited to the list's genes if wanted, and so does ?tool=patmatch, which takes SGD's
// link parameters (pattern, seqtype, dataset, genome, strand, mismatch, max_hits)
const PM_HITS = [25, 50, 100, 200, 500, 1000, 2000, 5000, 0];
const PM_STRANDS = [['both', 'Both strands'], ['dataset', 'Strand in dataset'],
  ['reverse', 'Reverse complement of strand in dataset']];
const PM_GENE_SETS = new Set(['orf_dna', 'orf_genomic', 'orf_genomic_1000', 'orf_pep', 'cds', 'pep']);
const PM_CONTEXT = 15;                // residues on each side of a hit (gene_list.patmatch.CONTEXT)
const PM_ROWS = 500;                  // hits the table shows (the TSV has all)
const pmSyncs = [];                   // the forms' updates for a new list (its genes for "only my list")
const PM_QUICK = [['ELVIS', 'protein'], ['GLFGO', 'protein'], ['TATAWAWR', 'dna'], ['(YDXXX){2,}', 'protein'],
  ['<MNTD', 'protein']];
// SGD's PatMatch syntax and examples (its help page): search type, characters, meaning, examples ([pattern, kind])
const PM_SYNTAX = [
  ['Peptide', 'IFVLWMAGCYPTSHEDQNKR', 'Exact match', [['ELVIS', 'protein']]],
  ['Peptide', 'J', 'Any hydrophobic residue (IFVLWMAGCY)', [['AAAAAAJJ', 'protein']]],
  ['Peptide', 'O', 'Any hydrophilic residue (TSHEDQNKR)', [['GLFGO', 'protein']]],
  ['Peptide', 'B', 'D or N', [['FLGB', 'protein']]],
  ['Peptide', 'Z', 'E or Q', [['GLFGZ', 'protein']]],
  ['Peptide', 'X or .', 'Any amino acid', [['DTXXDN..RQS', 'protein']]],
  ['Nucleotide', 'ACTGU', 'Exact match (U is T)', [['ACGGCGTA', 'dna']]],
  ['Nucleotide', 'R', 'Any purine base (AG)', [['AATTTGGRGGR', 'dna']]],
  ['Nucleotide', 'Y', 'Any pyrimidine base (CT)', [['CCCATAYYGGYY', 'dna']]],
  ['Nucleotide', 'S', 'G or C', [['YGSTWCAMWTGTY', 'dna']]],
  ['Nucleotide', 'W', 'A or T', [['YGGTWCAMWTGTY', 'dna']]],
  ['Nucleotide', 'M', 'A or C', [['YGGTWCAMWTGTY', 'dna']]],
  ['Nucleotide', 'K', 'G or T', [['YGGTWCAMWTKTY', 'dna']]],
  ['Nucleotide', 'V', 'A or C or G', [['CGV...WH.{3,5}HW...CCG', 'dna']]],
  ['Nucleotide', 'H', 'A or C or T', [['CGH...WH.{3,5}HW...CCG', 'dna']]],
  ['Nucleotide', 'D', 'A or G or T', [['CGD...WH.{3,5}HW...CCG', 'dna']]],
  ['Nucleotide', 'B', 'C or G or T', [['CGB...WH.{3,5}HW...CCG', 'dna']]],
  ['Nucleotide', 'N or X or .', 'Any base', [['ATGCNNNNNATCG', 'dna']]],
  ['All', '[ ]', 'A subset of elements', [['[WFY]XXXDN[RK][ST]', 'protein']]],
  ['All', '[^ ]', 'An excluded subset of elements', [['NDBB...[VILM]Z[DE]...[^PG]', 'protein']]],
  ['All', '( )', 'A sub-pattern', [['(YDXXX){2,}', 'protein']]],
  ['All', '{m,n}', '{m} exactly m times, {m,} at least m times, {,m} 0 to m times, {m,n} between m and n times',
    [['L{3,5}X{5}DGO', 'protein']]],
  ['All', '<', "The pattern at the N terminus or 5' end", [['<MNTD', 'protein'], ['<ATGX{6,10}RTTRTT', 'dna']]],
  ['All', '>', "The pattern at the C terminus or 3' end", [['sjgo>', 'protein'], ['yattrtga>', 'dna']]]];

function patmatchForm(preset, inTab) {
  const pm = cfg.patmatch;
  const strains = (cfg.strains || []).length ? cfg.strains : [null];
  const pattern = el('input', { type: 'text', class: 'pm-pattern', 'aria-label': 'Pattern', value: preset.pattern
    || '', placeholder: 'e.g. ELVIS or TATAWAWR' });
  const kind = el('select', { 'aria-label': 'Pattern type' }, el('option', { value: 'protein' }, 'Protein'),
    el('option', { value: 'dna' }, 'DNA'));
  kind.value = preset.kind || 'protein';
  const strain = el('select', { 'aria-label': 'Strain' }, ...strains.map((s) => el('option', { value: s || '' },
    !s ? 'Reference' : s === REFERENCE() ? `${s} (reference)` : s)));
  strain.value = preset.strain || strains[0] || '';
  const dataset = el('select', { 'aria-label': 'Dataset', class: 'pm-dataset' });
  const strand = el('select', { 'aria-label': 'Strand' }, ...PM_STRANDS.map(([v, label]) => el('option',
    { value: v }, label)));
  strand.value = preset.strand || 'both';
  const mismatches = el('select', { 'aria-label': 'Mismatches' }, ...[0, 1, 2, 3].map((n) => el('option',
    { value: n }, n)));
  mismatches.value = preset.mismatches || 0;
  const types = ['insertions', 'deletions', 'substitutions'].map((t) => el('input', { type: 'checkbox',
    checked: preset[t] !== false, 'aria-label': t, value: t }));
  const maxHits = el('select', { 'aria-label': 'Maximum hits' }, ...PM_HITS.map((n) => el('option', { value: n },
    n ? n.toLocaleString() : 'no limit')));
  maxHits.value = preset.max_hits !== undefined ? preset.max_hits : 500;
  const only = el('input', { type: 'checkbox', checked: !!inTab });
  only.onchange = () => { only.dataset.touched = '1'; };
  let listSize = 0;
  let searched = false;
  const onlyLabel = el('label', {}, only, el('span'));
  const dnaOnly = el('span', { class: 'row-part' }, el('label', {}, 'Strand ', strand));
  const out = el('div', { class: 'pm-results' });
  const sync = () => {
    const sets = (!strain.value || strain.value === REFERENCE() ? pm.reference : pm.strain || [])
      .filter((d) => d.kind === kind.value);
    const was = dataset.value || preset.dataset;
    dataset.replaceChildren(...sets.map((d) => el('option', { value: d.key }, d.label)));
    if (sets.some((d) => d.key === was)) dataset.value = was;
    dnaOnly.hidden = kind.value !== 'dna';
    const n = geneIds().length;
    only.disabled = !n || !PM_GENE_SETS.has(dataset.value);
    const newList = n !== listSize;
    if (!inTab && n && newList && !only.dataset.touched) only.checked = true;
    listSize = n;
    // the results shown were for the old list: search again
    if (newList && searched && only.checked && !only.disabled) setTimeout(() => go.click(), 0);
    onlyLabel.lastChild.textContent = n ? ` Only the ${n.toLocaleString()} genes of my list`
      : ' Only the genes of my list (analyze a list first)';
  };
  kind.onchange = sync;
  strain.onchange = sync;
  dataset.onchange = sync;
  const go = el('button', {}, 'Search');
  go.onclick = () => {
    sync();
    if (!pattern.value.trim()) {
      fail(out, new Error('Enter a pattern first.'));
      return;
    }
    const body = { pattern: pattern.value, kind: kind.value, dataset: dataset.value, strand: strand.value,
      mismatches: +mismatches.value, max_hits: +maxHits.value };
    for (const t of types) body[t.value] = t.checked;
    if (strain.value) body.strain = strain.value;
    if (only.checked && !only.disabled && !sequenceSite()) body.genes = geneIds();
    searched = true;
    syntax.open = false;
    runPatmatch(body, out);
  };
  pattern.onkeydown = (e) => { if (e.key === 'Enter') go.click(); };
  sync();
  pmSyncs.push(sync);
  const example = (pat, k) => el('button', { class: 'link small site', title: `Search ${k === 'dna' ? 'ORF '
    + 'coding DNA' : 'ORF proteins'} for ${pat}`, onclick: () => {
    pattern.value = pat;
    kind.value = k;
    strain.value = strains[0] || '';
    sync();
    dataset.value = k === 'dna' ? 'orf_dna' : 'orf_pep';      // SGD's default datasets
    sync();
    go.click();
  } }, pat);
  const syntax = el('details', { class: 'pm-syntax' },
    el('summary', {}, 'Pattern syntax and examples (SGD\'s PatMatch; click an example to run it)'),
    el('div', { class: 'scroll' }, el('table', { class: 'grid' },
      el('thead', {}, el('tr', {}, ...['Search type', 'Characters', 'Meaning', 'Examples'].map((h) => el('th', {},
        h)))),
      el('tbody', {}, ...PM_SYNTAX.map(([t, c, m, xs], i) => el('tr', {},
        el('td', {}, i && PM_SYNTAX[i - 1][0] === t ? '' : t), el('td', { class: 'site' }, c), el('td', {}, m),
        el('td', {}, ...xs.map(([x, k], j) => [j ? ' ' : '', example(x, k),
          xs.length > 1 ? ` (${k === 'dna' ? 'DNA' : 'protein'})` : '']).flat())))))),
    el('p', { class: 'note' }, 'Matching ignores case. Hits do not overlap. Mismatches (insertions, deletions or '
      + 'substitutions, up to 3) need a pattern of plain residues, and 3 of them a pattern of at least 7, as on '
      + 'SGD. For longer sequences without ambiguity, BLAST is the better tool.'));
  // a few of SGD's examples, one click each; the rest are in the syntax table
  const quick = el('div', { class: 'row pm-quick' }, el('span', { class: 'note' }, 'Try:'),
    ...PM_QUICK.map(([x, k], i) => [i ? el('span', { class: 'note' }, '·') : '', example(x, k)]).flat());
  const form = el('div', { class: 'pm-form' },
    el('div', { class: 'row' }, pattern, el('label', {}, 'Type ', kind), go), quick,
    el('div', { class: 'row' }, ...(strains.length > 1 ? [el('label', {}, 'Strain ', strain)] : []),
      el('label', {}, 'Dataset ', dataset)),
    el('div', { class: 'row' }, dnaOnly, el('label', {}, 'Mismatches ', mismatches),
      ...types.map((t) => el('label', {}, t, ` ${t.value[0].toUpperCase()}${t.value.slice(1)}`)),
      el('label', {}, 'Show at most ', maxHits, ' hits')),
    sequenceSite() ? '' : el('div', { class: 'row' }, onlyLabel), syntax, out);
  if (preset.pattern && preset.run) setTimeout(() => go.click(), 0);
  if (preset.view) {
    const v = preset.view;
    const hit = { name: v.name, start: v.beg, end: v.end };
    setTimeout(() => showPmSequence({ dataset: preset.dataset || 'orf_pep', strain: preset.strain || REFERENCE()
      || 'S288C', name: v.name }, v.beg ? [hit] : [], hit, out), 0);
  }
  return form;
}

async function runPatmatch(body, out) {
  busy(out, 'Searching…');
  let r;
  try {
    r = await json('patmatch', body);
  } catch (e) {
    fail(out, e);
    return;
  }
  out.replaceChildren(patmatchResults(r));
}

function patmatchResults(r) {
  const other = r.strain && r.strain !== REFERENCE();
  const dna = r.kind === 'dna';
  const hits = r.hits;
  const named = new Set(hits.map((h) => h.name)).size;
  const fuzzy = r.mismatches ? `, up to ${r.mismatches} mismatch${r.mismatches > 1 ? 'es' : ''}` : '';
  const stop = r.stopped === 'hits' ? ` It stopped at ${r.max_hits.toLocaleString()} hits; raise the maximum for more.`
    : r.stopped === 'time' ? ' It stopped after 20 seconds with what it had found; narrow the search (fewer '
      + 'mismatches, a longer pattern or a smaller dataset) for all of it.' : '';
  const strandText = { '+': '+', '-': '−' };
  const where = (h) => {
    if (!h.chrom_start) return h.chrom || '';
    const loc = `${h.chrom}:${h.chrom_start.toLocaleString()}-${h.chrom_end.toLocaleString()}`;
    return other ? loc : jbrowseLink(h.chrom, h.chrom_start, h.chrom_end, loc);
  };
  const seqCell = (h) => (h.gene ? [h.url ? el('a', { href: h.url, target: 'gene' }, h.symbol) : h.symbol,
    el('span', { class: 'id' }, ` ${h.systematic || ''}`)]
    : [h.name, h.between ? el('span', { class: 'id' }, ` between ${h.between.filter(Boolean).join(' and ')}`) : '']);
  const heads = ['Sequence', ...(dna ? ['Strand'] : []), 'Start', 'End', 'Match',
    ...(r.mismatches ? ['Mismatches'] : []), 'Context', 'Whole sequence',
    ...(dna && hits.some((h) => h.chrom_start) ? ['Chromosome'] : [])];
  const rows = hits.slice(0, PM_ROWS).map((h) => el('tr', {}, el('td', {}, ...seqCell(h)),
    ...(dna ? [el('td', {}, strandText[h.strand])] : []), el('td', { class: 'n' }, h.start.toLocaleString()),
    el('td', { class: 'n' }, h.end.toLocaleString()), el('td', { class: 'site' }, h.match),
    ...(r.mismatches ? [el('td', { class: 'n' }, h.mismatches)] : []),
    el('td', { class: 'site pm-context' }, h.start > PM_CONTEXT + 1 ? '…' : '', h.before, el('mark', {}, h.match),
      h.after, h.after.length === PM_CONTEXT ? '…' : ''),
    el('td', {}, el('button', { class: 'link small', onclick: () => showPmSequence({ dataset: r.dataset,
      strain: r.strain, name: h.name }, hits.filter((x) => x.name === h.name), h, seqBox) }, 'Sequence')),
    ...(heads.includes('Chromosome') ? [el('td', {}, where(h))] : [])));
  const save = el('button', {}, 'Download TSV');
  const name = `${cfg.key}_patmatch_${r.dataset}${other ? '_' + r.strain : ''}.tsv`;
  save.onclick = () => saveTsv(name, ['sequence', 'gene', 'symbol', 'between', 'strand', 'start', 'end', 'match',
    'mismatches', 'before', 'after', 'chromosome', 'chromosome start', 'chromosome end', 'chromosome strand'],
  hits.map((h) => [h.systematic || h.name, h.gene || '', h.symbol || '', (h.between || []).filter(Boolean)
    .join(' - '), h.strand, h.start, h.end, h.match, h.mismatches, h.before, h.after, h.chrom || '',
  h.chrom_start || '',
  h.chrom_end || '', h.chrom_strand || '']));
  const seqBox = el('div', { class: 'pm-sequence' });
  const geneHits = [...new Set(hits.filter((h) => h.gene).map((h) => h.gene))];
  const open = geneHits.length ? el('button', { class: 'link small', onclick: () => openGenes(geneHits) },
    `Analyze the ${geneHits.length.toLocaleString()} genes with hits`) : '';
  return el('section', { class: 'enrich' },
    el('h3', {}, 'Pattern matches', el('span', { class: 'count' }, ` ${r.pattern} · ${r.label}`
      + `${other ? ' · ' + r.strain : ''}${fuzzy}`)),
    el('p', { class: 'note' }, `${hits.length.toLocaleString()} hit${hits.length === 1 ? '' : 's'} in `
      + `${named.toLocaleString()} of the ${r.searched.toLocaleString()} sequences searched `
      + `(${r.bases.toLocaleString()} ${dna ? 'bases' : 'residues'}${dna ? ', ' + PM_STRANDS.find((s) => s[0]
        === r.strand)[1].toLowerCase() : ''}).${stop}` + (dna ? ' Start and end are on the sequence as the '
        + 'dataset has it; the match is shown as the dataset has it too, so a hit on the − strand reads as the '
        + 'pattern\'s reverse complement.' : '')),
    el('div', { class: 'row' }, save, open),
    hits.length ? el('div', { class: 'scroll seq-table' }, el('table', { class: 'grid' },
      el('thead', {}, el('tr', {}, ...heads.map((h) => el('th', {}, h)))), el('tbody', {}, ...rows))) : '',
    hits.length > PM_ROWS ? el('p', { class: 'note' }, `The first ${PM_ROWS} are shown; Download TSV has all `
      + `${hits.length.toLocaleString()}.`) : '', seqBox);
}

// One sequence of a dataset, whole, with its hits highlighted (SGD's PatMatch Sequence page): 60 a line in blocks
// of 10, numbered; the hit clicked is scrolled to
async function showPmSequence(req, hits, chosen, box) {
  busy(box, 'Getting the sequence…');
  let s;
  try {
    s = await json('patmatch/sequence', req);
  } catch (e) {
    fail(box, e);
    return;
  }
  const marked = new Uint8Array(s.seq.length);
  for (const h of hits) marked.fill(h === chosen ? 2 : 1, h.start - 1, h.end);
  const w = String(s.seq.length).length;
  const pre = el('pre', { class: 'fasta pm-seq' });
  let first = null;
  for (let i = 0; i < s.seq.length; i += 60) {
    pre.append(String(i + 1).padStart(w), ' ');
    let run = '';
    let kind = -1;
    const flush = () => {
      if (!run) return;
      if (kind) {
        const m = el('mark', { class: kind === 2 ? 'chosen' : '' }, run);
        if (kind === 2 && !first) first = m;
        pre.append(m);
      } else {
        pre.append(run);
      }
      run = '';
    };
    for (let j = i; j < Math.min(i + 60, s.seq.length); j++) {
      if (j > i && (j - i) % 10 === 0) {
        // the block's space belongs to a highlight that runs across it
        if (kind && marked[j] === kind) run += ' ';
        else { flush(); pre.append(' '); }
      }
      if (marked[j] !== kind) {
        flush();
        kind = marked[j];
      }
      run += s.seq[j];
    }
    flush();
    pre.append('\n');
  }
  const other = s.strain && s.strain !== REFERENCE();
  const title = s.symbol ? `${s.systematic || ''} ${s.symbol}`.trim() : s.name;
  const save = el('button', { class: 'link small' }, 'Download FASTA');
  save.onclick = () => saveFasta(fastaEntry(`${s.systematic || s.name} ${s.symbol || ''} ${s.label}`
    + `${other ? ' ' + s.strain : ''}`.replace(/ +/g, ' '), s.seq), `${cfg.key}_${(s.systematic || s.name)
    .replace(/[^\w.-]+/g, '_')}.fasta`);
  box.replaceChildren(el('section', { class: 'enrich' },
    el('h3', {}, s.url ? el('a', { href: s.url, target: 'gene' }, title) : title, el('span', { class: 'count' },
      ` · ${s.label}${other ? ' · ' + s.strain : ''} · ${s.seq.length.toLocaleString()} `
      + `${s.kind === 'dna' ? 'bp' : 'aa'}`)),
    el('div', { class: 'row' }, el('span', { class: 'note' }, `${hits.length} hit${hits.length === 1 ? '' : 's'} `
      + 'highlighted, the one you chose darker'
      + (s.kind === 'dna' ? '; on the − strand a hit reads as the pattern\'s reverse complement.' : '.')),
    save), pre));
  (first || box).scrollIntoView({ behavior: 'smooth', block: 'center' });
}

// Opens the full Gene List Explorer in a new tab with these genes (the landing page's handoff)
function openGenes(ids) {
  try {
    sessionStorage.setItem('gene-list-handoff', JSON.stringify({ mod: cfg.key, text: ids.join('\n') }));
  } catch (e) { /* storage off */ }
  if (!window.open('./', '_blank')) location.href = './';
}

// SGD's PatMatch link parameters, as the form's: seqtype pep/nuc, dataset (SGD's file names), genome (a strain's
// assembly), strand, mismatch, max_hits and the mismatch types
function patmatchPreset(params) {
  const p = (k) => params.get(k);
  const preset = { pattern: p('pattern') || '', run: !!p('pattern') };
  // SGD's link to one hit's sequence: seqname=YEL016C&dataset=orf_pep&beg=247&end=251
  if (p('seqname')) preset.view = { name: p('seqname'), beg: +p('beg') || 0, end: +p('end') || 0 };
  const type = (p('seqtype') || p('kind') || '').toLowerCase();
  if (type) preset.kind = ['nuc', 'dna'].includes(type) ? 'dna' : 'protein';
  const genome = p('genome') || p('strain') || '';
  const strain = (cfg.strains || []).find((s) => genome.toUpperCase() === s.toUpperCase()
    || genome.toUpperCase().startsWith(s.toUpperCase() + '_'));
  if (strain) preset.strain = strain;
  let dataset = (p('dataset') || '').replace(/\.dna$/, '');
  if (strain && strain !== REFERENCE() && dataset) {
    dataset = dataset.endsWith('_cds') ? 'cds' : dataset.endsWith('_pep') ? 'pep' : 'genome';
  }
  if (dataset) preset.dataset = dataset;
  if (!preset.kind && dataset) preset.kind = ['orf_pep', 'pep'].includes(dataset) ? 'protein' : 'dna';
  const strand = (p('strand') || '').toLowerCase();
  if (strand) preset.strand = strand.startsWith('both') ? 'both' : strand.startsWith('reverse') ? 'reverse' : 'dataset';
  if (p('mismatch')) preset.mismatches = Math.min(3, +p('mismatch') || 0);
  const hits = (p('max_hits') || '').toLowerCase();
  if (hits) preset.max_hits = hits.startsWith('no') ? 0 : PM_HITS.includes(+hits) ? +hits : 500;
  // SGD's form sends only the mismatch types that are ticked
  if (['insertion', 'deletion', 'substitution'].some((t) => params.has(t))) {
    for (const t of ['insertion', 'deletion', 'substitution']) preset[t + 's'] = params.has(t);
  }
  return preset;
}

// A pasted DNA sequence's restriction map or six-frame translation (SGD's Restriction Mapper takes one too)
function pasteForm() {
  const pasted = el('textarea', { rows: 4, cols: 70, 'aria-label': 'DNA sequence',
    placeholder: 'Paste a DNA sequence (bases only, or FASTA; numbers and spaces are ignored)' });
  const reverse = el('input', { type: 'checkbox' });
  const out = el('div');
  const run = (analysis) => {
    if (!pasted.value.trim()) {
      fail(out, new Error('Paste a DNA sequence first.'));
      return;
    }
    runAnalysis({ analysis, sequence: pasted.value, reverse: reverse.checked }, out);
  };
  return el('div', {}, pasted, el('div', { class: 'row' }, el('label', {}, reverse, ' Reverse complement'),
    ...ANALYSES.map(([key, label]) => el('button', { onclick: () => run(key) },
      key === 'restriction' ? 'Map restriction sites' : label))),
  el('p', { class: 'note' }, `At most ${MAX_ANALYSIS.toLocaleString()} bases.`), out);
}

function showToolBanner([tab, name, text, button], key) {
  // Gene/Sequence Resources also takes a chromosome region, with no gene list, and Primer Design a pasted sequence;
  // and strains, chosen before running
  // the other way in (a pasted sequence, a region) is a choice as plain as the gene box below
  const other = (label, body) => el('details', { class: 'tool-region' }, el('summary', {}, label), body);
  let region = '';
  if (key === 'primers') {
    const box = el('div');
    primerForm({ analysis: 'primers' }, box);
    region = other('Paste a DNA sequence instead', box);
  } else if (key === 'pathways') {
    // browse without a list; &pathway= opens one (a YeastPathways name)
    const detail = el('div');
    region = el('div', {}, other('Browse all pathways', pathwayBrowser(detail)), detail);
    const named = new URLSearchParams(location.search).get('pathway');
    if (named) setTimeout(() => showPathway(named, detail), 0);
  } else if (key === 'genome-snapshot') {
    region = el('div', { class: 'tool-snapshot' });
    genomeSnapshot(region);
  } else if (key === 'interactions') {
    // the interactions come first; a single gene's network shows its partners
    $('#tab-network').prepend($('#interaction-list'));
    $('#neighbors').value = '10';
  } else if (key === 'patmatch') {
    region = patmatchForm(patmatchPreset(new URLSearchParams(location.search)), false);
  } else if (key === 'restriction') {
    region = other('Paste a DNA sequence instead', pasteForm());
  } else if (tab === 'sequences' && !['strain-alignment', 'variants'].includes(key)) {
    region = other('Get a chromosome region instead', regionForm());
  }
  // (PatMatch has its own strain menu; Strain Alignment aligns every strain)
  const strains = tab === 'sequences' && !['patmatch', 'strain-alignment', 'variants'].includes(key)
    && (cfg.strains || []).length > 1
    ? el('div', { class: 'row seq-strains tool-strains' }, ...strainPicker()) : '';
  $('#input').prepend(el('div', { class: 'tool-banner', role: 'note' },
    el('h2', {}, name), el('p', {}, text, key === 'patmatch' && !sequenceSite()
      ? ' To search only some genes, use Search only some genes below.' : ''), strains, region, sequenceSite() ? sequenceNav(key)
      : el('p', { class: 'note' }, 'Want everything else too? ',
        el('a', { href: './' }, 'Open the full Gene List Explorer'), ' (annotations, enrichment of every kind of '
        + 'term, networks and expression).')));
  $('#analyze').textContent = button || `Run ${name}`;
  toolInput(key, tab, button || `Run ${name}`);
  document.title = `${name} · ${siteTitle()}`;
  const heading = document.querySelector('.agr-title');
  if (heading) heading.textContent = `${name} · ${siteTitle()}`;
}

// Sequence Tools' own menu: the other sequence tools, and the gene-list tools in the Gene List Explorer
function sequenceNav(key) {
  const tools = SEQUENCE_TOOLS.filter((k) => !toolMissing(TOOLS[k][0], k));
  return el('p', { class: 'note sequence-nav' }, 'Sequence tools: ',
    tools.flatMap((k, i) => [i ? ' · ' : '', k === key ? el('strong', {}, TOOLS[k][1])
      : el('a', { href: `?tool=${k}` }, TOOLS[k][1])]),
    '. Gene list analyses (GO Term Finder, GO Slim Mapper, chromosome map, interactions, enrichment) are in the ',
    el('a', { href: explorerUrl() }, 'Gene List Explorer'), '.');
}

// The gene box under a tool's banner says what it is for there. PatMatch searches whole datasets, so its gene box
// (only to search some genes) is folded away; a list analyzed there limits the search to it
const ONE_GENE_SOURCE_TOOLS = ['patmatch', 'primers', 'restriction', 'strain-alignment'];

function toolInput(key, tab, button) {
  const lead = document.querySelector('#input > .lead');
  const grid = document.querySelector('#input > .input-grid');
  if (!lead || !grid) return;
  const say = (text) => {
    lead.firstChild.textContent = text;
    lead.classList.add('tool-lead');
  };
  // PatMatch (genes to search) and the one-gene tools take pasted genes only: a list built from a term or a
  // chromosome region has no use there
  if (ONE_GENE_SOURCE_TOOLS.includes(key)) {
    showSource('paste');
    $('#source-tabs').style.display = 'none';
  }
  if (key === 'patmatch') {
    const listed = new URLSearchParams(location.search).get('genes');
    say('Paste the genes to search and click Use these genes; then the search keeps to them. ');
    $('#analyze').textContent = 'Use these genes';
    const fold = el('details', { class: 'tool-genes', open: !!listed },
      el('summary', {}, 'Search only some genes? Paste them here'));
    grid.before(fold);
    fold.append(lead, grid);
    // Sequence Tools' PatMatch searches whole datasets, as SGD's does
    if (sequenceSite()) fold.hidden = true;
  } else if (tab === 'sequences') {
    say(ONE_GENE_SOURCE_TOOLS.includes(key) ? `Enter a gene (name or ID) and click ${button}. `
      : `Enter one or more genes (names or IDs) and click ${button}. `);
    toolSequencesTab(key);
  } else if (tab) {
    say(`Paste or upload your genes and click ${button}. `);
  }
}

// A sequence tool's page (Gene/Sequence Resources, Primer Design, Restriction Mapper, Strain Alignment) keeps to it:
// the Sequences tab's chromosome region (in the banner, or a page of its own) and PatMatch (a page of its own) are
// left out; Strain Alignment folds the sequence options away too
function toolSequencesTab(key) {
  if (!['sequences', 'primers', 'restriction', 'strain-alignment', 'variants'].includes(key)) return;
  for (const id of ['seq-region-title', 'seq-region', 'seq-patmatch-title', 'seq-patmatch']) $(`#${id}`).hidden = true;
  pmSyncs.length = 0;
  if (!['strain-alignment', 'variants'].includes(key)) return;
  const tab = $('#tab-sequences');
  const parts = [tab.querySelector('[role=radiogroup]'), $('#seq-strains'), $('#seq-up').closest('.row'),
    $('#seq-genome').closest('p')].filter(Boolean);
  const fold = el('details', { class: 'seq-options' }, el('summary', {}, 'Sequence options (Gene/Sequence Resources)'));
  parts[0].before(fold);
  fold.append(...parts);
}

// A list handed over by the landing page (species picked there, or one species' genes from Any species) or by
// another species page's species pull-down
function takeHandoff() {
  if (openTool()) return;
  // the landing page's "start from a term" buttons open the page at that term search
  const start = new URLSearchParams(location.search).get('source');
  if (start) {
    history.replaceState(null, '', location.pathname);
    if (cfg.term_kinds.some((k) => k.key === start)) showSource(start);
    return;
  }
  // ?region=chrIV:100000-200000 (or a whole chromosome, ?region=chrIV) lists the genes there
  const region = new URLSearchParams(location.search).get('region');
  if (region && (cfg.region_chromosomes || []).length) {
    showSource('region');
    $('#region-text').value = region;
    findRegionGenes();
    return;
  }
  if (new URLSearchParams(location.search).has('network')) {
    history.replaceState(null, '', location.pathname);
    let h = null;
    try {
      h = JSON.parse(localStorage.getItem(NETWORK_HANDOFF) || 'null');
      localStorage.removeItem(NETWORK_HANDOFF);
    } catch (e) { /* storage off */ }
    if (h && h.mod === cfg.key && h.text) {
      $('#genes').value = h.text;
      sourceNote = [h.note, ' You can edit the list and analyze it again.'];
      for (const b of document.querySelectorAll('.tabs button')) {
        b.classList.toggle('active', b.dataset.tab === 'network');
      }
      analyze();
      return;
    }
  }
  let h = null;
  try {
    h = JSON.parse(sessionStorage.getItem('gene-list-handoff') || 'null');
    if (h && h.mod === cfg.key) sessionStorage.removeItem('gene-list-handoff');
  } catch (e) { /* storage off */ }
  if (!h || h.mod !== cfg.key || !h.text) return;
  $('#genes').value = h.text;
  if (h.note) {
    // a list of orthologs from another species' page, with the gene-to-ortholog mapping to download
    const b = el('button', { class: 'link small' }, 'Download ortholog mapping (TSV)');
    b.onclick = () => saveTsv(`${h.from}_to_${cfg.key}_orthologs.tsv`, ['Gene ID', 'Symbol', 'Ortholog ID',
      'Ortholog symbol', 'Methods', 'Best score', 'Best reverse score'], h.mapping || []);
    sourceNote = [h.note, ' You can edit the list and analyze it again. ', b];
  }
  $('#case-sensitive').checked = !!h.case_sensitive;
  $('#keep-duplicates').checked = !!h.keep_duplicates;
  analyze();
}

init().then(takeHandoff).catch((e) => fail($('#resolve'), e));
