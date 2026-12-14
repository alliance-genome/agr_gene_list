'use strict';
// Landing page: pick a species (opens that species' page with the list) or look the list up in every species.

const $ = (sel) => document.querySelector(sel);
const ANY = 'any';
const ANY_EXAMPLE = 'ATG5\nAtg5\ndaf-2\nHGNC:6091\nS000003148\nNM_059121';
const DEFAULT_COLUMNS = ['id', 'symbol', 'name', 'description', 'go_process', 'phenotype', 'disease'];
// Hands a list to a species page, which runs it on load (see app.js)
const HANDOFF = 'gene-list-handoff';

agGrid.ModuleRegistry.registerModules([agGrid.AllCommunityModule]);
const GRID_THEME = agGrid.themeQuartz.withParams({ fontSize: 14, headerFontSize: 13 });

let info = null;
let inputRows = null;
let grid = null;

function el(tag, attrs, ...children) {
  const node = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (k === 'class') node.className = v;
    else if (v !== null && v !== undefined && v !== false) node.setAttribute(k, v === true ? '' : v);
  }
  for (const c of children.flat()) {
    if (c !== null && c !== undefined && c !== false) node.append(c instanceof Node ? c : String(c));
  }
  return node;
}

async function api(path, body) {
  const resp = await fetch('api/' + path, body === undefined ? {} : {
    method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body),
  });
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
const options = () => ({
  case_sensitive: $('#case-sensitive').checked,
  keep_duplicates: $('#keep-duplicates').checked,
});

function openSpecies(key, text) {
  try {
    sessionStorage.setItem(HANDOFF, JSON.stringify({ mod: key, text, ...options() }));
  } catch (e) { /* storage off: the species page opens with an empty box */ }
  location.href = `${key}/`;
}

async function init() {
  info = await json('species');
  const releases = [...new Set(info.species.map((s) => s.release))];
  allianceTheme({ base: '', title: 'Gene List Explorer', release: releases.join(', '),
    crumbs: [{ text: 'Gene List Explorer' }] });
  const select = $('#species');
  for (const s of info.species) {
    select.append(el('option', { value: s.key }, `${s.species} (${s.name})`));
    $('#species-links').append(el('li', {}, el('a', { href: `${s.key}/` }, s.title),
      el('span', { class: 'note' }, ` ${s.genes.toLocaleString()} genes`)));
  }
  select.append(el('option', { value: ANY }, 'Any species'));
  select.size = info.species.length + 1;
  select.value = info.species[0].key;
  select.onchange = showStartFrom;
  showStartFrom();
  $('#release').textContent = `Data: Alliance release ${releases.join(', ')}.`;
  buildColumns();
  $('#example').onclick = () => {
    const s = info.species.find((x) => x.key === select.value);
    $('#genes').value = s ? s.example : ANY_EXAMPLE;
  };
  $('#clear').onclick = () => {
    $('#genes').value = '';
    $('#resolve').replaceChildren();
    $('#results').hidden = true;
  };
  $('#file').onchange = async (e) => {
    const f = e.target.files[0];
    if (f) $('#genes').value = await f.text();
  };
  $('#analyze').onclick = analyze;
  $('#show-table').onclick = showTable;
  $('#table-tsv').onclick = downloadTsv;
}

// Besides pasting genes, a list can start from a term (GO, phenotype, disease…), which needs one species: each
// button opens that species' page with its term search ready
function showStartFrom() {
  const box = $('#start-from');
  const s = info.species.find((x) => x.key === $('#species').value);
  if (!s) {
    box.replaceChildren(el('p', { class: 'note' },
      'To start from a GO term, phenotype, disease or other term instead of a list, pick one species.'));
    return;
  }
  box.replaceChildren(el('span', { class: 'note' }, `Or start a ${s.species} list from:`),
    ...s.term_kinds.map((k) => {
      const b = el('button', {}, k.label);
      b.onclick = () => { location.href = `${s.key}/?source=${encodeURIComponent(k.key)}`; };
      return b;
    }));
}

// A list handed over by a species page's species pull-down (Any species)
function takeHandoff() {
  let h = null;
  try {
    h = JSON.parse(sessionStorage.getItem(HANDOFF) || 'null');
    if (h && h.mod === ANY) sessionStorage.removeItem(HANDOFF);
  } catch (e) { /* storage off */ }
  if (!h || h.mod !== ANY || !h.text) return;
  $('#species').value = ANY;
  $('#genes').value = h.text;
  $('#case-sensitive').checked = !!h.case_sensitive;
  $('#keep-duplicates').checked = !!h.keep_duplicates;
  analyze();
}

async function analyze() {
  const text = $('#genes').value;
  const box = $('#resolve');
  if (!text.trim()) {
    box.replaceChildren(el('p', { class: 'warn' }, 'Paste or upload some genes first.'));
    return;
  }
  if ($('#species').value !== ANY) {
    openSpecies($('#species').value, text);
    return;
  }
  box.replaceChildren(el('p', { class: 'busy' }, 'Looking up the genes in every species…'));
  let res;
  try {
    res = await json('any/resolve', { text, ...options() });
  } catch (e) {
    box.replaceChildren(el('p', { class: 'error' }, e.message));
    return;
  }
  inputRows = res.rows;
  const total = Object.values(res.counts).reduce((a, b) => a + b, 0);
  box.replaceChildren(el('p', {}, el('b', {}, `${total} genes`), ` found in ${Object.keys(res.counts).length} species`,
    res.unknown.length ? `; not found in any species: ${res.unknown.slice(0, 50).join(', ')}` : '', '.'));
  showSpecies(res.counts);
  $('#results').hidden = false;
  showTable();
}

// One button per species: open that species' genes on its own page for enrichment, network and expression
function showSpecies(counts) {
  const box = $('#by-species');
  box.replaceChildren(el('h3', {}, 'Analyze one species'));
  for (const s of info.species) {
    const n = counts[s.key];
    if (!n) continue;
    const ids = [...new Set(inputRows.filter((r) => r.mod === s.key && r.gene_id).map((r) => r.gene_id))];
    const b = el('button', {}, `${s.species} (${s.name}): ${n} ${n === 1 ? 'gene' : 'genes'} →`);
    b.onclick = () => openSpecies(s.key, ids.join('\n'));
    box.append(b);
  }
}

function buildColumns() {
  const groups = {};
  for (const [key, label, group] of info.columns) (groups[group] = groups[group] || []).push([key, label]);
  for (const [group, cols] of Object.entries(groups)) {
    $('#columns').append(el('fieldset', {}, el('legend', {}, group), cols.map(([key, label]) =>
      el('label', {}, el('input', { type: 'checkbox', value: key, checked: DEFAULT_COLUMNS.includes(key) }),
        ' ', label))));
  }
}

const tableRequest = () => ({
  rows: inputRows,
  columns: [...$('#columns').querySelectorAll('input:checked')].map((i) => i.value),
  with_ids: $('#with-ids').checked,
});

const clamp = (text) => el('div', { class: 'clamp', style: '-webkit-line-clamp:4' }, text || '');

async function showTable() {
  const box = $('#gene-grid');
  box.replaceChildren(el('p', { class: 'busy' }, 'Loading…'));
  let res;
  try {
    res = await json('any/table', tableRequest());
  } catch (e) {
    box.replaceChildren(el('p', { class: 'error' }, e.message));
    return;
  }
  const link = (p) => {
    const url = res.urls[`${p.data.mod}|${p.data.id}`];
    return url ? el('a', { href: url, target: 'gene' }, p.value) : el('span', { class: 'warn-text' }, p.value);
  };
  const columnDefs = res.columns.map((c) => ({
    colId: c.key,
    headerName: c.label,
    valueGetter: (p) => p.data[c.key],
    cellRenderer: c.key === 'id' || c.key === 'symbol' ? link : (p) => clamp(p.value),
    tooltipValueGetter: (p) => (p.value && p.value.length > 60 ? p.value : null),
    flex: c.key === 'description' ? 3 : 1,
    minWidth: c.key === 'description' ? 300 : c.key === 'id' ? 205 : 130,
  }));
  if (grid) grid.destroy();
  box.replaceChildren();
  grid = agGrid.createGrid(box, {
    theme: GRID_THEME,
    columnDefs,
    rowData: res.rows,
    rowHeight: 96,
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

async function downloadTsv() {
  const blob = await (await api('any/table', { ...tableRequest(), format: 'tsv' })).blob();
  const a = el('a', { href: URL.createObjectURL(blob), download: 'alliance_gene_table.tsv' });
  document.body.append(a);
  a.click();
  setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 1000);
}

init().then(takeHandoff).catch((e) => $('#resolve').replaceChildren(el('p', { class: 'error' }, e.message)));
