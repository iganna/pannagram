'use strict';

const groups = {
  'Start here': {
    home: 'Overview',
    home_install: 'Install & verify',
    home_quick_start: 'First run',
    workshop: 'Full workshop'
  },
  'Prepare genomes': {
    home_input_data: 'Input requirements',
    'home_input_data/download': 'Download sample data',
    chromotools: 'Filter & rearrange chromosomes'
  },
  'Build an alignment': {
    alignment: 'Choose a mode',
    'alignment_modes/preliminary': 'Preliminary check',
    'alignment_modes/reference-based': 'Reference-based',
    'alignment_modes/reference-free': 'Reference-free',
    'home_options/restart': 'Resume a run'
  },
  'Analyze a project': {
    features: 'Choose a result',
    features_summary: 'Synteny & consensus',
    'features_summary/gfa': 'Pangenome graph',
    features_snp: 'SNPs & diversity',
    features_sv: 'Structural variants',
    'features_sv/families': 'Mobile element families',
    features_inv: 'Inversions',
    features_genes: 'Gene annotations'
  },
  'Search & visualize': {
    simsearch: 'Sequence search',
    library: 'R library overview',
    'library/sequences': 'Standalone sequences',
    library_functions: 'FASTA & sequence functions',
    library_dotplot: 'Dotplots',
    library_orffinder: 'ORF finder',
    library_msaplot: 'Sequence alignment plots',
    'library/projects': 'Pangenome analysis',
    library_panplot: 'Pangenome plots',
    library_liftover: 'Coordinate conversion & liftover',
    library_cutaln: 'Extract regions',
    library_snp: 'SNP calling in R',
    library_family: 'Mobile element families in R'
  },
  'Reference & help': {
    home_output_data: 'Output files',
    coordinates: 'Coordinates & terminology',
    home_options: 'Command-line options',
    alignment_options: 'Alignment parameters',
    'library/functions': 'R function index',
    troubleshooting: 'Troubleshooting',
    changes: "What's new",
    'home/citation': 'Citation'
  }
};

const $ = selector => document.querySelector(selector);
const article = $('#article');
const menu = $('#menu');
const search = $('#search');
const results = $('#results');
const pages = new Map();
const links = new Map();
const cache = new Map();

function link(route, label) {
  const a = document.createElement('a');
  a.href = '#/' + route;
  a.textContent = label;
  return a;
}

for (const [group, entries] of Object.entries(groups)) {
  const details = document.createElement('details');
  const summary = document.createElement('summary');
  summary.textContent = group;
  details.append(summary);
  for (const [route, label] of Object.entries(entries)) {
    const page = route.split('/')[0];
    if (!pages.has(page)) pages.set(page, route);
    const a = link(route, label);
    links.set(route, a);
    details.append(a);
  }
  menu.append(details);
}

function load(page) {
  if (!cache.has(page)) {
    const request = fetch('content/' + page + '.md').then(response => {
      if (!response.ok) throw new Error(response.statusText);
      return response.text();
    }).catch(error => {
      cache.delete(page);
      throw error;
    });
    cache.set(page, request);
  }
  return cache.get(page);
}

function showMenu(open) {
  $('aside').classList.toggle('open', open);
  $('#toggle').setAttribute('aria-expanded', String(open));
}
$('#toggle').onclick = () => showMenu(!$('aside').classList.contains('open'));
$('.skip').onclick = event => {
  event.preventDefault();
  showMenu(false);
  article.focus();
};

let queryId = 0;
async function filter() {
  const id = ++queryId;
  const query = search.value.trim().toLowerCase();
  menu.hidden = !!query;
  results.hidden = !query;
  if (!query) return;
  results.textContent = 'Searching…';
  const matches = new Map();
  for (const [route, a] of links) {
    if (a.textContent.toLowerCase().includes(query)) matches.set(route, a.textContent);
  }
  const texts = await Promise.all([...pages.keys()].map(page => load(page).catch(() => null)));
  if (id !== queryId) return;
  let i = 0;
  for (const [page, route] of pages) {
    const text = texts[i++];
    if (text && text.toLowerCase().includes(query) && !matches.has(page)) {
      matches.set(page, text.match(/^# (.+)/m)?.[1] || links.get(route).textContent);
    }
  }
  results.textContent = matches.size ? '' : 'No matching pages';
  for (const [route, label] of matches) results.append(link(route, label));
  if (texts.includes(null)) results.append('Some pages could not be searched.');
}
search.oninput = filter;
search.onkeydown = event => {
  if (event.key === 'Escape') {
    search.value = '';
    filter();
  }
};
$('aside').addEventListener('click', event => {
  const a = event.target.closest('a');
  if (!a || !a.hash || event.ctrlKey || event.metaKey) return;
  showMenu(false);
  search.value = '';
  filter();
  if (a.hash === location.hash) navigate();
});

// Keep public links stable when the wording of a heading changes.
const sectionIds = {
  'I Preliminary Mode': 'preliminary',
  'II Reference-Based mode': 'reference-based',
  'III Reference-Free mode': 'reference-free',
  'Pangenome graph (GFA)': 'gfa',
  'Mobile Element Families (MEF) in SVs': 'families',
  'Restarting Interrupted Processes': 'restart',
  'Quick Download and Create a Dataset from NCBI': 'download',
  'R function index': 'functions',
  'Standalone sequences': 'sequences',
  'Pangenome analysis': 'projects'
};

function render(page, text) {
  article.innerHTML = marked.parse(text);
  // Markdown links are relative to content/, the rendered page is one level up.
  for (const a of article.querySelectorAll('a[href^="../examples/"]')) {
    a.setAttribute('href', a.getAttribute('href').slice(3));
    if (a.href.endsWith('.fasta')) a.download = '';
  }
  const toc = document.createElement('details');
  toc.className = 'toc';
  const summary = document.createElement('summary');
  summary.textContent = 'On this page';
  toc.append(summary);
  const headings = article.querySelectorAll('h2,h3,h4');
  for (const heading of headings) {
    const title = heading.textContent.trim();
    const base = sectionIds[title] || title.toLowerCase().replace(/[^a-z0-9]+/g, '-').replace(/^-|-$/g, '');
    let id = base;
    let suffix = 2;
    while (document.getElementById('section-' + id)) id = base + '-' + suffix++;
    heading.id = 'section-' + id;
    const route = page + '/' + id;
    const anchor = link(route, '#');
    anchor.className = 'permalink';
    anchor.setAttribute('aria-label', 'Link to ' + title);
    heading.append(' ', anchor);
    const item = link(route, title);
    if (heading.tagName !== 'H2') item.className = 'sub';
    toc.append(item);
  }
  if (headings.length >= 4) $('article h1').after(toc);
  for (const code of article.querySelectorAll('pre code[class^="language-"]')) {
    if (!navigator.clipboard) break;
    const button = document.createElement('button');
    button.className = 'copy';
    button.textContent = 'Copy';
    button.onclick = async () => {
      try {
        await navigator.clipboard.writeText(code.textContent);
        button.textContent = 'Copied';
      } catch {
        button.textContent = 'Copy failed';
      }
      setTimeout(() => button.textContent = 'Copy', 1800);
    };
    code.before(button);
  }
}

let navigation = 0;
let currentPage;
async function navigate() {
  const id = ++navigation;
  const route = location.hash.slice(2) || 'home';
  const [page, section] = route.split('/');
  const active = links.get(route) || links.get(pages.get(page));
  menu.querySelector('[aria-current]')?.removeAttribute('aria-current');
  $('#context').textContent = '';
  if (!active) {
    currentPage = null;
    article.replaceChildren('Page not found. ', link('home', 'Overview'));
    return;
  }
  active.setAttribute('aria-current', 'page');
  active.parentElement.open = true;
  if (active.offsetParent) active.scrollIntoView({block: 'nearest'});
  $('#context').textContent = active.parentElement.firstChild.textContent;
  try {
    if (page !== currentPage) {
      currentPage = null;
      article.textContent = 'Loading…';
      const text = await load(page);
      if (id !== navigation) return;
      render(page, text);
      currentPage = page;
    }
    const target = section && document.getElementById('section-' + section);
    if (target && !links.has(route)) {
      // Keep the surrounding guide selected when following a subsection link.
      let heading = target;
      while (heading && !links.has(page + '/' + heading.id.slice(8))) {
        heading = heading.previousElementSibling;
      }
      if (heading) {
        const parent = links.get(page + '/' + heading.id.slice(8));
        active.removeAttribute('aria-current');
        parent.setAttribute('aria-current', 'page');
        parent.parentElement.open = true;
        $('#context').textContent = parent.parentElement.firstChild.textContent;
      }
    }
    document.title = (target || $('article h1')).textContent.replace(/ #$/, '') + ' · Pannagram';
    const focus = target || article;
    focus.tabIndex = -1;
    focus.focus({preventScroll: true});
    if (target) target.scrollIntoView();
    else window.scrollTo(0, 0);
  } catch (error) {
    console.error(error);
    const retry = document.createElement('button');
    retry.textContent = 'Reload';
    retry.onclick = () => location.reload();
    const source = document.createElement('a');
    source.href = 'content/' + page + '.md';
    source.textContent = 'Read Markdown';
    article.replaceChildren('Could not display this page. ', retry, ' ', source, ' · ', link('home', 'Overview'));
  }
}
window.addEventListener('hashchange', navigate);
navigate();
