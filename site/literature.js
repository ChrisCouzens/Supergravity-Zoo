/* Offline INSPIRE catalogue: all metadata is escaped before rendering. */
(() => {
  const data = JSON.parse(document.getElementById('literatureData').textContent);
  const esc = s => String(s ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
  const norm = s => String(s).normalize('NFKD').replace(/[\u0300-\u036f]/g, '').toLowerCase().replace(/ads\s*\(?\s*([2-7])\)?/g, 'ads$1').replace(/[^a-z0-9.]+/g, ' ').trim();
  const slug = p => 'paper-' + p.arxiv.replace('/', '_');
  const papers = data.papers.map(p => ({...p, hay: norm([p.title, p.authors.join(' '), p.arxiv, p.abstract, p.collection_note, p.theories.join(' ')].join(' '))}));
  const q = document.getElementById('paperQuery'), theory = document.getElementById('paperTheory'), dimension = document.getElementById('paperDimension');
  const coverage = document.getElementById('paperCoverage'), sort = document.getElementById('paperSort');
  const count = document.getElementById('paperCount'), box = document.getElementById('papers');
  const prev = document.getElementById('previousPapers'), next = document.getElementById('nextPapers');
  const labels = {solutions: 'Linked solution entries', cited: 'Cited in the catalogue', unlinked: 'Not yet linked'};
  const perPage = 25;
  let page = 0, filtered = [];
  const links = (title, list) => list.length ? `<h4>${title}</h4><ul>${list.map(x => `<li><a href="${esc(x.url)}">${esc(ZOO.plain(x.name))}</a></li>`).join('')}</ul>` : '';
  function render() {
    const pages = Math.max(1, Math.ceil(filtered.length / perPage));
    page = Math.max(0, Math.min(page, pages - 1));
    const start = page * perPage, shown = filtered.slice(start, start + perPage);
    count.textContent = filtered.length ? `${filtered.length} of ${papers.length} papers · showing ${start + 1}–${start + shown.length}` : `No matching papers among ${papers.length}. Try fewer words or reset the filters.`;
    box.innerHTML = shown.map(p => `<article class="literature-paper" id="${esc(slug(p))}">
      <div class="paper-meta"><span>${p.theories.map(esc).join(' · ')} · ${esc(p.year)}</span><span class="paper-coverage">${labels[p.coverage]}</span></div>
      <h3><a href="${esc(p.arxiv_url)}">${esc(p.title)}</a></h3>
      <p class="paper-authors">${p.authors.map(esc).join('; ')}</p>
      <p class="small">arXiv:${esc(p.arxiv)}${p.dimensions_mentioned.length ? ' · ' + p.dimensions_mentioned.map(n => 'AdS' + n).join(', ') + ' mentioned' : ''}</p>
      <div class="tools"><a class="dl" href="${esc(p.arxiv_url)}">arXiv</a><a class="dl" href="${esc(p.inspire_url)}">INSPIRE</a>${ZOO.copy('Copy BibTeX', p.bibtex)}<a class="dl paper-permalink" href="#${esc(slug(p))}">Permalink</a></div>
      <details class="paper-details"><summary>Abstract and catalogue links</summary>
      <div class="paper-details-body">${p.abstract ? `<p>${esc(p.abstract)}</p>` : '<p class="small">An abstract has not been imported for this paper. See its INSPIRE record.</p>'}
      ${links('Solution entries', p.solutions)}${links('Catalogue citations', p.catalogue_links)}
      ${p.coverage === 'unlinked' ? '<p class="small">No catalogue links recorded yet.</p>' : ''}</div></details>
    </article>`).join('');
    prev.disabled = page === 0; next.disabled = page + 1 >= pages;
    document.getElementById('paperPage').textContent = filtered.length ? `Page ${page + 1} of ${pages}` : '';
    const params = new URLSearchParams();
    for (const [key, value] of [['q', q.value], ['theory', theory.value], ['ads', dimension.value], ['coverage', coverage.value], ['sort', sort.value === 'newest' ? '' : sort.value], ['page', page ? String(page + 1) : '']]) {
      if (value) params.set(key, value);
    }
    history.replaceState(null, '', location.pathname + (params.size ? '?' + params : '') + location.hash);
  }
  function find(reset = true) {
    if (reset) {
      page = 0;
      if (location.hash.startsWith('#paper-')) history.replaceState(null, '', location.pathname + location.search);
    }
    const words = norm(q.value).split(/\s+/).filter(Boolean);
    filtered = papers.filter(p => words.every(w => p.hay.includes(w)) && (!theory.value || p.theories.includes(theory.value))
      && (!dimension.value || p.dimensions_mentioned.includes(Number(dimension.value))) && (!coverage.value || p.coverage === coverage.value));
    filtered.sort(sort.value === 'title' ? (a,b) => a.title.localeCompare(b.title) : sort.value === 'oldest' ? (a,b) => a.year-b.year || a.arxiv.localeCompare(b.arxiv) : (a,b) => b.year-a.year || b.arxiv.localeCompare(a.arxiv));
    render();
  }
  const params = new URLSearchParams(location.search);
  q.value = params.get('q') || '';
  for (const [element, key] of [[theory, 'theory'], [dimension, 'ads'], [coverage, 'coverage'], [sort, 'sort']]) {
    const v = params.get(key); if (v && [...element.options].some(o => o.value === v)) element.value = v;
  }
  const selected = papers.find(p => '#' + slug(p) === location.hash);
  if (selected) { q.value = selected.arxiv; theory.value = ''; dimension.value = ''; coverage.value = ''; }
  const requestedPage = Number(params.get('page'));
  page = Number.isInteger(requestedPage) && requestedPage > 0 ? requestedPage - 1 : 0;
  document.getElementById('literatureSearch').addEventListener('submit', e => e.preventDefault());
  q.addEventListener('input', () => find());
  for (const control of [theory, dimension, coverage, sort]) control.addEventListener('change', () => find());
  document.getElementById('resetPapers').addEventListener('click', () => {
    q.value = ''; theory.value = ''; dimension.value = ''; coverage.value = ''; sort.value = 'newest';
    history.replaceState(null, '', location.pathname); find(); q.focus();
  });
  const move = delta => { page += delta; render(); count.scrollIntoView({block:'start'}); (delta > 0 ? prev : next).focus(); };
  prev.addEventListener('click', () => move(-1)); next.addEventListener('click', () => move(1));
  find(false);
  if (selected) {
    const el = document.getElementById(slug(selected)); el.querySelector('details').open = true; el.scrollIntoView();
  }
  document.getElementById('literatureUpdated').textContent = `Metadata snapshot updated ${data.updated}. Catalogue links are regenerated with the site.`;
  document.querySelectorAll('a.repo').forEach(a => { a.href = data.build.repo; });
})();
