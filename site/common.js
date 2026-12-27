/* Shared by every page: INSPIRE links, copy buttons, error reports. Pages call ZOO.*; one click handler serves all buttons. */
window.ZOO = (() => {
  const esc = s => String(s ?? '').replace(/[&<>"']/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
  const store = [];                                   // texts behind the copy buttons
  const REC = 'https://inspirehep.net/literature/', API = 'https://inspirehep.net/api/literature/';
  /* links from a reference to its INSPIRE record and INSPIRE's BibTeX for it */
  const links = r => r && r.inspire ? ` <span class="il"><a href="${REC}${esc(r.inspire)}">INSPIRE</a> <a href="${API}${esc(r.inspire)}?format=bibtex">BibTeX</a>${r.literature_url ? ` <a href="${esc(r.literature_url)}">Literature</a>` : ''}</span>` : '';
  const record = r => REC + r.inspire;
  const bibtex = (keys, refs) => [...new Set(keys || [])].map(k => refs[k] && refs[k].bibtex).filter(Boolean).join('\n\n');
  const plain = s => String(s ?? '').replace(/\$/g, '').replace(/\\mathcal\s*/g, '').replace(/\\mathbb\s*/g, '').replace(/\\mathrm\s*/g, '').replace(/\\times/g, ' x ').replace(/\\[a-zA-Z]+|\\[,;!]/g, '').replace(/[{}]/g, '').replace(/\s+/g, ' ').trim();
  /* equations ready to paste, with \cite for the sources */
  const latex = (name, fields, keys, refs) => `% ${plain(name)}, from the Supergravity Zoo. Needs amsmath and amssymb.\n` +
    (fields || []).map(f => `\\begin{equation}\n  ${f}\n\\end{equation}`).join('\n') +
    ((keys || []).some(k => refs[k]) ? `\n% Sources: \\cite{${keys.map(k => refs[k] && refs[k].texkey).filter(Boolean).join(',')}}` : '');
  const copy = (label, text) => { store.push(text); return `<button type="button" class="dl" data-copy="${store.length - 1}">${label}</button>`; };
  const report = (repo, name, page, hash) => `<a class="dl" href="${esc(repo)}/issues/new?title=${encodeURIComponent('Error in: ' + plain(name))}&body=${encodeURIComponent('Entry: ' + plain(name) + '\nPage: ' + page + '#' + hash + '\n\nWhat is wrong:\n\n\nSource, with equation number if possible:\n')}">Report an error</a>`;
  /* o: {name, fields, keys, refs, json, repo, page, hash} */
  const tools = o => `<div class="tools">${copy('Copy LaTeX', latex(o.name, o.fields, o.keys, o.refs))}${(b => b ? copy('Copy BibTeX', b) : '')(bibtex(o.keys, o.refs))}${o.json ? `<a class="dl" href="${esc(o.json)}" download>Download JSON</a>` : ''}${report(o.repo, o.name, o.page, o.hash)}</div>`;
  const say = document.createElement('div'); say.className = 'sr'; say.setAttribute('role', 'status');
  document.addEventListener('DOMContentLoaded', () => {
    document.body.append(say);
    const tab = document.querySelector('.ptabs [aria-current]');      // on narrow screens, bring the current tab into view
    if (tab) tab.parentNode.scrollLeft = tab.offsetLeft - tab.parentNode.offsetLeft - 40;
  });
  document.addEventListener('click', async e => {
    const b = e.target.closest('[data-copy]'); if (!b) return;
    const text = store[+b.dataset.copy], label = b.dataset.label || (b.dataset.label = b.textContent);
    let ok = true;
    try { await navigator.clipboard.writeText(text); }
    catch (_) { const t = document.createElement('textarea'); t.value = text; t.style.cssText = 'position:fixed;opacity:0'; document.body.append(t); t.select(); ok = document.execCommand('copy'); t.remove(); b.focus(); }
    b.textContent = ok ? 'Copied' : 'Copy is blocked in this browser'; say.textContent = b.textContent;
    setTimeout(() => { b.textContent = label; say.textContent = ''; }, 1800);
  });
  return {record, links, bibtex, latex, copy, tools, report, plain};
})();
