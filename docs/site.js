// Sortable, filterable shortlist table. ROWS is defined in the page.
(function () {
  if (typeof ROWS === 'undefined') return;
  const tb = document.querySelector('#shortlist tbody'), fr = document.getElementById('f-region'), fo = document.getElementById('f-role'), cnt = document.getElementById('count');
  let key = 0, dir = 1;
  [{ sel: fr, i: 4 }, { sel: fo, i: 5 }].forEach(({ sel, i }) => [...new Set(ROWS.map(r => r[i]))].sort().forEach(v => sel.add(new Option(v[0].toUpperCase() + v.slice(1), v))));
  function draw() {
    const rows = ROWS.filter(r => (!fr.value || r[4] === fr.value) && (!fo.value || r[5] === fo.value))
      .sort((a, b) => (a[key] > b[key] ? 1 : a[key] < b[key] ? -1 : 0) * dir);
    tb.replaceChildren(...rows.map(r => {
      const tr = document.createElement('tr');
      r.forEach((v, i) => {
        const td = document.createElement('td');
        if (i === 5) { const s = document.createElement('span'); s.className = 'role' + (v === 'faces a gap' ? ' gap' : ''); s.textContent = v; td.append(s); }
        else td.textContent = typeof v === 'number' && i > 7 ? (i === 8 ? v.toFixed(0) : v.toFixed(1)) : v;
        tr.append(td);
      });
      return tr;
    }));
    cnt.textContent = rows.length + ' of ' + ROWS.length + ' accessions';
  }
  fr.addEventListener('change', draw); fo.addEventListener('change', draw);
  document.querySelectorAll('#shortlist th button').forEach(b => b.addEventListener('click', () => { const k = +b.dataset.k; dir = k === key ? -dir : 1; key = k; draw(); }));
  draw();
})();
