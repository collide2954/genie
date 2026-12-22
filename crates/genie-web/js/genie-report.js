// The script of a report of genie. The page has a table with a row for each variant. It also has
// the options of a web viewer for each row, in the same order. The chosen row shows in the viewer
// under the table. The names of the columns sort the rows, and the field finds rows.
(function () {
  'use strict';

  const dark = window.matchMedia('(prefers-color-scheme: dark)');
  const theme = () => (dark.matches ? 'dark' : 'light');
  const area = document.querySelector('.rows');
  const table = area.querySelector('table');
  const body = table.tBodies[0];
  const heads = Array.from(table.tHead.rows[0].cells);
  const field = document.querySelector('header input');
  const count = document.querySelector('header .count');
  const all = count.textContent;
  const view = document.querySelector('.genie-figure');
  const pages = document.querySelectorAll('script.page');
  // The rows in the order of the file, with the options of each.
  const rows = Array.from(body.rows).map((row, at) => ({ row: row, at: at, page: pages[at] }));
  let chosen = null;
  let viewer = null;

  // Shows the tracks of a row. A row without a view shows why it has none.
  function show(found) {
    if (!found || found === chosen) {
      return;
    }
    if (chosen) {
      chosen.row.setAttribute('aria-selected', 'false');
    }
    chosen = found;
    found.row.setAttribute('aria-selected', 'true');
    found.row.scrollIntoView({ block: 'nearest' });
    if (viewer) {
      viewer.destroy();
      viewer = null;
    }
    view.replaceChildren();
    if (found.page.type !== 'application/json') {
      const fault = document.createElement('div');
      fault.className = 'fault';
      fault.textContent = found.page.textContent;
      view.append(fault);
      return;
    }
    const options = JSON.parse(found.page.textContent);
    options.theme = theme();
    viewer = genie.mount(view, options);
  }

  const shown = () => rows.filter((found) => !found.row.hidden);

  // The place of the chosen row in the rows that show, in the order on the screen.
  function step(by) {
    const found = shown().sort((a, b) => a.row.rowIndex - b.row.rowIndex);
    const at = found.indexOf(chosen);
    const next = at < 0 ? 0 : Math.min(Math.max(at + by, 0), found.length - 1);
    show(found[next]);
  }

  // Compares two cells. Numbers come in order, then text. Empty cells are always last.
  function compare(a, b, down) {
    if ((a === '') !== (b === '')) {
      return a === '' ? 1 : -1;
    }
    const one = Number(a.replace(/,/g, ''));
    const other = Number(b.replace(/,/g, ''));
    if (Number.isNaN(one) !== Number.isNaN(other)) {
      return Number.isNaN(one) ? 1 : -1;
    }
    const order = Number.isNaN(one) ? a.localeCompare(b) : one - other;
    return down ? -order : order;
  }

  // Sorts the rows by a column. The largest value comes first, then the smallest one. The third
  // click gives the order of the file again. The first column has the places, in that order.
  function sort(column) {
    const head = heads[column];
    const before = head.getAttribute('aria-sort');
    heads.forEach((other) => other.removeAttribute('aria-sort'));
    const after = { null: 'descending', descending: 'ascending', ascending: null }[before];
    const down = after === 'descending';
    const cell = (found) => found.row.cells[column].textContent;
    const sorted = rows.slice();
    if (after) {
      head.setAttribute('aria-sort', after);
      sorted.sort((a, b) => {
        const order = column === 0 ? (down ? b.at - a.at : a.at - b.at) : compare(cell(a), cell(b), down);
        return order || a.at - b.at;
      });
    }
    body.append(...sorted.map((found) => found.row));
  }

  // Hides the rows that do not have the words of the field in a cell.
  function filter() {
    const words = field.value.trim().toLowerCase();
    rows.forEach((found) => {
      const cells = Array.from(found.row.cells);
      found.row.hidden = !cells.some((cell) => cell.textContent.toLowerCase().includes(words));
    });
    count.textContent = words === '' ? all : shown().length + ' of ' + all;
  }

  // The row whose page has the locus of a link to a view, such as #genie=chr1:100-200.
  function linked() {
    let address = '';
    try {
      address = decodeURIComponent(location.hash);
    } catch {
      return undefined;
    }
    const found = /^#genie\d*=(.+):(\d+)-(\d+)$/.exec(address);
    return found && rows.find(({ row }) => row.dataset.contig === found[1]
      && Number(row.dataset.start) <= Number(found[2])
      && Number(row.dataset.end) >= Number(found[3]));
  }

  rows.forEach((found) => found.row.addEventListener('click', () => show(found)));
  heads.forEach((head, column) => {
    head.querySelector('button').addEventListener('click', () => sort(column));
  });
  field.addEventListener('input', filter);
  field.addEventListener('keydown', (event) => {
    if (event.key === 'Enter' && !shown().includes(chosen)) {
      step(0);
    }
  });
  area.addEventListener('keydown', (event) => {
    const by = { ArrowDown: 1, ArrowUp: -1, Home: -rows.length, End: rows.length }[event.key];
    if (by && event.target === area) {
      event.preventDefault();
      step(by);
    }
  });
  window.addEventListener('hashchange', () => show(linked()));
  dark.addEventListener('change', () => viewer && viewer.setTheme(theme()));
  show(linked() || rows[0]);
})();
