// The genie web viewer. This script loads the WASM module of genie and gives the genie object.
// It is a plain script and not a JavaScript module, so a page that opens from a file can load it.
(function () {
  'use strict';

  const VERSION = '0.5.0';
  const FILE_PAGE =
    'A page from a file cannot fetch genie.wasm. Load genie-wasm.js before genie.js.';
  const here = document.currentScript ? document.currentScript.src : '';
  const decoder = new TextDecoder();
  const encoder = new TextEncoder();
  const ZERO = Uint8Array.of(0);

  // The fonts of the faces of the module, by their numbers. Only genie uses these names, so the
  // fonts of the page stay as they are.
  const FACES = [
    { family: 'genie Inter', weight: '400' },
    { family: 'genie Inter', weight: '600' },
    { family: 'genie JetBrains Mono', weight: '400' },
    { family: 'genie JetBrains Mono', weight: '700' },
  ];
  // The pixels of a PNG for a pixel of the page, as in the images of the app.
  const SCALE = 2;
  // The most widths that the module keeps before it measures again.
  const WIDTHS = 20000;
  // The pixels of a step of the wheel in a browser. In the app, a step is a line of the look.
  // The script scales the pixels of the browser to match.
  const BROWSER_STEP = 100;
  // How long the hint about the wheel shows, in milliseconds.
  const HINT_TIME = 1500;
  // How long a view stays before a screen reader says its locus, in milliseconds.
  const SAY_TIME = 600;
  // What a screen reader says about the keys of a viewer.
  const KEYS =
    'The arrow keys move the view. Plus and minus zoom. N and P go through the features of a ' +
    'track. Tab goes to the tracks, and Enter opens the menu of a track.';
  // The width of a menu that has only the link, in pixels.
  const LINK_WIDTH = 190;
  const MAC = /Mac|iPhone|iPad/.test(navigator.platform || navigator.userAgent);
  // A press that moves fewer pixels than this is a click.
  const CLICK = 4;
  // The most requests that a page has in work with one server at one time, as in the app.
  const AT_ONCE = 4;
  // The most times that a page sends a request to a busy server.
  const TRIES = 3;
  // The longest wait in seconds that a page takes when a busy server asks for a wait.
  const LONGEST_WAIT = 30;
  // The close icon of the app. It has lines on a grid of 24, and it shows 10 pixels wide.
  const CLOSE =
    '<svg width="16" height="16" viewBox="0 0 16 16" aria-hidden="true"><path ' +
    'd="M6 6L18 18M18 6L6 18" transform="translate(3 3) scale(0.4166667)" fill="none" ' +
    'stroke="currentColor" stroke-width="1.75" stroke-linecap="round"/></svg>';

  // The gray bars of a viewer that loads, and the heights of the parts of its page. The lines
  // between the parts count. A test compares the numbers with the numbers of the module.
  const BARS = { row: 20, bar: 8, inset: 8, gap: 24, shortest: 24, radius: 2 };
  const BAR_WIDTHS = [220, 96, 150, 300, 120];
  const PARTS = { caption: 23, ruler: 21, sequence: 21, bands: 15, lane: 5, least: 10 };
  const LANES = { features: 60, reads: 141, variants: 12, signal: 48, contacts: 160, links: 72 };
  const KINDS = {
    bam: 'reads', cram: 'reads', vcf: 'variants', bigwig: 'signal', bw: 'signal', bedgraph: 'signal',
    hic: 'contacts', cool: 'contacts', mcool: 'contacts', bedpe: 'links',
  };

  // The style in the shadow root of a viewer. The SVG of the module names the fonts of the app,
  // and the rules give it the fonts of genie. Rules of CSS win over the attributes of SVG. The
  // module gives the sizes and the colors of the app as CSS properties, such as --surface.
  const STYLE = `
    :host { display: block; position: relative; overflow: hidden; touch-action: pan-y;
      user-select: none; -webkit-user-select: none; cursor: grab; outline: none; }
    :host(.genie-name) { cursor: pointer; }
    :host(.genie-dragging) { cursor: grabbing; }
    :host(:focus-visible) { outline: 1px solid var(--muted); outline-offset: -1px; }
    svg { display: block; }
    .waiting rect { fill: currentColor; opacity: 0.1; }
    [font-family^="Inter"] { font-family: "genie Inter", Inter, sans-serif; }
    [font-family^="'JetBrains"] { font-family: "genie JetBrains Mono", "JetBrains Mono", monospace; }
    .hint { position: absolute; top: 4px; right: 6px; padding: 2px 6px; border-radius: 4px;
      font: 11px "genie Inter", sans-serif; color: var(--text); background: var(--surface);
      border: 1px solid var(--line); opacity: 0; transition: opacity 120ms; pointer-events: none; }
    .hint.shown { opacity: 1; }
    @media (prefers-reduced-motion: reduce) { .hint { transition: none; } }
    .voice { position: absolute; width: 1px; height: 1px; overflow: hidden; clip-path: inset(50%);
      white-space: nowrap; pointer-events: none; }
    .name { position: absolute; padding: 0; border: 0; border-radius: var(--item-radius);
      background: none; pointer-events: none; }
    .name:focus-visible, .views button:focus-visible, .close:focus-visible, .remove:focus-visible,
    .pick:focus-visible, .menu .item:focus-visible, .menu .swatch:focus-visible {
      outline: 1px solid var(--text); outline-offset: 1px; }
    .fault { padding: 8px 10px; font: 12px "genie Inter", sans-serif; color: var(--muted);
      background: var(--surface); border: 1px solid var(--line); white-space: pre-wrap; }
    .views { position: sticky; bottom: 0; display: flex; align-items: center;
      gap: var(--caption-inset); box-sizing: border-box; min-height: var(--caption-height);
      padding: 0 var(--caption-inset); border-top: 1px solid var(--line); color: var(--text);
      background: var(--surface); font: var(--caption-size)/1.3 "genie Inter", Inter, sans-serif;
      cursor: auto; }
    .views .words { flex: 1; min-width: 0; user-select: text; -webkit-user-select: text; }
    .views .steps { display: flex; flex: none; align-items: center; gap: 2px; }
    .views button { padding: var(--item-y) var(--item-x); border: 0;
      border-radius: var(--item-radius); color: var(--accent); background: none; font: inherit;
      cursor: pointer; }
    .views button:enabled:hover, .views button:enabled:active { background: var(--line); }
    .views button:disabled { color: var(--muted); cursor: default; }
    .views .count { color: var(--muted); font-variant-numeric: tabular-nums; }
    .card { position: fixed; z-index: 2147483000; box-sizing: border-box; display: flex;
      flex-direction: column; gap: 2px; max-height: calc(100vh - 8px); padding: 5px 7px;
      border: 1px solid var(--line); border-radius: var(--radius); color: var(--text);
      background: var(--surface); box-shadow: 0 var(--shadow-y) var(--blur) var(--shadow);
      font: var(--text-size)/1.3 "genie Inter", Inter, sans-serif; overflow-wrap: anywhere;
      pointer-events: none; cursor: auto; }
    .card.kept { pointer-events: auto; overflow-y: auto; user-select: text;
      -webkit-user-select: text; }
    .card .heading { display: flex; gap: 4px; align-items: center; font-size: var(--title-size);
      font-weight: 600; }
    .card .heading span { flex: 1; min-width: 0; }
    .card .locus { font-family: "genie JetBrains Mono", "JetBrains Mono", monospace; }
    .card .muted, .card .locus, .card .label { color: var(--muted); }
    .card .field { display: flex; gap: var(--field-gap); }
    .card .label { flex: none; width: var(--label); }
    .card .value { flex: 1; min-width: 0; }
    .card .items { display: flex; flex-wrap: wrap; column-gap: var(--item-gap);
      row-gap: var(--item-row-gap); }
    .card .pick { cursor: pointer; }
    .close, .remove { display: grid; place-items: center; flex: none; width: var(--remove);
      height: var(--remove); padding: 0; border: 0; border-radius: var(--item-radius);
      color: var(--muted); background: none; cursor: pointer; }
    .close:hover, .remove:hover { color: var(--text); background: var(--line); }
    .menu { position: fixed; z-index: 2147483001; box-sizing: border-box; display: flex;
      flex-direction: column; gap: var(--menu-gap); padding: var(--menu-padding);
      border: 1px solid var(--line); border-radius: var(--radius); color: var(--text);
      background: var(--surface); box-shadow: 0 var(--shadow-y) var(--blur) var(--shadow);
      font: var(--menu-text)/1.3 "genie Inter", Inter, sans-serif; overflow-y: auto; cursor: auto; }
    .menu .item { display: block; box-sizing: border-box; flex: none; width: 100%;
      padding: var(--item-y) var(--item-x); border: 0; border-radius: var(--item-radius);
      color: var(--text); background: none; font: inherit; text-align: left;
      overflow-wrap: break-word; cursor: pointer; }
    .menu .item:hover, .menu .item:active { background: var(--line); }
    .menu .item.chosen { background: var(--line); border-radius: var(--chosen-radius); }
    .menu .item:disabled { color: var(--muted); background: none; cursor: default; }
    .menu.clip .item, .menu .rule span, .menu .bounds .item { white-space: nowrap; overflow: hidden; }
    .menu .heading { box-sizing: border-box; flex: none; height: var(--heading-height);
      padding: var(--item-y) var(--item-x); font-size: var(--menu-heading); color: var(--muted); }
    .menu .separator { flex: none; padding: var(--separator-y) var(--separator-x); }
    .menu .separator div { height: 1px; background: var(--line); }
    .menu .swatches { display: flex; flex: none; gap: var(--swatch-gap);
      padding: var(--item-y) var(--item-x); }
    .menu .swatch { box-sizing: border-box; width: var(--swatch); height: var(--swatch); padding: 0;
      border: 0; border-radius: var(--chosen-radius); cursor: pointer; }
    .menu .swatch:hover { box-shadow: inset 0 0 0 var(--swatch-hover) var(--muted); }
    .menu .swatch.chosen { box-shadow: inset 0 0 0 var(--swatch-ring) var(--text); }
    .menu .rule { display: flex; flex: none; gap: var(--rule-gap); align-items: center;
      padding: var(--item-y) var(--item-x); }
    .menu .rule span { flex: 1; min-width: 0; }
    .menu input { flex: 1; min-width: 0; box-sizing: border-box; border: 1px solid var(--line);
      border-radius: var(--field-radius); color: var(--text); background: var(--field);
      font: inherit; outline: none; }
    .menu input:focus { border-color: var(--muted); }
    .menu input::placeholder { color: var(--muted); }
    .menu .bounds { display: flex; flex: none; gap: var(--bounds-gap); align-items: center;
      padding: var(--bounds-y) var(--bounds-x); }
    .menu .bounds input { padding: calc(var(--field-y) - 1px) calc(var(--field-x) - 1px);
      font-family: "genie JetBrains Mono", "JetBrains Mono", monospace; }
    .menu .bounds .item { width: auto; }
    .menu .range { display: flex; flex: none; gap: var(--range-gap); align-items: center;
      padding: var(--item-y) var(--item-x); color: var(--muted); }
    .menu .range input { padding: calc(var(--range-y) - 1px) calc(var(--range-x) - 1px); }
    .menu .wrong { flex: none; padding: var(--item-y) var(--item-x); color: var(--muted); }
    .menu .wrong:empty { display: none; }
  `;
  let loading = null;
  // The number of requests in work with each server, and the requests that wait for a place.
  const servers = new Map();

  // Gives the bytes of base64 text.
  function decode(text) {
    const clean = text.replace(/\s+/g, '');
    if (typeof Uint8Array.fromBase64 === 'function') {
      return Uint8Array.fromBase64(clean);
    }
    const binary = atob(clean);
    const bytes = new Uint8Array(binary.length);
    for (let index = 0; index < binary.length; index += 1) {
      bytes[index] = binary.charCodeAt(index);
    }
    return bytes;
  }

  // The number of the viewers that the page made. A link names a viewer by its number.
  let made = 0;

  // Gives the part of a link after # that shows a locus in a viewer of the page. The first viewer
  // needs no number.
  function fragment(number, locus) {
    const bare = encodeURIComponent(locus.replace(/,/g, '')).replace(/%3A/g, ':');
    return '#genie' + (number > 1 ? number : '') + '=' + bare;
  }

  // Gives the locus that the address of the page has for a viewer, or null.
  function linked(number) {
    const found = /^#genie(\d*)=(.+)$/.exec(location.hash);
    if (!found || Number(found[1] || 1) !== number) {
      return null;
    }
    try {
      return decodeURIComponent(found[2]);
    } catch {
      return null;
    }
  }

  // Puts text on the clipboard. A page without the clipboard of the browser copies the text from
  // a field that nobody sees.
  async function copy(text) {
    try {
      await navigator.clipboard.writeText(text);
      return;
    } catch {
      const area = document.createElement('textarea');
      area.value = text;
      area.style.cssText = 'position: fixed; opacity: 0';
      document.body.append(area);
      area.select();
      const copied = document.execCommand('copy');
      area.remove();
      if (!copied) {
        throw new Error('The browser did not copy the link.');
      }
    }
  }

  // Gives the bytes of percent-encoded text, as in a data URL without base64.
  function percent(text) {
    return join(
      text.split(/(%[0-9A-Fa-f]{2})/).map((part) =>
        /^%[0-9A-Fa-f]{2}$/.test(part) ? Uint8Array.of(parseInt(part.slice(1), 16)) : encoder.encode(part),
      ),
    );
  }

  // Gives the parts as one array of bytes.
  function join(parts) {
    const bytes = new Uint8Array(parts.reduce((length, part) => length + part.length, 0));
    let at = 0;
    for (const part of parts) {
      bytes.set(part, at);
      at += part.length;
    }
    return bytes;
  }

  // Gives the bytes of data from a page. The data can be bytes, text or a data URL. The module
  // inflates bytes that are gzip.
  function bytesOf(data, what) {
    if (data instanceof Uint8Array) {
      return data;
    }
    if (data instanceof ArrayBuffer) {
      return new Uint8Array(data);
    }
    if (ArrayBuffer.isView(data)) {
      return new Uint8Array(data.buffer, data.byteOffset, data.byteLength);
    }
    if (typeof data === 'string') {
      if (!data.startsWith('data:')) {
        return encoder.encode(data);
      }
      const comma = data.indexOf(',');
      if (comma < 0) {
        throw new Error('The data URL of ' + what + ' has no comma.');
      }
      const body = data.slice(comma + 1);
      return /;base64$/i.test(data.slice(5, comma)) ? decode(body) : percent(body);
    }
    throw new Error('The data of ' + what + ' must be text, bytes or a data URL.');
  }

  // Makes an element with a class and a text.
  function part(tag, name, text) {
    const element = document.createElement(tag);
    if (name) {
      element.className = name;
    }
    if (text != null) {
      element.textContent = text;
    }
    return element;
  }

  // Makes the element of a card from its words, in the look of the cards of the app. A kept card
  // has a button that closes it. A click on an item of a value of a kept card calls the pick
  // function, as in the app. The function gets the label of the field, the item, true for a field
  // of the sample table, and the event.
  function cardOf(look, words, kept, close, pick) {
    const card = part('div', kept ? 'card kept' : 'card');
    if (kept) {
      card.setAttribute('role', 'dialog');
      card.setAttribute('aria-label', words.title);
    }
    card.style.width = (words.fields.length ? look.card.wide : look.card.width) + 'px';
    const heading = part('div', 'heading');
    heading.append(part('span', null, words.title));
    if (kept) {
      const closer = button('close');
      closer.setAttribute('aria-label', 'Close');
      closer.innerHTML = CLOSE;
      closer.addEventListener('click', close);
      heading.append(closer);
    }
    card.append(heading, part('div', 'locus', words.locus));
    words.lines.forEach((line) => card.append(part('div', 'muted', line)));
    words.notes.forEach((line) => card.append(part('div', null, line)));
    if (words.others) {
      card.append(part('div', 'muted', words.others));
    }
    words.fields.forEach(([label, value, sample, items]) => {
      const row = part('div', 'field');
      const cell = part('div', 'value', items && items.length ? null : value);
      if (items && items.length) {
        cell.classList.add('items');
        // Each item but the last has a comma after it. A missing item shows muted and opens no
        // menu.
        items.forEach(([item, picks], index) => {
          const shown = index + 1 < items.length ? item + ',' : item;
          const span = part('span', picks ? 'pick' : 'muted', shown);
          if (picks) {
            span.addEventListener('click', (event) => pick(label, item, sample, event));
            pressable(span);
          }
          cell.append(span);
        });
      }
      row.append(part('div', 'label', label), cell);
      card.append(row);
    });
    if (words.more) {
      card.append(part('div', 'muted', words.more));
    }
    return card;
  }

  // Puts a card next to a point of the window, as the app does. The card goes above the point
  // when it has no room under it.
  function place(look, card, x, y) {
    const { x: across, y: down, edge } = look.card;
    const right = document.documentElement.clientWidth || window.innerWidth;
    const bottom = window.innerHeight;
    const height = card.offsetHeight;
    const left = Math.max(0, Math.min(x + across, right - card.offsetWidth - edge));
    const top = y + down + height > bottom ? Math.max(0, y - height - edge) : y + down;
    card.style.left = left + 'px';
    card.style.top = top + 'px';
  }

  // Gives an element of text the keys of a button. It stays text, so that a reader can select it.
  function pressable(element) {
    element.tabIndex = 0;
    element.setAttribute('role', 'button');
    element.addEventListener('keydown', (event) => {
      if (event.key === 'Enter' || event.key === ' ') {
        event.preventDefault();
        const box = element.getBoundingClientRect();
        const at = { clientX: box.left, clientY: box.bottom };
        element.dispatchEvent(new MouseEvent('click', at));
      }
    });
  }

  // The words of a card for a screen reader.
  function spoken(words) {
    const fields = words.fields.map(([label, value]) => label + ' ' + value);
    return [words.title, words.locus].concat(words.lines, words.notes, fields).join('. ');
  }

  // Makes a button with a class and words.
  function button(name, words) {
    const element = part('button', name, words);
    element.type = 'button';
    return element;
  }

  // Makes the element of a menu from its items, in the look of the menus of the app. A click on
  // an item gives its act. The module decides which texts are numbers.
  function menuOf(words, act, number) {
    const menu = part('div', words.clip ? 'menu clip' : 'menu');
    menu.style.width = words.width + 'px';
    words.items.forEach((item) => {
      if (item.kind === 'choice') {
        const choice = button(item.chosen ? 'item chosen' : 'item', item.words);
        press(choice, item.chosen);
        choice.addEventListener('click', () => act(item.act));
        menu.append(choice);
      } else if (item.kind === 'swatches') {
        const row = part('div', 'swatches');
        item.names.forEach((name, hue) => {
          const swatch = button(hue === item.chosen ? 'swatch chosen' : 'swatch');
          swatch.setAttribute('aria-label', name);
          press(swatch, hue === item.chosen);
          swatch.style.background = 'var(--hue-' + hue + ')';
          swatch.addEventListener('click', () => act({ hue: hue }));
          row.append(swatch);
        });
        menu.append(row);
      } else if (item.kind === 'heading') {
        menu.append(part('div', 'heading', item.words));
      } else if (item.kind === 'rule') {
        const row = part('div', 'rule');
        const remove = button('remove');
        remove.setAttribute('aria-label', 'Remove ' + item.words);
        remove.innerHTML = CLOSE;
        remove.addEventListener('click', () => act(item.act));
        row.append(part('span', null, item.words), remove);
        menu.append(row);
      } else if (item.kind === 'bounds') {
        menu.append(boundsOf(item, act, number));
      } else if (item.kind === 'range') {
        const wrong = part('div', 'wrong');
        wrong.setAttribute('role', 'alert');
        menu.append(rangeOf(item, act), wrong);
      } else if (item.kind === 'separator') {
        const line = part('div', 'separator');
        line.append(part('div'));
        menu.append(line);
      }
    });
    return menu;
  }

  // Informs a screen reader that a button is the chosen one.
  function press(element, chosen) {
    if (chosen) {
      element.setAttribute('aria-pressed', 'true');
    }
  }

  // Moves the focus in a menu with the arrow keys, from an item to the one after or before it.
  function stepMenu(menu, focused, by) {
    const items = Array.from(menu.querySelectorAll('button:enabled, input'));
    const at = items.indexOf(focused);
    const next = at < 0 ? 0 : (at + by + items.length) % items.length;
    if (items.length > 0) {
      items[next].focus();
    }
  }

  // Makes a text field with a hint and a text.
  function field(hint, text) {
    const input = part('input');
    input.type = 'text';
    input.placeholder = hint;
    input.setAttribute('aria-label', hint);
    input.value = text;
    input.spellcheck = false;
    return input;
  }

  // The two fields of the range of a signal, as in the app. Enter sets the range.
  function rangeOf(item, act) {
    const row = part('div', 'range');
    const fields = [field(item.lowest, item.min), field(item.highest, item.max)];
    fields.forEach((input) => {
      input.addEventListener('keydown', (event) => {
        if (event.key === 'Enter') {
          act({ range: fields.map((each) => each.value) });
        }
      });
    });
    row.append(fields[0], part('span', null, item.to), fields[1]);
    return row;
  }

  // A number field with buttons that keep the values of a field that are at least or at most the
  // number, as in the app. The buttons work only when the field holds a number.
  function boundsOf(item, act, number) {
    const row = part('div', 'bounds');
    const input = field(item.hint, item.value);
    const bounds = [['least', item.least], ['most', item.most]].map(([key, words]) => {
      const bound = button('item', words);
      bound.addEventListener('click', () => {
        const add = { label: item.label };
        add[key] = input.value;
        act({ add: add });
      });
      return bound;
    });
    const check = () => {
      const typed = number(input.value);
      bounds.forEach((bound) => {
        bound.disabled = !typed;
      });
    };
    input.addEventListener('input', check);
    check();
    row.append(input, ...bounds);
    return row;
  }

  // Puts a menu at a point of the window, as the app does. A menu goes above the point when it
  // has no room under it. A menu that is taller than the window scrolls from its top edge.
  function placeMenu(look, menu, width, x, y) {
    const { edge, scrollbar } = look.menu;
    const right = document.documentElement.clientWidth || window.innerWidth;
    const bottom = window.innerHeight;
    const room = Math.max(0, bottom - 2 * edge);
    const height = menu.offsetHeight;
    const tall = height > room;
    if (tall) {
      width += scrollbar;
      menu.style.width = width + 'px';
      menu.style.height = room + 'px';
    }
    const left = Math.max(0, Math.min(x, right - width - edge));
    const top = tall ? edge : y + height > bottom ? Math.max(0, y - height) : y;
    menu.style.left = left + 'px';
    menu.style.top = top + 'px';
  }

  // The title and the locus of a card. Two cards with the same title and locus are of the same
  // feature or variant.
  function key(words) {
    return words.title + '\n' + words.locus;
  }

  // Gives the bytes of the module. The base64 copy from genie-wasm.js comes first, then a copy
  // in an element with the id genie-wasm. Else the script fetches genie.wasm from the address in
  // options.wasm, or from its own folder.
  function bytes(options) {
    if (typeof window.genieWasm === 'string') {
      return Promise.resolve(decode(window.genieWasm));
    }
    const copy = document.getElementById('genie-wasm');
    if (copy && copy.textContent.trim()) {
      return Promise.resolve(decode(copy.textContent));
    }
    const wanted = options && options.wasm;
    if (location.protocol === 'file:' && !wanted) {
      return Promise.reject(new Error(FILE_PAGE));
    }
    const address = wanted || new URL('genie.wasm', here || location.href).href;
    return fetch(address).then((response) => {
      if (!response.ok) {
        const status = 'The server answered ' + response.status + '.';
        throw new Error('genie.wasm did not load from ' + address + '. ' + status);
      }
      return response.arrayBuffer();
    });
  }

  // The loaded module. A call writes its input into the inbox of the module, and the answer is
  // in the outbox.
  class Module {
    constructor(instance) {
      this.calls = instance.exports;
      this.widths = new Map();
      this.context = document.createElement('canvas').getContext('2d');
      this.calls.genie_version();
      this.version = this.message();
      // The numbers of the controls and the places of the cards of the app.
      this.calls.genie_look();
      this.look = JSON.parse(this.message());
      // The rules that give the style the sizes and the colors of the app.
      const style = this.look.style;
      this.rules =
        ':host { ' + style.common + ' ' + style.light + ' } :host(.genie-dark) { ' + style.dark + ' }';
    }

    // The bytes of the outbox. They change with the next call.
    answer() {
      const start = this.calls.genie_outbox() >>> 0;
      const length = this.calls.genie_outbox_length() >>> 0;
      return new Uint8Array(this.calls.memory.buffer, start, length);
    }

    // The outbox as text.
    message() {
      return decoder.decode(this.answer());
    }

    // Writes bytes into the inbox for the next call.
    send(bytes) {
      const start = this.calls.genie_inbox(bytes.length) >>> 0;
      new Uint8Array(this.calls.memory.buffer, start, bytes.length).set(bytes);
    }

    // Calls a function of the module on a viewer. A function that fails gives its fault in the
    // outbox, and the call throws it.
    step(name, viewer, ...input) {
      if (!this.calls[name](viewer, ...input)) {
        throw new Error(this.message());
      }
    }

    // Opens a viewer and gives its number.
    open(options, sequence) {
      const json = encoder.encode(JSON.stringify(options));
      this.send(sequence ? join([json, ZERO, sequence]) : json);
      const viewer = this.calls.genie_open();
      if (viewer === 0) {
        throw new Error(this.message());
      }
      return viewer;
    }

    // Adds a track to a viewer.
    add(viewer, options, data) {
      this.send(join([encoder.encode(JSON.stringify(options)), ZERO, data]));
      this.step('genie_add', viewer);
    }

    // Goes on with the files on servers for the view of a viewer. Gives the requests that they
    // need now, and shows if the page has something new to draw.
    load(viewer) {
      this.step('genie_load', viewer);
      return JSON.parse(this.message());
    }

    // Checks if a viewer still needs the answer to a request.
    wanted(viewer, request) {
      return Boolean(this.calls.genie_wanted(viewer, request));
    }

    // Gives a viewer the answer to a request.
    give(viewer, request, answer) {
      this.send(answer.bytes);
      this.step('genie_give', viewer, request, answer.status);
    }

    // Sets the sample table of a viewer.
    samples(viewer, options, data) {
      this.send(join([encoder.encode(JSON.stringify(options)), ZERO, data]));
      this.step('genie_samples', viewer);
    }

    // Gives the card at a point of the last page of a viewer as JSON text. It is null in JSON
    // when no feature or variant is at the point.
    card(viewer, x, y, kept) {
      this.step('genie_card', viewer, x, y, kept);
      return this.message();
    }

    // Gives the place of the track whose name is at a point of the last page of a viewer, or
    // null.
    name(viewer, x, y) {
      this.step('genie_name', viewer, x, y);
      return JSON.parse(this.message());
    }

    // Gives the place of the track whose words for more rows are at a point of the last page of a
    // viewer, or null. After a click, the track shows all its rows.
    more(viewer, x, y, click) {
      this.step('genie_more', viewer, x, y, click);
      return JSON.parse(this.message());
    }

    // Gives the place of the track whose lane is at a height of the last page of a viewer, or
    // null.
    lane(viewer, y) {
      this.step('genie_lane', viewer, y);
      return JSON.parse(this.message());
    }

    // Gives the names of the tracks of a viewer with their boxes on the last page, as JSON text.
    names(viewer) {
      this.step('genie_names', viewer);
      return this.message();
    }

    // Gives an item of a track in view, with its card, or null.
    item(viewer, track, at) {
      this.step('genie_item', viewer, track, at);
      return JSON.parse(this.message());
    }

    // Gives the menu of a track of a viewer, or null.
    menu(viewer, track) {
      this.step('genie_menu', viewer, track);
      return JSON.parse(this.message());
    }

    // Gives the menu of an item of a field in a kept card of a track, or null.
    field(viewer, track, picked) {
      this.send(encoder.encode(JSON.stringify(picked)));
      this.step('genie_field', viewer, track);
      return JSON.parse(this.message());
    }

    // Does the act of an item of a menu on a track of a viewer.
    act(viewer, track, act) {
      this.send(encoder.encode(JSON.stringify(act)));
      this.step('genie_act', viewer, track);
    }

    // Checks if a text is a number, as genie reads the numbers of fields.
    number(text) {
      this.send(encoder.encode(String(text)));
      return Boolean(this.calls.genie_number());
    }

    // Gives the width in pixels of a text in the memory of the module, as the browser shows it.
    measure(start, length, size, face) {
      const text = decoder.decode(new Uint8Array(this.calls.memory.buffer, start >>> 0, length >>> 0));
      const key = face + ' ' + size + ' ' + text;
      let width = this.widths.get(key);
      if (width === undefined) {
        const font = FACES[face] || FACES[0];
        this.context.font = font.weight + ' ' + size + 'px "' + font.family + '"';
        width = this.context.measureText(text).width;
        if (this.widths.size >= WIDTHS) {
          this.widths.clear();
        }
        this.widths.set(key, width);
      }
      return width;
    }

    // Gives the fonts of the module to the browser, and then gives the module. Without the
    // fonts, the viewer shows and measures its text in the fonts of the browser.
    fonts() {
      if (typeof FontFace !== 'function' || !document.fonts) {
        return Promise.resolve(this);
      }
      const faces = FACES.map((face, number) => {
        this.calls.genie_font(number);
        return new FontFace(face.family, this.answer().slice(), { weight: face.weight });
      });
      return Promise.all(faces.map((face) => face.load())).then(
        () => {
          faces.forEach((face) => document.fonts.add(face));
          this.widths.clear();
          return this;
        },
        () => this,
      );
    }
  }

  // Loads the module once and gives it. A load that fails can start again.
  function load(options) {
    if (!loading) {
      let module = null;
      const imports = {
        genie: {
          measure: (start, length, size, face) => module.measure(start, length, size, face),
        },
      };
      loading = bytes(options)
        .then((wasm) => WebAssembly.instantiate(wasm, imports))
        .then((result) => {
          module = new Module(result.instance);
          if (module.version !== VERSION) {
            const versions = 'genie.js ' + VERSION + ' and genie.wasm ' + module.version;
            throw new Error(versions + ' are different versions.');
          }
          return module.fonts();
        });
      loading.catch(() => {
        loading = null;
      });
    }
    return loading;
  }

  // Waits for a place among the requests in work with the server of an address. Gives the
  // function that frees the place.
  function turn(address) {
    let name = '';
    try {
      name = new URL(address, document.baseURI).origin;
    } catch (_) {
      // The browser cannot read the address. The fetch then fails and reports the same.
    }
    const server = servers.get(name) || { busy: 0, queue: [] };
    servers.set(name, server);
    const free = () => {
      const next = server.queue.shift();
      if (next) {
        next(free);
      } else {
        server.busy -= 1;
      }
    };
    if (server.busy < AT_ONCE) {
      server.busy += 1;
      return Promise.resolve(free);
    }
    return new Promise((resolve) => server.queue.push(resolve));
  }

  // Waits for a time in seconds, or until the signal stops the wait.
  function pause(seconds, signal) {
    return new Promise((resolve) => {
      const done = () => {
        clearTimeout(timer);
        signal.removeEventListener('abort', done);
        resolve();
      };
      const timer = setTimeout(done, signal.aborted ? 0 : seconds * 1000);
      signal.addEventListener('abort', done);
    });
  }

  // Gives the bytes of a response, or null when it has more bytes than `most`.
  async function contents(response, most) {
    const reader = response.body.getReader();
    const parts = [];
    let length = Number(response.headers.get('Content-Length')) > most ? Infinity : 0;
    while (length <= most) {
      const { done, value } = await reader.read();
      if (done) {
        return join(parts);
      }
      parts.push(value);
      length += value.length;
    }
    reader.cancel().catch(() => {});
    return null;
  }

  // Sends a request of the module to a server. Gives the status and the bytes of the answer, and
  // the wait in seconds that a busy server asks for. The status is 0 when no answer came, and 413
  // when the answer has too many bytes.
  async function exchange(request, signal) {
    const none = new Uint8Array(0);
    const headers = {};
    if (request.to !== undefined) {
      headers.Range = 'bytes=' + request.from + '-' + (request.to - 1);
    }
    try {
      const response = await fetch(request.url, { headers: headers, signal: signal });
      if (response.status === 200 || response.status === 206) {
        const bytes = await contents(response, request.most);
        return { status: bytes ? response.status : 413, bytes: bytes || none };
      }
      if (response.body) {
        response.body.cancel().catch(() => {});
      }
      const wait = response.headers.get('Retry-After');
      return { status: response.status, bytes: none, wait: wait === null ? NaN : Number(wait) };
    } catch (_) {
      return { status: 0, bytes: none };
    }
  }

  // Reports a fault of its own code to the page, and goes on.
  function report(fault) {
    if (typeof window.reportError === 'function') {
      window.reportError(fault);
    } else {
      setTimeout(() => {
        throw fault;
      });
    }
  }

  // Checks if a theme is dark. A theme is light or dark.
  function darkTheme(theme) {
    if (theme !== 'light' && theme !== 'dark') {
      throw new Error('The theme must be light or dark.');
    }
    return theme === 'dark';
  }

  // Draws an SVG on a canvas of a size in pixels, and gives the canvas as a PNG.
  function rasterize(svg, width, height) {
    const address = URL.createObjectURL(new Blob([svg], { type: 'image/svg+xml' }));
    const image = new Image();
    image.src = address;
    return image
      .decode()
      .then(() => {
        const canvas = document.createElement('canvas');
        canvas.width = width;
        canvas.height = height;
        canvas.getContext('2d').drawImage(image, 0, 0, width, height);
        return new Promise((resolve, reject) => {
          canvas.toBlob((png) => {
            if (png) {
              resolve(png);
            } else {
              reject(new Error('The browser cannot make a PNG of ' + width + ' by ' + height + ' pixels.'));
            }
          }, 'image/png');
        });
      })
      .finally(() => URL.revokeObjectURL(address));
  }

  // The height of the lane of a track before the module is here. A text with one or two features
  // has as many rows, and other features get the three rows of a file on a server.
  function laneHeight(track) {
    if (Number(track.height) > 0) {
      return Math.max(PARTS.least, Number(track.height));
    }
    const file = String(track.type || track.url || track.name || '').toLowerCase();
    const kind = KINDS[file.replace(/[?#].*$/, '').replace(/\.b?gz$/, '').split('.').pop()] || 'features';
    if (kind !== 'features') {
      return LANES[kind];
    }
    const text = typeof track.data === 'string' && !track.data.startsWith('data:') ? track.data : '';
    const lines = text.split('\n').filter((line) => line && !line.startsWith('#')).length;
    const rows = track.mode === 'collapsed' ? 1 : lines || 3;
    return Math.min(LANES.features, rows * BARS.row);
  }

  // The page of a viewer that loads, as an SVG. Each lane has the gray bars of the app. The module
  // has the colors, so until it is here the bars have a light tone of the text of the page.
  function waitingPage(options, width) {
    const parts = [];
    const rect = (x, y, wide, high, radius) => parts.push(
      '<rect x="' + x + '" y="' + y + '" width="' + wide + '" height="' + high + '" rx="' + radius + '"/>');
    let y = 0;
    const part = (height) => {
      y += height;
      rect(0, y - 1, width, 1, 0);
    };
    if (options.caption !== false) {
      part(PARTS.caption);
    }
    part(PARTS.ruler);
    if ([].concat(options.regions || []).length > 0) {
      part(PARTS.bands);
    }
    if (options.reference && options.reference.sequence) {
      part(PARTS.sequence);
    }
    const right = width - BARS.inset;
    for (const track of Array.isArray(options.tracks) ? options.tracks : []) {
      const height = laneHeight(track || {});
      const top = y + (PARTS.lane - 1) / 2 + Math.max(0, (Math.min(height, BARS.row) - BARS.bar) / 2);
      for (let row = 0; row < Math.max(1, Math.floor(height / BARS.row)); row += 1) {
        let x = BARS.inset;
        for (let next = 2 * row; x + BARS.shortest <= right; next += 1) {
          const wide = BAR_WIDTHS[next % BAR_WIDTHS.length];
          rect(x, top + row * BARS.row, Math.min(wide, right - x), BARS.bar, BARS.radius);
          x += wide + BARS.gap;
        }
      }
      part(height + PARTS.lane);
    }
    return '<svg class="waiting" width="' + width + '" height="' + y + '">' + parts.join('') + '</svg>';
  }

  // A viewer in an element of the page. It draws the page of the module in a shadow root, so the
  // styles of the page and of the viewer stay apart.
  class Viewer {
    constructor(element, options) {
      if (!element || typeof element.appendChild !== 'function') {
        throw new Error('genie.mount needs an element of the page.');
      }
      this.options = options;
      this.dark = options.theme === 'dark';
      this.module = null;
      this.number = 0;
      this.width = 0;
      this.waiting = false;
      this.timer = 0;
      this.closed = false;
      this.told = '';
      this.pointers = new Map();
      // The place where the pointer went down, while the press can still be a click.
      this.pressed = null;
      // The hover card and its JSON text, and the kept card and its key.
      this.hovered = null;
      this.shown = 'null';
      this.kept = null;
      this.keptKey = '';
      // The last point of the pointer over the page.
      this.point = null;
      // The requests to servers in work, and what stops them when the viewer closes.
      this.asked = new Set();
      this.stop = new AbortController();
      // The open menu, and the function that puts it at its point. A press outside it closes it.
      this.menu = null;
      this.settle = null;
      this.outside = (event) => {
        if (this.menu && !event.composedPath().includes(this.menu)) {
          this.unmenu();
        }
      };
      made += 1;
      this.place = made;
      this.host = document.createElement('div');
      this.host.className = 'genie-viewer';
      this.host.tabIndex = 0;
      this.host.setAttribute('role', 'application');
      this.host.setAttribute('aria-label', 'Genome browser');
      this.host.setAttribute('aria-description', KEYS);
      if (Number(options.height) > 0) {
        this.host.style.height = Number(options.height) + 'px';
        this.host.style.overflowY = 'auto';
      }
      // A right click on the viewer opens only the menus of genie. The browser shows no menu of its
      // own on the page, the cards and the menus, also while the viewer loads or shows a fault.
      this.host.addEventListener('contextmenu', (event) => event.preventDefault(), true);
      element.appendChild(this.host);
      this.root = this.host.attachShadow({ mode: 'open' });
      this.style = document.createElement('style');
      this.style.textContent = STYLE;
      this.page = document.createElement('div');
      this.hint = document.createElement('div');
      this.hint.className = 'hint';
      // The views of the options, the view that shows from 0, and the bar that steps through them.
      this.views = Array.isArray(options.views) ? options.views : [];
      this.at = 0;
      this.bar = this.views.length > 0 ? this.viewBar() : null;
      // A button on the name of each track, and the JSON text of the names. The last item that the
      // keys went to, and what a screen reader says.
      this.names = document.createElement('div');
      this.named = '';
      this.stepAt = null;
      this.voice = document.createElement('div');
      this.voice.className = 'voice';
      this.voice.setAttribute('aria-live', 'polite');
      // True when the last press was of a key and not of the pointer.
      this.keyed = false;
      this.root.append(this.style, this.page, this.names, this.voice, this.hint);
      if (this.bar) {
        // The module has the sizes of the bar. Until it is here, the bar has a fixed height.
        this.bar.element.style.cssText = 'overflow: hidden; height: ' + (PARTS.caption - 1) + 'px';
        this.root.append(this.bar.element);
        this.stepped();
      }
      this.theme();
      this.page.setAttribute('aria-hidden', 'true');
      this.page.innerHTML = waitingPage(options, this.measured());
      this.ready = load(options).then((module) => this.open(module));
      this.ready.catch((fault) => this.show(fault));
      this.handle = Object.freeze({
        ready: this.ready,
        goto: (locus) => this.ready.then(() => this.goto(locus)),
        view: (number) => this.ready.then(() => this.view(number)),
        locus: () => this.locus(),
        link: () => this.link(),
        setTheme: (theme) => this.setTheme(theme),
        toSvg: (options) => this.ready.then(() => this.svg(options || {})),
        toPng: (options) => this.ready.then(() => this.png(options || {})),
        destroy: () => this.destroy(),
      });
    }

    open(module) {
      if (this.closed) {
        return this.handle;
      }
      this.module = module;
      this.style.textContent = STYLE + module.rules;
      const options = this.options;
      const reference = options.reference;
      this.width = this.measured();
      const opening = {
        width: this.width,
        title: options.title,
        label: options.label,
        caption: options.caption,
        locus: options.locus,
        regions: options.regions,
        views: options.views,
      };
      let sequence = null;
      if (reference && typeof reference === 'object') {
        opening.reference = { name: reference.name, start: reference.start, length: reference.length };
        if (reference.sequence != null) {
          sequence = bytesOf(reference.sequence, 'the reference');
        }
      }
      this.number = module.open(opening, sequence);
      try {
        // The sample table comes first, so that the tracks can name its fields.
        const samples = options.samples;
        if (samples) {
          const named = Object.assign({}, samples, { data: undefined });
          const data = samples.data == null ? new Uint8Array(0) : bytesOf(samples.data, 'the sample table');
          module.samples(this.number, named, data);
        }
        (options.tracks || []).forEach((track, index) => {
          const what = 'track ' + (index + 1);
          // The module gets all the options of the track but its data, which it gets as bytes.
          const named = Object.assign({}, track, { data: undefined });
          module.add(this.number, named, track.data == null ? new Uint8Array(0) : bytesOf(track.data, what));
        });
      } catch (fault) {
        module.calls.genie_close(this.number);
        this.number = 0;
        throw fault;
      }
      this.listen();
      this.paint();
      if (this.bar) {
        this.bar.element.style.cssText = '';
        this.stepped();
      }
      this.follow();
      return this.handle;
    }

    // Shows the locus that the address of the page has for this viewer. A link with a wrong locus
    // leaves the view as it is.
    follow() {
      const locus = linked(this.place);
      if (locus === null || !this.number) {
        return;
      }
      try {
        this.goto(locus);
        this.host.scrollIntoView({ block: 'nearest' });
      } catch (fault) {
        report(fault);
      }
    }

    // The address of the page with the locus of the view. It is empty before the viewer is ready
    // and after it closes.
    link() {
      const locus = this.locus();
      return locus && location.href.replace(/#.*$/, '') + fragment(this.place, locus);
    }

    // Puts the link to the view on the clipboard and shows how it went.
    copyLink() {
      copy(this.link()).then(() => this.tip('Link copied'), (fault) => this.tip(fault.message));
    }

    // The width of the view, from the options or from the element.
    measured() {
      const wanted = Number(this.options.width);
      if (wanted >= 1) {
        return wanted;
      }
      const width = Math.floor(this.host.clientWidth);
      return width >= 1 ? width : 800;
    }

    listen() {
      const host = this.host;
      host.addEventListener('pointerdown', () => { this.keyed = false; }, true);
      host.addEventListener('keydown', () => { this.keyed = true; }, true);
      host.addEventListener('pointerdown', (event) => this.press(event));
      host.addEventListener('pointermove', (event) => this.move(event));
      host.addEventListener('pointerup', (event) => this.release(event));
      host.addEventListener('pointercancel', (event) => this.release(event));
      host.addEventListener('pointerleave', () => this.unhover());
      host.addEventListener('wheel', (event) => this.wheel(event), { passive: false });
      host.addEventListener('dblclick', (event) => this.zoom(this.module.look.zoom, this.x(event)));
      host.addEventListener('keydown', (event) => this.key(event));
      host.addEventListener('contextmenu', (event) => this.context(event));
      host.addEventListener('blur', () => this.ring(true));
      window.addEventListener('hashchange', () => this.follow(), { signal: this.stop.signal });
      if (!(Number(this.options.width) >= 1) && typeof ResizeObserver === 'function') {
        this.observer = new ResizeObserver(() => this.resize());
        this.observer.observe(host);
      }
    }

    // The place of a pointer from the left of the view, in pixels.
    x(event) {
      return event.clientX - this.page.getBoundingClientRect().left;
    }

    press(event) {
      if (event.button !== 0) {
        return;
      }
      this.pointers.set(event.pointerId, event.clientX);
      this.pressed = this.pointers.size === 1 ? { x: event.clientX, y: event.clientY } : null;
      try {
        this.host.setPointerCapture(event.pointerId);
      } catch (_) {
        // A pointer that the browser does not know cannot be captured. The drag still works.
      }
      // A press gives the keys to the viewer without the ring of the keyboard focus, as in the
      // app. The page can draw such a ring, and the style of the element is stronger.
      this.ring(false);
      this.host.focus({ preventScroll: true });
      this.host.classList.add('genie-dragging');
      this.unhover();
    }

    // Shows or hides the ring around the viewer while it has the focus. A blur shows the ring
    // again, for the next focus from the keyboard.
    ring(shown) {
      this.host.style.outline = shown ? '' : 'none';
      this.host.style.boxShadow = shown ? '' : 'none';
    }

    // A pointer that is down drags the view. Else the pointer shows the card under it.
    move(event) {
      if (this.pointers.has(event.pointerId)) {
        this.drag(event);
      } else if (event.pointerType !== 'touch') {
        this.hover(event);
      }
    }

    // Moves the view with one pointer, and zooms it with two, as with two fingers.
    drag(event) {
      const last = this.pointers.get(event.pointerId);
      const now = event.clientX;
      this.pointers.set(event.pointerId, now);
      const start = this.pressed;
      if (start && Math.hypot(now - start.x, event.clientY - start.y) >= CLICK) {
        this.pressed = null;
      }
      if (this.pointers.size === 1) {
        this.pan(now - last);
        return;
      }
      const other = Array.from(this.pointers).find(([id]) => id !== event.pointerId)[1];
      const before = Math.abs(last - other);
      const after = Math.abs(now - other);
      if (before > 1 && after > 1) {
        const left = this.page.getBoundingClientRect().left;
        this.zoom(after / before, (now + other) / 2 - left);
      }
      this.pan((now - last) / 2);
    }

    // A press that did not move is a click. A click on the name of a track opens its menu. A click
    // on the words for more rows shows all rows of the track, and a click elsewhere keeps the card
    // at its point open.
    release(event) {
      if (!this.pointers.delete(event.pointerId)) {
        return;
      }
      const click = this.pressed && event.type === 'pointerup' && this.pointers.size === 0;
      if (this.pointers.size === 0) {
        this.host.classList.remove('genie-dragging');
        this.pressed = null;
      }
      if (!click || !this.number) {
        return;
      }
      const track = this.nameAt(event);
      if (track === null && this.moreAt(event, true)) {
        this.draw();
      } else if (track === null) {
        this.keep(event);
      } else {
        this.showMenu(this.module.menu(this.number, track), track, event.clientX, event.clientY);
      }
    }

    // The card at the point of an event, as JSON text.
    cardAt(event, kept) {
      const box = this.page.getBoundingClientRect();
      return this.module.card(this.number, event.clientX - box.left, event.clientY - box.top, kept);
    }

    // The place of the track whose name is at the point of an event, or null.
    nameAt(event) {
      const box = this.page.getBoundingClientRect();
      return this.module.name(this.number, event.clientX - box.left, event.clientY - box.top);
    }

    // True when the words for more rows of a track are at the point of an event.
    moreAt(event, click) {
      const box = this.page.getBoundingClientRect();
      const [x, y] = [event.clientX - box.left, event.clientY - box.top];
      return this.module.more(this.number, x, y, click) !== null;
    }

    // Shows the card of the feature or the variant under the pointer, as the app does. The kept
    // card of the same feature or variant shows in its place. The name of a track and the words for
    // more rows show no card, and the pointer is a hand there.
    hover(event) {
      this.point = event;
      const named = Boolean(this.number) && (this.nameAt(event) !== null || this.moreAt(event, false));
      this.host.classList.toggle('genie-name', named);
      const text = this.number && !named ? this.cardAt(event, false) : 'null';
      if (text !== this.shown) {
        this.unhover();
        this.shown = text;
        const words = JSON.parse(text);
        if (words && key(words) !== this.keptKey) {
          this.hovered = cardOf(this.module.look, words, false);
          this.root.append(this.hovered);
        }
      }
      if (this.hovered) {
        place(this.module.look, this.hovered, event.clientX, event.clientY);
      }
    }

    unhover() {
      if (this.hovered) {
        this.hovered.remove();
        this.hovered = null;
      }
      this.shown = 'null';
    }

    // Keeps the card at the point of a click open, with all its fields. A click where no card is
    // closes the kept card.
    keep(event) {
      if (!this.number) {
        return;
      }
      const words = JSON.parse(this.cardAt(event, true));
      this.unkeep();
      if (words) {
        this.keepCard(words, event.clientX, event.clientY);
      }
    }

    // Keeps a card open at a point of the window.
    keepCard(words, x, y) {
      const pick = (label, item, sample, click) => {
        const picked = { label: label, item: item, sample: Boolean(sample) };
        const menu = this.module.field(this.number, words.track, picked);
        this.showMenu(menu, words.track, click.clientX, click.clientY);
      };
      const card = cardOf(this.module.look, words, true, () => this.unkeep(), pick);
      // The kept card takes the events on it, so a press on it does not move the view.
      ['pointerdown', 'pointermove', 'pointerup', 'dblclick', 'wheel', 'contextmenu'].forEach((type) => {
        card.addEventListener(type, (inner) => inner.stopPropagation());
      });
      card.addEventListener('pointerenter', () => this.unhover());
      this.kept = card;
      this.keptKey = key(words);
      this.root.append(card);
      place(this.module.look, card, x, y);
      this.unhover();
    }

    // Goes to the next or the previous item of a track in view and keeps its card open. The track
    // is the one whose name has the focus, or the last one, or the first one with items.
    stepItem(by) {
      const names = Array.from(this.names.children);
      const focused = names.indexOf(this.root.activeElement);
      const last = this.stepAt && this.stepAt.locus === this.locus() ? this.stepAt : null;
      const tracks = focused >= 0 ? [focused] : last ? [last.track] : [...names.keys()];
      const track = tracks.find((place) => this.module.item(this.number, place, 0));
      if (track === undefined) {
        this.say('No features in view');
        return;
      }
      const { count } = this.module.item(this.number, track, 0);
      const before = last && last.track === track ? last.at : by > 0 ? -1 : 0;
      const at = (before + by + count) % count;
      const item = this.module.item(this.number, track, at);
      this.stepAt = { track: track, at: at, locus: this.locus() };
      const box = this.page.getBoundingClientRect();
      this.unkeep();
      this.keepCard(item.card, box.left + item.x, box.top + item.y);
      this.say(at + 1 + ' of ' + count + '. ' + spoken(item.card));
    }

    // Gives words to a screen reader.
    say(words) {
      clearTimeout(this.saying);
      this.voice.textContent = words;
    }

    // Puts a button on the name of each track, for the keys and for screen readers. The pointer
    // goes through a button to the page. A button keeps the focus when the page draws again.
    nameTracks() {
      const text = this.module.names(this.number);
      if (text === this.named) {
        return;
      }
      this.named = text;
      const names = JSON.parse(text);
      while (this.names.children.length > names.length) {
        this.names.lastChild.remove();
      }
      names.forEach(([words, left, top, width, height], track) => {
        let name = this.names.children[track];
        if (!name) {
          name = button('name');
          name.setAttribute('aria-haspopup', 'dialog');
          name.addEventListener('click', () => {
            const box = name.getBoundingClientRect();
            this.keyed = true;
            this.showMenu(this.module.menu(this.number, track), track, box.left, box.bottom);
          });
          this.names.append(name);
        }
        name.setAttribute('aria-label', words);
        name.style.cssText =
          'left:' + left + 'px;top:' + top + 'px;width:' + width + 'px;height:' + height + 'px';
      });
    }

    unkeep() {
      if (this.kept) {
        this.kept.remove();
        this.kept = null;
        this.keptKey = '';
      }
      this.shown = 'null';
    }

    // A right click on a lane opens the menu of its track, as in the app. Each menu ends with the
    // link to the view, and at another place of the page the menu has only the link.
    context(event) {
      if (!this.number) {
        return;
      }
      const box = this.page.getBoundingClientRect();
      const track = this.module.lane(this.number, event.clientY - box.top);
      this.unhover();
      const link = { kind: 'choice', words: 'Copy link to this view', act: { copyLink: true } };
      const words = track === null ? null : this.module.menu(this.number, track);
      const items = words ? words.items.concat({ kind: 'separator' }, link) : [link];
      const menu = Object.assign({ width: LINK_WIDTH }, words, { items: items });
      this.showMenu(menu, track, event.clientX, event.clientY);
    }

    // Shows a menu of a track at a point of the window, in the place where the app shows it.
    showMenu(words, track, x, y) {
      this.unmenu();
      if (!words) {
        return;
      }
      const module = this.module;
      const menu = menuOf(words, (act) => this.act(track, act), (text) => module.number(text));
      // The menu takes the events on it, so a press on it does not move the view.
      ['pointerdown', 'pointermove', 'pointerup', 'dblclick', 'wheel', 'contextmenu'].forEach((type) => {
        menu.addEventListener(type, (inner) => inner.stopPropagation());
      });
      menu.addEventListener('pointerenter', () => this.unhover());
      menu.setAttribute('role', 'dialog');
      menu.setAttribute('aria-label', track === null ? 'View' : JSON.parse(this.named)[track][0]);
      this.menu = menu;
      this.opener = this.root.activeElement;
      this.root.append(menu);
      this.settle = () => placeMenu(module.look, menu, words.width, x, y);
      this.settle();
      document.addEventListener('pointerdown', this.outside, true);
      if (this.keyed) {
        stepMenu(menu, null, 0);
      }
    }

    // Closes the menu. The focus goes back to where it was before the menu took it.
    unmenu() {
      if (this.menu) {
        const inside = this.menu.contains(this.root.activeElement);
        this.menu.remove();
        this.menu = null;
        document.removeEventListener('pointerdown', this.outside, true);
        if (inside) {
          this.ring(this.keyed);
          const back = this.opener && this.opener.isConnected ? this.opener : this.host;
          back.focus({ preventScroll: true });
        }
      }
    }

    // Does the act of an item of a menu on a track. An act that changes the filter, the labels or
    // the samples of the track closes the kept card, as in the app. After a range with a wrong
    // number, the menu stays open and shows what its fields need.
    act(track, act) {
      if (act.copyLink) {
        this.unmenu();
        this.copyLink();
        return;
      }
      const wrong = act.range && this.menu ? this.menu.querySelector('.wrong') : null;
      try {
        this.module.act(this.number, track, act);
      } catch (fault) {
        if (wrong) {
          wrong.textContent = fault.message;
          this.settle();
          return;
        }
        this.unmenu();
        report(fault);
        return;
      }
      this.unmenu();
      if (['add', 'remove', 'label', 'group', 'sort', 'color'].some((name) => name in act)) {
        this.unkeep();
      }
      this.draw();
    }

    // Zooms with Ctrl or Cmd, and moves the view when the wheel turns to the side or with Shift.
    // A plain wheel scrolls the page, and the viewer shows a hint.
    wheel(event) {
      const look = this.module.look;
      const lines = event.deltaMode === 1 ? look.line : event.deltaMode === 2 ? this.width : 1;
      if (event.ctrlKey || event.metaKey) {
        event.preventDefault();
        const pixels = event.deltaMode === 0 ? look.line / BROWSER_STEP : lines;
        this.zoom(Math.exp(-event.deltaY * pixels * look.zoomRate), this.x(event));
      } else if (Math.abs(event.deltaX) > Math.abs(event.deltaY)) {
        event.preventDefault();
        this.pan(-event.deltaX * lines);
      } else if (event.shiftKey && event.deltaY !== 0) {
        event.preventDefault();
        this.pan(-event.deltaY * lines);
      } else if (event.deltaY !== 0) {
        this.tip((MAC ? 'Cmd' : 'Ctrl') + '+wheel to zoom');
      }
    }

    key(event) {
      // Keys do not move the view while a menu is open, so the fields of the menu take them.
      // Escape closes the menu.
      if (this.menu) {
        if (event.key === 'Escape') {
          this.unmenu();
        }
        const by = { ArrowDown: 1, ArrowUp: -1 }[event.key];
        if (by) {
          event.preventDefault();
          stepMenu(this.menu, this.root.activeElement, by);
        }
        return;
      }
      if (event.altKey || event.ctrlKey || event.metaKey) {
        return;
      }
      const look = this.module.look;
      const share = event.shiftKey ? look.page : look.step;
      const moves = {
        ArrowLeft: () => this.pan(share * this.width),
        ArrowRight: () => this.pan(-share * this.width),
        '+': () => this.zoom(look.zoom, this.width / 2),
        '=': () => this.zoom(look.zoom, this.width / 2),
        '-': () => this.zoom(1 / look.zoom, this.width / 2),
        _: () => this.zoom(1 / look.zoom, this.width / 2),
        n: () => this.stepItem(1),
        p: () => this.stepItem(-1),
      };
      if (event.key === 'Escape' && this.kept) {
        this.unkeep();
        return;
      }
      const move = moves[event.key];
      if (move) {
        event.preventDefault();
        move();
      }
    }

    // Shows a hint for a short time.
    tip(words) {
      this.hint.textContent = words;
      this.hint.classList.add('shown');
      clearTimeout(this.timer);
      this.timer = setTimeout(() => this.hint.classList.remove('shown'), HINT_TIME);
    }

    pan(pixels) {
      if (this.number && pixels !== 0) {
        this.module.step('genie_pan', this.number, pixels);
        this.draw();
      }
    }

    zoom(factor, at) {
      if (this.number && factor !== 1) {
        this.module.step('genie_zoom', this.number, factor, at);
        this.draw();
      }
    }

    resize() {
      const width = this.measured();
      if (this.number && width !== this.width) {
        this.width = width;
        this.module.step('genie_size', this.number, width);
        this.draw();
      }
    }

    goto(locus) {
      if (!this.number) {
        throw new Error('The viewer is closed.');
      }
      this.module.send(encoder.encode(String(locus)));
      this.module.step('genie_goto', this.number);
      this.unkeep();
      this.draw();
    }

    // The locus of the view, such as chr17:43,044,295-43,125,483. It is empty before the viewer
    // is ready and after it closes.
    locus() {
      if (!this.number) {
        return '';
      }
      this.module.step('genie_locus', this.number);
      return this.module.message();
    }

    setTheme(theme) {
      this.dark = darkTheme(theme);
      this.theme();
      this.draw();
    }

    // Goes on with the files on servers for the view, and sends the requests that they need now.
    // Checks if the page has something new to draw.
    load() {
      const found = this.module.load(this.number);
      for (const request of found.requests) {
        const asked = this.ask(request).catch(report).finally(() => this.asked.delete(asked));
        this.asked.add(asked);
      }
      return found.changed;
    }

    // Sends a request and gives the answer to the module. A request that the page no longer needs
    // when its turn comes is not sent. A busy server gets the request again after a wait.
    async ask(request) {
      let answer = null;
      for (let tries = 1; !answer; tries += 1) {
        const free = await turn(request.url);
        try {
          if (!this.number || !this.module.wanted(this.number, request.number)) {
            return;
          }
          answer = await exchange(request, this.stop.signal);
        } finally {
          free();
        }
        if ((answer.status === 429 || answer.status === 503) && tries < TRIES) {
          const wait = answer.wait >= 0 ? answer.wait : 2 ** tries;
          if (wait <= LONGEST_WAIT) {
            answer = null;
            await pause(wait, this.stop.signal);
          }
        }
      }
      if (this.number) {
        this.module.give(this.number, request.number, answer);
        this.update();
      }
    }

    // Goes on with the files on servers, and draws what is new.
    update() {
      if (this.load()) {
        this.refresh();
      }
    }

    // Gives the SVG of the page with the fonts that it uses. It has the data of the view that
    // comes from servers. The options can name a theme for the picture, and the viewer keeps its
    // own theme.
    async svg(options) {
      const dark = options.theme === undefined ? null : darkTheme(options.theme);
      if (this.number) {
        this.update();
      }
      while (this.asked.size > 0) {
        await Promise.all(this.asked);
      }
      if (!this.number) {
        throw new Error('The viewer is closed.');
      }
      this.module.step('genie_svg', this.number, dark === null ? this.dark : dark);
      return this.module.message();
    }

    // Gives a PNG of the page. The scale is the number of pixels of the PNG for a pixel of the
    // page.
    async png(options) {
      const scale = options.scale === undefined ? SCALE : Number(options.scale);
      if (!(scale > 0) || !Number.isFinite(scale)) {
        throw new Error('The scale must be a number above 0.');
      }
      const svg = await this.svg(options);
      const size = /width="([\d.]+)" height="([\d.]+)"/.exec(svg);
      const width = Math.max(1, Math.round(Number(size[1]) * scale));
      const height = Math.max(1, Math.round(Number(size[2]) * scale));
      return rasterize(svg, width, height);
    }

    theme() {
      this.host.classList.toggle('genie-dark', this.dark);
    }

    // Draws the page after a change of the view or of a track. The hover card goes until the
    // pointer moves again.
    draw() {
      this.unhover();
      this.unmenu();
      this.refresh();
    }

    // Draws the page when the current event ends. Many changes in one event draw once. Browsers
    // send moves of the pointer and of the wheel once a frame, so a drag draws once a frame.
    refresh() {
      if (!this.waiting && this.number) {
        this.waiting = true;
        queueMicrotask(() => this.paint());
      }
    }

    paint() {
      this.waiting = false;
      if (!this.number) {
        return;
      }
      try {
        this.load();
        this.module.step('genie_draw', this.number, this.dark);
        this.page.innerHTML = this.module.message();
        this.page.setAttribute('aria-hidden', 'true');
        this.nameTracks();
        // New data can move the lanes under the pointer. The hover card then follows.
        if (this.hovered) {
          this.hover(this.point);
        }
      } catch (fault) {
        this.show(fault);
        return;
      }
      const locus = this.locus();
      if (locus !== this.told) {
        // The first page needs no voice, and a view that moves reports its last locus.
        clearTimeout(this.saying);
        if (this.told) {
          this.saying = setTimeout(() => this.say(locus), SAY_TIME);
        }
        this.host.setAttribute('aria-label', 'Genome browser, ' + locus);
        this.told = locus;
        if (typeof this.options.onLocus === 'function') {
          try {
            this.options.onLocus(locus);
          } catch (fault) {
            report(fault);
          }
        }
      }
    }

    // The bar under the page with the caption of the view, then Back, the number of the view and
    // Next. The bars of the panels of the app have the same order. Presses, keys and the wheel on
    // the bar stay there, so they do not move the view.
    viewBar() {
      const button = (words, step) => {
        const button = document.createElement('button');
        button.type = 'button';
        button.textContent = words;
        button.addEventListener('click', () => this.stepTo(this.at + step));
        return button;
      };
      const element = document.createElement('div');
      element.className = 'views';
      const back = button('Back', -1);
      const count = document.createElement('span');
      count.className = 'count';
      const next = button('Next', 1);
      const words = document.createElement('span');
      words.className = 'words';
      words.setAttribute('aria-live', 'polite');
      const steps = document.createElement('span');
      steps.className = 'steps';
      steps.append(back, count, next);
      element.append(words, steps);
      for (const type of ['pointerdown', 'dblclick', 'wheel', 'keydown']) {
        element.addEventListener(type, (event) => event.stopPropagation());
      }
      return { element, back, count, next, words };
    }

    // Shows the number and the caption of the view in the bar. Its buttons work when the viewer
    // is ready.
    stepped() {
      const bar = this.bar;
      if (!bar) {
        return;
      }
      const view = this.views[this.at];
      bar.count.textContent = this.at + 1 + ' of ' + this.views.length;
      bar.words.textContent = view && typeof view.caption === 'string' ? view.caption : '';
      bar.back.disabled = !this.number || this.at === 0;
      bar.next.disabled = !this.number || this.at === this.views.length - 1;
    }

    // Shows a view of the options, counted from 0.
    stepTo(index) {
      this.goto(this.views[index].locus);
      this.at = index;
      this.stepped();
    }

    // Shows a view of the options by its number, from 1.
    view(number) {
      const count = this.views.length;
      if (!Number.isInteger(number) || number < 1 || number > count) {
        throw new Error('The viewer has ' + count + (count === 1 ? ' view.' : ' views.'));
      }
      this.stepTo(number - 1);
    }

    // Shows a fault in place of the page.
    show(fault) {
      if (this.closed) {
        return;
      }
      const box = document.createElement('div');
      box.className = 'fault';
      box.setAttribute('role', 'alert');
      box.textContent = fault && fault.message ? fault.message : String(fault);
      this.page.removeAttribute('aria-hidden');
      this.names.replaceChildren();
      this.named = '';
      this.page.replaceChildren(box);
    }

    destroy() {
      if (this.closed) {
        return;
      }
      this.closed = true;
      // A viewer that takes the place of the last one gets its number too, as in a report.
      if (this.place === made) {
        made -= 1;
      }
      this.stop.abort();
      clearTimeout(this.timer);
      clearTimeout(this.saying);
      this.unmenu();
      if (this.observer) {
        this.observer.disconnect();
      }
      if (this.number) {
        this.module.calls.genie_close(this.number);
        this.number = 0;
      }
      this.host.remove();
    }
  }

  // Makes a viewer in an element and gives its handle. The handle can move, change and close
  // the viewer at once. Its steps wait until the viewer is ready.
  function mount(element, options) {
    return new Viewer(element, options || {}).handle;
  }

  window.genie = Object.freeze({ version: VERSION, load: load, mount: mount });
})();
