// The genie web viewer. This script loads the WASM module of genie and gives the genie object.
// It is a plain script and not a JavaScript module, so a page that opens from a file can load it.
(function () {
  'use strict';

  const VERSION = '0.3.1';
  const FILE_PAGE =
    'A page from a file cannot fetch genie.wasm. Load genie-wasm.js before genie.js.';
  const here = document.currentScript ? document.currentScript.src : '';
  const decoder = new TextDecoder();
  const encoder = new TextEncoder();
  const ZERO = Uint8Array.of(0);

  // The fonts of the faces of the module, by their numbers. Only genie uses these families, so
  // the fonts of the page stay as they are. A picture of a page names the fonts as the SVG of
  // the module does.
  const FACES = [
    { family: 'genie Inter', name: 'Inter', weight: '400' },
    { family: 'genie Inter', name: 'Inter', weight: '600' },
    { family: 'genie JetBrains Mono', name: 'JetBrains Mono', weight: '400' },
    { family: 'genie JetBrains Mono', name: 'JetBrains Mono', weight: '700' },
  ];
  // A text of the SVG of the module names its font, then its size, then a weight if it is strong.
  const NAMED = /font-family="(Inter|'JetBrains Mono)[^"]*" font-size="[^"]*"( font-weight="\d+")?/g;
  // The pixels of a PNG for a pixel of the page, as in the images of the app.
  const SCALE = 2;
  // The most widths that the module keeps before it measures again.
  const WIDTHS = 20000;
  // The pixels of a line of the wheel, and the zoom of a pixel of the wheel, as in the app.
  const LINE = 40;
  const ZOOM_RATE = 0.005;
  // A step of the wheel of a browser is 100 pixels, and in the app it is 40.
  const WHEEL_PIXEL = 0.4;
  // The share of the view that an arrow key moves, alone and with Shift, as in the app.
  const STEP = 0.25;
  const PAGE = 1;
  // The zoom of a double click and of the + and - keys, as in the app.
  const ZOOM = 2;
  // How long the hint about the wheel shows, in milliseconds.
  const HINT_TIME = 1500;
  const MAC = /Mac|iPhone|iPad/.test(navigator.platform || navigator.userAgent);
  // The cards of the app are 240 pixels wide, or 320 with fields. A card shows 12 pixels to the
  // right of the pointer and 16 pixels under it, and 4 pixels from the edges of the window.
  const CARD = 240;
  const WIDE_CARD = 320;
  const CARD_X = 12;
  const CARD_Y = 16;
  const EDGE = 4;
  // A press that moves fewer pixels than this is a click.
  const CLICK = 4;
  // The close icon of the app. It has lines on a grid of 24, and it shows 10 pixels wide.
  const CLOSE =
    '<svg width="16" height="16" viewBox="0 0 16 16" aria-hidden="true"><path ' +
    'd="M6 6L18 18M18 6L6 18" transform="translate(3 3) scale(0.4166667)" fill="none" ' +
    'stroke="currentColor" stroke-width="1.75" stroke-linecap="round"/></svg>';

  // The style in the shadow root of a viewer. The SVG of the module names the fonts of the app,
  // and the rules give it the fonts of genie. Rules of CSS win over the attributes of SVG. The
  // colors are the colors of the app.
  const STYLE = `
    :host { display: block; position: relative; overflow: hidden; touch-action: pan-y;
      user-select: none; -webkit-user-select: none; cursor: grab; outline: none;
      --surface: #ffffff; --line: #e5e5e5; --text: #2b2b2b; --muted: #6e6e6e; }
    :host(.genie-dark) { --surface: #1f1f1f; --line: #2b2b2b; --text: #cccccc; --muted: #9d9d9d; }
    :host(.genie-dragging) { cursor: grabbing; }
    :host(:focus-visible) { outline: 1px solid var(--muted); outline-offset: -1px; }
    svg { display: block; }
    [font-family^="Inter"] { font-family: "genie Inter", Inter, sans-serif; }
    [font-family^="'JetBrains"] { font-family: "genie JetBrains Mono", "JetBrains Mono", monospace; }
    .hint { position: absolute; top: 4px; right: 6px; padding: 2px 6px; border-radius: 4px;
      font: 11px "genie Inter", sans-serif; color: var(--text); background: var(--surface);
      border: 1px solid var(--line); opacity: 0; transition: opacity 120ms; pointer-events: none; }
    .hint.shown { opacity: 1; }
    .fault { padding: 8px 10px; font: 12px "genie Inter", sans-serif; color: var(--muted);
      background: var(--surface); border: 1px solid var(--line); white-space: pre-wrap; }
    .card { position: fixed; z-index: 2147483000; box-sizing: border-box; display: flex;
      flex-direction: column; gap: 2px; max-height: calc(100vh - 8px); padding: 5px 7px;
      border: 1px solid var(--line); border-radius: 6px; color: var(--text);
      background: var(--surface); box-shadow: 0 4px 12px rgba(0, 0, 0, 0.18);
      font: 11px/1.3 "genie Inter", Inter, sans-serif; overflow-wrap: anywhere;
      pointer-events: none; cursor: auto; }
    .card.kept { pointer-events: auto; overflow-y: auto; user-select: text;
      -webkit-user-select: text; }
    .card .heading { display: flex; gap: 4px; align-items: center; font-size: 12px;
      font-weight: 600; }
    .card .heading span { flex: 1; min-width: 0; }
    .card .locus { font-family: "genie JetBrains Mono", "JetBrains Mono", monospace; }
    .card .muted, .card .locus, .card .label { color: var(--muted); }
    .card .field { display: flex; gap: 6px; }
    .card .label { flex: none; width: 110px; }
    .card .value { flex: 1; min-width: 0; }
    .card .close { display: grid; place-items: center; flex: none; width: 16px; height: 16px;
      padding: 0; border: 0; border-radius: 6px; color: var(--muted); background: none;
      cursor: pointer; }
    .card .close:hover { color: var(--text); background: var(--line); }
  `;
  let loading = null;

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

  // Gives the base64 text of bytes.
  function encode(bytes) {
    if (typeof bytes.toBase64 === 'function') {
      return bytes.toBase64();
    }
    let binary = '';
    for (let start = 0; start < bytes.length; start += 0x8000) {
      binary += String.fromCharCode.apply(null, bytes.subarray(start, start + 0x8000));
    }
    return btoa(binary);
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
  // has a button that closes it.
  function cardOf(words, kept, close) {
    const card = part('div', kept ? 'card kept' : 'card');
    card.style.width = (words.fields.length ? WIDE_CARD : CARD) + 'px';
    const heading = part('div', 'heading');
    heading.append(part('span', null, words.title));
    if (kept) {
      const button = part('button', 'close');
      button.type = 'button';
      button.setAttribute('aria-label', 'Close');
      button.innerHTML = CLOSE;
      button.addEventListener('click', close);
      heading.append(button);
    }
    card.append(heading, part('div', 'locus', words.locus));
    words.lines.forEach((line) => card.append(part('div', 'muted', line)));
    words.notes.forEach((line) => card.append(part('div', null, line)));
    if (words.others) {
      card.append(part('div', 'muted', words.others));
    }
    words.fields.forEach(([label, value]) => {
      const row = part('div', 'field');
      row.append(part('div', 'label', label), part('div', 'value', value));
      card.append(row);
    });
    if (words.more) {
      card.append(part('div', 'muted', words.more));
    }
    return card;
  }

  // Puts a card next to a point of the window, as the app does. The card goes above the point
  // when it has no room under it.
  function place(card, x, y) {
    const right = document.documentElement.clientWidth || window.innerWidth;
    const bottom = window.innerHeight;
    const height = card.offsetHeight;
    const left = Math.max(0, Math.min(x + CARD_X, right - card.offsetWidth - EDGE));
    const top = y + CARD_Y + height > bottom ? Math.max(0, y - height - EDGE) : y + CARD_Y;
    card.style.left = left + 'px';
    card.style.top = top + 'px';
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

    // Gives the card at a point of the last page of a viewer as JSON text. It is null in JSON
    // when no feature or variant is at the point.
    card(viewer, x, y, kept) {
      this.step('genie_card', viewer, x, y, kept);
      return this.message();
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

    // Gives the font of a face as base64 text, for pictures. The module encodes each font once.
    font(number) {
      if (!this.copies) {
        this.copies = [];
      }
      if (this.copies[number] === undefined) {
        this.calls.genie_font(number);
        this.copies[number] = encode(this.answer());
      }
      return this.copies[number];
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

  // Tells the page about a fault of its own code, and goes on.
  function report(fault) {
    if (typeof window.reportError === 'function') {
      window.reportError(fault);
    } else {
      setTimeout(() => {
        throw fault;
      });
    }
  }

  // Tells if a theme is dark. A theme is light or dark.
  function darkTheme(theme) {
    if (theme !== 'light' && theme !== 'dark') {
      throw new Error('The theme must be light or dark.');
    }
    return theme === 'dark';
  }

  // Gives the SVG of the module with the fonts that its text uses, so other programs show the
  // text in the fonts of genie.
  function withFonts(module, svg) {
    const numbers = new Set();
    for (const [, family, strong] of svg.matchAll(NAMED)) {
      numbers.add((family === 'Inter' ? 0 : 2) + (strong ? 1 : 0));
    }
    const rules = [...numbers].sort().map((number) => {
      const face = FACES[number];
      const source = 'url(data:font/woff;base64,' + module.font(number) + ') format("woff")';
      return '@font-face{font-family:"' + face.name + '";font-weight:' + face.weight + ';src:' + source + '}';
    });
    return svg.replace('>', () => '><defs><style>' + rules.join('') + '</style></defs>');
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
      this.host = document.createElement('div');
      this.host.className = 'genie-viewer';
      this.host.tabIndex = 0;
      if (Number(options.height) > 0) {
        this.host.style.height = Number(options.height) + 'px';
        this.host.style.overflowY = 'auto';
      }
      element.appendChild(this.host);
      this.root = this.host.attachShadow({ mode: 'open' });
      const style = document.createElement('style');
      style.textContent = STYLE;
      this.page = document.createElement('div');
      this.hint = document.createElement('div');
      this.hint.className = 'hint';
      this.hint.textContent = (MAC ? 'Cmd' : 'Ctrl') + '+wheel to zoom';
      this.root.append(style, this.page, this.hint);
      this.theme();
      this.ready = load(options).then((module) => this.open(module));
      this.ready.catch((fault) => this.show(fault));
      this.handle = Object.freeze({
        ready: this.ready,
        goto: (locus) => this.ready.then(() => this.goto(locus)),
        locus: () => this.locus(),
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
      const options = this.options;
      const reference = options.reference;
      this.width = this.measured();
      const opening = {
        width: this.width,
        title: options.title,
        label: options.label,
        caption: options.caption,
        locus: options.locus,
      };
      let sequence = null;
      if (reference && typeof reference === 'object') {
        opening.reference = { name: reference.name, start: reference.start };
        if (reference.sequence != null) {
          sequence = bytesOf(reference.sequence, 'the reference');
        }
      }
      this.number = module.open(opening, sequence);
      try {
        (options.tracks || []).forEach((track, index) => {
          const what = 'track ' + (index + 1);
          const named = {
            name: track.name,
            type: track.type,
            color: track.color,
            fields: track.fields,
            colorBy: track.colorBy,
            colorTable: track.colorTable,
          };
          module.add(this.number, named, track.data == null ? new Uint8Array(0) : bytesOf(track.data, what));
        });
      } catch (fault) {
        module.calls.genie_close(this.number);
        this.number = 0;
        throw fault;
      }
      this.listen();
      this.paint();
      return this.handle;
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
      host.addEventListener('pointerdown', (event) => this.press(event));
      host.addEventListener('pointermove', (event) => this.move(event));
      host.addEventListener('pointerup', (event) => this.release(event));
      host.addEventListener('pointercancel', (event) => this.release(event));
      host.addEventListener('pointerleave', () => this.unhover());
      host.addEventListener('wheel', (event) => this.wheel(event), { passive: false });
      host.addEventListener('dblclick', (event) => this.zoom(ZOOM, this.x(event)));
      host.addEventListener('keydown', (event) => this.key(event));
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
      this.host.focus({ preventScroll: true });
      this.host.classList.add('genie-dragging');
      this.unhover();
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

    // A press that did not move is a click, and it keeps the card at its point open.
    release(event) {
      if (!this.pointers.delete(event.pointerId)) {
        return;
      }
      const click = this.pressed && event.type === 'pointerup' && this.pointers.size === 0;
      if (this.pointers.size === 0) {
        this.host.classList.remove('genie-dragging');
        this.pressed = null;
      }
      if (click) {
        this.keep(event);
      }
    }

    // The card at the point of an event, as JSON text.
    cardAt(event, kept) {
      const box = this.page.getBoundingClientRect();
      return this.module.card(this.number, event.clientX - box.left, event.clientY - box.top, kept);
    }

    // Shows the card of the feature or the variant under the pointer, as the app does. The kept
    // card of the same feature or variant shows in its place.
    hover(event) {
      const text = this.number ? this.cardAt(event, false) : 'null';
      if (text !== this.shown) {
        this.unhover();
        this.shown = text;
        const words = JSON.parse(text);
        if (words && key(words) !== this.keptKey) {
          this.hovered = cardOf(words, false);
          this.root.append(this.hovered);
        }
      }
      if (this.hovered) {
        place(this.hovered, event.clientX, event.clientY);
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
      const text = this.cardAt(event, true);
      this.unkeep();
      const words = JSON.parse(text);
      if (!words) {
        return;
      }
      const card = cardOf(words, true, () => this.unkeep());
      // The kept card takes the events on it, so a press on it does not move the view.
      ['pointerdown', 'pointermove', 'pointerup', 'dblclick', 'wheel'].forEach((type) => {
        card.addEventListener(type, (inner) => inner.stopPropagation());
      });
      card.addEventListener('pointerenter', () => this.unhover());
      this.kept = card;
      this.keptKey = key(words);
      this.root.append(card);
      place(card, event.clientX, event.clientY);
      this.unhover();
    }

    unkeep() {
      if (this.kept) {
        this.kept.remove();
        this.kept = null;
        this.keptKey = '';
      }
      this.shown = 'null';
    }

    // Zooms with Ctrl or Cmd, and moves the view when the wheel turns to the side or with Shift.
    // A plain wheel scrolls the page, and the viewer shows a hint.
    wheel(event) {
      const lines = event.deltaMode === 1 ? LINE : event.deltaMode === 2 ? this.width : 1;
      if (event.ctrlKey || event.metaKey) {
        event.preventDefault();
        const pixels = event.deltaMode === 0 ? WHEEL_PIXEL : lines;
        this.zoom(Math.exp(-event.deltaY * pixels * ZOOM_RATE), this.x(event));
      } else if (Math.abs(event.deltaX) > Math.abs(event.deltaY)) {
        event.preventDefault();
        this.pan(-event.deltaX * lines);
      } else if (event.shiftKey && event.deltaY !== 0) {
        event.preventDefault();
        this.pan(-event.deltaY * lines);
      } else if (event.deltaY !== 0) {
        this.tip();
      }
    }

    key(event) {
      if (event.altKey || event.ctrlKey || event.metaKey) {
        return;
      }
      const share = event.shiftKey ? PAGE : STEP;
      const moves = {
        ArrowLeft: () => this.pan(share * this.width),
        ArrowRight: () => this.pan(-share * this.width),
        '+': () => this.zoom(ZOOM, this.width / 2),
        '=': () => this.zoom(ZOOM, this.width / 2),
        '-': () => this.zoom(1 / ZOOM, this.width / 2),
        _: () => this.zoom(1 / ZOOM, this.width / 2),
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

    // Shows the hint about the wheel for a short time.
    tip() {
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

    // Gives the SVG of the page with the fonts that it uses. The options can name a theme for
    // the picture, and the viewer keeps its own theme.
    svg(options) {
      if (!this.number) {
        throw new Error('The viewer is closed.');
      }
      const dark = options.theme === undefined ? this.dark : darkTheme(options.theme);
      this.module.step('genie_draw', this.number, dark);
      return withFonts(this.module, this.module.message());
    }

    // Gives a PNG of the page. The scale is the number of pixels of the PNG for a pixel of the
    // page.
    png(options) {
      const scale = options.scale === undefined ? SCALE : Number(options.scale);
      if (!(scale > 0) || !Number.isFinite(scale)) {
        throw new Error('The scale must be a number above 0.');
      }
      const svg = this.svg(options);
      const size = /width="([\d.]+)" height="([\d.]+)"/.exec(svg);
      const width = Math.max(1, Math.round(Number(size[1]) * scale));
      const height = Math.max(1, Math.round(Number(size[2]) * scale));
      return rasterize(svg, width, height);
    }

    theme() {
      this.host.classList.toggle('genie-dark', this.dark);
    }

    // Draws the page when the current event ends. Many changes in one event draw once. Browsers
    // send moves of the pointer and of the wheel once a frame, so a drag draws once a frame. The
    // hover card goes until the pointer moves again.
    draw() {
      this.unhover();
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
        this.module.step('genie_draw', this.number, this.dark);
        this.page.innerHTML = this.module.message();
      } catch (fault) {
        this.show(fault);
        return;
      }
      const locus = this.locus();
      if (locus !== this.told) {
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

    // Shows a fault in place of the page.
    show(fault) {
      if (this.closed) {
        return;
      }
      const box = document.createElement('div');
      box.className = 'fault';
      box.textContent = fault && fault.message ? fault.message : String(fault);
      this.page.replaceChildren(box);
    }

    destroy() {
      if (this.closed) {
        return;
      }
      this.closed = true;
      clearTimeout(this.timer);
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
