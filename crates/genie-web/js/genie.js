// The genie web viewer. This script loads the WASM module of genie and gives the genie object.
// It is a plain script and not a JavaScript module, so a page that opens from a file can load it.
(function () {
  'use strict';

  const VERSION = '0.3.1';
  const FILE_PAGE =
    'A page from a file cannot fetch genie.wasm. Load genie-wasm.js before genie.js.';
  const here = document.currentScript ? document.currentScript.src : '';
  const decoder = new TextDecoder();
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
      this.version = this.text(this.calls.genie_version);
    }

    // The bytes of the outbox. They change with the next call.
    answer() {
      const start = this.calls.genie_outbox() >>> 0;
      const length = this.calls.genie_outbox_length() >>> 0;
      return new Uint8Array(this.calls.memory.buffer, start, length);
    }

    // Calls a function of the module and gives its answer as text.
    text(call, ...input) {
      call(...input);
      return decoder.decode(this.answer());
    }

    // Writes bytes into the inbox for the next call.
    send(bytes) {
      const start = this.calls.genie_inbox(bytes.length) >>> 0;
      new Uint8Array(this.calls.memory.buffer, start, bytes.length).set(bytes);
    }
  }

  // Loads the module once and gives it. A load that fails can start again.
  function load(options) {
    if (!loading) {
      loading = bytes(options)
        .then((wasm) => WebAssembly.instantiate(wasm, {}))
        .then((result) => {
          const module = new Module(result.instance);
          if (module.version !== VERSION) {
            const versions = 'genie.js ' + VERSION + ' and genie.wasm ' + module.version;
            throw new Error(versions + ' are different versions.');
          }
          return module;
        });
      loading.catch(() => {
        loading = null;
      });
    }
    return loading;
  }

  window.genie = Object.freeze({ version: VERSION, load: load });
})();
