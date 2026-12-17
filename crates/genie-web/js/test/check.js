// The checks of a test page of the web viewer. The page calls check.done() at the end, and the
// result shows in <pre id="result">. Its first line is PASS or FAIL, and each check has a line.
window.check = (function () {
  'use strict';

  const lines = [];
  let failed = false;

  function line(name, passed, detail) {
    failed = failed || !passed;
    lines.push((passed ? 'ok ' : 'not ok ') + name + (detail ? ' (' + detail + ')' : ''));
  }

  return {
    equal(name, actual, expected) {
      const passed = actual === expected;
      const got = 'got ' + JSON.stringify(actual);
      line(name, passed, passed ? '' : got + ', want ' + JSON.stringify(expected));
    },
    truthy(name, value, detail) {
      line(name, Boolean(value), value ? '' : detail || String(value));
    },
    fail(name, error) {
      line(name, false, error && error.message ? error.message : String(error));
    },
    done() {
      document.getElementById('result').textContent = (failed ? 'FAIL' : 'PASS') + '\n' + lines.join('\n');
    },
  };
})();
