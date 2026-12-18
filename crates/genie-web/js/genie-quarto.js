// Opens the genie viewers of a Quarto page when they come into view, and gives them the light or
// dark theme of the page. The genie shortcode puts the options of each viewer in a script element
// of the page. The data-genie attribute of that script element names the element of the viewer.
(function () {
  'use strict';

  // Viewers open when they are this near to the part of the page that shows.
  const NEAR = '200px 0px';

  // The theme of the page. Quarto gives the body the class quarto-dark in its dark theme.
  function theme() {
    return document.body.classList.contains('quarto-dark') ? 'dark' : 'light';
  }

  function start() {
    const viewers = [];
    // Opens the viewer of a script element. The element of the viewer tells the page about a
    // new locus with a genie-locus event.
    const open = (script) => {
      const element = document.getElementById(script.dataset.genie);
      if (!element) {
        return;
      }
      const options = JSON.parse(script.textContent);
      options.theme = theme();
      options.onLocus = (locus) => {
        element.dispatchEvent(new CustomEvent('genie-locus', { detail: locus, bubbles: true }));
      };
      viewers.push(genie.mount(element, options));
    };
    const scripts = Array.from(document.querySelectorAll('script[data-genie]'));
    if (typeof IntersectionObserver === 'function') {
      const waiting = new Map();
      const observer = new IntersectionObserver(
        (entries) => {
          for (const entry of entries) {
            if (entry.isIntersecting) {
              observer.unobserve(entry.target);
              open(waiting.get(entry.target));
            }
          }
        },
        { rootMargin: NEAR },
      );
      for (const script of scripts) {
        const element = document.getElementById(script.dataset.genie);
        if (element) {
          waiting.set(element, script);
          observer.observe(element);
        }
      }
    } else {
      scripts.forEach(open);
    }
    new MutationObserver(() => {
      viewers.forEach((viewer) => viewer.setTheme(theme()));
    }).observe(document.body, { attributes: true, attributeFilter: ['class'] });
  }

  if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', start);
  } else {
    start();
  }
})();
