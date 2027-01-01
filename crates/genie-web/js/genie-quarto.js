// Opens the genie viewers of a Quarto page when they come into view, and gives them the light or
// dark theme of the page. The genie shortcode puts the options of each viewer in a script element
// of the page. The data-genie attribute of that script element names the element of the viewer.
// The words of a span with the class genie and a locus become a link that shows the locus in a
// viewer. In the document, such a span is [exon 11]{.genie locus="chr17:43,091,000-43,095,000"}.
// A span with the number of a view in place of the locus shows that view of the viewer.
(function () {
  'use strict';

  // Viewers open when they are this near to the part of the page that shows.
  const NEAR = '200px 0px';

  // The theme of the page. Quarto gives the body the class quarto-dark in its dark theme.
  function theme() {
    return document.body.classList.contains('quarto-dark') ? 'dark' : 'light';
  }

  // A value of a span of the text. In HTML5, Pandoc writes the value locus of a span as the
  // attribute data-locus.
  function value(span, name) {
    return span.getAttribute('data-' + name) || span.getAttribute(name) || '';
  }

  // The element of the viewer that a link moves. The figure of the link is the id of the element
  // of a viewer, or of an element that holds one. Without a figure, the link moves the last viewer
  // before it, or the first viewer after it if no viewer is before it.
  function target(span, elements) {
    const figure = value(span, 'figure').replace(/^#/, '');
    if (figure) {
      const named = document.getElementById(figure);
      return elements.find((element) => named && named.contains(element)) || null;
    }
    const before = elements.filter(
      (element) => span.compareDocumentPosition(element) & Node.DOCUMENT_POSITION_PRECEDING,
    );
    return before.length > 0 ? before[before.length - 1] : elements[0] || null;
  }

  // Makes the spans of the text with the class genie and a locus or a view into links. A click on
  // a link shows its locus or its view in its viewer. The page scrolls to the viewer if it is not
  // in view. The title of a link is its locus or its view, or the problem after a click.
  function links(elements, open) {
    const less = window.matchMedia('(prefers-reduced-motion: reduce)');
    for (const span of document.querySelectorAll('span.genie')) {
      const locus = value(span, 'locus');
      const view = Number(value(span, 'view'));
      const what = locus || (view ? 'View ' + view : '');
      if (!what) {
        continue;
      }
      const element = target(span, elements);
      if (!element) {
        console.warn('genie: the link "' + span.textContent.trim() + '" has no viewer.');
        continue;
      }
      const link = document.createElement('a');
      link.className = 'genie-link';
      link.href = '#' + element.id;
      link.title = what;
      link.append(...span.childNodes);
      span.append(link);
      link.addEventListener('click', (event) => {
        event.preventDefault();
        const shown = element.closest('figure') || element;
        shown.scrollIntoView({ behavior: less.matches ? 'auto' : 'smooth', block: 'nearest' });
        const viewer = open(element);
        (locus ? viewer.goto(locus) : viewer.view(view)).then(
          () => {
            link.title = what;
          },
          (fault) => {
            link.title = fault.message;
            console.warn('genie: ' + fault.message);
          },
        );
      });
    }
  }

  function start() {
    // The script element of each viewer, by the element of the viewer.
    const scripts = new Map();
    for (const script of document.querySelectorAll('script[data-genie]')) {
      const element = document.getElementById(script.dataset.genie);
      if (element) {
        scripts.set(element, script);
      }
    }
    const elements = Array.from(scripts.keys());
    const viewers = new Map();
    // Opens the viewer of an element once, and gives the viewer. The element of the viewer informs
    // the page about a new locus with a genie-locus event.
    const open = (element) => {
      if (!viewers.has(element)) {
        const options = JSON.parse(scripts.get(element).textContent);
        options.theme = theme();
        options.onLocus = (locus) => {
          element.dispatchEvent(new CustomEvent('genie-locus', { detail: locus, bubbles: true }));
        };
        viewers.set(element, genie.mount(element, options));
      }
      return viewers.get(element);
    };
    if (typeof IntersectionObserver === 'function') {
      const observer = new IntersectionObserver(
        (entries) => {
          for (const entry of entries) {
            if (entry.isIntersecting) {
              observer.unobserve(entry.target);
              open(entry.target);
            }
          }
        },
        { rootMargin: NEAR },
      );
      elements.forEach((element) => observer.observe(element));
    } else {
      elements.forEach((element) => open(element));
    }
    links(elements, open);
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
