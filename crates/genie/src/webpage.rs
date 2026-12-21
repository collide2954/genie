//! One web page with a view of genie. It holds the web viewer, its module and the data of the
//! view. So it opens from a file, also without a network.

use genie_render::svg::base64;

/// The module of the web viewer. The release builds have it, and other builds have no bytes.
const MODULE: &[u8] = include_bytes!(concat!(env!("OUT_DIR"), "/viewer.wasm"));
/// The script of the web viewer.
const VIEWER: &str = include_str!("../../genie-web/js/genie.js");
/// The id of the element of the viewer in the page.
const ID: &str = "genie-1";
/// The look of the page around the viewer. Its colors are the surfaces of the light and the dark
/// theme, so the page and the viewer have one color.
const STYLE: &str = r"html { color-scheme: light dark; }
body { margin: 8px; background: #ffffff; }
@media (prefers-color-scheme: dark) { body { background: #1f1f1f; } }
";
/// Opens the viewer in the theme of the system of the reader, and follows a change of the theme.
const MOUNT: &str = r"(function () {
  'use strict';
  const dark = window.matchMedia('(prefers-color-scheme: dark)');
  const theme = () => (dark.matches ? 'dark' : 'light');
  const script = document.querySelector('script[data-genie]');
  const options = JSON.parse(script.textContent);
  options.theme = theme();
  const viewer = genie.mount(document.getElementById(script.dataset.genie), options);
  dark.addEventListener('change', () => viewer.setTheme(theme()));
})();
";

/// What genie says when it cannot save web pages.
pub const MISSING: &str = "This build of genie has no web viewer inside, so it cannot save web \
    pages. The release builds have it.";

/// True when genie can save web pages, because the build has the module of the web viewer.
pub fn has_viewer() -> bool {
    !MODULE.is_empty()
}

/// The web page of a view. `options` is the text of the options of the web viewer, with the data
/// of the view in them. `title` is the title of the page in the browser.
pub fn html(options: &str, title: &str) -> Result<String, String> {
    if !has_viewer() {
        return Err(MISSING.to_owned());
    }
    Ok(page(options, title, MODULE))
}

/// The web page of a view with a module of the web viewer.
fn page(options: &str, title: &str, module: &[u8]) -> String {
    // In JSON, a < can only be in a string. As \u003c, no text of the options ends the script.
    let options = options.replace('<', "\\u003c");
    format!(
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n\
         <meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n\
         <meta name=\"generator\" content=\"genie {version}\">\n\
         <title>{title}</title>\n<style>\n{STYLE}</style>\n</head>\n<body>\n\
         <div class=\"genie-figure\" id=\"{ID}\"></div>\n\
         <script type=\"application/json\" data-genie=\"{ID}\">{options}</script>\n\
         <script type=\"application/octet-stream\" id=\"genie-wasm\">{module}</script>\n\
         <script>\n{VIEWER}</script>\n<script>\n{MOUNT}</script>\n</body>\n</html>\n",
        version = env!("CARGO_PKG_VERSION"),
        title = escaped(title),
        module = base64(module),
    )
}

/// Text with the signs that have a meaning in HTML as entities.
fn escaped(text: &str) -> String {
    text.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

#[cfg(test)]
mod tests {
    use genie_formats::json;
    use genie_render::svg::base64;

    use super::{MISSING, VIEWER, has_viewer, html, page};

    /// A web page holds the options of the view, and the module and the script of the web viewer.
    /// No text of the options or of the title ends an element of the page.
    #[test]
    fn web_pages_hold_the_view_and_the_web_viewer() {
        let options = r#"{"title": "TP53 </script><b>", "tracks": []}"#;
        let page = page(options, "TP53 & <b>\"x\"", b"\0asm");
        assert!(page.starts_with("<!DOCTYPE html>\n<html lang=\"en\">\n"));
        assert!(page.contains("<title>TP53 &amp; &lt;b&gt;&quot;x&quot;</title>"));
        assert!(page.contains("<div class=\"genie-figure\" id=\"genie-1\"></div>"));
        let start = "<script type=\"application/json\" data-genie=\"genie-1\">";
        let found = &page[page.find(start).unwrap() + start.len()..];
        let found = &found[..found.find("</script>").unwrap()];
        assert_eq!(json::parse(found).unwrap(), json::parse(options).unwrap());
        let module = base64(b"\0asm");
        let module =
            format!("<script type=\"application/octet-stream\" id=\"genie-wasm\">{module}<");
        assert!(page.contains(&module));
        assert!(page.contains(VIEWER));
        assert_eq!(page.matches("</script>").count(), 4);
        assert!(page.ends_with("</body>\n</html>\n"));
    }

    /// A build without the module of the web viewer says so in place of a page.
    #[test]
    fn builds_without_the_web_viewer_save_no_web_pages() {
        let found = html("{}", "view");
        if has_viewer() {
            assert!(found.is_ok_and(|page| page.contains("id=\"genie-wasm\"")));
        } else {
            assert_eq!(found, Err(MISSING.to_owned()));
        }
    }
}
