//! One web page with a view of genie. It holds the web viewer, its module and the data of the
//! view. So it opens from a file, also without a network.

use std::fmt::Write as _;

use genie_core::Region;
use genie_render::palette::{DARK, LIGHT, Rgba, Tokens};
use genie_render::svg::base64;

/// The module of the web viewer. The release builds have it, and other builds have no bytes.
const MODULE: &[u8] = include_bytes!(concat!(env!("OUT_DIR"), "/viewer.wasm"));
/// The script of the web viewer.
const VIEWER: &str = include_str!("../../genie-web/js/genie.js");
/// The script of the table of a report.
const REPORT: &str = include_str!("../../genie-web/js/genie-report.js");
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

/// The look of a report. The table is over the viewer, and each of them scrolls. The colors are
/// variables, which `colors` gives for the light and the dark theme.
pub(crate) const TABLE: &str = r#"html, body { height: 100%; margin: 0; }
body { display: flex; flex-direction: column; color: var(--text); background: var(--surface);
  font: 12px/1.3 "genie Inter", Inter, "Segoe UI", system-ui, sans-serif; }
header { display: flex; flex: none; align-items: center; gap: 8px; padding: 4px 8px; }
h1 { margin: 0; font-size: 12px; font-weight: 600; }
h1, header .count { white-space: nowrap; }
header .count { color: var(--muted); font-size: 11px; }
header .label { flex: 1; color: var(--muted); font-size: 11px; }
input { box-sizing: border-box; flex: 0 1 180px; min-width: 60px; padding: 3px 8px; border: 1px solid var(--line);
  border-radius: 4px; color: var(--text); background: var(--field); font: inherit; }
.rows { flex: none; max-height: 40vh; overflow: auto; border: solid var(--line);
  border-width: 1px 0; }
.rows:focus-visible, input:focus-visible, th button:focus-visible { outline: 1px solid var(--muted);
  outline-offset: -1px; }
table { min-width: 100%; border-collapse: collapse; font-size: 11px; white-space: nowrap; }
th { position: sticky; top: 0; padding: 0; text-align: left; background: var(--surface); }
th button { width: 100%; padding: 2px 8px; border: 0; color: inherit; background: none;
  font: inherit; font-weight: 600; text-align: left; cursor: pointer; }
th button::after { content: " \25BC"; visibility: hidden; }
th[aria-sort] button::after { visibility: visible; }
th[aria-sort="ascending"] button::after { content: " \25B2"; }
td { max-width: 320px; padding: 2px 8px; overflow: hidden; text-overflow: ellipsis; }
tbody tr { scroll-margin-top: 20px; cursor: pointer; }
tbody tr:hover, th button:hover { background: var(--line); }
tbody tr[aria-selected="true"] { background: var(--chosen); }
.genie-figure { flex: 1; min-height: 0; overflow: auto; }
.fault { padding: 8px; color: var(--muted); }
"#;

/// A row of a report, which is a variant.
#[derive(Debug, Clone, PartialEq)]
pub struct Row {
    pub contig: String,
    /// The bases of the page of the row.
    pub span: Region,
    pub cells: Vec<String>,
    /// The options of the web viewer for the row, or why it has none.
    pub page: Result<String, String>,
}

/// A table of variants with a page of the web viewer for each of them.
#[derive(Debug, Clone, PartialEq)]
pub struct Report {
    pub title: String,
    /// The name of the genome.
    pub label: String,
    pub columns: Vec<String>,
    pub rows: Vec<Row>,
}

/// The web page of a report.
pub fn report(report: &Report) -> Result<String, String> {
    if !has_viewer() {
        return Err(MISSING.to_owned());
    }
    Ok(report_page(report, MODULE))
}

/// A color as CSS writes it.
fn css(color: Rgba) -> String {
    let part = |value: f32| (value * 255.0).round() as u8;
    let (r, g, b) = (part(color.r), part(color.g), part(color.b));
    format!("rgb({r} {g} {b} / {})", color.a)
}

/// The colors of a theme as variables of CSS.
fn colors(tokens: &Tokens) -> String {
    [
        ("text", tokens.text),
        ("muted", tokens.muted),
        ("surface", tokens.surface),
        ("field", tokens.field),
        ("line", tokens.line),
        ("chosen", tokens.accent_soft),
    ]
    .map(|(name, color)| format!("--{name}: {};", css(color)))
    .join(" ")
}

/// The web page of a report with a module of the web viewer.
fn report_page(report: &Report, module: &[u8]) -> String {
    let title = escaped(&report.title);
    let count = match report.rows.len() {
        1 => "1 variant".to_owned(),
        count => format!("{count} variants"),
    };
    let mut page = format!(
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n\
         <meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n\
         <meta name=\"generator\" content=\"genie {version}\">\n<title>{title}</title>\n\
         <style>\n:root {{ color-scheme: light dark; {light} }}\n\
         @media (prefers-color-scheme: dark) {{ :root {{ {dark} }} }}\n{TABLE}</style>\n</head>\n\
         <body>\n<header><h1>{title}</h1><span class=\"count\">{count}</span>\
         <span class=\"label\">{label}</span>\
         <input type=\"search\" placeholder=\"Find in the table\" \
         aria-label=\"Find in the table\"></header>\n\
         <div class=\"rows\" tabindex=\"0\">\n<table role=\"grid\" aria-label=\"Variants\">\n<thead><tr>",
        version = env!("CARGO_PKG_VERSION"),
        light = colors(&LIGHT),
        dark = colors(&DARK),
        label = escaped(&report.label),
    );
    // A write to a string has no faults.
    for column in &report.columns {
        let column = escaped(column);
        let _ = write!(
            page,
            "<th scope=\"col\"><button type=\"button\">{column}</button></th>"
        );
    }
    page.push_str("</tr></thead>\n<tbody>\n");
    for row in &report.rows {
        let _ = write!(
            page,
            "<tr aria-selected=\"false\" data-contig=\"{}\" data-start=\"{}\" data-end=\"{}\">",
            escaped(&row.contig),
            row.span.start() + 1,
            row.span.end(),
        );
        for cell in &row.cells {
            let cell = escaped(cell);
            let _ = write!(page, "<td title=\"{cell}\">{cell}</td>");
        }
        page.push_str("</tr>\n");
    }
    let _ = write!(
        page,
        "</tbody>\n</table>\n</div>\n<div class=\"genie-figure\" id=\"{ID}\"></div>\n"
    );
    for row in &report.rows {
        // In JSON, a < can only be in a string. As \u003c, no text of the options ends the script.
        let (kind, text) = match &row.page {
            Ok(options) => ("json", options.replace('<', "\\u003c")),
            Err(fault) => ("fault", escaped(fault)),
        };
        let _ = writeln!(
            page,
            "<script type=\"application/{kind}\" class=\"page\">{text}</script>"
        );
    }
    let _ = write!(
        page,
        "<script type=\"application/octet-stream\" id=\"genie-wasm\">{module}</script>\n\
         <script>\n{VIEWER}</script>\n<script>\n{REPORT}</script>\n</body>\n</html>\n",
        module = base64(module),
    );
    page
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

    use super::{
        MISSING, REPORT, Report, Row, VIEWER, has_viewer, html, page, report, report_page,
    };
    use genie_core::Region;

    /// The page of a report has the table, and the options or the fault of each row in their order.
    #[test]
    fn reports_hold_a_table_and_the_page_of_each_row() {
        let row = |cell: &str, page| Row {
            contig: "chr1".to_owned(),
            span: Region::between(299, 700),
            cells: vec!["chr1:501".to_owned(), cell.to_owned()],
            page,
        };
        let options = r#"{"title": "</script>"}"#;
        let found = Report {
            title: "calls <1>".to_owned(),
            label: "hg38".to_owned(),
            columns: vec!["Place".to_owned(), "Change".to_owned()],
            rows: vec![
                row("C > G", Ok(options.to_owned())),
                row("A > <DEL>", Err("reads.bam has no data.".to_owned())),
            ],
        };
        let page = report_page(&found, b"\0asm");
        for part in [
            "<title>calls &lt;1&gt;</title>",
            "<span class=\"count\">2 variants</span><span class=\"label\">hg38</span>",
            "<th scope=\"col\"><button type=\"button\">Change</button></th>",
            "<tr aria-selected=\"false\" data-contig=\"chr1\" data-start=\"300\" data-end=\"700\">",
            "<td title=\"A &gt; &lt;DEL&gt;\">A &gt; &lt;DEL&gt;</td></tr>",
            "<script type=\"application/json\" class=\"page\">{\"title\": \"\\u003c/script>\"}</script>",
            "<script type=\"application/fault\" class=\"page\">reads.bam has no data.</script>",
            "--text: rgb(43 43 43 / 1); --muted:",
        ] {
            assert!(page.contains(part), "{part}");
        }
        assert!(page.contains(VIEWER) && page.contains(REPORT));
        assert_eq!(report(&found).is_ok(), has_viewer());
    }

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
