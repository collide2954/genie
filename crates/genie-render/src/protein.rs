//! The scene of a protein. Its variants stand on it as pins with the color of their effect, and its
//! domains are under it.

use genie_core::protein::Kind;
use genie_core::{Hue, Region, grouped};

use crate::rows::pack;
use crate::scene::{Align, Font, Paint, Primitive};

/// The space at the two ends of the protein, which has room for half a pin and its number.
const SIDE: f32 = 16.0;
/// The size of the head of a pin, and the space from one head to the next.
const HEAD: f32 = 8.0;
const STEP: f32 = 10.0;
const STEM: f32 = 12.0;
/// The most heads over each other. Pins without room for one more share the highest place.
const MOST: usize = 12;
const TOP: f32 = 8.0;
/// The height of the protein, and of a domain with the space under it.
const BAR: f32 = 6.0;
const DOMAIN: f32 = 15.0;
const UNDER: f32 = 2.0;
/// The space over the domains and over the numbers.
const GAP: f32 = 6.0;
const LABEL: f32 = 10.0;
/// The width of a letter as a part of the size of its text.
const GLYPH: f32 = 0.6;
/// The least space from one number of the axis to the next.
const TICKS: f32 = 70.0;

/// A domain of the protein, with its first and its last amino acid from 1.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Domain {
    pub first: u64,
    pub last: u64,
    pub name: String,
    pub color: Option<[u8; 3]>,
}

/// A variant at an amino acid, from 1.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Site {
    pub at: u64,
    pub kind: Kind,
    pub name: String,
}

/// What the scene shows. The sites go in the order of their places.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Protein {
    /// The number of amino acids.
    pub length: u64,
    /// The amino acids before each splice of the transcript. A codon can have a splice in it.
    pub splices: Vec<f32>,
    pub domains: Vec<Domain>,
    pub sites: Vec<Site>,
    /// The first and the last amino acid that the tracks show.
    pub view: Option<(u64, u64)>,
}

/// A part of the scene under the pointer, with its place in the lists of the protein.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Hit {
    Site(usize),
    Domain(usize),
}

pub fn paint(kind: Kind) -> Paint {
    match kind {
        Kind::Truncating => Paint::Hue(Hue::Vermillion),
        Kind::Ends => Paint::Hue(Hue::Green),
        Kind::Splice => Paint::Hue(Hue::Orange),
        Kind::InFrame => Paint::Hue(Hue::Purple),
        Kind::Missense => Paint::Hue(Hue::Blue),
        Kind::Synonymous => Paint::Muted,
    }
}

/// The places of the parts of a protein in a scene of a width.
struct Layout {
    width: f32,
    length: f32,
    /// The left edge and the row of each site, from 0 for the lowest row.
    sites: Vec<(f32, usize)>,
    /// The row of each domain.
    domains: Vec<usize>,
    /// The top of the protein, of the domains and of the numbers.
    bar: f32,
    under: f32,
    axis: f32,
}

impl Layout {
    fn of(protein: &Protein, width: f32) -> Self {
        let mut layout = Self {
            width,
            length: protein.length.max(1) as f32,
            sites: Vec::with_capacity(protein.sites.len()),
            domains: pack(
                &protein.domains,
                |domain| Region::between(domain.first.saturating_sub(1), domain.last),
                0,
            ),
            bar: 0.0,
            under: 0.0,
            axis: 0.0,
        };
        let mut ends = [f32::NEG_INFINITY; MOST];
        let mut rows = 0;
        for site in &protein.sites {
            let x = layout.x(site.at as f32 - 0.5);
            let free = ends.iter().position(|end| end + STEP <= x + 0.01);
            let row = free.unwrap_or(MOST - 1);
            ends[row] = x;
            rows = rows.max(row + 1);
            layout.sites.push((x, row));
        }
        layout.bar = TOP + rows.max(1) as f32 * STEP + STEM - HEAD / 2.0;
        layout.under = layout.bar + BAR + GAP;
        let lanes = layout.domains.iter().max().map_or(0, |most| most + 1);
        layout.axis = layout.under + lanes as f32 * (DOMAIN + UNDER);
        layout
    }

    /// The place after a number of amino acids.
    fn x(&self, aminos: f32) -> f32 {
        SIDE + aminos / self.length * (self.width - 2.0 * SIDE)
    }

    /// The middle of the head of a pin in a row.
    fn head(&self, row: usize) -> f32 {
        self.bar - STEM - row as f32 * STEP
    }

    /// The left edge, the top and the width of a domain.
    fn domain(&self, domain: &Domain, row: usize) -> (f32, f32, f32) {
        let left = self.x(domain.first.saturating_sub(1) as f32);
        let top = self.under + row as f32 * (DOMAIN + UNDER);
        (left, top, (self.x(domain.last as f32) - left).max(2.0))
    }

    /// Whether the name of a site has room at the right of its head. Pins that stand in the way are
    /// the later ones of the same row, and the ones of a higher row whose stem is there.
    fn has_room(&self, site: usize, wide: f32) -> bool {
        let (x, row) = self.sites[site];
        let end = x + HEAD + wide;
        let mut after = self.sites[site + 1..].iter();
        let near = after
            .by_ref()
            .take_while(|(other, _)| other - HEAD / 2.0 <= end);
        let blocks = |(other, higher): &(f32, usize)| {
            *higher == row || *higher > row && *other > x + HEAD / 2.0
        };
        end <= self.width && !near.into_iter().any(blocks)
    }
}

fn wide(name: &str) -> f32 {
    name.chars().count() as f32 * LABEL * GLYPH
}

fn label(content: String, (x, y): (f32, f32), paint: Paint, align: Align) -> Primitive {
    Primitive::Text {
        x,
        y,
        content: content.into(),
        size: LABEL,
        paint,
        font: Font::Ui,
        align,
    }
}

fn rect((x, y): (f32, f32), (width, height): (f32, f32), paint: Paint) -> Primitive {
    Primitive::Rect {
        x,
        y,
        width,
        height,
        paint,
    }
}

/// The step of the numbers of the axis, which is 1, 2 or 5 times a power of ten.
fn step(length: f32, width: f32) -> u64 {
    let least = f64::from(length * TICKS / width.max(1.0));
    let mut ten = 1;
    loop {
        for step in [ten, 2 * ten, 5 * ten] {
            if step as f64 >= least {
                return step;
            }
        }
        ten *= 10;
    }
}

fn axis(scene: &mut Vec<Primitive>, layout: &Layout, length: u64) {
    let y = layout.axis + GAP + LABEL / 2.0;
    let end = layout.width - SIDE;
    let step = step(layout.length, layout.width - 2.0 * SIDE);
    let last = format!("{} aa", grouped(length));
    let room = end - wide(&last) - GAP;
    let mut at = 1;
    while at < length {
        let x = layout.x(at as f32 - 0.5);
        let words = grouped(at);
        if x + wide(&words) / 2.0 <= room {
            scene.push(label(words, (x, y), Paint::Muted, Align::Center));
        }
        at = if at == 1 && step > 1 { step } else { at + step };
    }
    scene.push(label(last, (end, y), Paint::Muted, Align::End));
}

/// The name of a domain in a number of letters. A long name first goes without its accession. A
/// box with room for less than four letters has no name.
fn cut(name: &str, letters: usize) -> Option<String> {
    let bare = name.rsplit_once(" (").map_or(name, |(bare, _)| bare);
    let fits = |name: &&str| name.chars().count() <= letters;
    if let Some(name) = [name, bare].into_iter().find(fits) {
        return Some(name.to_owned());
    }
    (letters >= 4).then(|| {
        let start: String = bare.chars().take(letters - 1).collect();
        format!("{}…", start.trim_end())
    })
}

fn domains(scene: &mut Vec<Primitive>, protein: &Protein, layout: &Layout, chosen: Option<Hit>) {
    for (index, (domain, row)) in protein.domains.iter().zip(&layout.domains).enumerate() {
        let (left, top, width) = layout.domain(domain, *row);
        let paint = if chosen == Some(Hit::Domain(index)) {
            Paint::Selection
        } else {
            Paint::Line
        };
        scene.push(rect((left, top), (width, DOMAIN), paint));
        if let Some(color) = domain.color {
            scene.push(rect((left, top), (2.0, DOMAIN), Paint::Rgb(color)));
        }
        let letters = ((width - 10.0) / (LABEL * GLYPH)).max(0.0) as usize;
        let Some(name) = cut(&domain.name, letters) else {
            continue;
        };
        let at = (left + 6.0, top + DOMAIN / 2.0);
        scene.push(label(name, at, Paint::Text, Align::Start));
    }
}

/// The pins of the variants. The gravest ones are over the others, and their names come first. A
/// synonymous variant has no name, because it does not change the protein.
fn pins(scene: &mut Vec<Primitive>, protein: &Protein, layout: &Layout, chosen: Option<Hit>) {
    let of = |kind: Kind| {
        let sites = protein.sites.iter().enumerate();
        sites.filter(move |(_, site)| site.kind == kind)
    };
    for (index, _) in protein.sites.iter().enumerate() {
        let (x, row) = layout.sites[index];
        let top = layout.head(row);
        let stem = (1.0, layout.bar - top);
        scene.push(rect((x - 0.5, top), stem, Paint::Coverage));
    }
    for kind in Kind::ALL.into_iter().rev() {
        for (index, _) in of(kind) {
            let (x, row) = layout.sites[index];
            let at = (x, layout.head(row));
            let mut dot = |width, paint| {
                scene.push(Primitive::Line {
                    from: at,
                    to: at,
                    width,
                    paint,
                });
            };
            if chosen == Some(Hit::Site(index)) {
                dot(HEAD + 3.0, Paint::Text);
            }
            dot(HEAD, paint(kind));
        }
    }
    for kind in Kind::ALL
        .into_iter()
        .filter(|kind| *kind != Kind::Synonymous)
    {
        for (index, site) in of(kind) {
            if layout.has_room(index, wide(&site.name)) {
                let (x, row) = layout.sites[index];
                let at = (x + HEAD / 2.0 + 3.0, layout.head(row));
                scene.push(label(site.name.clone(), at, Paint::Text, Align::Start));
            }
        }
    }
}

/// The scene of a protein in a width, with the part under the pointer in a stronger color, and the
/// height of the scene.
pub fn scene(protein: &Protein, width: f32, chosen: Option<Hit>) -> (Vec<Primitive>, f32) {
    let layout = Layout::of(protein, width);
    let height = layout.axis + GAP + LABEL + GAP;
    let mut scene = Vec::new();
    if let Some((first, last)) = protein.view {
        let left = layout.x(first.saturating_sub(1) as f32);
        let wide = (layout.x(last as f32) - left).max(2.0);
        scene.push(rect((left, 0.0), (wide, layout.axis), Paint::Selection));
    }
    let long = width - 2.0 * SIDE;
    scene.push(rect((SIDE, layout.bar), (long, BAR), Paint::Coverage));
    for splice in &protein.splices {
        let x = layout.x(*splice);
        let mark = (1.0, BAR + 4.0);
        scene.push(rect((x - 0.5, layout.bar - 2.0), mark, Paint::Text));
    }
    domains(&mut scene, protein, &layout, chosen);
    pins(&mut scene, protein, &layout, chosen);
    axis(&mut scene, &layout, protein.length);
    (scene, height)
}

/// The variant or the domain at a place of the scene. The gravest variant comes first.
pub fn hit(protein: &Protein, width: f32, (x, y): (f32, f32)) -> Option<Hit> {
    let layout = Layout::of(protein, width);
    let near = |index: &usize| {
        let (at, row) = layout.sites[*index];
        let away = (x - at).hypot(y - layout.head(row));
        away <= HEAD / 2.0 + 1.5
    };
    let site = (0..protein.sites.len())
        .filter(near)
        .min_by_key(|index| protein.sites[*index].kind);
    site.map(Hit::Site).or_else(|| {
        let boxes = protein.domains.iter().zip(&layout.domains);
        let at = boxes.enumerate().find(|(_, (domain, row))| {
            let (left, top, wide) = layout.domain(domain, **row);
            (left..=left + wide).contains(&x) && (top..=top + DOMAIN).contains(&y)
        });
        at.map(|(index, _)| Hit::Domain(index))
    })
}

#[cfg(test)]
mod tests {
    use genie_core::protein::Kind;

    use super::{BAR, HEAD, Hit, MOST, Protein, SIDE, STEP, hit, paint, scene, step};
    use super::{Domain, Site};
    use crate::scene::{Paint, Primitive};

    const WIDTH: f32 = 432.0;

    fn site(at: u64, kind: Kind, name: &str) -> Site {
        Site {
            at,
            kind,
            name: name.to_owned(),
        }
    }

    fn domain(first: u64, last: u64, name: &str) -> Domain {
        Domain {
            first,
            last,
            name: name.to_owned(),
            color: None,
        }
    }

    /// A protein of 400 amino acids, with one pixel for each.
    fn protein() -> Protein {
        Protein {
            length: 400,
            splices: vec![100.0],
            domains: vec![domain(95, 289, "P53 (PF00870)"), domain(120, 130, "Small")],
            sites: vec![
                site(20, Kind::Synonymous, "P20="),
                site(248, Kind::Missense, "R248W"),
                site(248, Kind::Truncating, "R248fs"),
                site(300, Kind::Missense, "A300V"),
            ],
            view: Some((90, 110)),
        }
    }

    fn dots(found: &[Primitive]) -> Vec<(f32, f32, Paint)> {
        let dot = |primitive: &Primitive| match primitive {
            Primitive::Line { from, paint, .. } => Some((from.0, from.1, *paint)),
            _ => None,
        };
        found.iter().filter_map(dot).collect()
    }

    fn texts(found: &[Primitive]) -> Vec<(String, f32, f32)> {
        let text = |primitive: &Primitive| match primitive {
            Primitive::Text { content, x, y, .. } => Some((content.to_string(), *x, *y)),
            _ => None,
        };
        found.iter().filter_map(text).collect()
    }

    /// Pins stand at the middle of their amino acid. Two pins at one place stand over each other,
    /// and the gravest one comes last, so it is over the others.
    #[test]
    fn pins_stand_at_their_amino_acid() {
        let (found, height) = scene(&protein(), WIDTH, None);
        let dots = dots(&found);
        assert_eq!(dots.len(), 4);
        let (x, y, color) = dots[0];
        assert_eq!((x, color), (SIDE + 19.5, Paint::Muted));
        let same: Vec<&(f32, f32, Paint)> = dots
            .iter()
            .filter(|(x, ..)| (*x - (SIDE + 247.5)).abs() < 0.01)
            .collect();
        assert_eq!(same.len(), 2);
        assert!(
            (same[0].1 - y).abs() < 0.01,
            "the first pin is in the lowest row"
        );
        assert!((same[0].1 - same[1].1 - STEP).abs() < 0.01);
        assert_eq!(dots[3].2, paint(Kind::Truncating));
        assert!(found.iter().all(|part| part.anchor() < height));
    }

    /// A name shows at the right of its pin when no pin of its row or of a higher row is there.
    #[test]
    fn names_show_where_they_have_room() {
        let names = |sites: Vec<Site>| -> Vec<String> {
            let protein = Protein {
                sites,
                domains: Vec::new(),
                ..protein()
            };
            let (found, _) = scene(&protein, WIDTH, None);
            let named = texts(&found).into_iter().map(|(name, ..)| name);
            named.filter(|name| name.starts_with('R')).collect()
        };
        let pin = |at, name| site(at, Kind::Missense, name);
        assert_eq!(
            names(vec![pin(10, "R10W"), pin(90, "R90W")]),
            ["R10W", "R90W"]
        );
        assert_eq!(names(vec![pin(10, "R10W"), pin(30, "R30W")]), ["R30W"]);
        // The second pin has no room in the lowest row, so its stem starts there and its head is
        // over the first one. The name of the first one is at the right of the stem.
        assert_eq!(
            names(vec![pin(10, "R10W"), pin(10, "R10L")]),
            ["R10W", "R10L"]
        );
        assert_eq!(
            names(vec![pin(398, "R398W")]),
            [""; 0],
            "no room at the end"
        );
        let silent = site(10, Kind::Synonymous, "R10=");
        assert_eq!(names(vec![silent]), [""; 0]);
    }

    /// The names of domains are cut to fit, and a small domain has none.
    #[test]
    fn domains_go_under_the_protein() {
        let (found, _) = scene(&protein(), WIDTH, None);
        let texts = texts(&found);
        let place = |words: &str| texts.iter().find(|(name, ..)| name == words).cloned();
        let (_, x, _) = place("P53 (PF00870)").unwrap();
        assert!((x - (SIDE + 94.0 + 6.0)).abs() < 0.01);
        assert_eq!(place("Small"), None);
        let narrow = Protein {
            domains: vec![domain(1, 60, "A domain with a long name")],
            ..protein()
        };
        let (found, _) = scene(&narrow, WIDTH, None);
        let texts = super::tests::texts(&found);
        assert!(
            texts.iter().any(|(name, ..)| name == "A domai…"),
            "{texts:?}"
        );
    }

    #[test]
    fn long_names_lose_their_accession_first() {
        for (letters, name) in [
            (40, Some("P53_TAD (PF08563)")),
            (17, Some("P53_TAD (PF08563)")),
            (16, Some("P53_TAD")),
            (7, Some("P53_TAD")),
            (6, Some("P53_T…")),
            (4, Some("P53…")),
            (3, None),
        ] {
            let found = super::cut("P53_TAD (PF08563)", letters);
            assert_eq!(found.as_deref(), name, "{letters}");
        }
        assert_eq!(super::cut("SH2", 3).as_deref(), Some("SH2"));
    }

    /// The splices, the part in view and the numbers have the scale of the protein.
    #[test]
    fn the_axis_counts_amino_acids() {
        let (found, _) = scene(&protein(), WIDTH, None);
        let rects: Vec<(f32, f32, Paint)> = found
            .iter()
            .filter_map(|part| match part {
                Primitive::Rect {
                    x, width, paint, ..
                } => Some((*x, *width, *paint)),
                _ => None,
            })
            .collect();
        assert_eq!(rects[0], (SIDE + 89.0, 21.0, Paint::Selection));
        assert_eq!(rects[1], (SIDE, 400.0, Paint::Coverage));
        assert_eq!(rects[2], (SIDE + 99.5, 1.0, Paint::Text));
        let numbers: Vec<String> = texts(&found)
            .into_iter()
            .map(|(words, ..)| words)
            .filter(|words| words.starts_with(|letter: char| letter.is_ascii_digit()))
            .collect();
        assert_eq!(numbers, ["1", "100", "200", "300", "400 aa"]);
        assert_eq!(step(400.0, 400.0), 100);
        assert_eq!(step(34_350.0, 1_000.0), 5_000);
        assert_eq!(step(10.0, 1_000.0), 1);
    }

    #[test]
    fn the_pointer_finds_the_gravest_pin_then_the_domain() {
        let protein = protein();
        let (found, _) = scene(&protein, WIDTH, None);
        for (x, y, color) in dots(&found) {
            let Some(Hit::Site(index)) = hit(&protein, WIDTH, (x + 1.0, y - 1.0)) else {
                panic!("a pin is at {x}, {y}");
            };
            assert_eq!(paint(protein.sites[index].kind), color);
            assert_eq!(hit(&protein, WIDTH, (x, y - HEAD * 3.0)), None);
        }
        let texts = texts(&found);
        let (_, x, y) = texts
            .iter()
            .find(|(name, ..)| name.starts_with("P53"))
            .unwrap();
        assert_eq!(hit(&protein, WIDTH, (*x, *y)), Some(Hit::Domain(0)));
        assert_eq!(
            hit(&protein, WIDTH, (*x + 25.0, *y + 17.0)),
            Some(Hit::Domain(1))
        );
        assert_eq!(hit(&protein, WIDTH, (SIDE + 350.0, *y)), None);
        // The chosen part has a stronger color.
        let (chosen, _) = scene(&protein, WIDTH, Some(Hit::Site(3)));
        assert_eq!(chosen.len(), found.len() + 1);
        assert_ne!(scene(&protein, WIDTH, Some(Hit::Domain(0))).0, found);
    }

    /// Many variants at one amino acid stay in the scene. The ones without a row of their own share
    /// the highest row.
    #[test]
    fn the_rows_of_pins_have_a_limit() {
        let many = Protein {
            sites: (0..40)
                .map(|_| site(200, Kind::Missense, "A200V"))
                .collect(),
            ..protein()
        };
        let (found, height) = scene(&many, WIDTH, None);
        let mut heights: Vec<f32> = dots(&found).into_iter().map(|(_, y, _)| y).collect();
        heights.dedup();
        assert_eq!(heights.len(), MOST);
        // The names in the highest row would lie over each other, so only its last pin has one.
        let named = |sites: Vec<Site>| -> Vec<String> {
            let many = Protein {
                sites,
                domains: Vec::new(),
                ..protein()
            };
            let texts = texts(&scene(&many, WIDTH, None).0).into_iter();
            let names = texts.map(|(name, ..)| name);
            names.filter(|name| name.starts_with('A')).collect()
        };
        assert_eq!(named(many.sites.clone()), ["A200V"; MOST]);
        let mut near = many.sites[..MOST].to_vec();
        near.push(site(202, Kind::Missense, "A202V"));
        near.push(site(203, Kind::Missense, "A203V"));
        let mut wanted = vec!["A200V"; MOST - 1];
        wanted.push("A203V");
        assert_eq!(named(near), wanted);
        assert!(heights.iter().all(|y| *y > HEAD / 2.0));
        let (_, empty) = scene(&Protein::default(), WIDTH, None);
        assert!(empty > BAR && empty < height);
    }
}
