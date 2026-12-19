//! The annotations of a page. The options of the page name them with the words of the session
//! files of the app.

use genie_core::variant::Variant;
use genie_core::{Form, Item, Mark, Place, Region};
use genie_formats::json::Json;
use genie_render::labels::Label;

use crate::viewer::{hue, not_a_color};

/// The tail of an arrow without one in its options, as the app draws it after a click. It is this
/// many pixels to the right of the tip and under it.
const TAIL: (f32, f32) = (40.0, 24.0);
/// The farthest that a label can be from the top of its track, and its tail from its tip, in
/// pixels.
const FARTHEST: f64 = 10_000.0;

/// Gives the bases of a locus of the page.
type Find<'a> = &'a dyn Fn(&str) -> Result<Region, String>;

/// The ranges of the reference in the options of a page.
pub fn ranges(options: &Json, find: Find) -> Result<Vec<Mark>, String> {
    each(options, "regions", "region", |one, what| {
        let mut mark = placed(one, what, Place::Range, find)?;
        mark.name = words(one, "name", what)?;
        mark.note = words(one, "note", what)?;
        Ok(mark)
    })
}

/// The labels of a track and the notes of its variants, from the options of the track. The track
/// has a place in the viewer and a type.
pub fn of_track(
    options: &Json,
    (track, kind): (u64, &str),
    find: Find,
) -> Result<Vec<Mark>, String> {
    if options.get("notes").is_some() && !kind.eq_ignore_ascii_case("vcf") {
        return Err("Only VCF tracks take notes.".to_owned());
    }
    let mut found = each(options, "labels", "label", |one, what| {
        let (top, form) = (top(one, what)?, form(one, what)?);
        let mut mark = placed(one, what, Place::Label { track, top, form }, find)?;
        mark.name = words(one, "text", what)?;
        Ok(mark)
    })?;
    found.extend(each(options, "notes", "note", |one, what| {
        let item = alleles(one, what)?;
        let mut mark = placed(one, what, Place::Item { track, item }, find)?;
        mark.note = words(one, "text", what)?;
        Ok(mark)
    })?);
    Ok(found)
}

/// A label as the app draws it. None for a range or a note.
pub fn label(mark: &Mark) -> Option<Label<'_>> {
    let Place::Label { top, form, .. } = &mark.place else {
        return None;
    };
    Some(Label {
        span: mark.span,
        text: &mark.name,
        hue: mark.hue,
        top: *top,
        form: *form,
    })
}

/// True for the note of a variant. The first base and the alleles name the variant.
pub fn is_of(mark: &Mark, variant: &Variant) -> bool {
    matches!(&mark.place, Place::Item { item, .. } if *item == Item::of(variant))
        && mark.span.start() == variant.span.start()
}

/// Reads each annotation of a list in the options. The words for one, such as `label 2`, are for
/// its faults.
fn each(
    options: &Json,
    key: &str,
    word: &str,
    read: impl Fn(&Json, &str) -> Result<Mark, String>,
) -> Result<Vec<Mark>, String> {
    let Some(list) = options.get(key) else {
        return Ok(Vec::new());
    };
    let list = list
        .list()
        .ok_or_else(|| format!("The {key} must be a list."))?;
    list.iter()
        .enumerate()
        .map(|(index, one)| read(one, &format!("{word} {}", index + 1)))
        .collect()
}

/// An annotation with its bases and its color, and without words.
fn placed(one: &Json, what: &str, place: Place, find: Find) -> Result<Mark, String> {
    let Some(Json::Text(locus)) = one.get("locus") else {
        return Err(format!(
            "The locus of {what} must be text, such as chr17:1,001-1,100."
        ));
    };
    let span = find(locus).map_err(|error| format!("The locus of {what} is wrong. {error}"))?;
    let color = words(one, "color", what)?;
    let hue = if color.is_empty() {
        None
    } else {
        Some(hue(&color).ok_or_else(|| not_a_color(&color))?)
    };
    Ok(Mark {
        id: 0,
        name: String::new(),
        contig: 0,
        span,
        hue,
        note: String::new(),
        place,
    })
}

/// The words at a key of an annotation. Without the key, there are none.
fn words(one: &Json, key: &str, what: &str) -> Result<String, String> {
    match one.get(key) {
        None => Ok(String::new()),
        Some(Json::Text(words)) => Ok(words.trim().to_owned()),
        Some(_) => Err(format!("The {key} of {what} must be text.")),
    }
}

/// The distance of a label from the top of its track.
fn top(one: &Json, what: &str) -> Result<f32, String> {
    match one.get("top") {
        None => Ok(0.0),
        Some(Json::Number(top)) if (0.0..=FARTHEST).contains(top) => Ok(*top as f32),
        Some(_) => Err(format!(
            "The top of {what} must be a number of pixels from 0."
        )),
    }
}

/// The form of a label. Without a shape, the label is a text.
fn form(one: &Json, what: &str) -> Result<Form, String> {
    let shape = words(one, "shape", what)?;
    match shape.as_str() {
        "" | "text" => Ok(Form::Text),
        "arrow" => {
            let (right, down) = tail(one, what)?;
            Ok(Form::Arrow { right, down })
        }
        "bracket" => Ok(Form::Bracket),
        _ => Err(format!(
            "The shape of {what} must be text, arrow or bracket."
        )),
    }
}

/// The tail of an arrow from its tip, in pixels to the right and down.
fn tail(one: &Json, what: &str) -> Result<(f32, f32), String> {
    let Some(tail) = one.get("tail") else {
        return Ok(TAIL);
    };
    match tail.list() {
        Some([Json::Number(right), Json::Number(down)])
            if right.abs() <= FARTHEST && down.abs() <= FARTHEST =>
        {
            Ok((*right as f32, *down as f32))
        }
        _ => Err(format!(
            "The tail of {what} must be two numbers of pixels, such as [40, 24]."
        )),
    }
}

/// The alleles that name the variant of a note.
fn alleles(one: &Json, what: &str) -> Result<Item, String> {
    let alleles = words(one, "variant", what)?;
    match alleles.split_once('>') {
        Some((reference, alternates)) if !reference.is_empty() && !alternates.is_empty() => {
            Ok(Item::Variant(reference.to_owned(), alternates.to_owned()))
        }
        _ => Err(format!(
            "The variant of {what} must be its alleles, such as A>G."
        )),
    }
}

#[cfg(test)]
mod tests {
    use genie_render::bands;
    use genie_render::svg::{Face, Mark};

    use crate::card::Card;
    use crate::viewer::Viewer;

    fn estimate(content: &str, size: f32, _: Face) -> f32 {
        content.chars().count() as f32 * size * 0.6
    }

    /// A page of 200 bases from chr17:1,001 with a feature and a variant. The page and its two
    /// tracks can have more options.
    fn page(more: &str, features: &str, variants: &str) -> Result<Viewer, String> {
        let sequence = "ACGT".repeat(50);
        let options = format!(
            r##"{{"reference": {{"name": "chr17", "start": 1001, "sequence": "{sequence}"}},
            "width": 400{more}, "tracks": [
            {{"name": "genes.bed", "data": "chr17\t1010\t1150\tgeneA\n"{features}}},
            {{"name": "calls.vcf", "data": "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr17\t1051\trs1\tG\tA,C\t.\tPASS\tDP=9\n"{variants}}}]}}"##
        );
        Viewer::from_page(&options, &|_| Err("There is no file.".to_owned()))
    }

    #[test]
    fn pages_show_their_ranges_labels_and_notes() {
        let plain = page("", "", "").unwrap().picture(false, estimate);
        let mut viewer = page(
            r#", "regions": [{"locus": "chr17:1,021-1,060", "name": "Promoter",
                "color": "orange", "note": "From the paper"}]"#,
            r#", "labels": [{"locus": "chr17:1,100", "text": "exon 2", "top": 4},
                {"locus": "chr17:1,030", "shape": "arrow", "text": "start", "tail": [30, 6]},
                {"locus": "chr17:1,061-1,090", "shape": "bracket", "text": "repeat"}]"#,
            r#", "notes": [{"locus": "chr17:1,051", "variant": "G>A,C", "text": "In both"}]"#,
        )
        .unwrap();
        let picture = viewer.picture(false, estimate);
        assert_eq!(picture.height, plain.height + bands::ROW_HEIGHT + 1.0);
        for text in ["Promoter", "exon 2", "start", "repeat", "In both"] {
            let shows =
                |mark: &Mark| matches!(mark, Mark::Text { content, .. } if *content == *text);
            assert!(
                picture.marks.iter().any(shows),
                "{text} is not in {:?}",
                picture.marks
            );
        }
        // The cards from the top of the page down. The variant is at the base 51 of 200, and each
        // base has two pixels.
        let cards = |x: f32| -> Vec<Card> {
            let rows = 0..picture.height as u16;
            rows.filter_map(|y| viewer.card_at(x, f32::from(y)))
                .collect()
        };
        let card = cards(50.0).remove(0);
        assert_eq!(card.title, "Promoter");
        assert_eq!(card.locus, "chr17:1,021-1,060");
        assert_eq!(card.notes, ["From the paper"]);
        let noted = |card: &Card| card.title != "Promoter" && card.notes == ["In both"];
        assert!(cards(101.0).iter().any(noted), "{:?}", cards(101.0));
    }

    #[test]
    fn notes_need_the_alleles_of_their_variant() {
        let other = r#", "notes": [{"locus": "chr17:1,051", "variant": "G>T", "text": "Other"}]"#;
        let picture = page("", "", other).unwrap().picture(false, estimate);
        let shows =
            |mark: &Mark| matches!(mark, Mark::Text { content, .. } if *content == *"Other");
        assert!(!picture.marks.iter().any(shows));
    }

    #[test]
    fn annotations_name_their_faults() {
        let region = |one: &str| page(&format!(r#", "regions": [{one}]"#), "", "");
        let label = |one: &str| {
            let locus = r#""locus": "chr17:1,051""#;
            page(
                "",
                &format!(r#", "labels": [{{{locus}}}, {{{locus}, {one}}}]"#),
                "",
            )
        };
        let note = |one: &str| {
            let locus = r#""locus": "chr17:1,051""#;
            page("", "", &format!(r#", "notes": [{{{locus}, {one}}}]"#))
        };
        let faults = [
            (
                page(r#", "regions": 7"#, "", ""),
                "The regions must be a list.",
            ),
            (
                region(r#"{"name": "a"}"#),
                "The locus of region 1 must be text, such as chr17:1,001-1,100.",
            ),
            (
                region(r#"{"locus": "chr17:1,051", "name": 7}"#),
                "The name of region 1 must be text.",
            ),
            (
                label(r#""shape": "circle""#),
                "The shape of label 2 must be text, arrow or bracket.",
            ),
            (
                label(r#""top": -1"#),
                "The top of label 2 must be a number of pixels from 0.",
            ),
            (
                label(r#""shape": "arrow", "tail": [40]"#),
                "The tail of label 2 must be two numbers of pixels, such as [40, 24].",
            ),
            (
                note(r#""text": "a""#),
                "The variant of note 1 must be its alleles, such as A>G.",
            ),
            (
                page("", r#", "notes": []"#, ""),
                "Only VCF tracks take notes.",
            ),
        ];
        for (viewer, fault) in faults {
            assert_eq!(viewer.err().as_deref(), Some(fault));
        }
        let wrong = region(r#"{"locus": "chr1:1-50"}"#).err().unwrap();
        assert!(
            wrong.starts_with("The locus of region 1 is wrong."),
            "{wrong}"
        );
        let color = label(r#""color": "mauve""#).err().unwrap();
        assert!(color.contains("mauve"), "{color}");
    }
}
