//! The quality of the reads in view of a read track, in a panel under the tracks. It has the
//! histograms of the insert sizes, lengths, mapping qualities and base qualities.

use genie_core::quality::Quality;
use genie_core::{Region, grouped};
use genie_render::quality as drawing;
use iced::widget::text::Wrapping;
use iced::widget::{column, container, row, text};
use iced::{Alignment, Element, Length};

use super::view::hairline;
use super::{Genie, Message, Session};
use crate::button::button;
use crate::icon::{self, Icon};
use crate::theme::tokens;
use crate::track::{Content, Loaded};
use crate::{font, scene, style};

/// The height of the panel, with its bar.
const HEIGHT: f32 = 152.0;
const NO_READS: &str = "Zoom in to see the quality of the reads.";

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Judging {
    /// Opens the panel for a read track, or closes it when it is open for the track.
    Open(u64),
    Close,
    /// The place of the pointer in the histograms.
    Hover(Option<(f32, f32)>),
}

/// The panel for a read track.
#[derive(Debug)]
pub(super) struct QualityPanel {
    track: u64,
    /// The loaded reads and the region in view that the numbers come from.
    of: Option<(usize, Region)>,
    /// The quality of the reads, and whether down-sampling left some of them out.
    quality: Option<(Quality, bool)>,
    hover: Option<(f32, f32)>,
}

impl Genie {
    pub(super) fn judging(&mut self, judging: Judging) {
        match judging {
            Judging::Open(id) => {
                self.close_menus();
                let open = (self.quality.as_ref()).is_some_and(|panel| panel.track == id);
                self.close_panels();
                self.quality = (!open).then_some(QualityPanel {
                    track: id,
                    of: None,
                    quality: None,
                    hover: None,
                });
            }
            Judging::Close => self.quality = None,
            Judging::Hover(at) => {
                if let Some(panel) = &mut self.quality {
                    panel.hover = at;
                }
            }
        }
    }

    /// Counts the reads again when the view or the loaded reads changed. While the view glides,
    /// the numbers stay. The panel closes when its track closes.
    pub(super) fn refresh_quality(&mut self) {
        let (Some(panel), Some(session)) = (&mut self.quality, &self.session) else {
            self.quality = None;
            return;
        };
        let Some(track) = session.tracks.iter().find(|track| track.id == panel.track) else {
            self.quality = None;
            return;
        };
        if session.transition.is_some() {
            return;
        }
        let (contig, viewport) = session.view(0);
        let region = viewport.visible();
        let loaded = track.slot(0).data(contig);
        let of = loaded.map(|data| (std::ptr::from_ref::<Loaded>(data) as usize, region));
        if panel.of == of {
            return;
        }
        panel.of = of;
        panel.quality = loaded.and_then(|data| {
            let Content::Reads(pile) = &data.content else {
                return None;
            };
            let reads = pile.reads.iter().map(|read| &read.alignment);
            let left = pile.left.iter().any(|(window, _)| window.overlaps(region));
            Some((Quality::of(reads, region), left))
        });
    }

    pub(super) fn quality_view<'a>(&'a self, session: &'a Session) -> Option<Element<'a, Message>> {
        let panel = self.quality.as_ref()?;
        let track = session
            .tracks
            .iter()
            .find(|track| track.id == panel.track)?;
        let width = self.main_width(session);
        let quality = panel
            .quality
            .as_ref()
            .filter(|(quality, _)| quality.reads > 0);
        let hit = quality
            .zip(panel.hover)
            .and_then(|((quality, _), at)| drawing::hit(quality, width, at));
        let words = match quality {
            None if panel.quality.is_some() => "No reads in view.".to_owned(),
            None => NO_READS.to_owned(),
            Some((quality, left)) => hit
                .and_then(|hit| drawing::words(quality, hit))
                .unwrap_or_else(|| summary(quality, *left)),
        };
        let body: Element<'a, Message> = match quality {
            Some((quality, _)) => scene::view(drawing::scene(quality, width, hit), drawing::HEIGHT)
                .on_hover(|pointer| {
                    let at = pointer.map(|pointer| (pointer.local.x, pointer.local.y));
                    Message::Quality(Judging::Hover(at))
                })
                .into(),
            None => container(text("")).height(Length::Fill).into(),
        };
        Some(
            container(column![hairline(), bar(&track.name, words), body])
                .id("quality-panel")
                .width(Length::Fill)
                .height(HEIGHT)
                .style(|theme| container::background(tokens(theme).bar))
                .into(),
        )
    }
}

/// The line about all reads, for example "1,204 reads · 52 % forward · 3 % duplicates".
fn summary(quality: &Quality, left: bool) -> String {
    let share = |count: usize| {
        let share = count as f64 / quality.reads as f64 * 100.0;
        if count > 0 && share < 1.0 {
            "under 1 %".to_owned()
        } else {
            format!("{share:.0} %")
        }
    };
    let reads = if quality.reads == 1 { "read" } else { "reads" };
    let kept = if left {
        " that down-sampling keeps"
    } else {
        ""
    };
    format!(
        "{} {reads}{kept} · {} forward · {} duplicates · {} MAPQ 0",
        grouped(quality.reads as u64),
        share(quality.forward),
        share(quality.duplicates),
        share(quality.unsure),
    )
}

fn bar<'a>(name: &str, words: String) -> Element<'a, Message> {
    row![
        text(format!("Read quality · {name}"))
            .font(font::UI_STRONG)
            .size(12)
            .wrapping(Wrapping::None),
        container(
            text(words)
                .size(11)
                .style(style::muted)
                .wrapping(Wrapping::None)
        )
        .width(Length::Fill)
        .clip(true),
        button(icon::view(Icon::Close, 12.0))
            .width(20)
            .height(20)
            .padding(0)
            .style(style::ghost)
            .on_press(Message::Quality(Judging::Close)),
    ]
    .spacing(8)
    .align_y(Alignment::Center)
    .padding([4, 8])
    .into()
}
