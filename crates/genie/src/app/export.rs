use std::path::{Path, PathBuf};

use genie_render::bands;
use genie_render::figure::{
    CAPTION_HEIGHT, CAPTION_SIZE, Caption, Header, Labels, Page, TITLE_SIZE,
};
use genie_render::scene::Primitive;
use iced::widget::{
    center, column, container, opaque, operation, row, space, stack, text, text_input,
};
use iced::{Alignment, Element, Length, Task};

use crate::button::button;
use crate::icon::{self, Icon};
use crate::paths::file_name;
use crate::picture::Drawing;
use crate::theme::look;
use crate::{export, font, menu, scene, style, svg, track_dialog, webpage};

use super::view::{HEADER_HEIGHT, across, after_names, hairline, panel_label, ruler_view};
use super::{Genie, Message, Popup, Session};

const DIALOG_WIDTH: f32 = 360.0;
const TITLE_FIELD: &str = "figure-title";
const DRAW_FAILED: &str = "The view could not be drawn.";
const EXPORT_CUT: &str = "The view is too tall. The image shows only the top part.";

/// The changes of the export dialog.
#[derive(Debug, Clone, PartialEq)]
pub enum Figuring {
    /// Chooses what the dialog writes.
    Output(Output),
    /// A new title of the image.
    Title(String),
    /// Shows or hides the scale bar.
    Scale,
    /// Shows or hides the annotations, which are the bands of the regions and the labels.
    Bands,
    /// Closes the dialog and asks where to save the file.
    Export,
}

/// What the export dialog writes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Output {
    /// An image of the view, as PNG or SVG.
    #[default]
    Image,
    /// One web page with the view, its data and the web viewer.
    Page,
    /// The file of the web viewer, for a document of Quarto or another web page.
    Viewer,
}

/// The bands of the regions in view of a panel, and the number of their rows.
/// The space over and under a scene in an image.
const SCENE_GAP: f32 = 6.0;

pub(super) fn panel_bands(session: &Session, panel: usize) -> (Vec<Primitive>, usize) {
    let (contig, viewport) = session.view(panel);
    let regions: Vec<bands::Range> = session
        .marks
        .on(contig)
        .map(|mark| bands::Range {
            span: mark.span,
            name: &mark.name,
            hue: mark.hue,
        })
        .collect();
    bands::scene(viewport, &regions)
}

/// The rows of region bands of an image, as many as the panel that needs the most. None when the
/// bands are off or no region is in view.
pub(super) fn band_rows(session: &Session) -> Option<usize> {
    if !session.figure.bands {
        return None;
    }
    let rows = (0..session.count())
        .map(|panel| panel_bands(session, panel).1)
        .max()
        .unwrap_or(0);
    (rows > 0).then_some(rows)
}

/// True when the caption of an image holds the locus and the scale bar, for one panel or for the
/// whole genome. Else each panel has a header with them.
pub(super) fn one_caption(session: &Session) -> bool {
    session.count() == 1 || session.genome
}

/// The header of a panel of an image, with its locus and its scale bar.
fn panel_head(session: &Session, panel: usize) -> Element<'_, Message> {
    let label = panel_label(session, panel);
    let (_, viewport) = session.view(panel);
    let header = Header {
        locus: session.locus_at(panel),
        scale: session.figure.scale.then_some(viewport),
    };
    let Some(bar) = header.bar(viewport.width() as f32, svg::width) else {
        return label;
    };
    let bar = container(scene::view(bar, HEADER_HEIGHT)).id(format!("scale-bar-{panel}"));
    stack![container(label).width(Length::Fill), bar].into()
}

impl Genie {
    pub(super) fn open_export(&mut self) -> Task<Message> {
        if self.session.is_none() {
            return Task::none();
        }
        self.close_menus();
        self.popup = Some(Popup::Export);
        operation::focus(TITLE_FIELD)
    }

    pub(super) fn figuring(&mut self, figuring: Figuring) -> Task<Message> {
        if figuring == Figuring::Export {
            self.close_menus();
            if self.output == Output::Page && !webpage::has_viewer() {
                self.warn(webpage::MISSING.to_owned());
                return Task::none();
            }
            return self.export();
        }
        if let Figuring::Output(output) = figuring {
            self.output = output;
            return Task::none();
        }
        self.on_session(|session| {
            let figure = &mut session.figure;
            match figuring {
                Figuring::Title(title) => figure.title = title,
                Figuring::Scale => figure.scale = !figure.scale,
                Figuring::Bands => figure.bands = !figure.bands,
                Figuring::Output(_) | Figuring::Export => {}
            }
        });
        Task::none()
    }

    pub(super) fn export_dialog(&self) -> Option<Element<'_, Message>> {
        if self.popup != Some(Popup::Export) {
            return None;
        }
        let session = self.session.as_ref()?;
        let figure = &session.figure;
        let close = button(icon::view(Icon::Close, 10.0))
            .width(20)
            .height(20)
            .padding(0)
            .style(style::ghost)
            .on_press(Message::MenuDismissed);
        let heading = row![
            text("Export view").font(font::UI_STRONG).size(13),
            space::horizontal(),
            close
        ]
        .align_y(Alignment::Center);
        let outputs = [
            ("Image", Output::Image),
            ("Web page", Output::Page),
            ("Web viewer", Output::Viewer),
        ];
        let files = outputs.map(|(label, output)| {
            let message = Message::Figure(Figuring::Output(output));
            menu::item(label, message, self.output == output, true)
        });
        let title = text_input("No title", &figure.title)
            .id(TITLE_FIELD)
            .size(12)
            .padding([2, 6])
            .style(style::locus)
            .on_input(|title| Message::Figure(Figuring::Title(title)))
            .on_submit(Message::Figure(Figuring::Export));
        let parts = row![
            menu::item(
                "Scale bar",
                Message::Figure(Figuring::Scale),
                figure.scale,
                self.output == Output::Image
            ),
            menu::item(
                "Annotations",
                Message::Figure(Figuring::Bands),
                figure.bands,
                !session.marks.is_empty()
            ),
        ]
        .spacing(2);
        let export = button(text("Export…").size(12))
            .padding([4, 12])
            .style(style::primary)
            .on_press(Message::Figure(Figuring::Export));
        let body = column![
            track_dialog::line("File", row(files).spacing(2)),
            track_dialog::line("Title", title),
            track_dialog::line("Show", parts),
            row![space::horizontal(), container(export).id("figure-export")],
        ]
        .spacing(8);
        let card = container(column![heading, body].spacing(12))
            .id("export-dialog")
            .width(DIALOG_WIDTH)
            .padding(16)
            .style(style::menu);
        Some(center(opaque(card)).width(Length::Fill).into())
    }

    /// Saves a scene of the width of the tracks as an image, with a title and a locus over it. The
    /// name of the file tells the type of the image.
    pub(super) fn save_scene(
        &mut self,
        path: PathBuf,
        (title, locus): (&str, &str),
        (primitives, height): (Vec<Primitive>, f32),
    ) -> Task<Message> {
        let Some(session) = &self.session else {
            return Task::none();
        };
        let width = self.main_width(session);
        let theme = self.theme();
        let mut page = Page::new(width, &[width], Labels::default(), look(&theme), svg::width);
        page.record();
        let y = page.caption(&Caption {
            title: Some(title),
            reference: Some(&session.reference.label()),
            locus: Some(locus),
            scale: None,
        });
        let end = page.scene(y + SCENE_GAP, height, &primitives) + SCENE_GAP;
        if is_svg(&path) {
            return match std::fs::write(&path, page.finish(end)) {
                Ok(()) => self.inform(format!("Saved {}.", file_name(&path))),
                Err(error) => {
                    self.warn(format!("The image could not be saved. {error}"));
                    Task::none()
                }
            };
        }
        let picture = page.picture(end);
        let drawing: Element<'_, Message> = Drawing::new(&picture).into();
        let Some(image) = export::render(drawing, picture.width, &theme) else {
            self.warn("The image could not be drawn.".to_owned());
            return Task::none();
        };
        let cut = image.cut;
        Task::perform(async move { export::save(path, &image) }, move |result| {
            Message::Exported(result, cut)
        })
    }

    pub(super) fn exported(&mut self, result: Result<PathBuf, String>, cut: bool) -> Task<Message> {
        match result {
            Ok(path) if cut => {
                self.warn(format!("Saved {}. {EXPORT_CUT}", file_name(&path)));
                Task::none()
            }
            Ok(path) => self.inform(format!("Saved {}.", file_name(&path))),
            Err(error) => {
                self.warn(error);
                Task::none()
            }
        }
    }

    /// The first line of an image, with the title, the reference and the locus, and the scale bar.
    fn caption<'a>(&self, session: &'a Session) -> Element<'a, Message> {
        let figure = &session.figure;
        let mut line = row![].spacing(6).align_y(Alignment::Center);
        if let Some(title) = figure.title() {
            line = line
                .push(
                    text(title.to_owned())
                        .font(font::UI_STRONG)
                        .size(TITLE_SIZE),
                )
                .push(text("·").size(CAPTION_SIZE).style(style::muted));
        }
        line = line.push(text(session.reference.label()).size(CAPTION_SIZE));
        let single = one_caption(session);
        if single {
            line = line
                .push(text("·").size(CAPTION_SIZE).style(style::muted))
                .push(
                    text(session.locus())
                        .font(font::MONO)
                        .size(CAPTION_SIZE)
                        .style(style::muted),
                );
        }
        let caption = container(line)
            .padding([0, 8])
            .width(Length::Fill)
            .height(CAPTION_HEIGHT)
            .align_y(Alignment::Center);
        let (reference, locus) = (session.reference.label(), session.locus());
        let words = Caption {
            title: figure.title(),
            reference: Some(&reference),
            locus: Some(&locus),
            scale: (figure.scale && single).then(|| session.view(0).1),
        };
        let Some(bar) = words.bar(self.main_width(session), svg::width) else {
            return caption.into();
        };
        let bar = container(scene::view(bar, CAPTION_HEIGHT)).id("scale-bar");
        stack![caption, bar].into()
    }

    pub(super) fn export_view<'a>(&'a self, session: &'a Session) -> Element<'a, Message> {
        let mut page = column![self.caption(session), hairline()];
        let (portions, labels) = (session.portions(), session.drawing.labels);
        if !one_caption(session) {
            let heads = across(&portions, HEADER_HEIGHT, |panel| panel_head(session, panel));
            page = page.push(after_names(labels, heads)).push(hairline());
        }
        if session.has_ruler() {
            let rulers = across(&portions, labels.ruler_height(), |panel| {
                ruler_view(session, panel)
            });
            page = page.push(after_names(labels, rulers)).push(hairline());
        }
        if let Some(rows) = band_rows(session) {
            let height = rows as f32 * bands::ROW_HEIGHT;
            let lane = across(&portions, height, |panel| {
                scene::view(panel_bands(session, panel).0, height).into()
            });
            let lane = container(lane).id("figure-bands");
            page = page.push(after_names(labels, lane)).push(hairline());
        }
        page.push(self.striped(session, self.tracks(session, true), None))
            .into()
    }

    pub(super) fn export(&self) -> Task<Message> {
        let Some(session) = &self.session else {
            return Task::none();
        };
        let contig = &session.reference.assembly.contigs()[session.contig].name;
        let region = session.viewport.visible();
        let stem = export::stem(contig, region);
        match self.output {
            Output::Image => {
                let name = export::file_name(contig, region);
                Task::perform(save_as(name, Output::Image), Message::ExportPicked)
            }
            Output::Page => Task::perform(
                save_as(format!("{stem}.html"), Output::Page),
                Message::PagePicked,
            ),
            Output::Viewer => Task::perform(
                save_as(format!("{stem}.json"), Output::Viewer),
                Message::PagePicked,
            ),
        }
    }

    pub(super) fn export_to(&mut self, path: Option<PathBuf>) -> Task<Message> {
        let (Some(path), Some(session)) = (path, &self.session) else {
            return Task::none();
        };
        if is_svg(&path) {
            let result = std::fs::write(&path, self.figure(session))
                .map(|()| path)
                .map_err(|error| format!("The image could not be saved. {error}"));
            return self.exported(result, false);
        }
        let width = self.main_width(session);
        if let Some(image) = export::render(self.export_view(session), width, &self.theme()) {
            let cut = image.cut;
            Task::perform(
                async move {
                    let result = export::save(path, &image);
                    if let Ok(path) = &result {
                        log::info!(
                            "Saved {} ({}x{})",
                            path.display(),
                            image.width,
                            image.height
                        );
                    }
                    result
                },
                move |result| Message::Exported(result, cut),
            )
        } else {
            self.warn(DRAW_FAILED.to_owned());
            Task::none()
        }
    }
}

/// Asks for the file of an image of a view.
pub(super) async fn save_image(title: &'static str, name: String) -> Option<PathBuf> {
    rfd::AsyncFileDialog::new()
        .set_title(title)
        .set_file_name(name)
        .add_filter("PNG image", &["png"])
        .add_filter("SVG image", &["svg"])
        .save_file()
        .await
        .map(|file| Path::to_owned(file.path()))
}

pub(super) fn is_svg(path: &Path) -> bool {
    path.extension()
        .is_some_and(|extension| extension.eq_ignore_ascii_case("svg"))
}

/// Asks where to save an image, a web page or the file of the web viewer.
async fn save_as(name: String, output: Output) -> Option<PathBuf> {
    let dialog = rfd::AsyncFileDialog::new().set_file_name(name);
    let dialog = match output {
        Output::Image => dialog
            .set_title("Export image")
            .add_filter("PNG image", &["png"])
            .add_filter("SVG image", &["svg"]),
        Output::Page => dialog
            .set_title("Save as web page")
            .add_filter("Web page", &["html"]),
        Output::Viewer => dialog
            .set_title("Export for the web viewer")
            .add_filter("File of the web viewer", &["json"]),
    };
    let file = dialog.save_file().await?;
    Some(file.path().to_owned())
}
