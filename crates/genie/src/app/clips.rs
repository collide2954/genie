//! Records the clips of the tutorial on the website. The app runs without a window, and a script
//! moves the pointer and clicks. Each frame goes to a PNG file. The tests are ignored, because
//! they fetch real data from the web. `site/clips/record.ps1` runs them and makes the MP4 files.
//!
//! `GENIE_CLIP_FRAMES` is the folder for the frames. Each clip gets a folder of its own, such as
//! `cards-dark`. `GENIE_CLIP_THEME` set to `light` or `dark` records only that look.
#![allow(
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss
)]

use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, mpsc};
use std::thread;
use std::time::{Duration, Instant};

use iced::futures::StreamExt;
use iced::futures::executor::block_on;
use iced::widget::{canvas, container, stack};
use iced::{Color, Element, Length, Point, Rectangle, Renderer, Size, Task, Theme, mouse};
use iced_test::runtime::Action;
use iced_test::runtime::task::into_stream;
use iced_test::{Simulator, selector};

use crate::app::{Genie, Message};
use crate::theme::Appearance;

const FPS: f32 = 30.0;
const SIZE: Size = Size::new(1280.0, 860.0);
/// The exome reads of NA12878 on hg38, from the public data of `JBrowse`.
const CRAM: &str = "https://s3.amazonaws.com/jbrowse.org/genomes/GRCh38/alignments/NA12878/NA12878.alt_bwamem_GRCh38DH.20150826.CEU.exome.cram";
/// The exon of BRCA1 where the clips show reads.
const EXON: &str = "chr17:43,091,601-43,093,600";

/// The mouse pointer of a clip, as an arrow with a ring that grows for a click.
struct Pointer {
    at: Point,
    ring: Option<f32>,
    dark: bool,
}

impl<M> canvas::Program<M> for Pointer {
    type State = ();

    fn draw(
        &self,
        _state: &(),
        renderer: &Renderer,
        _theme: &Theme,
        bounds: Rectangle,
        _cursor: mouse::Cursor,
    ) -> Vec<canvas::Geometry> {
        let mut frame = canvas::Frame::new(renderer, bounds.size());
        if let Some(progress) = self.ring {
            let shade = if self.dark { 0.85 } else { 0.25 };
            let ring = canvas::Path::circle(self.at, 5.0 + 15.0 * progress);
            let color = Color::from_rgba(shade, shade, shade, 0.7 * (1.0 - progress));
            frame.stroke(
                &ring,
                canvas::Stroke::default().with_width(2.0).with_color(color),
            );
        }
        let corners = [
            (0.0, 0.0),
            (0.0, 16.0),
            (3.9, 12.4),
            (6.6, 18.4),
            (9.0, 17.3),
            (6.4, 11.5),
            (11.4, 11.5),
        ];
        let arrow = canvas::Path::new(|builder| {
            builder.move_to(Point::new(self.at.x, self.at.y));
            for (x, y) in &corners[1..] {
                builder.line_to(Point::new(self.at.x + x, self.at.y + y));
            }
            builder.close();
        });
        frame.fill(&arrow, Color::WHITE);
        frame.stroke(
            &arrow,
            canvas::Stroke::default()
                .with_width(1.1)
                .with_color(Color::from_rgb(0.08, 0.08, 0.08)),
        );
        vec![frame.into_geometry()]
    }
}

fn settings() -> iced::Settings {
    iced::Settings {
        default_font: crate::font::UI,
        ..iced::Settings::default()
    }
}

/// True when the work of a message may run. The work must load data or move the view, and it
/// must open no dialog of the system.
fn runs(message: &Message) -> bool {
    use crate::shortcuts::Command;
    match message {
        Message::Command(command) => !matches!(
            command,
            Command::Open | Command::SaveSession | Command::Copy
        ),
        Message::Profile(_)
        | Message::Genome(_)
        | Message::Opened(_)
        | Message::TrackOpened(_)
        | Message::TrackLoaded(..)
        | Message::TileLoaded(..)
        | Message::NamesLoaded(..)
        | Message::Catalog(_)
        | Message::CatalogOpened(..)
        | Message::CatalogMenu
        | Message::GenomeMenu
        | Message::Frame(_)
        | Message::LocusEdited(_)
        | Message::LocusSubmitted
        | Message::SuggestionChosen(_)
        | Message::Looked(..)
        | Message::VariantPlaced(..)
        | Message::VariantAsked
        | Message::VariantAnswered(..)
        | Message::Zoom(..)
        | Message::Pan(..)
        | Message::Ruler(..)
        | Message::Overview(..)
        | Message::Resized(_)
        | Message::WindowResized(_)
        | Message::TrackHovered(..)
        | Message::TrackClicked(..)
        | Message::Effects(..)
        | Message::Jump(..)
        | Message::Jumped(..)
        | Message::Find(_)
        | Message::Address(_)
        | Message::TrackMenu(..)
        | Message::TrackChanged(..)
        | Message::MenuDismissed
        | Message::CardClosed
        | Message::NoticeDismissed
        | Message::Panel(..)
        | Message::Filter(..)
        | Message::Field(_)
        | Message::Prepare(_)
        | Message::Preparing(..)
        | Message::SessionPicked(_)
        | Message::ExportPicked(_)
        | Message::Exported(..) => true,
        _ => false,
    }
}

fn ease(t: f32) -> f32 {
    if t < 0.5 {
        4.0 * t * t * t
    } else {
        1.0 - (-2.0 * t + 2.0).powi(3) / 2.0
    }
}

/// The folder for the frames of all clips.
fn frames() -> PathBuf {
    PathBuf::from(std::env::var("GENIE_CLIP_FRAMES").expect("GENIE_CLIP_FRAMES names a folder"))
}

/// A genie without a window, its work on threads, and frames on disk.
struct Recorder {
    genie: Genie,
    pointer: Point,
    ring: Option<f32>,
    clock: Instant,
    folder: PathBuf,
    count: usize,
    sender: mpsc::Sender<Message>,
    receiver: mpsc::Receiver<Message>,
    running: Arc<AtomicUsize>,
}

impl Recorder {
    fn new(appearance: Appearance) -> Self {
        crate::font::load();
        let mut genie = Genie::default();
        genie.settings.motion = true;
        genie.settings.show.tips = false;
        genie.settings.appearance = appearance;
        genie.window = SIZE;
        let (sender, receiver) = mpsc::channel();
        let mut recorder = Self {
            genie,
            pointer: Point::new(SIZE.width * 0.62, SIZE.height * 0.58),
            ring: None,
            clock: Instant::now(),
            folder: PathBuf::new(),
            count: 0,
            sender,
            receiver,
            running: Arc::new(AtomicUsize::new(0)),
        };
        recorder.apply(Message::WindowResized(SIZE));
        recorder.measure();
        recorder
    }

    /// The width of the browser area, as the app measures it on a cursor move.
    fn measure(&mut self) {
        let messages: Vec<Message> = {
            let mut ui = Simulator::with_size(settings(), SIZE, self.genie.view());
            let _ = ui.simulate([iced::Event::Mouse(mouse::Event::CursorMoved {
                position: Point::new(2.0, 2.0),
            })]);
            ui.into_messages().collect()
        };
        for message in messages {
            if matches!(message, Message::Resized(_)) {
                self.apply(message);
            }
        }
    }

    /// Starts a new clip. Its frames go to a folder of their own.
    fn clip(&mut self, name: &str) {
        self.folder = frames().join(name);
        let _ = std::fs::remove_dir_all(&self.folder);
        std::fs::create_dir_all(&self.folder).unwrap();
        self.count = 0;
    }

    /// Applies a message of the script. Only the work of messages that load data or move the
    /// view runs. The work of other messages could open a file dialog of the system.
    fn apply(&mut self, message: Message) {
        // A glide starts at the time of the system. An action of the script can start one, so the
        // clock of the frames catches up with the time of the system first.
        self.clock = self.clock.max(Instant::now());
        self.deliver(message);
    }

    /// Applies a message, such as a frame or the result of work, without a change of the clock.
    fn deliver(&mut self, message: Message) {
        if matches!(message, Message::NoticeExpired(_)) {
            return;
        }
        let runs = runs(&message);
        let label = real::short(&message, 70);
        let begin = Instant::now();
        let task = self.genie.update(message);
        let time = begin.elapsed().as_secs_f64() * 1e3;
        real::WORK.lock().unwrap().push((label.chars().take(40).collect(), time));
        if runs {
            self.spawn(task);
        } else if into_stream(task).is_some() {
            println!("[dropped] the work of {label}");
        }
    }

    fn spawn(&self, task: Task<Message>) {
        let Some(stream) = into_stream(task) else {
            return;
        };
        let sender = self.sender.clone();
        let running = Arc::clone(&self.running);
        running.fetch_add(1, Ordering::SeqCst);
        thread::spawn(move || {
            block_on(stream.for_each(|action| {
                if let Action::Output(message) = action {
                    let _ = sender.send(message);
                }
                iced::futures::future::ready(())
            }));
            running.fetch_sub(1, Ordering::SeqCst);
        });
    }

    /// Applies the messages that the work on threads sent so far.
    fn pump(&mut self) {
        while let Ok(message) = self.receiver.try_recv() {
            self.deliver(message);
        }
    }

    fn settled(&self) -> bool {
        let genie = &self.genie;
        genie.busy == 0
            && genie.looking.is_none()
            && genie.tiles.waiting().is_empty()
            && genie.session.as_ref().is_none_or(|session| {
                !session.is_moving()
                    && session.preparing.is_empty()
                    && session.tracks.iter().all(|track| {
                        track.slot.wanted.is_none()
                            && track.extra.iter().all(|slot| slot.wanted.is_none())
                            && (track.names.is_some() || track.source.has_reads())
                    })
            })
    }

    /// Waits, without frames, until the work for the view is done. Motion goes on with the clock,
    /// so that a glide ends.
    fn wait(&mut self) {
        let deadline = Instant::now() + Duration::from_secs(90);
        loop {
            self.pump();
            if self.settled() {
                break;
            }
            if Instant::now() > deadline {
                println!("[wait] the view did not settle in 90 s");
                break;
            }
            if self
                .genie
                .session
                .as_ref()
                .is_some_and(crate::app::Session::is_moving)
            {
                self.skip(1.0 / FPS);
            } else {
                thread::sleep(Duration::from_millis(15));
            }
        }
        self.pump();
    }

    /// Moves the clock on without frames.
    fn skip(&mut self, seconds: f32) {
        for _ in 0..(seconds * FPS).round().max(1.0) as usize {
            self.clock += Duration::from_secs_f32(1.0 / FPS);
            self.deliver(Message::Frame(self.clock));
            self.pump();
        }
    }

    /// Goes to a locus at once, as a setup step without frames.
    fn go(&mut self, locus: &str) {
        self.apply(Message::LocusEdited(locus.to_owned()));
        self.apply(Message::LocusSubmitted);
        self.wait();
    }

    /// Adds a track of the UCSC list of the genome, as a setup step without frames.
    fn add(&mut self, name: &str) {
        let index = crate::catalog::entries("hg38")
            .iter()
            .position(|entry| entry.name == name)
            .unwrap();
        self.apply(Message::Catalog(index));
        self.wait();
    }

    /// Opens hg38, as a setup step without frames.
    fn open_hg38(&mut self) {
        self.apply(Message::Genome("hg38".to_owned()));
        self.wait();
    }

    fn view(&self) -> Element<'_, Message> {
        let pointer = canvas(Pointer {
            at: self.pointer,
            ring: self.ring,
            dark: self.genie.settings.appearance == Appearance::Dark,
        })
        .width(Length::Fill)
        .height(Length::Fill);
        let browser = container(self.genie.view())
            .width(SIZE.width)
            .height(SIZE.height);
        stack![browser, pointer].into()
    }

    /// Draws one frame, a 30th of a second after the last one.
    fn frame(&mut self) {
        self.clock += Duration::from_secs_f32(1.0 / FPS);
        self.deliver(Message::Frame(self.clock));
        self.pump();
        let snapshot = {
            let theme = self.genie.theme();
            let mut ui = Simulator::with_size(settings(), SIZE, self.view());
            ui.point_at(self.pointer);
            ui.snapshot(&theme).unwrap()
        };
        self.count += 1;
        let path = self.folder.join(format!("f{:05}", self.count));
        snapshot.matches_image(path).unwrap();
    }

    fn hold(&mut self, seconds: f32) {
        for _ in 0..(seconds * FPS).round() as usize {
            self.frame();
        }
    }

    fn glide(&mut self, to: Point, seconds: f32) {
        let from = self.pointer;
        let steps = (seconds * FPS).round().max(1.0) as usize;
        for step in 1..=steps {
            let t = ease(step as f32 / steps as f32);
            self.pointer = Point::new(from.x + (to.x - from.x) * t, from.y + (to.y - from.y) * t);
            self.frame();
        }
    }

    /// The bounds of the widget with an id, or of a text.
    fn bounds_of(&self, id: &str) -> Rectangle {
        let mut ui = Simulator::with_size(settings(), SIZE, self.genie.view());
        ui.find(selector::id(id.to_owned()))
            .map(|target| target.bounds())
            .unwrap_or_else(|_| ui.find(id).unwrap().bounds())
    }

    /// Shows the ring of a click.
    fn ring(&mut self) {
        for step in 0..9 {
            self.ring = Some(step as f32 / 9.0);
            self.frame();
        }
        self.ring = None;
    }

    /// Moves the pointer to a point with the simulator, then sends mouse events there, and
    /// applies what they do.
    fn mouse_at(&mut self, point: Point, events: &[mouse::Event]) {
        let messages: Vec<Message> = {
            let mut ui = Simulator::with_size(settings(), SIZE, self.genie.view());
            ui.point_at(point);
            let _ = ui.simulate([iced::Event::Mouse(mouse::Event::CursorMoved {
                position: point,
            })]);
            if !events.is_empty() {
                let _ = ui.simulate(events.iter().copied().map(iced::Event::Mouse));
            }
            ui.into_messages().collect()
        };
        for message in messages {
            self.apply(message);
        }
    }

    /// Clicks at a point, and shows a ring.
    fn click_at(&mut self, point: Point) {
        let button = mouse::Button::Left;
        let events = [
            mouse::Event::ButtonPressed(button),
            mouse::Event::ButtonReleased(button),
        ];
        self.mouse_at(point, &events);
        self.ring();
    }

    /// Moves the pointer to a widget (an id or a text) and clicks it.
    fn click(&mut self, target: &str, seconds: f32) {
        let center = self.bounds_of(target).center();
        self.glide(center, seconds);
        self.click_at(center);
    }

    /// Right-clicks at a point, for the menu of a track.
    fn right_click_at(&mut self, point: Point) {
        let button = mouse::Button::Right;
        let events = [
            mouse::Event::ButtonPressed(button),
            mouse::Event::ButtonReleased(button),
        ];
        self.mouse_at(point, &events);
        self.ring();
    }

    /// Moves the pointer to a point, so that cards and hovers show.
    fn hover(&mut self, point: Point) {
        self.mouse_at(point, &[]);
    }

    /// Types text, one letter every few frames, as the messages of each prefix.
    fn type_text(&mut self, text: &str, message: impl Fn(String) -> Message) {
        let mut typed = String::new();
        for letter in text.chars() {
            typed.push(letter);
            self.apply(message(typed.clone()));
            self.hold(0.12);
        }
    }

    /// Drags the view sideways. The pointer moves and the view pans with it, frame by frame.
    fn drag(&mut self, dx: f32, seconds: f32) {
        let from = self.pointer;
        let steps = (seconds * FPS).round().max(1.0) as usize;
        let mut done = 0.0;
        for step in 1..=steps {
            let t = ease(step as f32 / steps as f32);
            let now = dx * t;
            self.apply(Message::Pan(0, now - done));
            done = now;
            self.pointer = Point::new(from.x + now, from.y);
            self.frame();
        }
    }

    /// Zooms at the pointer as a mouse wheel does, with a step every few frames.
    fn wheel(&mut self, factor: f32, steps: usize) {
        for _ in 0..steps {
            self.apply(Message::Zoom(0, factor, self.pointer.x));
            self.hold(0.1);
        }
    }

    /// Drags on the ruler from the pointer to x, then releases the button to zoom to that part.
    /// The ruler takes places as parts of the width of the panel.
    fn sweep(&mut self, to: f32, seconds: f32) {
        use crate::app::Sweep;
        let width = self.genie.width.max(1.0);
        let from = self.pointer.x;
        self.apply(Message::Ruler(0, Sweep::Pressed(from / width)));
        let steps = (seconds * FPS).round().max(1.0) as usize;
        for step in 1..=steps {
            let x = from + (to - from) * ease(step as f32 / steps as f32);
            self.pointer = Point::new(x, self.pointer.y);
            self.apply(Message::Ruler(0, Sweep::Dragged(x / width)));
            self.frame();
        }
        self.apply(Message::Ruler(0, Sweep::Released));
    }

    fn note(&self, label: &str) {
        let budget = genie_formats::budget::budget();
        println!(
            "[clip] {label}: {} frames, {:.3} MB fetched in all runs",
            self.count,
            budget.total() as f64 / 1e6
        );
    }
}

/// Records a clip in the light and the dark look. The setup runs without frames, then the script
/// runs with frames.
fn record(name: &str, setup: impl Fn(&mut Recorder), script: impl Fn(&mut Recorder)) {
    let only = std::env::var("GENIE_CLIP_THEME").ok();
    for (theme, appearance) in [("light", Appearance::Light), ("dark", Appearance::Dark)] {
        if only.as_deref().is_some_and(|only| only != theme) {
            continue;
        }
        let mut recorder = Recorder::new(appearance);
        setup(&mut recorder);
        recorder.clip(&format!("{name}-{theme}"));
        script(&mut recorder);
        recorder.note(&format!("{name}-{theme}"));
    }
}

fn at_brca1(recorder: &mut Recorder) {
    recorder.open_hg38();
    recorder.go("BRCA1");
}

fn with_tracks(recorder: &mut Recorder) {
    at_brca1(recorder);
    recorder.add("ClinVar");
    recorder.add("phyloP 100-way");
}

/// BRCA1 with `ClinVar` and `phyloP` at the exon, and the exome reads.
fn with_reads(recorder: &mut Recorder) {
    with_tracks(recorder);
    recorder.go(EXON);
    let source = crate::track::open(crate::location::Location::parse(CRAM).unwrap());
    recorder.apply(Message::TrackOpened(source.map(Arc::new)));
    recorder.wait();
}

#[test]
#[ignore = "fetches real data from the web"]
fn open_genome() {
    record(
        "open-genome",
        |_| {},
        |recorder| {
            recorder.hold(0.8);
            recorder.click("hg38", 0.8);
            recorder.hold(0.4);
            recorder.wait();
            recorder.hold(1.8);
        },
    );
}

#[test]
#[ignore = "fetches real data from the web"]
fn go_to_gene() {
    record("go-to-gene", Recorder::open_hg38, |recorder| {
        recorder.hold(0.4);
        recorder.click(crate::chrome::LOCUS, 0.6);
        recorder.type_text("BRCA1", Message::LocusEdited);
        recorder.hold(0.5);
        recorder.apply(Message::LocusSubmitted);
        recorder.hold(1.0);
        recorder.wait();
        recorder.hold(1.8);
    });
}

#[test]
#[ignore = "fetches real data from the web"]
fn several_loci() {
    record("several-loci", at_brca1, |recorder| {
        recorder.hold(0.4);
        recorder.click(crate::chrome::LOCUS, 0.6);
        recorder.type_text("BRCA1 BRCA2", Message::LocusEdited);
        recorder.hold(0.5);
        recorder.apply(Message::LocusSubmitted);
        recorder.hold(1.0);
        recorder.wait();
        recorder.hold(1.8);
        recorder.click("chr13:32,315,508-32,400,268", 0.8);
        recorder.hold(0.6);
        recorder.wait();
        recorder.hold(1.6);
    });
}

#[test]
#[ignore = "fetches real data from the web"]
fn add_tracks() {
    record("add-tracks", at_brca1, |recorder| {
        recorder.hold(0.4);
        recorder.click("catalog", 0.7);
        recorder.hold(0.7);
        recorder.click("ClinVar", 0.6);
        recorder.hold(0.3);
        recorder.wait();
        recorder.hold(0.7);
        recorder.click("catalog", 0.6);
        recorder.hold(0.6);
        recorder.click("phyloP 100-way", 0.6);
        recorder.hold(0.3);
        recorder.wait();
        recorder.hold(1.8);
    });
}

#[test]
#[ignore = "fetches real data from the web"]
fn move_zoom() {
    record("move-zoom", with_tracks, |recorder| {
        recorder.hold(0.3);
        recorder.glide(Point::new(640.0, 330.0), 0.6);
        recorder.drag(-220.0, 0.9);
        recorder.wait();
        recorder.hold(0.3);
        recorder.drag(260.0, 0.9);
        recorder.wait();
        recorder.hold(0.4);
        recorder.glide(Point::new(505.0, 330.0), 0.5);
        recorder.wheel(1.35, 6);
        recorder.wait();
        recorder.hold(0.6);
        let ruler = recorder.bounds_of("ruler");
        recorder.glide(Point::new(300.0, ruler.center_y()), 0.6);
        recorder.sweep(700.0, 0.8);
        recorder.hold(0.8);
        recorder.wait();
        recorder.hold(0.6);
        recorder.click("zoom-out", 0.7);
        recorder.hold(0.6);
        recorder.wait();
        recorder.click("zoom-out", 0.3);
        recorder.hold(0.6);
        recorder.wait();
        recorder.hold(1.2);
    });
}

#[test]
#[ignore = "fetches real data from the web"]
fn open_url() {
    use crate::app::Address;
    let setup = |recorder: &mut Recorder| {
        with_tracks(recorder);
        recorder.go(EXON);
    };
    record("open-url", setup, |recorder| {
        recorder.hold(0.4);
        recorder.click("open-url", 0.7);
        recorder.hold(0.6);
        recorder.apply(Message::Address(Address::Edit(CRAM.to_owned())));
        recorder.hold(1.2);
        recorder.apply(Message::Address(Address::Submit));
        recorder.hold(0.3);
        recorder.wait();
        recorder.hold(2.2);
    });
}

#[test]
#[ignore = "fetches real data from the web"]
fn cards() {
    record("cards", with_reads, |recorder| {
        let (variant, read) = (Point::new(420.0, 117.0), Point::new(560.0, 330.0));
        recorder.hold(0.4);
        recorder.glide(variant, 0.8);
        recorder.hover(variant);
        recorder.hold(2.0);
        recorder.glide(read, 0.8);
        recorder.hover(read);
        recorder.hold(1.2);
        recorder.click_at(read);
        recorder.hold(1.6);
        recorder.apply(Message::CardClosed);
        recorder.hold(0.6);
    });
}

#[test]
#[ignore = "fetches real data from the web"]
fn track_menu() {
    record("track-menu", with_reads, |recorder| {
        let reads = Point::new(560.0, 330.0);
        recorder.hold(0.4);
        recorder.glide(reads, 0.8);
        recorder.right_click_at(reads);
        recorder.hold(0.8);
        recorder.click("Squished", 0.6);
        recorder.hold(0.4);
        recorder.wait();
        recorder.hold(1.0);
        recorder.glide(reads, 0.6);
        recorder.right_click_at(reads);
        recorder.hold(0.8);
        recorder.click("Group by strand", 0.6);
        recorder.hold(0.4);
        recorder.wait();
        recorder.hold(0.6);
        let away = Point::new(860.0, 50.0);
        recorder.glide(away, 0.6);
        recorder.hover(away);
        recorder.hold(1.6);
    });
}

#[test]
#[ignore = "fetches real data from the web"]
fn find_sequence() {
    use crate::app::find::Finding;
    use crate::shortcuts::Command;
    record("find-sequence", with_reads, |recorder| {
        recorder.hold(0.5);
        recorder.apply(Message::Command(Command::Find));
        recorder.hold(0.5);
        recorder.type_text("GAAA", |text| Message::Find(Finding::Edit(text)));
        recorder.hold(0.3);
        recorder.wait();
        recorder.hold(1.2);
        for _ in 0..2 {
            recorder.apply(Message::Find(Finding::Submit));
            recorder.hold(0.9);
            recorder.wait();
            recorder.hold(0.6);
        }
        recorder.hold(0.8);
    });
}

#[test]
#[ignore = "fetches real data from the web"]
fn save_export() {
    record("save-export", with_reads, |recorder| {
        let folder = frames().join("saved");
        std::fs::create_dir_all(&folder).unwrap();
        recorder.hold(0.5);
        recorder.click("save", 0.8);
        recorder.hold(0.6);
        recorder.apply(Message::SessionPicked(Some(folder.join("brca1.genie"))));
        recorder.wait();
        recorder.hold(1.6);
        recorder.click("export", 0.7);
        recorder.hold(0.5);
        recorder.type_text("BRCA1", |text| {
            Message::Figure(crate::app::Figuring::Title(text))
        });
        recorder.hold(0.5);
        recorder.click("figure-export", 0.6);
        recorder.hold(0.4);
        recorder.apply(Message::ExportPicked(Some(folder.join("brca1.png"))));
        recorder.wait();
        recorder.hold(2.0);
    });
}

/// The picture at the top of the home page. It shows BRCA1 with `ClinVar` and `phyloP`, without
/// the pointer.
#[test]
#[ignore = "fetches real data from the web"]
fn brca1() {
    record("brca1", with_tracks, |recorder| {
        recorder.pointer = Point::new(-60.0, -60.0);
        recorder.hold(0.1);
    });
}

/// A throwaway check of the profiles with real tracks, and of the time of each frame.
mod real {
    use std::fmt::Write as _;
    use std::panic::{AssertUnwindSafe, catch_unwind};
    use std::sync::Mutex;

    use iced::Event;
    use iced::advanced::renderer::{Headless, Style};
    use iced::advanced::clipboard;
    use iced_test::runtime::user_interface::{Cache, UserInterface};

    use super::*;
    use crate::app::profiles::Profiling;
    use crate::location::Location;
    use crate::scene::Pointer as Over;
    use crate::track::Content;

    const HG002: &str = "https://jbrowse.org/demos/methylation/HG002_SNRPN_5mC_haplotagged.bam";
    const RNA: &str = "https://storage.googleapis.com/brain-genomics-public/research/sequencing/grch38/bam/rna/illumina/mrna/hg005_gm26107.mrna.grch38.bam";
    const SNRPN: &str = "chr15:24,951,001-24,959,400";
    const BRCA1: &str = "chr17:43,044,295-43,125,364";

    pub static WORK: Mutex<Vec<(String, f64)>> = Mutex::new(Vec::new());

    fn ms(duration: Duration) -> f64 {
        duration.as_secs_f64() * 1e3
    }

    /// The first letters of the debug text of a value, without the rest of it.
    struct Short(String, usize);

    impl std::fmt::Write for Short {
        fn write_str(&mut self, text: &str) -> std::fmt::Result {
            self.0.push_str(text);
            if self.0.len() > self.1 { Err(std::fmt::Error) } else { Ok(()) }
        }
    }

    pub fn short(value: &impl std::fmt::Debug, most: usize) -> String {
        let mut text = Short(String::new(), most);
        let _ = write!(text, "{value:?}");
        text.0.chars().take(most).collect()
    }

    fn total() -> f64 {
        genie_formats::budget::budget().total() as f64 / 1e6
    }

    fn state(recorder: &Recorder, label: &str) {
        let genie = &recorder.genie;
        let notice = genie.notice.as_ref().map(|notice| notice.text.clone());
        let note = genie.preferences.note.as_ref().map(|note| note.text.clone());
        println!("[state] {label}: {:.3} MB in all, notice {notice:?}, note {note:?}, locus error {:?}, web cards {} {} {}", total(), genie.locus_error, genie.settings.gnomad, genie.settings.missense, genie.settings.gtex);
        let Some(session) = &genie.session else {
            println!("  no session, {}", short(&genie.status, 300));
            return;
        };
        println!("  {} at {}", session.id, session.locus());
        for track in &session.tracks {
            let data = track.slot.loaded.as_ref().map_or_else(|| "NOTHING".to_owned(), |(_, data)| {
                let what = match &data.content {
                    Content::Features(found) => format!("{} features in {} rows", found.features.len(), found.count),
                    Content::Reads(pile) => format!("{} reads, {} junctions", pile.reads.len(), pile.junctions.len()),
                    other => short(other, 150),
                };
                format!("{what}, {} bases", data.region.len())
            });
            let missing = track.contigs.iter().filter(|contig| contig.is_none()).count();
            println!("  - {} | {data} | mode {:?} | error {:?} | names {} | {missing} contigs without data | {}", track.name, track.mode, track.slot.error, track.names.is_some(), track.source.location.name());
        }
    }

    fn shot(recorder: &mut Recorder, name: &str) {
        let folder = PathBuf::from(std::env::var("GENIE_LOOK").unwrap());
        for (look, word) in [(Appearance::Light, "light"), (Appearance::Dark, "dark")] {
            recorder.genie.settings.appearance = look;
            let theme = recorder.genie.theme();
            let mut ui = Simulator::with_size(settings(), SIZE, recorder.genie.view());
            let shot = ui.snapshot(&theme).unwrap();
            shot.matches_image(folder.join(format!("{name}-{word}"))).unwrap();
        }
        recorder.genie.settings.appearance = Appearance::Light;
    }

    /// Opens the card of the first feature or variant of each track, as a click does.
    fn cards(recorder: &mut Recorder, name: &str) {
        let tracks: Vec<(u64, String)> = recorder.genie.session.iter().flat_map(|session| &session.tracks)
            .filter(|track| !track.source.has_reads())
            .map(|track| (track.id, track.name.clone())).collect();
        for (at, (id, track)) in tracks.into_iter().enumerate() {
            let found = (0..150).flat_map(|x| (0..40).map(move |y| (300.0 + 6.0 * x as f32, 4.0 + 5.0 * y as f32)))
                .map(|(x, y)| Over { local: Point::new(x, y), at: Point::new(x, 300.0) })
                .find(|over| recorder.genie.card(id, 0, *over).is_some());
            let Some(over) = found else {
                println!("[card] {track}: no feature under the pointer");
                continue;
            };
            recorder.apply(Message::TrackClicked(id, 0, over));
            recorder.wait();
            thread::sleep(Duration::from_millis(300));
            recorder.pump();
            if let Some(card) = &recorder.genie.pinned {
                println!("[card] {track}: {}\n    fields {}\n    effects {:?}", short(&card.detail, 900), short(&card.fields, 1500), card.effects);
            }
            shot(recorder, &format!("{name}-card{at}"));
            recorder.apply(Message::CardClosed);
        }
    }

    /// The widgets keep their state from frame to frame, as in a window.
    struct Meter {
        renderer: Renderer,
        cache: Option<Cache>,
        frames: Vec<([f64; 5], String)>,
        waiting: Vec<Message>,
    }

    impl Meter {
        fn new() -> Self {
            let renderer = <Renderer as Headless>::new(crate::font::UI, iced::Pixels(16.0), Some("wgpu"));
            let renderer = block_on(renderer).or_else(|| {
                block_on(<Renderer as Headless>::new(crate::font::UI, iced::Pixels(16.0), Some("tiny-skia")))
            }).unwrap();
            println!("[meter] {}", renderer.name());
            Self { renderer, cache: None, frames: Vec::new(), waiting: Vec::new() }
        }

        fn frame(&mut self, recorder: &mut Recorder, message: Option<Message>, at: Point) {
            WORK.lock().unwrap().clear();
            let begin = Instant::now();
            for message in std::mem::take(&mut self.waiting) {
                recorder.deliver(message);
            }
            if let Some(message) = message {
                recorder.deliver(message);
            }
            recorder.pump();
            if recorder.genie.is_animating() {
                recorder.clock = recorder.clock.max(Instant::now());
                recorder.deliver(Message::Frame(recorder.clock));
            }
            let update = begin.elapsed();
            let theme = recorder.genie.theme();
            let from = Instant::now();
            let view = recorder.genie.view();
            let viewed = from.elapsed();
            let from = Instant::now();
            let mut ui = UserInterface::build(view, SIZE, self.cache.take().unwrap_or_default(), &mut self.renderer);
            let built = from.elapsed();
            let from = Instant::now();
            let cursor = mouse::Cursor::Available(at);
            let _ = ui.update(&[Event::Mouse(mouse::Event::CursorMoved { position: at })], cursor, &mut self.renderer, &mut clipboard::Null, &mut self.waiting);
            let moved = from.elapsed();
            let from = Instant::now();
            let style = Style { text_color: Color::BLACK };
            ui.draw(&mut self.renderer, &theme, &style, cursor);
            let drawn = from.elapsed();
            self.cache = Some(ui.into_cache());
            let mut work = std::mem::take(&mut *WORK.lock().unwrap());
            work.sort_by(|a, b| b.1.total_cmp(&a.1));
            let words = work.iter().take(3).map(|(label, time)| format!("{label} {time:.1}")).collect::<Vec<_>>().join("; ");
            self.frames.push(([update, viewed, built, moved, drawn].map(ms), words));
            let spent = begin.elapsed();
            thread::sleep(Duration::from_millis(16).saturating_sub(spent));
        }

        /// The time to hand the last frame to the graphics card. The picture is small, so that the
        /// software adapter of the runner takes little of the time.
        fn present(&mut self) -> f64 {
            let begin = Instant::now();
            let size = Size::new((SIZE.width / 10.0) as u32, (SIZE.height / 10.0) as u32);
            let _ = self.renderer.screenshot(size, 0.1, Color::WHITE);
            ms(begin.elapsed())
        }

        fn presents(&mut self, recorder: &mut Recorder, label: &str) {
            use iced::advanced::Renderer as _;
            let middle = Point::new(SIZE.width * 0.6, SIZE.height * 0.55);
            let mut times = Vec::new();
            for step in 0..30 {
                let dx = if step % 2 == 0 { -3.0 } else { 3.0 };
                self.frame(recorder, Some(Message::Pan(0, dx)), middle);
                times.push(self.present());
            }
            let mut empty = Vec::new();
            for _ in 0..10 {
                self.renderer.reset(Rectangle::with_size(SIZE));
                empty.push(self.present());
            }
            times.sort_by(f64::total_cmp);
            empty.sort_by(f64::total_cmp);
            println!("[present] {label}: median {:.2} ms, worst {:.2} ms, an empty picture {:.2} ms", times[15], times[29], empty[5]);
            self.frames.clear();
        }

        /// The time of the hand-over for a number of boxes and of short texts.
        fn basis(&mut self) {
            use iced::advanced::Renderer as _;
            use iced::advanced::text::Renderer as _;
            use iced::advanced::{renderer, text};
            for count in [1_000usize, 10_000, 40_000] {
                let mut times = Vec::new();
                for _ in 0..7 {
                    self.renderer.reset(Rectangle::with_size(SIZE));
                    for at in 0..count {
                        let place = Point::new((at % 1_200) as f32, (at / 1_200) as f32 * 9.0);
                        let quad = renderer::Quad { bounds: Rectangle::new(place, Size::new(4.0, 4.0)), ..Default::default() };
                        self.renderer.fill_quad(quad, Color::BLACK);
                    }
                    times.push(self.present());
                }
                times.sort_by(f64::total_cmp);
                println!("[basis] {count} boxes: {:.2} ms", times[3]);
            }
            for count in [100usize, 1_000, 4_000] {
                let mut times = Vec::new();
                for _ in 0..7 {
                    self.renderer.reset(Rectangle::with_size(SIZE));
                    for at in 0..count {
                        let place = Point::new((at % 120) as f32 * 10.0, (at / 120) as f32 * 12.0);
                        let letter = text::Text {
                            content: ["A", "C", "G", "T"][at % 4].to_owned(),
                            bounds: Size::new(20.0, 20.0),
                            size: 10.0.into(),
                            line_height: text::LineHeight::default(),
                            font: iced::Font::MONOSPACE,
                            align_x: text::Alignment::Center,
                            align_y: iced::alignment::Vertical::Center,
                            shaping: text::Shaping::Basic,
                            wrapping: text::Wrapping::None,
                        };
                        self.renderer.fill_text(letter, place, Color::BLACK, Rectangle::with_size(SIZE));
                    }
                    times.push(self.present());
                }
                times.sort_by(f64::total_cmp);
                println!("[basis] {count} texts: {:.2} ms", times[3]);
            }
        }

        fn report(&mut self, label: &str) {
            let mut frames = std::mem::take(&mut self.frames);
            let sum = |frame: &([f64; 5], String)| frame.0.iter().sum::<f64>();
            frames.sort_by(|a, b| sum(a).total_cmp(&sum(b)));
            let count = frames.len();
            let at = |share: f64| &frames[((count - 1) as f64 * share).round() as usize];
            let late = frames.iter().filter(|frame| sum(frame) > 16.0).count();
            println!("[frames] {label}: {count} frames, {late} over 16 ms (update, view, build, events, draw)");
            for (word, share) in [("median", 0.5), ("95 %", 0.95), ("worst", 1.0)] {
                let frame = at(share);
                println!("    {word:>7}: {:7.2} ms = {}", sum(frame), frame.0.map(|time| format!("{time:.2}")).join(" + "));
            }
            for frame in frames.iter().rev().take(4) {
                println!("    slow {:7.2} ms = {} | {}", sum(frame), frame.0.map(|time| format!("{time:.2}")).join(" + "), frame.1);
            }
        }
    }

    /// Pans, zooms and moves the pointer, as a person does, and times each frame.
    fn motion(recorder: &mut Recorder, label: &str) {
        let mut meter = Meter::new();
        let middle = Point::new(SIZE.width * 0.6, SIZE.height * 0.55);
        for _ in 0..30 {
            meter.frame(recorder, None, middle);
        }
        meter.report(&format!("{label}, at rest"));
        meter.presents(recorder, label);
        for step in 0..150 {
            let dx = if step < 90 { -14.0 } else { 14.0 };
            meter.frame(recorder, Some(Message::Pan(0, dx)), middle);
        }
        meter.report(&format!("{label}, pan"));
        recorder.wait();
        for step in 0..60 {
            let factor = if step < 30 { 1.0 / 1.05 } else { 1.05 };
            meter.frame(recorder, Some(Message::Zoom(0, factor, middle.x)), middle);
        }
        meter.report(&format!("{label}, zoom"));
        recorder.wait();
        // The time to free the data of a lane.
        let session = recorder.genie.session.as_mut().unwrap();
        for track in &mut session.tracks {
            let old = track.slot.loaded.clone();
            let shared = old.as_ref().map(|(_, data)| Arc::strong_count(data));
            drop(old);
            let old = track.slot.loaded.take();
            let begin = Instant::now();
            drop(old);
            println!("[free] {label}, {}: {:.2} ms, {shared:?} owners", track.name, ms(begin.elapsed()));
        }
        let task = recorder.genie.fetch();
        recorder.spawn(task);
        recorder.apply(Message::Pan(0, 1.0));
        recorder.wait();
        for step in 0..90 {
            let at = Point::new(200.0 + 10.0 * step as f32, 120.0 + 7.0 * step as f32);
            meter.frame(recorder, None, at);
        }
        meter.report(&format!("{label}, pointer"));
        recorder.wait();
    }

    fn start(genome: &str) -> Recorder {
        let mut recorder = Recorder::new(Appearance::Light);
        recorder.apply(Message::Genome(genome.to_owned()));
        recorder.wait();
        recorder
    }

    fn employ(recorder: &mut Recorder, name: &str, tracks: bool) {
        let begin = Instant::now();
        recorder.apply(Message::Profile(Profiling::Use(name.to_owned(), tracks)));
        recorder.wait();
        let genie = &recorder.genie;
        let id = genie.session.as_ref().unwrap().id.clone();
        let wanted = genie.setups.find(name).unwrap().tracks(Some(id.as_str())).len();
        let missing = genie.missing(name);
        println!("[profile] {name} on {id}: {wanted} tracks wanted, {} missing, {:.1} s", missing.len(), begin.elapsed().as_secs_f64());
        for track in missing {
            println!("    MISSING {}", track.name());
        }
    }

    fn reads(recorder: &mut Recorder, url: &str) {
        let source = crate::track::open(Location::parse(url).unwrap());
        recorder.apply(Message::TrackOpened(source.map(Arc::new)));
        recorder.wait();
    }

    fn visit(name: &str, work: impl FnOnce()) {
        println!("\n######## {name}, {:.3} MB so far", total());
        if catch_unwind(AssertUnwindSafe(work)).is_err() {
            println!("[PANIC] {name}");
        }
    }

    #[test]
    fn real_profiles() {
        crate::font::load();
        for (at, genome, profile, locus) in [
            (14, "dm6", "Population and GWAS", "chr3R:5,000,000-5,050,000"),
            (15, "ce11", "Population and GWAS", "chrI:5,000,000-5,050,000"),
            (16, "ce11", "Microbial genomics", "chrI:5,000,000-5,050,000"),
            (11, "mm39", "Population and GWAS", "chr5:142,870,000-142,910,000"),
            (12, "mm10", "Population and GWAS", "chr5:142,885,000-142,925,000"),
            (13, "mm10", "Epigenetics", "chr5:142,885,000-142,925,000"),
        ] {
            visit(&format!("{profile} on {genome}"), || {
                let mut recorder = start(genome);
                recorder.go(locus);
                employ(&mut recorder, profile, true);
                state(&recorder, locus);
                shot(&mut recorder, &format!("{at}-{genome}"));
            });
        }
        visit("offer on hg19", || {
            let mut recorder = start("hg38");
            employ(&mut recorder, "Clinical genetics", false);
            recorder.apply(Message::Genome("hg19".to_owned()));
            recorder.wait();
            state(&recorder, "after the genome");
            let add = recorder.genie.notice.as_ref().and_then(|notice| notice.action.clone());
            println!("[offer] {:?}", add.as_ref().map(|(label, _)| label));
            recorder.go("chr17:41,196,312-41,277,500");
            if let Some((_, add)) = add {
                recorder.apply(add);
                recorder.wait();
            }
            state(&recorder, "BRCA1 after Add");
            shot(&mut recorder, "09-hg19-clinical");
            employ(&mut recorder, "Population and GWAS", true);
            state(&recorder, "BRCA1, population");
            shot(&mut recorder, "10-hg19-population");
        });
        visit("the graphics card", || Meter::new().basis());
        visit("genes of drug response", || {
            let mut recorder = start("hg38");
            employ(&mut recorder, "Pharmacogenomics", false);
            let genes = recorder.genie.setups.find("Pharmacogenomics").unwrap().genes.clone();
            for gene in genes {
                recorder.genie.locus_error = None;
                recorder.apply(Message::Profile(Profiling::Gene(gene.clone())));
                recorder.wait();
                let place = recorder.genie.session.as_ref().unwrap().locus();
                println!("[gene] {gene}: {place} {:?}", recorder.genie.locus_error);
            }
        });
        visit("clinical", || {
            let mut recorder = start("hg38");
            recorder.go(BRCA1);
            employ(&mut recorder, "Clinical genetics", true);
            state(&recorder, "BRCA1");
            shot(&mut recorder, "01-clinical-gene");
            cards(&mut recorder, "01-clinical");
            motion(&mut recorder, "clinical, BRCA1, 81 kb");
            recorder.go(EXON);
            reads(&mut recorder, CRAM);
            state(&recorder, "exon with reads");
            shot(&mut recorder, "02-clinical-exon");
            motion(&mut recorder, "clinical, exon, 2 kb with exome reads");
            let undo = recorder.genie.preferences.note.as_ref().and_then(|note| note.undo.clone());
            if let Some(undo) = undo {
                recorder.apply(undo);
                recorder.wait();
            }
            state(&recorder, "after Undo");
        });
        visit("epigenetics", || {
            let mut recorder = start("hg38");
            recorder.go(SNRPN);
            employ(&mut recorder, "Epigenetics", true);
            reads(&mut recorder, HG002);
            state(&recorder, "SNRPN");
            shot(&mut recorder, "03-epigenetics");
            cards(&mut recorder, "03-epigenetics");
            motion(&mut recorder, "epigenetics, SNRPN, 8 kb with nanopore reads");
        });
        visit("long reads", || {
            let mut recorder = start("hg38");
            recorder.go(SNRPN);
            employ(&mut recorder, "Long reads and SVs", true);
            reads(&mut recorder, HG002);
            state(&recorder, "SNRPN");
            shot(&mut recorder, "04-long-reads");
        });
        visit("rna", || {
            let mut recorder = start("hg38");
            recorder.go("chr22:29,268,600-29,287,000");
            employ(&mut recorder, "RNA and splicing", true);
            reads(&mut recorder, RNA);
            state(&recorder, "EWSR1");
            shot(&mut recorder, "05-rna");
            motion(&mut recorder, "rna, EWSR1, 18 kb with reads");
        });
        visit("population", || {
            let mut recorder = start("hg38");
            recorder.go("chr2:135,787,850-135,837,180");
            employ(&mut recorder, "Population and GWAS", true);
            state(&recorder, "LCT");
            shot(&mut recorder, "06-population");
            cards(&mut recorder, "06-population");
            motion(&mut recorder, "population, LCT, 49 kb");
        });
        visit("cancer", || {
            let mut recorder = start("hg38");
            recorder.go(EXON);
            employ(&mut recorder, "Cancer genomics", true);
            reads(&mut recorder, CRAM);
            state(&recorder, "exon");
            shot(&mut recorder, "07-cancer");
        });
        visit("pharmacogenomics", || {
            let mut recorder = start("hg38");
            employ(&mut recorder, "Pharmacogenomics", true);
            recorder.apply(Message::Profile(Profiling::Gene("CYP2C19".to_owned())));
            recorder.wait();
            state(&recorder, "CYP2C19");
            shot(&mut recorder, "08-pharmacogenomics");
        });
        println!("\n[end] {:.3} MB in all", total());
    }
}
