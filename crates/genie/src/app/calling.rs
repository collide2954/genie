//! Calls of small variants from the reads in view. The calls are a VCF file in the cache, which
//! opens as a variant track.

use std::fs;
use std::path::PathBuf;
use std::sync::Arc;

use genie_core::alignment::{Alignment, SECONDARY};
use genie_core::calling::calls;
use genie_core::{Region, grouped};
use genie_formats::called;
use iced::Task;

use super::{Genie, Message, Session};
use crate::export;
use crate::reference::Reference;
use crate::track::{self, Content, Job, Source, Track};

/// The folder of the calls in the cache.
const FOLDER: &str = "calls";
/// The longest view whose reads genie calls, in bases.
const LONGEST: u64 = 100_000;
/// The bases of the reference on each side of the view. A repeat can go out of the view.
const AROUND: u64 = 1_000;
const NO_READS: &str = "The reads in view show no variant.";
const NO_CACHE: &str = "genie has no cache folder for the variants.";

#[derive(Debug, Clone, PartialEq)]
pub enum Calling {
    /// Calls the variants of the reads of a track in view.
    Start(u64),
    /// The track of the calls with the ID of the read track, or nothing without a call.
    Done(u64, Result<Option<Arc<Source>>, String>),
}

/// What the calls need.
struct Wanted {
    load: Job,
    reference: Arc<Reference>,
    contig: usize,
    region: Region,
    sample: String,
    path: PathBuf,
}

/// The reads of the view of the first panel, and the file for their calls.
fn wanted(session: &Session, track: &Track, folder: &std::path::Path) -> Option<Wanted> {
    let (contig, viewport) = session.view(0);
    let assembly = &session.reference.assembly;
    let own = &assembly.contigs()[contig];
    let region = viewport.visible().clamp_to(own.length);
    let load = Job::of(
        &session.tracks,
        track,
        (assembly, contig),
        (region.len(), 1),
    )?;
    // Two files in two folders can have the same name, so the place of the file counts too.
    let place = track.source.location.to_string().into_bytes();
    let name = format!(
        "{} {}_{}-{} {}.vcf",
        export::safe(&track.name),
        export::safe(&own.name),
        region.start() + 1,
        region.end(),
        crate::prepare::hash(&[place])
    );
    Some(Wanted {
        load: load.with_all_reads(),
        reference: Arc::clone(&session.reference),
        contig,
        region,
        sample: track.name.clone(),
        path: folder.join(FOLDER).join(name),
    })
}

/// Reads the reads, calls their variants and writes the file. Gives nothing without a call.
fn call(wanted: &Wanted) -> Result<Option<Source>, String> {
    let loaded = wanted.load.load(&wanted.reference, wanted.region)?;
    let Content::Reads(pile) = &loaded.content else {
        return Ok(None);
    };
    let reads: Vec<&Alignment> = (pile.reads.iter())
        .map(|read| &read.alignment)
        .filter(|read| !read.has(SECONDARY))
        .collect();
    let contig = &wanted.reference.assembly.contigs()[wanted.contig];
    let around = wanted.region.expand(AROUND, contig.length);
    let bases = wanted.reference.fetch(wanted.contig, around)?;
    let found = calls(&reads, (&bases, around.start()), wanted.region);
    if found.is_empty() {
        return Ok(None);
    }
    let text = called::text((&contig.name, contig.length), &wanted.sample, &found);
    let write = || {
        fs::create_dir_all(wanted.path.parent().unwrap_or(&wanted.path))?;
        fs::write(&wanted.path, text)
    };
    write().map_err(|error| format!("genie cannot save the variants. {error}"))?;
    track::open(wanted.path.clone()).map(Some)
}

impl Genie {
    pub(super) fn calling(&mut self, calling: Calling) -> Task<Message> {
        match calling {
            Calling::Start(id) => self.start_calling(id),
            Calling::Done(id, result) => self.calls_done(id, result),
        }
    }

    fn start_calling(&mut self, id: u64) -> Task<Message> {
        self.close_menus();
        let Some(session) = &self.session else {
            return Task::none();
        };
        let Some(track) = session.tracks.iter().find(|track| track.id == id) else {
            return Task::none();
        };
        let (_, viewport) = session.view(0);
        if session.genome || viewport.visible().len() > LONGEST {
            let words = grouped(LONGEST);
            return self.inform(format!(
                "genie calls variants in up to {words} bases. Zoom in."
            ));
        }
        let Some(folder) = &self.cache else {
            self.warn(NO_CACHE.to_owned());
            return Task::none();
        };
        let Some(wanted) = wanted(session, track, folder) else {
            return self.inform(NO_READS.to_owned());
        };
        self.busy += 1;
        Task::perform(
            async move { call(&wanted).map(|source| source.map(Arc::new)) },
            move |result| Message::Calling(Calling::Done(id, result)),
        )
    }

    /// Opens the track of the calls. The same view again gives the open track new calls.
    fn calls_done(
        &mut self,
        id: u64,
        result: Result<Option<Arc<Source>>, String>,
    ) -> Task<Message> {
        self.busy = self.busy.saturating_sub(1);
        let source = match result {
            Ok(Some(source)) => source,
            Ok(None) => return self.inform(NO_READS.to_owned()),
            Err(error) => {
                self.warn(error);
                return Task::none();
            }
        };
        let tracks = self.session.iter().flat_map(|session| &session.tracks);
        let open = tracks.clone().find(|track| track.source == source);
        if let Some(open) = open.map(|track| track.id) {
            return self.swap_source(open, source);
        }
        let reads = tracks.into_iter().find(|track| track.id == id);
        let name = reads.map(|track| format!("Variants · {}", track.name));
        let task = self.add_track(&source);
        let tracks = self
            .session
            .iter_mut()
            .flat_map(|session| &mut session.tracks);
        let own = tracks.into_iter().find(|track| track.source == source);
        if let (Some(name), Some(track)) = (name, own) {
            track.name = name;
        }
        task
    }
}

#[cfg(test)]
mod tests {
    use std::path::Path;
    use std::sync::Arc;

    use genie_core::Region;
    use genie_core::alignment::Alignment;
    use iced_test::simulator;

    use super::{Calling, call, wanted};
    use crate::app::{Genie, Message};
    use crate::scratch::{Scratch, read as aligned};
    use crate::track::Content;

    /// Twenty reads of 200 bases. Half of them have a G at 1,050, and all have a C at 1,120.
    fn reads() -> Vec<Alignment> {
        let read = |number: usize| {
            let mut read = aligned(&format!("r{number}"), 1_000, 200, 0);
            read.bases = vec![b'A'; 200];
            read.qualities = vec![30; 200];
            read.bases[120] = b'C';
            read.flags = if number.is_multiple_of(2) { 0 } else { 0x10 };
            if number % 4 < 2 {
                read.bases[50] = b'G';
            }
            read
        };
        (0..20).map(read).collect()
    }

    fn genie(scratch: &Scratch) -> Genie {
        let mut genie = Genie {
            cache: Some(scratch.file("marker", "").with_file_name("cache")),
            ..Genie::default()
        };
        genie.settings.motion = false;
        let reference = scratch.reference(&[("chr1", &"A".repeat(300_000))]);
        let _ = genie.update(Message::Opened(Ok(reference)));
        let _ = genie.update(Message::Resized(1_000.0));
        let file = scratch.bam("rna.bam", ("chr1", 300_000), &reads());
        let source = crate::track::open(file).unwrap();
        let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        genie
    }

    fn show(genie: &mut Genie, start: u64, end: u64) {
        let _ = genie.go_to(genie_core::Target {
            contig: 0,
            span: genie_core::Span::Region(Region::between(start, end)),
        });
        genie.load_now();
    }

    /// The calls of the view, as the task makes them.
    fn call_now(genie: &mut Genie) {
        let session = genie.session.as_ref().unwrap();
        let folder: &Path = genie.cache.as_deref().unwrap();
        let wanted = wanted(session, &session.tracks[0], folder).unwrap();
        let result = call(&wanted).map(|source| source.map(Arc::new));
        let _ = genie.update(Message::Calling(Calling::Done(0, result)));
        genie.load_now();
    }

    fn shows(genie: &Genie, words: &str) -> bool {
        simulator(genie.view()).find(words).is_ok()
    }

    #[test]
    fn the_reads_in_view_give_a_track_of_variants() {
        let scratch = Scratch::new("calling-track");
        let mut genie = genie(&scratch);
        show(&mut genie, 900, 1_300);
        let _ = genie.update(Message::TrackMenu(0, iced::Point::new(100.0, 40.0)));
        assert!(shows(&genie, "Call variants"));
        let _ = genie.update(Message::Calling(Calling::Start(0)));
        assert!(!shows(&genie, "Call variants"), "the menu closes");
        call_now(&mut genie);
        let tracks = |genie: &Genie| genie.session.as_ref().unwrap().tracks.len();
        assert_eq!(tracks(&genie), 2);
        assert!(shows(&genie, "Variants · rna.bam"));
        let session = genie.session.as_ref().unwrap();
        let Content::Variants(calls) = &session.tracks[1].data(0).unwrap().content else {
            panic!("expected variants");
        };
        let found: Vec<(u64, &str)> = (calls.variants.iter())
            .map(|variant| (variant.span.start(), variant.alternates[0].as_str()))
            .collect();
        assert_eq!(found, [(1_050, "G"), (1_120, "C")]);
        assert_eq!(calls.variants[0].filter, "PASS");
        // The same view again changes the open track. Another view gives another track.
        call_now(&mut genie);
        assert_eq!(tracks(&genie), 2);
        show(&mut genie, 1_060, 1_200);
        call_now(&mut genie);
        assert_eq!(tracks(&genie), 3);
    }

    /// The calls of a file do not replace the calls of a file with the same name in another
    /// folder.
    #[test]
    fn calls_of_two_files_with_one_name_stay_apart() {
        let scratch = Scratch::new("calling-names");
        let mut genie = genie(&scratch);
        std::fs::create_dir(scratch.file("marker", "").with_file_name("other")).unwrap();
        let other = scratch.bam("other/rna.bam", ("chr1", 300_000), &reads());
        let source = crate::track::open(other).unwrap();
        let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        show(&mut genie, 900, 1_300);
        let session = genie.session.as_ref().unwrap();
        assert_eq!(session.tracks[0].name, session.tracks[1].name);
        let folder = genie.cache.as_deref().unwrap();
        let paths = [0, 1].map(|at| wanted(session, &session.tracks[at], folder).unwrap().path);
        assert_ne!(paths[0], paths[1]);
    }

    #[test]
    fn views_without_variants_say_so() {
        let scratch = Scratch::new("calling-none");
        let mut genie = genie(&scratch);
        show(&mut genie, 1_060, 1_100);
        call_now(&mut genie);
        assert!(shows(&genie, super::NO_READS));
        assert_eq!(genie.session.as_ref().unwrap().tracks.len(), 1);
        show(&mut genie, 0, 150_000);
        let _ = genie.update(Message::Calling(Calling::Start(0)));
        assert!(shows(
            &genie,
            "genie calls variants in up to 100,000 bases. Zoom in."
        ));
        let error = Err("The disk is full.".to_owned());
        let _ = genie.update(Message::Calling(Calling::Done(0, error)));
        assert!(shows(&genie, "The disk is full."));
    }
}
