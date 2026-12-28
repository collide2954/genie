//! Pictures of the main screens in both themes, before and after their data loads. The test is
//! ignored, because a person looks at the pictures.
//!
//! `GENIE_SCREENS` is the folder for the PNG files.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use genie_core::alignment::{Alignment, Op, Tags};
use genie_core::signal::Summary;
use genie_core::variant::Call;
use genie_core::{Feature, Region, Strand};
use iced::{Point, Size};
use iced_test::Simulator;

use super::{
    opened, read, read_source, signal_source, signal_table, site, source, variant_source,
    with_recent,
};
use crate::app::{
    Genie, Lane, Message, Popup, Regions, Status, allelic, assemblies, circle, dotplot, exons,
    find, folded, preferences::Preferring, primers, protein, support,
};
use crate::scratch::Scratch;
use crate::settings::rows::Group;
use crate::shortcuts::Command;
use crate::theme::Appearance;
use crate::track::{Gather, Loaded, Source};

const SIZE: Size = Size::new(1100.0, 700.0);

/// The width of the window of the narrow pictures.
const NARROW: Size = Size::new(640.0, 700.0);

fn whole() -> Region {
    Region::between(0, 1_000)
}

/// Genes in 7 rows at the left of the view, and in 1 row at its right.
fn genes() -> Loaded {
    let deep = (0..7).map(|row| (format!("TX{row}"), 40 + 6 * row, 420 + 12 * row));
    let flat = [("GAPDH", 520, 660), ("TP53", 700, 940)];
    let flat = flat.map(|(name, start, end)| (name.to_owned(), start, end));
    let features = deep
        .chain(flat)
        .map(|(name, start, end)| Feature::new(name, Region::between(start, end), Strand::Forward));
    Loaded::features(whole(), features.collect())
}

fn calls() -> Loaded {
    let sites = [60, 180, 420, 610, 875];
    let sites = sites.map(|start| site(start, vec![Call::Het, Call::Alternate]));
    Loaded::variants(whole(), sites.to_vec(), 2)
}

fn values() -> Loaded {
    let bins = (0..100u64).map(|bin| {
        let height = ((bin as f32 / 9.0).sin().abs() * 40.0).round() + 4.0;
        Summary::single(Region::between(bin * 10, bin * 10 + 10), height)
    });
    Loaded::signal(whole(), bins.collect(), 1)
}

fn reads(count: u64) -> Vec<Alignment> {
    let at = |index: u64| (index * 37) % 860;
    (0..count)
        .map(|index| Alignment {
            cigar: vec![(Op::Match, 120)],
            bases: vec![b'A'; 120],
            tags: Tags::default(),
            ..read(&format!("read{index}"), at(index))
        })
        .collect()
}

fn pile(genie: &Genie, at: usize) -> Loaded {
    let options = genie.session.as_ref().unwrap().tracks[at].options;
    let mut gather = Gather::new(whole(), 0, options);
    for read in reads(260) {
        gather.add(read);
    }
    Loaded::reads(gather, vec![b'A'; 1_000], 0)
}

fn file(genie: &mut Genie, source: Arc<Source>) {
    let _ = genie.update(Message::TrackOpened(Ok(source)));
    let track = genie.session.as_mut().unwrap().tracks.last_mut().unwrap();
    track.contigs = vec![Some("chr1".to_owned()), None];
    track.slot.wanted = Some((0, whole()));
}

/// A session with a track of each main kind, which all wait for their data.
pub(super) fn loading() -> Genie {
    let mut genie = opened();
    file(&mut genie, source("genes.bed.gz"));
    file(&mut genie, read_source("tumor.bam"));
    file(&mut genie, variant_source());
    file(&mut genie, signal_source(signal_table()));
    genie
}

/// The data of the tracks of [`loading`] arrives, and the bases of the reference.
pub(super) fn arrive(genie: &mut Genie) {
    let data = [genes(), pile(genie, 1), calls(), values()];
    let tracks = &mut genie.session.as_mut().unwrap().tracks;
    for (track, data) in tracks.iter_mut().zip(data) {
        track.accept_at(0, 0, whole(), Ok(Arc::new(data)));
    }
    for key in genie.tiles.waiting() {
        let bases: Vec<u8> = (0..1_000u32)
            .map(|at| b"ACGT"[(at * at / 7 % 4) as usize])
            .collect();
        genie.tiles.insert(key, bases.into());
    }
}

fn settings() -> iced::Settings {
    iced::Settings {
        default_font: crate::font::UI,
        ..iced::Settings::default()
    }
}

fn shoot(folder: &Path, name: &str, genie: &mut Genie) {
    for (look, appearance) in [("light", Appearance::Light), ("dark", Appearance::Dark)] {
        genie.settings.appearance = appearance;
        for (width, size) in [("", SIZE), ("-narrow", NARROW)] {
            let _ = genie.update(Message::WindowResized(size));
            let _ = genie.update(Message::Resized(size.width));
            let theme = genie.theme();
            let mut ui = Simulator::with_size(settings(), size, genie.view());
            let path = folder.join(format!("{name}-{look}{width}.png"));
            // The name of the renderer comes at the end of the file name.
            ui.snapshot(&theme).unwrap().matches_image(path).unwrap();
        }
    }
}

fn start() -> Genie {
    with_recent(&[
        "/data/hg38.2bit",
        "/data/demo.fa",
        "https://example.org/data/remote.2bit",
    ])
}

#[test]
#[ignore = "writes pictures for a person to look at"]
fn pictures_of_the_screens() {
    let folder = PathBuf::from(std::env::var("GENIE_SCREENS").expect("GENIE_SCREENS is a folder"));
    let _ = std::fs::remove_dir_all(&folder);
    crate::font::load();
    let mut genie = start();
    shoot(&folder, "start", &mut genie);
    genie.status = Status::Opening("hg38".to_owned());
    shoot(&folder, "start-opening", &mut genie);

    let mut genie = loading();
    shoot(&folder, "tracks-1-loading", &mut genie);
    arrive(&mut genie);
    shoot(&folder, "tracks-2-loaded", &mut genie);

    let _ = genie.update(Message::Find(find::Finding::Edit("GGATCC".to_owned())));
    let _ = genie.update(Message::Command(Command::Find));
    shoot(&folder, "find", &mut genie);
    let _ = genie.update(Message::Find(find::Finding::Close));

    let _ = genie.update(Message::Regions(Regions::Toggle));
    let _ = genie.update(Message::Command(Command::TrackList));
    let _ = genie.update(Message::Command(Command::Annotate));
    shoot(&folder, "panels", &mut genie);
    let mut genie = loading();
    arrive(&mut genie);
    for (name, popup) in [
        ("settings", Popup::Settings),
        ("help", Popup::Help),
        ("palette", Popup::Palette),
        ("app-menu", Popup::App),
        ("export", Popup::Export),
        ("catalog", Popup::Catalog),
        ("genomes", Popup::Genomes),
    ] {
        genie.popup = Some(popup);
        shoot(&folder, name, &mut genie);
    }
    genie.popup = Some(Popup::Settings);
    let _ = genie.update(Message::Preferences(Preferring::Show(Group::Reads)));
    shoot(&folder, "settings-reads", &mut genie);
    genie.popup = None;
    let _ = genie.update(Message::TrackMenu(1, Point::new(100.0, 160.0)));
    shoot(&folder, "track-menu", &mut genie);
    let _ = genie.update(Message::MenuDismissed);
    let _ = genie.update(Message::Command(Command::OpenUrl));
    shoot(&folder, "address", &mut genie);
    let _ = genie.update(Message::MenuDismissed);
    let _ = genie.update(Message::Lane(1, Lane::Entered));

    let _ = genie.update(Message::Assemblies(assemblies::Assembling::Open));
    shoot(&folder, "ncbi-1-loading", &mut genie);
    let list = genie_formats::genark::list(
        "GCF_016699485.2\tbGalGal1.mat.broiler.GRCg7b\tGallus gallus\tchicken\t9031\tbirds\n\
         GCA_000002315.3\tGallus_gallus-4.0\tGallus gallus\tchicken (2011)\t9031\tbirds(L)\n\
         GCF_000001405.40\tGRCh38.p14\tHomo sapiens\thuman\t9606\tprimates\n",
    );
    let _ = genie.update(Message::Assemblies(assemblies::Assembling::Read(Ok(
        list.into()
    ))));
    shoot(&folder, "ncbi-2-hint", &mut genie);
    let query = assemblies::Assembling::Query("gallus".to_owned());
    let _ = genie.update(Message::Assemblies(query));
    shoot(&folder, "ncbi-3-found", &mut genie);
    panels(&folder);
}

/// The panels and the views in place of the tracks, before and after their data loads.
fn panels(folder: &Path) {
    let scratch = Scratch::new("screens");
    let both = |name: &str, mut genie: Genie, open: Message, read: fn(&mut Genie)| {
        let _ = genie.update(open);
        shoot(folder, &format!("{name}-1-loading"), &mut genie);
        read(&mut genie);
        shoot(folder, &format!("{name}-2-loaded"), &mut genie);
    };
    let open = Message::Alleles(allelic::Balancing::Open(0));
    both(
        "alleles",
        allelic::tests::genie(&scratch),
        open,
        allelic::tests::read_now,
    );
    let open = Message::Exons(exons::Exoning::Open(0));
    both(
        "exons",
        exons::tests::genie(&scratch),
        open,
        exons::tests::read_now,
    );
    let open = Message::Support(support::Supporting::Open(0));
    both(
        "support",
        support::tests::genie(&scratch),
        open,
        support::tests::read_now,
    );
    let open = Message::Protein(protein::Proteining::Open(0));
    both(
        "protein",
        protein::tests::with_variants(&scratch),
        open,
        protein::tests::read_now,
    );
    let open = Message::Circle(circle::Circling::Toggle);
    both(
        "circle",
        circle::tests::genie(&scratch),
        open,
        circle::tests::read_now,
    );
    let open = Message::Folded(folded::Folding::Open(0));
    both(
        "exon-view",
        folded::tests::genie(&scratch),
        open,
        folded::tests::read_now,
    );
    let open = Message::Primers(primers::Priming::Open(0, Region::between(1_400, 1_500)));
    both(
        "primers",
        primers::tests::opened(&scratch),
        open,
        primers::tests::design_now,
    );
    let open = Message::Plot(dotplot::Plotting::Itself(None));
    both(
        "dot-plot",
        dotplot::tests::copies(&scratch),
        open,
        dotplot::tests::compare_now,
    );
}
