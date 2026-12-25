//! The features of a track and the signal of other tracks around them, for the panel of the signal
//! around features. The reading takes the features that pass the filter of the track, on each
//! contig of the assembly. Then threads read the bins of each signal around each feature.

use std::collections::HashSet;
use std::num::NonZeroUsize;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::thread;

use genie_core::around::{self, Anchor, Matrix, Scale, Window};
use genie_core::signal::Summary;
use genie_core::{Region, Strand};
use genie_formats::fields::{self, Rule};

use super::{
    Content, FeatureFile, Format, Methyl, SignalFile, Source, Track, feature_fields, step,
};
use crate::location::Location;

/// The rows that the threads read between two reports of progress.
const REPORT: usize = 500;
/// The most threads that read signals at one time.
const THREADS: usize = 8;
const STOPPED: &str = "Stopped.";
const FAILED: &str = "A thread that read a signal stopped with a fault.";

/// True for a track whose features can have the signal of other tracks around them. A motif track
/// scans the whole reference for its sites, and a track with a lift has its features on another
/// assembly.
pub fn can_profile(track: &Track) -> bool {
    let features = match &track.source.format {
        Format::Features(file) => !matches!(file, FeatureFile::Motifs(_) | FeatureFile::Domains(_)),
        _ => false,
    };
    features && track.lift.is_none() && track.lifting.is_none()
}

/// True for a shown track with a signal on the assembly of the reference.
pub fn is_signal(track: &Track) -> bool {
    track.source.has_signal() && !track.hidden && track.lift.is_none() && track.lifting.is_none()
}

/// A track as the reading needs it. It has its file and the name in the file of each contig of
/// the assembly.
#[derive(Debug, Clone)]
pub struct Input {
    pub source: Arc<Source>,
    pub contigs: Vec<Option<String>>,
}

impl Input {
    pub fn of(track: &Track) -> Self {
        Self {
            source: Arc::clone(&track.source),
            contigs: track.contigs.clone(),
        }
    }

    /// The name of a contig of the assembly in the file, with the length of the contig.
    fn contig<'a>(&'a self, contig: usize, lengths: &[u64]) -> Option<(&'a str, u64)> {
        let name = self.contigs.get(contig)?.as_deref()?;
        Some((name, *lengths.get(contig)?))
    }
}

/// The feature of a row, on a contig of the assembly.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Placed {
    pub contig: usize,
    pub span: Region,
    pub strand: Strand,
    pub name: String,
}

/// The tracks and the choices of a panel.
#[derive(Debug, Clone)]
pub struct Job {
    pub features: Input,
    /// The rules of the filter of the feature track.
    pub rules: Vec<Rule>,
    pub signals: Vec<(Input, Methyl)>,
    /// The length of each contig of the assembly.
    pub lengths: Vec<u64>,
    pub anchor: Anchor,
    /// The most rows. Above it, a sample spread over all features stays.
    pub most: usize,
    /// The most bands of rows in a heatmap.
    pub bands: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Progress {
    /// The number of rows, and the number of features that pass the filter.
    Found(usize, usize),
    /// The number of rows that all signals have together.
    Read(usize),
}

/// The signal of a track around the features.
#[derive(Debug, Clone, PartialEq)]
pub struct Measured {
    pub matrix: Matrix,
    pub scale: Scale,
    /// The mean of each bin over all rows.
    pub profile: Vec<Option<f32>>,
    /// The levels of the colors of each band of rows, from the top.
    pub bands: Vec<Vec<Option<i8>>>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Profile {
    pub anchor: Anchor,
    /// The features of the rows, from the highest mean of the first signal.
    pub features: Vec<Placed>,
    /// The number of features that pass the filter. Above `most` it is more than the rows.
    pub found: usize,
    pub signals: Vec<Measured>,
}

/// Reads the features and the signal around them. The progress goes to `report`.
pub fn read(
    job: &Job,
    stop: &AtomicBool,
    report: &(dyn Fn(Progress) + Sync),
) -> Result<Profile, String> {
    let (features, found) = gather(job, stop)?;
    report(Progress::Found(features.len(), found));
    let matrices = measure(job, &features, stop, report)?;
    let order = matrices
        .first()
        .map_or_else(|| (0..features.len()).collect(), around::order);
    let signals = matrices
        .iter()
        .map(|matrix| {
            let rows = order
                .iter()
                .flat_map(|&row| matrix.row(row).iter().copied());
            let columns = matrix.columns;
            measured(
                Matrix {
                    columns,
                    values: rows.collect(),
                },
                job.bands,
            )
        })
        .collect();
    Ok(Profile {
        anchor: job.anchor,
        features: order.iter().map(|&row| features[row].clone()).collect(),
        found,
        signals,
    })
}

/// The scale, the profile and the bands of a matrix whose rows are in their order.
fn measured(matrix: Matrix, most: usize) -> Measured {
    let scale = Scale::new(&matrix.values);
    let rows = matrix.rows();
    let count = most.min(rows);
    let bands = (0..count)
        .map(|band| {
            let chosen: Vec<usize> = (band * rows / count..(band + 1) * rows / count).collect();
            let means = matrix.band(&chosen).into_iter();
            means
                .map(|mean| mean.and_then(|mean| scale.level(mean)))
                .collect()
        })
        .collect();
    Measured {
        profile: matrix.profile(),
        scale,
        bands,
        matrix,
    }
}

/// The features of the track that pass the filter, on each contig of the assembly, from the start
/// of each contig. Features with the same window count once. Above `most` features, a sample
/// spread over all of them stays. The answer has the number of features too.
fn gather(job: &Job, stop: &AtomicBool) -> Result<(Vec<Placed>, usize), String> {
    let input = &job.features;
    let Format::Features(file) = &input.source.format else {
        return Err(format!("{} has no features.", input.source.name));
    };
    // Each feature whose number is a multiple of `stride` stays. Each time the kept features get
    // to twice the most, half of them go and the stride doubles.
    let (mut kept, mut stride, mut found) = (Vec::new(), 1, 0);
    for contig in 0..job.lengths.len() {
        let Some((name, length)) = input.contig(contig, &job.lengths) else {
            continue;
        };
        if stop.load(Ordering::Relaxed) {
            return Err(STOPPED.to_owned());
        }
        let whole = Region::between(0, length);
        let (_, mut features) = file.features(input.source.data(), name, whole)?;
        if !job.rules.is_empty() {
            let source = &input.source;
            features.retain(|feature| fields::passes(&job.rules, &feature_fields(source, feature)));
        }
        features.sort_by_key(|feature| (feature.span().start(), feature.span().end()));
        let mut seen = HashSet::new();
        for feature in features {
            let (span, strand) = (feature.span(), feature.strand());
            if !seen.insert(Window::new(span, strand, job.anchor)) {
                continue;
            }
            if found % stride == 0 {
                let name = feature.name().to_owned();
                kept.push(Placed {
                    contig,
                    span,
                    strand,
                    name,
                });
                if kept.len() == 2 * job.most {
                    kept = kept.into_iter().step_by(2).collect();
                    stride *= 2;
                }
            }
            found += 1;
        }
    }
    let rows = around::sample(kept.len(), job.most).into_iter();
    Ok((rows.map(|index| kept[index].clone()).collect(), found))
}

/// The matrix of each signal. Threads read the rows in pieces of the features.
fn measure(
    job: &Job,
    features: &[Placed],
    stop: &AtomicBool,
    report: &(dyn Fn(Progress) + Sync),
) -> Result<Vec<Matrix>, String> {
    let columns = job.anchor.columns();
    let threads = thread::available_parallelism().map_or(4, NonZeroUsize::get);
    let pieces = threads.min(THREADS).div_ceil(job.signals.len().max(1));
    let size = features.len().div_ceil(pieces).max(1);
    let done = AtomicUsize::new(0);
    let tick = || {
        let count = done.fetch_add(1, Ordering::Relaxed) + 1;
        if count.is_multiple_of(REPORT) {
            report(Progress::Read(count));
        }
    };
    let (tick, place): (&(dyn Fn() + Sync), _) = (&tick, (job.anchor, &job.lengths[..]));
    thread::scope(|scope| {
        let handles: Vec<Vec<_>> = (job.signals.iter())
            .map(|(input, methyl)| {
                let methyl = *methyl;
                let spawn =
                    move |piece| scope.spawn(move || rows(input, methyl, piece, place, stop, tick));
                features.chunks(size).map(spawn).collect()
            })
            .collect();
        let matrices = handles.into_iter().map(|pieces| -> Result<Matrix, String> {
            let mut values = Vec::with_capacity(features.len() * columns);
            for handle in pieces {
                values.extend(handle.join().unwrap_or_else(|_| Err(FAILED.to_owned()))?);
            }
            Ok(Matrix { columns, values })
        });
        matrices.collect()
    })
}

/// The rows of a signal around some features. A feature on a contig that the file does not have
/// gets a row without values.
fn rows(
    input: &Input,
    methyl: Methyl,
    features: &[Placed],
    (anchor, lengths): (Anchor, &[u64]),
    stop: &AtomicBool,
    tick: &(dyn Fn() + Sync),
) -> Result<Vec<f32>, String> {
    let Format::Signal(file) = &input.source.format else {
        return Err(format!("{} has no signal.", input.source.name));
    };
    let columns = anchor.columns();
    let mut values = Vec::with_capacity(features.len() * columns);
    for feature in features {
        if stop.load(Ordering::Relaxed) {
            return Err(STOPPED.to_owned());
        }
        if let Some(contig) = input.contig(feature.contig, lengths) {
            let window = Window::new(feature.span, feature.strand, anchor);
            let location = input.source.data();
            let read = |region, size| summaries(file, location, contig, (region, size), methyl);
            values.extend(window.row(read)?);
        } else {
            values.extend(std::iter::repeat_n(f32::NAN, columns));
        }
        tick();
    }
    Ok(values)
}

/// The summaries of a region of a contig for bins of a size. The part of the region past the end
/// of the contig has none.
fn summaries(
    file: &SignalFile,
    location: &Location,
    (name, length): (&str, u64),
    (region, size): (Region, u64),
    methyl: Methyl,
) -> Result<Vec<Summary>, String> {
    let Some(region) = region.intersection(Region::between(0, length)) else {
        return Ok(Vec::new());
    };
    let loaded = file.load(location, name, region, step(size as f64), methyl)?;
    let Content::Signal(signal) = loaded.into_content() else {
        return Ok(Vec::new());
    };
    Ok(signal.summaries)
}

#[cfg(test)]
mod tests {
    use std::sync::atomic::AtomicBool;
    use std::sync::{Arc, Mutex};

    use genie_core::around::{Anchor, MOST, Scale};
    use genie_core::{Region, Strand};
    use genie_formats::fields::{Rule, Test};

    use super::super::{Methyl, Track, open};
    use super::{Input, Job, Placed, Progress, can_profile, is_signal, read};
    use crate::scratch::Scratch;

    /// A BED file with 13 columns. A line has the contig, the start, the end, the name, the
    /// strand and the thirteenth column.
    fn bed(lines: &[&str]) -> String {
        let line = |line: &&str| {
            let fields: Vec<&str> = line.split(' ').collect();
            let [contig, start, end, name, strand, extra] = fields[..] else {
                panic!("{line}");
            };
            let size = end.parse::<u64>().unwrap() - start.parse::<u64>().unwrap();
            let blocks = format!("{start}\t{end}\t0\t1\t{size}\t0");
            format!("{contig}\t{start}\t{end}\t{name}\t0\t{strand}\t{blocks}\t{extra}\n")
        };
        lines.iter().map(line).collect()
    }

    /// Features on two contigs, a signal on the first contig and a signal on the second, with the
    /// lengths of the contigs.
    fn tracks(scratch: &Scratch) -> ([Track; 3], Vec<u64>) {
        let (first, second) = ("A".repeat(12_000), "C".repeat(6_000));
        let reference = scratch.reference(&[("chr1", &first), ("chr2", &second)]);
        let track = |id, name: &str, text: String| {
            let source = Arc::new(open(scratch.file(name, text)).unwrap());
            Track::new(id, source, &reference.assembly)
        };
        let genes = track(
            1,
            "genes.bed",
            bed(&[
                "chr1 3000 7000 a + keep",
                "chr1 3000 9000 b + keep",
                "chr1 5000 8000 c - keep",
                "chr1 4000 4500 f + drop",
                "chr2 2500 3000 d + keep",
                "chr2 5500 5900 e + keep",
            ]),
        );
        let steps = "chr1\t0\t4000\t1\nchr1\t4000\t8000\t3\nchr1\t8000\t12000\t5\n";
        let first = track(2, "first.bedgraph", steps.to_owned());
        let second = track(3, "second.bedgraph", "chr2\t0\t6000\t2\n".to_owned());
        let contigs = reference.assembly.contigs().iter();
        let lengths = contigs.map(|contig| contig.length).collect();
        ([genes, first, second], lengths)
    }

    /// The rows of the features that keep the thirteenth column, with both signals.
    fn job(scratch: &Scratch, anchor: Anchor, most: usize) -> Job {
        let ([genes, first, second], lengths) = tracks(scratch);
        let rule = Rule {
            label: "Column 13".to_owned(),
            test: Test::Hide("drop".to_owned()),
        };
        let signals = [&first, &second].map(|signal| (Input::of(signal), Methyl::default()));
        Job {
            features: Input::of(&genes),
            rules: vec![rule],
            signals: signals.to_vec(),
            lengths,
            anchor,
            most,
            bands: 3,
        }
    }

    #[test]
    fn feature_tracks_have_the_signal_of_the_shown_signal_tracks_around_them() {
        let scratch = Scratch::new("around-tracks");
        let ([genes, mut first, _], _) = tracks(&scratch);
        assert!(can_profile(&genes) && !can_profile(&first));
        assert!(is_signal(&first) && !is_signal(&genes));
        first.hidden = true;
        assert!(!is_signal(&first));
    }

    fn names(features: &[Placed]) -> Vec<&str> {
        features
            .iter()
            .map(|feature| feature.name.as_str())
            .collect()
    }

    fn empty(values: &[f32]) -> bool {
        values.iter().all(|value| value.is_nan())
    }

    #[test]
    fn rows_have_the_signal_around_the_start_of_each_feature_from_the_highest_mean() {
        let scratch = Scratch::new("around-start");
        let job = job(&scratch, Anchor::Start, MOST);
        let reports = Mutex::new(Vec::new());
        let report = |progress| reports.lock().unwrap().push(progress);
        let profile = read(&job, &AtomicBool::new(false), &report).unwrap();
        assert_eq!(reports.into_inner().unwrap(), [Progress::Found(4, 4)]);
        assert_eq!(
            (names(&profile.features), profile.found),
            (vec!["c", "a", "d", "e"], 4)
        );
        let c = Placed {
            contig: 0,
            span: Region::between(5_000, 8_000),
            strand: Strand::Reverse,
            name: "c".to_owned(),
        };
        assert_eq!(profile.features[0], c);
        let [first, second] = &profile.signals[..] else {
            panic!("{profile:?}");
        };
        assert_eq!(first.matrix.row(0), [[5.0_f32; 50], [3.0; 50]].concat());
        assert_eq!(
            first.matrix.row(1),
            [vec![1.0_f32; 75], vec![3.0; 25]].concat()
        );
        assert!(empty(first.matrix.row(2)) && empty(first.matrix.row(3)));
        let full = Scale {
            full: 5.0,
            signed: false,
        };
        assert_eq!(first.scale, full);
        let means = [
            vec![Some(3.0_f32); 50],
            vec![Some(2.0); 25],
            vec![Some(3.0); 25],
        ];
        assert_eq!(first.profile, means.concat());
        let bands = [
            [vec![Some(100_i8); 50], vec![Some(60); 50]].concat(),
            [vec![Some(20); 75], vec![Some(60); 25]].concat(),
            vec![None; 100],
        ];
        assert_eq!(first.bands, bands);
        assert!(empty(second.matrix.row(0)) && empty(second.matrix.row(1)));
        assert_eq!(second.matrix.row(2), [2.0_f32; 100]);
        assert_eq!(second.matrix.row(3)[..63], [2.0_f32; 63]);
        assert!(empty(&second.matrix.row(3)[63..]));
        assert_eq!(second.profile, [Some(2.0_f32); 100]);
        let bands = [vec![None; 100], vec![None; 100], vec![Some(100_i8); 100]];
        assert_eq!(second.bands, bands);
    }

    #[test]
    fn features_above_the_most_leave_a_sample_spread_over_all_of_them() {
        let scratch = Scratch::new("around-most");
        let profile = read(
            &job(&scratch, Anchor::Body, 2),
            &AtomicBool::new(false),
            &|_| {},
        );
        let profile = profile.unwrap();
        let mut rows = names(&profile.features);
        rows.sort_unstable();
        assert_eq!((rows, profile.found), (vec!["a", "c"], 5));
        let columns = profile.signals.iter().map(|signal| signal.matrix.columns);
        assert_eq!(columns.collect::<Vec<_>>(), [150, 150]);
        let one = read(
            &job(&scratch, Anchor::Start, 1),
            &AtomicBool::new(false),
            &|_| {},
        );
        assert_eq!(names(&one.unwrap().features), ["a"]);
    }

    #[test]
    fn a_stop_ends_the_reading() {
        let scratch = Scratch::new("around-stop");
        let stopped = read(
            &job(&scratch, Anchor::Center, MOST),
            &AtomicBool::new(true),
            &|_| {},
        );
        assert_eq!(stopped, Err("Stopped.".to_owned()));
    }

    #[test]
    fn signal_tracks_have_no_features_to_read() {
        let scratch = Scratch::new("around-kinds");
        let mut job = job(&scratch, Anchor::Start, MOST);
        job.features = job.signals[0].0.clone();
        let answer = read(&job, &AtomicBool::new(false), &|_| {});
        assert_eq!(answer, Err("first.bedgraph has no features.".to_owned()));
    }
}
