//! The filter of a track on loaded data. The load does this work, as it makes the fields of each
//! feature. That takes longer than a frame of the window.

use std::sync::Arc;

use genie_core::Feature;
use genie_core::review::Reviews;
use genie_core::trio::Trio;
use genie_formats::fields;

use super::{
    Calls, Content, Filter, Loaded, Source, Splices, Track, feature_fields, link_fields,
    variant_fields,
};

/// The filter of a track for the data of a contig, with all that gives fields to its variants.
#[derive(Debug, Clone)]
pub struct Sieve {
    source: Arc<Source>,
    filter: Filter,
    trios: Vec<Trio>,
    reviews: Arc<Reviews>,
    /// The name of the contig in the file.
    contig: Option<String>,
}

/// The review marks are often the same ones in memory, so this compares no long list then.
impl PartialEq for Sieve {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.source, &other.source)
            && self.filter == other.filter
            && self.trios == other.trios
            && self.contig == other.contig
            && (Arc::ptr_eq(&self.reviews, &other.reviews) || self.reviews == other.reviews)
    }
}

/// Data of a load after a filter, with the filter that made it.
#[derive(Debug, PartialEq)]
pub struct Sifted {
    sieve: Sieve,
    data: Arc<Loaded>,
}

impl Sieve {
    /// The filter of a track for a contig, or nothing for a track without a filter.
    pub fn of(track: &Track, contig: usize) -> Option<Self> {
        (!track.filter.is_empty()).then(|| Self {
            source: Arc::clone(&track.source),
            filter: track.filter.clone(),
            trios: track.trios_on(contig),
            reviews: Arc::clone(&track.reviews),
            contig: track.contigs.get(contig).cloned().flatten(),
        })
    }

    /// Puts the data after the filter beside the data of a load.
    pub fn attach(self, loaded: &mut Loaded) {
        let data = self.sift(loaded);
        loaded.sifted = data.map(|data| Box::new(Sifted { sieve: self, data }));
    }

    /// The data that shows with this filter. The load has it, unless the filter, the trios or the
    /// marks changed since then. Data that has no filter gives nothing.
    pub fn shown(&self, loaded: &Loaded) -> Option<Arc<Loaded>> {
        match &loaded.sifted {
            Some(sifted) if sifted.sieve == *self => Some(Arc::clone(&sifted.data)),
            _ => self.sift(loaded),
        }
    }

    fn feature(&self, feature: &Feature) -> Option<Feature> {
        let fields = feature_fields(&self.source, feature);
        let label = self.filter.label.as_deref();
        fields::kept(feature, &fields, &self.filter.rules, label)
    }

    fn sift(&self, loaded: &Loaded) -> Option<Arc<Loaded>> {
        let rules = &self.filter.rules;
        let content = match &loaded.content {
            Content::Features(annotation) => {
                let features = annotation.features.iter();
                let kept = features.filter_map(|feature| self.feature(feature));
                Loaded::features(loaded.region, kept.collect()).into_content()
            }
            Content::Variants(calls) => {
                let variants = calls
                    .variants
                    .iter()
                    .filter(|variant| {
                        let name = self.contig.as_deref();
                        let review = name.and_then(|name| self.reviews.of(name, variant));
                        let fields = variant_fields(&self.source, variant, &self.trios, review);
                        fields::passes(rules, &fields)
                    })
                    .cloned()
                    .collect();
                Content::Variants(Calls {
                    variants,
                    samples: calls.samples,
                })
            }
            Content::Links(links) => {
                let links = links.iter();
                let kept =
                    links.filter(|link| fields::passes(rules, &link_fields(&self.source, link)));
                Content::Links(kept.cloned().collect())
            }
            Content::Junctions(splices) => {
                let kept: Vec<usize> = (0..splices.junctions.len())
                    .filter(|&at| fields::passes(rules, &splices.fields[at]))
                    .collect();
                Content::Junctions(Splices {
                    junctions: kept.iter().map(|&at| splices.junctions[at]).collect(),
                    fields: kept.iter().map(|&at| splices.fields[at].clone()).collect(),
                })
            }
            Content::Reads(_)
            | Content::Signal(_)
            | Content::Segments(_)
            | Content::Contacts(_)
            | Content::Associations(_)
            | Content::Cells(_)
            | Content::Ratio(_)
            | Content::Species(_) => return None,
        };
        Some(Arc::new(Loaded {
            region: loaded.region,
            options: loaded.options,
            content,
            fractions: loaded.fractions.clone(),
            ld: loaded.ld.clone(),
            sifted: None,
        }))
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use genie_core::{Feature, Region};
    use genie_formats::fields::{Rule, Test};

    use super::super::{Content, Job, Loaded, Track, open};
    use crate::scratch::Scratch;

    const PEAKS: &str = "chr1\t10\t20\ta\t0\t+\t10\t20\t0\t1\t10,\t0,\tstrong\n\
                         chr1\t40\t50\tb\t0\t+\t40\t50\t0\t1\t10,\t0,\tweak\n\
                         chr1\t70\t80\tc\t0\t+\t70\t80\t0\t1\t10,\t0,\tstrong\n";

    fn names(data: &Loaded) -> Vec<&str> {
        let Content::Features(annotation) = &data.content else {
            panic!("expected features");
        };
        let features = annotation.features.iter();
        features.map(Feature::name).collect()
    }

    /// The load of a track filters its data, so the window takes the result as it is. When the
    /// filter changes while the data loads, the window filters the data with the new one.
    #[test]
    fn a_load_filters_the_data_for_the_window() {
        let scratch = Scratch::new("sieve");
        let reference = scratch.reference(&[("chr1", &"A".repeat(1_000))]);
        let source = Arc::new(open(scratch.file("peaks.bed", PEAKS)).unwrap());
        let mut track = Track::new(1, source, &reference.assembly);
        let whole = Region::between(0, 1_000);
        let only = |value: &str| {
            vec![Rule {
                label: "Column 13".to_owned(),
                test: Test::Keep(value.to_owned()),
            }]
        };
        let load = |track: &Track| {
            let place = (&reference.assembly, 0);
            let job = Job::of(&[], track, place, (1_000, 1)).unwrap();
            Arc::new(job.for_window(track).load(&reference, whole).unwrap())
        };
        let accept = |track: &mut Track, data: &Arc<Loaded>| {
            track.slot.wanted = Some((0, whole));
            track.accept_at(0, 0, whole, Ok(Arc::clone(data)));
        };

        let plain = load(&track);
        assert!(plain.sifted.is_none());
        track.filter.rules = only("strong");
        let data = load(&track);
        assert_eq!(names(&data), ["a", "b", "c"]);
        accept(&mut track, &data);
        let shown = track.slot.shown.clone().unwrap();
        assert_eq!(names(&shown), ["a", "c"]);
        assert!(Arc::ptr_eq(&shown, &data.sifted.as_ref().unwrap().data));

        track.filter.rules = only("weak");
        accept(&mut track, &data);
        assert_eq!(names(track.slot.shown.as_ref().unwrap()), ["b"]);
        track.filter.rules.clear();
        accept(&mut track, &data);
        assert!(track.slot.shown.is_none());
    }
}
