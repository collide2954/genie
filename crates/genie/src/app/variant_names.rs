//! The names of variants in the locus box. genie finds an HGVS name on the transcripts of the open
//! tracks. When no open track has a variant, a button under the box asks Ensembl. One click
//! sends one name.

use std::sync::Arc;

use genie_core::hgvs::{self, Hgvs};
use genie_core::{Assembly, Feature, Named, Region};
use genie_formats::ensembl::{self, Site};
use iced::Task;

use super::gnomad::genome_of;
use super::{Genie, Message, Session};
use crate::reference::Reference;
use crate::track::{self, Content, Job, Lift, Source, domains};

/// The bases of a variant on a contig of the open genome.
pub(super) type Place = (usize, Region);
/// A file that genie reads in parts and that finds a feature by its name.
pub(super) type Indexed = (Arc<Source>, Option<Arc<Lift>>);

/// A variant of the locus box that no open track has, for the button that asks Ensembl.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Lookup {
    /// The text in the locus box, which is also the question.
    name: String,
    /// The address of the API with the places on the open genome.
    api: &'static str,
    asking: bool,
}

/// Transcripts to look at for a name, from a track in memory.
#[derive(Debug)]
struct Candidates {
    contig: usize,
    span: Region,
    source: Arc<Source>,
    job: Job,
}

/// The variant that a text names, or nothing when it is not the name of a variant.
fn variant(text: &str) -> Option<String> {
    let text = text.trim();
    hgvs::rs(text).or_else(|| Hgvs::parse(text).map(|_| text.to_owned()))
}

/// Whether one of the names of a transcript is the reference of an HGVS name. A reference
/// without a version fits each version.
fn is_named(names: [&str; 3], reference: &str) -> bool {
    names.iter().any(|name| {
        let bare = name.split_once('.').map_or(*name, |(bare, _)| bare);
        name.eq_ignore_ascii_case(reference) || bare.eq_ignore_ascii_case(reference)
    })
}

/// The places of a name on the transcripts among features, each one time.
fn on_features<'a>(
    features: impl Iterator<Item = (&'a Feature, String)>,
    name: &Hgvs,
) -> Vec<Region> {
    let mut found = Vec::new();
    for (feature, id) in features {
        let names = [feature.name(), feature.id().unwrap_or_default(), &id];
        if !is_named(names, &name.reference) {
            continue;
        }
        if let Some(region) = name.on(feature).filter(|region| !found.contains(region)) {
            found.push(region);
        }
    }
    found
}

/// The transcripts of the tracks in memory that can have a name.
fn candidates(session: &Session, name: &str) -> Vec<Candidates> {
    let tracks = session.tracks.iter().filter_map(|track| {
        let named = track.names.as_deref()?.find(name)?;
        let place = (&session.reference.assembly, named.contig);
        Some(Candidates {
            contig: named.contig,
            span: named.span,
            source: Arc::clone(&track.source),
            job: Job::of(&session.tracks, track, place, (1, 1))?.unfiltered(),
        })
    });
    tracks.collect()
}

/// The places of a name on the open transcripts, each one time. The tracks in memory come
/// first. The files with an index of names come after them, because they can be on a server.
fn on_tracks(
    candidates: &[Candidates],
    indexed: &[Indexed],
    reference: &Reference,
    name: &Hgvs,
) -> Vec<Place> {
    let mut found: Vec<Place> = Vec::new();
    for Candidates {
        contig,
        span,
        source,
        job,
    } in candidates
    {
        let Ok(loaded) = job.load(reference, *span) else {
            continue;
        };
        let Content::Features(annotation) = &loaded.content else {
            continue;
        };
        let features = annotation.features.iter().map(|feature| {
            let fields = track::feature_fields(source, feature);
            (feature, domains::transcript_id(feature, &fields))
        });
        found.extend(
            on_features(features, name)
                .into_iter()
                .map(|region| (*contig, region)),
        );
    }
    if found.is_empty() {
        found = track::lookup_variant(indexed, name, &reference.assembly);
    }
    found.sort_by_key(|(contig, region)| (*contig, region.start(), region.end()));
    found.dedup();
    found
}

/// The places of an answer of Ensembl on the contigs of the open genome, each one time.
fn on_assembly(assembly: &Assembly, sites: &[Site]) -> Vec<Place> {
    let mut found: Vec<Place> = Vec::new();
    for site in sites {
        let place = assembly.find(&site.contig).map(|at| (at, site.region));
        if let Some((contig, region)) = place
            && region.end() <= assembly.contigs()[contig].length
            && !found.contains(&(contig, region))
        {
            found.push((contig, region));
        }
    }
    found
}

impl Genie {
    /// Goes to an HGVS name of the locus box. The transcripts of the open tracks can be on disk,
    /// so a background task looks at them.
    pub(super) fn find_hgvs(
        &mut self,
        text: String,
        name: Hgvs,
        indexed: Vec<Indexed>,
    ) -> Task<Message> {
        let Some(session) = &self.session else {
            return Task::none();
        };
        let assembly = &session.reference.assembly;
        if let Some(region) = name.genomic() {
            let place = assembly
                .find(&name.reference)
                .filter(|contig| region.end() <= assembly.contigs()[*contig].length)
                .map(|contig| (contig, region));
            return self.variant_placed(text, place.as_slice());
        }
        let candidates = candidates(session, &name.reference);
        if candidates.is_empty() && indexed.is_empty() {
            return self.variant_placed(text, &[]);
        }
        let reference = Arc::clone(&session.reference);
        Task::perform(
            async move { on_tracks(&candidates, &indexed, &reference, &name) },
            move |places| Message::VariantPlaced(text.clone(), places),
        )
    }

    /// Goes to the place of a variant on the open transcripts. Without one place, a message under
    /// the box tells why.
    pub(super) fn variant_placed(&mut self, text: String, places: &[Place]) -> Task<Message> {
        // An answer for a text that is not in the box any more is too late.
        if self.looking.is_none() && self.draft.as_ref() != Some(&text) {
            return Task::none();
        }
        let error = match *places {
            [(contig, span)] => {
                let name = text;
                return self.looked(Some(Named { contig, name, span }), String::new());
            }
            [] => format!("No open track has {text}."),
            _ => format!(
                "The open transcripts have {} places for {text}. Type the name of a transcript.",
                places.len()
            ),
        };
        self.looked(None, error)
    }

    /// Shows why the text in the locus box has no place. For a variant of a human genome, a
    /// button can ask Ensembl.
    pub(super) fn not_found(&mut self, error: String) {
        let name = self.draft.as_deref().and_then(variant);
        let Some(name) = name else {
            self.lookup = None;
            self.locus_error = Some(error);
            return;
        };
        let genome = self.session.as_ref();
        let genome = genome.and_then(|session| genome_of(&session.reference));
        self.lookup = genome.and_then(ensembl::api).map(|api| Lookup {
            name: name.clone(),
            api,
            asking: false,
        });
        let several = error.starts_with("The open transcripts");
        let error = if several {
            error
        } else {
            format!("No open track has {name}.")
        };
        self.draft = Some(name);
        self.locus_error = Some(error);
    }

    /// Whether the button that asks Ensembl shows under the locus box.
    pub(super) fn offers_ensembl(&self) -> bool {
        self.locus_error.is_some()
            && self
                .lookup
                .as_ref()
                .is_some_and(|lookup| !lookup.asking && self.draft.as_ref() == Some(&lookup.name))
    }

    /// Asks Ensembl for the variant in the locus box, after a click.
    pub(super) fn ask_ensembl(&mut self) -> Task<Message> {
        if !self.offers_ensembl() {
            return Task::none();
        }
        let Some(lookup) = &mut self.lookup else {
            return Task::none();
        };
        lookup.asking = true;
        let (api, name) = (lookup.api, lookup.name.clone());
        self.locus_error = Some("Ensembl: asking…".to_owned());
        let question = name.clone();
        Task::perform(
            async move { ensembl::ask_at(api, &question) },
            move |answer| Message::VariantAnswered(name.clone(), answer),
        )
    }

    /// Goes to the place that Ensembl gives for a variant, or shows why there is none.
    pub(super) fn ensembl_answered(
        &mut self,
        name: String,
        answer: Result<Vec<Site>, String>,
    ) -> Task<Message> {
        let waits = self
            .lookup
            .as_ref()
            .is_some_and(|lookup| lookup.asking && lookup.name == name);
        if !waits {
            return Task::none();
        }
        if self.draft.as_ref() != Some(&name) {
            self.lookup = None;
            return Task::none();
        }
        let Some(session) = &self.session else {
            return Task::none();
        };
        let places = answer.map(|sites| on_assembly(&session.reference.assembly, &sites));
        let error = match places.as_deref() {
            Ok(&[(contig, span)]) => {
                self.lookup = None;
                return self.looked(Some(Named { contig, name, span }), String::new());
            }
            Ok([]) => format!("Ensembl has no place for {name} on this genome."),
            Ok(places) => format!(
                "Ensembl has {} places for {name}. Type the name of a transcript.",
                places.len()
            ),
            Err(error) => {
                // The next click can ask again, for example after a long wait.
                if let Some(lookup) = &mut self.lookup {
                    lookup.asking = false;
                }
                self.locus_error = Some(error.clone());
                return Task::none();
            }
        };
        self.lookup = None;
        self.locus_error = Some(error);
        Task::none()
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use genie_core::hgvs::Hgvs;
    use genie_core::{Assembly, Contig, Feature, Region, Strand};
    use genie_formats::ensembl::Site;

    use super::{candidates, is_named, on_assembly, on_features, on_tracks, variant};
    use crate::app::{Genie, Message};
    use crate::scratch::Scratch;

    /// A transcript with a coding part from `start`, and one exon to 400 around it.
    fn transcript(name: &str, start: u64) -> Feature {
        Feature::new(name, Region::between(50, 500), Strand::Forward)
            .with_blocks(vec![Region::between(50, 400), Region::between(450, 500)])
            .with_coding(Some(Region::between(start, start + 300)))
            .with_label("GENE1")
    }

    #[test]
    fn variants_have_a_number_of_dbsnp_or_an_hgvs_name() {
        assert_eq!(variant(" RS6265 ").as_deref(), Some("rs6265"));
        assert_eq!(variant(" NM_1.2:c.5C>G ").as_deref(), Some("NM_1.2:c.5C>G"));
        assert_eq!(variant("GENE1"), None);
        assert_eq!(variant("chr1:100-200"), None);
    }

    #[test]
    fn references_without_a_version_fit_each_version() {
        let names = ["GENE1", "", "NM_1.2"];
        for reference in ["NM_1.2", "nm_1.2", "NM_1", "gene1"] {
            assert!(is_named(names, reference), "{reference}");
        }
        for reference in ["NM_1.3", "NM_12", "GENE"] {
            assert!(!is_named(names, reference), "{reference}");
        }
    }

    /// A name with a gene has one place when all transcripts of the gene agree about it.
    #[test]
    fn genes_give_each_place_of_their_transcripts_one_time() {
        let features = [
            transcript("NM_1.2", 60),
            transcript("NM_2.1", 60),
            transcript("NM_3.1", 90),
        ];
        let places = |name: &str, count: usize| {
            let name = Hgvs::parse(name).unwrap();
            let features = features[..count].iter();
            on_features(
                features.map(|feature| (feature, feature.id().unwrap_or_default().to_owned())),
                &name,
            )
        };
        let first = Region::between(64, 65);
        assert_eq!(places("GENE1:c.5C>G", 2), [first]);
        assert_eq!(places("GENE1:c.5C>G", 3), [first, Region::between(94, 95)]);
        assert_eq!(places("NM_2:c.5C>G", 3), [first]);
        assert_eq!(places("NM_9.1:c.5C>G", 3), [] as [Region; 0]);
        assert_eq!(places("NM_2.1:c.900C>G", 3), [] as [Region; 0]);
    }

    /// The ID of a transcript finds it in each kind of file, also without its version.
    #[test]
    fn transcripts_have_their_id_in_each_kind_of_file() {
        let scratch = Scratch::new("variant-name-ids");
        let bed = "chr1\t50\t500\tNM_1.2\t0\t+\t60\t360\t0\t2\t350,50,\t0,400,\tGENE1\tcmpl\tcmpl\t0,0,\n";
        let part = |kind: &str, (start, end): (u32, u32), attributes: &str| {
            format!("chr1\tx\t{kind}\t{start}\t{end}\t.\t+\t.\t{attributes}\n")
        };
        let parts = [
            ("exon", (51, 400)),
            ("exon", (451, 500)),
            ("CDS", (61, 360)),
        ];
        let gtf = "gene_id \"G1\"; transcript_id \"NM_1.2\"; gene_name \"GENE1\";";
        let gff = part("gene", (51, 500), "ID=gene-1;Name=GENE1")
            + &part(
                "mRNA",
                (51, 500),
                "ID=rna-1;Parent=gene-1;transcript_id=NM_1.2",
            )
            + &parts
                .map(|(kind, span)| part(kind, span, "Parent=rna-1"))
                .concat();
        let gtf = part("transcript", (51, 500), gtf)
            + &parts.map(|(kind, span)| part(kind, span, gtf)).concat();
        let files = [("a.bed", bed), ("a.gtf", &gtf), ("a.gff3", &gff)];
        for (file, text) in files {
            let mut genie = Genie::default();
            let reference = scratch.reference(&[("chr1", &"ACGTTGCA".repeat(125))]);
            let _ = genie.update(Message::Opened(Ok(reference)));
            let source = crate::track::open(scratch.file(file, text)).unwrap();
            let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
            let session = genie.session.as_mut().unwrap();
            let assembly = &session.reference.assembly;
            let names = crate::track::names(&session.tracks[0].source, assembly, None).unwrap();
            session.tracks[0].names = Some(Arc::new(names));
            for name in ["NM_1.2:c.5C>G", "nm_1:c.5C>G", "GENE1:c.5C>G"] {
                let name = Hgvs::parse(name).unwrap();
                let found = candidates(session, &name.reference);
                let places = on_tracks(&found, &[], &session.reference, &name);
                assert_eq!(places, [(0, Region::between(64, 65))], "{file} {name:?}");
            }
            assert!(candidates(session, "NM_1.3").is_empty());
        }
    }

    #[test]
    fn answers_keep_the_places_on_the_open_genome() {
        let contig = |name: &str, length| Contig {
            name: name.to_owned(),
            length,
        };
        let assembly = Assembly::new(vec![contig("chr1", 1_000), contig("chr11", 500)]);
        let site = |contig: &str, start: u64| Site {
            contig: contig.to_owned(),
            region: Region::between(start, start + 1),
        };
        let sites = [
            site("LRG_9", 5),
            site("chr11", 99),
            site("chr11", 99),
            site("chr11", 500),
            site("chr1", 999),
        ];
        assert_eq!(
            on_assembly(&assembly, &sites),
            [
                (1, Region::between(99, 100)),
                (0, Region::between(999, 1_000))
            ]
        );
    }
}
