//! Pangenome graphs in GFA files, from `minigraph`, Minigraph-Cactus, PGGB and `vg`. The bubbles of
//! a graph become the records of a VCF file, with a column for each haplotype.

use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::BufRead;

use genie_core::codon::complement;
use genie_core::graph::{Bubbles, Graph, Site, Step, Walk};
use genie_core::variant::Variant;
use genie_core::{Region, Strand};

use crate::{Error, Reason, vcf};

/// The most bases of the segments and the most steps of the walks.
const MOST: Most = Most {
    segments: 1 << 31,
    bases: 1 << 30,
    steps: 200_000_000,
};
/// The longest allele that a record has as bases. A longer one has a symbol and its length.
const LONGEST: u64 = 1_000;
/// The most segments of an allele that a record names.
const NAMED: usize = 20;
/// The names of common references, and the first letters of others. A person can have a name such
/// as HG002, so `hg` alone is no reference.
const KNOWN: [&str; 6] = ["hg19", "hg38", "hs1", "mm10", "mm39", "ref"];
const STARTS: [&str; 5] = ["grch", "grcm", "chm13", "t2t", "reference"];

/// True for a GFA file, which can be compressed.
pub fn is_name(name: &str) -> bool {
    let name = name.to_ascii_lowercase();
    let name = name.strip_suffix(".gz").unwrap_or(&name);
    [".gfa", ".rgfa"].iter().any(|end| name.ends_with(end))
}

/// The most segments, bases of segments, and steps of walks that genie reads.
#[derive(Clone, Copy)]
struct Most {
    segments: usize,
    bases: usize,
    steps: usize,
}

/// A graph with the sequences and the names of its segments.
#[derive(Debug, Default)]
pub struct Pangenome {
    pub graph: Graph,
    bases: Vec<u8>,
    /// The first base of each segment, or nothing for a segment without a sequence.
    starts: Vec<Option<usize>>,
    names: Vec<Box<str>>,
}

/// The name and the text of each INFO field of the records.
pub fn infos() -> Vec<(String, String)> {
    [
        ("AC", "Haplotypes with each allele"),
        ("AN", "Haplotypes with an allele"),
        ("AF", "Part of the haplotypes with each allele"),
        ("NODES", "Segments of each allele in the graph"),
    ]
    .map(|(key, text)| (key.to_owned(), text.to_owned()))
    .to_vec()
}

/// The place of a segment on a reference, from the tags of `minigraph`.
struct Place {
    contig: String,
    start: u64,
    segment: u32,
}

/// The first reading of a file, which finds the segments and the names of the references.
#[derive(Default)]
struct Segments {
    found: Pangenome,
    ids: HashMap<Box<str>, u32>,
    places: Vec<Place>,
    references: Vec<String>,
}

fn format(line: u64, reason: Reason) -> Error {
    Error::Format { line, reason }
}

/// Reads each line of a text without its end.
fn lines(
    mut reader: impl BufRead,
    mut each: impl FnMut(&str) -> Result<(), Reason>,
) -> Result<(), Error> {
    let mut line = Vec::new();
    for number in 1.. {
        line.clear();
        if reader.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        let text = std::str::from_utf8(line.trim_ascii_end());
        let text = text.map_err(|_| format(number, Reason::BadLine))?;
        each(text).map_err(|reason| format(number, reason))?;
    }
    Ok(())
}

fn tag<'a>(fields: impl Iterator<Item = &'a str>, name: &str) -> Option<&'a str> {
    let mut found = fields.filter_map(|field| field.strip_prefix(name));
    found.next()
}

impl Segments {
    fn line(&mut self, line: &str, most: Most) -> Result<(), Reason> {
        let mut fields = line.split('\t');
        match fields.next() {
            Some("H") => {
                let version = tag(fields.clone(), "VN:Z:").unwrap_or_default();
                if version.starts_with('2') {
                    return Err(Reason::GfaVersion);
                }
                let names = tag(fields, "RS:Z:").unwrap_or_default();
                let names = names.split([' ', ',']).filter(|name| !name.is_empty());
                self.references.extend(names.map(str::to_owned));
            }
            Some("S") => self.segment(fields, most)?,
            _ => {}
        }
        Ok(())
    }

    fn segment<'a>(
        &mut self,
        mut fields: impl Iterator<Item = &'a str> + Clone,
        most: Most,
    ) -> Result<(), Reason> {
        let name = fields.next().ok_or(Reason::MissingField)?;
        let bases = fields.next().ok_or(Reason::MissingField)?;
        let found = &mut self.found;
        let id = u32::try_from(found.names.len()).map_err(|_| Reason::LargeGraph)?;
        let length = if bases == "*" {
            let length = tag(fields.clone(), "LN:i:").ok_or(Reason::MissingField)?;
            found.starts.push(None);
            length.parse().map_err(|_| Reason::BadNumber)?
        } else {
            found.starts.push(Some(found.bases.len()));
            found
                .bases
                .extend(bases.bytes().map(|base| base.to_ascii_uppercase()));
            bases.len() as u64
        };
        found.graph.lengths.push(length);
        found.names.push(name.into());
        if found.names.len() > most.segments || found.bases.len() > most.bases {
            return Err(Reason::LargeGraph);
        }
        self.ids.insert(name.into(), id);
        if tag(fields.clone(), "SR:i:") == Some("0")
            && let Some(contig) = tag(fields.clone(), "SN:Z:")
            && let Some(start) = tag(fields, "SO:i:")
        {
            self.places.push(Place {
                contig: contig.rsplit('#').next().unwrap_or(contig).to_owned(),
                start: start.parse().map_err(|_| Reason::BadNumber)?,
                segment: id,
            });
        }
        Ok(())
    }

    /// The step of the name of a segment and a strand.
    fn step(&self, name: &str, reverse: bool) -> Result<Step, Reason> {
        let id = self.ids.get(name).ok_or(Reason::UnknownSegment)?;
        Ok(Step::new(*id, reverse))
    }

    /// The steps of a walk such as `>12<13`.
    fn walk(&self, text: &str) -> Result<Vec<Step>, Reason> {
        let mut rest = text;
        let mut steps = Vec::new();
        while let Some(side) = rest.bytes().next().filter(|_| rest != "*") {
            if !matches!(side, b'>' | b'<') {
                return Err(Reason::BadLine);
            }
            let end = rest[1..].find(['>', '<']).map_or(rest.len(), |end| end + 1);
            steps.push(self.step(&rest[1..end], side == b'<')?);
            rest = &rest[end..];
        }
        Ok(steps)
    }

    /// The steps of a path such as `12+,13-`.
    fn path(&self, text: &str) -> Result<Vec<Step>, Reason> {
        let steps = text
            .split(',')
            .filter(|step| !step.is_empty() && *step != "*");
        steps
            .map(|step| {
                let (name, reverse) = strand(step)?;
                self.step(name, reverse)
            })
            .collect()
    }

    /// The walks of the reference in a file of `minigraph`, whose segments have their places.
    fn reference(&mut self) {
        let mut places = std::mem::take(&mut self.places);
        places.sort_by(|a, b| (&a.contig, a.start).cmp(&(&b.contig, b.start)));
        let graph = &mut self.found.graph;
        let mut end = None;
        for place in places {
            let step = Step::new(place.segment, false);
            let goes_on = end == Some(place.start)
                && (graph.walks.last()).is_some_and(|walk| walk.contig == place.contig);
            end = Some(place.start + graph.lengths[place.segment as usize]);
            match graph.walks.last_mut().filter(|_| goes_on) {
                Some(walk) => walk.steps.push(step),
                None => graph.walks.push(Walk {
                    haplotype: 0,
                    contig: place.contig,
                    start: place.start,
                    steps: vec![step],
                }),
            }
        }
        if !graph.walks.is_empty() {
            graph.haplotypes = vec!["reference".to_owned()];
            graph.references = vec![0];
        }
    }
}

/// The name of a segment and its strand, which is the last letter of a step such as `12-`.
fn strand(step: &str) -> Result<(&str, bool), Reason> {
    if let Some(name) = step.strip_suffix('+') {
        return Ok((name, false));
    }
    step.strip_suffix('-')
        .map(|name| (name, true))
        .ok_or(Reason::BadLine)
}

/// The haplotype, the contig and the start of a path. A name such as `HG002#1#chr20[500-900]` has
/// all of them, and `grch38#chr20` is a sample with one haplotype. Another name, such as `HG002#1`,
/// is the haplotype and the contig.
fn path_name(name: &str) -> (String, &str, u64) {
    let (name, start) = match name
        .strip_suffix(']')
        .and_then(|name| name.rsplit_once('['))
    {
        Some((name, range)) => {
            let start = range.split('-').next().and_then(|start| start.parse().ok());
            (name, start.unwrap_or(0))
        }
        None => (name, 0),
    };
    let mut parts = name.splitn(4, '#');
    match (parts.next(), parts.next(), parts.next()) {
        (Some(sample), Some(number), Some(contig)) => (haplotype(sample, number), contig, start),
        (Some(sample), Some(contig), None) if contig.parse::<u32>().is_err() => {
            (sample.to_owned(), contig, start)
        }
        _ => (name.to_owned(), name, start),
    }
}

/// The name of a haplotype. The only one of a sample has the number 0, which its name leaves out.
fn haplotype(sample: &str, number: &str) -> String {
    if number == "0" {
        sample.to_owned()
    } else {
        format!("{sample}#{number}")
    }
}

/// The second reading of a file, which finds the walks and the links.
struct Walks<'a> {
    segments: &'a Segments,
    graph: Graph,
    ids: HashMap<String, usize>,
    steps: usize,
    /// The most steps of all walks.
    most: usize,
}

impl Walks<'_> {
    fn line(&mut self, line: &str) -> Result<(), Reason> {
        let mut fields = line.split('\t');
        let mut next = || fields.next().ok_or(Reason::MissingField);
        match next()? {
            "W" => {
                let name = haplotype(next()?, next()?);
                let (contig, start) = (next()?, next()?);
                let start = if start == "*" { "0" } else { start };
                let start = start.parse().map_err(|_| Reason::BadNumber)?;
                next()?;
                let steps = self.segments.walk(next()?)?;
                self.add(name, contig, start, steps)
            }
            "P" => {
                let (name, contig, start) = path_name(next()?);
                let steps = self.segments.path(next()?)?;
                self.add(name, contig, start, steps)
            }
            "L" => {
                let mut side = || {
                    let name = next()?;
                    self.segments.step(name, next()? == "-")
                };
                let pair = (side()?, side()?);
                let overlap = next().unwrap_or("*");
                if overlap
                    .bytes()
                    .any(|letter| (b'1'..=b'9').contains(&letter))
                {
                    return Err(Reason::OverlapGraph);
                }
                self.graph.links.push(pair);
                Ok(())
            }
            _ => Ok(()),
        }
    }

    fn add(
        &mut self,
        name: String,
        contig: &str,
        start: u64,
        steps: Vec<Step>,
    ) -> Result<(), Reason> {
        self.steps += steps.len();
        if self.steps > self.most {
            return Err(Reason::LargeGraph);
        }
        let haplotypes = &mut self.graph.haplotypes;
        let haplotype = *self.ids.entry(name).or_insert_with_key(|name| {
            haplotypes.push(name.clone());
            haplotypes.len() - 1
        });
        self.graph.walks.push(Walk {
            haplotype,
            contig: contig.to_owned(),
            start,
            steps,
        });
        Ok(())
    }
}

/// The haplotypes that can be the reference. The header names them, or their names are those of
/// common references. Else it is the first one.
fn references(haplotypes: &[String], named: &[String]) -> Vec<usize> {
    let is_of = |haplotype: &str, sample: &str| {
        let rest = haplotype.strip_prefix(sample);
        rest.is_some_and(|rest| rest.is_empty() || rest.starts_with('#'))
    };
    let all = || haplotypes.iter().enumerate();
    let mut found: Vec<usize> = Vec::new();
    for sample in named {
        found.extend(
            all()
                .filter(|(_, name)| is_of(name, sample))
                .map(|(at, _)| at),
        );
    }
    if found.is_empty() {
        let is_known = |name: &str| {
            let name = name.to_ascii_lowercase();
            let sample = name.split('#').next().unwrap_or_default();
            KNOWN.contains(&sample) || STARTS.iter().any(|start| sample.starts_with(start))
        };
        found.extend(all().filter(|(_, name)| is_known(name)).map(|(at, _)| at));
    }
    if found.is_empty() && !haplotypes.is_empty() {
        found.push(0);
    }
    found
}

/// Reads a graph. The file opens two times, because its walks can come before its segments.
pub fn read<R: BufRead>(open: impl FnMut() -> Result<R, Error>) -> Result<Pangenome, Error> {
    read_to(MOST, open)
}

/// Reads a graph with no more segments, bases and steps than `most`.
fn read_to<R: BufRead>(
    most: Most,
    mut open: impl FnMut() -> Result<R, Error>,
) -> Result<Pangenome, Error> {
    let mut segments = Segments::default();
    lines(open()?, |line| segments.line(line, most))?;
    let mut walks = Walks {
        segments: &segments,
        graph: Graph::default(),
        ids: HashMap::new(),
        steps: 0,
        most: most.steps,
    };
    lines(open()?, |line| {
        if line.is_empty() {
            Ok(())
        } else {
            walks.line(line)
        }
    })?;
    let graph = walks.graph;
    if graph.walks.is_empty() {
        segments.reference();
        segments.found.graph.links = graph.links;
    } else {
        let lengths = std::mem::take(&mut segments.found.graph.lengths);
        segments.found.graph = Graph {
            lengths,
            references: references(&graph.haplotypes, &segments.references),
            // The walks tell all that the links do.
            links: Vec::new(),
            ..graph
        };
    }
    if segments.found.graph.references.is_empty() {
        return Err(Error::Invalid(Reason::NoGraphReference));
    }
    Ok(segments.found)
}

impl Pangenome {
    /// The bases of some steps, or nothing when a segment has no sequence.
    fn text(&self, steps: &[Step]) -> Option<String> {
        let mut text = Vec::new();
        for step in steps {
            let start = self.starts[step.segment()]?;
            let length = usize::try_from(self.graph.lengths[step.segment()]).ok()?;
            let bases = &self.bases[start..start + length];
            if step.is_reverse() {
                text.extend(bases.iter().rev().map(|base| complement(*base)));
            } else {
                text.extend(bases);
            }
        }
        String::from_utf8(text).ok()
    }

    /// The bubbles of the graph on a reference.
    pub fn bubbles(&self, reference: usize) -> Bubbles {
        let same = |one: &[Step], other: &[Step]| self.is_same(one, other);
        self.graph.bubbles(reference, same)
    }

    /// True for ways with the same bases. A segment without a sequence is the same as itself only.
    fn is_same(&self, one: &[Step], other: &[Step]) -> bool {
        if one == other {
            return true;
        }
        self.length(one) == self.length(other)
            && (self.text(one)).is_some_and(|text| self.text(other) == Some(text))
    }

    fn length(&self, steps: &[Step]) -> u64 {
        steps
            .iter()
            .map(|step| self.graph.lengths[step.segment()])
            .sum()
    }

    /// The name of some steps, for example `>12<13`. A long one ends with `…`.
    fn name(&self, steps: &[Step]) -> String {
        let mut name = String::new();
        for step in steps.iter().take(NAMED) {
            let side = if step.is_reverse() {
                Strand::Reverse
            } else {
                Strand::Forward
            };
            name.push(if side == Strand::Reverse { '<' } else { '>' });
            name.push_str(&self.names[step.segment()]);
        }
        if steps.len() > NAMED {
            name.push('…');
        }
        if name.is_empty() {
            ".".to_owned()
        } else {
            name
        }
    }

    /// The steps of the reference walk from one place to another.
    fn reference(&self, reference: usize, site: &Site) -> &[Step] {
        let mut walks = self.graph.walks.iter();
        let walk = walks
            .by_ref()
            .filter(|walk| walk.haplotype == reference)
            .nth(site.walk);
        let [from, to] = site.ends.map(|end| end as usize);
        walk.map_or(&[], |walk| &walk.steps[from..=to])
    }

    /// The bubbles of a region as variants. Each row is a haplotype of the graph.
    pub fn variants(
        &self,
        (reference, bubbles): (usize, &Bubbles),
        (contig, region): (&str, Region),
        rows: &[usize],
    ) -> Result<Vec<Variant>, Error> {
        let mut found = Vec::new();
        for site in bubbles.within(contig, region) {
            let line = self.record((reference, bubbles), contig, site, rows);
            let variant = vcf::parse(&line, &[]).map_err(Error::Invalid)?;
            found.extend(variant.map(|(_, variant)| variant));
        }
        Ok(found)
    }

    /// The line of a VCF file for a bubble.
    fn record(
        &self,
        (reference, bubbles): (usize, &Bubbles),
        contig: &str,
        site: &Site,
        rows: &[usize],
    ) -> String {
        let steps = self.reference(reference, site);
        let (before, inside, after) = match steps {
            [before, inside @ .., after] => (*before, inside, *after),
            _ => return String::new(),
        };
        let own = self.text(inside).filter(|_| site.span.len() <= LONGEST);
        let others: Option<Vec<String>> = (site.alleles.iter())
            .map(|allele| {
                self.text(&allele.steps)
                    .filter(|_| self.length(&allele.steps) <= LONGEST)
            })
            .collect();
        let base = self.text(&[before]).unwrap_or_default();
        let base = base.chars().next_back().unwrap_or('N');
        let start = site.span.start();
        let mut info = String::new();
        let (position, own, others) = if let (Some(own), Some(others)) = (own, others) {
            let is_bare = own.is_empty() || others.iter().any(String::is_empty);
            if is_bare {
                // An allele without bases has the base before it, as VCF needs.
                let with = |text: &String| format!("{base}{text}");
                (start.max(1), with(&own), others.iter().map(with).collect())
            } else {
                (start + 1, own, others)
            }
        } else {
            let length = site.span.len();
            let lengths: Vec<u64> = site
                .alleles
                .iter()
                .map(|allele| self.length(&allele.steps))
                .collect();
            let kind = |other: &u64| match other.cmp(&length) {
                std::cmp::Ordering::Greater => "INS",
                std::cmp::Ordering::Less => "DEL",
                std::cmp::Ordering::Equal => "CPX",
            };
            let sizes: Vec<String> = lengths
                .iter()
                .map(|other| (i128::from(*other) - i128::from(length)).to_string())
                .collect();
            let first = lengths.first().map_or("CPX", kind);
            let end = site.span.end().max(1);
            let _ = write!(info, "SVTYPE={first};SVLEN={};END={end};", sizes.join(","));
            let symbols = lengths.iter().map(|other| format!("<{}>", kind(other)));
            (start.max(1), base.to_string(), symbols.collect())
        };
        let calls: Vec<Option<usize>> = rows
            .iter()
            .map(|haplotype| bubbles.call(*haplotype, site))
            .collect();
        let known = calls.iter().flatten().count();
        let counts: Vec<usize> = (1..=site.alleles.len())
            .map(|allele| calls.iter().filter(|call| **call == Some(allele)).count())
            .collect();
        if known > 0 {
            let shares = counts
                .iter()
                .map(|count| format!("{:.3}", *count as f64 / known as f64));
            let shares: Vec<String> = shares.collect();
            let counts: Vec<String> = counts.iter().map(ToString::to_string).collect();
            let _ = write!(
                info,
                "AC={};AN={known};AF={};",
                counts.join(","),
                shares.join(",")
            );
        }
        let names: Vec<String> = site
            .alleles
            .iter()
            .map(|allele| self.name(&allele.steps))
            .collect();
        let _ = write!(info, "NODES={}", names.join(","));
        let id = self.name(&[before, after]);
        let others = others.join(",");
        let mut line = format!("{contig}\t{position}\t{id}\t{own}\t{others}\t.\t.\t{info}");
        if !rows.is_empty() {
            line.push_str("\tGT");
        }
        for call in calls {
            match call {
                Some(allele) => {
                    let _ = write!(line, "\t{allele}");
                }
                None => line.push_str("\t."),
            }
        }
        line
    }
}

#[cfg(test)]
mod tests {
    use std::fmt::Write as _;

    use genie_core::Region;
    use genie_core::variant::{Call, Kind, Sv};

    use super::{
        LONGEST, Most, NAMED, Pangenome, infos, is_name, path_name, read, read_to, references,
    };
    use crate::Error;
    use crate::error::Reason;

    /// The walks come before the segments, and the second haplotype of the sample is on the other
    /// strand.
    const WALKS: &str = "H\tVN:Z:1.1\tRS:Z:GRCh38 CHM13\n\
        W\tGRCh38\t0\tchr20\t100\t120\t>1>2>4>5\n\
        W\tCHM13\t0\tchr20\t0\t17\t>1>4>5\n\
        W\tHG002\t1\tcontig7\t0\t20\t>1>3>4>5\n\
        W\tHG002\t2\tcontig9\t*\t*\t<5<6<4<2<1\n\n\
        S\t1\tACGTA\nS\t2\tggc\nS\t3\tTTC\nS\t4\tCCATG\nS\t5\tTTAAGGC\nS\t6\tGATTA\n\
        L\t1\t+\t2\t+\t0M\n";

    fn graph(text: &str) -> Result<Pangenome, Error> {
        read(|| Ok(text.as_bytes()))
    }

    /// The records of all bubbles of a contig on the first reference, with these rows.
    fn records(graph: &Pangenome, contig: &str, rows: &[usize]) -> Vec<String> {
        let reference = graph.graph.references[0];
        let bubbles = graph.bubbles(reference);
        let sites = bubbles.within(contig, Region::between(0, 1_000_000));
        sites
            .map(|site| graph.record((reference, &bubbles), contig, site, rows))
            .collect()
    }

    #[test]
    fn walks_give_the_alleles_of_the_haplotypes() {
        let graph = graph(WALKS).unwrap();
        let names = ["GRCh38", "CHM13", "HG002#1", "HG002#2"];
        assert_eq!(graph.graph.haplotypes, names);
        assert_eq!(graph.graph.references, [0, 1]);
        assert_eq!(graph.graph.links, []);
        assert_eq!(
            records(&graph, "chr20", &[2, 3]),
            [
                "chr20\t105\t>1>4\tAGGC\tA,ATTC\t.\t.\t\
                 AC=0,1;AN=2;AF=0.000,0.500;NODES=.,>3\tGT\t2\t0",
                "chr20\t113\t>4>5\tG\tGGATTA\t.\t.\tAC=1;AN=2;AF=0.500;NODES=>6\tGT\t0\t1",
            ]
        );
        // The other reference has other positions, and the alleles go the other way.
        let bubbles = graph.bubbles(1);
        let found = graph.variants((1, &bubbles), ("chr20", Region::between(0, 9)), &[2, 3]);
        let found = found.unwrap();
        assert_eq!(found.len(), 1);
        assert_eq!(
            (found[0].reference.as_str(), found[0].kind()),
            ("A", Kind::Insertion)
        );
        assert_eq!(found[0].calls, [Call::Alternate, Call::Alternate]);
        assert_eq!(found[0].genotypes, [[Some(2); 2], [Some(1); 2]]);
        assert_eq!(found[0].id, ">1>4");
    }

    /// A path has the names of `vg` and PGGB, or one name for a contig.
    #[test]
    fn paths_are_walks_too() {
        let text = "S\ts1\tAC\nS\ts2\tG\nS\ts3\tT\nS\ts4\tCC\n\
            P\tchm#0#chr1[5-10]\ts1+,s2+,s4+\t*\n\
            P\thg38#0#chr1\ts1+,s2+,s4+\t*,*\n\
            P\ta#1#x\ts4-,s3-,s1-\t*\n\
            P\tb#1#x\t*\t*\n";
        let graph = graph(text).unwrap();
        assert_eq!(graph.graph.references, [1]);
        let wanted = "chr1\t3\t>s1>s4\tG\tT\t.\t.\tAC=1;AN=1;AF=1.000;NODES=>s3\tGT\t1\t.";
        assert_eq!(records(&graph, "chr1", &[2, 3]), [wanted]);
        assert_eq!(graph.graph.walks[0].start, 5);
    }

    /// Segments of a graph can have the same bases. A way with the bases of the reference is no
    /// variant, and two ways with the same bases are one allele. A segment without a sequence is
    /// the same as itself only.
    #[test]
    fn ways_with_the_same_bases_are_one_allele() {
        let text = |ways: &str| {
            format!(
                "S\t1\tAC\nS\t2\tGA\nS\t3\tG\nS\t4\tA\nS\t5\tTC\nS\t6\tCC\nS\t7\t*\tLN:i:2\n\
                 S\t8\t*\tLN:i:2\nP\tref\t1+,2+,6+\t*\n{ways}"
            )
        };
        let calls = |ways: &str| records(&graph(&text(ways)).unwrap(), "ref", &[1, 2, 3]);
        // The reverse of segment 5 is GA too.
        let same = "P\ta\t1+,3+,4+,6+\t*\nP\tb\t1+,5-,6+\t*\nP\tc\t1+,2+,6+\t*\n";
        assert_eq!(calls(same), [""; 0]);
        let two = "P\ta\t1+,4+,3+,6+\t*\nP\tb\t1+,5-,6+\t*\nP\tc\t1+,5+,6+\t*\n";
        assert_eq!(
            calls(two),
            [
                "ref\t3\t>1>6\tGA\tAG,TC\t.\t.\tAC=1,1;AN=3;AF=0.333,0.333;NODES=>4>3,>5\tGT\t1\t0\t2"
            ]
        );
        let unknown = "P\ta\t1+,7+,6+\t*\nP\tb\t1+,8+,6+\t*\nP\tc\t1+,7+,6+\t*\n";
        let found = calls(unknown);
        assert_eq!(found.len(), 1);
        assert!(found[0].ends_with("NODES=>7,>8\tGT\t1\t2\t1"), "{found:?}");
    }

    /// The files of `minigraph` have the places of the segments and the links. They have no
    /// haplotypes.
    #[test]
    fn minigraph_files_have_places() {
        let text = "S\ts3\tTTT\tLN:i:3\tSN:Z:GRCh38#0#chr1\tSO:i:7\tSR:i:0\n\
            S\ts1\tACG\tLN:i:3\tSN:Z:GRCh38#0#chr1\tSO:i:0\tSR:i:0\n\
            S\ts2\tGGCC\tLN:i:4\tSN:Z:GRCh38#0#chr1\tSO:i:3\tSR:i:0\n\
            S\ts4\tA\tLN:i:1\tSN:Z:HG002#1#c\tSO:i:3\tSR:i:1\n\
            S\ts5\tAA\tLN:i:2\tSN:Z:GRCh38#0#chr2\tSO:i:0\tSR:i:0\n\
            S\ts6\tAA\tLN:i:2\tSN:Z:GRCh38#0#chr2\tSO:i:9\tSR:i:0\n\
            L\ts1\t+\ts2\t+\t0M\nL\ts2\t+\ts3\t+\t0M\nL\ts1\t+\ts4\t+\t0M\n\
            L\ts3\t-\ts4\t-\t0M\n";
        let graph = graph(text).unwrap();
        let starts: Vec<(&str, u64, usize)> = graph
            .graph
            .walks
            .iter()
            .map(|walk| (walk.contig.as_str(), walk.start, walk.steps.len()))
            .collect();
        assert_eq!(starts, [("chr1", 0, 3), ("chr2", 0, 1), ("chr2", 9, 1)]);
        assert_eq!(
            records(&graph, "chr1", &[]),
            ["chr1\t4\t>s1>s3\tGGCC\tA\t.\t.\tNODES=>s4"]
        );
    }

    /// A long allele has a symbol with its length, and so has one without a sequence.
    #[test]
    fn long_alleles_have_symbols() {
        let of = |second: &str, third: &str| {
            let text = format!(
                "S\t1\tAC\nS\t2\t{second}\nS\t3\t{third}\nS\t4\tCC\n\
                 P\tref\t1+,2+,4+\t*\nP\ta\t1+,3-,4+\t*\nP\tb\t1+,4+\t*\n"
            );
            let graph = graph(&text).unwrap();
            let found = records(&graph, "ref", &[1]);
            let bubbles = graph.bubbles(0);
            let region = Region::between(0, 5_000);
            let variants = graph
                .variants((0, &bubbles), ("ref", region), &[1])
                .unwrap();
            (found[0].clone(), variants[0].clone())
        };
        let long = "G".repeat(LONGEST as usize + 1);
        let (line, variant) = of(&long, "T");
        assert_eq!(
            line,
            "ref\t2\t>1>4\tC\t<DEL>,<DEL>\t.\t.\tSVTYPE=DEL;SVLEN=-1000,-1001;END=1003;\
             AC=1,0;AN=1;AF=1.000,0.000;NODES=<3,.\tGT\t1"
        );
        let structure = variant.structure.unwrap();
        assert_eq!(
            (structure.kind, structure.length),
            (Sv::Deletion, Some(1_000))
        );
        assert_eq!(variant.span.end(), 1_003);
        // An allele of the longest size still has its bases.
        let (line, _) = of(&long[1..], "T");
        assert!(line.starts_with("ref\t2\t>1>4\tCGGGG"));
        let (line, _) = of("T", &long);
        assert!(line.contains("\t<INS>,<DEL>\t.\t.\tSVTYPE=INS;SVLEN=1000,-1;END=3;"));
        let (line, _) = of("GTT", "*\tLN:i:3");
        assert!(line.contains("\t<CPX>,<DEL>\t.\t.\tSVTYPE=CPX;SVLEN=0,-3;END=5;"));
    }

    /// An allele of too many segments has the names of the first ones.
    #[test]
    fn long_names_are_cut() {
        let mut text = String::from("S\ta\tA\nS\tb\tC\n");
        let steps: Vec<String> = (0..=NAMED).map(|step| format!("{step}+")).collect();
        for step in 0..=NAMED {
            let _ = writeln!(text, "S\t{step}\tG");
        }
        let steps = steps.join(",");
        let _ = writeln!(text, "P\tref\ta+,b+\t*\nP\tx\ta+,{steps},b+\t*");
        let line = records(&graph(&text).unwrap(), "ref", &[1]).remove(0);
        assert!(line.contains(">18>19…\tGT"), "{line}");
        let text = text.replace(&steps, steps.strip_prefix("0+,").unwrap());
        let line = records(&graph(&text).unwrap(), "ref", &[1]).remove(0);
        assert!(line.contains(">19>20\tGT"), "{line}");
    }

    /// The header names the samples of the references. Else their names tell it.
    #[test]
    fn headers_name_the_references() {
        let walks = WALKS.replace("RS:Z:GRCh38 CHM13", "RS:Z:HG002");
        let found = graph(&walks).unwrap().graph;
        assert_eq!(found.haplotypes[found.references[0]], "HG002#1");
        assert_eq!(found.references.len(), 2);
    }

    #[test]
    fn graphs_have_a_limit() {
        let text = "S\t1\tACG\nS\t2\tTT\nW\ta\t0\tx\t0\t5\t>1>2\nP\tb\t1+\t*\n";
        let read = |segments, bases, steps| {
            let most = Most {
                segments,
                bases,
                steps,
            };
            read_to(most, || Ok(text.as_bytes())).map_err(|error| error.to_string())
        };
        assert_eq!(read(2, 5, 3).unwrap().graph.walks.len(), 2);
        let large = |line| {
            Error::Format {
                line,
                reason: Reason::LargeGraph,
            }
            .to_string()
        };
        assert_eq!(read(1, 5, 3).err(), Some(large(2)));
        assert_eq!(read(2, 4, 3).err(), Some(large(2)));
        assert_eq!(read(2, 5, 2).err(), Some(large(4)));
    }

    #[test]
    fn wrong_graphs_say_so() {
        let error = |text: &str| graph(text).err().unwrap().to_string();
        assert_eq!(
            error("H\tVN:Z:2.0\n"),
            "Line 1: genie reads GFA files of version 1."
        );
        assert!(error("S\t1\tA\nL\t1\t+\t1\t+\t55M\n").starts_with("Line 2: the segments overlap"));
        let missing = "Line 2: the line names a segment that is not in the file.";
        assert_eq!(error("S\t1\tA\nP\tx\t2+\t*\n"), missing);
        assert_eq!(error("S\t1\tA\nW\ta\t0\tx\t0\t1\t>2\n"), missing);
        assert_eq!(error("S\t1\n"), "Line 1: a field is missing.");
        assert_eq!(error("S\t1\t*\n"), "Line 1: a field is missing.");
        assert_eq!(error("S\t1\t*\tLN:i:x\n"), "Line 1: a number is not valid.");
        let bad = "Line 2: the line is not a section or an entry.";
        assert_eq!(error("S\t1\tA\nP\tx\t1\t*\n"), bad);
        assert_eq!(error("S\t1\tA\nW\ta\t0\tx\t0\t1\t1+\n"), bad);
        let none = "The graph has no walks, no paths and no places on a reference.";
        assert_eq!(error("S\t1\tA\nL\t1\t+\t1\t+\t0M\n"), none);
        assert_eq!(error(""), none);
        // A walk without a step has no bubble.
        assert_eq!(records(&graph("P\tx\t*\t*\n").unwrap(), "x", &[]), [""; 0]);
    }

    #[test]
    fn names_of_graphs() {
        for name in ["a.gfa", "a.GFA.gz", "a.rgfa"] {
            assert!(is_name(name), "{name}");
        }
        assert!(!is_name("a.gff") && !is_name("gfa"));
        assert_eq!(infos().len(), 4);
    }

    #[test]
    fn paths_have_their_names() {
        assert_eq!(
            path_name("HG002#1#chr20[500-900]"),
            ("HG002#1".to_owned(), "chr20", 500)
        );
        assert_eq!(
            path_name("GRCh38#0#chr20"),
            ("GRCh38".to_owned(), "chr20", 0)
        );
        assert_eq!(path_name("a#2#c#0"), ("a#2".to_owned(), "c", 0));
        assert_eq!(
            path_name("grch38#chrY[7-9]"),
            ("grch38".to_owned(), "chrY", 7)
        );
        assert_eq!(path_name("a#12"), ("a#12".to_owned(), "a#12", 0));
        assert_eq!(path_name("chr1"), ("chr1".to_owned(), "chr1", 0));
        assert_eq!(path_name("chr1[x]"), ("chr1".to_owned(), "chr1", 0));
        let names = ["HG1#1", "hg38", "CHM13#0", "CHM13b"].map(str::to_owned);
        assert_eq!(references(&names, &["CHM13".to_owned()]), [2]);
        assert_eq!(references(&names, &["other".to_owned()]), [1, 2, 3]);
        let names = ["HG38x", "GRCm39#0", "mm39#0", "refs", "Reference"].map(str::to_owned);
        assert_eq!(references(&names, &[]), [1, 2, 4]);
        assert_eq!(references(&names[..0], &[]), [0; 0]);
        assert_eq!(references(&["x".to_owned(), "y".to_owned()], &[]), [0]);
    }
}
