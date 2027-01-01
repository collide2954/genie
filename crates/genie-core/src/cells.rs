//! Cell types of single-cell reads. Each cell barcode gets the type that a table of the cells
//! gives, such as the meta.data of Seurat or the obs of Scanpy.

use std::collections::hash_map::Entry;
use std::collections::{HashMap, HashSet};

use crate::Region;
use crate::alignment::{Alignment, Op};

/// The most cell types with a lane of their own. The cells of the other types share the lane
/// "Other".
pub const LANES: usize = 12;
/// The fewest letters of the core of a barcode.
const CORE: usize = 8;
/// The most bins of the depths of a lane. A wider region has wider bins.
const MOST_BINS: u64 = 100_000;

/// The depths of the reads or the fragments of each lane of cell types in a region. The depth of
/// a bin is the sum of the depths of its bases. Bins have 1 base, or more in a wide region.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Depths {
    region: Region,
    bin: u64,
    sums: Vec<Vec<u32>>,
}

impl Depths {
    pub fn new(region: Region, lanes: usize) -> Self {
        let bin = region.len().div_ceil(MOST_BINS).max(1);
        let bins = usize::try_from(region.len().div_ceil(bin)).unwrap_or(usize::MAX);
        Self {
            region,
            bin,
            sums: vec![vec![0; bins]; lanes],
        }
    }

    pub fn region(&self) -> Region {
        self.region
    }

    /// The bases of each bin.
    pub fn bin(&self) -> u64 {
        self.bin
    }

    pub fn lanes(&self) -> usize {
        self.sums.len()
    }

    /// Adds the bases of a part of the contig, as a fragment, to a lane.
    pub fn add_span(&mut self, lane: usize, span: Region) {
        let Some(part) = span.intersection(self.region) else {
            return;
        };
        let Some(sums) = self.sums.get_mut(lane) else {
            return;
        };
        let mut at = part.start();
        while at < part.end() {
            let index = (at - self.region.start()) / self.bin;
            let to = (self.region.start() + (index + 1) * self.bin).min(part.end());
            let slot = &mut sums[usize::try_from(index).unwrap_or(usize::MAX)];
            *slot = slot.saturating_add(u32::try_from(to - at).unwrap_or(u32::MAX));
            at = to;
        }
    }

    /// Adds the aligned bases of a read to a lane. Its splice junctions and deletions do not count.
    pub fn add_read(&mut self, lane: usize, alignment: &Alignment) {
        let mut position = alignment.start;
        for &(op, length) in &alignment.cigar {
            let length = u64::from(length);
            if matches!(op, Op::Match | Op::Equal | Op::Diff) {
                self.add_span(lane, Region::between(position, position + length));
            }
            if op.consumes_reference() {
                position += length;
            }
        }
    }

    /// The mean depth of a lane in a part of the region.
    pub fn mean(&self, lane: usize, part: Region) -> f64 {
        let (Some(part), Some(sums)) = (part.intersection(self.region), self.sums.get(lane)) else {
            return 0.0;
        };
        let first = (part.start() - self.region.start()) / self.bin;
        let last = (part.end() - 1 - self.region.start()) / self.bin;
        let mut total = 0.0;
        for index in first..=last {
            let start = self.region.start() + index * self.bin;
            let bin = Region::between(start, (start + self.bin).min(self.region.end()));
            let overlap = bin.intersection(part).map_or(0, Region::len);
            let sum = sums[usize::try_from(index).unwrap_or(usize::MAX)];
            total += f64::from(sum) * overlap as f64 / bin.len() as f64;
        }
        total / part.len() as f64
    }
}

/// The cell type of each barcode of a table, with the number of cells of each type.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CellMap {
    /// The names of the types, the most cells first.
    pub types: Vec<String>,
    /// The number of cells of each type.
    pub cells: Vec<usize>,
    exact: HashMap<String, usize>,
    /// The type of each core of a barcode, or nothing when cells with that core have other
    /// types.
    cores: HashMap<String, Option<usize>>,
}

impl CellMap {
    /// The map of the barcodes of rows with a barcode and a cell type. A row with an empty type
    /// has no type, and only the first row of a barcode counts.
    pub fn new<'a>(rows: impl IntoIterator<Item = (&'a str, &'a str)>) -> Self {
        let mut found: Vec<(&str, &str)> = Vec::new();
        let mut seen: HashSet<&str> = HashSet::new();
        for (barcode, kind) in rows {
            let kind = kind.trim();
            if kind.is_empty() || !seen.insert(barcode) {
                continue;
            }
            found.push((barcode, kind));
        }
        let mut counts: HashMap<&str, usize> = HashMap::new();
        for &(_, kind) in &found {
            *counts.entry(kind).or_default() += 1;
        }
        let mut order: Vec<(&str, usize)> = counts.into_iter().collect();
        order.sort_by(|(a, first), (b, second)| second.cmp(first).then(a.cmp(b)));
        let place: HashMap<&str, usize> = order
            .iter()
            .enumerate()
            .map(|(at, (kind, _))| (*kind, at))
            .collect();
        let mut exact = HashMap::new();
        let mut cores: HashMap<String, Option<usize>> = HashMap::new();
        for (barcode, kind) in found {
            let kind = place[kind];
            exact.insert(barcode.to_owned(), kind);
            if let Some(core) = core(barcode) {
                match cores.entry(core.to_owned()) {
                    Entry::Vacant(slot) => {
                        slot.insert(Some(kind));
                    }
                    Entry::Occupied(mut slot) => {
                        if *slot.get() != Some(kind) {
                            slot.insert(None);
                        }
                    }
                }
            }
        }
        Self {
            types: order.iter().map(|(kind, _)| (*kind).to_owned()).collect(),
            cells: order.iter().map(|(_, cells)| *cells).collect(),
            exact,
            cores,
        }
    }

    /// The type of a barcode. It is the type of the same barcode in the table. Else it is the type
    /// of the cells with the same core, when they all have one type.
    pub fn type_of(&self, barcode: &str) -> Option<usize> {
        if let Some(&kind) = self.exact.get(barcode) {
            return Some(kind);
        }
        self.cores.get(core(barcode)?).copied().flatten()
    }

    /// The lane of a type. The types with the most cells have a lane each, and the other types
    /// share the last lane.
    pub fn lane(&self, kind: usize) -> usize {
        kind.min(LANES)
    }

    /// The name and the number of cells of each lane.
    pub fn lanes(&self) -> Vec<(String, usize)> {
        let mut lanes: Vec<(String, usize)> = self
            .types
            .iter()
            .zip(&self.cells)
            .take(LANES)
            .map(|(kind, cells)| (kind.clone(), *cells))
            .collect();
        if self.types.len() > LANES {
            lanes.push(("Other".to_owned(), self.cells[LANES..].iter().sum()));
        }
        lanes
    }
}

/// The core of a barcode is its longest run of A, C, G and T, when the run has 8 letters or more.
/// Barcodes with a sample prefix or another suffix, as Seurat and Scanpy write them, have the
/// same core as the barcode of the reads.
pub fn core(barcode: &str) -> Option<&str> {
    let mut best = (0, 0);
    let mut from = None;
    for (at, byte) in barcode.bytes().enumerate() {
        if matches!(byte, b'A' | b'C' | b'G' | b'T') {
            let start = *from.get_or_insert(at);
            if at + 1 - start > best.1 - best.0 {
                best = (start, at + 1);
            }
        } else {
            from = None;
        }
    }
    (best.1 - best.0 >= CORE).then(|| &barcode[best.0..best.1])
}

#[cfg(test)]
mod tests {
    use super::{CellMap, Depths, LANES, core};
    use crate::Region;
    use crate::alignment::{Alignment, Op, Tags};

    #[test]
    fn depths_add_reads_and_fragments_to_lanes_in_bins() {
        let mut depths = Depths::new(Region::between(100, 200), 2);
        assert_eq!((depths.bin(), depths.lanes()), (1, 2));
        depths.add_span(0, Region::between(90, 110));
        depths.add_span(0, Region::between(105, 106));
        let read = Alignment {
            name: "r".to_owned(),
            start: 150,
            flags: 0,
            mapq: 60,
            cigar: vec![(Op::Match, 10), (Op::Skip, 20), (Op::Match, 10)],
            bases: Vec::new(),
            qualities: Vec::new(),
            mate: None,
            tags: Tags::default(),
        };
        depths.add_read(1, &read);
        let close = |a: f64, b: f64| (a - b).abs() < 1e-9;
        assert!(close(depths.mean(0, Region::between(100, 110)), 1.1));
        assert!(close(depths.mean(1, Region::between(150, 160)), 1.0));
        assert!(
            close(depths.mean(1, Region::between(160, 180)), 0.0),
            "the junction does not count"
        );
        assert!(close(depths.mean(1, Region::between(175, 185)), 0.5));
        let mut wide = Depths::new(Region::between(0, 10_000_000), 1);
        assert_eq!(wide.bin(), 100, "a wide region has wider bins");
        wide.add_span(0, Region::between(150, 250));
        assert!(close(wide.mean(0, Region::between(100, 200)), 0.5));
        assert!(
            close(wide.mean(0, Region::between(150, 160)), 0.5),
            "a part of a bin"
        );
    }

    #[test]
    fn barcodes_find_their_cell_type_also_by_their_core() {
        let map = CellMap::new([
            ("pbmc1_AAACCCAAGAAACACT-1", "B cell"),
            ("pbmc1_AAACCCAAGAAACCAT-1", "T cell"),
            ("pbmc1_AAACCCAAGAAACCCA-1", "T cell"),
            ("pbmc2_AAACCCAAGAAACACT-1", "NK cell"),
            ("TTTGTTGGTCTCAACA-1", ""),
            ("GGGTCACAGTGGTTCT-1", "T cell"),
        ]);
        assert_eq!(map.types, ["T cell", "B cell", "NK cell"]);
        assert_eq!(map.cells, [3, 1, 1]);
        assert_eq!(map.type_of("pbmc1_AAACCCAAGAAACCAT-1"), Some(0));
        assert_eq!(
            map.type_of("AAACCCAAGAAACCAT-1"),
            Some(0),
            "the core without the sample prefix"
        );
        assert_eq!(
            map.type_of("GGGTCACAGTGGTTCT"),
            Some(0),
            "the core without the suffix"
        );
        assert_eq!(
            map.type_of("AAACCCAAGAAACACT-1"),
            None,
            "two cells with this core have other types"
        );
        assert_eq!(map.type_of("pbmc2_AAACCCAAGAAACACT-1"), Some(2));
        assert_eq!(map.type_of("TTTGTTGGTCTCAACA-1"), None, "no value");
        assert_eq!(map.type_of("ACGTACGT"), None, "not in the table");
        assert_eq!(core("pbmc1_AAACCCAAGAAACACT-1-0"), Some("AAACCCAAGAAACACT"));
        assert_eq!(core("AC-1"), None);
    }

    #[test]
    fn the_types_with_the_most_cells_have_lanes_and_the_others_share_one() {
        let rows: Vec<(String, String)> = (0..14)
            .flat_map(|kind| {
                (0..=kind).map(move |cell| (format!("C{kind}_{cell}"), format!("type {kind}")))
            })
            .collect();
        let map = CellMap::new(
            rows.iter()
                .map(|(cell, kind)| (cell.as_str(), kind.as_str())),
        );
        let lanes = map.lanes();
        assert_eq!(lanes.len(), LANES + 1);
        assert_eq!(lanes[0], ("type 13".to_owned(), 14));
        assert_eq!(lanes[LANES], ("Other".to_owned(), 3), "types 1 and 0");
        let lane = |cell: &str| map.type_of(cell).map(|kind| map.lane(kind));
        assert_eq!(lane("C13_0"), Some(0));
        assert_eq!(lane("C2_0"), Some(LANES - 1));
        assert_eq!(lane("C0_0"), Some(LANES));
        let few = CellMap::new([("C1", "a"), ("C2", "b")]);
        assert_eq!(
            few.lanes(),
            [("a".to_owned(), 1), ("b".to_owned(), 1)],
            "no Other lane"
        );
    }

    /// The last bin of a region can have fewer bases than the others.
    #[test]
    fn the_mean_of_a_whole_region_has_each_bin_one_time() {
        for end in [301_000, 300_999, 300_998] {
            let region = Region::between(1_000, end);
            let mut depths = Depths::new(region, 1);
            assert_eq!(depths.bin(), 3);
            depths.add_span(0, Region::between(151_000, end));
            let close = |a: f64, b: f64| (a - b).abs() < 1e-9;
            let half = (end - 151_000) as f64 / region.len() as f64;
            assert!(close(depths.mean(0, region), half));
            assert!(close(depths.mean(0, Region::between(0, 400_000)), half));
            assert!(close(depths.mean(0, Region::between(end - 1, end)), 1.0));
        }
    }

    #[test]
    fn the_core_of_a_barcode_is_its_longest_run_of_bases() {
        assert_eq!(core("ACGTACGTAC_ACGTACGT"), Some("ACGTACGTAC"));
        assert_eq!(core("ACGTACGT_ACGTACGTAC"), Some("ACGTACGTAC"));
        assert_eq!(core("x-ACGTACGT-1"), Some("ACGTACGT"));
        assert_eq!(
            core("ACGTACGT_TTTTCCCC"),
            Some("ACGTACGT"),
            "the first of two"
        );
        assert_eq!(core("x-ACGTACG-1"), None, "seven bases are too few");
        assert_eq!(core("x-ACGTACGTA-1"), Some("ACGTACGTA"));
    }

    #[test]
    fn a_lane_for_each_type_leaves_no_lane_for_others() {
        let kinds: Vec<String> = (0..LANES).map(|kind| format!("type {kind}")).collect();
        let map = CellMap::new(kinds.iter().map(|kind| (kind.as_str(), kind.as_str())));
        let lanes = map.lanes();
        assert_eq!(lanes.len(), LANES);
        assert!(
            lanes
                .iter()
                .all(|(name, cells)| name != "Other" && *cells == 1)
        );
    }
}
