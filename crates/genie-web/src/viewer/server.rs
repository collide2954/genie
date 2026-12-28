//! The tracks of a viewer whose files are on web servers.

use super::Viewer;
use crate::remote::{Answer, Remote, Request};

/// Sends requests all together, and gives their answers in the same order.
pub type Send<'a> = dyn Fn(&[Request]) -> Vec<Answer> + 'a;

impl Viewer {
    /// Goes on with the files on servers for the view. True when a track has new data or new words
    /// since the last call, so that the page must be drawn again.
    pub fn load(&mut self) -> bool {
        let mut changed = std::mem::take(&mut self.changed);
        for track in &mut self.tracks {
            let Some(remote) = &mut track.remote else {
                continue;
            };
            let found = remote.load(self.viewport, &self.reference);
            let words = remote.words().map(str::to_owned);
            if words != track.words {
                track.words = words;
                changed = true;
            }
            if let Some(data) = found {
                track.all = data;
                track.waits = false;
                track.derive();
                changed = true;
            }
        }
        changed
    }

    /// The requests that the files need now, each with its number.
    pub fn requests(&mut self) -> Vec<(u32, Request)> {
        let mut found = Vec::new();
        for (place, track) in self.tracks.iter_mut().enumerate() {
            let requests = track.remote.as_mut().map(Remote::requests);
            for (what, request) in requests.unwrap_or_default() {
                self.numbers += 1;
                self.asked.insert(self.numbers, (place, what));
                found.push((self.numbers, request));
            }
        }
        found
    }

    /// True when the page still needs the answer to a request that waits for its turn. If not, the
    /// page forgets the request.
    pub fn wanted(&mut self, number: u32) -> bool {
        let Some(&(place, what)) = self.asked.get(&number) else {
            return false;
        };
        let remote = self.tracks[place].remote.as_mut();
        let wanted = remote.is_some_and(|remote| remote.wanted(what));
        if !wanted {
            self.asked.remove(&number);
        }
        wanted
    }

    /// Takes the answer to the request with a number. `load` then goes on with it.
    pub fn give(&mut self, number: u32, answer: Answer) {
        let Some((place, what)) = self.asked.remove(&number) else {
            return;
        };
        let Some(remote) = self.tracks[place].remote.as_mut() else {
            return;
        };
        let Some(bytes) = remote.give(what, answer) else {
            return;
        };
        let read = self.read(&self.tracks[place].kind, &bytes, None);
        let track = &mut self.tracks[place];
        match read {
            Ok(data) => {
                track.all = data;
                track.waits = false;
                track.arrange(self.table.as_ref(), &self.reference.name);
                track.derive();
                self.changed = true;
            }
            Err(words) => {
                if let Some(remote) = &mut track.remote {
                    remote.fail(words);
                }
            }
        }
    }

    /// Reads all that the view needs from the servers. Gives the first fault of a file. The page is
    /// for a picture, where no click can show more rows, so each lane fits its data.
    pub fn settle(&mut self, send: &Send<'_>) -> Result<(), String> {
        for track in &mut self.tracks {
            track.full = true;
        }
        loop {
            self.load();
            let (numbers, requests): (Vec<u32>, Vec<Request>) = self.requests().into_iter().unzip();
            if requests.is_empty() {
                break;
            }
            for (number, answer) in numbers.into_iter().zip(send(&requests)) {
                self.give(number, answer);
            }
        }
        let mut faults = self.tracks.iter().filter_map(|track| {
            let words = track.remote.as_ref()?.fault()?;
            let name = &track.name;
            Some(format!(
                "The file of the track {name} cannot be read. {words}"
            ))
        });
        faults.next().map_or(Ok(()), Err)
    }
}

#[cfg(test)]
mod tests {
    use std::cell::RefCell;
    use std::io::Write;
    use std::path::Path;
    use std::sync::LazyLock;

    use genie_core::alignment::{Alignment, Op, Tags};
    use genie_formats::{bai, bam, bgzf, gzip};
    use genie_render::svg::Face;

    use crate::parts::BLOCK;
    use crate::remote::{Answer, Request};
    use crate::viewer::Viewer;

    fn estimate(content: &str, size: f32, _: Face) -> f32 {
        content.chars().count() as f32 * size * 0.6
    }

    /// The bases of the 120,000 bases of chr1 of the reference of the test data.
    static CHR1: LazyLock<String> = LazyLock::new(|| {
        let text = gzip::inflate(&file("reference.fa.gz")).unwrap();
        let text = String::from_utf8(text).unwrap();
        let mut records = text.split('>');
        let record = records.find(|record| record.starts_with("chr1")).unwrap();
        record.lines().skip(1).collect()
    });

    /// A BAM file with a read of 500 bases at every 20 bases of chr1, and its index. A page has it
    /// in more than 40 blocks.
    static LARGE: LazyLock<[Vec<u8>; 2]> = LazyLock::new(|| {
        let mut writer = bgzf::Writer::new(Vec::new());
        let contigs = [("chr1".to_owned(), CHR1.len() as u64)];
        bam::write_header(&mut writer, "@HD\tVN:1.6\tSO:coordinate\n", &contigs).unwrap();
        let mut state = 1_u32;
        for start in (0..CHR1.len() - 500).step_by(20) {
            let quality = |_| {
                state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
                (state >> 16) as u8 % 60
            };
            let read = Alignment {
                name: format!("read{start}"),
                start: start as u64,
                flags: 0,
                mapq: 60,
                cigar: vec![(Op::Match, 500)],
                bases: CHR1.as_bytes()[start..start + 500].to_vec(),
                qualities: (0..500).map(quality).collect(),
                mate: None,
                tags: Tags::default(),
            };
            let record = bam::encode(Some(0), &read, b"").unwrap();
            bam::write_record(&mut writer, &record).unwrap();
        }
        writer.flush().unwrap();
        let file = writer.finish().unwrap();
        let index = bai::build(&file[..]).unwrap();
        [file, index]
    });

    fn file(name: &str) -> Vec<u8> {
        match name {
            "large.bam" => LARGE[0].clone(),
            "large.bam.bai" => LARGE[1].clone(),
            _ => {
                let folder = Path::new(env!("CARGO_MANIFEST_DIR"));
                let folder = folder.join("../genie-formats/tests/data");
                std::fs::read(folder.join(name)).unwrap()
            }
        }
    }

    /// A page with the bases of chr1 from `start` to `end`, with positions from 1.
    fn page((start, end): (usize, usize)) -> Viewer {
        let sequence = &CHR1[start - 1..end];
        let options = format!(
            r#"{{"reference": {{"name": "chr1", "start": {start}, "sequence": "{sequence}"}},
            "width": 1000}}"#
        );
        Viewer::open(&options).unwrap()
    }

    /// A page with a track.
    fn viewer(part: (usize, usize), track: &str, bytes: &[u8]) -> Viewer {
        let mut viewer = page(part);
        viewer.add(track, bytes).unwrap();
        viewer
    }

    fn shown(viewer: &mut Viewer) -> String {
        viewer.page(false, estimate)
    }

    /// True when the middle of a page has a read with a card.
    fn card(viewer: &mut Viewer) -> bool {
        shown(viewer);
        (0..200).any(|y| viewer.card_at(500.0, y as f32).is_some())
    }

    /// A server with files of the test data, which keeps the requests that it gets.
    #[derive(Default)]
    struct Server {
        /// The files that it has. A status takes the place of the answer with the file.
        files: Vec<(&'static str, Option<u16>)>,
        /// True for a server that does not send parts of files.
        whole: bool,
        asked: RefCell<Vec<Request>>,
    }

    impl Server {
        fn of(files: &[&'static str]) -> Self {
            Self {
                files: files.iter().map(|name| (*name, None)).collect(),
                ..Self::default()
            }
        }

        fn answer(&self, request: &Request) -> Answer {
            self.asked.borrow_mut().push(request.clone());
            let name = request.url.rsplit('/').next().unwrap();
            let bytes = match self.files.iter().find(|(known, _)| *known == name) {
                Some((name, None)) => file(name),
                Some((_, Some(status))) => return Answer::Status(*status),
                None => return Answer::Status(404),
            };
            match request.part {
                Some((start, _)) if !self.whole && start >= bytes.len() as u64 => {
                    Answer::Status(416)
                }
                Some((start, end)) if !self.whole => {
                    let end = end.min(bytes.len() as u64);
                    Answer::Part(bytes[start as usize..end as usize].to_vec())
                }
                _ if bytes.len() as u64 > request.most => Answer::Status(413),
                _ => Answer::Whole(bytes),
            }
        }

        fn settle(&self, viewer: &mut Viewer) -> Result<(), String> {
            viewer.settle(&|requests| {
                let answers = requests.iter().map(|request| self.answer(request));
                answers.collect()
            })
        }

        /// The names of the files of the requests since the last call, with the first and the last
        /// block of their parts.
        fn asked(&self) -> Vec<String> {
            let name = |request: &Request| {
                let name = request.url.rsplit('/').next().unwrap();
                let part = request.part.map(|(start, end)| {
                    let (first, last) = (start / BLOCK, end / BLOCK - 1);
                    format!(" {first}-{last}")
                });
                format!("{name}{}", part.unwrap_or_default())
            };
            self.asked.take().iter().map(name).collect()
        }

        /// The number of the blocks of the parts of the requests since the last call.
        fn blocks(&self) -> u64 {
            let asked = self.asked.take();
            let parts = asked.iter().filter_map(|request| request.part);
            parts.map(|(start, end)| (end - start) / BLOCK).sum()
        }
    }

    const PIECE: (usize, usize) = (40_001, 60_000);
    const ALL: (usize, usize) = (1, 120_000);
    const HINT: &str = "Zoom in to see the reads";

    /// The page of a file on a server is the page of the same file in the page itself. The reads
    /// of the CRAM file are those of the BAM file.
    #[test]
    fn files_on_a_server_show_as_files_in_the_page() {
        for (name, index, same) in [
            ("cram.bam", "cram.bam.bai", "cram.bam"),
            ("cram30.cram", "cram30.cram.crai", "cram.bam"),
            ("cram-multi.cram", "cram-multi.cram.crai", "cram.bam"),
            ("signal.bw", "", "signal.bw"),
            ("plain.bedGraph.gz", "", "plain.bedGraph.gz"),
            ("genes.bed.gz", "", "genes.bed.gz"),
        ] {
            let kind = same.trim_end_matches(".gz").rsplit('.').next().unwrap();
            let options = format!(r#"{{"name": "a", "type": "{kind}"}}"#);
            let mut local = viewer(PIECE, &options, &file(same));
            for (folder, whole) in [("https://example.org/x/", false), ("", true)] {
                let options = format!(r#"{{"name": "a", "url": "{folder}{name}"}}"#);
                let mut remote = viewer(PIECE, &options, b"");
                let server = Server {
                    whole,
                    ..Server::of(&[name, index])
                };
                server.settle(&mut remote).unwrap();
                let found = shown(&mut remote);
                assert!(found == shown(&mut local), "{name} {whole}");
                assert!(!found.contains(HINT), "{name}");
                let asked = server.asked();
                assert!(asked.len() < 8, "{asked:?}");
            }
        }
    }

    /// The requests are for the parts of the view and of the bases beside it. New requests come
    /// when the view leaves these bases.
    #[test]
    fn a_page_asks_only_for_the_parts_of_its_view() {
        let server = Server::of(&["large.bam", "large.bam.bai"]);
        let mut page = viewer(ALL, r#"{"url": "large.bam"}"#, b"");
        page.goto("chr1:50,001-52,000").unwrap();
        page.load();
        for (number, request) in page.requests() {
            page.give(number, server.answer(&request));
        }
        assert_eq!(server.asked(), ["large.bam 0-0", "large.bam.bai"]);
        server.settle(&mut page).unwrap();
        // The index gives the reads of 16,384 bases together, which are about 7 blocks.
        let blocks = server.blocks();
        assert!((4..16).contains(&blocks), "{blocks}");
        let before = shown(&mut page);
        for locus in [
            "chr1:49,000-51,000",
            "chr1:52,000-53,999",
            "chr1:50,500-50,600",
        ] {
            page.goto(locus).unwrap();
            assert!(!page.load(), "{locus}");
            assert_eq!(page.requests(), []);
        }
        page.goto("chr1:110,001-112,000").unwrap();
        server.settle(&mut page).unwrap();
        assert_ne!(shown(&mut page), before);
        let blocks = server.blocks();
        assert!((4..16).contains(&blocks), "{blocks}");
    }

    /// Reads need a view of 30,000 bases or less, as in the app. A wider view asks a server for
    /// nothing, and its lane says what to do.
    #[test]
    fn wide_views_ask_for_no_reads() {
        let server = Server::of(&["large.bam", "large.bam.bai"]);
        let mut page = viewer(ALL, r#"{"url": "large.bam"}"#, b"");
        assert_eq!(server.settle(&mut page), Ok(()));
        assert_eq!(server.asked(), Vec::<String>::new());
        assert!(shown(&mut page).contains(HINT));
        page.goto("chr1:50,001-52,000").unwrap();
        server.settle(&mut page).unwrap();
        assert!(card(&mut page) && !shown(&mut page).contains(HINT));
        page.goto("chr1:1-120,000").unwrap();
        assert!(page.load());
        assert!(shown(&mut page).contains(HINT));
        assert!(!card(&mut page));
    }

    /// The index of a deep BAM file names much more than the data of a view. The page then reads
    /// block after block up to the end of the view. A signal with too many values gives a hint.
    #[test]
    fn a_page_does_not_ask_for_too_much_at_once() {
        let server = Server::of(&["large.bam", "large.bam.bai", "signal.bw"]);
        let limited = |url: &str| {
            let mut page = viewer(ALL, &format!(r#"{{"name": "a", "url": "{url}"}}"#), b"");
            page.goto("chr1:34,001-35,000").unwrap();
            page.tracks[0].remote.as_mut().unwrap().limit = 1000;
            page
        };
        let mut deep = limited("large.bam");
        server.settle(&mut deep).unwrap();
        let blocks = server.blocks();
        assert!(blocks < 5, "{blocks}");
        assert!(card(&mut deep) && !shown(&mut deep).contains(HINT));
        let mut page = viewer(ALL, r#"{"name": "a", "url": "large.bam"}"#, b"");
        page.goto("chr1:34,001-35,000").unwrap();
        server.settle(&mut page).unwrap();
        let more = server.blocks();
        assert!(more > blocks, "{more} {blocks}");
        let mut signal = limited("signal.bw");
        assert_eq!(server.settle(&mut signal), Ok(()));
        assert!(shown(&mut signal).contains("Zoom in to see the signal"));
    }

    /// The index can be beside the file with each of the names that samtools gives it, or at the
    /// address in the options.
    #[test]
    fn the_index_can_have_other_names() {
        let options = r#"{"url": "https://example.org/reads.bam?key=x", "type": "BAM"}"#;
        let server = Server::of(&["cram.bam"]);
        let mut page = viewer(PIECE, &options.replace("reads.bam?key=x", "cram.bam"), b"");
        let fault = server.settle(&mut page).unwrap_err();
        assert_eq!(
            fault,
            "The file of the track cram.bam cannot be read. There is no index cram.bam.bai. \
             Index the file with samtools index."
        );
        let asked = server.asked();
        assert_eq!(
            asked,
            ["cram.bam 0-0", "cram.bam.bai", "cram.bai", "cram.bam.csi"]
        );
        let mut page = viewer(PIECE, options, b"");
        page.load();
        let addresses: Vec<String> = page
            .requests()
            .into_iter()
            .map(|(_, request)| request.url)
            .collect();
        assert_eq!(
            addresses,
            [
                "https://example.org/reads.bam?key=x",
                "https://example.org/reads.bam.bai?key=x"
            ]
        );
        let options = r#"{"url": "cram.bam", "index": "other/cram.bam.bai"}"#;
        let server = Server::of(&["cram.bam", "cram.bam.bai"]);
        server.settle(&mut viewer(PIECE, options, b"")).unwrap();
        assert_eq!(server.asked()[1], "cram.bam.bai");
    }

    /// Faults name the file and never its address, which can hold a key.
    #[test]
    fn faults_name_the_file() {
        for (status, words) in [
            (0, "This page cannot read cram.bam from example.org."),
            (403, "The server answered 403 for cram.bam."),
            (413, "The server of cram.bam does not send parts of files."),
            (503, "The server of cram.bam is busy. Try again later."),
        ] {
            let server = Server {
                files: vec![("cram.bam", Some(status)), ("cram.bam.bai", None)],
                ..Server::default()
            };
            let options = r#"{"name": "a", "url": "https://example.org/x/cram.bam"}"#;
            let mut page = viewer(PIECE, options, b"");
            let fault = server.settle(&mut page).unwrap_err();
            assert!(fault.ends_with(words), "{fault}");
            assert!(shown(&mut page).contains(words), "{words}");
            // The page does not ask again.
            server.asked();
            server.settle(&mut page).unwrap_err();
            assert_eq!(server.asked(), Vec::<String>::new());
        }
        let server = Server {
            files: vec![("genes.bed.gz", Some(413))],
            ..Server::default()
        };
        let mut page = viewer(PIECE, r#"{"url": "genes.bed.gz"}"#, b"");
        let fault = server.settle(&mut page).unwrap_err();
        let words = "genes.bed.gz is too large for a page.";
        assert!(fault.ends_with(words), "{fault}");
    }

    /// Files of another type or with damaged data give the fault that they give in the app.
    #[test]
    fn wrong_files_give_the_fault_of_their_data() {
        for (options, words) in [
            (
                r#"{"url": "genes.bed.gz", "type": "bam", "index": "cram.bam.bai"}"#,
                "The file is not a BAM file.",
            ),
            (
                r#"{"url": "cram.bam", "index": "genes.bed.gz"}"#,
                "The index genes.bed.gz is not valid.",
            ),
            (
                r#"{"url": "genes.bb", "type": "bigwig"}"#,
                "The file is a bigBed file",
            ),
            (r#"{"url": "cram.bam", "type": "bed"}"#, "The data is not"),
        ] {
            let server = Server::of(&["genes.bed.gz", "cram.bam", "cram.bam.bai", "genes.bb"]);
            let mut page = viewer(PIECE, options, b"");
            let fault = server.settle(&mut page).unwrap_err();
            assert!(fault.contains(words), "{fault}");
        }
    }

    /// A part that does not come gives a fault for its window. The data that the page has still
    /// shows. New requests come when the view is in the window again.
    #[test]
    fn a_fault_of_a_window_ends_with_the_window() {
        let server = Server::of(&["large.bam", "large.bam.bai"]);
        let mut page = viewer(ALL, r#"{"url": "large.bam"}"#, b"");
        page.goto("chr1:5,001-6,000").unwrap();
        server.settle(&mut page).unwrap();
        let before = shown(&mut page);
        page.goto("chr1:110,001-111,000").unwrap();
        page.load();
        let requests = page.requests();
        assert_ne!(requests, []);
        for (number, _) in requests {
            page.give(number, Answer::Status(500));
        }
        assert!(page.load());
        let words = "The server answered 500 for large.bam.";
        assert!(shown(&mut page).contains(words));
        page.goto("chr1:110,201-111,200").unwrap();
        assert!(!page.load());
        assert_eq!(page.requests(), []);
        page.goto("chr1:5,001-6,000").unwrap();
        assert!(page.load());
        assert_eq!(shown(&mut page), before);
        page.goto("chr1:110,001-111,000").unwrap();
        server.settle(&mut page).unwrap();
        assert!(!shown(&mut page).contains(words));
    }

    /// A view that moves on needs other parts. Requests that wait for their turn do not start when
    /// no track needs them. An answer that comes late stays for later views.
    #[test]
    fn requests_that_nobody_needs_do_not_start() {
        let server = Server::of(&["large.bam", "large.bam.bai"]);
        let mut page = viewer(ALL, r#"{"url": "large.bam"}"#, b"");
        page.goto("chr1:5,001-6,000").unwrap();
        page.load();
        let first = page.requests();
        assert_eq!(first.len(), 2);
        for (number, request) in &first {
            assert!(page.wanted(*number));
            page.give(*number, server.answer(request));
        }
        page.load();
        let waiting = page.requests();
        assert_ne!(waiting, []);
        page.goto("chr1:110,001-111,000").unwrap();
        page.load();
        for (number, _) in &waiting {
            assert!(!page.wanted(*number));
            // The page forgot the request, so an answer to it changes nothing.
            page.give(*number, Answer::Status(500));
        }
        let late = page.requests();
        page.goto("chr1:5,001-6,000").unwrap();
        server.settle(&mut page).unwrap();
        for (number, request) in &late {
            page.give(*number, server.answer(request));
        }
        server.asked();
        page.goto("chr1:110,001-111,000").unwrap();
        server.settle(&mut page).unwrap();
        assert_eq!(server.asked(), Vec::<String>::new());
    }

    #[test]
    fn the_options_of_a_server_file_are_checked() {
        let mut page = page(PIECE);
        for (options, bytes, words) in [
            (r#"{"url": 4}"#, "", "The url of a track must be text."),
            (
                r#"{"url": " ", "type": "bed"}"#,
                "",
                "The address of the file is empty.",
            ),
            (
                r#"{"url": "a"}"#,
                "",
                "The track needs a type, bed, gff3, gtf, vcf, bam, cram, bigwig or bedgraph.",
            ),
            (
                r#"{"url": "a.bam"}"#,
                "chr1",
                "A track with a url takes no data.",
            ),
            (
                r#"{"url": "a.bam", "path": "a.bam"}"#,
                "",
                "A track with a url takes no data.",
            ),
            (
                r#"{"url": "a.bam", "coverage": "data:,x"}"#,
                "",
                "A track with a url takes no coverage.",
            ),
            (
                r#"{"url": "a.psl"}"#,
                "",
                "genie cannot show files of type \"psl\" from a server. It shows bed, gff3, gtf, \
                 vcf, bam, cram, bigwig and bedgraph.",
            ),
            (
                r#"{"url": "a.bw", "index": "a.bai"}"#,
                "",
                "Only BAM and CRAM tracks take index.",
            ),
            (
                r#"{"type": "bam", "index": "a.bai"}"#,
                "",
                "Only a track with a url takes index.",
            ),
            (
                r#"{"url": "a.bam", "index": false}"#,
                "",
                "The index of a track must be text.",
            ),
            (
                r#"{"url": "a.cram", "keep": "x: y"}"#,
                "",
                "Only BED, BEDPE and VCF tracks take keep.",
            ),
        ] {
            let fault = page.add(options, bytes.as_bytes()).unwrap_err();
            assert_eq!(fault, words, "{options}");
        }
        // The address gives the type and the name of a track that has none.
        page.add(r#"{"url": "x/my%20reads.bam?a=b.vcf"}"#, b"")
            .unwrap();
        assert!(shown(&mut page).contains("my reads.bam"));
    }
}
