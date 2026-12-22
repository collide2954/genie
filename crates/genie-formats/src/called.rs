//! The VCF file of the variants that genie calls from reads.

use std::fmt::Write as _;

use genie_core::calling::{Call, Count, Doubt};

const HEAD: &str = "##fileformat=VCFv4.2\n##source=genie\n";
const FIELDS: &str = "\
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Reads\">
##INFO=<ID=AD,Number=R,Type=Integer,Description=\"Reads of each allele\">
##INFO=<ID=ADF,Number=R,Type=Integer,Description=\"Forward reads\">
##INFO=<ID=ADR,Number=R,Type=Integer,Description=\"Reverse reads\">
##INFO=<ID=HP1,Number=R,Type=Integer,Description=\"Reads of haplotype 1\">
##INFO=<ID=HP2,Number=R,Type=Integer,Description=\"Reads of haplotype 2\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality of the genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Reads\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Reads of each allele\">
";
/// The largest quality in the file.
const MOST: f64 = 999.0;

/// The VCF file of the calls of a contig, with one sample.
pub fn text((contig, length): (&str, u64), sample: &str, calls: &[Call]) -> String {
    let mut text = HEAD.to_owned();
    let _ = writeln!(text, "##contig=<ID={contig},length={length}>");
    for doubt in Doubt::ALL {
        let (name, words) = doubt.words();
        let _ = writeln!(text, "##FILTER=<ID={name},Description=\"{words}\">");
    }
    text.push_str(FIELDS);
    let sample = sample.replace(['\t', '\n', '\r'], " ");
    let _ = writeln!(
        text,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}"
    );
    for call in calls {
        line(&mut text, contig, call);
    }
    text
}

fn line(text: &mut String, contig: &str, call: &Call) {
    let reads = |of: fn(&Count) -> u32| {
        let counts = call.counts.iter().map(|count| of(count).to_string());
        counts.collect::<Vec<_>>().join(",")
    };
    let names: Vec<&str> = call.doubts.iter().map(|doubt| doubt.words().0).collect();
    let filter = if names.is_empty() {
        "PASS".to_owned()
    } else {
        names.join(";")
    };
    let (depth, own) = (call.depth, reads(Count::reads));
    let _ = write!(
        text,
        "{contig}\t{}\t.\t{}\t{}\t{:.0}\t{filter}\tDP={depth};AD={own};ADF={};ADR={}",
        call.position + 1,
        call.reference,
        call.alternates.join(","),
        call.quality.min(MOST),
        reads(|count| count.strands[0]),
        reads(|count| count.strands[1]),
    );
    if call.counts.iter().any(|count| count.haplotypes != [0, 0]) {
        let (first, second) = (
            reads(|count| count.haplotypes[0]),
            reads(|count| count.haplotypes[1]),
        );
        let _ = write!(text, ";HP1={first};HP2={second}");
    }
    let [one, other] = call.genotype;
    let mark = if call.is_phased { '|' } else { '/' };
    let quality = call.genotype_quality.min(MOST);
    let _ = writeln!(
        text,
        "\tGT:GQ:DP:AD\t{one}{mark}{other}:{quality:.0}:{depth}:{own}"
    );
}

#[cfg(test)]
mod tests {
    use genie_core::calling::{Call, Count, Doubt};
    use genie_core::variant;

    use super::text;
    use crate::vcf;

    fn call() -> Call {
        let count = |strands, haplotypes| Count {
            strands,
            haplotypes,
        };
        Call {
            position: 99,
            reference: "A".to_owned(),
            alternates: vec!["G".to_owned()],
            genotype: [0, 1],
            is_phased: false,
            quality: 187.4,
            genotype_quality: 1_200.0,
            depth: 21,
            counts: vec![count([6, 5], [0, 0]), count([4, 5], [0, 0])],
            doubts: Vec::new(),
        }
    }

    #[test]
    fn calls_have_a_line() {
        let mut other = call();
        other.genotype = [1, 0];
        other.is_phased = true;
        other.counts[0].haplotypes = [1, 9];
        other.counts[1].haplotypes = [8, 0];
        other.doubts = vec![Doubt::Depth, Doubt::Strand];
        let file = text(("chr1", 5_000), "my\treads", &[call(), other]);
        let lines: Vec<&str> = file
            .lines()
            .skip_while(|line| line.starts_with("##"))
            .collect();
        assert_eq!(
            lines,
            [
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmy reads",
                "chr1\t100\t.\tA\tG\t187\tPASS\tDP=21;AD=11,9;ADF=6,4;ADR=5,5\t\
                 GT:GQ:DP:AD\t0/1:999:21:11,9",
                "chr1\t100\t.\tA\tG\t187\tLowDepth;StrandBias\t\
                 DP=21;AD=11,9;ADF=6,4;ADR=5,5;HP1=1,8;HP2=9,0\tGT:GQ:DP:AD\t1|0:999:21:11,9",
            ]
        );
        assert!(file.contains("##contig=<ID=chr1,length=5000>\n"));
        assert!(file.contains("##FILTER=<ID=Repeat,"));
    }

    /// The reader of VCF files reads the file.
    #[test]
    fn the_file_is_a_vcf_file() {
        let file = text(("chr1", 5_000), "reads", &[call()]);
        let (header, table) = vcf::read_table(file.as_bytes()).unwrap();
        assert_eq!(header.samples, ["reads"]);
        assert_eq!(header.infos.len(), 6);
        let found = table.query("chr1", genie_core::Region::between(0, 5_000));
        assert_eq!(found[0].calls, [variant::Call::Het]);
        let fraction = vcf::read_fractions(file.as_bytes(), 0).unwrap();
        let found = fraction.query("chr1", genie_core::Region::between(0, 5_000));
        assert!((found[0].value - 9.0 / 20.0).abs() < 1e-6);
    }
}
