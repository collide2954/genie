//! The data of the tracks of a viewer. A page gives each track as bytes, plain or compressed with
//! gzip. The viewer reads the features or the variants on the contig of its view.

use genie_core::variant::Variant;
use genie_core::{Feature, Region};
use genie_formats::{bed, gzip, vcf};

/// The text of the bytes of a track. Bytes that start as a gzip file are inflated first.
pub fn text(bytes: &[u8]) -> Result<String, String> {
    let plain = if bytes.starts_with(&[0x1F, 0x8B]) {
        gzip::inflate(bytes).map_err(|error| format!("The gzip data cannot be read. {error}"))?
    } else {
        bytes.to_vec()
    };
    String::from_utf8(plain).map_err(|_| "The data is not UTF-8 text.".to_owned())
}

/// True when the contig name in a file is the name of the contig of the view. The names can
/// differ by a "chr" at their start.
pub fn same_contig(name: &str, contig: &str) -> bool {
    let bare = |name: &str| name.strip_prefix("chr").unwrap_or(name).to_owned();
    name == contig || bare(name) == bare(contig)
}

/// The features of BED text on a contig.
pub fn bed_features(text: &str, contig: &str) -> Result<Vec<Feature>, String> {
    let mut features = Vec::new();
    for (index, line) in text.lines().enumerate() {
        match bed::parse(line.trim_end_matches('\r')) {
            Ok(Some((name, feature))) if same_contig(name, contig) => features.push(feature),
            Ok(_) => {}
            Err(reason) => {
                return Err(format!(
                    "Line {} of the BED data cannot be read. {reason}",
                    index + 1
                ));
            }
        }
    }
    Ok(features)
}

/// The header of VCF text and its variants on a contig.
pub fn vcf_variants(text: &str, contig: &str) -> Result<(vcf::Header, Vec<Variant>), String> {
    let (header, table) = vcf::read_table(text.as_bytes())
        .map_err(|error| format!("The VCF data cannot be read. {error}"))?;
    let everything = Region::new(0, u64::MAX).unwrap_or_else(|| unreachable!());
    let variants = table
        .contigs()
        .iter()
        .find(|name| same_contig(name, contig))
        .map(|name| table.query(name, everything))
        .unwrap_or_default();
    Ok((header, variants))
}

#[cfg(test)]
mod tests {
    use genie_core::{Region, Strand};
    use genie_formats::gzip;

    use super::{bed_features, same_contig, text, vcf_variants};

    #[test]
    fn gzip_bytes_are_inflated() {
        let plain = "chr17\t10\t20\n";
        assert_eq!(text(&gzip::compress(plain.as_bytes())).unwrap(), plain);
        assert_eq!(text(plain.as_bytes()).unwrap(), plain);
        assert!(text(&[0xFF, 0xFE]).is_err());
    }

    #[test]
    fn contig_names_can_differ_by_chr() {
        assert!(same_contig("chr17", "chr17"));
        assert!(same_contig("17", "chr17"));
        assert!(same_contig("chr17", "17"));
        assert!(!same_contig("chr1", "chr17"));
    }

    #[test]
    fn bed_lines_give_the_features_of_the_contig() {
        let bed = "track name=genes\n\
            # a comment\n\
            chr17\t100\t900\tBRCA1-201\t0\t-\t150\t800\t0\t2\t200,300,\t0,500,\r\n\
            chr1\t5\t10\tother\n\
            17\t1000\t1100\ttarget\n";
        let features = bed_features(bed, "chr17").unwrap();
        assert_eq!(features.len(), 2);
        let transcript = &features[0];
        assert_eq!(transcript.name(), "BRCA1-201");
        assert_eq!(transcript.strand(), Strand::Reverse);
        assert_eq!(
            transcript.blocks(),
            [
                Region::new(100, 300).unwrap(),
                Region::new(600, 900).unwrap()
            ]
        );
        assert_eq!(transcript.coding(), Region::new(150, 800));
        assert_eq!(features[1].name(), "target");
    }

    #[test]
    fn bad_bed_lines_tell_their_number() {
        let error = bed_features("chr17\t10\t20\nchr17\tten\t20\n", "chr17").unwrap_err();
        assert!(error.starts_with("Line 2 of the BED data"), "{error}");
    }

    #[test]
    fn vcf_records_give_the_variants_of_the_contig() {
        let vcf = "##fileformat=VCFv4.2\n\
            ##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
            chr17\t43045712\trs1\tA\tG\t.\tPASS\tAF=0.25;IMPACT=HIGH\n\
            chr1\t100\t.\tC\tT\t.\tPASS\tAF=0.5\n\
            chr17\t43045800\t.\tAT\tA\t.\tq10\tAF=0.01\n";
        let (header, variants) = vcf_variants(vcf, "chr17").unwrap();
        assert_eq!(variants.len(), 2);
        assert_eq!(variants[0].id, "rs1");
        assert_eq!(
            variants[0].span,
            Region::new(43_045_711, 43_045_712).unwrap()
        );
        assert!(variants[0].info.contains("IMPACT=HIGH"));
        assert!(!variants[1].passes());
        assert_eq!(header.infos[0].0, "AF");
    }
}
