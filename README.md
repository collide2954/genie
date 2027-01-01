# genie

genie is a genome browser for Windows, macOS and Linux. It uses [iced](https://iced.rs), a library for a graphical user interface (GUI). The project page is at [collide2954.github.io/genie](https://collide2954.github.io/genie/).

## Install

Download the package for your system from the [latest release](https://github.com/collide2954/genie/releases/latest).

| System | Package |
| --- | --- |
| Windows 10 or 11 (x64) | `genie-0.5.0-windows-x64-setup.exe` |
| macOS 11 or later (Apple silicon and Intel) | `genie-0.5.0-macos-universal.dmg` |
| Linux (x86_64) | `genie-0.5.0-linux-x86_64.AppImage` or `genie_0.5.0_amd64.deb` |

The packages are not signed yet, so the system asks before genie opens the first time:

- Windows: if SmartScreen shows "Windows protected your PC", click **More info**, then **Run anyway**. The installer needs no administrator rights. It adds genie to the Start menu and opens `.genie` session files in genie.
- macOS: open the disk image and drag genie to Applications. Open genie. If macOS stops it, open **System Settings > Privacy & Security** and click **Open Anyway**.
- Linux: make the AppImage executable (`chmod +x genie-0.5.0-linux-x86_64.AppImage`) and run it. Some systems need FUSE 2 (the `libfuse2` package). Or install the .deb with `sudo apt install ./genie_0.5.0_amd64.deb`.

Each push to `main` also makes a test build for each operating system. The builds are in the artifacts of the CI runs for 30 days.

## Build from source

Install [rustup](https://rustup.rs). rustup installs the toolchain version in `rust-toolchain.toml`.

```bash
cargo run -p genie
```

## Genomes

The start view lists ten genomes. Click a genome to open it with its gene track and its chromosome bands. To open one at each start of genie, pick it with **At the start** in the [settings](#settings).

| Species | Genome | Assembly | Gene track |
| --- | --- | --- | --- |
| Human | hg38 | GRCh38 | RefSeq Select |
| Human | hg19 | GRCh37 | RefSeq Select |
| Human | T2T | T2T-CHM13v2.0 | NCBI RefSeq |
| Mouse | mm39 | GRCm39 | RefSeq Select |
| Mouse | mm10 | GRCm38 | RefSeq Select |
| Rat | rn7 | mRatBN7.2 | NCBI RefSeq |
| Zebrafish | danRer11 | GRCz11 | NCBI RefSeq |
| Fly | dm6 | BDGP6 | NCBI RefSeq |
| Worm | ce11 | WBcel235 | NCBI RefSeq |
| Yeast | sacCer3 | R64 | NCBI RefSeq |

- genie gets the genome files from the UCSC Genome Browser download server. It reads the sequence over the web, as for other [files on the web](#files-on-the-web).
- RefSeq Select has one transcript for each gene. NCBI RefSeq has all transcripts. The card of a gene shows the ID of its transcript, for example `NM_000546.6`.
- Type a gene name or a transcript ID, for example `BRCA1` or `NM_000546.6`, in the locus box to go to it. An ID without a version, such as `NM_000546`, finds the version that the track has. The locus tags of GenBank, EMBL and GFF3 files, such as `b0149`, work too.
- Paste a link to a view of a web page of genie in the locus box to go to its locus.
- Type the name of a variant, for example `rs6265`, `NM_000546.6:c.215C>G`, `TP53:p.Pro72Arg` or `chr17:g.7676154G>C`, to go to the variant. genie finds an rs number in the open variant tracks. It finds a c. or p. name on the transcripts of the open gene tracks.
- If no open track has the variant, click **Ask Ensembl** under the locus box. genie then sends the name to Ensembl, which knows the variants of hg38 and hg19. The answer can take half a minute. Each click sends one name, and genie sends no name without a click.
- The overview strip shows the chromosome bands. Put the pointer on a band to see its name. If a genome has no band data, the strip is a plain bar.
- genie uses the contig names of the genome. A track that uses `1`, `NC_000001.11` or `CM000663.2` shows on `chr1` of hg38.
- A read, variant, bigWig or bigBed file has the lengths of its contigs. If a length is not the one of the genome in view, the file is for another genome, such as hg19. genie then shows a warning, and a note at the right of the track has the two lengths. Open the genome of the file, or [lift the track over](#liftover).
- The label left of the locus box shows the open genome. Click the label to open a different genome or a reference file.
- genie keeps the small genome files (contig names, bands and genes) in its cache folder. It gets them again after 30 days.
- To use a genome without a network connection, click the genome label, then click **Use offline**. genie downloads the full sequence into its cache folder (human: about 835 MB). If the download stops, genie continues it the next time. Click **Remove offline copy** to delete the sequence. If the open genome reads from the offline copy, genie first changes it to the sequence on UCSC.
- To use the open tracks from the web without a network connection, click the genome label, then click the item **Use … tracks offline**. genie shows the size of the files, and **Download** starts the copy. For one track, use **Use offline** in the menu of the track. A copy that stopped goes on the next time. The tracks open from their copies until you click **Remove offline copy** in the menu of a track. **Remove copies** in the genome menu removes the copies of tracks that are not open.
- You can bring a genome and its tracks to a computer without a network. Copy the folders `genomes` and `kept` from your cache folder to the cache folder of genie on that computer. **Cache folder** in the [settings](#settings) shows the place. The folder `genomes` has the sequence, the genes and the names of each genome, and the folder `kept` has the copies of the tracks. Then open the genome there. The tracks open from a session, from the UCSC tracks or by their addresses.
- Sessions and the recent list keep the genome.

### NCBI assemblies

UCSC GenArk has assembly hubs for thousands of NCBI assemblies of other species. To open one, click **Other NCBI assemblies…** in the start view, or click the genome label and then **NCBI assembly…**. The palette has **Open an NCBI assembly…** too.

- Type a species, a common name or an accession, for example `Gallus gallus`, `chicken` or `GCF_016699485.2`. The list shows the assemblies that have all the words. Accessions that start with the words come first, then species and common names that start with them. Outdated assemblies, which UCSC keeps in its legacy set, come after the others and show **outdated**.
- Click an assembly. genie opens its GenArk hub, then the genome of the hub. The hub dialog then shows the tracks of the hub, such as the genes of NCBI RefSeq.
- An accession with its version also opens from **Open URL…** and **Open a track hub…**. Such an accession is GCA or GCF, nine digits, a dot and the version. It also opens from the dialog when it is not in the list.
- genie gets the list of GenArk assemblies (about 6 MB) from UCSC when you first open the dialog. It keeps the list in its cache folder for 7 days. Without a network connection, genie uses the list that it has.
- The contigs of a GenArk genome have the names in its 2bit file, often the NCBI accessions of the sequences.

## UCSC tracks

Click the tracks button (the layers icon) in the title bar to add a public track from the UCSC Genome Browser to the open genome.

| Genome | Genes | Variation | Conservation | Regulation |
| --- | --- | --- | --- | --- |
| hg38 | MANE Select, GENCODE V48 | ClinVar, ClinVar long variants, dbSNP 155 common | phyloP 100-way, phastCons 100-way, GC percent | ENCODE cCREs |
| hg19 | GENCODE V48lift37 | ClinVar, ClinVar long variants, dbSNP 155 common | phyloP 100-way, phastCons 100-way | |
| mm39 | GENCODE VM37 | EVA SNP 6 | phyloP 35-way, phastCons 35-way, GC percent | |
| mm10 | UCSC Genes | EVA SNP 6 | phyloP 60-way, phastCons 60-way, GC percent | ENCODE cCREs |
| T2T, rn7, danRer11 | | | GC percent | |
| dm6 | | | phyloP 124-way, GC percent | |
| ce11 | | | phyloP 135-way, GC percent | |

- genie reads these tracks in parts from the UCSC download server, as for other [files on the web](#files-on-the-web).
- The track gets the name from the list, for example ClinVar. A track that is open has a gray row in the list.
- For yeast and for reference files, the menu has no UCSC tracks. It always has the [track hubs](#track-hubs).
- Sessions keep these tracks with their names.

## Track hubs

A track hub is a set of track files on a web server, with a `hub.txt` file that names them. The UCSC Genome Browser uses track hubs. To open a track hub:

1. Click the tracks button, then click **Open a track hub…**. The genie menu and the palette (Ctrl+K) also have this item.
2. Type the address of the `hub.txt` file, then push Enter.

A dialog shows the tracks of the hub for the open genome, in their groups: super tracks, composite tracks and views. Type words to find a track. Click a track to add it. Click it again to remove it.

- Open URL (Ctrl+U) also opens a hub when the address ends with `.txt`. To open a hub on your computer, open its `hub.txt` file.
- genie reads the hub, genomes and `trackDb` files of the hub, and the files that their `include` lines name. It uses the genome of the hub that has the name of the open genome, for example hg38, or the name of the reference file.
- genie adds tracks of these types: bigBed, bigWig and the other UCSC big formats (for example bigGenePred, bigNarrowPeak and bigMaf), `bam`, `cram`, `vcfTabix` and `hic`. genie uses the type and the index that the hub gives, so the file names can be anything. The list shows tracks of other types, for example `longTabix`, but genie cannot add them.
- A track gets its short label from the hub as its name.
- If the hub has no tracks for the open genome, the dialog lists the genomes of the hub. Click a genome to open it with the tracks of the hub. genie opens the 2bit sequence of an assembly hub, or the UCSC genome with the same name.
- The dialog shows the first 500 rows. Type words to find the other tracks.
- The tracks button lists the hubs of the session and the 8 hubs that you opened last.
- Sessions keep their hubs, and the type and the index of each track from a hub.

## Files

| Kind | Formats |
| --- | --- |
| Reference sequence | FASTA (`.fa`, `.fasta`, `.fna`, `.fas`), FASTA compressed with bgzip (`.fa.gz`), UCSC 2bit (`.2bit`) |
| Feature track | BED, GFF3 and GTF (plain, gzip or bgzip), and bigBed (`.bb`) |
| Alignment track | BAM, CRAM 3.0 and CRAM 3.1 |
| Alignment track | PAF from minimap2, wfmash and other aligners (`.paf`), plain, gzip or bgzip |
| Alignment track | PSL from BLAT (`.psl`), plain, gzip or bgzip |
| Variant track | VCF (plain, gzip or bgzip), and BCF (`.bcf`) with its CSI index (`.bcf.csi`) |
| Signal track | bigWig (`.bw`), bedGraph (plain, gzip or bgzip), and bedMethyl from modkit (plain, gzip or bgzip) |
| Interaction track | bigInteract (`.bb`), BEDPE (`.bedpe`, plain or gzip, up to 50 MB), and loop lists of Juicer and HiCCUPS (`.txt`, plain or gzip) |
| Junction track | STAR splice junctions (`SJ.out.tab`), and junction BED files of TopHat and regtools. Plain or gzip, up to 50 MB |
| Pangenome graph | GFA 1 (`.gfa`, `.rgfa`) from `minigraph`, Minigraph-Cactus, PGGB and `vg`, plain or gzip |
| Hi-C track | Juicer `.hic` (versions 6 to 9), and cooler `.cool` and `.mcool`, as from the 4D Nucleome project |
| Fragment track | Fragment files of Cell Ranger ATAC (`fragments.tsv.gz`), with a tabix index, or plain or gzip up to 256 MB. See [Single-cell](#single-cell) |
| Table track | Tab-separated tables compressed with bgzip and indexed with `tabix -s -b -e`, for example the CADD scores (`.tsv.gz`, `.txt.gz` and others, with `.tbi` or `.csi`) |
| GWAS track | Summary statistics of a genome-wide association study (GWAS) from the GWAS Catalog, PLINK 2 (`.glm.linear`, `.glm.logistic`), REGENIE (`.regenie`), SAIGE and BOLT-LMM. Tab or space separated, plain or gzip up to 1 GB, or bgzip with a tabix index |
| Copy number track | SEG (`.seg`, as from TCGA, DNAcopy or GISTIC), CNVkit (`.cns`, `.cnr`) and GATK ModelSegments (`.seg`). Plain or gzip, up to 50 MB |
| GenBank and EMBL | GenBank (`.gb`, `.gbk`, `.gbff`, `.genbank`) and EMBL (`.embl`, `.emb`) files, plain or gzip, up to 512 MB. They give the sequence and a feature track. See [GenBank and EMBL files](#genbank-and-embl-files) |
| Motifs | MEME (`.meme`), JASPAR (`.jaspar`, `.pfm`, and the `.txt` files of JASPAR) and HOMER (`.motif`) files of DNA motifs, plain or gzip, up to 64 MB. See [Motif sites](#motif-sites) |
| Species track | Multiple alignments of species: bigMaf files of UCSC (`.bb`, `.bigMaf`), and multiple alignment format (MAF) files (`.maf`), plain or gzip, up to 50 MB. See [Other species](#other-species) |
| Protein domains | The TSV output of InterProScan (`.tsv`) and the output of `pfam_scan.pl` (`.pfam`, `.out`, `.txt`), plain or gzip, up to 512 MB. See [Protein domains](#protein-domains) |
| Sample table | Tab or comma separated text with a header line (`.tsv`, `.csv`, `.txt`, `.panel` from the 1000 Genomes Project). Clinical files from cBioPortal, IGV sample information files, and PLINK `.fam` and `.ped`. Plain or gzip, up to 64 MB |
| Cell table | The cells of single-cell data, for example the meta.data of Seurat or the obs of Scanpy, as CSV or TSV. Plain or gzip, up to 256 MB. Open it from the menu of a track. See [Single-cell](#single-cell) |
| Session | genie session (`.genie`) |

A junction BED file is the `junctions.bed` file of TopHat or regtools, or a BED file with the track line `track name=junctions` or `graphType=junctions`.

Open a genome or a reference sequence first. Then open tracks or drop them on the window.

If a FASTA file has no index (`.fai`, and `.gzi` for bgzip), genie makes the index and keeps it in its cache folder. For a large file, this can take some seconds. To make the indexes before you open the file:

```bash
bgzip genome.fa && samtools faidx genome.fa.gz
```

### Files without an index

If a track file has an index next to it (`.tbi`, `.csi`, `.bai` or `.crai`), genie uses that index. If the file has no index, genie prepares the file in its cache folder:

- A sorted BAM file, a CRAM file or a sorted bgzip file gets an index. genie does not copy the file.
- A BCF file without its CSI index opens if it is 50 MB or less. genie then reads all of it. Index larger BCF files with `bcftools index`.
- A plain or gzip file gets a copy compressed with bgzip, and an index. Plain files up to 50 MB open directly, without a copy.
- A file that is not sorted by position gets a sorted copy. Examples are a GTF file from GENCODE or Ensembl, and a BAM file from an aligner. genie sorts on disk, so the size of the file is not limited by memory.

While genie prepares a file, the track shows the step and the progress, for example "Sorting genes.gtf.gz… 45 %". The track shows its data when the work is complete. To stop the work, click × on the track.

genie keeps the copies and indexes until you clear them. **Cache** in the [settings](#settings) shows the space that they use. Click **Clear** to remove them. genie keeps the files of open tracks. If a track file changes, genie prepares it again.

- **Cache limit** sets the largest size of the copies and indexes in GB. Over the limit, genie removes the ones that you used longest ago. It does this after it prepares a file and when you close it. The downloaded genomes and the offline copies of tracks do not count.
- To keep the cache on another drive, click **Change…** at **Cache folder** and pick a folder. genie makes the folder `genie` in it. The old folder keeps its files. To take your downloaded genomes and the offline copies of tracks along, move the folders `genomes` and `kept` from the old cache folder to the new one.
- When the picked folder is not there at the start, genie says so and uses the cache folder of the system.

You can also prepare files yourself, for example to use them in other programs. To prepare a BED track:

```bash
sort -k1,1 -k2,2n genes.bed | bgzip > genes.bed.gz && tabix -p bed genes.bed.gz
```

For GFF3 and GTF, sort by columns 1 and 4 and use `tabix -p gff`:

```bash
sort -k1,1 -k4,4n genes.gtf | bgzip > genes.gtf.gz && tabix -p gff genes.gtf.gz
```

genie shows features when the view is 10 Mb or less. Wider views show the density of the features: bigBed files from their zoom levels, other files as the number of features per Mb. For a file with a tabix or CSI index, genie estimates the density from the index, without reading the features. This needs an index from htslib (tabix, bcftools or samtools), which counts the records of each contig.

To prepare a BAM track:

```bash
samtools sort -o reads.bam reads.sam && samtools index reads.bam
```

A CRAM file keeps the bases of a read as differences from a reference. genie uses the reference that is open, so open the genome or the FASTA file that made the CRAM file. Each part of a CRAM file has the MD5 of its reference bases. If the open reference is different there, the track says "The reference is not the reference of the CRAM file here." It does not show wrong bases. CRAM files that hold their own reference, or that do not need one, open with any reference.

genie reads CRAM 3.0 and 3.1 files with gzip, rANS and rANS Nx16 compression. Most archives and samtools use these by default. genie does not read the arithmetic coder, fqzcomp and the name tokenizer of CRAM 3.1, or bzip2 and lzma blocks. The `small` and `archive` profiles of samtools use them.

genie shows reads when the view is 30 kb or less. The settings have this limit, and you can set it to 500 kb or less. genie hides QC-fail and secondary reads. By default, it also hides duplicate reads and soft clips. It keeps 100 reads for each 50 bp, and fewer reads when the view is wider than 65 kb.

To prepare a large VCF track:

```bash
bgzip calls.vcf && tabix -p vcf calls.vcf.gz
```

genie shows variants when the view is 1 Mb or less. Wider views show the number of variants per Mb, estimated from the index as for feature files. Put the pointer on the bars to see the density, for example "About 520 variants per Mb".

To prepare a large bedGraph track:

```bash
sort -k1,1 -k2,2n signal.bedGraph | bgzip > signal.bedGraph.gz && tabix -p bed signal.bedGraph.gz
```

genie shows bigWig tracks and plain bedGraph tracks at all zoom levels. It shows a bedGraph track that has a tabix index when the view is 10 Mb or less. For the best speed, convert bedGraph to bigWig with bedGraphToBigWig.

A bedMethyl file from `modkit pileup` is a BED file. To prepare a large bedMethyl track:

```bash
sort -k1,1 -k2,2n calls.bed | bgzip > calls.bedMethyl.gz && tabix -p bed calls.bedMethyl.gz
```

genie shows a bedMethyl track that has a tabix index when the view is 10 Mb or less.

### GenBank and EMBL files

A GenBank or EMBL file has the sequence and the features of one or more records. Examples are a plasmid from SnapGene or Addgene, and a virus or a bacterium from NCBI.

- When you open the file, its sequence becomes the reference and its features a track. Each record is a contig. If the open reference already has the same records, with the same names and lengths, only the track opens. So you can open the GenBank features of a genome that you opened as a FASTA file.
- A record has the name of its accession and version, for example `NC_045512.2`, as NCBI names the sequence in its FASTA files. A record without an accession, such as the file of a plasmid, has its LOCUS name, for example `pUC19`.
- A gene shows as its transcripts. Each mRNA, ncRNA or other RNA shows with its exons, and with the coding part of the CDS that has the same introns. A CDS without a transcript, as in bacteria and viruses, shows on its own. The gene itself does not show again. Other features, such as promoters, origins and repeats, show on their own. The source feature does not show.
- A feature has the name of its gene, its locus tag, its label or its product. A transcript or a CDS also keeps its ID (`transcript_id` or `protein_id`), and you can type a name, an ID or a locus tag in the locus box. The card shows the type of the feature and its qualifiers, without the protein sequence.
- Features use the colors that SnapGene, ApE, Benchling and Artemis write in the file. Right-click the track and turn off **Use file colors** to use the track color.
- A feature that crosses the origin of a circular record shows as two parts, one at each end.
- genie keeps the bases of the file in memory, so the limit is 512 MB.

### PAF alignments

A PAF file from minimap2, wfmash or another aligner shows each alignment on its target sequence, as a feature with the name of the query. So make the PAF file with the reference in view as the target, for example `minimap2 -cx asm5 genome.fa other.fa > other.paf`.

- A line can have a CIGAR string (the `cg` tag, from `minimap2 -c`). Then each deletion of 50 bases or more from the target splits the alignment into blocks. A thin line joins the blocks, as for the exons of a transcript.
- The card shows the place on the query, for example `contig_7:1001-4100`, and the identity (matches / alignment block length). It also shows the matches, the block length, the mapping quality (MAPQ) and the short tags. Examples of tags are the type (primary, secondary or inversion), the edits (`NM`) and the divergence (`dv`). Filters work on these fields, for example **Identity (%)** at least 95 or **Type** primary.
- Type a query name in the locus box to go to its alignment.
- A plain PAF file up to 50 MB opens directly. genie sorts and indexes larger files in its cache. To prepare a PAF file yourself:

```bash
sort -k6,6 -k8,8n other.paf | bgzip > other.paf.gz && tabix -0 -s6 -b8 -e9 other.paf.gz
```

## Files on the web

genie can open reference sequences and tracks from a web server. To open a file from the web:

1. Push Ctrl+U (Cmd+U on macOS) or click the link button.
2. Type the address of the file. The address must start with `https://`, `http://`, `s3://`, `gs://` or `htsget://`.
3. Push Enter.

You can also give addresses as arguments:

```bash
cargo run -p genie -- https://example.org/data/genome.2bit https://example.org/data/reads.bam
```

- genie reads only the parts of a file that the view needs. The server must send parts of files (HTTP range requests). If the server sends only full files, genie opens only files of 4 MB or less.
- genie looks for the index on the same server. The address of an index is the address of the file with the index extension, for example `reads.bam.bai`.
- A 2bit file on the web opens with the contig sizes of the `.chrom.sizes` file beside it, when there is one, as at UCSC (`hg38.chrom.sizes` beside `hg38.2bit`). Else genie reads the length of each contig from the 2bit file, with one request for each contig. Sessions keep the sizes file.
- If a track file on the web has no index, genie downloads the file into its cache folder. It prepares the file there, as for files on your computer. The limit is 1 GB. If you stop a download, it continues from where it stopped the next time that you open the file. genie does not make indexes for FASTA files from the web.
- genie reads plain BED, GFF3, GTF, VCF, bedGraph and bedMethyl files up to 50 MB completely.
- For files that genie reads from the web in parts, the locus box finds names only in bigBed files that have a name index.
- genie keeps up to 64 MB of data from the web in memory. It writes a file from the web to disk only when it must make an index for the file.
- genie sends at most 4 requests at one time to one server, and reads near parts of a file in one request. **Requests at one time** in the [settings](#settings) changes this number, from 1 to 8. When a server is busy (HTTP 429 or 503), genie waits as the server asks and tries again, three times at most. If the server asks for a wait of more than 30 seconds, genie stops and shows a message.
- genie opens files in public buckets of Amazon S3 and Google Cloud Storage, for example `s3://1000genomes/phase3/data/HG00096/alignment/HG00096.chrom20.ILLUMINA.bwa.GBR.low_coverage.20120522.bam` or `gs://gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.chr21.vcf.bgz`. genie reads them through the HTTPS addresses of the buckets. It does not sign requests, so it cannot open private buckets or Requester Pays buckets.
- genie uses the certificates of the operating system for HTTPS. A connection to an `http://` address is not secure. genie does not send user names, passwords or cookies.
- Sessions and the recent list keep the addresses of files from the web. genie cannot open a session file from the web.

### Servers of reads and variants

An `htsget` server gives the reads or the variants of a region in place of a file. Archives of sequencing data use this protocol of the GA4GH.

- Open the address of a sample as a file from the web, with `htsget://` in place of `https://`. Examples are `htsget://example.org/reads/NA12878` for reads and `htsget://example.org/variants/NA12878` for variants. The part before the ID must be `reads` or `variants`.
- The track is like the track of a BAM or VCF file. The server finds the reads, so there is no index and no file in the cache. A view shows them when it is as narrow as for a BAM file without an index of the coverage.
- The data of a view can be 64 MB. Else the track asks you to zoom in.
- genie cannot log in to a server. A server with controlled access answers that it asks for a login.
- `htsget+http://` is for a server without encryption, for example one on your computer.

## Navigation

- Drag the tracks to move along the sequence. Turn the wheel with Ctrl (Cmd on macOS) to zoom, or with Shift to move. Push the arrow keys to move and + or - to zoom. The buttons right of the locus box zoom out, zoom in, show the whole chromosome and show the [whole genome](#whole-genome).
- Click the genie logo for a menu with the main actions and their keys. Push Ctrl+K (Cmd+K on macOS) to find an action by its words, for example "group phase", then push Enter. Push F1 or click the ? button to see all keys and mouse actions.
- In a narrow window, the title bar hides buttons that the genie menu also has, so that the locus box shows a whole locus. They go in this order: help, the whole genome, settings, export and save.
- Drag on the ruler to zoom to that range. A drag on the tracks with Ctrl (Cmd on macOS) does the same. Push Escape to stop the drag.
- The [settings](#mouse) can change what the wheel and a drag do on the tracks. For example, the wheel can zoom, and a drag can zoom to a range. Ctrl (Cmd on macOS) then gives the other action.
- Positions count from 1, as in VCF and GFF files. The setting **First base** can count them from 0, as in BED files. The first 1,000 bases of chr1 are then `chr1:0-1,000`. Session files, the tables that genie saves and the commands of other programs count from 1 in both cases.
- To go back to an earlier view, push Alt+Left (Cmd+[ on macOS) or the back button of the mouse. You can also click the back arrow left of the locus box. Alt+Right (Cmd+] on macOS) goes forward again. genie keeps the last 100 jumps. Jumps come from the locus box, name search, ruler drags, region and feature jumps and changes of contig. Moves and zooms do not add a step.
- Push Ctrl+F or Ctrl+B (Cmd on macOS) to go to the next or the previous feature or variant. genie uses the track under the pointer. The search continues on the next contigs. The track menu has the same items.
- genie sorts the contigs. The numbered chromosomes come first, in number order, for example 1, 2 … 22. Arms such as 2L and 2R and Roman numbers such as II and XVI are numbered chromosomes too. Then come X, Y, W and Z, and then M. The other contigs follow in the order of the file. The annotations and the feature search use this order.

## Keyboard and screen readers

You can use genie without a mouse.

- Tab goes from button to button and to the names of the tracks, and Shift+Tab goes back. A line shows where you are. Enter or the space bar pushes a button. On the name of a track, Enter opens the track menu.
- While a menu or a dialog is open, Tab stays in it. The Up and Down keys also go through its items, and Escape closes it.
- Push Ctrl+F or Ctrl+B to go to the next or the previous feature. Push Ctrl+Enter to open the card of the feature in the center of the view. These keys use the last track that the pointer or a menu was on, and the first track with features at the start.
- [Your own keys](#your-own-keys) describes how to change the keys.

A screen reader cannot read the window of the app, because the toolkit of the app does not support screen readers yet. The [web viewer](#web-viewer) works with them. It has a button with the name of each track, and it says the locus and the cards. **Web page** in the [export dialog](#web-pages) saves your view as such a page.

The first colors of genie are safe for people with a color blindness. The tests check this for people without red, green or blue cones. They compare the colors of bases, tracks, samples and strands. The IGV colors of the bases in the [settings](#look) do not have this. With them, G and T look nearly the same to people without green cones.

## Find a sequence

- Push Ctrl+Shift+F (Cmd+Shift+F on macOS), or click **Find a sequence…** in the logo menu or the palette. A find bar opens under the ruler.
- Type the bases, for example a primer. N, R, Y and the other codes of the International Union of Pure and Applied Chemistry (IUPAC) work too. The search ignores spaces, digits and the marks in `5'-…-3'`. The sequence can have 2 to 200 bases.
- genie finds the bases on the two strands. A lane under the find bar shows a bar for each match in the view, with arrows for its strand. A sequence that is the same on the two strands, such as `GAATTC`, shows one bar without arrows.
- Click 1, 2 or 3 next to **Mismatches** to also find near matches. Near matches have a light color, and when you zoom in, the wrong bases have a vermillion mark. Each mismatch needs 4 bases in the sequence, for example 8 bases for 2 mismatches. Unknown bases (N) in the reference do not match.
- Push Enter to go to the next match, and Shift+Enter to go to the previous match. If there is no match near the view, genie reads 20 Mb of the reference each time that you push Enter. At the end of a chromosome, it continues on the next chromosome.
- Put the pointer on a match to see its locus, strand and mismatches. The card also has its bases as they read on its strand. Wrong bases are lower case. Click to keep the card open.
- genie finds sequences when the view is 10 Mb or less, and shows up to 100,000 matches. Push Escape or click × to close the find bar.

### Primer pairs

- Click **Primers** in the find bar to find the products of a primer pair in a polymerase chain reaction (PCR), as an in-silico PCR. Type the forward primer and the reverse primer, each from its 5′ end to its 3′ end. Each primer needs 12 bases or more.
- A product starts at the forward primer on one strand and ends at the reverse primer on the other strand. genie finds the products on the two strands of the reference, up to 4,000 bp long. In the lane, a product is a line with a block for each primer and arrows for its strand.
- **Mismatches** allows 1, 2 or 3 wrong bases in each primer. The 5 bases at the 3′ end of each primer must match, because the polymerase extends from there.
- Push Enter and Shift+Enter to go to the next and the previous product. Put the pointer on a product to see its locus, length, strand, mismatches and primers.
- Click **Bases** to find one sequence again.

### Primer design

genie designs PCR primers around a target, as Primer3 does with its default settings, and checks that each pair makes only its own product.

- Click **Primers** in the open card of a variant, or right-click the ruler or a region in the annotations and click **Design primers…**. The target is the variant, the view or the region. The palette also has **Design primers for the view…**.
- A dialog shows the 5 best pairs. Click **PCR 150–500**, **Sanger 400–800** or **qPCR 70–150**, or type the shortest and the longest product, then click **Design**.
- Each primer has 18 to 25 bases and a melting temperature (Tm) of 57 to 63 °C. It has 20 to 80 % GC and no run of more than 4 of one base. The 5 bases at its 3′ end have 1 to 3 G or C. The Tm comes from the nearest-neighbor values of SantaLucia (1998), as in Primer3. The values are for 50 mM of monovalent ions, 1.5 mM of Mg²⁺, 0.6 mM of dNTPs and 50 nM of each primer. The two primers of a pair differ by 5 °C at most in Tm. The primers do not pair much with themselves or with each other. The best pairs have a Tm near 60 °C and 20 bases.
- Primers stay off the variants of the variant tracks that show. A track with a filter keeps primers off only the variants that the filter keeps. An example is the variants with a frequency of 1 % or more.
- genie then checks where each primer binds, on the two strands. A primer binds where the 8 bases at its 3′ end match and its other bases have 2 mismatches at most. A pair that also makes other products of 4 kb or less drops out. For a reference on this computer, genie checks all chromosomes. For a human genome, the check takes some seconds to a minute. For a reference on the web, it checks 1 Mb around the target. If each pair makes other products, the dialog shows the best ones with a note.
- Each pair shows its product and its products in the genome. It also shows each primer from its 5′ end, with its length, Tm and GC content. Click **Show** to go to the product. The find bar then shows it as the PCR product of the two primers. Click **Copy** to copy the two primers, each with the locus of the product.

### BLAT

The BLAT server of UCSC finds where a sequence aligns in the whole genome, also with gaps and introns. genie can send a sequence to it when the open genome is a genome of UCSC, such as hg38 or mm39.

- Click **BLAT a sequence…** in the palette. Type or paste the bases (plain or FASTA, 20 to 8,000 bases). Then push Enter or click **BLAT**.
- To BLAT a read, click the read to keep its card open, then click **BLAT** in the card. A read can have a soft clip of 20 bases or more. Then **Use the clipped part** puts the longest clip in the box. Use it, for example, to find where the clipped part of a split read comes from.
- UCSC takes BLAT searches from programs only with the API key of a person. To make your key, log in to your account at genome.ucsc.edu and open the Hub Development page. Make a key in its API key part. Paste the key in **UCSC API key** in the dialog. genie keeps the key in its settings file on this computer and does not show it in messages.
- Without a key, **Search on the UCSC page** opens the same search in your web browser. genie also opens PSL files that you save from UCSC.
- genie sends only the bases and your key to UCSC. UCSC asks for at most one search each 15 seconds, so genie waits that long between two searches.
- The dialog lists the alignments, the best score first, with the locus, strand, identity, score and length. Click an alignment to go there.
- genie keeps the alignments as a PSL file in its cache folder and opens it as a track. The track has the name "BLAT" and the name of the sequence. The track shows each alignment with its blocks. Ctrl+F and Ctrl+B go to the next and the previous alignment. The card of an alignment shows the place on the query, identity, score, matches, mismatches and gaps.
- genie opens other PSL files too, for example from BLAT on the command line. Index a large PSL file without its header with `tabix -0 -s14 -b16 -e17`, or let genie prepare it in its cache.

## Loci side by side

- Type two to four loci in the locus box, with a space between them, for example `BRCA1 BRCA2`. genie shows the loci side by side in panels of equal width.
- The top of each panel shows its locus and its ruler. Click the locus to show only that panel. Click × to close the panel. To show one panel again, type one locus.
- Drag, turn the wheel or drag on the ruler in a panel to move or zoom that panel. The arrow keys and + and - move and zoom all panels.
- Put the pointer on a feature, a read or a variant in a panel to see its data.
- Back, forward, region jumps and feature jumps move the first panel.
- Sessions, Ctrl+C (Cmd+C on macOS) and the `goto` command keep all loci. Images show all panels.

## Whole genome

- To see all main chromosomes side by side, type `All` (or `genome`) in the locus box. You can also click the button with four bars right of the zoom buttons. The genie menu and the palette also have **Show the whole genome**.
- Each chromosome is as wide as its share of the genome, and at least 3 pixels wide. The ruler shows the names of the chromosomes that have space, without `chr`. genie does not show alt, random, unplaced and patch contigs (names with `_`). If a reference has more than 50 contigs, genie shows the 50 longest.
- Tracks show what they show for a whole chromosome. Signal tracks show their bars, copy number tracks their rows, and feature and variant tracks their density. All chromosomes use one scale, and the range shows once at the right of the track. Read tracks and other tracks that need a closer view show one hint.
- Click a chromosome on the ruler or on a track to show it. Drag across a part of a chromosome to show that region. Put the pointer on the data to see its card.
- Back and forward return to the whole-genome view. Sessions keep it.

## Circular view

The circular view shows the main chromosomes around a circle, or one contig that closes a circle. Use it for the translocations of a tumor, and for plasmids, bacteria and mitochondria.

- Right-click the ruler and click **Circular view**, or use **Show the circular view** in the palette. The view is in place of the tracks. A contig of 20 Mb or less opens alone. **Genome** and the name of the contig in the bar change between the two.
- The open tracks are rings, in their order from the outside. Signals, coverage and variants show as bars from 0 to the highest value. The highest hundredth of the values is cut, so that one peak does not make the others flat.
- Features show as arrows when a track has 3,000 of them or less. Else the ring shows how many there are. Around a single contig, each feature has its name.
- Deletions, duplications, inversions and breakends of VCF files are curves in the middle, and so are the links of BEDPE files. The legend shows their colors and how many there are. A track shows up to 2,000 of them. In a genome, a link within 0.1 % of the circle does not show, which is about 3 Mb in human.
- Put the pointer on a part of the circle to see what it is. Click a feature or a place to go there. A click on a curve shows its two ends side by side, or in one view when they are 100 kb apart or less.
- genie does not read the structural variants of a file on a server that is larger than 8 MB.
- **Export…** saves the circle as a PNG or SVG image.

## Annotations

- Click the bookmark button to show the annotations. Push Ctrl+D (Cmd+D on macOS) to add the view as a region. To add a range, hold Shift and drag on the ruler.
- Click a region to go to it. The region that you clicked has squares for its color and a field for a note. Double-click a region to change its name, then push Enter.
- Type words in **Find** to see only the annotations with these words in the name, type, note or locus.
- A region with a color also shows through all tracks, in the window and in images. A region without a color shows only under the ruler.
- Import BED and Export BED read and write the regions as a BED file. genie reads plain BED files up to 50 MB. It does not import regions on contigs that are not in the reference. A region takes the color of genie that is the nearest to the color in the file. The file keeps the colors but not the notes.
- To put a text, an arrow or a bracket on a track, click **+** in the annotations. A bar opens with the tools **Region**, **Feature**, **Text**, **Arrow** and **Bracket**, and with the colors. You can also right-click a track and add a label at that place.
- Click a tool, then click or drag on a track. Drag an arrow from its tip to its text, and drag a bracket from one end to the other. Type the text in the bar, then push Enter.
- Click a label to change its text or its color. Drag a label to move it, or drag its handles to move its ends. The button with the bin removes it. Escape closes the bar.
- A label stays at its bases and at its height in the track. It goes away when you close the track. The view of the whole genome does not show labels.
- To write a note on a read or a variant, click the read or the variant to open its card. Click **Note** in the card, type the text, then push Enter. The squares under the field give the note a color.
- A dot marks each read and each variant that has a note. The card under the pointer shows the note, and images show its text beside the dot.
- Click a note in the annotations to go to its read or its variant. There you can also change or remove the note. genie finds a read by its name and its bases, and a variant by its bases and its alleles. The notes of a track go away when you close the track.
- **Lift…** moves the regions from a different assembly to the assembly in view with a chain file (see [Liftover](#liftover)).
- Regions show as bands under the ruler. Put the pointer on a band to see its name and its note, and click the band to go to the region. Sessions keep the regions with their colors and notes. They keep the labels and the notes of the tracks too.

### Your own features

- The track **My features** shows the features that you make. Examples are an enhancer, and a transcript that you see in your reads.
- To draw a feature, click **+** in the annotations, click the tool **Feature** and drag over the bases on a track. Type the name in the bar. You can also right-click a track and click **Add a feature here…**. The first feature adds the track.
- To copy a feature from a different track, open its card and click **Copy to My features**. The copy keeps the strand, the parts and the coding part.
- Click a feature on the track to open its card. Its fields change the name, type, strand, parts, coding part and note. The squares change the color, and the button with the bin removes the feature. Write the parts as ranges, for example "101-200, 301-450".
- The annotations list your features, and the locus bar finds them by name. Sessions keep them. They go away when you close the track.
- To write the features to a file, right-click the track and click **Export features…**. A GFF3 file keeps all the fields. A BED file does not have the type and the note.
- A second track can keep a different set of features. To add it, click **New feature track** in the genie menu. A feature that you draw on this track goes there. All others go to the first track.

## Copy

- Push Ctrl+C (Cmd+C on macOS) to copy the locus of the view, for example `chr1:1,001-2,000`. If the view has more than one locus, genie copies all of them, with a space between them. If you clicked a card to keep it open, Ctrl+C copies the text of the card with its note.
- Right-click the ruler or a region in the annotations, then click **Copy locus** or **Copy sequence**.
- **Copy sequence** copies the bases in FASTA format, with 60 bases on each line. The header is the locus, for example `>chr1:1001-2000`. If the sequence track shows the reverse strand, genie copies the reverse complement and adds `(-)` to the header. genie copies up to 1 Mb.

## Tracks

- Put the pointer on a feature, a read or a variant to see its data. Click to keep the card open.
- A transcript of a GFF3 or GTF file is one feature with its exons and its coding part, and it has the name of its gene. The coding part includes the stop codon. The CDS lines of GTF files leave it out, so genie adds the bases of the `stop_codon` lines. A gene of a bacterium can have proteins with different starts. Then each protein is a feature. NCBI makes an ID from the place of a feature without a name. Such a feature shows its note or its kind. The lines for a whole contig do not show. They are the `chromosome` lines of Ensembl and the `region` lines of NCBI.
- A card also shows the other fields of the file. These are bigBed fields with their descriptions, GFF3 and GTF attributes, and the BED columns after column 12 (Column 13 and so on). A BED file can have the columns of the bigGenePred format of UCSC. Then a transcript has the name of its gene, and its card shows its ID. A variant card shows the INFO entries with the descriptions from the `##INFO` lines of the header. If two descriptions give the same short label, the card shows the INFO IDs, for example `AF_EUR` and `AF_EUR_unrel`. genie does not show empty fields, fields with the value `none` or `.`, and bigBed fields that UCSC hides (names that start with `_`).
- In a bigBed card, each item of a list keeps its place, and an item without a value (empty, `-inf` or `nan`) shows as –. For example, the alleles and the frequencies of the projects in dbSNP agree item by item. A Sequence Ontology number shows its term, for example `5_prime_UTR_variant (SO:0001623)`. genie does not show 0, which is no term.
- A card shows up to 6 fields. Click to keep the card open and see all fields. If the card is taller than the window, scroll it. Ctrl+C (Cmd+C on macOS) copies the card with all fields.
- genie keeps the first 400 characters of the INFO column of each variant, without the annotations of VEP, SnpEff and bcftools (see below). If it cuts the INFO column, the card shows **More INFO**. genie also keeps the fields that the filter of the track or the columns of a report use, wherever they are in the INFO column.
- A variant card shows QUAL and FILTER as the fields Quality and Filter.
- A variant card also shows the change of the variant on the transcripts of the open feature tracks. It uses the notation of the Human Genome Variation Society (HGVS), for example "BRCA1 p.Arg1699Trp · c.5095C>T". genie uses the transcripts in view that have a strand and a coding part, for example from BED12, bigBed, GFF3 and GTF files. It gets the bases from the reference. The card shows up to 3 transcripts, with the protein changes first, and the number of the other transcripts. "p.Leu12=" keeps the amino acid, "p.Arg37Ter" makes a stop codon and "p.Lys45fs" moves the reading frame. A variant in the 2 bases next to an exon shows "splice site". A variant out of the coding sequence shows its place and its c. position. The places are the 5′ UTR (for example "c.-14G>A"), the 3′ UTR ("c.*32C>T") and introns ("c.92+5G>A"). A deletion of whole exons shows "exon deletion", and a deletion of the whole transcript shows "transcript deletion". A change of the stop codon shows the extension, for example "p.Ter148GluextTer?". An allele with unknown bases (N) shows "p.?". genie moves an insertion or a deletion in a repeat to the 3′ end of the transcript, as HGVS asks. An insertion of the bases before it is a duplication, for example "c.417dup" or "p.Lys2dup". Bases that change to their reverse complement are an inversion, for example "c.76_77inv". Some genes, for example TXNRD2, have a stop codon inside the coding part. genie shows it as the amino acid "Sec". Each alternate allele of a site has its own lines.
- The genes on chrM (or MT) use the genetic code of the mitochondria of vertebrates, where TGA is Trp. For the genome of a fly or a yeast, select a different code in the setting **Mitochondrial code**. The reading frames under the sequence use the same code.
- A transcript in a gene file can lack its start and begin in the middle of a codon. genie then takes the reading frame from the file. It is the phase of the CDS lines of GFF3 and GTF, `exonFrames` in the gene tables of UCSC, and `codon_start` in GenBank files. The amino acid of the cut codon is unknown, so a change there shows "p.?". genie does not use a transcript whose coding part ends in the middle of a codon.
- A VCF file can have annotations from Ensembl VEP (`CSQ`), SnpEff (`ANN`) or `bcftools csq` (`BCSQ`). Then the variant card shows the 3 most severe annotations, one line for each, and the number of the other annotations. An example line is `BRCA1 · missense_variant · MODERATE · ENST00000357654.9:c.5095C>T · p.Arg1699Trp`. For the same impact, the transcripts that VEP marks as canonical, MANE Select or picked come first. `bcftools csq` does not give the impact, so genie gets it from the consequence, as VEP does.
- An open card of a variant on hg38 or hg19 can show its allele frequency in gnomAD. genie uses gnomAD v4.1 for hg38 and v2.1.1 for hg19, with the exomes and the genomes together. genie knows a human reference by its genome or by the length of chromosome 1. To start, click **Ask gnomAD** in the open card, or turn on **gnomAD** in Settings. genie then sends the place and the alleles of each variant whose card you keep open to the gnomAD API (gnomad.broadinstitute.org). It sends no other variants. The card shows the frequency, the alleles and the homozygous samples, for example "gnomAD v4.1: 1.23 % · 12 of 974 alleles · 1 homozygote". It also shows the frequency of each genetic ancestry group. A site with more than one alternate allele shows a line for each of its first 3 alleles, without the groups. genie writes an allele as gnomAD does, without the bases at its ends that the two alleles share. So an allele that genie cannot find can have a different form in gnomAD. gnomAD answers at most about 10 questions a minute. So genie asks at most 8 a minute and keeps each answer until it closes. Turn off **gnomAD** in Settings to stop.
- An open card of a variant on hg38 or hg19 can show its AlphaMissense score. The score goes from 0 to 1, and it shows how likely a change of an amino acid causes disease. A score under 0.34 is likely benign, and a score over 0.564 is likely pathogenic. The scores between them are ambiguous. To start, click **Ask AlphaMissense** in the open card, or turn on **AlphaMissense** in Settings. genie then reads the score of the variant from the files at UCSC, so the server sees the place of the variant. Only changes of one base have a score. The scores are predictions for research, and nobody approved them for use in the clinic. They come from Google DeepMind ([the paper in Science](https://doi.org/10.1126/science.adg7492)) with the license CC BY 4.0.
- An open card of a gene or a transcript on hg38, hg19 or hs1 can show data of gnomAD and GTEx about the gene. Click **Ask gnomAD** or **Ask GTEx** in the open card, or turn them on in Settings. genie then sends the Ensembl ID or the symbol of the gene to the API of that service. The addresses are gnomad.broadinstitute.org and gtexportal.org. Only the cards that you keep open ask, and genie keeps each answer until it closes.
  - gnomAD gives the constraint of the gene. The card shows the probability of loss-of-function intolerance (pLI) and the Z score of the missense variants. It shows the loss-of-function observed/expected upper bound fraction (LOEUF) too. It also shows the observed and the expected loss-of-function variants. The values are from v4.1 for hg38 and hs1, and from v2.1.1 for hg19. The card says "Intolerant to loss of function" when LOEUF is under the limit that gnomAD recommends. This limit is 0.45 for v4.1 and 0.35 for v2.1.1. If gnomAD flags the gene, the card shows the flag instead. An example is an unusual number of synonymous variants.
  - GTEx gives the median expression of the gene in 54 tissues, in transcripts per million (TPM), from GTEx v10. The card shows the 8 highest tissues with bars. Click **Show all 54 tissues** to see the others.
  - genie finds the gene by the Ensembl gene ID or the gene symbol in the fields of the feature. The symbol that a transcript shows as its name counts too. In a BED file with 12 columns, a feature with a shorter coding part is a transcript, and its name is the symbol.
- The fields **Consequence**, **Impact**, **Gene** and **Biotype** list the values of all annotations of the variant. Use them to filter the track, for example to keep only the variants with a HIGH impact. The other columns of the first annotation are fields with the name of the INFO field before them, for example `CSQ SIFT`. genie finds annotations in each INFO field whose description names its columns, as VEP, SnpEff and bcftools write them.
- To filter a track, click a value in a card that you keep open. Then click **Keep only** or **Hide** the value. For a number, the menu has a box with the value. Keep the value or type a different number, then click **At least** or **At most**. Each rule hides more features or variants. A value with commas passes when one of its items passes. Examples are the tags of a GENCODE transcript and the frequencies of a dbSNP variant.
- A filtered track shows the number of features or variants in view that it keeps, for example "12 of 586", at the top right. Click the number, or right-click the track, to see the rules. Click × to remove a rule.
- Click **Label with this field** in the same menu to name the features with that field, for example the gene type. **Label with name** in the track menu goes back.
- Filters and labels apply when the track shows features or variants. A filtered bigBed track wider than 10 Mb shows the density of the features that the filter keeps. The data in view must be 16 MB or less. With more data, the track shows the density of all features, and the count asks you to zoom in. **Next feature** and **Previous feature** skip the features and variants that the filter hides. You can type a name that a filter hides. genie then goes to it, and a note says so, for example "TP53 is hidden by the filter of GENCODE V48." Sessions and images keep the filters. In a session file, a rule of a VCF track can also name an INFO key, for example `least = EUR_AF: 0.05`. The rule then takes the label of the field of that key.
- Type a feature name, a transcript ID or a variant ID in the locus box to go to it. The search ignores letter case. genie finds variant IDs in VCF files up to 50 MB. It also finds names in bigBed files that have a name index (`bedToBigBed -extraIndex=name`), and in other bigBed files up to 50 MB.
- BED and bigBed features use the colors of the file (`itemRgb`). Right-click the track and turn off "Use file colors" to use the track color.
- In a bigBed file of gene models (bigGenePred), each transcript shows its gene symbol. genie uses the field that the file describes as the gene symbol. If there is no such field, it uses `geneName2`, then `name2`. A track from the [UCSC track list](#ucsc-tracks) can set the field. For example, mm10 UCSC Genes uses `geneName`.
- In a variant track, the color of a site shows the change. An SNV has the color of its new base, an insertion is purple and a deletion is dark gray. A site that does not pass FILTER has a light color.
- Structural variants from callers such as Sniffles2, Manta, DELLY, pbsv and cuteSV show over their full length. A deletion is dark gray, a duplication vermillion, an inversion green and an insertion purple. genie finds them by their SVTYPE, by a symbolic allele such as `<DEL>` or `<DUP:TANDEM>`, or by a breakend such as `G]chr17:198982]`. The card says the type and the length, for example "Deletion · 2,345 bp", and "imprecise" for an IMPRECISE call. The length of an insertion is from SVLEN, SVINSLEN, INSLEN or SVINSSEQ. Without these, the card shows no length. The number in an allele such as `<STR18>` is how many copies a repeat has, so the card shows that allele as it is. A complex rearrangement, such as a CPX record of gnomAD-SV, also shows over its full length. Its card says "Complex rearrangement".
- Thin lines with ends show the confidence intervals of the start and the end (CIPOS and CIEND).
- A lane above the sites shows each breakend (BND) as an arc to its other end. Two breakends that join each other give one arc. A breakend to another chromosome shows as a stub, and its card names the other end, for example "Breakend · other end chr2:321,682". genie finds the other end in the alternate allele, or in CHR2 with POS2, END2 or END, as gnomAD-SV and other callers write it. A breakend takes one base, also when its END is on the other side.
- Under the sites, each sample has a row. A heterozygous call has a light color, a homozygous alternate call the full color, and a homozygous reference call gray. A sample with no call has no mark. If there are more than 100 samples, the rows are thin. If there are more than 300 samples, each row shows a group of samples. The row shows the strongest call of the group: homozygous alternate, then heterozygous, then homozygous reference. The card names the samples of the row.
- A signal track has a bar for each pixel. The bar goes to the mean value, and a light color goes to the maximum value. Values below zero go down from a zero line. The range of the values in view is at the top right.
- Right-click a signal track to show a line instead of bars. Turn on "Shared scale" on two or more signal tracks to give them the same range.
- To fix the range of a signal track, right-click it, type the minimum and the maximum, then push Enter. The fields show the range in view. **Auto range** goes back to the range of the data in view. A track with a fixed range does not use "Shared scale".
- To show two or more signal tracks in one lane, right-click a signal track, then click a track under **Overlay on**. The lane shows each signal as a line in the color of its track, with one range for all. If two tracks have the same color, genie gives the added track a different color. To show a track in its own lane again, right-click the lane and click the track under **Separate**.
- To compare a signal track with another signal track, right-click the track and click the other track under **Compare with**. An example is ChIP with its input. The lane then shows the log2 ratio of the two values at each pixel. genie adds 1 to each value, so that a value of 0 does not give an infinite ratio. Right-click the lane to show the **Ratio** or the **Difference** instead, or click **Stop comparing**. A chip at the right of the lane names the comparison, and the card shows its value. The lane shows nothing where the other track has no value. If you remove the other track, the comparison stops. Sessions keep the comparisons.
- Double-click a track name to change it, then push Enter. Push Escape to stop. If you delete the name, the track shows its file name again. The track menu also has **Rename**.
- Right-click a track to set its rows, its color or its place. When the pointer is on a track, a ⋯ button next to its name opens the same menu and a × button removes the track.
- A feature track shows at most 100 rows. An expanded track that needs more rows shows squished. A line under the rows counts the rows that do not show, for example "242 more rows · zoom in or filter". Zoom in, or filter the track, to see them.
- Click **Track settings…** at the top of the track menu to see all settings of the track in one dialog. The dialog has the name, color, rows and height, and the settings of the kind of track. Each change shows at once.
- Right-click a read track to show duplicate reads and soft clips, or to keep all reads.
- Where the reads are deep, a read track keeps a part of the reads that start in each window of 50 bases, as IGV does. A thin line under the coverage marks the windows where it left reads out. Put the pointer on a mark to see the number of reads that it left out. To keep all reads, right-click the track and turn off **Down-sample**.
- genie colors unusual read pairs. Vermillion is an insert size that is larger than expected, and blue a smaller one. Green is two mates on the same strand, and purple mates that point away from each other. Orange is a mate on a different chromosome. The expected insert sizes come from the loaded pairs. Right-click a read track to turn these colors off.
- Right-click a read track and click **View as pairs** to put the two mates of each pair on one row. A thin line joins the two mates. A pair takes the space from the start of one mate to the end of the other. So pairs with an unusual insert size are easy to see. A mate whose other mate is not in the loaded region stays alone. Secondary and supplementary reads do not join a pair.
- An insertion in a read has a purple mark when you zoom in to single bases. Long reads often have insertions of 10 bases or more. Such an insertion has a purple box with its length in every view, and a mark in squished and collapsed rows. Put the pointer on the mark or the box to see the length and the place of the insertion in the read card. The field **Inserted bases** holds its bases. Ctrl+C (Cmd+C on macOS) copies the card with all the bases.
- Right-click a read track to sort the rows by the base at that position. You can also group the reads by phase (HP tag) or by strand.
- The card of a paired read shows the mate position, the insert size, the pair orientation and the HP and RG tags.
- To see a mate that is far away or on another chromosome, click the read to keep its card open. Then click **View mate**. genie shows two panels side by side, each as wide as the view. The read is in the middle of the first panel, and the mate in the middle of the second.
- A read card also lists MAPQ, the insert size of a pair and the small tags of the read as fields. Examples of tags are NM, AS and CB. In a card that you keep open, click a field to keep only or hide the reads with that value. For a number, you can also keep the reads with at least or at most that number. genie loads the reads again with the filter. For a tag, the menu also has **Group by this tag** and **Color by this tag**. Groups show numbers in order, then text values, then the reads without the tag. A track shows at most 30 groups. The smallest groups go together as "Other values". Color by a tag gives the 5 most common values in the loaded reads the 5 track colors. The other reads are gray. Right-click the track and click **Group by** or **Color by** with the tag name to stop. CRAM files from samtools usually leave out the NM and MD tags, so their reads do not show them.
- Right-click a read track to show secondary reads, supplementary reads or reads that failed the quality checks of the sequencer. You can also hide the reads under MAPQ 1, 10, 20 or 30 (**MAPQ ≥**). Sessions keep these settings.
- A read with MAPQ 0 is placed in more than one spot of the genome. genie shows it in a light color, and its card says "placed in more than one spot".
- A split read has other parts in the genome (SA tag). A dark mark shows the clipped end of the read. The card lists the other parts, for example "chr2:1,234,000 + · MAPQ 60". In a card that you keep open, click a part to go to it.
- A read that spans an intron (N in the CIGAR) shows a thin line over the intron. Above the reads, an arc joins the two ends of each splice junction. A higher and thicker arc has more reads. The color of the arc shows the strand: blue for forward, vermillion for reverse and gray if the strand is not known. The strand comes from the XS or ts tag of the reads. If the reads have no such tag, the strand comes from the bases at the two ends of the intron. These are GT-AG, GC-AG or AT-AC on the forward strand, or their reverse complements. If there is space, the arc shows its number of reads. The count includes all reads, also the reads that down-sampling hides. Put the pointer on an arc to see its position, reads, strand and intron length. A collapsed read track shows the coverage and the arcs.
- Long reads can have base modifications (MM and ML tags), for example 5mC from nanopore or PacBio. Right-click a read track and turn on **Color by modification**. The reads become gray, and each call has a color. Vermillion is modified, blue is not modified, and a light color is a probability near 50%. Mismatches stay on top. When you zoom out, a pixel shows the mean probability of its calls. The card of a read counts the calls for each modification, for example "Modified 5mC 34 of 120". It counts the calls with a probability of 50% or more. Some programs leave the bases that are probably not modified out of the MM tag. The tag then has a `.` after the modification, as in `C+m.`, or no sign. genie shows and counts these bases as not modified. With a `?`, as in `C+m?`, the state of the bases left out is unknown, and genie does not count them.
- When **Color by modification** is on, a lane above the reads shows the share of modified reads at each site. A vermillion bar goes up to the share of modified calls, and gray fills the rest. If you group the reads by phase or by strand, each group has a lane with the group name. At a CpG, genie adds the calls of the two strands together, at the C of the forward strand. At a base that differs from the reference, a call counts only when 20% of the reads or more have that base. So a misread base does not make a bar, but a variant that makes a new CpG does. Put the pointer on a bar to see the counts, for example "Modified 12 of 20 reads · 60 %". The card also gives the counts of the other modifications at the site. The lane shows 5mC, or the modification with the most calls if the reads have no 5mC. To show a different modification, right-click the track and click it, for example **Show 5hmC**.
- When the reads are in groups, for example by phase, right-click the track and turn on **Methylation difference**. A lane under the methylation lanes compares the first two groups, for example haplotype 1 against haplotype 2, at each site. A bar goes up when the first group has more modified reads, and down when the second group has more. A bar goes to 100 percentage points at most. A dot marks the sites where Fisher's exact test on the read counts gives p < 0.05. Put the pointer on a bar to see p, the difference and the counts of each group. There is no correction of p for the number of sites.
- genie opens bedMethyl files from `modkit pileup` as signal tracks. genie knows a bedMethyl file by its name (`.bedMethyl`, also compressed) or by its columns, also if the name ends with `.bed`. The bars show the percent of modified reads, from 0 to 100. Right-click the track to select the modification, for example **Show 5hmC**. **Join CpG strands** adds the counts of the two strands of each CpG together, at the C of the forward strand. genie joins two sites only if the file has a site on each strand. Turn it off to see each strand. Zoom in until a pixel shows less than 8 bp. Then the card of a site shows its counts, for example "Modified 12 of 20 reads · 60 %".
- To compare two groups of bedMethyl files, for example tumor samples with normal samples, put each group in a folder of the tracks panel. Right-click a track of the first folder and click a track of the second folder under **Compare with**. Then right-click the lane and click **Methylation difference**. At each site, genie adds the counts of the bedMethyl tracks of each folder. The lane shows the difference as for the groups of a read track. A bar goes up when the first folder has more modified reads, and down when the second folder has more. A dot marks where Fisher's exact test gives p < 0.05. Put the pointer on a bar to see p, the difference and the counts of each folder. A hidden track is not loaded, so its counts are not in the sum. A track that has no folder, or that is in the same folder as the other track, is a group alone.
- To list the differentially methylated regions (DMRs) of a methylation difference, right-click the track and click **DMR table**. The palette also has **Show the DMR table**. A table under the tracks lists the DMRs of the sites in view. A DMR is a run of 3 or more CpGs in a row. Each CpG has p < 0.05 and a difference of 10 percentage points or more. All differences of a run go in the same direction, and two CpGs are at most 500 bp apart. One CpG that does not keep to these rules does not end a run, but two in a row do. Such a CpG is in the length of the DMR, but not in its CpGs or its mean difference. Each row shows the place, CpGs, length, smallest p and mean difference (the first group minus the second group). Click **5** or **10** at **CpGs at least** to keep only the longer DMRs. Click a row to go to its DMR. **Export BED** saves the DMRs as a BED file, with the mean difference as the name and the number of CpGs as the score. There is no correction of p for the number of sites.
- An interaction track shows links between two regions, for example chromatin loops from Hi-C or ChIA-PET. genie opens bigInteract files, BEDPE files, and the loop lists of Juicer and HiCCUPS. bigInteract files are bigBed files with the UCSC interact fields, also with the older names `region1` and `region2` of the ends. In a loop list, the header line gives the names of all fields, and the `color` column gives the color of each arc. Each link is an arc from the middle of one end to the middle of the other, with a small block at each end. A longer link rises higher. A link with a larger value has a thicker line. The value is the `value` field of bigInteract or the score of BEDPE. An arc with an end outside the view goes past the edge. A link to another chromosome shows as a short stub at its end in view. The arcs use the colors of the file. Right-click the track and turn off **Use file colors** to use the track color. Put the pointer on an arc, an end or a stub to see the two ends, the distance and the other fields. A BEDPE header line gives the names of the fields. Zoom in to 50 Mb or less to see the links of a bigInteract file.
- A junction track shows the splice junctions of a STAR `SJ.out.tab` file or a junction BED file as arcs. The arcs are as in the junction lane of a read track. An arc goes from the start to the end of the intron. A junction with more reads has a higher and thicker arc, with the number of its reads over it. For STAR, the number counts the uniquely mapped reads. The color shows the strand: blue for forward, vermillion for reverse, and gray when the file does not give it. Put the pointer on an arc to see the intron, the reads and the fields of the file. For STAR, the fields are the multi-mapping reads, the splice motif (for example GT/AG), the annotation and the largest overhang. In a card that you keep open, click a field to keep or hide junctions, for example the junctions with at least 10 unique reads. When more than 5,000 junctions are in view, the track shows the 5,000 with the most reads. Drag the bottom edge of the track to make it taller.
- A Hi-C track shows the contacts of a `.hic` file of Juicer (versions 6 to 9) as a triangle over the diagonal. Contacts between near bins are at the bottom, and contacts between bins farther apart are higher. Each contact is a block of one bin, in rows that stand for the rotated matrix. The color goes from light gray to vermillion. The full color starts at the 95th percentile of the counts in view that are 2 bins or more from the diagonal. The diagonal and its next bins, which have much higher counts, get the full color. The colors follow a curve when the middle of those counts would get less than a fifth of the full color. The curve gives it a fifth. So the view of a whole chromosome stays bright, also where the contacts of near bins are much higher than the others. The size of the bins follows the zoom. genie uses the smallest bin size of the file that gives blocks of 2 to 8 pixels. genie reads only the blocks of the matrix that the view needs, also from the web.
- Right-click a Hi-C track to select the normalization of the file, for example **KR normalization** or **SCALE normalization**. **No normalization** shows the counts. Without a choice, genie uses SCALE, KR, VC_SQRT or VC, in this order, if the file has it. A file can have no vector of a normalization for a chromosome at a bin size. Then the map shows the counts there. **Observed/expected** divides each value by the expected value at its distance. Values below 1 are blue and values above 1 vermillion, with the full colors at 1/4 and 4. To set the colors of the counts, type a count in **Full color at** and push Enter. The colors then follow a straight line to that count. **Auto range** goes back. Sessions keep the count. Put the pointer on a block to see its two bins, their distance, the value and the normalization. Drag the bottom edge of the track to make the triangle taller.
- genie opens cooler files (`.cool`, and `.mcool` with more than one bin size) as Hi-C tracks too. It reads the chromosomes, the bins and the pixels of the HDF5 file, and only the pixels of the view. The normalizations are the columns of balancing weights of the bins, such as **weight normalization** from `cooler balance`. genie multiplies each count by the weights of its two bins. The weights **KR**, **VC** and **VC_SQRT** are vectors of Juicer, and they divide the count, as in the `cooler` library. Without a choice, genie uses `weight`, KR, VC_SQRT or VC, in this order, if the file has it. A cooler file lacks expected values. So **Observed/expected** divides each value by the mean value of the pairs of bins in view at its distance. A pair without a contact counts as 0. The bins that `cooler balance` left out do not count. genie reads the HDF5 files that cooler writes, with datasets that are whole or in chunks. It reads the deflate, shuffle and Fletcher-32 filters.
- For a virtual 4C, right-click a Hi-C track at a place and click **Virtual 4C from here**. A lane under the map shows, as bars, the contacts of the bin at that place with each bin in view. A line marks the place. The lane follows the normalization and **Observed/expected**, and the bin size follows the zoom. Put the pointer on the lane to see the value of a bin. The viewpoint must be in the loaded part of the map. Click **Stop virtual 4C** to remove the lane. Sessions keep the viewpoint.
- genie opens a table compressed with bgzip that has a tabix index as a table track, for example the CADD scores. The index gives the columns of the chromosome, the start and the end. The last header line (`#Chrom Pos …`) gives the names of the columns. A table track shows a column of numbers as a signal. At first it shows the last column of numbers, for example `PHRED`. Right-click the track to show a different column, for example **Show RawScore**. **Show rows** shows each row as a feature, with its columns as fields and the name from its first column of text. Zoom in to 10 Mb or less to see the data. Sessions keep the choice. A `.tsv` or `.txt` file without a tabix index stays a sample table.
- A track of a genome-wide association study (GWAS) shows each variant of a file of summary statistics as a dot. The dot is at the height of its -log10 p (a Manhattan plot). A gray line shows the genome-wide significance of 5×10⁻⁸, and the dots over it are vermillion. The lane goes up to the highest value in view. genie knows the file by its header line, which names the chromosome, the position and the p-value or its -log10. Examples are `chromosome base_pair_location … p_value` (GWAS Catalog), `#CHROM POS … P` (PLINK 2) and `CHROM GENPOS … LOG10P` (REGENIE). A harmonized file of the GWAS Catalog has two places for each variant. genie uses `hm_chrom` and `hm_pos`, which are the place in the genome of the catalog. The numbers that PLINK and the GWAS Catalog write for X, Y and MT also work, such as 23 for X. Put the pointer on a dot to see its row. A file with a tabix index opens at once, and genie reads only the part in view. For a file on the web, zoom in to 50 Mb or less. genie reads all of a file without an index, up to 1 GB. In the whole-genome view, every second chromosome has a lighter color.
- A copy number track shows the segments of each sample in a row. A loss is blue, a gain vermillion, and a value near 0 light gray. A log2 value of -1.5 or less is full blue, and +1.5 or more full vermillion. To use a different range, right-click the track, type the minimum and the maximum, then push Enter. **Default range (±1.5)** goes back. genie finds the columns by the header line of the file. The columns are the sample, chromosome, start, end, number of markers and value. Examples of value columns are `seg.mean`, `log2` and `MEAN_LOG2_COPY_RATIO`. If the header names no value column, genie uses the last column. A CNVkit file gets its sample name from the file name, and a GATK file from its `@RG` line. Up to 20 samples show expanded, with their names on the right. With more samples, the rows get thinner to fit, down to 1 px. Put the pointer on a segment to see its sample, length, markers and value.
- Right-click the sequence to show the reverse strand and 3 or 6 reading frames.
- Drag a track name to move the track.
- A track keeps its height while its data loads, and gray bars show in the place of the data. A feature track has room for 3 rows, and a read track has 40% of the height of the window. A number at the right, for example **+4 rows**, counts the rows that do not show. Click it to show them all.
- Drag the bottom edge of a track to set its height. Double-click the edge to show all rows, and double-click it again to go back.
- If a track has more than 200,000 shapes to draw in the view, it shows "There is too much to draw here. Zoom in." in place of the data. A read track then keeps its coverage.

### Tracks panel

Push Ctrl+Shift+T (Cmd+Shift+T on macOS) or click the list button in the title bar. The tracks panel opens at the left of the tracks. The palette has **Show the tracks** too.

- The panel has a row for each track, in the order of the tracks, with its color and its name. A track that overlays another track shows the name of the other track.
- Click a row to hide its track or to show it again. The eye of the row shows its state. A hidden track does not show in the view or in exports, and genie does not read its data. Sessions keep hidden tracks. **Hide** in the track menu also hides a track.
- Type words in **Find a track** to show only the rows whose names have all the words.
- Right-click a row for the track menu.
- Drag a row to change the order of the tracks. While you drag, the panel shows the new order. A track in a folder moves among the tracks of its folder. A loose track or a folder moves among the loose tracks and the folders.
- To put a track in a folder, right-click the track in the panel or in its lane. Then click a folder under **Folder**, or click **New folder…** and type the name. The track goes after the other tracks of the folder. **Out of the folder** takes it out.
- A folder row shows the number of its tracks. Click it to fold or unfold its rows, and its eye to hide or show all its tracks in one step. Right-click it to rename the folder or to remove it. The tracks of a removed folder stay. Sessions keep the folders.

## Variant table

- Right-click a variant track and click **Variant table** to see its variants in a table under the tracks. The palette has **Show the variant table**. Click the item again, or click ×, to close the table.
- The table has a row for each variant in view of the first locus. The columns are the chromosome, position, ID, reference allele and alternate alleles. If the file has samples, columns give the number of heterozygous and homozygous alternate calls. Then come Quality, Filter, the annotation fields and the INFO fields. If the track has a filter, the table shows only the variants that the filter keeps.
- Click a column name to sort the rows by that column: numbers in order, then text. Click again to reverse the order, and a third time to show the order of the file again. Empty cells are always last.
- Type in **Find in the table** to show only the rows with a cell that contains the text. The search ignores letter case.
- Click a row to go to its variant.
- **Export TSV** saves the rows in their order, with all columns, as a tab-separated file.
- If the view is too wide to show the variants, the table asks you to zoom in.

## B-allele frequency

The B-allele frequency of a sample at a site is the fraction of its reads with an allele other than the reference allele. A heterozygous site is near 0.5, and a homozygous site is near 0 or 1. A change of copy number or a loss of heterozygosity moves the heterozygous sites away from 0.5.

- Right-click a variant track and click **B-allele frequency**. A lane between the sites and the rows of the samples shows a dot for each site of the first sample of the file. The dots go from 0 at the bottom to 1 at the top, with a line at 0.5. The lane shows the sites where the sample has a call and 10 reads or more.
- To show a different sample, click its name under **B-allele frequency** in the track menu. The menu lists up to 8 samples around the sample that shows. The palette has **Show the B-allele frequency of** each sample, for example **Show the B-allele frequency of NA12878**. To remove the lane, click **B-allele frequency** again, or use **Remove the B-allele frequency lane** in the palette.
- genie gets the fraction from the AD field of the sample. The fraction is the reads of the other alleles, divided by all its reads. If the sample has no AD values, genie uses its `VAF`, `AF` or `BAF` field, as DeepVariant, Mutect2 or a genotyping array writes it. It then uses the DP field for the reads. A site without reads in the file shows too.
- In a wide view, up to a whole chromosome, the lane is under the density of the track. The data of the view must be 32 MB or less (8 MB for a file on the web). With more data, the lane asks you to zoom in. genie reads all of a file without an index one time for each sample.
- When you zoom out, the sites in one pixel at the same height show as one dot. A view with more than 5 sites for each pixel has small cells in place of dots. The color of a cell shows how many of the sites near it are at its height. It is full when they are one in 10 or more.
- In such a view, the heterozygous sites of a chromosome with two copies are a band at 0.5. A part of a tumor that lost one copy has only pale cells there. With one copy more, there are two bands, near 0.33 and 0.67.
- Put the pointer on a dot to see the sample, fraction, reads and call.
- The lane does not use the filter of the track. Sessions, images and undo keep the lane and its sample.

## Depth ratio

The depth ratio of two read files shows where the copy number changes. An example is a tumor sample against a normal sample of the same person.

- Right-click a read track and click the other read track under **Compare depth with**. A depth ratio track opens under the first read track, with the names of the two tracks, as "tumor.bam / normal.bam". The palette also has **Compare the depth with** each other read track. To remove the ratio track, click the name again, or remove the track.
- Each dot is the log2 ratio of the depths of the two files in a bin. Dots under 0 are blue and dots over 0 vermillion, as in copy number tracks. A line marks 0, where the two depths are the same. genie divides the depth of each file by its usual depth, the median of the bins of all main chromosomes. So a file with more reads does not move all the dots up, and the gain or the loss of a whole chromosome shows.
- In views wider than 1 Mb, the depth of each 16 kb bin comes from the index alone, as in goleft indexcov. For a BAI index, it uses the bytes between the windows. For a CRAI index, it uses the bytes of each slice. genie reads no reads, also for files on the web. A BAI index must have the counts of reads that samtools index adds. The index of long reads shows their depth only roughly in 16 kb. So bins with much noise join, up to 64 to a dot (about 1 Mb).
- In a view of 1 Mb or less, genie counts the bases of the reads in each bin. The bins are 4 pixels and 500 bases or more. The reads of the view must be 32 MB or less (8 MB for a file on the web). Secondary alignments do not count. With more data, the bins come from the indexes. The index of a CRAM file has the depth in bytes, so each of its reads has the mean bytes of the reads around it.
- Lines in the color of the text show the segments, the parts of the chromosome with one ratio. genie finds them in the bins of the whole chromosome from the indexes, by circular binary segmentation (CBS) as in DNAcopy. It looks for the part that differs most from the other bins, at an end of the chromosome or in its middle. So a short gain or loss in a long chromosome also gets a segment. The p-value comes from a t-test, where DNAcopy uses permutations. The part becomes a segment when p multiplied by the number of possible parts is less than 0.001. genie then does the same in each new part. A segment has 5 bins or more, which is about 80 kb. The line of a segment is at its mean log2 ratio.
- Put the pointer on a dot to see the bin, its log2 ratio and the two depths over their usual depths. The card also says where the depths come from. Put the pointer on a line to see the mean log2 ratio of the segment, its bins and its length.
- The lane shows the log2 ratios from −2 to +2. To change the range, type a number in **Range ±** in the track menu and push Enter. **Default range (±2)** goes back. Drag the bottom edge of the track to make it taller.
- Sessions keep the ratio track, its two read tracks and its range. A read track with a lift cannot be in a ratio.

## Variant review

Look at the variants of a file one after the other, for example the calls of a variant caller with the reads under them. Mark each one true, false or not sure, with a note.

- Right-click a variant track and click **Review variants…**. The palette also has **Review the variants**. A bar under the tracks shows the first variant from the left edge of the view, in the middle of the view. When the view is wider than 1 Mb, genie shows 200 bp around each variant.
- Push T to mark the variant true, F to mark it false and U to mark it not sure. You can also click **True**, **False** or **Not sure** in the bar. **Clear** removes the mark.
- Type a note in the note field of the bar. The note goes with the mark. Push Enter in the field to use the keys of the review again.
- Push N or P, or click the arrows, to go to the next or the previous variant of the file. **Next variant** and **Previous variant** do the same. Variants at the same position come one after the other. The arrows skip the variants that the filter of the track hides. For example, hide the Review values true, false and not sure to go only to the variants without a mark.
- A strip over the sites shows the mark of each variant: green for true, vermillion for false and gray for not sure. The card and the variant table show the fields **Review** and **Review note**, and filters can use them.
- **Export…** saves the marks as a TSV file with the chromosome, position, ID, alleles, mark and note. For a VCF file on the computer, it can also save a copy of the file. The copy has the INFO fields REVIEW and REVIEW_NOTE on the marked variants. A name that ends in .gz gives a copy with bgzip. genie does not write over the open file.
- Sessions and undo keep the marks. genie cannot review the variants of a lifted track.

You can also review the regions of a feature track. Examples are the targets of a BED file, the peaks of a peak caller and the genes of an annotation.

- Right-click the track and click **Review regions…**. The palette also has **Review the regions**. The view shows each region with some bases on each side of it.
- Mark a region **Pass**, **Fail** or **Not sure**. The keys and the note work as for variants. Regions with the same start and end are one region in the review and share its mark. The card of the region shows **Review** and **Review note**.
- **Export…** saves the marks as a TSV file with the chromosome, start, end, name, mark and note. The positions count from 1.

## Variant comparison

Two files can have the calls of the same samples, for example your calls and a truth set, or the calls of two variant callers. genie shows which variants are in both files, which ones have another genotype, and which ones only one file has.

- Right-click a variant track and click the other variant track under **Compare with**. The palette also has **Compare the variants with** each other variant track. The comparison goes both ways, so each of the two tracks shows what the other file has. Click the name again to stop.
- A strip over the sites has a mark for each variant. A gray mark shows a variant of both files, and an orange mark shows another genotype. A vermillion mark shows a variant that only the file of the track has. The card, the variant table and the filters have the field **Comparison** with the values "In both files", "Other genotype" and "Only here".
- For another genotype, the card counts the copies of the allele in both files. An example is "HG002: 1 copy here, 2 copies in truth.vcf.gz". Each allele compares on its own. If only the other file has a second alternate allele at the place, the track of that file shows the other genotype, and this track does not. So look at both tracks.
- **Only differences** in the menu hides the variants that both files have. **Next variant** and **Previous variant** then go to the next or the previous difference in the whole file. The variant table counts the variants in view for each value of the field.
- Two files can write the same change in different ways. genie compares the changes that the alleles make to the reference. A deletion at the left end of a repeat is the same as one at its right end. The two places can be at most 1,000 bases apart. A record with two alternate alleles can match two records of the other file, and a record of two bases can match two SNVs.
- One file can write a change as a mix of insertions, deletions and SNVs that the other file writes in another way. genie shows these variants as differences. For the numbers of a benchmark, use a tool such as `vcfeval`, which finds more of them.
- A structural variant of 50 bases or more matches a structural variant of the same type in the other file. Their starts are at most 500 bases apart, and the shorter one has 70 % or more of the length of the longer one. Truvari has the same limits.
- Samples with the same name compare with each other. When each file has one sample, these two samples compare. Without such samples, only the alleles compare. A genotype with a missing allele matches each genotype that it can be.
- All variants of the other file count, also the ones that its filter hides. genie does not use the confident regions of a truth set. Open their BED file as a track to see which variants are in them.
- Sessions and undo keep the comparison. It stops when one of the two tracks closes. A lifted track cannot compare, and the density in a wide view has no strip.

## Variant reads

A table under the tracks counts the reads that have each variant of a file, in each open read track. With a tumor and a normal sample of the same person, it finds the variants that are only in the tumor.

- Open the variant file and the read files. Right-click the variant track and click **Variant reads**. The palette also has **Show the reads with each variant**. The table has the variants that pass the filter of the track, up to 5,000.
- Each read track has a column, for example "38.3 % · 23 of 60". So 23 of the 60 reads there have an alternate allele. genie compares the bases of a read with the alleles of the variant, also for insertions and deletions. An aligner can put an insertion or a deletion in a repeat at another place. Such a read does not count for the variant.
- The two reads of a pair show one molecule. They count as one read where both have the variant, and they do not count when they have different alleles.
- Click the name of the normal sample after **Normal**. genie picks a track with `normal`, `germline`, `control` or `blood` in its name. The column **Found** then compares it with the other tracks:
  - **Only in others** is a variant with 3 reads or more, and 5 % or more of the reads, in another track. The normal sample has 8 reads or more there, and 2 % of them or less have the variant.
  - **In normal** is a variant with 3 reads or more, and 5 % or more of the reads, in the normal sample.
  - **Not sure** is a variant of another track for which the normal sample has too few reads, or some reads with the variant. It is also an insertion or a deletion near another one in the normal sample, which can be the same change at another place. That other one is at most 20 bases away, in 3 reads or more and in 20 % or more of the reads.
  - **Few reads** is a variant that no track shows with enough reads.
- Click **Only in others** to hide the other variants. Click a row to go to its variant, and click the name of a column to sort the rows by it.
- The filter and the choices of each read track count, for example about duplicates. Down-sampling does not. A variant without bases, as `<DEL>`, has no row.
- **Export…** saves the rows as a TSV file, with the counts for each track.

## Variant calls

genie can call the small variants of the reads in view. This is for a look at a gene or an amplicon. For a whole genome, use a caller such as DeepVariant, Clair3 or GATK.

- Go to a region of up to 100,000 bases. Right-click a read track and click **Call variants**. The palette also has **Call the variants of the reads in view**. The substitutions, insertions and deletions open as a variant track with the genotype of the sample. When more than one locus is in view, genie calls the first one.
- The calls use the reads that the track shows, with its MAPQ floor and its filters, and without down-sampling. Secondary alignments and bases with a quality under 10 do not count. The two reads of a pair count as one where they overlap.
- The genotype is the one that explains the reads best, for a genome with two copies. A place needs 3 reads and 12 % of the reads with another allele. An insertion or a deletion in a repeat stands at its leftmost place, and the reads must go over the whole repeat. In a long repeat, sequencers make more errors and people differ more often, and genie counts both.
- When the reads have haplotypes, for example from HP tags, and the reads of each haplotype agree, the genotype is phased. The first allele is the one of haplotype 1.
- A card shows the reads with each allele on the two strands and of the two haplotypes. The column **Filter** has PASS or a reason for care. `LowQual` is a quality under 20, and `LowDepth` is fewer than 8 reads. `StrandBias` means that all reads with the allele are on one strand and the others are not. `Repeat` is a gap in a repeat of 9 copies or more, with a genotype quality under 20.
- To compare the calls with the VCF file of another caller, use **Compare with** in the menu of the new track.
- The file is in the folder `calls` of the cache folder. The same view again replaces its calls. **Export TSV** in the variant table saves them as a table.
- genie does not call structural variants, copy numbers or variants in a part of the cells. A test compared the calls in 8 Mb of chromosomes 2 and 11 with version 4.2.1 of the HG002 benchmark from Genome in a Bottle. With about 30 Illumina reads at each place, genie found 99.5 % of the substitutions and 90 % of the insertions and deletions. Most of the missed ones are in long repeats. Of the calls with PASS, 99 % were right. They have 72 % of the insertions and deletions.

## Pangenome graphs

A pangenome graph has the genomes of more than one person. Its segments are pieces of sequence, and each haplotype is a walk through them. genie shows such a graph on the genome that is open.

- Open a GFA file as a track. Files from `minigraph`, Minigraph-Cactus, PGGB and `vg` work. genie uses the walks (`W` lines) or the paths (`P` lines) of the haplotypes. A file of `minigraph` has no haplotypes, so genie finds the other ways from its links.
- Each place where a haplotype leaves the reference is a bubble. A bubble shows as a variant, with its other sequences as alleles, and each haplotype has a row. Segments can have the same bases, so a way with the bases of the reference is not an allele, and ways with the same bases are one allele. So filters, cards, the variant table and the comparison with a VCF file work as for other variants.
- The **graph lane** shows the reference as a bar, and each other allele as a segment over it. A line goes from the start of the bubble to the segment and back to its end. The segment is as wide as its bases, up to 160 pixels. An allele with more haplotypes has thicker lines, and an allele without bases has only the line. Up to four alleles fit over each other. A wide view shows the ones with the most bases. A bubble that is larger than the view shows only where the others leave room.
- Click **Graph** in the menu of the track to hide the lane. A VCF or BCF track has the same item, which shows its variants as a graph.
- A web page or a file for the web viewer has the bubbles as variants, without the graph lane.
- The header of the file names its references (`RS`). Else genie takes the walks with a name such as GRCh38 or CHM13, or the first one. When a file has more than one, genie takes the one whose contigs have the lengths of the open genome.
- A bubble can be inside a larger one. A haplotype that goes around the larger one has no allele at the smaller one.
- A card shows the haplotypes with each allele and the names of the segments. An allele longer than 1,000 bases has its length in place of its bases.
- genie reads all of the file, so a graph of one chromosome or of a region works best. The limit is 4 GB on your computer and 200 MB on the web, with up to 1 GB of bases and 200 million steps. To make a smaller graph, use `vg chunk` or `odgi extract`.

## LD

LD (linkage disequilibrium) measures how often the alleles of two variants go together in the samples of a file. genie shows the r² of each pair of variants in view, as Haploview does. It also colors the dots of GWAS tracks by their r² with a lead variant, as LocusZoom does.

- Right-click a variant track with two samples or more, for example a VCF file of the 1000 Genomes Project. Then click **LD**. A lane under the sites shows a cell for each pair of variants in view. A cell is under the middle between its two variants, and lower for variants farther apart. The color goes from light gray for an r² of 0 to vermillion for 1. Put the pointer on a cell to see the two variants and their r².
- genie gets the r² from the genotypes, without phase. The r² is the squared correlation of the counts of the alternate allele (0, 1 or 2) over the samples. A sample without a call at one of the two variants does not count for the pair. A variant with the same count in all samples has no r².
- The lane shows when the view has 200 variants or less. genie finds the r² of the loaded variants when they are 1,000 or less. Zoom in when the lane asks for it.
- LD differs between populations. To use a group of the samples, open a sample table and group the samples by a field. An example is the `super_pop` field of the 1000 Genomes Project (see [Sample groups](#sample-groups)). Then right-click the track and click a group under **LD**, for example **EUR**. **All samples** goes back. The palette has **Show the LD of** each group.
- While a variant track shows its LD, the dots of the GWAS tracks take the LocusZoom colors of their r² with the lead variant. The colors are red from 0.8, orange from 0.6, green from 0.4 and light blue from 0.2. Dark blue is under 0.2. A dot is gray when its variant is not in the variant track. genie finds the variant of a dot by its position. The lead is the top dot in view, as a purple diamond. To pick another lead, click a dot to keep its card open, then click **Lead**.
- The LD lane does not use the filter of the track. Sessions and undo keep the LD, its group and the lead.

## Sashimi plots

A Sashimi plot shows the coverage of an RNA-seq read track and the splice junctions between its exons. Each junction shows its number of reads.

- Right-click a read track and click **Sashimi plot**. The track then shows the coverage as an area in the color of the track. Each splice junction is an arc with its number of reads. The first junction is above the coverage, the next one is below it, and so on, so that near arcs do not hide each other. A thicker arc has more reads.
- **Arcs ≥** in the track menu hides the junctions with fewer reads, for example 5 or 10.
- To compare samples, show each read track as a Sashimi plot and give each track a different color. Then turn on **Shared scale** in the menu of each track. The tracks then use the same range of coverage.
- Put the pointer on an arc to see the position, reads, strand and intron length of its junction.
- To save the plots as an image, push Ctrl+E (Cmd+E on macOS), click Export… and save a PNG or an SVG file. Put a feature track with the transcripts under the read tracks to show them in the image.
- Click **Sashimi plot** again to see the reads. Sessions keep the Sashimi plot, the **Arcs ≥** setting and the shared scale of each track.

## Exon view

The introns of a gene can be 100 times as long as its exons. The exon view makes them short, so the exons, the junctions and the coverage of RNA-seq reads fill the width.

- Go to a gene. Right-click its track and click **Exon view**. The palette also has **Show the exon view of the gene in view**. The view shows in place of the tracks. When more than one gene is in view, it has the gene nearest to the middle.
- The transcripts of the gene are at the top, each with its ID. An exon of any transcript keeps its width. All introns together take at most a fourth of the width of the exons, or a little more for a gene with many short exons.
- Each read track has a Sashimi plot under the transcripts, with its coverage and its junctions. An arc shows for the number of reads that the menu of the track sets. In an intron, the coverage is the mean depth of the bases, so a retained intron shows.
- Click an exon or an intron to show it in the tracks. Click × to go back to the tracks.
- **Export…** saves the view as a PNG or SVG image.

## Isoforms

The isoforms of a read track with long RNA reads are the groups of reads with the same splice junctions. Examples of long RNA reads are PacBio Iso-Seq and Oxford Nanopore cDNA reads.

- Right-click a read track and click **Isoforms**. The palette also has **Isoforms**. The track then shows the coverage, and under it a row for each isoform in view. A row shows the exons, the name and the number of reads in view of the isoform. The isoform with the most reads is at the top.
- Two reads are in the same isoform when they have the same number of splice junctions. Each junction must start and stop in 5 bases or less of the same junction of the other read. The exons of an isoform go from the first base of its reads to the last.
- A long read does not always start at the first exon, so it can be a part of a longer isoform. Its junctions are then the same as a run of junctions of that isoform. Such a read counts for the isoform if its ends stay in the exons at the two ends of the run. If it fits more than one isoform, the isoform with the most reads gets it.
- When a feature track with transcripts is in view, genie first moves the ends of the junctions of the reads. An end that is 20 bases or less from the end of an intron of a transcript moves to that end. Aligners can put the splice sites of noisy reads some bases off.
- If a transcript has the same introns as an isoform, in 5 bases or less, the isoform has the name of the transcript. The track can show gene names in place of transcript IDs, as GENCODE V48 does. Then the name also has the ID, for example "HNRNPA1 ENST00000546500.5 · 1,334 reads". A transcript with an ID gives the name before a transcript without one. If no transcript has the same introns, the name comes from the transcript that has the most of the junctions of the isoform. The name is the gene of that transcript with "novel 1", "novel 2" and so on, for example "HNRNPA1 novel 1". When no transcript has one of its junctions, the name is "novel 1", "novel 2" and so on. A read can start late or stop early and show only a part of a transcript. Such an isoform has "part" in its name in place of "novel", for example "HNRNPA1 part 1". An isoform whose reads give no strand (XS or ts tags) gets the strand of the transcript that gives its name.
- An isoform gets a row when it has 2 reads or more in view and 1 % or more of the spliced reads in view. The line under the rows counts the other isoforms and their reads, and the reads without a splice junction.
- Put the pointer on a row to see the card of the isoform, with its name, place, length and number of exons.
- Click **Isoforms** again to see the reads. The Sashimi plot and the isoforms do not show at the same time. Sessions keep the isoforms of each track.

## Read quality

A panel under the tracks shows the quality of the reads in view. Use it to look at a library, or to see why a region has strange calls.

- Right-click a read track and click **Read quality**. The palette also has **Show the read quality**. The panel counts the reads that overlap the view, and it counts again when the view moves.
- Four histograms show the insert sizes of the read pairs, the lengths of the reads, their mapping qualities (MAPQ) and the qualities of their bases. The median is over each histogram. The last bar also has the largest values, at most one in 100.
- The bar of the panel gives the number of reads. It also gives the share of the reads on the forward strand, of the duplicates and of the reads with MAPQ 0. Put the pointer on a bar of a histogram to see its values and its count.
- The numbers come from the reads that the track shows. When down-sampling leaves reads out, the bar says so. To count all reads, right-click the track and turn off **Down-sample**.

## Exon depth

A table under the tracks finds the exons that have a low depth. Use it to check a gene panel or the targets of a capture.

- Open a BED file with the targets, or a gene track, and the read files. Right-click the BED or gene track and click **Exon depth**. The palette also has **Show the depth of the exons**.
- Type the names of genes or transcripts in the field **Genes**, with spaces between them, and push Enter. Without names, the table has the exons of all features that pass the filter of the track, up to 5,000. A gene track from a server needs names.
- For a transcript with a coding part, the table has the coding parts of its exons. A feature without exons is one row.
- Click **10×**, **20×**, **30×** or **100×** to pick the lowest good depth. The table shows the exons that have a base under it. The exon with the most of these bases is first. **Show all** also shows the other exons.
- Each read track has a column with its mean depth and the share of the bases under the picked depth. The depth is the one of the coverage of the track, so the filter of the track and its choices about duplicates count.
- Click a row to go to its exon. Click the name of a column to sort the rows by it.
- **Export…** saves the rows of the table as a TSV file. The positions count from 1.

## Isoform table

- Right-click a read track and click **Isoform table**, or use **Show the isoform table** in the palette. A table under the tracks shows the isoforms of the rows of the **Isoforms** lane in view. It shows them also when the track shows its reads. The columns are the name, the kind, the place, the reads in view and their share of the spliced reads in view. The last columns are the exons and the length of the exons. **Show all** adds the isoforms with fewer reads, in gray.
- Click a row to go to the isoform. Click the name of a column to sort the rows by it. Click it again to sort them the other way. Click it a third time to show the isoform with the most reads first again.
- The kind compares the junctions of the isoform with the introns of the transcripts of the open feature tracks. The kinds follow the structural classes of SQANTI. **known** has the same introns as a transcript. **part of a known** has the same introns as a run of introns next to each other of a transcript. In a **new combination**, each start and each end of the junctions is a start or an end of a known intron. A **new junction** has a start or an end that no transcript has. Without a transcript in view, the kind is empty.
- The reads can be in groups, for example with **Group by phase**. Then a column for each group gives the reads of the isoform in the group. It also gives their share of the spliced reads of the group in view. The 6 largest groups get a column, and the other groups share the column "Other". The reads can have exactly two groups, as haplotype 1 and haplotype 2, besides the reads without a group. Then the p column gives a two-sided Fisher's exact test for the isoform. The test compares the reads of the isoform with the other spliced reads of the two groups. A small p shows an isoform that one group uses more than the other, for example an isoform of one allele.
- **Export…** saves the rows in the order of the table. The end of the file name gives the format. .bed gives BED12, with the ID as the name, the reads up to 1,000 as the score, and the exons as the blocks. The ID is the transcript ID, or for example HNRNPA1_novel_1. .gtf gives GTF, with a transcript line and exon lines for each isoform, and the attributes `gene_id`, `transcript_id`, `reads` and `kind`. .tsv gives all the columns with a tab between them, the place in four columns and the shares from 0 to 1. A file with another end gets .bed.
- The variant table, the DMR table, the isoform table and the splicing table show one at a time. The table closes when its track closes.

## Splicing differences

A splicing difference compares how two sets of reads use each splice junction. The sets can be the reads of haplotype 1 and haplotype 2, of two cell types, or of two samples.

- To compare two groups of reads, group the reads of a track, for example with **Group by phase**. Then right-click the track and click **Splicing difference**. genie compares the first two groups with a haplotype or a value of the tag, for example haplotype 1 and haplotype 2. To compare two read tracks, right-click the first track and click the other track under **Compare splicing with**. An example is normal.bam in the menu of tumor.bam. The palette also has **Splicing difference** and **Compare the splicing with** each other read track. Click the item again to stop.
- The percent spliced in (PSI) of a junction is its reads divided by the reads of all junctions that share its start or its end. LeafCutter and MAJIQ group junctions in the same way. For a skipped exon, the junction that skips the exon shares its start with the junction before the exon. It shares its end with the junction after the exon. The difference is the PSI of the first group minus the PSI of the second group, in percentage points. p comes from Fisher's exact test. The test compares the reads of the junction with the reads of the other junctions at its start and its end. genie counts all the reads, also the reads that down-sampling hides. A read counts one time, also when it has two of these junctions, as a long read with the exon does. The two mates of a pair also count as one read.
- Each arc shows its difference over it, for example "+25" or "−40", in place of its reads. A junction with p < 0.05 and a difference of 10 points or more has a color. It is vermillion when the first group uses it more, and blue when the second group uses it more. A larger difference has a stronger color. The other arcs are gray. The Sashimi plot shows the same colors.
- Put the pointer on an arc to see the reads of the junction and the reads at its sites in each group. The card also shows the PSI of each group, the difference and p.
- To list the junctions in view, right-click the track and click **Splicing table**. The palette also has **Show the splicing table**. Each row shows the intron, then for each group the reads of the junction out of the reads at its sites, and the PSI. The last columns are p and the difference. The rows of the junctions that do not differ are gray. **Only differences** shows only the junctions with p < 0.05 and 10 points or more. Click the name of a column to sort the rows by it. Click it again to sort them the other way. Click it a third time to show the order of the places again. Click a row to go to its junction.
- **Export…** saves the rows in the order of the table. The end of the file name gives the format. .tsv gives all the columns, with the place in four columns. .bed gives BED, with the intron, the difference as the name, and the reads of the two groups up to 1,000 as the score. A file with another end gets .bed.
- genie does not correct p for the number of junctions. Sessions and undo keep the splicing difference and the other read track. When the other track closes, the comparison stops.

## Allele expression

A person has two alleles of most genes. The reads of RNA over the heterozygous SNVs of the person show how many reads come from each allele. Imprinting and variants that change the expression of one allele put the two out of balance.

- Open the RNA reads, a VCF file with the genotypes of the same person, and a gene track such as GENCODE. Right-click the read track and click **Allele expression**. The palette also has **Show the expression of the alleles**.
- A table under the tracks has a row for each gene with 10 reads or more over a heterozygous SNV in an exon. **Reads** has the reads of the two alleles, for example "24 : 4". The gene with the smallest p comes first.
- With phased genotypes, as `0|1`, genie counts the reads of the two haplotypes over all SNVs of a phase set. Each read or read pair counts one time. Without phased genotypes, the counts are of the SNV with the most reads. The column **Reads of** names it.
- p comes from the binomial test of the reads against an equal share. **Corrected p** is p after a correction for the number of genes, which keeps the false discovery rate under it. **Out of balance** shows the genes with a corrected p under 0.05 where the larger allele has 65 % of the reads or more.
- **SNVs** shows each SNV with the reads of the reference allele and of the other allele.
- The bar has the share of the reference allele in all these reads. It is near 50 % when the aligner treats the two alleles the same. A larger share is a bias of the aligner to the reference, for example 54 %. Small differences of the genes can then come from the aligner.
- A VCF file can have more than one sample. genie takes the one with the name of the sample of the reads (SM in the @RG lines), else the first one. Click a name in the bar to take another sample.
- Type the names of genes in the field **Genes** and push Enter to read only those. When one of the files is on a server, the table needs names.
- Bases with a quality under 20 do not count. The filters of the three tracks count, and down-sampling does not. A wrong genotype can look like a gene with one allele, so look at the other SNVs of the gene.
- Click a row to go to its gene or SNV. Click the name of a column to sort the rows by it. **Export…** saves the rows as a TSV file.

## Phase reads

The reads of a sample can have an HP tag with their haplotype, for example from `whatshap haplotag`. genie can give a haplotype to the reads without an HP tag from the phased SNVs of an open VCF file.

- Open the read file and a VCF or BCF file with phased genotypes, for example `0|1` from whatshap phase, HiPhase or LongPhase. Right-click the read track. **Phase by** lists the variant tracks with samples. Click one. genie uses the sample that has the name of a sample of the reads, from SM in the @RG lines of the header. Else it uses the first sample. Up to 8 samples show under the variant track. Click a sample to use it.
- At each phased heterozygous SNV of the sample, a base of the read can vote. A base with a quality of 20 or more votes for the haplotype with that base. The votes of each phase set (PS) count apart, and the phase set with the most votes decides. A read gets the haplotype with the most votes when it has at least twice the votes of the other one. Other reads stay without a haplotype. One vote is enough, so also short reads get a haplotype. In Illumina, PacBio HiFi and new Nanopore reads of HG002, about 1 vote of 1,000 is wrong. In old Nanopore reads, it is about 1 of 80. The two mates of a pair share their votes, so they get the same haplotype, also when one of them covers no SNV.
- Reads with an HP tag keep their haplotype. The card of a read with a haplotype from the VCF shows "HP 1 from the VCF" or "HP 2 from the VCF".
- When some reads have an HP tag, the haplotypes from the VCF take the names of the tags. In each phase set, the reads with an HP tag and a haplotype from the VCF vote. When most of them disagree, genie swaps haplotype 1 and 2 of the VCF in that set. For example, the tags can come from another phasing. So the reads of one haplotype are in one group.
- Then **Group by phase** shows the reads of haplotype 1, of haplotype 2 and the reads without a haplotype. **Methylation difference** and the **DMR table** compare the two haplotypes.
- genie reads the phased SNVs of the reads in view and of 100 kb on each side. The records of that region must be 32 MB or less (8 MB for a file on the web). Else the reads get no haplotype from the VCF. genie reads all of a file without an index one time for each sample.
- Click the variant track again to stop. The palette has **Phase the reads by** each variant track and **Stop phasing the reads**. Sessions, images and undo keep the variant track and the sample. When the variant track closes, the reads lose the haplotypes from it.

## Epialleles

An epiallele is a group of reads with the same pattern of methylation at the CpGs that they cover. Examples are the methylated and the unmethylated copies of an imprinted region in long reads with 5mC calls.

- Right-click a read track with methylation calls (MM and ML tags) and click **Group by epiallele**. The palette also has **Group by epiallele**. genie puts the reads in rows by epiallele, the most methylated epiallele first, as "Epiallele 1 · 85 % methylated · 40 reads". Reads with fewer than 3 calls at CpGs are in "No epiallele". The name describes the CpGs and the reads in the view, so its numbers change when you move the view.
- **Epialleles** in the track menu sets the number of epialleles that genie finds, which is 2, 3 or 4. The palette has **Show 2 epialleles**, **Show 3 epialleles** and **Show 4 epialleles**.
- genie uses the calls of the modification with the most calls, and 5mC when two have the same number. A call of 50 % or more (ML 128 or more) is methylated. A call of the reverse strand on the G of a CpG counts for its C, and calls off CpGs do not count. genie finds the epialleles by k-modes. The distance of a read to an epiallele is the share of its calls that differ from the pattern. Only the CpGs that the read and the pattern share count. The pattern of an epiallele has the call of most of its reads at each CpG. The first patterns are reads. The first pattern is the read with the most calls. Each next pattern is the read that differs most from the patterns that it shares 3 CpGs or more with. So the same reads give the same epialleles each time.
- The reads can have HP tags, or haplotypes from **Phase by**. Then the name of each epiallele gives its reads of each haplotype, as "HP1 38, HP2 2". With 2 epialleles, p comes from Fisher's exact test of the epialleles against the two haplotypes. A small p shows an epiallele of one allele. With a cell table, the name gives the 3 cell types with the most reads of the epiallele.
- The methylation lanes show each epiallele, and **Methylation difference** and the **DMR table** compare epiallele 1 with epiallele 2. Put the pointer on a read to see its epiallele in its card.
- genie finds the epialleles from all calls of the reads that it loads, also from calls outside the view. So a read keeps its epiallele when you move the view a little. Down-sampling can hide some reads. Sessions keep the grouping and the number of epialleles.

## Consensus

The consensus of some reads is the sequence that most of them have. With the reads in groups by haplotype, it is the sequence of each haplotype.

- Right-click a read track and click **Consensus**. The palette also has **Consensus**. The track then shows the consensus in a lane under the coverage. The lane is gray where the consensus has the bases of the reference. Another base shows with its color and its letter, and deletions and insertions show as in a read.
- Reads in groups have a lane for each group with 3 reads or more, as with **Group by phase**. The groups can also be epialleles, alleles of a repeat, strands, cell types or the values of a tag. Reads without a haplotype or a value have no lane. When no group has 3 reads, one lane shows the consensus of all reads.
- A base or a deletion needs 3 reads, and more than half of the reads at its place. A place without them is N. A base that less than three quarters of the reads have is pale.
- An insertion needs 3 reads, and more than half of the reads over its place. An aligner can put a long insertion at another place of a repeat in each read. So genie counts insertions of 10 bases or more as one when each is 50 bases or less from the next. The consensus has the bases that most of the insertions have.
- Put the pointer on a lane to see what the reads of the group have at a place, as "A > T · 13 of 14 reads".
- **Save the consensus…** in the track menu saves the part in view. A file with the extension `.fa` gets the bases of each lane. A file with the extension `.tsv` gets a row for each change of the reference, with the alleles as in a VCF file.
- The two reads of a pair count as one where they overlap.
- genie uses the reads that the track loads. So the filter of the track, **MAPQ ≥** and **Down-sample** can change the consensus. The qualities of the bases do not count.
- Sessions, images and undo keep the lanes.

## Repeat expansions

A tandem repeat can be longer or shorter in a sample than in the reference, for example the CAG repeat of HTT in Huntington disease. Long reads that span a repeat give its length on each allele.

- Open a catalog of repeats. An example is a repeat definition BED file of TRGT or STRchive, with the motif in its fourth column as `MOTIFS=CAG`. A BED file with the motif as the name, as `CAG` or `(CAG)n`, also works. So does the Simple Repeats track of UCSC, with the motif in its `sequence` field. Or add the **Tandem repeats** track of the reference (see [Reference tracks](#reference-tracks)).
- Put the pointer on a repeat. Its card gives its copies in the reference. For each read track in view, it also gives the alleles of the reads that span the repeat, as "42 CAG (40-44) · 18 reads ▂█▃". An allele shows its middle copies, the fewest and the most copies, the reads, and a bar for the reads of each number of copies. With more than one read track, the name of each allele starts with the name of its track.
- A read spans a repeat when it covers 20 bases or more on each side of it. genie takes the bases of the read between the two flanks from the alignment. It aligns them to copies of the motif and counts the copies, as TRGT gives repeat lengths. A copy can differ from the motif in 3 of 10 bases, and a copy of 3 bases or more in one base. For a motif of 1 or 2 bases, a copy must not differ. So an insertion that the aligner puts somewhere else in the repeat counts all the same.
- Spanning reads can have haplotypes, as from `whatshap haplotag` or **Phase by**. When 2 or more have HP1 and 2 or more have HP2, the alleles are the two haplotypes, HP1 and HP2. A spanning read without a haplotype joins the haplotype with the nearest middle copies. Else genie splits the sorted copies of the reads at the place that leaves the least sum of squares, with 2 reads and a tenth of the reads or more on each side. The two sides are two alleles, or one allele when they are too much alike. The shorter allele is Allele 1.
- Two sides are two alleles when the reads of each side are close together and the smaller side has enough reads. On average, a read is away from the middle copies of its side by at most a quarter of the distance between the two middles. The smaller side needs 4 reads and 30% of all the reads for a distance of one copy, as between 12 and 13. Each copy more takes off 5%. When the distance is at least 5 copies and a fifth of the longer allele, 2 reads and a tenth of the reads are enough. When the longer allele has more than 25 copies, 4% of them count as one copy in this rule. In Nanopore reads, the length of a run of one base, such as `A`, is often wrong by one or more, so do not rely on its alleles there.
- Click the repeat to keep its card open, and click **Show copies**. A panel under the tracks shows each read that spans the repeat as a row of boxes, one box for each copy. The reference is the first row. The reads come by allele and then by their number of copies, which is at the end of each row. An allele with 3 reads or more starts with the consensus of its reads. It has the middle number of copies, and at each place the bases that most reads have there. Click **Show copies** again to close the panel.
- The copies of a repeat can have more than one form, as CAG and CAA in HTT. Each form has a color and a letter, up to 16 forms, and the head of the panel shows the bases of each form. Each copy of the reference is a form. So is a copy that at least 2 reads, and half of the reads of an allele, have at one place. Another copy is most often an error of a read. It has the pale color of the form that is nearest to it. Bases that are no copy of the motif are gray.
- Put the pointer on a box to see the name of the read, the copy, and the read in a short form, as `[CAG]19 [CAA]1 [CAG]1`. **Export…** saves the panel as a PNG or SVG image. With the extension `.tsv`, it saves a table with the copies, the short form and the bases of each read. With the extension `.fa`, it saves the bases of the reference and the consensus of each allele.
- To put the alleles in the tracks, click **Group reads** on the card of the repeat. genie puts the reads of each read track in rows by allele, as "Allele 1 · 42 CAG · 18 reads (40-44)". The reads that do not span the repeat go in "Not spanning". The methylation lanes show each allele, so **Methylation difference** compares the two alleles, for example the methylation of an expanded FMR1 allele. Click **Group reads** again, or **Group by repeat** in the track menu, to stop. Sessions and undo keep the grouping.

## Signal around features

A signal, as the coverage of a histone mark, is often high at the start of genes or in the middle of peaks. genie shows the signal around a set of features as a profile and a heatmap, as `computeMatrix` and `plotHeatmap` of `deepTools` do.

- Right-click a feature track, as genes or peaks in a BED, GFF3, GTF or bigBed file, and click **Signal around features**. The palette also has **Show the signal around the features**. A panel under the tracks puts the signal tracks side by side. A signal track can be a bigWig, bedGraph or bedMethyl file. Hide a signal track to leave it out.
- genie reads the features of the track that pass its filter, on all contigs. Features with the same window count once. So with **Start**, transcripts that start at the same base give one row. Above 20,000 features, genie uses 20,000 of them, spread over the whole track, and the bar gives the two numbers.
- **Start** lines up the features on their first base, on their strand. A feature on the minus strand starts at its end, and genie turns its row around, so that upstream is on the left. **Center** lines up the middle of each feature, as for peaks. **Body** scales each feature to one length, with 2 kb on each side.
- A row has bins of 40 bases, from 2 kb before the anchor to 2 kb after it. A bin has the mean of the signal in it. A bin past the end of a contig, or without signal, has no value and no color.
- The line over a heatmap gives the mean of each bin over all rows. The rows go from the highest mean of the first signal to the lowest. The other signals keep this order, so a row is one feature in all heatmaps.
- Each heatmap has its own colors, from gray at zero to vermillion. The value that is higher than 98 % of the values gets the full color. When 2 % of the values or more are under zero, as for a log2 ratio, the values under zero are blue.
- Put the pointer on a heatmap to see the feature of a row and the value of a bin. Click a row to go to its feature, with 2 kb on each side. **Export…** saves the panel as a PNG or SVG image. With the extension `.tsv`, it saves a table with the place of each feature and the value of each bin of each signal.
- genie reads the signal around each feature, so a file on the web takes longer. A motif track, and a track that a liftover moves, have no **Signal around features**.

## Single-cell

The reads of single-cell RNA-seq and ATAC-seq have the barcode of their cell. The barcode is in the CB tag of 10x Genomics, or in the XC tag of Drop-seq. A table of the cells gives each barcode a cell type.

- Write the table of the cells in R or Python: `write.csv(seurat@meta.data, "cells.csv")` for Seurat, or `adata.obs.to_csv("cells.csv")` for Scanpy. The barcodes come from the first column whose values are mostly barcodes. The file can be CSV or TSV, also compressed with gzip, and up to 256 MB.
- Right-click a read track or a fragment track, click **Cell types…** and pick the table. The column for the cell types is the column whose name says cell type best. Examples are `cell_type`, `predicted.celltype.l2`, `seurat_annotations` and `seurat_clusters`. **Cell types by** in the track menu lists the columns with 2 to 100 values. Click one to use it.
- The barcode of a read finds its cell in the table by the same text. Else it finds its cell by its core, the longest run of A, C, G and T. So a barcode with a sample prefix, as `pbmc1_AAACCCAAGAAACACT-1` from a Seurat merge, finds the reads with `AAACCCAAGAAACACT-1`. A barcode with another suffix, as `AAACCCAAGAAACACT-1-0` from Scanpy, also finds them. When cells of other types have the same core, the reads have no cell type.
- **Group by cell type** puts the reads in rows by the cell type of their barcode. Reads without a barcode, or with the barcode of no cell of the table, are in "No cell type".
- **Coverage by cell type** shows the coverage of the reads, and under it a lane for each cell type. A lane shows the coverage of the reads of its cells, divided by its number of cells in the table. All lanes use one scale, as the CoveragePlot of Signac does. The 12 cell types with the most cells have a lane each, and the other types share the lane "Other". All reads count, also the reads that down-sampling hides. Put the pointer on a lane to see its coverage and its coverage per cell.
- When the table has the cells of more than one sample, the lanes divide by the cells of all samples. For the coverage per cell of one sample, use the table of that sample.
- genie opens the fragment files of single-cell ATAC-seq, as the `fragments.tsv.gz` of Cell Ranger ATAC, with their tabix index. It also reads a small file without an index, up to 256 MB. A fragment track shows one lane with the coverage of all fragments, or with a cell table a lane for each cell type, as above. It shows views of 2 Mb or less, or 500 kb for a file on the web.
- The palette has **Cell types…**, **Cell types by** each column, **Group by cell type**, **Coverage by cell type** and **Remove the cell table**. Sessions and images keep the cell table, its column, the groups and the lanes of each track.

## Reference tracks

genie can make tracks from the bases of the open reference, without a file. The tracks show the GC content, the CpG islands, the repeats, the tandem repeats and the sites of restriction enzymes. They help most with a genome that has no tracks of its own, for example a new assembly in a FASTA file.

- Right-click the sequence and click a track under **Add a track**. The genie menu has the same tracks under **Reference tracks**. The palette has **Add a GC % track**, **Add a CpG islands track**, **Add a repeats track**, **Add a tandem repeats track** and **Add restriction sites…**.
- The tracks show when the view is 10 Mb or less. They work as other tracks: you can move, rename, hide and filter them, and sessions, images and undo keep them.
- **GC %** is a signal track. Each bar shows the share of G and C bases in windows of 100 bases. Click 5, 20, 500 or 1,000 under **Window (bp)** in the track menu to use other windows. When you zoom out, a bar shows the mean of its windows, and a light color goes up to the highest window. A window with more N bases than known bases has no value.
- **CpG islands** finds islands as the CpG Islands track of UCSC finds them. Each CG scores +17 and each other pair of bases scores -1, and the segments with the highest scores are the candidates. An island is a candidate of more than 200 bases with 50 % GC or more. It must also have a ratio of more than 0.6 of observed to expected CpG. All bases count, also the soft-masked bases, as for the unmasked CpG islands of UCSC. The name of an island is "CpG:" and its number of CpGs. Its card shows the CpGs, the C and G bases, the percent of CpG and of GC, and the observed/expected ratio.
- **Repeats** shows the soft-masked bases of the reference, which are the runs of lower-case bases. Most genomes from UCSC and the `dna_sm` files of Ensembl mark their repeats in this way. Examples are the repeats that RepeatMasker and Tandem Repeats Finder find. A reference with only upper-case bases has no repeats. The track is squished at first. A repeat can go on past the 20 kb that genie reads on each side of the view. Then its card has a note.
- **Tandem repeats** shows the perfect tandem repeats of the reference. A tandem repeat is a run of 4 copies or more of a motif of 1 to 6 bases, with 12 bases or more, as `(CAG)21`. Each repeat has the shortest motif that repeats, as the run starts, so `ATAT` is `AT`. The card of a repeat gives its motif, copies and length. It also gives the alleles of the reads that span it, as in [Repeat expansions](#repeat-expansions).
- **Restriction sites…** opens a list of 60 common enzymes. Click enzymes to pick them, or type a site with ^ at the cut, for example `G^AATTC`, and click **Add**. A site can have IUPAC codes, such as N. Then click **Add the track**. When the track has more than one enzyme, each enzyme has its own color. Click **Enzymes…** in the track menu to change the enzymes.
- The card of a site shows the site and the base after which the enzyme cuts. It also shows the lengths of the fragments to the nearest cuts before and after it. A fragment can go past the 20 kb that genie reads on each side of the view. Then the card shows its least length, for example "more than 21000". Filters work on these fields, for example to keep the cuts with a fragment of 500 bases or more after them.

## Motif sites

A motif file has the weight matrices of DNA motifs, for example the binding sites of transcription factors from JASPAR, MEME or HOMER. The sites of the motifs in the reference, on the two strands, show as a track. genie finds them as FIMO of the MEME suite does.

- Open the motif file as a track. A dialog lists its motifs, each with its name, ID, length and consensus. Type a name or an ID, for example CTCF or MA0139, to find a motif. Click motifs to pick them, then click **Add the track**.
- The track shows the sites of the picked motifs when the view is 1 Mb or less. If you pick no motif, the track shows the sites of all motifs of the file when the view is 5 kb or less. Each motif takes more time. When the track has more than one motif, each motif has its own color.
- A site is a window of the reference whose score has a p-value under 0.0001. The exact p-value of each score comes from the weight matrix and the chances of the bases in the background. The background comes from a MEME file, or is 25 % for each base. As FIMO does, genie adds a pseudocount of 0.1 to the matrix. A window with a base that is not A, C, G or T is not a site.
- Click **1e-3**, **1e-4** or **1e-5** next to **p <** in the track menu to show more or fewer sites. Click **Motifs…** to change the motifs.
- The card of a site shows the motif ID, the score in bits and the p-value. It also shows the bases of the site on the strand of the motif. Filters work on these fields, for example to keep the sites with p at most 0.00001.
- Sessions keep the picked motifs and the threshold of each motif track.

## Protein domains

A domain file gives the domains of proteins in amino acids. An example is the output of InterProScan or of `pfam_scan.pl` for the proteins of GENCODE or RefSeq. The domains show on the coding exons of the transcripts in view.

- Open the domain file as a track. The file can be the TSV output of InterProScan (`.tsv`) or the output of `pfam_scan.pl` (`.pfam`, `.out` or `.txt`). It can be plain or gzip, up to 512 MB. Also open a gene track with the transcripts of the proteins, for example the GTF file of GENCODE.
- A transcript gets the domains of its protein when its protein ID or its transcript ID is the ID of the protein in the file. genie compares the IDs with their versions first, and then without them, in upper or lower case. For example, the domains of `ENSP00000269305.4` go on the transcript with `protein_id "ENSP00000269305.8"`, and the domains of `sp|P04637|P53_HUMAN` go on a transcript with `P04637` in its fields. genie takes the protein ID of a transcript also from its CDS lines, as in the GTF and GFF3 files of Ensembl and RefSeq.
- InterProScan gives the length of each protein. A domain goes on a transcript only when the coding part of the transcript has that number of codons. One more codon for the stop codon is also correct. So the domains of another isoform or of another version of the protein do not go on the wrong bases.
- Each domain shows as a feature on the coding bases of its amino acids, with a thin line over the introns, as "Pkinase (PF00069)". When the domains come from more than one database, each database has its own color. When two transcripts have the same coding exons, a domain shows one time.
- The card of a domain gives the protein, amino acids, database, accession, description, InterPro entry and transcripts. Filters work on these fields, for example to keep the domains of Pfam.
- The track shows domains when the view is 10 Mb or less, on the transcripts that the gene tracks show. When no gene track is open, or when no transcript in view has a protein of the file, the track shows a message.
- When a variant changes a codon in a domain, the card of the variant names the domain after the change. An example is "TP53 p.Arg248Trp · c.742C>T · in P53 (PF00870, aa 95-289)". A domain of Pfam, SMART, CDD or PROSITE comes first, and else the shortest domain. The UniProt domain track of UCSC (`unipDomain.bb`) names its domains in the same way.
- Sessions, images and undo keep domain tracks.

## Protein view

The protein view shows the protein of a gene under the tracks. The variants of the open variant tracks stand on it as pins, and the domains are under it.

- Go to a gene. Right-click its track and click **Protein view**. The palette also has **Show the protein of the gene in view**. The features of the track must be transcripts with a coding part, as in GENCODE or RefSeq. When more than one gene is in view, genie takes the one nearest to the middle.
- Each pin is a variant that changes the protein or a splice site. Its color shows the effect. A truncating variant makes a stop codon or shifts the frame. The other effects are a changed start or stop codon, a splice site, an in-frame change, missense and synonymous. The names on the pins have one letter for each amino acid, for example `R248W`. Deletions of whole exons have no pin.
- The bar counts the variants of each effect. Click an effect to hide its variants, and click it again to show them. The filter of a variant track works here too.
- The marks across the protein are the splices of the exons. The tracks show the amino acids in the gray area.
- The domains come from the open [domain files](#protein-domains) and from the UniProt domain track of UCSC (`unipDomain.bb`).
- Put the pointer on a pin to see its change, c. name, ID and track. Click a pin to go to the variant in the tracks, or a domain to go to its exons.
- When the gene has more than one coding transcript, the arrows go through them. The first one is the transcript of MANE or of Ensembl, when the file names it. Else it is the one with the longest protein.
- genie reads the variants of the coding exons from the files, also outside the view, and shows up to 5,000 of them. **Export…** saves the protein as a PNG or SVG image.

### Protein structure

- Click **Structure…** in the bar of the protein view and pick a PDB or an mmCIF file (`.pdb`, `.ent`, `.cif`, also with `.gz`). You can also drop the file on the window while the protein view is open. AlphaFold DB and the Protein Data Bank have such files.
- The structure stands at the right of the protein. Bands show the helices and the strands, and each strand has an arrow to its end. genie finds them from the places of the alpha carbons, so they can differ a little from the ones of the file. A strand lies next to another one, which can be in another chain of the file.
- The variants are dots at their amino acids, with the same colors as their pins. The dot of a pin under the pointer has a ring. The amino acids of a domain under the pointer keep their color, and the others go pale.
- Drag to turn the structure, and use the wheel to make it larger. Click a dot or an amino acid to see it in the tracks.
- A structure that a program predicted has the colors of its confidence, as in AlphaFold DB. Dark blue is more than 90, light blue is 70 to 90, yellow is 50 to 70, and orange is less than 50. A measured structure is gray.
- genie shows the chain with the most amino acids of the transcript. It aligns the amino acids and does not use the numbers of the file, because they can follow another protein. An example is thrombin, whose numbers follow chymotrypsin and can have a letter, as in 60A. Put the pointer on an amino acid to see its place in the protein. When the file has another number for it, the bar shows that number too.
- At least 10 amino acids and 70 % of them must be the same. A chain can also have a tag or a part of another protein. Then 20 amino acids and 95 % of them are enough, and genie leaves out the rest of the chain.
- A modified amino acid counts as the one that it was before. For example, a serine with a phosphate is a serine.
- **Export…** puts the structure under the protein.

## Other species

A multiple alignment gives the bases of other species at each place of the reference. Examples are the alignments of 100 vertebrates and of 470 mammals at UCSC. A species track shows a row for each species under the reference. The rows show whether a base, a codon or a binding site is the same in the other species.

- Open the alignment as a track. A bigMaf file can be on this computer, on the web or in a track hub. genie reads all of a MAF file, up to 50 MB. To use a larger MAF file, make a bigMaf file of it with `mafToBigMaf` and `bedToBigBed` of UCSC.
- The first sequence of each block of the alignment must be the reference in view. Its contig is the part of the name after the first dot, for example `chr7` in `hg38.chr7`.
- In a view of single bases, a dot is a base that is the same as the base of the reference. A different base shows its letter in its color. A line is a gap, where the species has no base. A double line shows bases of the species that do not align with the reference. An empty place has no alignment. A purple mark is an insertion, as in reads. The species has bases there that the reference does not have.
- In wider views, the gray of a row shows how like the reference the species is. A part is dark when its bases align and are the same. It is light when few of them align or are the same. A line is a part with gaps only.
- At first, genie shows up to 15 well-known species of the file. They are seven primates from chimp to mouse lemur, then mouse, dog, cow, elephant, opossum, chicken, frog and zebrafish. A file with 15 species or fewer shows all of them. A file with fewer than 3 of the well-known species shows its first 20 species.
- To choose the species, right-click the track and click **Species…**. The palette has **Choose the species…** too. Click the species in the list, or find them by their name. Then click **Show**. **Well-known** goes back to the species that genie shows at first. The list has the species of the parts of the file that genie read.
- A species has its common name when genie knows its UCSC assembly or its scientific name, for example Chimp for `panTro6` or `Pan_troglodytes`. Other species have the name of the file.
- Put the pointer on a row to see its card. The card shows the base of the species, with its place and its strand in the assembly of the species. It also shows the part of the view that aligns, and the part of the aligned bases that is the same. In a wide view, the card counts the bases under the pointer.
- The rows of a bigMaf file show when the view is 200 kb or less. For a file on the web, the limit is 30 kb. The rows of a MAF file show at all zoom levels.
- Sessions, images and undo keep the species that you choose.

## Dot plot

A dot plot compares two assemblies with the alignments of a [PAF file](#paf-alignments), for example from `minimap2 -cx asm5 genome.fa other.fa`. The target sequences, which are the sequences of the reference in view, go across. The query sequences go down.

- Right-click a PAF track and click **Dot plot**. The palette also has **Show the dot plot**. The plot shows in place of the tracks. genie reads all lines of the file, so a large file can take some time.
- Each alignment is a line from its first base on the target to its last. The line goes down for the forward strand and up for the reverse strand, so an inversion is a line that goes up. Blue is the forward strand and vermillion is the reverse strand.
- Click **Color by identity** to color the lines by their identity. The highest identity is dark. An identity that one alignment in 20 is under, or less, is light. The bar over the plot shows the two identities. Click **Color by strand** to go back.
- The targets are in the order of the reference. Each query goes next to the place on the targets where most of its bases align. genie does not turn the queries around.
- The names of the sequences show where they fit. A thin line shows where one sequence stops and the next one starts.
- Put the pointer on a line to see the card of its alignment. The card shows the query and the place on the query, the place on the target and the identity. It also shows the matches, the length of the block, MAPQ and the type.
- Drag a box to zoom in to it. Click **Whole plot** to see all of the plot again.
- Click a line to show its alignment in the tracks. Back returns to the plot. Back and forward also step through the zooms of the plot.
- The plot shows only the alignments that the filter of the track keeps. Examples are the alignments with **Identity (%)** at least 95, or with **Type** primary. When the filter changes, genie reads the file again.
- Click × at the right of the bar to show the tracks again.

A dot plot can also compare a region with itself. It shows tandem repeats, inverted copies and segmental duplications.

- Right-click the ruler and click **Dot plot with itself** for the view. For a region in the annotations, right-click the region. The palette also has **Show the dot plot of the view with itself**. The region can have up to 500 kb.
- The long line is the region itself. Each other line is a pair of parts that are alike, and it shows on both sides of the long line. A line that goes up is a copy on the other strand. A tandem repeat shows as lines next to each other, and the distance between them is its period.
- genie joins words that the two parts have in common. A word has 10 bases in a region up to 2 kb, and up to 20 bases in a longer region. A part under 20 bases does not show. In a region over 20 kb, the limit is a thousandth of the region.
- Put the pointer on a line to see where the other part is, and the length and the identity of the two parts. Click the line to show the two parts side by side in the tracks. Back returns to the plot.

### Synteny view

Click **Synteny view** in the bar of the dot plot to see the same alignments in two rows. The targets are in the top row and the queries in the bottom row, in the order of the plot. A band joins the two parts of each alignment. The band of a reverse alignment crosses over itself, so an inversion shows as a cross.

- Drag along the top row to zoom in to a part of the targets. The bottom row then shows the parts of the queries that align with it. Drag along the bottom row to zoom in to a part of the queries. A zoom leaves out the parts at the two ends of the other row that hold one aligned base in 20. So repeats far away do not stretch the row.
- The view shows only the parts of the alignments that have both ends in view.
- Put the pointer on a band to see its card, and click it to show the alignment in the tracks, as in the dot plot. The colors, the filter and **Whole plot** also work as in the dot plot.
- The two views share the zoom. Click **Dot plot view** to go back.

## Liftover

A chain file moves data from the places of one assembly to the places of a different assembly, for example from hg19 to hg38. UCSC has chain files in the `liftOver` folder of each genome, for example `hg19ToHg38.over.chain.gz`.

- Right-click a track and click **Lift over…**. Then open a chain file from the assembly of the track to the assembly in view, plain or compressed with gzip. The chain file and the data file can name the chromosomes differently, for example `chr1` and `1`.
- genie reads only the parts of the data file that align with the view. Each feature, variant, value, link, segment and dot goes to its place in view. The place is the span from its first to its last aligned base, on the chain that aligns the most of its bases. If that chain aligns less than half of its bases, genie does not show it. Exons and coding parts move with their feature. If an exon does not move, the card of the feature has the number of the exons that did, and genie finds no protein changes on it. The chain can align the two assemblies on opposite strands. Then a feature changes its strand, and a variant shows the reverse complement of its alleles.
- The genome in view can have other bases at a variant than its file, for example after a lift. The card of the variant then shows the bases of the genome in place of the protein changes.
- The locus box finds the feature names and the variant IDs of a lifted track at their new places.
- genie cannot lift read tracks, Hi-C tracks and species tracks. A lifted track does not have **Next feature** and **Previous feature**.
- Click **Remove lift** in the track menu to show the data at its own places again.
- Sessions keep the chain file of each track. genie reads the chain file again before it shows the track.
- Click **Lift…** under the annotations to move the regions from the places of a different assembly to the assembly in view. An example is a BED file of hg19 regions that you import into an hg38 session. A region that the chains do not move leaves the list, and a notice gives the number. If the chains move none of the regions, the list does not change.

## Sample groups

A sample table gives facts about the samples of variant and copy number tracks, for example the population, the sex or the phenotype. genie uses the table to put the rows of the samples in groups, to sort them and to color them.

- To open a sample table, open the file or drop it on the window, as for a track. Sample tables are tab or comma separated files with a header line (`.tsv`, `.csv`, `.txt`, and the `.panel` files of the 1000 Genomes Project). IGV sample information files (the `#sampleTable` part) and PLINK `.fam` and `.ped` files also open. The column with the name `sample`, `ID` or `IID` has the sample names. If there is no such column, the first column has them. The other columns are the fields.
- In a clinical file from cBioPortal (for example `data_clinical_sample.txt`), the `SAMPLE_ID` column has the sample names, and the fields have the names of the first line. Values such as `[Not Available]` count as missing.
- genie reads the first lines of a `.txt` file to know what it is, also for a file on the web. A file that starts with a `hub` line opens as a track hub, and a loop list (`chr1 x1 x2 chr2 y1 y2 …`) opens as an interaction track. Other `.txt` files open as sample tables.
- For a PLINK file, the fields are the family, the father, the mother, the sex (male or female) and the phenotype. The phenotype is affected or unaffected, or the number of a quantitative phenotype.
- One table applies to all tracks of the session that have its samples. A notice shows the number of samples of the open tracks that are in the table. Open a different table to replace it. **Close the sample table** in the palette removes it.
- Put the pointer on a genotype row or a copy number row to see the fields of its sample in the card. Click the row to keep the card open. Then click a field value, and click **Group by this field**, **Sort by this field** or **Color by this field**.
- A group shows the rows of one value together, under a band with the value and the number of samples, for example "EUR · 503 samples". Numbers come in order, then text values. A track shows at most 30 groups. The samples of the other values go together as "Other ... values". After them come the samples without a value ("No ...") and the samples that are not in the table ("Not in the sample table").
- Sort puts the rows of each group in order: numbers from the smallest, text from A to Z, and samples without a value last.
- Color gives each row a strip at the left. The 8 most common values get 8 colors, and the other values are gray. For a field of numbers, the strip goes from light gray for the smallest number to blue for the largest.
- While a field groups a variant track, the card of a site shows the frequency of the other alleles (AF) in each group. It also shows the number of called alleles, for example "EUR · AF 0.12 · 1,006 alleles". Each called sample has two alleles. The card shows up to 10 groups.
- The track menu shows the fields in use, for example **Group samples by pop**. Click one to stop. The palette has **Group samples by**, **Sort samples by** and **Color samples by** for each field and each track.
- If each row of a big cohort shows a group of samples, all samples of a row are in the same group.

### Trios

The sample table can give the father and the mother of a sample. When the variant track has the three samples, genie checks each variant of the child. The columns of the father and the mother can be the fields of a PLINK file. Other names are `Father` and `Mother`, `Paternal ID` and `Maternal ID`, and `paternal_id` and `maternal_id`.

- The card of a variant has the field **Inheritance**. **Mendelian error** means that the child cannot have its call from its parents. **De novo** means that the child is heterozygous and both parents are homozygous reference. So the child can have a new mutation. A de novo variant is also a Mendelian error. **Consistent** means that the calls agree. A variant with a missing call in a trio has no field for that trio.
- A frame shows around the call of a child with a Mendelian error.
- The card of the child's call shows the calls of the parents, for example "De novo: father homozygous reference, mother homozygous reference".
- The track menu has **Only de novo variants** and **Only Mendelian errors**. They add a filter on Inheritance. Then Ctrl+F and Ctrl+B go to the next and the previous variant that the filter keeps. The variant table also shows only these variants. The menu shows the filter, and you can remove it there.
- At a site with more than one alternate allele, a heterozygous call can have two alternate alleles. There, genie reports only the errors that no alleles can explain.
- A son has one X chromosome, from his mother. So genie checks X only for daughters, and it does not check Y and the mitochondria. The sex of a child comes from the PLINK sex or from a field with the name `Sex` or `Gender` (male, female, M, F, 1 or 2).

## Undo

Push Ctrl+Z (Cmd+Z on macOS) to undo the last work on tracks and regions. You can undo when you open, remove, move or change a track, filter it, overlay or compare it, group its samples or lift it. You can also undo when you add, rename or remove a region. Push Ctrl+Y or Ctrl+Shift+Z (Cmd+Shift+Z on macOS) to do it again. The palette has **Undo** and **Redo** too.

- genie keeps the last 100 steps of the open reference. A new step drops the steps that you can redo.
- Moves of the view are not steps: Back and Forward go to earlier views.
- A track that comes back loads its data again.

## Sessions

A session keeps the reference, tracks, view, regions, track hubs and sample table. The tracks keep their names, colors, ranges, overlays, sample fields and chain files. To save a session, push Ctrl+S (Cmd+S on macOS) or click the save button. To open a session, open its `.genie` file. genie keeps the last session when you close it, and the start view can restore it. To open it at each start, set **At the start** in the [settings](#settings) to **Last session**.

If a file is in the folder of the session file, the session file has its path relative to that folder.

If a track of the session does not open, for example because its drive is away, its lane says so. The session keeps the track with its settings and its notes. Click **Try again** to open it, or click the cross to remove it from the session.

## Export

To save the view, push Ctrl+E (Cmd+E on macOS) or click the camera button. The export dialog opens. It has these settings:

- **File** is an image, a web page, or the file of the [web viewer](#web-viewer).
- **Title** is the title at the start of the first line of the image. Keep it empty for no title.
- **Scale bar** is a line of a round length, for example 10 kb, at the end of the first line. If the view has more than one locus, each panel has its own scale bar. A line whose words leave no room, as in a narrow figure, has no scale bar. The web viewer has no switch for it.
- **Annotations** shows the labels and the notes on the tracks (see [Annotations](#annotations)). It also shows the regions in view as bands under the ruler, gray or in their color. The name of a region is in its band, or next to it if the band is too short. Regions that overlap go on different rows.

Push Enter or click Export…, then select the file. The session keeps the title and the two settings.

The image shows the locus, the ruler and all tracks, also the tracks that are not on the screen. If the view has more than one locus, the image shows each panel with its locus and its ruler. In the whole-genome view, the image shows the name of each chromosome. The image uses the current theme.

- If the file name ends with `.svg`, genie saves an SVG image. The SVG has shapes and text that you can edit, for example in Inkscape or Illustrator. The text uses the fonts Inter and JetBrains Mono. If a computer does not have these fonts, it uses similar fonts.
- Other names give a PNG image. The scale of a PNG image is 2. Its maximum height is 16,384 px. If the view is taller, the image shows only the top part, and genie shows a message.

### Files for the web viewer

With **Web viewer**, genie writes a JSON file with the options of the [web viewer](#web-viewer). Show the file in a [Quarto](#quarto) document, draw it with `genie image`, or give its options to `genie.mount`. The file has the bases, features, variants, reads and signals in view, so it needs no other files. It also has the title, the look of each track, the sample table and the annotations.

- The view can have up to 1 Mb, because the file has each base in view.
- The file has only the features and the variants that the filters of the tracks keep. The cards of the features have the same fields as in the app.
- The genotypes have no phase. A variant has its three most severe annotations.
- A BAM or CRAM track is in the file when the view shows its reads. The file has the reads that the track shows and the depth of all its reads. The reads of a CRAM file are in the file as BAM data.
- The reads have the look of a new track, with the lanes of the [consensus](#consensus). Groups by haplotype show when the haplotypes come from HP tags. Other groups, soft clips, modified bases, junction arcs and pairs in one row do not show.
- A signal track, such as a bigWig, bedGraph or bedMethyl file, is in the file with each value in view, up to 100,000 values. With more values, the file has the lowest, the highest and the mean value of longer spans.
- Tracks that overlay a signal track have lanes of their own in the file. A signal track with a comparison shows its own values.
- The web viewer shows only features, variants, reads and signals. If the view has other tracks, such as Hi-C tracks, genie reports that they are not in the file.
- If the view has more than one locus, the file has the first.

### Web pages

With **Web page**, genie saves one HTML file with the view, its data and the [web viewer](#web-viewer). Open it in a web browser from a folder or an e-mail. It needs no other files and no network. The view in the page is the same as in the file of the web viewer (see [Files for the web viewer](#files-for-the-web-viewer)). The page shows the light or the dark theme, as the system of the reader sets it.

- The web viewer makes each page about 2.4 MB larger.
- Only the release builds of genie have the web viewer inside. A build from the source code without it reports that it cannot save web pages. To build genie with it, make the module with `tools/web.ps1`, and give the path of `target/web/genie.wasm` in the environment variable `GENIE_WASM`.

## Variant reports

A report is one web page with a table of the variants of a file. Click a row to see the tracks at its variant in the web viewer. The page holds all the data that it shows, so it opens without a network. You can send it to somebody who has no genie.

- Right-click a variant track and click **Save a report…**. The palette also has **Save a report of the variants…**. The report has the variants that pass the filter of the track, up to 1,000. It shows the other shown tracks of the session too.
- The table has the place, the change and the ID of each variant. When the file has them, it also has the first annotation, the calls of up to 4 samples, the quality and the filter. The marks of a [variant review](#variant-review) have columns too.
- In the page, push the arrow keys in the table to go from row to row. Click the name of a column to sort the rows by it. Type in **Find in the table** to hide the other rows.
- The page has 200 bases on each side of a variant. For a variant longer than 5,000 bases, it has the bases around the start.
- **Copy link to this view** in the viewer gives a link that opens the page at the same variant.

`genie report` writes the same page without a window, with a genome or with a session:

```bash
genie report calls.vcf.gz report.html reads.bam genes.gtf.gz --genome genome.fa
genie report calls.vcf.gz report.html --session work.genie --fields DP,AF
```

- The first file is a VCF or BCF file. The second one is the page, whose name ends in `.html`. The other files are tracks. A BAM or CRAM file needs its index next to it.
- `--genome` takes a FASTA or 2bit file, or the name of a genome in the start view, such as `hg38`. With `--session`, the report has the tracks of the session with their settings. When the session has the variant file, the filter of its track counts.
- `--fields` adds a column for each INFO key in the list. `--around BASES` sets the bases on each side of a variant, from 20 to 10,000. `--most ROWS` sets the most rows. `--title TEXT` sets the title.
- The web viewer takes about 2.4 MB of the page. The reads take most of the rest. A report with deep reads and a large number of rows can be too large for a browser.
- On Windows, use `genie-cli.exe`, as for `genie snapshot`.

## Images from the command line

To save one image for each region in a BED file, without a window:

```bash
genie snapshot work.genie regions.bed pictures
```

The command to use depends on how you got genie:

- Windows: genie.exe has no console. In a terminal, use `genie-cli.exe` from the same folder, for example `& "$env:LOCALAPPDATA\genie\genie-cli.exe" snapshot work.genie regions.bed pictures` in PowerShell.
- macOS: `/Applications/genie.app/Contents/MacOS/genie snapshot work.genie regions.bed pictures`.
- Linux: `genie snapshot work.genie regions.bed pictures` after you install the .deb, or `./genie-0.5.0-linux-x86_64.AppImage snapshot work.genie regions.bed pictures`.
- Source code: `cargo run -p genie -- snapshot work.genie regions.bed pictures`.

- genie opens the session (the genome or reference, the tracks and their settings). Then it goes to each region and saves a PNG file in the folder. If the folder does not exist, genie makes it. Each image shows one region, also if the session has more than one locus.
- The name of an image is the name of the region (BED column 4) or the locus, for example `chr1_1001-2000.png`. If two regions have the same name, genie adds `-2`, `-3` and so on.
- The title of an image is the name of its region. For a region without a name, the title is that of the session. The scale bar and the annotations follow the session too. To set them, use the export dialog and save the session.
- `--width POINTS` sets the width of the view, from 200 to 4,096 (default 1,280). A PNG image has two pixels for each point. `--theme dark` uses the dark theme. The default is light. `--format svg` saves SVG images. The default is PNG.
- genie writes one line for each region. If genie cannot make an image for a region, it writes the reason and continues with the next region.
- The exit code is 0 if genie saved all images with all tracks. It is 1 if an image, a track or another file of the session is missing. It is 2 if the command is not correct.

## Web viewer

The web viewer shows the page of genie in a web page, such as an HTML page of a Quarto book. It has the title line, the ruler, the sequence and the tracks, in the look of the app. The data goes in the page, so the page works without a server. It also works from a file on your computer and from a zip file. For large files, a track can read [files on a server](#files-on-a-server).

The viewer has two scripts. `genie-wasm.js` holds the WebAssembly (WASM) module of genie, and `genie.js` loads it and gives the `genie` object. Put both in the page, before your own script:

```html
<div id="brca1" style="width: 800px"></div>
<script src="genie-wasm.js"></script>
<script src="genie.js"></script>
<script>
  const viewer = genie.mount(document.getElementById('brca1'), {
    reference: { name: 'chr17', start: 43044295, sequence: piece },
    title: 'BRCA1',
    label: 'GRCh38',
    tracks: [
      { name: 'genes.bed', data: genes },
      { name: 'calls.vcf', data: calls, fields: ['AF', 'IMPACT'], colorBy: 'IMPACT' },
    ],
  });
</script>
```

The app can write these options from its view (see [Files for the web viewer](#files-for-the-web-viewer)).

| Option | Use |
| --- | --- |
| `reference` | The `name` of the sequence, the `start` of its first base (default 1) and the `sequence` as text, bytes or a data URL. For a wide view, give the `length` in bases in place of the `sequence`. The page then has no lane for the sequence. A short piece of a chromosome keeps the positions of the chromosome. |
| `locus` | The locus at the start, for example `chr17:43,044,295-43,125,483`. The default is the full reference. |
| `views` | Views to step through, each with a `locus` and a `caption`. The viewer starts at the first view, in place of `locus`. A bar under the page shows the caption, **Back**, the number of the view and **Next**. An image of `genie image` shows the first view. |
| `title`, `label` | The words of the first line. `caption: false` removes the line. |
| `tracks` | The tracks, with the options in the next table. The viewer shows BED, GFF3, GTF, VCF, BAM, CRAM, bigWig, bedGraph, Hi-C and BEDPE files. The data of a CRAM file comes from a server, or as BAM data from `genie page` and the export dialog. |
| `samples` | A sample table for the VCF tracks, with a `name` and `data`, as in the app. |
| `regions` | The regions, which show as bands under the ruler. Each has a `locus`, and can have a `name`, a `color` and a `note`. A region with a color shows through all tracks. The card of its band shows the note. |
| `width`, `height` | A fixed width and height in pixels. Without a width, the viewer fills its element and follows its width. A page that is higher than `height` scrolls. |
| `theme` | `light` (default) or `dark`. |
| `onLocus` | A function that the viewer calls with the locus after each move. |
| `wasm` | The address of `genie.wasm`, for a page on a server without `genie-wasm.js`. |

| Track option | Use |
| --- | --- |
| `name`, `data` | The name of the file and its data: text, bytes or a data URL, plain or gzip. `type` is `bed`, `gff3`, `gtf`, `vcf`, `bam`, `bigwig`, `bedgraph`, `hic` or `bedpe`. Give it when the name does not end in such an extension, or in `.gff`, `.bw` or `.bdg`. |
| `url`, `index` | The address of the file on a server, in place of `data`. `index` is the address of the index of a BAM or CRAM file. See [Files on a server](#files-on-a-server). |
| `coverage` | The depth of all the reads of a BAM track, and the windows where a cut left reads out. `genie page` and the export dialog write it. |
| `color` | The color of the track: `blue` (default), `green`, `orange`, `vermillion` or `purple`. |
| `mode`, `height` | The mode of the rows (`expanded`, `squished` or `collapsed`) and a fixed height in pixels. Without a mode, the track takes the mode that fits its rows, as in the app. Without a height, the lane fits its data. The lane of a file on a server has room for three rows of features, so the lanes stay in their places when the data arrives. A click on **+2 rows** in such a lane shows the other rows. |
| `group` | With `phase`, the reads of a BAM or CRAM track show in groups by haplotype, from their HP tags. |
| `consensus` | With `true`, lanes show the [consensus](#consensus) of the reads of a BAM or CRAM track. Reads in groups have a lane for each haplotype. |
| `style` | How a signal track shows its values: `bars` (default) or `line`. |
| `range` | The range of a signal track, as a list of the lowest and the highest value, for example `[0, 50]`. Without it, the range fits the values in view. For a Hi-C track, the highest value has the full color. |
| `scale` | With `shared`, a signal track has the same range as the other tracks with this option. The default is `own`. |
| `colors` | The colors of the file of a BED or BEDPE track, which show by default. With `false`, the features show in the color of the track. |
| `columns` | The names of the columns after the twelfth of a BED track, as a list. The cards, the filter and `label` use these names. A column without a name has its number, such as `Column 13`. |
| `keep`, `hide` | Rules of the filter, such as `'IMPACT: HIGH'`. A rule or a list of rules. |
| `least`, `most` | Rules that keep the values of a field that are at least or at most a number, such as `'AF: 0.01'`. |
| `label` | The field of a BED, GFF3 or GTF track that names its features. The fields of a GFF3 or GTF track are its attributes, such as `gene_type`. |
| `fields` | The INFO fields of a VCF track that its cards show, in this order. |
| `colorBy`, `colorTable` | An INFO field that sets the color of each variant, and the color of each value, for example `{ HIGH: 'vermillion', LOW: 'green' }`. |
| `groupSamples`, `sortSamples`, `colorSamples` | The fields of the sample table that group, sort and color the rows of the samples of a VCF track. |
| `labels` | The labels on the track. Each has a `locus` and a `text`. Its `shape` is `text` (default), `arrow` or `bracket`. `top` is its distance in pixels from the top of the track. For an arrow, `tail` has the pixels to the right and down from its point to its text. `color` sets its color. |
| `notes` | The notes on the variants of a VCF track. Each has the `locus` of the variant, its alleles in `variant`, such as `A>G`, and a `text`. The card of the variant shows the text too. `color` sets the color of the dot. |

`genie.mount` gives a viewer with these parts:

- `ready`: a promise that resolves when the viewer shows its page, or rejects with the fault.
- `goto(locus)` goes to a locus, and `locus()` gives the locus that shows.
- `view(2)` shows the second view of `views`.
- `link()` gives the address of the page with the locus of the view, for example `page.html#genie=chr17:43044295-43125483`.
- `setTheme('dark')` and `setTheme('light')` change the theme.
- `toSvg()` gives the page as SVG, with the fonts of genie in it. `toPng({ scale: 2 })` gives a PNG. Both take a `theme`, and both wait for the data of files on a server.
- `destroy()` removes the viewer from the page.

Drag the page, or use the arrow keys, to move along the reference. Shift and an arrow key move one page. To zoom, use Ctrl and the wheel (Cmd on a Mac), double-click, or the + and - keys. The wheel alone scrolls the web page. To move with the wheel, turn it to the side or hold Shift. On a phone, move with one finger and zoom with two.

The Tab key goes to the names of the tracks, and Enter opens the menu of a track. The N and P keys go to the next and the previous feature, variant or read of a track in view and open its card. Escape closes the menu or the card. A screen reader says the locus after a move, and the words of the card.

Point at a feature, a variant, a read or a value of a signal to see its card, and click to keep the card open. Escape closes the card.

A VCF track with breakends (BND) shows them as arcs above its sites, as in the app. Two breakends that join each other give one arc, and a breakend to another chromosome gives a stub. Point at an arc or a stub to see the card of its breakend.

A BAM track shows the coverage and the reads under it, as in the app. Its data is usually a cut of a BAM file from `genie page` or the export dialog, with the reads that the app shows. Each read keeps its full length, but it has bases and qualities only in the region of the page.

Where the reads are deep, the app keeps up to 100 of the reads that start in each window of 50 bases, as IGV does. A line under the coverage marks the windows with reads that were left out, and the card of a mark gives their number. Data without `coverage`, such as a small BAM file, gets the same limit. The viewer then also hides duplicates, secondary reads and reads that failed the quality checks.

The menu of a read track has **Group by phase**, when the reads have haplotypes, and **Consensus**. They show the reads of each haplotype and the consensus of its reads, as in the app.

A signal track shows bars or a line, as in the app. The track menu sets the style, the range and the shared scale. The data is a bedGraph file, a bigWig file, or the part of a signal file from `genie page` or the export dialog.

A Hi-C track shows the contacts as a triangle, and a BEDPE track shows its links as arcs, as in the app. The data of a Hi-C track is a cut from `genie page` or the export dialog, because the viewer cannot read the file of a map. A view of a map is often wider than 1 Mb. Such a page has no bases of the reference.

Click the name of a track, or right-click its lane, to open the track menu of the app. It sets the mode and the color of the track, and it removes the rules of the filter. In a kept card, click a value to open the menu of its field, as in the app. The menu keeps or hides the features or variants with the value, or keeps the numbers above or under a bound. It can also name the features by the field, or group, sort and color the samples by a field of the sample table. The options of the page set the tracks at the start, and `genie image` draws the tracks as the options set them.

A right click on the viewer opens only the menus of genie, and the browser shows no menu of its own there. To copy words from a kept card, select them and use Ctrl+C (Cmd+C on a Mac).

To share a view, right-click the viewer and click **Copy link to this view**. The link is the address of the page with the locus after `#genie=`. When somebody opens the link, the viewer shows that place. A page can have more than one viewer. The link of the second one has `#genie2=`, and so on. The link has the locus, but it does not have the changes that you made in a track menu.

Make the scripts with `tools/web.ps1`. The script writes them to `target/web` with their SHA-256 checksums in `SHA256SUMS`. The version of the two scripts must be the same. Each release of genie has these files.

### Files on a server

A track can have the address of its file in `url`, in place of its data. The page then reads the file from the server, as the app does with [files on the web](#files-on-the-web).

```js
tracks: [
  { name: 'HG002', url: 'https://example.org/data/hg002.bam' },
  { url: 'signals/depth.bw', style: 'line' },
]
```

- For a BAM, CRAM or bigWig file, the page reads only the parts that the view needs. It also reads the bases beside the view, so that a short move needs no request. The server must send parts of files (HTTP range requests). If the server sends only full files, the page shows only files of 4 MB or less.
- BED, GFF3, GTF, VCF and bedGraph files can be plain or gzip. The page reads them completely, up to 32 MB.
- The page finds the index of a BAM or CRAM file as the app does, for example `hg002.bam.bai` beside `hg002.bam`. For an index at another address, use `index`.
- An address without a server, such as `signals/depth.bw`, is relative to the page. If the file is on another server than the page, that server must let the page read it, with the header `Access-Control-Allow-Origin` (CORS). A page that opens from your computer can read files only from servers.
- The reads show in views of 30,000 bases or less, with the limits of a new track in the app. A wider view asks you to zoom in.
- The bases of the reads of a CRAM file come from the reference of the page. The reference must be a piece of the genome of the file. If it is not, the lane shows a message. The page can check this only where the reference covers a full slice of the file.
- If the page cannot read a file, the lane of the track shows the reason. The page sends at most 4 requests at one time to one server, and it asks a busy server again, as the app does.

### Images of a web page

`genie image` draws the page of a viewer in an SVG or PNG file, without a window. Use it for the PDF of a book, so that the print image and the web page look the same.

```bash
genie image brca1.json brca1.png
```

- The JSON file has the options of `genie.mount`. The export dialog of the app writes such a file. In it, a reference, a sample table or a track can have a `path` in place of its data. A path is relative to the JSON file.
- For a track of reads or signals with a `path`, the image shows the part of the file at the reference, as `genie page` cuts it. A CRAM track needs the genome of its reads (see [Pages with their data](#pages-with-their-data)).
- For a track with a `url`, genie reads the parts of the file from the server. An address without a server is relative to the JSON file. If genie cannot read a file, it makes no image.
- `--width POINTS` sets the width, from 200 to 4,096, in place of the `width` of the options. Without it, the width is the `width` of the options, else 800 points. A PNG image has two pixels for each point.
- `--theme dark` uses the dark theme. The default is light.
- On Windows, use `genie-cli.exe`, as for `genie snapshot`.

### Pages with their data

`genie page` writes the options of a viewer with the data of their files in them, so the page needs no other files. The Quarto extension uses it for pages with reads or signals.

```bash
genie page brca1.json page.json
```

- As for `genie image`, a reference, a sample table or a track can have a `path`. The page has the data of each file as a data URL.
- For a BAM or CRAM track, the page has a cut of the file with the reads of the reference. The file needs its index next to it, and the reference can have up to 30,000 bases.
- The cut has the reads that a new track shows with the first values of the settings. The cut of a CRAM file is a BAM file.
- The reads of a CRAM file need the bases of the genome that they were aligned to. Name the FASTA file of the genome with `genome` in the reference, as in the example below. The page does not keep the genome.
- For a bigWig or bedGraph track, the page has the values of the file at the reference. The reference can have any length. With more than 100,000 values, the page has the lowest, the highest and the mean value of longer spans. So a signal takes less than 1 MB of the page.
- For a Hi-C track (`.hic`, `.cool` or `.mcool`), the page has the contacts of the file at the reference. The size of the bins fits a page of 1,000 pixels.
- For a GFF3 or GTF track, the page has the lines of the file for the features at the reference. A transcript that crosses the reference keeps all of its lines. So a page of one gene takes only a small part of a large file, such as the GFF3 file of GENCODE.
- A track with a `url` stays as it is. The browser reads its file from the server.
- Without the second file, genie writes the page to the output.
- If the name of the second file ends with `.html`, genie writes a web page with the web viewer in it. The export dialog writes the same page (see [Web pages](#web-pages)). The title of the page is the `title` of the options, or the name of the file.
- On Windows, use `genie-cli.exe`, as for `genie snapshot`.

```json
{
  "reference": { "name": "chr17", "start": 43044295, "path": "brca1.fa", "genome": "GRCh38.fa" },
  "tracks": [{ "name": "reads.cram", "path": "reads.cram" }]
}
```

## Quarto

The genie extension for Quarto shows a web viewer in a Quarto document with one shortcode:

```markdown
{{< genie brca1.json >}}
```

The JSON file has the options of the viewer, as for `genie image`. To make it from a view of the app, use the export dialog (see [Files for the web viewer](#files-for-the-web-viewer)). In an HTML page, the extension puts the data of the files in the page, so the page works without a server. For a page with reads, signals, Hi-C maps, GFF3 or GTF files, the extension gets the page from `genie-cli page`, which puts the parts of their files at the reference in it.

A track can also have the `url` of a file on a server (see [Files on a server](#files-on-a-server)). The file stays there, and the page reads it while it is open. An address without a server is relative to the JSON file, as a `path` is. Add such a file to the `resources` of the Quarto project, so that Quarto puts it beside the page.

The viewer opens when it comes into view, and it follows the light and dark theme of the page. In a PDF or another format, the extension puts a PNG image from `genie-cli image` in its place. For images and for these pages, `genie-cli` must be on the PATH.

To add the extension to a Quarto project, use the zip file `genie-quarto-0.5.0.zip` that `tools/web.ps1` makes in `target/web`. Each release of genie has it too.

```bash
quarto add genie-quarto-0.5.0.zip
```

The folder `quarto` of the repository has the source of the extension and an example document.

### Links in the text

Words in the text can show a locus in a viewer. Put the words in a span with the class `genie` and a `locus`:

```markdown
The fault is in [exon 11]{.genie locus="chr17:43,091,000-43,095,000"}.
```

In an HTML page, the words become a link. A click on the link shows the locus in a viewer. If the viewer is not in view, the page scrolls to it.

- The link moves the last viewer before the words, or the first viewer after them if no viewer is before them.
- To move another viewer, give the id of its figure in `figure`, as in `[the promoter]{.genie figure="fig-tp53" locus="chr17:7,687,000-7,690,000"}`. The id of a viewer, such as `genie-2`, also works.
- The locus must be on the reference of the viewer. If it is not, the viewer stays as it is, and the problem shows when the pointer is on the link.
- A `view` in place of a `locus` shows a view of the viewer by its number, as in `[the second step]{.genie view="2"}`.
- In a PDF or another format, the words stay as plain text.

## Commands from other programs

While genie runs, programs on the same computer can control it through port 60151, as with the batch port of IGV. Examples of programs are R, Python and Jupyter. Send one command on each line. genie answers each line with `OK` or with the reason for a problem. It answers when the work is complete, for example when a new track is open and its data is loaded.

| Command | Result |
| --- | --- |
| `genome hg38`, `genome /data/genome.fa` | Opens a genome from the list or a reference file |
| `load /data/reads.bam name=Tumor` | Adds a track. `name=` sets the track name. |
| `goto chr1:1,000-2,000`, `goto BRCA1`, `goto BRCA1 BRCA2` | Goes to a locus or a feature name. Two to four loci show side by side. |
| `region chr1 1001 2000 promoter` | Adds a region to the annotations. The start and the end are 1-based and are in the region. |
| `snapshotDirectory /data/pictures` | Sets the folder for snapshots |
| `snapshot BRCA1.png` | Saves the view as an image in that folder: SVG for a name that ends with `.svg`, else PNG. Without a name, the image is a PNG named after the locus. |
| `expand`, `squish`, `collapse` | Sets the rows of all tracks, or of one track, for example `squish Tumor` |
| `new` | Removes all tracks and regions |
| `echo` | Answers `echo` |

```python
import socket

with socket.create_connection(("127.0.0.1", 60151)) as connection:
    answers = connection.makefile("r")
    for line in ["goto BRCA1", "snapshotDirectory /tmp", "snapshot brca1.png"]:
        connection.sendall((line + "\n").encode())
        print(answers.readline().strip())
```

- Put a path that has spaces between double quotes: `load "/data/my reads.bam"`.
- genie accepts `maxPanelHeight` and `setSleepInterval`, but they have no effect.
- Only programs on this computer can connect. genie does not answer web (HTTP) requests, so web pages cannot send commands.
- To close the port, open the settings and set **Commands** to Off. If a different program (for example IGV) uses port 60151, genie shows a message and does not take commands.

## Settings

The gear button or Ctrl+, (Cmd+, on macOS) opens the settings window. The sections are at its left. Each change shows at once.

- Type words in **Find a setting…** to find a setting in all sections. The search also finds keys, for example `ctrl+f`.
- A round arrow at the right of a setting shows that you changed it. Click the arrow to get the first value again.
- **Reset this section** gives all settings of a section their first values. **Undo** brings your values back.
- **Export…** saves all settings in one text file. **Import…** takes the settings of such a file, for example on another computer. The settings that the file does not have stay as they are. The file has no recent files, no hubs, no cache folder and no UCSC API key.

genie keeps the settings in the file `settings.ini` of its configuration folder. The folder is `%APPDATA%\genie` on Windows, `~/Library/Application Support/genie` on macOS, and `~/.config/genie` on Linux.

### Profiles

A profile is a setup of genie for one kind of work. It changes settings and adds tracks to start with. All menus and tools stay the same with each profile.

| Profile | Settings | Tracks for hg38 |
| --- | --- | --- |
| Clinical genetics | Center line, 16 fields in a card, a row for each genotype | MANE Select, GENCODE, ClinVar, ClinVar long variants, dbSNP |
| Cancer genomics | Center line, bases from 5 % in the coverage, soft clips | MANE Select, ClinVar |
| Pharmacogenomics | Reads in groups by phase and in views of 200 kb, 16 fields in a card, a row for each genotype | MANE Select, ClinVar, dbSNP |
| Epigenetics | Modified bases, reads in groups by phase | GENCODE, ENCODE cCREs, CpG islands |
| RNA and splicing | Duplicates, high coverage, reads in views of 200 kb, a row for each transcript | GENCODE, MANE Select |
| Population and GWAS | Low rows for the genotypes | MANE Select, dbSNP, phyloP |
| Long reads and SVs | Reads in low rows, in groups by phase and in views of 200 kb | MANE Select, tandem repeats |
| Microbial genomics | Overlapping genes in rows of their own, reads in views of 100 kb | GC content |

- Click **Profiles** in the settings window, then click a profile. The window shows each setting that changes, with its value now and its value in the profile.
- **Use with 3 tracks** changes the settings and adds the tracks. **Use without tracks** changes the settings alone. **Undo** at the bottom brings the old settings back and removes these tracks. Tracks that were open before keep their look.
- **Stop using** brings the settings from before the profile back, also after genie starts again. The tracks stay open. When you use another profile, the settings of the old one go away first.
- The start view also has the profiles, until you use one or click **Skip**. Ctrl+K finds them by their names.
- After you open another genome, a line shows how many tracks the profile in use has for it. Click **Add** to open them. genie reads no track of a profile from the web before a click. The window shows which servers the tracks come from.
- Pharmacogenomics has 22 genes of drug response. Click a gene in the settings window to go to it, or push Ctrl+K and type its name. DPYD is longer than 200 kb, so zoom in to see its reads.

genie makes the tracks of CpG islands, tandem repeats and GC content from the reference, so they work for each genome. The other tracks come from UCSC, for hg38, hg19, mm39 and mm10. Population and GWAS also has tracks for dm6 and ce11. No profile brings the results of a GWAS, so open your own file of summary statistics.

To keep a setup of your own, type a name under **Your own** and click **Save the settings and web tracks**. **Export…** next to **Use** saves a profile as a small text file, for example for all people of a laboratory. **Import…** at the top of the window adds the profile of such a file. Your settings change when you use it.

To replace a profile of your own, save it with the same name. It then keeps its tracks for other genomes. **Delete** shows after you stop using a profile.

A profile leaves out the files of your computer, the keys of commands and the settings of web services. It also leaves out a web address that can have a password in it. The line at the bottom shows how many tracks genie left out. The names, the folders and the addresses of the other tracks go into the file, so look at them before you share it.

### New tracks

To make new tracks start with the look of an open track, click **Use for new tracks** in the menu of that track. New tracks of the same kind then start with its rows, color, height, groups, filter and the other choices of its menu. The kinds are read tracks, tracks of genes or other features, signal tracks, variant tracks and Hi-C tracks.

What belongs to one file stays with its track. That is the name, the typed range, the viewpoint, a group by repeat or by cell type, and the links to other tracks and files. Open tracks do not change. The tracks of a session keep the look of the session.

The sections of the settings window for these kinds show the same choices, so you can also set them there. **Other settings** shows the choices that have no row of their own, such as a Sashimi plot or a filter. Click its round arrow to forget them.

### Your own keys

The section **Keys** of the settings window has the keys of each command. Some commands have no keys at first, for example **Show the whole genome** and **Show the grid lines**.

- To change keys, click them and push the new keys. **Remove** takes the keys away from the command.
- To add keys, click the + button of the command and push them.
- Keys run one command. When the new keys were for another command, the line at the bottom names this command. **Undo** gives it the keys back.
- Push Escape to stop and change nothing.
- The menus, the tips of the buttons and the list of F1 show the keys that you set.

Up, Down and Enter are for lists and text fields, and Escape closes menus and cards. These keys alone cannot run other commands. genie also leaves the keys of the system alone, such as keys with the Windows key.

On macOS, Cmd takes the place of Ctrl, and Option takes the place of Alt. The settings file has the words Ctrl and Alt on all systems, so one file works on each of them. A space stands between two keys for one command, as in `key-back = Alt+Left Ctrl+[`.

### Look

| Setting | What it does | First value |
| --- | --- | --- |
| Theme | The colors of the window | System |
| UI scale | The size of everything in the window | 100 % |
| Accent color | The color of the main buttons and of selections | Gray |
| Colors of the bases | The colors of A, C, G, T and N | Color-blind safe |
| Color of A | Six hex digits, such as 009E73 | 009E73 |
| Color of C | Six hex digits, such as 009E73 | 0072B2 |
| Color of G | Six hex digits, such as 009E73 | E69F00 |
| Color of T | Six hex digits, such as 009E73 | D55E00 |
| Color of N | Six hex digits, such as 009E73 | 5C5C5C |
| Label size | The size of the names of tracks and features, and of the ranges of values | 10 px |
| Ruler text | The size of the positions on the ruler | 11 px |
| Track names | Where the names show. Hidden names show while the pointer is on the track | On the tracks |
| Width of the names | The width of the column of the names at the left | 120 px |
| Density | The space over and under the data of a track | Compact |
| Motion | The view glides when you move and zoom with the keys | On |

### View

| Setting | What it does | First value |
| --- | --- | --- |
| Chromosome band | The strip at the top with the whole chromosome, its bands and the place of the view | On |
| Ruler | The positions over the tracks | On |
| Grid lines | Lines through the tracks at the positions of the ruler | Off |
| Center line | A line through the tracks at the middle of the view | Off |
| Cards under the pointer | What is under the pointer shows in a card. A click opens the card in both cases | On |
| Card delay | The time that the pointer stays on something before its card shows | 0 ms |
| Fields in a card | The number of fields in a card under the pointer. An open card has all fields | 6 |
| First base | The number of the first base of a chromosome in the positions on the screen | 1 |
| Mitochondrial code | The genetic code of the genes on the mitochondrial chromosome, such as chrM | Vertebrate |

### Reads

| Setting | What it does | First value |
| --- | --- | --- |
| Widest view | genie loads reads when the view is this wide or less | 30 kb |
| Coverage height | The height of the coverage over the reads | 36 px |
| Colors in the coverage | The share of other bases from which the coverage shows the colors of the bases | 20 % |
| Row height | The height of an expanded row of reads | 10 px |
| Squished height | The height of a squished row of reads | 3 px |
| Shortest indel | Insertions and deletions that are shorter do not show | 1 bp |
| Rows | How a new track shows its reads | Automatic |
| Groups | What a new track puts its reads in groups by | None |
| Lowest MAPQ | A new track hides the reads with a lower MAPQ | 0 |
| Duplicates | A new track shows duplicates | Off |
| Soft clips | A new track shows soft-clipped bases | Off |
| Secondary reads | A new track shows secondary alignments | Off |
| Supplementary reads | A new track shows supplementary alignments | On |
| QC-failed reads | A new track shows reads that failed the quality checks | Off |
| Down-sample | A new track shows a part of the reads where they are deep | On |
| Pairs | A new track shows the two reads of a pair in one row | Off |
| Unusual pairs | A new track colors pairs with an unusual size or direction | On |
| Modified bases | A new track colors the modified bases of the reads, such as 5mC | Off |
| Other settings | More that "Use for new tracks" in the menu of a track kept | – |

### Genes

| Setting | What it does | First value |
| --- | --- | --- |
| Rows | How a new track shows its genes or features | Automatic |
| Color | The color of a new track | Blue |
| Colors of the file | A new track uses the colors that its file gives | On |
| Other settings | More that "Use for new tracks" in the menu of a track kept | – |

### Signals

| Setting | What it does | First value |
| --- | --- | --- |
| Style | How a new track draws its values | Bars |
| Color | The color of a new track | Blue |
| Height | The height of a new track | 48 px |
| Scale | A new track has its own scale, or the scale of all tracks with a shared scale | Own |
| Other settings | More that "Use for new tracks" in the menu of a track kept | – |

### Variants

| Setting | What it does | First value |
| --- | --- | --- |
| Rows | How a new track shows its genotypes | Automatic |
| Other settings | More that "Use for new tracks" in the menu of a track kept | – |

### Hi-C

| Setting | What it does | First value |
| --- | --- | --- |
| Observed/expected | A new track shows the contacts over the contacts that their distance predicts | Off |
| Normalization | A new track uses this normalization when its file has it | Automatic |
| Height | The height of a new track | 160 px |
| Other settings | More that "Use for new tracks" in the menu of a track kept | – |

### Mouse

| Setting | What it does | First value |
| --- | --- | --- |
| Wheel | What the wheel does on the tracks. With Ctrl or Cmd it does the other one | Scroll |
| Zoom speed | How much a turn of the wheel zooms | 100 % |
| Drag | A drag on the tracks moves the view or zooms to a range. With Ctrl or Cmd it does the other one | Move |

### Keys

| Setting | What it does | First value |
| --- | --- | --- |
| Move left | Moves a quarter of the view to the left | Left |
| Move right | Moves a quarter of the view to the right | Right |
| Page left | Moves a full view to the left | Shift+Left |
| Page right | Moves a full view to the right | Shift+Right |
| Zoom in | Shows half of the view | + or Ctrl++ |
| Zoom out | Shows two times as much | - or Ctrl+- |
| Show the whole chromosome | Zooms out to the whole chromosome | None |
| Show the whole genome | Shows all main chromosomes side by side | None |
| Go back | Goes back to the last view | Alt+Left or Ctrl+[ |
| Go forward | Goes forward again after you went back | Alt+Right or Ctrl+] |
| Go to a locus or a name | Selects the text of the locus box, so that you can type a place | Ctrl+L |
| Find a sequence | Opens the search for a sequence in the reference | Ctrl+Shift+F |
| Next feature | Goes to the next feature or variant of the track under the pointer | Ctrl+F |
| Previous feature | Goes to the previous feature or variant of the track under the pointer | Ctrl+B |
| Open the card in the center | Opens the card of the feature or the variant in the center of the view | Ctrl+Enter |
| Add the view to the regions | Keeps the place of the view as a region in the annotations | Ctrl+D |
| Show the annotations | Shows the panel with the annotations, or hides it | None |
| Add labels to the tracks | Shows the bar for regions, texts, arrows and brackets, or hides it | None |
| Show the tracks panel | Shows the panel with all tracks, or hides it | Ctrl+Shift+T |
| Mark as true | Marks the variant in review as true | T |
| Mark as false | Marks the variant in review as false | F |
| Mark as not sure | Marks the variant in review as not sure | U |
| Next variant | Goes to the next variant in review | N |
| Previous variant | Goes to the previous variant in review | P |
| Open a file | Opens a file of this computer | Ctrl+O |
| Open a URL | Opens a file of the web | Ctrl+U |
| Save the session | Saves the tracks and the view in a file | Ctrl+S |
| Export an image | Saves the view as an image or as a file for the web viewer | Ctrl+E |
| Copy | Copies the locus, or the text of an open card | Ctrl+C |
| Undo | Undoes the last work on tracks or regions | Ctrl+Z |
| Redo | Does the last undone work again | Ctrl+Y or Ctrl+Shift+Z |
| Find an action | Opens a list of all actions with a search | Ctrl+K |
| Open the settings | Opens the settings window, or closes it | Ctrl+, |
| Show all keys | Opens the list of keys and mouse actions | F1 |
| Show the grid lines | Shows the lines at the positions of the ruler, or hides them | None |
| Show the center line | Shows the line at the middle of the view, or hides it | None |
| Change the theme | Goes to the next theme | None |

### Start and files

| Setting | What it does | First value |
| --- | --- | --- |
| At the start | What genie opens when you start it without a file | Start view |
| Genome | The genome that opens at the start | hg38 |
| Cache folder | Where genie keeps indexes, copies and genomes | The cache folder of the system |
| Cache | The size of the indexes and copies that genie keeps | – |
| Cache limit | Over this size, genie removes what you used longest ago. 0 is no limit | 0 GB |
| Requests at one time | The number of requests to one server at one time | 4 |

### Web services

| Setting | What it does | First value |
| --- | --- | --- |
| gnomAD | An open card asks gnomAD about its variant or its gene | Off |
| AlphaMissense | An open card reads the AlphaMissense score of its variant from UCSC | Off |
| GTEx | An open card asks GTEx where its gene is active | Off |
| Commands | Programs on this computer control genie through port 60151 | On |
| Updates | genie asks GitHub for a newer release at the start, once a day | On |
| Version | The version that you use now | – |

## Updates

When genie starts, it asks GitHub for the newest release, at most once a day. If a newer version exists, a notice says so. Click **Download** to open the release page in your browser, then install the new version as usual.

- The check sends one request to api.github.com. The request contains the version of genie. genie sends no other data.
- To stop the checks at start, open the settings and set **Updates** to **Off**. **Check now** in the settings, **Check for updates…** in the genie menu and the palette always check.
- The settings show the version and the result of the last check, for example "genie 0.5.0 · Up to date".

## Diagnostics

genie writes warnings to stderr. To see more, set `GENIE_LOG` to `info`, `debug` or `trace`:

```bash
GENIE_LOG=debug cargo run -p genie
```

In a debug build, F12 shows the time of each update and view, the frame time and the use of the caches.

## Test

```bash
cargo test --workspace
```

The tests give 3 cut and damaged copies of each test file to the readers. Each reader must give an error or data, and must not panic or hang. The full sweep makes about 24 copies of each file and takes more time:

```bash
cargo test -p genie --bin genie sweep -- --ignored
```

Another ignored test draws the main screens in the light and the dark theme, before and after their data loads. `GENIE_SCREENS` is the folder for its PNG files:

```bash
GENIE_SCREENS=screens cargo test -p genie --bin genie pictures_of -- --ignored
```

The tests of the web viewer open each page of `crates/genie-web/js/test` in Chrome or Edge, without a window. Run them with PowerShell (`pwsh` on macOS and Linux):

```bash
powershell -File tools/web.ps1 -Test
```

The script also fails when a file of the web viewer is larger than its limit.

A small program times the slowest parts of genie, for example the drawing of reads and the reading of a CRAM file. It fails when a part takes more than 2 times as long as on 21 December 2026:

```bash
cargo bench -p genie-web --bench speed
```

The file `crates/genie-web/benches/speed.txt` holds these times. Each one is a share of the time of a plain loop, so a fast and a slow computer give the same shares. When a part needs more time for a good reason, write the file again with `-- --write` at the end of the command.

The next script puts small faults into the changed lines of `genie-core` and `genie-formats`, one after the other. It fails when the tests do not see a fault. Run it before a commit that changes one of these crates. It needs [cargo-mutants](https://mutants.rs):

```bash
powershell -File tools/mutants.ps1
```

Before a release, run it with `-All` for all lines of `genie-core`. Then run the script that counts the lines that the tests run. It fails when a crate has a smaller share of such lines than on 19 December 2026, and it needs [cargo-llvm-cov](https://github.com/taiki-e/cargo-llvm-cov):

```bash
powershell -File tools/coverage.ps1
```

GitHub runs all of these checks too. Push a change to a branch such as `check/repeats` first, and move `main` to it when the checks pass. The workflow Quality shares the faults out to as many as 16 machines. When a change makes the pages of `docs/` old, the artifact `docs` of the workflow CI has a patch with the new pages. Before a release, start the workflow Quality by hand. It then puts faults into all of `genie-core` and counts the lines that the tests run.

## Proofs

Verus proves parts of genie for all inputs, for example the regions of a contig. [VERIFICATION.md](VERIFICATION.md) explains what each proof shows, how to run the proofs, and which parts have no proof yet. With Verus 0.2026.11.02.8bf68ee in `~/tools/verus`:

```bash
powershell -File tools/proofs.ps1
```

## Website

The project page in `docs/` comes from the pages in `site/`, this README (the manual), the changelog, the keys of genie and its logo. A test fails when a file in `docs/` is out of date. To write the files again:

```bash
GENIE_WRITE_SITE=1 cargo test -p genie --bin genie site
```

The clips of the tutorial and the pictures are files in `docs/clips/` and `docs/images/`. To record the clips again after a change of the look, run this PowerShell script (`pwsh` on macOS and Linux). It needs ffmpeg with libx264 and libwebp:

```bash
powershell -File site/clips/record.ps1
```

genie runs without a window, and a script in `crates/genie/src/app/clips.rs` moves the pointer and clicks. The clips use real data from the web. A first run of all clips fetches about 35 MB. The work folder `target/clips` keeps the fetched ranges, so a later run fetches only new ranges. The script has these options:

- `-Clips cards, brca1` records some of the clips.
- `-Cap 60MB` changes the most bytes that all runs can fetch (50 MB).
- `-SkipRecord` encodes the frames of the last run again.

## Crates

| Crate | Contents |
| --- | --- |
| `genie-core` | Genomic coordinates, loci, alignments and the viewport |
| `genie-formats` | Parsers and writers for genomic and image file formats, and an HTTP client for files on the web |
| `genie-render` | Track layout, draw primitives, and the menus and cards that the app and the web viewer share |
| `genie-web` | The web viewer: genie-render and the readers in a WASM module, for web pages |
| `genie` | The iced application |
| `genie-cli` | A console program for terminals on Windows. It starts genie with its arguments. |

## License

Apache-2.0. Refer to [LICENSE](LICENSE).

The fonts in `crates/genie/assets/fonts` (Inter, JetBrains Mono) use the SIL Open Font License 1.1. The license texts are in the same folder.

The software renderer in `vendor/iced_tiny_skia` is a part of iced with fixes. It uses the MIT License. The license text is in the same folder.
