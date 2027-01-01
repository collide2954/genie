# Changelog

## 0.5.0

genie calls the small variants of your reads, compares variant files and opens pangenome graphs. It shows genes as proteins, genomes as a circle, and a view as one web page that opens without a network. The tracks keep their places while their data loads, and the window has less text. Most of the fixes come from a comparison of genie with public data and with the usual tool for each task.

### New views

- **Circular view** shows the main chromosomes, or one contig such as a plasmid, around a circle. The open tracks are rings, and the structural variants and the links are curves in the middle. A PNG or SVG image keeps the circle.
- **Exon view** shows the transcripts of a gene and its RNA-seq reads with short introns, in place of the tracks.
- **Protein view** shows the protein of a gene under the tracks, with its variants as pins in the color of their effect and its domains under it. **Structure…** adds a structure from a file of the Protein Data Bank (PDB) or an mmCIF file, with the variants at their amino acids.
- **Dot plot with itself** compares a region with itself, up to 500,000 bases. It shows tandem repeats, copies and inverted copies.
- A panel shows the copies of a tandem repeat in each read that spans it. The reads are in order of their allele, and each allele starts with the consensus of its reads.
- **Signal around features** lines up the signal tracks around the features of a track, as `deepTools` does. Each signal has a profile of the means and a heatmap with a row for each feature.

### The window

- A track has its full height before its data loads, so nothing moves when the data arrives. A feature track has room for 3 rows, and a read track has 40% of the height of the window. Click **+4 rows** at the right of a track to show all its rows.
- Gray bars show in the place of data that loads. They also show in the place of a genome that opens, and each track of a saved session keeps its place while its file opens.
- The dot plot, the circular view and the panels under the tracks also show gray bars while they load, and they keep their size. A long count shows how far it is, such as **120 of 3,400 exons**.
- The windows of the primers, the NCBI assemblies and the track hubs keep their size while a list loads and while you type. The assemblies show before you type.
- The BLAT window opens near the top and grows down, so its fields stay in their places when the alignments come.
- An added track has a gray row in the track catalog and in the hubs, without the word **Added**.
- All of a row in the lists of the start view is a button, and the lists fit a narrow window. In the tracks panel, a click on a row shows or hides its track, and a click on a folder opens or closes it.
- An error on the start view shows in the corner, as other messages do.
- The window has less text. The bar of labels, the address field, the empty list of annotations and the settings no longer explain what they show. The tips of the track names are gone too. The tip of each label tool says how to use it, and F1 has the mouse actions.
- The line of tips under the ruler and its setting are gone. F1 has the same keys.

### Profiles

- A profile sets genie up for a field, such as clinical genetics, epigenetics or microbial genomics. It changes the settings of this field and offers its first tracks. The settings window shows each change before you use one of the eight profiles.
- **Undo** takes a profile back, and **Stop using** brings the settings from before it back later.
- You can save your settings and web tracks as a profile, and share it as a small text file. Local files and keys stay out of the file.
- The track catalog of hg38 and hg19 has the long variants of ClinVar.

### Reads

- **Call variants** in the menu of a read track calls the substitutions, insertions and deletions of the reads in view, in up to 100,000 bases. The calls open as a variant track. The manual shows how many variants of the HG002 benchmark of Genome in a Bottle it finds.
- **Consensus** shows what most of the reads have, in a lane for each haplotype or each other group. It can be saved as FASTA, or as a table of what differs from the reference.
- **Read quality** shows histograms of the insert sizes, the lengths, the mapping qualities and the base qualities of the reads in view.
- **Exon depth** lists the exons of genes or of a panel that have a low depth in the read tracks.
- **Allele expression** counts the RNA reads of the two alleles of each gene, over the heterozygous SNVs of the sample. It lists the genes that are out of balance.
- A line under the coverage marks the windows where down-sampling left reads out. Its card counts them.

### Variants

- The locus box goes to a variant by its rs number or its name of the Human Genome Variation Society (HGVS), for example `rs6265` or `NM_000546.6:c.215C>G`. genie looks in the open tracks. If they do not have the variant, a click on **Ask Ensembl** sends the name to Ensembl.
- Two variant tracks compare with each other. A strip, the cards, the filters and the variant table show which variants both files have, which have another genotype, and which only one file has.
- **Variant reads** counts the reads with each variant in each read track. With a tumor and a normal sample, it finds the variants that the normal sample does not have.
- **Ask AlphaMissense** in the open card of a variant on hg38 or hg19 shows how likely the change of an amino acid causes disease. genie reads the score from UCSC after the click.
- A pangenome graph in a graphical fragment assembly (GFA) file opens as a variant track, with a row for each haplotype. A lane draws the other alleles as segments over the reference, and VCF tracks can show the same lane.
- The review also goes through the regions of a feature track, and marks each one pass, fail or not sure.

### Files on the web

- Reads and variants open from `htsget` servers, which send the data of a region in place of a file.
- Tracks from the web can have offline copies. With the offline copy of the genome, they show without a network.

### Web pages

- The export dialog and `genie page` save the view as one web page, with its data and the web viewer in it. The page opens without a network.
- `genie report` writes a web page with a table of variants and the tracks at each one.
- The web viewer shows reads, signals, GFF3 and GTF files, Hi-C maps and the links of BEDPE files. `genie page` and the export dialog cut the files to the region of the page. The viewer can also read BAM, CRAM and bigWig files on a server, and asks only for the parts in view.
- Read tracks of the web viewer have the groups by haplotype and the consensus.
- Pages step through a list of views with **Back** and **Next**. Links in the text of a Quarto document show a locus or a view in the viewer.
- A page has a link to its view, and the locus box of genie takes such a link.
- The web viewer shows the gray bars while it loads, and its page keeps its height. The lane of a file on a server has a fixed height, and a click on **+2 rows** shows the other rows.
- The names of the columns of a report keep their width when you sort by them.

### Keyboard

- The keyboard reaches each button, menu and track, in the app and in the web viewer. A screen reader can use the web viewer.
- The letter N has a gray that stays apart from A for people with color blindness.

### Fixes

- On Linux, the theme **System** follows the light or dark setting of the desktop, for example in GNOME. Before, genie was always light.
- A damaged line in the settings file costs one setting, and a copy of the file stays. Before, genie lost all settings and keys of such a file.
- A session keeps the tracks that did not open, for example because a drive was away. **Try again** in their lanes opens them. Before, the next save lost these tracks and their notes.
- genie warns about a track whose contigs have other lengths than the genome in view, such as an hg19 file on hg38. The track shows the two lengths.
- The genes on chrM use the genetic code of mitochondria, which you can change in the settings. Before, TGA was a stop codon there.
- A transcript that lacks its start keeps its reading frame from the file. Before, its protein changes could be wrong.
- The genotype `./1` has one allele with the variant. Before, genie showed it as homozygous. Web pages keep the numbers of the alleles, such as `1/2`.
- Filters read the whole INFO column of a variant. Before, they saw its first 400 characters.
- In GWAS files, chromosome 23 is X, 24 is Y and 25 is MT. Files of the GWAS Catalog show the variants at the places on hg38 that the catalog adds.
- The weights KR, VC and VC_SQRT of a cooler file divide the counts. Before, genie multiplied by them.
- The card of a lifted feature has the number of its exons that did not move. The card of a variant shows if the genome in view has other bases than its file.
- Reads without data about modifications keep their colors in the view of modifications.
- The p-value of a methylation difference is right for all counts. A bedMethyl line with more modified reads than reads is an error.
- `genie snapshot` ends with the exit code 1 if a track is missing.
- Undo brings back the cell table of a track.
- An answer of a server has a limit for its size, so a damaged server cannot fill the memory. Error messages hide more kinds of keys in web addresses.
- The packages have the licenses of the fonts.
- The first region of a view follows its drag. Before, it stayed one base wide.
- A load error shows only at the place that failed. Before, it stayed on the track in each view.
- On a computer without a graphics card, cards stay readable and new labels leave nothing of the old ones. Before, the shadow of a card got darker until the card was black.
- The HGVS names of variants are right in more cases. These are inversions, new and lost stop codons, silent changes of two codons, the selenocysteine of a gene, and start codons other than ATG. In GTF files, the coding part now includes the stop codon, so the variants after it have the right names, such as `c.*1` where `c.*4` was.
- The review goes to each of the variants at one position, and a mark goes to the variant in view. Before, it went to the first one and skipped the others.
- The two alleles of a tandem repeat can differ by one copy. Without haplotypes, genie showed one allele for such a repeat before, and noisy reads often made a second one.
- **Phase by** finds the haplotype of a read from one phased SNV, and the two mates of a pair have the same haplotype. Before, most short reads stayed without one.
- The methylation lane shows 5mC first when the reads have it. Bases that the MM tag leaves out count as not modified, unless the tag says that they are unknown.
- A depth ratio shows the copy number of long reads in narrow and in wide views. Its segments also show a short gain or loss in the middle of a chromosome.
- **Splicing difference** counts each read or read pair one time at the sites of a junction. Before, the percent spliced in (PSI) of a skipped exon was wrong, and p was too small.
- **Observed/expected** of a cooler file counts the pairs of bins without a contact, as Juicer does. Before, far contacts were too pale.
- The gene files of UCSC, NCBI, Ensembl and GENCODE show only their transcripts, each with the name of its gene. The card shows the ID of the transcript, and the locus box finds it. Before, UTR lines, stop codons and whole contigs were features too.
- Bacterial genes in GFF3 and GTF files have their names, and each protein of a gene is a feature. The locus box finds a gene by its locus tag, such as `b0149`.
- A breakend shows its arc also when the file writes the name of the contig in capitals, as SnpEff does. The length of an insertion comes from the fields of nanomonsv and DELLY too.
- The LD of variants with missing calls is ready about 20 times faster.
- The B-allele frequency lane of a whole chromosome shows its bands. Before, it was a solid block.
- A track that genie must sort or index first keeps its place in the session and its links to other tracks.
- A card goes away when the view jumps to another place or when the track under it changes.
- The view of the whole genome shows the same kind of data for short and long chromosomes. The density of features is the mean of each pixel. Before, it was the highest value.
- A narrow title bar hides only the buttons without room. A narrow figure leaves out a scale bar without room beside the title.
- The hints of narrow panels start after the name of the lane, so the name does not cover them.
- An open menu takes the pointer from what is under it, so the tooltip of its button does not cover its first item. The genie menu is wide enough for its keys.
- The name of a row that does not fit in its track no longer shows through the track below.

## 0.4.0

genie shows isoforms, epialleles, LD, motif sites and the genomes of other species, and it designs primers. You can annotate the tracks, change the look and the keys in a settings window, and show genie in a web page.

### New tracks

- genie opens splice junction files as junction tracks, from STAR (`SJ.out.tab`) and from TopHat and regtools (junction BED files). Each junction is an arc in the color of its strand, higher and thicker for more reads. Its card shows the fields of the file, such as the multi-mapping reads and the splice motif.
- **View as pairs** in the read track menu puts the two mates of each pair on one row, with a line between them.
- **View mate** in the open card of a read shows the read and its mate side by side. The mate can also be on another chromosome.
- **Methylation difference** in the menu of a read track in groups compares the first two groups at each site. An example is haplotype 1 against haplotype 2. A bar goes up or down in percentage points, and a dot marks where Fisher's exact test gives p < 0.05.
- **DMR table** in the menu of a track with a methylation difference lists the differentially methylated regions (DMRs) in view. A DMR is a run of 3 or more CpGs that differ in the same direction with p < 0.05. The table gives its length, mean difference and smallest p-value. One CpG that misses does not split a DMR. Click a row to go there, or export the DMRs as a BED file.
- A bedMethyl track that compares with another bedMethyl track can show their **Methylation difference**. A track in a folder of the tracks panel stands for all the bedMethyl tracks of the folder, with their counts added at each site. An example is tumor samples against normal samples.
- An insertion of 10 bases or more in a read, as in long reads, shows its length in a purple box in every view. The read card of an insertion under the pointer shows its length, place and bases.
- **Isoforms** in the menu of a read track puts long RNA reads with the same splice junctions, in 5 bases or less, in one row. A row shows the exons of the isoform, its number of reads and a name. The name comes from the transcript with the same introns in a feature track in view, with its ID. Else it is the gene of the transcript with the most of its junctions and "novel", as "HNRNPA1 novel 1". A read that is a part of a longer isoform counts for it. The ends of the junctions first move to the introns of the transcripts in 20 bases or less. A row needs 2 reads or more and 1 % or more of the spliced reads in view. The line under the rows counts the other isoforms and the reads without a splice junction.
- **Isoform table** in the menu of a read track lists the isoforms in view under the tracks. The columns are the name, the kind, the place, the reads and their share, the exons and the length. The kinds are the classes of SQANTI (known, part of a known, new combination, new junction). **Show all** adds the isoforms with fewer reads. With groups of reads, as **Group by phase**, a column for each group gives its reads and their share. For two groups, Fisher's exact test finds the isoforms that one haplotype uses more. Click a row to go there, or click the name of a column to sort. **Export…** saves BED12, GTF or TSV.
- **Splicing difference** in the menu of a read track in groups compares the percent spliced in (PSI) of each junction. **Compare splicing with** does the same for two read tracks. The PSI of a junction counts among the junctions that share its start or its end, as LeafCutter and MAJIQ group them. An arc takes a color where Fisher's exact test gives p < 0.05 and the difference is 10 points or more. The **Splicing table** lists the junctions in view with the reads and the PSI of each side, and exports TSV or BED.
- genie opens GenBank and EMBL files. The sequence becomes the reference and the features a track. When the reference in view has the same records, only the track opens. Genes show as their transcripts with the CDS that fits them, and records take the names of NCBI (accession and version). Features keep the colors of SnapGene, ApE, Benchling and Artemis.
- **Design primers…** in the ruler and region menus designs PCR primers around the target, as Primer3 does. **Primers** in the open card of a variant does the same. The design uses the Tm by nearest neighbors, the GC content, the 3′ ends and complementarity, and keeps off the variants of open tracks. Each pair gets a check for other products up to 4 kb in the whole genome of a local reference. The dialog shows the 5 best pairs.
- **B-allele frequency** in the menu of a variant track shows a lane for one sample. The lane shows the fraction of the reads with an allele other than the reference allele, from AD or else VAF, AF or BAF. It shows the sites with a call and 10 reads or more. The lane also shows under the density of a wide view, up to a whole chromosome. So a gain or a loss of heterozygosity is easy to see.
- **Compare depth with** in the menu of a read track adds a depth ratio track. It shows the log2 ratio of the depths of two read files in bins, as tumor over normal, and the segments of one ratio. Wide views get the depths from the BAI or CRAI indexes alone, as goleft indexcov does. So a whole chromosome needs no reads, also on the web. Views of 1 Mb or less count the reads.
- **Review variants…** in the menu of a variant track opens a bar that goes from variant to variant with N and P. It marks each one true, false or not sure with T, F and U, with a note. The marks show in a strip over the sites, in the cards and in the variant table. Filters and **Next variant** can use them. Sessions and undo keep them. **Export…** saves a TSV file or a copy of the VCF file with REVIEW and REVIEW_NOTE.
- **LD** in the menu of a variant track shows the linkage disequilibrium (LD) of the pairs of variants in view as r², as Haploview does. The r² values make a triangle under the sites. They come from the genotypes of all samples or of a group of the samples, such as EUR. While a track shows its LD, the dots of GWAS tracks take the LocusZoom colors of their r² with the top dot. **Lead** in the card of a dot picks another lead.
- **Phase by** in the menu of a read track gives a haplotype to the reads without an HP tag. The haplotype comes from the phased SNVs of a sample of a variant track. The bases of a read with a quality of 20 or more vote in each phase set. A read needs 2 votes or more and twice the votes of the other haplotype. The sample is the sample with the name of the reads (SM), else the first sample. Then **Group by phase**, **Methylation difference** and the **DMR table** work for reads without HP tags. The haplotypes from the VCF take the names of the HP tags of the other reads. In a phase set where most reads with both disagree, genie swaps haplotype 1 and 2 of the VCF. Sessions keep the variant track and the sample.
- **Group by epiallele** in the menu of a read track puts reads with the same pattern of CpG methylation in rows, the most methylated first. The 2, 3 or 4 epialleles come from k-modes on the 5mC calls of the reads. The name of each epiallele gives its methylation, its reads of each haplotype with Fisher's exact test, and its cell types. The methylation lanes, the methylation difference and the DMR table compare the epialleles.
- The card of a tandem repeat gives the alleles of the long reads that span it. Repeats come from a TRGT or STRchive catalog, a BED of motifs, the Simple Repeats of UCSC or the new **Tandem repeats** reference track. The alleles are in copies of the motif, with a histogram, by haplotype or by length. **Group reads** in the card puts the reads in rows by allele.
- genie opens protein domain files as a track, from InterProScan (TSV output) and from `pfam_scan.pl`. Each domain goes on the coding exons of the transcripts in view whose protein ID or transcript ID it names. The protein must have the length of the coding part. The card of a variant names the domain of its protein change, as "in P53 (PF00870, aa 95-289)".
- **Cell types…** in the menu of a read track opens a table of the cells of single-cell data. Examples are the meta.data of Seurat and the obs of Scanpy. **Group by cell type** puts the reads in rows by the cell type of their barcode (CB or XC). **Coverage by cell type** shows the coverage per cell of each of the 12 largest cell types, on one scale, as Signac does. Barcodes find their cells also with a sample prefix or another suffix. Sessions keep the table and its column.
- genie opens the fragment files of single-cell ATAC-seq (`fragments.tsv.gz` of Cell Ranger ATAC) as a track of fragment coverage. It shows one lane of all fragments, or a lane for each cell type of a cell table.
- genie opens multiple alignments as species tracks, from bigMaf files of UCSC and from multiple alignment format (MAF) files up to 50 MB. A row for each species shows the bases that differ from the reference, the gaps and the insertions. In wide views, grays show how like the reference each species is. At first, a track shows up to 15 well-known species, from chimp to zebrafish. **Species…** in the track menu chooses others. The card gives the base, its place in the other assembly and the share of the same bases.
- genie opens motif files of MEME, JASPAR and HOMER. A dialog finds motifs by name or ID. The track shows the sites of the picked motifs on the two strands, as FIMO finds them. A site has an exact p-value under 0.0001 by default. The track menu changes the motifs and the threshold.
- **Reference tracks** in the sequence menu, the genie menu and the palette make tracks from the bases of the reference, without a file. **GC %** shows the GC content in windows of 5 to 1,000 bases, and **CpG islands** finds islands as UCSC does. **Repeats** shows the soft-masked bases. **Restriction sites…** shows the sites of 60 common enzymes or of typed sites, with the fragment lengths between the cuts in the cards.
- genie opens cooler files (`.cool` and `.mcool`) as Hi-C tracks, with their balancing weights as normalizations. It has its own reader of the HDF5 files that cooler writes.
- **Virtual 4C from here** in the menu of a Hi-C track adds a lane under the map. The lane shows the contacts of one place with each bin in view.
- A signal track can compare its values with another signal track. **Compare with** in the track menu shows the log2 ratio, the ratio or the difference at each pixel, for example ChIP over input.
- **BLAT a sequence…** sends bases, a read or the clipped part of a read to the BLAT server of UCSC with your UCSC API key. The alignments show in a list and as a track, and genie opens other PSL files too. Without a key, the dialog opens the same search on the UCSC page in your web browser.
- genie opens PAF files from minimap2, wfmash and other aligners. Each alignment shows on the reference in view with the name of its query, in blocks between the long deletions of its CIGAR. Its card shows the place on the query, the identity, MAPQ and the tags. genie sorts and indexes large PAF files in its cache.
- **Dot plot** in the menu of a PAF track shows its alignments in place of the tracks. The reference goes across and the queries go down. A forward alignment is a blue line, and a reverse alignment a vermillion line. Drag a box to zoom in, and put the pointer on a line to see its card. Click a line to show the alignment in the tracks. Back returns to the plot. **Color by identity** colors the lines from light to dark.
- **Ask gnomAD** in the open card of a variant on hg38 or hg19 shows its allele frequency in gnomAD (v4.1 or v2.1.1). It also shows the frequency of each genetic ancestry group, from the gnomAD API. The questions go to the gnomAD API only after you turn on **gnomAD** (also in Settings). Only the cards that you keep open ask, at most 8 times a minute.
- **Ask gnomAD** and **Ask GTEx** in the open card of a gene on a human genome show its constraint and its expression. gnomAD gives LOEUF, pLI, the missense Z score and the loss-of-function variants. GTEx v10 gives the median expression of 54 tissues in transcripts per million (TPM), with bars for the 8 highest. The name of the gene goes to a service only after you turn the service on, also in Settings. Only the cards that you keep open ask.
- **Synteny view** in the bar of the dot plot shows the targets in the top row and the queries in the bottom row. A band joins the two parts of each alignment. An inversion shows as a band that crosses over itself. Drag along a row to zoom in, and the other row shows the parts that align.
- A family variant track checks the calls of each child against its parents. The father and the mother come from the sample table, for example a PLINK `.ped` file. The field Inheritance shows the Mendelian errors and the de novo variants, and a frame shows around the call of the child. The track menu has **Only de novo variants** and **Only Mendelian errors**. genie checks X only for daughters.

### Tracks panel

- Ctrl+Shift+T or the list button shows the tracks panel at the left of the tracks. Each track has a row with an eye that hides or shows it. A field finds tracks by name, and a right-click opens the track menu. A hidden track does not show, and genie does not read its data. **Hide** in the track menu also hides a track.
- Folders group tracks in the panel: **Folder** in the track menu puts a track in a folder or makes a new one. A folder folds its rows, and its eye hides or shows all its tracks. Sessions keep hidden tracks and folders.
- Drag a row of the panel to change the order of the tracks, or of the folders. The panel shows the new order while you drag.

### Annotations

- The list of the regions is now the panel of the annotations. A region can have a color and a note. A region with a color shows through all tracks, in the window and in images. The pointer on its band shows the note. A search finds annotations by name, note or locus. BED files keep the colors, and sessions keep all of it.
- Tracks can have labels, which are texts, arrows and brackets. A bar has the tools, and the menu of a track adds a label at its place. You can drag a label and change its text and its color. Images show the labels, and sessions keep them.
- Reads and variants can have notes. The open card has a field for the note and squares for its color. A dot marks the read or the variant, and images also show the text of the note. The panel lists the notes, and sessions keep them.
- The track **My features** shows the features that you make. Draw a feature with the tool **Feature**, or copy one from its card on a different track. The open card changes its name, type, strand, parts, coding part, color and note. The annotations list the features, the locus bar finds them by name, and sessions keep them. **Export features…** in the track menu writes a GFF3 or BED file.
- The choice **Region bands** in the export dialog is now **Annotations**, for the regions, the labels and the notes.

### Undo

- Ctrl+Z (Cmd+Z on macOS) undoes the last work on tracks and annotations, for up to 100 steps. Ctrl+Y or Ctrl+Shift+Z does it again. Moves of the view stay with Back and Forward.

### Settings

- The gear button or Ctrl+, (Cmd+, on macOS) opens the new settings window. It has sections, and a search over all settings. Each setting and each section has a reset.
- **Use for new tracks** in the menu of a track makes new tracks of the same kind start with its look. The look has the rows, color, height, groups, filter and other choices of the menu. The settings window shows these choices for reads, genes, signals, variants and Hi-C.
- The settings have the heights of the read rows and of the coverage, and the share of other bases that colors the coverage. They also have the shortest insertions and deletions that show, and the widest view that loads reads, up to 500 kb.
- The settings have the accent color of the window and the colors of the bases. The bases show in colors that are safe for color-blind people, as in IGV, or in colors of your own. Images that you export have the same colors.
- The settings have the size of the labels and of the text on the ruler. The names of the tracks show on the tracks, in a column at their left, or only under the pointer.
- The settings turn the chromosome band, the ruler, the tips and the cards under the pointer on and off. They can also show lines through the tracks. The lines stand at the positions of the ruler and at the middle of the view. They also set the delay of the cards and the number of their fields.
- The positions on the screen can count from 0, as in BED files. Sessions, saved tables and the commands of other programs still count from 1.
- The settings choose what the mouse does on the tracks. The wheel scrolls or zooms, and a drag moves the view or zooms to a range. Ctrl (Cmd on macOS) gives the other action, so Ctrl and a drag on the tracks zooms to a range. The speed of the zoom is a setting too.
- **Export…** in the settings saves all settings in one text file, and **Import…** takes them on another computer. The file has no recent files, no hubs and no keys of web services.
- Each command can have your own keys. The section **Keys** of the settings shows all commands with their keys. Click keys to change them, or add more. Commands that had no keys can get some, such as the whole genome, the grid lines and the theme. The menus, the tips and the list of F1 show your keys.
- The settings choose what genie opens at the start, which is the start view, the last session or a genome. The cache can have a limit in GB and a folder of your own, for example on another drive. You can also set the number of requests to one server at one time.

### Genomes

- **Other NCBI assemblies…** in the start view and **NCBI assembly…** in the genome menu find an assembly of UCSC GenArk. Type its species, its common name or its accession. genie then opens its hub and its genome. Open URL and Open a track hub also take an accession such as `GCF_016699485.2`. Outdated assemblies come last.
- The genome of an assembly hub opens with the contig sizes of its `chromSizes` file. So a 2bit file on the web no longer needs one request for each contig. Sessions keep the sizes file.

### Files on the web

- genie sends at most 4 requests at one time to one server, and reads near parts of a file in one request. So servers do not take it for an attack. A busy server (HTTP 429 or 503) gets the request again after the wait that it asks for.
- Messages and logs do not show the keys, tokens and signatures in web addresses.

### Images

- Ctrl+E opens the export dialog. It gives the image a title, a scale bar and the regions in view as gray bands with their names. The session keeps the title and the settings.
- `genie snapshot` gives each image the name of its region as the title.

### Web viewer

- The web viewer shows the page of genie in a web page, such as an HTML page of a Quarto book. It has the ruler, the sequence, and BED and VCF tracks in the look of the app. The data goes in the page, so the page works without a server. It also works from a file on your computer and from a zip file.
- The viewer moves, zooms and shows cards as the app does. The track menu and the menus of the fields in kept cards set the mode, colors, filter and labels of a track. They also group, sort and color the samples of a VCF track.
- The export dialog writes the view in one JSON file for the web viewer, the Quarto extension and `genie image`. The file has the bases, the features and the variants in view. It also has the look of each track, the sample table and the annotations. The command is now **Export view**.
- The viewer shows regions, labels and the notes on variants, as the app does. A BED track can name its columns after the twelfth.
- VCF tracks show their breakends (BND) as arcs above their sites, as in the app. A breakend to another chromosome gives a stub, and an arc or a stub gives the card of its breakend.
- `genie image` draws the page of a viewer in an SVG or PNG file. So the images in the PDF of a book look the same as the web page.
- The genie extension for Quarto shows a viewer with one shortcode, `{{< genie brca1.json >}}`. In a PDF, it puts the image from `genie-cli image` in its place.
- Each release has the scripts of the viewer and the extension, with their SHA-256 checksums.

### Website

- A tutorial shows the main work in ten short clips of genie with real data. The clips open a genome, go to a gene, compare loci, add tracks, and move and zoom. They also open reads from the web, read cards, change a track, find a sequence and save the work.
- The manual has the full guide on pages with a search box. Other pages list all keys and mouse actions, the changes of each version, example sessions with public data, and answers to common questions.
- The home page shows the main features with real data, and the download button offers the package for your system.
- The pages load less. The fonts are about ten times smaller, and the clips play only while they are on the screen.

### Fixes

- The background of a label covers the letters of the bases and the numbers under it, in the app and in PNG images. Before, these letters showed through the label, as through the name of the **Sequence** track in an image.
- Bars that meet, as in the coverage of reads, have no light lines between them in PNG and SVG images and in the web viewer. Before, the lines showed where a base was a little wider than a pixel.
- A name or a text that is wider than its lane stays on one line in the app and in PNG images. The edges of the lane cut it, as in SVG images and the web viewer. Before, a long name of a feature broke into two lines, and the next lane cut the second line.
- The colors of a Hi-C map come from the contacts 2 bins or more from the diagonal. So far contacts show also when the diagonal is much higher. **Full color at** in the track menu takes a count of your own, and sessions keep it.
- A 2bit file on the web opens with the contig sizes of the `.chrom.sizes` file beside it, as at UCSC. Before, genie read the length of each contig from the 2bit file: about 10 MB in 100 requests for hg38.
- A feature track shows at most 100 rows. An expanded track with more rows shows squished, and a line counts the other rows, as "242 more rows · zoom in or filter". Before, a dense track, such as the JASPAR track of UCSC, could be thousands of points tall.
- A filter rule in a session file can name an INFO key of a VCF track, for example `least = EUR_AF: 0.05`. Before, genie looked only for the label of the field, so such a rule hid all variants.
- A menu that is taller than the window scrolls. Before, the items at its bottom, such as **Remove**, could be out of the window.
- **View mate** of a spliced read, as in RNA-seq, shows the start of the read and the start of its mate. Before, genie used the length of the read with its introns, so the panels could show an intron and miss the mate.
- A tall read track stops at the top of the variant table or the DMR table. Before, its reads could show over the table.
- The menu of a track knows the base under the pointer also when the tracks panel is open. Before, **Sort by base** and **Virtual 4C from here** took a base too far to the right.
- In a narrow window, a locus box with more than one locus keeps the window buttons in the window. Before, the buttons could go out of view.
- In the narrowest window, the title bar hides the buttons that the genie menu also has: save, export, help, settings and the whole genome. Before, the bar was wider than the window, and the buttons at its right were out of view.
- A Hi-C map of a whole chromosome is bright. The colors follow a curve when the contacts of near bins are much higher than the others. The curve gives the middle count a fifth of the full color. Before, only the diagonal had color. Views of 10 Mb and less keep almost the same colors.
- genie reads CRAM files with empty blocks that name a codec, as the 1000 Genomes files for GRCh38 have. Before, they gave the message "A CRAM block is not valid".
- genie compares the CRC32 of each part of a CRAM file with its data, as samtools does. So a damaged file gives an error in place of wrong reads. The blocks of a slice take 1 GB of memory or less, and so do its reads. Before, a damaged file could take all the memory of the computer.
- The track menus of interaction, Hi-C, copy number and table tracks have the correct height. Before, genie made space for items that these menus do not have. So a menu near the bottom of the window could move up too far.
- In a bigBed card, each item of a list keeps its place, and an item without a value (empty, `-inf` or `nan`) shows as –. Before, the card did not show empty items, so the alleles of dbSNP did not agree with the frequencies, and the card showed `-inf`.
- A bigBed card shows the term of a Sequence Ontology number, for example `5_prime_UTR_variant (SO:0001623)` for 1623 in dbSNP. The card does not show 0, which is no term.
- An SVG image of the whole genome gives each chromosome its width, as the view does. Before, all chromosomes had the same width. Images of the whole genome show the name of each chromosome, as the view does, and not a ruler.

## 0.3.1

The check for updates works again.

### Fixes

- genie reads the answer of GitHub also when it is long. Before, the check for updates said that the answer "is not valid".

## 0.3.0

genie shows methylation, structural variants, Hi-C maps, Sashimi plots and GWAS results. It opens CRAM, BCF, track hubs and files in cloud buckets, and it lifts tracks to another assembly.

### Methylation

- When **Color by modification** is on, a lane above the reads shows the share of modified reads at each site. Grouped reads get a lane for each group, for example one for each haplotype.
- At a CpG, genie adds the calls of the two strands together.
- The read track menu selects the modification of the lane, for example 5mC or 5hmC.
- genie opens bedMethyl files from modkit as signal tracks that show the percent of modified reads. The track menu selects the modification and joins or separates the two strands of each CpG. The card of a site shows its counts.

### Easier to use

- Click the genie logo for a menu: Open file, Open URL, Recent, Save session, Export image, Keys and mouse, and Settings. Ctrl+O (Cmd+O on macOS) opens a file.
- Ctrl+K (Cmd+K on macOS) opens a palette. Type words in any order to find an action, a track item or a recent file, then push Enter.
- The ? button and F1 show all keys and mouse actions.
- Buttons next to the locus box zoom out, zoom in and show the whole chromosome.
- Put the pointer on a track to see a button for its menu and a button that removes it.
- **Track settings…** in the track menu shows all settings of the track in one dialog. Each change shows at once.
- Menu items show their keys, for example "Next feature Ctrl+F".
- A strip under the ruler shows tips until you close it.
- The logo has one strand in green and purple bases.

### Find a sequence

- Ctrl+Shift+F (Cmd+Shift+F on macOS) opens a find bar. Type bases, for example a primer, with IUPAC codes if necessary. A lane under the ruler shows the matches on the two strands.
- Allow 1, 2 or 3 mismatches to also find near matches. The card of a match shows its strand and its wrong bases.
- Enter and Shift+Enter go to the next and the previous match. Past the view, genie reads the reference 20 Mb at a time.

### Filters

- Next feature and Previous feature (Ctrl+F and Ctrl+B) skip the features and variants that the filter hides.
- For a number in a card, type your own limit in the menu, then click At least or At most.
- If you type a name that a filter hides, genie goes to it and a note says so.
- A filtered bigBed track wider than 10 Mb shows the density of the features that the filter keeps. The data in view must be 16 MB or less.
- A click inside a menu does not close the menu.

### CRAM

- genie opens CRAM 3.0 and 3.1 files as read tracks, with gzip, rANS and rANS Nx16 compression. It decodes the reads with the reference that is open, and checks the MD5 of each part of the file against that reference.
- A CRAM file without its `.crai` index gets one in the cache folder.

### Track hubs

- genie opens UCSC track hubs from the web or from your computer. Use the tracks button, the genie menu, the palette or Open URL. A dialog shows the tracks of the open genome in their groups. Type words to find a track. Click a track to add or remove it.
- genie adds bigBed, bigWig and the other UCSC big formats, `bam`, `cram` and `vcfTabix` tracks, with the type and the index that the hub gives.
- If the hub has no tracks for the open genome, the dialog lists its genomes. A click opens the genome, also the 2bit sequence of an assembly hub, and then shows the tracks of the hub.
- Sessions keep their hubs. The tracks button lists the hubs that you opened last.
- The tracks button is on for all genomes and reference files.

### Interaction tracks

- genie opens bigInteract and BEDPE files as interaction tracks. Each link is an arc between its two ends. Longer links rise higher, and links with a larger value have a thicker line.
- Arcs with an end outside the view go past the edge. A link to another chromosome shows as a stub.
- The card of a link shows its two ends, the distance, the value and the other fields. BEDPE header lines name the fields.
- The arcs use the colors of the file, or the track color.
- genie opens the loop lists of Juicer and HiCCUPS (`.txt`, also compressed and on the web). The header line names all fields, and the `color` column gives the color of each arc.
- genie opens bigInteract files with the older names of the ends (`region1` and `region2`).

### Copy number

- genie opens copy number segment files as heatmap tracks. The files are SEG files (as from TCGA, DNAcopy or GISTIC), CNVkit `.cns` and `.cnr` files, and GATK ModelSegments `.seg` files.
- Each sample has a row. A loss is blue, a gain vermillion, and a value near 0 light gray. The full colors start at a log2 value of ±1.5. The track menu sets a different range.
- Up to 20 samples show their names. More samples get thinner rows, down to 1 px.
- The card of a segment shows its sample, length, markers and value.

### Updates

- At start, genie asks GitHub for the newest release, at most once a day. A notice with a **Download** button opens the release page when a newer version exists.
- **Check for updates…** in the genie menu and the palette, and **Check now** in the settings, check at once. The settings show the version and the result, and turn the checks at start off.

### Read tags and filters

- Read cards list MAPQ, the insert size of a pair and the small tags of the read as fields. Click a field to keep or hide reads by its value, or to keep reads with at least or at most a number.
- **Group by this tag** groups the reads by the value of any tag, for example CB or PS, with up to 30 groups. **Color by this tag** gives the 5 most common values the track colors.
- The read track menu hides reads under MAPQ 1, 10, 20 or 30, and shows secondary, supplementary and QC-failed reads on request. Sessions keep these settings.

### Whole genome

- Type `All` in the locus box, or click the new button right of the zoom buttons, to see all main chromosomes side by side. Each chromosome is as wide as its share of the genome.
- Signal, copy number, feature and variant tracks show their data or density on one scale for all chromosomes.
- Click a chromosome to show it, or drag across a part to show that region. Back, forward and sessions keep the whole-genome view.

### Densities

- Variant tracks wider than 1 Mb and feature tracks wider than 10 Mb show the number of variants or features per Mb. Before, they asked you to zoom in.
- For a file with a tabix or CSI index from htslib, genie estimates the density from the index alone. Large files on the web also get their density from the index.

### Protein changes

- A variant card shows the change of the variant on the transcripts of the open feature tracks. The change is in HGVS notation, for example "BRCA1 p.Arg1699Trp · c.5095C>T".
- genie names substitutions, new stop codons, frameshifts, and deletions and insertions that keep the frame. A variant near an exon edge shows "splice site". A variant out of the coding sequence shows its place and its c. position. Examples are "5′ UTR · c.-14G>A" and "intron · c.92+5G>A".
- A deletion of whole exons shows "exon deletion", and a deletion of the whole transcript shows "transcript deletion".
- As HGVS asks, genie moves an insertion or a deletion in a repeat to the 3′ end of the transcript. An insertion of the bases before it is a duplication, for example "c.417dup" or "p.Lys2dup".
- A change of the stop codon shows the extension, for example "p.Ter148GluextTer?". An allele with unknown bases (N) shows "p.?".
- The card shows up to 3 transcripts, with the protein changes first, and the number of the other transcripts.

### Sample groups

- genie opens sample tables. These are tab or comma separated files with a header line and the `.panel` files of the 1000 Genomes Project. IGV sample information files and PLINK `.fam` and `.ped` files also open. One table applies to all variant and copy number tracks of the session.
- Genotype and copy number cards show the fields of their sample. Click a field to group, sort or color the rows by it. A group has a band with its value and its number of samples. A strip at the left of each row shows the 8 most common values in 8 colors. For numbers, the strip is a ramp from gray to blue.
- While a field groups a variant track, the card of a site shows the allele frequency of each group. An example is "EUR · AF 0.12 · 1,006 alleles".
- The track menu and the palette turn the fields on and off. Sessions keep the table and the fields of each track.
- genie opens clinical files from cBioPortal as sample tables, with the names of their first line. Values such as `[Not Available]` count as missing.
- genie reads the first lines of a `.txt` file to know if it is a track hub, a loop list or a sample table. It does so also for a file on the web.

### Primer pairs

- **Primers** in the find bar finds the PCR products of a forward and a reverse primer on the two strands. A product is up to 4,000 bp long. The 5 bases at the 3′ end of each primer must match.
- In the lane, a product is a line with a block for each primer. Enter goes to the next product, and its card shows its length, strand, mismatches and primers.

### Sashimi plots

- **Sashimi plot** in the menu of a read track shows its coverage as an area. Its splice junctions are arcs above and below the area, each with its number of reads.
- **Arcs ≥** hides the junctions with fewer reads. **Shared scale** gives the Sashimi plots of more than one sample one range. Export image saves the plots as PNG or SVG.

### Variant table

- **Variant table** in the menu of a variant track shows its variants in view in a table under the tracks. Each field is a column, for example the alleles, the counts of the calls, Quality, Filter, the annotations and the INFO fields.
- Click a column name to sort the rows, type to find rows, and click a row to go to its variant. **Export TSV** saves the rows.

### Liftover

- **Lift over…** in the track menu moves the data of a track from a different assembly to the assembly in view. It uses a UCSC chain file, for example `hg19ToHg38.over.chain.gz`. It works for feature, variant, signal, interaction, copy number, table and GWAS tracks.
- Features keep their exons and coding parts. On a chain to the opposite strand, features change strand and variants show the reverse complement of their alleles.
- The locus box finds the names of a lifted track at their new places. Sessions keep the chain file of each track. **Remove lift** shows the data at its own places again.
- **Lift…** under the region list moves the regions from a different assembly to the assembly in view.

### GWAS tracks

- genie opens GWAS summary statistics as Manhattan plots, from the GWAS Catalog, PLINK 2, REGENIE, SAIGE and BOLT-LMM. genie knows them by their header line or by their names (`.glm.*`, `.regenie`).
- A dot shows the -log10 p of each variant. A line marks 5×10⁻⁸, and the dots over it are vermillion. The whole-genome view shows all chromosomes, with a lighter color for every second one.
- The card of a dot shows its row, for example its rsID, alleles, beta and p-value.
- genie reads only the part in view of a file with a tabix index. It reads all of a file without an index, up to 1 GB.

### Table tracks

- genie opens tab-separated tables with a tabix index as table tracks, for example the CADD scores. The header line names the columns.
- A table track shows a column of numbers as a signal, at first the last one. The track menu selects a different column, or shows the rows as features with all their columns in the card. Sessions keep the choice.

### BCF files

- genie opens BCF files, the binary VCF files of bcftools, with their CSI index, from your computer and from the web. They have all the features of VCF tracks: genotypes, cards, filters, annotations, structural variants, densities from the index and sample groups.
- A BCF file without an index opens if it is 50 MB or less.

### Hi-C contact maps

- genie opens the `.hic` files of Juicer (versions 6 to 9) as Hi-C tracks, also from the web and from track hubs (type `hic`). The contacts show as a triangle over the diagonal, from light gray to vermillion.
- The size of the bins follows the zoom. genie reads only the blocks of the matrix that the view needs.
- The track menu selects the normalization of the file (for example KR or SCALE, or none) and observed/expected ratios in blue and vermillion. Sessions keep both.
- The card of a contact shows its two bins, their distance, the value and the normalization.

### Structural variants

- Structural variants show over their full length in the colors of their type. Deletions are dark gray, duplications vermillion, inversions green and insertions purple. genie finds them by SVTYPE, by symbolic alleles such as `<DEL>`, and by breakends.
- Lines with ends show the confidence intervals of the start and the end (CIPOS and CIEND).
- Breakends (BND) are arcs to their other ends in a lane above the sites, or stubs when the other end is on another chromosome.
- genie finds the other end of a breakend in its alternate allele. It also finds it in CHR2 with POS2, END2 or END, as gnomAD-SV and other callers write it. A breakend takes one base, also when its END is on the other side. CTX translocations are breakends too.
- Complex rearrangements, such as the CPX records of gnomAD-SV, show over their full length. Their card says "Complex rearrangement".
- The card says the type, the length, the other end of a breakend and if the call is imprecise. An example is "Deletion · 2,345 bp · imprecise".

### Variant annotations

- Variant cards show the annotations of Ensembl VEP (`CSQ`), SnpEff (`ANN`) and `bcftools csq` (`BCSQ`). A card shows the 3 most severe, and the number of the others. Each line has the gene, consequence, impact and HGVS changes.
- The fields Consequence, Impact, Gene and Biotype list the values of all annotations of a variant. Click a value to keep or hide the variants with it, for example to keep only HIGH.
- The other columns of the first annotation show as fields, for example `CSQ SIFT` and `CSQ PolyPhen`.
- The annotations do not count in the 400 characters of INFO that genie keeps, so long annotations do not push out the other INFO fields.

### Cloud addresses

- genie opens files in public buckets of Amazon S3 and Google Cloud Storage from their `s3://` and `gs://` addresses. Examples are the 1000 Genomes data on AWS and the gnomAD data on Google Cloud. The addresses work in Open URL, in track hubs, in sessions and on the command line.
- If a bucket is not public, the message explains that genie reads only public buckets.

### Packages

- The Windows installer and the macOS disk image do not ask you to accept the license. The packages contain the license as the file LICENSE.txt.

### Fixes

- A card breaks a word that is too long for one line, for example a long variant name. Before, the word went past the edge of the card.
- The Open dialog lists copy number files (`.seg`, `.cns`, `.cnr`) and BEDPE files with the tracks.
- For a genome on the web, genie reads only the repeat masks of the 2bit file near the view. Before, the first bases of each human chromosome read 2 to 3.5 MB of masks.
- A track that loads while you zoom in loads again for the new view. Before, a feature track could keep the density of the wide view.
- If two INFO descriptions give the same short label, the variant card shows the INFO IDs, for example `AF_EUR` and `AF_EUR_unrel`.
- Old bigBed files without a count of BED fields open. Before, they failed with "A number is not valid".
- The names of files on the web show their escaped characters, for example `+` for `%2B`.
- The message for a file that genie cannot open lists all track types.
- genie checks the CRC of each block of a file compressed with bgzip. A damaged block gives an error. Before, a damaged BAM file could give wrong reads. genie could also stop for minutes on a damaged read with a long CIGAR.
- genie rejects a BAM read whose CIGAR does not fit the length of its bases, as htslib does.
- A test gives cut and damaged copies of all test files to all readers. Each reader must give an error or data, and must not stop or hang.
- A file that stops before the end of its data gives the message "The file stops before the end of its data. Make sure that the file is complete." Before, the message was "failed to fill whole buffer".
- The card of a variant with no ID shows its change once, as its title. Before, the change was also the first line of the card.

## 0.2.0

genie opens track files as they come, also when they have no index or are not sorted.

### Files without an index

- genie opens track files that have no index. It makes the index in its cache folder for BAM files, and for VCF, BED, GFF3, GTF and bedGraph files compressed with bgzip.
- Plain and gzip track files of any size open. genie makes a copy compressed with bgzip, and it sorts files that are not sorted by position, for example GTF files from GENCODE or Ensembl.
- Track files on the web that have no index download into the cache folder, up to 1 GB. A stopped download continues from where it stopped.
- While genie prepares a file, the track shows the progress. Click × on the track to stop.
- The settings panel shows the space that the copies and indexes use. **Clear** removes them.

## 0.1.1

Fixes for Windows and the Linux AppImage.

- Windows: genie starts on computers that do not have the Visual C++ Redistributable. genie.exe now contains the C runtime.
- Windows: genie opens without a console window.
- Windows: the Start menu entry, the desktop shortcut and `.genie` files show the genie icon.
- Windows: `genie-cli.exe`, in the same folder as genie.exe, runs commands in a terminal, for example `genie-cli snapshot work.genie regions.bed pictures`.
- Linux: the AppImage finds files from the folder that you run it in, for example in `./genie-0.1.1-linux-x86_64.AppImage snapshot work.genie regions.bed pictures`.
- Before each release, the release workflow installs or opens each package and makes images with it.

## 0.1.0

The first release of genie, a genome browser for Windows, macOS and Linux.

### Genomes and files

- Ten genomes from the UCSC Genome Browser: human (hg38, hg19, T2T), mouse (mm39, mm10), rat, zebrafish, fly, worm and yeast. Each genome opens with its genes and its chromosome bands. **Use offline** keeps a genome on your computer.
- genie reads FASTA (also bgzip) and 2bit sequences, BED, GFF3, GTF and bigBed features, BAM reads, VCF variants, and bigWig and bedGraph signals.
- Files on your computer and on web servers. genie reads only the parts of a file that the view needs.
- A list of public UCSC tracks for each genome, for example MANE, GENCODE, ClinVar, dbSNP, phyloP and ENCODE cCREs.

### Tracks

- Put the pointer on a feature, a read or a variant to see its data and the fields of its file. Click a field to filter the track or to label the features with it.
- Read tracks show coverage, mismatches and colors for unusual pairs. Reads can sort and group by phase or strand. Split reads show their other parts, and reads that are placed in more than one spot have a light color.
- RNA-seq reads show an arc for each splice junction, with its number of reads and its strand.
- Long reads show colors for base modifications such as 5mC and 5hmC, from the MM and ML tags.
- Variant tracks show sites in the colors of their bases and a row of genotypes for each sample.
- Signal tracks show bars or lines with a fixed or shared range, and two or more signal tracks can share one lane.

### Navigation

- Type a locus, a gene name or a variant ID. Go back and forward through your jumps.
- Keep regions in a list, and import or export them as BED files.
- Show two to four loci side by side.

### Images and automation

- Save the view as a PNG or an SVG image. Copy the locus, the sequence or a card.
- Save and open sessions. genie keeps your last session.
- `genie snapshot` makes one image for each region of a BED file, without a window.
- Other programs can control genie with IGV batch commands on port 60151.

### Packages

- A Windows installer, a macOS disk image for Apple silicon and Intel, and a Linux AppImage and .deb package.
- The packages are not signed. The README explains how to open genie the first time.
