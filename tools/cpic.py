"""Writes the table of alleles that genie has from CPIC.

CPIC defines the alleles of a gene by their bases at places of GRCh38. The table has the changes
of each allele against hg38 and against hg19, as a VCF file writes them. The bases come from the
genomes of UCSC. The script prints the places where a genome does not have the bases that CPIC
calls the reference, and the places where hg19 has other bases next to the place. It stops when a
record has a form that it does not know.

The table has only genes that PharmVar does not have. CPIC gives its content to the public domain,
with CC0 1.0: https://www.clinpgx.org/page/dataUsagePolicy

Run it from the root of the repository to take the newest definitions:

    python tools/cpic.py
"""

import gzip
import json
import re
import urllib.request
from collections import defaultdict
from pathlib import Path

GENES = "ABCG2 CACNA1S CFTR G6PD IFNL3 MT-RNR1 RYR1 TPMT UGT1A1 VKORC1".split()
API = "https://api.cpicpgx.org/v1"
BASES = "https://api.genome.ucsc.edu/getData/sequence?genome={};chrom={};start={};end={}"
CHAIN = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz"
OUTPUT = Path("crates/genie-formats/data/cpic.tsv")
# CPIC gives F508C as T>C, which makes serine. Cysteine needs T>G, as dbSNP has it in rs74571530.
WRONG = {("CFTR", "g.117559594T>C"): ("g.117559594T>G", {"C": "G"})}
# The bases around a place that must be the same in both genomes, and the bases to move a change.
FLANK, MARGIN = 10, 500


def get(url: str) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "genie"})
    with urllib.request.urlopen(request, timeout=60) as answer:
        return answer.read()


def cpic(table: str, query: str) -> list[dict]:
    return json.loads(get(f"{API}/{table}?{query}"))


class Lift:
    """The places of hg38 on the forward strand of the same chromosome of hg19."""

    def __init__(self) -> None:
        self.blocks = defaultdict(list)
        for chain in gzip.decompress(get(CHAIN)).decode().split("chain ")[1:]:
            head, *lines = chain.strip().split("\n")
            _, name, _, _, start, _, other, _, strand, other_start, *_ = head.split()
            if name != other or strand != "+":
                continue
            here, there = int(start), int(other_start)
            for line in lines:
                size, *gaps = map(int, line.split())
                self.blocks[name].append((here, here + size, there - here))
                here, there = here + size + sum(gaps[:1]), there + size + sum(gaps[1:])

    def place(self, chrom: str, place: int) -> int:
        # hg19 has the mitochondrial sequence of hg38 under the name chrMT.
        if chrom == "chrM":
            return place
        moves = {move for start, end, move in self.blocks[chrom] if start <= place < end}
        if len(moves) != 1:
            raise SystemExit(f"{chrom}:{place + 1} has {len(moves)} places in hg19")
        return place + moves.pop()


class Genome:
    """The bases of a genome around the places of a gene."""

    def __init__(self, name: str, chrom: str, places: list[int]) -> None:
        self.start = max(0, min(places) - MARGIN)
        end = max(places) + MARGIN
        answer = json.loads(get(BASES.format(name, chrom, self.start, end)))
        self.bases = answer["dna"].upper()

    def text(self, start: int, end: int) -> str:
        return self.bases[start - self.start : end - self.start]

    def change(self, start: int, end: int, bases: str) -> tuple[int, str, str] | None:
        """The change that puts bases at a place, as far left as possible, from 1."""
        old = self.text(start, end)
        if old == bases:
            return None
        while old and bases and old[-1] == bases[-1]:
            old, bases = old[:-1], bases[:-1]
        while old and bases and old[0] == bases[0]:
            old, bases, start = old[1:], bases[1:], start + 1
        while not old or not bases:
            before = self.text(start - 1, start)
            old, bases, start = before + old, before + bases, start - 1
            if old[-1] != bases[-1]:
                break
            old, bases = old[:-1], bases[:-1]
        return start + 1, old, bases


def site(text: str) -> tuple[int, int, str]:
    """The start and the end of a place of CPIC, from 0, and its repeat unit if it has one."""
    if found := re.fullmatch(r"g\.(\d+)([ACGT]+)\[\d+\](; ?g\.\1\2\[\d+\])*", text):
        return int(found[1]) - 1, int(found[1]) - 1, found[2]
    if found := re.fullmatch(r"g\.(\d+)_(\d+)ins[ACGT]+", text):
        return int(found[1]), int(found[1]), ""
    spans = set()
    for part in re.split(r"; ?", text):
        found = re.fullmatch(
            r"[gm]\.(\d+)(?:_(\d+))?(?:[ACGT]>[ACGT]|del[ACGT]*(?:ins(?:[ACGT]+|C\(n\)))?)", part
        )
        if not found:
            raise SystemExit(f"unknown place {text!r}")
        spans.add((int(found[1]) - 1, int(found[2] or found[1])))
    if len(spans) != 1:
        raise SystemExit(f"more than one place in {text!r}")
    return (*spans.pop(), "")


def values(text: str, is_changed: bool) -> list[str]:
    """The bases that an allele can have at a place. CPIC writes `delTT` for the reference of a
    place where another allele has `insAA`, and it is then the reference with the bases TT."""
    found = []
    for part in re.split(r"; ?", text):
        if re.fullmatch("[ACGT]+", part):
            found.append(part)
        elif repeat := re.fullmatch(r"([ACGT]+)\((\d+)\)", part):
            found.append(repeat[1] * int(repeat[2]))
        elif inserted := re.fullmatch(r"(?:del)?ins([ACGT]+)", part):
            found.append(inserted[1])
        elif removed := re.fullmatch("del([ACGT]*)", part):
            found.append("" if is_changed else removed[1])
        else:
            raise SystemExit(f"unknown bases {text!r}")
    return found


def correct(alleles: dict[str, list[dict]]) -> list[str]:
    """Corrects the definitions that are wrong in CPIC, and gives a line about each one. It stops
    when CPIC no longer has the fault, so that the correction can go."""
    notes = []
    for (symbol, wrong), (right, bases) in WRONG.items():
        found = [
            value
            for allele in alleles[symbol]
            for value in allele["allele_location_value"]
            if value["sequence_location"]["chromosomelocation"] == wrong
        ]
        if not found:
            raise SystemExit(f"CPIC does not have {symbol} {wrong} any more")
        for value in found:
            value["sequence_location"]["chromosomelocation"] = right
            value["variantallele"] = bases.get(value["variantallele"], value["variantallele"])
        notes.append(f"# corrected: {symbol} {right}, which is {wrong} in CPIC")
    return notes


def natural(name: str) -> list:
    parts = re.split(r"(\d+)", name)
    return [(0, int(part), "") if part.isdigit() else (1, 0, part) for part in parts if part]


def rows(symbol: str, chrom: str, alleles: list[dict], functions: dict, lift: Lift) -> list[str]:
    places = {
        value["sequence_location"]["id"]: value["sequence_location"]["chromosomelocation"]
        for allele in alleles
        for value in allele["allele_location_value"]
    }
    # CPIC writes `p.Y437Y` for a codon that keeps its amino acid, and `splicing defect` for a
    # change that breaks the splicing. The first one gets the mark of a silent change.
    silent = {
        value["sequence_location"]["id"]
        for allele in alleles
        for value in allele["allele_location_value"]
        if re.fullmatch(r"p\.([A-Z])\d+\1", value["sequence_location"]["proteinlocation"] or "")
    }
    sites = {number: site(text) for number, text in places.items()}
    given = {
        allele["name"]: {
            value["sequence_location"]["id"]: values(
                value["variantallele"], not allele["matchesreferencesequence"]
            )
            for value in allele["allele_location_value"]
        }
        for allele in alleles
    }
    [reference] = [allele["name"] for allele in alleles if allele["matchesreferencesequence"]]
    if given[reference].keys() != sites.keys():
        raise SystemExit(f"{symbol} {reference} does not have all places")
    starts = [start for start, _, _ in sites.values()] + [end for _, end, _ in sites.values()]
    newer = Genome("hg38", chrom, starts)
    other = "chrMT" if chrom == "chrM" else chrom
    older = Genome("hg19", other, [lift.place(chrom, start) for start in starts])
    spans = {}
    for number, (start, end, unit) in sites.items():
        before, after = lift.place(chrom, start - 1) + 1, lift.place(chrom, end)
        if unit:
            end = start + len(re.match(f"(?:{unit})*", newer.text(start, start + MARGIN))[0])
            after = before + len(re.match(f"(?:{unit})*", older.text(before, before + MARGIN))[0])
        same = newer.text(start - FLANK, start) == older.text(before - FLANK, before)
        if not same or newer.text(end, end + FLANK) != older.text(after, after + FLANK):
            print(f"{symbol} {places[number]}: hg19 has other bases next to {before + 1}")
        [base] = given[reference][number]
        for name, genome, (first, last) in (
            ("hg38", newer, (start, end)),
            ("hg19", older, (before, after)),
        ):
            if genome.text(first, last) != base:
                print(f"{symbol} {places[number]}: {name} has {genome.text(first, last)!r}, not {base!r}")
        spans[number] = ((start, end), (before, after))
    lines = []
    for allele in sorted(alleles, key=lambda one: (one["name"] != reference, natural(one["name"]))):
        name = allele["name"]
        forms = [{**given[reference], **given[name]}]
        for number in sites:
            forms = [{**form, number: [one]} for form in forms for one in form[number]]
        for form in forms:
            cells = []
            for which, (genome, contig) in enumerate(((newer, chrom), (older, other))):
                changes = sorted(
                    (*change, "=" if number in silent else "")
                    for number, [bases] in form.items()
                    if (change := genome.change(*spans[number][which], bases))
                )
                bare = contig.removeprefix("chr")
                texts = [f"{bare}-{place}-{old}-{new}{mark}" for place, old, new, mark in changes]
                if allele["structuralvariation"]:
                    cells.append("structure")
                elif name != reference and not given[name]:
                    # CPIC keeps the name of an allele that is now a part of another one.
                    cells.append(".")
                else:
                    cells.append(",".join(texts) or "=")
            lines.append("\t".join([symbol, name, functions.get((symbol, name)) or "", *cells]))
    return lines


def main() -> None:
    wanted = f"in.({','.join(GENES)})"
    chroms = {row["symbol"]: row["chr"] for row in cpic("gene", f"select=symbol,chr&symbol={wanted}")}
    functions = {
        (row["genesymbol"], row["name"]): row["clinicalfunctionalstatus"]
        for row in cpic("allele", f"select=genesymbol,name,clinicalfunctionalstatus&genesymbol={wanted}")
    }
    place = "sequence_location(id,chromosomelocation,proteinlocation)"
    fields = "genesymbol,name,matchesreferencesequence,structuralvariation"
    query = f"select={fields},allele_location_value(variantallele,{place})&genesymbol={wanted}"
    alleles = defaultdict(list)
    for row in cpic("allele_definition", query):
        alleles[row["genesymbol"]].append(row)
    [newest] = cpic("change_log", "select=date,deployedrelease&order=date.desc&limit=1")
    notes = correct(alleles)
    lift = Lift()
    lines = [
        "# source: CPIC, https://cpicpgx.org",
        f"# version: {newest['deployedrelease']} of {newest['date']}",
        "# license: CC0 1.0. tools/cpic.py writes this file.",
        *notes,
        "gene\tallele\tfunction\thg38\thg19",
    ]
    for symbol in GENES:
        lines += rows(symbol, chroms[symbol], alleles[symbol], functions, lift)
    OUTPUT.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
