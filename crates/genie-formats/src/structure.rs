//! Protein structures in PDB and mmCIF files. genie takes the alpha carbons of the first model.

use genie_core::structure::{Chain, Model, Residue};

use crate::{Error, Reason, gzip};

/// The most amino acids of a structure.
const MOST: usize = 100_000;

/// True for a PDB or an mmCIF file, which can be compressed.
pub fn is_name(name: &str) -> bool {
    let name = name.to_ascii_lowercase();
    let name = name.strip_suffix(".gz").unwrap_or(&name);
    [".pdb", ".ent", ".cif", ".mmcif"]
        .iter()
        .any(|end| name.ends_with(end))
}

/// The letter of the amino acid that a modified one was before, such as serine for a serine with a
/// phosphate. Files have them as other molecules. Methionine with selenium takes the place of
/// methionine in crystals.
fn before(name: &str) -> Option<u8> {
    Some(match name {
        "CAS" | "CME" | "CSD" | "CSO" | "CSX" | "OCS" => b'C',
        "CGU" => b'E',
        "HIC" | "NEP" => b'H',
        "ALY" | "KCX" | "LLP" | "M3L" | "MLY" | "MLZ" => b'K',
        "CXM" | "FME" | "MSE" => b'M',
        "HYP" => b'P',
        "PCA" => b'Q',
        "AGM" | "CIR" => b'R',
        "SEP" => b'S',
        "TPO" => b'T',
        "PTR" | "TYS" => b'Y',
        _ => return None,
    })
}

/// The letter of an amino acid.
fn letter(name: &str) -> u8 {
    match name {
        "ALA" => b'A',
        "ARG" => b'R',
        "ASN" => b'N',
        "ASP" => b'D',
        "CYS" => b'C',
        "GLN" => b'Q',
        "GLU" => b'E',
        "GLY" => b'G',
        "HIS" => b'H',
        "ILE" => b'I',
        "LEU" => b'L',
        "LYS" => b'K',
        "MET" => b'M',
        "PHE" => b'F',
        "PRO" => b'P',
        "SEC" => b'U',
        "SER" => b'S',
        "THR" => b'T',
        "TRP" => b'W',
        "TYR" => b'Y',
        "VAL" => b'V',
        _ => before(name).unwrap_or(b'X'),
    }
}

/// Reads a structure. A file that starts with `data_` is an mmCIF file.
pub fn read(bytes: &[u8]) -> Result<Model, Error> {
    let plain;
    let bytes = if bytes.starts_with(&[0x1F, 0x8B]) {
        plain = gzip::inflate(bytes)?;
        &plain
    } else {
        bytes
    };
    let text = String::from_utf8_lossy(bytes);
    let mut lines = text.lines();
    let first = lines.find(|line| !line.trim().is_empty() && !line.starts_with('#'));
    let model = if first.is_some_and(|line| line.starts_with("data_")) {
        mmcif(&text)?
    } else {
        pdb(&text)?
    };
    if model.chains.is_empty() {
        return Err(Error::Invalid(Reason::NotStructure));
    }
    Ok(model)
}

/// Adds an alpha carbon to its chain. The second place of the same amino acid does not count, as
/// in a crystal with two forms.
fn add(chains: &mut Vec<Chain>, name: &str, residue: Residue) -> Result<(), Reason> {
    let count: usize = chains.iter().map(|chain| chain.residues.len()).sum();
    if count == MOST {
        return Err(Reason::LargeStructure);
    }
    let at = chains.iter().position(|chain| chain.name == name);
    let at = at.unwrap_or_else(|| {
        chains.push(Chain {
            name: name.to_owned(),
            residues: Vec::new(),
        });
        chains.len() - 1
    });
    let residues = &mut chains[at].residues;
    let last = residues.last().map(|last| (last.number, last.code));
    if last != Some((residue.number, residue.code)) {
        residues.push(residue);
    }
    Ok(())
}

fn number<T: std::str::FromStr>(text: &str) -> Result<T, Reason> {
    text.trim().parse().map_err(|_| Reason::BadNumber)
}

/// The words of a file about an alpha carbon.
struct Atom<'a> {
    chain: &'a str,
    number: &'a str,
    code: &'a str,
    amino: &'a str,
    at: [&'a str; 3],
    score: &'a str,
}

impl Atom<'_> {
    fn add(&self, chains: &mut Vec<Chain>) -> Result<(), Reason> {
        let [x, y, z] = self.at;
        let residue = Residue {
            number: number(self.number)?,
            code: self.code.chars().find(char::is_ascii_alphanumeric),
            amino: letter(self.amino),
            at: [number(x)?, number(y)?, number(z)?],
            score: number(self.score).unwrap_or(0.0),
        };
        add(chains, self.chain, residue)
    }
}

/// The lines of a PDB file have their values in fixed columns.
fn pdb(text: &str) -> Result<Model, Error> {
    let mut model = Model::default();
    for (line, number) in text.lines().zip(1..) {
        let part = |from: usize, to: usize| line.get(from..to.min(line.len())).unwrap_or("");
        let kind = part(0, 6);
        if kind == "ENDMDL" {
            break;
        }
        if kind == "TITLE " {
            model.predicted |= line.contains("ALPHAFOLD") && line.contains("PREDICTION");
        }
        // Calcium has the same name as an alpha carbon, but it starts at the column before.
        let amino = part(17, 20);
        let is_amino = kind == "ATOM  " || (kind == "HETATM" && before(amino).is_some());
        if !is_amino || part(12, 16) != " CA " {
            continue;
        }
        let atom = Atom {
            chain: part(21, 22).trim(),
            number: part(22, 26),
            code: part(26, 27),
            amino,
            at: [part(30, 38), part(38, 46), part(46, 54)],
            score: part(60, 66),
        };
        let added = atom.add(&mut model.chains);
        added.map_err(|reason| Error::Format {
            line: number,
            reason,
        })?;
    }
    Ok(model)
}

/// The words of an mmCIF text. A word can stand in quotes, and a text of more lines stands between
/// two semicolons at the start of a line.
struct Words<'a> {
    rest: &'a str,
    /// Whether the rest starts a line.
    fresh: bool,
}

impl<'a> Words<'a> {
    /// Takes a number of bytes from the rest, and leaves out some bytes after them.
    fn take(&mut self, end: usize, skip: usize) -> &'a str {
        let (word, rest) = self.rest.split_at(end);
        self.rest = rest.get(skip..).unwrap_or("");
        word
    }
}

impl<'a> Iterator for Words<'a> {
    /// A word, and whether it stood in quotes.
    type Item = (&'a str, bool);

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            let first = self.rest.chars().next()?;
            let fresh = std::mem::replace(&mut self.fresh, first == '\n');
            if first.is_whitespace() {
                self.take(first.len_utf8(), 0);
                continue;
            }
            let all = self.rest.len();
            match first {
                '#' => {
                    self.take(self.rest.find('\n').unwrap_or(all), 0);
                }
                ';' if fresh => {
                    self.take(1, 0);
                    let end = self.rest.find("\n;").unwrap_or(self.rest.len());
                    return Some((self.take(end, 2), true));
                }
                '\'' | '"' => {
                    self.take(1, 0);
                    // A quote ends a word when a space or the end of the text comes after it.
                    let ends = |at: &usize| {
                        let after = self.rest[at + 1..].chars().next();
                        after.is_none_or(char::is_whitespace)
                    };
                    let mut quotes = self.rest.match_indices(first).map(|(at, _)| at);
                    let end = quotes.find(ends).unwrap_or(self.rest.len());
                    return Some((self.take(end, 1), true));
                }
                _ => {
                    let end = self.rest.find(char::is_whitespace).unwrap_or(all);
                    return Some((self.take(end, 0), false));
                }
            }
        }
    }
}

const ATOM: &str = "_atom_site.";
/// The columns that each file must have. The numbers and the chains of the author are the ones
/// that papers use.
const COLUMNS: [&str; 7] = [
    "label_atom_id",
    "label_comp_id",
    "auth_asym_id",
    "auth_seq_id",
    "Cartn_x",
    "Cartn_y",
    "Cartn_z",
];

fn mmcif(text: &str) -> Result<Model, Error> {
    // Files of models have a table for the confidence.
    let mut model = Model {
        chains: Vec::new(),
        predicted: text.contains("\n_ma_qa_metric"),
    };
    let words = Words {
        rest: text,
        fresh: true,
    };
    let is_name = |(word, quoted): &(&str, bool)| !quoted && word.starts_with(ATOM);
    let mut words = words.skip_while(|word| !is_name(word)).peekable();
    let mut names = Vec::new();
    while let Some((name, _)) = words.next_if(is_name) {
        names.push(&name[ATOM.len()..]);
    }
    if names.is_empty() {
        return Ok(model);
    }
    let column = |name: &str| names.iter().position(|found| *found == name);
    let wanted: Option<Vec<usize>> = COLUMNS.iter().map(|name| column(name)).collect();
    let wanted = wanted.ok_or(Error::Invalid(Reason::MissingField))?;
    let (group, score) = (column("group_PDB"), column("B_iso_or_equiv"));
    let number = column("pdbx_PDB_model_num");
    let code = column("pdbx_PDB_ins_code");
    let mut first = None;
    // The table ends at the next name, loop or file.
    let is_end = |(word, quoted): &(&str, bool)| {
        !quoted && (*word == "loop_" || word.starts_with('_') || word.starts_with("data_"))
    };
    let mut cells = words.take_while(|word| !is_end(word)).map(|(word, _)| word);
    loop {
        let row: Vec<&str> = cells.by_ref().take(names.len()).collect();
        let cell = |column: Option<usize>| column.map_or("", |column| row[column]);
        // A file that stops too soon has a last row without all of its cells.
        if row.len() < names.len() || *first.get_or_insert(cell(number)) != cell(number) {
            return Ok(model);
        }
        let own: Vec<&str> = wanted.iter().map(|column| row[*column]).collect();
        if own[0] != "CA" || (cell(group) == "HETATM" && before(own[1]).is_none()) {
            continue;
        }
        let atom = Atom {
            chain: own[2],
            number: own[3],
            code: cell(code),
            amino: own[1],
            at: [own[4], own[5], own[6]],
            score: cell(score),
        };
        atom.add(&mut model.chains).map_err(Error::Invalid)?;
    }
}

#[cfg(test)]
mod tests {
    use std::fmt::Write as _;

    use genie_core::structure::Residue;

    use super::{MOST, Words, is_name, letter, read};
    use crate::gzip;

    const PDB: &str = "\
HEADER    ANTITUMOR PROTEIN/DNA                   11-JUL-95   1TUP
REMARK 200 STARTING MODEL: ALPHAFOLD PREDICTION
ATOM      1  N   SER A  94      59.913  36.391  95.081  1.00 61.86           N
ATOM      2  CA  SER A  94      60.913  35.391  94.081  1.00 62.86           C
ATOM      3  CA ASER A  95      61.000 -35.000  94.000  0.50 10.00           C
ATOM      4  CA BSER A  95      62.000 -35.000  94.000  0.50 20.00           C
HETATM    5  CA  MSE B 133      -1.000   2.500   3.250  1.00  5.00           C
HETATM    6 CA    CA B 200       9.000   9.000   9.000  1.00  5.00          CA
HETATM    7  CA  UNK B 201       9.000   9.000   9.000  1.00  5.00           C
ENDMDL
ATOM      8  CA  GLY A  96      60.913  35.391  94.081  1.00 62.86           C
";

    const CIF: &str = "\
data_TEST
#
_entry.id TEST
_struct.title 'It's an AlphaFold name'
_note.text
;ATOM
_atom_site.fake
loop_
;
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N MET A 1.0 2.0 3.0 95.5 1 X 1
ATOM 2 CA MET A 1.5 -2.5 3.5 95.5 1 X 1
ATOM 3 \"C1'\" MET A 1.5 2.5 3.5 95.5 1 X 1
ATOM 4 CA TRP A 4.5 5.5 6.5 40.25 2 X 1
HETATM 5 CA CA B 4.5 5.5 6.5 40.25 3 X 1
HETATM 6 CA MSE A 7.5 5.5 6.5 40.25 4 X 1
#
loop_
_other.x
ATOM 7 CA GLY A 4.5 5.5 6.5 40.25 5 X 1
";

    fn residue(number: i32, amino: u8, at: [f32; 3], score: f32) -> Residue {
        Residue {
            number,
            code: None,
            amino,
            at,
            score,
        }
    }

    #[test]
    fn pdb_files_have_their_alpha_carbons() {
        let model = read(PDB.as_bytes()).unwrap();
        assert!(!model.predicted);
        let names: Vec<&str> = model
            .chains
            .iter()
            .map(|chain| chain.name.as_str())
            .collect();
        assert_eq!(names, ["A", "B"]);
        assert_eq!(
            model.chains[0].residues,
            [
                residue(94, b'S', [60.913, 35.391, 94.081], 62.86),
                residue(95, b'S', [61.0, -35.0, 94.0], 10.0),
            ]
        );
        let other = residue(133, b'M', [-1.0, 2.5, 3.25], 5.0);
        assert_eq!(model.chains[1].residues, [other]);
        let packed = gzip::compress(PDB.as_bytes());
        assert_eq!(read(&packed).unwrap(), model);
        // An atom without a score has the score 0.
        let short = "ATOM      2  CA  SER A  94      60.913  35.391  94.081";
        let model = read(short.as_bytes()).unwrap();
        assert_eq!(model.chains[0].residues[0].score.to_bits(), 0);
    }

    /// Files write a modified amino acid as another molecule, as they do with calcium.
    #[test]
    fn modified_amino_acids_count() {
        for (name, amino) in [("SEP", b'S'), ("PTR", b'Y')] {
            for (text, chain) in [(PDB, 1), (CIF, 0)] {
                let model = read(text.replace("MSE", name).as_bytes()).unwrap();
                let last = model.chains[chain].residues.last().unwrap();
                assert_eq!(last.amino, amino, "{name}");
            }
        }
    }

    /// The files of related proteins can have the same numbers. A letter after a number then tells
    /// apart the amino acids that the first protein does not have.
    #[test]
    fn numbers_can_have_a_letter() {
        let line = |number: &str, form: char| {
            format!("ATOM      2  CA {form}TYR H{number}     60.000  35.000  94.000  1.00  5.00\n")
        };
        let text = [
            ("  60 ", ' '),
            ("  60A", 'A'),
            ("  60A", 'B'),
            ("  60B", ' '),
        ];
        let text: String = text.map(|(number, form)| line(number, form)).concat();
        let numbers = |text: &str| -> Vec<(i32, Option<char>)> {
            let model = read(text.as_bytes()).unwrap();
            let residues = model.chains[0].residues.iter();
            residues
                .map(|residue| (residue.number, residue.code))
                .collect()
        };
        let found = [(60, None), (60, Some('A')), (60, Some('B'))];
        assert_eq!(numbers(&text), found);
        let text = "data_x\nloop_\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n\
                    _atom_site.auth_asym_id\n_atom_site.auth_seq_id\n_atom_site.Cartn_x\n\
                    _atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.pdbx_PDB_ins_code\n\
                    CA TYR H 60 1 2 3 ?\nCA TYR H 60 1 2 3 A\nCA TYR H 60 1 2 4 A\n\
                    CA TYR H 60 4 5 6 B\n";
        assert_eq!(numbers(text), found);
    }

    /// The title says that a program made the structure. A remark can name `AlphaFold` too, when it
    /// helped with a measured structure.
    #[test]
    fn predicted_structures_say_so() {
        let titled = |title: &str| {
            read(format!("{title}\n{PDB}").as_bytes())
                .unwrap()
                .predicted
        };
        assert!(titled(
            "TITLE     ALPHAFOLD MONOMER V2.0 PREDICTION FOR P53"
        ));
        assert!(!titled("TITLE     ALPHAFOLD WAS WRONG ABOUT P53"));
        assert!(!titled("TITLE     PREDICTION OF P53"));
        assert!(!read(CIF.as_bytes()).unwrap().predicted);
        let metric = CIF.replace("_entry.id", "_ma_qa_metric.id 1\n_entry.id");
        assert!(read(metric.as_bytes()).unwrap().predicted);
    }

    #[test]
    fn mmcif_files_have_their_alpha_carbons() {
        let model = read(CIF.as_bytes()).unwrap();
        assert_eq!(model.chains.len(), 1);
        assert_eq!(model.chains[0].name, "X");
        let found = [
            residue(1, b'M', [1.5, -2.5, 3.5], 95.5),
            residue(2, b'W', [4.5, 5.5, 6.5], 40.25),
            residue(4, b'M', [7.5, 5.5, 6.5], 40.25),
        ];
        assert_eq!(model.chains[0].residues, found);
        // The second model of the same protein does not count.
        let two = CIF.replace("40.25 2 X 1", "40.25 2 X 2");
        let model = read(format!("# A note\n\n{two}").as_bytes()).unwrap();
        assert_eq!(model.chains[0].residues, found[..1]);
        // A table can come without the kind, the score and the model.
        let bare = "data_x\nloop_\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n\
                    _atom_site.auth_asym_id\n_atom_site.auth_seq_id\n_atom_site.Cartn_x\n\
                    _atom_site.Cartn_y\n_atom_site.Cartn_z\nCA GLY A 7 1 2 3\nCA ALA A 8 4 5 6\n";
        let found = [
            residue(7, b'G', [1.0, 2.0, 3.0], 0.0),
            residue(8, b'A', [4.0, 5.0, 6.0], 0.0),
        ];
        // The next table, name or file ends the table, so its cells are no atoms.
        for end in ["loop_", "_other.id", "data_y"] {
            let text = format!("{bare}{end} . . . . . .\nCA GLY A 9 1 2 3\n");
            let model = read(text.as_bytes()).unwrap();
            assert_eq!(model.chains[0].residues, found, "{end}");
        }
    }

    #[test]
    fn words_stand_in_quotes_and_in_lines() {
        let text = "a 'b c' \"d'e\" 'f'g' # not here\n;two\nlines\n; h;i ;k\n;end";
        let words = Words {
            rest: text,
            fresh: true,
        };
        let words: Vec<(&str, bool)> = words.collect();
        let quoted = |word| (word, true);
        assert_eq!(
            words,
            [
                ("a", false),
                quoted("b c"),
                quoted("d'e"),
                quoted("f'g"),
                quoted("two\nlines"),
                ("h;i", false),
                (";k", false),
                quoted("end"),
            ]
        );
    }

    #[test]
    fn files_without_a_protein_say_so() {
        let error = |text: &str| read(text.as_bytes()).err().unwrap().to_string();
        let none = "The file has no alpha carbon of a protein.";
        assert_eq!(error("HEADER    DNA\n"), none);
        assert_eq!(error("data_x\n_entry.id x\n"), none);
        assert_eq!(error(""), none);
        let names = error("data_x\nloop_\n_atom_site.id\n1\n");
        assert_eq!(names, "A field is missing.");
        let bad = PDB.replace("  60.913", "  60.9x3");
        assert_eq!(error(&bad), "Line 4: a number is not valid.");
        assert_eq!(error(&CIF.replace("-2.5", "?")), "A number is not valid.");
        // The last row of a file that stops too soon does not count.
        let end = CIF.find("ATOM 4").unwrap() + 20;
        let cut = read(&CIF.as_bytes()[..end]).unwrap();
        assert_eq!(cut.chains[0].residues.len(), 1);
    }

    #[test]
    fn structures_have_a_largest_size() {
        let mut text = CIF[..CIF.find("ATOM 1").unwrap()].to_owned();
        for number in 0..MOST {
            let _ = writeln!(text, "ATOM 1 CA GLY A 1 2 3 4 {number} X 1");
        }
        let model = read(text.as_bytes()).unwrap();
        assert_eq!(model.chains[0].residues.len(), MOST);
        text.push_str("ATOM 1 CA GLY A 1 2 3 4 -1 Y 1\n");
        let error = read(text.as_bytes()).err().unwrap().to_string();
        assert_eq!(error, "The structure has more than 100,000 amino acids.");
    }

    #[test]
    fn names_of_structures_and_of_amino_acids() {
        for name in ["1tup.pdb", "a.ENT", "AF-P04637-F1.cif.gz", "x.mmcif"] {
            assert!(is_name(name), "{name}");
        }
        for name in ["a.bed", "cif", "pdb.gz", "a.pdb.txt"] {
            assert!(!is_name(name), "{name}");
        }
        let names = "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET MSE PHE PRO SEC SER THR \
                     TRP TYR VAL UNK";
        let letters: Vec<u8> = names.split_whitespace().map(letter).collect();
        assert_eq!(letters, b"ARNDCQEGHILKMMFPUSTWYVX");
        let names = "CAS CME CSD CSO CSX OCS CGU HIC NEP ALY KCX LLP M3L MLY MLZ CXM FME MSE HYP \
                     PCA AGM CIR SEP TPO PTR TYS";
        let letters: Vec<u8> = names.split_whitespace().map(letter).collect();
        assert_eq!(letters, b"CCCCCCEHHKKKKKKMMMPQRRSTYY");
    }
}
