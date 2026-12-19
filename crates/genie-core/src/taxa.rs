//! The common names of the species of multiple alignments. The files name a species by its UCSC
//! assembly, such as panTro6, or by its scientific name, such as `Pan_troglodytes`.

/// The assembly name without its number, the scientific name and the common name of species.
const TAXA: &[(&str, &str, &str)] = &[
    ("hg", "Homo sapiens", "Human"),
    ("hs", "Homo sapiens", "Human"),
    ("panTro", "Pan troglodytes", "Chimp"),
    ("panPan", "Pan paniscus", "Bonobo"),
    ("gorGor", "Gorilla gorilla", "Gorilla"),
    ("ponAbe", "Pongo abelii", "Orangutan"),
    ("ponPyg", "Pongo pygmaeus", "Bornean orangutan"),
    ("nomLeu", "Nomascus leucogenys", "Gibbon"),
    ("rheMac", "Macaca mulatta", "Rhesus"),
    ("macFas", "Macaca fascicularis", "Crab-eating macaque"),
    ("macNem", "Macaca nemestrina", "Pig-tailed macaque"),
    ("papAnu", "Papio anubis", "Baboon"),
    ("papHam", "Papio hamadryas", "Hamadryas baboon"),
    ("chlSab", "Chlorocebus sabaeus", "Green monkey"),
    ("nasLar", "Nasalis larvatus", "Proboscis monkey"),
    (
        "rhiRox",
        "Rhinopithecus roxellana",
        "Golden snub-nosed monkey",
    ),
    ("calJac", "Callithrix jacchus", "Marmoset"),
    ("saiBol", "Saimiri boliviensis", "Squirrel monkey"),
    ("tarSyr", "Carlito syrichta", "Tarsier"),
    ("micMur", "Microcebus murinus", "Mouse lemur"),
    ("otoGar", "Otolemur garnettii", "Bushbaby"),
    ("tupBel", "Tupaia belangeri", "Tree shrew"),
    ("tupChi", "Tupaia chinensis", "Chinese tree shrew"),
    ("mm", "Mus musculus", "Mouse"),
    ("rn", "Rattus norvegicus", "Rat"),
    ("criGri", "Cricetulus griseus", "Chinese hamster"),
    ("mesAur", "Mesocricetus auratus", "Golden hamster"),
    ("micOch", "Microtus ochrogaster", "Prairie vole"),
    ("jacJac", "Jaculus jaculus", "Jerboa"),
    ("dipOrd", "Dipodomys ordii", "Kangaroo rat"),
    ("speTri", "Ictidomys tridecemlineatus", "Ground squirrel"),
    ("hetGla", "Heterocephalus glaber", "Naked mole-rat"),
    ("cavPor", "Cavia porcellus", "Guinea pig"),
    ("chiLan", "Chinchilla lanigera", "Chinchilla"),
    ("octDeg", "Octodon degus", "Degu"),
    ("oryCun", "Oryctolagus cuniculus", "Rabbit"),
    ("ochPri", "Ochotona princeps", "Pika"),
    ("susScr", "Sus scrofa", "Pig"),
    ("vicPac", "Vicugna pacos", "Alpaca"),
    ("camFer", "Camelus ferus", "Bactrian camel"),
    ("turTru", "Tursiops truncatus", "Dolphin"),
    ("orcOrc", "Orcinus orca", "Killer whale"),
    ("balAcu", "Balaenoptera acutorostrata", "Minke whale"),
    ("panHod", "Pantholops hodgsonii", "Tibetan antelope"),
    ("bosTau", "Bos taurus", "Cow"),
    ("oviAri", "Ovis aries", "Sheep"),
    ("capHir", "Capra hircus", "Goat"),
    ("equCab", "Equus caballus", "Horse"),
    ("cerSim", "Ceratotherium simum", "White rhinoceros"),
    ("felCat", "Felis catus", "Cat"),
    ("canFam", "Canis lupus familiaris", "Dog"),
    ("musFur", "Mustela putorius", "Ferret"),
    ("ailMel", "Ailuropoda melanoleuca", "Panda"),
    ("odoRosDiv", "Odobenus rosmarus", "Walrus"),
    ("lepWed", "Leptonychotes weddellii", "Weddell seal"),
    ("manPen", "Manis pentadactyla", "Pangolin"),
    ("pteAle", "Pteropus alecto", "Black flying fox"),
    ("pteVam", "Pteropus vampyrus", "Megabat"),
    ("eptFus", "Eptesicus fuscus", "Big brown bat"),
    ("myoDav", "Myotis davidii", "David's myotis"),
    ("myoLuc", "Myotis lucifugus", "Little brown bat"),
    ("eriEur", "Erinaceus europaeus", "Hedgehog"),
    ("sorAra", "Sorex araneus", "Shrew"),
    ("conCri", "Condylura cristata", "Star-nosed mole"),
    ("loxAfr", "Loxodonta africana", "Elephant"),
    ("eleEdw", "Elephantulus edwardii", "Cape elephant shrew"),
    ("triMan", "Trichechus manatus", "Manatee"),
    ("chrAsi", "Chrysochloris asiatica", "Cape golden mole"),
    ("echTel", "Echinops telfairi", "Tenrec"),
    ("oryAfe", "Orycteropus afer", "Aardvark"),
    ("proCap", "Procavia capensis", "Rock hyrax"),
    ("dasNov", "Dasypus novemcinctus", "Armadillo"),
    ("choHof", "Choloepus hoffmanni", "Sloth"),
    ("monDom", "Monodelphis domestica", "Opossum"),
    ("sarHar", "Sarcophilus harrisii", "Tasmanian devil"),
    ("macEug", "Notamacropus eugenii", "Wallaby"),
    ("ornAna", "Ornithorhynchus anatinus", "Platypus"),
    ("galGal", "Gallus gallus", "Chicken"),
    ("melGal", "Meleagris gallopavo", "Turkey"),
    ("anaPla", "Anas platyrhynchos", "Duck"),
    ("colLiv", "Columba livia", "Rock pigeon"),
    ("falPer", "Falco peregrinus", "Peregrine falcon"),
    ("falChe", "Falco cherrug", "Saker falcon"),
    ("taeGut", "Taeniopygia guttata", "Zebra finch"),
    ("geoFor", "Geospiza fortis", "Medium ground finch"),
    ("melUnd", "Melopsittacus undulatus", "Budgerigar"),
    ("allMis", "Alligator mississippiensis", "Alligator"),
    ("cheMyd", "Chelonia mydas", "Green sea turtle"),
    ("chrPic", "Chrysemys picta", "Painted turtle"),
    ("pelSin", "Pelodiscus sinensis", "Softshell turtle"),
    ("anoCar", "Anolis carolinensis", "Lizard"),
    ("thaSir", "Thamnophis sirtalis", "Garter snake"),
    ("xenTro", "Xenopus tropicalis", "Frog"),
    ("xenLae", "Xenopus laevis", "African clawed frog"),
    ("nanPar", "Nanorana parkeri", "Tibetan frog"),
    ("latCha", "Latimeria chalumnae", "Coelacanth"),
    ("danRer", "Danio rerio", "Zebrafish"),
    ("astMex", "Astyanax mexicanus", "Cavefish"),
    ("fr", "Takifugu rubripes", "Fugu"),
    ("takFla", "Takifugu flavidus", "Yellowbelly pufferfish"),
    ("tetNig", "Tetraodon nigroviridis", "Tetraodon"),
    ("oreNil", "Oreochromis niloticus", "Nile tilapia"),
    ("oryLat", "Oryzias latipes", "Medaka"),
    ("xipMac", "Xiphophorus maculatus", "Platyfish"),
    ("gasAcu", "Gasterosteus aculeatus", "Stickleback"),
    ("gadMor", "Gadus morhua", "Atlantic cod"),
    ("lepOcu", "Lepisosteus oculatus", "Spotted gar"),
    ("calMil", "Callorhinchus milii", "Elephant shark"),
    ("petMar", "Petromyzon marinus", "Lamprey"),
    ("dm", "Drosophila melanogaster", "D. melanogaster"),
    ("droSim", "Drosophila simulans", "D. simulans"),
    ("droSec", "Drosophila sechellia", "D. sechellia"),
    ("droYak", "Drosophila yakuba", "D. yakuba"),
    ("droEre", "Drosophila erecta", "D. erecta"),
    ("droAna", "Drosophila ananassae", "D. ananassae"),
    ("droPse", "Drosophila pseudoobscura", "D. pseudoobscura"),
    ("droPer", "Drosophila persimilis", "D. persimilis"),
    ("droWil", "Drosophila willistoni", "D. willistoni"),
    ("droVir", "Drosophila virilis", "D. virilis"),
    ("droMoj", "Drosophila mojavensis", "D. mojavensis"),
    ("droGri", "Drosophila grimshawi", "D. grimshawi"),
    ("anoGam", "Anopheles gambiae", "Mosquito"),
    ("apiMel", "Apis mellifera", "Honey bee"),
    ("triCas", "Tribolium castaneum", "Flour beetle"),
    ("ce", "Caenorhabditis elegans", "C. elegans"),
    ("cb", "Caenorhabditis briggsae", "C. briggsae"),
    ("caeRem", "Caenorhabditis remanei", "C. remanei"),
    ("caePb", "Caenorhabditis brenneri", "C. brenneri"),
    ("caeJap", "Caenorhabditis japonica", "C. japonica"),
    ("priPac", "Pristionchus pacificus", "P. pacificus"),
    ("sacCer", "Saccharomyces cerevisiae", "S. cerevisiae"),
    ("sacPar", "Saccharomyces paradoxus", "S. paradoxus"),
];

/// The species of a big file that show until somebody picks others.
const FIRST: [&str; 16] = [
    "Human",
    "Chimp",
    "Gorilla",
    "Orangutan",
    "Gibbon",
    "Rhesus",
    "Marmoset",
    "Mouse lemur",
    "Mouse",
    "Dog",
    "Cow",
    "Elephant",
    "Opossum",
    "Chicken",
    "Frog",
    "Zebrafish",
];
/// All species of a file with this number of them or fewer show.
const FEW: usize = 15;
/// A file with fewer species of `FIRST` than this shows its first species.
const LEAST: usize = 3;
/// The number of the first species of a file without enough species of `FIRST`.
const PLAIN: usize = 20;

/// The common name of a species, from the name of its UCSC assembly or its scientific name. The
/// name in the file can have more words than the scientific name, as for a subspecies.
pub fn common(name: &str) -> Option<&'static str> {
    let number = |letter: char| letter.is_ascii_digit();
    let assembly = name
        .ends_with(number)
        .then(|| name.strip_prefix("HL").unwrap_or(name))
        .map(|name| name.trim_end_matches(number));
    let scientific = |full: &str| {
        let mut words = name.split(['_', ' ']);
        let mut same = |word: &str| {
            words
                .next()
                .is_some_and(|own| own.eq_ignore_ascii_case(word))
        };
        full.split(' ').all(&mut same)
    };
    let known = TAXA
        .iter()
        .find(|(known, full, _)| assembly == Some(*known) || scientific(full));
    known.map(|(.., name)| *name)
}

/// The species that show until somebody picks others, by their place in a list. A file with few
/// species shows all of them. A big file shows the well-known species that it has, or else its
/// first species.
pub fn first(names: &[String]) -> Vec<usize> {
    if names.len() <= FEW {
        return (0..names.len()).collect();
    }
    let mut seen = Vec::new();
    for (place, name) in names.iter().enumerate() {
        let known = common(name).filter(|name| FIRST.contains(name));
        if let Some(known) = known
            && !seen.iter().any(|(_, name)| *name == known)
        {
            seen.push((place, known));
        }
    }
    if seen.len() < LEAST {
        return (0..names.len().min(PLAIN)).collect();
    }
    seen.into_iter().map(|(place, _)| place).collect()
}

/// The names of species for people. It is the common name, and the name in the file when two
/// species of the list have the same common name.
pub fn labels(names: &[String]) -> Vec<String> {
    let known: Vec<Option<&str>> = names.iter().map(|name| common(name)).collect();
    names
        .iter()
        .zip(&known)
        .map(|(name, common)| match common {
            Some(common)
                if known
                    .iter()
                    .filter(|other| **other == Some(*common))
                    .count()
                    > 1 =>
            {
                format!("{common} ({name})")
            }
            Some(common) => (*common).to_owned(),
            // A name with a number, such as GCA_1.1, stays as it is.
            None if name.contains(|letter: char| letter.is_ascii_digit()) => name.clone(),
            None => name.replace('_', " "),
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;

    use super::{FIRST, TAXA, common, first, labels};

    fn list(names: &[&str]) -> Vec<String> {
        names.iter().map(|name| (*name).to_owned()).collect()
    }

    #[test]
    fn assemblies_and_scientific_names_have_common_names() {
        let found = |name| common(name).unwrap_or("-");
        assert_eq!(found("panTro6"), "Chimp");
        assert_eq!((found("hg38"), found("hs1")), ("Human", "Human"));
        assert_eq!((found("mm39"), found("mm10")), ("Mouse", "Mouse"));
        assert_eq!((found("fr3"), found("xenTro10")), ("Fugu", "Frog"));
        // The assemblies of the Hiller lab have HL before the name.
        assert_eq!(found("HLtupChi3"), "Chinese tree shrew");
        assert_eq!(found("Pan_troglodytes"), "Chimp");
        assert_eq!(found("pan_troglodytes"), "Chimp");
        assert_eq!(found("Canis_lupus_familiaris"), "Dog");
        assert_eq!(found("Gorilla gorilla gorilla"), "Gorilla");
        for name in ["", "GCA_028858775.2", "6", "Pan", "strain_1", "HL"] {
            assert_eq!(common(name), None, "{name}");
        }
    }

    #[test]
    fn species_of_the_list_have_one_name_each() {
        let mut names = HashSet::new();
        for (assembly, scientific, name) in TAXA {
            assert!(names.insert(*assembly), "{assembly} twice");
            assert!(!assembly.ends_with(|last: char| last.is_ascii_digit()));
            assert!(
                matches!(scientific.split(' ').count(), 2 | 3),
                "{scientific}"
            );
            assert_eq!(common(&format!("{assembly}1")), Some(*name));
        }
        for name in FIRST {
            assert!(TAXA.iter().any(|(.., known)| *known == name), "{name}");
        }
    }

    #[test]
    fn few_species_all_show() {
        let names = list(&["a", "b", "panTro6"]);
        assert_eq!(first(&names), [0, 1, 2]);
        assert_eq!(first(&[]), [] as [usize; 0]);
    }

    #[test]
    fn big_files_show_the_species_that_people_know() {
        let mut names: Vec<String> = (0..20).map(|number| format!("s{number}x")).collect();
        names.extend(list(&["panTro6", "papAnu4", "gorGor6", "mm10", "mm39"]));
        // The second mouse does not show, and the baboon is not one of the first species.
        assert_eq!(first(&names), [20, 22, 23]);
    }

    #[test]
    fn big_files_without_known_species_show_their_first_species() {
        let mut names: Vec<String> = (0..30).map(|number| format!("s{number}x")).collect();
        names.push("panTro6".to_owned());
        assert_eq!(first(&names), (0..20).collect::<Vec<usize>>());
    }

    /// The alignment of 447 mammals at UCSC has a wolf and a village dog before the dog, and a
    /// dingo.
    #[test]
    fn wolves_are_not_dogs() {
        let dogs = list(&[
            "Canis_lupus_orion",
            "Canis_lupus_VD",
            "Canis_lupus_familiaris",
            "Canis_lupus_dingo",
        ]);
        let names = [
            "Canis lupus orion",
            "Canis lupus VD",
            "Dog",
            "Canis lupus dingo",
        ];
        assert_eq!(labels(&dogs), names);
        let mut names: Vec<String> = (0..20).map(|number| format!("s{number}x")).collect();
        names.extend(dogs);
        names.extend(list(&["Pan_troglodytes", "Mus_musculus"]));
        assert_eq!(first(&names), [22, 24, 25]);
    }

    #[test]
    fn labels_tell_two_assemblies_of_a_species_apart() {
        let names = list(&["panTro6", "mm10", "mm39", "Nasua_narica", "GCA_1.1"]);
        assert_eq!(
            labels(&names),
            [
                "Chimp",
                "Mouse (mm10)",
                "Mouse (mm39)",
                "Nasua narica",
                "GCA_1.1"
            ]
        );
    }
}
