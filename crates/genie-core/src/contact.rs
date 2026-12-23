//! Contacts between the bins of a chromosome, as Hi-C measures them.

use std::collections::HashMap;

/// The contacts of a region at one bin size.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ContactMap {
    /// The size of the bins in bases.
    pub bin: u64,
    /// The two bins of each contact, the first at most the second, and its value. The contacts
    /// are in the order of their bins.
    pub contacts: Vec<(u32, u32, f32)>,
    /// Whether the values are ratios of observed to expected contacts.
    pub ratio: bool,
}

impl ContactMap {
    /// The value of the contact between two bins, if the map has one.
    pub fn value(&self, x: u32, y: u32) -> Option<f32> {
        let (x, y) = (x.min(y), x.max(y));
        self.contacts
            .binary_search_by(|(first, second, _)| (*first, *second).cmp(&(x, y)))
            .ok()
            .map(|at| self.contacts[at].2)
    }

    /// The contacts of one bin with each other bin of the map, in the order of the other bins.
    /// They are a virtual 4C of the bin.
    pub fn row(&self, bin: u32) -> Vec<(u32, f32)> {
        let mut found: Vec<(u32, f32)> = self
            .contacts
            .iter()
            .filter_map(|&(first, second, value)| {
                if first == bin {
                    Some((second, value))
                } else if second == bin {
                    Some((first, value))
                } else {
                    None
                }
            })
            .collect();
        found.sort_by_key(|(other, _)| *other);
        found
    }
}

/// Divides each contact by the mean value of the pairs of bins at its distance. The pairs are the
/// ones of a window of bins, and `used` has a value for each of them. A pair without a contact
/// counts as 0. A pair with a bin that is not in use does not count.
pub fn over_expected(contacts: &mut [(u32, u32, f32)], used: &[bool]) {
    let mut sums: HashMap<u32, f64> = HashMap::new();
    for (x, y, value) in contacts.iter() {
        *sums.entry(y - x).or_default() += f64::from(*value);
    }
    let expected: HashMap<u32, f64> = sums
        .into_iter()
        .map(|(distance, sum)| {
            let others = used.iter().skip(distance as usize);
            let pairs = used.iter().zip(others).filter(|(x, y)| **x && **y);
            (distance, sum / pairs.count() as f64)
        })
        .collect();
    for (x, y, value) in contacts {
        *value = (f64::from(*value) / expected[&(*y - *x)]) as f32;
    }
}

#[cfg(test)]
mod tests {
    use super::{ContactMap, over_expected};

    /// In a window of 5 bins, 5 pairs have the distance 0, 4 have the distance 1, and 1 has the
    /// distance 4. Most pairs of far bins have no contact.
    #[test]
    fn expected_values_count_the_pairs_without_a_contact() {
        let contacts = [
            (7, 7, 10.0),
            (8, 8, 5.0),
            (7, 8, 6.0),
            (10, 11, 2.0),
            (7, 11, 3.0),
        ];
        let values = |used: [bool; 5]| {
            let mut found = contacts;
            over_expected(&mut found, &used);
            found.map(|(_, _, value)| value)
        };
        let all = [true; 5];
        assert_eq!(values(all), [10.0 / 3.0, 5.0 / 3.0, 3.0, 1.0, 1.0]);
        // The bin 9 has no weight. So 4 pairs have the distance 0, and 2 have the distance 1.
        let some = [true, true, false, true, true];
        assert_eq!(values(some), [40.0 / 15.0, 20.0 / 15.0, 1.5, 0.5, 1.0]);
    }

    #[test]
    fn values_come_from_either_order_of_the_bins() {
        let map = ContactMap {
            bin: 100,
            contacts: vec![(0, 0, 4.0), (0, 3, 2.5), (2, 5, 1.0)],
            ratio: false,
        };
        assert_eq!(map.value(0, 3), Some(2.5));
        assert_eq!(map.value(5, 2), Some(1.0));
        assert_eq!(map.value(1, 1), None);
    }

    #[test]
    fn rows_give_the_contacts_of_one_bin_with_each_other_bin() {
        let map = ContactMap {
            bin: 100,
            contacts: vec![
                (0, 0, 4.0),
                (0, 3, 2.5),
                (2, 5, 1.0),
                (3, 3, 7.0),
                (3, 6, 0.5),
            ],
            ratio: false,
        };
        assert_eq!(map.row(3), [(0, 2.5), (3, 7.0), (6, 0.5)]);
        assert_eq!(map.row(4), []);
    }
}
