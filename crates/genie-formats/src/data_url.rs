//! The bytes of data URLs, which hold data in base64 or with percent signs.

/// The bytes of data that a page gives as text or as a data URL. A data URL holds base64 or
/// percent-encoded bytes, as in the script of the viewer. Faults name the data by the words of
/// `what`.
pub fn bytes_of(data: &str, what: &str) -> Result<Vec<u8>, String> {
    let Some(rest) = data.strip_prefix("data:") else {
        return Ok(data.as_bytes().to_vec());
    };
    let (header, body) = rest
        .split_once(',')
        .ok_or_else(|| format!("The data URL of {what} has no comma."))?;
    if header.to_ascii_lowercase().ends_with(";base64") {
        unbase64(body).ok_or_else(|| format!("The data URL of {what} is not base64."))
    } else {
        Ok(unpercent(body))
    }
}

/// The bytes of base64 text. Spaces and line ends do not count. Nothing when the text is not
/// base64.
fn unbase64(text: &str) -> Option<Vec<u8>> {
    let letters: Vec<u8> = text
        .bytes()
        .filter(|byte| !byte.is_ascii_whitespace())
        .collect();
    let body = letters
        .strip_suffix(b"==")
        .or_else(|| letters.strip_suffix(b"="))
        .unwrap_or(&letters);
    if body.len() % 4 == 1 {
        return None;
    }
    let mut bytes = Vec::with_capacity(body.len() / 4 * 3 + 2);
    for chunk in body.chunks(4) {
        let mut group = 0_u32;
        for letter in chunk {
            let value = match letter {
                b'A'..=b'Z' => letter - b'A',
                b'a'..=b'z' => letter - b'a' + 26,
                b'0'..=b'9' => letter - b'0' + 52,
                b'+' => 62,
                b'/' => 63,
                _ => return None,
            };
            group = group * 64 + u32::from(value);
        }
        group <<= 6 * (4 - chunk.len());
        let [_, first, second, third] = group.to_be_bytes();
        bytes.extend_from_slice(&[first, second, third][..chunk.len() - 1]);
    }
    Some(bytes)
}

/// The bytes of percent-encoded text. A percent sign and two hex digits give one byte, and other
/// text stays as it is.
fn unpercent(text: &str) -> Vec<u8> {
    let bytes = text.as_bytes();
    let digit = |at: usize| {
        bytes
            .get(at)
            .and_then(|byte| char::from(*byte).to_digit(16))
    };
    let mut plain = Vec::with_capacity(bytes.len());
    let mut at = 0;
    while at < bytes.len() {
        if bytes[at] == b'%'
            && let (Some(high), Some(low)) = (digit(at + 1), digit(at + 2))
        {
            plain.push((high * 16 + low) as u8);
            at += 3;
        } else {
            plain.push(bytes[at]);
            at += 1;
        }
    }
    plain
}

#[cfg(test)]
mod tests {
    use super::bytes_of;

    #[test]
    fn data_urls_give_their_bytes() {
        for (url, bytes) in [
            ("plain", &b"plain"[..]),
            ("data:,a%20b%2", b"a b%2"),
            ("data:,a%2Fb%7e", b"a/b~"),
            ("data:text/plain;base64,aGk=", b"hi"),
            ("data:;BASE64,/+8A", &[0xFF, 0xEF, 0]),
        ] {
            assert_eq!(bytes_of(url, "x").unwrap(), bytes, "{url}");
        }
        assert!(bytes_of("data:;base64,a", "x").is_err());
        assert!(bytes_of("data:text/plain", "x").is_err());
    }
}
