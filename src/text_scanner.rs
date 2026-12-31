//! Reads values separated by whitespace, like C++ input streams do.

/// Extracts words and numbers from a text. A number ends at the first character that can't belong to it, so the next
/// extraction continues in the middle of a word if the number didn't fill all of it.
pub struct Scanner<'a>(pub &'a str);

impl<'a> Scanner<'a> {
    fn take(&mut self, length: usize) -> &'a str {
        let (taken, rest) = self.0.split_at(length);
        self.0 = rest;
        taken
    }

    fn skip_whitespace(&mut self) {
        self.0 = self.0.trim_start_matches(|c: char| c.is_ascii_whitespace() || c == '\x0b');
    }

    pub fn word(&mut self) -> Option<&'a str> {
        self.skip_whitespace();
        let end = self.0.find(|c: char| c.is_ascii_whitespace() || c == '\x0b').unwrap_or(self.0.len());
        Some(self.take(end)).filter(|word| !word.is_empty())
    }

    pub fn int(&mut self) -> Option<i32> {
        self.skip_whitespace();
        let digits = self.0.trim_start_matches(['+', '-']);
        let sign = (self.0.len() - digits.len()).min(1);
        let end = sign + self.0[sign..].find(|c: char| !c.is_ascii_digit()).unwrap_or(self.0.len() - sign);
        self.take(end).parse().ok()
    }

    pub fn float(&mut self) -> Option<f64> {
        self.skip_whitespace();
        let bytes = self.0.as_bytes();
        let mut end = 0;
        let (mut seen_point, mut seen_exponent, mut seen_digit) = (false, false, false);
        while let Some(&byte) = bytes.get(end) {
            match byte {
                b'0'..=b'9' => seen_digit = true,
                b'+' | b'-' if end == 0 || matches!(bytes[end - 1], b'e' | b'E') => {}
                b'.' if !seen_point && !seen_exponent => seen_point = true,
                b'e' | b'E' if seen_digit && !seen_exponent => seen_exponent = true,
                _ => break,
            }
            end += 1;
        }
        self.take(end).parse().ok()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_end_at_the_first_character_that_does_not_fit() {
        let mut scanner = Scanner("chr1\t10 -20 2.5e1x 7.5\n");
        assert_eq!(scanner.word(), Some("chr1"));
        assert_eq!(scanner.int(), Some(10));
        assert_eq!(scanner.int(), Some(-20));
        assert_eq!(scanner.float(), Some(25.0));
        assert_eq!(scanner.word(), Some("x"));
        assert_eq!(scanner.int(), Some(7));
        assert_eq!(scanner.float(), Some(0.5));
        assert_eq!(scanner.word(), None);
        assert_eq!(scanner.int(), None);
    }
}
