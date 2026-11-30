pub mod bloch;

pub fn index_to_bin(i: usize, n: usize) -> String {
    (0..n)
        .rev()
        .map(|bit| if ((i >> bit) & 1) == 1 { '1' } else { '0' })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::index_to_bin;

    #[test]
    fn index_to_bin_is_big_endian() {
        assert_eq!(index_to_bin(6, 3), "110");
        assert_eq!(index_to_bin(1, 3), "001");
        assert_eq!(index_to_bin(0, 4), "0000");
    }
}
