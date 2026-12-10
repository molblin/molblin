use crate::{ChemError, ChemResult};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Folded bit or unfolded identifier to sorted (center atom, radius) pairs.
pub type MorganBitInfo = BTreeMap<u64, Vec<(usize, u32)>>;

fn invalid(message: &str) -> ChemError {
    ChemError::ValidationFailed {
        message: message.into(),
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
/// Fixed-width fingerprint with bit zero in the least significant bit of word zero.
#[serde(try_from = "BitVectorWire")]
pub struct BitVector {
    num_bits: usize,
    words: Vec<u64>,
}

#[derive(Deserialize)]
struct BitVectorWire {
    num_bits: usize,
    words: Vec<u64>,
}

impl TryFrom<BitVectorWire> for BitVector {
    type Error = ChemError;
    fn try_from(w: BitVectorWire) -> ChemResult<Self> {
        let tail = w.num_bits % 64;
        if w.words.len() != w.num_bits.div_ceil(64)
            || (tail != 0 && w.words.last().is_some_and(|v| v >> tail != 0))
        {
            return Err(invalid("invalid fingerprint word length or padding"));
        }
        Ok(Self {
            num_bits: w.num_bits,
            words: w.words,
        })
    }
}

impl BitVector {
    pub fn new(num_bits: usize) -> Self {
        Self {
            num_bits,
            words: vec![0; num_bits.div_ceil(64)],
        }
    }
    pub fn from_on_bits(num_bits: usize, bits: impl IntoIterator<Item = usize>) -> Self {
        let mut fp = Self::new(num_bits);
        for bit in bits {
            fp.set(bit);
        }
        fp
    }
    pub fn num_bits(&self) -> usize {
        self.num_bits
    }
    pub fn words(&self) -> &[u64] {
        &self.words
    }
    pub fn set(&mut self, index: usize) {
        if index < self.num_bits {
            self.words[index / 64] |= 1 << (index % 64);
        }
    }
    pub fn clear(&mut self, index: usize) {
        if index < self.num_bits {
            self.words[index / 64] &= !(1 << (index % 64));
        }
    }
    pub fn get(&self, index: usize) -> bool {
        index < self.num_bits && self.words[index / 64] & (1 << (index % 64)) != 0
    }
    pub fn num_on_bits(&self) -> usize {
        self.words.iter().map(|w| w.count_ones() as usize).sum()
    }
    pub fn is_empty(&self) -> bool {
        self.words.iter().all(|&w| w == 0)
    }
    pub fn on_bits(&self) -> Vec<usize> {
        let mut bits = Vec::new();
        for (i, &word) in self.words.iter().enumerate() {
            let mut w = word;
            while w != 0 {
                bits.push(64 * i + w.trailing_zeros() as usize);
                w &= w - 1;
            }
        }
        bits
    }
    fn combine<'a>(
        &'a self,
        other: &'a Self,
        op: fn(u64, u64) -> u64,
    ) -> ChemResult<impl Iterator<Item = u64> + 'a> {
        if self.num_bits != other.num_bits {
            return Err(invalid("fingerprint lengths differ"));
        }
        Ok(self
            .words
            .iter()
            .zip(&other.words)
            .map(move |(&a, &b)| op(a, b)))
    }
    fn bitwise(&self, other: &Self, op: fn(u64, u64) -> u64) -> ChemResult<Self> {
        Ok(Self {
            num_bits: self.num_bits,
            words: self.combine(other, op)?.collect(),
        })
    }
    pub fn and(&self, other: &Self) -> ChemResult<Self> {
        self.bitwise(other, |a, b| a & b)
    }
    pub fn or(&self, other: &Self) -> ChemResult<Self> {
        self.bitwise(other, |a, b| a | b)
    }
    pub fn xor(&self, other: &Self) -> ChemResult<Self> {
        self.bitwise(other, |a, b| a ^ b)
    }
    pub fn and_count(&self, other: &Self) -> ChemResult<usize> {
        Ok(self
            .combine(other, |a, b| a & b)?
            .map(|w| w.count_ones() as usize)
            .sum())
    }
    pub fn or_count(&self, other: &Self) -> ChemResult<usize> {
        Ok(self
            .combine(other, |a, b| a | b)?
            .map(|w| w.count_ones() as usize)
            .sum())
    }
    fn bytes(&self) -> impl Iterator<Item = u8> + '_ {
        self.words
            .iter()
            .flat_map(|w| w.to_le_bytes())
            .take(self.num_bits.div_ceil(8))
    }
    fn from_bytes(num_bits: usize, bytes: &[u8]) -> ChemResult<Self> {
        if bytes.len() != num_bits.div_ceil(8) {
            return Err(invalid("incorrect fingerprint byte length"));
        }
        let words = bytes
            .chunks(8)
            .map(|chunk| {
                let mut word = [0; 8];
                word[..chunk.len()].copy_from_slice(chunk);
                u64::from_le_bytes(word)
            })
            .collect();
        BitVectorWire { num_bits, words }.try_into()
    }
    /// Hexadecimal bytes in little-endian bit order (bit zero is 01).
    pub fn to_hex(&self) -> String {
        const HEX: &[u8; 16] = b"0123456789abcdef";
        self.bytes()
            .flat_map(|b| {
                [
                    HEX[(b >> 4) as usize] as char,
                    HEX[(b & 15) as usize] as char,
                ]
            })
            .collect()
    }
    pub fn from_hex(num_bits: usize, hex: &str) -> ChemResult<Self> {
        let mut bytes = Vec::new();
        let (pairs, remainder) = hex.as_bytes().as_chunks::<2>();
        if !remainder.is_empty() || pairs.len() != num_bits.div_ceil(8) {
            return Err(invalid("incorrect hexadecimal length"));
        }
        for pair in pairs {
            let nibble = |b: u8| {
                (b as char)
                    .to_digit(16)
                    .ok_or_else(|| invalid("invalid hexadecimal digit"))
            };
            bytes.push((nibble(pair[0])? * 16 + nibble(pair[1])?) as u8);
        }
        Self::from_bytes(num_bits, &bytes)
    }
    /// RFC 4648 padded Base64 of the same bytes as `to_hex`.
    pub fn to_base64(&self) -> String {
        let bytes: Vec<_> = self.bytes().collect();
        let mut out = String::new();
        for chunk in bytes.chunks(3) {
            let n = u32::from_be_bytes([
                0,
                chunk[0],
                *chunk.get(1).unwrap_or(&0),
                *chunk.get(2).unwrap_or(&0),
            ]);
            for i in 0..4 {
                out.push(if i <= chunk.len() {
                    BASE64[((n >> (18 - 6 * i)) & 63) as usize] as char
                } else {
                    '='
                });
            }
        }
        out
    }
    pub fn from_base64(num_bits: usize, b64: &str) -> ChemResult<Self> {
        let len = num_bits.div_ceil(8);
        let (quads, remainder) = b64.as_bytes().as_chunks::<4>();
        if !remainder.is_empty() || quads.len() != len.div_ceil(3) {
            return Err(invalid("incorrect Base64 length"));
        }
        let mut bytes = Vec::new();
        for chunk in quads {
            let take = (len - bytes.len()).min(3);
            let mut n = 0u32;
            for (i, &b) in chunk.iter().enumerate() {
                let v = if i <= take {
                    BASE64
                        .iter()
                        .position(|&c| c == b)
                        .ok_or_else(|| invalid("invalid Base64 digit"))?
                } else if b == b'=' {
                    0
                } else {
                    return Err(invalid("invalid Base64 padding"));
                };
                n = n << 6 | v as u32;
            }
            if n.trailing_zeros() < 8 * (3 - take) as u32 {
                return Err(invalid("nonzero Base64 padding bits"));
            }
            bytes.extend_from_slice(&n.to_be_bytes()[1..1 + take]);
        }
        Self::from_bytes(num_bits, &bytes)
    }
}
const BASE64: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

#[derive(Debug, Clone, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
/// Sparse, ordered fingerprint counts. Zero entries are omitted.
#[serde(from = "BTreeMap<u64, u32>")]
pub struct CountVector(BTreeMap<u64, u32>);
impl From<BTreeMap<u64, u32>> for CountVector {
    fn from(counts: BTreeMap<u64, u32>) -> Self {
        Self::from_counts(counts)
    }
}
impl CountVector {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn from_counts(mut counts: BTreeMap<u64, u32>) -> Self {
        counts.retain(|_, v| *v != 0);
        Self(counts)
    }
    pub fn increment(&mut self, id: u64, delta: u32) {
        if delta != 0 {
            let v = self.0.entry(id).or_default();
            *v = v.saturating_add(delta);
        }
    }
    pub fn get(&self, id: u64) -> u32 {
        self.0.get(&id).copied().unwrap_or(0)
    }
    pub fn len(&self) -> usize {
        self.0.len()
    }
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
    pub fn total_count(&self) -> u64 {
        self.0.values().map(|&v| u64::from(v)).sum()
    }
    pub fn nonzero_elements(&self) -> &BTreeMap<u64, u32> {
        &self.0
    }
    pub fn to_bit_vector(&self, num_bits: usize) -> BitVector {
        if num_bits == 0 {
            return BitVector::new(0);
        }
        BitVector::from_on_bits(
            num_bits,
            self.0.keys().map(|id| (id % num_bits as u64) as usize),
        )
    }
    pub fn to_folded_counts(&self, num_bits: usize) -> Vec<u32> {
        let mut counts = vec![0u32; num_bits];
        if num_bits > 0 {
            for (id, v) in &self.0 {
                let bucket = &mut counts[(id % num_bits as u64) as usize];
                *bucket = bucket.saturating_add(*v);
            }
        }
        counts
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn word_boundaries_and_set_operations() -> ChemResult<()> {
        let mut a = BitVector::from_on_bits(65, [0, 63, 64, 65, usize::MAX]);
        let b = BitVector::from_on_bits(65, [0, 1, 64]);
        assert_eq!(a.words(), &[1 | 1 << 63, 1]);
        assert_eq!(a.and(&b)?.on_bits(), [0, 64]);
        assert_eq!(a.or(&b)?.on_bits(), [0, 1, 63, 64]);
        assert_eq!(a.xor(&b)?.on_bits(), [1, 63]);
        assert_eq!(a.and_count(&b)?, 2);
        assert_eq!(a.or_count(&b)?, 4);
        a.clear(64);
        a.clear(usize::MAX);
        assert!(!a.get(64) && !a.get(usize::MAX));
        assert!(a.or(&BitVector::new(64)).is_err());
        Ok(())
    }

    #[test]
    fn encoding_rejects_invalid_lengths_and_padding() -> ChemResult<()> {
        for n in [0, 1, 8, 9, 16, 24, 63, 64, 65, 167, 2048] {
            let b = BitVector::from_on_bits(n, (0..n).step_by(3));
            assert_eq!(BitVector::from_hex(n, &b.to_hex())?, b);
            assert_eq!(BitVector::from_base64(n, &b.to_base64())?, b);
            assert_eq!(
                serde_json::from_value::<BitVector>(serde_json::to_value(&b).unwrap()).unwrap(),
                b
            );
        }
        let b = BitVector::from_on_bits(9, [0, 7, 8]);
        assert_eq!(b.to_hex(), "8101");
        assert_eq!(b.to_base64(), "gQE=");
        for s in ["", "01", "0102", "x001", "101", "❌"] {
            assert!(BitVector::from_hex(9, s).is_err());
        }
        for s in ["", "gQF=", "gQI=", "gQE!", "=QE=", "gQE", "gQ=="] {
            assert!(BitVector::from_base64(9, s).is_err());
        }
        for s in [
            r#"{"num_bits":1,"words":[2]}"#,
            r#"{"num_bits":0,"words":[0]}"#,
            r#"{"num_bits":1,"words":[]}"#,
        ] {
            assert!(serde_json::from_str::<BitVector>(s).is_err());
        }
        Ok(())
    }

    #[test]
    fn counts_saturate_and_fold_portably() {
        let mut c = CountVector::from_counts([(4, 0), (1, 5), (u64::MAX, 1)].into());
        c.increment(3, 0);
        c.increment(1, u32::MAX);
        c.increment(u64::MAX, 2);
        assert_eq!(c.len(), 2);
        assert_eq!(c.get(1), u32::MAX);
        assert_eq!(c.total_count(), u64::from(u32::MAX) + 3);
        assert_eq!(c.to_bit_vector(7).on_bits(), [1]);
        assert_eq!(c.to_folded_counts(7), [0, u32::MAX, 0, 0, 0, 0, 0]);
        assert!(c.to_bit_vector(0).is_empty());
        assert!(c.to_folded_counts(0).is_empty());
        let loaded: CountVector = serde_json::from_str(r#"{"1":0,"2":1}"#).unwrap();
        assert_eq!(loaded.len(), 1);
    }
}
