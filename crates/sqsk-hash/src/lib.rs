//! Versioned hash registry for SQSK.
//!
//! The crate separates the five hashing roles required by the specification:
//! element identity hashing ([`ElementHasher`]), algorithm-specific
//! deterministic randomisation ([`mix64`], [`SplitMix64`]), source integrity
//! hashing ([`sha256`]), keyed hash domains ([`hmac_sha256`]), and
//! content-addressed identifiers (built on [`sha256`] by higher layers).

#![forbid(unsafe_code)]

mod murmur3;

pub use murmur3::{murmur3_x64_128, murmur3_x64_128_seed64};

use hmac::{Hmac, Mac};
use sha2::{Digest, Sha256};

/// Stable identifiers of hash algorithms. The numeric value is part of the
/// SQSK wire format and must never be reassigned.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(u16)]
pub enum HashAlgorithm {
    /// XXH3-64 with a 64-bit seed.
    Xxh3_64 = 1,
    /// XXH3-128 with a 64-bit seed; the low 64 bits are used where 64 bits are required.
    Xxh3_128 = 2,
    /// MurmurHash3_x64_128, lane `h1`, 32-bit seed (sourmash compatible).
    SourmashMurmur64 = 3,
    /// SHA-256 (integrity and content addressing).
    Sha256 = 4,
    /// HMAC-SHA-256 truncated to 64 bits (controlled, keyed hash domains).
    HmacSha256_64 = 5,
}

impl HashAlgorithm {
    /// Stable registry name.
    pub fn name(self) -> &'static str {
        match self {
            Self::Xxh3_64 => "native_xxh3_64",
            Self::Xxh3_128 => "native_xxh3_128",
            Self::SourmashMurmur64 => "sourmash_compatible",
            Self::Sha256 => "cryptographic",
            Self::HmacSha256_64 => "keyed",
        }
    }

    /// Parse a wire identifier.
    pub fn from_id(id: u16) -> Option<Self> {
        Some(match id {
            1 => Self::Xxh3_64,
            2 => Self::Xxh3_128,
            3 => Self::SourmashMurmur64,
            4 => Self::Sha256,
            5 => Self::HmacSha256_64,
            _ => return None,
        })
    }

    /// Parse a registry name.
    pub fn from_name(name: &str) -> Option<Self> {
        [
            Self::Xxh3_64,
            Self::Xxh3_128,
            Self::SourmashMurmur64,
            Self::Sha256,
            Self::HmacSha256_64,
        ]
        .into_iter()
        .find(|a| a.name() == name)
    }
}

/// XXH3-64 with seed.
pub fn xxh3_64(data: &[u8], seed: u64) -> u64 {
    xxhash_rust::xxh3::xxh3_64_with_seed(data, seed)
}

/// XXH3-128 with seed.
pub fn xxh3_128(data: &[u8], seed: u64) -> u128 {
    xxhash_rust::xxh3::xxh3_128_with_seed(data, seed)
}

/// SHA-256 digest.
pub fn sha256(data: &[u8]) -> [u8; 32] {
    Sha256::digest(data).into()
}

/// HMAC-SHA-256.
pub fn hmac_sha256(key: &[u8], data: &[u8]) -> [u8; 32] {
    let mut mac = Hmac::<Sha256>::new_from_slice(key).expect("HMAC accepts any key length");
    mac.update(data);
    mac.finalize().into_bytes().into()
}

/// sourmash `hash_murmur`: lane `h1` of MurmurHash3_x64_128.
pub fn sourmash_hash(data: &[u8], seed: u32) -> u64 {
    murmur3_x64_128(data, seed).0
}

/// Streaming SHA-256 for source-file integrity.
#[derive(Clone, Default)]
pub struct Sha256Stream(Sha256);

impl Sha256Stream {
    /// New hasher.
    pub fn new() -> Self {
        Self(Sha256::new())
    }
    /// Feed bytes.
    pub fn update(&mut self, data: &[u8]) {
        self.0.update(data);
    }
    /// Finish.
    pub fn finalize(self) -> [u8; 32] {
        self.0.finalize().into()
    }
}

/// Error for invalid hasher configurations.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum HashError {
    /// The algorithm cannot be used for 64-bit element hashing.
    NotAnElementHash(HashAlgorithm),
    /// A keyed algorithm was configured without a key.
    MissingKey,
    /// The seed does not fit the algorithm's seed width.
    SeedOutOfRange {
        /// Algorithm.
        algorithm: HashAlgorithm,
        /// Seed given.
        seed: u64,
    },
}

impl std::fmt::Display for HashError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NotAnElementHash(a) => {
                write!(f, "{} cannot be used as a 64-bit element hash", a.name())
            }
            Self::MissingKey => write!(f, "keyed hash domain requires a key"),
            Self::SeedOutOfRange { algorithm, seed } => {
                write!(f, "seed {seed} out of range for {}", algorithm.name())
            }
        }
    }
}

impl std::error::Error for HashError {}

/// Deterministic 64-bit element hasher with explicit domain separation.
///
/// Native algorithms hash `len(domain) as u32 LE || domain || element`, so
/// identical canonical elements in different hash domains never collide by
/// construction. The sourmash-compatible algorithm hashes the raw element
/// bytes with no domain prefix, because parity with sourmash requires it; its
/// domain is still recorded in metadata.
#[derive(Clone, Debug)]
pub struct ElementHasher {
    algorithm: HashAlgorithm,
    seed: u64,
    domain: String,
    prefix: Vec<u8>,
    key: Option<Vec<u8>>,
}

impl ElementHasher {
    /// Create an unkeyed element hasher.
    pub fn new(algorithm: HashAlgorithm, seed: u64, domain: &str) -> Result<Self, HashError> {
        match algorithm {
            HashAlgorithm::Sha256 => return Err(HashError::NotAnElementHash(algorithm)),
            HashAlgorithm::HmacSha256_64 => return Err(HashError::MissingKey),
            HashAlgorithm::SourmashMurmur64 if seed > u64::from(u32::MAX) => {
                return Err(HashError::SeedOutOfRange { algorithm, seed });
            }
            _ => {}
        }
        Ok(Self::build(algorithm, seed, domain, None))
    }

    /// Create a keyed (HMAC-SHA-256) element hasher. The key is never serialized.
    pub fn keyed(key: &[u8], domain: &str) -> Self {
        Self::build(HashAlgorithm::HmacSha256_64, 0, domain, Some(key.to_vec()))
    }

    fn build(algorithm: HashAlgorithm, seed: u64, domain: &str, key: Option<Vec<u8>>) -> Self {
        let mut prefix = Vec::with_capacity(4 + domain.len());
        prefix.extend_from_slice(&(domain.len() as u32).to_le_bytes());
        prefix.extend_from_slice(domain.as_bytes());
        Self {
            algorithm,
            seed,
            domain: domain.to_owned(),
            prefix,
            key,
        }
    }

    /// Algorithm.
    pub fn algorithm(&self) -> HashAlgorithm {
        self.algorithm
    }
    /// Seed.
    pub fn seed(&self) -> u64 {
        self.seed
    }
    /// Hash domain.
    pub fn domain(&self) -> &str {
        &self.domain
    }

    /// Hash one canonical element to 64 bits.
    pub fn hash(&self, element: &[u8]) -> u64 {
        match self.algorithm {
            HashAlgorithm::SourmashMurmur64 => sourmash_hash(element, self.seed as u32),
            HashAlgorithm::Xxh3_64 => {
                // One-shot hashing over a stack buffer for short elements;
                // identical output to the streaming path.
                let total = self.prefix.len() + element.len();
                if total <= 256 {
                    let mut buf = [0u8; 256];
                    buf[..self.prefix.len()].copy_from_slice(&self.prefix);
                    buf[self.prefix.len()..total].copy_from_slice(element);
                    xxhash_rust::xxh3::xxh3_64_with_seed(&buf[..total], self.seed)
                } else {
                    let mut h = xxhash_rust::xxh3::Xxh3::with_seed(self.seed);
                    h.update(&self.prefix);
                    h.update(element);
                    h.digest()
                }
            }
            HashAlgorithm::Xxh3_128 => {
                let mut h = xxhash_rust::xxh3::Xxh3::with_seed(self.seed);
                h.update(&self.prefix);
                h.update(element);
                h.digest128() as u64
            }
            HashAlgorithm::HmacSha256_64 => {
                let key = self.key.as_deref().expect("keyed hasher always has a key");
                let mut mac = Hmac::<Sha256>::new_from_slice(key).expect("any key length");
                mac.update(&self.prefix);
                mac.update(element);
                let out = mac.finalize().into_bytes();
                u64::from_le_bytes(out[..8].try_into().expect("8 bytes"))
            }
            HashAlgorithm::Sha256 => unreachable!("rejected at construction"),
        }
    }
}

/// Stafford variant 13 / SplitMix64 finaliser: a bijective 64-bit mixer used
/// for algorithm-specific deterministic randomisation.
#[inline]
pub fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// SplitMix64 pseudorandom generator (Steele, Lea & Flood 2014), used where a
/// sketch needs a deterministic stream of values derived from one hash.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    /// Seeded generator.
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }
    /// Next 64-bit value.
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        mix64(self.state)
    }
    /// Uniform double in [0, 1) with 53 random bits.
    pub fn next_f64(&mut self) -> f64 {
        (self.next() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }
}

/// Probability that at least one collision occurs among `n` distinct
/// elements hashed uniformly to `bits` bits (birthday bound,
/// `1 - exp(-n(n-1) / 2^(bits+1))`).
pub fn collision_probability(n: f64, bits: u32) -> f64 {
    let space = 2f64.powi(bits as i32);
    -(-(n * (n - 1.0)) / (2.0 * space)).exp_m1()
}

/// Expected number of colliding pairs among `n` elements in `bits` bits.
pub fn expected_collisions(n: f64, bits: u32) -> f64 {
    n * (n - 1.0) / (2.0 * 2f64.powi(bits as i32))
}
