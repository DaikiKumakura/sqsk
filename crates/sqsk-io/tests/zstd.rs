//! Multi-frame zstd input is read completely.

use ruzstd::encoding::{CompressionLevel, compress_to_vec};
use std::io::Read;

#[test]
fn concatenated_zstd_frames_are_all_decoded_and_digested() {
    let a = b">a\nACGTACGT\n".repeat(100);
    let b = b">b\nTTTTGGGG\n".repeat(100);
    let mut raw = compress_to_vec(&a[..], CompressionLevel::Fastest);
    raw.extend(compress_to_vec(&b[..], CompressionLevel::Fastest));
    let mut input = sqsk_io::from_reader(Box::new(std::io::Cursor::new(raw.clone()))).unwrap();
    assert_eq!(input.compression, sqsk_io::Compression::Zstd);
    let mut out = Vec::new();
    input.reader.read_to_end(&mut out).unwrap();
    assert_eq!(out, [a, b].concat());
    assert_eq!(input.digest.byte_length(), raw.len() as u64);
    assert_eq!(
        input.digest.sha256_hex(),
        sqsk_hash::sha256(&raw)
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect::<String>()
    );
}
