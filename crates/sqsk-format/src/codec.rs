//! Payload codecs with decompression-bomb protection.

use crate::FormatError;
use crate::registry::Codec;
use std::io::Read;

/// Compress `data` with `codec`. Compression never changes semantic identity:
/// sketch identity is defined on the uncompressed payload.
pub fn compress(codec: Codec, data: &[u8]) -> Vec<u8> {
    match codec {
        Codec::Uncompressed => data.to_vec(),
        Codec::Zstd => {
            ruzstd::encoding::compress_to_vec(data, ruzstd::encoding::CompressionLevel::Fastest)
        }
        Codec::Gzip => {
            use flate2::write::GzEncoder;
            use std::io::Write;
            // mtime = 0 and no file name keep the output deterministic.
            let mut e = flate2::GzBuilder::new()
                .mtime(0)
                .write(Vec::new(), flate2::Compression::default());
            e.write_all(data).expect("in-memory write");
            let _: &GzEncoder<Vec<u8>> = &e;
            e.finish().expect("in-memory write")
        }
    }
}

/// Decompress, requiring exactly `expected_len` bytes and never producing more
/// than `limit` bytes.
pub fn decompress(
    codec: Codec,
    data: &[u8],
    expected_len: u64,
    limit: u64,
) -> Result<Vec<u8>, FormatError> {
    if expected_len > limit {
        return Err(FormatError::LimitExceeded(format!(
            "uncompressed length {expected_len} > limit {limit}"
        )));
    }
    let out = match codec {
        Codec::Uncompressed => data.to_vec(),
        Codec::Zstd => {
            let dec = ruzstd::decoding::StreamingDecoder::new(data)
                .map_err(|e| FormatError::Corrupt(format!("zstd: {e}")))?;
            read_bounded(dec, expected_len)?
        }
        Codec::Gzip => read_bounded(flate2::read::GzDecoder::new(data), expected_len)?,
    };
    if out.len() as u64 != expected_len {
        return Err(FormatError::Corrupt(format!(
            "decompressed {} bytes, expected {expected_len}",
            out.len()
        )));
    }
    Ok(out)
}

fn read_bounded<R: Read>(r: R, expected_len: u64) -> Result<Vec<u8>, FormatError> {
    let mut out = Vec::with_capacity(expected_len.min(1 << 20) as usize);
    r.take(expected_len + 1)
        .read_to_end(&mut out)
        .map_err(|e| FormatError::Corrupt(format!("decompression: {e}")))?;
    Ok(out)
}
