//! First two bytes select a block type (little endian); the rest is the
//! payload. Decoding never panics, and re-encoding what decodes is stable.
#![no_main]

use libfuzzer_sys::fuzz_target;
use sqsk_core::AnySketch;

fuzz_target!(|data: &[u8]| {
    if data.len() < 2 {
        return;
    }
    let t = u16::from_le_bytes([data[0], data[1]]);
    if let Ok(Some(s)) = AnySketch::decode(t, &data[2..]) {
        let _ = s.estimate();
        let again = AnySketch::decode(t, &s.encode()).expect("re-encoded payload decodes");
        assert_eq!(again.as_ref(), Some(&s));
    }
});
