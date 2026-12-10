//! Any byte string: reading never panics; what reads re-serializes and reads
//! back to the same sketches.
#![no_main]

use libfuzzer_sys::fuzz_target;
use sqsk_core::SketchSet;
use sqsk_format::registry::Codec;

fuzz_target!(|data: &[u8]| {
    if let Ok(s) = SketchSet::from_bytes(data) {
        let bytes = s.to_bytes(Codec::Uncompressed).expect("re-serialize");
        let back = SketchSet::from_bytes(&bytes).expect("re-read");
        assert_eq!(back.sketches(), s.sketches());
    }
});
