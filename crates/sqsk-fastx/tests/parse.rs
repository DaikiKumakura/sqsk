//! FASTA/FASTQ parser tests.

use proptest::prelude::*;
use sqsk_fastx::*;

fn all(input: &[u8]) -> Result<(Option<Format>, Vec<Record>), ParseError> {
    let mut r = Reader::new(input);
    let mut out = Vec::new();
    let mut rec = Record::default();
    while r.next_record(&mut rec)? {
        out.push(rec.clone());
    }
    Ok((r.format(), out))
}

#[test]
fn fasta_multiline_crlf() {
    let (f, recs) = all(b">s1 desc\r\nACGT\r\nAC\r\n\r\n>s2\nGG\n").unwrap();
    assert_eq!(f, Some(Format::Fasta));
    assert_eq!(recs.len(), 2);
    assert_eq!(recs[0].seq, b"ACGTAC");
    assert_eq!(recs[0].id(), b"s1");
    assert_eq!(recs[1].seq, b"GG");
    assert!(recs[0].qual.is_none());
}

#[test]
fn fastq_valid() {
    let (f, recs) = all(b"@r1 x\nACGT\n+\nIIII\n@r2\nA\n+r2\n#\n").unwrap();
    assert_eq!(f, Some(Format::Fastq));
    assert_eq!(recs.len(), 2);
    assert_eq!(recs[1].qual.as_deref(), Some(&b"#"[..]));
}

#[test]
fn fastq_errors_are_reported() {
    for bad in [
        &b"@r1\nACGT\n+\nIII\n"[..],
        b"@r1\nACGT\n+\n",
        b"@r1\nACGT\n",
        b"@r1\nACGT\nIIII\nIIII\n",
        b"@r1\nAC\n+\nII\nxx\n",
        b"@\nAC\n+\nII\n",
        b"@r1\nAC\n+\nI\x07\n",
        b"hello\n",
    ] {
        assert!(all(bad).is_err(), "{:?}", String::from_utf8_lossy(bad));
    }
}

#[test]
fn empty_input() {
    assert_eq!(all(b"").unwrap().1.len(), 0);
    assert_eq!(all(b"\n\n").unwrap().1.len(), 0);
}

proptest! {
    #[test]
    fn fastq_roundtrip(recs in proptest::collection::vec(("[A-Za-z0-9_]{1,12}", "[ACGTN]{0,80}"), 1..20)) {
        let mut text = Vec::new();
        for (id, seq) in &recs {
            text.extend_from_slice(format!("@{id}\n{seq}\n+\n{}\n", "I".repeat(seq.len())).as_bytes());
        }
        let (_, parsed) = all(&text).unwrap();
        prop_assert_eq!(parsed.len(), recs.len());
        for (p, (id, seq)) in parsed.iter().zip(&recs) {
            prop_assert_eq!(p.id(), id.as_bytes());
            prop_assert_eq!(&p.seq, seq.as_bytes());
        }
    }

    #[test]
    fn arbitrary_bytes_never_panic(data in proptest::collection::vec(any::<u8>(), 0..300)) {
        let _ = all(&data);
    }
}
