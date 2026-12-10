//! Parity with samtools 1.25: reads from the BAM (written by samtools) and
//! from the SAM equal `samtools fastq` output record for record.

use sqsk_alignment::{AlignmentReader, Kind, sniff};
use sqsk_fastx::Record;
use std::io::{BufReader, Read};

fn dir() -> String {
    concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference-parity/alignment/"
    )
    .to_string()
}

fn expected() -> Vec<Record> {
    let f = std::fs::File::open(format!("{}expected.fastq", dir())).unwrap();
    let mut r = sqsk_fastx::Reader::new(BufReader::new(f));
    let mut out = Vec::new();
    let mut rec = Record::default();
    while r.next_record(&mut rec).unwrap() {
        out.push(rec.clone());
    }
    out
}

fn read_all(kind: Kind, bytes: Vec<u8>) -> (Vec<Record>, sqsk_alignment::AlignmentStats) {
    assert_eq!(sniff(&bytes), Some(kind));
    let mut r = AlignmentReader::new(kind, Box::new(std::io::Cursor::new(bytes))).unwrap();
    let mut out = Vec::new();
    let mut rec = Record::default();
    while r.next_record(&mut rec).unwrap() {
        out.push(rec.clone());
    }
    (out, r.stats())
}

#[test]
fn bam_reads_equal_samtools_fastq() {
    let raw = std::fs::read(format!("{}input.bam", dir())).unwrap();
    let mut bam = Vec::new();
    flate2::read::MultiGzDecoder::new(&raw[..])
        .read_to_end(&mut bam)
        .unwrap();
    let (got, stats) = read_all(Kind::Bam, bam);
    let want = expected();
    assert_eq!(got.len(), want.len());
    for (g, w) in got.iter().zip(&want) {
        assert_eq!(g, w, "{}", String::from_utf8_lossy(&w.header));
    }
    assert!(stats.secondary > 0 && stats.supplementary > 0);
}

#[test]
fn sam_reads_equal_samtools_fastq_up_to_case() {
    let sam = std::fs::read(format!("{}input.sam", dir())).unwrap();
    let (got, _) = read_all(Kind::Sam, sam);
    let want = expected();
    assert_eq!(got.len(), want.len());
    let mut lower = 0;
    for (g, w) in got.iter().zip(&want) {
        assert_eq!(g.header, w.header);
        assert_eq!(g.qual, w.qual);
        // BAM stores upper case only; SAM keeps the input case.
        assert_eq!(g.seq.to_ascii_uppercase(), w.seq);
        lower += usize::from(g.seq.iter().any(u8::is_ascii_lowercase));
    }
    assert!(lower > 0, "fixture has lower-case bases");
}

#[test]
fn missing_seq_on_primary_is_an_error() {
    let sam = b"@HD\tVN:1.6\n@SQ\tSN:c\tLN:100\nr1\t0\tc\t1\t60\t4M\t*\t0\t0\t*\t*\n".to_vec();
    let mut r = AlignmentReader::new(
        Kind::Sam,
        Box::new(BufReader::new(std::io::Cursor::new(sam))),
    )
    .unwrap();
    let e = r.next_record(&mut Record::default()).unwrap_err();
    assert!(e.0.contains("without SEQ"), "{e}");
    assert_eq!(sniff(b">fasta"), None);
    assert_eq!(sniff(b"@read1\nACGT"), None);
}

fn drain(kind: Kind, bytes: Vec<u8>) {
    if let Ok(mut r) = AlignmentReader::new(kind, Box::new(std::io::Cursor::new(bytes))) {
        let mut rec = Record::default();
        for _ in 0..10_000 {
            match r.next_record(&mut rec) {
                Ok(true) => {}
                _ => break,
            }
        }
    }
}

proptest::proptest! {
    #![proptest_config(proptest::prelude::ProptestConfig::with_cases(
        std::env::var("SQSK_PROPTEST_CASES").ok().and_then(|v| v.parse().ok()).unwrap_or(256)))]
    /// Corrupted BAM or SAM content yields errors, never panics.
    #[test]
    fn corrupted_input_never_panics(
        edits in proptest::collection::vec((0usize..60_000, proptest::prelude::any::<u8>()), 1..20),
        cut in 0usize..200_000,
        sam in proptest::prelude::any::<bool>(),
    ) {
        let mut bytes = if sam {
            std::fs::read(format!("{}input.sam", dir())).unwrap()
        } else {
            let raw = std::fs::read(format!("{}input.bam", dir())).unwrap();
            let mut b = Vec::new();
            flate2::read::MultiGzDecoder::new(&raw[..]).read_to_end(&mut b).unwrap();
            b
        };
        for (i, v) in edits {
            let n = bytes.len();
            bytes[i % n] = v;
        }
        bytes.truncate(cut.max(4));
        drain(if sam { Kind::Sam } else { Kind::Bam }, bytes);
    }
}

#[test]
fn positions_equal_bedtools_bamtobed() {
    let tsv = std::fs::read_to_string(format!("{}expected_positions.tsv", dir())).unwrap();
    let rows: Vec<Vec<&str>> = tsv.lines().map(|l| l.split('\t').collect()).collect();
    let raw = std::fs::read(format!("{}input.bam", dir())).unwrap();
    let mut bam = Vec::new();
    flate2::read::MultiGzDecoder::new(&raw[..])
        .read_to_end(&mut bam)
        .unwrap();
    let mut clipped = 0;
    for (anchor, col) in [
        (sqsk_profile::Anchor::Leftmost, 1),
        (sqsk_profile::Anchor::FivePrime, 2),
    ] {
        let mut r =
            AlignmentReader::new(Kind::Bam, Box::new(std::io::Cursor::new(bam.clone()))).unwrap();
        let mut buf = Vec::new();
        let mut got = Vec::new();
        while let Some(kept) = r.next_position(anchor, &mut buf).unwrap() {
            if kept {
                got.push(buf.clone());
            }
        }
        assert_eq!(got.len(), rows.len());
        for (g, row) in got.iter().zip(&rows) {
            let mut want = row[0].as_bytes().to_vec();
            want.push(0);
            want.extend_from_slice(&row[col].parse::<i64>().unwrap().to_le_bytes());
            want.push(row[3].as_bytes()[0]);
            assert_eq!(g, &want, "{row:?}");
            clipped += usize::from(row[1] != row[2]);
        }
    }
    assert!(clipped > 20, "fixture exercises clips and reverse strands");
}

fn bam_bytes() -> Vec<u8> {
    let raw = std::fs::read(format!("{}input.bam", dir())).unwrap();
    let mut bam = Vec::new();
    flate2::read::MultiGzDecoder::new(&raw[..])
        .read_to_end(&mut bam)
        .unwrap();
    bam
}

fn strict() -> sqsk_alignment::Filter {
    sqsk_alignment::Filter {
        exclude_duplicates: true,
        exclude_qcfail: true,
        min_mapq: 20,
        read_group: Some("rg1".into()),
    }
}

/// `samtools view -F 0x600 -q 20 -r rg1 | samtools fastq`.
#[test]
fn filtered_reads_equal_samtools_view_filters() {
    let mut r = AlignmentReader::new(Kind::Bam, Box::new(std::io::Cursor::new(bam_bytes())))
        .unwrap()
        .with_filter(strict());
    let f = std::fs::File::open(format!("{}expected_filtered.fastq", dir())).unwrap();
    let mut want = sqsk_fastx::Reader::new(BufReader::new(f));
    let (mut g, mut w) = (Record::default(), Record::default());
    let mut n = 0;
    while r.next_record(&mut g).unwrap() {
        assert!(want.next_record(&mut w).unwrap());
        assert_eq!(g, w);
        n += 1;
    }
    assert!(!want.next_record(&mut w).unwrap());
    assert_eq!(n, 131);
    assert!(r.stats().excluded > 0);
}

#[test]
fn filtered_positions_equal_bedtools() {
    let tsv = std::fs::read_to_string(format!("{}expected_positions_filtered.tsv", dir())).unwrap();
    let mut r = AlignmentReader::new(Kind::Bam, Box::new(std::io::Cursor::new(bam_bytes())))
        .unwrap()
        .with_filter(strict());
    let mut buf = Vec::new();
    let mut got = Vec::new();
    while let Some(kept) = r
        .next_position(sqsk_profile::Anchor::FivePrime, &mut buf)
        .unwrap()
    {
        if kept {
            got.push(buf.clone());
        }
    }
    let want: Vec<Vec<u8>> = tsv
        .lines()
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let mut e = f[0].as_bytes().to_vec();
            e.push(0);
            e.extend_from_slice(&f[2].parse::<i64>().unwrap().to_le_bytes());
            e.push(f[3].as_bytes()[0]);
            e
        })
        .collect();
    assert_eq!(got, want);
}
