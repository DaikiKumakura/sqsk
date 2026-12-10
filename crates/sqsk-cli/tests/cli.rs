//! Black-box tests of the `sqsk` binary.

use std::path::PathBuf;
use std::process::{Command, Output};

fn sqsk(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_sqsk"))
        .args(args)
        .output()
        .expect("run sqsk")
}

fn dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join("sqsk-cli-tests").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn s(p: &std::path::Path) -> String {
    p.to_string_lossy().into_owned()
}

const FASTQ: &str = "@r1/1\nACGTACGTACGTACGTACGTACGTACGTACGTAC\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n@r2/2\nTTTTGGGGCCCCAAAATTTTGGGGCCCCAAAAGG\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n";

#[test]
fn build_stats_inspect_verify_merge() {
    let d = dir("main");
    let fq = d.join("a.fq");
    std::fs::write(&fq, FASTQ).unwrap();
    let out = d.join("a.sqsk");
    let o = sqsk(&[
        "build",
        &s(&fq),
        "-k",
        "21",
        "--sketch",
        "ell",
        "--sketch",
        "hll:10",
        "--sketch",
        "exact",
        "-o",
        &s(&out),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    // refusing to overwrite without --force
    let o = sqsk(&["build", &s(&fq), "-o", &s(&out)]);
    assert_eq!(o.status.code(), Some(1));
    // stats --json
    let o = sqsk(&["stats", "--json", &s(&out)]);
    assert!(o.status.success());
    let v: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
    assert_eq!(v["exact"]["records"], 2);
    assert_eq!(v["exact"]["elements"], 28);
    assert_eq!(v["estimates"][2]["status"], "Exact");
    // stats human and tsv
    assert!(sqsk(&["stats", &s(&out)]).status.success());
    let o = sqsk(&["stats", "--tsv", &s(&out)]);
    assert_eq!(String::from_utf8(o.stdout).unwrap().lines().count(), 4);
    // inspect
    let o = sqsk(&["inspect", &s(&out)]);
    let v: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
    assert_eq!(v["blocks"].as_array().unwrap().len(), 3);
    assert_eq!(v["metadata"]["profiles"][0]["profile_id"], "dna-kmer");
    // verify with source
    let o = sqsk(&["verify", &s(&out), "--source", &s(&fq)]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let other = d.join("other.fq");
    std::fs::write(&other, "@x\nA\n+\nI\n").unwrap();
    assert_eq!(
        sqsk(&["verify", &s(&out), "--source", &s(&other)])
            .status
            .code(),
        Some(3)
    );
    // corruption is detected with exit code 3
    let mut bytes = std::fs::read(&out).unwrap();
    let mid = bytes.len() / 2;
    bytes[mid] ^= 0xff;
    let bad = d.join("bad.sqsk");
    std::fs::write(&bad, &bytes).unwrap();
    assert_eq!(sqsk(&["verify", &s(&bad)]).status.code(), Some(3));
    // merge
    let fq2 = d.join("b.fq");
    std::fs::write(
        &fq2,
        "@r3\nGATTACAGATTACAGATTACAGATTACA\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIII\n",
    )
    .unwrap();
    let out2 = d.join("b.sqsk");
    assert!(
        sqsk(&[
            "build",
            &s(&fq2),
            "-k",
            "21",
            "--sketch",
            "ell",
            "--sketch",
            "hll:10",
            "--sketch",
            "exact",
            "-o",
            &s(&out2)
        ])
        .status
        .success()
    );
    let merged = d.join("m.sqsk");
    let o = sqsk(&["merge", &s(&out), &s(&out2), "-o", &s(&merged)]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let v: serde_json::Value =
        serde_json::from_slice(&sqsk(&["stats", "--json", &s(&merged)]).stdout).unwrap();
    assert_eq!(v["exact"]["records"], 3);
    let v: serde_json::Value =
        serde_json::from_slice(&sqsk(&["inspect", &s(&merged)]).stdout).unwrap();
    assert_eq!(
        v["metadata"]["provenance"]["parents"]
            .as_array()
            .unwrap()
            .len(),
        2
    );
    // merging a file with itself is idempotent: the same source is not
    // counted twice (MEMO section 20)
    let same = d.join("y.sqsk");
    assert!(
        sqsk(&["merge", &s(&out), &s(&out), "-o", &s(&same)])
            .status
            .success()
    );
    let v1: serde_json::Value =
        serde_json::from_slice(&sqsk(&["stats", "--json", &s(&out)]).stdout).unwrap();
    let v2: serde_json::Value =
        serde_json::from_slice(&sqsk(&["stats", "--json", &s(&same)]).stdout).unwrap();
    assert_eq!(v1["exact"], v2["exact"]);
    assert_eq!(v1["estimates"], v2["estimates"]);
    // provenance lists only direct parents, not grandparents
    let mm = d.join("mm.sqsk");
    assert!(
        sqsk(&["merge", &s(&merged), &s(&out), "-o", &s(&mm)])
            .status
            .success()
    );
    let v: serde_json::Value = serde_json::from_slice(&sqsk(&["inspect", &s(&mm)]).stdout).unwrap();
    assert_eq!(
        v["metadata"]["provenance"]["parents"]
            .as_array()
            .unwrap()
            .len(),
        2
    );
    // incompatible merge: exit code 4
    let out3 = d.join("c.sqsk");
    assert!(
        sqsk(&["build", &s(&fq2), "-k", "15", "-o", &s(&out3)])
            .status
            .success()
    );
    assert_eq!(
        sqsk(&["merge", &s(&out), &s(&out3), "-o", &s(&d.join("x.sqsk"))])
            .status
            .code(),
        Some(4)
    );
}

#[test]
fn errors_and_profiles() {
    let d = dir("errors");
    let bad = d.join("bad.fq");
    std::fs::write(&bad, "@r1\nACGT\n+\nII\n").unwrap();
    let o = sqsk(&["--json-errors", "build", &s(&bad)]);
    assert_eq!(o.status.code(), Some(1));
    let v: serde_json::Value = serde_json::from_slice(&o.stderr).unwrap();
    assert!(
        v["error"]["message"]
            .as_str()
            .unwrap()
            .contains("quality length")
    );
    assert_eq!(
        sqsk(&["build", "-", "--sketch", "ell"]).status.code(),
        Some(2)
    );
    assert_eq!(
        sqsk(&["build", &s(&bad), "--sketch", "nope"]).status.code(),
        Some(2)
    );
    let fq = d.join("ids.fq");
    std::fs::write(&fq, FASTQ).unwrap();
    for profile in ["read-id", "read-sequence"] {
        let out = d.join(format!("{profile}.sqsk"));
        let o = sqsk(&[
            "build",
            &s(&fq),
            "--profile",
            profile,
            "--sketch",
            "exact",
            "-o",
            &s(&out),
        ]);
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        let v: serde_json::Value =
            serde_json::from_slice(&sqsk(&["stats", "--json", &s(&out)]).stdout).unwrap();
        assert_eq!(v["estimates"][0]["value"], 2.0);
    }
    assert!(sqsk(&["completion", "bash"]).status.success());
}

#[test]
fn sourmash_profile_compare_and_export() {
    let d = dir("sourmash");
    let fa = d.join("a.fa");
    let fb = d.join("b.fa");
    std::fs::write(
        &fa,
        ">a\nACGTACGGTTCAGGCATTACGGATCAGGCATACGGATTACAGGCATCA\n",
    )
    .unwrap();
    std::fs::write(
        &fb,
        ">b\nACGTACGGTTCAGGCATTACGGATCAGGCATACGGATTACAGGCATCAGGGTTTCCCAAA\n",
    )
    .unwrap();
    let (sa, sb) = (d.join("a.sqsk"), d.join("b.sqsk"));
    for (i, o) in [(&fa, &sa), (&fb, &sb)] {
        let r = sqsk(&[
            "build",
            &s(i),
            "--profile",
            "sourmash-dna",
            "-k",
            "21",
            "--sketch",
            "fmh:1",
            "--sketch",
            "exact",
            "-o",
            &s(o),
        ]);
        assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    }
    let r = sqsk(&["compare", &s(&sa), &s(&sb)]);
    assert!(r.status.success());
    let v: serde_json::Value = serde_json::from_slice(&r.stdout).unwrap();
    for x in v.as_array().unwrap() {
        assert_eq!(x["containment_a_in_b"], 1.0, "{x}");
    }
    let r = sqsk(&["export-sourmash", &s(&sa), "--name", "a"]);
    assert!(r.status.success());
    let sig: serde_json::Value = serde_json::from_slice(&r.stdout).unwrap();
    assert_eq!(sig[0]["signatures"][0]["ksize"], 21);
    assert_eq!(sig[0]["signatures"][0]["seed"], 42);
    // A native (non-sourmash) set cannot be exported: exit code 4.
    let n = d.join("n.sqsk");
    assert!(
        sqsk(&[
            "build",
            &s(&fa),
            "-k",
            "21",
            "--sketch",
            "fmh:1",
            "-o",
            &s(&n)
        ])
        .status
        .success()
    );
    assert_eq!(sqsk(&["export-sourmash", &s(&n)]).status.code(), Some(4));
    // Different profiles cannot be compared: exit code 4.
    assert_eq!(sqsk(&["compare", &s(&sa), &s(&n)]).status.code(), Some(4));
}
