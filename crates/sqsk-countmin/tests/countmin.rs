//! Count-Min: parity with Apache DataSketches Java 9.1.0 and the error
//! guarantee.

use sqsk_countmin::CountMin;
use sqsk_types::Mergeable;

fn u(v: &serde_json::Value) -> u64 {
    v.as_str().unwrap().parse().unwrap()
}

fn feed(s: &mut CountMin, ups: &serde_json::Value) {
    for p in ups.as_array().unwrap() {
        s.update(u(&p[0]), p[1].as_u64().unwrap());
    }
}

#[test]
fn datasketches_parity() {
    let f: serde_json::Value = serde_json::from_str(
        &std::fs::read_to_string(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/reference-parity/countmin/vectors.json"
        ))
        .unwrap(),
    )
    .unwrap();
    for c in f["cases"].as_array().unwrap() {
        let mut s = CountMin::new(
            c["hashes"].as_u64().unwrap() as u8,
            c["buckets"].as_u64().unwrap() as u32,
            u(&c["seed"]),
        )
        .unwrap();
        feed(&mut s, &c["updates"]);
        assert_eq!(s.total_weight(), c["total_weight"].as_u64().unwrap());
        for q in c["queries"].as_array().unwrap() {
            let item = u(&q[0]);
            assert_eq!(s.estimate(item), q[1].as_u64().unwrap(), "estimate {item}");
            assert_eq!(
                s.upper_bound(item),
                q[2].as_u64().unwrap(),
                "upper bound {item}"
            );
            assert_eq!(
                s.estimate(item),
                q[3].as_u64().unwrap(),
                "lower bound {item}"
            );
        }
    }
    let m = &f["merge"];
    let new = || {
        CountMin::new(
            m["hashes"].as_u64().unwrap() as u8,
            m["buckets"].as_u64().unwrap() as u32,
            u(&m["seed"]),
        )
        .unwrap()
    };
    let (mut a, mut b) = (new(), new());
    feed(&mut a, &m["a"]);
    feed(&mut b, &m["b"]);
    a.merge(&b).unwrap();
    assert_eq!(a.total_weight(), m["total_weight"].as_u64().unwrap());
    for q in m["queries"].as_array().unwrap() {
        assert_eq!(a.estimate(u(&q[0])), q[1].as_u64().unwrap());
    }
}

#[test]
fn never_underestimates_and_bound_holds() {
    let mut g = sqsk_hash::SplitMix64::new(3);
    let items: Vec<u64> = (0..2000).map(|_| g.next()).collect();
    let (hashes, buckets) = (4u8, 200u32);
    let mut s = CountMin::new(hashes, buckets, 11).unwrap();
    let mut truth = std::collections::HashMap::new();
    for i in 0..50_000u64 {
        let it = items[((g.next() % 2000) * (g.next() % 2000) / 2000) as usize];
        let w = 1 + i % 2;
        s.update(it, w);
        *truth.entry(it).or_insert(0u64) += w;
    }
    let bound = s.relative_error() * s.total_weight() as f64;
    let mut violations = 0usize;
    for (&it, &t) in &truth {
        let e = s.estimate(it);
        assert!(e >= t, "underestimate");
        if (e - t) as f64 > bound {
            violations += 1;
        }
    }
    // P(violation) <= exp(-hashes) per item.
    let allowed = truth.len() as f64 * (-(f64::from(hashes))).exp();
    assert!(
        (violations as f64) <= 2.0 * allowed + 5.0,
        "{violations} > {allowed}"
    );
    let mut other = CountMin::new(hashes, buckets + 1, 11).unwrap();
    assert!(other.merge(&s).is_err());
    assert!(CountMin::new(0, 10, 0).is_err() && CountMin::new(2, 2, 0).is_err());
    assert!(CountMin::from_parts(1, 3, 0, &[1, 1, 1], 2).is_err());
    assert!(CountMin::from_parts(1, 3, 0, &[1, 1, 0], 2).is_ok());
}
