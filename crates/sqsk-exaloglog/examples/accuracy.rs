//! Accuracy table for ExaLogLog ML estimation (streamed trials).
//! Run: cargo run --release -p sqsk-exaloglog --example accuracy

use sqsk_exaloglog::{ExaLogLog, ExaLogLogConfig, theoretical_rse};
use sqsk_hash::SplitMix64;

fn main() {
    let trials = 1000usize;
    for &(t, d, p) in &[(2u8, 20u8, 8u8), (2, 20, 11)] {
        let c = ExaLogLogConfig::new(t, d, p).unwrap();
        let rse = theoretical_rse(&c);
        println!(
            "ELL(t={t}, d={d}, p={p}), theoretical asymptotic RSE {:.4}%, {trials} trials",
            rse * 100.0
        );
        println!("| n | mean rel. error | RMSE | RMSE / theory | 95% coverage |");
        println!("|---:|---:|---:|---:|---:|");
        for &n in &[1usize, 10, 100, 1_000, 10_000, 100_000, 1_000_000] {
            let mut errs = Vec::with_capacity(trials);
            let mut cov = 0usize;
            for trial in 0..trials {
                let mut s = ExaLogLog::new_dense(c);
                let mut g =
                    SplitMix64::new((trial as u64) * 0x9e37_79b9 + n as u64 * 31 + u64::from(p));
                for _ in 0..n {
                    s.add(g.next());
                }
                let e = s.estimate_ml(true);
                let u = e.uncertainty.unwrap();
                if u.lower <= n as f64 && n as f64 <= u.upper {
                    cov += 1;
                }
                errs.push(e.value.unwrap() / n as f64 - 1.0);
            }
            let mean = errs.iter().sum::<f64>() / trials as f64;
            let rmse = (errs.iter().map(|e| e * e).sum::<f64>() / trials as f64).sqrt();
            println!(
                "| {n} | {:+.5}% | {:.4}% | {:.3} | {:.3} |",
                mean * 100.0,
                rmse * 100.0,
                rmse / rse,
                cov as f64 / trials as f64
            );
        }
        println!();
    }
}
