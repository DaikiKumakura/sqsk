//! `sqsk` command-line interface.
//!
//! Exit codes: 0 success, 1 runtime error, 2 usage error, 3 verification
//! failure, 4 incompatible inputs. Machine-readable output goes to stdout;
//! diagnostics go to stderr.

#![forbid(unsafe_code)]

use clap::{CommandFactory, Parser, Subcommand, ValueEnum};
use serde_json::{Value, json};
use sqsk_core::{BuildConfig, Error, SetOp, SketchSet, SketchSpec};
use sqsk_format::registry::Codec;
use sqsk_format::{Limits, Reader};
use sqsk_profile::{Profile, UPolicy};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

#[derive(Parser)]
#[command(
    name = "sqsk",
    version,
    about = "Sequence Sketch: sketch biological datasets once, compare anywhere"
)]
struct Cli {
    /// Print errors as JSON objects on stderr.
    #[arg(long, global = true)]
    json_errors: bool,
    #[command(subcommand)]
    command: Command,
}

#[derive(Clone, Copy, ValueEnum)]
enum ProfileName {
    DnaKmer,
    ReadSequence,
    ReadId,
    /// sourmash-compatible DNA k-mers (seed 42 hash, `--sketch fmh`).
    SourmashDna,
    /// Mapping position and strand of mapped primary alignments (SAM/BAM).
    AlignmentPosition,
    /// Normalised alleles from VCF/BCF (left-aligned with --reference, else trim-only).
    VariantAllele,
    /// Sample genotypes per normalised allele from VCF/BCF (0, 1, o = other ALT, .).
    VariantGenotype,
    /// RNA k-mers over ACGU (forward unless --canonical; T read as U unless --reject-t).
    RnaKmer,
    /// Amino-acid k-mers of protein FASTA/FASTQ (sourmash protein semantics; -k in residues).
    ProteinKmer,
    /// Amino-acid k-mers of the six-frame translation of DNA (standard code; -k in residues).
    TranslatedKmer,
    /// GA4GH VRS 2.0 allele identifiers (needs --reference).
    VariantVrs,
    /// Precise structural variants from VCF/BCF (symbolic alleles with extent, breakend junctions).
    VariantSv,
    /// Canonical alignment records (name, segment, position, strand, CIGAR) of every mapped record.
    AlignmentRecord,
    /// Paired-end fragments: unclipped 5' ends of both mates (needs MC tags, samtools fixmate -m).
    Fragment,
    /// Interval records (contig, start, end) from BED, GFF3 or GTF; add `--sketch interval-union` for exact covered bases.
    Interval,
    /// Stable identifiers of GFF3/GTF features of `--feature-type` (GFF3 ID, GTF gene_id / transcript_id).
    AnnotationFeature,
}

#[derive(Clone, Copy, ValueEnum)]
enum AnchorName {
    /// Unclipped 5' end (duplicate-marking definition).
    FivePrime,
    /// SAM POS (leftmost aligned base).
    Leftmost,
}

#[derive(Clone, Copy, ValueEnum)]
enum CodecName {
    None,
    Zstd,
    Gzip,
}

impl From<CodecName> for Codec {
    fn from(c: CodecName) -> Self {
        match c {
            CodecName::None => Codec::Uncompressed,
            CodecName::Zstd => Codec::Zstd,
            CodecName::Gzip => Codec::Gzip,
        }
    }
}

#[derive(Subcommand)]
enum Command {
    /// Sketch a FASTA/FASTQ/SAM/BAM/VCF/BCF file (plain, gzip, BGZF or zstd; `-` for stdin).
    Build {
        /// Input file or `-`.
        input: String,
        /// Semantic profile.
        #[arg(long, value_enum, default_value = "dna-kmer")]
        profile: ProfileName,
        /// k-mer length for dna-kmer.
        #[arg(long, short = 'k', default_value_t = 31)]
        kmer: usize,
        /// Use forward-strand k-mers instead of canonical k-mers.
        #[arg(long)]
        no_canonical: bool,
        /// Treat U as invalid instead of converting it to T.
        #[arg(long)]
        reject_u: bool,
        /// rna-kmer: use canonical k-mers (minimum with the reverse complement).
        #[arg(long)]
        canonical: bool,
        /// rna-kmer: treat T as invalid instead of reading it as U.
        #[arg(long)]
        reject_t: bool,
        /// Namespace for read-id.
        #[arg(long, default_value = "")]
        namespace: String,
        /// Keep a trailing /1 or /2 as part of the read identifier.
        #[arg(long)]
        keep_mate_suffix: bool,
        /// Position used by alignment-position.
        #[arg(long, value_enum, default_value = "five-prime")]
        anchor: AnchorName,
        /// Feature type for annotation-feature (GFF3/GTF column 3).
        #[arg(long, default_value = "gene")]
        feature_type: String,
        /// Reference FASTA: CRAM decoding, or for variant profiles REF check and left alignment.
        #[arg(long)]
        reference: Option<String>,
        /// SAM/BAM: drop duplicate records (FLAG 0x400).
        #[arg(long)]
        exclude_duplicates: bool,
        /// SAM/BAM: drop QC-fail records (FLAG 0x200).
        #[arg(long)]
        exclude_qcfail: bool,
        /// SAM/BAM: drop records with MAPQ below this.
        #[arg(long, default_value_t = 0)]
        min_mapq: u8,
        /// SAM/BAM: keep only records with this RG tag (records without RG are dropped).
        #[arg(long)]
        read_group: Option<String>,
        /// Sketches: ell[:t,d,p], hll[:p], ull[:p], fmh[:scaled], fmh-abund[:scaled], theta[:lg_k], hllpp[:p[,sp]], exact[:capacity], interval-union; repeat the flag.
        /// Default: ell and exact (fmh for sourmash-dna; plus interval-union for interval).
        #[arg(long = "sketch")]
        sketches: Vec<String>,
        /// Seed of the element hash (default 0; 42 for sourmash-dna).
        #[arg(long)]
        seed: Option<u64>,
        /// Block codec.
        #[arg(long, value_enum, default_value = "zstd")]
        codec: CodecName,
        /// Record the input file name (without directories) in metadata.
        #[arg(long)]
        record_file_name: bool,
        /// Output path (default: `<input>.sqsk`; required for stdin).
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Overwrite an existing output file.
        #[arg(long)]
        force: bool,
    },
    /// Print exact statistics and estimates.
    Stats {
        /// SQSK files.
        #[arg(required = true)]
        files: Vec<PathBuf>,
        /// JSON output.
        #[arg(long, conflicts_with = "tsv")]
        json: bool,
        /// TSV output (one row per sketch).
        #[arg(long)]
        tsv: bool,
    },
    /// Estimate how often each element of a query sequence occurs (JSON),
    /// from Count-Min (`cms`) and SpaceSaving sketches and the exact set.
    Frequency {
        /// SQSK file.
        file: PathBuf,
        /// Query sequence; each of its elements (e.g. k-mers) is reported.
        #[arg(long)]
        query: String,
    },
    /// Estimate the frequency spectrum (singletons, doubletons, histogram,
    /// richness, moments, saturation) from a FracMinHash with abundances (JSON).
    Spectrum {
        /// SQSK file.
        file: PathBuf,
    },
    /// List the most frequent element hashes from a SpaceSaving sketch (JSON).
    Top {
        /// SQSK file.
        file: PathBuf,
        /// Number of counters to list.
        #[arg(short, long, default_value_t = 20)]
        n: usize,
    },
    /// Show container structure: header, metadata and block directory (JSON).
    Inspect {
        /// SQSK file.
        file: PathBuf,
    },
    /// Verify checksums and decode every block; optionally check the source digest.
    Verify {
        /// SQSK file.
        file: PathBuf,
        /// Original source file whose SHA-256 must match the recorded one.
        #[arg(long)]
        source: Option<String>,
    },
    /// Merge compatible SQSK files (same profile, hash and sketch list).
    Merge {
        /// Input SQSK files.
        #[arg(required = true, num_args = 2..)]
        files: Vec<PathBuf>,
        /// Output path.
        #[arg(short, long)]
        output: PathBuf,
        /// Block codec.
        #[arg(long, value_enum, default_value = "zstd")]
        codec: CodecName,
        /// Overwrite an existing output file.
        #[arg(long)]
        force: bool,
        /// When inputs share or may share source observations, keep only the
        /// set sketches (drop Count-Min, SpaceSaving, ProbMinHash and
        /// abundances) instead of failing.
        #[arg(long)]
        drop_additive: bool,
    },
    /// Compare two SQSK files: Jaccard, containment and intersection per sketch (JSON).
    Compare {
        /// First SQSK file (A).
        a: PathBuf,
        /// Second SQSK file (B).
        b: PathBuf,
    },
    /// Export FracMinHash sketches of a sourmash-dna set as a sourmash signature (JSON).
    ExportSourmash {
        /// SQSK file.
        file: PathBuf,
        /// Signature name.
        #[arg(long)]
        name: Option<String>,
        /// Output path (`-` for stdout).
        #[arg(short, long, default_value = "-")]
        output: PathBuf,
        /// Overwrite an existing output file.
        #[arg(long)]
        force: bool,
    },
    /// Intersection A ∩ B of two compatible files (exact, fracminhash and theta sketches).
    Intersect {
        /// A.
        a: PathBuf,
        /// B.
        b: PathBuf,
        /// Output path.
        #[arg(short, long)]
        output: PathBuf,
        /// Overwrite an existing output file.
        #[arg(long)]
        force: bool,
    },
    /// Difference A \ B of two compatible files (exact, fracminhash and theta sketches).
    Subtract {
        /// A.
        a: PathBuf,
        /// B.
        b: PathBuf,
        /// Output path.
        #[arg(short, long)]
        output: PathBuf,
        /// Overwrite an existing output file.
        #[arg(long)]
        force: bool,
    },
    /// Import a sourmash signature (JSON, plain, gzip or zstd) as a .sqsk file.
    ImportSourmash {
        /// Signature file.
        file: PathBuf,
        /// k-mer size to import when the signature holds several.
        #[arg(long, short = 'k')]
        ksize: Option<usize>,
        /// Output path.
        #[arg(short, long)]
        output: PathBuf,
        /// Overwrite an existing output file.
        #[arg(long)]
        force: bool,
    },
    /// Print a shell completion script.
    Completion {
        /// Shell.
        shell: clap_complete::Shell,
    },
}

struct CliError {
    code: u8,
    kind: &'static str,
    message: String,
}

impl From<Error> for CliError {
    fn from(e: Error) -> Self {
        let (code, kind) = match &e {
            Error::Incompatible(_) => (4, "incompatible"),
            Error::Format(_) => (3, "format"),
            Error::Config(_) => (2, "config"),
            _ => (1, "error"),
        };
        Self {
            code,
            kind,
            message: e.to_string(),
        }
    }
}

fn err(code: u8, kind: &'static str, message: impl Into<String>) -> CliError {
    CliError {
        code,
        kind,
        message: message.into(),
    }
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    let json_errors = cli.json_errors;
    match run(cli) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            if json_errors {
                eprintln!(
                    "{}",
                    json!({"error": {"kind": e.kind, "message": e.message, "exit_code": e.code}})
                );
            } else {
                eprintln!("sqsk: error: {}", e.message);
            }
            ExitCode::from(e.code)
        }
    }
}

/// An exact statistic for display, or `NA` when unknown (imported or derived sets).
fn exact_field(s: &Value, key: &str) -> String {
    match &s["exact"][key] {
        Value::Null => "NA".to_string(),
        v => v.to_string(),
    }
}

fn set_operation(
    a: &Path,
    b: &Path,
    output: &Path,
    force: bool,
    op: SetOp,
) -> Result<(), CliError> {
    let (ba, bb) = (read_file(a)?, read_file(b)?);
    let digest = |x: &[u8]| hex(&x[x.len().saturating_sub(sqsk_format::FOOTER_LEN)..]);
    let (sa, sb) = (SketchSet::from_bytes(&ba)?, SketchSet::from_bytes(&bb)?);
    let (mut r, omitted) = sa.set_operation(&sb, op)?;
    r.set_parents(vec![digest(&ba), digest(&bb)]);
    write_atomic(output, &r.to_bytes(Codec::Zstd)?, force)?;
    if !omitted.is_empty() {
        eprintln!(
            "sqsk: omitted sketches that cannot represent this operation: {}",
            omitted.join(", ")
        );
    }
    eprintln!("sqsk: wrote {}", output.display());
    Ok(())
}

fn read_file(p: &Path) -> Result<Vec<u8>, CliError> {
    std::fs::read(p).map_err(|e| err(1, "io", format!("{}: {e}", p.display())))
}

fn load(p: &Path) -> Result<SketchSet, CliError> {
    SketchSet::from_bytes(&read_file(p)?).map_err(|e| {
        let mut c = CliError::from(e);
        c.message = format!("{}: {}", p.display(), c.message);
        c
    })
}

/// Write atomically: temporary file in the same directory, then rename.
fn write_atomic(path: &Path, data: &[u8], force: bool) -> Result<(), CliError> {
    if path.exists() && !force {
        return Err(err(
            1,
            "exists",
            format!("{} exists (use --force to overwrite)", path.display()),
        ));
    }
    let dir = path
        .parent()
        .filter(|d| !d.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let name = path
        .file_name()
        .ok_or_else(|| err(2, "usage", "output path has no file name"))?;
    let tmp = dir.join(format!(
        ".{}.tmp-{}",
        name.to_string_lossy(),
        std::process::id()
    ));
    let result = (|| {
        let mut f = std::fs::File::create(&tmp)?;
        f.write_all(data)?;
        f.sync_all()?;
        drop(f);
        std::fs::rename(&tmp, path)
    })();
    if let Err(e) = result {
        let _ = std::fs::remove_file(&tmp);
        return Err(err(1, "io", format!("{}: {e}", path.display())));
    }
    Ok(())
}

fn hex(d: &[u8]) -> String {
    d.iter().map(|b| format!("{b:02x}")).collect()
}

fn run(cli: Cli) -> Result<(), CliError> {
    match cli.command {
        Command::Build {
            input,
            profile,
            kmer,
            no_canonical,
            reject_u,
            canonical,
            reject_t,
            namespace,
            keep_mate_suffix,
            anchor,
            feature_type,
            exclude_duplicates,
            exclude_qcfail,
            min_mapq,
            read_group,
            reference,
            sketches,
            seed,
            codec,
            record_file_name,
            output,
            force,
        } => {
            let u_policy = if reject_u {
                UPolicy::Reject
            } else {
                UPolicy::ToT
            };
            let profile = match profile {
                ProfileName::DnaKmer => Profile::DnaKmer {
                    k: kmer,
                    canonical: !no_canonical,
                    u_policy,
                },
                ProfileName::ReadSequence => Profile::ReadSequence { u_policy },
                ProfileName::ReadId => Profile::ReadId {
                    namespace,
                    split_mate_suffix: !keep_mate_suffix,
                },
                ProfileName::SourmashDna => Profile::SourmashDna { k: kmer },
                ProfileName::VariantAllele => Profile::VariantAllele { reference: None },
                ProfileName::VariantGenotype => Profile::VariantGenotype { reference: None },
                ProfileName::Interval => Profile::Interval,
                ProfileName::Fragment => Profile::Fragment,
                ProfileName::AlignmentRecord => Profile::AlignmentRecord,
                ProfileName::VariantSv => Profile::VariantSv,
                ProfileName::VariantVrs => Profile::VariantVrs { reference: None },
                ProfileName::RnaKmer => Profile::RnaKmer {
                    k: kmer,
                    canonical,
                    t_to_u: !reject_t,
                },
                ProfileName::ProteinKmer => Profile::ProteinKmer { k: kmer },
                ProfileName::TranslatedKmer => Profile::TranslatedKmer { k: kmer },
                ProfileName::AnnotationFeature => Profile::AnnotationFeature { feature_type },
                ProfileName::AlignmentPosition => Profile::AlignmentPosition {
                    anchor: match anchor {
                        AnchorName::FivePrime => sqsk_profile::Anchor::FivePrime,
                        AnchorName::Leftmost => sqsk_profile::Anchor::Leftmost,
                    },
                },
            };
            let sourmash = matches!(profile, Profile::SourmashDna { .. });
            let sketches = if sketches.is_empty() {
                if sourmash {
                    vec!["fmh".to_string()]
                } else if matches!(profile, Profile::Interval) {
                    ["ell", "exact", "interval-union"]
                        .map(String::from)
                        .to_vec()
                } else {
                    vec!["ell".to_string(), "exact".to_string()]
                }
            } else {
                sketches
            };
            let sketches = sketches
                .iter()
                .map(|s| SketchSpec::parse(s))
                .collect::<Result<Vec<_>, _>>()?;
            let (hash, seed) = if sourmash {
                (
                    sqsk_hash::HashAlgorithm::SourmashMurmur64,
                    seed.unwrap_or(42),
                )
            } else {
                (sqsk_hash::HashAlgorithm::Xxh3_64, seed.unwrap_or(0))
            };
            let cfg = BuildConfig {
                profile,
                sketches,
                hash,
                seed,
                record_file_name,
                alignment_filter: sqsk_alignment::Filter {
                    exclude_duplicates,
                    exclude_qcfail,
                    min_mapq,
                    read_group,
                },
                reference,
            };
            let output = match output {
                Some(o) => o,
                None if input == "-" => {
                    return Err(err(2, "usage", "--output is required when reading stdin"));
                }
                None => PathBuf::from(format!("{input}.sqsk")),
            };
            let set = SketchSet::build(&cfg, &input)?;
            let bytes = set.to_bytes(codec.into())?;
            write_atomic(&output, &bytes, force)?;
            eprintln!(
                "sqsk: wrote {} ({} records, {} elements, {} filtered)",
                output.display(),
                set.stats().records,
                set.stats().elements,
                set.stats().filtered
            );
            Ok(())
        }
        Command::Stats { files, json, tsv } => {
            let mut all = Vec::new();
            for f in &files {
                let mut s = load(f)?.summary();
                s["file"] = json!(f.display().to_string());
                all.push(s);
            }
            if json {
                let v = if all.len() == 1 {
                    all.remove(0)
                } else {
                    Value::Array(all)
                };
                println!(
                    "{}",
                    serde_json::to_string_pretty(&v).expect("serializable")
                );
            } else if tsv {
                println!(
                    "file\tprofile\trecords\telements\tfiltered\talgorithm\testimator\tstatus\tvalue\tlower95\tupper95"
                );
                for s in &all {
                    for e in s["estimates"].as_array().expect("array") {
                        let num =
                            |v: &Value| v.as_f64().map_or("NA".to_string(), |x| format!("{x}"));
                        println!(
                            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                            s["file"].as_str().unwrap_or(""),
                            s["profile"].as_str().unwrap_or(""),
                            exact_field(s, "records"),
                            exact_field(s, "elements"),
                            exact_field(s, "filtered_elements"),
                            e["algorithm"].as_str().unwrap_or(""),
                            e["estimator"].as_str().unwrap_or(""),
                            e["status"].as_str().unwrap_or(""),
                            num(&e["value"]),
                            num(&e["interval"]["lower"]),
                            num(&e["interval"]["upper"]),
                        );
                    }
                }
            } else {
                for s in &all {
                    println!("{}", s["file"].as_str().unwrap_or(""));
                    println!(
                        "  profile           {} ({})",
                        s["profile"].as_str().unwrap_or(""),
                        s["hash_domain"].as_str().unwrap_or("")
                    );
                    println!("  records (exact)   {}", exact_field(s, "records"));
                    println!("  bases (exact)     {}", exact_field(s, "bases"));
                    println!(
                        "  elements (exact)  {}  [with multiplicity]",
                        exact_field(s, "elements")
                    );
                    println!(
                        "  filtered (exact)  {}",
                        exact_field(s, "filtered_elements")
                    );
                    for e in s["estimates"].as_array().expect("array") {
                        let value = e["value"].as_f64();
                        let line = match (value, e["interval"].as_object()) {
                            (Some(v), Some(i)) => format!(
                                "{v:.1}  (95% interval {:.1} - {:.1}, {})",
                                i["lower"].as_f64().unwrap_or(f64::NAN),
                                i["upper"].as_f64().unwrap_or(f64::NAN),
                                e["estimator"].as_str().unwrap_or("")
                            ),
                            (Some(v), None) => format!(
                                "{v}  ({}, {})",
                                e["estimator"].as_str().unwrap_or(""),
                                e["status"].as_str().unwrap_or("")
                            ),
                            (None, _) => {
                                format!("not available ({})", e["status"].as_str().unwrap_or(""))
                            }
                        };
                        println!(
                            "  distinct [{}]  {line}",
                            e["algorithm"].as_str().unwrap_or("")
                        );
                    }
                }
            }
            Ok(())
        }
        Command::Frequency { file, query } => {
            let set = load(&file)?;
            if !set
                .sketches()
                .iter()
                .any(|s| matches!(s.algorithm(), "count-min" | "space-saving"))
            {
                return Err(err(
                    2,
                    "config",
                    "the file has no frequency sketch (build with --sketch cms or spacesaving)",
                ));
            }
            let out = json!({"file": file.display().to_string(), "query": query, "elements": set.frequency(query.as_bytes())?});
            println!(
                "{}",
                serde_json::to_string_pretty(&out).expect("serializable")
            );
            Ok(())
        }
        Command::Spectrum { file } => {
            let set = load(&file)?;
            let mut out = set.spectrum().ok_or_else(|| {
                err(2, "config", "the file has no FracMinHash with abundances (build with --sketch fmh-abund[:scaled])")
            })?;
            out["file"] = json!(file.display().to_string());
            println!(
                "{}",
                serde_json::to_string_pretty(&out).expect("serializable")
            );
            Ok(())
        }
        Command::Top { file, n } => {
            let set = load(&file)?;
            let mut out = set.top(n).ok_or_else(|| {
                err(
                    2,
                    "config",
                    "the file has no SpaceSaving sketch (build with --sketch spacesaving)",
                )
            })?;
            out["file"] = json!(file.display().to_string());
            println!(
                "{}",
                serde_json::to_string_pretty(&out).expect("serializable")
            );
            Ok(())
        }
        Command::Inspect { file } => {
            let f = std::fs::File::open(&file)
                .map_err(|e| err(1, "io", format!("{}: {e}", file.display())))?;
            let r = Reader::open(std::io::BufReader::new(f), Limits::default())
                .map_err(|e| err(3, "format", e.to_string()))?;
            let blocks: Vec<Value> = r
                .entries()
                .iter()
                .map(|e| {
                    json!({"block_type": format!("{:#06x}", e.block_type), "profile_id": e.profile_id, "codec": e.codec_id,
                           "flags": e.flags, "required": e.is_required(), "offset": e.offset, "length": e.length,
                           "uncompressed_length": e.uncompressed_length, "crc32c": format!("{:08x}", e.crc32c)})
                })
                .collect();
            let out = json!({"format": {"major": sqsk_format::MAJOR_VERSION, "minor": sqsk_format::MINOR_VERSION}, "metadata": r.metadata(), "blocks": blocks});
            println!(
                "{}",
                serde_json::to_string_pretty(&out).expect("serializable")
            );
            Ok(())
        }
        Command::Verify { file, source } => {
            let bytes = read_file(&file)?;
            let set =
                SketchSet::from_bytes(&bytes).map_err(|e| err(3, "verification", e.to_string()))?;
            let digest = hex(&bytes[bytes.len() - sqsk_format::FOOTER_LEN..]);
            let mut report = json!({"file": file.display().to_string(), "container": "ok", "container_sha256": digest,
                                    "blocks": set.sketches().len(), "source": Value::Null});
            if let Some(src) = source {
                let recorded: Vec<String> =
                    set.sources().iter().map(|s| s.sha256.clone()).collect();
                let actual = hex(&sqsk_hash::sha256(
                    &std::fs::read(&src).map_err(|e| err(1, "io", format!("{src}: {e}")))?,
                ));
                let ok = recorded.contains(&actual);
                report["source"] = json!({"sha256": actual, "matches_recorded": ok});
                println!(
                    "{}",
                    serde_json::to_string_pretty(&report).expect("serializable")
                );
                if !ok {
                    return Err(err(
                        3,
                        "verification",
                        format!("source {src} does not match any recorded SHA-256"),
                    ));
                }
                return Ok(());
            }
            println!(
                "{}",
                serde_json::to_string_pretty(&report).expect("serializable")
            );
            Ok(())
        }
        Command::Merge {
            files,
            output,
            codec,
            force,
            drop_additive,
        } => {
            let mut merged: Option<SketchSet> = None;
            let mut parents: Vec<String> = Vec::new();
            for f in &files {
                let bytes = read_file(f)?;
                let digest = hex(&bytes[bytes.len().saturating_sub(sqsk_format::FOOTER_LEN)..]);
                let with_path = |e: Error| {
                    let mut c = CliError::from(e);
                    c.message = format!("{}: {}", f.display(), c.message);
                    c
                };
                let s = SketchSet::from_bytes(&bytes).map_err(with_path)?;
                match merged.as_mut() {
                    None => merged = Some(s),
                    Some(m) => match m.merge_with(&s, drop_additive).map_err(with_path)? {
                        sqsk_core::Overlap::Disjoint => {}
                        o => eprintln!(
                            "sqsk: {}: source observations {} with earlier inputs; additive values not summed",
                            f.display(),
                            o.name()
                        ),
                    },
                }
                parents.push(digest);
            }
            let mut m = merged.expect("at least two inputs");
            m.set_parents(parents);
            write_atomic(&output, &m.to_bytes(codec.into())?, force)?;
            eprintln!(
                "sqsk: merged {} files into {}",
                files.len(),
                output.display()
            );
            Ok(())
        }
        Command::Compare { a, b } => {
            let load = |f: &PathBuf| -> Result<SketchSet, CliError> {
                SketchSet::from_bytes(&read_file(f)?).map_err(|e| {
                    let mut c = CliError::from(e);
                    c.message = format!("{}: {}", f.display(), c.message);
                    c
                })
            };
            let r = load(&a)?.compare(&load(&b)?)?;
            println!(
                "{}",
                serde_json::to_string_pretty(&r).expect("serializable")
            );
            Ok(())
        }
        Command::ExportSourmash {
            file,
            name,
            output,
            force,
        } => {
            let set = SketchSet::from_bytes(&read_file(&file)?)?;
            let sig = sqsk_core::sourmash::to_signature_json(&set, name.as_deref())?;
            let text = serde_json::to_string(&sig).expect("serializable");
            if output.as_os_str() == "-" {
                println!("{text}");
            } else {
                write_atomic(&output, text.as_bytes(), force)?;
            }
            Ok(())
        }
        Command::Intersect {
            a,
            b,
            output,
            force,
        } => set_operation(&a, &b, &output, force, SetOp::Intersection),
        Command::Subtract {
            a,
            b,
            output,
            force,
        } => set_operation(&a, &b, &output, force, SetOp::Difference),
        Command::ImportSourmash {
            file,
            ksize,
            output,
            force,
        } => {
            let set = sqsk_core::sourmash::from_signature_bytes(&read_file(&file)?, ksize)?;
            write_atomic(&output, &set.to_bytes(Codec::Zstd)?, force)?;
            eprintln!(
                "sqsk: imported {} into {}",
                file.display(),
                output.display()
            );
            Ok(())
        }
        Command::Completion { shell } => {
            clap_complete::generate(shell, &mut Cli::command(), "sqsk", &mut std::io::stdout());
            Ok(())
        }
    }
}
