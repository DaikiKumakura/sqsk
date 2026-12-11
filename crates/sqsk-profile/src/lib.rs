//! Biological semantic profiles (specification section 8).
//!
//! A profile defines the identity of the set being summarised: which
//! elements a record contributes, how they are canonically encoded, and the
//! hash domain. Two sketches are comparable only if their profile
//! descriptors (and therefore hash domains) are identical.

#![forbid(unsafe_code)]

use serde_json::{Value, json};
use sqsk_fastx::Record;
use std::fmt;

/// Error from element extraction.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ProfileError(pub String);

impl fmt::Display for ProfileError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for ProfileError {}

/// Policy for `U`/`u` in nucleotide input.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UPolicy {
    /// Convert U to T (RNA read as DNA).
    ToT,
    /// Treat U as an invalid DNA base.
    Reject,
}

impl UPolicy {
    fn name(self) -> &'static str {
        match self {
            Self::ToT => "convert-to-T",
            Self::Reject => "reject",
        }
    }
}

/// Supported profiles.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Profile {
    /// Canonical (or forward-strand) DNA k-mers; k-mers containing any base
    /// other than A, C, G, T (after the U policy) are skipped and counted.
    DnaKmer {
        /// k-mer length, 1..=1024.
        k: usize,
        /// Canonicalise as min(kmer, reverse complement).
        canonical: bool,
        /// U handling.
        u_policy: UPolicy,
    },
    /// The complete normalised read sequence (uppercase IUPAC).
    ReadSequence {
        /// U handling.
        u_policy: UPolicy,
    },
    /// Read identifier: first header token, optional `/1` `/2` mate suffix
    /// split off into the mate field, within a namespace.
    ReadId {
        /// Namespace (e.g. accession or library). Identity is only
        /// comparable within identical namespaces.
        namespace: String,
        /// Interpret a trailing `/1` or `/2` as mate number.
        split_mate_suffix: bool,
    },
    /// sourmash-compatible DNA k-mers (ADR-0007): the element is the
    /// lexicographic minimum of the uppercase k-mer and its reverse
    /// complement, hashed by sourmash's MurmurHash3 without a domain prefix.
    /// k-mers with any other symbol (including U) are skipped, as sourmash
    /// `add_sequence(force=True)` does.
    SourmashDna {
        /// k-mer length, 1..=1024.
        k: usize,
    },
    /// Mapping position and orientation of each mapped primary alignment
    /// (SAM/BAM input only): reference name, position, strand.
    AlignmentPosition {
        /// Which coordinate is the position.
        anchor: Anchor,
    },
    /// Normalised biallelic alleles from VCF/BCF (ADR-0023).
    VariantAllele {
        /// SHA-256 of the reference content when alleles are left-aligned
        /// against it; `None` for trim-only normalisation.
        reference: Option<String>,
    },
    /// Sample genotypes relative to each normalised allele (ADR-0024).
    VariantGenotype {
        /// As for [`Profile::VariantAllele`].
        reference: Option<String>,
    },
    /// RNA k-mers over A, C, G, U (ADR-0032).
    RnaKmer {
        /// k-mer length, 1..=1024.
        k: usize,
        /// Lexicographic minimum with the reverse complement (off by
        /// default: RNA is usually stranded).
        canonical: bool,
        /// T read as U (`true`) or rejected as invalid.
        t_to_u: bool,
    },
    /// Amino-acid k-mers of protein sequences (sourmash protein semantics).
    ProteinKmer {
        /// k-mer length in residues, 1..=1024.
        k: usize,
    },
    /// Amino-acid k-mers of the six-frame translation of DNA (standard
    /// genetic code, sourmash translate semantics).
    TranslatedKmer {
        /// k-mer length in residues, 1..=1024.
        k: usize,
    },
    /// GA4GH VRS 2.0 allele identifiers of normalised alleles (ADR-0031);
    /// always against a reference.
    VariantVrs {
        /// SHA-256 of the reference content (set when built).
        reference: Option<String>,
    },
    /// Precise structural variants from VCF/BCF: symbolic alleles with
    /// their extent and breakend junctions (ADR-0030).
    VariantSv,
    /// Canonical alignment records: every mapped record with read name,
    /// segment, position, strand and CIGAR (SAM, BAM or CRAM; ADR-0029).
    AlignmentRecord,
    /// Paired-end fragments by the unclipped 5' ends of both mates (SAM,
    /// BAM or CRAM; ADR-0028).
    Fragment,
    /// Interval records from BED, GFF3 or GTF as 0-based half-open
    /// `(contig, start, end)` (ADR-0025).
    Interval,
    /// Stable identifiers of GFF3/GTF features of one type (ADR-0026).
    AnnotationFeature {
        /// Feature type (GFF3/GTF column 3), e.g. `gene` or `transcript`.
        feature_type: String,
    },
}

/// Position of an alignment used by [`Profile::AlignmentPosition`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Anchor {
    /// SAM POS: leftmost aligned reference base (1-based), either strand.
    Leftmost,
    /// Unclipped 5' end (1-based): POS minus leading soft/hard clips on the
    /// forward strand; aligned end plus trailing clips on the reverse strand
    /// (the duplicate-marking definition of Picard and samtools markdup).
    FivePrime,
}

impl Anchor {
    /// Name used in descriptors and hash domains.
    pub fn name(self) -> &'static str {
        match self {
            Self::Leftmost => "leftmost",
            Self::FivePrime => "five-prime",
        }
    }
}

/// Counters accumulated during extraction.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ExtractionStats {
    /// Records processed.
    pub records: u64,
    /// Sequence bases processed.
    pub bases: u64,
    /// Elements emitted (with multiplicity).
    pub elements: u64,
    /// Candidate elements filtered by the profile rules.
    pub filtered: u64,
}

impl Profile {
    /// Validate parameters.
    pub fn validate(&self) -> Result<(), ProfileError> {
        if let Self::DnaKmer { k, .. }
        | Self::SourmashDna { k }
        | Self::RnaKmer { k, .. }
        | Self::ProteinKmer { k }
        | Self::TranslatedKmer { k } = self
            && !(1..=1024).contains(k)
        {
            return Err(ProfileError(format!("k = {k} outside 1..=1024")));
        }
        if let Self::ReadId { namespace, .. } = self
            && namespace.contains('\0')
        {
            return Err(ProfileError("namespace must not contain NUL".into()));
        }
        if let Self::AnnotationFeature { feature_type } = self
            && (feature_type.is_empty()
                || feature_type
                    .bytes()
                    .any(|c| c == 0 || c == b'\t' || c == b'\n'))
        {
            return Err(ProfileError(
                "feature type must be non-empty without NUL, tab or newline".into(),
            ));
        }
        Ok(())
    }

    /// Stable profile identifier.
    pub fn id(&self) -> &'static str {
        match self {
            Self::DnaKmer { .. } => "dna-kmer",
            Self::ReadSequence { .. } => "read-sequence",
            Self::ReadId { .. } => "read-id",
            Self::SourmashDna { .. } => "sourmash-dna",
            Self::AlignmentPosition { .. } => "alignment-position",
            Self::VariantAllele { .. } => "variant-allele",
            Self::VariantGenotype { .. } => "variant-genotype",
            Self::Interval => "interval",
            Self::Fragment => "fragment",
            Self::AlignmentRecord => "alignment-record",
            Self::VariantSv => "variant-sv",
            Self::VariantVrs { .. } => "variant-vrs",
            Self::RnaKmer { .. } => "rna-kmer",
            Self::ProteinKmer { .. } => "protein-kmer",
            Self::TranslatedKmer { .. } => "translated-kmer",
            Self::AnnotationFeature { .. } => "annotation-feature",
        }
    }

    /// Whether elements come from variant records (VCF/BCF input).
    pub fn needs_variants(&self) -> bool {
        self.variant_reference().is_some() || matches!(self, Self::VariantSv)
    }

    /// Reference digest field of the variant profiles (`None` otherwise).
    pub fn variant_reference(&self) -> Option<&Option<String>> {
        match self {
            Self::VariantAllele { reference }
            | Self::VariantGenotype { reference }
            | Self::VariantVrs { reference } => Some(reference),
            _ => None,
        }
    }

    /// The same variant profile against another reference digest.
    pub fn with_variant_reference(&self, digest: Option<String>) -> Self {
        match self {
            Self::VariantGenotype { .. } => Self::VariantGenotype { reference: digest },
            Self::VariantVrs { .. } => Self::VariantVrs { reference: digest },
            _ => Self::VariantAllele { reference: digest },
        }
    }

    /// Whether elements come from alignment records (SAM/BAM input).
    pub fn needs_alignments(&self) -> bool {
        matches!(
            self,
            Self::AlignmentPosition { .. } | Self::Fragment | Self::AlignmentRecord
        )
    }

    /// Whether elements come from interval rows (BED, GFF3 or GTF input).
    pub fn needs_intervals(&self) -> bool {
        matches!(self, Self::Interval | Self::AnnotationFeature { .. })
    }

    /// Profile version; bumped whenever element identity could change.
    pub fn version(&self) -> u32 {
        1
    }

    /// Hash domain string: equal exactly when encodings are comparable.
    pub fn hash_domain(&self) -> String {
        match self {
            Self::DnaKmer {
                k,
                canonical,
                u_policy,
            } => {
                format!(
                    "sqsk/dna-kmer/v1/k={k}/canonical={canonical}/u={}",
                    u_policy.name()
                )
            }
            Self::ReadSequence { u_policy } => {
                format!("sqsk/read-sequence/v1/u={}", u_policy.name())
            }
            Self::ReadId {
                namespace,
                split_mate_suffix,
            } => {
                format!("sqsk/read-id/v1/mate-suffix={split_mate_suffix}/ns={namespace}")
            }
            Self::SourmashDna { k } => format!("sourmash/dna/k={k}"),
            Self::AlignmentPosition { anchor } => {
                format!("sqsk/alignment-position/v1/anchor={}", anchor.name())
            }
            Self::VariantAllele { reference } | Self::VariantGenotype { reference } => {
                match reference {
                    Some(d) => format!("sqsk/{}/v1/left-aligned/reference-sha256={d}", self.id()),
                    None => format!("sqsk/{}/v1/trim-only", self.id()),
                }
            }
            Self::Interval => "sqsk/interval/v1".into(),
            Self::Fragment => "sqsk/fragment/v1/ends=unclipped-five-prime".into(),
            Self::AlignmentRecord => "sqsk/alignment-record/v1".into(),
            Self::VariantSv => "sqsk/variant-sv/v1".into(),
            Self::RnaKmer {
                k,
                canonical,
                t_to_u,
            } => format!("sqsk/rna-kmer/v1/k={k}/canonical={canonical}/t-to-u={t_to_u}"),
            Self::ProteinKmer { k } => format!("sqsk/protein-kmer/v1/k={k}"),
            Self::TranslatedKmer { k } => {
                format!("sqsk/translated-kmer/v1/k={k}/genetic-code=1/frames=6")
            }
            Self::VariantVrs { reference } => format!(
                "sqsk/variant-vrs/v1/vrs=2.0/reference-sha256={}",
                reference.as_deref().unwrap_or("unset")
            ),
            Self::AnnotationFeature { feature_type } => {
                format!("sqsk/annotation-feature/v1/type={feature_type}")
            }
        }
    }

    /// Full descriptor with every field required by specification section 8.
    pub fn descriptor(&self) -> Value {
        let common = |element: &str,
                      encoding: &str,
                      normalization: Value,
                      filtering: &str,
                      strand: &str| {
            json!({
                "profile_id": self.id(),
                "profile_version": self.version(),
                "input_format_constraints": ["FASTA", "FASTQ"],
                "element_definition": element,
                "canonical_encoding": encoding,
                "normalization_rules": normalization,
                "reference_requirements": "none",
                "namespace_requirements": "none",
                "filtering_rules": filtering,
                "strand_semantics": strand,
                "multiplicity_semantics": "set (duplicates collapse); exact element counts are recorded separately",
                "partition_semantics": "none",
                "hash_domain": self.hash_domain(),
                "compatibility_rules": "comparable only with identical profile_id, profile_version, parameters and hash domain",
            })
        };
        match self {
            Self::DnaKmer {
                k,
                canonical,
                u_policy,
            } => {
                let mut d = common(
                    &format!("DNA k-mer of length {k}"),
                    "ASCII bytes of the uppercase k-mer (A,C,G,T)",
                    json!({"case": "uppercase", "u_policy": u_policy.name(), "alphabet": "ACGT"}),
                    "k-mers containing any non-ACGT symbol (IUPAC ambiguity codes, gaps, other) are skipped and counted as filtered",
                    if *canonical {
                        "canonical: lexicographic minimum of k-mer and reverse complement"
                    } else {
                        "forward strand only"
                    },
                );
                d["parameters"] = json!({"k": k, "canonical": canonical});
                d
            }
            Self::ReadSequence { u_policy } => common(
                "complete read sequence",
                "ASCII bytes of the uppercase sequence",
                json!({"case": "uppercase", "u_policy": u_policy.name(), "alphabet": "IUPAC nucleotide codes"}),
                "records with symbols outside the IUPAC nucleotide alphabet are rejected with an error",
                "as sequenced (no reverse complementing)",
            ),
            Self::ReadId {
                namespace,
                split_mate_suffix,
            } => {
                let mut d = common(
                    "namespaced read identifier with mate number",
                    "namespace bytes, 0x00, identifier bytes, 0x00, mate digit ('0' unknown, '1', '2')",
                    json!({"identifier": "first whitespace-delimited header token", "mate_suffix": if *split_mate_suffix { "trailing /1 or /2 split into mate field" } else { "kept as part of identifier" }}),
                    "none",
                    "not applicable",
                );
                d["namespace_requirements"] =
                    json!("identity is comparable only within the same namespace");
                d["parameters"] =
                    json!({"namespace": namespace, "split_mate_suffix": split_mate_suffix});
                d
            }
            Self::SourmashDna { k } => {
                let mut d = common(
                    &format!("DNA k-mer of length {k} (sourmash semantics)"),
                    "ASCII bytes of the uppercase k-mer (A,C,G,T), hashed by sourmash murmur64 without prefix",
                    json!({"case": "uppercase", "u_policy": "reject", "alphabet": "ACGT"}),
                    "k-mers containing any non-ACGT symbol are skipped and counted as filtered (sourmash add_sequence force=True)",
                    "canonical: lexicographic minimum of k-mer and reverse complement (as sourmash)",
                );
                d["parameters"] = json!({"k": k, "canonical": true});
                d["compatibility_rules"] =
                    json!("hash values equal sourmash DNA MinHash hashes for the same k and seed");
                d
            }
            Self::AlignmentPosition { anchor } => {
                let mut d = common(
                    "mapping position and strand of a mapped primary alignment",
                    "reference name bytes, 0x00, position as 8-byte little-endian (1-based), strand byte '+' or '-'",
                    json!({"anchor": anchor.name(), "position": match anchor {
                        Anchor::Leftmost => "SAM POS (leftmost aligned reference base)",
                        Anchor::FivePrime => "unclipped 5' end: forward POS - leading S/H clips; reverse aligned end + trailing S/H clips",
                    }}),
                    "unmapped, secondary and supplementary records are skipped and counted as filtered; duplicate and QC-fail records are kept",
                    "strand of the alignment (FLAG 0x10)",
                );
                d["input_format_constraints"] = json!(["SAM", "BAM"]);
                d["reference_requirements"] = json!(
                    "reference names as in the SAM header; comparable only under the same reference naming"
                );
                d["parameters"] = json!({"anchor": anchor.name()});
                d
            }
            Self::VariantAllele { reference } | Self::VariantGenotype { reference } => {
                let mut d = common(
                    "normalised biallelic allele (one per ALT of each record)",
                    "contig bytes, 0x00, 1-based position as 8-byte little-endian, REF bytes, 0x00, ALT bytes (upper case)",
                    json!({"split": "multiallelic records split into one allele per ALT (bcftools norm -m-any)",
                    "normalization": if reference.is_some() { "left-aligned" } else { "trim-only" },
                    "rules": if reference.is_some() {
                        "REF checked against the reference (mismatch is an error); trimmed and left-aligned as bcftools norm -f"
                    } else {
                        "common trailing then leading bases removed while both alleles keep a base; not left-aligned, so equivalent indels in repeats can differ"
                    }}),
                    "missing, '*', symbolic and breakend alleles are skipped and counted as filtered; FILTER is not applied",
                    "forward strand of the reference",
                );
                d["input_format_constraints"] = json!(["VCF", "BCF"]);
                d["reference_requirements"] = match reference {
                    Some(r) => json!(format!(
                        "reference with content SHA-256 {r} (names and upper-case sequences)"
                    )),
                    None => json!("none (trim-only)"),
                };
                d["parameters"] = json!({"reference_sha256": reference});
                if let Self::VariantGenotype { .. } = self {
                    d["element_definition"] =
                        json!("genotype of one sample relative to one normalised biallelic allele");
                    d["canonical_encoding"] = json!(
                        "allele encoding (as variant-allele), 0x00, sample name, 0x00, genotype text"
                    );
                    d["normalization_rules"]["genotype"] = json!(
                        "each called allele written 0 (reference), 1 (this ALT), o (another ALT of the record) or . (missing); phased genotypes keep order joined by |, unphased are sorted (0<1<o<.) joined by /; haploid is one symbol; a GT written '.' is the missing call '.'; every state including 0/0 is an element"
                    );
                    d["namespace_requirements"] =
                        json!("sample names are comparable only within the same naming of samples");
                }
                d
            }
            Self::RnaKmer {
                k,
                canonical,
                t_to_u,
            } => {
                let mut d = common(
                    &format!("RNA k-mer of length {k}"),
                    "ASCII bytes of the uppercase k-mer (A,C,G,U)",
                    json!({"case": "uppercase", "t_policy": if *t_to_u { "to-u" } else { "reject" }, "alphabet": "ACGU"}),
                    "k-mers containing any symbol outside A, C, G, U (and T when converted) are skipped and counted as filtered",
                    if *canonical {
                        "canonical: lexicographic minimum of k-mer and reverse complement"
                    } else {
                        "forward strand only (stranded RNA)"
                    },
                );
                d["parameters"] = json!({"k": k, "canonical": canonical, "t_to_u": t_to_u});
                d
            }
            Self::ProteinKmer { k } => {
                let mut d = common(
                    &format!("amino-acid k-mer of length {k}"),
                    "ASCII bytes of the uppercase k-mer",
                    json!({"case": "uppercase", "alphabet": "as written (sourmash add_protein semantics: no symbol filtering)"}),
                    "none: every window of k residues is an element",
                    "not applicable",
                );
                d["parameters"] = json!({"k": k});
                d["compatibility_rules"] = json!(
                    "elements equal sourmash protein k-mers; hashed with sourmash murmur64 (seed 42) they equal sourmash protein MinHash hashes"
                );
                d
            }
            Self::TranslatedKmer { k } => {
                let mut d = common(
                    &format!(
                        "amino-acid k-mer of length {k} from the six-frame translation of DNA"
                    ),
                    "ASCII bytes of the uppercase amino-acid k-mer ('*' stop, 'X' untranslatable codon)",
                    json!({"genetic_code": 1, "frames": "3 forward + 3 reverse-complement, full codons only", "codons": "standard table plus four-fold degenerate codons ending in N; other codons with non-ACGT symbols translate to X (sourmash 4.9 semantics)"}),
                    "none: every window of k residues of every frame is an element",
                    "both strands (six frames); no canonical form",
                );
                d["parameters"] = json!({"k": k, "genetic_code": 1});
                d["compatibility_rules"] = json!(
                    "elements equal sourmash translated protein k-mers; hashed with sourmash murmur64 (seed 42) they equal sourmash protein MinHash hashes of DNA input"
                );
                d
            }
            Self::VariantVrs { reference } => {
                let mut d = common(
                    "GA4GH VRS 2.0 Allele identifier of each sequence ALT",
                    "ASCII bytes of the computed identifier ga4gh:VA.<sha512t24u> (VRS 2.0 digest serialisation)",
                    json!({"normalization": "VRS fully-justified (VOCA) with reference length expressions, as vrs-python 2.3.3", "sequence_reference": "refget accession SQ.<sha512t24u> of each reference contig"}),
                    "missing, '*', symbolic and breakend alleles are skipped and counted as filtered; REF must match the reference",
                    "forward strand of the reference",
                );
                d["input_format_constraints"] = json!(["VCF", "BCF"]);
                d["reference_requirements"] = json!(format!(
                    "reference with content SHA-256 {} (identifiers carry the refget accession of each contig)",
                    reference.as_deref().unwrap_or("unset")
                ));
                d["parameters"] = json!({"reference_sha256": reference, "vrs_version": "2.0"});
                d["compatibility_rules"] = json!(
                    "elements are VRS 2.0 computed identifiers, equal to vrs-python ga4gh_identify for the same allele and sequence"
                );
                d
            }
            Self::VariantSv => {
                let mut d = common(
                    "precise structural variant: symbolic allele with extent, or breakend junction",
                    "symbolic: contig, 0x00, POS (8-byte LE), ALT text, 0x00, END (8-byte LE; SVLEN for <INS>); breakend: 'BND', 0x00, then both sides (contig, 0x00, position 8-byte LE, '+' kept left / '-' kept right) in ascending order",
                    json!({"end": "INFO/END, else POS + |SVLEN|", "breakend": "VCF 4.3 section 5.4 orientation; mate records give one junction", "no_left_alignment": "positions as written"}),
                    "sequence alleles, <*> and <NON_REF> are ignored; IMPRECISE or CIPOS/CIEND records, unknown extents, single breakends and breakends with inserted bases are skipped and counted as filtered",
                    "forward strand of the reference; breakend orientation explicit",
                );
                d["input_format_constraints"] = json!(["VCF", "BCF"]);
                d["reference_requirements"] = json!(
                    "contig names as written; comparable only under the same reference naming"
                );
                d["parameters"] = json!({});
                d
            }
            Self::AlignmentRecord => {
                let mut d = common(
                    "one mapped alignment record (primary, secondary or supplementary)",
                    "read name, 0x00, segment digit ('0' unpaired, '1' READ1, '2' READ2), 0x00, reference name, 0x00, 1-based POS as 8-byte little-endian, strand byte, canonical CIGAR text",
                    json!({"cigar": "= and X written as M; adjacent equal operations joined; zero-length operations dropped", "position": "SAM POS (leftmost aligned base)"}),
                    "unmapped records are skipped and counted as filtered; record filters apply",
                    "strand of the alignment (FLAG 0x10)",
                );
                d["input_format_constraints"] = json!(["SAM", "BAM", "CRAM"]);
                d["reference_requirements"] = json!(
                    "reference names as in the SAM header; comparable only under the same reference naming"
                );
                d["parameters"] = json!({});
                d
            }
            Self::Fragment => {
                let mut d = common(
                    "paired-end fragment of a properly paired primary alignment pair",
                    "for each mate: reference name bytes, 0x00, unclipped 5' position as 8-byte little-endian (1-based), strand byte '+' or '-'; the two mates in ascending order",
                    json!({"ends": "unclipped 5' ends of both mates (samtools markdup pair signature)", "mate": "RNEXT, PNEXT, FLAG 0x20 and MC tag (samtools fixmate -m)", "library": "not part of the element"}),
                    "only READ1 records that are paired, properly paired, primary and with both mates mapped give an element; other records are counted as filtered; a candidate without MC is an error",
                    "strand of each mate",
                );
                d["input_format_constraints"] = json!(["SAM", "BAM", "CRAM"]);
                d["reference_requirements"] = json!(
                    "reference names as in the SAM header; comparable only under the same reference naming"
                );
                d["parameters"] = json!({});
                d
            }
            Self::Interval => {
                let mut d = common(
                    "genomic interval record (contig, start, end)",
                    "contig bytes, 0x00, 0-based start and end (half-open) as 8-byte little-endian integers",
                    json!({"coordinates": "0-based half-open; GFF3/GTF start - 1", "attributes": "ignored (name, score, strand, feature type, ids)"}),
                    "comment, track and browser lines are skipped; rows of zero length are records that cover no base",
                    "ignored (records on either strand with equal coordinates are one element)",
                );
                d["input_format_constraints"] = json!(["BED", "GFF3", "GTF"]);
                d["reference_requirements"] =
                    json!("contig names as written; comparable only under the same contig naming");
                d["parameters"] = json!({});
                d
            }
            Self::AnnotationFeature { feature_type } => {
                let mut d = common(
                    &format!("stable identifier of a {feature_type} feature"),
                    "feature type bytes, 0x00, identifier bytes",
                    json!({"identifier": "GFF3: ID attribute; GTF: <type>_id attribute (gene_id, transcript_id, ...)", "escapes": "taken verbatim (GFF3 percent-escapes not decoded)"}),
                    "rows of other feature types are ignored; rows of this type without an identifier are skipped and counted as filtered",
                    "ignored",
                );
                d["input_format_constraints"] = json!(["GFF3", "GTF"]);
                d["namespace_requirements"] = json!(
                    "identifiers are comparable only within the same annotation naming (e.g. Ensembl gene IDs)"
                );
                d["parameters"] = json!({"feature_type": feature_type});
                d
            }
        }
    }

    /// Feed the canonical encodings of all elements of `rec` to `emit`.
    pub fn extract(
        &self,
        rec: &Record,
        stats: &mut ExtractionStats,
        buf: &mut Vec<u8>,
        emit: &mut dyn FnMut(&[u8]),
    ) -> Result<(), ProfileError> {
        stats.records += 1;
        stats.bases += rec.seq.len() as u64;
        match self {
            Self::DnaKmer {
                k,
                canonical,
                u_policy,
            } => {
                let mode = if *canonical {
                    Orient::LexMin
                } else {
                    Orient::Forward
                };
                extract_kmers(&rec.seq, *k, mode, *u_policy, stats, buf, emit)
            }
            Self::SourmashDna { k } => extract_kmers(
                &rec.seq,
                *k,
                Orient::LexMin,
                UPolicy::Reject,
                stats,
                buf,
                emit,
            ),
            Self::ReadSequence { u_policy } => {
                buf.clear();
                for &b in &rec.seq {
                    let u = b.to_ascii_uppercase();
                    let u = if u == b'U' && *u_policy == UPolicy::ToT {
                        b'T'
                    } else {
                        u
                    };
                    if !is_iupac_nucleotide(u) || (u == b'U' && *u_policy == UPolicy::Reject) {
                        return Err(ProfileError(format!(
                            "record {:?}: symbol {:?} outside the IUPAC nucleotide alphabet",
                            String::from_utf8_lossy(rec.id()),
                            b as char
                        )));
                    }
                    buf.push(u);
                }
                stats.elements += 1;
                emit(buf);
                Ok(())
            }
            Self::AlignmentPosition { .. } => Err(ProfileError(
                "the alignment-position profile needs SAM or BAM input".into(),
            )),
            Self::VariantAllele { .. } | Self::VariantGenotype { .. } => Err(ProfileError(
                format!("the {} profile needs VCF or BCF input", self.id()),
            )),
            Self::RnaKmer {
                k,
                canonical,
                t_to_u,
            } => {
                // Work in DNA space (U as T), emit with U.
                let dna: Vec<u8> = rec
                    .seq
                    .iter()
                    .map(|&b| match b.to_ascii_uppercase() {
                        b'U' => b'T',
                        b'T' if !*t_to_u => b'X',
                        x => x,
                    })
                    .collect();
                let mode = if *canonical {
                    Orient::LexMin
                } else {
                    Orient::Forward
                };
                extract_kmers(&dna, *k, mode, UPolicy::Reject, stats, buf, &mut |e| {
                    let rna: Vec<u8> = e
                        .iter()
                        .map(|&b| if b == b'T' { b'U' } else { b })
                        .collect();
                    emit(&rna)
                })
            }
            Self::ProteinKmer { k } => {
                let seq = rec.seq.to_ascii_uppercase();
                for w in seq.windows(*k) {
                    stats.elements += 1;
                    emit(w);
                }
                Ok(())
            }
            Self::TranslatedKmer { k } => {
                let fw = rec.seq.to_ascii_uppercase();
                let rc: Vec<u8> = fw.iter().rev().map(|&b| sourmash_complement(b)).collect();
                for frame in 0..3 {
                    for strand in [&fw, &rc] {
                        let aa: Vec<u8> = strand
                            .get(frame..)
                            .unwrap_or_default()
                            .as_chunks::<3>()
                            .0
                            .iter()
                            .map(|c| translate_codon(c))
                            .collect();
                        for w in aa.windows(*k) {
                            stats.elements += 1;
                            emit(w);
                        }
                    }
                }
                Ok(())
            }
            Self::VariantVrs { .. } => Err(ProfileError(
                "the variant-vrs profile needs VCF or BCF input".into(),
            )),
            Self::VariantSv => Err(ProfileError(
                "the variant-sv profile needs VCF or BCF input".into(),
            )),
            Self::AlignmentRecord => Err(ProfileError(
                "the alignment-record profile needs SAM, BAM or CRAM input".into(),
            )),
            Self::Fragment => Err(ProfileError(
                "the fragment profile needs SAM, BAM or CRAM input".into(),
            )),
            Self::Interval => Err(ProfileError(
                "the interval profile needs BED, GFF3 or GTF input".into(),
            )),
            Self::AnnotationFeature { .. } => Err(ProfileError(
                "the annotation-feature profile needs GFF3 or GTF input".into(),
            )),
            Self::ReadId {
                namespace,
                split_mate_suffix,
            } => {
                let mut id = rec.id();
                let mut mate = b'0';
                if *split_mate_suffix
                    && id.len() > 2
                    && id[id.len() - 2] == b'/'
                    && matches!(id[id.len() - 1], b'1' | b'2')
                {
                    mate = id[id.len() - 1];
                    id = &id[..id.len() - 2];
                }
                if id.is_empty() || id.contains(&0) {
                    return Err(ProfileError(format!(
                        "record with empty or NUL-containing identifier (header {:?})",
                        String::from_utf8_lossy(&rec.header)
                    )));
                }
                buf.clear();
                buf.extend_from_slice(namespace.as_bytes());
                buf.push(0);
                buf.extend_from_slice(id);
                buf.push(0);
                buf.push(mate);
                stats.elements += 1;
                emit(buf);
                Ok(())
            }
        }
    }
}

fn is_iupac_nucleotide(b: u8) -> bool {
    matches!(
        b,
        b'A' | b'C'
            | b'G'
            | b'T'
            | b'U'
            | b'R'
            | b'Y'
            | b'S'
            | b'W'
            | b'K'
            | b'M'
            | b'B'
            | b'D'
            | b'H'
            | b'V'
            | b'N'
    )
}

#[inline]
/// sourmash's complement for translation: A, C, G, T, N; others become 0.
fn sourmash_complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'N' => b'N',
        _ => 0,
    }
}

/// Standard genetic code (NCBI table 1) with the four-fold degenerate
/// codons ending in N, as sourmash; anything else is `X`.
fn translate_codon(c: &[u8]) -> u8 {
    let idx = |b: u8| match b {
        b'T' => Some(0),
        b'C' => Some(1),
        b'A' => Some(2),
        b'G' => Some(3),
        _ => None,
    };
    // TCAG order: amino acids of codons TTT, TTC, TTA, TTG, TCT, ...
    const AA: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    match (idx(c[0]), idx(c[1]), idx(c[2])) {
        (Some(a), Some(b), Some(x)) => AA[a * 16 + b * 4 + x],
        (Some(a), Some(b), None) if c[2] == b'N' => {
            // Four-fold degenerate boxes only.
            let first = AA[a * 16 + b * 4];
            if (0..4).all(|x| AA[a * 16 + b * 4 + x] == first) {
                first
            } else {
                b'X'
            }
        }
        _ => b'X',
    }
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Orient {
    Forward,
    LexMin,
}

fn extract_kmers(
    seq: &[u8],
    k: usize,
    mode: Orient,
    u_policy: UPolicy,
    stats: &mut ExtractionStats,
    buf: &mut Vec<u8>,
    emit: &mut dyn FnMut(&[u8]),
) -> Result<(), ProfileError> {
    if seq.len() < k {
        return Ok(());
    }
    // Normalise once; invalid positions become 0.
    let norm: Vec<u8> = seq
        .iter()
        .map(|&b| match b.to_ascii_uppercase() {
            x @ (b'A' | b'C' | b'G' | b'T') => x,
            b'U' if u_policy == UPolicy::ToT => b'T',
            _ => 0,
        })
        .collect();
    let windows = norm.len() - k + 1;
    let mut run_start = 0usize; // first index after the last invalid symbol
    let mut rc = vec![0u8; k];
    for end in 0..norm.len() {
        if norm[end] == 0 {
            run_start = end + 1;
            continue;
        }
        if end + 1 < k {
            continue;
        }
        let start = end + 1 - k;
        if start < run_start {
            continue;
        }
        let fwd = &norm[start..=end];
        if mode != Orient::Forward {
            for (i, &b) in fwd.iter().enumerate() {
                rc[k - 1 - i] = complement(b);
            }
        }
        buf.clear();
        match mode {
            Orient::Forward => buf.extend_from_slice(fwd),
            Orient::LexMin => buf.extend_from_slice(if rc.as_slice() < fwd { &rc } else { fwd }),
        }
        stats.elements += 1;
        emit(buf);
    }
    let emitted_here = {
        // windows that were valid = windows - filtered; compute filtered directly
        let mut valid = 0u64;
        let mut run = 0usize;
        for &b in &norm {
            if b == 0 {
                run = 0;
            } else {
                run += 1;
                if run >= k {
                    valid += 1;
                }
            }
        }
        valid
    };
    stats.filtered += windows as u64 - emitted_here;
    Ok(())
}
