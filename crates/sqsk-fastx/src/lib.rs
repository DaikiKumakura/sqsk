//! Strict streaming FASTA and FASTQ parsing.
//!
//! - The format is identified from content (`>` FASTA, `@` FASTQ).
//! - FASTA records may span multiple lines; FASTQ records are four lines
//!   (multi-line FASTQ is rejected explicitly rather than misparsed).
//! - Truncated records, sequence/quality length mismatches, missing `+`
//!   separators and empty headers are errors, never silently accepted.
//! - `\r\n` line endings are accepted.

#![forbid(unsafe_code)]

use std::fmt;
use std::io::BufRead;

/// Sequence file format.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    /// FASTA.
    Fasta,
    /// FASTQ.
    Fastq,
}

impl Format {
    /// IANA-style media type used in metadata.
    pub fn media_type(self) -> &'static str {
        match self {
            Self::Fasta => "text/x-fasta",
            Self::Fastq => "text/x-fastq",
        }
    }
}

/// Parse error with 1-based line number.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParseError {
    /// Line number where the problem was detected.
    pub line: u64,
    /// Description.
    pub message: String,
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "line {}: {}", self.line, self.message)
    }
}

impl std::error::Error for ParseError {}

/// One record. Buffers are reused between records.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct Record {
    /// Header line without the leading `>`/`@`.
    pub header: Vec<u8>,
    /// Sequence bytes as read (no normalisation).
    pub seq: Vec<u8>,
    /// Quality bytes (FASTQ only).
    pub qual: Option<Vec<u8>>,
}

impl Record {
    /// First whitespace-delimited token of the header.
    pub fn id(&self) -> &[u8] {
        let end = self
            .header
            .iter()
            .position(|b| b.is_ascii_whitespace())
            .unwrap_or(self.header.len());
        &self.header[..end]
    }
}

/// Streaming reader.
pub struct Reader<R> {
    inner: R,
    format: Option<Format>,
    line: u64,
    buf: Vec<u8>,
    pending_header: Option<Vec<u8>>,
    done: bool,
}

impl<R: BufRead> Reader<R> {
    /// Wrap a buffered reader.
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            format: None,
            line: 0,
            buf: Vec::new(),
            pending_header: None,
            done: false,
        }
    }

    /// Detected format (after the first record has been read or [`Self::detect`] was called).
    pub fn format(&self) -> Option<Format> {
        self.format
    }

    fn err(&self, message: impl Into<String>) -> ParseError {
        ParseError {
            line: self.line,
            message: message.into(),
        }
    }

    /// Read one line into `self.buf` without the line terminator. Returns false at EOF.
    fn read_line(&mut self) -> Result<bool, ParseError> {
        self.buf.clear();
        let n = self
            .inner
            .read_until(b'\n', &mut self.buf)
            .map_err(|e| self.err(format!("I/O error: {e}")))?;
        if n == 0 {
            return Ok(false);
        }
        self.line += 1;
        if self.buf.last() == Some(&b'\n') {
            self.buf.pop();
            if self.buf.last() == Some(&b'\r') {
                self.buf.pop();
            }
        }
        Ok(true)
    }

    /// Detect the format from the first non-empty line.
    pub fn detect(&mut self) -> Result<Option<Format>, ParseError> {
        if self.format.is_some() || self.done {
            return Ok(self.format);
        }
        loop {
            if !self.read_line()? {
                self.done = true;
                return Ok(None);
            }
            if self.buf.is_empty() {
                continue;
            }
            let f = match self.buf[0] {
                b'>' => Format::Fasta,
                b'@' => Format::Fastq,
                _ => return Err(self.err("input is neither FASTA ('>') nor FASTQ ('@')")),
            };
            self.format = Some(f);
            self.pending_header = Some(self.buf[1..].to_vec());
            return Ok(Some(f));
        }
    }

    /// Read the next record into `rec`; returns `Ok(false)` at end of input.
    pub fn next_record(&mut self, rec: &mut Record) -> Result<bool, ParseError> {
        if self.format.is_none() && self.detect()?.is_none() {
            return Ok(false);
        }
        let Some(header) = self.pending_header.take() else {
            return Ok(false);
        };
        if header.is_empty() {
            return Err(self.err("empty record header"));
        }
        rec.header.clear();
        rec.header.extend_from_slice(&header);
        rec.seq.clear();
        match self.format.expect("detected") {
            Format::Fasta => {
                rec.qual = None;
                while self.read_line()? {
                    if self.buf.first() == Some(&b'>') {
                        self.pending_header = Some(self.buf[1..].to_vec());
                        break;
                    }
                    if self.buf.first() == Some(&b';') {
                        continue; // legacy comment line
                    }
                    rec.seq
                        .extend(self.buf.iter().filter(|b| !b.is_ascii_whitespace()));
                }
            }
            Format::Fastq => {
                if !self.read_line()? {
                    return Err(self.err("truncated FASTQ record: missing sequence line"));
                }
                rec.seq.extend_from_slice(&self.buf);
                if !self.read_line()? {
                    return Err(self.err("truncated FASTQ record: missing '+' line"));
                }
                if self.buf.first() != Some(&b'+') {
                    return Err(
                        self.err("expected '+' separator (multi-line FASTQ is not supported)")
                    );
                }
                if !self.read_line()? {
                    return Err(self.err("truncated FASTQ record: missing quality line"));
                }
                if self.buf.len() != rec.seq.len() {
                    return Err(self.err(format!(
                        "quality length {} differs from sequence length {}",
                        self.buf.len(),
                        rec.seq.len()
                    )));
                }
                if let Some(b) = self.buf.iter().find(|b| !(33..=126).contains(*b)) {
                    return Err(self.err(format!("invalid quality character {b:#04x}")));
                }
                let mut q = rec.qual.take().unwrap_or_default();
                q.clear();
                q.extend_from_slice(&self.buf);
                rec.qual = Some(q);
                // Next header (skip blank lines between records).
                loop {
                    if !self.read_line()? {
                        break;
                    }
                    if self.buf.is_empty() {
                        continue;
                    }
                    if self.buf[0] != b'@' {
                        return Err(self.err("expected '@' at start of FASTQ record"));
                    }
                    self.pending_header = Some(self.buf[1..].to_vec());
                    break;
                }
            }
        }
        Ok(true)
    }
}
