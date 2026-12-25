//! Streaming readers for text signal tracks: bedGraph and wig
//! (fixedStep/varStep). gzip is detected by file extension.

use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::Result;
use flate2::read::GzDecoder;

#[derive(Debug, Clone, PartialEq)]
pub enum SignalLine {
    Region {
        chrom: String,
        start: u64,
        end: u64,
        value: f64,
    },
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Mode {
    Bedgraph,
    FixedStep,
    VarStep,
}

pub struct SignalLines {
    inner: Box<dyn BufRead + Send>,
    chrom: String,
    pos: u64,
    step: u64,
    span: u64,
    mode: Mode,
}

impl SignalLines {
    pub fn open(path: &Path) -> Result<Self> {
        let f = std::fs::File::open(path)?;
        let inner: Box<dyn BufRead + Send> = if path.extension().map(|e| e == "gz").unwrap_or(false) {
            Box::new(BufReader::with_capacity(1 << 20, GzDecoder::new(f)))
        } else {
            Box::new(BufReader::with_capacity(1 << 20, f))
        };
        Ok(Self { inner, chrom: String::new(), pos: 0, step: 1, span: 1, mode: Mode::Bedgraph })
    }

    fn parse_header(&mut self, rest: &str, mode: Mode) {
        let mut chrom = String::new();
        let (mut start, mut step, mut span) = (0u64, 1u64, 1u64);
        for kv in rest.split_whitespace() {
            if let Some((k, v)) = kv.split_once('=') {
                match k {
                    "chrom" => chrom = v.to_string(),
                    "start" => start = v.parse().unwrap_or(0),
                    "step" => step = v.parse().unwrap_or(1),
                    "span" => span = v.parse().unwrap_or(1),
                    _ => {}
                }
            }
        }
        self.chrom = chrom;
        self.pos = start;
        self.step = step;
        self.span = span;
        self.mode = mode;
    }
}

impl Iterator for SignalLines {
    type Item = Result<SignalLine>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            let mut line = String::new();
            match self.inner.read_line(&mut line) {
                Ok(0) => return None,
                Ok(_) => {}
                Err(e) => return Some(Err(anyhow::anyhow!(e))),
            }
            let t = line.trim();
            if t.is_empty() || t.starts_with('#') || t.starts_with("track") || t.starts_with("browser") {
                continue;
            }
            let lower = t.to_ascii_lowercase();
            if lower.starts_with("fixedstep") {
                self.parse_header(&t[9..], Mode::FixedStep);
                continue;
            }
            if lower.starts_with("varstep") {
                self.parse_header(&t[7..], Mode::VarStep);
                continue;
            }
            match self.mode {
                Mode::Bedgraph => {
                    let cols: Vec<&str> = t.split('\t').collect();
                    let cols = if cols.len() >= 4 && cols[1].parse::<u64>().is_ok() {
                        cols
                    } else {
                        t.split_whitespace().collect()
                    };
                    if cols.len() >= 4 {
                        if let (Ok(s), Ok(e), Ok(v)) = (cols[1].parse(), cols[2].parse(), cols[3].parse()) {
                            if e > s {
                                return Some(Ok(SignalLine::Region { chrom: cols[0].to_string(), start: s, end: e, value: v }));
                            }
                        }
                    }
                    continue;
                }
                Mode::FixedStep => {
                    if let Ok(v) = t.parse::<f64>() {
                        let chrom = self.chrom.clone();
                        let pos = self.pos;
                        let span = self.span;
                        self.pos = self.pos.saturating_add(self.step);
                        return Some(Ok(SignalLine::Region { chrom, start: pos, end: pos.saturating_add(span), value: v }));
                    }
                    continue;
                }
                Mode::VarStep => {
                    let cols: Vec<&str> = t.split_whitespace().collect();
                    if cols.len() >= 2 {
                        if let (Ok(p), Ok(v)) = (cols[0].parse(), cols[1].parse()) {
                            let chrom = self.chrom.clone();
                            let span = self.span;
                            return Some(Ok(SignalLine::Region { chrom, start: p, end: p.saturating_add(span), value: v }));
                        }
                    }
                    continue;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp(name: &str, content: &str) -> std::path::PathBuf {
        let mut p = std::env::temp_dir();
        p.push(format!("trackengine_sig_{}_{}", std::process::id(), name));
        std::fs::write(&p, content).unwrap();
        p
    }

    #[test]
    fn reads_bedgraph() {
        let p = tmp(
            "bg.bedGraph",
            "track type=bedGraph\nchr1\t100\t200\t1.5\nchr1\t200\t250\t2.5\n",
        );
        let lines: Vec<SignalLine> = SignalLines::open(&p).unwrap().map(|l| l.unwrap()).collect();
        assert_eq!(lines.len(), 2);
        match &lines[1] {
            SignalLine::Region { chrom, start, end, value } => {
                assert_eq!((chrom.as_str(), *start, *end), ("chr1", 200, 250));
                assert!((*value - 2.5).abs() < 1e-9);
            }
            _ => panic!(),
        }
    }

    #[test]
    fn reads_fixedstep_wig() {
        let p = tmp(
            "w.wig",
            "fixedStep chrom=chr2 start=1000 step=50 span=25\n1.0\n2.0\n",
        );
        let lines: Vec<SignalLine> = SignalLines::open(&p).unwrap().map(|l| l.unwrap()).collect();
        assert_eq!(lines.len(), 2);
        match &lines[0] {
            SignalLine::Region { chrom, start, end, .. } => {
                assert_eq!((chrom.as_str(), *start, *end), ("chr2", 1000, 1025));
            }
            _ => panic!(),
        }
        match &lines[1] {
            SignalLine::Region { start, .. } => assert_eq!(*start, 1050),
            _ => panic!(),
        }
    }
}
