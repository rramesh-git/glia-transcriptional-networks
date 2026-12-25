//! Tolerant BED reader/writer. Accepts BED3..BEDn and narrowPeak, skips
//! comments and track lines, sorts by coordinate.

use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use anyhow::{anyhow, Context, Result};

use crate::intervals::Interval;

#[derive(Debug, Clone)]
pub struct BedRecord {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub name: String,
    pub score: f64,
    pub strand: char,
}

impl BedRecord {
    pub fn interval(&self) -> Interval {
        Interval::new(self.chrom.clone(), self.start, self.end)
    }
}

pub fn read_bed(path: &Path) -> Result<Vec<BedRecord>> {
    let f = std::fs::File::open(path).with_context(|| format!("open {}", path.display()))?;
    let br = BufReader::new(f);
    let mut out = Vec::new();
    for (ln, line) in br.lines().enumerate() {
        let line = line?;
        let t = line.trim_end();
        if t.is_empty() || t.starts_with('#') || t.starts_with("track") || t.starts_with("browser") {
            continue;
        }
        let mut cols: Vec<&str> = t.split('\t').collect();
        if cols.len() < 3 || cols[1].parse::<u64>().is_err() || cols[2].parse::<u64>().is_err() {
            // some files are whitespace-separated
            let alt: Vec<&str> = t.split_whitespace().collect();
            if alt.len() >= 3 && alt[1].parse::<u64>().is_ok() && alt[2].parse::<u64>().is_ok() {
                cols = alt;
            } else {
                continue;
            }
        }
        let start: u64 = cols[1].parse().map_err(|_| anyhow!("{}: bad start at line {}", path.display(), ln + 1))?;
        let end: u64 = cols[2].parse().map_err(|_| anyhow!("{}: bad end at line {}", path.display(), ln + 1))?;
        if end <= start {
            continue;
        }
        let name = cols.get(3).map(|s| s.to_string()).unwrap_or_default();
        let score: f64 = cols.get(4).and_then(|s| s.parse().ok()).unwrap_or(0.0);
        let strand = cols.get(5).and_then(|s| s.chars().next()).unwrap_or('.');
        out.push(BedRecord { chrom: cols[0].to_string(), start, end, name, score, strand });
    }
    out.sort_by(|a, b| a.chrom.cmp(&b.chrom).then(a.start.cmp(&b.start)).then(a.end.cmp(&b.end)));
    Ok(out)
}

pub fn write_bed(path: &Path, records: &[BedRecord]) -> Result<()> {
    if let Some(dir) = path.parent() {
        std::fs::create_dir_all(dir)?;
    }
    let f = std::fs::File::create(path)?;
    let mut w = BufWriter::new(f);
    for r in records {
        writeln!(w, "{}\t{}\t{}\t{}\t{}\t{}", r.chrom, r.start, r.end, r.name, fmt_score(r.score), r.strand)?;
    }
    w.flush()?;
    Ok(())
}

fn fmt_score(s: f64) -> String {
    if s.fract() == 0.0 && s.abs() < 1e12 {
        format!("{}", s as i64)
    } else {
        format!("{:.2}", s)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp(name: &str) -> std::path::PathBuf {
        let mut p = std::env::temp_dir();
        p.push(format!("trackengine_test_{}_{}", std::process::id(), name));
        p
    }

    #[test]
    fn reads_tolerant_bed() {
        let p = tmp("bed.bed");
        std::fs::write(
            &p,
            b"track name=x\n# comment\nchr1\t100\t200\tpeak1\t7.5\t+\nchr1\t50\t60\nchr2\t1\t2\tn\t3\t.\n",
        )
        .unwrap();
        let recs = read_bed(&p).unwrap();
        assert_eq!(recs.len(), 3);
        assert_eq!(recs[0].chrom, "chr1");
        assert_eq!(recs[0].start, 50); // sorted
        assert!((recs[1].score - 7.5).abs() < 1e-9);
        assert!((recs[2].score - 3.0).abs() < 1e-9);
        let _ = std::fs::remove_file(&p);
    }
}
