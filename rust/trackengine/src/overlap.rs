//! Reciprocal overlap between two BED peak sets, the conservation primitive:
//! a pair (a, b) is conserved when the overlap is at least `min_frac` of both
//! interval lengths. For each a, the b with the largest overlap is reported.

use std::collections::HashMap;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::Result;

use crate::bed::BedRecord;

#[derive(Debug, Clone)]
pub struct OverlapHit {
    pub a_index: usize,
    pub b_index: usize,
    pub overlap_bp: u64,
}

pub fn reciprocal_overlap(a: &[BedRecord], b: &[BedRecord], min_frac: f64) -> Vec<OverlapHit> {
    let mut by_chrom: HashMap<&str, Vec<usize>> = HashMap::new();
    for (i, r) in b.iter().enumerate() {
        by_chrom.entry(r.chrom.as_str()).or_default().push(i);
    }
    for v in by_chrom.values_mut() {
        v.sort_by_key(|&i| (b[i].start, b[i].end));
    }

    let mut hits = Vec::new();
    for (ai, ra) in a.iter().enumerate() {
        let Some(bidx) = by_chrom.get(ra.chrom.as_str()) else { continue };
        let mut j = bidx.partition_point(|&i| b[i].end <= ra.start);
        let mut best: Option<(u64, usize)> = None;
        while j < bidx.len() && b[bidx[j]].start < ra.end {
            let bi = bidx[j];
            let s = b[bi].start.max(ra.start);
            let e = b[bi].end.min(ra.end);
            let ov = e.saturating_sub(s);
            if ov > 0 {
                let ok_a = (ov as f64) >= min_frac * (ra.end - ra.start) as f64;
                let ok_b = (ov as f64) >= min_frac * (b[bi].end - b[bi].start) as f64;
                if ok_a && ok_b && best.map(|(o, _)| ov > o).unwrap_or(true) {
                    best = Some((ov, bi));
                }
            }
            j += 1;
        }
        if let Some((ov, bi)) = best {
            hits.push(OverlapHit { a_index: ai, b_index: bi, overlap_bp: ov });
        }
    }
    hits
}

/// Write hits as BED with the a-record coordinates and "a_name|b_name" ids.
pub fn write_hits(path: &Path, a: &[BedRecord], b: &[BedRecord], hits: &[OverlapHit]) -> Result<()> {
    if let Some(dir) = path.parent() {
        std::fs::create_dir_all(dir)?;
    }
    let f = std::fs::File::create(path)?;
    let mut w = BufWriter::new(f);
    for h in hits {
        let ra = &a[h.a_index];
        let rb = &b[h.b_index];
        writeln!(
            w,
            "{}\t{}\t{}\t{}|{}\t{}\t{}",
            ra.chrom, ra.start, ra.end, ra.name, rb.name, h.overlap_bp, ra.strand
        )?;
    }
    w.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(chrom: &str, start: u64, end: u64) -> BedRecord {
        BedRecord { chrom: chrom.into(), start, end, name: "x".into(), score: 0.0, strand: '.' }
    }

    #[test]
    fn reciprocal_threshold() {
        let a = vec![rec("chr1", 0, 100)];
        let b_half = vec![rec("chr1", 60, 200)]; // overlap 40 < 50
        let b_ok = vec![rec("chr1", 50, 150)]; // overlap 50 >= 50 both sides
        assert!(reciprocal_overlap(&a, &b_half, 0.5).is_empty());
        let hits = reciprocal_overlap(&a, &b_ok, 0.5);
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].overlap_bp, 50);
        assert!(reciprocal_overlap(&a, &b_ok, 0.51).is_empty());
    }
}
