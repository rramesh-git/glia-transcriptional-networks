//! Region quantification: sweep a bedGraph/wig signal track over a regions
//! TSV and emit per-region mean, max, and covered bases.
//!
//! Regions TSV (tab-separated, with header): region_id, chrom, start, end.
//! Both inputs are processed in one pass per chromosome; regions are grouped
//! by chromosome so chromosome ordering differences between files are safe.

use std::collections::HashMap;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{ensure, Result};

use crate::wiggle::{SignalLine, SignalLines};

#[derive(Debug, Clone)]
struct Region {
    order: usize,
    id: String,
    chrom: String,
    start: u64,
    end: u64,
    sum_vbp: f64,
    max_v: f64,
    cov_bp: u64,
    touched: bool,
}

/// Returns the number of regions quantified.
pub fn quant_regions(regions_path: &Path, signal_path: &Path, output_path: &Path) -> Result<usize> {
    let text = std::fs::read_to_string(regions_path)?;
    let mut regions: Vec<Region> = Vec::new();
    for (i, line) in text.lines().enumerate() {
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = t.split('\t').collect();
        if i == 0 && cols[0].trim().to_ascii_lowercase().starts_with("region") {
            continue; // header
        }
        if cols.len() < 4 {
            continue;
        }
        let (start, end): (u64, u64) = (cols[2].parse()?, cols[3].parse()?);
        if end > start {
            regions.push(Region {
                order: regions.len(),
                id: cols[0].to_string(),
                chrom: cols[1].to_string(),
                start,
                end,
                sum_vbp: 0.0,
                max_v: f64::NEG_INFINITY,
                cov_bp: 0,
                touched: false,
            });
        }
    }
    ensure!(!regions.is_empty(), "no regions parsed from {}", regions_path.display());

    let mut by_chrom: HashMap<String, Vec<usize>> = HashMap::new();
    for (i, r) in regions.iter().enumerate() {
        by_chrom.entry(r.chrom.clone()).or_default().push(i);
    }
    for v in by_chrom.values_mut() {
        v.sort_by_key(|&i| (regions[i].start, regions[i].end));
    }

    let signals = SignalLines::open(signal_path)?;
    let mut cur_chrom: Option<String> = None;
    let mut cursor = 0usize;
    let mut cur_list: Vec<usize> = Vec::new();
    let mut open: Vec<usize> = Vec::new();

    for line in signals {
        let SignalLine::Region { chrom, start, end, value } = line?;
        if value.is_nan() {
            continue;
        }
        if cur_chrom.as_deref() != Some(chrom.as_str()) {
            open.clear();
            cur_chrom = Some(chrom.clone());
            cur_list = by_chrom.get(chrom.as_str()).cloned().unwrap_or_default();
            cursor = 0;
        }
        if cur_list.is_empty() {
            continue;
        }
        // regions ending before this line cannot overlap it or any later line
        while cursor < cur_list.len() && regions[cur_list[cursor]].end <= start {
            cursor += 1;
        }
        // open regions beginning before this line ends
        while cursor < cur_list.len() && regions[cur_list[cursor]].start < end {
            let idx = cur_list[cursor];
            if regions[idx].end > start {
                open.push(idx);
            }
            cursor += 1;
        }
        // accumulate, dropping regions that ended
        let mut still_open: Vec<usize> = Vec::with_capacity(open.len());
        for &idx in open.iter() {
            {
                let r = &mut regions[idx];
                let s = r.start.max(start);
                let e = r.end.min(end);
                if e > s {
                    r.sum_vbp += value * (e - s) as f64;
                    if value > r.max_v {
                        r.max_v = value;
                    }
                    r.cov_bp += e - s;
                    r.touched = true;
                }
            }
            if regions[idx].end > start {
                still_open.push(idx);
            }
        }
        open = still_open;
    }

    regions.sort_by_key(|r| r.order);
    if let Some(dir) = output_path.parent() {
        std::fs::create_dir_all(dir)?;
    }
    let f = std::fs::File::create(output_path)?;
    let mut w = BufWriter::new(f);
    writeln!(w, "region_id\tchrom\tstart\tend\tmean\tmax\tcovered_bp\tlength_bp")?;
    for r in &regions {
        let len = (r.end - r.start) as f64;
        let mean = if len > 0.0 { r.sum_vbp / len } else { 0.0 };
        let maxv = if r.touched { r.max_v } else { 0.0 };
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{}\t{}",
            r.id, r.chrom, r.start, r.end, mean, maxv, r.cov_bp, r.end - r.start
        )?;
    }
    w.flush()?;
    Ok(regions.len())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sweep_quantifies() {
        let dir = std::env::temp_dir();
        let rid = std::process::id();
        let rp = dir.join(format!("trackengine_qr_{}_regions.tsv", rid));
        let sp = dir.join(format!("trackengine_qr_{}_signal.bedGraph", rid));
        let op = dir.join(format!("trackengine_qr_{}_out.tsv", rid));
        std::fs::write(&rp, "region_id\tchrom\tstart\tend\nG1p\tchr1\t0\t100\nG1b\tchr1\t100\t300\nG2p\tchr2\t0\t100\n").unwrap();
        std::fs::write(
            &sp,
            "chr1\t0\t50\t2.0\nchr1\t50\t100\t4.0\nchr1\t100\t300\t1.0\nchr2\t0\t100\t10.0\n",
        )
        .unwrap();
        let n = quant_regions(&rp, &sp, &op).unwrap();
        assert_eq!(n, 3);
        let out = std::fs::read_to_string(&op).unwrap();
        let rows: Vec<Vec<&str>> = out.lines().skip(1).map(|l| l.split('\t').collect()).collect();
        // G1p: (2*50 + 4*50)/100 = 3
        assert_eq!(rows[0][0], "G1p");
        assert!((rows[0][4].parse::<f64>().unwrap() - 3.0).abs() < 1e-9);
        // G1b: 1.0
        assert!((rows[1][4].parse::<f64>().unwrap() - 1.0).abs() < 1e-9);
        // G2p: 10
        assert!((rows[2][4].parse::<f64>().unwrap() - 10.0).abs() < 1e-9);
        for p in [&rp, &sp, &op] {
            let _ = std::fs::remove_file(p);
        }
    }
}
