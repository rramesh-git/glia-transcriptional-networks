//! Intervals and merged interval sets, the shared coordinate substrate.

use std::collections::HashMap;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Interval {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
}

impl Interval {
    pub fn new(chrom: impl Into<String>, start: u64, end: u64) -> Self {
        Self { chrom: chrom.into(), start, end }
    }

    pub fn len(&self) -> u64 {
        self.end.saturating_sub(self.start)
    }
}

/// Sorted, merged set of intervals per chromosome.
#[derive(Debug, Clone, Default)]
pub struct IntervalSet {
    by_chrom: HashMap<String, Vec<(u64, u64)>>,
    total_bp: u64,
}

impl IntervalSet {
    pub fn from_intervals<I: IntoIterator<Item = Interval>>(ivs: I) -> Self {
        let mut by_chrom: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
        for iv in ivs {
            if iv.end > iv.start {
                by_chrom.entry(iv.chrom).or_default().push((iv.start, iv.end));
            }
        }
        let mut total_bp = 0u64;
        for v in by_chrom.values_mut() {
            v.sort_unstable();
            let mut merged: Vec<(u64, u64)> = Vec::with_capacity(v.len());
            for &(s, e) in v.iter() {
                match merged.last_mut() {
                    Some(last) if s <= last.1 => {
                        if e > last.1 {
                            last.1 = e;
                        }
                    }
                    _ => merged.push((s, e)),
                }
            }
            total_bp += merged.iter().map(|&(s, e)| e.saturating_sub(s)).sum::<u64>();
            *v = merged;
        }
        Self { by_chrom, total_bp }
    }

    pub fn total_bp(&self) -> u64 {
        self.total_bp
    }

    pub fn n_intervals(&self) -> usize {
        self.by_chrom.values().map(|v| v.len()).sum()
    }

    /// Total bp of overlap between [start, end) and the set on `chrom`.
    pub fn overlap_bp(&self, chrom: &str, start: u64, end: u64) -> u64 {
        if end <= start {
            return 0;
        }
        let Some(v) = self.by_chrom.get(chrom) else { return 0 };
        let mut total = 0u64;
        let mut i = v.partition_point(|&(_s, e)| e <= start);
        while i < v.len() && v[i].0 < end {
            let s = v[i].0.max(start);
            let e = v[i].1.min(end);
            if e > s {
                total += e - s;
            }
            i += 1;
        }
        total
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn merges_and_counts() {
        let set = IntervalSet::from_intervals([
            Interval::new("chr1", 0, 100),
            Interval::new("chr1", 50, 150),
            Interval::new("chr1", 200, 250),
            Interval::new("chr2", 10, 20),
        ]);
        assert_eq!(set.total_bp(), 210);
        assert_eq!(set.n_intervals(), 3);
    }

    #[test]
    fn overlap_bp_correct() {
        let set = IntervalSet::from_intervals([
            Interval::new("chr1", 0, 100),
            Interval::new("chr1", 200, 300),
        ]);
        assert_eq!(set.overlap_bp("chr1", 50, 150), 50);
        assert_eq!(set.overlap_bp("chr1", 90, 210), 20);
        assert_eq!(set.overlap_bp("chr1", 300, 400), 0);
        assert_eq!(set.overlap_bp("chr9", 0, 100), 0);
    }
}
