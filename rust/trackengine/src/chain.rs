//! UCSC .over.chain.gz parser and interval liftover.
//!
//! Chain format (all target coordinates are on the + strand; the query may be
//! on either strand, in which case its block coordinates live in the query
//! strand's own space and are converted here to genomic space):
//!
//! chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id
//!   size dt dq
//!   ...
//!
//! Mapping policy: for each input interval, every chain on that chromosome is
//! walked block by block; the chain mapping the most bases wins (an
//! approximation of liftOver's chain-net resolution, documented in the
//! README), and the interval is emitted only if at least `min_match` of its
//! bases were mapped. Mapped sub-intervals adjacent in query space are merged
//! into one piece.

use std::collections::HashMap;
use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::{bail, Context, Result};
use flate2::read::GzDecoder;

use crate::intervals::Interval;

#[derive(Debug, Clone)]
pub struct ChainBlock {
    pub size: u64,
    pub dt: u64,
    pub dq: u64,
}

#[derive(Debug, Clone)]
pub struct Chain {
    pub t_name: String,
    pub t_size: u64,
    pub t_start: u64,
    pub t_end: u64,
    pub q_name: String,
    pub q_size: u64,
    pub q_strand_plus: bool,
    pub q_start: u64,
    pub q_end: u64,
    pub blocks: Vec<ChainBlock>,
}

pub fn read_chains_gz(path: &Path) -> Result<Vec<Chain>> {
    let f = std::fs::File::open(path).with_context(|| format!("open {}", path.display()))?;
    let gz = GzDecoder::new(f);
    let br = BufReader::new(gz);
    let mut chains: Vec<Chain> = Vec::new();
    let mut cur: Option<Chain> = None;
    for line in br.lines() {
        let line = line?;
        let t = line.trim().to_string();
        if t.is_empty() {
            continue;
        }
        if let Some(rest) = t.strip_prefix("chain ") {
            if let Some(c) = cur.take() {
                chains.push(c);
            }
            let f: Vec<&str> = rest.split_whitespace().collect();
            if f.len() < 12 {
                bail!("bad chain header: {}", t);
            }
            cur = Some(Chain {
                t_name: f[1].to_string(),
                t_size: f[2].parse().context("tSize")?,
                t_start: f[4].parse().context("tStart")?,
                t_end: f[5].parse().context("tEnd")?,
                q_name: f[6].to_string(),
                q_size: f[7].parse().context("qSize")?,
                q_strand_plus: f[8] == "+",
                q_start: f[9].parse().context("qStart")?,
                q_end: f[10].parse().context("qEnd")?,
                blocks: Vec::new(),
            });
        } else if cur.is_some() {
            let f: Vec<&str> = t.split_whitespace().collect();
            if f.len() == 3 {
                if let (Ok(size), Ok(dt), Ok(dq)) = (f[0].parse(), f[1].parse(), f[2].parse()) {
                    cur.as_mut().unwrap().blocks.push(ChainBlock { size, dt, dq });
                }
            }
        }
    }
    if let Some(c) = cur.take() {
        chains.push(c);
    }
    Ok(chains)
}

pub struct LiftOutput {
    pub pieces: Vec<Interval>,
    pub mapped_bp: u64,
}

pub struct Liftover {
    by_t_name: HashMap<String, Vec<Chain>>,
    n_chains: usize,
}

impl Liftover {
    pub fn new(chains: Vec<Chain>) -> Self {
        let n_chains = chains.len();
        let mut by_t_name: HashMap<String, Vec<Chain>> = HashMap::new();
        for c in chains {
            by_t_name.entry(c.t_name.clone()).or_default().push(c);
        }
        Self { by_t_name, n_chains }
    }

    pub fn n_chains(&self) -> usize {
        self.n_chains
    }

    /// Lift one interval into query space; None when no chain maps `min_match`
    /// of its bases.
    pub fn lift(&self, iv: &Interval, min_match: f64) -> Option<LiftOutput> {
        let chains = self.by_t_name.get(iv.chrom.as_str())?;
        let mut best: Option<(u64, Vec<Interval>)> = None;
        for c in chains {
            if let Some((pieces, mapped)) = map_through_chain(c, iv) {
                let better = best.as_ref().map(|(m, _)| mapped > *m).unwrap_or(true);
                if better {
                    best = Some((mapped, pieces));
                }
            }
        }
        let (mapped, pieces) = best?;
        if pieces.is_empty() {
            return None;
        }
        if (mapped as f64) >= min_match * (iv.len() as f64) {
            Some(LiftOutput { pieces, mapped_bp: mapped })
        } else {
            None
        }
    }
}

fn map_through_chain(c: &Chain, iv: &Interval) -> Option<(Vec<Interval>, u64)> {
    let lo = iv.start.max(c.t_start);
    let hi = iv.end.min(c.t_end);
    if hi <= lo {
        return None;
    }
    let mut pieces: Vec<(u64, u64)> = Vec::new(); // query genomic [start, end)
    let mut mapped = 0u64;
    let mut t_pos = c.t_start;
    let mut q_pos = c.q_start; // query-strand space
    for b in &c.blocks {
        let b_lo = t_pos;
        let b_hi = t_pos + b.size;
        let s = lo.max(b_lo);
        let e = hi.min(b_hi);
        if e > s {
            let qs = q_pos + (s - b_lo);
            let qe = q_pos + (e - b_lo);
            let (gs, ge) = if c.q_strand_plus {
                (qs, qe)
            } else {
                (c.q_size - qe, c.q_size - qs)
            };
            mapped += e - s;
            if c.q_strand_plus {
                match pieces.last_mut() {
                    Some(last) if gs <= last.1 => last.1 = last.1.max(ge),
                    _ => pieces.push((gs, ge)),
                }
            } else {
                // minus strand: pieces arrive in descending genomic order;
                // merge only exact genomic adjacency (dq == 0), never across
                // the unmapped gap that a nonzero dq implies
                match pieces.last_mut() {
                    Some(last) if ge >= last.0 && gs <= last.0 => last.0 = last.0.min(gs),
                    _ => pieces.push((gs, ge)),
                }
            }
        }
        t_pos = t_pos.saturating_add(b.size + b.dt);
        q_pos = q_pos.saturating_add(b.size + b.dq);
    }
    if mapped == 0 {
        return None;
    }
    Some((
        pieces.into_iter().map(|(s, e)| Interval::new(c.q_name.clone(), s, e)).collect(),
        mapped,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn two_block_chain() -> Chain {
        Chain {
            t_name: "chr1".into(),
            t_size: 1000,
            t_start: 0,
            t_end: 110,
            q_name: "chr2".into(),
            q_size: 1000,
            q_strand_plus: true,
            q_start: 0,
            q_end: 120,
            blocks: vec![ChainBlock { size: 50, dt: 10, dq: 20 }],
        }
    }

    #[test]
    fn plus_strand_two_blocks() {
        // blocks: t[0,50)->q[0,50); then t[60,110)->q[70,120)
        let mut c = two_block_chain();
        c.blocks.push(ChainBlock { size: 50, dt: 0, dq: 0 });
        c.t_end = 110;
        let lifter = Liftover::new(vec![c]);
        let out = lifter.lift(&Interval::new("chr1", 20, 80), 0.8).unwrap();
        // mapped: t[20,50) + t[60,80) = 30+20 = 50 of 60 = 0.833
        assert_eq!(out.mapped_bp, 50);
        assert_eq!(out.pieces.len(), 2);
        assert_eq!(out.pieces[0], Interval::new("chr2", 20, 50));
        assert_eq!(out.pieces[1], Interval::new("chr2", 70, 90));
        assert!(lifter.lift(&Interval::new("chr1", 20, 80), 0.9).is_none());
    }

    #[test]
    fn minus_strand_conversion() {
        let mut c = two_block_chain();
        c.q_strand_plus = false;
        c.blocks.push(ChainBlock { size: 30, dt: 5, dq: 20 });
        c.t_end = 90; // block1 t[0,50), gap, block2 t[60,90)
        let lifter = Liftover::new(vec![c]);
        let out = lifter.lift(&Interval::new("chr1", 20, 80), 0.4).unwrap();
        // mapped: t[20,50)=30bp + t[60,80)=20bp = 50 of 60
        // block1 q strand [20,50) -> genomic [950,980)
        // block2 q strand [70,90) -> genomic [910,930); gap [930,950) stays unmapped
        assert_eq!(out.pieces.len(), 2);
        assert_eq!(out.pieces[0], Interval::new("chr2", 950, 980));
        assert_eq!(out.pieces[1], Interval::new("chr2", 910, 930));
        assert_eq!(out.mapped_bp, 50);
    }

    #[test]
    fn chain_file_roundtrip() {
        let text = "chain 100 chr1 1000 + 0 110 chr2 1000 + 0 120 1\n50 10 20\n50 0 0\n";
        let path = {
            let mut p = std::env::temp_dir();
            p.push(format!("trackengine_chain_{}.over.chain.gz", std::process::id()));
            let f = std::fs::File::create(&p).unwrap();
            let mut w = flate2::write::GzEncoder::new(f, flate2::Compression::default());
            use std::io::Write;
            w.write_all(text.as_bytes()).unwrap();
            w.finish().unwrap();
            p
        };
        let chains = read_chains_gz(&path).unwrap();
        assert_eq!(chains.len(), 1);
        assert_eq!(chains[0].blocks.len(), 2);
        assert_eq!(chains[0].q_name, "chr2");
        let _ = std::fs::remove_file(&path);
    }
}
