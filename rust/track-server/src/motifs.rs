use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::{Arc, OnceLock};

use axum::extract::{Query, State};
use axum::http::StatusCode;
use axum::Json;
use serde_json::{json, Value};

use crate::root;

// ---------- motif database (JASPAR log-odds PWMs + null stats) ----------

pub struct Motif {
    pub id: String,
    pub name: String,
    pub width: usize,
    pub grid: Vec<(f32, f32)>, // [len_bin][gc_bin] (null_mean, null_sd)
    pub lod: Vec<f32>,         // [pos * 4 + base], base = A,C,G,T
}

pub const LEN_BINS: [f32; 5] = [300.0, 600.0, 1200.0, 2400.0, 4800.0];
pub const GC_BINS: [f32; 4] = [0.35, 0.45, 0.55, 0.65];

pub struct MotifDb {
    pub motifs: Vec<Motif>,
}

fn read_u32(b: &[u8], off: &mut usize) -> u32 {
    let v = u32::from_le_bytes([b[*off], b[*off + 1], b[*off + 2], b[*off + 3]]);
    *off += 4;
    v
}

fn read_f32(b: &[u8], off: &mut usize) -> f32 {
    let v = f32::from_le_bytes([b[*off], b[*off + 1], b[*off + 2], b[*off + 3]]);
    *off += 4;
    v
}

pub fn motif_db() -> &'static MotifDb {
    static DB: OnceLock<MotifDb> = OnceLock::new();
    DB.get_or_init(|| {
        let path: PathBuf = root().join("derived/motifs/motifs.bin");
        let empty = MotifDb { motifs: vec![] };
        let Ok(b) = std::fs::read(&path) else {
            return empty;
        };
        let mut off = 4usize; // magic
        let n = read_u32(&b, &mut off) as usize;
        let mut motifs = Vec::with_capacity(n);
        for _ in 0..n {
            let idl = read_u32(&b, &mut off) as usize;
            let id = String::from_utf8_lossy(&b[off..off + idl]).to_string();
            off += idl;
            let nl = read_u32(&b, &mut off) as usize;
            let name = String::from_utf8_lossy(&b[off..off + nl]).to_string();
            off += nl;
            let width = read_u32(&b, &mut off) as usize;
            let ncells = LEN_BINS.len() * GC_BINS.len();
            let mut grid = Vec::with_capacity(ncells);
            for _ in 0..ncells {
                let mean = read_f32(&b, &mut off);
                let sd = read_f32(&b, &mut off);
                grid.push((mean, sd));
            }
            let nfloats = width * 4;
            let mut lod = vec![0f32; nfloats];
            for i in 0..nfloats {
                lod[i] = read_f32(&b, &mut off);
            }
            motifs.push(Motif { id, name, width, grid, lod });
        }
        MotifDb { motifs }
    })
}

// ---------- region sequence store (2-bit packed, exact-coordinate lookup) ----------

pub struct SeqStore {
    pub chroms: Vec<String>,
    pub regions: Vec<(u32, u64, u64)>, // (chrom_idx, start, end), sorted
    pub offsets: Vec<u64>,             // blob start per region
    pub blobs: Vec<u8>,
}

impl SeqStore {
    fn load(organism: &str) -> Option<SeqStore> {
        let path: PathBuf = root().join(format!("derived/seq/{}_regions.seqbin", organism));
        let b = std::fs::read(&path).ok()?;
        let mut off = 4usize; // magic
        let nch = read_u32(&b, &mut off) as usize;
        let mut chroms = Vec::with_capacity(nch);
        for _ in 0..nch {
            let l = read_u32(&b, &mut off) as usize;
            chroms.push(String::from_utf8_lossy(&b[off..off + l]).to_string());
            off += l;
        }
        let n = read_u32(&b, &mut off) as usize;
        let mut regions = Vec::with_capacity(n);
        for _ in 0..n {
            let ci = read_u32(&b, &mut off);
            let s = u64::from_le_bytes(b[off..off + 8].try_into().unwrap());
            off += 8;
            let e = u64::from_le_bytes(b[off..off + 8].try_into().unwrap());
            off += 8;
            regions.push((ci, s, e));
        }
        let blob_base = off as u64;
        let n = regions.len();
        let mut offsets = vec![0u64; n];
        let mut cur = blob_base;
        for i in 0..n {
            let len = (regions[i].2 - regions[i].1) as usize;
            offsets[i] = cur;
            cur += ((len + 3) / 4 + (len + 7) / 8) as u64;
        }
        let blobs = b;
        Some(SeqStore { chroms, regions, offsets, blobs })
    }

    pub fn get(&self, chrom: &str, start: u64, end: u64) -> Option<String> {
        let ci = self.chroms.iter().position(|c| c == chrom)? as u32;
        // exact-coordinate fast path
        let mut lo = 0usize;
        let mut hi = self.regions.len();
        while lo < hi {
            let mid = (lo + hi) / 2;
            let (mci, ms, me) = self.regions[mid];
            if (mci, ms, me) >= (ci, start, end) {
                hi = mid;
            } else {
                lo = mid + 1;
            }
        }
        if lo < self.regions.len() && self.regions[lo] == (ci, start, end) {
            return self.decode(lo, 0, (end - start) as usize);
        }
        // Containment fallback: the browser builds enhancer LOCI per gene
        // view (the queried gene's search window, and that gene's
        // promoter-overlapping peaks dropped before stitching), so a clicked
        // locus is often a strict sub-span of a stored region. The packer
        // stitches a peak superset with the same 1 kb gap (every view's peaks
        // plus promoter overlaps), so every clickable span is contained in
        // SOME stored region: decode the containing region and slice.
        if self.regions.is_empty() {
            return None;
        }
        let mut p = 0usize; // first region with (chrom, start) >= (ci, start)
        let mut hi = self.regions.len();
        while p < hi {
            let mid = (p + hi) / 2;
            let (mci, ms, _) = self.regions[mid];
            if (mci, ms) >= (ci, start) {
                hi = mid;
            } else {
                p = mid + 1;
            }
        }
        let mut i = p.min(self.regions.len() - 1);
        let mut steps = 0u32;
        loop {
            let (rci, rs, re) = self.regions[i];
            if rci == ci && rs <= start && re >= end {
                return self.decode(i, (start - rs) as usize, (end - start) as usize);
            }
            if i == 0 || steps >= 256 || rci < ci {
                return None;
            }
            i -= 1;
            steps += 1;
        }
    }

    fn decode(&self, idx: usize, skip: usize, take: usize) -> Option<String> {
        let (_, rs, re) = self.regions[idx];
        let len = (re - rs) as usize;
        if skip + take > len {
            return None;
        }
        let off = self.offsets[idx] as usize;
        let nb = (len + 3) / 4;
        let nm = (len + 7) / 8;
        let packed = &self.blobs[off..off + nb];
        let mask = &self.blobs[off + nb..off + nb + nm];
        let mut out = String::with_capacity(take);
        for i in skip..skip + take {
            if mask[i / 8] & (1 << (i % 8)) != 0 {
                out.push('N');
            } else {
                let code = (packed[i / 4] >> ((i % 4) * 2)) & 0b11;
                out.push(match code {
                    0 => 'A',
                    1 => 'C',
                    2 => 'G',
                    _ => 'T',
                });
            }
        }
        Some(out)
    }
}

pub fn seq_store(organism: &str) -> Option<&'static SeqStore> {
    static RAT: OnceLock<Option<SeqStore>> = OnceLock::new();
    static HUMAN: OnceLock<Option<SeqStore>> = OnceLock::new();
    match organism {
        "rat" => RAT.get_or_init(|| SeqStore::load("rat")).as_ref(),
        "human" => HUMAN.get_or_init(|| SeqStore::load("human")).as_ref(),
        _ => None,
    }
}

// ---------- scanning ----------

pub struct Hit {
    pub motif_idx: usize,
    pub score: f32,
    pub z: f32,
    pub pos: usize,    // 0-based offset within the region
    pub strand: char,  // '+' or '-'
}

fn base_code(c: u8) -> Option<u8> {
    match c {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&c| match c {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' => b'A',
            _ => b'N',
        })
        .collect()
}

pub fn scan_region(seq: &[u8], top_n: usize) -> Vec<Hit> {
    let db = motif_db();
    // region statistics for the length- and GC-matched null
    let n_bases = seq.iter().filter(|c| base_code(**c).is_some()).count();
    let gc_count = seq
        .iter()
        .filter(|c| matches!(c, b'G' | b'g' | b'C' | b'c'))
        .count();
    let gc = if n_bases > 0 { gc_count as f32 / n_bases as f32 } else { 0.5 };
    let len_bin = LEN_BINS
        .iter()
        .enumerate()
        .min_by(|a, b| {
            let da = (seq.len() as f32 + 1.0).ln() - a.1.ln();
            let dbv = (seq.len() as f32 + 1.0).ln() - b.1.ln();
            da.abs().partial_cmp(&dbv.abs()).unwrap_or(std::cmp::Ordering::Equal)
        })
        .map(|(i, _)| i)
        .unwrap_or(1);
    let gc_bin = GC_BINS
        .iter()
        .enumerate()
        .min_by(|a, b| (gc - a.1).abs().partial_cmp(&(gc - b.1).abs()).unwrap_or(std::cmp::Ordering::Equal))
        .map(|(i, _)| i)
        .unwrap_or(1);
    let cell = len_bin * GC_BINS.len() + gc_bin;

    let mut hits: Vec<Hit> = Vec::with_capacity(db.motifs.len());
    let rc = revcomp(seq);
    for (mi, m) in db.motifs.iter().enumerate() {
        if m.width > seq.len() {
            continue;
        }
        let nwin = seq.len() - m.width + 1;
        let mut best = f32::NEG_INFINITY;
        let mut best_pos = 0usize;
        let mut best_strand = '+';
        for s in 0..nwin {
            let mut sc = 0f32;
            for j in 0..m.width {
                if let Some(bc) = base_code(seq[s + j]) {
                    sc += m.lod[j * 4 + bc as usize];
                }
            }
            if sc > best {
                best = sc;
                best_pos = s;
            }
        }
        for s in 0..nwin {
            let mut sc = 0f32;
            for j in 0..m.width {
                if let Some(bc) = base_code(rc[s + j]) {
                    sc += m.lod[j * 4 + bc as usize];
                }
            }
            if sc > best {
                best = sc;
                best_strand = '-';
                // map rc window start back to the original strand
                best_pos = seq.len() - s - m.width;
            }
        }
        let (null_mean, null_sd) = m.grid[cell];
        let z = (best - null_mean) / null_sd;
        hits.push(Hit { motif_idx: mi, score: best, z, pos: best_pos, strand: best_strand });
    }
    hits.sort_by(|a, b| b.z.partial_cmp(&a.z).unwrap_or(std::cmp::Ordering::Equal));
    hits.truncate(top_n);
    hits
}

// ---------- endpoint ----------

pub async fn browser_motifs(
    State(_state): State<Arc<crate::AppState>>,
    Query(p): Query<HashMap<String, String>>,
) -> Result<Json<Value>, (StatusCode, String)> {
    let organism = p.get("organism").cloned().unwrap_or_default();
    let chrom = p.get("chrom").cloned().unwrap_or_default();
    let start: u64 = p
        .get("start")
        .and_then(|v| v.parse().ok())
        .ok_or((StatusCode::BAD_REQUEST, "start is required".into()))?;
    let end: u64 = p
        .get("end")
        .and_then(|v| v.parse().ok())
        .ok_or((StatusCode::BAD_REQUEST, "end is required".into()))?;
    let store = seq_store(&organism)
        .ok_or((StatusCode::NOT_FOUND, format!("no sequence store for {}", organism)))?;
    let seq = store
        .get(&chrom, start, end)
        .ok_or((StatusCode::NOT_FOUND, "region not in sequence store".into()))?;
    let hits = scan_region(seq.as_bytes(), 12);
    let db = motif_db();
    let out: Vec<Value> = hits
        .iter()
        .map(|h| {
            let m = &db.motifs[h.motif_idx];
            // recover PWM frequencies from log-odds: p = bg * 2^lod
            let freqs: Vec<Vec<f32>> = (0..m.width)
                .map(|pos| {
                    (0..4)
                        .map(|b| {
                            let p = 0.25 * (2f32).powf(m.lod[pos * 4 + b]);
                            (p * 1000.0).round() / 1000.0
                        })
                        .collect()
                })
                .collect();
            json!({
                "tf": m.name, "jaspar_id": m.id,
                "score": (h.score * 100.0).round() / 100.0,
                "z": (h.z * 100.0).round() / 100.0,
                "pos": h.pos, "strand": h.strand.to_string(),
                "freqs": freqs,
            })
        })
        .collect();
    Ok(Json(json!({
        "region": {"organism": organism, "chrom": chrom, "start": start, "end": end},
        "length": seq.len(),
        "sequence": seq,
        "hits": out,
        "method": "log-odds scan of JASPAR 2024 CORE vertebrate non-redundant PWMs (879 profiles) over the region on both strands; hits ranked by z = (best window score - null mean) / null sd, where the null is the best-window score in random sequences matched to the region's length and GC fraction (80 Monte Carlo samples per length-GC cell); approximate ranking, not a calibrated p-value",
    })))
}
