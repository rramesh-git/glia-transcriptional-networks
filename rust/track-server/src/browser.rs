// Genome-browser endpoints: gene windows with +/-10kb, binary signal tracks,
// and promoter / active-enhancer labels called from the peak sets.
use std::collections::HashMap;
use std::fs::File;
use std::path::Path;
use std::sync::{Arc, Mutex, OnceLock};

use axum::extract::{Query, State};
use axum::http::StatusCode;
use axum::Json;
use memmap2::Mmap;
use serde_json::{json, Value};

use crate::{genes, root, AppState};

// ---------------------------------------------------------------------------
// sigbin run-length signal tracks (written by scripts/build_browser_tracks.py)
// format: magic u32 'SIGB' | version u32 | n_chroms u32
//         per chrom: name_len u8 | name | n_runs u32   (offsets imply run blobs)
//         per chrom, same order: (start u32, end u32, value f32) * n_runs
// ---------------------------------------------------------------------------

struct Sigbin {
    map: Mmap,
    chroms: HashMap<String, (usize, usize)>, // (run-blob offset, n_runs)
}

fn u32le(d: &[u8], off: usize) -> u32 {
    u32::from_le_bytes([d[off], d[off + 1], d[off + 2], d[off + 3]])
}

fn f32le(d: &[u8], off: usize) -> f32 {
    f32::from_le_bytes([d[off], d[off + 1], d[off + 2], d[off + 3]])
}

fn load_sigbin(path: &Path) -> Result<Sigbin, String> {
    let f = File::open(path).map_err(|e| format!("open {}: {}", path.display(), e))?;
    let map = unsafe { Mmap::map(&f) }.map_err(|e| format!("mmap: {}", e))?;
    let d = &map[..];
    if d.len() < 12 {
        return Err("truncated sigbin".into());
    }
    if u32le(d, 0) != 0x5349_4742 {
        return Err("bad sigbin magic".into());
    }
    let n_chroms = u32le(d, 8) as usize;
    let mut off = 12;
    // the chrom table is contiguous; run blobs follow it in the same order
    let mut table: Vec<(String, usize)> = Vec::with_capacity(n_chroms);
    for _ in 0..n_chroms {
        if off + 1 > d.len() {
            return Err("truncated chrom table".into());
        }
        let nlen = d[off] as usize;
        off += 1;
        if off + nlen + 4 > d.len() {
            return Err("truncated chrom table".into());
        }
        let name = String::from_utf8_lossy(&d[off..off + nlen]).into_owned();
        off += nlen;
        let n_runs = u32le(d, off) as usize;
        off += 4;
        table.push((name, n_runs));
    }
    let mut chroms = HashMap::new();
    for (name, n_runs) in table {
        chroms.insert(name, (off, n_runs));
        off += n_runs * 12;
    }
    Ok(Sigbin { map, chroms })
}

fn sigbin(track_id: &str) -> Result<Arc<Sigbin>, String> {
    static CACHE: OnceLock<Mutex<HashMap<String, Arc<Sigbin>>>> = OnceLock::new();
    let cache = CACHE.get_or_init(Default::default);
    let mut guard = cache.lock().unwrap();
    if let Some(v) = guard.get(track_id) {
        return Ok(v.clone());
    }
    let path = root().join("derived").join("signal").join(format!("{}.sigbin", track_id));
    let v = Arc::new(load_sigbin(&path)?);
    guard.insert(track_id.to_string(), v.clone());
    Ok(v)
}

fn query_bins(sb: &Sigbin, chrom: &str, start: u64, end: u64, bins: usize) -> Option<Vec<f32>> {
    let (off, n_runs) = *sb.chroms.get(chrom)?;
    if n_runs == 0 || end <= start {
        return Some(vec![0.0; bins]);
    }
    let d = &sb.map[..];
    let span = (end - start) as f64;
    let scale = bins as f64 / span;
    let mut out = vec![0f32; bins];
    // first run whose end is past `start` (runs sorted by start, non-overlapping)
    let (mut lo, mut hi) = (0usize, n_runs);
    while lo < hi {
        let mid = (lo + hi) / 2;
        if (u32le(d, off + mid * 12 + 4) as u64) <= start {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    let mut i = lo;
    while i < n_runs {
        let rstart = u32le(d, off + i * 12) as u64;
        if rstart >= end {
            break;
        }
        let rend = u32le(d, off + i * 12 + 4) as u64;
        let val = f32le(d, off + i * 12 + 8);
        let b0 = (((rstart.max(start) - start) as f64 * scale) as usize).min(bins - 1);
        let b1 = (((rend.min(end) - start) as f64 * scale).ceil() as usize).min(bins).max(b0 + 1);
        for b in b0..b1 {
            if val > out[b] {
                out[b] = val;
            }
        }
        i += 1;
    }
    Some(out)
}

// ---------------------------------------------------------------------------
// lazy reference data
// ---------------------------------------------------------------------------

fn browser_manifest() -> Value {
    static CACHE: OnceLock<Value> = OnceLock::new();
    CACHE
        .get_or_init(|| {
            std::fs::read_to_string(root().join("derived").join("browser_tracks.json"))
                .ok()
                .and_then(|t| serde_json::from_str(&t).ok())
                .unwrap_or_else(|| json!({}))
        })
        .clone()
}

struct GeneModel {
    name: String,
    chrom: String,
    strand: String,
    exons: Vec<(u64, u64)>,
}

fn exons(organism: &str) -> Arc<HashMap<String, Arc<GeneModel>>> {
    static CACHE: OnceLock<Mutex<HashMap<String, Arc<HashMap<String, Arc<GeneModel>>>>>> = OnceLock::new();
    let cache = CACHE.get_or_init(Default::default);
    let mut guard = cache.lock().unwrap();
    if let Some(v) = guard.get(organism) {
        return v.clone();
    }
    let path = root().join("derived").join("exons").join(format!("{}_exons.tsv", organism));
    let mut map: HashMap<String, Arc<GeneModel>> = HashMap::new();
    let mut by_id: HashMap<String, (String, String, String, Vec<(u64, u64)>)> = HashMap::new();
    if let Ok(text) = std::fs::read_to_string(&path) {
        for line in text.lines().skip(1) {
            let p: Vec<&str> = line.split('\t').collect();
            if p.len() < 6 {
                continue;
            }
            let (gid, name, chrom, strand) = (p[0], p[1], p[2], p[3]);
            let (Ok(s), Ok(e)) = (p[4].parse::<u64>(), p[5].parse::<u64>()) else {
                continue;
            };
            let entry = by_id.entry(gid.to_string()).or_insert_with(|| {
                (name.to_string(), chrom.to_string(), strand.to_string(), Vec::new())
            });
            entry.3.push((s, e));
        }
    }
    for (gid, (name, chrom, strand, ex)) in by_id {
        let model = Arc::new(GeneModel { name, chrom, strand, exons: ex });
        map.insert(gid, model.clone());
        map.insert(model.name.to_lowercase(), model);
    }
    let arc = Arc::new(map);
    guard.insert(organism.to_string(), arc.clone());
    arc
}

fn track_meta(track_id: &str) -> Option<Value> {
    let manifest = browser_manifest();
    manifest
        .get("signal_tracks")?
        .as_array()?
        .iter()
        .find(|t| t.get("id").and_then(|v| v.as_str()) == Some(track_id))
        .cloned()
}

// ---------------------------------------------------------------------------
// handlers
// ---------------------------------------------------------------------------

pub async fn browser_catalog() -> Json<Value> {
    Json(browser_manifest())
}

pub async fn browser_gene(
    State(state): State<Arc<AppState>>,
    Query(p): Query<HashMap<String, String>>,
) -> Result<Json<Value>, (StatusCode, String)> {
    let organism = p.get("organism").cloned().unwrap_or_default();
    let gene = p.get("gene").cloned().unwrap_or_default();
    if gene.is_empty() {
        return Err((StatusCode::BAD_REQUEST, "gene is required".into()));
    }
    let rows = genes(&organism);
    let lower = gene.to_lowercase();
    let g = rows
        .iter()
        .find(|r| r.name.eq_ignore_ascii_case(&gene))
        .or_else(|| {
            let matches: Vec<_> = rows.iter().filter(|r| r.name.to_lowercase().starts_with(&lower)).collect();
            if matches.len() == 1 {
                Some(matches[0])
            } else {
                None
            }
        })
        .ok_or_else(|| (StatusCode::NOT_FOUND, format!("gene not found: {}", gene)))?;

    let window_start = g.start.saturating_sub(10_000);
    let window_end = g.end + 10_000;
    let exon_map = exons(&organism);
    let exon_list: Vec<(u64, u64)> = exon_map
        .get(&g.gene_id)
        .map(|m| m.exons.clone())
        .unwrap_or_default();

    // promoter: TSS +/- 2kb with H3K4me3 peak support
    let tss = if g.strand == "-" { g.end } else { g.start };
    let prom_lo = tss.saturating_sub(2_000);
    let prom_hi = tss + 2_000;

    let mut promoters: Vec<Value> = Vec::new();
    let mut enhancers: Vec<Value> = Vec::new();
    let mut enhancer_count = 0usize;

    let tracks = crate::manifest_tracks()
        .get("tracks")
        .and_then(|v| v.as_array())
        .cloned()
        .unwrap_or_default();
    for t in tracks.iter() {
        let organism_ok = t.get("dataset").and_then(|v| v.as_str()).map(|d| {
            (organism == "rat" && d.starts_with("rat_")) || (organism == "human" && d.starts_with("human_"))
        }).unwrap_or(false);
        let is_peaks = t.get("kind").and_then(|v| v.as_str()) == Some("peaks");
        if !organism_ok || !is_peaks {
            continue;
        }
        let mark = t.get("mark").and_then(|v| v.as_str()).unwrap_or("");
        let tid = t.get("id").and_then(|v| v.as_str()).unwrap_or("");
        let condition = t.get("condition").and_then(|v| v.as_str()).unwrap_or("");
        let Ok(set) = state.peaks(tid) else {
            continue;
        };
        if mark == "H3K4me3" {
            if set.iter().any(|r| r.chrom == g.chrom && r.start < prom_hi && r.end > prom_lo) {
                promoters.push(json!({
                    "chrom": g.chrom, "start": prom_lo, "end": prom_hi,
                    "label": "promoter (H3K4me3)", "track": tid, "condition": condition,
                }));
            }
        } else if mark == "H3K27ac" {
            for r in set.iter() {
                if r.chrom != g.chrom || r.start >= window_end || r.end <= window_start {
                    continue;
                }
                let in_promoter = r.start < prom_hi && r.end > prom_lo;
                if in_promoter {
                    continue;
                }
                enhancer_count += 1;
                if enhancers.len() < 60 {
                    enhancers.push(json!({
                        "chrom": g.chrom, "start": r.start, "end": r.end,
                        "label": format!("active enhancer (H3K27ac) #{}", enhancer_count),
                        "track": tid, "condition": condition,
                    }));
                }
            }
        }
    }

    let signal_tracks: Vec<Value> = browser_manifest()
        .get("signal_tracks")
        .and_then(|v| v.as_array())
        .cloned()
        .unwrap_or_default()
        .into_iter()
        .filter(|t| t.get("organism").and_then(|v| v.as_str()) == Some(organism.as_str()))
        .collect();

    Ok(Json(json!({
        "gene": {
            "gene_id": g.gene_id, "name": g.name, "chrom": g.chrom,
            "start": g.start, "end": g.end, "strand": g.strand,
        },
        "window": {"start": window_start, "end": window_end},
        "exons": exon_list,
        "promoters": promoters,
        "enhancers": enhancers,
        "enhancers_total": enhancer_count,
        "tracks": signal_tracks,
    })))
}

pub async fn browser_signal(
    Query(p): Query<HashMap<String, String>>,
) -> Result<Json<Value>, (StatusCode, String)> {
    let track = p.get("track").cloned().unwrap_or_default();
    if track.is_empty() {
        return Err((StatusCode::BAD_REQUEST, "track is required".into()));
    }
    let chrom = p.get("chrom").cloned().unwrap_or_default();
    let start: u64 = p.get("start").and_then(|v| v.parse().ok()).unwrap_or(0);
    let end: u64 = p.get("end").and_then(|v| v.parse().ok()).unwrap_or(start);
    let bins: usize = p.get("bins").and_then(|v| v.parse().ok()).unwrap_or(800).clamp(16, 4000);
    if end <= start || chrom.is_empty() {
        return Err((StatusCode::BAD_REQUEST, "chrom, start, end are required".into()));
    }
    let sb = sigbin(&track).map_err(|e| (StatusCode::NOT_FOUND, e))?;
    let values = query_bins(&sb, &chrom, start, end, bins)
        .ok_or_else(|| (StatusCode::NOT_FOUND, format!("chromosome {} not in track {}", chrom, track)))?;
    let rounded: Vec<f32> = values.iter().map(|v| (*v * 1000.0).round() / 1000.0).collect();
    let meta = track_meta(&track).unwrap_or(json!({"id": track}));
    Ok(Json(json!({
        "track": track, "chrom": chrom, "start": start, "end": end,
        "bins": bins, "values": rounded, "max": rounded.iter().cloned().fold(0.0f32, f32::max),
        "meta": meta,
    })))
}
