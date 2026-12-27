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

// Cell-type taxonomy (user-narrowed 2026-12-26; human MO added 2026-12-27):
// Schwann cells (sciatic nerve), mature oligodendrocytes (rat mOL + human
// MO-gained), and the human Schwann counterpart (tibial nerve).
const CELL_TYPES: [(&str, &[&str]); 2] = [
    (
        "rat",
        &[
            "Schwann cells (sciatic nerve, sham)",
            "Schwann cells (sciatic nerve, injury)",
            "mature oligodendrocytes (cortex, cultured)",
        ],
    ),
    (
        "human",
        &[
            "Schwann cells (tibial nerve)",
            "mature oligodendrocytes (DLPFC)",
            "OPCs (DLPFC)",
        ],
    ),
];

fn track_cell_type(dataset: &str, condition: &str) -> Option<&'static str> {
    match dataset {
        "rat_sc" => match condition {
            "sham" | "sham_secondary" => Some("Schwann cells (sciatic nerve, sham)"),
            "injury" => Some("Schwann cells (sciatic nerve, injury)"),
            _ => None,
        },
        "rat_ol" => {
            if condition == "mOL" {
                Some("mature oligodendrocytes (cortex, cultured)")
            } else {
                None // OPC/iOL excluded from the current narrowing
            }
        }
        "human_tn" => Some("Schwann cells (tibial nerve)"),
        "human_ol" => {
            if condition == "MO_gained" {
                Some("mature oligodendrocytes (DLPFC)")
            } else if condition == "OPC_gained" {
                Some("OPCs (DLPFC)")
            } else {
                None // consensus (OPC+MO) stays out of the cell-type views
            }
        }
        _ => None,
    }
}

// MACS2 significance floors per dataset family. human_tn: narrowPeak score is
// -log10(q)*10, so 13 = q <= 0.05 (true MACS2 significance). rat_sc: the
// Svaren-lab beds carry magnitude scores; 100 is a light junk floor.
// rat_ol (Yu 2013) and human_ol (contrast-derived, already q-filtered) keep
// all regions: no floor.
fn score_floor(dataset: &str, condition: &str) -> Option<f64> {
    match dataset {
        "human_tn" => Some(13.0),
        // the P15 secondary track is entirely scoreless (all peaks score 0);
        // a floor would drop every region, so it passes unfiltered
        "rat_sc" if condition == "sham_secondary" => None,
        "rat_sc" => Some(100.0),
        _ => None,
    }
}

// Whether the dataset's peak BEDs carry usable MACS2-style scores for ranking
// (Yu 2013 rat_ol regions are scoreless and rank by region length instead).
fn has_peak_scores(dataset: &str) -> bool {
    dataset != "rat_ol"
}

pub async fn browser_catalog() -> Json<Value> {
    // CELL_TYPES (in code) is authoritative; the manifest may carry a stale map
    let mut manifest = browser_manifest();
    let mut map = serde_json::Map::new();
    for (organism, list) in CELL_TYPES {
        map.insert(organism.to_string(), json!(list));
    }
    manifest["cell_types"] = Value::Object(map);
    Json(manifest)
}

pub async fn browser_gene(
    State(state): State<Arc<AppState>>,
    Query(p): Query<HashMap<String, String>>,
) -> Result<Json<Value>, (StatusCode, String)> {
    let organism = p.get("organism").cloned().unwrap_or_default();
    let gene = p.get("gene").cloned().unwrap_or_default();
    let cell_type = p.get("cell_type").cloned().unwrap_or_default();
    if gene.is_empty() {
        return Err((StatusCode::BAD_REQUEST, "gene is required".into()));
    }
    // default to the first cell type for the organism when unspecified
    let cell_type = if cell_type.is_empty() {
        CELL_TYPES
            .iter()
            .find(|(o, _)| *o == organism)
            .map(|(_, list)| list[0].to_string())
            .unwrap_or_default()
    } else {
        cell_type
    };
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

    // promoter: TSS +/- 2kb with H3K4me3 peak support in the selected cell type
    let tss = if g.strand == "-" { g.end } else { g.start };
    let prom_lo = tss.saturating_sub(2_000);
    let prom_hi = tss + 2_000;

    // enhancer search window: cis range around the gene (250kb, disclosed)
    let search_lo = g.start.saturating_sub(250_000);
    let search_hi = g.end + 250_000;

    let mut promoters: Vec<Value> = Vec::new();
    // (start, end, rank, track, contributing conditions, has_score)
    let mut enhancer_pool: Vec<(u64, u64, f64, String, Vec<String>, bool)> = Vec::new();
    let mut aggregated_conditions: Vec<String> = Vec::new();
    let mut has_k4me3_track = false;

    let tracks = crate::manifest_tracks()
        .get("tracks")
        .and_then(|v| v.as_array())
        .cloned()
        .unwrap_or_default();
    for t in tracks.iter() {
        let dataset = t.get("dataset").and_then(|v| v.as_str()).unwrap_or("");
        let condition = t.get("condition").and_then(|v| v.as_str()).unwrap_or("");
        let is_peaks = t.get("kind").and_then(|v| v.as_str()) == Some("peaks");
        if !is_peaks {
            continue;
        }
        // organism gate: cell-type strings are shared across organisms; never
        // let human tracks contribute to rat queries or vice versa
        let organism_ok = (organism == "rat" && dataset.starts_with("rat_"))
            || (organism == "human" && dataset.starts_with("human_"));
        if !organism_ok {
            continue;
        }
        if track_cell_type(dataset, condition) != Some(cell_type.as_str()) {
            continue;
        }
        let mark = t.get("mark").and_then(|v| v.as_str()).unwrap_or("");
        let tid = t.get("id").and_then(|v| v.as_str()).unwrap_or("");
        let floor = score_floor(dataset, condition);
        let scored = has_peak_scores(dataset);
        let Ok(set) = state.peaks(tid) else {
            continue;
        };
        if mark == "H3K4me3" {
            has_k4me3_track = true;
            if set.iter().any(|r| r.chrom == g.chrom && r.start < prom_hi && r.end > prom_lo) {
                promoters.push(json!({
                    "chrom": g.chrom, "start": prom_lo, "end": prom_hi,
                    "label": "promoter (H3K4me3)", "track": tid, "condition": condition,
                }));
            }
        } else if mark == "H3K27ac" {
            if !aggregated_conditions.iter().any(|c| c == condition) {
                aggregated_conditions.push(condition.to_string());
            }
            for r in set.iter() {
                if r.chrom != g.chrom || r.start >= search_hi || r.end <= search_lo {
                    continue;
                }
                let in_promoter = r.start < prom_hi && r.end > prom_lo;
                if in_promoter {
                    continue;
                }
                let score = r.score;
                if let Some(min) = floor {
                    if score < min {
                        continue; // below MACS2 significance (or junk floor)
                    }
                }
                // rank: MACS2 score where available, else region length
                let (rank, has_score) = if scored {
                    (score, true)
                } else {
                    (((r.end - r.start) as f64), false)
                };
                enhancer_pool.push((r.start, r.end, rank, tid.to_string(), vec![condition.to_string()], has_score));
            }
        }
    }

    // dedupe overlapping peaks across conditions/tracks (same locus called in
    // sham + injury is one enhancer): merge by span, keep the max rank and
    // accumulate every contributing condition (aggregation provenance)
    enhancer_pool.sort_by_key(|e| (e.0, e.1));
    let mut merged: Vec<(u64, u64, f64, String, Vec<String>, bool)> = Vec::new();
    for e in enhancer_pool {
        if let Some(last) = merged.last_mut() {
            if e.0 < last.1 {
                if e.1 > last.1 {
                    last.1 = e.1;
                }
                if e.2 > last.2 {
                    last.2 = e.2;
                    last.3 = e.3;
                }
                for c in &e.4 {
                    if !last.4.contains(c) {
                        last.4.push(c.clone());
                    }
                }
                continue;
            }
        }
        merged.push(e);
    }

    // enhancer LOCI: stitch peaks within 1kb into single loci. H3K27ac marks
    // the nucleosomes FLANKING an enhancer core, so one enhancer typically
    // reads as a doublet of peaks; per-peak labeling splits single enhancers
    // and mis-ranks loci against the top-5 cutoff.
    let mut loci: Vec<(u64, u64, f64, String, Vec<String>, bool)> = Vec::new();
    for e in merged {
        if let Some(last) = loci.last_mut() {
            if e.0 <= last.1 + 1_000 {
                if e.1 > last.1 {
                    last.1 = e.1;
                }
                if e.2 > last.2 {
                    last.2 = e.2;
                    last.3 = e.3;
                }
                for c in &e.4 {
                    if !last.4.contains(c) {
                        last.4.push(c.clone());
                    }
                }
                continue;
            }
        }
        loci.push(e);
    }

    // selection: ALL intragenic enhancer loci (overlapping the gene body)
    // plus the top five INTERGENIC loci by rank score
    let (mut intragenic, mut intergenic): (Vec<_>, Vec<_>) = loci
        .into_iter()
        .partition(|e| e.0 < g.end && e.1 > g.start);
    intergenic.sort_by(|a, b| b.2.partial_cmp(&a.2).unwrap_or(std::cmp::Ordering::Equal));
    intergenic.truncate(5);
    let intragenic_total = intragenic.len();
    let intergenic_total = intergenic.len();
    let mut selected = intragenic;
    selected.extend(intergenic);

    // view window: gene +/- 10kb union the selected enhancer extents (+2kb pad)
    let mut window_start = g.start.saturating_sub(10_000);
    let mut window_end = g.end + 10_000;
    for e in &selected {
        window_start = window_start.min(e.0.saturating_sub(2_000));
        window_end = window_end.max(e.1 + 2_000);
    }

    let exon_map = exons(&organism);
    let exon_list: Vec<(u64, u64)> = exon_map
        .get(&g.gene_id)
        .map(|m| m.exons.clone())
        .unwrap_or_default();

    selected.sort_by_key(|e| e.0); // genomic order for labeling
    let mut intra_n = 0usize;
    let mut extra_n = 0usize;
    let enhancers: Vec<Value> = selected
        .iter()
        .map(|e| {
            let intragenic = e.0 < g.end && e.1 > g.start;
            let (label, tag) = if intragenic {
                intra_n += 1;
                (format!("intragenic enhancer (H3K27ac) #{}", intra_n), format!("I{}", intra_n))
            } else {
                extra_n += 1;
                (format!("intergenic enhancer (H3K27ac) #{}", extra_n), format!("E{}", extra_n))
            };
            json!({
                "chrom": g.chrom, "start": e.0, "end": e.1,
                "label": label, "tag": tag,
                "intragenic": intragenic,
                "score": e.2, "track": e.3, "conditions": e.4,
                "rank_basis": if e.5 { "MACS2 peak score" } else { "peak length (scoreless Yu 2013 regions)" },
            })
        })
        .collect();

    let signal_tracks: Vec<Value> = browser_manifest()
        .get("signal_tracks")
        .and_then(|v| v.as_array())
        .cloned()
        .unwrap_or_default()
        .into_iter()
        .filter(|t| {
            let org = t.get("organism").and_then(|v| v.as_str()).unwrap_or("");
            let ct = t.get("cell_type").and_then(|v| v.as_str()).unwrap_or("");
            let cond = t.get("condition").and_then(|v| v.as_str()).unwrap_or("");
            // the manifest predates the sham/injury split: map the old
            // combined Schwann label onto the split cell-type names
            let mapped = if org == "rat" && ct == "Schwann cells (sciatic nerve)" {
                match cond {
                    "sham" | "sham_secondary" => "Schwann cells (sciatic nerve, sham)",
                    "injury" => "Schwann cells (sciatic nerve, injury)",
                    _ => ct,
                }
            } else {
                ct
            };
            org == organism.as_str() && mapped == cell_type.as_str()
        })
        .collect();

    let aggregated = aggregated_conditions.len() > 1
        || aggregated_conditions.iter().any(|c| c == "MO_gained" || c == "consensus" || c == "OPC_gained");

    // limitation disclosures (data-availability gaps, not bugs)
    let mut limitations: Vec<String> = Vec::new();
    if !has_k4me3_track {
        limitations.push(
            "promoter not shown: no H3K4me3 data exists for this cell type (H3K27ac-only study), \
             and promoter labeling requires H3K4me3 support at the TSS"
                .to_string(),
        );
    }
    if signal_tracks.is_empty() {
        limitations.push("no continuous signal tracks for this cell type; enhancer labels come from peak calls alone".to_string());
    }

    Ok(Json(json!({
        "gene": {
            "gene_id": g.gene_id, "name": g.name, "chrom": g.chrom,
            "start": g.start, "end": g.end, "strand": g.strand,
        },
        "cell_type": cell_type,
        "window": {"start": window_start, "end": window_end},
        "exons": exon_list,
        "promoters": promoters,
        "enhancers": enhancers,
        "intragenic_total": intragenic_total,
        "intergenic_selected": intergenic_total,
        "aggregation": {
            "aggregated": aggregated,
            "conditions": aggregated_conditions,
            "note": if aggregated {
                "enhancer calls aggregate the H3K27ac peak sets listed above; merged regions carry every contributing condition"
            } else {
                "single H3K27ac peak set; no aggregation"
            },
        },
        "limitations": limitations,
        "tracks": signal_tracks,
        "method": "enhancers = H3K27ac peak loci of the selected cell type within 250kb (cis) of the gene: MACS2-significant peaks, promoter-overlapping regions excluded, overlapping calls merged across conditions, then peaks within 1kb stitched into single enhancer LOCI (H3K27ac marks the nucleosomes flanking an enhancer core, so one enhancer typically appears as a peak doublet); ALL intragenic loci are shown plus the top 5 intergenic LOCI by peak score (region length for scoreless Yu 2013 data); fewer than 5 intergenic means no further qualifying locus exists in the data; the view spans the gene +/-10kb union the selected loci",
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
