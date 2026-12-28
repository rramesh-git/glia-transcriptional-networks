//! track-server: the live query API for the Glia Transcriptional Networks.
//!
//! Serves the analysis artifacts under derived/ (and the ortholog table under
//! data/raw/ref/) with no database dependency: tracks, gene views, peak
//! slices, contrasts, conservation results, and QC metadata. Heavy files
//! (peak sets, conserved regions) load lazily per track on first request.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, OnceLock};

use axum::extract::{Query, State};
use axum::http::{header, StatusCode};
use axum::response::IntoResponse;
use axum::routing::get;
use axum::{Json, Router};
use serde_json::{json, Value};
use tower_http::cors::CorsLayer;

use trackengine::bed::{read_bed, BedRecord};

mod browser;
mod eqtl;
mod motifs;

type Cache<T> = Mutex<HashMap<String, Arc<T>>>;
type Shared<T> = Arc<Cache<T>>;

pub(crate) struct AppState {
    root: PathBuf,
    peaks: Shared<Vec<BedRecord>>,
    conserved: Shared<Vec<BedRecord>>,
}

impl AppState {
    pub(crate) fn peaks(&self, track_id: &str) -> Result<Arc<Vec<BedRecord>>, String> {
        cached(&self.peaks, track_id, || {
            let id = track_id.trim_end_matches("__peaks");
            for dir in ["derived/peaks_rn6", "derived/peaks"] {
                let p = self.root.join(dir).join(format!("{}.bed", track_id));
                if p.exists() {
                    return read_bed(&p).map_err(|e| e.to_string());
                }
            }
            let _ = id;
            Err(format!("unknown track: {}", track_id))
        })
    }

    fn conserved(&self, pair: &str, mark: &str) -> Result<Arc<Vec<BedRecord>>, String> {
        let key = format!("{}__{}", pair, mark);
        cached(&self.conserved, &key, || {
            let p = self.root
                .join("derived/conservation")
                .join(format!("conserved__{}__{}.bed", pair, mark));
            if p.exists() {
                read_bed(&p).map_err(|e| e.to_string())
            } else {
                Err(format!("no conserved set for {}/{}", pair, mark))
            }
        })
    }
}

fn cached<T>(cache: &Cache<T>, key: &str, load: impl FnOnce() -> Result<T, String>) -> Result<Arc<T>, String> {
    let mut guard = cache.lock().unwrap();
    if let Some(v) = guard.get(key) {
        return Ok(v.clone());
    }
    let v = Arc::new(load()?);
    guard.insert(key.to_string(), v.clone());
    Ok(v)
}

pub(crate) fn root() -> &'static Path {
    static ROOT: OnceLock<PathBuf> = OnceLock::new();
    ROOT.get_or_init(|| {
        std::env::var("EXPLORER_ROOT").map(PathBuf::from).unwrap_or_else(|_| PathBuf::from("."))
    })
}

// ---------------------------------------------------------------------------
// Lazy-loaded reference data
// ---------------------------------------------------------------------------

pub(crate) struct GeneRow {
    pub(crate) gene_id: String,
    pub(crate) name: String,
    pub(crate) chrom: String,
    pub(crate) start: u64,
    pub(crate) end: u64,
    pub(crate) strand: String,
}

struct RegionRow {
    region_id: String,
    gene_id: String,
    gene_name: String,
    rtype: String,
    chrom: String,
    start: u64,
    end: u64,
}

pub(crate) fn genes(organism: &str) -> Arc<Vec<GeneRow>> {
    static CACHE: OnceLock<Mutex<HashMap<String, Arc<Vec<GeneRow>>>>> = OnceLock::new();
    let cache = CACHE.get_or_init(Default::default);
    let mut guard = cache.lock().unwrap();
    if let Some(v) = guard.get(organism) {
        return v.clone();
    }
    let path = root().join("derived/regions").join(format!("{}_genes.tsv", organism));
    let mut rows = Vec::new();
    if let Ok(text) = std::fs::read_to_string(&path) {
        for line in text.lines().skip(1) {
            let p: Vec<&str> = line.split('\t').collect();
            if p.len() >= 6 {
                rows.push(GeneRow {
                    gene_id: p[0].into(),
                    name: p[1].into(),
                    chrom: p[2].into(),
                    start: p[3].parse().unwrap_or(0),
                    end: p[4].parse().unwrap_or(0),
                    strand: p[5].into(),
                });
            }
        }
    }
    let arc = Arc::new(rows);
    guard.insert(organism.into(), arc.clone());
    arc
}

fn regions(organism: &str) -> Arc<Vec<RegionRow>> {
    static CACHE: OnceLock<Mutex<HashMap<String, Arc<Vec<RegionRow>>>>> = OnceLock::new();
    let cache = CACHE.get_or_init(Default::default);
    let mut guard = cache.lock().unwrap();
    if let Some(v) = guard.get(organism) {
        return v.clone();
    }
    let path = root().join("derived/regions").join(format!("{}_gene_regions.tsv", organism));
    let mut rows = Vec::new();
    if let Ok(text) = std::fs::read_to_string(&path) {
        for line in text.lines().skip(1) {
            let p: Vec<&str> = line.split('\t').collect();
            if p.len() >= 4 {
                let parts: Vec<&str> = p[0].split('|').collect();
                if parts.len() == 3 {
                    rows.push(RegionRow {
                        region_id: p[0].into(),
                        gene_id: parts[0].into(),
                        gene_name: parts[1].into(),
                        rtype: parts[2].into(),
                        chrom: p[1].into(),
                        start: p[2].parse().unwrap_or(0),
                        end: p[3].parse().unwrap_or(0),
                    });
                }
            }
        }
    }
    let arc = Arc::new(rows);
    guard.insert(organism.into(), arc.clone());
    arc
}

type MatrixData = (Vec<String>, HashMap<String, Vec<f32>>);

/// Signal matrix: region_id -> per-track mean values, plus column names.
fn matrix(organism: &str) -> Arc<MatrixData> {
    static CACHE: OnceLock<Mutex<HashMap<String, Arc<MatrixData>>>> = OnceLock::new();
    let cache = CACHE.get_or_init(Default::default);
    let mut guard = cache.lock().unwrap();
    if let Some(v) = guard.get(organism) {
        return v.clone();
    }
    let path = root().join("derived/quant").join(format!("{}_signal_matrix.tsv", organism));
    let mut cols = Vec::new();
    let mut rows = HashMap::new();
    if let Ok(text) = std::fs::read_to_string(&path) {
        let mut lines = text.lines();
        if let Some(h) = lines.next() {
            cols = h.split('\t').skip(1).map(|s| s.to_string()).collect();
        }
        for line in lines {
            let p: Vec<&str> = line.split('\t').collect();
            if p.len() >= 2 {
                let vals: Vec<f32> = p[1..].iter().map(|v| v.parse().unwrap_or(0.0)).collect();
                rows.insert(p[0].to_string(), vals);
            }
        }
    }
    let arc = Arc::new((cols, rows));
    guard.insert(organism.into(), arc.clone());
    arc
}

struct ContrastRow {
    region_id: String,
    gene_name: String,
    rtype: String,
    lfc: f64,
    p: f64,
    q: f64,
    call: String,
    mean_ref: f64,
    mean_tgt: f64,
}

fn contrast(name: &str) -> Result<Arc<Vec<ContrastRow>>, String> {
    static CACHE: OnceLock<Cache<Vec<ContrastRow>>> = OnceLock::new();
    let cache = CACHE.get_or_init(Default::default);
    cached(cache, name, || {
        let path = root().join("derived/contrasts").join(format!("{}.tsv", name));
        let text = std::fs::read_to_string(&path).map_err(|_| format!("unknown contrast: {}", name))?;
        let mut rows = Vec::new();
        let mut ix: HashMap<&str, usize> = HashMap::new();
        for (i, line) in text.lines().enumerate() {
            let p: Vec<&str> = line.split('\t').collect();
            if i == 0 {
                for (j, c) in p.iter().enumerate() {
                    ix.insert(c.trim(), j);
                }
                continue;
            }
            let g = |k: &str| ix.get(k).and_then(|&j| p.get(j)).copied().unwrap_or("");
            let f = |k: &str| ix.get(k).and_then(|&j| p.get(j)).and_then(|v| v.parse().ok()).unwrap_or(0.0);
            if ix.is_empty() {
                continue;
            }
            rows.push(ContrastRow {
                region_id: g("region_id").into(),
                gene_name: g("gene_name").into(),
                rtype: g("type").into(),
                lfc: f("lfc"),
                p: f("p"),
                q: f("q"),
                call: g("call").into(),
                mean_ref: f("mean_ref"),
                mean_tgt: f("mean_tgt"),
            });
        }
        Ok(rows)
    })
}

/// rat gene symbol -> human ortholog symbol. Unique case-insensitive symbol
/// match between the two gene sets (the BioMart homolog attribute was
/// renamed upstream; a one-to-one table can replace this later).
fn orthologs() -> Arc<HashMap<String, String>> {
    static CACHE: OnceLock<Arc<HashMap<String, String>>> = OnceLock::new();
    CACHE.get_or_init(|| {
        let human = genes("human");
        let mut human_by_upper: HashMap<String, Vec<&str>> = HashMap::new();
        for h in human.iter() {
            if !h.name.is_empty() {
                human_by_upper.entry(h.name.to_uppercase()).or_default().push(h.name.as_str());
            }
        }
        let rat = genes("rat");
        let mut map = HashMap::new();
        for r in rat.iter() {
            if let Some(v) = human_by_upper.get(&r.name.to_uppercase()) {
                if v.len() == 1 {
                    map.insert(r.name.clone(), v[0].to_string());
                }
            }
        }
        Arc::new(map)
    })
    .clone()
}

pub(crate) fn manifest_tracks() -> Value {
    static CACHE: OnceLock<Value> = OnceLock::new();
    CACHE
        .get_or_init(|| {
            std::fs::read_to_string(root().join("derived/manifest_tracks.json"))
                .ok()
                .and_then(|t| serde_json::from_str(&t).ok())
                .unwrap_or_else(|| json!({"tracks": []}))
        })
        .clone()
}

fn conservation_stats() -> Value {
    static CACHE: OnceLock<Value> = OnceLock::new();
    CACHE
        .get_or_init(|| {
            std::fs::read_to_string(root().join("derived/conservation/stats.json"))
                .ok()
                .and_then(|t| serde_json::from_str(&t).ok())
                .unwrap_or_else(|| json!({"pairs": {}}))
        })
        .clone()
}

// ---------------------------------------------------------------------------
// Handlers
// ---------------------------------------------------------------------------

async fn healthz() -> Json<Value> {
    Json(json!({"status": "ok", "service": "track-server", "engine_version": trackengine::VERSION}))
}

async fn api_tracks() -> Json<Value> {
    Json(manifest_tracks())
}

async fn api_gene(
    State(state): State<Arc<AppState>>,
    Query(params): Query<HashMap<String, String>>,
) -> Result<Json<Value>, (StatusCode, String)> {
    let gene = params.get("gene").cloned().unwrap_or_default();
    let organism = params.get("organism").cloned().unwrap_or_else(|| "rat".into());
    if gene.is_empty() {
        return Err((StatusCode::BAD_REQUEST, "gene parameter required".into()));
    }
    let all = genes(&organism);
    let lower = gene.to_lowercase();
    let matched: Vec<&GeneRow> = all
        .iter()
        .filter(|g| g.name.to_lowercase() == lower)
        .collect();
    let matched: Vec<&GeneRow> = if matched.is_empty() {
        all.iter().filter(|g| g.name.to_lowercase().contains(&lower)).take(20).collect()
    } else {
        matched
    };
    if matched.is_empty() {
        return Ok(Json(json!({"matches": []})));
    }
    if matched.len() > 1 && matched.iter().all(|g| g.name.to_lowercase() != lower) {
        return Ok(Json(json!({"matches": matched.iter().map(|g| g.name.clone()).collect::<Vec<_>>()})));
    }
    let g = matched[0];

    // region signal values
    let m = matrix(&organism);
    let prefix = format!("{}|{}|", g.gene_id, g.name);
    let mut region_values = Vec::new();
    for r in regions(&organism).iter() {
        if r.region_id.starts_with(&prefix) {
            let vals = m.1.get(&r.region_id).cloned().unwrap_or_default();
            region_values.push(json!({
                "region_id": r.region_id, "type": r.rtype,
                "chrom": r.chrom, "start": r.start, "end": r.end,
                "means": vals,
            }));
        }
    }

    // peaks within the gene span +/- 5 kb
    let span_start = g.start.saturating_sub(5000);
    let span_end = g.end + 5000;
    let mut peaks = Vec::new();
    for t in manifest_tracks()["tracks"].as_array().cloned().unwrap_or_default() {
        let tid = t["id"].as_str().unwrap_or("").to_string();
        if t["kind"].as_str() != Some("peaks") {
            continue;
        }
        let is_rat = tid.starts_with("rat_");
        if (organism == "rat") != is_rat {
            continue;
        }
        let mark = t["mark"].as_str().unwrap_or("").to_string();
        let condition = t["condition"].as_str().unwrap_or("").to_string();
        if let Ok(set) = state.peaks(&tid) {
            let hits = slice_peaks(&set, &g.chrom, span_start, span_end, 50);
            if !hits.is_empty() {
                peaks.push(json!({
                    "track": tid, "mark": mark, "condition": condition,
                    "n_overlapping": count_peaks(&set, &g.chrom, span_start, span_end),
                    "examples": hits,
                }));
            }
        }
    }

    // contrast calls for this gene's regions
    let mut contrast_calls = Vec::new();
    for name in contrast_names() {
        if let Ok(rows) = contrast(&name) {
            for r in rows.iter() {
                if r.region_id.starts_with(&prefix) && r.call != "ns" {
                    contrast_calls.push(json!({
                        "contrast": name, "type": r.rtype, "lfc": r.lfc,
                        "q": r.q, "call": r.call,
                    }));
                }
            }
        }
    }

    // ortholog + conservation over the human ortholog's span
    let mut orth = Value::Null;
    let mut conserved_hits = 0;
    if organism == "rat" {
        let om = orthologs();
        if let Some(hname) = om.get(&g.name) {
            let human = genes("human");
            if let Some(hg) = human.iter().find(|h| &h.name == hname) {
                orth = json!({"human_symbol": hname, "chrom": hg.chrom, "start": hg.start, "end": hg.end});
                for pair_mark in conserved_keys() {
                    if pair_mark.1 == "H3K27ac" || pair_mark.1 == "H3K27me3" || pair_mark.1 == "H3K4me3" {
                        if let Ok(set) = state.conserved(&pair_mark.0, &pair_mark.1) {
                            conserved_hits += count_peaks(&set, &hg.chrom, hg.start.saturating_sub(2000), hg.end + 2000);
                        }
                    }
                }
            }
        }
    }

    Ok(Json(json!({
        "gene": {
            "organism": organism, "gene_id": g.gene_id, "name": g.name,
            "chrom": g.chrom, "start": g.start, "end": g.end, "strand": g.strand,
        },
        "signal_tracks": m.0,
        "regions": region_values,
        "peaks": peaks,
        "contrast_calls": contrast_calls,
        "ortholog": orth,
        "conserved_overlaps": conserved_hits,
    })))
}

async fn api_peaks(
    State(state): State<Arc<AppState>>,
    Query(params): Query<HashMap<String, String>>,
) -> Result<Json<Value>, (StatusCode, String)> {
    let track = params.get("track").cloned().unwrap_or_default();
    if track.is_empty() {
        return Err((StatusCode::BAD_REQUEST, "track parameter required".into()));
    }
    let set = state.peaks(&track).map_err(|e| (StatusCode::NOT_FOUND, e))?;
    let chrom = params.get("chrom").cloned().unwrap_or_default();
    let start: u64 = params.get("start").and_then(|v| v.parse().ok()).unwrap_or(0);
    let end: u64 = params.get("end").and_then(|v| v.parse().ok()).unwrap_or(u64::MAX);
    let limit: usize = params.get("limit").and_then(|v| v.parse().ok()).unwrap_or(500).min(5000);
    Ok(Json(json!({
        "track": track, "total": set.len(),
        "peaks": slice_peaks_json(&set, &chrom, start, end, limit),
    })))
}

async fn api_peaks_bed(
    Query(params): Query<HashMap<String, String>>,
) -> Result<axum::response::Response, (StatusCode, String)> {
    let track = params.get("track").cloned().unwrap_or_default();
    let path = ["derived/peaks_rn6", "derived/peaks"]
        .iter()
        .map(|d| root().join(d).join(format!("{}.bed", track)))
        .find(|p| p.exists());
    let path = path.ok_or((StatusCode::NOT_FOUND, format!("unknown track: {}", track)))?;
    let body = std::fs::read(&path).map_err(|e| (StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?;
    axum::response::Response::builder()
        .header(header::CONTENT_TYPE, "text/plain; charset=utf-8")
        .header(header::CONTENT_DISPOSITION, format!("attachment; filename=\"{}.bed\"", track))
        .body(axum::body::Body::from(body))
        .map_err(|e| (StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))
}

async fn api_contrast(
    Query(params): Query<HashMap<String, String>>,
) -> Result<Json<Value>, (StatusCode, String)> {
    let name = params.get("contrast").cloned().unwrap_or_default();
    let rows = contrast(&name).map_err(|e| (StatusCode::NOT_FOUND, e))?;
    let call_filter = params.get("call").cloned().unwrap_or_default();
    let search = params.get("search").cloned().unwrap_or_default().to_lowercase();
    let orth_only = params.get("orthologs_only").map(|v| v == "true" || v == "1").unwrap_or(false);
    let limit: usize = params.get("limit").and_then(|v| v.parse().ok()).unwrap_or(100).min(5000);
    let offset: usize = params.get("offset").and_then(|v| v.parse().ok()).unwrap_or(0);
    let om = orthologs();

    let mut counts = HashMap::new();
    for r in rows.iter() {
        *counts.entry(r.call.clone()).or_insert(0usize) += 1;
    }

    let filtered: Vec<&ContrastRow> = rows
        .iter()
        .filter(|r| call_filter.is_empty() || r.call == call_filter)
        .filter(|r| search.is_empty() || r.gene_name.to_lowercase().contains(&search))
        .filter(|r| !orth_only || om.contains_key(&r.gene_name))
        .collect();

    // volcano points: called rows only (bounded), plus extreme-q ns rows
    let mut points: Vec<Value> = Vec::new();
    for r in rows.iter() {
        if r.call != "ns" || r.q < 0.2 {
            let neglogq = if r.q > 1e-300 { (-r.q.log10()) as f32 } else { 300.0f32 };
            points.push(json!([r.lfc, neglogq, r.call]));
        }
        if points.len() >= 30000 {
            break;
        }
    }

    let page: Vec<Value> = filtered
        .iter()
        .skip(offset)
        .take(limit)
        .map(|r| {
            json!({
                "region_id": r.region_id, "gene": r.gene_name, "type": r.rtype,
                "lfc": r.lfc, "p": r.p, "q": r.q, "call": r.call,
                "mean_ref": r.mean_ref, "mean_tgt": r.mean_tgt,
                "has_ortholog": om.contains_key(&r.gene_name),
            })
        })
        .collect();

    Ok(Json(json!({
        "contrast": name, "total": rows.len(), "counts": counts,
        "filtered": filtered.len(), "rows": page, "volcano_points": points,
    })))
}

async fn api_contrast_names() -> Json<Value> {
    Json(json!({"contrasts": contrast_names()}))
}

async fn api_conservation() -> Json<Value> {
    Json(conservation_stats())
}

async fn api_conserved_regions(
    State(state): State<Arc<AppState>>,
    Query(params): Query<HashMap<String, String>>,
) -> Result<Json<Value>, (StatusCode, String)> {
    let pair = params.get("pair").cloned().unwrap_or_default();
    let mark = params.get("mark").cloned().unwrap_or_default();
    let set = state.conserved(&pair, &mark).map_err(|e| (StatusCode::NOT_FOUND, e))?;
    let chrom = params.get("chrom").cloned().unwrap_or_default();
    let start: u64 = params.get("start").and_then(|v| v.parse().ok()).unwrap_or(0);
    let end: u64 = params.get("end").and_then(|v| v.parse().ok()).unwrap_or(u64::MAX);
    let limit: usize = params.get("limit").and_then(|v| v.parse().ok()).unwrap_or(500).min(5000);
    Ok(Json(json!({
        "pair": pair, "mark": mark, "total": set.len(),
        "regions": slice_peaks_json(&set, &chrom, start, end, limit),
    })))
}

async fn api_conserved_bed(
    Query(params): Query<HashMap<String, String>>,
) -> Result<axum::response::Response, (StatusCode, String)> {
    let pair = params.get("pair").cloned().unwrap_or_default();
    let mark = params.get("mark").cloned().unwrap_or_default();
    let path = root().join("derived/conservation").join(format!("conserved__{}__{}.bed", pair, mark));
    let body = std::fs::read(&path)
        .map_err(|_| (StatusCode::NOT_FOUND, format!("no conserved set for {}/{}", pair, mark)))?;
    axum::response::Response::builder()
        .header(header::CONTENT_TYPE, "text/plain; charset=utf-8")
        .header(header::CONTENT_DISPOSITION, format!("attachment; filename=\"conserved_{}_{}.bed\"", pair, mark))
        .body(axum::body::Body::from(body))
        .map_err(|e| (StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))
}

async fn api_qc() -> Json<Value> {
    let tracks: Vec<Value> = manifest_tracks()["tracks"]
        .as_array()
        .cloned()
        .unwrap_or_default()
        .iter()
        .map(|t| {
            json!({
                "id": t["id"], "dataset": t["dataset"], "mark": t["mark"],
                "condition": t["condition"], "kind": t["kind"],
                "n_records": t["n_records"], "series": t["series"],
                "source_build": t["source_build"],
            })
        })
        .collect();
    Json(json!({
        "tracks": tracks,
        "conservation": conservation_stats(),
        "notes": [
            "Peripheral nerve tissue is ~70-80% Schwann nuclei, not sorted cells (rat sciatic nerve, human tibial nerve).",
            "Rat H3K27me3 oligodendrocyte track is a DMSO vehicle control of primary immature OLs (GSE232956).",
            "Statistical contrasts stay within organism and preparation; cross-species views are descriptive.",
            "Injury and maturation contrasts use pooled-replicate exact binomial tests with BH-FDR; the original studies used HOMER and DESeq2 respectively.",
            "Conservation: rat rn6 peaks lifted to hg38 (minMatch 0.1); a lifted interval is conserved when >= 50% of it lies within one merged human peak; binomial enrichment vs human peak coverage.",
            "Rat-specific expanded gene families (olfactory/vomeronasal receptors) lack one-to-one human orthologs; use the 'conserved genes only' filter to rank by conserved genes.",
            "Orthology for the conserved-genes filter and gene view is a unique case-insensitive symbol match between the rat and human gene sets; a BioMart one-to-one table can refine it later.",
            "Signal tracks come from author-normalized bedGraph/wig files with different scales; compare within a track, not across tracks.",
        ],
    }))
}

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

fn contrast_names() -> Vec<String> {
    let mut names = Vec::new();
    if let Ok(rd) = std::fs::read_dir(root().join("derived/contrasts")) {
        for e in rd.flatten() {
            if e.path().extension().map(|x| x == "tsv").unwrap_or(false) {
                if let Some(stem) = e.path().file_stem().and_then(|s| s.to_str()) {
                    names.push(stem.to_string());
                }
            }
        }
    }
    names.sort();
    names
}

fn conserved_keys() -> Vec<(String, String)> {
    let stats = conservation_stats();
    let mut keys = Vec::new();
    if let Some(pairs) = stats["pairs"].as_object() {
        for (pair, marks) in pairs {
            if let Some(marks) = marks.as_object() {
                for mark in marks.keys() {
                    keys.push((pair.clone(), mark.clone()));
                }
            }
        }
    }
    keys
}

fn count_peaks(set: &[BedRecord], chrom: &str, start: u64, end: u64) -> usize {
    let mut n = 0;
    let mut i = set.partition_point(|r| r.chrom.as_str() < chrom);
    while i < set.len() && set[i].chrom == chrom && set[i].start < end {
        if set[i].end > start {
            n += 1;
        }
        i += 1;
    }
    n
}

fn slice_peaks(set: &[BedRecord], chrom: &str, start: u64, end: u64, limit: usize) -> Vec<Value> {
    let mut out = Vec::new();
    let mut i = set.partition_point(|r| r.chrom.as_str() < chrom);
    while i < set.len() && set[i].chrom == chrom && set[i].start < end && out.len() < limit {
        if set[i].end > start {
            let r = &set[i];
            out.push(json!({
                "chrom": r.chrom, "start": r.start, "end": r.end,
                "name": r.name, "score": r.score,
            }));
        }
        i += 1;
    }
    out
}

fn slice_peaks_json(set: &[BedRecord], chrom: &str, start: u64, end: u64, limit: usize) -> Vec<Value> {
    if chrom.is_empty() {
        return Vec::new();
    }
    slice_peaks(set, chrom, start, end, limit)
}

#[tokio::main]
async fn main() -> anyhow::Result<()> {
    let state = Arc::new(AppState {
        root: root().to_path_buf(),
        peaks: Arc::new(Mutex::new(HashMap::new())),
        conserved: Arc::new(Mutex::new(HashMap::new())),
    });
    let app = Router::new()
        .route("/healthz", get(healthz))
        .route("/api/tracks", get(api_tracks))
        .route("/api/gene", get(api_gene))
        .route("/api/browser/motifs", get(motifs::browser_motifs))
        .route("/api/browser/eqtl", get(eqtl::browser_eqtl))
        .route("/api/peaks", get(api_peaks))
        .route("/api/peaks/bed", get(api_peaks_bed))
        .route("/api/contrast", get(api_contrast))
        .route("/api/contrast/names", get(api_contrast_names))
        .route("/api/conservation", get(api_conservation))
        .route("/api/conservation/regions", get(api_conserved_regions))
        .route("/api/conservation/bed", get(api_conserved_bed))
        .route("/api/qc", get(api_qc))
        .route("/api/browser/catalog", get(browser::browser_catalog))
        .route("/api/browser/gene", get(browser::browser_gene))
        .route("/api/browser/signal", get(browser::browser_signal))
        .layer(CorsLayer::permissive())
        .with_state(state);
    let port: u16 = std::env::var("PORT").ok().and_then(|p| p.parse().ok()).unwrap_or(8080);
    let listener = tokio::net::TcpListener::bind(("0.0.0.0", port)).await?;
    println!("track-server listening on 0.0.0.0:{} (root: {})", port, root().display());
    axum::serve(listener, app).await?;
    Ok(())
}
