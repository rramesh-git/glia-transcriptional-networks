use std::collections::HashMap;
use std::sync::{Arc, OnceLock};

use axum::extract::{Query, State};
use axum::http::StatusCode;
use axum::Json;
use serde_json::{json, Value};

use crate::AppState;

// GTEx v8 tissue per browser cell type (human views only; the user's tissue
// choice for the oligodendrocyte lineage is spinal cord)
fn gtex_tissue(cell_type: &str) -> Option<&'static str> {
    match cell_type {
        "Schwann cells (tibial nerve)" => Some("Nerve_Tibial"),
        "mature oligodendrocytes (DLPFC)" | "OPCs (DLPFC)" => Some("Brain_Spinal_cord_cervical_c-1"),
        _ => None,
    }
}

fn cache() -> &'static std::sync::Mutex<HashMap<String, Arc<Value>>> {
    static C: OnceLock<std::sync::Mutex<HashMap<String, Arc<Value>>>> = OnceLock::new();
    C.get_or_init(|| std::sync::Mutex::new(HashMap::new()))
}

pub async fn browser_eqtl(
    State(_state): State<Arc<AppState>>,
    Query(p): Query<HashMap<String, String>>,
) -> Result<Json<Value>, (StatusCode, String)> {
    let chrom = p.get("chrom").cloned().unwrap_or_default();
    let start: i64 = p
        .get("start")
        .and_then(|v| v.parse().ok())
        .ok_or((StatusCode::BAD_REQUEST, "start is required".into()))?;
    let end: i64 = p
        .get("end")
        .and_then(|v| v.parse().ok())
        .ok_or((StatusCode::BAD_REQUEST, "end is required".into()))?;
    let cell_type = p.get("cell_type").cloned().unwrap_or_default();
    let tissue = gtex_tissue(&cell_type)
        .ok_or((StatusCode::BAD_REQUEST, format!("no GTEx tissue mapped for cell type: {}", cell_type)))?;

    let key = format!("{}|{}|{}|{}", chrom, start, end, tissue);
    if let Some(hit) = cache().lock().unwrap().get(&key) {
        return Ok(Json(hit.as_ref().clone()));
    }

    let url = format!(
        "https://gtexportal.org/api/v2/association/singleTissueEqtlByLocation?chromosome={}&start={}&end={}&tissueSiteDetailId={}",
        chrom, start, end, tissue
    );
    let client = reqwest::Client::builder()
        .timeout(std::time::Duration::from_secs(25))
        .build()
        .map_err(|e| (StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?;
    let resp: Value = client
        .get(&url)
        .header("Accept", "application/json")
        .send()
        .await
        .map_err(|e| (StatusCode::BAD_GATEWAY, format!("GTEx request failed: {}", e)))?
        .json()
        .await
        .map_err(|e| (StatusCode::BAD_GATEWAY, format!("GTEx response parse failed: {}", e)))?;

    let pairs: Vec<Value> = resp
        .get("singleTissueEqtl")
        .and_then(|v| v.as_array())
        .map(|arr| {
            arr.iter()
                .map(|p| {
                    json!({
                        "variant_id": p.get("variantId"),
                        "pos": p.get("pos"),
                        "snp_id": p.get("snpId"),
                        "gene": p.get("geneSymbol"),
                        "gencode_id": p.get("gencodeId"),
                        "p": p.get("pValue"),
                        "nes": p.get("nes"),
                    })
                })
                .collect()
        })
        .unwrap_or_default();

    let out = json!({
        "tissue": tissue,
        "region": {"chrom": chrom, "start": start, "end": end},
        "n_pairs": pairs.len(),
        "pairs": pairs,
        "source": "GTEx v8 (gtexportal.org API, queried live); effects are normalized effect sizes (nes) from the single-tissue cis-eQTL model",
    });
    let arc = Arc::new(out);
    cache().lock().unwrap().insert(key, arc.clone());
    Ok(Json(arc.as_ref().clone()))
}
