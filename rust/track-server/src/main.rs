//! track-server: the live query API. Phase 2 ships the health endpoint and
//! wiring; dataset endpoints land with the analysis artifacts in derived/.

use axum::{routing::get, Json, Router};
use serde_json::json;

async fn healthz() -> Json<serde_json::Value> {
    Json(json!({
        "status": "ok",
        "service": "track-server",
        "engine_version": trackengine::VERSION,
    }))
}

#[tokio::main]
async fn main() -> anyhow::Result<()> {
    let app = Router::new().route("/healthz", get(healthz));
    let port: u16 = std::env::var("PORT").ok().and_then(|p| p.parse().ok()).unwrap_or(8080);
    let listener = tokio::net::TcpListener::bind(("0.0.0.0", port)).await?;
    println!("track-server listening on 0.0.0.0:{}", port);
    axum::serve(listener, app).await?;
    Ok(())
}
