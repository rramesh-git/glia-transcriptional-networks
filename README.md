# Histone Modification Explorer

Interactive, cross-species explorer for histone modification ChIP-seq in
myelinating glia: Schwann cells and oligodendrocytes, rat and human, for the
marks H3K27me3, H3K27ac, and H3K4me3.

The showcase feature is conservation: called peaks are lifted between rat and
human with liftOver, and conserved binding regions (lifted intervals mostly
contained within a human peak) are reported per mark and cell type with a
binomial enrichment test against human peak genomic coverage.

## Views

- Gene view: signal for any gene across marks, cell types, species, conditions
- Peaks view: searchable called peaks with nearest-gene annotation, BED export
- Differential view: within-condition contrasts (injury, differentiation,
  maturation), volcano and ranked table
- Conservation view: reciprocally conserved binding regions, rat vs human
- QC panel: provenance, library metrics, composition caveats per track

## Architecture

    raghuramesh.com (GitHub Pages)          api.raghuramesh.com (Fly.io)
      static explorer front end  --fetch-->   Rust axum server
      brochure site                          track data in memory, SQLite
                                                     ^
                                                     | JSON/static assets
    local build:  Snakemake -> Rust track engine -> SQLite -> export
                  (python orchestration, rust compute)

The front end never breaks when the API is down; views that need live data
degrade gracefully. The API origin is a DNS entry, so moving from Fly.io to
any other host later is a config change.

## Data and provenance

This is an independent personal project with no affiliation with the NIH or any other institution; it is built entirely on publicly available datasets.

All data is public and was re-verified on 2026-12-25.

| Dataset | Organism | Source | Accessions | Marks |
| --- | --- | --- | --- | --- |
| Sciatic nerve, sham + injury | rat | GEO, Svaren lab (UW-Madison) | GSE63103, GSE64971, GSE84265, GSE84272 | H3K27ac, H3K27me3, H3K4me3 |
| Cortical OL lineage OPC/iOL/mOL | rat | GEO, Emery lab (Yu et al. 2013) | GSE42454 | H3K27ac, H3K4me3 |
| Primary iOL, DMSO control | rat | GEO, 2024 rejuvenation study | GSE232956 | H3K27me3 |
| Tibial nerve tissue, 4 donors | human | ENCODE tissue panel | resolved by API query | H3K27ac, H3K27me3, H3K4me3 |
| FACS-sorted OPC and MO nuclei | human | GEO, DLPFC | GSE239660 | H3K27ac |

Honest caveats, surfaced in the QC panel:

- Peripheral nerve tissue is roughly 70-80% Schwann nuclei, not sorted cells.
- The rat H3K27me3 OL track is a DMSO vehicle control of immature OLs.
- Statistical contrasts stay within organism and preparation; the
  Schwann-vs-OL comparison and all cross-species views are labeled descriptive.
- ChIP-Atlas uniformly reprocessed bigWigs and BED4 peaks are used where GEO
  provides peaks without continuous signal.

## Pipeline

1. Download: GEO supplementary files, ENCODE bigWig + IDR peaks, liftOver
   chains, Ensembl gene annotation, BioMart orthologs.
2. Standardize: unify rat tracks onto rn6, parse peak formats into one BED
   schema, normalize signal tracks.
3. Quantify (Rust): per-gene signal matrices, locus windows, peak annotation.
4. Analyze: contrasts (exact binomial count test, BH-FDR), liftOver
   containment conservation with binomial enrichment tests.
5. Store: SQLite, the single analysis database.
6. Serve: Rust axum API on Fly.io; static assets to GitHub Pages.

## Repository layout

    config/datasets.yaml    every scope parameter of the project
    workflow/Snakefile      pipeline DAG
    scripts/                python ingestion and analysis glue
    rust/                   one crate: track engine, CLI, and API server
    app/                    static front end
    deploy/                 Fly.io and GitHub Pages deployment
    data/                   downloaded inputs (gitignored)
    derived/                pipeline outputs, SQLite, exports (gitignored)

## Development

    python -m venv .venv && .venv/Scripts/pip install -r requirements.txt
    snakemake -s workflow/Snakefile --cores 8
    cd rust && cargo build --release

Deployment of the API uses flyctl; the front end is a plain git push.

## Status

- [x] Data availability verified against primary sources
- [x] Repository scaffold and configuration
- [x] Ingestion pipeline (GEO, ENCODE, chains, annotation; 24 peak tracks, 12 rat tracks lifted to rn6 at 99%)
- [x] Rust track engine (liftover, quantification, overlap; 10 unit tests; bigWig via bigtools pending)
- [x] Contrasts and conservation analysis (835k conserved pieces; injury response and differentiation contrasts)
- [x] SQLite database (1.4M peaks, 122k regions, quant matrix, conservation, contrasts)
- [x] API server (axum, artifact-backed; verified in Docker container)
- [x] Front end (gene, differential, conservation, peaks, QC; browser-verified)
- [x] Deploy (Fly.io, GitHub Pages) and flip the site badge

## License

MIT. See LICENSE.
