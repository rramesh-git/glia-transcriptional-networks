# Glia Transcriptional Networks

Cross-species genome browser and transcription-factor-network explorer for
myelinating glia, Schwann cells and oligodendrocytes, in rat and human. Pick an
organism, a cell type, and a gene: the browser draws histone-mark signal
tracks, the gene model, and the enhancer landscape, and clicking any promoter
or enhancer opens a predicted TF binding network built from three independent
evidence streams.

Live: <https://raghuramesh.com/explorer> · API: <https://api.raghuramesh.com>

## The browser view

- Cell types: Schwann cells (sciatic nerve, sham), Schwann cells (sciatic
  nerve, injury), mature oligodendrocytes (rat, cortex, cultured), Schwann
  cells (tibial nerve), mature oligodendrocytes (DLPFC), and OPCs (DLPFC).
- Enhancers are H3K27ac peak LOCI: MACS2-significant peaks, merged across
  conditions, then stitched when peaks sit within 1 kb (H3K27ac marks the
  nucleosomes flanking an enhancer core, so one enhancer typically reads as a
  peak doublet). All intragenic loci are shown plus the top five intergenic
  loci by peak score, within a 250 kb cis search, and the view scales to the
  selection.
- Promoters are TSS ± 2 kb with H3K4me3 support in the same cell type.
- A compare mode renders two cell types side by side over the union window:
  primary set in zinc, comparison in teal with prime-suffixed region tags.
- Every pooled track carries an aggregation disclosure, and every
  data-availability gap (for example: no human sorted-OL H3K4me3 exists) is
  stated in the view rather than hidden.
- Gene direction is UCSC-style chevrons along the introns; region labels sit
  at one level at their genomic positions; legend chips zoom to their region.

## The TF binding network (click any promoter or enhancer)

1. Motif scan: all 879 JASPAR 2024 CORE vertebrate PWMs on both strands,
   ranked by a z-score against Monte-Carlo nulls matched to the queried
   region's length and GC content.
2. Neural network: a 90-task CNN (3x Conv1d, ~169k parameters) trained on
   ENCODE TF ChIP-seq IDR peaks (hg38; validation AUC 0.6-0.87), exported to
   ONNX and executed entirely in the visitor's browser via onnxruntime-web,
   scanned in tiled 500 bp windows.
3. eQTLs: the server queries GTEx v8 live (tibial nerve for the Schwann view,
  spinal cord for the OL views, cached) and lists variants overlapping the
  clicked element with their target genes.

Disclosures ship with the panel: the CNN predicts sequence-level binding
propensity, not cell-type-specific occupancy; rat regions are scored by the
human-trained model as a motif-level approximation; dashed network edges rest
on a single evidence stream.

## Other views

- Gene view: per-gene signal across marks, cell types, species, conditions
- Peaks view: searchable called peaks, nearest-gene annotation, BED export
- Differential view: within-condition contrasts (injury, differentiation,
  maturation) with volcano plot and ranked table
- Conservation view: reciprocally conserved binding regions, rat vs human
- QC panel: provenance, library metrics, composition caveats per track

## Architecture

    raghuramesh.com (GitHub Pages)          api.raghuramesh.com (Fly.io)
      static explorer front end  --fetch-->   Rust axum server
      onnxruntime-web (CNN inference)         mmap'd sigbin/seqbin tracks
                                                     ^  GTEx API (cached)
    local build:  Snakemake + scripts (python) -> rust track engine
                  -> SQLite + sigbin exports -> Fly / Pages

Signal tracks are stored as compact run-length binaries (25 bp grid,
noise-floor filtered); region DNA for motif and CNN analysis is packed as
2-bit sequences in a ~200 MB indexed store, so a 512 MB machine serves the
whole thing from memory-mapped files.

## Data and provenance

Independent personal project with no affiliation with the NIH or any other
institution; built entirely on public datasets.

| Dataset | Organism | Source | Accessions | Marks |
| --- | --- | --- | --- | --- |
| Sciatic nerve, sham + injury + P15 | rat | GEO, Svaren lab (UW-Madison) | GSE63103, GSE64971, GSE84265, GSE84272 | H3K27ac, H3K27me3, H3K4me3 |
| Cortical OL lineage OPC/iOL/mOL | rat | GEO, Emery lab (Yu et al. 2013) | GSE42454 | H3K27ac, H3K4me3 (peaks only) |
| Tibial nerve tissue, 4 donors | human | ENCODE tissue panel | resolved by per-file API query | H3K27ac, H3K27me3, H3K4me3 |
| FACS-sorted OPC and MO nuclei, DLPFC | human | GEO | GSE239660/663 | H3K27ac |
| TF ChIP-seq for CNN training | human | ENCODE | 90 experiments, IDR peaks | sequence labels |

Honest caveats, surfaced in the app where they apply:

- Tibial and sciatic nerve samples are tissue, roughly 70-80% Schwann nuclei,
  not sorted cells; pooled donors are labeled as aggregated.
- The P15 secondary rat bed is scoreless; it is exempt from the score floor
  and cannot rank, disclosed in its aggregation note.
- No human sorted-OPC/OL H3K4me3 or H3K27me3 ChIP-seq exists in any public
  archive, so those views label enhancers but no promoter. No rat mOL
  continuous signal exists (Yu 2013 deposited peaks only); the rat mOL view
  is peaks-only by necessity, stated in its limitation note.
- GTEx spinal cord eQTLs are correlative; the CNN and motif scans are
  sequence-level predictions, not occupancy measurements.
- Statistical contrasts stay within organism and preparation; cross-species
  views are labeled descriptive.

## Pipeline

1. Download: GEO supplementary files, ENCODE bigWigs + IDR peaks, liftOver
   chains, Ensembl FASTAs and gene annotation, BioMart orthologs, JASPAR 2024.
2. Standardize: unify rat tracks onto rn6, parse peak formats into one BED
   schema, pool multi-donor human bigWigs into mean-per-donor tracks.
3. Compress: sigbin run-length signal (25 bp grid, per-mark noise floors),
   2-bit region sequence store for every clickable element.
4. Analyze: contrasts (exact binomial count test, BH-FDR), liftOver
   containment conservation with binomial enrichment, MO/OPC gained-enhancer
   sets from the maturation contrast.
5. Learn: 90-task CNN on ENCODE peaks, exported to ONNX with embedded
   weights; Monte-Carlo null grids per motif over region length x GC.
6. Serve: Rust axum API on Fly.io (512 MB, stateless image); static assets
   and the ONNX model on GitHub Pages.

## Repository layout

    config/datasets.yaml    every scope parameter of the project
    workflow/Snakefile      pipeline DAG
    scripts/                ingestion, conversion, training, analysis
    rust/                   track engine, CLI, and API server
    app/                    static front end + tf_cnn.onnx model
    deploy/                 Fly.io build
    data/                   downloaded inputs (gitignored)
    derived/                pipeline outputs, sigbin/seqbin (gitignored)

## Development

    python -m venv .venv && .venv/Scripts/pip install -r requirements.txt
    snakemake -s workflow/Snakefile --cores 8
    cd rust && cargo build --release

API deployment uses `flyctl deploy --local-only`; the front end is a git push
with an asset version bump. Image size is a hard constraint (8 GiB unpack
limit on the Fly machine): keep `derived/signal/_work*` out of the image.

## Status

- [x] Data availability verified against primary sources
- [x] Ingestion pipeline (GEO, ENCODE, chains, annotation; liftover at 99%)
- [x] Rust track engine (liftover, quantification, overlap, sigbin serving)
- [x] Contrasts, conservation, and the SQLite analysis database
- [x] Genome browser view (signal tracks, enhancer loci, compare mode)
- [x] TF binding network panel (JASPAR motifs, in-browser CNN, GTEx eQTL)
- [x] Deploy (Fly.io + GitHub Pages) and live verification of every feature

Planned when data or budget allows: cell-type-specific TF expression layer
(phase 5), fetal spinal cord three-mark integration (GSE18927, requires SRA
reprocessing), a second human OL-lineage source with disease contrast
(GSE219277).

## License

PolyForm Noncommercial 1.0.0. See LICENSE. Versions of this repository
offered under MIT remain licensed to their takers under MIT; from the
license switch forward, use, distribution, and changes are permitted for any
noncommercial purpose, and commercial use, selling, and sublicensing are not
permitted.
