use std::path::PathBuf;

use anyhow::Result;
use clap::{Parser, Subcommand};
use trackengine::{bed, chain, overlap, quant};

#[derive(Parser)]
#[command(name = "track-cli", version, about = "Glia Transcriptional Networks track engine")]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Lift BED intervals through a UCSC .over.chain.gz file.
    Liftover {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        chain: PathBuf,
        #[arg(long)]
        output: PathBuf,
        #[arg(long, default_value_t = 0.1)]
        min_match: f64,
    },
    /// Quantify a bedGraph/wig signal track over a regions TSV.
    QuantRegions {
        #[arg(long)]
        regions: PathBuf,
        #[arg(long)]
        signal: PathBuf,
        #[arg(long)]
        output: PathBuf,
    },
    /// Reciprocal overlap between two BED files.
    Overlap {
        #[arg(long)]
        a: PathBuf,
        #[arg(long)]
        b: PathBuf,
        #[arg(long)]
        output: PathBuf,
        #[arg(long, default_value_t = 0.5)]
        min_frac: f64,
    },
    /// Summarize a signal file: line count and chromosomes.
    Inspect {
        #[arg(long)]
        signal: PathBuf,
        #[arg(long, default_value_t = 25)]
        limit: usize,
    },
}

fn main() -> Result<()> {
    match Cli::parse().command {
        Commands::Liftover { input, chain, output, min_match } => {
            let records = bed::read_bed(&input)?;
            let chains = chain::read_chains_gz(&chain)?;
            let lifter = chain::Liftover::new(chains);
            let mut out = Vec::new();
            let mut lifted = 0usize;
            for r in &records {
                if let Some(res) = lifter.lift(&r.interval(), min_match) {
                    lifted += 1;
                    for (n, piece) in res.pieces.iter().enumerate() {
                        let name = if res.pieces.len() > 1 {
                            format!("{}_p{}", r.name, n + 1)
                        } else {
                            r.name.clone()
                        };
                        out.push(bed::BedRecord {
                            chrom: piece.chrom.clone(),
                            start: piece.start,
                            end: piece.end,
                            name,
                            score: r.score,
                            strand: r.strand,
                        });
                    }
                }
            }
            bed::write_bed(&output, &out)?;
            println!(
                "liftover: {} in, {} lifted ({}%), {} pieces -> {}",
                records.len(),
                lifted,
                (100.0 * lifted as f64 / records.len().max(1) as f64) as u64,
                out.len(),
                output.display()
            );
        }
        Commands::QuantRegions { regions, signal, output } => {
            let n = quant::quant_regions(&regions, &signal, &output)?;
            println!("quant-regions: {} regions -> {}", n, output.display());
        }
        Commands::Overlap { a, b, output, min_frac } => {
            let ra = bed::read_bed(&a)?;
            let rb = bed::read_bed(&b)?;
            let hits = overlap::reciprocal_overlap(&ra, &rb, min_frac);
            overlap::write_hits(&output, &ra, &rb, &hits)?;
            println!(
                "overlap: {} a x {} b -> {} conserved pairs ({:.1}% of a)",
                ra.len(),
                rb.len(),
                hits.len(),
                100.0 * hits.len() as f64 / ra.len().max(1) as f64
            );
        }
        Commands::Inspect { signal, limit } => {
            let lines = trackengine::wiggle::SignalLines::open(&signal)?;
            let mut n = 0usize;
            let mut chroms = std::collections::BTreeSet::new();
            for l in lines {
                if let trackengine::wiggle::SignalLine::Region { chrom, .. } = l? {
                    n += 1;
                    chroms.insert(chrom);
                }
            }
            println!("inspect {}: {} signal lines, {} chroms", signal.display(), n, chroms.len());
            for c in chroms.iter().take(limit) {
                println!("   {}", c);
            }
        }
    }
    Ok(())
}
