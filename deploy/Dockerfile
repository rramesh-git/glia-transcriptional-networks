# Build the Rust API server in Linux, ship it with the analysis artifacts.
FROM rust:1-slim AS build
WORKDIR /build
COPY rust/Cargo.toml rust/Cargo.lock ./
COPY rust/trackengine ./trackengine
COPY rust/track-cli ./track-cli
COPY rust/track-server ./track-server
RUN cargo build --release -p track-server

FROM debian:bookworm-slim
WORKDIR /app
COPY --from=build /build/target/release/track-server /app/track-server
COPY derived /app/derived
COPY data/raw/ref/rat_human_orthologs.tsv /app/data/raw/ref/rat_human_orthologs.tsv
ENV EXPLORER_ROOT=/app PORT=8080
EXPOSE 8080
CMD ["/app/track-server"]
