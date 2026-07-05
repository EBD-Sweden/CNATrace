# ── Build stage ───────────────────────────────────────────────────────────────
FROM rust:1.77-slim AS builder

RUN apt-get update && apt-get install -y \
    clang libclang-dev \
    libbz2-dev liblzma-dev zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /build
COPY Cargo.toml Cargo.lock ./
COPY src/ src/

RUN cargo build --release

# ── Runtime stage ─────────────────────────────────────────────────────────────
FROM debian:bookworm-slim

# cnunify links rust-htslib statically and never shells out to samtools, so the
# runtime image only needs the compression libs (production audit MEDIUM #9).
RUN apt-get update && apt-get install -y \
    libbz2-1.0 liblzma5 zlib1g \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /build/target/release/cnunify /usr/local/bin/cnunify

ENTRYPOINT ["cnunify"]
CMD ["--help"]
